#!/usr/bin/env python3
"""Benchmark MCES PostgreSQL DB lookup vs. local recomputation.

Compares `myopic_mces.prepare_input.db_filter_inputs` (mcesdb) against
`myopic_mces.myopic_mces.MCES` (C++/Python bounds + CBC/CPLEX ILP) and writes
structured CSV/JSON results ready for `benchmarks/plot_db_vs_recompute.py`.

Never reads, prints, or logs database passwords (uses standard libpq env vars
like PGHOST/PGDATABASE/PGUSER and ~/.pgpass, or --mock-db for offline testing).
"""

from __future__ import annotations

import argparse
import contextlib
import hashlib
import io
import json
import math
import os
import platform
import random
import subprocess
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from rdkit import Chem, RDLogger

REPO = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO / "src"))

with contextlib.redirect_stdout(io.StringIO()):
    from myopic_mces.filter_MCES import HAS_CPP, ComputationMode
    from myopic_mces._cpp import mmces_filters
from myopic_mces.myopic_mces import MCES
from myopic_mces.prepare_input import _build_inchikey_cache, db_filter_inputs

RDLogger.DisableLog("rdApp.*")

_WORKER_RDKIT_SILENCED = False


def _run_mces_worker(
    idx: int,
    s1: str,
    s2: str,
    threshold: float,
    solver: str,
    solver_options: Dict[str, Any],
    always_stronger_bound: bool,
    use_bound_zero: bool,
    catch_errors: bool,
) -> Tuple[int, float, float, int, Optional[str]]:
    """Run one MCES computation inside a joblib worker."""
    global _WORKER_RDKIT_SILENCED
    if not _WORKER_RDKIT_SILENCED:
        RDLogger.DisableLog("rdApp.*")
        _WORKER_RDKIT_SILENCED = True
    try:
        i_out, dist, dur, mode = MCES(
            s1,
            s2,
            threshold=threshold,
            i=idx,
            solver=solver,
            solver_options=solver_options,
            always_stronger_bound=always_stronger_bound,
            use_bound_zero=use_bound_zero,
            catch_errors=catch_errors,
        )
        return int(i_out), float(dist), float(dur), int(mode), None
    except Exception as exc:
        return int(idx), -1.0, 0.0, int(ComputationMode.UNKNOWN.value), str(exc)


class MockMcesDbClient:
    """In-memory mock of `mcesdb.McesDbClient` for offline testing."""

    def __init__(
        self,
        smiles_list: Sequence[str],
        smiles_to_inchikey: Dict[str, Optional[str]],
        hit_rate: float = 0.8,
        exact_fraction: float = 0.05,
        latency_ms: float = 15.0,
        threshold: float = 10.0,
        seed: int = 42,
    ):
        self.hit_rate = hit_rate
        self.exact_fraction = exact_fraction
        self.latency_s = latency_ms / 1000.0
        self.threshold = threshold
        self.seed = seed
        self._inchikey_id_cache: Dict[str, int] = {}
        self._pair_cache: Dict[Tuple[str, str], Optional[Dict[str, Any]]] = {}

    def __enter__(self) -> "MockMcesDbClient":
        return self

    def __exit__(self, exc_type: Any, exc_val: Any, exc_tb: Any) -> None:
        self.close()

    def close(self) -> None:
        pass

    def _row_for_pair(self, ik_a: str, ik_b: str) -> Optional[Dict[str, Any]]:
        key = (ik_a, ik_b) if ik_a <= ik_b else (ik_b, ik_a)
        if key in self._pair_cache:
            return self._pair_cache[key]

        digest = hashlib.md5(f"{self.seed}:{key[0]}:{key[1]}".encode("utf-8")).digest()
        u1 = int.from_bytes(digest[:8], "little") / 2**64
        u2 = int.from_bytes(digest[8:16], "little") / 2**64

        if u1 >= self.hit_rate:
            row = None
        elif u2 < self.exact_fraction:
            val = round(1.0 + (u2 / max(self.exact_fraction, 1e-9)) * max(self.threshold - 2.0, 1.0), 1)
            row = {
                "inchikey_a": key[0],
                "inchikey_b": key[1],
                "mces_exact": val,
                "best_lower_bound": val,
                "mces_match2_lower": val,
            }
        else:
            lb = round(self.threshold + 1.0 + u2 * 30.0, 1)
            # 80% match2_lower known, 20% only dynamic bound
            m2 = lb if (digest[0] % 5) != 0 else None
            row = {
                "inchikey_a": key[0],
                "inchikey_b": key[1],
                "mces_exact": None,
                "best_lower_bound": lb,
                "mces_match2_lower": m2,
            }
        self._pair_cache[key] = row
        return row

    def get_pair_bounds(self, pairs: List[Tuple[str, str]]) -> List[Dict[str, Any]]:
        # Simulate network + DB query latency (GIL released during sleep)
        if self.latency_s > 0:
            time.sleep(self.latency_s + len(pairs) * 1.5e-7)
        # Simulate cold InChIKey resolution penalty on unseen keys
        unseen = 0
        for a, b in pairs:
            for ik in (a, b):
                if ik not in self._inchikey_id_cache:
                    self._inchikey_id_cache[ik] = len(self._inchikey_id_cache) + 1
                    unseen += 1
        if unseen > 0 and self.latency_s > 0:
            time.sleep(self.latency_s * 0.5)

        out: List[Dict[str, Any]] = []
        seen = set()
        for a, b in pairs:
            key = (a, b) if a <= b else (b, a)
            if key in seen:
                continue
            seen.add(key)
            row = self._row_for_pair(key[0], key[1])
            if row is not None:
                out.append(row)
        return out


def _populate_readonly_inchikey_cache(client: Any, inchikeys: Sequence[str], batch_size: int = 20000) -> int:
    """Populate `client._inchikey_id_cache` using pure SELECT queries only."""
    unique_keys = sorted({ik for ik in inchikeys if ik})
    missing = [ik for ik in unique_keys if ik not in client._inchikey_id_cache]
    if not missing:
        return 0
    found = 0
    with client.pool.connection() as conn:
        with conn.cursor() as cur:
            for start in range(0, len(missing), batch_size):
                chunk = missing[start : start + batch_size]
                cur.execute(
                    "SELECT inchikey, id FROM inchikey_dictionary WHERE inchikey = ANY(%s);",
                    (chunk,),
                )
                for row in cur.fetchall():
                    ik = row[0].strip()
                    client._inchikey_id_cache[ik] = int(row[1])
                    found += 1
                # Mark absent keys with -1 so resolve_inchikeys skips INSERT/UPSERT
                for ik in chunk:
                    client._inchikey_id_cache.setdefault(ik, -1)
    return found


def _make_db_client(
    args: argparse.Namespace,
    smiles_list: Sequence[str],
    smiles_to_inchikey: Dict[str, Optional[str]],
    max_size: int,
    readonly_mode: bool,
) -> Tuple[Any, bool]:
    """Create a fresh DB client (real or mock) and return (client, readonly_mode)."""
    if args.mock_db:
        client = MockMcesDbClient(
            smiles_list=smiles_list,
            smiles_to_inchikey=smiles_to_inchikey,
            hit_rate=args.mock_hit_rate,
            exact_fraction=args.mock_exact_fraction,
            latency_ms=args.mock_latency_ms,
            threshold=args.threshold,
            seed=args.seed,
        )
        return client, readonly_mode

    from mcesdb import McesDbClient

    client = McesDbClient("", max_size=max_size)
    if readonly_mode:
        _populate_readonly_inchikey_cache(client, [ik for ik in smiles_to_inchikey.values() if ik])
    else:
        # Test a tiny non-mutating check or rely on fallback during first call
        pass
    return client, readonly_mode


def _safe_db_filter(
    smiles_list: Sequence[str],
    index: np.ndarray,
    args: argparse.Namespace,
    smiles_to_inchikey: Dict[str, Optional[str]],
    threshold: float,
    always_stronger_bound: bool,
    batch_size: int,
    n_workers: int,
    client: Any,
    readonly_mode: bool,
) -> Tuple[np.ndarray, np.ndarray, List[Tuple[int, float, float, int]], bool]:
    """Run `db_filter_inputs`, auto-falling back to SELECT-only cache if INSERT is denied."""
    try:
        res = db_filter_inputs(
            smiles_list=smiles_list,
            index=index,
            client=client,
            threshold=threshold,
            always_stronger_bound=always_stronger_bound,
            batch_size=batch_size,
            smiles_to_inchikey=smiles_to_inchikey,
            n_workers=n_workers,
        )
        return (*res, readonly_mode)
    except Exception as exc:
        msg = str(exc).lower()
        if (not args.mock_db) and (not readonly_mode) and (
            "permission denied" in msg or "insufficientprivilege" in type(exc).__name__.lower() or "read-only" in msg
        ):
            print("  NOTE: INSERT/UPSERT privilege denied; switching to read-only SELECT cache.", file=sys.stderr)
            _populate_readonly_inchikey_cache(client, [ik for ik in smiles_to_inchikey.values() if ik])
            res = db_filter_inputs(
                smiles_list=smiles_list,
                index=index,
                client=client,
                threshold=threshold,
                always_stronger_bound=always_stronger_bound,
                batch_size=batch_size,
                smiles_to_inchikey=smiles_to_inchikey,
                n_workers=n_workers,
            )
            return (*res, True)
        raise


def _load_pairs_from_db(
    n_pairs: int,
    ilp_calibration_pairs: int,
    threshold: float,
    seed: int,
) -> Tuple[List[str], np.ndarray, List[Tuple[str, str]]]:
    """Sample real molecule pairs directly from PostgreSQL partitions without full table scans."""
    from mcesdb import McesDbClient

    rng = random.Random(seed)
    raw_pairs: List[Tuple[str, str]] = []
    seen_pairs = set()

    with McesDbClient("", max_size=4) as client:
        with client.pool.connection() as conn:
            with conn.cursor() as cur:
                # Sample across up to 64 hash partitions without scanning the full table
                partitions = [f"mces_doubled_bounds_matrix_p{p}" for p in range(64)]
                per_part = max(50, int(math.ceil(n_pairs / 16)) + 50)
                for p_idx, part in enumerate(partitions):
                    if len(raw_pairs) >= n_pairs:
                        break
                    if p_idx >= 16 and len(raw_pairs) == 0:
                        break
                    try:
                        cur.execute(
                            f"""
                            SELECT d_a.smiles, d_b.smiles
                            FROM {part} m
                            JOIN inchikey_dictionary d_a ON m.key_a = d_a.id
                            JOIN inchikey_dictionary d_b ON m.key_b = d_b.id
                            WHERE m.key_a < m.key_b
                              AND d_a.smiles <> ''
                              AND d_b.smiles <> ''
                            LIMIT %s;
                            """,
                            (per_part,),
                        )
                        rows = cur.fetchall()
                    except Exception:
                        conn.rollback()
                        rows = []
                    for s1, s2 in rows:
                        if (s1, s2) in seen_pairs or (s2, s1) in seen_pairs:
                            continue
                        if Chem.MolFromSmiles(s1) is None or Chem.MolFromSmiles(s2) is None:
                            continue
                        seen_pairs.add((s1, s2))
                        raw_pairs.append((s1, s2))
                        if len(raw_pairs) >= n_pairs:
                            break

                # Fallback if partitioned tables weren't hit
                if not raw_pairs:
                    cur.execute(
                        """
                        SELECT d_a.smiles, d_b.smiles
                        FROM mces_doubled_bounds_matrix m
                        JOIN inchikey_dictionary d_a ON m.key_a = d_a.id
                        JOIN inchikey_dictionary d_b ON m.key_b = d_b.id
                        WHERE m.key_a < m.key_b
                          AND d_a.smiles <> ''
                          AND d_b.smiles <> ''
                        LIMIT %s;
                        """,
                        (n_pairs * 2,),
                    )
                    for s1, s2 in cur.fetchall():
                        if (s1, s2) in seen_pairs or (s2, s1) in seen_pairs:
                            continue
                        if Chem.MolFromSmiles(s1) is None or Chem.MolFromSmiles(s2) is None:
                            continue
                        seen_pairs.add((s1, s2))
                        raw_pairs.append((s1, s2))
                        if len(raw_pairs) >= n_pairs:
                            break

                # Sample extra exact ILP pairs (mces_exact < threshold => mces_exact_x2 < 2*threshold)
                ilp_pairs: List[Tuple[str, str]] = []
                if ilp_calibration_pairs > 0:
                    thr_x2 = int(math.floor(threshold * 2))
                    for part in partitions:
                        if len(ilp_pairs) >= ilp_calibration_pairs:
                            break
                        try:
                            cur.execute(
                                f"""
                                SELECT d_a.smiles, d_b.smiles
                                FROM {part} m
                                JOIN inchikey_dictionary d_a ON m.key_a = d_a.id
                                JOIN inchikey_dictionary d_b ON m.key_b = d_b.id
                                WHERE m.key_a < m.key_b
                                  AND m.mces_exact IS NOT NULL
                                  AND m.mces_exact < %s
                                  AND d_a.smiles <> ''
                                  AND d_b.smiles <> ''
                                LIMIT %s;
                                """,
                                (thr_x2, ilp_calibration_pairs),
                            )
                            rows = cur.fetchall()
                        except Exception:
                            conn.rollback()
                            rows = []
                        for s1, s2 in rows:
                            if Chem.MolFromSmiles(s1) is None or Chem.MolFromSmiles(s2) is None:
                                continue
                            ilp_pairs.append((s1, s2))
                            if len(ilp_pairs) >= ilp_calibration_pairs:
                                break

    if not raw_pairs:
        raise RuntimeError("No valid molecule pairs could be sampled from PostgreSQL.")

    rng.shuffle(raw_pairs)
    smiles_to_idx: Dict[str, int] = {}
    smiles_list: List[str] = []
    index_rows: List[List[int]] = []
    for k, (s1, s2) in enumerate(raw_pairs):
        for s in (s1, s2):
            if s not in smiles_to_idx:
                smiles_to_idx[s] = len(smiles_list)
                smiles_list.append(s)
        index_rows.append([k, smiles_to_idx[s1], smiles_to_idx[s2]])

    return smiles_list, np.array(index_rows, dtype=np.int64), ilp_pairs


def _load_pairs_from_smiles_file(path: Path, n_pairs: int, seed: int) -> Tuple[List[str], np.ndarray]:
    """Load unique SMILES from a .txt or CSV file and sample up to `n_pairs` distinct pairs."""
    smiles_raw: List[str] = []
    if path.suffix.lower() == ".csv":
        df = pd.read_csv(path)
        col = next((c for c in df.columns if c.lower() == "smiles"), df.columns[0])
        smiles_raw = [str(x).strip() for x in df[col].dropna().tolist()]
    else:
        with open(path) as f:
            smiles_raw = [line.strip() for line in f if line.strip() and not line.strip().lower().startswith("smiles")]

    valid_smiles: List[str] = []
    seen = set()
    for s in smiles_raw:
        if s not in seen and Chem.MolFromSmiles(s) is not None:
            seen.add(s)
            valid_smiles.append(s)

    n = len(valid_smiles)
    if n < 2:
        raise ValueError(f"Need at least 2 valid SMILES in {path}, got {n}")

    total_possible = n * (n - 1) // 2
    rng = np.random.default_rng(seed)
    target = min(n_pairs, total_possible)

    if total_possible <= max(target * 3, 200_000):
        # Fast vectorized upper-triangular index sampling
        ii, jj = np.triu_indices(n, k=1)
        if target < len(ii):
            sel = rng.choice(len(ii), size=target, replace=False)
            sel.sort()
            ii, jj = ii[sel], jj[sel]
        k = np.arange(len(ii), dtype=np.int64)
        index = np.stack([k, ii.astype(np.int64), jj.astype(np.int64)], axis=1)
    else:
        chosen = set()
        rows: List[List[int]] = []
        while len(rows) < target:
            a = int(rng.integers(0, n))
            b = int(rng.integers(0, n))
            if a == b:
                continue
            pair = (a, b) if a < b else (b, a)
            if pair in chosen:
                continue
            chosen.add(pair)
            rows.append([len(rows), pair[0], pair[1]])
        index = np.array(rows, dtype=np.int64)

    return valid_smiles, index


def _load_pairs_from_pairs_csv(path: Path, n_pairs: int, seed: int) -> Tuple[List[str], np.ndarray]:
    """Load pairs from CSV (`smiles1,smiles2` header or `id,smiles1,smiles2,...`)."""
    raw_pairs: List[Tuple[str, str]] = []
    with open(path) as f:
        two_cols = False
        for i, line in enumerate(f):
            parts = line.rstrip("\r\n").split(",")
            if i == 0 and [p.strip().lower() for p in parts[:2]] == ["smiles1", "smiles2"]:
                two_cols = True
                continue
            if i == 0 and len(parts) >= 3 and parts[0].strip().lower() in ("i", "id", "idx", "index"):
                two_cols = False
                continue
            s1, s2 = (parts[0].strip(), parts[1].strip()) if two_cols else (parts[1].strip(), parts[2].strip())
            if Chem.MolFromSmiles(s1) is not None and Chem.MolFromSmiles(s2) is not None:
                raw_pairs.append((s1, s2))

    if not raw_pairs:
        raise ValueError(f"No valid SMILES pairs found in {path}")

    if len(raw_pairs) > n_pairs:
        rng = random.Random(seed)
        raw_pairs = rng.sample(raw_pairs, n_pairs)

    smiles_to_idx: Dict[str, int] = {}
    smiles_list: List[str] = []
    rows: List[List[int]] = []
    for k, (s1, s2) in enumerate(raw_pairs):
        for s in (s1, s2):
            if s not in smiles_to_idx:
                smiles_to_idx[s] = len(smiles_list)
                smiles_list.append(s)
        rows.append([k, smiles_to_idx[s1], smiles_to_idx[s2]])

    return smiles_list, np.array(rows, dtype=np.int64)


def _find_extra_ilp_pairs(
    smiles_list: Sequence[str],
    full_index: np.ndarray,
    exclude_pair_ids: set,
    threshold: float,
    limit: int,
    max_scan: int = 10000,
) -> List[Tuple[int, str, str]]:
    """Scan remaining pairs with fast C++ filter2 to locate pairs needing ILP."""
    if limit <= 0 or not HAS_CPP:
        return []
    mols: Dict[int, Any] = {}
    found: List[Tuple[int, str, str]] = []
    scanned = 0
    for row in full_index:
        pid, i1, i2 = int(row[0]), int(row[1]), int(row[2])
        if pid in exclude_pair_ids:
            continue
        if i1 not in mols:
            mols[i1] = Chem.MolFromSmiles(smiles_list[i1])
        if i2 not in mols:
            mols[i2] = Chem.MolFromSmiles(smiles_list[i2])
        if mmces_filters.filter2(mols[i1], mols[i2]) <= threshold:
            found.append((pid, smiles_list[i1], smiles_list[i2]))
            if len(found) >= limit:
                break
        scanned += 1
        if scanned >= max_scan:
            break
    return found


def _raw_cpp_filter_benchmark(
    smiles_list: Sequence[str],
    sub_index: np.ndarray,
    threshold: float,
) -> Dict[str, float]:
    """Measure raw C++ filter0/1/2 runtime on pre-parsed RDKit mols (without graph construction)."""
    if not HAS_CPP or len(sub_index) == 0:
        return {}
    unique_ids = sorted({int(r[1]) for r in sub_index} | {int(r[2]) for r in sub_index})
    t0 = time.perf_counter()
    mol_map = {idx: Chem.MolFromSmiles(smiles_list[idx]) for idx in unique_ids}
    mol_parse_s = time.perf_counter() - t0

    pairs_mols = [(mol_map[int(r[1])], mol_map[int(r[2])]) for r in sub_index]
    n = len(pairs_mols)

    t0 = time.perf_counter()
    for m1, m2 in pairs_mols:
        mmces_filters.filter2(m1, m2)
    t_f2 = time.perf_counter() - t0

    t0 = time.perf_counter()
    for m1, m2 in pairs_mols:
        if mmces_filters.filter0(m1, m2) <= threshold:
            if mmces_filters.filter1(m1, m2) <= threshold:
                mmces_filters.filter2(m1, m2)
    t_dyn = time.perf_counter() - t0

    return {
        "mol_parse_unique_s": mol_parse_s,
        "raw_cpp_filter2_s": t_f2,
        "raw_cpp_filter2_us_per_pair": (t_f2 / n) * 1e6,
        "raw_cpp_dynamic_b0_s": t_dyn,
        "raw_cpp_dynamic_b0_us_per_pair": (t_dyn / n) * 1e6,
    }


def _compute_summary(
    args: argparse.Namespace,
    n_pairs: int,
    n_unique_smiles: int,
    inchikey_cache_s: float,
    db_df: pd.DataFrame,
    recomp_df: pd.DataFrame,
    per_pair_df: pd.DataFrame,
    raw_cpp: Dict[str, float],
) -> Dict[str, Any]:
    """Aggregate headline metrics and break-even model parameters."""
    # DB metrics (prefer strongest mode, largest batch_size, largest db_workers)
    strong_db = db_df[db_df["bound_mode"] == "strongest"]
    warm_db = strong_db[strong_db["cache_state"] == "warm"]
    cold_db = strong_db[strong_db["cache_state"] == "cold"]

    best_warm = warm_db.sort_values("us_per_pair").iloc[0] if not warm_db.empty else strong_db.sort_values("us_per_pair").iloc[0]
    best_cold = cold_db.sort_values("us_per_pair").iloc[0] if not cold_db.empty else best_warm

    # Recompute metrics (prefer COIN_CMD or primary solver, strongest vs dynamic)
    primary_solver = args.solvers[0]
    sol_df = recomp_df[recomp_df["solver"] == primary_solver]
    max_jobs = int(sol_df["num_jobs"].max())

    def _pick_recomp(mode_name: str, jobs: int) -> Optional[pd.Series]:
        sub = sol_df[(sol_df["bound_mode"] == mode_name) & (sol_df["num_jobs"] == jobs)]
        return sub.iloc[0] if not sub.empty else None

    r_strong_1 = _pick_recomp("strongest", int(sol_df["num_jobs"].min()))
    r_strong_max = _pick_recomp("strongest", max_jobs)
    r_dyn_max = _pick_recomp("dynamic", max_jobs)
    r_dynb0_max = _pick_recomp("dynamic_b0", max_jobs)

    # Per-pair timing breakdown (primary solver, strongest, max_jobs, unbiased dataset sample)
    ds_pairs = per_pair_df[
        (per_pair_df["source"] == "dataset")
        & (per_pair_df["solver"] == primary_solver)
        & (per_pair_df["bound_mode"] == "strongest")
        & (per_pair_df["num_jobs"] == max_jobs)
    ]
    all_ilp = per_pair_df[
        (per_pair_df["solver"] == primary_solver)
        & (per_pair_df["bound_mode"] == "strongest")
        & (~per_pair_df["pruned_by_filter"])
    ]
    # Prefer max_jobs for consistency with parallel CPU load, fallback to any jobs
    ilp_max = all_ilp[all_ilp["num_jobs"] == max_jobs]
    if ilp_max.empty:
        ilp_max = all_ilp

    pruned_ds = ds_pairs[ds_pairs["pruned_by_filter"]]
    t_filter_single_us = float(pruned_ds["pair_time_s"].mean() * 1e6) if not pruned_ds.empty else float(r_strong_max["wall_us_per_pair"]) * max_jobs
    t_filter_median_us = float(pruned_ds["pair_time_s"].median() * 1e6) if not pruned_ds.empty else t_filter_single_us

    if not ilp_max.empty:
        t_ilp_single_us = float(ilp_max["pair_time_s"].mean() * 1e6)
        t_ilp_median_us = float(ilp_max["pair_time_s"].median() * 1e6)
    else:
        t_ilp_single_us = float("nan")
        t_ilp_median_us = float("nan")

    # Effective parallel speedup on the dataset recompute run
    if r_strong_1 is not None and r_strong_max is not None and r_strong_max["wall_us_per_pair"] > 0:
        parallel_speedup = float(r_strong_1["wall_us_per_pair"] / r_strong_max["wall_us_per_pair"])
    else:
        parallel_speedup = float(max_jobs)
    parallel_speedup = max(parallel_speedup, 1.0)

    # Wall-clock equivalent per-pair costs at max_jobs
    t_filter_wall_us = float(r_strong_max["wall_us_per_pair"]) if r_strong_max is not None else t_filter_single_us / parallel_speedup
    # Estimate wall-clock ILP cost per pair (in parallel over max_jobs)
    t_ilp_wall_us = (t_ilp_single_us / parallel_speedup) if not math.isnan(t_ilp_single_us) else float("nan")

    # Refine t_filter_wall_us cleanly if dataset had ILP pairs:
    if not ds_pairs.empty and not pruned_ds.empty:
        ds_ilp = ds_pairs[~ds_pairs["pruned_by_filter"]]
        sum_single_us = float(ds_pairs["pair_time_s"].sum() * 1e6)
        total_wall_us = float(r_strong_max["wall_time_s"] * 1e6)
        eff_speedup_from_sum = max(sum_single_us / max(total_wall_us, 1e-9), 1.0)
        t_filter_wall_us = t_filter_single_us / eff_speedup_from_sum
        if not math.isnan(t_ilp_single_us):
            t_ilp_wall_us = t_ilp_single_us / eff_speedup_from_sum
        parallel_speedup = eff_speedup_from_sum

    ilp_fraction = float((~ds_pairs["pruned_by_filter"]).mean()) if not ds_pairs.empty else 0.0
    hit_rate = float(best_warm["hit_rate"])
    t_db_warm_us = float(best_warm["us_per_pair"])
    t_db_cold_us = float(best_cold["us_per_pair"])
    t_recomp_strong_us = float(r_strong_max["wall_us_per_pair"]) if r_strong_max is not None else float("nan")
    t_recomp_dyn_us = float(r_dyn_max["wall_us_per_pair"]) if r_dyn_max is not None else float("nan")
    t_recomp_dynb0_us = float(r_dynb0_max["wall_us_per_pair"]) if r_dynb0_max is not None else float("nan")

    # End-to-end DB + Misses recompute (at measured hit_rate and measured recompute cost on misses)
    misses_recomp_us = float(r_strong_max["wall_us_per_pair"]) * (1.0 - hit_rate)
    if not ds_pairs.empty and "db_hit" in ds_pairs.columns:
        misses_sub = ds_pairs[~ds_pairs["db_hit"]]
        if not misses_sub.empty:
            misses_recomp_us = (float(misses_sub["pair_time_s"].mean() * 1e6) / parallel_speedup) * (1.0 - hit_rate)

    t_pipeline_db_us = t_db_warm_us + misses_recomp_us
    break_even_hit_rate = min(max(t_db_warm_us / max(t_recomp_strong_us, 1e-9), 0.0), 1.0)

    return {
        "n_pairs_db": int(n_pairs),
        "n_pairs_recompute": int(len(ds_pairs)),
        "n_unique_smiles": int(n_unique_smiles),
        "inchikey_cache_time_s": float(inchikey_cache_s),
        "inchikey_us_per_pair_amortized": float((inchikey_cache_s / max(n_pairs, 1)) * 1e6),
        "threshold": float(args.threshold),
        "primary_solver": primary_solver,
        "has_cpp": bool(HAS_CPP),
        "best_db_workers": int(best_warm["db_workers"]),
        "best_db_batch_size": int(best_warm["db_batch_size"]),
        "db_warm_us_per_pair": t_db_warm_us,
        "db_warm_pairs_per_sec": float(best_warm["pairs_per_sec"]),
        "db_cold_us_per_pair": t_db_cold_us,
        "db_cold_pairs_per_sec": float(best_cold["pairs_per_sec"]),
        "db_hit_rate": hit_rate,
        "db_exact_hit_rate": float(best_warm["exact_hit_rate"]),
        "db_bound_hit_rate": float(best_warm["bound_hit_rate"]),
        "max_num_jobs": max_jobs,
        "parallel_speedup": parallel_speedup,
        "recomp_strongest_wall_us_per_pair": t_recomp_strong_us,
        "recomp_dynamic_wall_us_per_pair": t_recomp_dyn_us,
        "recomp_dynamic_b0_wall_us_per_pair": t_recomp_dynb0_us,
        "recomp_ilp_fraction": ilp_fraction,
        "n_ilp_pairs_dataset": int((~ds_pairs["pruned_by_filter"]).sum()) if not ds_pairs.empty else 0,
        "n_ilp_pairs_total_measured": int(len(ilp_max)),
        "t_filter_single_mean_us": t_filter_single_us,
        "t_filter_single_median_us": t_filter_median_us,
        "t_ilp_single_mean_us": t_ilp_single_us,
        "t_ilp_single_median_us": t_ilp_median_us,
        "t_filter_wall_us": t_filter_wall_us,
        "t_ilp_wall_us": t_ilp_wall_us,
        "db_plus_misses_wall_us_per_pair": t_pipeline_db_us,
        "db_vs_recompute_ratio": t_db_warm_us / max(t_recomp_strong_us, 1e-9),
        "break_even_hit_rate_measured_ilp": break_even_hit_rate,
        **raw_cpp,
    }


def parse_args() -> argparse.Namespace:
    cpu_cnt = os.cpu_count() or 4
    default_jobs = sorted({1, max(1, cpu_cnt // 2), cpu_cnt})

    p = argparse.ArgumentParser(description=__doc__)
    src = p.add_mutually_exclusive_group()
    src.add_argument("--from-db", action="store_true", help="Sample real pairs from PostgreSQL (default if no file is given)")
    src.add_argument("--smiles", type=Path, help="Input SMILES file (.txt, one per line, or CSV with smiles column)")
    src.add_argument("--pairs", type=Path, help="Input pairs CSV (smiles1,smiles2 or id,smiles1,smiles2,...)")

    p.add_argument("--mock-db", action="store_true", help="Use an in-memory mock DB client (for offline testing)")
    p.add_argument("--mock-hit-rate", type=float, default=0.80)
    p.add_argument("--mock-exact-fraction", type=float, default=0.05)
    p.add_argument("--mock-latency-ms", type=float, default=15.0)

    p.add_argument("--n-pairs", type=int, default=50000, help="Number of pairs for DB lookup benchmark (default: 50000)")
    p.add_argument("--recompute-pairs", type=int, default=2000, help="Subset of pairs for full recomputation (default: 2000)")
    p.add_argument("--ilp-calibration-pairs", type=int, default=30, help="Min ILP pairs to measure for t_ilp calibration")
    p.add_argument("--threshold", type=float, default=10.0)
    p.add_argument("--solvers", nargs="+", default=["COIN_CMD"], help="ILP solvers to benchmark (e.g. COIN_CMD CPLEX_PY)")
    p.add_argument("--solver-time-limit", type=float, default=30.0, help="Per-pair ILP solver time limit in seconds")
    p.add_argument("--catch-errors", action="store_true", help="Pass catch_errors=True to MCES()")
    p.add_argument("--db-workers", nargs="+", type=int, default=[1, 4, 8, 16])
    p.add_argument("--db-batch-sizes", nargs="+", type=int, default=[10000, 50000])
    p.add_argument("--num-jobs", nargs="+", type=int, default=default_jobs)
    p.add_argument("--readonly-db", action="store_true", help="Use SELECT-only InChIKey ID resolution (no INSERT/UPSERT)")
    p.add_argument("--seed", type=int, default=42)
    p.add_argument("--out-dir", type=Path, default=REPO / "benchmarks" / "db_vs_recompute_out")
    p.add_argument("--no-plot", action="store_true", help="Do not attempt to auto-generate plots at the end")
    return p.parse_args()


def main() -> None:
    args = parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    db_workers_list = sorted({w for w in args.db_workers if w >= 1})
    db_batch_list = sorted({b for b in args.db_batch_sizes if b >= 1})
    num_jobs_list = sorted({j for j in args.num_jobs if j >= 1})

    print(f"=== MCES DB Lookup vs. Recompute Benchmark ===")
    print(f"HAS_CPP={HAS_CPP}, solvers={args.solvers}, threshold={args.threshold}, out_dir={args.out_dir}")

    # Phase 0: Load / sample pairs
    ilp_extra_raw: List[Tuple[str, str]] = []
    if args.smiles is not None:
        source_desc = f"smiles:{args.smiles}"
        smiles_list, full_index = _load_pairs_from_smiles_file(args.smiles, args.n_pairs, args.seed)
    elif args.pairs is not None:
        source_desc = f"pairs:{args.pairs}"
        smiles_list, full_index = _load_pairs_from_pairs_csv(args.pairs, args.n_pairs, args.seed)
    else:
        if args.mock_db:
            raise SystemExit("When using --mock-db, also pass --smiles or --pairs (e.g. --pairs testdata/smiles_subset.csv).")
        source_desc = "postgresql"
        print(f"Sampling up to {args.n_pairs:_} pairs from PostgreSQL...")
        smiles_list, full_index, ilp_extra_raw = _load_pairs_from_db(
            args.n_pairs, args.ilp_calibration_pairs, args.threshold, args.seed
        )

    n_pairs = len(full_index)
    print(f"Loaded {n_pairs:_} pairs across {len(smiles_list):_} unique SMILES ({source_desc}).")

    # Phase 0b: Time InChIKey conversion once (prepare_input does this once per run)
    t0 = time.perf_counter()
    smiles_to_inchikey = _build_inchikey_cache(smiles_list)
    inchikey_cache_s = time.perf_counter() - t0
    print(f"InChIKey cache built in {inchikey_cache_s:.3f}s ({len(smiles_to_inchikey):_} unique SMILES)")

    # Phase 1: DB Lookup Benchmark
    db_rows: List[Dict[str, Any]] = []
    scaling_rows: List[Dict[str, Any]] = []
    readonly_mode = args.readonly_db
    default_bs = max(db_batch_list)
    max_workers = max(db_workers_list)

    # 1a. Cold client run (fresh connection pool + empty _inchikey_id_cache) at max_workers, default_bs
    print("\n--- Phase 1: DB Lookup Benchmark (db_filter_inputs) ---")
    client_cold, readonly_mode = _make_db_client(args, smiles_list, smiles_to_inchikey, max_workers, readonly_mode)
    with client_cold:
        t0 = time.perf_counter()
        _, pre_idx_cold, pre_mces_cold, readonly_mode = _safe_db_filter(
            smiles_list, full_index, args, smiles_to_inchikey, args.threshold, True, default_bs, max_workers, client_cold, readonly_mode
        )
        dt = time.perf_counter() - t0
        n_exact = sum(1 for r in pre_mces_cold if r[3] == ComputationMode.EXACT.value)
        n_bound = len(pre_mces_cold) - n_exact
        db_rows.append({
            "bound_mode": "strongest",
            "cache_state": "cold",
            "db_workers": max_workers,
            "db_batch_size": default_bs,
            "n_chunks": int(math.ceil(n_pairs / default_bs)),
            "n_pairs": n_pairs,
            "n_hits": len(pre_mces_cold),
            "n_exact_hits": n_exact,
            "n_bound_hits": n_bound,
            "n_misses": n_pairs - len(pre_mces_cold),
            "hit_rate": len(pre_mces_cold) / n_pairs,
            "exact_hit_rate": n_exact / n_pairs,
            "bound_hit_rate": n_bound / n_pairs,
            "lookup_time_s": dt,
            "us_per_pair": (dt / n_pairs) * 1e6,
            "pairs_per_sec": n_pairs / max(dt, 1e-9),
        })
        print(f"  [cold] workers={max_workers:2d}, batch={default_bs:6d}: {dt:.3f}s ({(dt/n_pairs)*1e6:7.2f} us/pair, hit={len(pre_mces_cold)/n_pairs:.1%})")

    # 1b. Warm pool sweep across db_workers x db_batch_sizes
    pair_db_status: Dict[int, Tuple[bool, int, Optional[float]]] = {}
    client_warm, readonly_mode = _make_db_client(args, smiles_list, smiles_to_inchikey, max_workers, readonly_mode)
    with client_warm:
        # Warmup pass to populate connection pool & _inchikey_id_cache
        _, pre_idx_warm, pre_mces_warm, readonly_mode = _safe_db_filter(
            smiles_list, full_index, args, smiles_to_inchikey, args.threshold, True, default_bs, max_workers, client_warm, readonly_mode
        )
        for row_mces in pre_mces_warm:
            pair_db_status[int(row_mces[0])] = (True, int(row_mces[3]), float(row_mces[1]))

        for bs in db_batch_list:
            for w in db_workers_list:
                t0 = time.perf_counter()
                _, _, pre_mces, readonly_mode = _safe_db_filter(
                    smiles_list, full_index, args, smiles_to_inchikey, args.threshold, True, bs, w, client_warm, readonly_mode
                )
                dt = time.perf_counter() - t0
                n_exact = sum(1 for r in pre_mces if r[3] == ComputationMode.EXACT.value)
                n_bound = len(pre_mces) - n_exact
                db_rows.append({
                    "bound_mode": "strongest",
                    "cache_state": "warm",
                    "db_workers": w,
                    "db_batch_size": bs,
                    "n_chunks": int(math.ceil(n_pairs / bs)),
                    "n_pairs": n_pairs,
                    "n_hits": len(pre_mces),
                    "n_exact_hits": n_exact,
                    "n_bound_hits": n_bound,
                    "n_misses": n_pairs - len(pre_mces),
                    "hit_rate": len(pre_mces) / n_pairs,
                    "exact_hit_rate": n_exact / n_pairs,
                    "bound_hit_rate": n_bound / n_pairs,
                    "lookup_time_s": dt,
                    "us_per_pair": (dt / n_pairs) * 1e6,
                    "pairs_per_sec": n_pairs / max(dt, 1e-9),
                })
                print(f"  [warm/strongest] workers={w:2d}, batch={bs:6d}: {dt:.3f}s ({(dt/n_pairs)*1e6:7.2f} us/pair, {n_pairs/max(dt,1e-9):,.0f} pairs/s)")

        # Dynamic bound mode check at max_workers, default_bs
        t0 = time.perf_counter()
        _, _, pre_mces_dyn, readonly_mode = _safe_db_filter(
            smiles_list, full_index, args, smiles_to_inchikey, args.threshold, False, default_bs, max_workers, client_warm, readonly_mode
        )
        dt = time.perf_counter() - t0
        n_exact = sum(1 for r in pre_mces_dyn if r[3] == ComputationMode.EXACT.value)
        n_bound = len(pre_mces_dyn) - n_exact
        db_rows.append({
            "bound_mode": "dynamic",
            "cache_state": "warm",
            "db_workers": max_workers,
            "db_batch_size": default_bs,
            "n_chunks": int(math.ceil(n_pairs / default_bs)),
            "n_pairs": n_pairs,
            "n_hits": len(pre_mces_dyn),
            "n_exact_hits": n_exact,
            "n_bound_hits": n_bound,
            "n_misses": n_pairs - len(pre_mces_dyn),
            "hit_rate": len(pre_mces_dyn) / n_pairs,
            "exact_hit_rate": n_exact / n_pairs,
            "bound_hit_rate": n_bound / n_pairs,
            "lookup_time_s": dt,
            "us_per_pair": (dt / n_pairs) * 1e6,
            "pairs_per_sec": n_pairs / max(dt, 1e-9),
        })
        print(f"  [warm/dynamic]   workers={max_workers:2d}, batch={default_bs:6d}: {dt:.3f}s ({(dt/n_pairs)*1e6:7.2f} us/pair, hit={len(pre_mces_dyn)/n_pairs:.1%})")

        # 1c. Pair-count scaling sweep
        size_grid = sorted({s for s in [500, 1000, 5000, 10000, 25000, n_pairs] if s <= n_pairs})
        for sz in size_grid:
            sub_idx = full_index[:sz]
            t0 = time.perf_counter()
            _, _, pre_mces_sz, readonly_mode = _safe_db_filter(
                smiles_list, sub_idx, args, smiles_to_inchikey, args.threshold, True, default_bs, max_workers, client_warm, readonly_mode
            )
            dt = time.perf_counter() - t0
            scaling_rows.append({
                "n_pairs": sz,
                "db_workers": max_workers,
                "db_batch_size": default_bs,
                "n_hits": len(pre_mces_sz),
                "lookup_time_s": dt,
                "us_per_pair": (dt / sz) * 1e6,
                "pairs_per_sec": sz / max(dt, 1e-9),
            })

    db_df = pd.DataFrame(db_rows)
    scaling_df = pd.DataFrame(scaling_rows)
    db_df.to_csv(args.out_dir / "db_lookup_results.csv", index=False)
    scaling_df.to_csv(args.out_dir / "db_size_scaling.csv", index=False)

    # Phase 2: Recompute Benchmark
    print("\n--- Phase 2: Recompute Benchmark (MCES) ---")
    n_recomp = min(args.recompute_pairs, n_pairs)
    recomp_index = full_index[:n_recomp]
    recomp_inputs = [(int(r[0]), smiles_list[int(r[1])], smiles_list[int(r[2])]) for r in recomp_index]

    raw_cpp = _raw_cpp_filter_benchmark(smiles_list, recomp_index, args.threshold)
    if raw_cpp:
        print(
            f"  Raw C++ filter2 (pre-parsed mols): {raw_cpp['raw_cpp_filter2_us_per_pair']:.2f} us/pair | "
            f"dynamic+b0: {raw_cpp['raw_cpp_dynamic_b0_us_per_pair']:.2f} us/pair"
        )

    bound_configs = [
        ("strongest", True, False),
        ("dynamic", False, False),
        ("dynamic_b0", False, True),
    ]

    recomp_rows: List[Dict[str, Any]] = []
    per_pair_rows: List[Dict[str, Any]] = []
    max_jobs = max(num_jobs_list)

    for solver in args.solvers:
        solver_opts: Dict[str, Any] = {"threads": 1, "msg": False}
        if args.solver_time_limit is not None:
            solver_opts["timeLimit"] = args.solver_time_limit
            if solver == "COIN_CMD":
                solver_opts["timeMode"] = "cpu"

        for mode_name, always_stronger, use_b0 in bound_configs:
            for nj in num_jobs_list:
                t0 = time.perf_counter()
                results = Parallel(n_jobs=nj, batch_size=32, pre_dispatch="10*n_jobs")(
                    delayed(_run_mces_worker)(
                        pid,
                        s1,
                        s2,
                        args.threshold,
                        solver,
                        solver_opts,
                        always_stronger,
                        use_b0,
                        args.catch_errors,
                    )
                    for pid, s1, s2 in recomp_inputs
                )
                wall_s = time.perf_counter() - t0

                n_pruned = 0
                n_ilp = 0
                n_errors = 0
                sum_pair_s = 0.0

                for pid, dist, dur, cmode, err in results:
                    pruned = (dist > args.threshold) and (
                        cmode
                        in (
                            ComputationMode.STRONGEST_BOUND.value,
                            ComputationMode.DYNAMIC_BOUND0.value,
                            ComputationMode.DYNAMIC_BOUND1.value,
                            ComputationMode.DYNAMIC_BOUND2.value,
                        )
                    )
                    if err is not None:
                        n_errors += 1
                    elif pruned:
                        n_pruned += 1
                    else:
                        n_ilp += 1
                    sum_pair_s += dur

                    # Save detailed per-pair rows for min and max num_jobs on primary solver or all max_jobs runs
                    if nj in (num_jobs_list[0], max_jobs):
                        db_hit, db_mode, db_val = pair_db_status.get(pid, (False, -1, None))
                        per_pair_rows.append({
                            "source": "dataset",
                            "pair_id": pid,
                            "solver": solver,
                            "bound_mode": mode_name,
                            "num_jobs": nj,
                            "distance": dist,
                            "pair_time_s": dur,
                            "compute_mode": cmode,
                            "pruned_by_filter": pruned,
                            "error": err or "",
                            "db_hit": db_hit,
                            "db_mode": db_mode,
                            "db_value": db_val,
                        })

                recomp_rows.append({
                    "solver": solver,
                    "bound_mode": mode_name,
                    "always_stronger_bound": always_stronger,
                    "use_bound_zero": use_b0,
                    "num_jobs": nj,
                    "n_pairs": n_recomp,
                    "n_pruned": n_pruned,
                    "n_ilp": n_ilp,
                    "n_errors": n_errors,
                    "ilp_fraction": n_ilp / max(n_recomp, 1),
                    "wall_time_s": wall_s,
                    "sum_pair_time_s": sum_pair_s,
                    "wall_us_per_pair": (wall_s / n_recomp) * 1e6,
                    "pairs_per_sec": n_recomp / max(wall_s, 1e-9),
                })
                print(
                    f"  [{solver} / {mode_name:10s}] jobs={nj:2d}: {wall_s:.3f}s "
                    f"({(wall_s/n_recomp)*1e6:8.1f} us/pair, {n_recomp/max(wall_s,1e-9):,.0f} pairs/s, "
                    f"ILP={n_ilp}/{n_recomp}, errs={n_errors})"
                )

    # Extra ILP calibration if dataset subset has too few ILP pairs
    ds_strong_max = [
        r for r in per_pair_rows
        if r["source"] == "dataset" and r["solver"] == args.solvers[0] and r["bound_mode"] == "strongest" and r["num_jobs"] == max_jobs
    ]
    n_ilp_seen = sum(1 for r in ds_strong_max if not r["pruned_by_filter"] and not r["error"])
    if n_ilp_seen < args.ilp_calibration_pairs:
        needed = args.ilp_calibration_pairs - n_ilp_seen
        cal_inputs: List[Tuple[int, str, str]] = []
        if ilp_extra_raw:
            for k, (s1, s2) in enumerate(ilp_extra_raw[:needed]):
                cal_inputs.append((-1000 - k, s1, s2))
        else:
            recomp_id_set = {pid for pid, _, _ in recomp_inputs}
            cal_inputs = _find_extra_ilp_pairs(
                smiles_list, full_index, recomp_id_set, args.threshold, needed
            )
        if cal_inputs:
            print(f"\n  Running ILP calibration on {len(cal_inputs)} pairs...")
            for solver in args.solvers:
                solver_opts = {"threads": 1, "msg": False}
                if args.solver_time_limit is not None:
                    solver_opts["timeLimit"] = args.solver_time_limit
                    if solver == "COIN_CMD":
                        solver_opts["timeMode"] = "cpu"
                cal_res = Parallel(n_jobs=max_jobs, batch_size=4)(
                    delayed(_run_mces_worker)(
                        pid, s1, s2, args.threshold, solver, solver_opts, True, False, args.catch_errors
                    )
                    for pid, s1, s2 in cal_inputs
                )
                for pid, dist, dur, cmode, err in cal_res:
                    pruned = (dist > args.threshold) and (
                        cmode
                        in (
                            ComputationMode.STRONGEST_BOUND.value,
                            ComputationMode.DYNAMIC_BOUND0.value,
                            ComputationMode.DYNAMIC_BOUND1.value,
                            ComputationMode.DYNAMIC_BOUND2.value,
                        )
                    )
                    per_pair_rows.append({
                        "source": "ilp_calibration",
                        "pair_id": pid,
                        "solver": solver,
                        "bound_mode": "strongest",
                        "num_jobs": max_jobs,
                        "distance": dist,
                        "pair_time_s": dur,
                        "compute_mode": cmode,
                        "pruned_by_filter": pruned,
                        "error": err or "",
                        "db_hit": False,
                        "db_mode": -1,
                        "db_value": None,
                    })

    recomp_df = pd.DataFrame(recomp_rows)
    per_pair_df = pd.DataFrame(per_pair_rows)
    recomp_df.to_csv(args.out_dir / "recompute_results.csv", index=False)
    per_pair_df.to_csv(args.out_dir / "recompute_per_pair.csv", index=False)

    # Phase 3: Summary & Metadata
    summary = _compute_summary(
        args, n_pairs, len(smiles_list), inchikey_cache_s, db_df, recomp_df, per_pair_df, raw_cpp
    )

    def _git(*gargs: str) -> str:
        try:
            return subprocess.run(["git", "-C", str(REPO), *gargs], capture_output=True, text=True, check=False).stdout.strip()
        except Exception:
            return ""

    metadata = {
        "timestamp": time.strftime("%Y-%m-%dT%H:%M:%S"),
        "git_commit": _git("rev-parse", "--short", "HEAD"),
        "python": platform.python_version(),
        "platform": platform.platform(),
        "cpu_count": os.cpu_count(),
        "has_cpp": bool(HAS_CPP),
        "input_source": source_desc,
        "mock_db": bool(args.mock_db),
        "readonly_db_fallback": bool(readonly_mode),
        # Only non-secret connection host/db labels if present
        "pg_host_set": bool(os.environ.get("PGHOST")),
        "pg_database": os.environ.get("PGDATABASE", ""),
    }

    with open(args.out_dir / "summary.json", "w") as f:
        json.dump(summary, f, indent=2)
    with open(args.out_dir / "metadata.json", "w") as f:
        json.dump(metadata, f, indent=2)

    print("\n=== Summary ===")
    print(f"  DB Lookup (warm, {summary['best_db_workers']} workers, batch {summary['best_db_batch_size']}): "
          f"{summary['db_warm_us_per_pair']:.2f} us/pair ({summary['db_warm_pairs_per_sec']:,.0f} pairs/s), "
          f"Hit-Rate={summary['db_hit_rate']:.1%}")
    print(f"  DB Lookup (cold): {summary['db_cold_us_per_pair']:.2f} us/pair ({summary['db_cold_pairs_per_sec']:,.0f} pairs/s)")
    print(f"  Recompute strongest ({summary['max_num_jobs']} jobs, {summary['primary_solver']}): "
          f"{summary['recomp_strongest_wall_us_per_pair']:.2f} us/pair "
          f"(ILP-Anteil={summary['recomp_ilp_fraction']:.2%})")
    print(f"  Recompute dynamic+b0 ({summary['max_num_jobs']} jobs): "
          f"{summary['recomp_dynamic_b0_wall_us_per_pair']:.2f} us/pair")
    print(f"  Break-Even Hit-Rate (gemessener ILP-Anteil): {summary['break_even_hit_rate_measured_ilp']:.1%}")
    print(f"  Results written to: {args.out_dir}")

    if not args.no_plot:
        plot_script = Path(__file__).resolve().parent / "plot_db_vs_recompute.py"
        if plot_script.exists():
            try:
                import matplotlib  # noqa: F401
                subprocess.run([sys.executable, str(plot_script), str(args.out_dir)], check=True)
            except ImportError:
                print(
                    "\nmatplotlib is not installed in this Python environment. Generate plots with:\n"
                    f"  uv run --no-project --with matplotlib --with pandas --with numpy "
                    f"python {plot_script} {args.out_dir}"
                )


if __name__ == "__main__":
    main()
