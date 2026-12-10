#!/usr/bin/env python3
"""Generate publication-quality German plots from MCES DB vs. Recompute benchmarks."""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from typing import Any, Dict, List, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import numpy as np
import pandas as pd
from matplotlib.colors import TwoSlopeNorm

# Okabe-Ito colorblind-friendly palette
C_BLUE = "#0072B2"
C_SKY = "#56B4E9"
C_ORANGE = "#E69F00"
C_VERMILION = "#D55E00"
C_GREEN = "#009E73"
C_PURPLE = "#CC79A7"
C_GRAY = "#6C757D"
C_DARK = "#212529"


def _setup_style() -> None:
    plt.rcParams.update({
        "figure.dpi": 150,
        "savefig.dpi": 300,
        "font.size": 10.5,
        "axes.titlesize": 12,
        "axes.titleweight": "bold",
        "axes.labelsize": 10.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "grid.alpha": 0.25,
        "grid.linestyle": "--",
        "legend.frameon": True,
        "legend.framealpha": 0.92,
        "legend.edgecolor": "#DDDDDD",
    })


def _fmt_time_us(us: float) -> str:
    if not np.isfinite(us):
        return "n/a"
    if us < 1_000:
        return f"{us:.1f} µs"
    if us < 1_000_000:
        return f"{us / 1_000:.2f} ms"
    return f"{us / 1_000_000:.2f} s"


def _fmt_duration_s(sec: float) -> str:
    if not np.isfinite(sec):
        return "n/a"
    if sec < 60:
        return f"{sec:.1f} s"
    if sec < 3600:
        return f"{sec / 60:.1f} min"
    return f"{sec / 3600:.2f} h"


def plot_01_head_to_head(
    summary: Dict[str, Any],
    db_df: pd.DataFrame,
    recomp_df: pd.DataFrame,
    per_pair_df: pd.DataFrame,
    out_path: Path,
) -> None:
    """Horizontal bar chart (log x-axis) comparing average time per pair."""
    entries: List[Tuple[str, float, str, str]] = []  # (label, us, color, group)

    entries.append((
        f"DB Lookup (Warm, {summary['best_db_workers']} Worker)",
        summary["db_warm_us_per_pair"],
        C_BLUE,
        "DB",
    ))
    entries.append((
        f"DB Lookup (Cold, {summary['best_db_workers']} Worker)",
        summary["db_cold_us_per_pair"],
        C_SKY,
        "DB",
    ))

    solver = summary["primary_solver"]
    sol_df = recomp_df[recomp_df["solver"] == solver]
    min_j = int(sol_df["num_jobs"].min())
    max_j = int(sol_df["num_jobs"].max())

    def _get_wall(mode: str, jobs: int) -> float:
        sub = sol_df[(sol_df["bound_mode"] == mode) & (sol_df["num_jobs"] == jobs)]
        return float(sub.iloc[0]["wall_us_per_pair"]) if not sub.empty else float("nan")

    if min_j != max_j:
        v = _get_wall("strongest", min_j)
        if np.isfinite(v):
            entries.append((f"Recompute Strongest ({min_j} Core)", v, C_ORANGE, "Recomp"))

    for mode, label, col in [
        ("strongest", f"Recompute Strongest ({max_j} Cores)", C_ORANGE),
        ("dynamic", f"Recompute Dynamic ({max_j} Cores)", C_GREEN),
        ("dynamic_b0", f"Recompute Dynamic+B0 ({max_j} Cores)", "#2B8CBE"),
    ]:
        v = _get_wall(mode, max_j)
        if np.isfinite(v):
            entries.append((label, v, col, "Recomp"))

    if np.isfinite(summary.get("raw_cpp_filter2_us_per_pair", float("nan"))):
        entries.append((
            "Roh-C++ Filter2 (1 Core, vorgel. Mols)",
            summary["raw_cpp_filter2_us_per_pair"],
            C_GRAY,
            "Komponente",
        ))

    if np.isfinite(summary.get("t_filter_single_mean_us", float("nan"))):
        entries.append((
            "MCES() Filter-geprunt (1 Core, inkl. Graph)",
            summary["t_filter_single_mean_us"],
            C_PURPLE,
            "Komponente",
        ))

    if np.isfinite(summary.get("t_ilp_single_mean_us", float("nan"))):
        entries.append((
            f"MCES() ILP-Paare (1 Core, n={summary['n_ilp_pairs_total_measured']})",
            summary["t_ilp_single_mean_us"],
            C_VERMILION,
            "Komponente",
        ))

    labels = [e[0] for e in entries][::-1]
    vals = [e[1] for e in entries][::-1]
    colors = [e[2] for e in entries][::-1]

    fig, ax = plt.subplots(figsize=(10.5, max(4.6, 0.55 * len(entries) + 1.4)))
    y = np.arange(len(labels))
    bars = ax.barh(y, vals, color=colors, edgecolor=C_DARK, linewidth=0.5, height=0.66)
    ax.set_xscale("log")
    ax.set_yticks(y)
    ax.set_yticklabels(labels)
    ax.set_xlabel("Durchschnittliche Wall-Clock-Zeit pro Paar [µs] (Log-Skala)")
    ax.set_title(
        f"Head-to-Head: MCES DB Lookup vs. Recompute "
        f"(Solver: {solver}, Threshold: {summary['threshold']:g}, Hit-Rate: {summary['db_hit_rate']:.1%})"
    )

    min_v = min(v for v in vals if v > 0)
    max_v = max(vals)
    ax.set_xlim(min_v * 0.45, max_v * 14.0)

    for bar, v in zip(bars, vals):
        rate = 1e6 / max(v, 1e-9)
        rate_str = f"{rate:,.0f} Paare/s" if rate >= 10 else f"{rate:.2f} Paare/s"
        ax.text(
            v * 1.15,
            bar.get_y() + bar.get_height() / 2,
            f"{_fmt_time_us(v)}  ({rate_str})",
            va="center",
            ha="left",
            fontsize=9,
            color=C_DARK,
        )

    # Vertical reference line for warm DB lookup
    ax.axvline(summary["db_warm_us_per_pair"], color=C_BLUE, linestyle="--", linewidth=1.3, alpha=0.8)

    fig.tight_layout()
    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)


def plot_02_per_pair_distribution(
    summary: Dict[str, Any],
    per_pair_df: pd.DataFrame,
    out_path: Path,
) -> None:
    """Log-scale per-pair timing distribution split by Filter-pruned vs ILP vs DB lookup."""
    solver = summary["primary_solver"]
    err_col = per_pair_df["error"]
    no_error = err_col.isna() | (err_col.astype(str) == "")
    sub = per_pair_df[
        (per_pair_df["solver"] == solver)
        & (per_pair_df["bound_mode"] == "strongest")
        & (per_pair_df["num_jobs"] == summary["max_num_jobs"])
        & no_error
        & (per_pair_df["pair_time_s"] > 0)
    ].copy()

    sub["us"] = sub["pair_time_s"] * 1e6
    pruned = sub[sub["pruned_by_filter"]]["us"].to_numpy()
    ilp = sub[~sub["pruned_by_filter"]]["us"].to_numpy()

    fig, (ax_hist, ax_ecdf) = plt.subplots(1, 2, figsize=(12.2, 4.8))

    all_vals = sub["us"].to_numpy()
    db_warm = summary["db_warm_us_per_pair"]
    min_val = min(float(np.min(all_vals)) if len(all_vals) else 10.0, db_warm) * 0.6
    max_val = max(float(np.max(all_vals)) if len(all_vals) else 1e5, db_warm) * 1.6
    bins = np.logspace(np.log10(max(min_val, 0.1)), np.log10(max_val), 45)

    if len(pruned) > 0:
        ax_hist.hist(
            pruned,
            bins=bins,
            density=True,
            alpha=0.65,
            color=C_GREEN,
            edgecolor="white",
            linewidth=0.4,
            label=f"Filter-geprunt (n={len(pruned)}, Med={_fmt_time_us(np.median(pruned))})",
        )
    if len(ilp) > 0:
        ax_hist.hist(
            ilp,
            bins=bins,
            density=True,
            alpha=0.65,
            color=C_VERMILION,
            edgecolor="white",
            linewidth=0.4,
            label=f"ILP berechnet (n={len(ilp)}, Med={_fmt_time_us(np.median(ilp))})",
        )

    ax_hist.axvline(
        db_warm,
        color=C_BLUE,
        linestyle="--",
        linewidth=2.0,
        label=f"DB Lookup Ø Wall ({_fmt_time_us(db_warm)})",
    )
    ax_hist.set_xscale("log")
    ax_hist.set_xlabel("Zeit pro Paar [µs] (Log-Skala)")
    ax_hist.set_ylabel("Wahrscheinlichkeitsdichte")
    ax_hist.set_title("Verteilung der Einzelpaar-Laufzeiten (Recompute)")
    ax_hist.legend(loc="upper right", fontsize=8.5)

    # Panel 2: Empirical CDF on unbiased dataset pairs
    ds_vals = np.sort(sub[sub["source"] == "dataset"]["us"].to_numpy())
    if len(ds_vals) > 0:
        y_ecdf = np.arange(1, len(ds_vals) + 1) / len(ds_vals) * 100.0
        ax_ecdf.step(ds_vals, y_ecdf, where="post", color=C_DARK, linewidth=2.0, label="Recompute (1-Core-Zeit / Paar)")
        # Parallel wall-clock equivalent curve
        eff_sp = max(summary.get("parallel_speedup", 1.0), 1.0)
        if eff_sp > 1.05:
            ax_ecdf.step(
                ds_vals / eff_sp,
                y_ecdf,
                where="post",
                color=C_ORANGE,
                linewidth=1.8,
                linestyle="-.",
                label=f"Recompute Wall-Äquivalent ({eff_sp:.1f}× parallel)",
            )
    if len(ilp) > 0:
        ilp_sorted = np.sort(ilp)
        y_ilp = np.arange(1, len(ilp_sorted) + 1) / len(ilp_sorted) * 100.0
        ax_ecdf.step(ilp_sorted, y_ilp, where="post", color=C_VERMILION, linewidth=1.6, alpha=0.85, label="Nur ILP-Paare (1 Core)")

    ax_ecdf.axvline(db_warm, color=C_BLUE, linestyle="--", linewidth=2.0, label=f"DB Lookup Ø ({_fmt_time_us(db_warm)})")
    ax_ecdf.set_xscale("log")
    ax_ecdf.set_ylim(0, 102)
    ax_ecdf.set_xlabel("Zeit pro Paar [µs] (Log-Skala)")
    ax_ecdf.set_ylabel("Kumulativer Anteil [%]")
    ax_ecdf.set_title("ECDF: Wie schnell sind Paare im Vergleich zum DB-Lookup?")
    ax_ecdf.legend(loc="lower right", fontsize=8.5)

    fig.tight_layout()
    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)


def plot_03_scaling(
    summary: Dict[str, Any],
    db_df: pd.DataFrame,
    recomp_df: pd.DataFrame,
    out_path: Path,
) -> None:
    """Two-panel throughput scaling plot for DB workers and CPU cores."""
    fig, (ax_db, ax_rc) = plt.subplots(1, 2, figsize=(12.2, 4.8))

    # Left: DB throughput vs db_workers per batch_size
    warm = db_df[(db_df["bound_mode"] == "strongest") & (db_df["cache_state"] == "warm")]
    palette_bs = [C_SKY, C_BLUE, C_PURPLE, C_GREEN]
    for idx, (bs, grp) in enumerate(warm.groupby("db_batch_size")):
        grp_s = grp.sort_values("db_workers")
        ax_db.plot(
            grp_s["db_workers"],
            grp_s["pairs_per_sec"],
            marker="o",
            linewidth=2.0,
            color=palette_bs[idx % len(palette_bs)],
            label=f"Warm, Batch={int(bs):,}",
        )
    cold = db_df[(db_df["bound_mode"] == "strongest") & (db_df["cache_state"] == "cold")]
    if not cold.empty:
        ax_db.scatter(
            cold["db_workers"],
            cold["pairs_per_sec"],
            marker="D",
            s=70,
            color=C_VERMILION,
            zorder=5,
            label="Cold (erster Connect + Cache)",
        )
    ax_db.set_xlabel("DB Worker (db_workers)")
    ax_db.set_ylabel("Durchsatz [Paare / s]")
    ax_db.set_title("DB Lookup Skalierung nach Worker-Anzahl & Batch-Größe")
    ax_db.set_xticks(sorted(warm["db_workers"].unique()))
    ax_db.yaxis.set_major_formatter(mticker.FuncFormatter(lambda x, _: f"{x:,.0f}"))
    ax_db.legend(loc="best", fontsize=9)

    # Right: Recompute throughput vs num_jobs
    solver = summary["primary_solver"]
    sol_df = recomp_df[recomp_df["solver"] == solver]
    mode_styles = [
        ("strongest", "Strongest Bound (Filter2)", C_ORANGE, "o"),
        ("dynamic", "Dynamic (Filter1 -> Filter2)", C_GREEN, "s"),
        ("dynamic_b0", "Dynamic + Bound0 (F0 -> F1 -> F2)", "#2B8CBE", "^"),
    ]
    for mode, label, col, marker in mode_styles:
        sub = sol_df[sol_df["bound_mode"] == mode].sort_values("num_jobs")
        if not sub.empty:
            ax_rc.plot(
                sub["num_jobs"],
                sub["pairs_per_sec"],
                marker=marker,
                linewidth=2.0,
                color=col,
                label=label,
            )

    ax_rc.axhline(
        summary["db_warm_pairs_per_sec"],
        color=C_BLUE,
        linestyle="--",
        linewidth=1.8,
        label=f"Bester DB Lookup ({summary['db_warm_pairs_per_sec']:,.0f} Paare/s)",
    )
    ax_rc.set_xlabel("CPU Cores (num_jobs)")
    ax_rc.set_ylabel("Durchsatz [Paare / s]")
    ax_rc.set_title(f"Recompute Skalierung nach CPU Cores ({solver})")
    ax_rc.set_xticks(sorted(sol_df["num_jobs"].unique()))
    ax_rc.yaxis.set_major_formatter(mticker.FuncFormatter(lambda x, _: f"{x:,.0f}"))
    ax_rc.legend(loc="best", fontsize=9)

    fig.tight_layout()
    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)


def plot_04_breakeven(
    summary: Dict[str, Any],
    out_path: Path,
) -> None:
    """2D speedup heatmap (DB Hit-Rate vs ILP fraction) and 1D break-even curves."""
    t_db = summary["db_warm_us_per_pair"]
    t_filter = summary["t_filter_wall_us"]
    t_ilp = summary.get("t_ilp_wall_us", float("nan"))
    ilp_is_estimated = False
    if not np.isfinite(t_ilp):
        # Fallback placeholder if dataset had zero ILP pairs so the decision surface remains informative
        t_ilp = max(t_filter * 50.0, 10000.0)
        ilp_is_estimated = True

    hit_grid = np.linspace(0.0, 1.0, 201)
    ilp_grid = np.logspace(-4, np.log10(0.5), 160)  # 0.01% to 50%
    H, P = np.meshgrid(hit_grid, ilp_grid)

    t_recomp_grid = (1.0 - P) * t_filter + P * t_ilp
    t_db_pipe_grid = t_db + (1.0 - H) * t_recomp_grid
    speedup = t_recomp_grid / np.maximum(t_db_pipe_grid, 1e-9)
    log2_sp = np.log2(speedup)

    fig, (ax_hm, ax_1d) = plt.subplots(1, 2, figsize=(12.6, 5.2))

    vmax = max(2.5, float(np.nanpercentile(np.abs(log2_sp), 98)))
    norm = TwoSlopeNorm(vmin=-vmax, vcenter=0.0, vmax=vmax)
    pcm = ax_hm.pcolormesh(hit_grid * 100.0, ilp_grid * 100.0, log2_sp, cmap="RdBu", norm=norm, shading="auto")
    cbar = fig.colorbar(pcm, ax=ax_hm)
    cbar.set_label("log2(Speedup): >0 = DB schneller, <0 = Recompute schneller")

    # 1.0x Break-Even contour
    cs = ax_hm.contour(hit_grid * 100.0, ilp_grid * 100.0, speedup, levels=[1.0], colors=["black"], linewidths=2.2)
    # Only place inline contour label if contour lies comfortably inside the plot area
    segs = cs.allsegs[0] if getattr(cs, "allsegs", None) else []
    if segs and any(np.mean(seg[:, 0]) > 8.0 and np.mean(seg[:, 0]) < 92.0 for seg in segs if len(seg) > 0):
        ax_hm.clabel(cs, fmt={1.0: "1.0× Break-Even"}, fontsize=9)
    else:
        ax_hm.plot([], [], color="black", linewidth=2.2, label="1.0× Break-Even")

    # Mark measured point
    meas_hit = summary["db_hit_rate"] * 100.0
    meas_ilp = max(summary["recomp_ilp_fraction"] * 100.0, 0.012)
    ax_hm.scatter(
        [meas_hit],
        [meas_ilp],
        marker="*",
        s=220,
        color="#FFD700",
        edgecolor="black",
        linewidth=1.0,
        zorder=6,
        label=f"Messpunkt (Hit={meas_hit:.1f}%, ILP={summary['recomp_ilp_fraction']*100:.2f}%)",
    )

    ax_hm.set_yscale("log")
    ax_hm.set_xlim(0, 100)
    ax_hm.set_ylim(0.01, 50)
    ax_hm.yaxis.set_major_formatter(mticker.FuncFormatter(lambda y, _: f"{y:g}%"))
    ax_hm.set_xlabel("DB Hit-Rate [%]")
    ax_hm.set_ylabel("ILP-Anteil (Paare <= Threshold) [%]")
    ax_hm.set_title("Entscheidungsfläche: DB Lookup vs. Recompute")
    ax_hm.legend(loc="lower left", fontsize=8.5)

    # Right: 1D curves for representative ILP fractions
    scenarios = [
        (0.0, "0% ILP (nur Filter)", C_GRAY, "--"),
        (0.001, "0.1% ILP", C_SKY, "-"),
        (0.01, "1% ILP", C_BLUE, "-"),
        (0.05, "5% ILP", C_ORANGE, "-"),
        (0.20, "20% ILP", C_VERMILION, "-"),
    ]
    meas_p = summary["recomp_ilp_fraction"]
    if all(abs(meas_p - s[0]) > 1e-4 for s in scenarios):
        scenarios.append((meas_p, f"Gemessen ({meas_p*100:.2f}% ILP)", C_GREEN, "-."))

    for p_ilp, label, col, ls in scenarios:
        t_rec = (1.0 - p_ilp) * t_filter + p_ilp * t_ilp
        t_pipe = t_db + (1.0 - hit_grid) * t_rec
        sp = t_rec / np.maximum(t_pipe, 1e-9)
        ax_1d.plot(hit_grid * 100.0, sp, color=col, linestyle=ls, linewidth=2.0, label=label)

    ax_1d.axhline(1.0, color="black", linestyle=":", linewidth=1.5, label="Break-Even (1.0×)")
    ax_1d.set_yscale("log")
    ax_1d.set_xlim(0, 100)
    ax_1d.set_xlabel("DB Hit-Rate [%]")
    ax_1d.set_ylabel("Speedup von (DB + Misses) vs. Pure Recompute")
    title_suffix = " [ILP geschätzt]" if ilp_is_estimated else ""
    ax_1d.set_title(f"Break-Even Hit-Rate nach ILP-Anteil{title_suffix}")
    ax_1d.yaxis.set_major_formatter(mticker.FuncFormatter(lambda y, _: f"{y:g}×"))
    ax_1d.legend(loc="upper left", fontsize=8.5)

    fig.tight_layout()
    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)


def plot_05_pipeline_projection(
    summary: Dict[str, Any],
    out_path: Path,
) -> None:
    """Stacked bar chart projecting wall-clock time for 1,000,000 pairs."""
    n_proj = 1_000_000
    # Convert per-pair microseconds to total seconds for 1M pairs: us/pair * 1e6 / 1e6 = us/pair seconds!
    # Check: 1 us/pair * 1,000,000 pairs = 1,000,000 us = 1.0 s.
    t_db = summary["db_warm_us_per_pair"]
    t_inchikey = summary["inchikey_us_per_pair_amortized"]
    t_filter = summary["t_filter_wall_us"]
    t_ilp = summary.get("t_ilp_wall_us", float("nan"))
    if not np.isfinite(t_ilp):
        t_ilp = max(t_filter * 50.0, 10000.0)

    p_ilp = summary["recomp_ilp_fraction"]
    # If measured ILP fraction is 0, also keep a 1% ILP reference label cleanly
    scenario_ilp = p_ilp if p_ilp > 0 else 0.01
    ilp_note = f"{p_ilp*100:.2f}% ILP" if p_ilp > 0 else "1.0% ILP (Szenario)"

    hit_meas = summary["db_hit_rate"]
    t_raw_cpp_wall = summary.get("raw_cpp_filter2_us_per_pair", t_filter) / max(summary.get("parallel_speedup", 1.0), 1.0)

    # Each bar: (label, dict of phase -> seconds for 1M pairs)
    bars_spec = [
        (
            f"Pure Recompute\n({summary['max_num_jobs']} Cores, Strongest)",
            {
                "InChIKey": 0.0,
                "DB Lookup": 0.0,
                "Lokal Filter": (1.0 - scenario_ilp) * t_filter,
                "Lokal ILP": scenario_ilp * t_ilp,
            },
        ),
        (
            f"Recompute Dynamic+B0\n({summary['max_num_jobs']} Cores)",
            {
                "InChIKey": 0.0,
                "DB Lookup": 0.0,
                "Lokal Filter": max(summary["recomp_dynamic_b0_wall_us_per_pair"] - p_ilp * t_ilp, 0.0),
                "Lokal ILP": scenario_ilp * t_ilp,
            },
        ),
        (
            f"DB Lookup + Misses\n(gemessene Hit-Rate {hit_meas:.0%})",
            {
                "InChIKey": t_inchikey,
                "DB Lookup": t_db,
                "Lokal Filter": (1.0 - hit_meas) * (1.0 - scenario_ilp) * t_filter,
                "Lokal ILP": (1.0 - hit_meas) * scenario_ilp * t_ilp,
            },
        ),
        (
            "DB Lookup + Misses\n(95% Hit-Rate)",
            {
                "InChIKey": t_inchikey,
                "DB Lookup": t_db,
                "Lokal Filter": 0.05 * (1.0 - scenario_ilp) * t_filter,
                "Lokal ILP": 0.05 * scenario_ilp * t_ilp,
            },
        ),
        (
            "Hybrid: C++ Filter zuerst\n-> DB nur für <= Threshold\n(95% Hit-Rate auf ILP)",
            {
                "InChIKey": t_inchikey * scenario_ilp,
                "DB Lookup": t_db * scenario_ilp,
                "Lokal Filter": (1.0 - scenario_ilp) * t_raw_cpp_wall,
                "Lokal ILP": 0.05 * scenario_ilp * t_ilp,
            },
        ),
    ]

    phases = [
        ("Lokal Filter", C_GREEN),
        ("Lokal ILP", C_VERMILION),
        ("DB Lookup", C_BLUE),
        ("InChIKey", C_SKY),
    ]

    fig, ax = plt.subplots(figsize=(11.2, 5.4))
    x = np.arange(len(bars_spec))
    bottoms = np.zeros(len(bars_spec))

    for phase_name, col in phases:
        vals = np.array([spec[1][phase_name] for spec in bars_spec], dtype=float)
        if np.any(vals > 0):
            ax.bar(x, vals, bottom=bottoms, width=0.58, color=col, edgecolor="white", linewidth=0.6, label=phase_name)
            bottoms += vals

    max_h = float(np.max(bottoms)) if len(bottoms) else 1.0
    ax.set_ylim(0, max_h * 1.18)
    for xi, total_s in zip(x, bottoms):
        ax.text(
            xi,
            total_s + max_h * 0.02,
            _fmt_duration_s(total_s),
            ha="center",
            va="bottom",
            fontsize=9.5,
            fontweight="bold",
            color=C_DARK,
        )

    ax.set_xticks(x)
    ax.set_xticklabels([spec[0] for spec in bars_spec], fontsize=9)
    ax.set_ylabel("Projizierte Wall-Clock-Zeit für 1.000.000 Paare [s]")
    ax.set_title(f"End-to-End Pipeline-Projektion (1M Paare, {ilp_note})")
    ax.legend(loc="upper right", fontsize=9)

    fig.tight_layout()
    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results_dir", type=Path, help="Output directory produced by bench_db_vs_recompute.py")
    parser.add_argument("--out-dir", type=Path, default=None, help="Plot output dir (default: <results_dir>/plots)")
    args = parser.parse_args()

    _setup_style()
    plots_dir = args.out_dir or (args.results_dir / "plots")
    plots_dir.mkdir(parents=True, exist_ok=True)

    with open(args.results_dir / "summary.json") as f:
        summary = json.load(f)
    db_df = pd.read_csv(args.results_dir / "db_lookup_results.csv")
    recomp_df = pd.read_csv(args.results_dir / "recompute_results.csv")
    per_pair_df = pd.read_csv(args.results_dir / "recompute_per_pair.csv")

    plot_01_head_to_head(summary, db_df, recomp_df, per_pair_df, plots_dir / "01_head_to_head_vergleich.png")
    plot_02_per_pair_distribution(summary, per_pair_df, plots_dir / "02_laufzeitverteilung_pro_paar.png")
    plot_03_scaling(summary, db_df, recomp_df, plots_dir / "03_skalierung_db_und_recompute.png")
    plot_04_breakeven(summary, plots_dir / "04_breakeven_hitrate_vs_ilp_anteil.png")
    plot_05_pipeline_projection(summary, plots_dir / "05_pipeline_vergleich_1M_paare.png")

    print(f"Generated 5 plots in {plots_dir}")


if __name__ == "__main__":
    main()
