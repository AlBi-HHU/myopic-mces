"""Sanity check for MCES HDF5 results.

Recomputes a random sample of pairs directly from the combined HDF% without
loading the full distance matrix into memory, and compares against stored values.
Auto-detects one-dataset vs two-dataset mode from the HDF5 keys.

Usage:
    python3 sanity_check.py combined.hdf5 <threshold> <always_stronger> <n_samples>
"""

import sys
import h5py
import numpy as np
from random import randint, sample
from myopic_mces.myopic_mces import MCES


combined_file = sys.argv[1]
threshold = float(sys.argv[2])
always_stronger = sys.argv[3] == "True"
n_samples = int(sys.argv[4])

def check_pair(s1, s2, expected):
    """Recompute MCES for one SMILES pair and compare against expected distance."""
    actual = MCES(s1, s2, always_stronger_bound=always_stronger, threshold=threshold)[1]
    return bool(np.isclose(actual, expected))

result = False
with h5py.File(combined_file, "r") as f:
    mces = f["mces"]
    if "mces_smiles_order" in f:
        n = len(f["mces_smiles_order"])
        smiles = f["mces_smiles_order"].asstr()
        label = f"one-dataset mode: {n} smiles"

        def draw_pair():
            i1, i2 = sorted(sample(range(n), 2))
            k = i1 * n - i1 * (i1 + 1) // 2 + (i2 - i1 - 1)
            return smiles[i1], smiles[i2], mces[k]

        can_sample = n >= 2
    elif "smiles_dim1" in f:
        smiles_a, smiles_b = f["smiles_dim1"].asstr(), f["smiles_dim2"].asstr()
        n_a, n_b = mces.shape
        label = f"two-dataset mode: {n_a} x {n_b}"

        def draw_pair():
            i1, i2 = randint(0, n_a - 1), randint(0, n_b - 1)
            return smiles_a[i1], smiles_b[i2], mces[i1, i2]

        can_sample = n_a > 0 and n_b > 0
    else:
        print("ERROR: unknown HDF5 format")
        label = None
        can_sample = False

    if label is not None and can_sample and n_samples > 0:
        n_checks = 0
        result = True
        for _ in range(n_samples):
            n_checks += 1
            if not check_pair(*draw_pair()):
                result = False
                break
        print(f"{label}, {n_checks} checks, all match: {result}")
    elif label is not None:
        print(f"{label}, 0 checks, all match: False")

with open("sanity_report.txt", "w") as out:
    out.write(f"{result}\n")

if not result:
    sys.exit(1)
