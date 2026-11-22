"""Check that every line of the input SMILES file(s) can be parsed by RDKit.

Run as the first pipeline step so that invalid input fails within seconds,
instead of making COMPUTE_BATCH tasks fail hours into the run.

Empty lines count as invalid, too: prepare_input treats every line as one
SMILES, so an empty line would silently become an (empty) molecule.

Exits with status 1 if any line is invalid, listing the offending lines.

Usage:
    python3 validate_smiles.py <smiles.txt> [<smiles2.txt> ...]
"""

import sys
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

MAX_REPORTED = 50

invalid = []   # (file, line number, smiles)
n_total = 0
for fn in sys.argv[1:]:
    with open(fn) as f:
        # same line handling as prepare_input (readlines + strip)
        for lineno, line in enumerate(f, start=1):
            n_total += 1
            s = line.strip()
            if not s or Chem.MolFromSmiles(s) is None:
                invalid.append((fn, lineno, s))

if invalid:
    print(f"{len(invalid)} of {n_total} SMILES could not be parsed by RDKit:", file=sys.stderr)
    for fn, lineno, s in invalid[:MAX_REPORTED]:
        print(f"  {fn}:{lineno}: {s if s else '<empty line>'}", file=sys.stderr)
    if len(invalid) > MAX_REPORTED:
        print(f"  ... and {len(invalid) - MAX_REPORTED} more", file=sys.stderr)
    sys.exit(1)

print(f"all {n_total} SMILES parsed successfully")
