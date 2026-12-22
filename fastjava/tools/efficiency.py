#!/usr/bin/env python3
"""How much computing the variance-reduced mode saves against plain DSMC for the same statistical error.

  efficiency.py <case> <vr.csv> [<vr2.csv>] <plain.csv> <ns per particle step, VR> <the same, plain>

The results come from run-case with the same case file; for VR the two halves of a suite run may be given. Per quantity:
variance per sample of plain over VR (median over the rows), and that divided by the ratio of the costs per step. It holds for
the signal of the case: the variance of VR falls with the square of the signal, that of plain DSMC does not change."""
import csv, json, sys
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tools/validation"))
from compare import QUANT, read, table

case, *files, tv, tp = sys.argv[1:]
*vr, plain = files
keys = list(read(plain)[0])
var = lambda f: table(keys, read(f)[1])**2 * float(next(csv.DictReader(open(f)))["samples"])     # variance of one sample
V, P = np.mean([var(f) for f in vr], 0), var(plain)
cost = float(tv) / float(tp)
print(f"{case}: a VR step costs {cost:.1f} plain steps")
for j, q in enumerate(QUANT):
    ok = (V[:, j] > 0) & (P[:, j] > 0)
    f = np.median(P[ok, j] / V[ok, j])
    print(f"  {q:12s} variance per sample {f:6.1f} times smaller: computing for the same error, plain / VR {f / cost:6.2f}")
