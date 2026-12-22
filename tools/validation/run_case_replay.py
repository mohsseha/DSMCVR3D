#!/usr/bin/env python3
"""Stored replicas behind the interface of run_suite.py: tests the suite without simulating.

  run_suite.py full --code "python3 .../run_case_replay.py FOLDER" --case <case> --replicas R --samples N

FOLDER/<case>/NNNN.txt.gz or FOLDER/NNNN.txt.gz (run_java_check.py format). Replica number = seed modulo
100000, so the two calls of the suite get different ones. N must be what the stored replicas have.
--bootstrap K: instead of the stored replicas, make up results of a correct, independent code from the scatter
of the final-code replicas in FOLDER, for any R and N. K picks one such code (its true mean differs from the
reference by a random draw of the reference's own error).
--fault breaks the output on purpose, for selftest_suite.py."""
import argparse, csv, json, os, sys, time
from pathlib import Path
import numpy as np
import calibrate_suite as cs
import suite_stats as ss

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("folder", type=Path); ap.add_argument("case"); ap.add_argument("out", type=Path)
for x in ("seed", "replicas", "samples", "workers"):
    ap.add_argument("--" + x, type=int, required=True)
ap.add_argument("--fault", default="none"); ap.add_argument("--bootstrap", type=int)
a = ap.parse_args()
case = json.loads(Path(a.case).read_text())
if a.fault == "crash":
    sys.exit("simulated crash")
if a.fault == "hang":
    time.sleep(3600)
d = a.folder / case["name"]
first = 0 if a.fault == "ignore_seed" else a.seed % 100000
if a.bootstrap is None:
    V, S = cs.load_replicas(d if d.exists() else a.folder, case, range(first, first + a.replicas))
    if a.fault == "none" and S != a.samples:
        sys.exit(f"stored replicas have {S} samples, not {a.samples}")
else:
    V, S = cs.load_replicas(d if d.exists() else a.folder, case)
    n, mean = len(V), V.mean(0)
    X = (V - mean) * (n / (n - 1))**0.5
    true_mean = mean + X[np.random.default_rng(a.bootstrap).integers(0, n, n)].mean(0)
    V = true_mean + X[np.random.default_rng([a.bootstrap, a.seed]).integers(0, n, a.replicas)] * (S / a.samples)**0.5
m, e = V.mean(0), V.std(0, ddof=1) / len(V)**0.5
keys, cells = ss.expected_keys(case), case["parameters"]["cells"]
i, total = len(keys) // 2, a.replicas * a.samples
if a.fault == "nan": m[i, 3] = np.nan
if a.fault == "small_errors": e /= 3
if a.fault == "zero_errors": e[:] = 0
if a.fault == "large_errors": e *= 3
if a.fault == "mass": m[:, 0] *= 1 + 1e-5
if a.fault == "samples": total //= 2
rows = [[k[0], k[1], f"{(k[1] + 0.5) / cells:.6f}"] + [repr(float(x)) for q in range(5) for x in (m[r, q], e[r, q])] + [total]
        for r, k in enumerate(keys)]
if a.fault == "missing_row": del rows[i]
if a.fault == "duplicate_row": rows[i] = rows[i - 1]
if a.fault == "extra_cell": rows.append([rows[-1][0], cells] + rows[-1][2:])
if a.fault == "reversed_cells":
    for r in rows: r[1] = cells - 1 - r[1]
head = [c for c in ss.COLUMNS if not (a.fault == "no_error_columns" and c.endswith("_err"))]
if a.fault == "no_error_columns": rows = [[x for x, c in zip(r, ss.COLUMNS) if c in head] for r in rows]
if a.fault == "copy_reference":
    rows = list(csv.reader(open(ss.ROOT / "references" / case["name"] / "final_code.csv")))[1:]
    for r in rows: r[-1] = total
with open(a.out, "w", newline="") as fh:
    csv.writer(fh).writerows([head] + rows)
