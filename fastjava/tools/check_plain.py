#!/usr/bin/env python3
"""Validation of the plain DSMC mode, which run_suite.py cannot judge (its reference is the variance-reduced final code).

  check_plain.py <case> <result.csv>                       against the archived plain DSMC run (references/<case>/dsmc.csv)
  check_plain.py <case> <result.csv> --old <folder>        against replicas of the old code in plain mode
                                                           (run_java_check format, e.g. runs/variants/kn1_dsmc_n100)

Signal is defined as in compare.py: largest departure from equilibrium in final_code.csv. Per quantity: the worst
difference and three error bars in % of signal, and the differences in error bars (rms, worst, and a chi-square test on
smooth profiles). The archived run has no error bars; they are estimated from those of the new result, scaled with the
number of particle samples (both codes have the same noise per sample if they are the same method)."""
import argparse, csv, gzip, json, sys
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tools/validation"))
from compare import QUANT, read, table

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("case"); ap.add_argument("result"); ap.add_argument("--old", type=Path)
a = ap.parse_args()
d = ROOT / "references" / a.case
case = json.loads((d / "case.json").read_text()); p = case["parameters"]
new, new_err = read(a.result)
F, FE = read(d / "final_code.csv")
keys = [k for k in F if k in new]
N, NE = table(keys, new), table(keys, new_err)
samples = float(next(csv.DictReader(open(a.result)))["samples"])
eq = np.array([p["reference_number_density_per_m3"], 0, 0, p["reference_temperature_K"], 0])
signal = np.abs(table(keys, F) - eq).max(0)
judged = 300 * np.abs(table(keys, FE)).max(0) <= signal
if a.old:
    rep = []
    for f in sorted(Path(a.old).rglob("*.txt.gz")):
        rows = {}
        for line in gzip.open(f, "rt"):
            w = line.split()
            if w and (w[0] == "SS" or w[0][0] == "T" and w[0][1:].isdigit()):
                rows[("steady" if w[0] == "SS" else w[0][1:], int(w[1]))] = [float(x) for x in w[7:12]]   # rhoNE uxne uyne Tne qyne
        rep.append([rows[k] for k in keys])
    X = np.array(rep); R, RE = X.mean(0), X.std(0, ddof=1) / len(X)**0.5
    what = f"old code, plain mode, {len(X)} replicas"
else:
    ref, _ = read(d / "dsmc.csv")
    R = table(keys, ref)
    rs = float(next(csv.DictReader(open(d / "dsmc.csv")))["samples"])
    npart = case["reference_sets"]["dsmc"]["particles_per_cell"]
    RE = NE * (samples * p["particles_per_cell"] / (rs * npart))**0.5
    what = f"archived plain DSMC, {rs:.3g} samples of {npart} particles per cell"
print(f"{a.case}: new plain mode, {samples:.3g} samples of {p['particles_per_cell']} particles per cell, against {what}")
print(f"  {'quantity':12s} {'worst %':>8s} {'3 bars %':>9s} {'rms/bar':>8s} {'worst/bar':>9s} {'beyond 3 bars':>14s}")
S = np.sqrt(NE**2 + RE**2)
for j, q in enumerate(QUANT):
    ok = S[:, j] > 1e-6 * np.median(S[:, j])
    z = (N[ok, j] - R[ok, j]) / S[ok, j]
    pc = 100 * np.abs(N[:, j] - R[:, j]).max() / signal[j]; bars = 300 * S[:, j].max() / signal[j]
    print(f"  {q:12s} " + (f"{pc:8.2f} {bars:9.2f}" if judged[j] else f"{'(weak signal)':>18s}") + f" {np.sqrt((z**2).mean()):8.2f} {np.abs(z).max():9.2f} {100 * (np.abs(z) > 3).mean():13.1f}%")
