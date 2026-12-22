#!/usr/bin/env python3
"""Compare the replica runs in runs/java_check/ against references/.

Error bars come from the scatter between replicas. The reference's own error
bar is the replica scatter scaled by sample count (ensembles or steps).
Signal = largest departure from equilibrium over all cells (and snapshots).
"""
import csv, gzip, json, sys
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
RUNS = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "runs/java_check"
QUANT = ["density", "velocity_x", "velocity_y", "temperature", "heat_flux_y"]
COL = {"density": 1, "velocity_x": 2, "velocity_y": 3, "temperature": 4, "heat_flux_y": 5}


def load_replica(path, steady):
    rows, n = {}, {}
    with gzip.open(path, "rt") as fh:
        for line in fh:
            f = line.split()
            if not f or f[0] in ("#", "P"):
                continue
            if steady != (f[0] == "SS"):
                continue
            key = ("steady" if steady else int(f[0][1:]), int(f[1]))
            rows[key] = [float(x) for x in f[2:7]]
            n[key] = float(f[-1])
    return rows, n


def main():
    for d in sorted((ROOT / "references").iterdir()):
        case = json.loads((d / "case.json").read_text())
        steady = case["kind"] == "steady"
        ref, refn = {}, {}
        with open(d / "thesis_archive.csv") as fh:
            for r in csv.DictReader(fh):
                key = ("steady" if steady else int(r["snapshot"]), int(r["cell"]))
                ref[key] = [float(r[q]) for q in QUANT]
                refn[key] = float(r["samples"])
        files = sorted((RUNS / d.name).glob("*.txt.gz"))
        if not files:
            continue
        reps = [load_replica(f, steady) for f in files]
        keys = sorted(k for k in ref if all(k in r[0] for r in reps))
        A = np.array([[r[0][k] for k in keys] for r in reps])      # replica, row, quantity
        N = np.array([[r[1][k] for k in keys] for r in reps])
        R = np.array([ref[k] for k in keys])
        Rn = np.array([refn[k] for k in keys])
        nrep = len(reps)
        mean, sd = A.mean(0), A.std(0, ddof=1)
        se_new = sd / np.sqrt(nrep)
        se_ref = sd * np.sqrt(N.mean(0) / Rn)[:, None]
        sig = np.sqrt(se_new**2 + se_ref**2)
        p = case["parameters"]
        eq = np.array([p["reference_number_density_per_m3"], 0, 0, p["reference_temperature_K"], 0])
        print(f"\n{d.name}: {nrep} replicas, {len(keys)} rows, "
              f"new samples/row {N.sum(0).mean():.0f}, reference {Rn.mean():.0f}")
        print(f"  {'quantity':12s} {'signal':>10s} {'maxdiff%':>9s} {'rmsdiff%':>9s} {'3sig%':>7s} "
              f"{'meanz':>6s} {'rmsz':>5s} {'|z|>3':>6s}")
        for j, q in enumerate(QUANT):
            signal = np.abs(R[:, j] - eq[j]).max()
            diff = mean[:, j] - R[:, j]
            ok = sig[:, j] > 1e-9 * max(signal, 1e-300)                     # rows identical in every replica carry no noise
            z = diff[ok] / sig[ok, j]
            scale = signal if signal > 0 else np.nan
            print(f"  {q:12s} {signal:10.3g} {100*np.abs(diff).max()/scale:9.2f} "
                  f"{100*np.sqrt((diff**2).mean())/scale:9.2f} {100*3*sig[:, j].max()/scale:7.2f} "
                  f"{z.mean():6.2f} {np.sqrt((z**2).mean()):5.2f} {100*(np.abs(z) > 3).mean():5.1f}%")


if __name__ == "__main__":
    main()
