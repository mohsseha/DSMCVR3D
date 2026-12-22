#!/usr/bin/env python3
"""Compare one result file against one reference set of a case.

  compare.py <case> <result.csv> --reference final_code | dsmc | thesis_archive
  compare.py <case> --from-replicas <folder> ...      (averages run_java_check-style replicas first)

The result file has the columns of references/<case>/final_code.csv: each quantity
followed by <quantity>_err, one standard error.

final_code      same-algorithm mode. Verdict per quantity:
                  INCONCLUSIVE  3 error bars exceed 1% of the signal somewhere
                  FAIL          a value differs by more than 1% of the signal and by more than 3 error bars
                  PASS          otherwise
dsmc            physics mode. No verdict: prints the distance from plain DSMC beside
                the distance of the final code (the baseline) from the same DSMC.
thesis_archive  record only, no verdict.
Signal = largest departure from equilibrium in the reference, over all cells and snapshots.
A quantity whose signal the reference cannot resolve to 1% (for example vertical velocity
in Couette flow) is not judged at 1%; it is reported in units of error bars.
"""
import argparse, csv, json, sys, tempfile
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
QUANT = ["density", "velocity_x", "velocity_y", "temperature", "heat_flux_y"]


def read(path):
    val, err = {}, {}
    with open(path) as fh:
        for r in csv.DictReader(fh):
            k = (r["snapshot"], int(r["cell"]))
            val[k] = [float(r[q]) for q in QUANT]
            err[k] = [float(r[q + "_err"]) if q + "_err" in r else 0.0 for q in QUANT]
    return val, err


def table(keys, d):
    return np.array([d[k] for k in keys])


def judge(N, NE, R, RE, F, FE, eq):
    """The verdict of specs/validation-spec.md section 4. Arrays are (rows, 5 quantities):
    new, reference and final-code values with their standard errors. Per quantity:
    PASS / FAIL / INCONCLUSIVE, or None where the reference cannot resolve 1% of the signal."""
    if not all(np.isfinite(a).all() for a in (N, NE, R, RE)):
        raise ValueError("NaN or infinity in a result")        # would otherwise compare as "no difference"
    signal = np.abs(F - eq).max(0)                       # same definition whichever reference is chosen
    # a quantity is judged at the 1% level only where the reference itself resolves 1% of its signal
    has_signal = 300 * np.abs(FE).max(0) <= signal
    sig = np.sqrt(NE**2 + RE**2)
    out = []
    for j, q in enumerate(QUANT):
        diff, bars = 100 * (N[:, j] - R[:, j]) / signal[j], 300 * sig[:, j] / signal[j]
        beyond = np.abs(diff) > bars
        breaks = int((beyond & (np.abs(diff) > 1)).sum())
        v = None if not has_signal[j] else "INCONCLUSIVE" if bars.max() > 1 else "FAIL" if breaks else "PASS"
        out.append({"quantity": q, "verdict": v, "diff": diff, "bars": bars, "beyond": beyond,
                    "rows_breaking_fail_rule": breaks, "sigma": sig[:, j], "signal": float(signal[j])})
    return out


def overall_verdict(verdicts):
    return "FAIL" if "FAIL" in verdicts else "INCONCLUSIVE" if "INCONCLUSIVE" in verdicts else "PASS"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("case"); ap.add_argument("result", nargs="?")
    ap.add_argument("--reference", required=True, choices=["final_code", "dsmc", "thesis_archive"])
    ap.add_argument("--from-replicas")
    a = ap.parse_args()
    d = ROOT / "references" / a.case
    case = json.loads((d / "case.json").read_text())
    p = case["parameters"]
    if a.from_replicas:
        import make_references as mr
        rows, n, _ = mr.final_code_rows(a.case, case["kind"], p["cells"], p["transient_snapshots"], a.from_replicas)
        a.result = tempfile.mktemp(suffix=".csv")
        mr.write_rows(a.result, ["snapshot", "cell", "y_over_height"] + [x for q in QUANT for x in (q, q + "_err")] + ["samples"], rows)
    new, new_err = read(a.result)
    ref, ref_err = read(d / f"{a.reference}.csv")
    keys = [k for k in ref if k in new]
    if len(keys) < len(ref):
        sys.exit(f"result covers {len(keys)} of {len(ref)} reference rows")
    N, NE, R, RE = table(keys, new), table(keys, new_err), table(keys, ref), table(keys, ref_err)
    eq = np.array([p["reference_number_density_per_m3"], 0, 0, p["reference_temperature_K"], 0])
    F, FE = (table(keys, x) for x in read(d / "final_code.csv"))
    J = judge(N, NE, R, RE, F, FE, eq)
    print(f"case {a.case}   reference: {a.reference} ({case['reference_sets'][a.reference]['method']})   rows {len(keys)}")
    if a.reference != "final_code":
        print("  note: this reference has no stored error bars; only the result's own are used")
    base = F - R if a.reference == "dsmc" else None
    hdr = f"  {'quantity':12s} {'worst %':>8s} {'rms %':>7s} {'3 bars %':>8s} {'beyond 3 bars':>13s}"
    print(hdr + (f" {'baseline worst %':>17s}" if base is not None else f" {'verdict':>13s}" if a.reference == "final_code" else ""))
    for j, (q, r) in enumerate(zip(QUANT, J)):
        if r["verdict"] is None:
            sig = r["sigma"]
            ok = sig > 1e-6 * np.median(sig)              # rows with no noise at all (the initial state) carry no test
            z = (N[ok, j] - R[ok, j]) / sig[ok]
            line = f"  {q:12s} {'(weak signal: compared in error bars)':>38s} rms {np.sqrt((z**2).mean()):4.2f}, beyond 3 bars {100*(np.abs(z)>3).mean():.1f}%"
            print(line); continue
        diff, bars = r["diff"], r["bars"]
        line = f"  {q:12s} {np.abs(diff).max():8.2f} {np.sqrt((diff**2).mean()):7.2f} {bars.max():8.2f} {100*r['beyond'].mean():12.1f}%"
        if base is not None:
            line += f" {100*np.abs(base[:, j]).max()/r['signal']:17.2f}"
        elif a.reference == "final_code":
            line += f" {r['verdict']:>13s}"
        print(line)
    if a.reference == "final_code":
        overall = overall_verdict([r["verdict"] for r in J])
        print(f"  overall: {overall}")
        sys.exit(0 if overall == "PASS" else 1)


if __name__ == "__main__":
    main()
