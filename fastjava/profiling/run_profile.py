#!/usr/bin/env python3
"""Runs behind PROFILE.md: operation counts, phase timers, distortion check, Java Flight Recorder.
One Java process at a time, 1 GB heap, normal priority. Logs go to runs/profiling/.

Usage: run_profile.py {hash|count|time|jfr|mx|pow} [case ...] [--mode vr|dsmc] [--repeats N]"""
import argparse, json, shutil, subprocess, sys
from pathlib import Path
import build

ROOT, OUT = build.ROOT, build.OUT
sys.path.insert(0, str(ROOT / "tools/validation"))
sys.dont_write_bytecode = True
import run_java_check as rj

# short name -> (reference folder, {mode: (warm-up steps, steps per block, blocks)})
CASES = {
    "kn10": ("tier1_kn10_couette_heating", {"vr": (150, 50, 8), "dsmc": (1000, 400, 8)}),
    "kn1": ("tier2_kn1_couette", {"vr": (4000, 1000, 8), "dsmc": (20000, 5000, 8)}),
    "kn0.1": ("tier2_kn0.1_couette_heating", {"vr": (40, 15, 8), "dsmc": (300, 100, 8)}),
    "transient": ("tier3_kn0.1_transient_temperature_step", {"vr": (95, 95, 1), "dsmc": (95, 95, 4)}),
}


def write_input(case, mode, work, seed=700001):
    p = json.load(open(ROOT / "references" / CASES[case][0] / "case.json"))["parameters"]
    steady = p["wall_temperature_top_K"] == p["wall_temperature_bottom_K"]
    txt = rj.input_txt(p, 2_000_000_000 if steady else None, 1000, seed)
    if steady:      # sample from step 1, so that every measured step does the sampling work a production step does
        txt = txt.replace(f"startSSSampling={p['steady_sampling_starts_at_step']}", "startSSSampling=0")
    if mode == "dsmc":
        txt = txt.replace("regularDSMC=false", "regularDSMC=true")
    shutil.rmtree(work, ignore_errors=True)
    work.mkdir(parents=True)
    (work / "input.txt").write_text(txt)
    return p


def run(case, mode, tag, classes, props=(), steps=None, jvm=()):
    work = OUT / "work" / f"{case}_{mode}_{tag}"
    write_input(case, mode, work)
    warm, block, blocks = steps or CASES[case][1][mode]
    cmd = ["java", "-Xmx1g", "-XX:+UseSerialGC", *jvm, *props, "-cp", str(classes),
           "edu.mit.husain.DSMCVR3D.BenchDriver", str(warm), str(block), str(blocks)]
    r = subprocess.run(cmd, cwd=work, capture_output=True, text=True)
    (OUT / f"{case}_{mode}_{tag}.log").write_text(" ".join(cmd) + "\n" + r.stdout + "\n--- stderr\n" + r.stderr[-3000:])
    if r.returncode:
        raise SystemExit(f"{case} {mode} {tag} failed:\n{r.stderr[-2000:]}")
    return r.stdout


def parse(out):
    d = {"phase": {}, "laps": {}, "count": {}, "block": [], "misc": []}
    for ln in out.splitlines():
        f = ln.split()
        if not f: continue
        if f[0] == "BLOCK": d["block"].append(tuple(map(int, f[1:])))
        elif f[0] == "PHASE": d["phase"][f[1]] = int(f[3]); d["laps"][f[1]] = int(f[5])
        elif f[0] == "COUNT": d["count"][f[1]] = int(f[2])
        elif f[0] == "HASH": d["hash"] = f[1]
        elif f[0] == "PROF" and f[1] == "lap_cost_ns": d["lap"] = float(f[2])
        elif f[0] == "MXB": pass
        else: d["misc"].append(ln)
    b = d["block"]
    d["psteps"] = sum(x[3] for x in b)
    d["wall_ns"] = sum(x[1] - x[0] for x in b) / d["psteps"]
    d["cpu_ns"] = sum(x[4] for x in b) / d["psteps"]
    d["cpu_min"] = min(x[4] / x[3] for x in b)
    d["steps"] = sum(x[2] for x in b)
    return d


LONG = {"kn1": (1, 4000, 30), "kn0.1": (1, 100, 16), "kn10": (1, 500, 14)}      # for the growth of the bound MX


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("what", choices=["hash", "count", "time", "jfr", "mx", "pow"]); ap.add_argument("cases", nargs="*")
    ap.add_argument("--mode", choices=["vr", "dsmc"]); ap.add_argument("--repeats", type=int, default=2)
    a = ap.parse_args()
    old, timed = build.build()
    for case in a.cases or CASES:
        for mode in [a.mode] if a.mode else ["vr", "dsmc"]:
            if a.what == "hash":
                w, b, _ = CASES[case][1][mode]
                s = (max(5, w // 20), max(5, b // 5), 1)
                h = [parse(run(case, mode, f"hash{i}", c, pr, s))["hash"] for i, (c, pr) in enumerate(
                    [(old, ()), (timed, ()), (timed, ("-Dprof.level=2",)), (timed, ("-Dprof.count=true",))])]
                print(case, mode, "identical" if len(set(h)) == 1 else "DIFFERENT", h, flush=True)
            elif a.what == "count":
                d = parse(run(case, mode, "count", timed, ("-Dprof.count=true",)))
                n, s = d["psteps"], d["steps"]
                print(case, mode, "steps", s, {k: round(v / s, 3) for k, v in d["count"].items()}, *d["misc"], sep="\n  ", flush=True)
            elif a.what == "time":
                for rep in range(a.repeats):
                    for tag, c, lv in [("old", old, None), ("L1", timed, 1), ("L2", timed, 2)]:
                        d = parse(run(case, mode, f"{tag}_r{rep}", c, (f"-Dprof.level={lv}",) if lv else ()))
                        print(f"{case} {mode} {tag} r{rep} wall {d['wall_ns']:.1f} cpu {d['cpu_ns']:.1f} best-block {d['cpu_min']:.1f} ns/particle/step",
                              {k: round(v / d["psteps"], 2) for k, v in d["phase"].items() if v}, "lap", d.get("lap"),
                              [m for m in d["misc"] if "gc" in m], flush=True)
            elif a.what == "mx":
                if mode == "vr" and case in LONG:
                    out = run(case, mode, "mxgrowth", old, (), LONG[case])
                    print(case, "steps per block", LONG[case][1], "mean MX / most probable speed:",
                          [l.split()[2] for l in out.splitlines() if l.startswith("MXB")], flush=True)
            elif a.what == "pow":
                for tag, c in (("old", old), ("powcache", OUT / "classes_powcache")):
                    d = parse(run(case, mode, "pc_" + tag, c))
                    print(f"{case} {mode} {tag} cpu {d['cpu_ns']:.1f} hash {d['hash']}", flush=True)
            else:
                rec = OUT / f"{case}_{mode}.jfr"
                rec.unlink(missing_ok=True)
                w, b, nb = CASES[case][1][mode]
                d = parse(run(case, mode, "jfr", old, (), (w, b, nb if case == "transient" else nb * 3),
                              ("-XX:+UnlockDiagnosticVMOptions", "-XX:+DebugNonSafepoints",
                               f"-XX:StartFlightRecording=filename={rec},settings=profile")))
                print(case, mode, f"jfr cpu {d['cpu_ns']:.1f}", flush=True)


if __name__ == "__main__":
    main()
