#!/usr/bin/env python3
"""Summarise the execution samples of the recordings made by `run_profile.py jfr`.
Usage: jfr_summary.py <recording.jfr> [...]   Prints share of samples by leaf method, by phase and by source line."""
import collections, json, subprocess, sys

PHASES = [  # first match from the top of the stack downwards
    ("adjRefPDF", "reference conversion"), ("rebuild", "grid rebuild"), ("NN", "neighbour search"),
    ("cache", "post: remove from grid"), ("update", "post: insert in grid"), ("calculatePostC", "post: new velocities"),
    ("avg", "weight average"), ("move", "move"), ("sort", "sort+moments"), ("VRmeasureAndAssign", "cell state"),
    ("makeWtSumInArrayList", "renorm"), ("summUpWeights", "renorm"), ("collideUsingKDE", "candidates and rejections"),
    ("printExecutionProgress", "progress"), ("add", "result add")]


def main():
    for f in sys.argv[1:]:
        r = subprocess.run(["jfr", "print", "--json", "--stack-depth", "12", "--events", "jdk.ExecutionSample,jdk.GarbageCollection", f],
                           capture_output=True, text=True, check=True).stdout
        ev = json.loads(r)["recording"]["events"]
        gc = [e for e in ev if e["type"] == "jdk.GarbageCollection"]
        leaf, line, phase, n = collections.Counter(), collections.Counter(), collections.Counter(), 0
        for e in ev:
            if e["type"] != "jdk.ExecutionSample" or not e["values"].get("stackTrace"): continue
            fr = [(x["method"]["type"]["name"].split("/")[-1].split(".")[-1], x["method"]["name"], x["lineNumber"]) for x in e["values"]["stackTrace"]["frames"]]
            if not any(m in ("step", "resetInitialConditions", "add") for _, m, _ in fr): continue
            n += 1
            leaf[f"{fr[0][0]}.{fr[0][1]}"] += 1
            line[" < ".join(f"{c}.{m}:{l}" for c, m, l in fr[:2])] += 1
            names = [m for _, m, _ in fr]
            phase[next((p for k, p in PHASES if k in names), "other")] += 1
        print(f"\n== {f}: {n} samples, {len(gc)} collections")
        for t, c, k in (("phase", phase, 16), ("leaf method", leaf, 14), ("leaf line < caller", line, 14)):
            print(f"  by {t}:")
            for a, b in c.most_common(k): print(f"    {100*b/n:5.1f}%  {a}")


if __name__ == "__main__":
    main()
