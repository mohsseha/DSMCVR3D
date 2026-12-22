#!/usr/bin/env python3
"""Replays the real old code: is OldRules.java, against which the tests check the fast engines, the same thing?

  replay_old_code.py [--dsmc] [case[:particles per cell[:neighbours[:steps]]] ...]

Runs the unchanged edu/ (with the same one-line fix as the reference runs) for some steps, records all random
numbers it draws, gives them to OldRules and compares every particle after every step. Default: all four cases with
their own settings and a few others at Kn 1; takes some minutes. random_settings.py does the same at random settings."""
import argparse, json, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
HERE = Path(__file__).resolve().parents[1]
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "tools/validation"))
import run_java_check as rj

K1, K01, K10, TR = "tier2_kn1_couette", "tier2_kn0.1_couette_heating", "tier1_kn10_couette_heating", "tier3_kn0.1_transient_temperature_step"
DEFAULT = [f"{K10}:0:0:60", f"{K1}:0:0:4000", f"{K01}:0:0:40", f"{TR}:0:0:12", f"{K1}:100:2:4000", f"{K1}:400:40:500", f"{K1}:1600:3:400"]


def build_probe(out):
    """Compiles a copy of the old code, and the program that replays it, into out. Returns the class path."""
    out.mkdir(parents=True, exist_ok=True)
    rj.OUT = out
    old = rj.build()
    subprocess.run(["javac", "-nowarn", "-Xlint:-options", "--add-modules", "jdk.incubator.vector", "-cp", f"{old}:{HERE}/src:{HERE}/test", "-d", str(out / "probe")]
                   + [str(f) for f in (HERE / "replay").rglob("*.java")], check=True, stderr=subprocess.DEVNULL)
    return f"{out}/probe:{old}"


def replay(classes, case, file, steps, seed, dsmc=False):
    """Replays one case; file.json and file.txt are its input files. Returns the finished process."""
    file.with_suffix(".json").write_text(json.dumps(case))
    text = rj.input_txt(case["parameters"], None if case["kind"] != "steady" else 1000, 1, seed)
    file.with_suffix(".txt").write_text(text.replace("regularDSMC=false", f"regularDSMC={str(dsmc).lower()}"))
    return subprocess.run(["java", "-Xmx700m", "-XX:+UseSerialGC", "--add-modules", "jdk.incubator.vector", "-cp", classes, "fastvr.ReplayOld",
                           str(file.with_suffix(".json")), str(file.with_suffix(".txt")), str(steps)], capture_output=True, text=True)


def last_words(r):
    return "\n".join(l for l in r.stderr.splitlines() if not l.lower().startswith(("debug", "warning")))[-1500:]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("what", nargs="*", default=DEFAULT)
    ap.add_argument("--dsmc", action="store_true"); ap.add_argument("--workers", type=int, default=4)
    a = ap.parse_args()
    out = ROOT / "runs/fastjava/replay"
    classes = build_probe(out)

    def one(job):
        i, (name, pk, nb, steps) = job
        c = json.loads((ROOT / "references" / name / "case.json").read_text())
        p = c["parameters"]
        if pk: p["particles_per_cell"] = pk
        if nb: p["neighbours_per_kernel"] = nb
        r = replay(classes, c, out / f"{name.replace('.', '')}_{i}", steps, 4711 + i, a.dsmc)
        err = "" if r.returncode == 0 else "FAILED\n" + last_words(r)
        print(f"{name}, {p['particles_per_cell']} per cell, {p['neighbours_per_kernel']} neighbours{', plain DSMC' if a.dsmc else ''}\n{r.stdout.rstrip()}\n{err}", flush=True)
        return r.returncode
    jobs = []
    for w in a.what:
        x = w.split(":") + ["0", "0", "0"]
        jobs.append((x[0], int(x[1]), int(x[2]), int(x[3]) or 100))
    with ThreadPoolExecutor(a.workers) as ex:
        bad = sum(1 for c in ex.map(one, enumerate(jobs)) if c)
    print("all the same" if not bad else f"{bad} FAILED")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
