#!/usr/bin/env python3
"""run-case, but killed again and again at random moments (kill -9) and continued with --resume. Same options, and it must give the same result to the last bit.

  interrupted.py <options of run-case>

Can stand in for run-case, for example: run_suite.py quick --code "python3 fastjava/tools/interrupted.py".
OPPOSITE=1 in the environment: steady flows start from the opposite of what the walls want, not from equilibrium; the steady state must be the same.
KILLS=n in the environment sets how often (default 6); a run that is over sooner is killed less often."""
import json, math, os, random, re, subprocess, sys, threading, time
from pathlib import Path

RUN = Path(__file__).resolve().parents[1] / "run-case"


def output(args):
    """the output file among the arguments: the second one that is neither an option nor its value"""
    files, i = [], 0
    while i < len(args):
        if args[i] in ("--skip-diverged", "--resume"):
            i += 1
        elif args[i].startswith("--"):
            i += 2
        else:
            files.append(args[i]); i += 1
    return files[1]


def goes_on(text):
    """replicas that were continued, not started again"""
    return sum(not m.endswith("ensemble 0, step 0") for m in re.findall(r"goes on at .*", text))


def interrupted(args, kills=6, seed=0, save_ms=150, wait=(0.01, 1.5)):
    """Each part is killed some time (between the two in wait, in seconds, short ones more often) after its first save; one in four at any time, also before it.
    Returns (exit code, number of kills, number of replicas that went on in the middle, what the last part has printed)"""
    r = random.Random(seed)
    saved = Path(output(args) + ".saved")
    env = {**os.environ, "FASTVR_JAVA_OPTS": f"-Dfastvr.saveMillis={save_ms}"}
    done = middle = 0
    while True:
        # other numbers of threads after an interruption must not matter either
        more = (["--resume"] if saved.exists() else []) + (["--workers", str(r.randint(1, 8))] if done and r.random() < 0.5 else [])
        before = saved.stat().st_mtime_ns if saved.exists() else 0
        p = subprocess.Popen([str(RUN)] + list(args) + more, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        text = []
        reader = threading.Thread(target=lambda: text.extend(p.stdout)); reader.start()
        if done < kills:
            if r.random() < 0.75:
                while p.poll() is None and not (saved.exists() and mtime(saved) != before):
                    time.sleep(0.01)
            try:
                p.wait(math.exp(r.uniform(*map(math.log, wait))))
            except subprocess.TimeoutExpired:
                pass
        killed = done < kills and p.poll() is None
        if killed:
            p.kill()
        p.wait(); reader.join()
        text = "".join(text)
        middle += goes_on(text)
        if not killed or p.returncode >= 0:                                 # it may have ended by itself just before
            return p.returncode, done, middle, text
        done += 1


def mtime(f):
    try:
        return f.stat().st_mtime_ns
    except FileNotFoundError:                                               # just ended, and has deleted it
        return 0


if __name__ == "__main__":
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    args = sys.argv[1:]
    if os.environ.get("OPPOSITE"):
        i = next(i for i, x in enumerate(args) if x.endswith("case.json"))
        c = json.loads(Path(args[i]).read_text()); p = c["parameters"]; k = p["cells"]
        assert c["kind"] == "steady"
        y = [2 * (j + 0.5) / k - 1 for j in range(k)]
        T, dT = p["reference_temperature_K"], (p["wall_temperature_top_K"] - p["wall_temperature_bottom_K"]) / 2
        p["initial_state"] = {"velocity_x_over_most_probable_speed": [-p["wall_speed_over_most_probable_speed"] * x for x in y], "temperature_K": [T - dT * x for x in y]}
        args[i] = output(args) + ".opposite.json"
        Path(args[i]).write_text(json.dumps(c))
    code, n, middle, text = interrupted(args, int(os.environ.get("KILLS", 6)), seed=sum(map(ord, " ".join(sys.argv[1:]))), save_ms=2000, wait=(0.1, 60))
    print("\n".join(l for l in text.splitlines() if " saved to " not in l and " goes on at " not in l) + f"\nkilled {n} times, {middle} replicas continued in the middle")
    sys.exit(code)
