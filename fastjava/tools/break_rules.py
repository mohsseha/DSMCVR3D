#!/usr/bin/env python3
"""Would the exact tests notice a mistake? Breaks one rule of the fast code at a time, in a copy, and runs test.sh on it.

  break_rules.py [--workers W] [NUMBER ...]      all, or only the breakages with these numbers

Every broken version must fail. One that passes shows a gap in the tests. Exit code 0: all noticed; 1: some not; 4: error."""
import argparse, shutil, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
# what is broken; file in src/fastvr; text; what it becomes
BREAK = [
    ("collision bound raised to 1.11 instead of 1.1 times", "Collider", "mx=1.1*seen", "mx=1.11*seen"),
    ("fraction of a candidate not carried over", "Collider", "r.carry[k]=exact-cand;", "r.carry[k]=0;"),
    ("pair that raised the bound can be dropped", "Collider", "if (cand<=c) cand=c+1;", ""),
    ("0.1% more collision candidates", "Replica", "candFactor=c.candidateFactor()", "candFactor=1.001*c.candidateFactor()"),
    ("averaging ball 0.1% larger", "Replica", "eps=c.eps()", "eps=1.001*c.eps()"),
    ("flight 1e-9 too long", "Replica", "dt=c.dt()", "dt=(1+1e-9)*c.dt()"),
    ("wall temperatures swapped", "Replica", "thTop=c.tTop/c.tRef;thBot=c.tBot/c.tRef;", "thTop=c.tBot/c.tRef;thBot=c.tTop/c.tRef;"),
    ("local temperature without the mean velocity along the wall", "Replica", "u2=ux*ux+uy*uy+uz*uz;", "u2=uy*uy+uz*uz;"),
    ("local density not used", "Replica", "Math.log(nh/(t*Math.sqrt(t)))", "Math.log(1/(t*Math.sqrt(t)))"),
    ("sum of the weights not restored after collisions", "Sim", "return sum/now;", "return 1;"),
    ("sum of the weights not restored after collisions, scan and ordered", "Sim", "return a*sum/now;", "return a;"),
    ("sum of the weights from its change even if hardly anything is left of it", "Sim", "if (!(now>0.5*sum&&a*collider.largest<sum&&collider.cand<=2*n)) {", "if (false) {"),
    ("weights not rescaled at the walls", "Sim", "final double f=in/out;", "final double f=1;"),
    ("particles that cross the whole channel lose the rest of their flight", "Sim",
     "wall(K+1,SHIFT+K,-1,wallSpeed,thTop,to);\n\t\t}", "wall(K+1,SHIFT+K,-1,wallSpeed,thTop,to);\n\t\t\tend2[K]=start(K);\n\t\t}"),
    ("both weights from the ball of the first particle, grid", "GridCollider", "Passes.ballMean(P,table,(int)key[b],around,PZ,eps2,pb,blocks)",
     "Passes.ballMean(P,table,(int)key[a],around,PZ,eps2,pa,blocks)"),
    ("weights above the bound not noticed, grid", "GridCollider", "if (Math.max(P[pa],P[pb])*prob[c-c0]>1) break;", ""),
    ("both weights from the ball of the first particle, scan", "ScanCollider", "Passes.scanMean(cx,cy,cz,om,lo,n,b,eps2)", "Passes.scanMean(cx,cy,cz,om,lo,n,a,eps2)"),
    ("both weights from the ball of the first particle, ordered", "OrderedCollider", "mean(k,pa)*mean(k,pb)", "mean(k,pa)*mean(k,pa)"),
    ("particles that collided in this step missing in the ball, ordered", "OrderedCollider", "if (!seen) hit[m++]=q;", ""),
    ("rejection uses the particle's own weight, grid", "Passes", "fa=Math.fma(wb,p,1),fb=Math.fma(wa,p,1),f=1/(1+p);", "fa=Math.fma(wa,p,1),fb=Math.fma(wb,p,1),f=1/(1+p);"),
    ("weights at a wall as if it had the reference temperature", "Passes", "A=DoubleVector.broadcast(D,1-th)", "A=DoubleVector.broadcast(D,0)"),
    ("exp wrong by 1e-7", "FastMath", "p=p.fma(r,c(C3));p=p.fma(r,c(0.5));p=p.fma(r,c(1.0));p=p.fma(r,c(1.0));", "p=p.fma(r,c(C3));p=p.fma(r,c(0.5));p=p.fma(r,c(1.0));p=p.fma(r,c(1.0000001));"),
    ("heat flux without the work term", "Output", "-2*ux*dxy", ""),
    ("temperature output without the mean velocity", "Output", "/n-2/3.*(ux*ux+uy*uy+uz*uz)", "/n"),
    ("time step 1e-6 too long in the parameters", "CaseFile", "return relDt/CBAR*kn*cells;", "return 1.000001*relDt/CBAR*kn*cells;"),
    ("neighbours: constant 0.27 instead of 0.26", "CaseFile", "0.26*perCell", "0.27*perCell"),
    ("random directions left over from the replica before", "Collider", "void reset() {dir=DIRS;}", "void reset() {}"),
    ("bound MX kept from the replica before", "Replica", "Arrays.fill(mx,6.0);", "if (mx[0]==0) Arrays.fill(mx,6.0);"),
    ("wall with 1% too little speed, plain mode", "PlainSim", "wall(K+1,SHIFT+K,-1,wallSpeed,thTop);", "wall(K+1,SHIFT+K,-1,0.99*wallSpeed,thTop);"),
    ("saved run without the bound MX", "Replica", "io.a(mx,0,K);", ""),
    ("saved run without the fractions of candidates", "Replica", "io.a(carry,0,K);", ""),
    ("saved run without the sum of the weights", "Replica", "sumW=io.d(sumW);", "io.d(sumW);sumW=K*(double)N0;"),
    ("saved run without the random numbers not used yet", "Rng", "io.a(buf,pos,N);", ""),
    ("saved run without the directions not used yet", "Collider", "io.a(ex,dir,DIRS);io.a(ey,dir,DIRS);", "io.a(ex,dir,DIRS);"),
    ("saved run without the order of the particles, ordered", "OrderedCollider", "io.a(seg,0,seg.length);", ""),
    ("saved run without the samples so far", "RunCase", "io.a(sums,0,sums.length);", ""),
    ("saved replica read but thrown away", "Saver", "state.state(new Io(new BufferedInputStream(part(w),1<<16)));", "if (w!=null) return false;"),
    ("start: weights without the density of the cell", "InitialState", "f=T*Math.sqrt(T)/n[k];", "f=T*Math.sqrt(T);"),
    ("start: weights of two streams from one of them", "InitialState", "Math.exp(-rest-up*up/T)+Math.exp(-rest-down*down/T)", "2*Math.exp(-rest-up*up/T)"),
    ("start: temperature of a cell 0.5% too high", "InitialState", "s=Math.sqrt(0.5*t[k])", "s=Math.sqrt(0.5025*t[k])"),
]


def attempt(job):
    number, (what, file, old, new), tmp = job
    d = tmp / str(number)
    shutil.copytree(HERE, d, ignore=shutil.ignore_patterns("build", "build.new"))
    if file:
        f = d / f"src/fastvr/{file}.java"
        s = f.read_text()
        if s.count(old) != 1:
            return number, what, None, f"text to break found {s.count(old)} times in {file}.java"
        f.write_text(s.replace(old, new))
    b = subprocess.run([d / "build.sh"], capture_output=True, text=True)
    if b.returncode:
        return number, what, None, "does not compile: " + (b.stdout + b.stderr)[-300:]
    try:
        t = subprocess.run([d / "test.sh"], capture_output=True, text=True, timeout=1800)
    except subprocess.TimeoutExpired:
        return number, what, False, "hangs"
    lines = (t.stdout + t.stderr).splitlines()
    first = next((x for x in lines if x.startswith("FAIL") or "Exception" in x), "")
    shutil.rmtree(d)
    return number, what, t.returncode == 0, " ".join(first.split())[:110]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--workers", type=int, default=3); ap.add_argument("numbers", type=int, nargs="*")
    a = ap.parse_args()
    missed = errors = 0
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        number, _, passed, how = attempt((0, ("nothing", None, "", ""), tmp))
        if not passed:
            print("the code as it is does not pass its own tests: " + how, file=sys.stderr); sys.exit(4)
        jobs = [(i, x, tmp) for i, x in enumerate(BREAK, 1) if not a.numbers or i in a.numbers]
        with ThreadPoolExecutor(a.workers) as ex:
            for number, what, passed, how in ex.map(attempt, jobs):
                print(f"{number:3d} {'ERROR  ' if passed is None else 'MISSED ' if passed else 'noticed'} {what:72s} {how}", flush=True)
                errors += passed is None; missed += passed is True
    print(f"\n{len(jobs)} breakages: {len(jobs) - missed - errors} noticed, {missed} MISSED, {errors} errors")
    sys.exit(4 if errors else 1 if missed else 0)


if __name__ == "__main__":
    main()
