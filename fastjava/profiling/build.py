#!/usr/bin/env python3
"""Build the two copies of the old code used for profiling (edu/ is only read).

  runs/profiling/classes_old    old code + the velocity integer-division fix + BenchDriver
  runs/profiling/classes_timed  the same, plus the phase timers and counters inserted below
  runs/profiling/classes_powcache  old code with x^1.5 remembered instead of recomputed in nfmb (same bits, used
                                as proof of where the time goes)

The instrumented source is written to fastjava/profiling/src_timed/ so it can be
read and diffed. Timers and counters are off unless -Dprof.level / -Dprof.count
are given; the flags are static finals, so the JIT removes the dead branches.
Usage: python3 fastjava/profiling/build.py [--force]"""
import shutil, subprocess, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SRC = ROOT                                  # holds edu/, the original code
OUT = ROOT / "runs/profiling"
PKG = "edu/mit/husain/DSMCVR3D"
BUG, FIX = "(Eq.Nsamples/Eq.Nsteps)", "((double)Eq.Nsamples/Eq.Nsteps)"   # as in tools/validation/run_java_check.py

# file -> list of (old text, new text); every old text must occur exactly once
PATCH = {
    "Gas.java": [
        ("\t\tif(!params.homolleIC)move();\n\t\tcollide();",
         "\t\tif(!params.homolleIC)move();\n\t\tcollide();if(Prof.COUNT)Prof.endStep(this);"),
        ("\t\tsort();\n\t\tif(cellState==null)", "\t\tsort();\n\t\tlong t0=Prof.now();\n\t\tif(cellState==null)"),
        ("\t\t\t\t\t\tcell.collideUsingKDE(); \n\t\t\t\t\t}else{//VRDSMC:",
         "\t\t\t\t\t\tcell.collideUsingKDE(); t0=Prof.now();\n\t\t\t\t\t}else{//VRDSMC:"),
        ("cellState.VRmeasureAndAssign(cell);cell.adjRefPDF(refState,cellState,this);",
         "cellState.VRmeasureAndAssign(cell);t0=Prof.lap(Prof.STATE,t0);cell.adjRefPDF(refState,cellState,this);Prof.lap(Prof.REF_FWD,t0);"
         "if(Prof.COUNT)Prof.countRef(cell,this);"),
        ("\t\t\t\t\t\tcell.collideUsingKDE(); \n\t\t\t\t\t\tcell.adjRefPDF(cellState,refState,this);",
         "\t\t\t\t\t\tcell.collideUsingKDE(); \n\t\t\t\t\t\tt0=Prof.now();cell.adjRefPDF(cellState,refState,this);t0=Prof.lap(Prof.REF_BACK,t0);"),
        ("\t\t\t\t\t\tmakeWtSumInArrayList(cell.pkPtrs,WCellInit);",
         "\t\t\t\t\t\tmakeWtSumInArrayList(cell.pkPtrs,WCellInit);t0=Prof.lap(Prof.RENORM,t0);"),
        ("\tprivate void sort() {\n", "\tprivate void sort() {\n\t\tlong t0=Prof.now();\n"),
        ("\t\tfor(int ic=0;ic<x.length;ic++){\n\t\t\tSigmaW",
         "\t\tt0=Prof.lap(Prof.CELL_RESET,t0);\n\t\tfor(int ic=0;ic<x.length;ic++){\n\t\t\tSigmaW"),
        ("\t\t\tif(params.regularDSMC)w[ic]=1.0;\n\t\t}\n", "\t\t\tif(params.regularDSMC)w[ic]=1.0;\n\t\t}\n\t\tProf.lap(Prof.SORT,t0);\n"),
        ("\tfinal private void move() {\n", "\tfinal private void move() {\n\t\tlong t0=Prof.now();\n"),
        ("\t\t\tstep(pk, params.dt);\n\t\t}\n", "\t\t\tstep(pk, params.dt);\n\t\t}\n\t\tt0=Prof.lap(Prof.MOVE,t0);\n"),
        ("makeWtSumInArrayList(bottomPks,SigmaWinBottom);\n\t\t}\n",
         "makeWtSumInArrayList(bottomPks,SigmaWinBottom);\n\t\t}\n\t\tProf.lap(Prof.WALL_RENORM,t0);\n"),
        ("\t\t\t\tcy = -mpvTop * nextBiased();", "\t\t\t\tif(Prof.COUNT)Prof.wallHits++;\n\t\t\t\tcy = -mpvTop * nextBiased();"),
        ("\t\t\t\tcy = mpvBottom * nextBiased();", "\t\t\t\tif(Prof.COUNT)Prof.wallHits++;\n\t\t\t\tcy = mpvBottom * nextBiased();"),
    ],
    "Cell.java": [
        ("\t\tif(!pars.regularDSMC)NNEngine.rebuild(pkPtrs);\n",
         "\t\tlong t0=Prof.now();\n\t\tif(!pars.regularDSMC)NNEngine.rebuild(pkPtrs);\n\t\tt0=Prof.lap(Prof.GRID,t0);\n"),
        ("\t\tfor (int ic = 0; ic < candidates; ic++) {\n",
         "\t\tfor (int ic = 0; ic < candidates; ic++) {\n\t\t\tif(Prof.COUNT)Prof.candidates++;\n"),
        ("\t\t\t\tMX=1.1*mxwt*vij;", "\t\t\t\tif(Prof.COUNT)Prof.mxGrowths++;\n\t\t\t\tMX=1.1*mxwt*vij;"),
        ("\t\t\t\tfinal double whatA=wKDE(offA,eps),whatB=wKDE(offB,eps);\n",
         "\t\t\t\tif(Prof.COUNT){Prof.collisions++;Prof.touchCand(gA);Prof.touchCand(gB);}\n\t\t\t\tfinal double whatA=wKDE(offA,eps),whatB=wKDE(offB,eps);\n\t\t\t\tfinal long t1=Prof.now2();\n"),
        ("\t\t\t\tw[gA]=(w[gB]=(whatA*whatB));\n", "\t\t\t\tw[gA]=(w[gB]=(whatA*whatB));Prof.lap2(Prof.POST,t1);\n"),
        ("\t\t\t}else{//we have to adjust", "\t\t\t\tif(Prof.COUNT)Prof.noteWeight(w[gA]);\n\t\t\t}else{//we have to adjust"),
        ("\t\t\t\tfinal double PeqB=w[gA]*vij/MX;\n",
         "\t\t\t\tfinal double PeqB=w[gA]*vij/MX;\n\t\t\t\tif(Prof.COUNT){Prof.touchCand(gA);Prof.touchCand(gB);if(gA==gB)Prof.selfPairs++;}\n"),
        ("\t\t}//went through all collisions in this cell\n", "\t\t}//went through all collisions in this cell\n\t\tProf.lap(Prof.LOOP,t0);\n"),
        ("\t\tfinal ArrayListInt nnList=NNEngine.NN(offj,eps);\n",
         "\t\tlong t0=Prof.now2();\n\t\tfinal ArrayListInt nnList=NNEngine.NN(offj,eps);\n\t\tt0=Prof.lap2(Prof.NN,t0);\n"
         "\t\tif(Prof.COUNT){Prof.searches++;Prof.neighbours+=nnList.length;for(int q=0;q<nnList.length;q++)Prof.touch(nnList.get(q));}\n"),
        ("\t\treturn avg(w,nnList);\n", "\t\tfinal double ans=avg(w,nnList);Prof.lap2(Prof.AVG,t0);return ans;\n"),
    ],
    "GaussianNNEngine.java": [
        ("\t\t\t\t\tArrayListInt cell=mesh[i][j][k];\n\t\t\t\t\tif(cell!=null){\n",
         "\t\t\t\t\tArrayListInt cell=mesh[i][j][k];\n\t\t\t\t\tif(Prof.COUNT){Prof.gridCells++;if(cell!=null)Prof.tests+=cell.length;}\n\t\t\t\t\tif(cell!=null){\n"),
        ("\t\tArrayListInt cell=mesh[i][j][k];\n\t\treturn cell.dropValue(pk);",
         "\t\tArrayListInt cell=mesh[i][j][k];\n\t\tif(Prof.COUNT){Prof.drops++;Prof.dropScan+=cell.length;}\n\t\treturn cell.dropValue(pk);"),
    ],
    "ArrayListInt.java": [
        ("        System.gc();", "        Prof.gcCalls++;final long t0=System.nanoTime();\n        System.gc();Prof.gcNanos+=System.nanoTime()-t0;"),
    ],
}


POWCACHE = [
    ("(1.2376694183279517e33*pow(mass,1.5)*n0)/", "(1.2376694183279517e33*p15(mass)*n0)/"),
    ("*pow(T0,1.5));", "*p15(T0));"),
    ("\tfinal static double nfmb(", """\tprivate static double k0,v0,k1,v1,k2,v2;private static int slot;
\tprivate static double p15(double x){
\t\tif(x==k0)return v0;if(x==k1)return v1;if(x==k2)return v2;
\t\tfinal double v=pow(x,1.5);
\t\tif(slot==0){k0=x;v0=v;}else if(slot==1){k1=x;v1=v;}else{k2=x;v2=v;}
\t\tslot=(slot+1)%3;return v;}
\tfinal static double nfmb("""),
]


def javac(files, out, extra=()):
    shutil.rmtree(out, ignore_errors=True)
    subprocess.run(["javac", "-nowarn", "-encoding", "ISO-8859-1", *extra, "-d", str(out), *map(str, files)], check=True)


def build(force=False):
    old, timed = OUT / "classes_old", OUT / "classes_timed"
    if old.exists() and timed.exists() and not force:
        return old, timed
    OUT.mkdir(parents=True, exist_ok=True)
    enc = dict(encoding="ISO-8859-1", newline="")
    srcs = {f.name: f.read_text(encoding="ISO-8859-1") for f in sorted((SRC / PKG).glob("*.java"))}
    assert BUG in srcs["Cell.java"]
    srcs["Cell.java"] = srcs["Cell.java"].replace(BUG, FIX)
    bench = list((HERE / "bench").rglob("*.java"))

    d = OUT / "src_old" / PKG
    d.mkdir(parents=True, exist_ok=True)
    for n, t in srcs.items():
        (d / n).write_text(t, **enc)
    javac(list(d.glob("*.java")) + [b for b in bench if b.name == "BenchDriver.java"], old)

    d = HERE / "src_timed" / PKG
    d.mkdir(parents=True, exist_ok=True)
    for n, t in srcs.items():
        crlf = "\r\n" in t
        t = t.replace("\r\n", "\n")
        for a, b in PATCH.get(n, []):
            assert t.count(a) == 1, f"{n}: {t.count(a)} matches for {a!r}"
            t = t.replace(a, b)
        (d / n).write_text(t.replace("\n", "\r\n") if crlf else t, **enc)
    javac(list(d.glob("*.java")) + bench, timed)

    d = OUT / "src_powcache" / PKG
    d.mkdir(parents=True, exist_ok=True)
    for n, t in srcs.items():
        t = t.replace("\r\n", "\n")
        for a, b in POWCACHE if n == "myUtils.java" else []:
            assert t.count(a) == 1, a
            t = t.replace(a, b)
        (d / n).write_text(t, **enc)
    javac(list(d.glob("*.java")) + [b for b in bench if b.name == "BenchDriver.java"], OUT / "classes_powcache")
    return old, timed


if __name__ == "__main__":
    print(*build("--force" in sys.argv), sep="\n")
