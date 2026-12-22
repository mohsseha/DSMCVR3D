#!/usr/bin/env python3
"""Phase shares and unit costs of PROFILE.md from the logs of `run_profile.py time` and `count`.
Phase times are wall clock; they are scaled by CPU time / wall time of the same run, because the machine was shared."""
import sys,glob
sys.dont_write_bytecode=True
import run_profile as rp
O=rp.OUT
def cnt(c,m):
    d=rp.parse((O/f"{c}_{m}_count.log").read_text()); return {k:v/d["steps"] for k,v in d["count"].items()},d
for m in("vr","dsmc"):
    for c in rp.CASES:
        L=[rp.parse(open(f).read()) for l in("L1","L2") for f in glob.glob(str(O/f"{c}_{m}_{l}_r*.log"))]
        old=[rp.parse(open(f).read()) for f in glob.glob(str(O/f"{c}_{m}_old_r*.log"))]
        if not L or not old: continue
        # phase wall -> cpu by the run's own cpu/wall ratio
        P={}
        for d in L:
            top=[p for p in d["phase"] if not p.startswith("loop.")]
            tot=sum(d["phase"][p] for p in top); r=d["cpu_ns"]/ (tot/d["psteps"])
            for p,v in d["phase"].items():
                P.setdefault(p,[]).append((v/tot, v/d["psteps"]*r)) if (v and (p not in("loop.nn_search",) or True)) else None
        print("\n",c,m,"old cpu %s  timed cpu %s; wall %s"%([round(d["cpu_ns"]) for d in old],[round(d["cpu_ns"]) for d in L],[round(d["wall_ns"]) for d in old]), "covered", [round(sum(v for p,v in d["phase"].items() if not p.startswith("loop."))/d["psteps"]/d["wall_ns"],3) for d in L])
        for p,v in P.items(): print("   %-22s share %5.1f%%  cpu-ns/particle/step %7.1f  (n=%d, %.1f..%.1f)"%(p,100*sum(x[0] for x in v)/len(v),sum(x[1] for x in v)/len(v),len(v),min(x[1] for x in v),max(x[1] for x in v)))
        try:
            k,d=cnt(c,m); np=d["block"][0][3]/d["block"][0][2]
            g=lambda p:sum(x[1] for x in P[p])/len(P[p])*np
            print("   counts/step",{a:round(b,2) for a,b in k.items()})
            lp,col=g("collision_loop"),k["collisions"]
            pc=g("loop.post_collision") if "loop.post_collision" in P else 0
            nn=g("loop.nn_search") if "loop.nn_search" in P else 0; av=g("loop.weight_avg") if "loop.weight_avg" in P else 0
            print("   per candidate(select+reject) %.0f ns; per search %.0f ns, per test %.1f; post/collision %.0f; avg/search %.0f; loop/collision %.0f; tests/search %.1f gridcells/search %.1f nbr/search %.2f cand/coll %.2f touched %.3f"%(
              (lp-pc-nn-av)/k["candidates"], nn/max(1,k["searches"]), nn/max(1,k["tests"]), pc/col, av/max(1,k["searches"]), lp/col, k["tests"]/max(1,k["searches"]),k["gridCells"]/max(1,k["searches"]),k["neighbours"]/max(1,k["searches"]),k["candidates"]/col,k["touchedAll"]/np))
        except Exception as e: print("   no counts",repr(e))
