# Profile of the old Java code, and what a rewrite can gain

2026-12-21. Input for the rewrite in `fastjava/`. Times are **CPU nanoseconds per particle per step** unless stated.
The machine was fully loaded during all timings (8 other Java processes at low priority). CPU time removes the waiting
but not the shared cache and clock effects, so absolute numbers may be too high; shares and counts are what to rely on.
**[M]** measured, **[C]** computed exactly from inputs or measurements, **[E]** estimated.

## 1. Summary

| | Kn 10 | Kn 1 | Kn 0.1 steady | Kn 0.1 transient |
|---|---|---|---|---|
| Old code, variance-reduced [M] | 871 | 894 | 2264 | 1749 |
| Old code, plain [M] | 96 | 84 | 209 | 153 |
| Ratio | 9 | 11 | 11 | 11 |
| Reference conversions, share of VR time [M] | 74% | 71% | 31% | 45% |
| Grid rebuild | 13% | 14% | 6% | 12% |
| Collision loop | 3% | 7% | 59% | 39% |
| Move, sort, sampling, rest | 10% | 8% | 4% | 5% |
| Floor for the same mathematics, double precision [E] | 22 | 18 | 155 | 64 |
| Floor, plain DSMC [M, throw-away kernel] | 10 | 9 | 23 | 14 |
| Possible gain, VR [E] | 40x | 50x | 15x | 27x |

- **The largest single cost is not the exponential but `pow`.** `nfmb` (myUtils.java:100-108) recomputes mass^1.5 and
  T^1.5 for every particle, eight calls per particle per step at 50 to 63 ns each, for numbers that are constant over a
  cell. A copy that remembers them gives **bit-identical results and runs 2.5x faster at Kn 1, 2.6x at Kn 10, 1.5x at
  Kn 0.1** [M].
- The guess in the brief is right for Kn 10 and Kn 1 (per-particle work dominates) and wrong for Kn 0.1, where the
  neighbour search alone is 34% (steady) and 27% (transient).
- The two conversions can be removed as a pass, exactly: keep weights in the global reference and multiply by one
  exponential of a quadratic where a weight is used. Proof in section 7, checked numerically to 2e-14.
- After the rewrite, the search is 60% of the floor at Kn 0.1. That is where further effort should go.
- **Java Flight Recorder is badly wrong here**: it gives the conversions 1 to 10%. It loses the samples taken inside
  the JVM's C routines for `pow` and `exp`. Do not use it to steer the rewrite.

## 2. How it was measured

| File (in `fastjava/profiling/`) | Purpose |
|---|---|
| `build.py` | builds copies of the old code: unchanged, with timers and counters (source in `src_timed/`), with cached powers |
| `run_profile.py` | runs counts, timers, recordings, arithmetic check, MX growth, cached powers |
| `tables.py`, `jfr_summary.py` | turn the logs into the numbers below |
| `micro/Micro.java` | microbenchmarks for the floor |
| `check_exact_shortcuts.py` | numerical check of section 7 |
| `benchmark_baseline.py` | reusable speed measurement for a quiet machine |

- The copy has the same velocity-division fix as the reference runs. Final weights and velocities of the instrumented
  and the unchanged copy are bit-identical in all four cases, both modes [M].
- **The timers do not distort**: with and without them, 870/894 against 889/902 (Kn 10/Kn 1) and 2264 against 2295
  (Kn 0.1), 1 to 3%. In the transient (one run per variant) the runs scatter from 1677 to 1843, so its shares are
  good to about 5%. The phases add up to 97% of the wall time or more.
- **Three checks agree on the conversions**: timers (71% at Kn 1); the copy with cached powers (saves 60% of the run);
  the macOS native sampler (`sample`), which finds 60% of the main thread in `SharedRuntime::dpow` and 21% in
  `SharedRuntime::dexp` at Kn 1, 23% and 18% at Kn 0.1.

| Share of time, VR | Timers | Flight Recorder |
|---|---|---|
| Reference conversions, Kn 10 / Kn 1 / Kn 0.1 / transient | 74 / 71 / 31 / 45% | 9 / 10 / 1 / 2% |
| Sort and moment sums | 5 / 5 / 2 / 3% | 42 / 33 / 4 / 9% |

- Measurements start from equilibrium after a short warm-up (150 to 4,000 steps); the candidate count grows later (section 4).

## 3. Phases [M]

| Phase, VR | Kn 10 | Kn 1 | Kn 0.1 | transient | Why it costs this |
|---|---|---|---|---|---|
| Conversion to local reference | 322 | 318 | 356 | 404 | 2 `exp` and 4 `pow` per particle, C calls |
| Conversion back | 334 | 327 | 355 | 379 | the same again |
| Grid rebuild | 118 | 123 | 135 | 206 | 3 erf-type indices per particle (83 ns: `exp`, two divisions, root), then a list object per grid cell |
| Neighbour search | 14 | 35 | 787 | 452 | 6 erf indices per search, then 90 tests at 15 to 30 ns through particle numbers scattered in memory |
| Weight average | 1 | 2 | 26 | 20 | scattered reads |
| Collision update incl. grid | 5 | 15 | 205 | 68 | 12 erf indices per collision (remove and insert), sine, cosine |
| Candidates and rejections | 2 | 9 | 335 | 150 | `java.util.Random` (atomic update, 12 to 24 ns per call), scattered reads, root |
| Sort and moment sums | 46 | 46 | 56 | 50 | 2 x 18 sums kept in object fields, so each is a load and a store |
| Free flight and walls | 41 | 24 | 31 | 19 | about 15 for the flight, about 520 per wall hit (2 `nfmb`, Gaussians) |
| State, rescale, result, resets | 5 | 5 | 8 | 13 | |

Plain mode: sort and sums 46 to 51, flight and walls 20 to 46, collision loop 3 / 9 / 132 / 85. It also computes the
weighted sums and the wall weights, which it never uses.

**Unit costs [M]**

| | Kn 10 | Kn 1 | Kn 0.1 | transient |
|---|---|---|---|---|
| One neighbour search, ns | 1410 | 844 | 1570 | 2710 |
| One candidate (choose, test, reject), ns | 70 | 83 | 95 | 272 |
| One collision, everything after the averages, ns | 990 | 720 | 820 | 810 |
| Whole collision loop per collision, ns | 4450 | 2910 | 5400 | 8270 |

**Scaling.** Conversions, grid and sort go with the number of particles and hardly with anything else. The loop goes with
collisions per particle = dt/(2τ): 0.005, 0.021, 0.25, 0.083. The search is nearly independent of particles per cell,
because the grid is refined with it. Memory order matters: the transient's arrays take 25 MB [C] against 12 MB of L2
cache, and a candidate costs 2.9x and a search 1.7x what they cost in the steady Kn 0.1 case.

**Garbage collection.** `ArrayListInt.ensureCapacity` calls `System.gc()` at every growth (ArrayListInt.java:57). During
stepping this is below 0.5% of the time [M]. At start-up it is not: lists start empty and grow by 10%, giving 220 / 370 /
730 / 2,760 full collections of about 10 ms; for the transient about 30 s per process, against about 100 s per ensemble
(both on the loaded machine) [M]. Object headers, the static engine and result copying do not show up otherwise.

## 4. Operation counts per step [M]

| VR | Kn 10 | Kn 1 | Kn 0.1 | transient |
|---|---|---|---|---|
| Particles | 30,000 | 2,400 | 60,000 | 450,000 |
| Candidates | 1,032 | 249 | 211,000 | 248,000 |
| Collisions | 152 | 50 | 15,000 | 37,500 |
| Candidates per collision (plain: 3.8) | 6.8 | 5.0 | 14.0 | 6.6 |
| Tests per search | 94 | 42 | 93 | 90 |
| Grid cells per search | 10.5 | 11.2 | 10.6 | 12.0 |
| Neighbours found per search | 9.7 | 8.7 | 9.7 | 9.8 |
| Wall hits | 1,503 | 50 | 1,503 | 3,750 |
| Particles whose g(c) is needed (section 7, S3) | 14% | 40% | 100% | 89% |
| Largest abs(ln g) | 0.4 | 1.5 | 0.9 | 0.3 |

**The collision bound MX keeps growing** and with it the candidates (it follows the largest weight times speed ever
seen). Mean over cells, in most probable speeds, start 6 [M]:

| | after | MX | after | MX |
|---|---|---|---|---|
| Kn 0.1 | 100 steps | 23 | 1,600 steps | 33 |
| Kn 10 | 500 | 12 | 7,000 | 17 |
| Kn 1 | 4,000 | 7.6 | 120,000 | 9.2 |

Candidates per collision are 0.64 x MX [C], so 21 at Kn 0.1 after 1,600 steps. Reference runs there last 20,000 steps;
I did not follow it that far. Compare codes only at the same step number.

## 5. Why the variance-reduced mode costs ten times more [M]

| Extra cost over plain | Kn 10 | Kn 1 | Kn 0.1 | transient |
|---|---|---|---|---|
| Two reference conversions | 656 | 644 | 711 | 783 |
| Grid rebuild | 118 | 123 | 135 | 206 |
| Collision loop | 19 | 52 | 1221 | 604 |
| Sum of the three | 793 | 819 | 2067 | 1593 |
| Measured difference | 775 | 810 | 2055 | 1596 |

The ratio 10 at Kn 1 is confirmed (wall clock 2.5 to 2.6 ms against 0.26 ms per step here). It hardly depends on the neighbour count because everything
that does is within the 7% spent in the collision loop. That the ratio is near 10 in all four cases is a coincidence:
at Kn 0.1 the loop replaces the conversions as the main cost. The mathematics needs far less: the floors give ratios of 2 to 7.

## 6. Floor

**Building blocks [M]**, best of 15 (median in brackets; the machine was loaded, so the best is closer to a quiet one):

| Per item, ns | Old way | Well written, double | Single precision |
|---|---|---|---|
| exp | 7.6 (11) | scalar 2.9, vector 1.3 (2.5) | vector 0.43 (0.63) |
| x^1.5 by `Math.pow` | 50 to 63 (70 to 76) | once per cell | |
| One reference conversion | 235 (343) | 2.2 (3.4) | 0.75 (1.2) |
| - without the `pow` calls | 34 (41) | | |
| - merged form with `Math.exp` | 8.9 (11) | | |
| Uniform random number | 23 (24) | 2.3 (2.4) | |
| Gaussian | 71 (76) | 14 (17) | |
| Free flight with wall test | | scalar 1.1, vector 0.4 | 0.2 |
| All 14 output sums | | 1.3 (1.7) | |
| Sort 5 arrays into cells | | 5.2 (6.8) | 5.9 (6.3), no gain |
| Build velocity grid | 118 to 206 | 6.0 (8.4) | |
| One search in that grid, 3,000 / 7,500 particles | 1400 to 2700 | 190 (270) / 220 (310) | not measured |
| One search by scanning all 100 particles | 844 | 111 (124) | 56 (76) |
| One search by scanning all 3,000 | | 3400 | 1740 |
| Candidate rejected, with weight update | 70 to 270 | 6.6 (11) | |
| Collision, plain | | 38 | |

**Sum per particle per step, double [E]** (counts of section 4 times the best costs):

| | Kn 10 | Kn 1 | Kn 0.1 | transient |
|---|---|---|---|---|
| Move and walls (60 per hit, E) | 4.1 | 2.4 | 2.7 | 1.7 |
| Sort | 5.2 | 5.2 | 5.2 | 5.2 |
| Sums, g(c) for all, rescale | 3.8 | 3.8 | 3.8 | 3.8 |
| Grid build | 6.0 | none, scan | 6.0 | 6.5 |
| Searches | 1.9 | 4.6 | 96 | 37 |
| Candidates | 0.2 | 0.7 | 23 | 3.6 |
| Collisions (70 each, E) | 0.4 | 1.5 | 18 | 5.8 |
| **Total** | **22** | **18** | **155** | **64** |
| Total with the median costs | 28 | 23 | 213 | 86 |

Per-cell overhead is not included; at Kn 1 it could add 1 to 2 ns [E]. For plain DSMC the same adding-up gives 9, 9, 24 and 13;
a throw-away kernel with all parts together measured 10.0, 9.1, 23.0 and 13.9 (median 13, 13, 29, 17). So adding up works to
about 10% there. The variance-reduced floor has no such check.

Single precision: conversion, sums and scans are 2 to 3 times faster, the sort is not. Expect little at Kn 10 and Kn 1 and
perhaps 1.5x at Kn 0.1 if the search follows [E]. Needs sums in double, and a decision on items 16 and 20 of section 8.

## 7. Exact shortcuts, with proofs

"Exact" means the same numbers in exact arithmetic for the same random draws; only rounding differs.
`check_exact_shortcuts.py` runs S1 to S6 against the old rule for one cell with the same draws, 80 random cells:
largest relative difference of any weight 2e-14 (measured).

Notation: c velocity, w weight relative to the global reference f₀ (what the old arrays hold between steps),
f_loc the Maxwellian of the cell state (n, u, T), g(c) = f_loc(c)/f₀(c). With velocities in units of the reference
most probable speed and n, T relative to the reference:

**S1. One exponential instead of two, no powers per particle.**
f_loc = n T^(-3/2) exp(-|c-u|²/T)/π^(3/2), f₀ = exp(-|c|²)/π^(3/2), so
ln g(c) = α + β·c + γ|c|², with α = ln n - (3/2) ln T - |u|²/T, β = 2u/T, γ = 1 - 1/T.
Expand |c-u|² and collect. α, β, γ are computed once per cell.
α must be kept although it cancels between the two conversions for untouched particles: the accepted weight is a
product of two averages (degree 2 in the weights), and the rejection factor and the MX test are not homogeneous either.

**S2. No conversion back and forth: keep w in the global reference throughout.**
The old code holds ω_i = w_i g(c_i) during the collisions. Claim: after every candidate, w_i := ω_i/g(c_i) equals what
the old code would get by converting back at that moment. True at the start by definition. A rejection multiplies ω_i
by a factor and leaves c_i, so w_i gets the same factor, computed with ω_A = w_A g(c_A), ω_B = w_B g(c_B). An
acceptance sets ω_A = ω_B = P = (mean of w_j g(c_j) over A's ball) × (same for B), so w_A = P/g(c_A'), w_B = P/g(c_B').
By induction the final w are identical.

**S3. Evaluate g only where it is used.** From S2, g is needed for the two particles of a candidate pair, for the
particles inside the balls of accepted pairs, and at the new velocities. All other particles go through
w → w g/g = w, which is the identity. Section 4 gives how many are touched.

**S4. The second partner of a collision needs no exponential.** ln g is a combination of 1, c, |c|², and a collision
conserves the pair's number, momentum and energy, so g(c_A') g(c_B') = g(c_A) g(c_B). Hence w_B = P g(c_A')/(g(c_A) g(c_B)).

**S5. The cell state needs five sums.** `State.VRmeasureAndAssign` runs on the sums of this step only (`reset` in
`Gas.sort`), so Nsteps = 1 and `Cell.n0/ux/uy/uz/T` reduce to functions of D₀ = Σ(1-w), D = Σ(1-w)c, D₂ = Σ(1-w)|c|²:
n = (N₀ + D₀)/N₀, u = D/(N₀ n), T = -(2/3)|u|² + 1/n + (2/3) D₂/(N₀ n), with N₀ the nominal particles per cell (not the
present count). If T comes out negative the old code uses the plain temperature instead (Cell.java:145).

**S6. The rescale after the collisions needs no pass over the cell.** The factor is W₀/ΣW_end (Gas.java:130,138), and
ΣW_end = W₀ + (sum of the changes made by the candidates), accumulated as they happen. The factor can be stored per
cell and applied in the next step's move pass, which touches every particle anyway. It must be applied before the
particle's weight is used by the wall rule or the next sampling. (Rounding: accumulate in double.)

**S7. Any correct search gives the same neighbours.** The ball is |c_j - c_i|² < ε², strictly, with ε fixed for the
whole run; the grid only speeds up finding it. So the grid may be uniform, may be skipped for small cells, and its
index needs no erf. (`references/README.md` also reports a test that the grid setting does not matter.)

**S8. Same distribution, different random numbers** (statistically exact, not draw for draw). Polar method for wall
Gaussians; Marsaglia's method for the direction after a collision (uniform on the sphere, no sine or cosine); in plain
DSMC only, the acceptance test as u² < v²/MX², which avoids the square root for rejected pairs. In the variance-reduced
mode a rejection changes both weights and needs v, so the root stays.

**S9. Fused passes.** Free flight, wall hits, binning and the moment sums can share one pass, except that the weights of
wall hits are known only after all particles have moved (Gas.java:207-210). Their share of the sums must be added at
the end, or the sums taken in the per-cell pass after sorting. Cells are independent once sorted, so moments, state,
collisions and rescale can run cell by cell with everything in L1.

## 8. What a rewrite must reproduce

Statistical equivalence needs all of these. "In ref" says whether `final_code.csv` contains the effect.
Paths are under `edu/mit/husain/DSMCVR3D/`.

**Collisions (Cell.java)**

1. **MX is per cell, starts at 6 most probable speeds, only grows, and survives across ensembles** (55, 291-293).
   `Gas.resetInitialConditions` (Gas.java:52-67) does not reset it, nor the carry-over. So ensembles 2 to 10 of a
   transient replica start with a larger MX than the first. MX sets how many rejections there are, and each rejection
   changes two weights, so it affects noise and possibly bias, not only cost. In ref.
2. **The growth rule**: if max(1, w_A, w_B)·v > MX, then MX = 1.1·max(1, w_A, w_B)·v, with the weights in the *local*
   reference; that same pair is then tested against the new MX (290-296). In ref.
3. **On growth the candidate total is recomputed with the new MX and replaces the old total**; the loop counter goes on
   (293). The recomputation adds the carry-over that the first call had just left, so the fraction is counted twice in
   that step (267-269). A mistake, small. In ref.
4. **Candidate count** N²·π d² MX F dt/(2V) + carry-over, truncated, remainder kept per cell (260-272), N the actual
   number in the cell. Pairs are two independent draws, so a particle can be paired with itself (285-286): v = 0,
   never accepted, both factors 1, no effect. N² and self-pairs belong together: using N(N-1) with self-pairs, or N²
   without them, would be wrong by 1/N (1% at 100 per cell). In ref.
5. **Acceptance uses the plain rate** v/MX, not the weights (294-296).
6. **Rejection** multiplies w_A by (1 - w_B v/MX)/(1 - v/MX) and w_B by (1 - w_A v/MX)/(1 - v/MX), both from the weights
   before the update, raw weights and not averages, local reference (308-313).
7. **Acceptance** gives both particles the product of the two ball averages (305), both averages taken before anything
   is changed (297).
8. **The ball** includes the particle itself, its partner if near, and all others with distance strictly below ε
   (GaussianNNEngine.java:152-157). ε = v_mp (S/(0.26·N₀))^(1/3) from the *reference* temperature and the *nominal*
   particle number (Parameters.java:132-140), not the local ones. Averages are unweighted means. The mean count found is
   8.7 to 9.8, not 10 (measured). In ref.
9. **The grid is not stale.** Accepted particles are removed, given new velocities and put back at once (298-304), and
   weights are read from the global array, so later pairs of the same step see all earlier changes. A rewrite that keeps
   sorted copies of velocities and weights must update them after every candidate, rejections included.
10. **Local reference**: the state is measured from this step's particles only, before the collisions, and the same
    state is used for both conversions, the second at the new velocities (Gas.java:133-135).
11. **Rescale**: after the conversion back, the cell's Σw is set to its value before the conversion there, both in the
    global reference (Gas.java:130,138). In ref; README notes that older versions lacked it.

**Walls (Gas.java)**

12. **A wall hit replaces the weight**, it does not multiply it (254, 282): w = f₀(c)/f_wall(c)·sqrt(T_wall/T₀), with c
    the new velocity and unit densities in both Maxwellians.
13. **Then all particles that hit the same wall in this step share one factor**, so that their Σw equals the Σw they
    arrived with (252, 279, 207-210). Applied after all particles have moved and before sorting and sampling.
14. New velocity: Gaussian x and z with the wall's temperature, x shifted by +U at the top and -U at the bottom, normal
    speed v_mp,wall·sqrt(-ln(1-u)) (248-250, 274-276). The rest of the step is then flown (262, 289).
15. A particle hitting the same wall twice in one step would be listed and rescaled twice. This needs a speed above 11
    most probable speeds in every case (computed), so it never happens. Not in ref.
16. Particles are placed 1e-12 m inside the wall (243, 268). In single precision this rounds onto the wall and the cell
    index overflows at the top. Clamp instead.

**Order of work and sampling**

17. **Order in a step**: move, wall rescale, global rescale and binning with the moment sums, collisions, result
    (DSMCVR3D.java:95-96). Samples are therefore taken after the move and *before* that step's collisions.
18. **Snapshot 0 is after the first move**, not the initial state, despite the comment at DSMCVR3D.java:96. The state
    sampled in the initial `sort` is thrown away. In ref: a transient shifted by one step would fail.
19. **Which steps count**: step < endTransSampling goes to the snapshots, step > startSSSampling, strictly, to the
    steady average (Result.java:112-115). So a steady run with start 800 averages from step 801 counted from 0.
20. **Global rescale in sort** (Gas.java:176, 187): every weight is multiplied by (particle number)/(Σw stored at the
    previous sort). In double this is 1 to rounding, because walls and collisions already conserve Σw. In single
    precision the rounding drift is larger and this step starts to matter; keep it, with the sum in double.
21. **Outputs are ratios of accumulated sums**, not averages of per-step ratios. n uses the nominal N₀ (Cell.java:93).

**Mistakes in the output formulas and constants**

22. Velocity: integer division (Cell.java:101, 107, 114, 119, 126, 131). Only the output is affected; inside a step
    Nsteps = 1 and the division is exact, so the dynamics are not. Not in ref (corrected). Do not copy.
23. Heat flux (Cell.java:210, 217, 238-240): in `Muy*(Mux²+Muy²)` the factor for the number of particles is missing,
    and in `phieq` the cell volume is missing in the second term. Confirmed by comparing with the direct moment. The
    error is about ρ u_y |u|², below 1e-4 of the largest heat flux in every case (computed from the reference). In ref,
    harmless; the correct formula may be used.
24. `pixy` returns the constant 218232 (Cell.java:168). Not implemented; do not port.
25. Constants: k = 1.3806503e-23, 2/√π = 1.12838 in the time step and mean speed (Parameters.java:24, 64), 0.26 in ε. Keep them.
26. Failure modes of the old code: a NaN weight stops the run (Cell.java:391). A velocity component plus ε above 5.69
    most probable speeds gives a grid index out of range and an exception (GaussianNNEngine.java:91); I estimate about
    1% chance over the whole Kn 1 reference set. The rewrite should clamp.
27. The engine, the neighbour list and the cell states are static and shared (Cell.java:24, 27; GaussianNNEngine.java:176;
    Gas.java:117), so two simulations cannot share a JVM. No effect on results.

## 9. Opportunities, ranked

Gains are nanoseconds per particle per step removed from the old code (Kn 10 / Kn 1 / Kn 0.1 / transient) [E, from sections 3 and 6].

| | What | Removes | Note |
|---|---|---|---|
| 1 | Reference conversion as one exponential of a quadratic, constants per cell, vectorised (S1, S2, S6) | 650 / 640 / 710 / 780 | 550 / 560 / 730 of it (first three cases) is the `pow` calls alone [M] |
| 2 | Neighbour search in contiguous memory: copies of c and w in grid order, vector test, no erf | 12 / 31 / 690 / 415 | largest remaining item at Kn 0.1 |
| 3 | Uniform velocity grid by counting sort; no grid at 100 particles per cell | 112 / 123 / 129 / 199 | at 3,000 a full scan loses to the grid at every collision rate here |
| 4 | Fast random generator, particles stored by cell, no erf in the collision update | 7 / 21 / 500 / 209 | the transient gains most from locality |
| 5 | Physical sort of particles by cell, one set of sums over (1-w) and plain (S5) | 40 / 40 / 49 / 43 | prerequisite of 1 to 4 |
| 6 | Wall hits: one merged exponential, polar Gaussians, vector flight | 37 / 22 / 28 / 18 | |
| 7 | Lists sized once, no `System.gc()` | about 30 s per transient process | start-up only |
| 8 | Single precision | up to 1.5x at Kn 0.1 | after the double version is validated |

**Interactions**

- Item 5 comes first; the others assume contiguous cells. In every case about 89% of a cell height is crossed per step at the
  most probable speed [C], so many particles change cell each step and a full sort is right; repairing the old order is not.
- Lazy evaluation (S3) and a vectorised pass (item 1) compete. Vectorised, converting every particle costs 2.2 ns, so
  laziness saves at most 2 ns at Kn 10 and nothing at Kn 0.1. Start with the full pass; it also fits the grid copies, which can
  then hold local weights, with the way back needing only one more exponential per collision (S4).
- Items 2 and 3 trade off through the grid size: 12 cells per axis was best for 3,000 particles and 16 for 7,500 [M].
  Copies in grid order must follow every weight change, so keep a particle's position in the grid.
- Whole machine: the transient holds 18 MB of particle data in double, twice that with a sort buffer [C]. Eight replicas do not
  fit in the shared 12 MB cache, so memory traffic, not arithmetic, may limit it. Working cell by cell and single precision
  both help. Not measured.

**Would change the mathematics; not for the main version**

- Lowering, resetting or decaying MX. Attractive (candidates per collision 14 to 21 at Kn 0.1 against 3.8), but rejections
  change weights. `references/README.md` records that older versions with a damping step on it gave different results.
- Skipping rejections whose factor is close to 1; thinning candidates.
- Averaging over whole grid cells or a fixed number of neighbours instead of the ball; a local ε.
- Collecting a step's searches and doing them against weights frozen at the start of the step.
- Smoothing the cell state over several steps, or converting only sometimes.
- Fixing items 3 or 4 of section 8 one-sidedly.

## 10. Baseline script

`python3 fastjava/profiling/benchmark_baseline.py`, on a quiet machine. Per case and mode, one process alone and 8 at once:
nanoseconds per particle per step and particle-steps per second of the machine, median and range of 5 repeats. It refuses to
start when the machine is less than 90% idle. For new code: `--label new --command "..."`; the protocol is in the file header.
Checked with `--quick`: all four cases in both modes with one process, Kn 1 and Kn 10 with 8. The full run should take
roughly 2 hours [E]. **No baseline has been taken.**

## 11. Not established

- Absolute speeds on a quiet machine, and the speed of 8 processes together; so also how much the efficiency cores add.
- The variance-reduced floor as a whole: it is a sum of parts, with two estimated inputs (60 ns per wall hit, 70 ns per collision).
- MX, and so the candidate count, beyond 1,600 steps at Kn 0.1.
- How much MX growth affects the results, as opposed to the cost.
- Whether single precision passes validation; the cost of the grid search in single precision.
