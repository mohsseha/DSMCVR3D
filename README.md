# DSMCVR3D

Variance-reduced DSMC (VRDSMC) for rarefied gas flow between two walls: 3D velocities, 1D geometry. Ordinary DSMC drowns in
noise when a flow is close to equilibrium. This method simulates the difference from equilibrium with weights, so the noise
shrinks together with the signal. It was developed in my [PhD thesis](https://stuff.mit.edu/people/husain/www/Thesis.pdf).

There are two versions here, and they are the same method:

| | Where | What |
|---|---|---|
| Version 20 | `edu/`, `input.txt` | The original code from the PhD. Only its routines for saving, loading and deleting files are new, an unused function is gone and some comments are tidied; the results are the same to the last bit |
| Version 21 | `fastjava/` | Rewritten in 2026 for speed: same collisions, same weights, new data layout and algorithms |

## How much faster

Nanoseconds per particle and time step, one core of an Apple M1, double precision:

| | Kn 10 | Kn 1 | Kn 0.1 | Kn 0.1, transient |
|---|---|---|---|---|
| Version 20 | 476 | 491 | 1192 | 669 |
| Version 21 | 10.0 | 10.2 | 89 | 34 |
| **Faster by** | **48x** | **48x** | **13x** | **20x** |

With all cores busy the gain is 40x, 40x, 10.5x and 18x. A variance-reduced step used to cost about 10 steps of plain DSMC (also
included, `--mode dsmc`). Now it costs 2.4 to 9. Method and all numbers: [fastjava/RESULTS.md](fastjava/RESULTS.md).

Where the gain comes from: particles are stored next to their neighbours in space instead of being reached through lists of pointers;
the neighbour search in velocity space tests a few short stretches of memory; powers and exponentials are computed once per cell where
possible, and several at a time. What was tried and what it brought is in [fastjava/LOG.md](fastjava/LOG.md).

## Run it

Needs a JDK (written with OpenJDK 23), nothing else.

    fastjava/build.sh
    fastjava/run-case references/tier2_kn1_couette/case.json out.csv --seed 1 --replicas 8 --samples 20000

The case file holds the flow (Knudsen number, cells, particles, wall speeds and temperatures). The output has density, velocity,
temperature and heat flux per cell, each with an error bar from the scatter of the replicas. All options: [fastjava/README.md](fastjava/README.md).

**Stop and continue.** The run is saved every 120 minutes to `out.csv.saved`; every save replaces the one before. If the run is killed, give the same command
again with `--resume`. The result is the same to the last bit as if it had never stopped. `--save-every 10` saves every 10 minutes (at least 1).

**Start away from equilibrium.** Normally all replicas start from equilibrium. With an `initial_state` in the case file they start from a profile of density,
velocity and temperature, or from two streams of gas that relax. `--keep-particles` and `--start-from` hand the particles of one run to the next.
Examples: [fastjava/README.md](fastjava/README.md).

## How we know it is the same method

Same input, same random numbers, then compare every particle after every step. And because that can only cover short runs, compare averages
over long ones too.

| Check | What was compared | Result |
|---|---|---|
| Step by step, random settings | 800 random flows (Knudsen number, cells, particles, walls, time step, neighbours), 170 million collisions: the original runs, version 21 gets its random numbers | The same collisions in every one, velocities to 2e-15, weights to 1e-9. In 49 flows the weights ran away; the same up to that step |
| Four reference flows | Long averages with independent random numbers | Worst cell: velocity along the walls 0.1% off, temperature 0.6%, heat flux 0.8%, velocity across 0.7%; no more than chance gives in the worst of so many cells |
| Eight more flows | Kn 0.1 to 20, fast and very slow walls, heating, start-up in time; 160 to 200 runs of the original against twice as many | No difference in any. Velocity within 0.1%, temperature within 0.25%, heat flux within 0.8% |
| How often weights run away | A flow chosen to be unstable, 480 runs of the original and 960 new ones | 2.7% and 1.8% of the runs, within chance; the averages of the others agree |
| Stopped and continued runs | Killed at random moments and continued, all modes; and saved and read again after every single step against the original's rules | The same files, byte by byte |
| Other starts | 800 random starts away from equilibrium, 131 million collisions, the original given the same particles; plain DSMC; the theory of relaxation for hard spheres | The same step by step. In 106 starts the weights ran away; the same up to that step. Averages agree within the error bars |
| Do the checks notice errors? | 40 rules broken on purpose, one at a time; and a collision rate 2% too high in the averages | All 40 noticed step by step; the averages noticed the 2% in both flows tried |

An earlier, short comparison at Kn 1 with 1,600 particles per cell had the mean temperature change 0.45 ± 0.15% below the original's. Repeated with 288 runs
of the original and 576 new ones it is +0.12 ± 0.09%, so that was chance ([LOG.md, entry 31](fastjava/LOG.md)).

Check it yourself (also needs Python 3 with numpy):

    ./validate.sh quick          12 minutes
    ./validate.sh full           2 hours
    ./validate.sh extensive      3 hours

## What to know before using it

- **The method has a bias** that shrinks with more particles per cell. With 100 particles per cell at Kn 1 the temperature change is 8% off
  plain DSMC. Version 21 reproduces that on purpose.
- Weights can now and then grow without limit, and the run then stops, in both versions. It happens with few particles per cell (the
  Kn 1 reference flow, 100 per cell: 7 of 1,200 runs of 300,000 steps), with 1 or 2 neighbours, and in strong flows: at Kn 0.5 with walls at 0.3 of the
  most probable speed, 2% of the runs with 400 particles per cell and 10 neighbours, 1 in 480 with 1,000 and 20. `--skip-diverged` leaves such
  runs out and counts them.
- Close to Kn 0.1 with fast walls, plain DSMC needs less computing for the same error. The advantage grows as the flow gets weaker.
- `--precision single` is up to 40% faster, but an approximation and less tested.
- One line of the original is corrected in all comparisons: it divided two integers when averaging the velocity, which made it
  too small by up to 1/(particles per cell).

## What is where

| | |
|---|---|
| `edu/`, `input.txt` | version 20 and its sample input |
| `fastjava/` | version 21: `src/`, exact tests in `test/`, replay of the original in `replay/`, measurements in `profiling/` |
| `validate.sh` | all checks with one command |
| `tools/validation/` | the statistical tests ([specification](specs/validation-spec.md)) |
| `references/` | results of version 20 for four flows, with error bars, and plain DSMC ([where they come from](references/README.md)) |
| `new_flows/` | results of version 20 for more flows, one by one for every replica |

For the research behind this see the [group's page](http://web.mit.edu/ngh-group/).

## License

[MIT](LICENSE). The coefficients of the logarithm, sine and cosine in `FastMath.java` come from Sun's fdlibm (notice in the file), those of the
single-precision exponential from Cephes; the random numbers are xoshiro256+ and SplitMix64 (public domain).
