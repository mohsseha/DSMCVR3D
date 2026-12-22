# DSMCVR3D

Variance-reduced DSMC (VRDSMC) for rarefied gas flow between two walls: 3D velocities, 1D geometry. Ordinary DSMC drowns in
noise when a flow is close to equilibrium. This method simulates the difference from equilibrium with weights, so the noise
shrinks together with the signal. It was developed in my [PhD thesis](https://stuff.mit.edu/people/husain/www/Thesis.pdf).

There are two versions here, and they are the same method:

| | Where | What |
|---|---|---|
| Version 20 | `edu/`, `input.txt` | The original code from the PhD, unchanged |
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

## How we know it is the same method

(Being measured; results of the long checks go here.)

Check it yourself (also needs Python 3 with numpy):

    ./validate.sh quick          about 5 minutes
    ./validate.sh full           1 to 2 hours
    ./validate.sh extensive      2 to 3 hours

## What to know before using it

- **The method has a bias** that shrinks with more particles per cell. With 100 particles per cell at Kn 1 the temperature change is 8% off
  plain DSMC. Version 21 reproduces that on purpose.
- With about 100 particles per cell or fewer, or only 1 or 2 neighbours, weights can now and then grow without limit. Both versions then stop.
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
