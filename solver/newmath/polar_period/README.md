# polar_period: periods at D = 4 from polar slices, in double-double

A second program for the echoing periods of the spherical Einstein-scalar equations at D = 4, beside
[flow_period](../flow_period/README.md). The equations, the method and the results are in
[POLAR_PERIOD.md](../../../notes/POLAR_PERIOD.md).

## Build

From this folder (macOS, Apple's Accelerate):

```
c++ -O3 -std=c++20 -ffp-contract=off polar.cpp -framework Accelerate -o polar
```

The Python scripts need numpy, scipy, sympy and gmpy2.

## Commands

| command | what it does |
|---|---|
| `python3 eqs_check.py [--mutate=...]` | checks the equations against the action |
| `python3 ops.py --M M --stages 5 --map=B OUT` | writes the operator matrices |
| `python3 start.py IN OUT --M M --S S --map=B` | makes a start from a flow_period solution file |
| `./polar OPS START OUT [options]` | Newton's method for the states and the period; exits 1 unless it converges |
| `python3 runs.py --exe ./polar --flow DIR --work DIR --solution N` | every run of one solution |
| `python3 runs.py ... --solution N --drift [--mutate adjoint]` | how far each period moves per unit of residual, and by its own residual |
| `python3 resolution.py --flow DIR` | writes `polar_resolution.csv`, the radial degree the fields need |
| `python3 table.py collect DIR...` | writes `polar_period.csv` from the runs' logs |
| `python3 table.py check --solutions 1,2 [--mutate grid]` | checks the table; `moved`, `other` and `shift` are the other mutations |
| `python3 plot.py [--check] [--mutate]` | draws `polar_period.svg` from the table, or compares the file with it |
| `python3 controls.py --exe ./polar --flow FILE --work DIR --set coefficient` | the controls on solution 1 |

Options of `polar`:

| option | default | meaning |
|---|---|---|
| `--steps n` | 16 | time steps per piece |
| `--refine k:f,...` | none | piece k takes f times the steps; k < 0 counts from the end |
| `--threads n` | 5 | one piece per thread |
| `--move s`, `--scale s` | 0 | start from the period, or the fields, times 1 + s |
| `--tol x`, `--maxit n` | 1e-22, 30 | largest step of a converged run, and limit of Newton's method |
| `--rtol x` | 1e-12 | largest residual of a converged run |
| `--damp natural\|residual\|full` | natural | what a damped step must make smaller: the next step, or the residual |
| `--weight none\|field` | none | `field` scales unknowns and equations by the size of the field |
| `--mu x` | 0 | damp the singular directions of the reduced system below x of the largest |
| `--mutate ucoef\|vcoef\|adjoint` | none | one coefficient of the equations 1.0001 times too large; `adjoint` spoils the drift |

The environment variables `POLAR_LINEAR` (singular values of the reduced system), `POLAR_SV` (the smallest 40 of
them), `POLAR_DRIFT` (the row of J⁻¹ that gives the period, checked by a solve), `POLAR_FD` (J δx = −r against differences), `POLAR_PIECES`, `POLAR_DUMP` and `POLAR_RES=FILE` (residual of the
start) print checks.

`DIR` for `--flow` holds `s1_4_G3.txt` and the like from raw2 I1326-flow-low-mm5.

## Four things that went wrong

- A small residual of the start says little: the linear problem amplifies errors by 10⁵ and more. Too few points in
  radius give no solution, and Newton's method then stalls with growing steps.
- The same happens with too few time steps in the two pieces at each end of the half period. Sixteen steps are far more
  than the other pieces need.
- `v` at the center is a small part of the state's weight. Steps are measured as changes of `z v`.
- A start written on a map that packs B = 0.003 is noisy at the center. `runs.py` writes solution 3's start on 0.01.
