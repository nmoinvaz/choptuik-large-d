# polar_period: periods at D = 4 from polar slices, in double-double

A second program for the echoing periods of the spherical Einstein-scalar equations at D = 4, beside
[flow_period](../flow_period/README.md). The equations, the method and the results are in
[POLAR_PERIOD.md](../../../notes/POLAR_PERIOD.md).

## Build

From this folder (macOS, Apple's Accelerate):

```
cargo build --release
```

Newton's method, the weak directions, the drift and `confirm` are multisolver's; the numbers are multidouble's. The
Python scripts need numpy, scipy, sympy and gmpy2.

## Commands

| command | what it does |
|---|---|
| `python3 eqs_check.py [--mutate=...]` | checks the equations against the action |
| `python3 ops.py --M M --stages 5 --map=B OUT` | writes the operator matrices |
| `python3 start.py IN OUT --M M --S S --map=B` | makes a start from a flow_period solution file |
| `target/release/polar_period OPS START OUT [options]` | Newton's method; exits 1 unless it converges |
| `target/release/polar_period confirm OPS FINER STATE [options]` | solves from the period moved, and on FINER |
| `python3 runs.py --exe target/release/polar_period --flow DIR --work DIR --solution N` | every run of one solution |
| `python3 runs.py ... --solution N --drift [--mutate adjoint]` | how far each period moves per unit of residual |
| `python3 resolution.py --flow DIR` | writes `polar_resolution.csv`, the radial degree the fields need |
| `python3 runs.py ... --solution 1\|2 --confirm [--mutate coarse]` | multisolver's `confirm`; `coarse` must be rejected |
| `python3 table.py collect DIR...` | writes `polar_period.csv` from the runs' logs |
| `python3 table.py probe 1=LOG 3=LOG,DRIFTLOG` | writes `polar_probe.csv` from probe and drift logs |
| `python3 table.py check [--solutions 1,2] [--mutate grid]` | checks the table; `moved`, `other` and `shift` are the other mutations |
| `python3 plot.py [--check] [--mutate]` | draws `polar_period.svg` from the two tables, or compares the file with it |
| `python3 controls.py --exe target/release/polar_period --flow FILE --work DIR --set coefficient\|kink` | the controls |

Options of `polar_period`:

| option | default | meaning |
|---|---|---|
| `--steps n` | 16 | time steps per piece |
| `--refine k:f,...` | none | piece k takes f times the steps; k < 0 counts from the end |
| `--threads n` | 5 | one piece per thread |
| `--move s`, `--scale s` | 0 | start from the period, or the fields, times 1 + s |
| `--tol x`, `--maxit n` | 1e-20, 30 | Newton stops when the 2-norm of the next step is below `tol`, at its floor, or after `n` steps |
| `--rtol x` | 1e-20 | largest residual of a converged run, at `tol` or at the floor |
| `--damp natural\|residual` | natural | what a damped step must make smaller: the next step, or the residual |
| `--halvings n` | 10 | the smallest damping factor tried is 2⁻ⁿ |
| `--weight none\|field` | none | `field` scales the f64 factors by the size of the field |
| `--mutate ucoef\|vcoef\|adjoint\|step` | none | one coefficient 1.0001 times too large; `adjoint` spoils the drift, `step` the probe |

The Newton matrix is applied in double-double, as Jacobian-vector products. Its f64 factors precondition GMRES.
With `POLAR_DRIFT=1` in the environment the program prints the drift and the weak directions at START, and stops.

`POLAR_PROBE=1` takes the Newton step dz at START and prints how far the residual at z + e dz is from (1 − e) r, for e =
1 to 10⁻¹². It exits 1 unless that falls faster than e^1.7. `--mutate step` stretches dz by 10⁻³ and makes it exit 1.

`DIR` for `--flow` holds `s1_4_G3.txt` and the like from raw2 I1326-flow-low-mm5.

## Four things that went wrong

- A small residual of the start says little: the linear problem amplifies errors by 10⁵ and more. Too few points in
  radius give no solution, and Newton's method then stalls with growing steps.
- The same happens with too few time steps in the two pieces at each end of the half period. Sixteen steps are far more
  than the other pieces need.
- `v` at the center is a small part of the state's weight. Steps are measured as changes of `z v`.
- A start written on a map that packs B = 0.003 is noisy at the center. `runs.py` writes solution 3's start on 0.01.
