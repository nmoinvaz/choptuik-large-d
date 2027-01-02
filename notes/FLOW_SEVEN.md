# Solution 7 below D = 9.3 from the flow of one function (#1326)

**Verdict** (*numerical evidence*).

1. Solution 7 is accepted at D = 5, 6 and 7, where it was not solved before. The periods are 19.1368872216,
   14.29184997090 and 11.03354122179, with errors of 1×10⁻⁸, 3×10⁻⁹ and 2×10⁻⁹.
2. The step from solution 6 at D = 5 is 2.657478. The step rule of [PERIOD_CLOSURE.md](PERIOD_CLOSURE.md) section 5 had
   given 2.658 before this solve, 0.010 % above. At D = 6 and 7 the rule is 0.42 % and 0.54 % above.
3. The walk below D = 5 stalled at D = 4.69. The cause was the program's damping test, not the grid. With two added
   rules the walk reaches D = 4.6166 (section 4).
4. D = 4.5 and D = 4 are not reached, so the rule's values there (3.125 and 3.708) are not tested. No D below 5 is
   accepted.

![The step from solution 6 to 7 against D, with the step rule, and the rule's miss in percent](../solver/newmath/flow_seven.svg)

The picture: the solved steps (dots) on the rule (line), the two forecasts not reached (rings), and below, how far the
rule is from each solved step.

## 1. Method

The program is `solver/newmath/flow_period` ([FLOW_PERIOD.md](FLOW_PERIOD.md)). `flow_seven.py` drives it. D = 5, 6,
7 and 9.3 are solved with it unchanged. Below D = 4.69 the walk needs a copy with two more rules (section 4).

| Grid | n0, nn, nf | k | pieces |
|---|---|---:|---:|
| G1 | 20, 24, 18 | 50 | 20 |
| W | 20, 28, 22 | 50 | 20 |
| G2 | 26, 30, 22 | 60 | 20 |
| G3 | 28, 36, 26 | 64 | 24 |

A period is accepted at a D when two of the finer grids G2 and G3 solve it, from starts whose period is at least 0.001
above and below the end. The value is G3's and the error is the spread of the finer solves. It is not a bound.

The start at D = 9.3 is the state `r8/g1/sol_9.3_g.txt` of `I1326-flow67-dh610`, in choptuik-large-d-raw2 at d38419e8.
Below it the walk solves on G1 down to D = 5.8085, then on W. Each start is extrapolated from earlier states of the same
grid.

**A trap at the start.** That state carries the series range `x1=0.05 xs=0.2`. With it the residual stays near 4×10⁻⁶
while the period drifts, at 20, 32 or 40 pieces and at k 30, 40 or 60. With `x1=0.2 xs=0.4` the same state converges.

## 2. The known case

Solution 6 at D = 7, solved on G2 and G3 with the half period moved up and down by 0.001, comes within 2×10⁻¹² of the
period in `flow_period.csv`, 9.65382118385326 (`flow_seven.py known`, bar 10⁻¹⁰).

## 3. Accepted periods

| D | solution 7 | error | step from 6 | rule | rule minus step | walk minus accepted |
|---:|---:|---:|---:|---:|---:|---:|
| 9.3 | 7.260914428485 | 6×10⁻¹⁰ | | | | −2.9×10⁻⁶ |
| 7 | 11.033541221794 | 2×10⁻⁹ | 1.379720 | 1.387224 | +0.54 % | +1.5×10⁻⁶ |
| 6 | 14.291849970900 | 3×10⁻⁹ | 1.916786 | 1.924847 | +0.42 % | −2.0×10⁻⁵ |
| 5 | 19.136887221606 | 1×10⁻⁸ | 2.657478 | 2.657747 | +0.010 % | +7×10⁻⁹ |

At D = 9.3 the value stored before, 7.260914408873 (error 6×10⁻⁸), is 2.0×10⁻⁸ lower. Solution 6 is not solved at that
D. The walk is on G1 at D = 6 and above and on W at D = 5.

The value at D = 5, a step of 2.658, stood in PERIOD_CLOSURE.md section 5 before these runs, as a case not yet solved.
It was to be met within 1.2 %. The Newton corrections on G3 stall near 10⁻⁹
there, although the residual reaches 10⁻¹⁸. G2 was solved with `--tol=1e-10` and G3 with `--tol=3e-9`.

The walk's coarse grid G1 is not accurate enough by itself. At D = 6, raising one setting at a time on G1 moves the
period by:

| setting | change of the period |
|---|---:|
| pieces 20 to 24 | −4×10⁻⁹ |
| n0 20 to 23 | −4×10⁻⁹ |
| k 50 to 60 | +2×10⁻¹¹ |
| nn 24 to 27 | +1.1×10⁻⁵ |
| nf 18 to 21 | +1.9×10⁻⁵ |

Below D = 6 the error of G1 grows and jumps from one D to the next (walk states on G1 and on W at the same D):

| D | G1 minus W |
|---:|---:|
| 5.9568 | −1.0×10⁻⁴ |
| 5.9058 | −2.3×10⁻⁵ |
| 5.856 | +4.6×10⁻⁶ |
| 5.8085 | +7.5×10⁻⁶ |
| 5.7925 | −1.4×10⁻⁴ |

A start extrapolated from G1 states carries this noise into the next solve. The walk's steps in D shrank for that
reason, and on W they grew again.

## 4. The stall near D = 4.69, and its cause

The first walk reached D = 4.69 (period 20.964761442057). At D = 4.6848 it started at residual 1.6×10⁻⁶, stopped at
1.9×10⁻⁷ and refused every damped step.

**The cause is the damping test of the program's Newton loop.** It accepts a step of length λ when the next correction,
found with the same matrix, is shorter than 1 − λ/2 times the step. Here the full step takes the residual from
1.6×10⁻⁶ to 1.5×10⁻¹¹, but that next correction is 1.196 times the step, so the step is refused. The part of the
residual that the matrix does not predict falls as λ² down to λ = 10⁻⁴, so the matrix is not at fault.

| From the walk's start at D = 4.6848 | result |
|---|---|
| grid W, the program as it is | stops at residual 1.9×10⁻⁷ |
| grid W with 40 pieces | stops the same way |
| grid G2 | stops the same way |
| grid W, every full step taken | solved, period 20.997335940761 |
| grid W, a step also accepted when the residual falls tenfold | solved, period 20.997335940784 |

The grid is not the cause: at D = 4.69, G2 from W's state agrees with W within 4.6×10⁻⁹.

`flow_seven.patch` adds two keys, `drop=10` (the rule in the last row) and `full=1e-9`: a step is also accepted when it
leaves the residual under 10⁻⁹. The second is needed from D = 4.6292 on, where each full step leaves a residual near
10⁻¹¹ that the first rule does not cover. `flow_seven.py` passes both to every solve. `flow_seven.py stall` runs the
start at D = 4.6848. Its corrections bottom out between 10⁻¹¹ and 10⁻¹⁰, short of the tolerance, and the check takes the
period there. With `--mutate=damp` both rules are off and it exits 1. The program in the repository is unchanged.

Its second engine, `engine=multi`, does get through from the same start. It ends at a period 6×10⁻¹² from the full-step
one, and reports no convergence because the corrections stop at 6×10⁻¹¹, above the tolerance of 10⁻¹¹ asked of it.

**The walk then reaches D = 4.6166** (period 21.43142851, one solve, not accepted) and stops at 4.6149. The steps in D
had shrunk from 0.005 to 0.0017. At 4.6149 twelve full or half steps leave the residual between 2×10⁻¹¹ and 3×10⁻⁹,
with corrections between 9×10⁻⁷ and 2×10⁻⁵ that do not settle. Newton's method converges there only from closer than
the walk's starts. The walked periods stay smooth: from D = 4.937 to 4.6166 their third divided differences lie between
−0.62 and −0.42, the wider values where the steps in D are smallest.

**Acceptance fails past the old stall.** At D = 4.7668 and 4.69, G2 from a start moved up solves, within 1.1×10⁻⁸ of the
walk (20.491804973326 and 20.964761431993). G3 from a start moved down does not converge at either D, with `drop=10`
alone or with `full=1e-5`. With the second its corrections swing between 10⁻⁶ and 10⁻² for 24 and 17 iterations.

**Solutions 5 and 6** crossed D = 4.7 on the coarser G1 with the same program, so a finer grid is not what they had.
Near D = 4.7 solutions 6 and 7 have almost the same cone exponent (1.152 and 1.154) and largest central field (3.10 and
3.13). They differ in period, 17.99 against 20.96, so solution 6 has less of it over which an error can grow. That this
is why its steps pass is not tested.

## 5. Growing modes at D = 5 and 6

Solution 7 has 13 growing modes above the light cone's rate at D = 5 and at D = 6, on G2 and on G3. At each D there are
14 real rates. They agree on the two grids within 2.0×10⁻⁹ at D = 5 and 1.1×10⁻⁸ at D = 6. The smallest of them times
the half period is the cone's value, 1.098589 at D = 5 and 0.963189 at D = 6, within 2×10⁻⁴. It belongs to the cone and
is no mode. Complex rates with a positive real part differ between the grids and are not counted. The program is that of
[GROWTH_LOW_D.md](GROWTH_LOW_D.md) section 9 (`flow_seven.py modes` and `count`, table `flow_seven_modes.csv`). The
count of 13 expected at D = 4 is not tested.

## 6. How far a residual fixes the period

The drift is how far the period can move per unit of the largest residual, from the Newton matrix
(`flow_seven.py drift`, which adds a command to a copy of the program through `flow_seven.patch`).

| D | drift |
|---:|---:|
| 9.3 | 2.7×10¹⁷ |
| 7 | 1.4×10¹⁹ |
| 6 | 2.8×10²⁰ |
| 5 | 6.7×10²¹ |

These are worst cases, and each is far above what the solves show: they agree within 2×10⁻⁸. A small residual by
itself therefore says nothing about the period. The acceptance rests on the moved starts on two grids.

## 7. What did not work

A start built without a walk, from two shorter solutions, cutting the longer rest in its middle and inserting the piece
by which it exceeds the shorter one. Newton's first step had length 0 in all three tries: solution 6 at D = 4 and 4.5
from solutions 4 and 5 (residual 1.65 and 0.92), and solution 7 at D = 7 from solutions 5 and 6 (residual 273).

## 8. Reproduce

The states and logs are `I1326-flow7-mm5` of choptuik-large-d-raw2. From the repository's root:

```sh
python3 solver/newmath/flow_seven.py check
python3 solver/newmath/flow_seven.py count
python3 solver/newmath/flow_seven.py plot --check
cargo build --release --manifest-path solver/newmath/flow_period/Cargo.toml
P=solver/newmath/flow_period/target/release/flow_period
R=../choptuik-large-d-raw2/I1326-flow7-mm5
python3 solver/newmath/flow_seven.py table $R
python3 solver/newmath/flow_seven.py modes $R/rates/k7 6 5 --bin=$P
python3 solver/newmath/flow_seven.py known $R/in/s6_7.txt $R/known --bin=$P
python3 solver/newmath/flow_seven.py build ../flow-seven
Q=../flow-seven/target/release/flow_period
python3 solver/newmath/flow_seven.py drift $R/sol/s7_5_G3_down.txt --bin=$Q
python3 solver/newmath/flow_seven.py stall $R/in/s7_4.6848_walk_start.txt ../flow-seven-stall --bin=$Q
```

`walk $R --bin=$P` and `moved $R 7 --bin=$P` make the states again. The walk on W adds `--grid=W --tol=2e-9` to `walk`,
and below D = 4.69 takes `--bin=$Q --gap=0.01 --step=0.005 --max-step=0.03`.
The rates outputs under `rates/k7` are `rates <state> count=32` of the program of `I1326-growthdd`.

At D = 5 the accepting solves are `moved $R 5 --only=G2 --bin=$P --tol=1e-10` and the same with `--only=G3` and
`--tol=3e-9`. Planted faults that exit 1: `check --mutate=grid`,
`side`, `period`, `rule` and `drift`, `count --mutate=mode`, `cone` and `grid`, `known --mutate=known`, and
`drift --mutate=drift` and `stall --mutate=damp`.
