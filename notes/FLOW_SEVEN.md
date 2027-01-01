# Solution 7 below D = 9.3 from the flow of one function (#1326)

**Verdict** (*numerical evidence*).

1. Solution 7 is accepted at D = 6 and D = 7, where it was not solved before. The periods are 14.29184997090 and
   11.03354122179, with errors of 3×10⁻⁹ and 2×10⁻⁹.
2. The steps from solution 6 there are 1.91679 and 1.37972. The step rule of
   [PERIOD_CLOSURE.md](PERIOD_CLOSURE.md) section 5 is 0.42 % and 0.54 % above them.

![The step from solution 6 to 7 against D, with the step rule, and the rule's miss in percent](../solver/newmath/flow_seven.svg)

The picture: the solved steps (dots) on the rule (line), and below, how far the rule is from each.

## 1. Method

The program is `solver/newmath/flow_period` ([FLOW_PERIOD.md](FLOW_PERIOD.md)), unchanged. `flow_seven.py` drives it.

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
It was to be met within 1.2 %. The Newton corrections on G3 stall
near 10⁻⁹ there, although the residual reaches 10⁻¹⁸. G2 was solved with `--tol=1e-10` and G3 with `--tol=3e-9`.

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

A start extrapolated from G1 states carries this noise into the next solve. The walk's steps in D shrank for that reason,
and on W they grew again.

## 4. Growing modes at D = 6

Solution 7 at D = 6 has 13 growing modes above the light cone's rate, on G2 and on G3. The 14 real rates agree on the
two grids within 1.1×10⁻⁸. The smallest of them times the half period is the cone's 0.963189, within 2×10⁻⁴. It belongs
to the cone and is no mode. Complex rates with a positive real part differ between the grids and are not counted. The
program is that of [GROWTH_LOW_D.md](GROWTH_LOW_D.md) section 9 (`flow_seven.py modes` and `count`, table
`flow_seven_modes.csv`).

## 5. How far a residual fixes the period

The drift is how far the period can move per unit of the largest residual, from the Newton matrix
(`flow_seven.py drift`, which adds a command to a copy of the program through `flow_seven.patch`).

| D | drift |
|---:|---:|
| 9.3 | 2.7×10¹⁷ |
| 7 | 1.4×10¹⁹ |
| 6 | 2.8×10²⁰ |

These are worst cases, and each is far above what the solves show: they agree to 10⁻⁸ or better. A small residual by
itself therefore says nothing about the period. The acceptance rests on the moved starts on two grids.

## 6. What did not work

A start built without a walk, from two shorter solutions, cutting the longer rest in its middle and inserting the piece
by which it exceeds the shorter one. Newton's first step had length 0 in all three tries: solution 6 at D = 4 and 4.5
from solutions 4 and 5 (residual 1.65 and 0.92), and solution 7 at D = 7 from solutions 5 and 6 (residual 273).

## 7. Reproduce

The states and logs are `I1326-flow7-mm5` of choptuik-large-d-raw2. From the repository's root:

```sh
python3 solver/newmath/flow_seven.py check
python3 solver/newmath/flow_seven.py count
python3 solver/newmath/flow_seven.py plot --check
cargo build --release --manifest-path solver/newmath/flow_period/Cargo.toml
P=solver/newmath/flow_period/target/release/flow_period
R=../choptuik-large-d-raw2/I1326-flow7-mm5
python3 solver/newmath/flow_seven.py table $R
python3 solver/newmath/flow_seven.py known $R/in/s6_7.txt $R/known --bin=$P
python3 solver/newmath/flow_seven.py build ../flow-seven
python3 solver/newmath/flow_seven.py drift $R/sol/s7_6_G3_down.txt --bin=../flow-seven/target/release/flow_period
```

`walk $R --bin=$P` and `moved $R 7 --bin=$P` make the states again. The walk on W adds `--grid=W --tol=2e-9` to `walk`.
At D = 5 the accepting solves are `moved $R 5 --only=G2 --bin=$P --tol=1e-10` and the same with `--only=G3` and
`--tol=3e-9`. Planted faults that exit 1: `check --mutate=grid`,
`side`, `period`, `rule` and `drift`, `count --mutate=mode`, `cone` and `grid`, `known --mutate=known`, and
`drift --mutate=drift`.
