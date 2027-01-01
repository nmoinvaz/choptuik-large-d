# TUNE_THREE: reach solution 2 in a collapse at D = 4 by tuning three numbers (#1331)

Status: numerical evidence.

Data 2.5 % away from solution 2 stay near it for four half periods when three numbers of the data and the end point
are tuned. Data 19, 25 and 30 % away also come near it, but were tuned less far and stay 2.2, 1.4 and 0.9 half periods.
With two numbers the run ends early. A single Gaussian was not reached.

![distance to solution 2 with one, two and three tuned numbers](../solver/newmath/tune_three.svg)

All four start 2.5 to 8 % off, from solution 2 plus the same fixed smooth shape. They differ in how many numbers are
tuned. With three, the run comes down to 3e-5 from solution 2 and then leaves along the fastest mode, which grows
because tuning stops at a finite precision. The other three leave before s = 4.

![data farther from solution 2](../solver/newmath/tune_three_far.svg)

Here three numbers are tuned for each curve, from data farther and farther off. How long a run stays is set by how far
its numbers were tuned, and the tuning is harder the farther off the data start.

## Runs

From `data/tune_three_runs.csv`. "Off" is the largest difference of the starting data from the solution, as a share of
the solution's largest value. A run is near while its field distance is below 0.1. "Tuned to" and "leaves" are values
of the clock s = −ln R, and one half period of solution 2 is 3.848 (of solution 1, 1.723).

| Run | Solution | Numbers tuned besides the end point | Off | Tuned to | Leaves | Half periods near |
| :-- | --: | --: | --: | --: | --: | --: |
| a8 | 1 | 1 | 120 % | 12.1 | 19.17 | 10.9 |
| c1 | 2 | 3 | 2.5 % | 11.2 | 15.23 | 4.0 |
| c3 | 2 | 3 | 19 % | 6.9 | 8.50 | 2.2 |
| c8 | 2 | 3 | 25 % | 4.5 | 5.29 | 1.4 |
| c9 | 2 | 3 | 30 % | 2.4 | 3.69 | 0.9 |
| c4 | 2 | 3 | 36 % | 1.0 | 1.92 | 0.4 |
| k1 | 2 | 1 | 5.5 % | 1.6 | 1.60 | 0.4 |
| k2 | 2 | 2 | 7.9 % | 1.4 | 3.21 | 0.8 |
| kh | 2 | 2, third held | 3.1 % | 1.4 | 2.41 | 0.6 |

a8 is the known case: solution 1 has one growing mode, and one number reaches it.

In k1, k2 and kh the tuning cannot go past s = 1.9, because the run ends before that clock. In kh the third number is
held at the value that cancels a decaying mode to first order, in place of the third growing mode.

## Method

The data are H(X) = (1 + p1) (H*(X) + eps S(X)) + p2 B2(X) + p3 B3(X) + a v(X). H* is the solution on one null slice
and S a fixed smooth shape, a Gaussian at X = 0 of width 0.10. B2 and B3 are Gaussians at 0.5 and 0.4 of widths 0.20
and 0.50. v is the end-point mode. The numbers tuned are p1, p2, p3 and a.

`solver/newmath/tune_three.py` solves for them by Newton's method. It reads the amplitudes of the three growing modes
and of the end-point mode with their left vectors at a clock T and brings them to zero. T is then moved out stage by
stage, 24 stages to a half period. The runs are made by `solver/newmath/flow_cascade` (double-double, past light cone).

The end point is counted as a fourth tuned number; its mode has rate 0.339. It is not refitted inside the run.

Four things were needed before Newton converged.

- The numbers are combined by the inverse of their linear response, so that each coordinate moves one mode.
- The fastest mode is brought to zero again at every point that Newton tries, and the response of the slower modes is
  measured there. The plain Jacobian is nearly of rank one: a change that moves the fastest mode also moves the
  readings of the others, through the data's distance from the solution.
- The stored time steps are at the edge of stability, and a run can move or go wrong at them without stopping. Every
  run uses half steps, and a run that ends early is repeated at a quarter.
- Far data are reached by solving at a small eps and an early clock first, then raising eps, then moving T out.

## Checks

Precision (`data/tune_three_precision.csv`). The first number of c1 is moved off its solved value, and the clock at
which the run leaves is read.

| Moved by | Leaves at s |
| --: | --: |
| 0 | 15.23 |
| 2.4e-16 | 11.87 |
| 1.6e-11 | 8.02 |
| 1e-6 | 4.17 |

The three moves are a factor 6.4392e4 apart, and the clocks are 3.848 apart: one half period for each factor, as the
fastest rate 2.877 says. `spacing` checks this within 0.01 and fails when given another mode's rate.

Rates (`data/tune_three_rates.csv`). c1's data are moved a little in three ways, and the three growing parts of the
change are read at two clocks one half period apart. Five choices of clock and move size give:

| Mode | Middle rate | Range over the five | Rate of the mode |
| --: | --: | --: | --: |
| 1 | 2.882 | 2.866 to 2.882 | 2.877 |
| 2 | 1.741 | 1.700 to 1.756 | 1.761 |
| 3 | 1.108 | 1.062 to 1.243 | 1.113 |

The range is the spread over those choices, not an error bound. This confirms three growing modes about a tuned
collapse run, as relation R033 says for solution 2.

## Where it fails

- From 36 % off, stage 8 (s = 1.3) was solved and stages 9 and 10 were not.
- From 30 % off, Newton had not converged at stage 18 (s = 2.9) after six steps, and the solve was stopped.
- From 25 % off, stage 28 (s = 4.5) was solved. Stage 30 failed once, because the run ended before it, and the second
  try was stopped.
- From 19 % off, Newton found no step that lowers the amplitudes at stage 44 (s = 7.1).
- The time went into these solves. None of them shows that larger data cannot be tuned farther.
- A Gaussian: the data were taken from solution 2 toward the single Gaussian −1.19 exp(−((X − 0.2)/0.2)²), which
  differs from it by 72 %. The search followed 0.3 % of the way and failed at 0.46 %. Whether no tuned numbers exist
  there or this search cannot find them is not known.

Not tested: two tuned numbers from data far off, and the rate at which the runs with one or two numbers leave. Those
runs are tuned too briefly to separate a rate.

## Forecast

Written at 2027-01-01 10:56 UTC, before any run.

The hypothesis under test: data that differ from solution 2 by 10 to 30 % at the start, in a smooth shape that is no
mode of it, come to solution 2 when three numbers of the data are tuned, stay one half period longer for each factor
6.4e4 = e^(2.877 × 3.848) in precision, and leave along the three known rates. With one of the three held they do not
come.

| Stage | Forecast | Result |
| :-- | :-- | :-- |
| solution 1, one number, from 20 % off | reached; stays 8 or more half periods | reached from 120 % off, 10.9 |
| solution 2, three numbers, from 1 % off | reached; stays 4; leaves at 2.877 within 5 % | from 2.5 % off, 4.0; 2.88 |
| solution 2 from 10 % off | reached (chance 0.8) | reached, at 19 % |
| solution 2 from 20 % off | reached (chance 0.6) | reached, at 25 % |
| solution 2 from 30 % off | reached (chance 0.35) | reached, for 0.9 half periods |
| solution 2 from a Gaussian | not reached (chance 0.8) | not reached |
| control: two numbers tuned | leaves at 1.113 within 5 %, stays 2 or fewer | stays 0.8; rate not measured |
| control: a decaying mode in place of the third | as with two numbers | stays 0.6 |
| time | the task ends by 17:00 UTC | missed |

"With one of the three held they do not come" is only half tested: from data 1 to 3 % off, such runs start near and
never get much nearer.

## Forecast, second round

Written at 2027-01-01 19:30 UTC, before its runs.

The same data for all: H* + 0.0585 g0_10, which is 3.6 % off before tuning. One number is the strength p1. Two add the
amplitude of a Gaussian at 0.8 of width 0.50. Three add the amplitude of a Gaussian at 0.3 of width 0.20. The end point
is tuned each time. To first order the tuned data are 5.7 % off in all three cases. The guesses for one and two numbers
come from the parts of the data along the modes left untuned, e^(rate x s), scaled by the earlier runs.

| Question | Forecast |
| :-- | :-- |
| one number, best value | stays to s = 2.0 or less (0.5 half periods) |
| two numbers, best values | stays to s between 2.5 and 4.5 (0.65 to 1.2 half periods) |
| three numbers, tuned to stage 96 (s = 15.4) | stays to s = 18 or more (4.7 half periods or more) |
| three numbers, each factor 6.4e4 in p1 | one half period more, within 1 % |
| rate at which the one-number run leaves | between 1.11 and 1.76 |
| rate at which the two-number run leaves | 1.113 within 10 % |
| 25 % run, tuned to stage 72 | at least 3 half periods (chance 0.7) |
| another triple at 2.5 % (bumps 0.3/0.30 and 0.6/0.20) | reached, leaves at the same rates (chance 0.85) |
| what stops the Gaussian | the search (a secant step that stops updating), not a flat third direction (chance 0.5) |

## Reproduce

The tuned numbers are in the raw-data folder `I1331-tune3-mm5`. Copy its `run/` folder to a work folder W, build the
program, and run these in bash from the repository's root:

```
git clone https://github.com/nmoinvaz/choptuik-large-d-raw2 ../choptuik-large-d-raw2
cp -R ../choptuik-large-d-raw2/I1331-tune3-mm5/run W
cargo build --release --manifest-path solver/newmath/flow_cascade/Cargo.toml
R="--raw=../choptuik-large-d-raw2/I1331-cascade_dd-dh610 --out=W"
T=solver/newmath/tune_three.py
python3 $T curve c1 --smax=16 $R
python3 $T precision c1 --d=0,1e-6,1.5529880e-11,2.4117e-16 --csv=data/tune_three_precision.csv $R
python3 $T spacing --csv=data/tune_three_precision.csv --out=W
python3 $T rates c1 --csv=data/tune_three_rates.csv $R
python3 $T summary a8 c1 c3 c8 c9 c4 k1 k2 kh --csv=data/tune_three_runs.csv $R
python3 $T table c1:3 k2:2 k1:1 kh:w --out=W --csv=data/tune_three_distance.csv
python3 $T table c1:4 c3:4 c8:4 c9:4 c4:4 --out=W --csv=data/tune_three_far.csv
python3 solver/newmath/plot_tune_three.py --check
```

Solving for the numbers from nothing takes the sequence in the raw folder's `scripts/` and `logs/`: `solve` at a tiny
eps and stage 6, `ramp` to the wanted eps, then `solve` with T moved out.
