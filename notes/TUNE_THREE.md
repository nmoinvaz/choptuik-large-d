# TUNE_THREE: reach solution 2 in a collapse at D = 4 by tuning three numbers (#1331)

Status: numerical evidence.

From the same starting data, three tuned numbers hold a collapse near solution 2 far longer than one or two. One number
stays to s = 2.2, two to 4.3 and three to 19.7, with the end point tuned each time. The tuned data are 1.2, 2.2 and
2.5 % off. At twice the size of the added shape the values are s = 1.9, 3.5 and 12.2, from 3.5, 4.5 and 4.8 % off.
Data 25 % off stay 4.4 half periods with three numbers. A single Gaussian was not reached.

![the same data with one, two and three tuned numbers](../solver/newmath/tune_three_same5.svg)

The clock is s = −ln R, with R the radius of the slice. One half period of solution 2 is 3.848. "Off" is the largest
difference of the tuned starting data from the solution, as a share of the solution's largest value. A run is near while
its field distance is below 0.1, and it leaves at the first clock past that.

## One, two and three numbers from the same data

The data before tuning are H* + eps S: H* is solution 2 on one slice and S a fixed smooth shape. The two sizes of eps
give the two sets below (`data/tune_three_runs.csv`).

| Numbers tuned | eps = 0.0585: off | leaves s | best scanned s | eps = 0.117: off | leaves s | best scanned s |
| --: | --: | --: | --: | --: | --: | --: |
| 1 | 1.2 % | 2.24 | 2.57 | 3.5 % | 1.92 | 2.24 |
| 2 | 2.2 % | 4.33 | 4.33 | 4.5 % | 3.53 | 3.69 |
| 3 | 2.5 % | 19.72 | | 4.8 % | 12.19 | |

- With fewer numbers the tuned data start closer to solution 2 and still leave sooner. The distance does not explain the
  difference.
- The tuned value of one or two numbers cancels the first one or two growing modes at one clock. "Best scanned" is the
  longest stay over other values near it (`data/tune_three_best_*.csv`, `best`).
- One and two numbers stop because a mode that is not tuned holds part of the data and grows. Three numbers leave only
  because the first number is known to a finite precision.

![the smaller size, with a second set of three shapes](../solver/newmath/tune_three_same.svg)

### The rates at which one- and two-number runs leave

The amplitudes of the three modes are read along runs with very small offsets, so that the growth is linear
(`data/tune_three_leave.csv`, `leave`).

| Numbers tuned | Off | Leaves s | Mode that takes the run away | Its rate in the run | Rate of the mode |
| --: | --: | --: | --: | --: | --: |
| 1 | 0.28 % | 3.69 | 2 | 1.762 | 1.761 |
| 2 | 0.19 % | 6.09 | 3 | 1.085 | 1.113 |

The field distance itself, from 0.02 to 0.1, grows at 1.41 and 1.49. The distance curve alone does not show the rate.

## What the three numbers are

Each tuned number is the amount of one smooth shape in the starting data. X = r/R runs from the center to the past light
cone. The three used first are:

- the strength, a factor on the whole datum H* + eps S;
- the height of a Gaussian at X = 0.5 of width 0.20;
- the height of a Gaussian at X = 0.4 of width 0.50.

The end point of the collapse is tuned beside them, as a fourth number. It only moves where the collapse ends.

Three shapes serve when their effects on the three growing modes are independent enough. Not any three do. Take the
strength and 53 Gaussians: centers 0 to 0.8 and widths 0.10 to 0.50, without S itself. That makes 24804 triples. To
first order, for data with eps = 0.0585 (`data/tune_three_shapes.csv`, `shapes`):

| Tuned data off | Triples | Share |
| :-- | --: | --: |
| under 5 % | 3398 | 14 % |
| under 10 % | 5736 | 23 % |
| over 100 %, of no use | 7105 | 29 % |

The median is 37 % off. In most triples large amounts of the shapes are needed, because they act on the three modes too
much alike or too weakly.

A second triple was solved: Gaussians at 0.1, 0.3 and 0.4 of widths 0.20, 0.30 and 0.15, without the strength (run
tri). It is 1.9 % off, was tuned to s = 5.3 and stays to 6.73, 1.75 half periods. Small changes of its data grow at
2.86, 1.82 and 1.14 (`data/tune_three_rates_tri.csv`, middle of five choices). The second is 3.1 % from its mode's
1.761, so this check exits 1 at its bar of 2 %. c1 passes it.

## Far from solution 2

![data farther from solution 2](../solver/newmath/tune_three_far.svg)

Three numbers are tuned for each curve, from data farther and farther off. How long a run stays is set by how far its
numbers were tuned, and the tuning is harder the farther off the data start.

## Runs

From `data/tune_three_runs.csv`, which also has the earlier two-number runs e2, k1, k2 and kh.

| Run | Solution | Numbers besides the end point | Off | Tuned to s | Leaves s | Half periods near |
| :-- | --: | --: | --: | --: | --: | --: |
| a8 | 1 | 1 | 120 % | 12.1 | 19.17 | 10.9 |
| c1 | 2 | 3 | 2.5 % | 16.5 | 19.72 | 5.1 |
| b3 | 2 | 3 | 4.8 % | 8.7 | 12.19 | 3.2 |
| c3 | 2 | 3 | 19 % | 6.9 | 8.50 | 2.2 |
| c8 | 2 | 3 | 25 % | 14.1 | 16.84 | 4.4 |
| c9 | 2 | 3 | 30 % | 2.4 | 3.69 | 0.9 |
| c4 | 2 | 3 | 36 % | 1.0 | 1.92 | 0.4 |
| tri | 2 | 3 | 1.9 % | 5.3 | 6.73 | 1.75 |
| m1 | 2 | 1 | 1.2 % | 1.9 | 2.24 | 0.6 |
| m2 | 2 | 2 | 2.2 % | 1.9 | 4.33 | 1.1 |
| b1 | 2 | 1 | 3.5 % | 1.4 | 1.92 | 0.5 |
| b2 | 2 | 2 | 4.5 % | 1.4 | 3.53 | 0.9 |

a8 is the known case: solution 1 has one growing mode, and one number reaches it. c8 comes to 9×10⁻⁵ from solution 2.

kh holds the third number at the value that cancels a decaying mode to first order, in place of the third growing mode.
From 3.1 % off it leaves at s = 2.41.

![the first comparison, at unequal distances](../solver/newmath/tune_three.svg)

## Method

The data are H* + eps S plus the tuned numbers and a v. Each tuned number is the strength or the height of a Gaussian
added to the data, and v is the end-point mode. S is a Gaussian at X = 0 of width 0.10.

| Numbers | Shapes tuned |
| --: | :-- |
| 1 | Gaussian at 0, width 0.25 |
| 2 | strength; Gaussian at 0, width 0.50 |
| 3 | strength; Gaussian at 0.5, width 0.20; Gaussian at 0.4, width 0.50 |

`solver/newmath/tune_three.py` solves for them by Newton's method. It reads the amplitudes of the growing modes and of
the end-point mode with their left vectors at a clock T and brings them to zero. T is then moved out stage by stage, 24
stages to a half period. The runs are made by `solver/newmath/flow_cascade` (double-double, past light cone).

The end point is counted as a tuned number of its own. Its mode has rate 0.339. It is not refitted inside the run.

What Newton needed before it converged:

- The numbers are combined by the inverse of their linear response, so that each coordinate moves one mode.
- The fastest mode is brought to zero again at every point that Newton tries, and the response of the slower modes is
  measured there. The plain Jacobian is nearly of rank one: a change that moves the fastest mode also moves the readings
  of the others, through the data's distance from the solution.
- The amplitudes are read at the clock where the run is nearest solution 2. Reading them where the difference has no
  part along the motion (`--clock=motion`) let the response grow without bound far from the solution. The runs a8, c3,
  c4, c9, k1, k2 and kh were made that way.
- Coordinates are turned into numbers with exact decimals. In float64 the round trip moved the first number by 1e-16,
  which ended c1 from s = 13.5 on.
- The stored time steps are at the edge of stability, and a run can move or go wrong at them without stopping. Every run
  uses half steps, and a run that ends early is repeated at a quarter.
- Far data are reached by solving at a small eps and an early clock first, then raising eps, then moving T out.
- From stage 72 on the tolerance is 1e-2 (`--tol`). At the default 5e-4 the end-point amplitude stayed at 5.07e-4.

## How far the tuning went

The double-double limit was not reached. Newton stalled first:

| Run | Stage | s | Largest slower amplitude, before and after a step |
| :-- | --: | --: | :-- |
| c1 | 108 | 17.3 | 2.202e-2, 2.186e-2 |
| b3 | 60 | 9.6 | 1.245e-2, 1.239e-2 |

The response of a slower mode is measured with a small step whose size is set by the second mode. Late on, that is too
small for the third mode. A step sized for the third mode loses the zero of the first, also when the zero is searched at
earlier stages. A better measurement of the response is what a longer stay needs.

## Checks

Precision (`data/tune_three_precision.csv`). The first number of c1 is moved off its solved value, and the clock at
which the run leaves is read.

| Moved by | Leaves at s |
| --: | --: |
| 0 | 19.72 |
| 3.7e-21 | 15.71 |
| 2.4e-16 | 11.87 |
| 1.6e-11 | 8.02 |
| 1e-6 | 4.17 |

The four moves are each a factor 6.4392e4 apart, and the clocks are 3.848 apart: one half period for each factor, as the
fastest rate 2.877 says. `spacing` checks this within 0.01 and fails when given another mode's rate.

Rates (`data/tune_three_rates.csv`). c1's data are moved a little in three ways, and the three growing parts of the
change are read at two clocks one half period apart. Five choices of clock and move size give:

| Mode | Middle rate | Range over the five | Rate of the mode |
| --: | --: | --: | --: |
| 1 | 2.882 | 2.866 to 2.882 | 2.877 |
| 2 | 1.741 | 1.700 to 1.756 | 1.761 |
| 3 | 1.108 | 1.062 to 1.243 | 1.113 |

The range is the spread over those choices, not an error bound. This confirms three growing modes about a tuned collapse
run, as relation R033 says for solution 2.

## Where it fails

- From 36 % off, stage 8 (s = 1.3) was solved and stages 9 and 10 were not.
- From 30 % off, Newton had not converged at stage 18 (s = 2.9) after six steps, and the solve was stopped.
- From 19 % off, Newton found no step that lowers the amplitudes at stage 44 (s = 7.1).
- The time went into these solves. None of them shows that larger data cannot be tuned farther: the 25 % run later
  reached stage 88.

### The Gaussian

The data were taken from solution 2 toward the single Gaussian −1.19 exp(−((X − 0.2)/0.2)²), which differs from it by
72 % (`data/tune_three_gauss.csv`, `full`). The solve is at stage 6, and the response is measured afresh at every step.

| Reading clock | Solved up to, share of the way | Largest singular value of the response | Smallest |
| :-- | --: | --: | --: |
| along the motion | 7.5 % | 1268 | 0.091 |
| nearest | 8.5 % | 46 | 0.215 |
| nearest | 60 % | 288 | 0.049 |

- What stopped the first search, at 0.46 %, was the search and not the data. It is now solved to 60 %.
- The growth of the response to 1268 came from the reading clock.
- Up to 60 % no third direction goes flat, and no precision limit shows. The smallest singular value falls slowly.
- The path was not followed farther. Whether tuned numbers exist at the Gaussian itself is not known.

## Forecast

Written at 2027-01-01 10:56 UTC, before any run.

The hypothesis under test: data that differ from solution 2 by 10 to 30 % at the start, in a smooth shape that is no
mode of it, come to solution 2 when three numbers of the data are tuned, stay one half period longer for each factor
6.4e4 = e^(2.877 × 3.848) in precision, and leave along the three known rates. With one of the three held they do not
come.

| Stage | Forecast | Result |
| :-- | :-- | :-- |
| solution 1, one number, from 20 % off | reached; stays 8 or more half periods | reached from 120 % off, 10.9 |
| solution 2, three numbers, from 1 % off | reached; stays 4; leaves at 2.877 within 5 % | from 2.5 % off, 5.1; 2.88 |
| solution 2 from 10 % off | reached (chance 0.8) | reached, at 19 % |
| solution 2 from 20 % off | reached (chance 0.6) | reached, at 25 % |
| solution 2 from 30 % off | reached (chance 0.35) | reached, for 0.9 half periods |
| solution 2 from a Gaussian | not reached (chance 0.8) | not reached |
| control: two numbers tuned | leaves at 1.113 within 5 %, stays 2 or fewer | 1.085; stays 1.1 |
| control: a decaying mode in place of the third | as with two numbers | stays 0.6 |
| time | the task ends by 17:00 UTC | missed |

"With one of the three held they do not come" is half tested: from data 1 to 5 % off, such runs start near and never get
much nearer.

## Forecast, second round

Written at 2027-01-01 19:30 UTC, before its runs. The shapes were changed twice before any result of one or two numbers,
to hold the tuned data at one distance. The rows stand as written.

| Question | Forecast | Result |
| :-- | :-- | :-- |
| one number, best value | stays to s = 2.0 or less | 2.57: missed |
| two numbers, best values | stays to s between 2.5 and 4.5 | 4.33: held |
| three numbers, tuned to stage 96 (s = 15.4) | stays to s = 18 or more | stage 103, 19.72: held |
| three numbers, each factor 6.4e4 in p1 | one half period more, within 1 % | held |
| rate at which the one-number run leaves | between 1.11 and 1.76 | 1.762: at the upper edge |
| rate at which the two-number run leaves | 1.113 within 10 % | 1.085: held |
| 25 % run, tuned to stage 72 | at least 3 half periods (chance 0.7) | stage 88, 4.4: held |
| another triple at 2.5 % | reached, leaves at the same rates (chance 0.85) | reached; within 3.1 % |
| what stops the Gaussian | the search, not a flat third direction (chance 0.5) | held for the first stop |

The triple first named, Gaussians at 0.3 and 0.6, was replaced by the run tri.

Written at 2027-01-02 01:07 UTC, before the runs at eps = 0.117:

| Question | Forecast | Result |
| :-- | :-- | :-- |
| one number leaves at | s = 2.25 or less | 1.92, best 2.24: held |
| two numbers leave at | s = 3.4 to 4.4 | 3.53, best 3.69: held |
| three numbers, tuned to stage 60 | leaves at s = 10 or more | 12.19, tuned to stage 54 only |

## Reproduce

The tuned numbers are in the raw-data folder `I1331-tune3b-mm5`. Copy its `run/` folder to a work folder W, build the
program, and run these in bash from the repository's root:

```
git clone https://github.com/nmoinvaz/choptuik-large-d-raw2 ../choptuik-large-d-raw2
cp -R ../choptuik-large-d-raw2/I1331-tune3b-mm5/run W
cargo build --release --manifest-path solver/newmath/flow_cascade/Cargo.toml
R="--raw=../choptuik-large-d-raw2/I1331-cascade_dd-dh610 --out=W"
T=solver/newmath/tune_three.py
for n in c1 b3; do python3 $T curve $n --smax=24 $R; done
python3 $T precision c1 --d=0,1e-6,1.5529880e-11,2.4117e-16,3.7454e-21 --smax=24 --csv=data/tune_three_precision.csv $R
python3 $T spacing --csv=data/tune_three_precision.csv --out=W
python3 $T rates c1 --csv=data/tune_three_rates.csv $R
S=12:1e-9:1e-8:1e-7,12:1e-10:1e-9:1e-8,15:1e-9:1e-8:1e-7,15:1e-10:1e-9:1e-8,15:1e-11:1e-10:1e-9
python3 $T rates tri --sets=$S --csv=data/tune_three_rates_tri.csv $R     # exits 1: the second rate is 3.1 % off
python3 $T leave m1t m2t --csv=data/tune_three_leave.csv $R
for n in m1t m2t; do python3 $T curve $n --smax=8 $R; done
A=-4,-2,-1,-0.5,-0.25,-0.1,-0.03,-0.01,0.01,0.03,0.1,0.25,0.5,1,2,4
B=-4,-2,-1,-0.5,-0.25,-0.1,-0.05,-0.03,-0.02,-0.01,0.01,0.03,0.1,0.25,0.5,1,2,4
python3 $T best m1 --offsets=$A --smax=8 --csv=data/tune_three_best_one.csv $R
python3 $T best m2 --offsets=$A --smax=8 --csv=data/tune_three_best_two.csv $R
python3 $T best b1 --offsets=$B --smax=8 --csv=data/tune_three_best5_one.csv $R
python3 $T best b2 --offsets=$B --smax=8 --csv=data/tune_three_best5_two.csv $R
python3 $T summary a8 c1 c3 c8 c9 c4 k1 k2 kh m1 m2 e2 b1 b2 b3 tri m1t m2t --csv=data/tune_three_runs.csv $R
python3 $T shapes c1 tri --runs=data/tune_three_runs.csv --csv=data/tune_three_shapes.csv $R
python3 $T table b1:1 b2:2 b3:3 --out=W --csv=data/tune_three_same5.csv
python3 $T table m1:1 m2:2 c1:3 tri:3 --out=W --csv=data/tune_three_same.csv
python3 $T table k1:1 k2:2 c1:3 kh:w --out=W --csv=data/tune_three_distance.csv
python3 $T table c1:4 c3:4 c8:4 c9:4 c4:4 --out=W --csv=data/tune_three_far.csv
python3 solver/newmath/plot_tune_three.py --check
```

The Gaussian's table joins the raw folder's `gauss/` files:

```
G=../choptuik-large-d-raw2/I1331-tune3b-mm5/gauss
python3 $T join motion:$G/tune_three_gauss.csv motion:$G/tune_three_gauss2.csv motion:$G/tune_three_gauss3.csv \
    nearest:$G/tune_three_gauss4.csv nearest:$G/tune_three_gauss5.csv nearest:$G/tune_three_gauss6.csv \
    --csv=data/tune_three_gauss.csv
```

Solving for the numbers from nothing takes the sequence in the raw folder's `scripts/` and `logs/`: `solve` at a tiny
eps and stage 6, `ramp` to the wanted eps, then `solve` with T moved out.
