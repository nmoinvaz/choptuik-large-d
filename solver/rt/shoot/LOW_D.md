# A solution followed toward D = 3 with `rtshoot`

How to take one of the echoing solutions from its center-series states to low D (#1326). It carries solution 3 from D
9.4 to 3.0026. It does not yet carry solution 4 from D 9.5. The numbers are numerical evidence. "Points" are the points
in time, M.

**What decides.** The equations fix the period only through the solution being smooth at the light cone. A solution that
is not differs from the right one by a high power of the distance to the cone, and the equations see that only at the
last node. So there are 2M - 2 weak directions, or a few less, along which they hold almost as well. With the last node
at 0.9, 0.85 and 0.8, solution 3 at D 7.9 has the smallest singular value 3.3e-18, 1.9e-16 and 1.6e-15. The power falls
with D, so the solve gets easier on the way down: 4.3e-20 at D 9.1, 3.4e-18 at D 7.9, 1.7e-16 at D 7, 5.5e-12 at D 4.7,
8e-9 at D 4.

**The start must be better than that.** An error in the state shifts the small singular values, by about 1e-12 times its
size (solution 4 at D 10). There the smallest one fell from 9e-17 to 1.5e-25 as the solves made the state cleaner, so
one reading from one state says little, and no bound on it serves as a rule.

What tells the starts apart is ω₃⁺ against the constraint. At a node the constraint, with ω₁'s ξ-derivative taken out,
gives ω₃⁺ from the other unknowns. `rt_omega3.py START` prints the largest difference and exits 1 above 1e-6:

| solution 3, D | ω₃⁺ off by | result | solution 4, D | ω₃⁺ off by | result |
|---|---|---|---|---|---|
| 12.5263 | 7.4e-8 | solved | 13 to 16 | 3.5e-9 to 2.5e-8 | solved |
| 12 | 1.1e-7 | solved | 12 | 1.9e-7 | solved |
| 11.4 | 1.7e-7 | solved | 11 | 3.7e-6 | solved; the walk from it is 6.6e-6 off at D 10.5 |
| 10.7 | 3.3e-7 | solved | 10 | 2.3e-4 | 8.6e-7 off |
| 9.4 | 1.3e-6 | solved; the walk from it holds | 9 | 5.5e-4 | 1.2e-5 off |

These starts came from the converter before its correction (section 6). A start made now must pass this check too.

The harmonics do not tell them apart. The top quarter of them on 48 points is 1.2e-8 for solution 4 at D 10.5, which is
6.6e-6 off, and the same for solution 3 at D 7.9, which is right to 3e-9. Solution 3 holds up to 1.8e-7, at D 6.4.

**More digits did not help.** At one state of solution 4 at D 10, sixteen singular values from 6.4e-22 to 3.4e-12 are
equal in all four printed digits in double-double and quad-double. From a start 4.3e-6 off in Δ, four quad-double
Jacobians at the stage 1e-25 did not converge. Stages below 1e-25 were not tried in quad-double from there.

**A walk needs solves that remove the start's error.** Solution 3's do: its predictions at D 9.1 and 8.8 were 5.9e-7 and
3.5e-6 off, and its points there meet the series to 1.9e-10 and 2.1e-9. Solution 4's do not. Walked from D 9.5 on 48
points with the stage 1e-19, it is off the series by

| D | the prediction | the solved point |
|---|---|---|
| 9.5 | converted start | 5.9e-7 |
| 9.25 | 8e-7 | 1.8e-6 |
| 9 | 6.9e-6 | 7.0e-6 |

(at D 9.25 against the series values around it, to 1e-7). At D 9 the offset is the prediction's: the polynomial through
six states weights the last three with 4.1, -4.8 and 2.3 and so turns their offsets into 6.3e-6. The walk was stopped
there. Both forecasts made before it missed: that the offset does not grow, and that it stays below 6e-6 at D 9.

`newton --noise` solves the strong directions to rounding and the weak ones in stages, each trusting the equations to a
finer level, with the constraint and the start as the other two groups of rows.

## 1. The program

`solver/rt/shoot` is the solver, `solver/rt/rt_low.py` runs it, `solver/rt/series_to_rt.py` makes the starts, and
`solver/inner_conv/series_low.py` solves the series.

```
cd solver/rt/shoot
RUSTFLAGS="-C target-cpu=native" CARGO_BUILD_JOBS=4 nice cargo build --profile quick --locked --features large-sizes
```

It needs about 10 GB of memory and takes 5 to 15 minutes. `large-sizes` adds 128, 192 and 256 points, needed below D
3.35. Python needs numpy and scipy.

## 2. Six series states

Six solved series states about 1 apart or closer (solution 3: D 9.4, 10, 10.7, 11.4, 12, 12.5263). M 41 or more, at the
J where the J step is below 1e-7.

Turn each into an RT start, one thread and one to five minutes each:

```
python3 solver/rt/series_to_rt.py STATE.txt 12 start/12.rts
```

It must end with exit 0 and print "ok". It finds the range of the lapse and the number of points in time itself. Look at
"harmonics to N kept, floor of the rest" and compare the floor with the table above. More points in time do not lower
it: at D 9 solution 4's is 4.1e-5 on 128 points and 2.1e-4 on 256.

## 3. Solve the six states

```
python3 solver/rt/rt_low.py seed OUT 4 8=start/8.rts 8.5=start/8.5.rts ... --exe=RTSHOOT --threads=4
```

Each must solve, with Δ within 1e-7 of its series value ("from the source") and "rows" below 3e-7. "rows" near 2e-6
means that neither the equations nor the constraint fixes Δ, only the start: solution 4 at D 10 and solution 6 at D 15
to 17 do this. Such a seed is as good as its start, and a walk from it goes wrong.

**The test before a walk.** Solve the lowest seed again with `--kick=1e-5` added to `rtshoot newton`. It moves the start
along the weakest directions, in the combination that moves Δ most, and prints how far. Δ must come back to 1e-7.

## 4. Walk down

```
python3 solver/rt/rt_low.py walk OUT 4 7.6 7.3 7 6.7 6.4 6.2 6 5.8 5.6 5.4 5.2 5 4.85 4.7 4.6 4.55 4.5 4.45 4.4 ... --exe=RTSHOOT --threads=4
python3 solver/rt/rt_low.py fine OUT 4 7.6 7 6.4 ... --exe=RTSHOOT --threads=4        the same D on more points
python3 solver/rt/rt_low.py nodes OUT 4 7 6 5 4.4 4 ... --up=1 --exe=RTSHOOT --threads=4        the second setting
```

`walk` predicts each state from the six nearest solved ones, with a polynomial in 1/D, below D 3.5 in √(D - 3) with W =
√(D - 3) ω₁ in place of ω₁. It goes to more points when the top quarter of the harmonics or the constraint passes 1e-6
(`--top`, `--constraint`); solve the point where that happened again with `fine`. It sets the nodes by the number of
points, 0.07 and 0.9 at the ends up to 96 points, 0.06 and 0.9 at 128, 0.042 and 0.915 at 192, and stops with exit code
1 when they are too far in (notes/RT_FORMULATION.md 17.8). Run again with the same OUT, it goes on where it stopped.
Everything is in OUT/walk.jsonl, and each solve's log lies beside its state.

What `walk` runs at each point (`--weak` is 2M + 32):

```
rtshoot predict PRE STATE x6 --to=D --by=1/D
rtshoot newton PRE NEW --kc=120 --ks=240 --weak=128 --fast=1 --iter=8 --noise=1e-12,1e-19,1e-26 --tau_c=1e-9 --pass=1e-4 --tol=1e-8
```

`--fast=1` factors the Jacobian in float64 and takes exact derivatives only along the directions with singular values
below 1e-8. Below 1e-14 the last stage factors it in double-double.

The steps in D that worked for solution 3:

| D | points | step in D | seconds, 4 threads |
|---|---|---|---|
| 9.1 to 7 | 48, checked on 64 | 0.3 | 100 to 200 |
| 6.7 to 5 | 64 | 0.3, then 0.2 | 170 to 200 |
| 5 to 4.55 | 64 | 0.15 | 190 to 210 |
| 4.5 to 4.05 | 64 | 0.05 | 92 to 165 |
| 4 to 3.35 | 96 | 0.05 | 74 to 90 with the present program |
| 3.3 to 3.14 | 128 | 0.04 to 0.02 | 167 to 192 |
| 3.12 to 3.067 | 192, checked against 128 | 0.02, 0.013 | 434 to 465 |
| 3.05 to 3.0026 | 192 | 0.017 to 0.0006 | 487 to 1676, 906 to 995 with the present program |

At D 4.4 a step of 0.15 was refused, since the guess was 5e-4 off; 0.05 solved. On the move to more points take half a
step first: at D 3.3 the first solve on 128 points was refused, D 3.3245 and then D 3.3 solved. At D 3.037 the first
solve was refused too, with D 3.05 the lowest state; D 3.0433 and then D 3.037 solved. `walk` takes the half step by
itself.

**The maximum.** Solution 3's Δ rises to 14.97754 ± 0.00003 at D 3.0675 and falls again below. This is the top of the
polynomial in √(D - 3) through the five points on 192 points, D 3.05, 3.067, 3.08, 3.1 and 3.12. The ± is the change
when D 3.067, the point next to the top, is left out. Leaving out any other one changes it by 1.5e-6 or less.

## 5. When a point counts

`python3 solver/rt/rt_low.py table OUT --series=CSV` applies the first five of these and exits 1 when one fails. The
last three are read by hand.

- 64 points or more, exit 0, "rows" below 3e-7, the constraint below 1e-6.
- Δ meets the polynomial in 1/(D - 2), below D 3.5 in √(D - 3), below D 3.15 in ln(D - 3), through its eight nearest
  neighbors to 2e-5 (1e-3 at the two ends). Solution 3's points in steps of 0.05 meet it to 1e-7. The logarithm came in
  after D 3.028 failed the rule in √(D - 3), by 3.0e-5; in ln(D - 3) it misses by 7.8e-8, and its second setting agrees
  to 4.7e-13. So the variable was tested on stored points of solutions 1 and 2, which had no part in the choice, thinned
  to solution 3's D (`python3 solver/rt/rt_low.py rule`, control `--mutate=swap`). The worst miss below D 3.15, the two
  lowest points left out:

  | | points | √(D - 3) | ln(D - 3) |
  |---|---|---|---|
  | solution 1 | 55 | 2.2e-5 | 1.3e-7 |
  | solution 2 | 52 | 9.0e-6 | 2.5e-7 |
  | solution 3 | 69 | 3.2e-5 | 5.5e-6 |

  At the lowest point the logarithm is not always better: solution 3 misses there by 1.4e-4, in the root by 2.9e-5. So
  the limit at the ends stays, and the lowest point needs its second setting.
- Every second value agrees to 1e-6: the next lower number of points, the second setting, the series at the same D.
- Below D 3.0026, where 192 points no longer keep the constraint, a point needs three things: (a) 256 points, their
  constraint below 1e-6 and the last step below 1e-7; (b) a second setting on 256 points that keeps the constraint too
  and agrees to 1e-7; (c) a converged solve on 192 points within 1e-7, at any constraint. The last one confirms nothing.
  It measures what the number of points does, and it goes into the error. Controls: `--mutate=limit`, `step`, `other`,
  `far`, `fewer` and `none`.
- The point has a second setting or a series value, or lies between two points that have one. So the lowest point needs
  its own: the limit at an end, 1e-3, does not see an error of 1e-4. A second setting confirms a point only when its own
  constraint is below 1e-6 too (control `--mutate=second`). If it is not, the point needs another second value, and
  lying between two others does not help it (`--mutate=own`). A value on 192 points and one on 256 confirm each other
  when both constraints are below 1e-6 and the step is below 1e-7.
- A second setting has other nodes and other orders of both end series than every other solve of the point. The table
  reads them from the records and the logs and refuses a repeated one (`--mutate=nodes`, `orders`) and a missing log.
  Down to D 3.0021 a second setting also weighs the constraint ten times less (`--tau_c=1e-8` for 1e-9). From D 3.0017
  down it differs in the nodes and the orders only, not in the weight, and the table prints "same weight". That is a
  weaker test. The reason: with the lighter weight the constraint came out 26 times larger at D 3.0026 on 192 points and
  42 times larger at D 3.0021 on 256, so 2e-6 to 7e-6 was expected at D 3.0017, over the limit of 1e-6. This was fixed
  before the solve.
- A second setting starts from the solved state, which is almost a root of the new system already: at D 3.067 |F| was
  5.8e-14. So it tests the nodes and orders, not the root. For the root, move the start with `--kick`: at D 3.067 on 128
  points, Δ moved by 3.2e-7 came back to 14.9775250049, 1.6e-9 from the value on 192 points.
- The start does not decide Δ. A solve from the solved state itself, or from a state of the series, says nothing here.
  For solution 3 three things show it below D 8, where the walk leaves the series:

  - Kicks at D 7.9 on 48 points came back: moved by 2.0e-7, to 2.6e-11 of the value on 64 points. At D 8.5 and 9.1 they
    did not: moved by 7.5e-7 and 7.8e-7, Δ stayed 9.4e-7 and 7.8e-7 off. There the period is the series'.
  - Every start of the walk was off itself, by extrapolation, and in both directions ("start off by" in the table's
    print):

    | D | start off by | then off the polynomial by |
    |---|---|---|
    | 7 | +3.4e-6 | 2.7e-8 |
    | 6.4 | +2.0e-5 | 2.9e-8 |
    | 5 | -4.0e-4 | 3.7e-6 |
    | 4.55 | +4.9e-4 | 1.6e-7 |
    | 3.5 | -4.9e-5 | 1.8e-8 |
    | 3.05 | +4.8e-5 | 7.1e-8 |
    | 3.0145 | +2.6e-4 | 1.2e-6 |
    | 3.0065 | -1.2e-4 | 2.0e-6 |

    A period kept from the start would be off the polynomial by the size of the second column.
  - Kicks of 1e-5 in Δ at D 3.0065 on 192 points came back: from +1e-5 to +2.1e-12, from -1e-5 to +1.9e-12 of the walk's
    value. D 7 on 64 points is checked along its weakest direction only: moved by 1e-4 both ways along it, 4.8e-8 in Δ,
    it came back to 1.2e-10. With Δ off by 1e-5 it does not solve.
- One RT point of the walk, not a seed, meets a series point at the same D to 1e-7, before the walk goes below the
  series.
- The constraint falls by 100 or more on the next number of points (solution 3, D 7.3: 2.4e-10 on 48 points, 2.3e-13 on
  64). A false root keeps it: the one known for solution 2, at D 3.43, has 0.23.

By these rules 69 of solution 3's points count, D 9.1 to 3.0017 (`hp/data/points_rt_third.csv`). Below D 3.05 each has
its own second value or lies between two that have one. `python3 solver/rt/rt_walk_compare.py
hp/data/points_rt_third.csv --solution=3` checks a walk's rows against the series rows at their D and against the
polynomial through the four rows before them (exit 0; `--mutate=shift` exits 1). The lowest points:

| D | points | Δ | constraint | second setting off by | its constraint | 192 points off by | their constraint | off the polynomial in ln(D - 3) | seconds |
|---|---|---|---|---|---|---|---|---|---|
| 3.01 | 192 | 14.617134882939 | 9.1e-8 | 3.3e-13 | 2.8e-7 | | | 1.2e-7 | 1269 |
| 3.008 | 192 | 14.557155325215 | 1.2e-7 | none | | | | 1.7e-6 | 1676 |
| 3.0065 | 192 | 14.501366012029 | 1.2e-7 | 9.9e-13 | 3.4e-7 | | | 2.0e-6 | 1561 |
| 3.005 | 192 | 14.432334421360 | 8.5e-8 | 1.6e-12 | 3.4e-7 | | | 1.2e-6 | 1603 |
| 3.004 | 256 | 14.376231681234 | 1.3e-10 | 1.6e-11 | 4.8e-6 | 1.5e-11 | 1.3e-7 | 1.3e-6 | 1036 |
| 3.0032 | 256 | 14.323548598529 | 5.2e-10 | 2.7e-10 | 2.3e-5 | 1.7e-10 | 5.3e-7 | 2.3e-6 | 1112 |
| 3.0026 | 256 | 14.278081783822 | 8.3e-10 | 3.3e-10 | 2.5e-5 | 4.1e-10 | 9.5e-7 | 7.2e-6 | 1185 |
| 3.0021 | 256 | 14.235033532995 | 1.2e-8 | 1.2e-12 | 5.1e-7 | 9.4e-10 | 8.6e-6 | 1.9e-5 | 3467 |
| 3.0019 | 256 | 14.216141226255 | 2.0e-8 | none | | none | | does not count | 1314 |
| 3.0017 | 256 | 14.196078556044 | 1.9e-8 | 4.0e-13 | 3.0e-8 | 6.1e-8 | 2.0e-5 | 1.4e-4, at the end | 1480 |

- D 3.004, 3.0032 and 3.0026 count by their two numbers of points. The solves on 256 points started from the states on
  192, so they test the number of points, not the root. The root is that of the walk on 192 points, from extrapolated
  starts off by 6.8e-5, 1.4e-4 and 2.4e-6. Their second settings use 192 points and break the
  limit of the constraint.
- D 3.0021 counts by its second setting on 256 points. 192 points refused it from the extrapolated start and solved it
  from the state on 256 points, over the limit of the constraint. That solve too tests the number of points, not the
  root, and confirms nothing.
- D 3.0017 counts by a weaker second setting: other nodes and orders, the same weight of the constraint. Its error,
  6.1e-8, is the difference of 192 points, whose solve had settled (last step 2.6e-11).
- D 3.0019 is only a step of the walk to D 3.0017 and was not tested. The table leaves it out by `--skip=3.0019` and
  fails without that. Leaving it out makes a wide gap: D 3.0021 then misses the polynomial by 1.9e-5, just inside the
  limit of 2e-5. With D 3.0019 in, it misses by 6.4e-7.
- The seconds from D 3.004 to 3.0026 are those of a start from the solved state on 192 points. From D 3.0021 down the
  starts were extrapolated: 4 threads and a load of 32 to 35 at D 3.0021, 8 threads at D 3.0019 and 3.0017.
- The second setting at D 3.008 was stopped to make room for another run. It did not fail, and the point counts by those
  at D 3.01 and 3.0065.
- From D 3.05 to 3.005 no point has been compared with another number of points: both settings use 192. The five
  comparisons below, 1.5e-11 to 6.1e-8, are the only ones at D 3.05 or less. The next D with one is 3.067, where 128
  points are 1.6e-8 off with a constraint of 1.1e-5.

## 6. What failed

- Plain Newton at D 6.7 and 4.5: refused, |F| 1.4e-5 and 1.9e-4.
- The last stage with float64 factors above D 7: the errors of the weak part, about 1e-18, are as large as the smallest
  singular values. Exact factors solved the same start at D 7.9.
- Solution 4 from seeds at D 11 to 16: at D 10.5 it was 6.6e-6 off with exit 0, at D 10 it was 3.9e-5 off. From the
  series' own state at D 10 it stays within 1e-6 of the series value, but with "rows" 2e-6, so that shows nothing.
- Solution 4 from D 9.5 downward: 7.0e-6 off at D 9. A solve of the converted state at D 9 is 1.2e-5 off.
- The starts of solution 4 in the two items above were faulty at D 11 and below. The converter took M samples of t on
  each line of ξ, which folded the high harmonics of ω₃⁺ onto the low ones, by up to 5.5e-4 at D 9. `rt_shoot_map.py`
  now takes eight times as many and refuses a line that moves when they are doubled. From a clean start at D 9, 64
  points fix Δ only to about 1e-6: moved by 1.8e-6, it came back half way.
- A kick at D 11 on 48 points: Δ moved by 2.5e-6 and was still 2.0e-6 off after the stage 1e-26. So the solved states of
  solution 4 at D 9 to 16 check the state at a given Δ. They do not check Δ, which they take from the series' start. The
  logs are in `dh370/x7/` of raw I1326-lowd-mm5, with the start states.
- What leaves Δ open there is one direction. Its singular value is 1.5e-25 on 64 points, a factor 8e5 below the ninth
  smallest; solution 3's lies 1400 to 2800 below at D 8.5 to 7. The difference of the two solved states at D 9, 9.2e-7
  apart in Δ, stands in for the singular vector here:

  | | |
  |---|---|
  | Δ per unit length | 0.14, of 0.18 for all directions below 1e-14 together |
  | overlap with the time shift, with dz/dD, with the state itself | -0.20, -0.87, +0.88 |
  | left after taking those three out | 0.42 |
  | share of the harmonics 0, 1, 2, 10 | 0.95, 0.26, 0.13, 2.5e-4 |
  | share of each node, of the light cone | 0.27 to 0.35, 0.18 |
  | change of the constraint per unit length | 1.2e-8, against 6e-3 for the kick along all the weak directions |

  So it is smooth and spread over the whole range, no symmetry, and the constraint does not see it. For Δ to 1e-7 the
  equations must hold to about 1e-31, which is below double-double.
- The cut at 1e-3 for solution 4 at D 8 and below. One weak direction has a singular value that follows the size of the
  state's top harmonics. It rose above the cut between two Newton steps and was then solved as a strong one. The solve
  stalled at D 8 (strong steps 6e-9, 1e-9, 8e-10; with the cut below 4e-11, 4e-17, 1e-22) and blew up at D 7. The next
  value above hardly moves from step to step, so there is a gap, and `--cut=7e-3` lies in it:

  | D | points | the two largest below | the two smallest above |
  |---|---|---|---|
  | 8.5 | 64 | 2e-9 to 2e-7, 2.2e-6 to 7.0e-5 | 8.6e-3, 2.3e-2 |
  | 8 | 48 | 3e-7 to 3.6e-6, 6.8e-4 to 1.3e-3 | 9.3e-3, 2.6e-2 |
  | 7.5 | 64 | 5e-9 to 6e-8, 8.8e-6 to 2.7e-5 | 8.8e-3, 2.5e-2 |

  Look at "next" in the log before a run: the cut belongs well below it, and the count of weak directions must stay the
  same, 2M - 2 for solution 3 and 2M - 1 for solution 4, whose extra one is the direction that changes Δ.
- Solution 4 with Δ held fixed (`--hold`, branch wip/i1326-lowd-hold, not in main): a miss, and with it solution 4 by RT
  is closed. All other unknowns are solved at a given Δ. One residual R is left, along the left null vector of the
  Jacobian, and the solution's Δ is R's zero. The test was D 8.5 on 64 points, from a Δ 6.04e-6 below the series'
  5.447632835. It had to come back within 1e-7 with the state settled. The table has the zero of R by each Jacobian's
  last step, as Δ less the start's (right: +6.0e-6):

  | Jacobian | 1: double-double | 2: residual in quad-double | 3: as 2, without the stage 1e-20 | 4: as 2, again |
  |---|---|---|---|---|
  | 1 | +1.5 | +8.4e-5 | +1.9e-3 | +8.4e-5 |
  | 2 | -1.8e-7 | +3.5e-5 | +2.3e-5 | +3.5e-5 |
  | 3 | +2.1e-5 | +2.3e-5 | +7.1e-9 | +2.3e-5 |
  | 4 | -5.0e-8 | -3.1e-3 | +2.0e-6 | -3.1e-3 |
  | 5 | +1.5e-6 | -1.1e-4 | -7.0e-9 | -1.1e-4 |
  | 6 | | +5.2e-6 | +1.3e-5 | +8.5e-6 |
  | 7 | | | | +5.0e-6 |
  | 8 to 14, at the new Δ | | | | +5.0e-6, -3.1e-5, +6.3e-6, +3.8e-6, +5.0e-6, -8.0e-5, +5.0e-6 |
  | last step of the state | 4.0e-6 | 5.0e-7 | 2.2e-5 | 2.9e-6 |
  | ended by | me | a full disk | me | the time limit |

  Run 4 settled once, at the start's Δ (Jacobian 7, last step 2.6e-8), and pointed to +5.0e-6: the right way, 1.0e-6
  short. At the Δ it moved to, seven Jacobians did not settle the state (steps 1.5e-6 to 3e-4). A run before these that
  went to the stage 1e-32 with its first Jacobian left the solution (exit 1). What was measured on the way:

  - R's slope in Δ is 1.3e-25 to 3.2e-23 in most Jacobians after the first and changes from one to the next. In five of
    the quad-double ones it is 1e-18 to 5e-15, and the zero then stays where Δ is, whatever R says.
  - R's rounding is about 1e-30 in double-double, which leaves Δ open by 1e-7 to 1e-5. In quad-double R moved by 6e-32
    while the state moved by 1.8e-8, which is 3e-8 in Δ.
  - More digits alone change little: at the stage 1e-20 the state settled to 2.4e-7 in double-double and to 1.8e-8 in
    quad-double, and both gave +2.3e-5. That stage leaves the directions of singular values below 1e-16 at the start's
    values, about 90 of 126. The stage 1e-24 lets go all but those below 1e-20, and there the steps stop falling.
  - So the precision that would close it is not known, nor what keeps the state from settling.
  - A Jacobian with double-double factors and the residual in quad-double takes 100 to 190 s on 4 threads of
    macmini-m5-pro in run 4, whose 15 took 38 minutes. A solve would need more than that.
  - Not tried: 96 points in quad-double, and D 8 and 7.5.
- `--hold` on solution 3 at D 7, 64 points, where the answer is known (5.546740588): from 1e-5 off it did not settle.
  From 1.1e-7 off, with R read at the stage 1e-16, its first three zeros were -1.3e-9, +1.1e-9 and -1.6e-9 off. The runs
  from the other side and the control `--mutate=held` were not finished, so this is no pass either.
- 64 points at D 8.2 for solution 3: the solve stays at the stage 1e-19, 1.2e-8 from the value on 48 points. D 8.5, 7.6
  and 7 solve.
- 192 points with the end nodes 0.07 and 0.9 at D 3.1: refused twice. The nodes 0.042 and 0.915 solve it.
- The last node at 0.8 for solution 4 at D 10: the light cone's series diverged there.

## 7. How far this route goes below D 3.0017

Two different things stop a solve there. Only one of them needs more points.

**The start is too far off.** The program stops a solve whose first weak step is 0.5 or more. Smaller steps in ln(D - 3)
cure this:

| start at | from the state at | step in ln(D - 3) | points | first weak step | |
|---|---|---|---|---|---|
| D 3.0026 | 3.0032 | 0.21 | 192 | 0.29 | solved |
| D 3.0021 | 3.0026 | 0.21 | 192 | 0.56 | refused |
| D 3.0021 | 3.0026 | 0.21 | 256 | 0.43 | solved |
| D 3.0017 | 3.0021 | 0.21 | 256 | 0.55 | refused |
| D 3.0019 | 3.0021 | 0.10 | 256 | 0.088 | solved |
| D 3.0017 | 3.0019 | 0.11 | 256 | 0.034 | solved |

So the walk's smallest step is now 0.05 in ln(D - 3) (`--min_ln`) and no longer 0.002 in D, which allowed no half step
here.

**The number of points is too small.** Only more points cure that. It shows in two places:

| D | constraint, 192 points | constraint, 256 points | Δ, 256 less 192 |
|---|---|---|---|
| 3.004 | 1.3e-7 | 1.3e-10 | -1.5e-11 |
| 3.0032 | 5.3e-7 | 5.2e-10 | +1.7e-10 |
| 3.0026 | 9.5e-7 | 8.3e-10 | -4.1e-10 |
| 3.0021 | 8.6e-6 | 1.2e-8 | -9.4e-10 |
| 3.0019 | | 2.0e-8 | |
| 3.0017 | 2.0e-5 | 1.9e-8 | -6.1e-8 |

- The constraint on 256 points is still 50 times below its limit. It does not grow evenly, so no power of D - 3 carries
  it further. A fit of that kind fails on 192 points, where the answer is known. From 2e-8 to 1e-6, D - 3 shrank by a
  factor of 1.4 on 64 points, 2.0 on 96, 2.9 on 128 and 9.5 on 192. With these factors 256 points would reach D 3.0012,
  3.0009, 3.0006 or 3.0002. The factor grows with the number of points, so the lower end is likelier.
- The solve on 192 points that rule (c) asks for ends sooner. Its difference grew 65 times over the last step, to 6.1e-8
  of the 1e-7 allowed. It will probably pass 1e-7 before D 3.0014. This says that 192 points are too few there, not that
  256 are.

What would have to change to go lower:

- 320 points beside 256 would take the place of 256 beside 192. The program would need one more size compiled, and the
  walk its nodes. A Jacobian's time grows with the third to fourth power of the number of points, which makes 2.0 to 2.4
  times that of 256. So a solve would take 34 to 48 minutes on 4 threads from the state on 256 points (17 to 20 on 256),
  and 43 to 60 minutes on 8 threads from an extrapolated start (22 to 25 on 256). The memory, by the square of the
  number of points, would be 13 to 14 GB for 8 to 9. All of this is an estimate, and the build has no time estimate at
  all.
- Or another measure of the number of points in place of (c). For this there is no tested one.

The cost on macmini-m5-pro, 4 threads, below D 3.2:

| points | one Jacobian, s | a solve from a solved state, s | a solve from an extrapolated start, s |
|---|---|---|---|
| 128 | 60 to 82 | | 167 to 190 |
| 192 | 187 to 602 | 434 to 1150 | 487 to 1676 |
| 256 | 657 to 796 | 1036 to 1185 | 3467; on 8 threads 1314 and 1480 |
