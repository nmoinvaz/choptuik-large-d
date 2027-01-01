# The stored shooting periods of solutions 2 and 3 against the flow program (#1326)

The shooting solver `rtshoot` once reported solution 5 at D = 6 as solved, with a printed error of 10⁻⁷ that was the
width of its prior and a period 10⁻⁴ off ([FIFTH_SOLUTION_RT.md](FIFTH_SOLUTION_RT.md), section 16). This note asks
which other stored periods of that solver could be wrong in the same way.

**Verdict** (*numerical evidence*).

1. How the printed error grows with `--prior` does not tell a wrong period from a right one. At the last noise stage
   it does not grow at all, for a period 10⁻⁴ off as for a right one. At noise 10⁻¹² it grows for both.
2. 99 of the 174 stored periods of solutions 2 and 3 were computed again with the flow program of
   [FLOW_PERIOD.md](FLOW_PERIOD.md), which shares no method with the shooting. One disagrees, solution 3 at D = 3.7, by
   4.8×10⁻¹⁰. From D = 3.3 to 8.5 the allowance is at most 10⁻⁷, so an error like solution 5's would show. Below
   D = 3.3 it grows to 4×10⁻⁵.
3. The stored error of solution 3 at D = 3.7 is too small by a factor of 3.7.
4. 75 points were not compared: 70 toward D = 3 and 5 above D = 10. Nothing is known about them from this work.

![Difference between the flow program and each stored period, by D, for solutions 3 and 2](../solver/newmath/flow_against_rt.svg)

## 1. The test with the prior

Of the 201 stored shooting points of solutions 2, 3 and 4, only those solved with `--noise` have a prior: 64 points of
solution 3 and all 27 of solution 4. Five points of solution 3 (`--cut`) and 103 of solution 2 (plain Newton) have
none, and two have no log. [prior_check_points.csv](../solver/newmath/prior_check_points.csv) lists every point.

The test was one exact Jacobian at the stored state with `--prior` 100 times larger. A ratio of printed errors near
100 was to mark an error that is the prior's. It was first run on four points whose error against the flow program is
known.

| solution, D | off by | printed error, prior 10⁻⁵ | prior 10⁻³ | ratio |
|---|---|---|---|---|
| 5, 6 | −1.0×10⁻⁴ | 8.7×10⁻⁹ | 8.7×10⁻⁹ | 1 |
| 5, 6.25 | −1.8×10⁻⁸ | 3.1×10⁻¹⁰ | 3.1×10⁻¹⁰ | 1 |
| 4, 4 | −1.4×10⁻¹¹ | 1.1×10⁻¹⁰ | 1.1×10⁻¹⁰ | 1 |
| 4, 5 | +4×10⁻¹⁴ | 1.5×10⁻¹⁰ | 1.5×10⁻¹⁰ | 1 |

The test does not tell them apart, so it was not run on the 201 points. At noise 10⁻¹² the same comparison gives:

| solution, D | off by | ratio |
|---|---|---|
| 5, 6.25 | −1.8×10⁻⁸ | 100 |
| 4, 4 | −1.4×10⁻¹¹ | 17.5 |
| 4, 5 | +4×10⁻¹⁴ | 46 |

A printed error that follows the prior is therefore no warning. A planted system whose period the equations do not fix
is flagged and one that fixes it passes, so the test does what it was written to do
(`python3 solver/newmath/prior_check.py control`).

![Printed errors of the four known points under two priors](../solver/newmath/prior_check.svg)

Two stored errors do not come back from their states: 1.8×10⁻⁹ is stored for solution 5 at D = 6 and the state gives
8.7×10⁻⁹, and 1.4×10⁻¹⁰ is stored at D = 6.25 and the state gives 3.1×10⁻¹⁰.

## 2. The flow program

It starts from its own solutions at D = 4 and walks to each stored D in steps of at most 0.1, each start a polynomial
in D through up to three solutions already found. No start comes from a stored state. Every third point, and every
point that differs by more than its stored error, is solved on a second, finer grid. A point passes when the two
periods differ by at most the stored error plus the difference between the flow program's two grids. The criterion was
fixed before the first solve. [flow_against_rt.csv](../solver/newmath/flow_against_rt.csv) has one row a point.

| solution | stored points | compared | inside | outside | not reached | left out above D = 10 |
|---|---|---|---|---|---|---|
| 2 | 105 | 56 | 56 | 0 | 49 | 0 |
| 3 | 69 | 43 | 42 | 1 | 21 | 5 |

16 of the 56 of solution 2 are inside only at the D the solver used (below). 31 of the 56 have no stored error. 5
points of solution 2 and 22 of solution 3 were solved on the first grid only and take the grid difference of their
neighbors.

**What "inside" is worth.** The comparison is no sharper than the flow program's grid difference, which is 10⁻¹² to
10⁻¹⁷ between D = 4 and 7 for solution 2, far above most stored errors there. 64 of the 105 stored points of
solution 2 carry no error at all and are held to the grid difference alone.

**Solution 3 at D = 3.7.** The stored period is 12.450702375732 with an error of 1.3×10⁻¹⁰. The flow program gives a
period 4.79×10⁻¹⁰ lower on the second and on a third grid, whose difference from the first is 1.0×10⁻¹⁰. The stored
error should be at least 4.8×10⁻¹⁰.

**The D of a stored row.** `hp/data/solutions_all_D.csv` drops `D_solved` of `solver/rt/data/rt_values.csv`, the double
the solver used, and the difference moves the period by up to 7.6×10⁻¹⁵ (solution 2, D = 5.13125), against stored
errors near 10⁻¹⁸. Solved at that double, the flow program gives the stored period there to 4.3×10⁻¹⁸. The other rows
of this kind are corrected by the slope of the period times the offset
([flow_against_rt_offset.csv](../solver/newmath/flow_against_rt_offset.csv)).

**Toward D = 3.** The two grids move apart as D falls, for solution 2 from 10⁻⁷ at D = 3.26 to 4×10⁻⁵ at D = 3.12.
At D = 3.1575 the radial points of the domains between the center and the cone (`nf`) carry all of it. Raised alone
from 18 to 22, they move the period by 6.197×10⁻⁶, the whole difference of the two grids, and each of the other three
settings by less than 10⁻¹³ ([flow_against_rt_grid.csv](../solver/newmath/flow_against_rt_grid.csv)). With `nf` = 26
the flow program is 1.6×10⁻⁸ from the stored period, against 3.0×10⁻⁷ with 22. So a point marked inside below D = 3.3
is confirmed only to the grid difference, and a walk with more of these points should reach lower D.

**Not compared.** The walks were ended at the time set for this work. Solution 2 reached D = 3.0975 and solution 3
D = 3.17. The stored points below, down to D = 3.0001 and 3.0017, were not tried. The program did not fail there. It
slows down: one solve on the first grid took 20 to 40 minutes at the lowest D on a shared machine, and some predicted
starts near D = 3.1 to 3.2 converged only after the step was halved.

Five points of solution 3 above D = 10 are left out. The flow program is tested at D = 4 to 8, and at D = 17.6 its
period moves by 10⁻³ with the half width of the series on the cone.

## 3. Proposed changes

The stored tables are not changed here.

- `points_rt_third.csv`, D = 3.7: raise the error to 4.8×10⁻¹⁰.
- `hp/data/solutions_all_D.csv`: carry `D_solved` for the shooting rows that have one.

## 4. Commands

```sh
python3 solver/newmath/flow_against_rt.py controls                                                    # exit 0
python3 solver/newmath/flow_against_rt.py controls --mutate=loose                                     # exit 1
python3 solver/newmath/flow_against_rt.py plot solver/newmath/flow_against_rt.csv --check             # exit 0
python3 solver/newmath/flow_against_rt.py plot solver/newmath/flow_against_rt.csv --check --mutate=point  # exit 1
python3 solver/newmath/prior_check.py plot solver/newmath/prior_check_pilot.csv --check               # exit 0
python3 solver/newmath/prior_check.py plot solver/newmath/prior_check_pilot.csv --check --mutate=ratio    # exit 1
```

The table comes again from the solves, without solving, with the raw-data repository `choptuik-large-d-raw2` cloned
beside this one:

```sh
git clone https://github.com/nmoinvaz/choptuik-large-d-raw2 ../choptuik-large-d-raw2
python3 solver/newmath/flow_against_rt.py compare ../choptuik-large-d-raw2/I1326-priorcheck-mm5/walk \
    --offset=solver/newmath/flow_against_rt_offset.csv --out=solver/newmath/flow_against_rt.csv
```

The solves themselves need the flow program ([solver/newmath/flow_period](../solver/newmath/flow_period/README.md))
and rtshoot. The docstrings of [flow_against_rt.py](../solver/newmath/flow_against_rt.py) and
[prior_check.py](../solver/newmath/prior_check.py) give the commands.
