# A cheaper method for solutions 4 to 11 at low D (#1326)

*Numerical evidence* throughout. Tools in `solver/inner_conv/`: `log_colloc.py`, one dense matrix, and the tables;
`log_chain.py`, the radius in pieces; `log_inputs.py`, the tests of `--exact`. In `hp/data/`: solved rows
[`points_log_s3.csv`](../hp/data/points_log_s3.csv), [`points_log_s4.csv`](../hp/data/points_log_s4.csv),
[`points_log_s5.csv`](../hp/data/points_log_s5.csv), [`points_log_s6_s11.csv`](../hp/data/points_log_s6_s11.csv); every
solve quoted `log_colloc_solves.csv`, `log_chain_solves.csv`.

## Verdict

**1. Collocation in ln(1 + U/u0) replaces the power series in u at low D.** The series needs powers in proportion to the
distance to the light cone, which explodes toward D 3. A logarithmic radius pays its logarithm.

| solution, D | series, s | this method, s (one solve) | change | period here | minus the series |
|---|---|---|---|---|---|
| 4, 8 | 5734 | 57 | -99.0% | 5.843296296477 | -1.7e-10 |

| 6, 11 | 10405 | 288 | -97.2% | 5.316800078353 (M 81) | +3.6e-10 |

- **2. The radius in pieces removes the memory wall.** One dense matrix needs memory like N^2, 31 GB near D 5.5 for
  solution 4. In pieces it goes like N: solution 4 at D 5.18 took 10 GB.
- **3. The residual in quad-double (`--fine`) carries solutions 4 and 5.** Without it solution 5 stalled near 1e-8.
- **4. The weak directions at the light cone in quad-double (`--exact`) open solutions 6 to 11.** Lowest D with both
  steps: 4 at D 5, 5 at D 6.25, 6 at D 7.4, 7 at D 9.3, 8 at D 11.6, 9 at D 17.7, 10 at D 18, 11 at D 19.5.
- **5. These rows agree with the series** wherever main's table has one (`against`: 17 rows, largest 4.8e-8).

## Recipe: a solution from its stored series states

**Set up** (Python 3.14, Rust for the last package, access to GitHub):

    git clone --depth 1 https://github.com/nmoinvaz/choptuik-large-d.git lowd && uv venv --python 3.14 venv
    uv pip install --python venv maturin==1.16.0 numpy==2.5.4 scipy==1.18.1 mpmath==1.3.0; export PATH=$PWD/venv/bin:$PATH
    uv pip install --python venv -r lowd/requirements-dd.txt        # has qd_matmul; without it --exact works, about ten times slower
    export RAYON_NUM_THREADS=8 OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8; mkdir -p st
    CHAIN="venv/bin/python lowd/solver/inner_conv/log_chain.py"; TEST="venv/bin/python lowd/solver/inner_conv/log_inputs.py"

**1. Convert and solve, one D at a time,** for the lowest four to six D with a series state. Solution 7:

    gunzip -c RAW/I1326-1326s78/ser7/low/states_txt/M73_J1500_a0.06_D14.75.txt.gz > st/s7_D14.75.txt
    $CHAIN solve st/s7_D14.75.txt 14.75 73:3x32+64:1.3:auto --exact --it=20 --out=st/x7

`73:3x32+64:1.3:auto` is M : pieces : uend : u0 (`auto`: from the light cone of the start). M is the series state's own
M, never lower. The state goes to `st/x7_D14.75_M73_N3x32+64_1.3_*_n1.npz`. Solution 10 needs a longer piece at the
cone: `105:2x50+78:1.6:0.121:n1:0.2`, uend 1.6 and the last cut at 0.2.

**2. Walk down.** `st/x7.jsonl` holds the solved states of D 14.75, 15, 16, 17, 18 and 19 (10 min, 6.2 GB):

    $CHAIN walk st/x7 14.25 st/x7.jsonl --exact --harm=15 --cone=64

**3. Test the end** from solution 8 up at every row, for 4 to 7 at the lowest D. It moves the start by 1e-5:

    $TEST back st/x8_D19_M81_N3x40+68_1.3_0.124_n1.npz --off=1e-5 --points=st/x8_points.jsonl

**Solved is** exit code 0 and one `POINT {...}` line for each D, also in `OUT_points.jsonl`, with `M_step` and `N_step`
below 1e-6 (the step in points twice where no series value exists), `returns` below 1e-3 where asked, a start or a
return at least 1e-5 off, and only positive numbers in `leave`. `log_colloc.py rows` makes the table; `missing` names
what a row lacks. **Walk only from a solve whose step in M is below 1e-6**: 6 at D 10 was 2.9e-3 off.

**`--exact` or `--fine`.** `--exact` from solution 6 up, `--fine` for 4 and 5. `$CHAIN exponent D:M:STATE` prints the
exponent p of the weak direction: `--fine` works to p 15.8 and stops from 20.3.

**Lowest series states** (raw repository, 10 and 11 in raw2): 6 at D 10, `I1326-six-macm3/states`; 7 at D 14.75,
`I1326-1326s78/ser7/low/states_txt`; 8 and 9 at D 19, `I1326-s89low-surface/walk8/states`, `walk9`; 10 at D 21 and 11 at
D 24, `I1326-s1011low-mm5/walk10/states`, `walk11`. There p is 15.1 to 34.9.

- **D list:** D - 3 goes down by a factor of 0.95 a point, 0.92 for solution 4 (0.91 failed at D 5.5).
- **`--harm`** is the harmonics a period: 12 for solutions 4 and 5, 14 for 6, 15 for 7, 23 for 8. Solution 5 ended at
  14 to 15 down to D 7, 16.5 at D 6.6 and 18.4 at D 6.25.
- **`--fill`** scales the number of points: 1 for solution 4, 1.2 for 5, 1.4 for 6. From 7 up `--cone=64`.
- **Memory:** GB = 3.2e-8 (M + 1)^2 [29.5 a + c (c + 1)] for the factors, a points inside and c at the cone; the peak is
  1.6 to 2.8 times that. Stop the walk before the machine's memory. A walk starts at the largest M of its nearest
  states: give it npz files instead of the jsonl to hold M.
- **A large first step.** Up to 1.7e-2 every start came back, from 0.02 to 0.12 one of three: halve the step in D.
- **Cost of a point**: 7 at D 13.7 681 s, 8.3 GB, 4 threads; 8 at 17.6 1765 s, 6.6 GB, 6; 4 at 5.18 1010 s, 10.3 GB, 2.

## Method

The equations are those of `conv_v.py`. Four things differ.
1. **Radius.** U is the squared radius, scaled so that the light cone is at U = 1 at every angle. The unknowns sit at
   the Chebyshev points of s = ln(1 + U/u0) up to uend, a little past the cone, where no condition is set.
2. **The map past the cone** (shape `n1`) makes the slower characteristics leave at the same rate at every angle.
3. **Float64 factors.** The matrix has about 50 singular values below 1e-6. A random shift of rank 2K + 30, K = (M +
   1)/2, is factored in float64 and removed by a small system; sweeps over the full residual repair the rest.
4. **Starts** are extrapolated from solved states in ln(D - 3), 7 to 10 times closer than in 1/(D - 2) on solution 3.

**In pieces:** pieces inside, of equal length in s, and one that holds the light cone, from U = `cut` to uend. Outward
cross Y, Z, F (E's own first-order equation) and ln c; inward only the characteristic that travels inward. ln h and w
are M + 3 columns seen by every piece. At a cut the characteristic from the cone takes its derivatives from the outer
piece alone, the other from the inner piece alone; mixing them failed. A piece whose 1/condition is below 1e-12 gets a
random shift of its own, the piece at the cone always.

## Rounding at the light cone

Past the cone the equations have irregular solutions |U - 1|^p, with the real part of p equal to (D/2 - 2 + g)/(1 - g)
and g the mean over the cone of gamma u E (formula from the run on solution 6). The tangent's weakest singular value
falls like (length of the piece / points)^p Gamma(p + 1): 1e-29 for solution 6 at D 12, 8e-47 for 10 at D 21 with
3x44+68. An inconsistent error of 1e-32 then moves the solution by 1e14.

**What must be exact** is what has to fit together from point to point. An error of 2^-113 in one entry moves the period
of solution 6 at D 12, to first order (`$TEST plant`), by -8.6e-6 for U d/dU at the cone (full solve: -8.2e-6), -4.3e-7
for the bend's profile, -9.8e-8 for one point's u and +2.4e-9 for the integral, but by 1e-32 or less for D, u0, uend,
the cut, the bend, the mix at a cut and the projection on harmonics. So the points, U d/dU, the integral and the bend's
profile are formed in quad-double. `$TEST tables` makes both grids in the order of a solve and compares every array of
the quad-double one with the same made with 110 digits: largest relative error 6.7e-76. Its bound is that error over the
weakest singular value, below 1e-12: 6.7e-30 for 1e-46.

**Tables of 50 digits spoiled solutions 9 to 11 until ce22f9321.** The Chebyshev tables were cached by their number of
points. The double-double grid made them first, with 50 digits, and the quad-double grid took those: 2.7e-50 off, over a
weakest value near 1e-46. The step in points showed it; new factors, known vectors and the old check, whose reference
took the same tables, did not. `--mutate=cache` is that fault. In `log_chain_solves.csv` solves before 2026-12-27 06:21
UTC have it. One step with 80 digits from the stored states moves 8 at D 17.6 by +4.2e-11 (`table_step`), 8 at D 18.3
and 19, 7 at D 12.7 and 12.2 and 6 at D 9.4 by less than 1e-14. Solved again:

| solution, D, M | points | 50 digits | 80 digits | 80 digits minus the series |
|---|---|---|---|---|
| 9, 19, 89 | 3x40+70 | 3.8255439655 | 3.8255439938 | +1.2e-08 |
| 9, 20, 89 | 3x44+78 | 3.6501087671 | 3.6500955489 | +2.3e-09 |
| 10, 21, 105 | 2x50+78 | 3.6688373256 | 3.6688373291 | +1.7e-08 |
| 11, 25, 105 | 2x50+82 | 3.2800606253 | 3.2795316703 | -1.3e-08 |

Then 94 and 104 points at the cone move 11 by -4.1e-10 and +4.7e-11, M 113 by +1.7e-10: 3.279531670131, -1.3e-8 from the
series, whose own step in M is 4.1e-7. It lacks more points inside and a return test, so it has no `error`.

**The solver can be blind.** At solution 10's start (raw2 `I1326-lowdmath-mm5/st/w10_qd.npz`, M 89) a known vector came
back 1.9e12 times itself off, while the sweeps' own test said 7e-5: the small system's columns were right to 1e-27 only.
In quad-double (e297dc4f2) it comes back within 2e-16. Control: `$TEST solver START --mutate=double`.

**Where Newton stops.** With `--exact` at 1e3 times the rounding of the residual's own sums (`floor`, about 1e-58), or
when the next step with the same factors is not ten times smaller. `residual` over `floor` bounds nothing. A last step
does only where the solver gives known vectors back.

**Errors that no residual shows.** (1) Points: with 40 at the cone solution 8 at D 19 is 6.1e-5 off at a last step of
5e-16. (2) M: solution 6 at D 12, M 65 had 1.5e-8 from its step in points; its step to M 73 is -3.05e-8. (3) The map
past the cone: gam times 1.01 is `map_step`, -1.1e-12 for 7 at D 12.7 and -1.0e-10 for 6 at D 9.4 (M 97).

**Where a walk's start goes wrong.** (1) A cut: until 2026-12-28 every start predicted from several states was cut at
1e-20 of its largest coefficient, a rule from double-double states. For quad-double states the cut is itself the error,
and the weak directions bring it back: solution 11 failed at D 24 from its states at D 25 to 29, although its period
there was known, and solution 10 at D 20. Kept to 1e-36 (`rough` in log_colloc.py), 11 comes back to its D 24 value
within 3.7e-10 and 10 is solved at D 20. `--keep=1e-20` is that fault. (2) Too few states: three give a start 5e-4
off, six one of 1e-7. (3) Too few points at the light cone: solution 6 at D 8 looked solved with 60 there and was
6.1e-6 off; with 84 and 108 it moves by -2.7e-9.

**The ratio at the cone is a warning, not an error estimate.** `tail_ratio` is `cone_tail`, the last Chebyshev
coefficients of the cone's piece, over `weakest`, the smallest singular value of the small system (`$TEST tails STATE`).
It does not order the errors: it is 44 for 11 at D 25 (steps below 5e-10) and 1e-9 for 8 at D 18.3 (2.2e-8).

## Stored rows with few points at the cone

**No stored period of the rows solved again was off by more than its stored error.** 18 rows of solutions 4 (D 5.62 to
12), 6 (D 8.25 to 11) and 8 (D 15.5 and 16.2) were solved again from their own states with `--exact`, the same M and 90
to 110 points at the cone, where they had had 20 to 77. Every ratio at the cone is then below 3e-3. Six rows move by
more than 1e-8, none by more than 1.85e-7, and those six have new values in the tables:

| solution, D | M | points at the cone | move | stored error | new error |
|---|---|---|---|---|---|
| 4, 5.62 | 109 | 41 to 90 | -1.7e-08 | none | 4.5e-08 |
| 4, 5.75 | 109 | 41 to 90 | -3.3e-08 | none | 9.3e-08 |
| 6, 8.25 | 137 | 47 to 110 | -1.8e-07 | 4.6e-07 | 1.1e-07 |
| 6, 8.8 | 113 | 44 to 110 | -1.5e-08 | 1.5e-06 | 5.2e-09 |
| 6, 9.1 | 105 | 43 to 106 | +1.0e-08 | 3.6e-07 | 2.9e-09 |
| 6, 9.7 | 89 | 39 to 106 | +8.5e-08 | none | 4.6e-08 |

The cone is not the only limit. With 10% more points in the other pieces 6 at D 10.5 moves by 4.1e-8 and 4 at D 6.6 by
2.7e-8, though the cone moved them by 8e-9 and 2e-12.

**How many points the cone's piece needs** for a ratio below 1. The second raw-data repository holds 272 solves that
record `cone_tail`. The table is from the 183 of them whose exponent p was measured (`log_colloc.exponent`):

| exponent p | points at the cone |
|---|---|
| below 8 | 0.3 M |
| 8 to 25 | 0.75 M |
| above 25 | 0.8 M, and the ratio can still be as large as 44; more points can raise it |

All 23 solves with M points or more have a ratio below 1. Above p = 25 the weakest value falls fast with the points
(like points^-p), faster than the last coefficients: 11 at D 25, M 105, has a ratio of 5e-3 with 82 points and 3 with
104. Where p was not measured the table does not hold: 15 of 50 solves with 0.75 M points or more have a ratio of 1 or
more.

A ratio above 1 does not make a period wrong. It says the equations may not fix it, and then it stays near the start: 6
at D 8, M 161 with 60 points and a ratio of 6e4, started 1e-6 off, ends 1e-6 off. The same M with 84 points from the
stored state ends 2.7e-9 from the period with 108, at a ratio of 5e4. Records, tables and the scripts that make them:
raw-data repository choptuik-large-d-raw2, `I1326-conecheck-macm3`.

## Solved points

`error` is the largest of three times the step in M into the row, the step in points and, where measured, `map_step` and
`table_step`, the rule of an independent review of `--exact` ([LOW_D_CHAIN_REVIEW.md](LOW_D_CHAIN_REVIEW.md)). **Not a
bound**.

| solution, D | period | M, points | M step | step in points | start or return off | known vectors | residual | ratio at the cone | minus the series |
|---|---|---|---|---|---|---|---|---|---|
| 4, 5.18 | 10.62517396931 | 133, 359 | -5.5e-09 | +6.2e-09 | +7.3e-05 |  |  |  |  |
| 4, 5.08 | 10.92328625176 | 149, 434 | -2.7e-07 | +4.1e-08 | +7.4e-05 |  | 1.1e-40 | 2e+03 |  |
| 4, 5 | 11.16955146069 | 189, 406 | -5.1e-10 | -1.4e-07 | -1.1e-04 | 7.6e-30 | 3.2e-22 | 9e+03 |  |
| 5, 7 | 8.278286184495 | 125, 270 | -2.7e-08 | -2.8e-08 | +6.0e-05 |  |  |  |  |
| 5, 6.25 | 9.818630875883 | 181, 394 | +5.1e-08 | -4.4e-08 | -3.4e-05 |  |  |  |  |
| 5, 6.4 | 9.465228863638 | 189, 426 | +3.6e-08 | +2.4e-08 |  |  | 9.6e-39 | 2e+08 |  |
| 6, 9.4 | 6.401467418206 | 97, 182 | -9.5e-08 | +2.5e-08 |  |  | 3.3e-29 | 1e+00 |  |
| 6, 8 | 7.927955356294 | 161, 360 | -2.1e-09 | -2.7e-09 | -7.9e-05 | 1.2e-26 | 1.2e-35 | 2e-01 |  |
| 6, 7.8 | 8.217893361082 | 173, 400 | +9.0e-10 | -7.6e-10 | -8.2e-05 | 9.0e-26 | 5.1e-37 | 6e+00 |  |
| 6, 7.6 | 8.532258085112 | 177, 420 | -6.3e-11 | +5.8e-11 | -8.5e-05 | 9.9e-24 | 5.3e-34 | 8e+00 |  |
| 6, 7.4 | 8.874014998613 | 181, 434 | -9.3e-12 | -2.3e-12 | -8.9e-05 | 1.4e-22 | 1.9e-33 | 2e+02 |  |
| 7, 12.2 | 5.218390946017 | 97, 282 | +1.0e-08 | +2.2e-12 | +1.9e-07 |  | 2.1e-36 | 1e-08 |  |
| 7, 11.3 | 5.693605403245 | 105, 330 | -6.5e-08 | +8.0e-12 | -5.7e-05 | 9.0e-27 | 1.3e-37 | 4e-07 |  |
| 7, 10.9 | 5.941274245577 | 113, 375 | +2.8e-08 | +6.0e-13 | -5.9e-05 | 1.9e-26 | 5.8e-36 | 5e-07 |  |
| 7, 10.1 | 6.524145846407 | 129, 424 | -2.4e-09 | -1.5e-12 | -6.5e-05 | 2.9e-25 | 5.1e-36 | 7e-06 |  |
| 7, 9.7 | 6.869860953559 | 137, 477 | +4.7e-09 | +4.5e-11 | -6.9e-05 | 2.3e-22 | 1.8e-28 | 4e-07 |  |
| 7, 9.3 | 7.260914408873 | 137, 526 | -2.0e-08 | -6.9e-09 |  |  | 7.0e-20 | 4e-03 |  |
| 8, 17.6 | 3.877295601772 | 97, 188 | +1.9e-10 | -2.3e-10 | -3.9e-05 | 1.6e-21 | 1.4e-28 | 9e-04 |  |
| 8, 15.5 | 4.382107916571 | 113, 194 | -1.3e-07 | +2.4e-07 | -4.4e-05 | 8.8e-22 | 5.1e-27 | 1e+01 |  |
| 8, 14.9 | 4.561322385404 | 121, 251 | +9.9e-12 | -9.7e-12 | -4.6e-05 | 3.5e-21 | 1.8e-31 | 4e-06 |  |
| 8, 14.3 | 4.760851560989 | 129, 256 | -6.8e-11 | +6.6e-11 | -4.8e-05 | 4.3e-21 | 3.7e-29 | 7e-07 |  |
| 8, 13.1 | 5.236029143328 | 145, 307 | -6.0e-13 | +5.0e-13 | -5.2e-05 | 1.8e-19 | 5.7e-30 | 4e-08 |  |
| 8, 12.1 | 5.734469148920 | 161, 364 | +0.0e+00 | +0.0e+00 | -5.7e-05 | 4.7e-18 | 1.4e-33 | 2e-10 |  |
| 8, 11.6 | 6.030010484181 | 169, 416 | +0.0e+00 | +0.0e+00 | -6.0e-05 | 2.6e-17 | 1.5e-35 | 1e-09 |  |
| 9, 19 | 3.825543993708 | 97, 210 | -8.9e-11 | -5.6e-12 | -3.8e-05 | 8.6e-17 | 5.9e-21 | 9e-05 | +1.2e-08 |
| 9, 18.6 | 3.902480145601 | 113, 238 | +2.0e-07 | +1.4e-11 | -3.9e-05 | 1.3e-15 | 4.8e-25 | 2e-07 |  |
| 9, 18 | 4.026145588567 | 137, 260 | -1.6e-11 | -3.1e-10 | -4.0e-05 | 4.2e-11 | 6.2e-20 | 7e-07 |  |
| 9, 17.7 | 4.092043500019 | 145, 267 | -1.2e-09 | +7.3e-11 | -4.1e-05 | 9.1e-11 | 1.4e-23 | 2e-06 |  |
| 10, 21 | 3.668837317393 | 113, 198 | -1.1e-08 | -3.1e-10 | -3.7e-05 | 3.2e-18 | 5.6e-27 | 7e-03 | +5.1e-09 |
| 10, 20.5 | 3.751394287306 | 113, 220 | -2.2e-09 | +1.4e-10 | -3.8e-05 | 6.5e-20 | 1.1e-26 | 2e-03 |  |
| 10, 20 | 3.839196232948 | 121, 208 | -2.7e-09 | -2.1e-12 | -3.8e-05 | 5.0e-19 | 1.2e-27 | 3e-04 |  |
| 10, 19 | 4.032631729679 | 137, 224 | -1.9e-11 | -4.0e-12 | -4.0e-05 | 2.3e-17 | 1.2e-29 | 5e-06 |  |
| 10, 18 | 4.254071569961 | 153, 240 | -6.2e-10 | +8.7e-10 | -4.3e-05 | 8.2e-16 | 1.2e-23 | 1e+00 |  |
| 11, 24 | 3.398575376785 | 113, 218 | -2.1e-10 | +1.2e-10 | -3.4e-05 | 7.3e-14 | 6.7e-21 | 2e-03 |  |
| 11, 23 | 3.530523874605 | 129, 218 | +2.8e-08 | -2.0e-08 | -3.5e-05 | 2.3e-13 | 2.6e-19 | 4e-03 |  |
| 11, 22 | 3.677560349418 | 145, 242 | -6.2e-11 | -8.3e-11 | -3.7e-05 | 2.1e-12 | 8.0e-23 | 2e-05 |  |
| 11, 21.5 | 3.757555177566 | 145, 242 | +7.7e-10 | +1.4e-10 | -3.8e-05 | 1.7e-12 | 4.8e-19 | 6e-05 |  |
| 11, 21 | 3.842381105854 | 145, 242 | -4.9e-09 | +1.5e-09 | -3.8e-05 | 2.9e-12 | 2.7e-20 | 9e-06 |  |
| 11, 20.5 | 3.932481158217 | 145, 242 | -2.0e-08 | -2.1e-09 | -3.9e-05 | 8.4e-13 | 5.0e-18 | 6e-04 |  |
| 11, 20 | 4.028353274846 | 145, 242 | +3.6e-08 | -4.1e-08 | -4.0e-05 | 4.3e-13 | 7.0e-17 | 7e-04 |  |
| 11, 19.5 | 4.130558955160 | 145, 242 | +2.9e-07 | -3.8e-08 | -4.1e-05 | 4.0e-14 | 5.2e-22 | 1e-02 |  |

Solution 3 agrees with the RT solver to 4e-11 at D 12 and 3.6e-9 at D 5.4. The stored solution 4 at D 12,
3.881116833604, is 2.8e-8 too high: 3.881116805639 at M 57, J 800.

**Checks,** all exit 0, and their controls, all exit 1:
`log_chain.py check RAW/I1326-ninth-mm5/newton/low/j1/s1_D12_M17_J200_a0.1.txt` (the tangent, M 9), `--mutate=lnc`;
`compare` (the step against one dense matrix) `--plant=1+2`, `--mutate=noshift` and `nosmall`; `exact` (M 9: tangent
9e-37, step 4e-56), `--mutate=round`; `$TEST tables`, `--mutate=entry` and `cache`; `$TEST solver`, `--mutate=blind` and
`double`; `$TEST tails` and `log_colloc.py rows`, `--mutate=one`, `zero` (rows); `log_colloc.py against`,
`--mutate=shift`.

**Fewer harmonics in the outer pieces failed** (`--thin`): at D 12 a drop from M 45 to 41 moves the period by -1.1e-5.

## Forecast to D 3

`log_colloc_forecast.py laws --leave` and `... pieces`: the light cone's distance is ln(radius/0.054) = 14.35/sqrt(D -
3) - 2.24 for solution 4 (largest miss 0.02), and the harmonics grow by about 5 a period for each unit of ln(D - 3).
Solution 4 with both steps then takes 14 GB and 1 h at D 5, 72 GB and 9 h at D 4, 210 GB and 38 h at D 3.55; at D 5
solution 5 takes 43 GB and 3.5 h, solution 6 100 GB and 9.4 h (weaker).

## Solutions 12 and 15

Status: numerical evidence.

**Points.** Solution 15 is walked down with the series solver (`ladder/`) from its states above D 53. **No point counts
yet:** a point needs a step in J and a step in M, both below 10⁻⁶. `solver/inner_conv/highlow_points.py` writes those
that count to `data/points_log_s15.csv` beside it (in the columns of the point logs of `hp/data`, with J in the column
N; now empty), and every point, with its status and both predictions, to `data/highlow_compare_s15.csv`. Its commands
are in `data/csv_makers.csv`. `--selftest` classifies planted solves; `--selftest --mutate=bar` and `--mutate=rate`
exit 1.

| D | x = 15/(D − 2) | Δ | M | J | status | law above by | E010 above by |
|---:|---:|---:|---:|---:|---|---:|---:|
| 58.7946 | 0.264 | 1.939614392402 | 57 | 1700 | J step only, 0 at 10⁻¹² | 0.475% | 0.010% |
| 53.9674 | 0.289 | 2.045736707772 | 81 | 1300 | fails: M step −5.1×10⁻⁵ | 0.566% | 0.000% |
| 50.6788 | 0.308 | 2.131022621806 | 69 | 1300 | fails: M step −1.6×10⁻³ | 0.646% | −0.001% |
| 48 | 0.326 | 2.210205271729 | 81 | 1300 | fails: M step +5.7×10⁻⁵ | 0.729% | 0.006% |

**Harmonics.** Do not use an M 57 point of solution 15 below D 54 (x above 0.29). A step in J does not see the error:
J 1300 and 1700 at M 57 agree to 10⁻¹² at D 53.97 and to 4×10⁻⁶ at D 48. Every change with M in the series solves of
solutions 15 and 20 (`data/highlow_harmonics.csv`, at one J except in the last row):

| solution | D | x = k/(D − 2) | M | change of Δ |
|---:|---:|---:|---|---:|
| 15 | 302 | 0.05 | 41 → 57 | −4×10⁻⁷ |
| 15 | 152 | 0.10 | 41 → 57 | −7×10⁻⁶ |
| 15 | 53.97 | 0.29 | 57 → 69 | +8.7×10⁻⁵ |
| 15 | 53.97 | 0.29 | 69 → 81 | −5.1×10⁻⁵ |
| 15 | 50.68 | 0.31 | 57 → 69 | −1.6×10⁻³ |
| 15 | 48 | 0.33 | 57 → 69 | −6.5×10⁻³ |
| 15 | 48 | 0.33 | 69 → 81 | +5.7×10⁻⁵ |
| 20 | 402 | 0.05 | 41 → 57 | +5×10⁻⁶ |
| 20 | 202 | 0.10 | 41 → 57 | +1.9×10⁻⁵ |
| 20 | 102 | 0.20 | 57 → 65, J 800 → 900 | −2×10⁻⁶ |

- The count needed grows steeply with x, and at one x it grows with k (41 → 57 at x = 0.05 and 0.10: larger at 20
  than at 15).
- From M 69 to 81 the change is 5×10⁻⁵ to 6×10⁻⁵ at both D 53.97 and 48, with the sign opposite to the one before. J
  is not stepped above M 69.
- No law of the needed count against x is fitted. If the changes kept shrinking by the factor of the last two, a change
  of 12 harmonics would first fall below 10⁻⁶ at M 177 for D 53.97 and at M 93 for D 48. Fewer harmonics at the lower D
  is against all the rest of the table, so the changes do not shrink by a steady factor.

**Law and E010.**

- At D 53.97, M 57, 69 and 81 give 2.045700, 2.045787 and 2.045737, so Δ is known to about 10⁻⁴. E010 is within 0.003%
  of all three, and the law is 0.57% high.
- At D 50.68 the M 69 value is 0.001% from E010, and at D 48 the M 81 value is 0.006%. The law is 0.65% and 0.73%
  above them.
- E010 was fitted on solution 15 down to D 53.97, with the J 1000 value there (2.0456165727), so D 50.68 and 48 test
  it. So far E010 is right to 0.01% and the law is not: its miss is more than eight times the last M step at both.
- The steepness −d ln Δ / d ln(D − 2) between neighbors, at D 58.79, 53.97, 50.68 and 48:

  | | first pair | second | third |
  |---|---:|---:|---:|
  | series | 0.600 | 0.625 | 0.645 |
  | E010 | 0.599 | 0.625 | 0.646 |
  | law | 0.610 | 0.637 | 0.659 |
  | limit curve (`data/limit_curve.csv`, k → ∞) | 0.555 | 0.569 | 0.596 |

- These D reach x = 0.33 only. Nothing here tests either formula at x above 0.6, where they differ by 2.5% and more.
- Law: `solver/inner_conv/limit_next.py forecast 15 D...`. E010: `solver/newmath/period_every.py 15 D E010`.

**Solution 12** was not attempted: it has a series state only at D = ∞.

**The collocation solver does not take solution 15 over at D 53.97.** The cone exponent there is 59.65; the exact weak
directions of this note had been used up to about 35. Six runs from the M 57 series state, on five grids, end at
Δ from 1.623 to 2.115 against the series 2.0457.

| grid | start | Δ | steps | end |
|---|---|---:|---:|---|
| 2×36+64, uend 1.3 | series | 1.6471 | 8 | not solved |
| 2×30+36 | series | 1.8378 | 4 | not solved |
| 2×30+36 | series, cone iterated | 1.92422 | 6 | residual 3×10⁻¹², and false |
| 2×22+26 | series, cone iterated | 1.6230 | 8 | not solved |
| 2×34+40 | series, cone iterated | 2.0544 | 8 | not solved |
| 2×40+48 | series, cone iterated | 2.1145 | 2 | not solved |

- uend is 1.6 except in the first row. Every run warns that the last coefficient at the cone is far above the weakest
  singular value (4×10² to 8×10⁶ times).
- The start itself is not the trouble. The cone function made from the series by `log_colloc.cone()` was off by about
  2×10⁻⁵; iterating it alone against the collocation brings its residual to 3×10⁻¹⁵. From that start the first Newton
  step on 2×40+48 gives 2.0456989828, 1.1×10⁻⁶ below the M 57 series, and the second step leaves.
- Control: the same start of solution 9 at D 22 stays put. Three Newton steps move Δ by 3×10⁻⁶, the last of size
  2×10⁻⁵. It was not run to convergence.
- Logs, grids and the iteration script: folder `I1326-highlow-mm5` of choptuik-large-d-raw2.

## RESUME

No job of this stretch runs any more. States and logs: raw2 `I1326-lowdmath-mm5`, `I1326-lowdmath-dh370`; live in `st/`
of `~/Source/out-1326math` on the Mac mini (python `~/Source/venv-1326k/bin/python`, code `tool20`) and of its folder
`recipe` on dh370 (`venv/bin/python`). **dh370's `tool19` and older have the 50-digit tables: copy this branch's three
programs there first.** One D at a time, with both steps, and from solution 8 up `$TEST back`.

| solution | lowest finished row | next D | all solves at the lowest row (`points_log_*.csv`) | states on |
|---|---|---|---|---|
| 4 | 5 | 4.92 (one try failed) | 2.4 h, 36 GB | desktop-pc, dh610 |
| 5 | 6.25 | 6.1 (one try did not converge) | at D 6.4: 4.1 h, 33 GB | desktop-pc |
| 6 | 7.4 | 7.2 | 6.5 h, 43 GB | desktop-pc |
| 7 | 9.3 | 9 | 5.7 h, 35 GB | desktop-pc |
| 8 | 11.6 | 11.2 | 3.8 h, 46 GB | desktop-pc |
| 9 | 17.7 | 17.3, with 138 points at the cone | 3.5 h, 29 GB | Mac mini |
| 10 | 18 | 17.5 | 2.6 h, 19 GB | macbook-air-m3 |
| 11 | 19.5 | 19, with 161 and 169 harmonics | 3.3 h, 24 GB | surface-laptop-4 |

The commands of the earlier stretch, with the paths of the Mac mini:

    $CHAIN walk st/p4 5.08 st/p4.jsonl,st/n4_D7.5_M73_N148_1.3_0.0108_n1.npz,st/t4_D8_M65_N124_1.3_0.0153_n1.npz --fine --harm=12.4   # 4
    $CHAIN walk st/x7 11.75 $(ls st/x7_D1[1-3]*_M89_*.npz st/x7_D14.25_M81_*.npz st/x7_D1[5-7]_*.npz | paste -sd, -) --exact --harm=15 --cone=64
    $CHAIN walk st/x8 16.9 $(ls st/x8_D17.6_M89_*.npz st/x8_D18.3_M89_N2x39*.npz st/x8_D19_M81_N3x40*.npz st/x8_D2[0-3]_*.npz | paste -sd, -) --exact --harm=23 --cone=64
    $CHAIN solve st/x9_D21_M89_N3x40+70_1.3_0.141_n1.npz 21 89:3x40+70:1.3:0.141 --exact --it=20 --out=st/c9
    $CHAIN solve ST19,ST20,ST21 18.3 89:3x40+70:1.3:auto 97:3x40+70:1.3:auto 97:3x44+78:1.3:auto 97:3x48+86:1.3:auto --exact --it=20 --out=st/c9
    $CHAIN solve st/s10_D22_M89_J1320_a0.048.txt 22 97:2x50+78:1.6:auto:n1:0.2 105:2x50+78:1.6:auto:n1:0.2 --exact --it=20 --out=st/c10   # 23 the same way
    $CHAIN solve ST21,ST22,ST23 20.2 105:2x50+78:1.6:auto:n1:0.2 113:2x50+78:1.6:auto:n1:0.2 113:2x56+86:1.6:auto:n1:0.2 113:2x62+96:1.6:auto:n1:0.2 --exact --it=20 --out=st/c10
    X=st/c11_D25_M113_N2x50+104_1.6_0.177_n1.npz; $CHAIN solve $X 25 113:2x56+104:1.6:0.177:n1:0.2 --exact --it=20 --tol=1e-11 --out=st/c11; $TEST back $X --off=1e-5
    $CHAIN solve st/s11_D24_M97_J1600_a0.0394.txt 24 105:2x50+94:1.6:auto:n1:0.2 113:2x50+94:1.6:auto:n1:0.2 113:2x56+106:1.6:auto:n1:0.2 --exact --it=20 --tol=1e-11 --out=st/c11

STnn: the npz files (`c9`, `c10`) of those D. Without a series value (9 below D 19, 10 below D 21) the step in points is
taken twice, both below 1e-6. Rounding holds the steps of 11 at 5e-12: `--tol=1e-11`.
- **Open:** `$TEST back` for 6 (never; at D 9.4 and 8.5 starts 6e-5 off return to 3e-13, F1191) and 7 at the end of
  its walk (done at D 13.7); solution 4 has no known-vector test and no weakest value; its D 5.75, 5.62, 5.39 and 5.28
  and 6 at D 10.5 and 9.7 are first solves. Rows of 6 to 8 not named in the paragraph on the tables were not stepped
  with 80 digits.
