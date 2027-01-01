# One formula for the period of every echoing solution, 1 to 50, from low D up (#1326)

**Verdict.** *Numerical evidence.* One closed formula gives the period of every row of solutions 1 to 50 at D from 4
up that was solved when it was fitted (3377 rows) to 0.0090% (worst miss) with 45 fitted coefficients and six shape
constants (E010). Of 3429 solved rows 32 miss by more than 0.01%, all of them among the 52 solved after the fit. 29 of
the 32 lie below the lowest D the formula was fitted on for their solution, and the worst is there: 8.40% for solution
5 at D 4, which was fitted from D 6.25. The other 3 lie inside a fitted range, at up to 0.0122% (solution 5 at D 6.6
to 6.8). Section 9 gives the fitted range and the largest misses of each solution. `check` gates the bars on the
fitted rows (`period_every_rows.csv`) and prints the misses of later rows. The period derived from D = ∞ without
fitted numbers is in [DERIVED_PERIOD.md](DERIVED_PERIOD.md). It fits 0.1% with 24 coefficients and 0.03% with 30. It
needs a table of Δ(k, ∞), or six more numbers instead of the table (0.0096%). With 45 coefficients it holds on the
fitted rows to D 3.5 (0.036%), D 3.1 (0.053%) and D 3.03 (0.21%). On the rows solved later these three forms miss by
up to 15%, 43% and 34%. Five points solved after the fit, at the lowest D of solutions 6, 8 and 11, are off by 0.011%
to 0.064%, and solution 2 at D 4 by 0.18%.

The fit does not predict where data are scarce. Of the 12 left-out tests with bars set before the runs, E010 passes 6
(solutions 6 to 11, at most 0.026%) and fails 6: solutions 2, 3, 4 and 5 (0.14 to 16%) and the blocks D 4 to 5 (19%) and
D 6 to 8 (0.28%). Below D 5 only solutions 1 to 3 are solved, so leaving one out leaves an extrapolation. The
planted-table bar also failed (section 6). Solution 1 left out is missed by 89%. A second form G (26 coefficients, tuned
for the left-out tests) fits 0.19% and misses every left-out test but solution 1 by 0.03 to 0.7%: it passes none of the
bars, and no structure scored passes them all.

"No upper limit on x" is not met by the fitted correction. Solutions 4 to 11 are solved up to x = k/(D − 2) = 1.33 and
solutions 12 and up only to x = 0.29. Left to itself the polynomial flattens the curves of high solutions from x about
0.7 on (solution 50 at D 32 came out as 4.45) and runs away from x about 2.5. So beyond a cut in x the code goes on in
even steps of k at fixed D: from x = 1.6 for solutions 4 to 11 and from 0.6 for solutions 12 and up (then 5.97 there,
against 6.16 from the calculated law, which is itself a few percent high at low D). Solutions 1 to 3 are used at every
x, to 10⁵ at D 3.00001.

Nothing in the repository explains why solution 1 leaves the line of 2 and 3 below D 6 (section 5). 129024 structures
were scored in the kept scan, about 4×10⁵ more in exploratory scans that were not kept, and 226 were tuned.

![Periods of solutions 1 to 50 against D, the formula E010 and the solved values; the miss at every solved value](../solver/newmath/period_every.svg)

Code `solver/newmath/period_every.py` (`period_every.py K D [FORM]` prints a period), forms `period_every_forms.csv`,
coefficients `period_every_coef.csv`, tables `solver/newmath/period_every_*.csv`, picture `plot_period_every.py`.
`check` exited 0 on the table of the fit, and each of `--mutate=flat|move|labels|coef|plant|formula` exited 1.

## 0. Rules, written before any run (2026-12-28 22:30 UTC)

Data: `hp/data/solutions_all_D.csv` (best = 1, grade solved), `limit_miss_table.csv` (suspect not 1),
`period_all_unseen.csv`, and `ladder_law_states.csv` for D = ∞ (solutions 1 to 50). Rows are thinned to at most 70 per
solution, evenly in ln(D − 2). A "miss" is 100 (formula/solved − 1) in percent.

| test | pass bar (worst miss over the rows tested) |
|---|---|
| fit, all solutions 1 to 50, D ≥ 4, no limit on x | 0.01% in the fit, at most 45 numbers; report the fewest numbers at 0.1%, 0.03%, 0.01% |
| solution k left out, k = 4 to 11 (fit on the rest) | 0.03% |
| solution k left out, k = 2 and 3 | 0.1% |
| solution 1 left out | extrapolation: reported, no bar |
| block D 4 to 5 left out (all solutions) | 0.3% |
| block D 6 to 8 left out (all solutions) | 0.1% |
| planted table: stored formula plus Gaussian noise of the rows' own errors (floor 3×10⁻⁶), refitted by the same code | refit within 10⁻³% of the planted formula on every row |
| controls: one solution's periods moved by 0.05%; labels of two solutions exchanged; one coefficient changed by 0.1% | each must make the check fail (exit 1) |
| forecasts (item 5) | stored before anyone solves them; error estimate = worst left-out miss of the region, rounded up |

What changed after the first runs, and why:

- The fit uses all rows (thinned to 150 per solution for the search, scored on all 3377), not 70 per solution: with 70 a
  fit scored 0.0105% on its rows and 0.044% on all rows.
- The fit is a minimax fit (Lawson's weights from a linear program, every solve through `la.lstsq`), not least squares
  (G is least squares).
- "Numbers" are fitted coefficients, as in PERIOD_ALL.md. The shape constants (c, c2, c3, p, C, a1) are counted
  separately: E010 is 45 + 6, E100 is 24 + 6, E030 is 30 + 4.
- The planted-table rule got a second line (row errors capped at 10⁻⁵, bar 0.005%) after the first run (section 6).

The structure is picked on the data. The left-out bars are optimistic where the folds chose the structure; the forecasts
are the unused test.

## 1. The formula

n = D − 2. ω∞(k) is the frequency of solution k at D = ∞ (`ladder_law_states.csv`) and Δ∞ = 2π/ω∞. With kω =
ω∞²/1.89506 and x = kx/n, where kx is k or kω (the form's `xs`):

```math
u=\frac{x}{x+c},\qquad v=\frac{(1/k_v+c_2/n)^{p}}{(1+c_2)^{p}},\qquad z=\frac{1+1/c_3}{1+n/c_3},
```

all three between 0 and 1 for n ≥ 1; k_v is k or kω (`vs`). The period is a base times a correction that is zero at D =
∞:

```math
\Delta=B\,e^{m},\qquad m=\sum a_{ijl}\,u^i v^j z^l\ (i+l\ge 1),\qquad
B=\sqrt{\Delta_\infty^2(1+a_1x)+(C k/n^{3/2})^2}.
```

B = Δ∞ in the forms of base `own` (E030). The sum runs over the terms (i, j, l) with i + s_t j + s_l l ≤ I, j ≤ J, l ≤
L. The tables below give a_ijl. Print them at 12 digits: the coefficients are large and cancel, and 8 digits move the
worst miss of E010 from 0.009% to 0.07%, 10 digits to 0.010%. The forms E010s (Δ∞ from a closed series, section 2) and
L35, L31, L303 (D from 3.5, 3.1, 3.03) are in the CSV files.

**E010** (45 coefficients; x from ω∞, v from k; D from 4): c = 3.9219, c₂ = 3.4377, c₃ = 1.6256, p = 0.97021, C =
17.162, a₁ = 6.0999; I = 7, J = 4, L = 1, s_t = 1, s_l = 2.

l = 0

| i \ j | 0 | 1 | 2 | 3 | 4 |
|---|---|---|---|---|---|
| 1 | +2.53059936554 | −918.252318654 | −16451.6067776 | −74571.0008702 | −127833.711151 |
| 2 | +22.6593710219 | +6343.1226459 | +139087.394531 | +450893.206769 | +304114.609455 |
| 3 | −437.056189624 | −52154.7358321 | −413737.33513 | −829217.523802 | −35785.2078323 |
| 4 | +2340.38673629 | +107270.504962 | +651939.011173 | +57597.8154998 | |
| 5 | −3958.39497244 | −146309.688972 | +13877.94487 | | |
| 6 | −5065.89300061 | −46481.2864186 | | | |
| 7 | +15159.5302031 | | | | |

l = 1

| i \ j | 0 | 1 | 2 | 3 | 4 |
|---|---|---|---|---|---|
| 0 | +31.8240166156 | +1219.41002695 | +12173.053583 | +49394.904515 | +74338.7436205 |
| 1 | −46.7283211289 | −8459.84583704 | −96782.5688461 | −290024.614585 | −151848.160812 |
| 2 | +1589.88548515 | +38585.520162 | +310638.931606 | +427253.609852 | |
| 3 | −514.751279362 | −109892.826946 | −344640.770378 | | |
| 4 | +10621.7278765 | +69869.8823184 | | | |
| 5 | +10028.5169127 | | | | |

**G** (26 coefficients, a least-squares fit, base `sq1`; x from ω∞, v from k): c = 1.0713, c₂ = 0.84111, c₃ = 1.9872, p
= 0.52251, C = 15.188, a₁ = 8.4709; I = 4, J = 3, L = 2, s_t = 1, s_l = 1. Its coefficients are in the CSV
(`period_every.py table G`).

**E100** (24 coefficients; x from k, v from ω∞; D from 4): c = 0.69864, c₂ = 3.6387, c₃ = 0.764, p = 1.0229, C = 11.828,
a₁ = 8.7457; I = 4, J = 4, L = 2, s_t = 0.5, s_l = 2.

l = 0

| i \ j | 0 | 1 | 2 | 3 | 4 |
|---|---|---|---|---|---|
| 1 | −0.4075546 | +207.9104 | −822.855 | +6304.993 | −3457.478 |
| 2 | +4.466315 | −163.8114 | +657.6939 | −2576.632 | +2004.2 |
| 3 | −7.389125 | −100.6905 | +352.5795 | | |
| 4 | +5.647947 | | | | |

l = 1

| i \ j | 0 | 1 | 2 | 3 | 4 |
|---|---|---|---|---|---|
| 0 | −14.43503 | +468.9635 | −330.9232 | −211.8287 | +371.2197 |
| 1 | −72.59575 | +52.76339 | −2219.113 | | |
| 2 | +96.38999 | | | | |

l = 2: a₀₀₂ = −198.2949.

(E100 at these 7 digits gives 0.069%; the CSV has 17.) **E030** (30 coefficients, base `own`) is in the CSV.

## 2. How many numbers (`period_every.py scan`, `pareto`, `fit`)

`scan` scored 129024 structures: 576 settings of the variables (base `own` or `sq1`; x and v each from k or ω∞; c, c₃,
c₂, p) times 224 distinct term sets of 6 to 47 coefficients (`period_every_scan.csv`, `period_every_tried.csv`).
`pareto` tuned the shape constants of 226 of them by Nelder-Mead and fitted each by exact minimax. The worst miss over
all 3377 rows, fewest coefficients at each size (`period_every_pareto.csv`, `period_every_pareto_hi.csv`):

| coefficients | 12 | 16 | 20 | 24 | 28 | 30 | 32 | 36 | 40 | 44 | 45 | 46 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| worst miss, % | 0.30 | 0.22 | 0.110 | 0.065 | 0.050 | 0.029 | 0.025 | 0.021 | 0.016 | 0.010 | 0.0088 | 0.0087 |

| bar | fewest coefficients (+ shape constants) | form | worst miss stored |
|---|---|---|---|
| 0.1% | 24 (+6) | E100 | 0.0653% |
| 0.03% | 30 (+4) | E030 | 0.0286% |
| 0.01% | 45 (+6) | E010 | 0.0090% |

At 44 coefficients the best is 0.0102%, so 0.01% is reached at 45 and not below. The stored fit is 2% above the
program's optimum (0.0088%) because 20 Lawson steps follow the program's weights. Counting the six shape constants, E010
has 51 numbers, and with at most 45 numbers in all the best is 0.0102% (44 coefficients).

**Without a table** (E010s): Δ∞ = 2π/ω∞, ω∞² = Σ b_p k^p over p = 1, ½, 0, −½, −1, −3/2, fitted to the 60 states of D =
∞ (k = 1 to 100; b = 1.8997355, 4.0317523, 7.3376883, −0.5345004, 3.5309948, −1.6570319, `period_every_coef.csv` rows
INF), worst miss 0.0054% in ω∞ (`period_every_inf.csv`). The same structure refitted gives 0.0096% over the rows, 45 + 6
numbers. The k-dependence outside 1 to 100 is not tested; LADDER_LAW.md's ω² = 1.89506 k + 4.1174 √k + 6.9355 stands for
k above 50.

**Which pair of variables** (`period_every_pairs.csv`, least-squares misses in % on the thinned rows,
fewest-coefficients caps):

| base, x from, v from | ≤ 16 | ≤ 24 | ≤ 32 | ≤ 40 | ≤ 47 |
|---|---|---|---|---|---|
| own, k, k | 0.52 | 0.26 | 0.122 | 0.072 | 0.037 |
| own, k, ω∞ | 0.65 | 0.178 | 0.060 | 0.038 | 0.025 |
| own, ω∞, k | 0.66 | 0.227 | 0.116 | 0.040 | 0.025 |
| own, ω∞, ω∞ | 1.16 | 0.31 | 0.139 | 0.046 | 0.032 |
| sq1, k, k | 0.47 | 0.238 | 0.082 | 0.058 | 0.032 |
| sq1, k, ω∞ | 0.53 | 0.182 | 0.061 | 0.037 | 0.023 |
| sq1, ω∞, k | 0.53 | 0.236 | 0.102 | 0.055 | 0.022 |
| sq1, ω∞, ω∞ | 0.70 | 0.204 | 0.135 | 0.060 | 0.038 |

Using k for both costs a factor 1.4 to 2 at 32 and 47 coefficients. Taking one of the two from ω∞ helps, and using it
for both does not. The pairs differ by about 2 or less at one size, so this test does not pick one pair as the smooth
one in both limits. Base `sq1` has the right large-k form (Δ ≈ k s + a) only when c₂ = 0, so that v goes to 0 as k
grows. Forcing c₂ = 0 costs a factor 5: the best of 12 structures of 36 to 47 coefficients, tuned, reaches 0.047% (45
coefficients) against 0.0090% (`period_every_c2zero.csv`). The fits chose c₂ near 3, which keeps v near 0.4 at large k,
and with it the polynomial does not keep the large-k form (section 3).

## 3. Both limits (`period_every_asym.py`, `period_every.py limits`)

**D → ∞ at fixed k.** c₁ = n (Δ − Δ∞) from the largest solved D of each solution above n = 300
(`period_every_limits.csv`): E010 and the solved rows agree to 0.00 to 0.13% for k = 3 to 50 (k 3: +0.04%, 8: +0.13%,
20: +0.03%, 50: −0.06%).

**k → ∞ at fixed D.** The solved periods at fixed D are interpolated in ln n and fitted by Δ = k s + a (the last 3 or 4
solutions k ≥ 2) and Δ = k s + a + b/k (5 or more); the spread is over those window choices, not an enclosure.
Selected rows of `period_every_asym.csv`:

| D | solutions used | s n^1.5 | a | b |
|---|---|---|---|---|
| 3.01 | 2, 3 | 6.601 | −4.893 | |
| 3.1 | 2, 3 | 6.839 | −2.841 | |
| 3.5 | 2, 3 | 8.397 | −0.413 | |
| 4 | 2, 3 | 10.263 | 0.439 | |
| 5 | 2 to 4 | 13.64 ± 0.01 | 0.666 ± 0.009 | |
| 6 | 2 to 4 | 14.89 ± 0.11 | 1.120 ± 0.051 | |
| 8 | 2 to 6 | 15.31 ± 0.02 | 1.678 ± 0.009 | +0.027 |
| 10 | 2 to 7 | 15.22 ± 0.03 | 1.899 ± 0.007 | −0.104 |
| 14 | 2 to 8 | 14.94 ± 0.04 | 1.994 ± 0.008 | −0.151 |
| 20 | 2 to 10 | 14.44 ± 0.00 | 1.948 ± 0.000 | −0.024 |

Toward D = 3, s n^1.5 falls from 15.3 (D 8) to 10.3 (D 4) and 6.6 (D 3.01), and a falls from 2.0 (D 14) to 0.44 (D 4),
through zero near D 3.6, to −4.9 (D 3.01). Both come from solutions 2 and 3 alone below D 5, so they are two-point
lines. b is small (−0.15 to +0.03) where it can be fitted, which is D 8 and up. s n^1.5 agrees with STEP_FIXED_D.md at D
11 to 20 (15.0 to 14.4).

The formula does not have this limit. At fixed D its correction is a polynomial in u and v, and at x above about 2.5 for
k ≥ 4 it runs away (E010 gives 61 for solution 8 at D 4, where the line through solutions 2 and 3 gives 29.5, and 1395
for 11 at D 3.5). `value()` therefore continues the period linearly in k from solutions ka and ka − 1, ka the largest
whole number up to cut·n and at least 3. The cut is x = 1.6 for solutions 4 to 11 and 0.6 from solution 12 up. Tested
with the cut lowered (`period_every_cont.csv`, every solved row of solutions 4 to 11 beyond it): cut 0.4, 104 rows,
worst 1.0%; cut 0.6, 41 rows, 0.66%; cut 1.0, 5 rows, 0.29%. No solved row of solutions 12 and up lies beyond their cut,
so there it is not tested; the steps rise with k at D 8 and below (STEP_FIXED_D.md), which the line does not have.

**Why the lower cut.** The steepness −d ln Δ/d ln(D − 2) of the calculated law for high solutions (`limit_curve.csv`)
rises with x toward 3/2, and the solved rows follow it. With one cut at 1.6 the formula's steepness for solution 50
fell from 0.90 at x = 0.7 to 0.75 at x = 1 and 0.59 at 1.5. With the cut at 0.6 it is 0.91, 1.02 and 1.15, against 0.88,
1.00 and 1.14 for the law. `check` holds solutions 12 to 50 within 0.15 of the law from x 0.6 to 2;
`--mutate=flat`, the single cut, fails.

## 4. Low D (`period_every.py lowd`)

The structure of E010 and one with I and L each raised by one (70 coefficients), shape constants tuned for each lower
limit (`period_every_lowd.csv`, worst miss over all rows, %). The same worst miss holds at each of solutions 1, 2, 3 and
4 to 50, since the fit is minimax.

| D from | rows | 45 coefficients | 70 coefficients |
|---|---|---|---|
| 4 | 3377 | 0.0084 | 0.0055 |
| 3.5 | 3409 | 0.036 | 0.012 |
| 3.1 | 3451 | 0.053 | 0.028 |
| 3.03 | 3482 | 0.21 | 0.12 |

L35, L31 and L303 are stored (`fit` refits them with the minimax weights; 0.036%, 0.053%, 0.21%). Below D 3.03 solution
1 changes by order 1 over 10⁻⁵ in D (RT rows from D 3.0000056); that is not tried.

## 5. Why solution 1 leaves the line (`period_every_why1.py`)

e_q(D) = (q₁ − (2q₂ − q₃))/(q₃ − q₂) is how far solution 1's q lies off the straight line through solutions 2 and 3, in
steps. `period_every_why1.csv`, `_ek.csv`, `_peaks.csv`:

| D | 3.3 | 3.5 | 3.8 | 4 | 4.5 | 5 | 5.5 | 6 | 6.8 | 7 | 8 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| e_Δ | −0.124 | −0.160 | −0.182 | −0.172 | −0.095 | −0.028 | −0.0002 | +0.005 | +0.0001 | −0.002 | −0.012 |

**What changes.** The line holds within 0.6% of a step between D 5.5 and 6.8 (zeros at 5.51 and 6.81). Below D 5 the
miss grows to −18% of a step at D 3.8 and falls to −12% at D 3.3. Above D 6.8 it is slightly negative and smooth: e_k
shrinks with k (at D 15, k = 1 to 6: −0.047, −0.022, −0.012, −0.007, −0.004, −0.003), so solution 1 is the first of a
regular sequence there. The sequence changes sign at D 6.8 for k = 1, near 8 for k = 2 and between 8 and 10 for k = 3.
Solution 4 is solved only down to D 5, so the same test for solutions 2 and 3 cannot go below it.

**What was tested** (rules in `period_every_why1.py`, written with the script; the first rule let one hypothesis hold by
chance and was tightened after that run, see its docstring). A hypothesis "q carries the departure" holds when e_q has
the same sign as e_Δ at 80% of the grid D 3.3 to 8, its sign changes lie within 0.3 of those of e_Δ, and the correlation
is at least 0.9.

| q | verdict | why |
|---|---|---|
| light-cone x | fails | r = +0.92, but e_x stays near −1 and never changes sign |
| J of the cone | fails | opposite sign |
| least d of the plateau | fails | r = +0.27 |
| width of the plateau | fails | r = +0.72, crossings 3.4, 4.7, 7.0 against 5.5, 6.8 |

Controls: q = Δ holds (r = 1), q = k fails, and swapping solutions 2 and 3 in the Δ control makes it fail (exit 1).

Observations without a test: the maximum of Δ(D) lies at D 3.76, 3.20 and 3.07 for solutions 1, 2, 3, and that of x at
4.25, 3.53 and 3.30 (`_peaks.csv`). The gaps (0.56, 0.13 and 0.72, 0.23) are not equal. This is a reading of three
numbers and was not tested; a test would be solution 4 at D 3.5 to 5, against the line through 3 and 4 for solution 2.
**Nothing in the data explains why solution 1 leaves the line.** Below D 5 its Δ lies below the line of 2 and 3 (e_Δ
negative); x of solution 1 lies 0.7 to 1.6 steps below the line of x of 2 and 3 at every D from 3.3 to 8.

## 6. Left-out tests and controls (`period_every.py folds`, `check`)

Bars from section 0. The fit is redone on the thinned rows without the left-out ones, the structure and shape constants
stay. Worst miss over the left-out rows, %, and in the last column over those at D 5.1 or more (added after the first
run, to separate the data-poor region); E010 first (`period_every_folds_E010.csv`, `_E100.csv`, `_E030.csv`):

| left out | bar | E010 | E010, D ≥ 5.1 | E030 | E100 |
|---|---|---|---|---|---|
| solution 2 | 0.1 | **16.3** | 3.36 | **1.53** | **1.08** |
| solution 3 | 0.1 | **0.875** | 0.056 | **6.41** | **6.42** |
| solution 4 | 0.03 | **0.739** | 0.438 | **0.054** | **0.147** |
| solution 5 | 0.03 | **0.136** | 0.136 | **0.063** | **0.092** |
| solution 6 | 0.03 | 0.026 | 0.026 | 0.028 | **0.061** |
| solution 7 | 0.03 | 0.014 | 0.014 | **0.049** | **0.091** |
| solution 8 | 0.03 | 0.009 | 0.009 | **0.032** | **0.049** |
| solution 9 | 0.03 | 0.009 | 0.009 | 0.027 | **0.057** |
| solution 10 | 0.03 | 0.019 | 0.019 | 0.023 | **0.071** |
| solution 11 | 0.03 | 0.011 | 0.011 | 0.023 | **0.066** |
| D 4 to 5 | 0.3 | **19.2** | | **20.6** | **23.7** |
| D 6 to 8 | 0.1 | **0.282** | 0.282 | 0.085 | **0.125** |
| solution 1 (no bar) | | 89.3 | | 12.6 | 45.5 |
| G, in the same order | | 0.39, 0.40, 0.13, 0.083, 0.059, 0.115, 0.074, 0.073, 0.053, 0.126; D 4 to 5 0.72, D 6 to 8 0.19; solution 1: 8.5 | | | |
| solutions 15, 20, 30, 40, 50 (no bar) | | 0.008, 0.014, 0.005, 0.006, 0.013 | | 0.02 to 0.05 | 0.04 to 0.07 |

Bold: bar missed. E010 passes 6 of 12, E030 5 of 12, E100 none. Leave-one-out costs the low-D rows their only support:
at D below 5.08 solutions 1 to 3 are the only data. More coefficients help the high solutions (E010) and hurt the low
ones. A search over the 129024 structures for the best left-out score (`period_every.py scan_cv`,
`period_every_scan_cv.csv`; the score is the worst fold miss over its bar) found none under 5.9 (29 coefficients, in-fit
0.22%). `cvtune` tuned the shape constants of the 37 candidates of 18 to 40 coefficients for that score
(`period_every_cvtune.csv`); the best is G, score 4.4 (26 coefficients, in-fit 0.19%): no structure meets the bars.

**A baseline with no fit** (`period_every_asym.py`, `period_every_asym_interp.csv`): the period of solution k taken as
the average of solutions k − 1 and k + 1 at the same D (spline values, over the D where all three are solved). Worst
miss in %: solution 3: 0.85, 4: 0.61, 5: 0.46, 6: 0.78, 7: 0.78, 8: 0.70, 9: 0.20, 10: 0.17, and 2: 4.4 (1.2 from D
5.1). E010 left out does no better than this for solutions 3 and 4 (0.88, 0.74), G does 2 to 6 times better for
solutions 3 to 5 (0.40, 0.13, 0.083) and E010 is 9 to 80 times better for
solutions 6 to 10 (11 has no neighbour above). The bars of 0.1% and 0.03%
for solutions 2 to 5 were tighter than what an average of neighbours gives by a factor 8 to 44.

**Estimate by region** (worst left-out miss, rounded up; `period_every_est_E010.csv`, `_est_G.csv`): E010: k 2 to 3:
20%; k 4 to 50 with x up to 0.3: 0.02%; x 0.3 to 1: 0.1%; x above 1: 1% (5 rows only); solution 1: no estimate
(extrapolation, 89%). G: 1%, 0.1%, 0.2%, 0.5% and 10%. The regions hold left-out rows of solutions up to 11 only where x
is above 0.3.

**Planted table** (`period_every.py plant`). With each row's own error as noise (rule of section 0) the refit is 0.179%
from the planted formula, bar 0.001%: **failed**. One row, solution 2 at D 48, carries a stated error of 0.15%, and the
minimax refit follows it (the row itself agrees with the formula to 0.009%, so the stated error is too large). With row
errors capped at 10⁻⁵ the refit is 0.0038% away, bar 0.005% (half the form's own, set after the first run): ok. The fit
multiplies noise by about 10 on its worst rows because its coefficients cancel.

**Controls** (`check`, exit codes): none 0; `--mutate=move` (solution 6 moved by 0.05%) 1; `labels` (solutions 6 and 7
exchanged) 1; `coef` (one coefficient of E010 changed by 0.1%) 1; `plant` (a term 10⁻³ sin(20 ln D) planted) 1.
`plot_period_every.py --mutate=shift` exits 1.

## 7. Forecasts (`period_every_forecast.csv`, stored before any of these points was solved)

The first stored version had four forms and the region value as the estimate; the fifth form and the spread term were
added later, before any solve. Each is below the lowest D solved for that solution (4 at D 5, 5 at 6.25, 6 at 8, 7 at
9.7, 8 at 12.1, 10 at 18, 11 at 22, 20 at 102).

| solution, D | x | E100 | E030 | E010 | E010s | G | spread | estimate |
|---|---|---|---|---|---|---|---|---|
| 4, D 4.6 | 1.54 | 12.4841 | 12.4857 | 12.4900 | 12.4874 | 12.5604 | 0.61% | 1% |
| 5, D 5.5 | 1.43 | 12.0089 | 11.9686 | 11.9875 | 11.9829 | 12.0033 | 0.34% | 1% |
| 6, D 7 | 1.20 | 9.6742 | 9.6555 | 9.6660 | 9.6639 | 9.6725 | 0.19% | 1% |
| 7, D 9 | 1.00 | 7.5908 | 7.5868 | 7.5909 | 7.5912 | 7.5866 | 0.06% | 0.1% |
| 8, D 11.6 | 0.83 | 6.0297 | 6.0289 | 6.0290 | 6.0296 | 6.0239 | 0.10% | 0.1% |
| 10, D 16 | 0.71 | 4.8152 | 4.8090 | 4.8067 | 4.8068 | 4.8026 | 0.26% | 0.5% |
| 11, D 21.5 | 0.56 | 3.7601 | 3.7581 | 3.7578 | 3.7577 | 3.7547 | 0.14% | 0.2% |
| 20, D 45 | 0.47 | 2.5447 | 2.5409 | 2.5420 | 2.5437 | 2.5133 | 1.24% | 2% |

The estimate is the larger of E010's worst left-out miss in the region of x (section 6) and the spread of the five forms
(largest minus smallest, over the mean), rounded up. Solution 20 at D 45 lies below that solution's lowest solved D, at
x = 0.47 where solutions 15 to 50 have no row (only 4 to 11 do): the five forms differ by 1.2% there, so the region
value of 0.1% would have been too small.

**Solved since** (`hp/data/points_log_s6_s11.csv`, solution 2 in `solver/rt/data/rt_values.csv`; none of these rows was
in the fit, whose lowest D are 4.13 for solution 2, 8 for 6, 9.7 for 7, 12.1 for 8 and 22 for 11; `period_every.py K D`
prints E010):

| solution, D | x | E010 | solved | miss |
|---|---|---|---|---|
| 2, D 4 | 1.00 | 7.68221 | 7.69631 | −0.183% |
| 2, D 5 | 0.67 | 5.91845 | 5.91817 | +0.005% |
| 2, D 6 | 0.50 | 4.84695 | 4.84723 | −0.006% |
| 2, D 7 | 0.40 | 4.19590 | 4.19606 | −0.004% |
| 6, D 7.8 | 1.03 | 8.21962 | 8.21789 | +0.021% |
| 6, D 7.6 | 1.07 | 8.53565 | 8.53226 | +0.040% |
| 6, D 7.4 | 1.11 | 8.87969 | 8.87401 | +0.064% |
| 7, D 9.3 | 0.96 | 7.26131 | 7.26091 | +0.005% |
| 8, D 11.6 | 0.83 | 6.02905 | 6.03001 | −0.016% |
| 11, D 21.5 | 0.56 | 3.75777 | 3.75756 | +0.006% |
| 11, D 21 | 0.58 | 3.84251 | 3.84238 | +0.003% |
| 11, D 20.5 | 0.59 | 3.93248 | 3.93248 | under 0.0001% |
| 11, D 20 | 0.61 | 4.02817 | 4.02835 | −0.0046% |
| 11, D 19.5 | 0.63 | 4.13011 | 4.13056 | −0.011% |

The miss of solution 6 grows from 0.02% to 0.06% between D 7.8 and 7.4, all beyond x = 1. That is above the 0.009% of
the fit's own rows and far below the 1% estimated for that region. Solution 11's miss changes sign near D 20.5. Solution
2 misses by 0.18% at D 4, while the fit's own row at D 4.13 misses by 0.009%: below the last fitted D the formula leaves
the solutions quickly.

## 8. Not done, and what is wrong elsewhere

- Solutions above 50 at finite D, D above 10⁵, and D below 3.03 are not tried. The picture stops at D 10⁵.
- No second implementation and no reviewer has seen the code. The scan, `pareto` and the folds share the data loader.
- The left-out bars for solutions 2 to 5 cannot be met with the data now solved (section 6); a solve of solution 4 below
  D 5, and of 2 and 3 on the grid between D 4 and 5, would decide whether the polynomial or the line extension is right
  there.
- The k → ∞ limit at fixed x is not tested (it is open in PERIOD_ALL.md section 4).
- The shape constants are tuned on the fit rows and are not re-tuned inside the folds.
- `issue.md` of the task's folder is the text of another issue (the second echoing solution); the scripts of `start/`
  were not there. The task was read from `TASK.md`.

## 9. Where E010 was fitted, and its largest misses (`period_every_ranges.csv`)

`period_every.py ranges` writes the table. Fitted D is the range of the rows in `period_every_rows.csv`. Later rows
are those solved after the fit, as the tables stood when this section was written: inside the fitted range, or below
it (none lies above). Solutions not listed have no solved row. "3 of 8, 0.0122 %" reads: of 8 later rows 3 miss by
more than 0.01%, the worst by 0.0122%.

| solution | fitted D | largest miss, fitted rows | later inside: over 0.01 %, worst | later below: over 0.01 %, worst |
|---|---|---|---|---|
| 1 | 4 to 50000 | 0.0088 % | none | none |
| 2 | 4.13125 to 8000 | 0.0089 % | 0 of 3, 0.00569 % | 1 of 1, 0.183 % |
| 3 | 4 to 2054.98 | 0.0091 % | 0 of 4, 0.00729 % | none |
| 4 | 5 to 2934.83 | 0.0087 % | 0 of 3, 0.00406 % | 10 of 10, 0.375 % |
| 5 | 6.25 to 32000 | 0.0087 % | 3 of 8, 0.0122 % | 13 of 13, 8.4 % |
| 6 | 8 to 32000 | 0.0087 % | none | 3 of 3, 0.064 % |
| 7 | 9.7 to 4395.11 | 0.0087 % | none | 0 of 1, 0.00543 % |
| 8 | 12.1 to 2668.2 | 0.0089 % | none | 1 of 1, 0.0159 % |
| 9 | 17.7 to 2668.2 | 0.0087 % | none | none |
| 10 | 18 to 2668.2 | 0.0088 % | none | none |
| 11 | 22 to 2668.2 | 0.0087 % | none | 1 of 5, 0.0108 % |
| 15 | 53.9674 to 727.069 | 0.008 % | none | none |
| 20 | 102 to 402 | 0.0091 % | none | none |
| 30 | 302 to 1430.76 | 0.0054 % | none | none |
| 40 | 402 to 1469.87 | 0.0056 % | none | none |
| 50 | 502 to 1524.67 | 0.009 % | none | none |
