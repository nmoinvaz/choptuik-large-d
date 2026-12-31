# The second echoing solution at finite D (#1326)

**Verdict.** The equations have a second echoing solution at every one of 25 dimensions tried, D 36 to 8000. Its echo
period is shorter than the known one's above D 44.4 and longer below. As D grows it tends to the second zero of the
selection rule: its amplitude and its period, read at D = ∞ from the finite-D solves alone, are A = 3.6685113 and ω/ω∞ =
1.0988427, and the rule's zero is at 3.66853 ± 10⁻⁴ and 1.09884 (1.09873 to 1.09894). *Numerical evidence*, no bound.
From D = 10002 up its existence is *certified* ([A_all_second_box.md](../proof/A_all_second_box.md)). The full solves
and the rule share the field equations and nothing else past the start. This note's own solves run from D 7 to 8000.
`hp/data/solutions_all_D.csv` has the second solution from D 3.00005 ([ECHO_LADDER.md](ECHO_LADDER.md) 1).

![The two solutions at D 1291, and their echo periods against D](../hp/data/two_solutions.svg)

`hp/data/solutions_all_D.csv` lists every solution solved so far, eleven of them, with the method, the grid and a grade
for each point. [ECHO_LADDER.md](ECHO_LADDER.md) explains the grades and says how far down in D each solution goes. The
table is written by `python3 plot_all_solutions.py table`, and
`python3 plot_all_solutions.py` draws it (both from `hp/`).

![Every echoing solution found so far, by dimension](../hp/data/solutions_all_D.svg)

## 1. The solves

Every row has harmonics 1 to 13 of the centre field free, M = 32 points in τ and a residual of 10⁻³¹ or less in
quad-double. Δ is good to about 10⁻¹¹: that is the largest last step (harmonic 13 at D 360), and the points agree with
each other better than that (section 2). It is an estimate, not a bound.

A finer grid confirms five of them. At D 300, 360, 519, 1291 and 2000, M = 48 with harmonics to 17 (19 at D 300 and
1291) freed moves Δ by −2.2×10⁻¹³, −1.2×10⁻¹³, −2.6×10⁻¹⁴, +2.1×10⁻¹⁴ and +2.3×10⁻¹⁴. M = 48 alone, with harmonics to
13, moves it by 10⁻¹⁶ or less. At D 747 the M = 48 solve did not converge: its residual stalled at 5×10⁻²⁵ with harmonic
13 not released, so that row is M = 32's (raw `I1326-surface/C_tail/D747`).

D 8000 is the weakest row. Harmonic 13's last step there still moved Δ by 1.2×10⁻¹², and the run stopped at a residual
of 8×10⁻⁴², short of its own target of 10⁻⁴⁸.

| D | Δ, second solution | Δ, known solution | horizon terms |
|---|---|---|---|
| 8000 | 1.498134793887 | 1.645190212271 | 12017 |
| 2000 | 1.504463994558 | 1.649074313745 | 3017 |
| 1291 | 1.509092157645 | 1.651913434025 | 1954 |
| 896 | 1.514840279166 | 1.655438242294 | 1361 |
| 747 | 1.518583293874 | 1.657732666135 | 1138 |
| 519 | 1.528455446070 | 1.663780871388 | 796 |
| 360 | 1.542701599615 | 1.672499793793 | 557 |
| 300 | 1.551978070708 | 1.678171015401 | 610 |
| 275 | 1.557030352903 | – | 560 |
| 262 | 1.560036095591 | – | 560 |
| 250 | 1.563086213087 | 1.684955205942 | 504 |
| 240 | 1.565859359973 | – | 520 |

The start at D 1291 was built from D = ∞ data alone (`hp/second_seed.py`): the harmonics at the rule's second zero and
the first-order selection. The forecast written before that solve was Δ = 1.5073 to 1.5101. Each lower D started from
the D = ∞ field plus the solved points' corrections in powers of 1/(D − 2) (`hp/second_walk.py`). The stages of every
solve are in `hp/data/second_solution.csv`.

**Controls.** The same pipeline from D = ∞ data finds the known solution at D 1291 to 9×10⁻³² of the stored Δ. The walk
down on the known solution gave the stored Δ at six D, the worst off by 1.7×10⁻¹⁰. The state at D 1291 put into a second
formulation of the equations (form A, double-double) leaves a residual of 4×10⁻²⁰, against 8×10⁻²³ for the known
solution.

## 2. The limit

`hp/second_solution_limit.py` passes a polynomial in 1/(D − 2) through the points of largest D and reads it at D = ∞. No
D = ∞ number enters.

| points used | known Δ minus its limit | second Δ | second ω/ω∞ | second A |
|---|---|---|---|---|
| 4 | 2.3×10⁻¹⁰ | 1.4960227820 | 1.098842721 | 3.6685112751 |
| 5 | 3.8×10⁻¹² | 1.4960227810 | 1.098842722 | 3.6685112731 |
| 6 | 9.7×10⁻¹⁴ | 1.4960227810 | 1.098842722 | 3.6685112731 |
| 7 | 3.7×10⁻¹⁵ | 1.4960227810 | 1.098842722 | 3.6685112731 |
| 8 | 1.7×10⁻¹⁶ | 1.4960227810 | 1.098842722 | 3.6685112731 |
| 12 | – | 1.4960227810 | 1.098842722 | 3.6685112731 |

- **The control** is the known solution at the nine D that both have. Its limit is known from #1098 (Δ∞ =
  1.643893745125…), and eight points give it to 2×10⁻¹⁶. The second's limit moves by 6×10⁻¹² between 6 and 12 points,
  about the error of its Δ.
- **Each point against the other eleven.** Left out one at a time, the Δ come back to between 10⁻¹³ and 2×10⁻¹², and to
  3×10⁻¹¹ at the end point D 8000. So the twelve solves lie on one smooth branch. A Δ moved by 10⁻⁶ (`--mutate=point`)
  fails this test at every point.
- **Against the rule.** Both coordinates of the zero agree within its own spread. The rule's zero is known to 10⁻⁴ only,
  so the finite-D solves now locate it better than the inner problem does.
- **Truncated models** approach the same point. With M = 3, 5, 7 and 9 harmonics the rule's zero has ω/ω∞ = 1.12859,
  1.10297, 1.09772 and 1.09898, and A = 3.77059, 3.66191, 3.66854 and 3.66861
  (`solver/inner_stokes/data/second_zeros_by_M.csv`).
  - At M = 9 it is 1.3×10⁻⁴ from the solves' ω/ω∞ and 1.0×10⁻⁴ from their A. At M = 7 the distances were 1.1×10⁻³ and
    3×10⁻⁵, so A moved slightly away.
  - The steps do not yet shrink by a steady factor, as they do at the known zero, so M = 9 tests the agreement to about
    10⁻⁴ and no further.

- **The slope.** The same polynomials give Δ₁ = dΔ/d(1/n) = 16.9007 at D = ∞, and the control's as 10.375286 against its
  fitted 10.37528. The D = ∞ first-order equations give 17.991, 16.271 and 17.046 with 3, 5 and 7 harmonics
  ([FIRST_ORDER.md](FIRST_ORDER.md) 9).

**Forecasts**, each written before its solve ended. The ± is the spread over 7 to 10 points, and is no bound.
A miss of more than 3 spreads at D 8000 would have refuted the 1/n law of the points below.

| D | from | Δ | solved − forecast |
|---|---|---|---|
| 2000 | the ten points to D 1291 | 1.504463994549 ± 7×10⁻¹² | +9.2×10⁻¹², just outside |
| 8000 | the ten points to D 1291 | 1.49813479379 ± 8×10⁻¹¹ | +9.7×10⁻¹¹, 1.3 spreads |
| 8000 | the same and D 2000 | 1.49813479391 ± 1.6×10⁻¹¹ | −2×10⁻¹¹, 1.2 to 1.4 spreads |
| 220 | the ten points | 1.5721563567 ± 1×10⁻¹⁰ | −6×10⁻¹³ |
| 200 | the ten points | 1.5797027270 ± 5×10⁻¹⁰ | −1.5×10⁻¹¹ |
| 170 | the ten points | 1.594321694 ± 4×10⁻⁹ | −7×10⁻¹⁰ |
| 140 | the ten points | 1.61514207 ± 4×10⁻⁸ | −2.3×10⁻⁸ |

## 3. From D 220 down to 36, and the crossing

Each start is a polynomial in 1/(D − 2) through the solved points, and harmonics 3 to 13 are then released in turn
(`second_walk.py --plain=1`, `form_s.py release_ls --settle 1`; table `hp/data/second_solution_low.csv`).

| D | Δ, second solution | Δ, known solution | A, second solution | A, known solution |
|---|---|---|---|---|
| 220 | 1.5721563567 | – | 3.7983 | – |
| 200 | 1.5797027270 | 1.6950887525 | 3.8111 | 2.7918 |
| 170 | 1.5943216932 | 1.7039883896 | 3.8361 | 2.8046 |
| 140 | 1.6151420502 | 1.7166359683 | 3.8715 | 2.8229 |
| 120 | 1.6347426956 | 1.7285112430 | 3.9050 | 2.8402 |
| 100 | 1.6620921177 | 1.7450264844 | 3.9516 | 2.8645 |
| 80 | 1.7029462131 | 1.7695679143 | 4.0213 | 2.9010 |
| 65 | 1.7498861529 | 1.7975572204 | 4.1015 | – |
| 55 | 1.7952579989 | 1.8243819944 | 4.1792 | – |
| 50 | 1.8246985510 | 1.8416595030 | 4.2297 | – |
| 44 | 1.8688179936 | 1.8673527337 | 4.3055 | – |
| 39 | 1.9159417836 | 1.8945210441 | 4.3867 | – |
| 36 | 1.9505182785 | 1.9142684062 | 4.4465 | – |

**The two echo periods cross at D 44.42**, at Δ = 1.86533, and the solutions do not meet there. The second's amplitude A
(√(D − 2) times the size of the field's first harmonic) is 4.30, the known one's is still only 2.90 at D 80. So below D
44 Δ alone does not tell the two apart. A does.

- **No turning point.** Where a branch turns back in D, the slope m of Δ against 1/(D − 2) grows without bound and 1/m²
  falls to 0. Here 1/m² rises over the whole range, for Δ from 0.0037 to 0.0048 and for A from 0.00129 to 0.00159, as it
  does for the known solution. A planted turning point is found (`second_fold.py`, `--mutate=fold`).
- **Two routes to D 36.** A second solve there frees harmonics 1 to 13 at once from a fit through nine solved points
  (`second_full.py`), instead of one by one. The two Δ agree to 3×10⁻²⁸. They share the equations' code and the
  discretization.
- **How good Δ is.** Harmonics 15 and up are held at zero, except at D 80, 65 and 44, where 15 to 21 were released as
  well. That moved Δ by −7×10⁻¹², +2×10⁻¹³ and +3×10⁻¹¹. So the other rows are good to about 10⁻¹⁰, an estimate and not
  a bound.
- **Growth rates on the real axis.** At D 100 a scan finds one growing rate, 1.98371 (the known solution's is 2.02785),
  and at D 250 it is 1.99626 (2.01170), besides the gauge rate ([MODE_COUNT.md](MODE_COUNT.md) 11). It cannot see
  complex pairs.
- **Three growing modes at D 55 and 65.** A count of det M's zeros with Re λ > 0 (M 32, harmonics up to 11, 13 or 15
  free) finds, besides the gauge rate, one real rate and one oscillating pair, the same at the three cuts:

  | D | real rate | pair | kind |
  |---|---|---|---|
  | 50 | 1.94108 | 2.24115 ± 0.72503i | roots only, no count |
  | 55 | 1.95126 | 2.23685 ± 0.76369i | count |
  | 65 | 1.96464 | 2.23100 ± 0.82408i | count |
  | 80 | 1.97559 | 2.2256 ± 0.8877i | roots only, no count |

  The known solution at D 61 is the control, and its count is the stored one. At D 250 double-double cannot count: the
  control fails there. No state at a second M was counted at finite D. What supports the pair instead is its limit:
  taken to D = ∞ it lies between 2.201 and 2.214 ± 1.174i to 1.183i (a spread over fits), and the inner problem at the
  second zero, other equations and other code, has 2.2101 ± 1.1835i at M = 7 (`second_modes_limit.py`; numerical
  evidence).

![The oscillating growing pair from finite D to D = infinity](../hp/data/second_modes_limit.svg)

### From D 12 to D 7 on finer grids

Gundlach's form with all harmonics of p1 free, on 64 to 96 points in τ, follows the second solution from D 12 down to D
7. The rows are in `hp/data/second_solution_low.csv`, each with its M, its error and what the error is (`err`,
`err_kind`). They were solved on branch `wip/i1326-scan` (report [REPORT_1326d.md](REPORT_1326d.md), commit 2dd7f11eb)
and typed from that report: the table has no A and no known solution for them, and `second_low_table.py` keeps them and
does not recompute them. The error is the change from the next smaller grid, not an enclosure.

| D | M | Δ | err | err is |
|---|---|---|---|---|
| 12 | 64 | 2.9025592280325340 | 4.7×10⁻¹⁴ | M 64 minus M 48 |
| 9 | 64 | 3.4566512644954688 | 2.5×10⁻¹¹ | M 64 minus M 48 |
| 8.25 | 64 | 3.677940767486427055 | 1.72×10⁻¹⁰ | M 64 minus M 48 |
| 8 | 96 | 3.7640916265690942 | 6.7×10⁻¹⁶ | M 96 minus M 80 |
| 7.5 | 96 | 3.960173361578197468239 | 9.2×10⁻¹⁶ | M 96 minus M 80 |
| 7.4375 | 96 | 3.9872534988350460 | 3×10⁻¹⁷ | spread of the iterates, unconverged |
| 7.00390625 | 96 | 4.19403345289123 | 1.5×10⁻¹⁴ | spread of the iterates, unconverged |

- **Resolved** means the change from M 80 to M 96 is at most 2.4×10⁻¹⁵ at the eight D from 8.125 to 7.5, and p1's top
  harmonic at M 96 is at most 1.2×10⁻⁸. At D 12 to 8.25 the rows are at M 64 and resolved to the error shown.
- **Unconverged.** At D 7.4375 |F| stops at 1.7×10⁻¹⁹ after four steps, and at D 7.00390625 the solve started from a
  state of the second solution in the other formulation (form A) and was stopped after two steps at |F| 3×10⁻¹⁴. Both
  values are iterates.
- **No fold** between D 12 and 8.5 (`second_fold.py` on the M 64 states, exit 0; `--mutate=fold`, exit 1): Δ's slope in
  1/(D − 2) stays near 12.9 there.
- **The M 64 rows below D 7.5** (D 7.375 to 6.875) are not in this table. Their p1 truncation passes 10⁻⁵ at D 7, and
  the M 64 grid stops at D 6.85. They are in `hp/data/solutions_newest.csv` as preliminary.
- **The D 12 row** agrees with an independent series from the centre (17 harmonics) to 8.7×10⁻⁷, inside that series' own
  change of 1.5×10⁻⁴ with the number of harmonics. That is no check to digits.

The rows of the RT solver (`solver/rt/data/rt_values.csv` on branch `wip/i1326-rt-lowd`) are under review and are not in
this table.

## 4. Three traps below D 300

- **A horizon series that is too short.** With 430 terms at D 275 harmonic 13's phase is +0.284, off the trend of the
  other points. With 560 it is +0.198, and the forecast was +0.199 ± 0.005. Δ moves by 2×10⁻¹² there. At D 250, harmonic
  13's first step is 2×10⁻⁵ with 392 terms and 8×10⁻⁹ with 504, and Δ moves by 1.2×10⁻¹⁰. The residual does not show the
  error, since it is measured with the same truncated series. The usual 1.5 D + 17 terms are enough at D 300, where 467
  and 610 terms give the same Δ to 5×10⁻¹⁵. Below that, use at least 500. From D 360 up a longer series was not tried.
  Holding harmonics 15 to 19 at their extended values instead changes nothing, so the truncation in τ is not the cause.
- **The rule that |F| may not rise.** At D 262 and 240 a Newton iteration with harmonics 1 and 3 free and 5 to 13 held
  stops at |F| = 3×10⁻¹³ (D 262), even from the neighbors' states and with a longer series. The cause is the step rule,
  not the equations: harmonic 3 is a weak direction, and a good step along it raises |F| before the next one lowers it.
  With `form_s.py jump --own 1`, which also accepts a step whose own next correction is smaller, the same start
  converges at D 262 in 9 steps to 1.1×10⁻²⁸. Without it, 17 steps end at 2.7×10⁻¹³. Releasing harmonic 3 in its own
  outer step also works (`form_s.py release_ls --harm 3,5,7,9,11,13`): three steps at D 262, four at D 240.
- **A start rounded to float64.** At D 24 center harmonic 13 has a singular value of 5×10⁻¹⁶, so the 10⁻¹⁶ of rounding
  in a float64 start is a step of about 0.1 along it. `form_s.py jump` made its starts in float64 until 2026-12-23, also
  from a single solved state. The D 24 state resampled to M = 48 then left the linear range at once (first step 0.044)
  and never came back. With the start in eight parts (`--fit o8`, now the default) it converges in 3 steps, and Δ
  differs from M = 32 by 2.0×10⁻¹³. `form_s.py fit_check` is the planted test, `--mutate f64` its control.

## 5. What it does not show

- It is not critical, as far as these counts go: it has three growing modes at D 55 and 65 (section 3), and three at D =
  ∞ at M = 3 and 5, against one for the known solution (GAMMA.md, "The count at the second zero"). So it should not be
  the threshold of a one-parameter family. The same three rates are found at M = 7, where no box was counted. At D 1291
  a scan of the real axis finds one real growing rate, 1.99956, and at D 2000 it is 1.99973 (GAMMA.md 1.3). Such a scan
  cannot see the pair.
- Between D 36 and D 12 no solve is reported here, and below D 7 the solves of this note stop. The second solution
  goes down to D 3.00005 in `hp/data/solutions_all_D.csv` ([ECHO_LADDER.md](ECHO_LADDER.md) 1), by other solves.
- The limit assumes that Δ is a power series in 1/D, as the known solution's limit does.

## 6. Reproduce

RAW is the raw-data clone. The states, starts and scripts of the runs are in `I1326-win2/`, for D 2000 in
`I1326-surface/`, below D 240 in `I1326-dh370/`, and for the growing modes in `I1326-win2-count/`.

```
cd hp
python3 second_solution_csv.py RAW/I1326-win2 --check=data/second_solution.csv        # exit 0; --mutate=low: 1
python3 second_solution_limit.py                                                      # exit 0; --mutate=point: 1
python3 second_low_table.py RAW/I1326-dh370/low data/second_solution_low.csv --known=RAW --check  # exit 0; --mutate=delta: 1
python3 second_fold.py data/second_solution_low.csv                                   # exit 0; --mutate=fold: 1
python3 plot_two_solutions.py RAW/I1326-win2
python3 second_low.py csv data/second_solution_low_modes.csv data/second_solution_low_modes.json
python3 second_modes_limit.py --svg data/second_modes_limit.svg                       # exit 0; --mutate=m3: 1
```

## 7. Growing modes at D 4 (#1331)

Solution 1 has one growing mode at D 4 and is the only one seen in a collapse there. Solution 2 has three at D 4.13125,
counted by `rtshoot modes` (rate λΔ/4π; the strip −0.05 ≤ Im ≤ 0.55 holds every rate once). The box 0.04–2.5 closes at M
32: winding 4 = 6 zeros less 2 poles, sum to 0.005, ratio 0.0 (172 values; `rt_boxes.csv`). Of the six zeros, one is the
gauge shift of u (λ = 0.3416), three are physical and two violate the constraint (it stays of order 1). At M 48 the
physical zeros keep their rates to 1.2×10⁻⁹ and their constraint falls from 1–2×10⁻³ to 5–10×10⁻⁶; the zero at 0.115 +
0.164i does not persist, the one at 0.304 + 0.5i persists and still violates. M 48 has no box: its rows are "found".

Solution 3 has five real physical zeros at D 4, the number the rule 2n − 1 of D = ∞ gives
([ECHO_LADDER.md](ECHO_LADDER.md) section 8). They were found on thin ellipses about the real axis at M 64, not counted:
no box was run (over 10 h), and no complex zero was searched for, so five is the least number. The ellipses cover the
real rates 0.19 to 4.55.

- From 1.35 up the ellipses separate the zeros they hold from the rest by 10⁹ and more.
- On 0.19–0.69, 0.15–1.05 and 1.0–1.4 they do so only by 3 to 8 times. There det M was also evaluated in steps of 0.05
  from 0.25 to 1.4: it changes sign twice, at 0.6–0.7 and 0.95–1.05, where the zeros 0.6422 and 1.0161 lie.
- At M 96 the zeros 1.0161 and 1.5134 keep their rates to 3×10⁻¹², and their constraint falls 700 and 1400 times. The
  other three have M 64 only.

Solution 4 has seven real growing modes at D 4, again the number of the rule. The state on 128 points was cut to 64.
The sign of det M was taken at the real rates 0.25 to 4.55 in steps of 0.05. It changes seven times, and none of the
changes is at a pole: the state's poles with a real rate above 0.05 are at 0.1525 and 0.3622, both double, where the
sign does not change (`rt_shoot_poles.py`). Newton's method from random vectors then gives the zeros at the rates
0.6306, 0.9890, 1.4380, 1.8613, 2.4056, 2.9173, 3.8378. For the first it had to start at the zero itself, found from
nine determinants between 0.6302 and 0.6310: from 0.6255 it went to other zeros or did not converge. Each keeps the
linearized constraint to 9.4×10⁻³, and none is a gauge vector (the sine of the angle to the nearest one is at least
0.43). At M 96 the zeros 0.6306, 1.4380 and 3.8378 keep their rates to 5×10⁻⁹ and their constraint falls 100, 120 and
150 times.

Signs cannot see complex zeros or a close pair, so det M was then counted on M 64 over rates 0.02 to 6 (λ 0.017 to
5.0) and Im −0.02 to 0.52: four ellipses from 0.45 (`rt_rings.csv`), a rectangle 0.25–0.49 (`rt_boxes.csv`) and a
rectangle 0.02–0.25. Beyond the seven and the gauge shift of u there are five complex zeros:

- 0.0305 + 0.2090i, 0.0868 + 0.4413i: they break the constraint (1.1). No converged 96-point zero matches either.
- 0.1040 + 0.3332i, 0.4506 + 0.1013i: they break it (1.1, 1.0), and on 96 points too (0.0889 + 0.3489i, 0.4488 +
  0.0997i).
- 0.7692 + 0.5i: constraint 0.33 on M 64 and 96, which `kinds` calls breaking on 96.

So no further mode grows at rates 0.25 to 6; 0.02 to 0.25 is not settled, two of its zeros lacking the 96-point check.
Its rectangle is not in `rt_boxes.csv`: on M 64 the gauge zero there is 3.2×10⁻⁶ from μ, over the 10⁻⁶ that `check`
allows (M 96: 1.0×10⁻¹⁰). The same rule, applied outside the table, closes it (raw I1331-count4-mm5 5feae371,
`boxcheck.py`).

| solution | D | growing modes | rates λ | basis | M |
|---|---|---|---|---|---|
| 1 | 4 | 1 | 2.6740777 | counted | 16, 24 |
| 2 | 4.13125 | 3 | 1.1091290851, 1.7532817046, 2.8512381166 | counted | 32, 48 (found) |
| 3 | 4 | at least 5 (real) | 0.7126207, 1.1275299, 1.6793395, 2.1906314, 3.0925268 | found | 64 (96 for two) |
| 4 | 4 | 7 (real) at rates 0.25 to 6 | 0.5278865, 0.8279359, 1.2037407, 1.5581637, 2.0137999, 2.4421256, 3.2126779 | counted above 0.25 | 64 (96 for three) |
