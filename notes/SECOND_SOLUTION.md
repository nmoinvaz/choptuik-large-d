# The second echoing solution at finite D (#1326)

**Verdict.** The equations have a second echoing solution at every one of eleven dimensions tried, D 240 to 2000, with a
shorter echo period than the known one. As D grows it tends to the second zero of the selection rule: its amplitude and
its period, read at D = ∞ from the finite-D solves alone, are A = 3.6685113 and ω/ω∞ = 1.0988427, and the rule's zero is
at 3.66853 ± 10⁻⁴ and 1.09884 (1.09873 to 1.09894). *Numerical evidence*, no bound. The full solves and the rule share
the field equations and nothing else past the start.

![The two solutions at D 1291, and their echo periods against D](../hp/data/two_solutions.svg)

## 1. The solves

Every row has harmonics 1 to 13 of the centre field free, M = 32 points in τ and a residual of 10⁻³¹ or less in
quad-double. Δ is good to about 10⁻¹¹: that is the largest last step (harmonic 13 at D 360), and the eleven points agree
with each other better than that (section 2). It is an estimate, not a bound. At D 1291 harmonics 15 to 19 were freed as
well and moved Δ by 2.1×10⁻¹⁴, and M = 48 changes it by 8×10⁻¹⁹.

| D | Δ, second solution | Δ, known solution | horizon terms |
|---|---|---|---|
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
| 4 | 2.4×10⁻⁹ | 1.4960227911 | 1.098842715 | 3.6685112939 |
| 5 | 5.7×10⁻¹¹ | 1.4960227814 | 1.098842722 | 3.6685112738 |
| 6 | 2.1×10⁻¹² | 1.4960227810 | 1.098842722 | 3.6685112731 |
| 7 | 9.5×10⁻¹⁴ | 1.4960227810 | 1.098842722 | 3.6685112731 |
| 8 | 5.3×10⁻¹⁵ | 1.4960227810 | 1.098842722 | 3.6685112730 |
| 11 | – | 1.4960227811 | 1.098842722 | 3.6685112730 |

- **The control** is the known solution at the eight D that both have. Its limit is known from #1098 (Δ∞ =
  1.643893745125…), and eight points give it to 5×10⁻¹⁵. The second's Δ carry errors near 10⁻¹¹, so past 7 points its
  limit no longer settles: it moves by 7×10⁻¹¹ between 7 and 11 points.
- **Each point against the other ten.** Left out one at a time, the Δ come back to between 4×10⁻¹⁴ and 2×10⁻¹², and to
  9×10⁻¹² at the end point D 2000. So the eleven solves lie on one smooth branch. A Δ moved by 10⁻⁶ (`--mutate=point`)
  fails this test at every point.
- **Against the rule.** Both coordinates of the zero agree within its own spread. The rule's zero is known to 10⁻⁴ only,
  so the finite-D solves now locate it better than the inner problem does.
- **Truncated models** approach the same point from alternating sides, as they do at the known zero: ω/ω∞ = 1.12859,
  1.10297 and 1.09769 at M = 3, 5 and 7 (`solver/inner_stokes/data/second_zero_by_M.csv`).

- **The slope.** The same polynomials give Δ₁ = dΔ/d(1/n) = 16.9007 at D = ∞, and the control's as 10.375286 against its
  fitted 10.37528. The D = ∞ first-order equations give 17.991, 16.271 and 17.046 with 3, 5 and 7 harmonics
  ([FIRST_ORDER.md](FIRST_ORDER.md) 9).

**Forecasts**, each written before its solve ended. The ± is the spread over 7 to 10 points, and is no bound.

| D | from | Δ | solved − forecast |
|---|---|---|---|
| 2000 | the ten points to D 1291 | 1.504463994549 ± 7×10⁻¹² | +9.2×10⁻¹², just outside |
| 8000 | the ten points to D 1291 | 1.49813479379 ± 8×10⁻¹¹ | running |
| 8000 | the same and D 2000 | 1.49813479391 ± 1.6×10⁻¹¹ | running |
| 220 | the ten points | 1.5721563567 ± 1×10⁻¹⁰ | |
| 200 | the ten points | 1.5797027270 ± 5×10⁻¹⁰ | |
| 170 | the ten points | 1.594321694 ± 4×10⁻⁹ | |
| 140 | the ten points | 1.61514207 ± 4×10⁻⁸ | |

## 3. Two traps below D 300

- **A horizon series that is too short.** With 430 terms at D 275 harmonic 13's phase is +0.284, off the trend of the
  other points. With 560 it is +0.198, and the forecast was +0.199 ± 0.005. Δ moves by 2×10⁻¹² there. At D 250, harmonic
  13's first step is 2×10⁻⁵ with 392 terms and 8×10⁻⁹ with 504, and Δ moves by 1.2×10⁻¹⁰. The residual does not show the
  error, since it is measured with the same truncated series. The usual 1.5 D + 17 terms are enough at D 300, where 467
  and 610 terms give the same Δ to 5×10⁻¹⁵. Below that, use at least 500. From D 360 up a longer series was not tried.
  Holding harmonics 15 to 19 at their extended values instead changes nothing, so the truncation in τ is not the cause.
- **Harmonic 3 is a weak direction.** At D 262 and 240 a Newton iteration with harmonics 1 and 3 free and 5 to 13 held
  stops at |F| = 3×10⁻¹³ (D 262), even from the neighbors' states and with a longer series. Harmonic 3 released in its
  own outer step converges in three steps at D 262 and four at D 240 (`form_s.py release_ls --harm 3,5,7,9,11,13`).

## 4. What it does not show

- Nothing here says that this solution is critical. At D = ∞ it has three growing modes at M = 3 and 5, against one for
  the known solution (GAMMA.md, "The count at the second zero"), so it should not be the threshold of a one-parameter
  family. The same three rates are found at M = 7, where no box was counted. At D 1291 a scan of the real axis finds one
  real growing rate, 1.99956, and at D 2000 it is 1.99973 (GAMMA.md 1.3). Such a scan cannot see the pair.
- Below D 240 nothing is solved yet. The gap to the known Δ narrows from 0.145 at D 2000 to 0.121 at D 240.
- The limit assumes that Δ is a power series in 1/D, as the known solution's limit does.

## 5. Reproduce

RAW is the raw-data clone. The states, starts and scripts of the runs are in `I1326-win2/` and, for
D 2000, `I1326-surface/`.

```
cd hp
python3 second_solution_csv.py RAW/I1326-win2 --check=data/second_solution.csv        # exit 0; --mutate=low: 1
python3 second_solution_limit.py                                                      # exit 0; --mutate=point: 1
python3 plot_two_solutions.py RAW/I1326-win2
```
