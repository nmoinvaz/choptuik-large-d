# The step between echoing solutions at a fixed D (#1326)

**Verdict.** The question is not answered: no formula for the limit step s(D) was found, and the picture behind it
changed in one point. Status: *numerical evidence*, one *checked symbolically* (the ODE against the exact Friedmann
solution).

- **The steps head for 16, the limit of the scaling law** (*numerical evidence*, section 1.2). The factor $`s\,n^{1.5}`$
  ($`n=D-2`$) first falls with the solution's number k, then rises. The values 15.14 to 14.57 that the extrapolation of
  section 1 accepts at D 10 to 18 are the bottom of this dip and no limits ([TURNOVER.md](TURNOVER.md) section 2 had
  doubted them). At D 6.5 to 9 there are too few steps.
- **The step turns.** At D 20 it falls until solutions 9 and 10, then rises (section 1.1). At D 19 and below it still
  falls at the last solution solved, and from D 21 on it rises.
- **The limit orbit** does not exist within k = 3 to 7. The arriving side tends to a curve (differences fall, slowly).
  The leaving side does not: its differences stay or grow.
- **What the plateau is.** Not a static ball. The field is a *drifting* self-similar one: $`\partial_\tau\phi|_x`$ is
  the same at every x of the core to 0.5 to 3%, and equals κ_c = |Y(0)|/(2√n) = 0.88 to 1.0. The apparent gap (center
  0.96, cone 0.69) is not one: |m| on the cone is the rate along the cone, which moves in x. But κ_c itself falls by 13%
  per unit τ across the plateau, so the core is a self-similar solution with a slowly changing drift, not one exact
  solution.
- **No oscillation found** in solution k+1 minus solution k on the plateau: no complex pair at 2π/s, π/s or 4π/s. A
  Shilnikov mechanism with those b is not supported. The pass test of step 4 is not met by any candidate.

## 1. The limit step (`solver/inner_conv/step_fixed_D.py`)

Steps $`t_j=(P_{j+1}-P_j)\,n^{1.5}`$ from cubic splines in ln n of `hp/data/solutions_all_D.csv`, solutions 2 and up.
The limit uses the last four steps, $`t=s+a\,k^{-p}`$ with p fitted (value s); the error is the larger of the change
when the last step is dropped and the gap to Aitken's geometric limit. It is a spread over fit choices, not an
enclosure. Refused when under five steps, p below 1/2, the last differences do not shrink, or the error exceeds 1% (set
before the run).

| D | steps used | s n^1.5 | ± | p | verdict |
|---|---|---|---|---|---|
| 6.5 to 9 | 2 to 5 | | | | few steps |
| 10 | 2 to 6 | 15.144 | 0.036 | 2.20 | ok |
| 11 | 2 to 6 | 15.018 | 0.062 | 1.80 | ok |
| 12 | 2 to 7 | 14.957 | 0.061 | 2.20 | ok |
| 14 | 2 to 7 | 14.768 | 0.072 | 1.85 | ok |
| 16 | 2 to 7 | 14.625 | 0.074 | 1.80 | ok |
| 18 | 2 to 9 | 14.569 | 0.023 | 3.80 | ok |
| 20 | 2 to 10 | | | | the last differences do not shrink |
| 24 to 60 | 2 to 10 | | | 0.25 to 1.0 | p below 1/2 at 24 (steps rise), error above 1% from 28 |

`step_fixed_D.py planted` exits 0: limits 14.5, 15.2, 14.0 and 15.0 (correction k^-1.5, k^-2, 1/k, 0.6^k) come back
inside the stated error; linear growth, log growth, an oscillation and a rise-then-fall list are refused.
`--mutate=refuse` and `--mutate=truth` exit 1. The interpolation error (spline with the nearest knot left out) is
4.5×10⁻³ or less at D 8 to 20, 4×10⁻² at D 6.5 and 7, and 4×10⁻³ to 2×10⁻² at D 24 to 60.

### 1.1 Where the step turns (`step_fixed_D.py turn`, `data/step_fixed_D_turn.csv`)

Only solutions solved at the same D, so no spline enters. Steps times $`n^{1.5}`$ up to the last solution solved there:

| D | first pair | steps | trend |
|---|---|---|---|
| 19 | 6, 7 | 14.5579 14.5334 14.5204 14.5154 | falls |
| 20 | 6, 7 | 14.4638 14.4482 14.4415 14.4412 14.4455 | turns |
| 21 | 8, 9 | 14.3587 14.3641 14.3727 | rises |
| 22 | 6, 7 | 14.2536 14.2610 14.2715 14.2839 14.2977 | rises |

The errors of these steps are 10⁻⁴ or less. The full table has 12 dimensions, D 10 to 25: the step falls at each one up
to D 19 and rises at each one from D 21. Solution 11 at D 20 is what shows the turn there. A solve of solutions 11 and
12 at D 19 would test whether the turn moves to higher k as D falls. `--mutate=turn` exits 1.

**The guess** (step(k) − s ∝ least d of the plateau) is *not supported*. The fit has data at D 14, 18, 20 only (`guess`;
plateau.csv has too few solutions at one D elsewhere), and a plain 1/k² beats it at 18 and 20 (rms 3.8×10⁻³ against
8.6×10⁻³ at D 18). At exact D without interpolation (`ratios`), the ratio of successive step differences should equal
that of the d_min differences:

| D | solutions | measured | the guess | 1/k | 1/k² |
|---|---|---|---|---|---|
| 8.5 | 3 to 6 | −1.241 | +0.373 | 0.669 | 0.548 |
| 10 | 3 to 6 | +0.519 | +0.476 | 0.669 | 0.548 |
| 19 | 6 to 9 | +0.532 | +0.749 | 0.779 | 0.687 |
| 25 | 8 to 11 | +0.880 | +0.812 | 0.819 | 0.741 |

It is within 8% at D 10 and 25, 41% off at D 19, and has the wrong sign at D 8.5. The plain powers do no better.

### 1.2 The dip and the limit 16 (`step_dip.py`)

![The step times (D − 2)^(3/2) against the solution's number: solved, and the scaling law less one fitted curve; below, the scaling law's step less the solved one](../solver/inner_conv/data/step_dip.svg)

The scaling law of [EVEN_SPACING.md](EVEN_SPACING.md) section 7 with its next order (`limit_next.py`) uses no period at
a finite D. Its own steps dip and come back: at D 20 to 14.99 near solution 19, at D 11 to 15.68 near 15, at D 28 to
14.53 near
17. They reach 16 only when k/n is large.

- **The extrapolation of section 1 fails on a known answer.** Called on the law's steps 2 to 11 at D 30, it accepts
  14.374 ± 0.012. The law's limit is 16.
- **The gap.** The law's step is larger than the solved one. At D 20 the excess is 11.51 (k + ½)^(−1.149), fitted to
  solutions 3 to 11. With these two numbers the law gives the steps at other D without a further fit:

| D | largest miss from solution 4 on (%) |
|---|---|
| 9 to 24 | 0.88 |
| 28 | 1.2 |
| 34 | 2.8 |
| 50 | 15 |

- **What follows.** At D 9 to 28 the excess depends on the solution's number alone and dies out, so the solved steps
  tend to 16 as well. This rests on solutions up to 11, and the law is *formal*. Why the excess is free of D is open.
- **A forecast that can fail** (`data/step_dip_forecast.csv`): at D 20 solution 12 has Δ = 4.2178, solution 13 4.4074
  and solution 16 4.9773. The factor there rises from 14.45 to 14.53.
- **Crossings.** The law puts the D at which solutions k and k + 1 have the same period too high, by 18% for k = 2 and
  by 3.8% for k = 10 (`data/step_dip_crossings.csv`). There (k + ½)/n has climbed from 0.053 to 0.116. By the law it is
  0.173 at k = 49, on its way to 0.24. So the solved crossings do not contradict the limit curve.

`step_dip.py check` exits 0, and with each of `--mutate=turn|limit|gap|corner` it exits 1.

## 2. The limit orbit (`drift_core.py orbit`)

Clock: the up-zero of m on the cone. Forward = after the zero until d = 1 − 2m² first falls to 0.2; backward = before
the next zero, back to the last d = 0.2. Largest difference between k and k + 1 (planted families with known trends give
falls, flat, rises through the same code; `--mutate=clock` exits 1):

| D | pair | fwd m | bwd m | fwd Y(0) | bwd Y(0) |
|---|---|---|---|---|---|
| 10 | 3-4 | 0.01242 | 0.05267 | 1.022 | 1.453 |
| 10 | 4-5 | 0.01106 | 0.05132 | 0.734 | 1.499 |
| 10 | 5-6 | 0.01057 | 0.04890 | 0.484 | 1.494 |
| 12 | 5-6 | 0.00730 | 0.04050 | 0.736 | 1.126 |
| 20 | 9-10 | 0.00364 | 0.02007 | 0.492 | 0.522 |

The arriving side falls with k (m and Y(0) at D 10 and 12). The leaving side does not: m stays near 5% (D 10) and rises
at D 12 and 20, Y(0) grows. With the clock at the plateau's edge instead the leaving m differences are 0.0565, 0.0590,
0.0597 at D 10, rising. So within k = 3 to 7 the solution does not leave one fixed X on one curve; whether it does for
larger k is open.

## 3. What X is (`drift_core.py measure`)

**ODE.** The θ-independent reduction of the equations of `conv_v.py` (checked against R_ab = 2n ∂φ∂φ by
`einstein_check.py`): with u = x²/n, e = 1/n, the Y and Z equations are linear in (Y_u, Z_u) with determinant ∝ u − e
c², the cone x = c, and E, c as in `conv_v.py`. One parameter, κ = Y(0)/(2√n).
$`\partial_\tau\phi|_x=(cY-uZ)/(2\sqrt n)=\kappa`$ is a first integral. Checks: the stiff Friedmann solution (κ² =
1/(2(n+1)), r² = 2nκ² = n/(n+1), the echo-free number 1 of the repository) is reproduced at n = 2 and 8, h off by 5×10⁻⁷
and 1×10⁻⁶, κ constant to 1×10⁻⁹ (`selftest`; `--mutate=ode` exits 1). The echo-free r of `no_echo_list_by_D.csv` is r =
√(2n) κ. A second echo-free number was not tested: the cone condition is too weak to find the others at n = 8 (R ∝
ε^(N−1) is below the analytic O(ε) term). The family at κ = 0.96 to 1.2 (r² > n), n = 6.5 to 18, has no cone in u < 50.
It is *inferred* to be the k² ≥ D − 2 class of Zhao 2015 and Brady 1995 (LIT_REVIEW.md, rows K1 and K6, if their k is
this r); the echo-free ones are the other class.

**Bar, set after the first state (s4, D 10) and before the others:** shape errors of ψ = Y/Y(0) and h = 1 − 1/a² in s =
√u |Y(0)|/2 (0.02 to min(5, s_cone)), worst over the middle third of the stretch with d < 0.1, within 2%, as in
STATIC_BALL.md. ε_Z (Z/Y(0)) was added after that state and is not in the bar. Worst over the window (all 14 states:
`data/drift_core_measure.csv`; solution 3 at D 12 never reaches d < 0.1):

| D, k | κ_c | spread of κ(x) | dlnκ_c/dτ | (a) ball ε_ψ, ε_h | (b) κ = κ_c ε_ψ, ε_h | (c) κ = 0.7071 ε_ψ, ε_h |
|---|---|---|---|---|---|---|
| 8.5, 4 | 0.987 | 0.015 | −0.152 | 2.2%, 4.2% | 1.0%, 1.2% | 1.6%, 3.2% |
| 10, 3 | 0.964 | 0.031 | −0.095 | 4.6%, 6.4% | 4.0%, 5.4% | 3.6%, 4.7% |
| 10, 6 | 0.958 | 0.012 | −0.140 | 1.7%, 3.2% | 0.5%, 0.9% | 1.2%, 2.4% |
| 10.1, 7 | 0.952 | 0.011 | −0.130 | 1.6%, 3.2% | 0.5%, 0.8% | 1.2%, 2.5% |
| 20, 10 | 0.897 | 0.005 | −0.114 | 0.8%, 1.7% | 0.3%, 0.5% | 0.4%, 0.7% |

- **(a) the static ball** fails the bar at D 8.5 to 12 for every k (ε_h 2.8 to 6.4%); at D 20 it passes (1.7%).
- **(b) the self-similar solution with κ = κ_c** passes from solution 4 at D 8.5 and 10 (1.2% to 1.8%) and from solution
  5 at D 12; its errors fall with k (ε_h at D 10: 5.4, 1.8, 1.0, 0.9, 0.8%).
- **(c) κ = 1/√2** misses the bar in ε_h at D 8.5 to 10 (2.2 to 3.2%) and passes at D 12 and 20.
- The shapes do not tell the three apart at D 20, and (b) and (c) differ by under 1% anywhere: ψ(s) and h(s) hardly
  depend on κ. What separates the ball from a drifting solution is Z, the ball's being 0. For (b) and (c) ε_Z is 13 to
  23%, which is the missing time derivative: at the center the Y equation gives Z(0)(1+e) = Y(0)(1 + dlnY(0)/dτ), and
  the state's dlnκ_c/dτ is −0.10 to −0.15. The ball has −1, a self-similar solution 0. The state is 85 to 90% of the way
  to self-similar.
- **κ(x) is uniform:** at fixed τ it varies by 0.5% (D 20) to 3% (D 10, solution 3) across the core, and by 1.2% for
  solution 4 and up at D 10. On the cone, κ(x_h) = |m| + (c − x_h) Y/(2√n) (checked to 10⁻¹⁶ at four lines of s4, D 10:
  0.960 against |m| 0.693). The cone is at x_h = 3.4, not at x = c = 4.7, since it shrinks in x at dln x_h/dτ = −0.37
  (−0.30 at D 20): the difference of 28% is that term. Neither falls with k: dlnκ_c/dτ settles near −0.14 (D 10), −0.13
  (D 12), −0.11 (D 20, still growing).
- κ_c falls with k at D 10 (0.964 to 0.952 for k 3 to 7) and rises at D 12 and 20. |m| at the cone tends to 1/√2 (0.678
  to 0.705, k 3 to 7 at D 10). x_h in the window grows by 0.7 to 1 per solution.

## 4. The rates (`drift_core.py rates`)

Solution k+1 minus k on the plateau, clock at the arrival edge, 80 samples, for m and Y(0), by the matrix pencil with 4,
5, 6 terms. A pair counts if its b agrees within 5% for all three and its amplitude is above 10⁻³ of the largest.
Planted (`selftest`): two real rates (−6, 3) give none; added pairs −1 ± 6.8i and −1 ± 3.4i at a tenth of the size are
found within 1%; `--mutate=sample` exits 1. Result: **no pair in any of the 9 pairs of solutions**, in m or in Y(0),
though pairs at 2π/s, π/s, 4π/s (6.8, 3.4, 13.6 at D 8.5; 33, 17, 66 at D 20) would be inside the sampling. Real rates
found: about −9 to −14, +0.2 to +0.8, +3 to +6, +11 to +20. Source read: Hinsley, Scully, Shilnikov, arXiv:2307.14518,
Eq. 7: successive homoclinic bifurcation values of a saddle-focus shrink by exp(−πρ/ω) per k. It states no period
spacing, so "T_k = T_0 + kπ/b" is unverified here.

## 5. Candidates and what is not done

| Candidate | Gives | Verdict |
|---|---|---|
| 2π√6 n^−1.5 (fitted, does not count) | 15.39 | limit is 2.4% to 6.2% lower at D 11 to 20 |
| the D = ∞ asymptote 16 (EVEN_SPACING.md §7) | 16 | limit is 6% to 10% lower; steps at D 20 reach k/n 0.5 only |
| Shilnikov pair at b = 2π/s, π/s, 4π/s | | no pair in the data |
| rates of X (regular center, smooth at the cone) | | not computed: κ > 1/√2 has no cone, X is not exact |

No forecast of s(D) at D 5, 6 or 3. At D 6.5 the steps rise: 14.97, 15.17, 15.27 (2-3 to 4-5). Not done: a spectrum of
the drifting core with a cone that moves in x; k > 7 below D 20; a better clock for the leaving side. Both scripts use
float64.
