# Why each solution leaves the common curve near D = 3, and how steep a curve can get (#1326)

**Verdict.** Solution 1 reaches its top at D 3.7557, 2 at 3.1924 and 3 at 3.0675, as read; 4 and 5 do not reach theirs
in the solved range. There is no sharp peel-off. Against x the gap between a solution and the common curve is smooth and
falls by a factor 0.39 to 0.43 for each solution; no rule in n alone, in x alone or in k^p n^q gives where it is 0.02 or
0.05 (*numerical evidence*). The law has no top at all: its s rises to 3/2 from below and cannot pass it (*derived* from
the law's two conditions, which are *formal*). The even-step line through solutions 2 and 3 forecasts the tops of 4, 5
and 6 at D 3.027, 3.013 and 3.008, and s of 4 to 6 at D 4.6 to 4.0 (0.65 to 0.76), with errors in section 4. A turn of
the curve is neither seen nor excluded. Nothing is proved (section 5).

![Steepness of solutions 1 to 6 against x, the law, and the forecast](../solver/newmath/turnover.svg)

The graph is made by `python3 solver/newmath/turnover.py graph`. Notation: n = D − 2, x = k/n, s = −d ln Δ / d ln n.

## 1. The table (`turnover.py table`, `planted`)

s is the derivative of the cubic spline of ln Δ against ln n through the best solved rows of a solution, in
`solver/newmath/turnover_steepness.csv` (1771 rows, solutions with at least 6 rows, x and n beside s). Two error bars,
named: **s_err_rows** propagates the rows' own errors through the spline (a row with a blank error gets 10⁻⁹ Δ; the
values of s do not depend on that floor). **s_err_nodes** is the change of s when the row's own node is left out. It
is an upper estimate of the interpolation error (the spacing doubles there), not a bound. Rows closer than 0.002 in
ln n and 0.02 in ln(D − 3) are thinned (solution 6 has two rows 10⁻¹⁰ apart in ln n).

| solution | rows | largest s | at D | at lowest solved D | top D | top Δ | D solved down to |
|---|---|---|---|---|---|---|---|
| 1 | 905 | 0.259 | 7.25 | no | 3.7557 ± 2×10⁻⁶ | 3.4668 | 3.00001 |
| 2 | 196 | 0.704 | 5.13 | no | 3.1924 ± 1×10⁻⁴ | 9.1221 | 3.00009 |
| 3 | 142 | 0.865 | 5.8 | no | 3.0675 ± 1×10⁻⁴ | 14.9775 | 3.0017 |
| 4 | 90 | 0.973 | 6.0 | no | not reached | | 5.08 |
| 5 | 87 | at least 1.06 | 6.25 | yes | not reached | | 6.25 |
| 6 | 122 | at least 1.05 | 8 | yes | not reached | | 8 |

The ± of a top is the shift of the zero when either neighboring row is left out. Solution 1 also has a bottom, Δ 1.9170
at D 3.00115 ± 6×10⁻⁶ (RT_LOW_END.md has 1.917 near 3.00115), below which Δ rises toward D = 3. For 5 and 6 the largest
s is the value at the lowest solved D, so it is a lower bound; for solution 4 s_err_nodes there is 0.002, for 5 0.012.
All 15 solutions and their error columns are in `turnover_summary.csv`.

**Planted truth first** (`planted`, exit 0). A family with s of the law minus a known logistic step in ln x (width 0.15,
height 1.4), on the rows' own D grids and with noise of 10⁻⁷ Δ, for solutions 3, 4 and 5, beside reference solutions
6 to 11 with the law's s. The code returns the planted crossing of 0.02 and of 0.05 within 0.7% (bar 3%), the planted
top within its stated error, and the noise through s_err_rows with a ratio of 0.85 to 1.10 (bar 0.4 to 2.5).
`--mutate=shift` (peel-off moved 20%), `--mutate=sign` (s flipped) and `--mutate=floor` (errors raised to 10⁻³ Δ)
each exit 1.

## 2. The large-x end of the law, by hand (`turnover.py tail`, `law`)

The law is `solver/inner_conv/limit_curve.py`: Δ√n = F(x), two conditions at ν = (2π/F)². With G(θ) = (4/π²)(1 −
e^(−2θ)) K(e^(−θ))², σ = θ − θ₀, the cone θ_c solves 2σ = νG, the *size* condition is the principal value of ∫ G dθ /
(2σ(2σ − νG)) over θ from 0 to ∞ being zero, and the *phase* condition is x = q / (4(1 − q)) with q = νG′(θ_c)/2. These
are formal (EVEN_SPACING.md 7); what follows is algebra on them.

**Small θ.** G = (2θ/π²) L² (1 + O(θ)) with L = ln(8/θ). At large F the cone sits at θ_c ≈ 8e^(−F/2) and the pole θ₀ far
below it, both small. Write z = θ₀/θ_c.

- **Cone.** 2σ = νG gives 1 − z = 4L_c²/F².
- **Phase.** G′ = (2/π²)(L² − 2L), so q = (1 − z)(1 − 2/L_c), and 1 − q = 1/(4x + 1) gives

```math
\frac{2}{L_c}+z\left(1-\frac{2}{L_c}\right)=\frac{1}{4x+1},\qquad L_c=\frac F2\sqrt{1-z}.
```

  With z = 0 this is F = 16x + 4. With z the next term is $`F-16x-4=\epsilon=\tfrac{F^2}{4}\,z\,(1+O(1/F))`$, and the
  terms dropped in G are of order θ_c ~ e^(−F/2). So F − 16x − 4 is exponentially small: **the slope a = 16 and the
  constant 4 hold to all orders in 1/x, and the first correction is a single exponential.**
- **Size.** In L, with t = L − L₀, L₀ = ln(8/θ₀) and a(L) = 1 − 4L²/F², the integrand is, by partial fractions and
  L²/(a − 1) = −F²/4,

```math
-\frac{F^2}{8\pi^2}\left[\frac{1}{1-e^{t}}-\frac{1}{a(L)-e^{t}}\right]dL .
```

  The first term integrates exactly to L₀ − L_low. The second is the principal value of ∫ dL/a, which is (F/2)
  arcoth(2L₀/F) up to the same L_low, plus one transition integral at L₀ where a ≈ 1 − V² is a constant, δ = −ln(V² −
  1)/(V² − 1). The region θ ~ 1 enters at relative order 1/F². The condition is L₀ = (F/2) arcoth(2L₀/F) + δ. At order F
  it is ℓ₀ = arcoth ℓ₀, that is **ℓ₀ = V = 1.199679, the root of V = coth V**, as `limit_curve.py check` finds
  numerically. At order 1 it is

```math
L_0=\frac{VF}{2}+c+O(1/F),\qquad c=-\frac{\ln(V^2-1)}{V^2}=0.57165 .
```

  Then z = e^(L_c − L₀) with L_c = F/2 + O(z F), so $`z=\exp\!\bigl(-(V-1)F/2-c\bigr)`$ and

```math
F-16x-4\;\approx\;\frac{F^2}{4}\,e^{-(V-1)F/2-c},\qquad (V-1)/2=0.099839 .
```

**Against the law's own numbers** (`turnover_tail.csv`; no number fitted: V and c are derived):

| F | x | ln(8/θ₀) − VF/2 | F − 16x − 4 | derived size |
|---|---|---|---|---|
| 84.17 | 5.000 | 0.842 | 0.1663 | 0.2242 |
| 100 | 5.997 | 0.782 | 0.0516 | 0.0651 |
| 150 | 9.125 | 0.691 | 8.7×10⁻⁴ | 9.95×10⁻⁴ |
| 200 | 12.250 | 0.656 | 1.07×10⁻⁵ | 1.20×10⁻⁵ |
| 300 | 18.500 | 0.625 | below 10⁻⁶ (CSV rounding) | 1.2×10⁻⁹ |

The size is within 14% at F 150 and 12% at F 200 (bar 20%, `tail` exit 0) and ln(8/θ₀) − VF/2 tends to c = 0.5716 like c
+ 16/F (about); the misses are the O(1/F) terms in the exponent, which come from the change of a(L) across the
transition (not derived here). `tail --mutate=c` and `--mutate=V` exit 1. The hand algebra and `limit_curve.py` share
the two conditions and the function G; they differ in method (the small-θ form by hand, against a numerical solve of the
full conditions), so this checks the algebra and not the conditions.

**What this gives.** s = ½ + xF′/F, so with F = 16x + 4 + ε

```math
s=\frac32-\frac{4+\epsilon-x\epsilon'}{F}.
```

ε > 0 falls with x, so the numerator exceeds 4 and **s < 3/2 at every large x and tends to 3/2 from below**, as
3/2 − 1/(4x + 1). The table `turnover_law.csv` has s from the spline of `limit_curve.csv`: 1.4898 at the last row,
x = 22.4, and the large-x form 1.4890 there (the 9×10⁻⁴ is the spline's rounding of F to six decimals). In the law s
rises at every row above x = 0.3 and is below 3/2 everywhere. So **3/2 is exact in the law as a limit, it is approached
from below, and the law cannot pass it.** The same holds for the step: F′ = 16 + ε′ tends to 16 from below.

**Against the measured steps** (STEP_FIXED_D.md: step × n^1.5 is 15.02, 14.71, 14.43 at D 11, 14, 20). The law's F′
reaches these at x = 3.05, 2.63 and 2.29. The solved solutions at those D have x ≤ 0.9 (k ≤ 8), where the law's F′ is 11
to 13 and the solved steps are 14 to 15.3. So the measured steps are not the law's k → ∞ step; they cannot be used to
say whether a solution's s passes 3/2. If one read them as a limit anyway, s of the step itself would be 3/2 − d ln C /
d ln n = 1.56 (C = step × n^1.5, from 15.02 to 14.43), above 3/2. That reading contradicts the law and is not supported,
since the same note finds the steps still rising with k at D 24 to 60. Section 1.2 there settles it: the three values
are the bottom of a dip, and the steps head for 16.

## 3. What makes a solution peel off (`turnover.py tests`; rules in `turnover_rules.md`, committed before the run)

The common curve of solution k is the mean s of solutions 6 to 11 other than k at the same x. It is not the law: at the
same x the solved s of solutions 4 to 11 lies 0.05 above the law (0.319 against 0.269 at x = 0.1, 0.811 against 0.754 at
0.5), since the law is the leading order in k. The gap dev = s_k − common is smooth in x and monotone in k. At x = 0.5,
with solutions 8 to 11 as the common curve:

| solution | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|
| dev at x = 0.5 | −0.722 | −0.139 | −0.050 | −0.0209 | −0.0090 | −0.0036 |
| dev / x, the same | −1.44 | −0.277 | −0.100 | −0.042 | −0.018 | −0.0071 |

From solution 3 on, dev/x is a function of k only, to 7%, for x from 0.4 to 0.6, and at x = 0.5 it falls by 0.42, 0.43
and 0.39 per solution. So s_k = s_common − b_k x with b_k ∝ 0.42^k, and, since s = −d ln Δ / d ln n, a term β_k/n in ln
Δ with β_k = −k b_k = −0.30, −0.17, −0.09, −0.043 for k = 3 to 6. It is a 1/n term, a correction the law drops, with a
coefficient that falls like 0.42^k. It is linear in x only up to x ≈ 0.6: (s₄ − s₃)/x is 0.06 at x 0.3 to 0.5 and 0.17
at x 1.0, so a nonlinear term sets in near x = 0.7 to 1.

**Where a solution is 0.02 and 0.05 below** (`turnover_summary.csv`; the interval is the two rows around the crossing):

| solution | x at 0.02 | D at 0.02 | x at 0.05 | D at 0.05 |
|---|---|---|---|---|
| 1 | below the common curve at its first x | | | |
| 2 | 0.117 (0.108 to 0.125) | 19.06 | 0.192 (0.188 to 0.195) | 12.39 |
| 3 | 0.214 (0.213 to 0.214) | 16.02 | 0.509 (0.508 to 0.536) | 7.89 |
| 4 | 0.495 (0.444 to 0.5) | 10.08 | 0.870 (0.8 to 1.0) | 6.60 |
| 5 | none by x = 1.0, dev −0.019 there | | none | |

The four candidates, each against its rule (`turnover_tests.csv`):

| Rule | 0.02 | 0.05 |
|---|---|---|
| R1 n alone (n at the point: 17.1, 14.0, 8.08; 10.4, 5.89, 4.6) | fails | fails |
| R2 x alone (0.117, 0.214, 0.495; 0.192, 0.509, 0.87) | fails | fails |
| R3 k^p n^q, fitted on solutions 2 and 3, predicts solution 4 | fails: 12.2 against 8.08 (+51%) | fails: 3.93 against 4.6 (−14%) |
| R4 the light cone: same cone_min and cone_max at solutions 4 and 5 | undetermined | undetermined |
| R5 s_k − common = −b_k x, b_k geometric; r from solutions 3 to 5 predicts b₆ within 10% | x = 0.4 fails (+10.3%), 0.5 passes (+7.0%), 0.6 passes (+5.1%) | |

R3 fits two numbers on two points, so only solution 4 tests it; at 0.05 the crossing of solution 4 lies between n 4.0
and 5.0, and the prediction 3.93 is 2% under that interval, so that miss is not decisive. R4: solution 5 has no leaving
point, so the rule cannot be applied; at solution 4's point the stored cone_min and cone_max are 0.885 and 1.93 (0.02)
and 5.7 and 27.7 (0.05), and there are no stored states for solutions 1 to 3. R5 was made after seeing the table and is
not a forecast (constants: one ratio r per x, fitted on three solutions). Of the four rules made before the tests, R1 to
R3 fail and R4 cannot be applied.

**Not the cause: the ratio does not follow ω².** If the gap were e^(−cω²) at fixed x, with ω² = (2π/Δ)² growing by Δω²
per solution, then −ln(b_{k+1}/b_k)/Δω² would be one c. It is 2.1 to 2.4 at x = 0.3, 2.8 to 3.3 at 0.4, 4.2 to 5.3 at
0.5 and 6.2 to 8.7 at 0.6, while −ln r itself is 0.84 to 0.95 at all four. The ratio per solution is constant, the
exponent in ω² is not.

**The reason in the equations, as far as it goes.** The derivation of the law (LIMIT_CURVE_SECOND.md 1) keeps the center
at D = ∞ to relative size 1/n and drops the terms e·1 and e(2T + 1) in it (e = 1/n); on the disturbance e·2T is kept and
the rest is 1/ω². The measured gap is a 1/n term, so it is one of the dropped terms. Its coefficient is not small for
solutions 1 to 3 (|β| 1.4, 0.55, 0.30), and the gap reaches 0.02 where n = |β|/0.02 (k = 3: 15; observed 14.0; k = 4:
8.4; observed 8.1). That is the place where the large-n law stops being a good law for that solution. It does not say
why 0.42 per solution, nor why every top is at D − 3 below 0.8 and the tops of 1, 2, 3 are at D − 3 = 0.756, 0.192,
0.0675. The equations are singular at n = 1: the static plateau has e^λ = (D − 2)/(D − 3) (EVEN_SPACING.md 3) and the
sonic line closes at D 3.0431 (LOW_D.md 17). A term in 1/(n − 1) is of order one at the tops. This is a *conjecture*: no
term has been computed at n near 1.

**The fixed-D reading.** At one D the periods lie on a line in k from solution 2 on (PERIOD_ALL.md 8), Δ_k = Δ₂ + (k −
2) h(D). So the steepness of the curve at k → ∞ at fixed D is that of the step, s_∞ = −d ln h / d ln n. Solutions 4 to 6
follow the line through 2 and 3 in s to 0.017, 0.019 and 0.025 at D 6.5 to 9 and to 0.001 to 0.008 at D 12 to 14.
Peeling off at fixed x and following a line at fixed D are two views of the same table; nothing here derives the line.

## 4. Forecast, stored before anyone solves it (`turnover.py forecast`, `turnover_forecast.csv`)

Rules: `turnover_rules.md`. The line is Δ_k(D) = Δ₂(D) + (k − 2)(Δ₃(D) − Δ₂(D)), with s and the top from the spline
derivatives of solutions 2 and 3. No number is fitted. **The error estimate** leaves solution 3 out: the line through 2
and 4 (and 2 and 5) predicts solution 3 at D 5.2 to 12 (`turnover_forecast_leave3out.csv`, 12 predictions). It misses Δ₃
by 0.22% and s₃ by 0.011 at most. If the line's departure is c(k − 2)(k − j), then c = 0.011 in s and 0.21% in Δ, and
the miss at solution k is c(k − 2)(k − 3). That is the stated error, and it is cautious: at D 8 to 10 the measured
misses for k = 4, 5, 6 are 0.004 to 0.008, 0.010 to 0.017, 0.016 to 0.025, which grow as k − 3, not as (k − 2)(k − 3).

| solution | D | Δ | s | ± s | ± Δ |
|---|---|---|---|---|---|
| 4 | 4.6 | 12.508 | 0.740 | 0.022 | 0.42% |
| 4 | 4.3 | 13.638 | 0.678 | 0.022 | 0.42% |
| 4 | 4.0 | 14.954 | 0.645 | 0.022 | 0.42% |
| 5 | 4.6 | 15.493 | 0.753 | 0.066 | 1.25% |
| 5 | 4.3 | 16.913 | 0.687 | 0.066 | 1.25% |
| 5 | 4.0 | 18.582 | 0.666 | 0.066 | 1.25% |
| 6 | 4.6 | 18.478 | 0.761 | 0.131 | 2.5% |
| 6 | 4.3 | 20.188 | 0.694 | 0.131 | 2.5% |
| 6 | 4.0 | 22.211 | 0.680 | 0.131 | 2.5% |

| top of solution | D | ± D | Δ |
|---|---|---|---|
| 4 | 3.0273 | 0.0014 | 21.21 |
| 5 | 3.0134 | 0.0016 | 27.63 |
| 6 | 3.0083 | 0.0015 | 34.13 |

The tops after 1, 2, 3 (D − 3 = 0.756, 0.192, 0.0675) are 0.0273, 0.0134, 0.0083: they go to D = 3 and the curves of
high solutions have their tops closer and closer to it. The line is tested down to D 5.08 (solution 4), 6.25 (5) and 8
(6); below that it is an extrapolation in D, and near the tops one in a region where no solution above 3 is solved.

## 5. Can the curve turn back?

A *top* (dΔ/dD = 0) is not a turn. At a turn dΔ/dD is infinite: D(Δ) has a fold, and for the state z at fixed D the
linear system F_z is singular (z includes Δ), while along a walk in D Newton fails there.

- **What the stored rows show.** The rows of solutions 1 to 3 run down to D 3.00001, 3.00009 and 3.0017, and s from
  their spline is finite and smooth between them, with one maximum of Δ (the top) each for 2 and 3 and a maximum and a
  minimum for 1. Rows are a table: they cannot show a fold between two of them. The walks in D (the tilted and stretched
  charts, the Choptuik rows) report one near-singular Jacobian, below D 3.031 on the tilted chart (LOW_D.md 22): on the
  re-noded chart it came from the integration steps, on the fixed tilt the cause was not found, and the RT rows solve
  that D. **The RT walk to D 3.0000056 does not step in D**: it steps in μ and prints dε/dΔ, which goes through zero at
  a turn (RT_LOW_END.md 2); it finds no sign of a turn up to Δ 2.688, and g keeps its sign down to the last point.
- **How steep the end is** (`turnover_end.csv`, solution 1). From the bottom at D 3.00115, Δ rises as D falls: −d ln Δ /
  d ln(D − 3) is 0.03 at D − 3 = 3×10⁻⁵, 0.2 to 0.6 near 6×10⁻⁶, and 4.3 between the last two rows (Δ 2.481 to 2.966
  across rows 2.4×10⁻⁷ apart at D − 3 = 5.70×10⁻⁶, |dΔ/dD| = 2×10⁶). The curve is nearly vertical there. A vertical rise
  to D = 3, a vertical asymptote at D slightly above 3, or a fold are all consistent with two rows; RT_LOW_END.md does
  not claim one. Solutions 2 and 3 are solved only to s = −54 ± 34 and −6.8 ± 1.1 (the error is s_err_nodes), well below
  their tops.
- **What the law says.** s is between 0 and 3/2 at every x of its curve, so Δ(n) = n^(−1/2) F(k/n) is monotone in n and
  never vertical or folded at finite n. A fold in the law would need s to diverge, and in the large-x form it tends to
  3/2. The law has no tops either, so everything in this note that bends a curve down is a correction to it.
- **What a proof would need.** (1) A statement of the corrections to the law that holds uniformly to n = 1 (the 1/n term
  of section 3 is not small at the tops, and there may be 1/(n − 1) terms); (2) for a turn, a bound on dΔ/dD along the
  solution curve, or the sign of det F_z along it, as a certified enclosure of the family in a neighbourhood of D = 3,
  not Newton iterates; (3) the answer to what Δ does at D = 3 itself. None is available. No proof is claimed.

## 6. What is derived, formal, measured

| Statement | Status |
|---|---|
| F = 16x + 4 + exponentially small, the size (F²/4) e^(−(V−1)F/2−c) with V = coth V, c = −ln(V²−1)/V² | derived from the law's two conditions, which are formal; checked against `limit_curve.csv` |
| s < 3/2 in the law and → 3/2 from below | derived from the same |
| the table of s, tops, bottom | numerical evidence (splines through solved rows; errors named in section 1) |
| leaving points; rules R1 to R4 fail | numerical evidence; R5 post hoc |
| even-step forecast | numerical evidence, an extrapolation; errors from a leave-one-out |
| the 1/n term and the singularity at n = 1 as the cause | conjecture |
| no turn | not shown either way |

Fitted constants: table none (thinning gap 0.002 and floor 10⁻⁹ are choices, the floor does not change s); the
thresholds 0.02 and 0.05 are choices; R3 two; R5 one ratio per x; the forecast none; the derivation none (V and c come
out of the conditions). Not done: the O(1/F) exponent of the tail, a computed 1/n term at finite k, solutions 4 to 6
below their solved range, stored cone states for solutions 1 to 3. The measured steps of
STEP_FIXED_D.md at D 11 to 20 are not the step of the law at many echoes (section 2).

Code: `solver/newmath/turnover.py` (`table`, `planted`, `law`, `tail`, `tests`, `forecast`, `end`, `graph`). Data:
`turnover_steepness.csv`, `turnover_summary.csv`, `turnover_law.csv`, `turnover_tail.csv`, `turnover_tests.csv`,
`turnover_forecast.csv`, `turnover_forecast_leave3out.csv`, `turnover_end.csv`, all in `solver/newmath/`.
