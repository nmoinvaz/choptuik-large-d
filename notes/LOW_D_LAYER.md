# LOW_D_LAYER: what the solution looks like near the center as eps falls to 0.0025

Issues #1195 and #1328, 2026-12-25. Script `solver/rt/rt_d3_layer.py`, shape table
`solver/rt/data/rt_d3_layer_shape.csv`, figure `solver/rt/data/rt_d3_layer_collapse.svg`. Follows
[LOW_D_AT_3.md](LOW_D_AT_3.md) and its review [LOW_D_AT_3_review.md](LOW_D_AT_3_review.md). All numbers are numerical
evidence from 40 states at M = 128 (eps 0.0332 to 0.00247; the 38 walk states and the two newest, D − 3 = 6.0954 × 10⁻⁶
and 6.2512 × 10⁻⁶).

**Verdict.**
- **The growth is a spot, not a strip, and it is not yet a scale-invariant layer.** The d₃ spike at the center is
  localized in t (half-width at half height 0.83 at eps 0.033, 0.47 at 0.00247, of a period 2π) and in ξ (0.084, 0.057).
  Its height rises 4.2 → 11.8 (eps^−0.40 overall; local exponent −0.33 → −0.51). The widths fall slower than the height
  rises: eps^0.22 in t and eps^0.15 in ξ overall, local exponents 0.08 → 0.64 (t) and 0.09 → 0.28 (ξ). Height × t-width
  is 3.5, 4.4, 5.3, 5.6, 5.5 at eps 0.033, 0.013, 0.005, 0.0031, 0.0025: it is flat to ±3% over the last four eps
  (section 3).
- **In the spot the full rows reduce to a system with no eps, no W and no μ.** The terms that carry eps, W² or no
  t-derivative are at most 5% of their row at eps 0.0025, and the reduced rows miss the full ones by 2% to 13% there
  (section 4). That system is scale invariant, so height ∝ 1/width in t and in X = ξ/μ. It has free data (three
  functions d_i(t, 0)) and no root to name: **no law for the exponent follows, and step 6 was not run.**
- **The growth of ∫₀^ξ (s₂ − s₃) dξ does not sit at the center.** The identity ∫(s₂ − s₃) = 2 μ ln(H/μ) holds on the
  fields to 3.6 × 10⁻⁵. Between eps 0.033 and 0.0025 the mean over t at ξ = 0.925 rises 0.80 → 1.76; 84% of the rise is
  at ξ = 0.3 to 0.5 (36% at ξ < 0.3, 9% at ξ < 0.1), where W has a pulse: the largest |W| over t is 0.11 at ξ = 0.1,
  0.56 at 0.2, 1.9 at 0.3 and 9.8 at 0.5 (eps 0.00247).
- **W = a/ξ, a² = 8 μ², appears nowhere:** |ξ W|/a is within 10% of 1 at every t on no interval of ξ.
- **Not shown:** a limit. Nothing here says Δ turns or blows up, and Δ(3) is not estimated.

## 1. Forecast and score (`~/out1195lay/forecast.md`, written before any computation on the states)

| forecast | result |
|---|---|
| a point in (t, ξ), not a strip | right: hw_t 0.47 of 2π, hw_ξ 0.057 |
| widths ∝ eps^0.38 in t and ξ (height ∝ eps^−0.38, scale invariance) | wrong in size: overall 0.22 and 0.15; last interval 0.64 and 0.28 |
| collapse of the last four eps within 15%, other widths worse by 2× | spread 13.5% in t, 7.4% in ξ; 2× worse in t for W and s₂ only |
| no named solution of the reduced rows; no a/ξ inside ξ 0.3 | right |
| growth of the integral at ξ < 0.3 (probability 0.8) | **wrong**: 84% at ξ 0.3 to 0.5 |
| integrator misses 10⁻⁸ above eps 0.005, 10⁻⁶ below | better: at most 2.8 × 10⁻¹⁰ above, 3.4 × 10⁻¹¹ below eps 0.0031 |

## 2. Fields between the nodes (`land`, exit 0)

The integrator is the rows of `eqs.rs` in W and eps written again in numpy: t-derivative spectral (integer wavenumbers,
Nyquist mode dropped; ω₄ half-integers), a Runge-Kutta step in ξ (scipy DOP853, rtol 10⁻¹³) from one node to the next,
and the series about ξ = 0 from d_i(t, 0) (80 terms) to the first node.
- **Tolerance fixed first:** 10⁻⁸ for the largest |integrated − stored| over t, relative to the field's largest |·|
  there.
- **Result:** 40 states, every node pair. Node to node at most 2.8 × 10⁻¹⁰ (eps 0.0312); at eps ≤ 0.0031 at most 3.4 ×
  10⁻¹¹. The series to the first node: at most 6.5 × 10⁻¹¹ where its tail is below 10⁻¹⁰. At eps 0.0047 to 0.0057 the
  first node is 0.05, beyond the radius 0.06 for 80 terms (tail 2 × 10⁻⁷, miss 6.6 × 10⁻⁹): the series' tail, not the
  integrator.
- **Controls (exit 1):** `--mutate=coef` (T₄'s n₂ s₄ times 1.001): 2.9 × 10⁻³; `series` (R₂ in the series times 1.001):
  7.0 × 10⁻⁴; `tol` (tolerance 10⁻¹⁵ against the 1.3 × 10⁻¹² at eps 0.00262).
- **Resolution at M = 128** (largest mode |k| ≥ 56 of any field at any ξ, over the field's largest): 5 × 10⁻¹¹ at eps
  0.033, 4 × 10⁻⁹ at 0.005, 8 × 10⁻⁷ at 0.00247. The nearest singularity of d₃(t, 0) in t is at Im t = 0.49 (eps 0.021),
  0.32 (0.005), 0.23 (0.00247) (`strip`, a fit of ln|c_k|, k = 20 to 50).

## 3. Shape (`shape`, 280 rows; `exps`; `collapse`)

d₃(t, 0), where its |·| is largest over (t, ξ). Half-widths at half height with level max/2 and no baseline: hw_t is
half the full width in t at ξ*, hw_ξ the distance outward in ξ along t = t*. d₂(t, 0) = d₃(t, 0) at every state (same
row values).

| eps | Δ (M 128) | height | t* | hw_t | hw_ξ | height × hw_t | height × hw_ξ | series radius |
|---|---|---|---|---|---|---|---|---|
| 0.03317 | 1.91706 | 4.21 | 5.800 | 0.829 | 0.0840 | 3.49 | 0.354 | 0.0677 |
| 0.01297 | 1.97658 | 5.79 | 5.809 | 0.756 | 0.0780 | 4.38 | 0.452 | 0.0746 |
| 0.00647 | 2.05782 | 7.50 | 5.791 | 0.678 | 0.0727 | 5.09 | 0.545 | 0.0680 |
| 0.00502 | 2.09136 | 8.34 | 5.780 | 0.640 | 0.0696 | 5.33 | 0.581 | 0.0622 |
| 0.00372 | 2.14026 | 9.57 | 5.759 | 0.582 | 0.0646 | 5.57 | 0.618 | 0.0553 |
| 0.00312 | 2.18570 | 10.45 | 5.740 | 0.541 | 0.0611 | 5.65 | 0.638 | 0.0515 |
| 0.00247 | 2.38733 | 11.76 | 5.690 | 0.466 | 0.0572 | 5.48 | 0.673 | 0.0508 |

- **Local exponents** d ln q/d ln eps between 12 eps (nearest to a geometric grid), first to last interval, d₃: height
  −0.333 → −0.506; hw_t 0.084 → 0.636; hw_ξ 0.089 → 0.280. d₄: height −0.21 → −0.46; s₃: −0.25 → −0.40; s₄: −0.24 →
  −0.46; W: −0.27 → −0.63. None is constant, and each steepens as eps falls. The note's eps^−0.38 is the overall value
  for d₃ (−0.396).
- **Where:** d₂, d₃ and d₄ peak at ξ = 0 (d₂ and d₃ agree to every digit of the table), t* of d₃ 5.80 → 5.69 (d₄'s moves
  by −1.3). s₃ and s₄ peak at ξ* 0.11 → 0.055 and 0.11 → 0.052, moving in as eps falls (local exponents 0.1 to 0.5).
- **W is a second structure.** Its peak moves out, ξ* 0.37 → 0.51, height 4.4 → 9.9, hw_t 2.09 → 0.44 and hw_ξ 0.082 →
  0.047. The largest |W| over t is 0.007 at ξ = 0.02 (the regular form W₁ ξ) and 0.11 at 0.1. The series' radius in ξ
  (0.068 → 0.051, overall exponent 0.11) is a third width.
- **Collapse** (d₃; field × width against (t − t*)/hw_t and ξ/hw_ξ; spread = largest and rms distance of the four curves
  from their mean over |u| ≤ 3, relative to the mean peak; figure `rt_d3_layer_collapse.svg`):

| four eps | t: largest, rms | ξ: largest, rms |
|---|---|---|
| 0.00502, 0.00372, 0.00312, 0.00247 | 0.135, 0.044 | 0.074, 0.033 |
| the four lowest, 0.00268 to 0.00247 (8% apart) | 0.039, 0.015 | 0.012, 0.005 |

  **Control** (d₃ scaled with another field's widths, the first four eps): in t, W gives 0.328 (2.4×) and s₂ 0.401
  (3.0×), s₃ 0.163, s₄ 0.139, d₄ 0.155 (1.0× to 1.2×); in ξ, W gives 0.075 (1.0×), s₂ 0.082 (1.1×), d₄ 0.098, s₃ 0.152
  (2.0×), s₄ 0.173 (2.3×). The collapse in t tells d₃'s width from W's and s₂'s but not from the others', and in ξ it
  does not tell d₃'s from W's. `--mutate=widths` (the widths of the first eps for all four) fails the test, exit 1.

## 4. Which terms matter (`terms`, `reduce`)

Window: ξ ≤ 2 hw_ξ and |t − t*| ≤ 2 hw_t of d₃ (eps 0.00247: ξ ≤ 0.114, |t − t*| ≤ 0.93). Largest |term| over it, as a
fraction of its row's largest term (eps 0.00247):
- **Rows s₂, s₃, s₄:** ξ d_t/μ, 2 s₂ (0.70), n₂ s₄ (0.51) and the quadratics ξ s²/2μ, ξ d²/2μ, ξ s₄ s₂/2μ (0.6 to 1.0)
  stay of order 1. ξ² s is ≤ 0.01, ξ² s_t/μ ≤ 0.052, ξ d ≤ 0.04, and the eps terms and W² terms ≤ 5 × 10⁻⁴ (at eps
  0.033: W² 0.04, eps W 0.006).
- **Rows d_i:** s_t/μ is 1, s is 0.11 and ξ s′ is 0.065 (at eps 0.033: 0.21, 0.11). **Row W:** −4 s₃ W is 1, 4 W s₂
  0.34, −W 0.24, and the sources eps d₃ d₂, eps s₄², eps d₄² 0.04 to 0.07. W² and eps³ d₂² are below 2 × 10⁻⁵. W does
  not feed the other rows here.

With X = ξ/μ and W = 0 the layer's rows are (`rhs_reduced`)

```math
\partial_X d_i = \partial_t s_i,\quad X\partial_X s_2 = X\partial_t d_2 - 2 s_2 + \tfrac X2 (s_2^2 - d_2^2),\quad
X\partial_X s_3 = X\partial_t d_3 + \tfrac X4 (s_4^2 - d_4^2),\quad X\partial_X s_4 = X\partial_t d_4 - s_4 + \tfrac X2 (s_4 s_2 - d_4 d_2).
```

They are the plain D = 3 rows near a regular center, and the map (t, X, s, d) → (λt, λX, s/λ, d/λ) keeps them. W obeys
X ∂_X W = −W + (X/2) W (s₂ − s₃) there, linear, with its sources of order eps.
- **Misfit** (largest |reduced − full| of s_i′, d_i′ over the window, relative to the largest |full|; then the reduced
  rows integrated from ξ = 0.01 to the window's edge against the full fields). eps 0.033, fields s₂ d₂ s₃ d₃ s₄ d₄: rows
  0.101 0.158 0.034 0.222 0.071 0.188, integrated 0.039 0.134 0.067 0.350 0.059 0.189. eps 0.00247: rows 0.058 0.062
  0.023 0.132 0.035 0.087, integrated 0.071 0.075 0.023 0.143 0.042 0.102. The misfit falls slowly (d₃: eps^0.2), as the
  omitted s and ξ s′ in the d rows do.
- **Controls (exit 1):** `reduce --mutate=reduced` (s₂² dropped from the reduced rows): s₂ misses 0.62; the `terms` test
  (each dropped term below 0.06) passes at eps 0.00247.
- **By itself?** It can be computed as an initial value problem from d_i(t, 0), which is how the misfit above was
  measured. It cannot be named or closed: three free functions, no condition that picks them. Their spike shape and
  width come from the full problem.

## 5. The identity and W = a/ξ (`identity`, `outer`)

- **Identity** ∫₀^ξ (s₂ − s₃) dξ′ = 2 μ ln(H/μ), H = μ + ξ (W/eps − s₂)/2, at each t and each ξ ≤ 0.925 of the maps, 40
  states: largest |difference| 3.6 × 10⁻⁵ (Simpson on the ξ grid 0.0025 to 0.005, plus the states' own residual).
  `--mutate=identity` (s₃ with the wrong sign) gives a largest difference of 8.0, exit 1. ξ = 1 is not reached: the
  nodes end at 0.925.
- **Where the left side grows** (mean over t, eps 0.033 → 0.00247, by interval of ξ): 0.034 (0 to 0.05), 0.054 (to 0.1),
  0.096 (to 0.2), 0.158 (to 0.3), 0.414 (to 0.4), 0.385 (to 0.5), then −0.011, −0.086, −0.051, −0.038 (to 0.925); total
  0.956.
- **W = ±a/ξ, a = 2√2 μ** (0.32 to 0.40). The leading balance has a t-independent a, so the test asks for an interval of
  ξ ≥ 0.1 on which |ξ W|/a is within 10% of 1 at every t: none, any state; |ξ W|/a ≤ 10⁻³ at ξ = 0.02. At one t alone
  the ratio is within 10% of 1 on intervals up to 0.30 near ξ 0.6 to 0.9, where W(1) ≥ 0.17 is of the size of a: a
  crossing, not a plateau. `--mutate=outer` (W = a/ξ planted on ξ 0.3 to 0.6) is found, exit 1.

## 6. Δ

Step 6 needs a law with a derived exponent. None: scale invariance ties height to width (a relation, derived for the
reduced rows) and gives no exponent in eps; the measured local exponents drift. No prediction was made. Δ is not
estimated at D = 3, and no turn or blow-up is claimed.

## 7. Not done, and reproduction

- Not done: the 192-point states are not here, so M = 192 shapes and the resolution of W's pulse (hw_t 0.44, top modes 8
  × 10⁻⁷) are untested; a derived matching of the spot to W's pulse; the identity up to ξ = 1.
- Commands from the repository root with state files as arguments (not in the repository):
  `python3 solver/rt/rt_d3_layer.py land|collapse|terms|reduce|identity|outer|strip STATES`,
  `shape|exps solver/rt/data/rt_d3_layer_shape.csv [STATES]`, `plot solver/rt/data/rt_d3_layer_collapse.svg STATES`.
