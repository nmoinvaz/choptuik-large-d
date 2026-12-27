# Review of the cone condition for every D ≥ 200 (A_finite_D.md section 6, #89, P10 and P12)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction, 2026-12-25; I wrote none of the work reviewed. Status
words as in [AGENTS.md](../AGENTS.md). Code in `solver/inner_conv`: `review_cone_range.py`, `review_cone_join.py`,
`review_cone_faults.py`.

## Verdict

The claim stands as written. For every real e in (0, 1/198] and every solution in the ball of its box, sup |c| ≤ m ≤
1.5376, e m² ≤ 0.011661 < ρ = 41/1024 and |Y(0, 1)| ≥ 2.719. I found no wrong bound. Status: the numbers are *certified*
(python-flint balls; trusted: `cone_range.py`, now reviewed and reproduced, the join logs' r, the four rows of
[A_finite_D_review.md](A_finite_D_review.md) 3); the theorem of [A_all_spacetime.md](A_all_spacetime.md) 5 stays
*conditional* on (H) and (H₂). Five findings, all low. Not done: Statements 1 to 3 and (H₂), the join runs,
`nk_point.py`, `nodes` and `fit` reruns, the earlier box 2 polynomial.

## Findings

1. *Text.* `planted` runs at `--at=1/200`, which is D = 202; the note says "at D = 200". ‖c‖ = 1.516985483 is that of e
   = 1/200 (at e = 1/198 it is 1.516802929).
2. *Number.* "ρ/(e m²) ≥ 0.01694 (D − 2)" is rounded up: with m = 1.53756712 it is 0.016936, so write 0.01693.
3. *Guard.* Only file names tie a `poly.json` to its join log (the samples' tag hashes `X.npy`, not stored). The
   polynomial of box 3 read for box 4 passes every bound (m = 1.52336, e m² = 0.01172); only the selection defect
   separates it (0.077 against 3×10⁻¹⁵). The claim needs only that the polynomial is within `reach` − r of the certified
   center, and reach is 5×10⁸ r or more. Suggest the join log printing a hash of `poly.json` for `cone_range.py` to
   check.
4. *Checks.* Four of six planted faults escape every check of the program (section 5). `nodes` is one-sided (my ‖c‖ ≤
   their n[1](1 + 10⁻⁹)), so an m that is too small passes it.
5. *Info.* q is 6 times the true constant (0.205 against 0.033, largest column sum of Φ′ in float64, box 4, e = 1/200):
   halving it changes m by less than 10⁻⁹.

## 1. What I derived before reading the code

Scaled coefficients, e₁ = e/(1 − e), I = ½∫ (|I| ≤ ρ/2), |B| ≤ 1/ρ (ω real), |D| ≤ 1.
(a) *|c| of the center on an interval of e.* Hold E₀ (midpoints; powers ≤ N, |μ| ≤ L), c₀ = exp(IE₀), Z₀ = B(c₀Y), P₀,
with e a ball. Not held, and counted: dropped harmonics exactly, powers above N by x^−(N+1) times the norm at
radius xρ (c₀: ≤ exp(xρ‖E₀‖_{xρ}/2); Z₀: that times ‖Y‖_{xρ}/(xρ)), any x > 1. Then ‖c‖ ≤ ‖c₀‖e^{ρε/2}, ε the distance
of the true E from E₀.

(b) *Change for ‖ΔY‖ + |Δω| ≤ r, E free with ‖E − Ē‖ ≤ v.* a = ‖Δc‖ ≤ nc·expm1(ρv/2). ΔZ = B_ω(ΔcY + c̄ΔY) + (B_ω −
B_ω̄)(c̄Ȳ), the multiplier of B moving by |μ||Δω|/(2(p+1)) at most: z ≤ [a(nY + r) + nc r]/ρ + (r/2ρ)‖|μ|c̄Ȳ‖. p = ‖ΔP‖
≤ [r(2nY + r) + eρz(2nZ + z)]/2. The difference of E(P − E) is ĒΔP + ΔE(P̄ − 2Ē) + ΔEΔP − ΔE², so ‖Φ_x(E) − Ē‖ ≤ p(1 +
e₁ρnE) + e₁ρv(nP + p + 2nE) + e₁ρv². These are the code's rows (it uses r for ‖ΔY‖ and |Δω| both, which is larger).
|μ|c̄ = c̄_θ = dc[Y_θ] by the shift symmetry; its column bound is (ρ/2)nc·kη(nY + e nZ nc)/(1 − g), η = mY, k = 1 +
e₁ρnE, g = k e nZ nc nY ρ/2 + e₁ρ(nP + 2nE): the same as `column_c`.

(c) *Self-map and contraction without a segment.* Φ_x(E)_p uses E_q, q < p only, so the formal E is unique. Φ′k = D[eu(1
+ e₁uE)Z·B(cY·Ik) + e₁u(P − 2E)k], so on a convex ball with field norms nY, nZ, nc, nE, ‖Φ′‖ ≤ q = ½eρ(1 + e₁ρnE)nZ nc
nY + e₁ρ(nP + 2nE). With every row at v strictly below v, Φ_x maps B(Ē, v) into itself (the rows bound Φ_x(E) − Ē at a
point E, not along a path) and q < 1 there: Banach gives one fixed point, a convergent formal solution, so the formal E
of x. No continuity in x is used. The code does this.

(d) *The norm of r.* `nk_box.py join` (line 136) takes r = 2R/max(10⁻³, 1 − Z) with R + (Z − 1)r + Cr²/2 < 0 and Z + Cr
< 1: Lemma 2 of A_all.md, |x| = ‖Y‖ + |ω|. In `nk_point.py` the columns are unit vectors of ρ^p-scaled coefficients (`I` has rf/2, `B` has
1/r), the ω column is unscaled (line 115), the block holds both signs of μ (`inblock`, line 260). `poly.json` holds Y
scaled (‖Ȳ‖ = 12.880, box 1, against 12.90 at D = ∞ in A_all_spacetime.md 3). So r is in the code's norm; the log's
three digits are covered by 1.01.

(e) *Prop. 3b* needs m ≥ sup{c(u, θ): 0 ≤ u ≤ ρ} and e m² < ρ for the same m (u = e x², 1 ≤ x ≤ m; c ≥ 1 at x = 1 by
Lemma 3a). ‖c‖ ≥ sup |c| there, and m = nc + a bounds ‖c‖ at the solution: e m² < ρ is that condition, not a weaker one.

## 2. Second implementation

`review_cone_range.py` imports neither `cone_range.py` nor `c_change_89.py`. Shared: the equations, python-flint,
`poly.json`, the logs' r, the method (window, remainder norms, majorant, rows). Different: Clenshaw sums, 128 bits,
window 80 × 48 (theirs 100 × 64), six tail radii, and the |Δω| term of ΔZ bounded by r·M₀/2 on |μ| ≤ M₀ and by 2 above,
with no weighted norm of c. Their 32 intervals, first and last of each box (eight rows in `data/review_cone_range.csv`;
N = 60, L = 40 too), four here:

| box, end | m mine | m theirs | e m² mine | e m² theirs | \|Y(0,1)\| mine | theirs |
|---|---|---|---|---|---|---|
| 1 lo | 1.53756701 | 1.53756712 | 3.69393e-5 | 3.69393e-5 | 2.71920533 | 2.71920533 |
| 2 hi | 1.53263550 | 1.53264685 | 3.053663e-3 | 3.053708e-3 | 2.72236980 | 2.72236964 |
| 3 hi | 1.52644554 | 1.52651562 | 7.828921e-3 | 7.829640e-3 | 2.72727978 | 2.72727880 |
| 4 hi | 1.51941010 | 1.51945252 | 1.165963e-2 | 1.166028e-2 | 2.73132292 | 2.73132230 |

Mine is below theirs in m and e m² in every row (10⁻⁷ to 7×10⁻⁵; most at `hi`, where Clenshaw inflates less over a width
of e). Box 4 whole, my own 40 intervals (exit 0): largest m 1.5250815, e m² 1.165162×10⁻² (ρ/(e m²) ≥ 3.436), |Y(0, 1)|
≥ 2.7274352, ε ≤ 0.068, q ≤ 0.2045. Planted truth (`float`, exit 0): my float64 recursion gives ‖c‖ = 1.516985483 at e =
1/200 (program 1.516985483); the selection defect |Y − A(cZ)| of the polynomials is 3×10⁻¹⁵ to 5×10⁻¹⁵ at six e; at r′ =
10⁶r every |Δc| is at most 0.02 of my a. Controls of my script (exit 1; unmutated 0): `--mutate=cone` (e m² = 0.105),
`nochange` (|Δc| > a = 0), `notail` (bound 0 < float tail 6.6×10⁻¹⁵), `wrongbox` (defect 0.077).

## 3. Y(0, 1)

The theorem needs Y(0, ·) ≢ 0, so that R(t, 0) = −Y(0, θ)²/(2t²) is unbounded along t_k → 0 with θ(t_k) fixed (I redid
it from ∂_tφ = −Y(0, θ)/(2√n t), κ = 2n, c(0, ·) = 1). Y(0, 1) is the coefficient of u⁰e^{iθ} of Y = y/ξ (power 0, no ρ
weight), and |Y₀,₁| ≤ sup_θ |Y(0, θ)|. The program bounds |Ȳ₀,₁| below on the interval and subtracts r. That is the
number needed: ≥ 2.719.

## 4. Planted faults in copies of `cone_range.py`

`review_cone_faults.py --mutate=NAME` patches one line in a copy of the program, runs its own checks (`run` on boxes 4
and 1, `planted` at rscale 1 and 1e6, `single` at D = 300 and 1000) and my detectors D1 to D5, and exits 1 if any fires;
`none` exits 0.

| fault | exit | program's own checks | mine |
|---|---|---|---|
| tail above the window set to 0 | 1 | none | D2: bound 0, float tail 2.5×10⁻²⁴ (c), 4.8×10⁻²¹ (Z) |
| e₁ = e/(1 − e) replaced by e in `march` | 1 | `run` box 4 (defect 6.8×10⁻⁴ > 10⁻⁵), `planted`, `single`; not `run` box 1 | D5: ‖c‖ 1.517033 against 1.516985 |
| Lipschitz constant halved | 1 | none | D4: 0.1007 against my formula 0.2014 |
| width of the e interval left out | 1 | none | D3: m 1.522986 below float ‖c‖ 1.523087 at the end |
| r divided by 10¹² | 1 | none truly (`planted` at 1e6 fires, falsely) | D1: reads 8.34×10⁻²⁷ for 8.34×10⁻¹⁵ |
| Chebyshev term 0 of Y₀,₁ + 10⁻³ | 1 | `run` (defect 5.3×10⁻³), `planted`, `single` | D5 |

The r check is float noise: unmutated `planted --rscale=1e-6` (r′ = 7×10⁻¹⁹) gives the same "actual/bound 1413.0509",
exit 1. `planted` tests r ↦ a at the r it is given, so a wrong r cannot show there.

## 5. The gap between runs

The claim covers every solution within `reach` of the later centers (mine: at least 3.6×10⁻⁴). Main's earlier records
have r = 6.14×10⁻¹³ (box 1), 3.35×10⁻¹¹ (2) and 2.45×10⁻¹² (3). *Boxes 1 and 3:* I was told that the two runs' centers
are 7×10⁻¹⁷ apart in unweighted coefficients, which bounds the weighted norm, and could not check it. Computed since: at
most 4.7×10⁻¹⁷ (box 1) and 6.0×10⁻¹⁷ (box 3) over the whole box ([A_all_q_ball.md](A_all_q_ball.md) 7). The records' ω
polynomials are within 7×10⁻¹⁸ of the later ones at 9 e per box (`review_cone_join.py omega`, exit 0). So the earlier
solution is within 6.14×10⁻¹³ + 7×10⁻¹⁷ of the later center, inside `reach`: the claim holds for the records' solutions,
given that distance. *Box 2:* the Y part of the earlier polynomial is missing. A chain closes it. At e = 1/2000 main's
join has the earlier boxes 1 and 2 6.3×10⁻¹⁹ apart (A_finite_D_review.md 4, not rerun); the 7×10⁻¹⁷ links earlier and
later box 1; I find the later boxes 1 and 2 9.8×10⁻²² apart (`review_cone_join.py join`, exit 0; `--mutate=shift` by
10⁻⁹ exits 1). Each sum is below the uniqueness radii ((1 − Z)/C: 8.9×10⁻¹⁰ earlier 1, 1.06×10⁻⁹ later 1, 5.2×10⁻¹⁰
later 2), so the zeros at 1/2000 coincide. Each run's zero is a continuous branch in e (Z < 1: F′ invertible), and two
branches equal at one e are equal on the box. Missing: the earlier box 2 polynomial, for a direct distance.
