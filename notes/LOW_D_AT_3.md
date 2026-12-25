# LOW_D_AT_3: the equations at D = 3 itself, in W = eps w and eps

Issues #1195 and #1328, 2026-12-25. Solver: `solver/rt/shoot` (`vars W`). Checks: `rt_shoot_weqs_check.py`,
`rt_w_check.py`, `examples/jac_check.rs`. Data: `solver/rt/data/rt_d3.csv`, `rt_d3_profile.csv`. Fits: `rt_d3_fit.py`.

**Verdict.**
- **Δ(3) was not obtained, and the system at eps = 0 has no root with W not zero and a regular centre** (W = o(1/ξ), s₂
  − s₃ integrable; homogeneity checked symbolically, the rest proved by hand: section 1). There the row of W is linear
  and homogeneous, so W = 0 on the whole half line, and the light cone then needs c = 0 (W² = −c there). Roots with a
  singular centre or a centre layer, and a root of the plain D = 3 system (W = 0, c = 0), are not excluded. Every Newton
  start at eps = 0 ended in a non-finite pivot (section 4), as forecast.
- **The walk in eps from D 3.003 down to eps = 0.0026, and later solves to 0.0025 (D − 3 = 6 × 10⁻⁶), do not go to Δ ≈
  1.94** (numerical evidence). Δ has a minimum 1.9171 at eps ≈ 0.033 (D − 3 = 1.1 × 10⁻³), then rises: 2.0052 at eps
  0.01 and 2.198 at 0.00302. Later solves, at 192 points, give 2.18570 (eps 0.003122), 2.26544 (0.002684), 2.33188
  (0.002535) and 2.35741 (eps² = 6.251193 × 10⁻⁶); at 128 points 2.38733 (eps² = 6.09540 × 10⁻⁶, eps 0.002469). dΔ/deps
  grows in size from −140 at eps 0.00302 to −536 at 0.00257 (neighbour differences). No turning point is reached, and
  the square-root fits of the resolved rows (eps_s 0.0027 to 0.0032, 12 windows) are refuted by these rows. How Δ
  behaves as eps → 0 is not decided. σ_min of the Jacobian (inverse iteration, M 128) is 1.3–1.6 × 10⁻⁷ from eps 0.0047
  to 0.0029 and does not go to 0. Rows below eps 0.003 are not resolved by their constraint at M 128 (eps C over 0.1),
  but their Δ agrees with the 192-point solves to 3 × 10⁻¹⁰ (a spread between two M).
- **The fields grow in a layer at the centre.** max_t |d₃(t, 0)| goes as eps^−0.38 (3.47 at eps 0.059, 8.6 at 0.0047),
  and the series about ξ = 0 from the node 0.05 stops converging (tail 3 × 10⁻²² with 240 terms at eps 0.0045; radius
  about 0.06), while |W|/ξ at ξ = 0.02 stays 0.32–0.35 (the regular form W₁ ξ). At eps = 0 the identity ∫₀¹ (s₂ − s₃) dξ
  = 2 μ ln(H₁/μ), H₁ = μ + (W₁/eps − s₂(1))/2, grows like 2 μ ln(1/eps) while W(1) is fixed, so no limit with s₂ − s₃
  bounded in L¹ and W(1) ≠ 0 exists. A singular centre is not shown: LOW_D_LAYER.md gives the shape.
- **LOW_D_LIMIT's Δ(3) = 1.94 ± 0.15 and Δ(3.001) = 1.909 ± 0.005 do not hold:** Δ(3.001) = 1.91742, Δ(3.002) = 1.92457.
  The W and eps form reproduces the old Δ at D 3.01 and 3.003 to all 27 digits printed (section 2).

## 1. Equations

With n₃ = eps², n₂ = 1 + eps², w = W / eps, `rt_shoot_weqs_check.py` (exit 0, 33 checks, sympy) shows that R₂, R₃, R₄,
T₂, T₃, T₄ and ξ W′ = −n₂ W − ξ R₁ᵗ / (8 μ), R₁ᵗ = eps R₁ = 2 eps W² + 2 eps³ d₂² − 4 n₂ W s₂ + 4 s₃ W + 4 eps d₃ d₂ − 2
eps (s₄² + d₄²), are the old rows with w = W / eps (the W row times eps) and have no denominator in eps. The constraint
becomes eps C. The cone is W² + 2 eps h W + c = 0, h = 2 μ − s₂(1), c = 4 (μ m − p_t) + n₂ (p − m)² − (p + m)².

- **At eps = 0:** R₂ = W² − s₂² + d₂², R₃ = −W²/2 − (s₄² − d₄²)/2, T₃ has W only through R₃, R₁ᵗ = 4 W (s₃ − s₂).
  Centre: W₁ = −R₁ᵗ₀/(16 μ) = 0, so W = 0 at all orders. The row integrates to ξ W = A(t) H, H = μ + Q ξ² (s₂ − s₃ = 2 μ
  H_ξ/H), and A = 0 for a regular centre. W = a/ξ is the homogeneous solution and the row does not exclude it
  (LOW_D_AT_3_review.md, section 2). Light cone: W(1) = √(−c). The phase row is unchanged.
- **Symmetry (eps, W) → (−eps, −W):** R₂, R₃, R₄, T₂, T₃, T₄ are even; R₁ᵗ, the W row and the constraint odd. w stays
  the same, so a solution at D maps to one at D. The map exchanges the two cone roots. With the smooth root (W = −eps h
  + √(…) for both signs of eps) the image of the branch at +eps is the other root's solution, so odd powers of eps are
  allowed in Δ unless W(0) = 0. With `--root=sgn` the image is the same solution, and Δ(−eps) = Δ(eps) by construction
  (residual 9 × 10⁻³⁰ against 0.90 with the smooth root).
- **Controls (each exits 1):** `--mutate=` src (W² dropped from R₂), sign, pole (R₁ in the W row), coef, cone, sym.

## 2. Solver (`rtshoot`)

`Rt.wvar` swaps n₃ w → eps W, n₃ n₂ w → eps n₂ W, the sums of R₁..R₃ and the cone root; the parameter is eps. A file
with `vars W` has `eps hi lo` in place of `D hi lo`, and `rt_shoot.read` refuses it unless `W=True`.
`convert --vars=W|w` works in double-double; `mirror` flips (eps, W).

- **Same Δ** (`rt_w_check.py`, exit 0): D 3.01 and 3.003 converted: max|F| 8.7 × 10⁻³⁰ and 9.3 × 10⁻³⁰ (old 8.7 × 10⁻²⁹,
  1.7 × 10⁻²⁸); Δ = 2.06459436135533343072636018 and 1.94106498847471958634877316 after conversion, back, and mirror.
  Newton in W from the neighbours' fields: the same 27 digits (335 s, 359 s, full Jacobians). `--mutate=wsrc|eps|coef`:
  max|F| 4.0, 0.14, 6.7e-5; exit 1.
- **Jacobians** (`jac_check`, M 96, differences of the double-double residual, h = 10⁻¹²): exact 1.3 × 10⁻⁹, f64 2.2 ×
  10⁻⁸ of the column's largest (old variables 7 × 10⁻¹¹, 3.7 × 10⁻⁷); `--fd_mutate=eps|wsrc` (differences of a wrong
  residual): 3.0 × 10⁻², 1.1, exit 1.

## 3. The walk (`rt_d3.csv`, 88 rows; eps steps 4 × 10⁻³ down to 8 × 10⁻⁶)

| eps | D − 3 | M | Δ | μ | constraint (eps C) | top |
|---|---|---|---|---|---|---|
| 0.05407 | 2.9e-3 | 96 | 1.939704 | 0.11340 | 4e-11 | 4e-11 |
| 0.00467 | 2.2e-5 | 128 | 2.101743 | 0.12667 | 6e-6 | 8e-8 |
| 0.00302 | 9.1e-6 | 128 | 2.197684 | 0.13257 | 2e-4 | 3e-6 |
| 0.00270 | 7.3e-6 | 192 | 2.259927 | 0.13612 | 8e-7 | 2e-8 |
| 0.00262, constraint not resolved | 6.9e-6 | 128 | 2.286815 | 0.13762 | 1.5e-3 | 1e-5 |

- **Error of Δ** (a spread over M, not a bound): M 96 against 128 differs by 4 × 10⁻¹⁹ at eps 0.0292, 2 × 10⁻¹³ at
  0.0089 (M 96's constraint 1.7 × 10⁻⁵) and 6 × 10⁻⁹ at 0.00347; M 128 against 192 by 7 × 10⁻¹¹ or less at eps 0.00297,
  0.00292, 0.00286, 0.00280 and 0.00274 (constraint 4 × 10⁻⁴ → 2 × 10⁻⁷). The M 128 walk stops at 0.00262 (top quarter
  10⁻⁵, constraint over eps 0.57). The column constraint is eps C.
- **Interpolated Δ** (cubic through 6 rows, held-out miss at most 1.2 × 10⁻⁵): D 3.003 1.941061, 3.002 1.924565, 3.001
  1.917422, 3.0004 1.937733, 3.0001 2.005209 (a solve at eps 0.01, M 96: 2.00520986).
- **Fields:** B at the horizon over D − 3 goes 3.70 (eps 0.059), 3.97 (0.0177), 4.06 (0.0072), 4.09 (0.0035); B_min over
  D − 3 falls 0.087 → 0.016. μ has a minimum 0.11301 at eps 0.041. W at ξ = 1 stays in 0.17–0.50 and c in −0.25 … −0.04
  down to eps 0.0035.

## 4. Solves at eps = 0 (all failed)

- **Extrapolated starts** from the six lowest D (3.003–3.005, orders 2 and 3, M 64): NaN in the cone's factors after 27
  s. From the six lowest eps (window 5 × 10⁻⁵, or spread over 0.0026–0.0044), orders 1 and 2: μ = 0.47, 0.15, 0.19
  against 0.138, and the Taylor path fails at once (`segment 4 at order 40: step 0 at x = 0.4176`).
- **The state at eps = 0.002624 with eps set to 0**, and the same with W = 0 (the plain D = 3 start): |F| 0.50 and 7.5;
  one full Newton step gives a non-finite pivot in the cone's series (probably c > 0 under the root; c not printed);
  whole runs end alike after 6 and 7 min.
- **Negative eps** (smooth root, start from +0.01 or +0.02 with eps negated): NaN after 1.6 and 8.6 min, so dΔ/deps from
  ±eps is not available. One-sided: −11.49 (eps 0.01), −3.59 (0.02), −0.37 (0.0316), +1.27 (0.0447), +1.96 (0.0548).

## 5. What it says

- **Δ(D) near 3 has no power series in √(D − 3) on this branch.** Four families (a + b eps^−p, ln, cubic, quartic)
  fitted to 64 rows with eps ≤ 0.019 miss by 1.2 × 10⁻² to 2.1 × 10⁻² against rows good to 10⁻⁶; their Δ(0) (2.5, 2.7)
  and divergences are not results. Planted control: `rt_d3_fit.py planted` (10⁻⁶); `--mutate=shift` exits 1.
- **Ecker et al.'s Δ ≈ 3.88 (D − 3)^0.15** (data at D ≥ 3.046): Δ's local exponent changes sign at D − 3 = 1.1 × 10⁻³.
  **The plain D = 3 system** needs c = 0 at the horizon; c_max ≤ −0.0341 on the 31 profile rows, not monotone (−0.0459
  at eps 0.0035, −0.0341 at 0.0026), and c_min falls monotonically from eps 0.04.
- **The physical metric:** B at the horizon is 4.0 to 4.1 times (D − 3) for eps ≤ 0.0072 (a spread over states), so a
  limit with a trapped region is not supported; B at its minimum falls faster than (D − 3).

## 6. Not done, and what would cure it

- Below eps 0.0025: a turning point would need arclength continuation. M 192 works with the nodes 0.0177 … 0.9646 (f64
  Jacobian, `--slow=6`; 511 s from a near start, 20 to 30 min per walk point at `--step=0.00005`). A centre layer of
  width about eps^0.3 (rescaled ξ) is a reading, not a result. The leading balance at the centre with W = a/ξ gives a² =
  8 μ² and s₂ = s₃ = −2 μ/ξ (formal, `rt_d3_review.py derive`).
- The walks in W were made with this branch's own walk. `rtshoot walk` now steps in √(D − 3) with `--var=eps` on states
  in ω₁ and refuses a state in W: convert it with `--vars=w`.
