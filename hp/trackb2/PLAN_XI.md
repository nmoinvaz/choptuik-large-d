# B2 across readout radii: does the solution move with ξ₁, and does a solve at ξ₁ 0.10 polish at 0.2? (#1154)

These are t5's next two steps after the gates (notes/LARGE_D_TRACKB2.md §7). Their terms were posted before either ran.
- **(1) Desk check:** whether B2's M 8 solution moves with ξ₁ between 0.10 and 0.2.
- **(2) Planted T2 at ξ₁ 0.10:** a nested solve from a start 4·10⁻⁵ off, then a polish at ξ₁ 0.2. It runs on mm5,
  capped at 20 h of one slot.

## (1) Does the solution move with ξ₁?

**The argument.** Each selection row is Im u⁺(x₀, θᵢ): the solution continued through Im z > 0 to x₀ = ξ₁√n.
- The equations have real coefficients, and the centre data is real. So the continuation through Im z < 0 is the
  conjugate u⁻ = ū⁺, and Im u⁺(x₀) = (u⁺ − u⁻)/2i is the jump across the light cone at x₀.
- At z = 1, each lane has one singular branch, (1 − z)^σ_R (§2). The jump is therefore set by M amplitudes Jᵢ, and the
  rows are F(x₀) = A(x₀)·J + O(J²).
- If A(x₀) is invertible, F(x₀) = 0 holds exactly when J = 0, at every x₀. The gauge and phase rows do not depend on x₀
  (they are read at x = 1 and at the centre). So the solution would not move with ξ₁.
- **What the argument assumes:**
  - one singular branch per lane, so that J has M components;
  - real centre data;
  - A(x₀) invertible at both radii.

**The numerical check (`xi_move.py`)** is first order, at T2's X* (D 10³, M 8, 282 bits).
- Scaling T2's source R* by 1 + η moves the planted solution by v(ξ₁) = dX/dη = −J(ξ₁)⁻¹ g(ξ₁), with
  g = ∂F/∂η.
  - g is a difference quotient at η = δ = 10⁻³⁰, and J is the tangent Jacobian (`Problem.evaluate`).
  - If the argument holds, v is the same at every radius. If the rows at different radii select different
    solutions, v moves.
- **Radii:** ξ₁ 0.10, 0.15 and 0.2.
- **Comparison:** each group G (P₁, P₃, P₅, P₇ in harmonic coordinates; c₀; Δ) gives
  d_G(ξ₁) = |v_G(ξ₁) − v_G(0.10)| / |v_G(0.10)|.
- **Validity:** at each radius, the selection and gauge parts of F(2δ) − F(0) must be 2.0 ± 0.1 times those of
  F(δ) − F(0). Both must stand at least 10¹⁰ above max|F*|.
- **Verdict:**
  - **does not move** (at first order) when every d_G ≤ 10⁻¹⁰;
  - **moves** when some d_G ≥ 10⁻³;
  - **inconclusive** between the two.
  - The noise floor is about κ_raw·10⁻⁴² (the Jacobian's forward-difference part at relative step 2^−141), at most
    10⁻¹⁵ here.
- **Control, must fire:** mixed radii, −J(0.10)⁻¹ g(0.2) against v(0.10). It must give some d_G ≥ 10⁻³.
- **Reported:** the v from δ against the v from 2δ at each radius, as a noise estimate.
- **Scope.** This is first order in η, around T2's X*. It tests the argument's structure, through the same Jacobian as
  B2's real rows (the source is independent of X). It does not test the real problem's solution itself, which is
  η = −1 away.

## (2) Planted T2 at ξ₁ 0.10, then a polish at 0.2 (`t2_xi.py`, on mm5)

- **Stage A:** the nested levels of `t2_levels.py` (4 levels) at ξ₁ 0.10.
  - The start is `Problem.start("4e-5")`, seed 1148: relative noise 4·10⁻⁵ on P and c₀, and Δ* + 4·10⁻⁵. That is the
    size of the Taylor start's error at D 10³, 3.8·10⁻⁵.
  - Its cap is 18 h of CPU.
- **Stage B:** plain Newton (one level) at ξ₁ 0.2, from stage A's final X. Its cap is 10 evaluations and 2 h of CPU.

**Pass:**
- **A:** within its cap, |Δ − Δ*| ≤ 10⁻³⁰ and max|P − P*| ≤ 10⁻³⁰ (T2's (i)). Its cost (evaluations, CPU) and its floor
  (final |X − X*| by group, max|G| and each level's first floor) are reported.
- **B:** |Δ − Δ*| ≤ 10⁻⁴⁵ and max|P − P*| ≤ 10⁻⁴⁵ within its cap, and no step raises |Δ − Δ*| above its start value.

**Predictions** (written before the run):
- A's floor in X: between F*/σ_min = 1.6·10⁻⁷⁹/3.6·10⁻²⁷ ≈ 4·10⁻⁵³ and the outer stop
  2^−242/3.6·10⁻²⁷ ≈ 4·10⁻⁴⁷.
- B converges in at most 4 evaluations, since that floor lies inside ξ₁ 0.2's plain basin, 9·10⁻⁴⁰.

**Controls, must fail:**
- **C1:** the nested levels at ξ₁ 0.2 from the same 4·10⁻⁵ start, capped at 40 evaluations, must not reach T2's (i).
  Its level basins are 10⁻¹⁵ to 10⁻¹⁸. It runs beside A, as the second process.
- **C2:** stage B's polish from A's X plus relative noise 10⁻²⁰ (seed 1154) must not reach 10⁻⁴⁵ within 10
  evaluations. #1148's amendment (a) start, 10⁻²⁰ off, failed at ξ₁ 0.2.

**Runs.** A pilot comes first: stage A with 2 evaluations (`--pilot --maxeval=2`). It stops the work if the start's
path does not converge (`unconverged` not null). The runs are on mm5 (macmini-m5-pro), at most 2 processes, at nice
10, never touching the far point. The output goes to
mm5's raw clone, `I1154-mm5/`, and is relayed to the raw-data repository from this Mac.

**Scope.** T2's X* solves the rows at every radius by construction. So (2) tests the solve's mechanics (cost, floor,
polish), not whether the real solution moves. That question is (1)'s.
