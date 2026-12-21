import Mathlib

/-!
# The explicit Keller–Segel profile (notes/HARMONY.md, "Keller–Segel profiles"; proof/FORMAL.md row 50; #1313)

**Transcription (trusted).** The profile equation is Sire–Chavanis's scaling equation (97) at α = 2 in the form
`solver/harmony/brownian/sp_bvp2.py` solves (its docstring):

    S″ = α S − D S² + x S′ (1 − S) − (D + 1) S′/x ,    S′(0) = 0 ,  S(0) = 2 z/D ,  S ~ A x^(−α) at infinity,

and, as the note's script `AC23-sprite1/explicit_profile.py` of the raw-data repository writes it (commit e31035b),
`S″ + (D + 1) S′/x + S (x S′ + D S) − x S′ − 2 S = 0`, which is the same equation at α = 2. The linearization about a
profile S₀, a perturbation e^{λτ} ψ, is the note's displayed

    ψ″ + (D + 1) ψ′/x + (S₀ − 1) x ψ′ + (2 D S₀ + x S₀′ − 2 − 2 λ) ψ = 0 ,

as `AC23-sprite1/linearization_check.py` writes it. That these are the equations of the physical problem is the
note's derivation and is not in Lean; the file proves the statements the note makes about the equations as written.

With q = D − 2 + x², for D > 2:

* `hasDerivAt_S0`, `hasDerivAt_S1`, `hasDerivAt_S2`: S₀ = 4/q has the derivatives S₀′, S₀″, S₀‴ of the closed forms
  `S1`, `S2`, `S3`.
* `profile_eq`: S₀ solves the profile equation at α = 2 for every x ≠ 0 (at x = 0 the term S′/x is 0/0, a removable
  point that Lean's division does not see). `profile_residual`: at a general α the residual is −(α − 2) S₀, so α = 2
  is forced. `S0_zero`, `crossing`: S₀(0) = 4/(D − 2) = 2z/D at z = 2D/(D − 2), and S₀′(0) = 0, so the profile
  crosses α = 2 at that z at every D > 2; `x2S0_tendsto`: x² S₀ → 4 = A at infinity, the decay x^(−α) with α = 2.
* `hasDerivAt_psi`, `hasDerivAt_psi1`: ψ_g = 2 S₀ + x S₀′ has the derivatives ψ_g′ = 3 S₀′ + x S₀″ and
  ψ_g″ = 4 S₀″ + x S₀‴. `linRes_eq`: the linearized residual of ψ_g at λ is −2 (λ − 1) ψ_g for x ≠ 0, so it solves
  the equation at λ = 1 (`linRes_one`) and not at λ = 1.3 (`linRes_not_solution`, residual −(24/5)(D − 2)/q²
  against the sympy output −24 (D − 2)/(5 q²) of the note's script).

Over ℝ. Each theorem that is not a control has a mutation in `review/MustFail1313c.lean`; the controls are
statements proved false: `profile_control` (D in place of D + 1), `linRes_control` (the time-shift mode at λ = 1.3 as a
solution) and `crossing_control` (z = 2D/(D + 2)).
-/

namespace DSS.KellerSegel

open Filter Topology

noncomputable section

/-- q = D − 2 + x². -/
def q (D x : ℝ) : ℝ := D - 2 + x ^ 2

/-- The explicit profile S₀ = 4/(D − 2 + x²). -/
def S0 (D x : ℝ) : ℝ := 4 / q D x

/-- S₀′ = −8x/q². -/
def S1 (D x : ℝ) : ℝ := -8 * x / q D x ^ 2

/-- S₀″ = −8/q² + 32 x²/q³. -/
def S2 (D x : ℝ) : ℝ := -8 / q D x ^ 2 + 32 * x ^ 2 / q D x ^ 3

/-- S₀‴ = 96 x/q³ − 192 x³/q⁴. -/
def S3 (D x : ℝ) : ℝ := 96 * x / q D x ^ 3 - 192 * x ^ 3 / q D x ^ 4

theorem q_pos {D : ℝ} (hD : 2 < D) (x : ℝ) : 0 < q D x := by unfold q; nlinarith [sq_nonneg x]

theorem hasDerivAt_q (D x : ℝ) : HasDerivAt (fun y => q D y) (2 * x) x := by
  have := ((hasDerivAt_id' x).fun_pow 2).const_add (D - 2)
  simpa [q] using this

theorem hasDerivAt_S0 {D : ℝ} (hD : 2 < D) (x : ℝ) : HasDerivAt (fun y => S0 D y) (S1 D x) x := by
  have hq := (q_pos hD x).ne'
  have h := (hasDerivAt_const x (4 : ℝ)).fun_div (hasDerivAt_q D x) hq
  refine h.congr_deriv ?_
  unfold S1
  field_simp
  ring

theorem hasDerivAt_S1 {D : ℝ} (hD : 2 < D) (x : ℝ) : HasDerivAt (fun y => S1 D y) (S2 D x) x := by
  have hq := (q_pos hD x).ne'
  have h := ((hasDerivAt_id' x).const_mul (-8 : ℝ)).fun_div ((hasDerivAt_q D x).fun_pow 2)
    (pow_ne_zero 2 hq)
  refine h.congr_deriv ?_
  unfold S2
  simp only [Nat.cast_ofNat, Nat.add_one_sub_one]
  field_simp
  ring

theorem hasDerivAt_S2 {D : ℝ} (hD : 2 < D) (x : ℝ) : HasDerivAt (fun y => S2 D y) (S3 D x) x := by
  have hq := (q_pos hD x).ne'
  have h1 := (hasDerivAt_const x (-8 : ℝ)).fun_div ((hasDerivAt_q D x).fun_pow 2) (pow_ne_zero 2 hq)
  have h2 := (((hasDerivAt_id' x).fun_pow 2).const_mul (32 : ℝ)).fun_div ((hasDerivAt_q D x).fun_pow 3)
    (pow_ne_zero 3 hq)
  have h := h1.add h2
  refine h.congr_deriv ?_
  unfold S3
  simp only [Nat.cast_ofNat]
  field_simp
  ring

/-- The profile equation at exponent α: S″ = α S − D S² + x S′ (1 − S) − (D + 1) S′/x, as a residual. -/
def profRes (α D x S S' S'' : ℝ) : ℝ := S'' - (α * S - D * S ^ 2 + x * S' * (1 - S) - (D + 1) * S' / x)

/-- **The explicit profile solves the profile equation.** At α = 2, for D > 2 and x ≠ 0. -/
theorem profile_eq {D : ℝ} (hD : 2 < D) {x : ℝ} (hx : x ≠ 0) :
    S2 D x = 2 * S0 D x - D * S0 D x ^ 2 + x * S1 D x * (1 - S0 D x) - (D + 1) * S1 D x / x := by
  have hq := (q_pos hD x).ne'
  unfold S2 S1 S0 q at *
  field_simp
  ring

/-- At a general α the residual of S₀ is −(α − 2) S₀: α = 2 is forced. -/
theorem profile_residual {D : ℝ} (hD : 2 < D) {x : ℝ} (hx : x ≠ 0) (α : ℝ) :
    profRes α D x (S0 D x) (S1 D x) (S2 D x) = -(α - 2) * S0 D x := by
  unfold profRes
  rw [profile_eq hD hx]
  ring

/-- S₀(0) = 4/(D − 2) and S₀′(0) = 0. -/
theorem S0_zero (D : ℝ) : S0 D 0 = 4 / (D - 2) ∧ S1 D 0 = 0 := by
  simp [S0, S1, q]

/-- **The crossing of α = 2.** With S(0) = 2 z/D, the profile has z = 2D/(D − 2), for D > 2. -/
theorem crossing {D : ℝ} (hD : 2 < D) : 2 * (2 * D / (D - 2)) / D = S0 D 0 := by
  have : D ≠ 0 := by linarith
  have : D - 2 ≠ 0 := by linarith
  simp [S0, q]
  field_simp
  ring

/-- Conversely S(0) = 2 z/D = S₀(0) holds only at z = 2D/(D − 2). -/
theorem crossing_unique {D z : ℝ} (hD : 2 < D) (hz : 2 * z / D = S0 D 0) : z = 2 * D / (D - 2) := by
  have h1 : D ≠ 0 := by linarith
  have h2 : D - 2 ≠ 0 := by linarith
  simp [S0, q] at hz
  field_simp at hz ⊢
  nlinarith

/-- Decay: x² S₀(x) → 4 as x → ∞, so S₀ ~ A x^(−α) with A = 4 and α = 2. -/
theorem x2S0_tendsto {D : ℝ} (hD : 2 < D) :
    Tendsto (fun x : ℝ => x ^ 2 * S0 D x) atTop (𝓝 4) := by
  have h : Tendsto (fun x : ℝ => 4 / (1 + (D - 2) * (x ^ 2)⁻¹)) atTop (𝓝 (4 / (1 + (D - 2) * 0))) := by
    refine Tendsto.div tendsto_const_nhds ?_ (by norm_num)
    exact (((tendsto_inv_atTop_zero.comp (tendsto_pow_atTop (two_ne_zero)))).const_mul (D - 2)).const_add 1 |>
      fun h => by simpa using h
  simp only [mul_zero, add_zero, div_one] at h
  refine h.congr' ?_
  filter_upwards [eventually_ne_atTop (0 : ℝ)] with x hx
  have := (q_pos hD x).ne'
  unfold S0 q at *
  have hx2 : x ^ 2 ≠ 0 := pow_ne_zero 2 hx
  field_simp
  rw [add_comm]
  exact div_self (by rwa [add_comm])

/-! ### The time-shift mode -/

/-- ψ_g = 2 S₀ + x S₀′. -/
def psi (D x : ℝ) : ℝ := 2 * S0 D x + x * S1 D x

/-- ψ_g′ = 3 S₀′ + x S₀″. -/
def psi1 (D x : ℝ) : ℝ := 3 * S1 D x + x * S2 D x

/-- ψ_g″ = 4 S₀″ + x S₀‴. -/
def psi2 (D x : ℝ) : ℝ := 4 * S2 D x + x * S3 D x

theorem hasDerivAt_psi {D : ℝ} (hD : 2 < D) (x : ℝ) : HasDerivAt (fun y => psi D y) (psi1 D x) x := by
  have h := ((hasDerivAt_S0 hD x).const_mul 2).add ((hasDerivAt_id' x).mul (hasDerivAt_S1 hD x))
  refine h.congr_deriv ?_
  unfold psi1; ring

theorem hasDerivAt_psi1 {D : ℝ} (hD : 2 < D) (x : ℝ) : HasDerivAt (fun y => psi1 D y) (psi2 D x) x := by
  have h := ((hasDerivAt_S1 hD x).const_mul 3).add ((hasDerivAt_id' x).mul (hasDerivAt_S2 hD x))
  refine h.congr_deriv ?_
  unfold psi2; ring

/-- ψ_g = 8 (D − 2)/q². -/
theorem psi_eq (D x : ℝ) (hq : q D x ≠ 0) : psi D x = 8 * (D - 2) / q D x ^ 2 := by
  unfold psi S0 S1
  have : x ^ 2 = q D x - (D - 2) := by unfold q; ring
  field_simp
  rw [this]; ring

/-- The linearized operator applied to ψ: ψ″ + (D + 1) ψ′/x + (S₀ − 1) x ψ′ + (2 D S₀ + x S₀′ − 2 − 2 λ) ψ. -/
def linRes (D lam x : ℝ) : ℝ :=
  psi2 D x + (D + 1) * psi1 D x / x + (S0 D x - 1) * x * psi1 D x +
    (2 * D * S0 D x + x * S1 D x - 2 - 2 * lam) * psi D x

/-- The residual of ψ_g at λ is −2 (λ − 1) ψ_g. -/
theorem linRes_eq {D : ℝ} (hD : 2 < D) {x : ℝ} (hx : x ≠ 0) (lam : ℝ) :
    linRes D lam x = -2 * (lam - 1) * psi D x := by
  have hq := (q_pos hD x).ne'
  unfold linRes psi2 psi1 psi S3 S2 S1 S0 q at *
  field_simp
  ring

/-- **The time-shift mode solves the linearized equation at λ = 1.** -/
theorem linRes_one {D : ℝ} (hD : 2 < D) {x : ℝ} (hx : x ≠ 0) : linRes D 1 x = 0 := by
  rw [linRes_eq hD hx]; ring

/-- It does not at λ = 1.3: the residual is −(24/5)(D − 2)/q², non-zero. -/
theorem linRes_not_solution {D : ℝ} (hD : 2 < D) {x : ℝ} (hx : x ≠ 0) :
    linRes D (13 / 10) x = -(24 / 5) * (D - 2) / q D x ^ 2 ∧ linRes D (13 / 10) x ≠ 0 := by
  have hq := (q_pos hD x).ne'
  have h : linRes D (13 / 10) x = -(24 / 5) * (D - 2) / q D x ^ 2 := by
    rw [linRes_eq hD hx, psi_eq D x hq]; ring
  refine ⟨h, ?_⟩
  rw [h]
  have : 0 < q D x ^ 2 := by positivity
  have : 0 < D - 2 := by linarith
  have : 0 < 24 / 5 * (D - 2) / q D x ^ 2 := by positivity
  intro h0
  have h1 : -(24 / 5) * (D - 2) / q D x ^ 2 = -(24 / 5 * (D - 2) / q D x ^ 2) := by ring
  linarith

/-- Control of `profile_eq`: with D in place of D + 1 (the note's `--mutate=geom`) it fails, at D = 3, x = 1. -/
theorem profile_control :
    ¬ ∀ D x : ℝ, 2 < D → x ≠ 0 →
      S2 D x = 2 * S0 D x - D * S0 D x ^ 2 + x * S1 D x * (1 - S0 D x) - D * S1 D x / x := by
  intro h
  have := h 3 1 (by norm_num) (by norm_num)
  norm_num [S2, S1, S0, q] at this

/-- Control of `linRes_one`: ψ_g does not solve the equation at λ = 1.3 for every D > 2 and x ≠ 0
(it fails at D = 3, x = 1). -/
theorem linRes_control : ¬ ∀ D x : ℝ, 2 < D → x ≠ 0 → linRes D (13 / 10) x = 0 := by
  intro h
  have := h 3 1 (by norm_num) (by norm_num)
  have h2 := (linRes_not_solution (D := 3) (x := 1) (by norm_num) (by norm_num)).2
  exact h2 this

/-- Control of `crossing`: z = 2D/(D + 2) is not the crossing (at D = 3). -/
theorem crossing_control : ¬ ∀ D : ℝ, 2 < D → 2 * (2 * D / (D + 2)) / D = S0 D 0 := by
  intro h
  have := h 3 (by norm_num)
  norm_num [S0, q] at this

end

end DSS.KellerSegel
