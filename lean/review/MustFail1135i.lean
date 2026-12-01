import DSS

/-!
#1135: 22 mutated statements under the proof scripts of the true ones in `DSS/L2Operator.lean` (row 22 of
proof/FORMAL.md, the ℓ = 2 operator as the ℓ = 0 operator conjugated by sY; the controls are not copied). This file
must NOT compile. From `lean/`:

    lake env lean review/MustFail1135i.lean      -- exit 1, with 24 errors (a script can fail at several steps)

It shows that those proof scripts do not close a false goal. Each mutated statement is false at the point its
docstring names. Made by the scratch script `mkmustfail1135i.py`, which copies each true theorem and changes only its
statement.
-/

namespace DSS.L2Operator

open Real

noncomputable section

/-- ∂_s of a χ-independent field plus 1: false for every g. -/
theorem wrong_ds_sph (g : ℝ → ℝ → ℝ) (s t χ : ℝ) : ds (sph g) s t χ = ps g s t + 1 := rfl

/-- ∂_t of a χ-independent field as its ∂_s: false for g(s, t) = t at any point, where ∂_t g = 1, ∂_s g = 0. -/
theorem wrong_dt_sph (g : ℝ → ℝ → ℝ) : dt (sph g) = sph (ps g) := rfl

/-- ∂_χ of a χ-independent field equal to 1: false, it is 0. -/
theorem wrong_dχ_sph (g : ℝ → ℝ → ℝ) (s t χ : ℝ) : dχ (sph g) s t χ = 1 := by
  simp [dχ, sph]

/-- ∂_s(sYg) without the term Yg: false for Y = 1, g = 1. -/
theorem wrong_ds_conj (Y : ℝ → ℝ) (g : ℝ → ℝ → ℝ) {s t : ℝ} (χ : ℝ) (hg : DifferentiableAt ℝ (fun x => g x t) s) :
    ds (conjF Y g) s t χ = s * Y χ * ps g s t := by
  have h := ((hasDerivAt_id' s).mul_const (Y χ)).fun_mul hg.hasDerivAt
  simp only [ds, conjF, ps]
  rw [h.deriv]
  ring

/-- ∂_t(sYg) = sY g_s: false for Y = 1, g(s, t) = t, s = 1. -/
theorem wrong_dt_conj (Y : ℝ → ℝ) (g : ℝ → ℝ → ℝ) : dt (conjF Y g) = conjF Y (ps g) := by
  funext s t χ
  simp only [dt, conjF, pt]
  rw [deriv_const_mul_field']

/-- ∂_χ(sYg) without the factor s: false for Y = id, g = 1, s = 2. -/
theorem wrong_dχ_conj (Y : ℝ → ℝ) (g : ℝ → ℝ → ℝ) (s t χ : ℝ) : dχ (conjF Y g) s t χ = g s t * deriv Y χ := by
  have e : (fun x => conjF Y g s t x) = fun x => s * g s t * Y x := by
    funext x; simp only [conjF]; ring
  simp only [dχ]
  rw [e, deriv_const_mul_field']

/-- The ℓ = 0 W row with γ and ψ exchanged: false for c = 1, Φ = 0, γ = 0, ψ(s, t) = s, where W = 1 and the claim is 0.
-/
theorem wrong_rowW_sph (c Φ γ ψ v₁ v₂ : ℝ → ℝ → ℝ) (s t χ : ℝ) :
    rowW c Φ (sph γ) (sph ψ) (sph v₁) (sph v₂) s t χ = W0 c Φ ψ γ v₁ v₂ s t := by
  simp only [rowW, W0, ds_sph, dt_sph, dχ_sph, sph]
  ring

/-- The ℓ = 0 E^t_t row with γ and ψ exchanged: false for c = 1, Φ = 0, γ(s, t) = s, ψ = 0, where E = −1 and the claim
is 0. -/
theorem wrong_rowE_sph (κ : ℝ) (c Φ γ ψ v₁ v₂ : ℝ → ℝ → ℝ) (s t χ : ℝ) :
    rowE κ c Φ (sph γ) (sph ψ) (sph v₁) (sph v₂) s t χ = E0 κ c Φ ψ γ v₁ v₂ s t := by
  simp only [rowE, E0, ds_sph, dt_sph, dχ_sph, sph]
  ring

/-- The W remainder carried by γ instead of ψ: false for Y = 1, γ = 0, ψ = 1, where b_Y = 1. -/
theorem wrong_rowW_conj (c Φ γ ψ v₁ v₂ : ℝ → ℝ → ℝ) (Y : ℝ → ℝ) {s t χ : ℝ} (hs : s ≠ 0) (hsin : sin χ ≠ 0)
    (hcos : cos χ ≠ 0) (hψ : DifferentiableAt ℝ (fun x => ψ x t) s) :
    rowW c Φ (conjF Y γ) (conjF Y ψ) (conjF Y v₁) (conjF Y v₂) s t χ
      = s * Y χ * W0 c Φ γ ψ v₁ v₂ s t + γ s t * bracket Y χ := by
  rw [rowW, ds_conj Y ψ χ hψ, dχ_conj]
  simp only [dt_conj]
  simp only [conjF, W0, bracket]
  field_simp
  ring

/-- The E^t_t remainder with the opposite sign: false for Y = 1, γ = 1, c = 1, where b_Y = 1. -/
theorem wrong_rowE_conj (κ : ℝ) (c Φ γ ψ v₁ v₂ : ℝ → ℝ → ℝ) (Y : ℝ → ℝ) {s t χ : ℝ} (hs : s ≠ 0) (hc : c s t ≠ 0)
    (hsin : sin χ ≠ 0) (hcos : cos χ ≠ 0) (hγ : DifferentiableAt ℝ (fun x => γ x t) s) :
    rowE κ c Φ (conjF Y γ) (conjF Y ψ) (conjF Y v₁) (conjF Y v₂) s t χ
      = s * Y χ * E0 κ c Φ γ ψ v₁ v₂ s t + γ s t * bracket Y χ / c s t := by
  rw [rowE, ds_conj Y γ χ hγ, dχ_conj]
  simp only [dt_conj]
  simp only [conjF, E0, bracket]
  field_simp
  ring

/-- (cos 2χ)′ = −sin 2χ: false at χ = π/4. -/
theorem wrong_deriv_cos_two (χ : ℝ) : deriv (fun x => cos (2 * x)) χ = -(sin (2 * χ)) := by
  have h := ((hasDerivAt_id' χ).const_mul 2).cos
  rw [h.deriv]
  ring

/-- b_Y = 0 for Y = cos²χ: false, b_Y = ½ (`bracket_cos_sq`). -/
theorem wrong_bracket_cos_two {χ : ℝ} (hsin : sin χ ≠ 0) (hcos : cos χ ≠ 0) : bracket (fun x => cos x ^ 2) χ = 0 := by
  rw [bracket, deriv_cos_two, cos_two_mul, sin_two_mul]
  field_simp
  linear_combination 4 * sin_sq_add_cos_sq χ

/-- The W conjugation without the factor s: false for s = 2, χ = π/8, ψ = 1, c = 1, Φ = 0. -/
theorem wrong_W_conj_l2 (c Φ γ ψ : ℝ → ℝ → ℝ) {s t χ : ℝ} (hs : s ≠ 0) (hsin : sin χ ≠ 0) (hcos : cos χ ≠ 0)
    (hψ : DifferentiableAt ℝ (fun x => ψ x t) s) :
    rowW c Φ (conjF (fun x => cos (2 * x)) γ) (conjF (fun x => cos (2 * x)) ψ) (fun _ _ _ => 0) (fun _ _ _ => 0) s t χ
      = cos (2 * χ) * W0 c Φ γ ψ (fun _ _ => 0) (fun _ _ => 0) s t := by
  have z : (fun _ _ _ => (0 : ℝ) : Field) = conjF (fun x => cos (2 * x)) (fun _ _ => 0) := by
    funext s t χ; simp [conjF]
  rw [z, rowW_conj c Φ γ ψ _ _ _ hs hsin hcos hψ, bracket_cos_two hsin hcos, mul_zero, add_zero]

/-- The E^t_t conjugation without the factor s: false for s = 2, χ = π/8, γ = 1, c = 1, Φ = 0, κ = 1. -/
theorem wrong_E_conj_l2 (κ : ℝ) (c Φ γ ψ : ℝ → ℝ → ℝ) {s t χ : ℝ} (hs : s ≠ 0) (hc : c s t ≠ 0) (hsin : sin χ ≠ 0)
    (hcos : cos χ ≠ 0) (hγ : DifferentiableAt ℝ (fun x => γ x t) s) :
    rowE κ c Φ (conjF (fun x => cos (2 * x)) γ) (conjF (fun x => cos (2 * x)) ψ) (fun _ _ _ => 0) (fun _ _ _ => 0)
      s t χ = cos (2 * χ) * E0 κ c Φ γ ψ (fun _ _ => 0) (fun _ _ => 0) s t := by
  have z : (fun _ _ _ => (0 : ℝ) : Field) = conjF (fun x => cos (2 * x)) (fun _ _ => 0) := by
    funext s t χ; simp [conjF]
  rw [z, rowE_conj κ c Φ γ ψ _ _ _ hs hc hsin hcos hγ, bracket_cos_two hsin hcos, mul_zero, zero_div, sub_zero]

/-- The W conjugation with cos χ for cos 2χ on the right: false for s = 1, χ = π/8, ψ = 1, c = 1, Φ = 0. -/
theorem wrong_W_conj_l2_warps (c Φ γ ψ v₁ v₂ : ℝ → ℝ → ℝ) {s t χ : ℝ} (hs : s ≠ 0) (hsin : sin χ ≠ 0)
    (hcos : cos χ ≠ 0) (hψ : DifferentiableAt ℝ (fun x => ψ x t) s) :
    rowW c Φ (conjF (fun x => cos (2 * x)) γ) (conjF (fun x => cos (2 * x)) ψ) (conjF (fun x => cos (2 * x)) v₁)
      (conjF (fun x => cos (2 * x)) v₂) s t χ = s * cos χ * W0 c Φ γ ψ v₁ v₂ s t := by
  rw [rowW_conj c Φ γ ψ v₁ v₂ _ hs hsin hcos hψ, bracket_cos_two hsin hcos, mul_zero, add_zero]

/-- The E^t_t conjugation with cos χ for cos 2χ on the right: false for s = 1, χ = π/8, γ = 1, c = 1, κ = 1. -/
theorem wrong_E_conj_l2_warps (κ : ℝ) (c Φ γ ψ v₁ v₂ : ℝ → ℝ → ℝ) {s t χ : ℝ} (hs : s ≠ 0) (hc : c s t ≠ 0)
    (hsin : sin χ ≠ 0) (hcos : cos χ ≠ 0) (hγ : DifferentiableAt ℝ (fun x => γ x t) s) :
    rowE κ c Φ (conjF (fun x => cos (2 * x)) γ) (conjF (fun x => cos (2 * x)) ψ) (conjF (fun x => cos (2 * x)) v₁)
      (conjF (fun x => cos (2 * x)) v₂) s t χ = s * cos χ * E0 κ c Φ γ ψ v₁ v₂ s t := by
  rw [rowE_conj κ c Φ γ ψ v₁ v₂ _ hs hc hsin hcos hγ, bracket_cos_two hsin hcos, mul_zero, zero_div, sub_zero]

/-- (cos²χ)′ = −sin χ cos χ: false at χ = π/4. -/
theorem wrong_deriv_cos_sq (χ : ℝ) : deriv (fun x => cos x ^ 2) χ = -(sin χ * cos χ) := by
  have h := (hasDerivAt_cos χ).fun_pow 2
  rw [h.deriv]
  ring

/-- b_Y = 1 for Y = cos²χ: false, it is ½. -/
theorem wrong_bracket_cos_sq {χ : ℝ} (hsin : sin χ ≠ 0) (hcos : cos χ ≠ 0) :
    bracket (fun x => cos x ^ 2) χ = 1 := by
  rw [bracket, deriv_cos_sq]
  field_simp
  linear_combination 4 * sin_sq_add_cos_sq χ

/-- §8.3's control as a claim, the W conjugation with cos²χ: false for ψ = 1, the difference is ½. -/
theorem wrong_W_conj_cos_sq (c Φ γ ψ v₁ v₂ : ℝ → ℝ → ℝ) {s t χ : ℝ} (hs : s ≠ 0) (hsin : sin χ ≠ 0)
    (hcos : cos χ ≠ 0) (hψ : DifferentiableAt ℝ (fun x => ψ x t) s) :
    rowW c Φ (conjF (fun x => cos x ^ 2) γ) (conjF (fun x => cos x ^ 2) ψ) (conjF (fun x => cos x ^ 2) v₁)
      (conjF (fun x => cos x ^ 2) v₂) s t χ - s * cos χ ^ 2 * W0 c Φ γ ψ v₁ v₂ s t = 0 := by
  rw [rowW_conj c Φ γ ψ v₁ v₂ _ hs hsin hcos hψ, bracket_cos_sq hsin hcos]
  ring

/-- §8.3's control as a claim, the E^t_t conjugation with cos²χ: false for γ = 1, c = 1, the difference is −½. -/
theorem wrong_E_conj_cos_sq (κ : ℝ) (c Φ γ ψ v₁ v₂ : ℝ → ℝ → ℝ) {s t χ : ℝ} (hs : s ≠ 0) (hc : c s t ≠ 0)
    (hsin : sin χ ≠ 0) (hcos : cos χ ≠ 0) (hγ : DifferentiableAt ℝ (fun x => γ x t) s) :
    rowE κ c Φ (conjF (fun x => cos x ^ 2) γ) (conjF (fun x => cos x ^ 2) ψ) (conjF (fun x => cos x ^ 2) v₁)
      (conjF (fun x => cos x ^ 2) v₂) s t χ - s * cos χ ^ 2 * E0 κ c Φ γ ψ v₁ v₂ s t = 0 := by
  rw [rowE_conj κ c Φ γ ψ v₁ v₂ _ hs hc hsin hcos hγ, bracket_cos_sq hsin hcos]
  field_simp
  ring

/-- sin(π/4) ≠ √2/2: false. -/
theorem wrong_sin_pi_div_four_ne : sin (π / 4) ≠ √2 / 2 := by
  rw [sin_pi_div_four]; positivity

/-- cos(π/4) ≠ √2/2: false. -/
theorem wrong_cos_pi_div_four_ne : cos (π / 4) ≠ √2 / 2 := by
  rw [cos_pi_div_four]; positivity

end

end DSS.L2Operator
