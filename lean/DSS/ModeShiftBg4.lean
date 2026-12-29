import DSS.ModeShiftBg3
import DSS.ModeShiftSurj6
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv

/-!
# Every mode comes from one u on a background with κ ≠ 0 at e = 1/2 (#1329, piece 6)

Over the smooth functions of τ with the shift by π, the data φ₀ = cos τ (T φ₀ = −φ₀, ε = −1), a₀ = e^{−τ}
(ℓ T a₀ = a₀) at e = 1/2 (e₁ = 1, h = 1/2) give by `exists_FBack` a finite-e background whose κ = D φ has the
nonzero lowest coefficient e^{−τ} (−sin τ). On it `u_of_mode` holds for ν = −1. `smooth_u_of_mode` was for φ = 0.
-/

namespace DSS.ModeShift.Series

noncomputable section

set_option linter.unusedSimpArgs false
set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

open PowerSeries Derivation
open scoped ContDiff

/-- cos τ. -/
def cosBg : smoothFns :=
  ⟨fun τ => Complex.cos (τ : ℂ),
    show ContDiff ℝ ∞ fun τ : ℝ => Complex.cos (τ : ℂ) from (ContDiff.restrict_scalars ℝ Complex.contDiff_cos).comp Complex.ofRealCLM.contDiff⟩

theorem T_cos : (smoothBase Real.pi).T cosBg = (-1 : ℂ) • cosBg :=
  Subtype.ext (funext fun τ => by
    show Complex.cos ((τ + Real.pi : ℝ) : ℂ) = -1 * Complex.cos τ
    push_cast
    rw [Complex.cos_add_pi]; ring)

theorem d_cos (τ : ℝ) : (smoothD cosBg).1 τ = -Complex.sin τ := by
  show deriv (fun τ : ℝ => Complex.cos (τ : ℂ)) τ = _
  have : HasDerivAt (fun τ : ℝ => Complex.cos (τ : ℂ)) (-Complex.sin (τ : ℂ)) τ :=
    (Complex.hasStrictDerivAt_cos (τ : ℂ)).hasDerivAt.comp_ofReal
  rw [this.deriv]

theorem cos_FBack : ∃ b : FBack (smoothBase Real.pi), b.bg.e = algebraMap ℂ (smoothFns)⟦X⟧ (1 / 2) ∧
    coeff 0 b.bg.φ = cosBg ∧ coeff 0 b.a = expNeg ∧ b.e10 = 1 ∧ b.ε = -1 ∧ b.bg.κ ≠ 0 := by
  obtain ⟨b, h1, h2, h3, h4, h5, h6⟩ := exists_FBack (smoothBase Real.pi) (1 / 2) (1 / 2) 1 (-1) cosBg expNeg
    (by norm_num) T_cos (smoothBase Real.pi).T_e
    (isUnit_iff_exists_inv.2 ⟨expPos, Subtype.ext (funext fun τ => by
      show Complex.exp (-(τ : ℂ)) * Complex.exp (τ : ℂ) = 1
      rw [← Complex.exp_add]; simp)⟩)
    (by norm_num) (by norm_num) one_ne_zero
    (fun n => by
      have : (1 + 1 / 2 + 2 * (1 / 2 : ℂ) * n) = ((2 * n + 3 : ℕ) : ℂ) / 2 := by push_cast; ring
      rw [this]; exact div_ne_zero (Nat.cast_ne_zero.2 (by omega)) two_ne_zero)
    (fun n => by
      have : (1 + 2 * (1 : ℂ) * ((n : ℂ) + 1)) = ((2 * n + 3 : ℕ) : ℂ) := by push_cast; ring
      rw [this]; exact Nat.cast_ne_zero.2 (by omega))
  refine ⟨b, h1, h2, h3, h5, h6, fun hk => ?_⟩
  have hκ : coeff 0 b.bg.κ = expNeg * smoothD cosBg := by
    rw [DSS.ModeShiftReact.Bg.κ, b.D_apply, coeff_zero_eq_constantCoeff_apply, map_mul, ← coeff_zero_eq_constantCoeff_apply, ← coeff_zero_eq_constantCoeff_apply, coeff_Tz, h2, h3]
    simp
    rfl
  rw [hk, map_zero] at hκ
  have := congrFun (congrArg Subtype.val hκ) (Real.pi / 2)
  have e1 : (expNeg : smoothFns).1 (Real.pi / 2) ≠ 0 := Complex.exp_ne_zero _
  have e2 : (smoothD cosBg).1 (Real.pi / 2) = -1 := by
    rw [d_cos]; simp [Complex.sin_pi_div_two]
  simp only [Subalgebra.coe_mul, Pi.mul_apply, e2] at this
  exact e1 (by simpa using this.symm)

theorem cos_u_of_mode : ∃ b : FBack (smoothBase Real.pi), b.bg.κ ≠ 0 ∧ b.bg.e = algebraMap ℂ (smoothFns)⟦X⟧ (1 / 2) ∧
    ∃ hg : b.Diag, ∀ (k : ℕ) {p g : (smoothFns)⟦X⟧},
      (∀ n, coeff n p ∈ FBack.Vk (smoothBase Real.pi) ((smoothBase Real.pi).ℓ * (smoothBase Real.pi).ℓ) (-1) k) →
      coeff 0 g = 0 → b.bg.ρ2 p g = 0 →
      ∃! u : (smoothFns)⟦X⟧, (∀ n, coeff n u ∈ FBack.Uk (smoothBase Real.pi) (-1) k) ∧ b.Phi u = p ∧
        g = b.gOf hg p ∧ (b.Psi hg u = 0 ↔ b.bg.ρ1 p g = 0) := by
  obtain ⟨b, h1, -, -, h5, -, hκ⟩ := cos_FBack
  have hg : b.Diag := fun n => by
    show 1 + 2 * b.e10 * ((n : ℂ) + 1) ≠ 0
    have : (1 + 2 * b.e10 * ((n : ℂ) + 1)) = ((2 * n + 3 : ℕ) : ℂ) := by rw [h5]; push_cast; ring
    rw [this]
    exact Nat.cast_ne_zero.2 (by omega)
  exact ⟨b, hκ, h1, hg, fun k p g hp hg0 hρ2 =>
    b.u_of_mode antideriv (fun m => ⟨smoothF_nu _ _, smoothF_nu _ _⟩) hg k hp hg0 hρ2⟩

end

end DSS.ModeShift.Series
