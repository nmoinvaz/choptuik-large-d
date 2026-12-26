import DSS.StripLemma1
import DSS.StripStep2b
import DSS.StripCone

/-!
#1329 leanstrip: mutated statements of `DSS/StripMap.lean` (proof/FORMAL.md rows 79 to 81).
This file must NOT compile. From `lean/`:

    lake env lean review/MustFail_leanstrip.lean     -- exit 1, with 27 errors

Each `wrong_x`, declared in the namespace of the library's `x`, is its statement changed so that it is false or
unprovable (a changed constant, a dropped hypothesis), or, for a helper lemma, its conclusion with a false conjunct
`0 = 1` added. The proof is `apply x <;> assumption`, which cannot close it, so every break fails for that reason and
not because a name is unknown. Made by `review/gen_leanstrip.py`.
-/

set_option autoImplicit false

namespace DSS.Strip
open Real Set Filter Topology Metric MeasureTheory BoundedContinuousFunction
open DSS.EchoFreeContract (bfun)

theorem wrong_cot_key (M L a b : ℝ) (hM : 0 < M) (hL : 0 < L) (ha : 0 < a) (hb : 0 < b) (hab : a + b < π) :
    (M + L) ^ 2 * (cos (a + b) / sin (a + b)) - M ^ 2 * (cos a / sin a) - L ^ 2 * (cos b / sin b) > 0 := by
  apply cot_key <;> assumption

theorem wrong_geom (κ : ℝ) (hκ : 0 < κ) (ζ : ℂ) (hζ : 0 < ζ.im) :
    0 < Complex.arg (ζ + κ) ∧ Complex.arg ζ < Complex.arg (ζ + κ) ∧ Complex.arg ζ < π ∧
    ‖ζ‖ * sin (Complex.arg ζ - Complex.arg (ζ + κ)) = κ * sin (Complex.arg (ζ + κ)) ∧
    ‖ζ + κ‖ * sin (Complex.arg ζ - Complex.arg (ζ + κ)) = κ * sin (Complex.arg ζ) := by
  apply geom <;> assumption

theorem wrong_omegaML_im (M L : ℝ) (ζ : ℂ) :
    ((omegaML M L ζ).im = (M + L) * Complex.arg (ζ + ((L / M : ℝ) : ℂ)) - M * Complex.arg ζ) ∧ (0 : ℕ) = 1 := by
  apply omegaML_im <;> assumption

theorem wrong_omegaML_re (M L : ℝ) (hM : 0 < M) (hL : 0 < L) (ζ : ℂ) (hζ : 0 < ζ.im) :
    ((omegaML M L ζ).re = Ufun M L ((M + L) * Complex.arg (ζ + ((L / M : ℝ) : ℂ)) - M * Complex.arg ζ)
      (Complex.arg ζ)) ∧ (0 : ℕ) = 1 := by
  apply omegaML_re <;> assumption

theorem wrong_Ic_pos (M L c : ℝ) (hM : 0 < M) (hL : 0 < L) {x : ℝ}
    (hx : x ∈ Ioo (max (-c / M) (c / L)) π) :
    (0 < (c + M * x) / (M + L) ∧ 0 < (L * x - c) / (M + L)) ∧ (0 : ℕ) = 1 := by
  apply Ic_pos <;> assumption

theorem wrong_Ufun_deriv (M L c β : ℝ) (hM : 0 < M) (hL : 0 < L)
    (ha : 0 < (c + M * β) / (M + L)) (hb : 0 < (L * β - c) / (M + L)) (hβ : β < π) :
    (∃ d : ℝ, HasDerivAt (Ufun M L c) d β ∧ d < 0) ∧ (0 : ℕ) = 1 := by
  apply Ufun_deriv <;> assumption

theorem wrong_Ufun_strictAnti (M L c : ℝ) (hM : 0 < M) (hL : 0 < L) :
    (StrictAntiOn (Ufun M L c) (Ioo (max (-c / M) (c / L)) π)) ∧ (0 : ℕ) = 1 := by
  apply Ufun_strictAnti <;> assumption

theorem wrong_omegaML_injOn (M L : ℝ) (hM : 0 < M) (hL : 0 < L) :
    InjOn (omegaML M L) {ζ : ℂ | 0 ≤ ζ.im} := by
  apply omegaML_injOn <;> assumption

theorem wrong_Ufun_tendsto_pi (M L c : ℝ) (hM : 0 < M) (hL : 0 < L) (hc1 : -(M * π) < c) (hc2 : c < L * π) :
    (Tendsto (Ufun M L c) (𝓝[<] π) atBot) ∧ (0 : ℕ) = 1 := by
  apply Ufun_tendsto_pi <;> assumption

theorem wrong_Ufun_tendsto_left (M L c : ℝ) (hM : 0 < M) (hL : 0 < L) (hc1 : -(M * π) < c) (hc2 : c < 0) :
    (Tendsto (Ufun M L c) (𝓝[>] (-c / M)) atTop) ∧ (0 : ℕ) = 1 := by
  apply Ufun_tendsto_left <;> assumption

theorem wrong_Ufun_tendsto_right (M L c : ℝ) (hM : 0 < M) (hL : 0 < L) (hc1 : 0 < c) (hc2 : c < L * π) :
    (Tendsto (Ufun M L c) (𝓝[>] (c / L)) atTop) ∧ (0 : ℕ) = 1 := by
  apply Ufun_tendsto_right <;> assumption

theorem wrong_Ufun_tendsto_zero (M L : ℝ) (hM : 0 < M) (hL : 0 < L) :
    (Tendsto (Ufun M L 0) (𝓝[>] 0) (𝓝 0)) ∧ (0 : ℕ) = 1 := by
  apply Ufun_tendsto_zero <;> assumption

theorem wrong_Ufun_continuousOn (M L c : ℝ) (hM : 0 < M) (hL : 0 < L) :
    (ContinuousOn (Ufun M L c) (Ioo (max (-c / M) (c / L)) π)) ∧ (0 : ℕ) = 1 := by
  apply Ufun_continuousOn <;> assumption

theorem wrong_Ufun_zero_neg (M L : ℝ) (hM : 0 < M) (hL : 0 < L) {β : ℝ} (hβ : β ∈ Ioo 0 π) :
    0 < Ufun M L 0 β := by
  apply Ufun_zero_neg <;> assumption

theorem wrong_Ufun_range (M L c x : ℝ) (hM : 0 < M) (hL : 0 < L) (hc1 : -(M * π) < c) (hc2 : c < L * π)
    (hx : c ≠ 0 ∨ x < 0) :
    (∃ β ∈ Ioo (max (-c / M) (c / L)) π, Ufun M L c β = x) ∧ (0 : ℕ) = 1 := by
  apply Ufun_range <;> assumption

theorem wrong_geom_inv (κ : ℝ) (hκ : 0 < κ) (α β : ℝ) (h0 : 0 < α) (h1 : α < β) (h2 : β < π) :
    (∃ ζ : ℂ, 0 < ζ.im ∧ Complex.arg (ζ + κ) = α ∧ Complex.arg ζ = β) ∧ (0 : ℕ) = 1 := by
  apply geom_inv <;> assumption

theorem wrong_omegaML_image (M L : ℝ) (hM : 0 < M) (hL : 0 < L) :
    omegaML M L '' {ζ : ℂ | 0 ≤ ζ.im} = stripSet M L := by
  apply omegaML_image <;> assumption

theorem wrong_omegaML_hasDerivAt (M L : ℝ) (hM : 0 < M) (hL : 0 < L) {ζ : ℂ} (hζ : 0 < ζ.im) :
    HasDerivAt (omegaML M L) (L * (ζ + 1) / (ζ * (ζ + ((L / M : ℝ) : ℂ)))) ζ := by
  apply omegaML_hasDerivAt <;> assumption

theorem wrong_omegaML_deriv_ne (M L : ℝ) (hM : 0 < M) (hL : 0 < L) {ζ : ℂ} (hζ : 0 < ζ.im) :
    (L * (ζ - 1) / (ζ * (ζ + ((L / M : ℝ) : ℂ))) ≠ 0) ∧ (0 : ℕ) = 1 := by
  apply omegaML_deriv_ne <;> assumption

theorem wrong_stripSet_isOpen (M L : ℝ) :
    (IsOpen (stripSet M L)) ∧ (0 : ℕ) = 1 := by
  apply stripSet_isOpen <;> assumption

theorem wrong_omegaML_inverse (M L : ℝ) (hM : 0 < M) (hL : 0 < L) :
    ∃ Z : ℂ → ℂ, DifferentiableOn ℂ Z (stripSet M L) ∧
      (∀ w ∈ stripSet M L, (Z w).im < 0 ∧ omegaML M L (Z w) = w) ∧
      (∀ ζ : ℂ, 0 < ζ.im → Z (omegaML M L ζ) = ζ) ∧
      (∀ ζ : ℂ, 0 < ζ.im → HasDerivAt Z (L * (ζ - 1) / (ζ * (ζ + ((L / M : ℝ) : ℂ))))⁻¹
        (omegaML M L ζ)) := by
  apply omegaML_inverse <;> assumption

theorem wrong_kappa_eq (n κ : ℝ) (hn : 0 < n) :
    (n * κ / 2) / (n / 2) = 2 * κ := by
  apply kappa_eq <;> assumption

theorem wrong_omega_eq_note (n κ : ℝ) (hn : 0 < n) (hκ : 0 < κ) {ζ : ℂ} (hζ : 0 < ζ.im) :
    (omega n κ ζ = ((n * (1 + κ) / 2 : ℝ) : ℂ) * Complex.log ((ζ + κ) / ((1 + κ : ℝ) : ℂ))
      - ((n / 2 : ℝ) : ℂ) * Complex.log ζ) ∧ (0 : ℕ) = 1 := by
  apply omega_eq_note <;> assumption

theorem wrong_omega_hasDerivAt (n κ : ℝ) (hn : 0 < n) (hκ : 0 < κ) {ζ : ℂ} (hζ : 0 < ζ.im) :
    HasDerivAt (omega n κ) (((n * κ / 2 : ℝ) : ℂ) * (ζ + 1) / (ζ * (ζ + κ))) ζ := by
  apply omega_hasDerivAt <;> assumption

theorem wrong_omega_injOn (n κ : ℝ) (hn : 0 < n) (hκ : 0 < κ) :
    InjOn (omega n κ) {ζ : ℂ | 0 ≤ ζ.im} := by
  apply omega_injOn <;> assumption

theorem wrong_omega_image (n κ : ℝ) (hn : 0 < n) (hκ : 0 < κ) :
    omega n κ '' {ζ : ℂ | 0 ≤ ζ.im} = slitStrip n κ := by
  apply omega_image <;> assumption

theorem wrong_omega_inverse (n κ : ℝ) (hn : 0 < n) (hκ : 0 < κ) :
    ∃ Z : ℂ → ℂ, DifferentiableOn ℂ Z (slitStrip n κ) ∧
      (∀ w ∈ slitStrip n κ, (Z w).im < 0 ∧ omega n κ (Z w) = w) ∧
      (∀ ζ : ℂ, 0 < ζ.im → Z (omega n κ ζ) = ζ) ∧
      (∀ ζ : ℂ, 0 < ζ.im → HasDerivAt Z (((n * κ / 2 : ℝ) : ℂ) * (ζ - 1) / (ζ * (ζ + κ)))⁻¹
        (omega n κ ζ)) := by
  apply omega_inverse <;> assumption

end DSS.Strip
