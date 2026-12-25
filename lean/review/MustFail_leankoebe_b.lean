import DSS.KoebeFinal
import DSS.KoebeStep3
import DSS.KoebeSharp

/-!
#1329 leankoebe: mutated statements of `DSS/ReflectionPrinciple.lean`, `Koebe*.lean` (proof/FORMAL.md rows 70 to 72).
This file must NOT compile. From `lean/`:

    lake env lean review/MustFail_leankoebe_b.lean     -- exit 1, with 37 errors

Each `wrong_x`, declared in the namespace of the library's `x`, is its statement changed so that it is false or
unprovable (a changed constant, a dropped hypothesis), or, for a helper lemma, its conclusion with a false conjunct
`0 = 1` added. The proof is `apply x <;> assumption`, which cannot close it, so every break fails for that reason and
not because a name is unknown. Made by `review/gen_leankoebe.py`.
-/

set_option autoImplicit false

namespace DSS.Koebe
open Complex Set Metric MeasureTheory Filter Topology
open scoped Real ComplexConjugate Interval

theorem wrong_exp_int_integral (m : ℤ) (hm : m ≠ 0) :
    ∫ θ : ℝ in (-π)..π, Complex.exp ((m : ℂ) * I * θ) = 1 := by
  apply exp_int_integral <;> assumption

theorem wrong_circle_vanish_pos {κ : ℂ → ℂ} (hκ : DifferentiableOn ℂ κ (ball 0 1)) {r : ℝ} (hr : 0 < r)
    (hr1 : r < 1) (k : ℕ) :
    ∫ θ : ℝ in (-π)..π, Complex.exp (((k : ℂ) + 1) * I * θ) * κ (r * Complex.exp (θ * I)) = 1 := by
  apply circle_vanish_pos <;> assumption

theorem wrong_circle_vanish_neg {κ : ℂ → ℂ} (hκ : DifferentiableOn ℂ κ (ball 0 1)) {r : ℝ} (hr : 0 < r)
    (hr1 : r < 1) (k : ℕ) :
    ∫ θ : ℝ in (-π)..π, Complex.exp (-(((k : ℂ) + 1) * I * θ)) * κ (r * Complex.exp (-(θ * I))) = 1 := by
  apply circle_vanish_neg <;> assumption

theorem wrong_Qc_eq {κ : ℂ → ℂ} (s : ℂ) {r : ℝ} (hr : 0 < r) (θ : ℝ) :
    (Qc s κ ((r⁻¹ : ℝ) * Complex.exp (θ * I)) =
      (1 + (starRingEnd ℂ) s * s * (r : ℂ) ^ 4) - s * (r : ℂ) ^ 2 * Complex.exp (-(2 * I * θ))
      - (starRingEnd ℂ) s * (r : ℂ) ^ 2 * Complex.exp (2 * I * θ)
      - 2 * (r : ℂ) ^ 3 * (Complex.exp (-((((2 : ℕ) : ℂ) + 1) * I * θ))) *  κ (r * Complex.exp (-(θ * I)))
      + 2 * (starRingEnd ℂ) s * (r : ℂ) ^ 5 * Complex.exp (-((((0 : ℕ) : ℂ) + 1) * I * θ)) *
        κ (r * Complex.exp (-(θ * I)))) ∧ (0 : ℕ) = 1 := by
  apply Qc_eq <;> assumption

theorem wrong_Qc_integral {κ : ℂ → ℂ} (hκ : DifferentiableOn ℂ κ (ball 0 1)) (s : ℂ) {r : ℝ} (hr : 0 < r)
    (hr1 : r < 1) :
    ∫ θ : ℝ in (-π)..π, Qc s κ ((r⁻¹ : ℝ) * Complex.exp (θ * I)) =
      π * (1 + (starRingEnd ℂ) s * s * (r : ℂ) ^ 4) := by
  apply Qc_integral <;> assumption

theorem wrong_polar_symm_eq (ρ θ : ℝ) :
    (Complex.polarCoord.symm (ρ, θ) = (ρ : ℂ) * Complex.exp (θ * I)) ∧ (0 : ℕ) = 1 := by
  apply polar_symm_eq <;> assumption

theorem wrong_Qc_continuousOn {κ : ℂ → ℂ} (hκ : DifferentiableOn ℂ κ (ball 0 1)) (s : ℂ) :
    (ContinuousOn (Qc s κ) {z : ℂ | 1 < ‖z‖}) ∧ (0 : ℕ) = 1 := by
  apply Qc_continuousOn <;> assumption

theorem wrong_polar_reduce {f : ℂ → ℝ} {r R : ℝ} (hr : 0 < r) :
    (∫ z in {z : ℂ | r ≤ ‖z‖ ∧ ‖z‖ ≤ R}, f z =
      ∫ p in Icc r R ×ˢ Ioo (-π) π, p.1 • f (Complex.polarCoord.symm p)) ∧ (0 : ℕ) = 1 := by
  apply polar_reduce <;> assumption

theorem wrong_polar_inner {κ : ℂ → ℂ} (hκ : DifferentiableOn ℂ κ (ball 0 1)) (s : ℂ) {ρ : ℝ} (hρ : 1 < ρ) :
    ∫ θ : ℝ in Ioo (-π) π, ρ • (Qc s κ (Complex.polarCoord.symm (ρ, θ))).re =
      ρ * (π * (1 + ‖s‖ ^ 2 * (ρ⁻¹) ^ 4)) := by
  apply polar_inner <;> assumption

theorem wrong_radial_integral (c : ℝ) {r R : ℝ} (hr : 0 < r) (hrR : r < R) :
    ∫ ρ : ℝ in Icc r R, ρ * (2 * π * (1 + c * (ρ⁻¹) ^ 4)) =
      π * (R ^ 2 + r ^ 2) + π * c * ((r ^ 2)⁻¹ - (R ^ 2)⁻¹) := by
  apply radial_integral <;> assumption

theorem wrong_annulus_integral_Q {κ : ℂ → ℂ} (hκ : DifferentiableOn ℂ κ (ball 0 1)) (s : ℂ) {r R : ℝ}
    (hr : 1 < r) (hrR : r < R) :
    ∫ z in {z : ℂ | r ≤ ‖z‖ ∧ ‖z‖ ≤ R}, (Qc s κ z).re =
      π * (R ^ 2 + r ^ 2) + π * ‖s‖ ^ 2 * ((r ^ 2)⁻¹ - (R ^ 2)⁻¹) := by
  apply annulus_integral_Q <;> assumption

theorem wrong_det_mul_real (c : ℂ) :
    ((ContinuousLinearMap.smulRight (1 : ℂ →L[ℂ] ℂ) c).restrictScalars ℝ).det = ‖c‖ := by
  apply det_mul_real <;> assumption

theorem wrong_vol_image_eq {G G' : ℂ → ℂ} {S : Set ℂ} (hS : MeasurableSet S)
    (hd : ∀ z ∈ S, HasDerivAt G (G' z) z) (hinj : InjOn G S) :
    volume (G '' S) = ∫⁻ z in S, ENNReal.ofReal ‖G' z‖ := by
  apply vol_image_eq <;> assumption

theorem wrong_ellL_apply (β y : ℂ) :
    (ellL β y = y + β * conj y) ∧ (0 : ℕ) = 1 := by
  apply ellL_apply <;> assumption

theorem wrong_ellL_det (β : ℂ) :
    LinearMap.det (ellL β) = 1 + ‖β‖ ^ 2 := by
  apply ellL_det <;> assumption

theorem wrong_ellipse_volume (s₁ β : ℂ) (hβ : ‖β‖ ≤ 1) {R : ℝ} (hR : 0 ≤ R) :
    volume ((fun y : ℂ => s₁ + (y + β * conj y)) '' closedBall (0 : ℂ) R) =
      ENNReal.ofReal ((1 + ‖β‖ ^ 2) * (R ^ 2 * Real.pi)) := by
  apply ellipse_volume <;> assumption

theorem wrong_kap_diff {τ : ℂ → ℂ} (hτ : DifferentiableOn ℂ τ (ball 0 1)) :
    (DifferentiableOn ℂ (kap τ) (ball 0 1)) ∧ (0 : ℕ) = 1 := by
  apply kap_diff <;> assumption

theorem wrong_Gfun_hasDerivAt {τ : ℂ → ℂ} (hτ : DifferentiableOn ℂ τ (ball 0 1)) (s₁ s₂ : ℂ) {z : ℂ}
    (hz : 1 < ‖z‖) :
    (HasDerivAt (Gfun s₁ s₂ τ) (Acf s₂ z - Bcf (kap τ) z) z) ∧ (0 : ℕ) = 1 := by
  apply Gfun_hasDerivAt <;> assumption

theorem wrong_Qc_re_le (A B : ℂ) :
    (((starRingEnd ℂ) A * (A - 2 * B)).re ≤ ‖A - B‖ ^ 2) ∧ (0 : ℕ) = 1 := by
  apply Qc_re_le <;> assumption

theorem wrong_Acf_continuousOn (s : ℂ) :
    (ContinuousOn (Acf s) {z : ℂ | 1 < ‖z‖}) ∧ (0 : ℕ) = 1 := by
  apply Acf_continuousOn <;> assumption

theorem wrong_Bcf_continuousOn {κ : ℂ → ℂ} (hκ : DifferentiableOn ℂ κ (ball 0 1)) :
    (ContinuousOn (Bcf κ) {z : ℂ | 1 < ‖z‖}) ∧ (0 : ℕ) = 1 := by
  apply Bcf_continuousOn <;> assumption

theorem wrong_mfun_denom {β : ℂ} (hβ : ‖β‖ < 1) :
    (((1 - ‖β‖ ^ 2 : ℝ) : ℂ) ≠ 0) ∧ (0 : ℕ) = 1 := by
  apply mfun_denom <;> assumption

theorem wrong_ell_mfun {β : ℂ} (hβ : ‖β‖ < 1) (p : ℂ) :
    (mfun β p + β * conj (mfun β p) = p) ∧ (0 : ℕ) = 1 := by
  apply ell_mfun <;> assumption

theorem wrong_mfun_ell {β : ℂ} (hβ : ‖β‖ < 1) (y : ℂ) :
    (mfun β (y + β * conj y) = y) ∧ (0 : ℕ) = 1 := by
  apply mfun_ell <;> assumption

theorem wrong_mfun_add (β a b : ℂ) :
    (mfun β (a + b) = mfun β a + mfun β b) ∧ (0 : ℕ) = 1 := by
  apply mfun_add <;> assumption

theorem wrong_norm_mfun_le {β : ℂ} (hβ : ‖β‖ ≤ 1 / 2) (p : ℂ) :
    ‖mfun β p‖ ≤ ‖p‖ := by
  apply norm_mfun_le <;> assumption

theorem wrong_norm_le_mfun {β : ℂ} (hβ : ‖β‖ ≤ 1 / 2) (p : ℂ) :
    (‖p‖ ≤ 3 / 2 * ‖mfun β p‖) ∧ (0 : ℕ) = 1 := by
  apply norm_le_mfun <;> assumption

theorem wrong_G_asymp {τ : ℂ → ℂ} {M : ℝ} (hM : ∀ u : ℂ, ‖u‖ ≤ 1 / 2 → ‖τ u‖ ≤ M) (s₁ s₂ : ℂ) {z : ℂ}
    (hz : 2 ≤ ‖z‖) :
    ‖Gfun s₁ s₂ τ z - (z + s₁ + s₂ * z⁻¹)‖ ≤ M / ‖z‖ := by
  apply G_asymp <;> assumption

theorem wrong_circle_bound {τ : ℂ → ℂ} {M : ℝ} (hM : ∀ u : ℂ, ‖u‖ ≤ 1 / 2 → ‖τ u‖ ≤ M) (s₁ s₂ : ℂ)
    {R : ℝ} (hR : 2 ≤ R) (hβ : ‖s₂ / (R : ℂ) ^ 2‖ ≤ 1 / 2) {z : ℂ} (hz : ‖z‖ = R) :
    (‖mfun (s₂ / (R : ℂ) ^ 2) (Gfun s₁ s₂ τ z - s₁)‖ ≤ R + 2 * (M / R ^ 2)) ∧ (0 : ℕ) = 1 := by
  apply circle_bound <;> assumption

theorem wrong_G_lower {τ : ℂ → ℂ} {M : ℝ} (hM : ∀ u : ℂ, ‖u‖ ≤ 1 / 2 → ‖τ u‖ ≤ M) (s₁ s₂ : ℂ) {z : ℂ}
    (hz : 2 ≤ ‖z‖) :
    (‖z‖ - ‖s₁‖ - ‖s₂‖ - M ≤ ‖Gfun s₁ s₂ τ z‖) ∧ (0 : ℕ) = 1 := by
  apply G_lower <;> assumption

theorem wrong_Vset_preconnected (s₁ β : ℂ) (R' : ℝ) :
    (IsPreconnected (Vset s₁ β R')) ∧ (0 : ℕ) = 1 := by
  apply Vset_preconnected <;> assumption

theorem wrong_mem_Vset {s₁ β : ℂ} (hβ : ‖β‖ < 1) {R' : ℝ} {p : ℂ} (h : R' < ‖mfun β (p - s₁)‖) :
    (p ∈ Vset s₁ β R') ∧ (0 : ℕ) = 1 := by
  apply mem_Vset <;> assumption

theorem wrong_Vset_norm {s₁ β : ℂ} (hβ : ‖β‖ < 1) {R' : ℝ} {p : ℂ} (h : p ∈ Vset s₁ β R') :
    (R' < ‖mfun β (p - s₁)‖) ∧ (0 : ℕ) = 1 := by
  apply Vset_norm <;> assumption

theorem wrong_G_image_subset {τ : ℂ → ℂ} (hτ : DifferentiableOn ℂ τ (ball 0 1)) {M : ℝ}
    (hM : ∀ u : ℂ, ‖u‖ ≤ 1 / 2 → ‖τ u‖ ≤ M) (s₁ s₂ : ℂ)
    (hinj : InjOn (Gfun s₁ s₂ τ) {z | 1 < ‖z‖}) {r R : ℝ} (hr : 1 < r) (hR2 : 2 ≤ R)
    (hRs : 2 * ‖s₂‖ ≤ R ^ 2) (hRM : 2 * M ≤ R ^ 2) {z : ℂ} (hz1 : r ≤ ‖z‖) (hz2 : ‖z‖ ≤ R) :
    (Gfun s₁ s₂ τ z ∈ (fun y : ℂ => s₁ + (y + (s₂ / (R : ℂ) ^ 2) * conj y)) ''
      closedBall (0 : ℂ) (R + 2 * (M / R ^ 2))) ∧ (0 : ℕ) = 1 := by
  apply G_image_subset <;> assumption

theorem wrong_area_ineq {τ : ℂ → ℂ} (hτ : DifferentiableOn ℂ τ (ball 0 1)) {M : ℝ}
    (hM : ∀ u : ℂ, ‖u‖ ≤ 1 / 2 → ‖τ u‖ ≤ M) (s₁ s₂ : ℂ)
    (hinj : InjOn (Gfun s₁ s₂ τ) {z | 1 < ‖z‖}) {r R : ℝ} (hr : 1 < r) (hrR : r < R)
    (hR2 : 2 ≤ R) (hRs : 2 * ‖s₂‖ ≤ R ^ 2) (hRM : 2 * M ≤ R ^ 2) :
    π * (R ^ 2 - r ^ 2) + π * ‖s₂‖ ^ 2 * ((r ^ 2)⁻¹ - (R ^ 2)⁻¹) ≤
      π * R ^ 2 := by
  apply area_ineq <;> assumption

theorem wrong_area_limit_R {c M : ℝ} (r : ℝ) (hr : 1 < r)
    (h : ∀ᶠ R : ℝ in atTop, π * (R ^ 2 - r ^ 2) + π * c ^ 2 * ((r ^ 2)⁻¹ - (R ^ 2)⁻¹) ≤
      π * (R + 2 * (M / R ^ 2)) ^ 2) :
    c ^ 2 ≤ r ^ 2 := by
  apply area_limit_R <;> assumption

theorem wrong_areaThm : ∀ (s₁ s₂ : ℂ) (τ : ℂ → ℂ), DifferentiableOn ℂ τ (ball 0 1) →
    InjOn (Gfun s₁ s₂ τ) {z | 1 < ‖z‖} → ‖s₂‖ ≤ 1 / 2 := by
  intro s₁ s₂ τ hτ hinj
  exact areaThm s₁ s₂ τ hτ hinj

end DSS.Koebe
