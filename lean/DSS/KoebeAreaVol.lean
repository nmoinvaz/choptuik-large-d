import Mathlib.MeasureTheory.Function.Jacobian
import Mathlib.RingTheory.Norm.Transitivity
import Mathlib.RingTheory.Complex
import Mathlib.MeasureTheory.Measure.Lebesgue.VolumeOfBalls

/-!
# Area of the image under a one to one holomorphic map (#1329, leankoebe)

`vol_image_eq`: `G` holomorphic and one to one on a measurable set `S`: `vol (G '' S) = ∫_S |G'|²`
(`MeasureTheory.lintegral_abs_det_fderiv_eq_addHaar_image`; the real Jacobian of `z ↦ c z` has determinant `|c|²`).
-/

namespace DSS.Koebe

open Complex Set Metric MeasureTheory

theorem det_mul_real (c : ℂ) :
    ((ContinuousLinearMap.smulRight (1 : ℂ →L[ℂ] ℂ) c).restrictScalars ℝ).det = ‖c‖ ^ 2 := by
  have h : ((ContinuousLinearMap.smulRight (1 : ℂ →L[ℂ] ℂ) c).restrictScalars ℝ : ℂ →ₗ[ℝ] ℂ) =
      ((ContinuousLinearMap.smulRight (1 : ℂ →L[ℂ] ℂ) c : ℂ →ₗ[ℂ] ℂ)).restrictScalars ℝ := rfl
  rw [ContinuousLinearMap.det, h, LinearMap.det_restrictScalars, LinearMap.det_ring]
  simp [Algebra.norm_complex_apply, Complex.normSq_eq_norm_sq]

theorem vol_image_eq {G G' : ℂ → ℂ} {S : Set ℂ} (hS : MeasurableSet S)
    (hd : ∀ z ∈ S, HasDerivAt G (G' z) z) (hinj : InjOn G S) :
    volume (G '' S) = ∫⁻ z in S, ENNReal.ofReal (‖G' z‖ ^ 2) := by
  have := lintegral_abs_det_fderiv_eq_addHaar_image volume hS
    (f' := fun z => ((ContinuousLinearMap.smulRight (1 : ℂ →L[ℂ] ℂ) (G' z)).restrictScalars ℝ))
    (fun z hz => ((hd z hz).hasFDerivAt.restrictScalars ℝ).hasFDerivWithinAt) hinj
  rw [← this]
  refine lintegral_congr (fun z => ?_)
  rw [det_mul_real, abs_of_nonneg (sq_nonneg _)]

end DSS.Koebe
