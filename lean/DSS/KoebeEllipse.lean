import Mathlib.MeasureTheory.Measure.Lebesgue.VolumeOfBalls
import Mathlib.MeasureTheory.Measure.Lebesgue.EqHaar
import Mathlib.LinearAlgebra.Complex.Determinant
import Mathlib.Analysis.Complex.Basic
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic

/-!
# The area of the ellipse `s₁ + {y + β conj y : |y| ≤ R}` (#1329, leankoebe)

`ellipse_volume`: `vol = (1 − |β|²) π R²` for `|β| ≤ 1` (the real linear map `y ↦ y + β conj y` has determinant
`1 − |β|²`). Used as the outer set of the area theorem.
-/

namespace DSS.Koebe

open Complex Set Metric MeasureTheory
open scoped ComplexConjugate

/-- `y ↦ y + β conj y` as a real linear map. -/
noncomputable def ellL (β : ℂ) : ℂ →ₗ[ℝ] ℂ :=
  LinearMap.id + (LinearMap.mulLeft ℝ β).comp Complex.conjAe.toLinearMap

theorem ellL_apply (β y : ℂ) : ellL β y = y + β * conj y := by
  simp [ellL]

theorem ellL_det (β : ℂ) : LinearMap.det (ellL β) = 1 - ‖β‖ ^ 2 := by
  rw [← LinearMap.det_toMatrix Complex.basisOneI, Matrix.det_fin_two]
  simp [LinearMap.toMatrix_apply, ellL_apply, Complex.basisOneI]
  rw [Complex.sq_norm, Complex.normSq_apply]
  ring

theorem ellipse_volume (s₁ β : ℂ) (hβ : ‖β‖ ≤ 1) {R : ℝ} (hR : 0 ≤ R) :
    volume ((fun y : ℂ => s₁ + (y + β * conj y)) '' closedBall (0 : ℂ) R) =
      ENNReal.ofReal ((1 - ‖β‖ ^ 2) * (R ^ 2 * Real.pi)) := by
  have h1 : (fun y : ℂ => s₁ + (y + β * conj y)) '' closedBall (0 : ℂ) R =
      (fun x : ℂ => -s₁ + x) ⁻¹' (ellL β '' closedBall (0 : ℂ) R) := by
    ext p
    simp only [mem_image, mem_preimage, ellL_apply]
    constructor
    · rintro ⟨y, hy, rfl⟩; exact ⟨y, hy, by ring⟩
    · rintro ⟨y, hy, h⟩; exact ⟨y, hy, by rw [h]; ring⟩
  rw [h1, measure_preimage_add, Measure.addHaar_image_linearMap, ellL_det, Complex.volume_closedBall]
  have h2 : 0 ≤ 1 - ‖β‖ ^ 2 := by nlinarith [norm_nonneg β]
  rw [abs_of_nonneg h2]
  have h3 : ENNReal.ofReal R ^ 2 * (NNReal.pi : ENNReal) = ENNReal.ofReal (R ^ 2 * Real.pi) := by
    rw [ENNReal.ofReal_mul (sq_nonneg R), ENNReal.ofReal_pow hR, ← NNReal.coe_real_pi,
      ENNReal.ofReal_coe_nnreal]
  rw [h3, ← ENNReal.ofReal_mul h2]

end DSS.Koebe
