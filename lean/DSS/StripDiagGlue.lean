import DSS.ReflectionPrinciple

/-!
# A continuous function that is holomorphic off a horizontal line is holomorphic (#1329, leandiag)

The step of `DSS/ReflectionPrinciple.lean` (`ext_conservative`) without the reflection: on a rectangle that meets the
line `Im z = y₀`, split along the line into two rectangles in the closed halves, where Goursat's theorem applies
(`Complex.integral_boundary_rect_eq_zero_of_differentiable_on_off_countable`), and use Morera's theorem on a disc
(`Complex.isConservativeOn_and_continuousOn_iff_isDifferentiableOn`).
-/

set_option linter.unnecessarySeqFocus false

namespace DSS.Strip

open Complex Set Metric MeasureTheory DSS.Reflection
open scoped Interval

theorem glue_bd_upper {U : Set ℂ} (hU : IsOpen U) (y₀ : ℝ) {f : ℂ → ℂ} (hc : ContinuousOn f U)
    (hd : DifferentiableOn ℂ f (U ∩ {z | y₀ < z.im})) {z w : ℂ} (hR : Complex.Rectangle z w ⊆ U) (hz : y₀ ≤ z.im)
    (hw : y₀ ≤ w.im) : DSS.Reflection.bd f z w = 0 := by
  refine integral_boundary_rect_eq_zero_of_differentiable_on_off_countable f z w ∅ countable_empty (hc.mono hR) ?_
  intro p hp
  have hp1 := mem_reProdIm.1 hp.1
  have hpR : p ∈ Rectangle z w := mem_reProdIm.2 ⟨Ioo_subset_Icc_self hp1.1, Ioo_subset_Icc_self hp1.2⟩
  have hmin : y₀ ≤ min z.im w.im := le_min hz hw
  have hp2 : y₀ < p.im := lt_of_le_of_lt hmin hp1.2.1
  have : p ∈ U ∩ {z | y₀ < z.im} := ⟨hR hpR, hp2⟩
  exact (hd p this).differentiableAt ((hU.inter (isOpen_lt continuous_const Complex.continuous_im)).mem_nhds this)

theorem glue_bd_lower {U : Set ℂ} (hU : IsOpen U) (y₀ : ℝ) {f : ℂ → ℂ} (hc : ContinuousOn f U)
    (hd : DifferentiableOn ℂ f (U ∩ {z | z.im < y₀})) {z w : ℂ} (hR : Complex.Rectangle z w ⊆ U) (hz : z.im ≤ y₀)
    (hw : w.im ≤ y₀) : DSS.Reflection.bd f z w = 0 := by
  refine integral_boundary_rect_eq_zero_of_differentiable_on_off_countable f z w ∅ countable_empty (hc.mono hR) ?_
  intro p hp
  have hp1 := mem_reProdIm.1 hp.1
  have hpR : p ∈ Rectangle z w := mem_reProdIm.2 ⟨Ioo_subset_Icc_self hp1.1, Ioo_subset_Icc_self hp1.2⟩
  have hmax : max z.im w.im ≤ y₀ := max_le hz hw
  have hp2 : p.im < y₀ := lt_of_lt_of_le hp1.2.2 hmax
  have : p ∈ U ∩ {z | z.im < y₀} := ⟨hR hpR, hp2⟩
  exact (hd p this).differentiableAt ((hU.inter (isOpen_lt Complex.continuous_im continuous_const)).mem_nhds this)

theorem glue_horizontal {U : Set ℂ} (hU : IsOpen U) (y₀ : ℝ) {f : ℂ → ℂ} (hc : ContinuousOn f U)
    (hd1 : DifferentiableOn ℂ f (U ∩ {z | z.im < y₀})) (hd2 : DifferentiableOn ℂ f (U ∩ {z | y₀ < z.im})) :
    DifferentiableOn ℂ f U := by
  refine (isConservativeOn_and_continuousOn_iff_isDifferentiableOn hU).1 ⟨?_, hc⟩
  intro z w hR
  rw [eq_neg_iff_add_eq_zero, wedgeIntegral_add_wedgeIntegral_eq]
  show bd f z w = 0
  rcases le_total y₀ z.im with hz | hz <;> rcases le_total y₀ w.im with hw | hw
  · exact glue_bd_upper hU y₀ hc hd2 hR hz hw
  · have hm : y₀ ∈ [[z.im, w.im]] := mem_uIcc.2 (Or.inr ⟨hw, hz⟩)
    obtain ⟨h1, h2⟩ := rect_subset_of_mem (z := z) (w := w) y₀ hm
    rw [bd_split hc hR y₀ hm, glue_bd_upper hU y₀ hc hd2 (h1.trans hR) hz (by simp),
      glue_bd_lower hU y₀ hc hd1 (h2.trans hR) (by simp) hw, add_zero]
  · have hm : y₀ ∈ [[z.im, w.im]] := mem_uIcc.2 (Or.inl ⟨hz, hw⟩)
    obtain ⟨h1, h2⟩ := rect_subset_of_mem (z := z) (w := w) y₀ hm
    rw [bd_split hc hR y₀ hm, glue_bd_lower hU y₀ hc hd1 (h1.trans hR) hz (by simp),
      glue_bd_upper hU y₀ hc hd2 (h2.trans hR) (by simp) hw, add_zero]
  · exact glue_bd_lower hU y₀ hc hd1 hR hz hw

end DSS.Strip
