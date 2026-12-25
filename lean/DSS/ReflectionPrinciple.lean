import Mathlib.Analysis.Complex.HasPrimitives
import Mathlib.Analysis.Calculus.Deriv.Star
import Mathlib.Analysis.Complex.Convex

/-!
# The Schwarz reflection principle (notes/NO_ECHO_LARGE_D.md, Theorem A, steps 1 to 3; #1329, leankoebe)

Mathlib has Morera's theorem on a disc (`Complex.IsConservativeOn.isExactOn_ball` and its corollary
`Complex.isConservativeOn_and_continuousOn_iff_isDifferentiableOn`) and Goursat's theorem for a rectangle, but no
reflection principle. Here:

* `reflection_core`: `U` open and symmetric about the real axis, `f` continuous on `U` with `0 ≤ Im z`,
  holomorphic on `U` with `0 < Im z`, real on `U ∩ ℝ`. Then `ext f z = f z` for `0 ≤ Im z`, `conj (f (conj z))`
  otherwise, is holomorphic on `U`. A rectangle in `U` is split along the real axis into two, each in one closed half,
  where Goursat applies.
* `reflection_line`: the same across any line `a + b ℝ`, `‖b‖ = 1`, on a region symmetric about it.
* `reflect_horizontal_up`, `reflect_horizontal_down`, `reflect_vertical_right`, `reflect_vertical_left`: the
  horizontal line `Im w = y₀` and the vertical line `Re w = x₀`, with `f` holomorphic on the named side.

No hypothesis stands for something not proved.
-/

set_option linter.unnecessarySeqFocus false

namespace DSS.Reflection

open Complex Set Metric MeasureTheory
open scoped ComplexConjugate Interval

/-- `f` on the closed upper half plane, its reflection below. -/
noncomputable def ext (f : ℂ → ℂ) (z : ℂ) : ℂ := if 0 ≤ z.im then f z else conj (f (conj z))

/-- The boundary integral of `F` over the rectangle with opposite corners `z`, `w`. -/
noncomputable def bd (F : ℂ → ℂ) (z w : ℂ) : ℂ :=
  (∫ x : ℝ in z.re..w.re, F (x + z.im * I)) - (∫ x : ℝ in z.re..w.re, F (x + w.im * I)) +
    I • (∫ y : ℝ in z.im..w.im, F (w.re + y * I)) - I • (∫ y : ℝ in z.im..w.im, F (z.re + y * I))

theorem ext_of_im_nonpos {f : ℂ → ℂ} {z : ℂ} (hz : z.im ≤ 0) (hr : z.im = 0 → (f z).im = 0) :
    ext f z = conj (f (conj z)) := by
  unfold ext
  by_cases h : 0 ≤ z.im
  · have h0 : z.im = 0 := le_antisymm hz h
    have h1 : conj z = z := Complex.conj_eq_iff_im.mpr h0
    have h2 : conj (f z) = f z := Complex.conj_eq_iff_im.mpr (hr h0)
    simp [h, h1, h2]
  · simp [h]

theorem ext_continuousOn {U : Set ℂ} (hs : ∀ z ∈ U, z.im ≤ 0 → conj z ∈ U) {f : ℂ → ℂ}
    (hc : ContinuousOn f (U ∩ {z | 0 ≤ z.im})) (hr : ∀ z ∈ U, z.im = 0 → (f z).im = 0) :
    ContinuousOn (ext f) U := by
  have hg : ContinuousOn (fun z => conj (f (conj z))) (U ∩ {z | z.im ≤ 0}) := by
    refine (Complex.continuous_conj.comp_continuousOn
      (hc.comp Complex.continuous_conj.continuousOn ?_))
    rintro z ⟨hzU, hzi⟩
    exact ⟨hs z hzU hzi, by simpa using hzi⟩
  have h1 : ContinuousOn (ext f) (U ∩ {z | 0 ≤ z.im}) :=
    hc.congr (fun z hz => by simp [ext, show 0 ≤ z.im from hz.2])
  have h2 : ContinuousOn (ext f) (U ∩ {z | z.im ≤ 0}) :=
    hg.congr (fun z hz => ext_of_im_nonpos hz.2 (hr z hz.1))
  intro z hz
  rcases lt_trichotomy z.im 0 with h | h | h
  · refine (h2 z ⟨hz, h.le⟩).mono_of_mem_nhdsWithin ?_
    exact inter_mem_nhdsWithin U (Filter.mem_of_superset
      ((isOpen_Iio.preimage Complex.continuous_im).mem_nhds h) (fun w hw => by simpa using le_of_lt hw))
  · have hzU1 : z ∈ U ∩ {z | 0 ≤ z.im} := ⟨hz, h.ge⟩
    have hzU2 : z ∈ U ∩ {z | z.im ≤ 0} := ⟨hz, h.le⟩
    have := (h1 z hzU1).union (h2 z hzU2)
    refine this.mono ?_
    intro w hw
    rcases le_total 0 w.im with h3 | h3
    · exact Or.inl ⟨hw, h3⟩
    · exact Or.inr ⟨hw, h3⟩
  · refine (h1 z ⟨hz, h.le⟩).mono_of_mem_nhdsWithin ?_
    exact inter_mem_nhdsWithin U (Filter.mem_of_superset
      ((isOpen_Ioi.preimage Complex.continuous_im).mem_nhds h) (fun w hw => by simpa using le_of_lt hw))

theorem ext_differentiableAt_upper {U : Set ℂ} (hU : IsOpen U) {f : ℂ → ℂ}
    (hd : DifferentiableOn ℂ f (U ∩ {z | 0 < z.im})) {z : ℂ} (hz : z ∈ U) (hpos : 0 < z.im) :
    DifferentiableAt ℂ (ext f) z := by
  have hopen : IsOpen (U ∩ {z | 0 < z.im}) := hU.inter (isOpen_Ioi.preimage Complex.continuous_im)
  have hdz : DifferentiableAt ℂ f z := hd.differentiableAt (hopen.mem_nhds ⟨hz, hpos⟩)
  refine hdz.congr_of_eventuallyEq ?_
  have : {w : ℂ | 0 < w.im} ∈ nhds z := (isOpen_Ioi.preimage Complex.continuous_im).mem_nhds hpos
  filter_upwards [this] with w hw
  simp [ext, show 0 ≤ w.im from le_of_lt hw]

theorem ext_differentiableAt_lower {U : Set ℂ} (hU : IsOpen U) (hs : ∀ z ∈ U, z.im ≤ 0 → conj z ∈ U)
    {f : ℂ → ℂ} (hd : DifferentiableOn ℂ f (U ∩ {z | 0 < z.im})) {z : ℂ} (hz : z ∈ U)
    (hneg : z.im < 0) : DifferentiableAt ℂ (ext f) z := by
  have hopen : IsOpen (U ∩ {z | 0 < z.im}) := hU.inter (isOpen_Ioi.preimage Complex.continuous_im)
  have hcz : conj z ∈ U ∩ {z | 0 < z.im} := ⟨hs z hz hneg.le, by simpa using hneg⟩
  have hdz : DifferentiableAt ℂ f (conj z) := hd.differentiableAt (hopen.mem_nhds hcz)
  have h2 : DifferentiableAt ℂ (conj ∘ f ∘ conj) (conj (conj z)) := hdz.conj_conj
  rw [Complex.conj_conj] at h2
  refine h2.congr_of_eventuallyEq ?_
  have : {w : ℂ | w.im < 0} ∈ nhds z := (isOpen_Iio.preimage Complex.continuous_im).mem_nhds hneg
  filter_upwards [this] with w hw
  have : ¬ (0 ≤ w.im) := not_le.mpr hw
  simp [ext, this]

theorem rect_subset_of_mem {z w : ℂ} (m : ℝ) (hm : m ∈ [[z.im, w.im]]) :
    Rectangle z (w.re + m * I) ⊆ Rectangle z w ∧ Rectangle (z.re + m * I) w ⊆ Rectangle z w := by
  constructor
  · intro p hp
    simp only [Rectangle, mem_reProdIm] at hp ⊢
    simp at hp
    exact ⟨hp.1, uIcc_subset_uIcc_left hm hp.2⟩
  · intro p hp
    simp only [Rectangle, mem_reProdIm] at hp ⊢
    simp at hp
    exact ⟨hp.1, uIcc_subset_uIcc_right hm hp.2⟩

theorem bd_split {F : ℂ → ℂ} {U : Set ℂ} (hF : ContinuousOn F U) {z w : ℂ} (hR : Rectangle z w ⊆ U)
    (m : ℝ) (hm : m ∈ [[z.im, w.im]]) :
    bd F z w = bd F z (w.re + m * I) + bd F (z.re + m * I) w := by
  have hseg : ∀ x : ℝ, x ∈ [[z.im, w.im]] → ∀ r : ℝ, r ∈ [[z.re, w.re]] →
      ((r : ℂ) + x * I) ∈ U := by
    intro x hx r hr
    apply hR
    simp only [Rectangle, mem_reProdIm]
    simp
    exact ⟨hr, hx⟩
  have hint : ∀ r : ℝ, r ∈ [[z.re, w.re]] → ∀ a b : ℝ, a ∈ [[z.im, w.im]] → b ∈ [[z.im, w.im]] →
      IntervalIntegrable (fun y : ℝ => F (r + y * I)) volume a b := by
    intro r hr a b ha hb
    apply ContinuousOn.intervalIntegrable
    refine hF.comp (by fun_prop) ?_
    intro y hy
    exact hseg y ((uIcc_subset_uIcc ha hb) hy) r hr
  have e1 := intervalIntegral.integral_add_adjacent_intervals
    (hint w.re right_mem_uIcc z.im m left_mem_uIcc hm) (hint w.re right_mem_uIcc m w.im hm right_mem_uIcc)
  have e2 := intervalIntegral.integral_add_adjacent_intervals
    (hint z.re left_mem_uIcc z.im m left_mem_uIcc hm) (hint z.re left_mem_uIcc m w.im hm right_mem_uIcc)
  have hpt : ∀ a b : ℝ, ((a : ℂ) + b * I).re = a ∧ ((a : ℂ) + b * I).im = b := by
    intro a b; simp
  simp only [bd, (hpt _ _).1, (hpt _ _).2]
  rw [← e1, ← e2, smul_add, smul_add]
  abel

theorem bd_upper {U : Set ℂ} (hU : IsOpen U) (hs : ∀ z ∈ U, z.im ≤ 0 → conj z ∈ U) {f : ℂ → ℂ}
    (hc : ContinuousOn f (U ∩ {z | 0 ≤ z.im})) (hd : DifferentiableOn ℂ f (U ∩ {z | 0 < z.im}))
    (hr : ∀ z ∈ U, z.im = 0 → (f z).im = 0) {z w : ℂ} (hR : Rectangle z w ⊆ U) (hz : 0 ≤ z.im)
    (hw : 0 ≤ w.im) : bd (ext f) z w = 0 := by
  have hcont := (ext_continuousOn hs hc hr).mono hR
  refine integral_boundary_rect_eq_zero_of_differentiable_on_off_countable (ext f) z w ∅
    countable_empty hcont ?_
  intro p hp
  have hp1 := mem_reProdIm.1 hp.1
  have hpR : p ∈ Rectangle z w := by
    refine mem_reProdIm.2 ⟨Ioo_subset_Icc_self hp1.1, Ioo_subset_Icc_self hp1.2⟩
  have hmin : 0 ≤ min z.im w.im := le_min hz hw
  exact ext_differentiableAt_upper hU hd (hR hpR) (lt_of_le_of_lt hmin hp1.2.1)

theorem bd_lower {U : Set ℂ} (hU : IsOpen U) (hs : ∀ z ∈ U, z.im ≤ 0 → conj z ∈ U) {f : ℂ → ℂ}
    (hc : ContinuousOn f (U ∩ {z | 0 ≤ z.im})) (hd : DifferentiableOn ℂ f (U ∩ {z | 0 < z.im}))
    (hr : ∀ z ∈ U, z.im = 0 → (f z).im = 0) {z w : ℂ} (hR : Rectangle z w ⊆ U) (hz : z.im ≤ 0)
    (hw : w.im ≤ 0) : bd (ext f) z w = 0 := by
  have hcont := (ext_continuousOn hs hc hr).mono hR
  refine integral_boundary_rect_eq_zero_of_differentiable_on_off_countable (ext f) z w ∅
    countable_empty hcont ?_
  intro p hp
  have hp1 := mem_reProdIm.1 hp.1
  have hpR : p ∈ Rectangle z w := by
    refine mem_reProdIm.2 ⟨Ioo_subset_Icc_self hp1.1, Ioo_subset_Icc_self hp1.2⟩
  have hmax : max z.im w.im ≤ 0 := max_le hz hw
  exact ext_differentiableAt_lower hU hs hd (hR hpR) (lt_of_lt_of_le hp1.2.2 hmax)

theorem ext_conservative {U : Set ℂ} (hU : IsOpen U) (hs : ∀ z ∈ U, z.im ≤ 0 → conj z ∈ U) {f : ℂ → ℂ}
    (hc : ContinuousOn f (U ∩ {z | 0 ≤ z.im})) (hd : DifferentiableOn ℂ f (U ∩ {z | 0 < z.im}))
    (hr : ∀ z ∈ U, z.im = 0 → (f z).im = 0) : IsConservativeOn (ext f) U := by
  intro z w hR
  rw [eq_neg_iff_add_eq_zero, wedgeIntegral_add_wedgeIntegral_eq]
  have hcont := ext_continuousOn hs hc hr
  show bd (ext f) z w = 0
  rcases le_total 0 z.im with hz | hz <;> rcases le_total 0 w.im with hw | hw
  · exact bd_upper hU hs hc hd hr hR hz hw
  · have hm : (0 : ℝ) ∈ [[z.im, w.im]] := mem_uIcc.2 (Or.inr ⟨hw, hz⟩)
    obtain ⟨h1, h2⟩ := rect_subset_of_mem (z := z) (w := w) 0 hm
    rw [bd_split hcont hR 0 hm, bd_upper hU hs hc hd hr (h1.trans hR) hz (by simp),
      bd_lower hU hs hc hd hr (h2.trans hR) (by simp) hw, add_zero]
  · have hm : (0 : ℝ) ∈ [[z.im, w.im]] := mem_uIcc.2 (Or.inl ⟨hz, hw⟩)
    obtain ⟨h1, h2⟩ := rect_subset_of_mem (z := z) (w := w) 0 hm
    rw [bd_split hcont hR 0 hm, bd_lower hU hs hc hd hr (h1.trans hR) hz (by simp),
      bd_upper hU hs hc hd hr (h2.trans hR) (by simp) hw, add_zero]
  · exact bd_lower hU hs hc hd hr hR hz hw

/-- **Schwarz reflection across the real axis.** -/
theorem reflection_core {U : Set ℂ} (hU : IsOpen U) (hs : ∀ z ∈ U, z.im ≤ 0 → conj z ∈ U) {f : ℂ → ℂ}
    (hc : ContinuousOn f (U ∩ {z | 0 ≤ z.im})) (hd : DifferentiableOn ℂ f (U ∩ {z | 0 < z.im}))
    (hr : ∀ z ∈ U, z.im = 0 → (f z).im = 0) : DifferentiableOn ℂ (ext f) U :=
  (isConservativeOn_and_continuousOn_iff_isDifferentiableOn hU).1
    ⟨ext_conservative hU hs hc hd hr, ext_continuousOn hs hc hr⟩

/-- **Schwarz reflection across a line** `a + b ℝ`, `b ≠ 0`; `f` lives on the side `Im ((w - a) / b) ≥ 0`. -/
theorem reflection_line {U : Set ℂ} (hU : IsOpen U) (a b : ℂ) (hb : b ≠ 0)
    (hs : ∀ w ∈ U, ((w - a) / b).im ≤ 0 → a + b * conj ((w - a) / b) ∈ U) {f : ℂ → ℂ}
    (hc : ContinuousOn f (U ∩ {w | 0 ≤ ((w - a) / b).im}))
    (hd : DifferentiableOn ℂ f (U ∩ {w | 0 < ((w - a) / b).im}))
    (hr : ∀ w ∈ U, ((w - a) / b).im = 0 → (f w).im = 0) :
    DifferentiableOn ℂ
      (fun w => if 0 ≤ ((w - a) / b).im then f w else conj (f (a + b * conj ((w - a) / b)))) U := by
  set T : ℂ → ℂ := fun z => a + b * z with hT
  have hTc : Continuous T := by fun_prop
  have hTd : Differentiable ℂ T := by fun_prop
  have hTφ : ∀ z : ℂ, (T z - a) / b = z := by
    intro z; simp only [hT]; field_simp; ring
  have hφT : ∀ w : ℂ, T ((w - a) / b) = w := by
    intro w; simp only [hT]; field_simp; ring
  have hU' : IsOpen (T ⁻¹' U) := hU.preimage hTc
  have hs' : ∀ z ∈ T ⁻¹' U, z.im ≤ 0 → conj z ∈ T ⁻¹' U := by
    intro z hz hzi
    have := hs (T z) hz (by rw [hTφ]; exact hzi)
    rw [hTφ] at this
    exact this
  have hc' : ContinuousOn (f ∘ T) (T ⁻¹' U ∩ {z | 0 ≤ z.im}) := by
    refine hc.comp hTc.continuousOn ?_
    intro z hz
    refine ⟨hz.1, ?_⟩
    simpa [hTφ] using hz.2
  have hd' : DifferentiableOn ℂ (f ∘ T) (T ⁻¹' U ∩ {z | 0 < z.im}) := by
    refine hd.comp hTd.differentiableOn ?_
    intro z hz
    refine ⟨hz.1, ?_⟩
    simpa [hTφ] using hz.2
  have hr' : ∀ z ∈ T ⁻¹' U, z.im = 0 → ((f ∘ T) z).im = 0 := by
    intro z hz hz0
    exact hr (T z) hz (by simpa [hTφ] using hz0)
  have core := reflection_core hU' hs' hc' hd' hr'
  have hφ : DifferentiableOn ℂ (fun w : ℂ => (w - a) / b) U := by fun_prop
  have hmaps : MapsTo (fun w : ℂ => (w - a) / b) U (T ⁻¹' U) := by
    intro w hw
    show T ((w - a) / b) ∈ U
    rw [hφT]; exact hw
  refine (core.comp hφ hmaps).congr ?_
  intro w hw
  simp only [Function.comp, ext, hφT]
  rfl

/-- The horizontal line `Im w = y₀`, `f` holomorphic above it. -/
theorem reflect_horizontal_up {U : Set ℂ} (hU : IsOpen U) (y₀ : ℝ)
    (hs : ∀ w ∈ U, w.im ≤ y₀ → conj w + 2 * y₀ * I ∈ U) {f : ℂ → ℂ}
    (hc : ContinuousOn f (U ∩ {w | y₀ ≤ w.im}))
    (hd : DifferentiableOn ℂ f (U ∩ {w | y₀ < w.im}))
    (hr : ∀ w ∈ U, w.im = y₀ → (f w).im = 0) :
    DifferentiableOn ℂ (fun w => if y₀ ≤ w.im then f w else conj (f (conj w + 2 * y₀ * I))) U := by
  have key : ∀ w : ℂ, ((w - y₀ * I) / 1).im = w.im - y₀ := by intro w; simp
  have hpt : ∀ w : ℂ, (y₀ : ℂ) * I + 1 * conj ((w - y₀ * I) / 1) = conj w + 2 * y₀ * I := by
    intro w; apply Complex.ext <;> simp <;> ring
  have h := reflection_line hU (y₀ * I) 1 one_ne_zero (f := f)
    (by intro w hw h; rw [hpt]; exact hs w hw (by simp only [key] at h; linarith))
    (hc.mono (fun w hw => ⟨hw.1, by have := hw.2; simp only [key] at this; simp at this ⊢; linarith⟩))
    (hd.mono (fun w hw => ⟨hw.1, by have := hw.2; simp only [key] at this; simp at this ⊢; linarith⟩))
    (fun w hw h0 => hr w hw (by simp only [key] at h0; linarith))
  refine h.congr (fun w hw => ?_)
  simp only [key, hpt, sub_nonneg]

/-- The horizontal line `Im w = y₀`, `f` holomorphic below it. -/
theorem reflect_horizontal_down {U : Set ℂ} (hU : IsOpen U) (y₀ : ℝ)
    (hs : ∀ w ∈ U, y₀ ≤ w.im → conj w + 2 * y₀ * I ∈ U) {f : ℂ → ℂ}
    (hc : ContinuousOn f (U ∩ {w | w.im ≤ y₀}))
    (hd : DifferentiableOn ℂ f (U ∩ {w | w.im < y₀}))
    (hr : ∀ w ∈ U, w.im = y₀ → (f w).im = 0) :
    DifferentiableOn ℂ (fun w => if w.im ≤ y₀ then f w else conj (f (conj w + 2 * y₀ * I))) U := by
  have key : ∀ w : ℂ, ((w - y₀ * I) / (-1)).im = y₀ - w.im := by intro w; simp [div_neg]
  have hpt : ∀ w : ℂ, (y₀ : ℂ) * I + (-1) * conj ((w - y₀ * I) / (-1)) = conj w + 2 * y₀ * I := by
    intro w; apply Complex.ext <;> simp [div_neg] <;> ring
  have h := reflection_line hU (y₀ * I) (-1) (by norm_num) (f := f)
    (by intro w hw h; rw [hpt]; exact hs w hw (by simp only [key] at h; linarith))
    (hc.mono (fun w hw => ⟨hw.1, by have := hw.2; simp only [key] at this; simp at this ⊢; linarith⟩))
    (hd.mono (fun w hw => ⟨hw.1, by have := hw.2; simp only [key] at this; simp at this ⊢; linarith⟩))
    (fun w hw h0 => hr w hw (by simp only [key] at h0; linarith))
  refine h.congr (fun w hw => ?_)
  simp only [key, hpt, sub_nonneg]

/-- The vertical line `Re w = x₀`, `f` holomorphic to its right. -/
theorem reflect_vertical_right {U : Set ℂ} (hU : IsOpen U) (x₀ : ℝ)
    (hs : ∀ w ∈ U, w.re ≤ x₀ → 2 * x₀ - conj w ∈ U) {f : ℂ → ℂ}
    (hc : ContinuousOn f (U ∩ {w | x₀ ≤ w.re}))
    (hd : DifferentiableOn ℂ f (U ∩ {w | x₀ < w.re}))
    (hr : ∀ w ∈ U, w.re = x₀ → (f w).im = 0) :
    DifferentiableOn ℂ (fun w => if x₀ ≤ w.re then f w else conj (f (2 * x₀ - conj w))) U := by
  have key : ∀ w : ℂ, ((w - x₀) / (-I)).im = w.re - x₀ := by intro w; simp [div_neg]
  have hpt : ∀ w : ℂ, (x₀ : ℂ) + (-I) * conj ((w - x₀) / (-I)) = 2 * x₀ - conj w := by
    intro w; apply Complex.ext <;> simp [div_neg] <;> ring
  have h := reflection_line hU (x₀ : ℂ) (-I) (by simp) (f := f)
    (by intro w hw h; rw [hpt]; exact hs w hw (by simp only [key] at h; linarith))
    (hc.mono (fun w hw => ⟨hw.1, by have := hw.2; simp only [key] at this; simp at this ⊢; linarith⟩))
    (hd.mono (fun w hw => ⟨hw.1, by have := hw.2; simp only [key] at this; simp at this ⊢; linarith⟩))
    (fun w hw h0 => hr w hw (by simp only [key] at h0; linarith))
  refine h.congr (fun w hw => ?_)
  simp only [key, hpt, sub_nonneg]

/-- The vertical line `Re w = x₀`, `f` holomorphic to its left. -/
theorem reflect_vertical_left {U : Set ℂ} (hU : IsOpen U) (x₀ : ℝ)
    (hs : ∀ w ∈ U, x₀ ≤ w.re → 2 * x₀ - conj w ∈ U) {f : ℂ → ℂ}
    (hc : ContinuousOn f (U ∩ {w | w.re ≤ x₀}))
    (hd : DifferentiableOn ℂ f (U ∩ {w | w.re < x₀}))
    (hr : ∀ w ∈ U, w.re = x₀ → (f w).im = 0) :
    DifferentiableOn ℂ (fun w => if w.re ≤ x₀ then f w else conj (f (2 * x₀ - conj w))) U := by
  have key : ∀ w : ℂ, ((w - x₀) / I).im = x₀ - w.re := by intro w; simp
  have hpt : ∀ w : ℂ, (x₀ : ℂ) + I * conj ((w - x₀) / I) = 2 * x₀ - conj w := by
    intro w; apply Complex.ext <;> simp <;> ring
  have h := reflection_line hU (x₀ : ℂ) I I_ne_zero (f := f)
    (by intro w hw h; rw [hpt]; exact hs w hw (by simp only [key] at h; linarith))
    (hc.mono (fun w hw => ⟨hw.1, by have := hw.2; simp only [key] at this; simp at this ⊢; linarith⟩))
    (hd.mono (fun w hw => ⟨hw.1, by have := hw.2; simp only [key] at this; simp at this ⊢; linarith⟩))
    (fun w hw h0 => hr w hw (by simp only [key] at h0; linarith))
  refine h.congr (fun w hw => ?_)
  simp only [key, hpt, sub_nonneg]

end DSS.Reflection
