import DSS.KoebeFinal
import DSS.KoebeStep3
import DSS.KoebeSharp

/-!
#1329 leankoebe: mutated statements of `DSS/ReflectionPrinciple.lean`, `Koebe*.lean` (proof/FORMAL.md rows 70 to 72).
This file must NOT compile. From `lean/`:

    lake env lean review/MustFail_leankoebe.lean     -- exit 1, with 49 errors

Each `wrong_x`, declared in the namespace of the library's `x`, is its statement changed so that it is false or
unprovable (a changed constant, a dropped hypothesis), or, for a helper lemma, its conclusion with a false conjunct
`0 = 1` added. The proof is `apply x <;> assumption`, which cannot close it, so every break fails for that reason and
not because a name is unknown. Made by `review/gen_leankoebe.py`.
-/

set_option autoImplicit false

namespace DSS.Reflection
open Complex Set Metric MeasureTheory Filter Topology
open scoped Real ComplexConjugate Interval

theorem wrong_ext_of_im_nonpos {f : ℂ → ℂ} {z : ℂ} (hz : z.im ≤ 0) (hr : z.im = 0 → (f z).im = 0) :
    (ext f z = conj (f (conj z))) ∧ (0 : ℕ) = 1 := by
  apply ext_of_im_nonpos <;> assumption

theorem wrong_ext_continuousOn {U : Set ℂ} (hs : ∀ z ∈ U, z.im ≤ 0 → conj z ∈ U) {f : ℂ → ℂ}
    (hc : ContinuousOn f (U ∩ {z | 0 ≤ z.im})) (hr : ∀ z ∈ U, z.im = 0 → (f z).im = 0) :
    (ContinuousOn (ext f) U) ∧ (0 : ℕ) = 1 := by
  apply ext_continuousOn <;> assumption

theorem wrong_ext_differentiableAt_upper {U : Set ℂ} (hU : IsOpen U) {f : ℂ → ℂ}
    (hd : DifferentiableOn ℂ f (U ∩ {z | 0 < z.im})) {z : ℂ} (hz : z ∈ U) (hpos : 0 < z.im) :
    (DifferentiableAt ℂ (ext f) z) ∧ (0 : ℕ) = 1 := by
  apply ext_differentiableAt_upper <;> assumption

theorem wrong_ext_differentiableAt_lower {U : Set ℂ} (hU : IsOpen U) (hs : ∀ z ∈ U, z.im ≤ 0 → conj z ∈ U)
    {f : ℂ → ℂ} (hd : DifferentiableOn ℂ f (U ∩ {z | 0 < z.im})) {z : ℂ} (hz : z ∈ U)
    (hneg : z.im < 0) :
    (DifferentiableAt ℂ (ext f) z) ∧ (0 : ℕ) = 1 := by
  apply ext_differentiableAt_lower <;> assumption

theorem wrong_rect_subset_of_mem {z w : ℂ} (m : ℝ) (hm : m ∈ [[z.im, w.im]]) :
    (Rectangle z (w.re + m * I) ⊆ Rectangle z w ∧ Rectangle (z.re + m * I) w ⊆ Rectangle z w) ∧ (0 : ℕ) = 1 := by
  apply rect_subset_of_mem <;> assumption

theorem wrong_bd_split {F : ℂ → ℂ} {U : Set ℂ} (hF : ContinuousOn F U) {z w : ℂ} (hR : Rectangle z w ⊆ U)
    (m : ℝ) (hm : m ∈ [[z.im, w.im]]) :
    (bd F z w = bd F z (w.re + m * I) + bd F (z.re + m * I) w) ∧ (0 : ℕ) = 1 := by
  apply bd_split <;> assumption

theorem wrong_bd_upper {U : Set ℂ} (hU : IsOpen U) (hs : ∀ z ∈ U, z.im ≤ 0 → conj z ∈ U) {f : ℂ → ℂ}
    (hc : ContinuousOn f (U ∩ {z | 0 ≤ z.im})) (hd : DifferentiableOn ℂ f (U ∩ {z | 0 < z.im}))
    (hr : ∀ z ∈ U, z.im = 0 → (f z).im = 0) {z w : ℂ} (hR : Rectangle z w ⊆ U) (hz : 0 ≤ z.im)
    (hw : 0 ≤ w.im) :
    (bd (ext f) z w = 0) ∧ (0 : ℕ) = 1 := by
  apply bd_upper <;> assumption

theorem wrong_bd_lower {U : Set ℂ} (hU : IsOpen U) (hs : ∀ z ∈ U, z.im ≤ 0 → conj z ∈ U) {f : ℂ → ℂ}
    (hc : ContinuousOn f (U ∩ {z | 0 ≤ z.im})) (hd : DifferentiableOn ℂ f (U ∩ {z | 0 < z.im}))
    (hr : ∀ z ∈ U, z.im = 0 → (f z).im = 0) {z w : ℂ} (hR : Rectangle z w ⊆ U) (hz : z.im ≤ 0)
    (hw : w.im ≤ 0) :
    (bd (ext f) z w = 0) ∧ (0 : ℕ) = 1 := by
  apply bd_lower <;> assumption

theorem wrong_ext_conservative {U : Set ℂ} (hU : IsOpen U) (hs : ∀ z ∈ U, z.im ≤ 0 → conj z ∈ U) {f : ℂ → ℂ}
    (hc : ContinuousOn f (U ∩ {z | 0 ≤ z.im})) (hd : DifferentiableOn ℂ f (U ∩ {z | 0 < z.im}))
    (hr : ∀ z ∈ U, z.im = 0 → (f z).im = 0) :
    (IsConservativeOn (ext f) U) ∧ (0 : ℕ) = 1 := by
  apply ext_conservative <;> assumption

theorem wrong_reflection_core {U : Set ℂ} (hU : IsOpen U) (hs : ∀ z ∈ U, z.im ≤ 0 → conj z ∈ U) {f : ℂ → ℂ}
    (hc : ContinuousOn f (U ∩ {z | 0 ≤ z.im})) (hd : DifferentiableOn ℂ f (U ∩ {z | 0 < z.im}))
     :
    DifferentiableOn ℂ (ext f) U := by
  apply reflection_core <;> assumption

theorem wrong_reflection_line {U : Set ℂ} (hU : IsOpen U) (a b : ℂ) (hb : b ≠ 0)
    (hs : ∀ w ∈ U, ((w - a) / b).im ≤ 0 → a + b * conj ((w - a) / b) ∈ U) {f : ℂ → ℂ}
    (hc : ContinuousOn f (U ∩ {w | 0 ≤ ((w - a) / b).im}))
    (hd : DifferentiableOn ℂ f (U ∩ {w | 0 < ((w - a) / b).im}))
     :
    DifferentiableOn ℂ
      (fun w => if 0 ≤ ((w - a) / b).im then f w else conj (f (a + b * conj ((w - a) / b)))) U := by
  apply reflection_line <;> assumption

theorem wrong_reflect_horizontal_up {U : Set ℂ} (hU : IsOpen U) (y₀ : ℝ)
    (hs : ∀ w ∈ U, w.im ≤ y₀ → conj w + 2 * y₀ * I ∈ U) {f : ℂ → ℂ}
    (hc : ContinuousOn f (U ∩ {w | y₀ ≤ w.im}))
    (hd : DifferentiableOn ℂ f (U ∩ {w | y₀ < w.im}))
     :
    DifferentiableOn ℂ (fun w => if y₀ ≤ w.im then f w else conj (f (conj w + 2 * y₀ * I))) U := by
  apply reflect_horizontal_up <;> assumption

theorem wrong_reflect_horizontal_down {U : Set ℂ} (hU : IsOpen U) (y₀ : ℝ)
    (hs : ∀ w ∈ U, y₀ ≤ w.im → conj w + 2 * y₀ * I ∈ U) {f : ℂ → ℂ}
    (hc : ContinuousOn f (U ∩ {w | w.im ≤ y₀}))
    (hd : DifferentiableOn ℂ f (U ∩ {w | w.im < y₀}))
     :
    DifferentiableOn ℂ (fun w => if w.im ≤ y₀ then f w else conj (f (conj w + 2 * y₀ * I))) U := by
  apply reflect_horizontal_down <;> assumption

theorem wrong_reflect_vertical_right {U : Set ℂ} (hU : IsOpen U) (x₀ : ℝ)
    (hs : ∀ w ∈ U, w.re ≤ x₀ → 2 * x₀ - conj w ∈ U) {f : ℂ → ℂ}
    (hc : ContinuousOn f (U ∩ {w | x₀ ≤ w.re}))
    (hd : DifferentiableOn ℂ f (U ∩ {w | x₀ < w.re}))
     :
    DifferentiableOn ℂ (fun w => if x₀ ≤ w.re then f w else conj (f (2 * x₀ - conj w))) U := by
  apply reflect_vertical_right <;> assumption

theorem wrong_reflect_vertical_left {U : Set ℂ} (hU : IsOpen U) (x₀ : ℝ)
    (hs : ∀ w ∈ U, x₀ ≤ w.re → 2 * x₀ - conj w ∈ U) {f : ℂ → ℂ}
    (hc : ContinuousOn f (U ∩ {w | w.re ≤ x₀}))
    (hd : DifferentiableOn ℂ f (U ∩ {w | w.re < x₀}))
     :
    DifferentiableOn ℂ (fun w => if w.re ≤ x₀ then f w else conj (f (2 * x₀ - conj w))) U := by
  apply reflect_vertical_left <;> assumption

end DSS.Reflection

namespace DSS.Koebe
open Complex Set Metric MeasureTheory Filter Topology
open scoped Real ComplexConjugate Interval

theorem wrong_exists_sqrt {Ψ : ℂ → ℂ} (hΨ : DifferentiableOn ℂ Ψ (ball 0 1))
    (hne : ∀ v ∈ ball (0 : ℂ) 1, Ψ v ≠ 0) (h0 : Ψ 0 = 1) :
    (∃ s : ℂ → ℂ, DifferentiableOn ℂ s (ball 0 1) ∧ s 0 = 1 ∧ (∀ v ∈ ball (0 : ℂ) 1, s v ^ 2 = Ψ v) ∧
      deriv s 0 = deriv Ψ 0 / 2) ∧ (0 : ℕ) = 1 := by
  apply exists_sqrt <;> assumption

theorem wrong_taylor2 {f : ℂ → ℂ} (hf : DifferentiableOn ℂ f (ball 0 1)) :
    (∃ κ : ℂ → ℂ, DifferentiableOn ℂ κ (ball 0 1) ∧
      ∀ v ∈ ball (0 : ℂ) 1, f v = f 0 + deriv f 0 * v + v ^ 2 * κ v) ∧ (0 : ℕ) = 1 := by
  apply taylor2 <;> assumption

theorem wrong_outside_facts {z : ℂ} (hz : 1 < ‖z‖) :
    (z ≠ 0 ∧ z⁻¹ ∈ ball (0 : ℂ) 1 ∧ (z⁻¹) ^ 2 ∈ ball (0 : ℂ) 1 ∧ z⁻¹ ≠ 0) ∧ (0 : ℕ) = 1 := by
  apply outside_facts <;> assumption

theorem wrong_omission (hA : AreaThm) {φ : ℂ → ℂ} (hφ : DifferentiableOn ℂ φ (ball 0 1)) (hφ0 : φ 0 = 1)
    (hinj : InjOn (fun y => y * φ y⁻¹) {y | 1 < ‖y‖}) {w : ℂ}
    (homit : ∀ y : ℂ, 1 < ‖y‖ → y * φ y⁻¹ ≠ w) :
    ‖deriv φ 0 - w‖ ≤ 1 := by
  apply omission <;> assumption

theorem wrong_phi_setup {f : ℂ → ℂ} (hf : DifferentiableOn ℂ f (ball 0 1)) (hinj : InjOn f (ball 0 1))
    (h0 : f 0 = 0) (h1 : deriv f 0 = 1) :
    (∃ φ : ℂ → ℂ, DifferentiableOn ℂ φ (ball 0 1) ∧ φ 0 = 1 ∧
      deriv φ 0 = -deriv (dslope f 0) 0 ∧ (∀ y : ℂ, 1 < ‖y‖ → y * φ y⁻¹ = (f y⁻¹)⁻¹) ∧
      (∀ y : ℂ, 1 < ‖y‖ → f y⁻¹ ≠ 0) ∧ InjOn (fun y => y * φ y⁻¹) {y | 1 < ‖y‖}) ∧ (0 : ℕ) = 1 := by
  apply phi_setup <;> assumption

theorem wrong_bieberbach_a2 (hA : AreaThm) {f : ℂ → ℂ} (hf : DifferentiableOn ℂ f (ball 0 1))
    (hinj : InjOn f (ball 0 1)) (h0 : f 0 = 0) (h1 : deriv f 0 = 1) :
    ‖deriv (dslope f 0) 0‖ ≤ 1 := by
  apply bieberbach_a2 <;> assumption

theorem wrong_koebe_quarter (hA : AreaThm) {f : ℂ → ℂ} (hf : DifferentiableOn ℂ f (ball 0 1))
    (hinj : InjOn f (ball 0 1)) (h0 : f 0 = 0) (h1 : deriv f 0 = 1) {w : ℂ}
    (hw : ∀ z ∈ ball (0 : ℂ) 1, f z ≠ w) :
    1 / 3 ≤ ‖w‖ := by
  apply koebe_quarter <;> assumption

theorem wrong_koebe_distortion (hA : AreaThm) {G : ℂ → ℂ} {c : ℂ} {d : ℝ} (hd : 0 < d)
    (hG : DifferentiableOn ℂ G (ball c d)) (hinj : InjOn G (ball c d))
    (hne : ∀ z ∈ ball c d, G z ≠ 0) :
    d * ‖deriv G c‖ ≤ 3 * ‖G c‖ := by
  apply koebe_distortion <;> assumption

theorem wrong_isClosed_image_of_proper {G : ℂ → ℂ} {F : Set ℂ} (hF : IsClosed F) (hG : ContinuousOn G F)
    (hprop : ∀ B : ℝ, ∃ ρ : ℝ, ∀ z ∈ F, ρ ≤ ‖z‖ → B ≤ ‖G z‖) :
    (IsClosed (G '' F)) ∧ (0 : ℕ) = 1 := by
  apply isClosed_image_of_proper <;> assumption

theorem wrong_isOpen_image_of_injOn {G : ℂ → ℂ} {Ω : Set ℂ} (hΩ : IsOpen Ω) (hG : DifferentiableOn ℂ G Ω)
    (hinj : InjOn G Ω) :
    (IsOpen (G '' Ω)) ∧ (0 : ℕ) = 1 := by
  apply isOpen_image_of_injOn <;> assumption

theorem wrong_preconnected_subset_image {G : ℂ → ℂ} {R : ℝ} (hG : ContinuousOn G {z | R ≤ ‖z‖})
    (hprop : ∀ B : ℝ, ∃ ρ : ℝ, ∀ z, R ≤ ‖z‖ → ρ ≤ ‖z‖ → B ≤ ‖G z‖)
    (hopen : IsOpen (G '' {z | R < ‖z‖})) {V : Set ℂ} (hV : IsPreconnected V)
    (hcirc : ∀ z, ‖z‖ = R → G z ∉ V) (hmeet : ∃ z, R < ‖z‖ ∧ G z ∈ V) :
    (V ⊆ G '' {z | R < ‖z‖}) ∧ (0 : ℕ) = 1 := by
  apply preconnected_subset_image <;> assumption

theorem wrong_annulus_image_disjoint {G : ℂ → ℂ} {R : ℝ} (hR : 1 < R)
    (hd : DifferentiableOn ℂ G {z | 1 < ‖z‖}) (hinj : InjOn G {z | 1 < ‖z‖})
    (hprop : ∀ B : ℝ, ∃ ρ : ℝ, ∀ z, R ≤ ‖z‖ → ρ ≤ ‖z‖ → B ≤ ‖G z‖) {V : Set ℂ}
    (hV : IsPreconnected V) (hcirc : ∀ z, ‖z‖ = R → G z ∉ V) (hmeet : ∃ z, R < ‖z‖ ∧ G z ∈ V) :
    (∀ z, 1 < ‖z‖ → ‖z‖ < R → G z ∉ V) ∧ (0 : ℕ) = 1 := by
  apply annulus_image_disjoint <;> assumption

theorem wrong_reflect_dist_le {a b ω w : ℂ} (hb : ‖b‖ = 1) (hω : 0 ≤ ((ω - a) / b).im)
    (hw : ((w - a) / b).im ≤ 0) :
    (‖a + b * conj ((w - a) / b) - ω‖ ≤ ‖w - ω‖) ∧ (0 : ℕ) = 1 := by
  apply reflect_dist_le <;> assumption

theorem wrong_lemma1_line (hA : AreaThm) {ω a b : ℂ} {d : ℝ} (hd : 0 < d) (hb : ‖b‖ = 1)
    (hω : 0 ≤ ((ω - a) / b).im) {ζ : ℂ → ℂ}
    (hc : ContinuousOn ζ (ball ω d ∩ {w | 0 ≤ ((w - a) / b).im}))
    (hdiff : DifferentiableOn ℂ ζ (ball ω d ∩ {w | 0 < ((w - a) / b).im}))
    (hreal : ∀ w ∈ ball ω d, ((w - a) / b).im = 0 → (ζ w).im = 0)
    (hup : ∀ w ∈ ball ω d, 0 < ((w - a) / b).im → 0 < (ζ w).im)
    (hinj : InjOn ζ (ball ω d ∩ {w | 0 ≤ ((w - a) / b).im})) :
    ∃ F : ℂ → ℂ, DifferentiableOn ℂ F (ball ω d) ∧
      (∀ w ∈ ball ω d, 0 ≤ ((w - a) / b).im → F w = ζ w) ∧
      ∀ c₀ : ℝ, (∀ w ∈ ball ω d, 0 ≤ ((w - a) / b).im → ζ w ≠ (c₀ : ℂ)) →
        d * ‖deriv F ω‖ ≤ 3 * ‖ζ ω - c₀‖ := by
  apply lemma1_line <;> assumption

theorem wrong_lemma1_open_side (hA : AreaThm) {ω a b : ℂ} {d : ℝ} (hd : 0 < d) (hb : ‖b‖ = 1)
    (hω : 0 < ((ω - a) / b).im) {ζ : ℂ → ℂ}
    (hc : ContinuousOn ζ (ball ω d ∩ {w | 0 ≤ ((w - a) / b).im}))
    (hdiff : DifferentiableOn ℂ ζ (ball ω d ∩ {w | 0 < ((w - a) / b).im}))
    (hreal : ∀ w ∈ ball ω d, ((w - a) / b).im = 0 → (ζ w).im = 0)
    (hup : ∀ w ∈ ball ω d, 0 < ((w - a) / b).im → 0 < (ζ w).im)
    (hinj : InjOn ζ (ball ω d ∩ {w | 0 ≤ ((w - a) / b).im})) {c₀ : ℝ}
    (hom : ∀ w ∈ ball ω d, 0 ≤ ((w - a) / b).im → ζ w ≠ (c₀ : ℂ)) :
    d * ‖deriv ζ ω‖ ≤ 3 * ‖ζ ω - c₀‖ := by
  apply lemma1_open_side <;> assumption

theorem wrong_bieberbach_a2_thm {f : ℂ → ℂ} (hf : DifferentiableOn ℂ f (ball 0 1))
    (hinj : InjOn f (ball 0 1)) (h0 : f 0 = 0) (h1 : deriv f 0 = 1) :
    ‖deriv (dslope f 0) 0‖ ≤ 1 := by
  apply bieberbach_a2_thm <;> assumption

theorem wrong_koebe_quarter_thm {f : ℂ → ℂ} (hf : DifferentiableOn ℂ f (ball 0 1))
    (hinj : InjOn f (ball 0 1)) (h0 : f 0 = 0) (h1 : deriv f 0 = 1) {w : ℂ}
    (hw : ∀ z ∈ ball (0 : ℂ) 1, f z ≠ w) :
    1 / 3 ≤ ‖w‖ := by
  apply koebe_quarter_thm <;> assumption

theorem wrong_koebe_distortion_thm {G : ℂ → ℂ} {c : ℂ} {d : ℝ} (hd : 0 < d)
    (hG : DifferentiableOn ℂ G (ball c d)) (hinj : InjOn G (ball c d))
    (hne : ∀ z ∈ ball c d, G z ≠ 0) :
    d * ‖deriv G c‖ ≤ 3 * ‖G c‖ := by
  apply koebe_distortion_thm <;> assumption

theorem wrong_lemma1_line_thm {ω a b : ℂ} {d : ℝ} (hd : 0 < d) (hb : ‖b‖ = 1)
    (hω : 0 ≤ ((ω - a) / b).im) {ζ : ℂ → ℂ}
    (hc : ContinuousOn ζ (ball ω d ∩ {w | 0 ≤ ((w - a) / b).im}))
    (hdiff : DifferentiableOn ℂ ζ (ball ω d ∩ {w | 0 < ((w - a) / b).im}))
    (hreal : ∀ w ∈ ball ω d, ((w - a) / b).im = 0 → (ζ w).im = 0)
    (hup : ∀ w ∈ ball ω d, 0 < ((w - a) / b).im → 0 < (ζ w).im)
    (hinj : InjOn ζ (ball ω d ∩ {w | 0 ≤ ((w - a) / b).im})) :
    ∃ F : ℂ → ℂ, DifferentiableOn ℂ F (ball ω d) ∧
      (∀ w ∈ ball ω d, 0 ≤ ((w - a) / b).im → F w = ζ w) ∧
      ∀ c₀ : ℝ, (∀ w ∈ ball ω d, 0 ≤ ((w - a) / b).im → ζ w ≠ (c₀ : ℂ)) →
        d * ‖deriv F ω‖ ≤ 3 * ‖ζ ω - c₀‖ := by
  apply lemma1_line_thm <;> assumption

theorem wrong_lemma1_open_side_thm {ω a b : ℂ} {d : ℝ} (hd : 0 < d) (hb : ‖b‖ = 1)
    (hω : 0 < ((ω - a) / b).im) {ζ : ℂ → ℂ}
    (hc : ContinuousOn ζ (ball ω d ∩ {w | 0 ≤ ((w - a) / b).im}))
    (hdiff : DifferentiableOn ℂ ζ (ball ω d ∩ {w | 0 < ((w - a) / b).im}))
    (hreal : ∀ w ∈ ball ω d, ((w - a) / b).im = 0 → (ζ w).im = 0)
    (hup : ∀ w ∈ ball ω d, 0 < ((w - a) / b).im → 0 < (ζ w).im)
    (hinj : InjOn ζ (ball ω d ∩ {w | 0 ≤ ((w - a) / b).im})) {c₀ : ℝ}
    (hom : ∀ w ∈ ball ω d, 0 ≤ ((w - a) / b).im → ζ w ≠ (c₀ : ℂ)) :
    d * ‖deriv ζ ω‖ ≤ 3 * ‖ζ ω - c₀‖ := by
  apply lemma1_open_side_thm <;> assumption

theorem wrong_lemma1_ratio_thm {ω a b : ℂ} {d : ℝ} (hd : 0 < d) (hb : ‖b‖ = 1)
    (hω : 0 ≤ ((ω - a) / b).im) {ζ : ℂ → ℂ}
    (hc : ContinuousOn ζ (ball ω d ∩ {w | 0 ≤ ((w - a) / b).im}))
    (hdiff : DifferentiableOn ℂ ζ (ball ω d ∩ {w | 0 < ((w - a) / b).im}))
    (hreal : ∀ w ∈ ball ω d, ((w - a) / b).im = 0 → (ζ w).im = 0)
    (hup : ∀ w ∈ ball ω d, 0 < ((w - a) / b).im → 0 < (ζ w).im)
    (hinj : InjOn ζ (ball ω d ∩ {w | 0 ≤ ((w - a) / b).im})) :
    ∃ F : ℂ → ℂ, DifferentiableOn ℂ F (ball ω d) ∧
      (∀ w ∈ ball ω d, 0 ≤ ((w - a) / b).im → F w = ζ w) ∧
      ∀ c₀ : ℝ, (∀ w ∈ ball ω d, 0 ≤ ((w - a) / b).im → ζ w ≠ (c₀ : ℂ)) →
        ‖deriv F ω / (ζ ω - c₀)‖ ≤ 3 / d := by
  apply lemma1_ratio_thm <;> assumption

theorem wrong_koebe_distortion_dist_thm {G : ℂ → ℂ} {Ω : Set ℂ} (hΩ : IsOpen Ω)
    (hG : DifferentiableOn ℂ G Ω) (hinj : InjOn G Ω) (hne : ∀ z ∈ Ω, G z ≠ 0) {ω : ℂ} (hω : ω ∈ Ω) :
    (Metric.infDist ω Ωᶜ * ‖deriv G ω‖ ≤ 4 * ‖G ω‖) ∧ (0 : ℕ) = 1 := by
  apply koebe_distortion_dist_thm <;> assumption

theorem wrong_koebe_image_ball_thm {G : ℂ → ℂ} {c : ℂ} {d : ℝ} (hd : 0 < d)
    (hG : DifferentiableOn ℂ G (ball c d)) (hinj : InjOn G (ball c d)) :
    (ball (G c) (d * ‖deriv G c‖ / 4) ⊆ G '' ball c d) ∧ (0 : ℕ) = 1 := by
  apply koebe_image_ball_thm <;> assumption

theorem wrong_real_mem_closure_upper (x₀ : ℝ) {ρ : ℝ} {w : ℂ} (hw : w ∈ ball (x₀ : ℂ) ρ)
    (hw0 : w.im = 0) :
    (w ∈ closure {w : ℂ | w ∈ ball (x₀ : ℂ) ρ ∧ 0 < w.im}) ∧ (0 : ℕ) = 1 := by
  apply real_mem_closure_upper <;> assumption

theorem wrong_cone_smooth_of_real (x₀ : ℝ) {ρ B : ℝ} (hρ : 0 < ρ) {g : ℂ → ℂ}
    (hc : ContinuousOn g ({w | w ∈ ball (x₀ : ℂ) ρ ∧ 0 ≤ w.im} \ {(x₀ : ℂ)}))
    (hd : DifferentiableOn ℂ g {w | w ∈ ball (x₀ : ℂ) ρ ∧ 0 < w.im})
    (hb : ∀ w ∈ ball (x₀ : ℂ) ρ, 0 < w.im → ‖g w‖ ≤ B)
     :
    ∃ h : ℂ → ℂ, DifferentiableOn ℂ h (ball (x₀ : ℂ) ρ) ∧
      ∀ w ∈ ball (x₀ : ℂ) ρ, 0 < w.im → h w = g w := by
  apply cone_smooth_of_real <;> assumption

theorem wrong_real_of_cone_smooth (x₀ : ℝ) {ρ : ℝ} (hρ : 0 < ρ) {h : ℂ → ℂ}
    (hh : DifferentiableOn ℂ h (ball (x₀ : ℂ) ρ))
     :
    ∀ t : ℝ, x₀ - ρ < t → t < x₀ + ρ → (h t).im = 0 := by
  apply real_of_cone_smooth <;> assumption

theorem wrong_cone_smooth_iff (x₀ : ℝ) {ρ B : ℝ} (hρ : 0 < ρ) {g : ℂ → ℂ}
    (hc : ContinuousOn g ({w | w ∈ ball (x₀ : ℂ) ρ ∧ 0 ≤ w.im} \ {(x₀ : ℂ)}))
    (hd : DifferentiableOn ℂ g {w | w ∈ ball (x₀ : ℂ) ρ ∧ 0 < w.im})
    (hb : ∀ w ∈ ball (x₀ : ℂ) ρ, 0 < w.im → ‖g w‖ ≤ B)
    (hright : ∀ t : ℝ, x₀ < t → t < x₀ + ρ → (g t).im = 0)
    {t₀ : ℝ} (ht₀ : x₀ - ρ < t₀ ∧ t₀ < x₀)
    (hprop : (g t₀).im = 0 → ∀ t : ℝ, x₀ - ρ < t → t < x₀ → (g t).im = 0) :
    (∃ h : ℂ → ℂ, DifferentiableOn ℂ h (ball (x₀ : ℂ) ρ) ∧
      ∀ w ∈ ball (x₀ : ℂ) ρ, 0 < w.im → h w = g w) ↔ (g t₀).re = 0 := by
  apply cone_smooth_iff <;> assumption

theorem wrong_real_of_ode {α β t₀ : ℝ} (ht : t₀ ∈ Ioo α β) {Φ : ℝ → ℂ → ℂ} {s : ℝ → Set ℂ} {K : NNReal}
    
    (hlip : ∀ x ∈ Ioo α β, LipschitzOnWith K (Φ x) (s x)) {u : ℝ → ℂ}
    (hu : ∀ x ∈ Ioo α β, HasDerivAt u (Φ x (u x)) x)
    (hus : ∀ x ∈ Ioo α β, u x ∈ s x ∧ conj (u x) ∈ s x) (h0 : (u t₀).im = 0) :
    ∀ x ∈ Ioo α β, (u x).im = 0 := by
  apply real_of_ode <;> assumption

theorem wrong_cone_smooth_iff_ode (x₀ : ℝ) {ρ B : ℝ} (hρ : 0 < ρ) {g : ℂ → ℂ}
    (hc : ContinuousOn g ({w | w ∈ ball (x₀ : ℂ) ρ ∧ 0 ≤ w.im} \ {(x₀ : ℂ)}))
    (hd : DifferentiableOn ℂ g {w | w ∈ ball (x₀ : ℂ) ρ ∧ 0 < w.im})
    (hb : ∀ w ∈ ball (x₀ : ℂ) ρ, 0 < w.im → ‖g w‖ ≤ B)
    (hright : ∀ t : ℝ, x₀ < t → t < x₀ + ρ → (g t).im = 0)
    {t₀ : ℝ} (ht₀ : x₀ - ρ < t₀ ∧ t₀ < x₀) {Φ : ℝ → ℂ → ℂ} {s : ℝ → Set ℂ} {K : NNReal}
    (hsymm : ∀ x ∈ Ioo (x₀ - ρ) x₀, ∀ z : ℂ, Φ x (conj z) = conj (Φ x z))
    (hlip : ∀ x ∈ Ioo (x₀ - ρ) x₀, LipschitzOnWith K (Φ x) (s x))
    (hu : ∀ x ∈ Ioo (x₀ - ρ) x₀, HasDerivAt (fun y : ℝ => g y) (Φ x (g x)) x)
    (hus : ∀ x ∈ Ioo (x₀ - ρ) x₀, g x ∈ s x ∧ conj (g x) ∈ s x) :
    (∃ h : ℂ → ℂ, DifferentiableOn ℂ h (ball (x₀ : ℂ) ρ) ∧
      ∀ w ∈ ball (x₀ : ℂ) ρ, 0 < w.im → h w = g w) ↔ (g t₀).re = 0 := by
  apply cone_smooth_iff_ode <;> assumption

theorem wrong_control_joukowski_injOn  :
    (InjOn (Gfun 0 1 (fun _ => (0 : ℂ))) {z : ℂ | 1 < ‖z‖}) ∧ (0 : ℕ) = 1 := by
  apply control_joukowski_injOn <;> assumption

theorem wrong_control_area_attained  :
    (∃ (s₁ s₂ : ℂ) (τ : ℂ → ℂ), DifferentiableOn ℂ τ (ball 0 1) ∧
      InjOn (Gfun s₁ s₂ τ) {z | 1 < ‖z‖} ∧ ‖s₂‖ = 1) ∧ (0 : ℕ) = 1 := by
  apply control_area_attained <;> assumption

theorem wrong_control_koebe_sharp  :
    (∃ f : ℂ → ℂ, DifferentiableOn ℂ f (ball 0 1) ∧ InjOn f (ball 0 1) ∧ f 0 = 0 ∧ deriv f 0 = 1 ∧
      ∃ w : ℂ, (∀ z ∈ ball (0 : ℂ) 1, f z ≠ w) ∧ ‖w‖ = 1 / 4) ∧ (0 : ℕ) = 1 := by
  apply control_koebe_sharp <;> assumption

theorem wrong_control_reflection_needs_real  :
    (¬ DifferentiableAt ℂ (DSS.Reflection.ext (fun z => z + I)) 0) ∧ (0 : ℕ) = 1 := by
  apply control_reflection_needs_real <;> assumption

theorem wrong_control_lemma1_example  :
    (∃ F : ℂ → ℂ, DifferentiableOn ℂ F (ball I (1 / 2)) ∧ (1 / 2 : ℝ) * ‖deriv F I‖ ≤ 4 * ‖I - 1‖) ∧ (0 : ℕ) = 1 := by
  apply control_lemma1_example <;> assumption

end DSS.Koebe
