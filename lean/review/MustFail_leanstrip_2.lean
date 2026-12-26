import DSS.StripLemma1
import DSS.StripStep2b
import DSS.StripCone

/-!
#1329 leanstrip: mutated statements of `DSS/StripBoundary.lean` (proof/FORMAL.md rows 79 to 81).
This file must NOT compile. From `lean/`:

    lake env lean review/MustFail_leanstrip_2.lean     -- exit 1, with 42 errors

Each `wrong_x`, declared in the namespace of the library's `x`, is its statement changed so that it is false or
unprovable (a changed constant, a dropped hypothesis), or, for a helper lemma, its conclusion with a false conjunct
`0 = 1` added. The proof is `apply x <;> assumption`, which cannot close it, so every break fails for that reason and
not because a name is unknown. Made by `review/gen_leanstrip.py`.
-/

set_option autoImplicit false

namespace DSS.Strip
open Real Set Filter Topology Metric MeasureTheory BoundedContinuousFunction
open DSS.EchoFreeContract (bfun)

theorem wrong_log_continuousWithinAt (z : ℂ) (hz : z ≠ 0) :
    (ContinuousWithinAt Complex.log {w : ℂ | 0 ≤ w.im} z) ∧ (0 : ℕ) = 1 := by
  apply log_continuousWithinAt <;> assumption

theorem wrong_omegaML_continuousOn (M L : ℝ) :
    (ContinuousOn (omegaML M L) (Hbar M L)) ∧ (0 : ℕ) = 1 := by
  apply omegaML_continuousOn <;> assumption

theorem wrong_omegaML_re_general (M L : ℝ) (ζ : ℂ) :
    ((omegaML M L ζ).re = (M + L) * Real.log ‖ζ + ((L / M : ℝ) : ℂ)‖ - M * Real.log ‖ζ‖
      - (M + L) * Real.log (1 + L / M)) ∧ (0 : ℕ) = 1 := by
  apply omegaML_re_general <;> assumption

theorem wrong_omegaML_re_real (M L x : ℝ) :
    ((omegaML M L (x : ℂ)).re = Fre M L x) ∧ (0 : ℕ) = 1 := by
  apply omegaML_re_real <;> assumption

theorem wrong_omegaML_im_real (M L x : ℝ) :
    ((omegaML M L (x : ℂ)).im
      = (M + L) * Complex.arg ((x + L / M : ℝ) : ℂ) - M * Complex.arg (x : ℂ)) ∧ (0 : ℕ) = 1 := by
  apply omegaML_im_real <;> assumption

theorem wrong_omegaML_im_top (M L x : ℝ) (hM : 0 < M) (hL : 0 < L) (hx : x < -(L / M)) :
    (omegaML M L (x : ℂ)).im = M * π := by
  apply omegaML_im_top <;> assumption

theorem wrong_omegaML_im_bot (M L x : ℝ) (hx : -(L / M) < x) (hx0 : x < 0) :
    (omegaML M L (x : ℂ)).im = -(L * π) := by
  apply omegaML_im_bot <;> assumption

theorem wrong_omegaML_im_slit (M L x : ℝ) (hM : 0 < M) (hL : 0 < L) (hx : 0 ≤ x) :
    (omegaML M L (x : ℂ)).im = 1 := by
  apply omegaML_im_slit <;> assumption

theorem wrong_Fre_hasDerivAt (M L x : ℝ) (hM : 0 < M) (hx : x ≠ 0) (hxk : x + L / M ≠ 0) :
    (HasDerivAt (Fre M L) (L * (x - 1) / (x * (x + L / M))) x) ∧ (0 : ℕ) = 1 := by
  apply Fre_hasDerivAt <;> assumption

theorem wrong_Fre_continuousAt (M L x : ℝ) (hM : 0 < M) (hx : x ≠ 0) (hxk : x + L / M ≠ 0) :
    (ContinuousAt (Fre M L) x) ∧ (0 : ℕ) = 1 := by
  apply Fre_continuousAt <;> assumption

theorem wrong_Fre_one (M L : ℝ) :
    Fre M L 1 = 1 := by
  apply Fre_one <;> assumption

theorem wrong_Fre_strictMonoOn_Ici (M L : ℝ) (hM : 0 < M) (hL : 0 < L) :
    (StrictMonoOn (Fre M L) (Ici 1)) ∧ (0 : ℕ) = 1 := by
  apply Fre_strictMonoOn_Ici <;> assumption

theorem wrong_Fre_strictAntiOn_Ioc (M L : ℝ) (hM : 0 < M) (hL : 0 < L) :
    (StrictAntiOn (Fre M L) (Ioc 0 1)) ∧ (0 : ℕ) = 1 := by
  apply Fre_strictAntiOn_Ioc <;> assumption

theorem wrong_Fre_strictAntiOn_Iio (M L : ℝ) (hM : 0 < M) (hL : 0 < L) :
    (StrictAntiOn (Fre M L) (Iio (-(L / M)))) ∧ (0 : ℕ) = 1 := by
  apply Fre_strictAntiOn_Iio <;> assumption

theorem wrong_Fre_strictMonoOn_Ioo (M L : ℝ) (hM : 0 < M) (hL : 0 < L) :
    (StrictMonoOn (Fre M L) (Ioo (-(L / M)) 0)) ∧ (0 : ℕ) = 1 := by
  apply Fre_strictMonoOn_Ioo <;> assumption

theorem wrong_Fre_nonneg (M L x : ℝ) (hM : 0 < M) (hL : 0 < L) (hx : 0 < x) :
    0 < Fre M L x := by
  apply Fre_nonneg <;> assumption

theorem wrong_real_value_not_in_strip (M L : ℝ) (hM : 0 < M) (hL : 0 < L) (Q : Set ℝ) (hQ : Q ⊆ Ioi 0) {y : ℝ}
    (hy : y ∈ Iio (-(L / M)) ∪ Ioo (-(L / M)) 0 ∪ Q) :
    (omegaML M L (y : ℂ) ∉ stripSet M L) ∧ (0 : ℕ) = 1 := by
  apply real_value_not_in_strip <;> assumption

theorem wrong_real_inj (M L : ℝ) (hM : 0 < M) (hL : 0 < L) (Q : Set ℝ) (hQ : Q ⊆ Ioi 0)
    (hQi : InjOn (Fre M L) Q) {x y : ℝ} (hx : x ∈ Iio (-(L / M)) ∪ Ioo (-(L / M)) 0 ∪ Q)
    (hy : y ∈ Iio (-(L / M)) ∪ Ioo (-(L / M)) 0 ∪ Q)
    (h : omegaML M L (x : ℂ) = omegaML M L (y : ℂ)) :
    (x = y) ∧ (0 : ℕ) = 1 := by
  apply real_inj <;> assumption

theorem wrong_omegaML_injOn_Dset (M L : ℝ) (hM : 0 < M) (hL : 0 < L) (Q : Set ℝ) (hQ : Q ⊆ Ioi 0)
    (hQi : InjOn (Fre M L) Q) :
    (InjOn (omegaML M L) (Dset M L Q)) ∧ (0 : ℕ) = 1 := by
  apply omegaML_injOn_Dset <;> assumption

theorem wrong_omegaML_preimage_bound (M L R0 : ℝ) (hM : 0 < M) (hL : 0 < L) :
    ∃ ε R : ℝ, 0 < ε ∧ ε ≤ R ∧ ∀ ζ : ℂ, ζ ≠ 0 → ζ + ((L / M : ℝ) : ℂ) ≠ 0 →
      ‖omegaML M L ζ‖ ≤ R0 →
      ε ≤ ‖ζ‖ ∧ ε ≤ ‖ζ + ((L / M : ℝ) : ℂ)‖ ∧ ‖ζ‖ ≤ ε := by
  apply omegaML_preimage_bound <;> assumption

theorem wrong_omegaML_im_sign (M L x : ℝ) (hM : 0 < M) (hL : 0 < L) (hx0 : 0 < x) (hx1 : x ≠ 1) :
    (∃ r : ℝ, 0 < r ∧ ∀ ζ : ℂ, 0 < ζ.im → ‖ζ - x‖ < r →
      ((x < 1 → (omegaML M L ζ).im < 0) ∧ (1 < x → 0 < (omegaML M L ζ).im))) ∧ (0 : ℕ) = 1 := by
  apply omegaML_im_sign <;> assumption

theorem wrong_upper_mem_Hbar (M L : ℝ) (hM : 0 < M) (hL : 0 < L) {ζ : ℂ} (hζ : 0 < ζ.im) :
    (ζ ∈ Hbar M L) ∧ (0 : ℕ) = 1 := by
  apply upper_mem_Hbar <;> assumption

theorem wrong_omegaML_compact_preimage (M L R0 : ℝ) (hM : 0 < M) (hL : 0 < L) :
    (∃ A : Set ℂ, IsCompact A ∧ A ⊆ Hbar M L ∧
      ∀ ζ ∈ Hbar M L, ‖omegaML M L ζ‖ ≤ R0 → ζ ∈ A) ∧ (0 : ℕ) = 1 := by
  apply omegaML_compact_preimage <;> assumption

theorem wrong_inv_continuousOn (M L : ℝ) (hM : 0 < M) (hL : 0 < L) (D Y : Set ℂ) (hD : D ⊆ Hbar M L)
    (hinj : InjOn (omegaML M L) D) (hY : ∀ w ∈ Y, ∃ ζ ∈ D, omegaML M L ζ = w)
    (hcl : ∀ ζ ∈ Hbar M L, omegaML M L ζ ∈ Y → ζ ∈ closure (D ∩ omegaML M L ⁻¹' Y) → ζ ∈ D) :
    (ContinuousOn (Function.invFunOn (omegaML M L) D) Y) ∧ (0 : ℕ) = 1 := by
  apply inv_continuousOn <;> assumption

theorem wrong_exists_boundary_preimage (M L : ℝ) (hM : 0 < M) (hL : 0 < L) (Z : ℂ → ℂ)
    (hZ : ∀ w ∈ stripSet M L, 0 < (Z w).im ∧ omegaML M L (Z w) = w) (w : ℂ) (wk : ℕ → ℂ)
    (hwk : ∀ k, wk k ∈ stripSet M L) (hlim : Tendsto wk atTop (𝓝 w)) :
    (∃ ζs ∈ Hbar M L, omegaML M L ζs = w ∧ ∀ ρ : ℝ, 0 < ρ → ∃ k, ‖Z (wk k) - ζs‖ < ρ) ∧ (0 : ℕ) = 1 := by
  apply exists_boundary_preimage <;> assumption

theorem wrong_approach_tendsto (w : ℂ) (σ C : ℝ) :
    (Tendsto (approach w σ C) atTop (𝓝 w)) ∧ (0 : ℕ) = 1 := by
  apply approach_tendsto <;> assumption

theorem wrong_approach_im (w : ℂ) (σ C : ℝ) (k : ℕ) :
    ((approach w σ C k).im = w.im + σ * (C / ((k + 1 : ℕ) : ℝ))) ∧ (0 : ℕ) = 1 := by
  apply approach_im <;> assumption

theorem wrong_approach_pos (C : ℝ) (hC : 0 < C) (k : ℕ) :
    (0 < C / ((k + 1 : ℕ) : ℝ)) ∧ (0 : ℕ) = 1 := by
  apply approach_pos <;> assumption

theorem wrong_approach_le (C : ℝ) (hC : 0 < C) (k : ℕ) :
    (C / ((k + 1 : ℕ) : ℝ) ≤ C) ∧ (0 : ℕ) = 1 := by
  apply approach_le <;> assumption

theorem wrong_real_classify (M L : ℝ) {ζ : ℂ} (hζ : ζ ∈ Hbar M L) (him : ζ.im = 0) :
    (∃ x : ℝ, ζ = (x : ℂ) ∧ (x < -(L / M) ∨ (-(L / M) < x ∧ x < 0) ∨ 0 < x)) ∧ (0 : ℕ) = 1 := by
  apply real_classify <;> assumption

theorem wrong_top_preimage (M L : ℝ) (hM : 0 < M) (hL : 0 < L) (Z : ℂ → ℂ)
    (hZ : ∀ w ∈ stripSet M L, 0 < (Z w).im ∧ omegaML M L (Z w) = w) {w : ℂ} (hw : w.im = L * π) :
    (∃ x : ℝ, x < -(L / M) ∧ omegaML M L (x : ℂ) = w) ∧ (0 : ℕ) = 1 := by
  apply top_preimage <;> assumption

theorem wrong_bot_preimage (M L : ℝ) (hM : 0 < M) (hL : 0 < L) (Z : ℂ → ℂ)
    (hZ : ∀ w ∈ stripSet M L, 0 < (Z w).im ∧ omegaML M L (Z w) = w) {w : ℂ} (hw : w.im = -(M * π)) :
    (∃ x : ℝ, -(L / M) < x ∧ x < 0 ∧ omegaML M L (x : ℂ) = w) ∧ (0 : ℕ) = 1 := by
  apply bot_preimage <;> assumption

theorem wrong_slit_up_preimage (M L : ℝ) (hM : 0 < M) (hL : 0 < L) (Z : ℂ → ℂ)
    (hZ : ∀ w ∈ stripSet M L, 0 < (Z w).im ∧ omegaML M L (Z w) = w) {w : ℂ} (hw : w.im = 0)
    (hx : 0 < w.re) :
    (∃ x : ℝ, 1 ≤ x ∧ omegaML M L (x : ℂ) = w) ∧ (0 : ℕ) = 1 := by
  apply slit_up_preimage <;> assumption

theorem wrong_slit_down_preimage (M L : ℝ) (hM : 0 < M) (hL : 0 < L) (Z : ℂ → ℂ)
    (hZ : ∀ w ∈ stripSet M L, 0 < (Z w).im ∧ omegaML M L (Z w) = w) {w : ℂ} (hw : w.im = 0)
    (hx : 0 < w.re) :
    (∃ x : ℝ, 0 < x ∧ x ≤ 1 ∧ omegaML M L (x : ℂ) = w) ∧ (0 : ℕ) = 1 := by
  apply slit_down_preimage <;> assumption

theorem wrong_Dset_subset_Hbar (M L : ℝ) (hM : 0 < M) (hL : 0 < L) (Q : Set ℝ) (hQ : Q ⊆ Ioi 0) :
    (Dset M L Q ⊆ Hbar M L) ∧ (0 : ℕ) = 1 := by
  apply Dset_subset_Hbar <;> assumption

theorem wrong_inv_package (M L : ℝ) (hM : 0 < M) (hL : 0 < L) (Q : Set ℝ) (hQ : Q ⊆ Ioi 0)
    (hQi : InjOn (Fre M L) Q) (Y : Set ℂ)
    (hY : ∀ w ∈ Y, ∃ ζ ∈ Dset M L Q, omegaML M L ζ = w)
    (hcl : ∀ ζ ∈ Hbar M L, omegaML M L ζ ∈ Y → ζ ∈ closure (Dset M L Q ∩ omegaML M L ⁻¹' Y) →
      ζ ∈ Dset M L Q) :
    (ContinuousOn (Function.invFunOn (omegaML M L) (Dset M L Q)) Y ∧
    (∀ w ∈ Y, Function.invFunOn (omegaML M L) (Dset M L Q) w ∈ Hbar M L ∧
      omegaML M L (Function.invFunOn (omegaML M L) (Dset M L Q) w) = w ∧
      (w ∈ stripSet M L → 0 < (Function.invFunOn (omegaML M L) (Dset M L Q) w).im) ∧
      (w ∉ stripSet M L → (Function.invFunOn (omegaML M L) (Dset M L Q) w).im = 0) ∧
      Function.invFunOn (omegaML M L) (Dset M L Q) w ∈ Dset M L Q) ∧
    DifferentiableOn ℂ (Function.invFunOn (omegaML M L) (Dset M L Q)) (stripSet M L ∩ Y)) ∧ (0 : ℕ) = 1 := by
  apply inv_package <;> assumption

theorem wrong_not_mem_strip (M L : ℝ) {w : ℂ} (hw : w ∉ stripSet M L) :
    (w.im ≤ -(M * π) ∨ L * π ≤ w.im ∨ (w.im = 0 ∧ 0 ≤ w.re)) ∧ (0 : ℕ) = 1 := by
  apply not_mem_strip <;> assumption

theorem wrong_Zup_package (M L : ℝ) (hM : 0 < M) (hL : 0 < L) :
    (ContinuousOn (Zup M L) (Yup L) ∧
    (∀ w ∈ Yup L, Zup M L w ∈ Hbar M L ∧ omegaML M L (Zup M L w) = w ∧
      (w ∈ stripSet M L → 0 < (Zup M L w).im) ∧ (w ∉ stripSet M L → (Zup M L w).im = 0) ∧
      Zup M L w ∈ Dset M L (Ici 1)) ∧
    DifferentiableOn ℂ (Zup M L) (stripSet M L ∩ Yup L)) ∧ (0 : ℕ) = 1 := by
  apply Zup_package <;> assumption

theorem wrong_Zlo_package (M L : ℝ) (hM : 0 < M) (hL : 0 < L) :
    (ContinuousOn (Zlo M L) (Ylo M) ∧
    (∀ w ∈ Ylo M, Zlo M L w ∈ Hbar M L ∧ omegaML M L (Zlo M L w) = w ∧
      (w ∈ stripSet M L → 0 < (Zlo M L w).im) ∧ (w ∉ stripSet M L → (Zlo M L w).im = 0) ∧
      Zlo M L w ∈ Dset M L (Ioc 0 1)) ∧
    DifferentiableOn ℂ (Zlo M L) (stripSet M L ∩ Ylo M)) ∧ (0 : ℕ) = 1 := by
  apply Zlo_package <;> assumption

theorem wrong_Zst_package (M L : ℝ) (hM : 0 < M) (hL : 0 < L) :
    (ContinuousOn (Zst M L) (Yst M L) ∧
    (∀ w ∈ Yst M L, Zst M L w ∈ Hbar M L ∧ omegaML M L (Zst M L w) = w ∧
      (w ∈ stripSet M L → 0 < (Zst M L w).im) ∧ (w ∉ stripSet M L → (Zst M L w).im = 0) ∧
      Zst M L w ∈ Dset M L (∅)) ∧
    DifferentiableOn ℂ (Zst M L) (stripSet M L ∩ Yst M L)) ∧ (0 : ℕ) = 1 := by
  apply Zst_package <;> assumption

theorem wrong_Z_injOn (M L : ℝ) (hM : 0 < M) (hL : 0 < L) :
    (InjOn (Zup M L) (Yup L) ∧ InjOn (Zlo M L) (Ylo M) ∧ InjOn (Zst M L) (Yst M L)) ∧ (0 : ℕ) = 1 := by
  apply Z_injOn <;> assumption

theorem wrong_boundary_values (M L : ℝ) (hM : 0 < M) (hL : 0 < L) :
    ((∀ w ∈ Yst M L, w.im = L * π → ∃ x : ℝ, x < -(L / M) ∧ Zst M L w = (x : ℂ)) ∧
    (∀ w ∈ Yst M L, w.im = -(M * π) → ∃ x : ℝ, -(L / M) < x ∧ x < 0 ∧ Zst M L w = (x : ℂ)) ∧
    (∀ w ∈ Yup L, w.im = 0 → 0 ≤ w.re → ∃ x : ℝ, 1 ≤ x ∧ Zup M L w = (x : ℂ)) ∧
    (∀ w ∈ Ylo M, w.im = 0 → 0 ≤ w.re → ∃ x : ℝ, 0 < x ∧ x ≤ 1 ∧ Zlo M L w = (x : ℂ))) ∧ (0 : ℕ) = 1 := by
  apply boundary_values <;> assumption

end DSS.Strip
