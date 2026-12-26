import DSS.StripBoundary
import DSS.KoebeStep3

/-!
# Step 3 of Theorem A: the half disc at the cone (#1329, leanstrip)

`ζ = −κ` is the cone, `Re ω → −∞` there.  Let `E` be a function of `ω` on the left part `Σ_X = {Re ω ≤ −X, −Mπ ≤ Im ω ≤ Lπ}`
of the closed strip (it does not contain the tip), continuous, holomorphic inside, bounded by `B`, real on the bottom
line `Im ω = −Mπ`: the center's solution `f_c` of the note's step 2 near the cone.  Then `g(ζ) = E(ω(ζ))` on the half disc
`B(−κ, ρ) ∩ {Im ζ ≥ 0}`, `ρ ≤ coneRadius M L (X + 1)`, has the four properties that `cone_smooth_of_real`,
`cone_smooth_iff` and `cone_smooth_iff_ode` (`DSS/KoebeStep3.lean`) ask of it: `cone_transport`.  `step3_link` is
`cone_smooth_iff_ode` for that `g`.

What stays a hypothesis: `E` itself near the cone (it lies in the diagonal part of Ω_c, which `StripStep2b.lean` does not
reach), and the ODE data of `cone_smooth_iff_ode` (`Φ`, the Lipschitz set `s`, that `g` solves the ODE on the top line).
-/

set_option autoImplicit false

namespace DSS.Strip

open Real Set Metric Filter Topology

/-- A radius below which `Re ω(ζ) ≤ −X` on `B(−κ, ρ)`. -/
noncomputable def coneRadius (M L X : ℝ) : ℝ :=
  min ((L / M) / 2) (Real.exp ((-X + M * Real.log ((L / M) / 2) + (M + L) * Real.log (1 + L / M)) / (M + L)))

theorem coneRadius_pos (M L X : ℝ) (hM : 0 < M) (hL : 0 < L) : 0 < coneRadius M L X :=
  lt_min (by have := div_pos hL hM; positivity) (Real.exp_pos _)

theorem cone_re_le (M L X : ℝ) (hM : 0 < M) (hL : 0 < L) {ρ : ℝ} (hρ0 : 0 < ρ)
    (hρ : ρ ≤ coneRadius M L X) {ζ : ℂ} (hz : ‖ζ + ((L / M : ℝ) : ℂ)‖ < ρ) (hne : ζ + ((L / M : ℝ) : ℂ) ≠ 0) :
    (omegaML M L ζ).re ≤ -X := by
  have hk : 0 < L / M := div_pos hL hM
  have hN : 0 < M + L := by linarith
  have hρk : ρ ≤ (L / M) / 2 := hρ.trans (min_le_left _ _)
  have hρe : ρ ≤ Real.exp ((-X + M * Real.log ((L / M) / 2) + (M + L) * Real.log (1 + L / M)) / (M + L)) :=
    hρ.trans (min_le_right _ _)
  have hs : 0 < ‖ζ + ((L / M : ℝ) : ℂ)‖ := norm_pos_iff.2 hne
  have hκn : ‖((L / M : ℝ) : ℂ)‖ = L / M := by rw [Complex.norm_real, Real.norm_eq_abs, abs_of_pos hk]
  have hζn : (L / M) / 2 ≤ ‖ζ‖ := by
    have := norm_sub_le (ζ + ((L / M : ℝ) : ℂ)) ζ
    rw [add_sub_cancel_left, hκn] at this
    linarith
  have h1 : Real.log ((L / M) / 2) ≤ Real.log ‖ζ‖ := Real.log_le_log (by positivity) hζn
  have h2 : Real.log ‖ζ + ((L / M : ℝ) : ℂ)‖ ≤ Real.log ρ := Real.log_le_log hs hz.le
  have h3 : Real.log ρ ≤ (-X + M * Real.log ((L / M) / 2) + (M + L) * Real.log (1 + L / M)) / (M + L) :=
    (Real.log_le_iff_le_exp hρ0).2 hρe
  rw [omegaML_re_general]
  rw [le_div_iff₀ hN] at h3
  nlinarith [mul_le_mul_of_nonneg_left h2 hN.le, mul_le_mul_of_nonneg_left h1 hM.le]

theorem cone_transport (M L X B : ℝ) (hM : 0 < M) (hL : 0 < L) (E : ℂ → ℂ)
    (hEc : ContinuousOn E {w : ℂ | w.re ≤ -X ∧ -(M * π) ≤ w.im ∧ w.im ≤ L * π})
    (hEd : DifferentiableOn ℂ E {w : ℂ | w.re < -X ∧ -(M * π) < w.im ∧ w.im < L * π})
    (hEb : ∀ w : ℂ, w.re ≤ -X → -(M * π) ≤ w.im → w.im ≤ L * π → ‖E w‖ ≤ B)
    (hEr : ∀ w : ℂ, w.re ≤ -X → w.im = -(M * π) → (E w).im = 0)
    {ρ : ℝ} (hρ0 : 0 < ρ) (hρ : ρ ≤ coneRadius M L (X + 1)) :
    ContinuousOn (fun ζ => E (omegaML M L ζ))
        ({w : ℂ | w ∈ ball (((-(L / M) : ℝ)) : ℂ) ρ ∧ 0 ≤ w.im} \ {(((-(L / M) : ℝ)) : ℂ)}) ∧
      DifferentiableOn ℂ (fun ζ => E (omegaML M L ζ)) {w : ℂ | w ∈ ball (((-(L / M) : ℝ)) : ℂ) ρ ∧ 0 < w.im} ∧
      (∀ w ∈ ball (((-(L / M) : ℝ)) : ℂ) ρ, 0 < w.im → ‖E (omegaML M L w)‖ ≤ B) ∧
      (∀ t : ℝ, -(L / M) < t → t < -(L / M) + ρ → (E (omegaML M L t)).im = 0) := by
  have hk : 0 < L / M := div_pos hL hM
  have hMπ : 0 < M * π := by positivity
  have hLπ : 0 < L * π := by positivity
  have hρk : ρ ≤ (L / M) / 2 := hρ.trans (min_le_left _ _)
  have hball : ∀ w : ℂ, w ∈ ball (((-(L / M) : ℝ)) : ℂ) ρ ↔ ‖w + ((L / M : ℝ) : ℂ)‖ < ρ := by
    intro w
    rw [mem_ball, dist_eq_norm, Complex.ofReal_neg, sub_neg_eq_add]
  have hκn : ‖((L / M : ℝ) : ℂ)‖ = L / M := by rw [Complex.norm_real, Real.norm_eq_abs, abs_of_pos hk]
  have hnz : ∀ w : ℂ, ‖w + ((L / M : ℝ) : ℂ)‖ < ρ → w ≠ 0 := by
    intro w hw h0
    rw [h0, zero_add, hκn] at hw
    linarith
  have hHbar : ∀ w : ℂ, w ∈ ball (((-(L / M) : ℝ)) : ℂ) ρ → 0 ≤ w.im → w ≠ (((-(L / M) : ℝ)) : ℂ) →
      w ∈ Hbar M L := by
    intro w hw him hne
    have hw' := (hball w).1 hw
    refine ⟨him, hnz w hw', fun h => hne ?_⟩
    rw [Complex.ofReal_neg]; linear_combination h
  have hreal : ∀ w : ℂ, w ∈ ball (((-(L / M) : ℝ)) : ℂ) ρ → w ≠ (((-(L / M) : ℝ)) : ℂ) →
      (omegaML M L w).re ≤ -(X + 1) := by
    intro w hw hne
    refine cone_re_le M L (X + 1) hM hL hρ0 hρ ((hball w).1 hw) (fun h => hne ?_)
    rw [Complex.ofReal_neg]; linear_combination h
  have hmaps : ∀ w : ℂ, w ∈ ball (((-(L / M) : ℝ)) : ℂ) ρ → 0 ≤ w.im → w ≠ (((-(L / M) : ℝ)) : ℂ) →
      -(M * π) ≤ (omegaML M L w).im ∧ (omegaML M L w).im ≤ L * π := by
    intro w hw him hne
    rcases lt_or_eq_of_le him with hpos | hzero
    · have hS : omegaML M L w ∈ stripSet M L := by
        rw [← omegaML_image M L hM hL]; exact ⟨w, hpos, rfl⟩
      exact ⟨hS.1.1.le, hS.1.2.le⟩
    · have hw0 : w = ((w.re : ℝ) : ℂ) := Complex.ext (by simp) (by simp [← hzero])
      have hwb := (hball w).1 hw
      rw [hw0] at hwb hne ⊢
      have habs : |w.re + L / M| < ρ := by
        have : ((w.re : ℝ) : ℂ) + ((L / M : ℝ) : ℂ) = ((w.re + L / M : ℝ) : ℂ) := by push_cast; ring
        rw [this, Complex.norm_real, Real.norm_eq_abs] at hwb
        exact hwb
      have hne' : w.re ≠ -(L / M) := fun h => hne (by rw [h])
      rcases lt_or_gt_of_ne hne' with hlt | hgt
      · rw [omegaML_im_top M L w.re hM hL hlt]
        exact ⟨by linarith, le_rfl⟩
      · rw [omegaML_im_bot M L w.re hgt (by linarith [(abs_lt.1 habs).2])]
        exact ⟨le_rfl, by linarith⟩
  refine ⟨?_, ?_, ?_, ?_⟩
  · refine hEc.comp ((omegaML_continuousOn M L).mono ?_) ?_
    · rintro w ⟨⟨hw, him⟩, hne⟩
      exact hHbar w hw him hne
    · rintro w ⟨⟨hw, him⟩, hne⟩
      have hne' : w ≠ (((-(L / M) : ℝ)) : ℂ) := hne
      have := hreal w hw hne'
      have h2 := hmaps w hw him hne'
      exact ⟨by linarith, h2.1, h2.2⟩
  · refine hEd.comp (fun w hw => ((omegaML_hasDerivAt M L hM hL hw.2).differentiableAt.differentiableWithinAt))
      ?_
    rintro w ⟨hw, him⟩
    have hne' : w ≠ (((-(L / M) : ℝ)) : ℂ) := fun h => by rw [h] at him; simp at him
    have := hreal w hw hne'
    have hS : omegaML M L w ∈ stripSet M L := by
      rw [← omegaML_image M L hM hL]; exact ⟨w, him, rfl⟩
    exact ⟨by linarith, hS.1.1, hS.1.2⟩
  · intro w hw him
    have hne' : w ≠ (((-(L / M) : ℝ)) : ℂ) := fun h => by rw [h] at him; simp at him
    have := hreal w hw hne'
    have h2 := hmaps w hw him.le hne'
    exact hEb _ (by linarith) h2.1 h2.2
  · intro t ht1 ht2
    have hw : (t : ℂ) ∈ ball (((-(L / M) : ℝ)) : ℂ) ρ := by
      rw [hball]
      have : (t : ℂ) + ((L / M : ℝ) : ℂ) = ((t + L / M : ℝ) : ℂ) := by push_cast; ring
      rw [this, Complex.norm_real, Real.norm_eq_abs, abs_lt]
      constructor <;> linarith
    have hne' : (t : ℂ) ≠ (((-(L / M) : ℝ)) : ℂ) := fun h => by
      have := Complex.ofReal_injective h
      linarith
    have := hreal _ hw hne'
    exact hEr _ (by linarith) (omegaML_im_bot M L t ht1 (by linarith))

theorem step3_link (M L X B : ℝ) (hM : 0 < M) (hL : 0 < L) (E : ℂ → ℂ)
    (hEc : ContinuousOn E {w : ℂ | w.re ≤ -X ∧ -(M * π) ≤ w.im ∧ w.im ≤ L * π})
    (hEd : DifferentiableOn ℂ E {w : ℂ | w.re < -X ∧ -(M * π) < w.im ∧ w.im < L * π})
    (hEb : ∀ w : ℂ, w.re ≤ -X → -(M * π) ≤ w.im → w.im ≤ L * π → ‖E w‖ ≤ B)
    (hEr : ∀ w : ℂ, w.re ≤ -X → w.im = -(M * π) → (E w).im = 0)
    {ρ : ℝ} (hρ0 : 0 < ρ) (hρ : ρ ≤ coneRadius M L (X + 1))
    {t₀ : ℝ} (ht₀ : -(L / M) - ρ < t₀ ∧ t₀ < -(L / M)) {Φ : ℝ → ℂ → ℂ} {s : ℝ → Set ℂ} {K : NNReal}
    (hsymm : ∀ x ∈ Ioo (-(L / M) - ρ) (-(L / M)), ∀ z : ℂ, Φ x ((starRingEnd ℂ) z) = (starRingEnd ℂ) (Φ x z))
    (hlip : ∀ x ∈ Ioo (-(L / M) - ρ) (-(L / M)), LipschitzOnWith K (Φ x) (s x))
    (hu : ∀ x ∈ Ioo (-(L / M) - ρ) (-(L / M)),
      HasDerivAt (fun y : ℝ => E (omegaML M L y)) (Φ x (E (omegaML M L x))) x)
    (hus : ∀ x ∈ Ioo (-(L / M) - ρ) (-(L / M)),
      E (omegaML M L x) ∈ s x ∧ (starRingEnd ℂ) (E (omegaML M L x)) ∈ s x) :
    (∃ h : ℂ → ℂ, DifferentiableOn ℂ h (ball (((-(L / M) : ℝ)) : ℂ) ρ) ∧
      ∀ w ∈ ball (((-(L / M) : ℝ)) : ℂ) ρ, 0 < w.im → h w = E (omegaML M L w)) ↔
      (E (omegaML M L t₀)).im = 0 := by
  obtain ⟨hc, hd, hb, hr⟩ := cone_transport M L X B hM hL E hEc hEd hEb hEr hρ0 hρ
  exact DSS.Koebe.cone_smooth_iff_ode (-(L / M)) hρ0 (g := fun ζ => E (omegaML M L ζ)) hc hd hb hr
    (t₀ := t₀) ⟨by linarith [ht₀.1], ht₀.2⟩ hsymm hlip hu hus

end DSS.Strip
