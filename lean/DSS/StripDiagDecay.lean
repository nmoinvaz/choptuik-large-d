import DSS.StripDiagHolo

/-!
# Decay of the solutions of step 2 for `Re ω ≤ −2R` (#1329, leandiag)

notes/NO_ECHO_LARGE_D.md, step 2: for `x ≤ −2R` and `|y| ≤ |x|`, `|e(ω)| ≤ C/d` with `d = min(|ω|, πN/2)` and an absolute
`C`.  Here `C = 200`, `D₀ = πN/2`.

`diag_decay` is for the fixed point `e = TopD e` on `OmD R m l` and coefficients with `|a_i(s)| ≤ 4/min(−Re s, D₀)` for
`Re s ≤ −R` (Lemma 1 in the strip, `st_ai_bound_d`).  The path from `ω` has `Re s = x + t`.  On its first `|x|/2` the
coefficients are `≤ 4/min(|x|/2, D₀) ≤ 16/d`, so `|b| ≤ (17/2)·16/d`, and the weight `e^(−t)` integrates to at most `1`; the
rest has `|b| ≤ 17/64` and the weight `e^(−|x|/2) ≤ 2/|x| ≤ 4/d`.
-/

set_option autoImplicit false
set_option linter.unnecessarySeqFocus false

namespace DSS.Strip

open MeasureTheory Set Filter Topology BoundedContinuousFunction
open DSS.EchoFreeContract
open scoped Interval

theorem pathPt_re (R : ℝ) (ω : ℂ) (t : ℝ) : (pathPt R ω t).re = ω.re + max t 0 := by
  unfold pathPt
  simp only [Complex.add_re, Complex.mul_re, Complex.ofReal_re, Complex.ofReal_im, cdir, Complex.add_im,
    Complex.one_re, Complex.I_re, Complex.one_im, Complex.I_im]
  by_cases h : max t 0 ≤ tauR R ω
  · rw [min_eq_left h, max_eq_right (by linarith : max t 0 - tauR R ω ≤ 0)]; ring
  · push Not at h
    rw [min_eq_right h.le, max_eq_left (by linarith : 0 ≤ max t 0 - tauR R ω)]; ring

theorem integral_exp_neg_le_one (u : ℝ) (_hu : 0 ≤ u) : ∫ t in (0 : ℝ)..u, Real.exp (-t) ≤ 1 := by
  have h := intervalIntegral.integral_eq_sub_of_hasDerivAt (f := fun t : ℝ => -Real.exp (-t))
    (f' := fun t : ℝ => Real.exp (-t)) (a := 0) (b := u) (fun t _ => by
      exact ((hasDerivAt_neg t).exp.neg).congr_deriv (by simp)) (by
      exact (Real.continuous_exp.comp continuous_neg).intervalIntegrable _ _)
  rw [h]
  simp only [neg_zero, Real.exp_zero]
  have := Real.exp_pos (-u)
  linarith

theorem diag_decay (R m l : ℝ) (hR : 128 ≤ R) (hW : DiagInv R (OmD R m l)) (a1 a2 a3 : ℂ → ℂ)
    (h1 : ContinuousOn a1 (OmD R m l)) (h2 : ContinuousOn a2 (OmD R m l)) (h3 : ContinuousOn a3 (OmD R m l))
    (hb1 : ∀ ω ∈ OmD R m l, ‖a1 ω‖ ≤ 1 / 32) (hb2 : ∀ ω ∈ OmD R m l, ‖a2 ω‖ ≤ 1 / 32)
    (hb3 : ∀ ω ∈ OmD R m l, ‖a3 ω‖ ≤ 1 / 32) (D₀ : ℝ) (hD₀ : 128 ≤ D₀)
    (hA : ∀ s ∈ OmD R m l, s.re ≤ -R → ‖a1 s‖ ≤ 4 / min (-s.re) D₀ ∧ ‖a2 s‖ ≤ 4 / min (-s.re) D₀ ∧
      ‖a3 s‖ ≤ 4 / min (-s.re) D₀)
    (e : OmD R m l →ᵇ ℂ) (hn : ‖e‖ ≤ 1 / 2) (hf : ∀ ω, e ω = TopD R (OmD R m l) hW a1 a2 a3 e ω) :
    ∀ ω : OmD R m l, ω.1.re ≤ -2 * R → |ω.1.im| ≤ |ω.1.re| → ‖e ω‖ ≤ 200 / min ‖ω.1‖ D₀ := by
  intro ω hx hy
  have hR0 : 0 < R := by linarith
  have hbe : ∀ y, ‖(e : (OmD R m l) → ℂ) y‖ ≤ 1 / 2 := fun y => (norm_coe_le_norm e y).trans hn
  set x : ℝ := ω.1.re with hxdef
  set u : ℝ := -x / 2 with hu
  have hu0 : R ≤ u := by rw [hu]; linarith
  have hu1 : 0 < u := by linarith
  have hnorm : ‖ω.1‖ ≤ -2 * x := by
    have h := Complex.norm_le_abs_re_add_abs_im ω.1
    rw [abs_of_nonpos (by linarith : ω.1.re ≤ 0)] at h
    have : |ω.1.im| ≤ -ω.1.re := by rwa [abs_of_nonpos (by linarith : ω.1.re ≤ 0)] at hy
    linarith
  have hnorm0 : 0 < ‖ω.1‖ := by
    have h := Complex.abs_re_le_norm ω.1
    rw [abs_of_nonpos (by linarith : ω.1.re ≤ 0)] at h
    linarith
  set d : ℝ := min ‖ω.1‖ D₀ with hd
  have hd0 : 0 < d := lt_min hnorm0 (by linarith)
  have hdu : d / 4 ≤ u := by
    have : d ≤ ‖ω.1‖ := min_le_left _ _
    rw [hu]; linarith
  set Φ : ℝ → ℂ := fun t => ((Real.exp (-t) : ℝ) : ℂ) * (bfun (a1 (pathPt R ω.1 t)) (a2 (pathPt R ω.1 t))
    (a3 (pathPt R ω.1 t)) (e (pathW R (OmD R m l) hW ω t)) * gph (tauR R ω.1) t) with hΦ
  have hTop : e ω = -∫ t in Ioi (0 : ℝ), Φ t := by
    rw [hf ω]; unfold TopD Tint; rfl
  have hint : IntegrableOn Φ (Ioi 0) :=
    TopD_integrable R (OmD R m l) hW a1 a2 a3 e h1 h2 h3 e.continuous hb1 hb2 hb3 hbe ω
  have hsplit : ∫ t in Ioi (0 : ℝ), Φ t = (∫ t in (0 : ℝ)..u, Φ t) + ∫ t in Ioi u, Φ t :=
    (intervalIntegral.integral_interval_add_Ioi hint (hint.mono_set (Ioi_subset_Ioi hu1.le))).symm
  set δ₀ : ℝ := 4 / min u D₀ with hδ₀
  have hmin : 128 ≤ min u D₀ := le_min (by linarith) hD₀
  have hδ0 : 0 < δ₀ := by rw [hδ₀]; apply div_pos (by norm_num); linarith
  have hδ1 : δ₀ ≤ 1 / 32 := by
    rw [hδ₀, div_le_div_iff₀ (by linarith) (by norm_num)]; linarith
  set K₁ : ℝ := 17 / 2 * δ₀ * Real.sqrt 2 with hK₁
  set K₂ : ℝ := 17 / 64 * Real.sqrt 2 with hK₂
  have hb_first : ∀ t ∈ Ioc (0 : ℝ) u, ‖Φ t‖ ≤ K₁ * Real.exp (-t) := by
    intro t ht
    have hm := (pathW R (OmD R m l) hW ω t).2
    have hre : (pathPt R ω.1 t).re = x + t := by
      rw [pathPt_re, max_eq_left ht.1.le]
    have hre' : (pathPt R ω.1 t).re ≤ -R := by rw [hre]; rw [hu] at ht; linarith [ht.2]
    obtain ⟨c1, c2, c3⟩ := hA _ hm hre'
    have hle : ∀ z : ℝ, z ≤ 4 / min (-(pathPt R ω.1 t).re) D₀ → z ≤ δ₀ := fun z hz =>
      hz.trans (div_le_div_of_nonneg_left (by norm_num) (by linarith)
        (min_le_min_right D₀ (by rw [hre]; rw [hu] at ht; linarith [ht.2])))
    have hbf : ‖bfun (a1 (pathPt R ω.1 t)) (a2 (pathPt R ω.1 t)) (a3 (pathPt R ω.1 t))
        (e (pathW R (OmD R m l) hW ω t))‖ ≤ 17 / 2 * δ₀ := bfun_bound δ₀ hδ0 hδ1 _ _ _ _ (hle _ c1) (hle _ c2) (hle _ c3) (hbe (pathW R (OmD R m l) hW ω t))
    have hg := gph_norm (tauR R ω.1) t
    simp only [hΦ]
    rw [norm_mul, norm_mul, Complex.norm_real, Real.norm_of_nonneg (Real.exp_pos _).le]
    have := mul_le_mul hbf hg (norm_nonneg _) (by positivity)
    have he := Real.exp_pos (-t)
    nlinarith
  have hb_second : ∀ t ∈ Ioi u, ‖Φ t‖ ≤ K₂ * Real.exp (-t) := by
    intro t ht
    have hm := (pathW R (OmD R m l) hW ω t).2
    have hbf : ‖bfun (a1 (pathPt R ω.1 t)) (a2 (pathPt R ω.1 t)) (a3 (pathPt R ω.1 t))
        (e (pathW R (OmD R m l) hW ω t))‖ ≤ 17 / 64 := bfun_bound_17 _ _ _ _ (hb1 _ hm) (hb2 _ hm) (hb3 _ hm) (hbe _)
    have hg := gph_norm (tauR R ω.1) t
    simp only [hΦ]
    rw [norm_mul, norm_mul, Complex.norm_real, Real.norm_of_nonneg (Real.exp_pos _).le]
    have := mul_le_mul hbf hg (norm_nonneg _) (by norm_num)
    have he := Real.exp_pos (-t)
    nlinarith
  have I1 : ‖∫ t in (0 : ℝ)..u, Φ t‖ ≤ K₁ := by
    have hge : 0 ≤ K₁ := by rw [hK₁]; positivity
    refine (intervalIntegral.norm_integral_le_of_norm_le hu1.le
      (Filter.Eventually.of_forall hb_first) ?_).trans ?_
    · exact ((Real.continuous_exp.comp continuous_neg).const_mul K₁).intervalIntegrable _ _
    · rw [intervalIntegral.integral_const_mul]
      have := integral_exp_neg_le_one u hu1.le
      nlinarith
  have I2 : ‖∫ t in Ioi u, Φ t‖ ≤ K₂ * Real.exp (-u) := by
    refine (norm_integral_le_of_norm_le ((integrableOn_exp_neg_Ioi u).const_mul K₂)
      ((ae_restrict_iff' measurableSet_Ioi).2 (Filter.Eventually.of_forall hb_second))).trans (le_of_eq ?_)
    rw [integral_const_mul, integral_exp_neg_Ioi]
  have hsq : Real.sqrt 2 < 1.42 := by
    rw [Real.sqrt_lt' (by norm_num)]; norm_num
  have hsq0 : 0 ≤ Real.sqrt 2 := Real.sqrt_nonneg _
  have hδd : δ₀ ≤ 16 / d := by
    rw [hδ₀]
    have : d / 4 ≤ min u D₀ := le_min hdu (by have : d ≤ D₀ := min_le_right _ _; linarith)
    calc 4 / min u D₀ ≤ 4 / (d / 4) := div_le_div_of_nonneg_left (by norm_num) (by linarith) this
      _ = 16 / d := by field_simp; ring
  have hexp : Real.exp (-u) ≤ 4 / d := by
    have h1 : Real.exp (-u) ≤ 1 / (u + 1) := by
      rw [Real.exp_neg, one_div]
      exact inv_anti₀ (by linarith) (by linarith [Real.add_one_le_exp u])
    calc Real.exp (-u) ≤ 1 / (u + 1) := h1
      _ ≤ 1 / (d / 4) := one_div_le_one_div_of_le (by linarith) (by linarith)
      _ = 4 / d := by field_simp
  have hfinal : ‖e ω‖ ≤ K₁ + K₂ * Real.exp (-u) := by
    rw [hTop, norm_neg, hsplit]
    exact (norm_add_le _ _).trans (add_le_add I1 I2)
  have h16 : K₁ ≤ 17 / 2 * (16 / d) * Real.sqrt 2 := by
    rw [hK₁]
    exact mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left hδd (by norm_num)) hsq0
  have h4 : K₂ * Real.exp (-u) ≤ 17 / 64 * Real.sqrt 2 * (4 / d) := by
    rw [hK₂]
    exact mul_le_mul_of_nonneg_left hexp (by positivity)
  have hfin2 : 17 / 2 * (16 / d) * Real.sqrt 2 + 17 / 64 * Real.sqrt 2 * (4 / d) ≤ 200 / d := by
    have : 17 / 2 * (16 / d) * Real.sqrt 2 + 17 / 64 * Real.sqrt 2 * (4 / d) =
        Real.sqrt 2 * (137.0625) / d := by field_simp; ring
    rw [this]
    apply div_le_div_of_nonneg_right _ hd0.le
    nlinarith
  exact hfinal.trans ((add_le_add h16 h4).trans hfin2)

end DSS.Strip
