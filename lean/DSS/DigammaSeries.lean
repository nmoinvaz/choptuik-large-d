import Mathlib

/-!
# The digamma series (proof/D_entire.md §6.4; FORMAL.md row 16, part B; #1135)

For Re z > 0, ψ(z) − ψ(1) = Σ_{n≥0} (1/(n + 1) − 1/(n + z)), with ψ = Γ′/Γ (`Complex.digamma`). Hence
ψ(z) − ψ(w) = Σ_{n≥0} (1/(n + w) − 1/(n + z)) for Re z, Re w > 0 (`hasSum_digamma_sub`), the form in which
`exact_sigma.sum_F` sums F.

On the real ray, the convexity of log Γ (Bohr–Mollerup, `Real.convexOn_log_Gamma`) puts ψ(x) between log(x − 1) and
log x, so ψ(x + N) − ψ(1 + N) → 0, and the recurrence ψ(s + 1) = ψ(s) + 1/s gives the partial sums. Both sides are
holomorphic on Re z > 0 and agree on (0, ∞), so they agree on the half-plane (identity theorem).
-/

namespace DSS.DigammaSeries

open Complex Filter Topology Set Finset

noncomputable section

/-- The summand 1/(n + 1) − 1/(n + z). -/
def term (z : ℂ) (n : ℕ) : ℂ := 1 / ((n : ℂ) + 1) - 1 / ((n : ℂ) + z)

/-- Real log Γ. -/
def lg : ℝ → ℝ := Real.log ∘ Real.Gamma

theorem lg_rec {x : ℝ} (hx : 0 < x) : lg (x + 1) = lg x + Real.log x := by
  simp only [lg, Function.comp_apply, Real.Gamma_add_one hx.ne',
    Real.log_mul hx.ne' (Real.Gamma_pos_of_pos hx).ne', add_comm]

theorem rGamma_diff {x : ℝ} (hx : 0 < x) : DifferentiableAt ℝ Real.Gamma x :=
  Real.differentiableAt_Gamma fun m => ne_of_gt (by linarith [(Nat.cast_nonneg m : (0 : ℝ) ≤ m)])

theorem lg_diff {x : ℝ} (hx : 0 < x) : DifferentiableAt ℝ lg x :=
  (rGamma_diff hx).log (Real.Gamma_pos_of_pos hx).ne'

/-- **log(x − 1) ≤ ψ(x) ≤ log x** for real x > 1, from the convexity of log Γ. -/
theorem lg_deriv_bounds {x : ℝ} (hx : 1 < x) : Real.log (x - 1) ≤ deriv lg x ∧ deriv lg x ≤ Real.log x := by
  have hc : ConvexOn ℝ (Ioi 0) lg := Real.convexOn_log_Gamma
  constructor
  · refine (le_of_eq ?_).trans (hc.slope_le_deriv (show (0 : ℝ) < x - 1 by linarith) (show (0 : ℝ) < x by linarith)
      (by linarith) (lg_diff (by linarith)))
    have h := lg_rec (show (0 : ℝ) < x - 1 by linarith)
    rw [sub_add_cancel] at h
    rw [slope_def_field, show x - (x - 1) = (1 : ℝ) by ring, div_one, h]
    ring
  · refine (hc.deriv_le_slope (show (0 : ℝ) < x by linarith) (show (0 : ℝ) < x + 1 by linarith) (by linarith)
      (lg_diff (by linarith))).trans (le_of_eq ?_)
    rw [slope_def_field, show x + 1 - x = (1 : ℝ) by ring, div_one, lg_rec (by linarith : (0 : ℝ) < x)]
    ring

theorem hasDerivAt_complex_of_real {f : ℂ → ℂ} {g : ℝ → ℝ} {g' s : ℝ}
    (hf : DifferentiableAt ℂ f s) (hg : HasDerivAt g g' s) (hfg : ∀ s : ℝ, f ↑s = ↑(g s)) :
    HasDerivAt f ↑g' s := by
  refine HasDerivAt.congr_deriv hf.hasDerivAt ?_
  rw [← (funext hfg ▸ hf.hasDerivAt.comp_ofReal.deriv :)]
  exact hg.ofReal_comp.deriv

theorem ne_neg_nat {z : ℂ} (hz : 0 < z.re) (m : ℕ) : z ≠ -(m : ℂ) := by
  intro h
  have := congrArg re h
  simp at this
  linarith [(Nat.cast_nonneg m : (0 : ℝ) ≤ m)]

/-- ψ at a real point x > 0 is the real derivative of log Γ. -/
theorem digamma_ofReal {x : ℝ} (hx : 0 < x) : digamma (x : ℂ) = ((deriv lg x : ℝ) : ℂ) := by
  have hd : DifferentiableAt ℂ Gamma (x : ℂ) := differentiableAt_Gamma _ (ne_neg_nat (by simpa using hx))
  have hC : HasDerivAt Gamma ((deriv Real.Gamma x : ℝ) : ℂ) (x : ℂ) :=
    hasDerivAt_complex_of_real hd (rGamma_diff hx).hasDerivAt Gamma_ofReal
  have e1 : deriv lg x = deriv Real.Gamma x / Real.Gamma x := by
    rw [lg, Function.comp_def, deriv.log (rGamma_diff hx) (Real.Gamma_pos_of_pos hx).ne']
  rw [digamma_def, logDeriv_apply, hC.deriv, Gamma_ofReal, e1, ofReal_div]

/-- (N + a)/(N + b) → 1. -/
theorem tendsto_ratio (a b : ℝ) : Tendsto (fun N : ℕ => ((N : ℝ) + a) / ((N : ℝ) + b)) atTop (𝓝 1) := by
  have h1 : Tendsto (fun N : ℕ => (N : ℝ) + b) atTop atTop :=
    tendsto_atTop_add_const_right _ b tendsto_natCast_atTop_atTop
  have h2 : Tendsto (fun N : ℕ => 1 + (a - b) / ((N : ℝ) + b)) atTop (𝓝 (1 + 0)) :=
    tendsto_const_nhds.add (tendsto_const_nhds.div_atTop h1)
  rw [add_zero] at h2
  refine h2.congr' ?_
  filter_upwards [h1.eventually_gt_atTop 0] with N hN
  field_simp
  ring

/-- log(N + a) − log(N + b) → 0. -/
theorem tendsto_log_sub (a b : ℝ) :
    Tendsto (fun N : ℕ => Real.log ((N : ℝ) + a) - Real.log ((N : ℝ) + b)) atTop (𝓝 0) := by
  have h := ((Real.continuousAt_log one_ne_zero).tendsto.comp (tendsto_ratio a b))
  rw [Real.log_one] at h
  refine h.congr' ?_
  have ha : Tendsto (fun N : ℕ => (N : ℝ) + a) atTop atTop :=
    tendsto_atTop_add_const_right _ a tendsto_natCast_atTop_atTop
  have hb : Tendsto (fun N : ℕ => (N : ℝ) + b) atTop atTop :=
    tendsto_atTop_add_const_right _ b tendsto_natCast_atTop_atTop
  filter_upwards [ha.eventually_gt_atTop 0, hb.eventually_gt_atTop 0] with N hNa hNb
  simp only [Function.comp_apply]
  rw [Real.log_div hNa.ne' hNb.ne']

/-- **ψ(x + N) − ψ(1 + N) → 0** for real x > 0. -/
theorem tendsto_digamma_sub {x : ℝ} (hx : 0 < x) :
    Tendsto (fun N : ℕ => digamma ((x : ℂ) + N) - digamma (1 + N)) atTop (𝓝 0) := by
  have hup := tendsto_log_sub x 0
  have hlo := tendsto_log_sub (x - 1) 1
  simp only [add_zero] at hup
  have hr : Tendsto (fun N : ℕ => deriv lg (x + N) - deriv lg (1 + N)) atTop (𝓝 0) := by
    refine tendsto_of_tendsto_of_tendsto_of_le_of_le' hlo hup ?_ ?_
    · filter_upwards [eventually_ge_atTop 2] with N hN
      have hN' : (2 : ℝ) ≤ N := by exact_mod_cast hN
      have b1 := (lg_deriv_bounds (show 1 < x + N by linarith)).1
      have b2 := (lg_deriv_bounds (show 1 < 1 + (N : ℝ) by linarith)).2
      rw [show x + (N : ℝ) - 1 = N + (x - 1) by ring, show 1 + (N : ℝ) = N + 1 by ring] at *
      linarith
    · filter_upwards [eventually_ge_atTop 2] with N hN
      have hN' : (2 : ℝ) ≤ N := by exact_mod_cast hN
      have b1 := (lg_deriv_bounds (show 1 < x + N by linarith)).2
      have b2 := (lg_deriv_bounds (show 1 < 1 + (N : ℝ) by linarith)).1
      rw [show 1 + (N : ℝ) - 1 = N by ring, show x + (N : ℝ) = N + x by ring] at *
      linarith
  have hc := (continuous_ofReal.tendsto 0).comp hr
  rw [ofReal_zero] at hc
  refine hc.congr' (Eventually.of_forall fun N => ?_)
  simp only [Function.comp_apply, ofReal_sub]
  rw [← digamma_ofReal (by positivity), ← digamma_ofReal (by positivity)]
  push_cast
  ring_nf

/-- The partial sums: Σ_{k<N} (1/(k + 1) − 1/(k + z)) = ψ(z) − ψ(1) − (ψ(z + N) − ψ(1 + N)). -/
theorem partial_sum {z : ℂ} (hz : 0 < z.re) (N : ℕ) :
    ∑ k ∈ range N, term z k = digamma z - digamma 1 - (digamma (z + N) - digamma (1 + N)) := by
  rw [digamma_apply_add_nat (ne_neg_nat hz) N, digamma_apply_add_nat (ne_neg_nat (by simp)) N]
  simp only [term, one_div, sum_sub_distrib]
  have e1 : ∀ k : ℕ, ((k : ℂ) + 1)⁻¹ = (1 + (k : ℂ))⁻¹ := fun k => by rw [add_comm]
  have e2 : ∀ k : ℕ, ((k : ℂ) + z)⁻¹ = (z + k)⁻¹ := fun k => by rw [add_comm]
  simp only [e1, e2]
  ring

/-- ‖1/(n + 1) − 1/(n + z)‖ ≤ (R + 1)/c/(n + 1)² when c ≤ Re z, c ≤ 1 and ‖z‖ ≤ R. -/
theorem norm_term_le {z : ℂ} {c R : ℝ} (hc : 0 < c) (hc1 : c ≤ 1) (hz : c ≤ z.re) (hR : ‖z‖ ≤ R) (n : ℕ) :
    ‖term z n‖ ≤ (R + 1) / c / ((n : ℝ) + 1) ^ 2 := by
  have hn : (0 : ℝ) ≤ n := Nat.cast_nonneg n
  have hre : c * ((n : ℝ) + 1) ≤ ‖(n : ℂ) + z‖ := by
    refine le_trans ?_ (Complex.re_le_norm _)
    simp only [add_re, natCast_re]
    nlinarith
  have hnz : (n : ℂ) + z ≠ 0 := by
    intro h
    rw [h, norm_zero] at hre
    nlinarith
  have hn1 : (n : ℂ) + 1 ≠ 0 := by exact_mod_cast Nat.succ_ne_zero n
  have e : term z n = (z - 1) / (((n : ℂ) + 1) * ((n : ℂ) + z)) := by
    unfold term
    field_simp
    ring
  have hn1' : ‖(n : ℂ) + 1‖ = (n : ℝ) + 1 := by exact_mod_cast Complex.norm_natCast (n + 1)
  rw [e, norm_div, norm_mul, hn1', div_div, show ((n : ℝ) + 1) ^ 2 = ((n : ℝ) + 1) * ((n : ℝ) + 1) by ring]
  refine div_le_div₀ (by linarith [norm_nonneg z]) ((norm_sub_le _ _).trans (by simp; linarith)) (by positivity) ?_
  nlinarith

theorem summable_sq (K : ℝ) : Summable (fun n : ℕ => K / ((n : ℝ) + 1) ^ 2) := by
  have h := (summable_nat_add_iff 1).mpr (Real.summable_one_div_nat_pow.mpr one_lt_two)
  refine (h.mul_left K).congr fun n => ?_
  push_cast
  ring

theorem summable_term {z : ℂ} (hz : 0 < z.re) : Summable (term z) := by
  refine Summable.of_norm_bounded (summable_sq ((‖z‖ + 1) / min z.re 1)) fun n => ?_
  exact norm_term_le (lt_min hz one_pos) (min_le_right _ _) (min_le_left _ _) le_rfl n

/-- The right half-plane. -/
def U : Set ℂ := {z | 0 < z.re}

theorem isOpen_U : IsOpen U := isOpen_lt continuous_const continuous_re

/-- ψ is holomorphic on Re z > 0. -/
theorem digamma_diffOn : DifferentiableOn ℂ digamma U := by
  have hG : DifferentiableOn ℂ Gamma U := fun z hz =>
    (differentiableAt_Gamma z (ne_neg_nat hz)).differentiableWithinAt
  refine ((hG.deriv isOpen_U).div hG fun z hz => Gamma_ne_zero (ne_neg_nat hz)).congr fun z _ => ?_
  rw [digamma_def, logDeriv_apply]
  rfl

/-- Σ (1/(n + 1) − 1/(n + z)) is holomorphic on Re z > 0. -/
theorem series_diffOn : DifferentiableOn ℂ (fun z => ∑' n, term z n) U := by
  intro z hz
  have hz' : 0 < z.re := hz
  set V : Set ℂ := {w | z.re / 2 < w.re} ∩ Metric.ball 0 (‖z‖ + 1) with hV
  have hVo : IsOpen V := (isOpen_lt continuous_const continuous_re).inter Metric.isOpen_ball
  have hzV : z ∈ V := ⟨by simp; linarith, by simp⟩
  have hd : DifferentiableOn ℂ (fun w => ∑' n, term w n) V := by
    refine differentiableOn_tsum_of_summable_norm (summable_sq ((‖z‖ + 1 + 1) / min (z.re / 2) 1)) ?_ hVo ?_
    · intro n w hw
      have hw' : z.re / 2 < w.re := hw.1
      have hne : (n : ℂ) + w ≠ 0 := by
        intro h
        have := congrArg re h
        simp at this
        linarith [(Nat.cast_nonneg n : (0 : ℝ) ≤ n)]
      exact (((differentiableAt_const _).sub ((differentiableAt_const _).div
        ((differentiableAt_const _).add differentiableAt_id) hne)).differentiableWithinAt)
    · intro n w hw
      refine norm_term_le (lt_min (by linarith) one_pos) (min_le_right _ _) ((min_le_left _ _).trans hw.1.le) ?_ n
      have := hw.2
      simp only [Metric.mem_ball, dist_zero_right] at this
      linarith
  exact (hd.differentiableAt (hVo.mem_nhds hzV)).differentiableWithinAt

/-- ψ(z) = ψ(1) + Σ (1/(n + 1) − 1/(n + z)) on the real ray. -/
theorem eq_real {x : ℝ} (hx : 0 < x) : digamma (x : ℂ) = digamma 1 + ∑' n, term (x : ℂ) n := by
  have hz : 0 < (x : ℂ).re := by simpa using hx
  have h1 := (summable_term hz).hasSum.tendsto_sum_nat
  have h2 : Tendsto (fun N : ℕ => ∑ k ∈ range N, term (x : ℂ) k) atTop (𝓝 (digamma x - digamma 1 - 0)) := by
    simp only [partial_sum hz]
    exact tendsto_const_nhds.sub (tendsto_digamma_sub hx)
  have := tendsto_nhds_unique h1 h2
  rw [this]
  ring

/-- **The digamma series**: for Re z > 0, Σ_{n≥0} (1/(n + 1) − 1/(n + z)) = ψ(z) − ψ(1). -/
theorem hasSum_digamma {z : ℂ} (hz : 0 < z.re) : HasSum (term z) (digamma z - digamma 1) := by
  have hf := digamma_diffOn.analyticOnNhd isOpen_U
  have hg := ((differentiableOn_const (digamma 1)).add series_diffOn).analyticOnNhd isOpen_U
  have h1 : (1 : ℂ) ∈ U := by simp [U]
  have hseq : Tendsto (fun N : ℕ => ((1 + 1 / ((N : ℝ) + 1) : ℝ) : ℂ)) atTop (𝓝[≠] 1) := by
    refine tendsto_nhdsWithin_iff.mpr ⟨?_, Eventually.of_forall fun N => ?_⟩
    · have h0 : Tendsto (fun N : ℕ => (1 : ℝ) + 1 / ((N : ℝ) + 1)) atTop (𝓝 (1 + 0)) :=
        tendsto_const_nhds.add tendsto_one_div_add_atTop_nhds_zero_nat
      have h := (continuous_ofReal.tendsto _).comp h0
      rw [add_zero, ofReal_one] at h
      exact h
    · simp only [mem_compl_iff, mem_singleton_iff]
      intro h
      rw [ofReal_eq_one] at h
      have : (0 : ℝ) < 1 / ((N : ℝ) + 1) := by positivity
      linarith
  have hfr : ∃ᶠ z in 𝓝[≠] (1 : ℂ), digamma z = digamma 1 + ∑' n, term z n :=
    hseq.frequently (Frequently.of_forall fun N => eq_real (by positivity))
  have heq := hf.eqOn_of_preconnected_of_frequently_eq hg (convex_halfSpace_re_gt 0).isPreconnected h1 hfr hz
  have hs := (summable_term hz).hasSum
  convert hs using 1
  rw [heq, Pi.add_apply]
  ring

/-- **ψ(z) − ψ(w) = Σ_{n≥0} (1/(n + w) − 1/(n + z))** for Re z, Re w > 0. -/
theorem hasSum_digamma_sub {z w : ℂ} (hz : 0 < z.re) (hw : 0 < w.re) :
    HasSum (fun n : ℕ => 1 / ((n : ℂ) + w) - 1 / ((n : ℂ) + z)) (digamma z - digamma w) := by
  convert (hasSum_digamma hz).sub (hasSum_digamma hw) using 1
  · funext n
    simp only [term]
    ring
  · ring

/-! ## Controls (false statements, proved false) -/

/-- ψ(1) = −γ ≠ 0: the constant ψ(1) cannot be dropped. -/
theorem control_digamma_one : digamma 1 ≠ 0 := by
  rw [digamma_one]
  have := Real.one_half_lt_eulerMascheroniConstant
  intro h
  have := congrArg re h
  simp at this
  linarith

/-- The lower convexity bound is not an upper bound: ψ(2) = 1 − γ > 0 = log(2 − 1). -/
theorem control_bound_flip : ¬ ∀ x : ℝ, 1 < x → deriv lg x ≤ Real.log (x - 1) := by
  intro h
  have h2 := h 2 (by norm_num)
  have e := digamma_ofReal (show (0 : ℝ) < 2 by norm_num)
  have e2 : digamma ((2 : ℝ) : ℂ) = 1 - Real.eulerMascheroniConstant := by
    have := digamma_nat_add_one 1
    norm_num at this
    rw [show ((2 : ℝ) : ℂ) = 2 by norm_num, this]
  rw [e2] at e
  have e' := congrArg re e
  simp at e'
  norm_num at h2
  linarith [Real.eulerMascheroniConstant_lt_two_thirds]

/-- The compensating 1/(n + 1) is needed: Σ 1/(n + 1) diverges. -/
theorem control_no_compensator : ¬ Summable (fun n : ℕ => 1 / ((n : ℝ) + 1)) := by
  intro h
  exact Real.not_summable_one_div_natCast ((summable_nat_add_iff 1).mp (by simpa using h))

end

end DSS.DigammaSeries
