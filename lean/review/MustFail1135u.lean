import DSS

/-!
#1135: 62 mutated statements under the proof scripts of the true ones in `DSS/DigammaSeries.lean`,
`DSS/DarbouxSigmaF.lean` and `DSS/DarbouxSigmaC.lean` (row 16 part B of proof/FORMAL.md, §6 of paper/physics: the
digamma series, the closed form of the F sum and the bound C₂ = 1/40 on the G⁽²⁾ tail; the controls are not copied).
This file must NOT compile. From `lean/`:

    lake env lean review/MustFail1135u.lean      -- exit 1, with 64 errors (a script can fail at several steps)

It shows that those proof scripts do not close a false goal. Each mutated statement is false at the point its
docstring names. Made by the scratch script `mkmustfail1135u.py`, which copies each true theorem and
changes only its statement.
-/

namespace DSS.DigammaSeries

open Complex Filter Topology Set Finset

noncomputable section


/-- − log x in place of + log x: false at x = 2, where lg 3 = log 2 and lg 2 = 0. -/
theorem wrong_lg_rec {x : ℝ} (hx : 0 < x) : lg (x + 1) = lg x - Real.log x := by
  simp only [lg, Function.comp_apply, Real.Gamma_add_one hx.ne',
    Real.log_mul hx.ne' (Real.Gamma_pos_of_pos hx).ne', add_comm]

/-- x ≤ 0 in place of 0 < x: false at x = 0, a pole of Γ. -/
theorem wrong_rGamma_diff {x : ℝ} (hx : x ≤ 0) : DifferentiableAt ℝ Real.Gamma x :=
  Real.differentiableAt_Gamma fun m => ne_of_gt (by linarith [(Nat.cast_nonneg m : (0 : ℝ) ≤ m)])

/-- x ≤ 0 in place of 0 < x: false at x = 0, near which log Γ is unbounded. -/
theorem wrong_lg_diff {x : ℝ} (hx : x ≤ 0) : DifferentiableAt ℝ lg x :=
  (rGamma_diff hx).log (Real.Gamma_pos_of_pos hx).ne'

/-- log x in place of log(x − 1) in the lower bound: false at x = 2, where ψ(2) = 1 − γ = 0.4228 < log 2 = 0.6931. -/
theorem wrong_lg_deriv_bounds {x : ℝ} (hx : 1 < x) : Real.log x ≤ deriv lg x ∧ deriv lg x ≤ Real.log x := by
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

/-- 2g′ in place of g′: false at f = id, g = id, g′ = 1, since the derivative is unique. -/
theorem wrong_hasDerivAt_complex_of_real {f : ℂ → ℂ} {g : ℝ → ℝ} {g' s : ℝ}
    (hf : DifferentiableAt ℂ f s) (hg : HasDerivAt g g' s) (hfg : ∀ s : ℝ, f ↑s = ↑(g s)) :
    HasDerivAt f (2 * ↑g') s := by
  refine HasDerivAt.congr_deriv hf.hasDerivAt ?_
  rw [← (funext hfg ▸ hf.hasDerivAt.comp_ofReal.deriv :)]
  exact hg.ofReal_comp.deriv

/-- 0 ≤ Re z in place of 0 < Re z: false at z = 0, m = 0. -/
theorem wrong_ne_neg_nat {z : ℂ} (hz : 0 ≤ z.re) (m : ℕ) : z ≠ -(m : ℂ) := by
  intro h
  have := congrArg re h
  simp at this
  linarith [(Nat.cast_nonneg m : (0 : ℝ) ≤ m)]

/-- (log Γ)′(x + 1) in place of (log Γ)′(x): false at x = 1, where ψ(2) − ψ(1) = 1. -/
theorem wrong_digamma_ofReal {x : ℝ} (hx : 0 < x) : digamma (x : ℂ) = ((deriv lg (x + 1) : ℝ) : ℂ) := by
  have hd : DifferentiableAt ℂ Gamma (x : ℂ) := differentiableAt_Gamma _ (ne_neg_nat (by simpa using hx))
  have hC : HasDerivAt Gamma ((deriv Real.Gamma x : ℝ) : ℂ) (x : ℂ) :=
    hasDerivAt_complex_of_real hd (rGamma_diff hx).hasDerivAt Gamma_ofReal
  have e1 : deriv lg x = deriv Real.Gamma x / Real.Gamma x := by
    rw [lg, Function.comp_def, deriv.log (rGamma_diff hx) (Real.Gamma_pos_of_pos hx).ne']
  rw [digamma_def, logDeriv_apply, hC.deriv, Gamma_ofReal, e1, ofReal_div]

/-- limit 2 in place of 1: false for every a, b, since the limit is unique. -/
theorem wrong_tendsto_ratio (a b : ℝ) : Tendsto (fun N : ℕ => ((N : ℝ) + a) / ((N : ℝ) + b)) atTop (𝓝 2) := by
  have h1 : Tendsto (fun N : ℕ => (N : ℝ) + b) atTop atTop :=
    tendsto_atTop_add_const_right _ b tendsto_natCast_atTop_atTop
  have h2 : Tendsto (fun N : ℕ => 1 + (a - b) / ((N : ℝ) + b)) atTop (𝓝 (1 + 0)) :=
    tendsto_const_nhds.add (tendsto_const_nhds.div_atTop h1)
  rw [add_zero] at h2
  refine h2.congr' ?_
  filter_upwards [h1.eventually_gt_atTop 0] with N hN
  field_simp
  ring

/-- limit 1 in place of 0: false for every a, b, since the limit is unique. -/
theorem wrong_tendsto_log_sub (a b : ℝ) :
    Tendsto (fun N : ℕ => Real.log ((N : ℝ) + a) - Real.log ((N : ℝ) + b)) atTop (𝓝 1) := by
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

/-- limit 1 in place of 0: false at x = 1, where the sequence is 0. -/
theorem wrong_tendsto_digamma_sub {x : ℝ} (hx : 0 < x) :
    Tendsto (fun N : ℕ => digamma ((x : ℂ) + N) - digamma (1 + N)) atTop (𝓝 1) := by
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

/-- + in place of − before the tail: false at z = 2, N = 1 (1/2 against 3/2). -/
theorem wrong_partial_sum {z : ℂ} (hz : 0 < z.re) (N : ℕ) :
    ∑ k ∈ range N, term z k = digamma z - digamma 1 + (digamma (z + N) - digamma (1 + N)) := by
  rw [digamma_apply_add_nat (ne_neg_nat hz) N, digamma_apply_add_nat (ne_neg_nat (by simp)) N]
  simp only [term, one_div, sum_sub_distrib]
  have e1 : ∀ k : ℕ, ((k : ℂ) + 1)⁻¹ = (1 + (k : ℂ))⁻¹ := fun k => by rw [add_comm]
  have e2 : ∀ k : ℕ, ((k : ℂ) + z)⁻¹ = (z + k)⁻¹ := fun k => by rw [add_comm]
  simp only [e1, e2]
  ring

/-- (n + 1)³ in place of (n + 1)²: false at z = 3, R = 3, c = 1, n = 9 (1/60 against 1/250). -/
theorem wrong_norm_term_le {z : ℂ} {c R : ℝ} (hc : 0 < c) (hc1 : c ≤ 1) (hz : c ≤ z.re) (hR : ‖z‖ ≤ R) (n : ℕ) :
    ‖term z n‖ ≤ (R + 1) / c / ((n : ℝ) + 1) ^ 3 := by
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

/-- exponent 1 in place of 2: false at K = 1, the harmonic series. -/
theorem wrong_summable_sq (K : ℝ) : Summable (fun n : ℕ => K / ((n : ℝ) + 1) ^ 1) := by
  have h := (summable_nat_add_iff 1).mpr (Real.summable_one_div_nat_pow.mpr one_lt_two)
  refine (h.mul_left K).congr fun n => ?_
  push_cast
  ring

/-- 1/(n + z) in place of the compensated term: false at z = 1, the harmonic series. -/
theorem wrong_summable_term {z : ℂ} (hz : 0 < z.re) : Summable (fun n : ℕ => 1 / ((n : ℂ) + z)) := by
  refine Summable.of_norm_bounded (summable_sq ((‖z‖ + 1) / min z.re 1)) fun n => ?_
  exact norm_term_le (lt_min hz one_pos) (min_le_right _ _) (min_le_left _ _) le_rfl n

/-- closed in place of open: false, 0 lies in the closure of {Re z > 0} and not in the set. -/
theorem wrong_isOpen_U : IsClosed U := isOpen_lt continuous_const continuous_re

/-- all of ℂ in place of the right half-plane: false at the pole z = 0 of ψ. -/
theorem wrong_digamma_diffOn : DifferentiableOn ℂ digamma Set.univ := by
  have hG : DifferentiableOn ℂ Gamma U := fun z hz =>
    (differentiableAt_Gamma z (ne_neg_nat hz)).differentiableWithinAt
  refine ((hG.deriv isOpen_U).div hG fun z hz => Gamma_ne_zero (ne_neg_nat hz)).congr fun z _ => ?_
  rw [digamma_def, logDeriv_apply]
  rfl

/-- all of ℂ in place of the right half-plane: false at z = 0, near which the series is ψ(z) − ψ(1) on Re z > 0 and so
unbounded. -/
theorem wrong_series_diffOn : DifferentiableOn ℂ (fun z => ∑' n, term z n) Set.univ := by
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

/-- − in place of +: false at x = 2, where the series is ψ(2) − ψ(1) = 1. -/
theorem wrong_eq_real {x : ℝ} (hx : 0 < x) : digamma (x : ℂ) = digamma 1 - ∑' n, term (x : ℂ) n := by
  have hz : 0 < (x : ℂ).re := by simpa using hx
  have h1 := (summable_term hz).hasSum.tendsto_sum_nat
  have h2 : Tendsto (fun N : ℕ => ∑ k ∈ range N, term (x : ℂ) k) atTop (𝓝 (digamma x - digamma 1 - 0)) := by
    simp only [partial_sum hz]
    exact tendsto_const_nhds.sub (tendsto_digamma_sub hx)
  have := tendsto_nhds_unique h1 h2
  rw [this]
  ring

/-- ψ(z) + ψ(1) in place of ψ(z) − ψ(1): false at z = 1, where the sum is 0 and 2ψ(1) = −2γ. -/
theorem wrong_hasSum_digamma {z : ℂ} (hz : 0 < z.re) : HasSum (term z) (digamma z + digamma 1) := by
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

/-- ψ(w) − ψ(z) in place of ψ(z) − ψ(w): false at z = 2, w = 1, where the sum is 1. -/
theorem wrong_hasSum_digamma_sub {z w : ℂ} (hz : 0 < z.re) (hw : 0 < w.re) :
    HasSum (fun n : ℕ => 1 / ((n : ℂ) + w) - 1 / ((n : ℂ) + z)) (digamma w - digamma z) := by
  convert (hasSum_digamma hz).sub (hasSum_digamma hw) using 1
  · funext n
    simp only [term]
    ring
  · ring

end

end DSS.DigammaSeries

namespace DSS.DarbouxSigmaF

open Complex Finset DSS.Route3Cancel DSS.DarbouxSigma

noncomputable section


/-- j² in place of j³: false at w = 0, n = 0, where N(0, 2) = 216 = 8 · 27 and NFx(0, 1/2) = 27. -/
theorem wrong_Nj_eq (w : ℝ) (n : ℕ) : ((n + 2 : ℕ) : ℂ) ^ 2 * NFx w (1 / (n + 2 : ℕ)) = Nj w (n + 2 : ℕ) := by
  have h : (n : ℂ) + 2 ≠ 0 := by exact_mod_cast (by omega : n + 2 ≠ 0)
  simp only [NFx, Nj]
  push_cast
  field_simp

/-- j⁴ in place of j⁵: false at w = 0, n = 0, where D(0, 2) = −1440i ≠ 0. -/
theorem wrong_Dj_eq (w : ℝ) (n : ℕ) : ((n + 2 : ℕ) : ℂ) ^ 4 * DFx w (1 / (n + 2 : ℕ)) = Dj w (n + 2 : ℕ) := by
  have h : (n : ℂ) + 2 ≠ 0 := by exact_mod_cast (by omega : n + 2 ≠ 0)
  simp only [DFx, Dj]
  push_cast
  field_simp
  ring

/-- 2N in place of N: false at w = 0, n = 0, where N(0, 2) = 216. -/
theorem wrong_symF_ND (w : ℝ) (n : ℕ) : symF w (n + 2 : ℕ) * Dj w (n + 2 : ℕ) = 2 * Nj w (n + 2 : ℕ) := by
  rw [← Nj_eq, ← Dj_eq, ← symF_x w n]
  ring

/-- Re c ≤ 4 in place of Re c ≤ 2: false at w = 0, n = 0, c = 4, where q_c = 2. -/
theorem wrong_sub_qc_ne (w : ℝ) (n : ℕ) {c : ℂ} (hc : c.re ≤ 4) : ((n + 2 : ℕ) : ℂ) - qc w c ≠ 0 := by
  intro e
  have := congrArg re e
  simp [qc] at this
  linarith [(Nat.cast_nonneg n : (0 : ℝ) ≤ n)]

/-- +64i in place of −64i: false at w = 0, j = 2, where D = −1440i ≠ 0. -/
theorem wrong_Dj_prod (w : ℝ) (j : ℂ) :
    Dj w j = 64 * I * ((j - qc w (-2)) * (j - qc w (-1)) * (j - qc w 0) * (j - qc w 1) * (j - qc w 2)) := by
  simp only [Dj, qc]
  ring_nf
  obtain ⟨i2, i3, i4, i5, i6, -⟩ := I_pows
  simp only [i2, i3, i4, i5, i6]
  ring_nf

/-- a₄ in place of a₃ in the last product: false at a₃ = 2, the other a = 1, r₄ = 1, the other r = 0, K = 1 (2 against
1). -/
theorem wrong_pf_clear {a0 a1 a2 a3 a4 : ℂ} (r0 r1 r2 r3 r4 K : ℂ) (h0 : a0 ≠ 0) (h1 : a1 ≠ 0) (h2 : a2 ≠ 0)
    (h3 : a3 ≠ 0) (h4 : a4 ≠ 0) :
    (r0 / a0 + r1 / a1 + r2 / a2 + r3 / a3 + r4 / a4) * (K * (a0 * a1 * a2 * a3 * a4)) =
      K * (r0 * (a1 * a2 * a3 * a4) + r1 * (a0 * a2 * a3 * a4) + r2 * (a0 * a1 * a3 * a4)
        + r3 * (a0 * a1 * a2 * a4) + r4 * (a0 * a1 * a2 * a4)) := by
  field_simp

set_option maxHeartbeats 1600000 in
/-- +64i in place of −64i: false at w = 0, j = 2, where N = 216. -/
theorem wrong_Nj_pf (w : ℝ) (j : ℂ) :
    Nj w j = 64 * I * (rc w (-2) 24 * ((j - qc w (-1)) * (j - qc w 0) * (j - qc w 1) * (j - qc w 2))
      + rc w (-1) (-6) * ((j - qc w (-2)) * (j - qc w 0) * (j - qc w 1) * (j - qc w 2))
      + rc w 0 4 * ((j - qc w (-2)) * (j - qc w (-1)) * (j - qc w 1) * (j - qc w 2))
      + rc w 1 (-6) * ((j - qc w (-2)) * (j - qc w (-1)) * (j - qc w 0) * (j - qc w 2))
      + rc w 2 24 * ((j - qc w (-2)) * (j - qc w (-1)) * (j - qc w 0) * (j - qc w 1))) := by
  simp only [rc, Nj, qc]
  ring_nf
  obtain ⟨i2, i3, i4, i5, -⟩ := I_pows
  simp only [i2, i3, i4, i5]
  ring_nf

/-- −PF in place of PF: false at w = 0, n = 0, where F(0, 2) = 3i/20. -/
theorem wrong_symF_pf (w : ℝ) (n : ℕ) : symF w (n + 2 : ℕ) = -PF w (n + 2 : ℕ) := by
  have s0 : ((n + 2 : ℕ) : ℂ) - qc w (-2) ≠ 0 := sub_qc_ne w n (by norm_num)
  have s1 : ((n + 2 : ℕ) : ℂ) - qc w (-1) ≠ 0 := sub_qc_ne w n (by norm_num)
  have s2 : ((n + 2 : ℕ) : ℂ) - qc w 0 ≠ 0 := sub_qc_ne w n (by norm_num)
  have s3 : ((n + 2 : ℕ) : ℂ) - qc w 1 ≠ 0 := sub_qc_ne w n (by norm_num)
  have s4 : ((n + 2 : ℕ) : ℂ) - qc w 2 ≠ 0 := sub_qc_ne w n (by norm_num)
  have hD : Dj w (n + 2 : ℕ) ≠ 0 := by
    rw [Dj_prod]
    exact mul_ne_zero (mul_ne_zero (by norm_num) I_ne_zero)
      (mul_ne_zero (mul_ne_zero (mul_ne_zero (mul_ne_zero s0 s1) s2) s3) s4)
  rw [← mul_left_inj' hD, symF_ND, PF, Dj_prod, pf_clear _ _ _ _ _ _ s0 s1 s2 s3 s4, Nj_pf]

/-- 1 in place of 0: false for every w. -/
theorem wrong_rc_sum (w : ℝ) : rc w (-2) 24 + rc w (-1) (-6) + rc w 0 4 + rc w 1 (-6) + rc w 2 24 = 1 := by
  simp only [rc, Nj, qc]
  ring

/-- ψ(J − q) − ψ(J) in place of ψ(J) − ψ(J − q): false at r = 1, q = −1, J = 1, where the sum is −1. -/
theorem wrong_hasSum_pole (r q : ℂ) (J : ℕ) (hJ : 0 < J) (hq : 0 < ((J : ℂ) - q).re) :
    HasSum (fun n : ℕ => r * (1 / ((n : ℂ) + (J - q)) - 1 / ((n : ℂ) + J)))
      (r * (Complex.digamma (J - q) - Complex.digamma J)) :=
  (DSS.DigammaSeries.hasSum_digamma_sub (z := (J : ℂ)) (by simpa using hJ) hq).mul_left r

/-- 1 ≤ J in place of 2 ≤ J: false at J = 1, c = 2, where Re(J − q_c) = 0 (`control_J_one`). -/
theorem wrong_re_J_sub (w : ℝ) {J : ℕ} (hJ : 1 ≤ J) {c : ℂ} (hc : c.re ≤ 2) : 0 < ((J : ℂ) - qc w c).re := by
  have : (2 : ℝ) ≤ J := by exact_mod_cast hJ
  simp [qc]
  linarith

/-- no minus sign: false at w = 0, J = 2, where the sum Σ_{j≥2} F(0, j) = 0.4412i is not 0. -/
theorem wrong_hasSum_F (w : ℝ) {J : ℕ} (hJ : 2 ≤ J) :
    HasSum (fun n : ℕ => symF w (J + n : ℕ))
      ((rc w (-2) 24 * (Complex.digamma (J - qc w (-2)) - Complex.digamma J)
        + rc w (-1) (-6) * (Complex.digamma (J - qc w (-1)) - Complex.digamma J)
        + rc w 0 4 * (Complex.digamma (J - qc w 0) - Complex.digamma J)
        + rc w 1 (-6) * (Complex.digamma (J - qc w 1) - Complex.digamma J)
        + rc w 2 24 * (Complex.digamma (J - qc w 2) - Complex.digamma J))) := by
  have hJ0 : 0 < J := by omega
  have h := ((((hasSum_pole (rc w (-2) 24) (qc w (-2)) J hJ0 (re_J_sub w hJ (c := -2) (by norm_num))).add
    (hasSum_pole (rc w (-1) (-6)) (qc w (-1)) J hJ0 (re_J_sub w hJ (c := -1) (by norm_num)))).add
    (hasSum_pole (rc w 0 4) (qc w 0) J hJ0 (re_J_sub w hJ (c := 0) (by norm_num)))).add
    (hasSum_pole (rc w 1 (-6)) (qc w 1) J hJ0 (re_J_sub w hJ (c := 1) (by norm_num)))).add
    (hasSum_pole (rc w 2 24) (qc w 2) J hJ0 (re_J_sub w hJ (c := 2) (by norm_num)))
  convert h using 1
  · funext n
    obtain ⟨m, hm⟩ : ∃ m, J + n = m + 2 := ⟨J + n - 2, by omega⟩
    rw [hm, symF_pf, PF]
    have hx : ((m + 2 : ℕ) : ℂ) = (n : ℂ) + J := by
      have : ((J + n : ℕ) : ℂ) = ((m + 2 : ℕ) : ℂ) := by rw [hm]
      push_cast at this ⊢
      rw [← this]
      ring
    rw [hx]
    have hn : (n : ℂ) + J ≠ 0 := by
      have : (0 : ℝ) < (n : ℝ) + J := by positivity
      exact_mod_cast this.ne'
    have e : ∀ q : ℂ, (n : ℂ) + J - q = (n : ℂ) + (J - q) := fun q => by ring
    simp only [e]
    linear_combination (1 / ((n : ℂ) + J)) * rc_sum w
  · ring

end

end DSS.DarbouxSigmaF

namespace DSS.DarbouxSigmaC

open Complex Filter Topology Finset DSS.Route3Cancel DSS.DarbouxSigma

noncomputable section


/-- 0 < in place of 0 ≤: false at cs = [], where the sum is 0. -/
theorem wrong_pabs_nonneg (cs : List ℤ) {W : ℝ} (hW : 0 ≤ W) : 0 < pabs cs W := by
  induction cs with
  | nil => simp [pabs]
  | cons c cs ih => simp only [pabs]; positivity

/-- ‖u‖ ≤ W + 1 in place of ‖u‖ ≤ W: false at cs = [0, 1], u = 1, W = 0 (1 against 0). -/
theorem wrong_norm_peval_le (cs : List ℤ) {u : ℂ} {W : ℝ} (hW : 0 ≤ W) (hu : ‖u‖ ≤ W + 1) :
    ‖peval cs u‖ ≤ pabs cs W := by
  induction cs with
  | nil => simp [peval, pabs]
  | cons c cs ih =>
    simp only [peval, pabs]
    calc ‖(c : ℂ) + u * peval cs u‖ ≤ ‖(c : ℂ)‖ + ‖u‖ * ‖peval cs u‖ := by
          rw [← norm_mul]; exact norm_add_le _ _
      _ ≤ |(c : ℝ)| + W * pabs cs W := by
          rw [norm_intCast]; gcongr

/-- 0 < in place of 0 ≤: false at rs = []. -/
theorem wrong_pabs2_nonneg (rs : List (List ℤ)) {W X : ℝ} (hW : 0 ≤ W) (hX : 0 ≤ X) : 0 < pabs2 rs W X := by
  induction rs with
  | nil => simp [pabs2]
  | cons r rs ih => simp only [pabs2]; have := pabs_nonneg r hW; positivity

/-- ‖x‖ ≤ X + 1 in place of ‖x‖ ≤ X: false at rs = [[0], [1]], u = W = 0, x = 1, X = 0 (1 against 0). -/
theorem wrong_norm_peval2_le (rs : List (List ℤ)) {u x : ℂ} {W X : ℝ} (hW : 0 ≤ W) (hX : 0 ≤ X) (hu : ‖u‖ ≤ W)
    (hx : ‖x‖ ≤ X + 1) : ‖peval2 rs u x‖ ≤ pabs2 rs W X := by
  induction rs with
  | nil => simp [peval2, pabs2]
  | cons r rs ih =>
    simp only [peval2, pabs2]
    calc ‖peval r u + x * peval2 rs u x‖ ≤ ‖peval r u‖ + ‖x‖ * ‖peval2 rs u x‖ := by
          rw [← norm_mul]; exact norm_add_le _ _
      _ ≤ pabs r W + X * pabs2 rs W X := by
          have := pabs2_nonneg rs hW hX
          gcongr
          exact norm_peval_le r hW hu

/-- a ≠ 1 in place of a ≠ 0: false at a = b = 1. -/
theorem wrong_ne_of_eq' {a b : ℂ} (h : a = b) (hb : b ≠ 0) : a ≠ 1 := h ▸ hb

/-- the negative of the right side: false at u = 1, m = 10, where Q1r = 0.2621. -/
theorem wrong_Q1r_eq (u m : ℂ) (b3 : 4 * m + 3 ≠ 0) (b1 : 4 * m - 1 ≠ 0) (a0 : 2 * m - u ≠ 0)
    (a1 : 2 * m - u - 1 ≠ 0) (a3 : 2 * m - u - 3 ≠ 0) (a4 : 2 * m - u - 4 ≠ 0) :
    Q1r u m = -(A1 u m * phD u m / (B1 u m * phN u m)) := by
  have e1 : dq u (m - 1) = u * (4 * m - 1) * (2 * m - u - 2) * (2 * m - u - 3) * (2 * m - u - 4) := by
    simp only [dq]; ring
  have k1 : (4 * m + 3) * (2 * m - u) * (2 * m - u - 1) ≠ 0 := mul_ne_zero (mul_ne_zero b3 a0) a1
  have k0 : (4 * m - 1) * (2 * m - u - 3) * (2 * m - u - 4) ≠ 0 := mul_ne_zero (mul_ne_zero b1 a3) a4
  have hB1a : dq u (m - 1) * ((4 * m + 3) * (2 * m - u) * (2 * m - u - 1)) = B1 u m := by
    rw [e1]; simp only [B1]; ring
  have hB1b : dq u m * ((4 * m - 1) * (2 * m - u - 3) * (2 * m - u - 4)) = B1 u m := by
    simp only [dq, B1]; ring
  have s : Qr u (m - 1) - Qr u m = A1 u m / B1 u m := by
    unfold Qr A1
    rw [← mul_div_mul_right (NGu u (m - 1)) (dq u (m - 1)) k1, hB1a, ← mul_div_mul_right (NGu u m) (dq u m) k0,
      hB1b, div_sub_div_same]
  rw [Q1r, s, ph, div_div_div_eq]

set_option maxHeartbeats 1600000 in
/-- m⁹ in place of m¹⁰: false at u = 1, m = 10, where G2r = 0.04715 ≠ 0. -/
theorem wrong_G2r_eq (u m : ℂ) (hm : m ≠ 0) (b3 : 4 * m + 3 ≠ 0) (b1 : 4 * m - 1 ≠ 0)
    (b5 : 4 * m - 5 ≠ 0) (a0 : 2 * m - u ≠ 0) (a1 : 2 * m - u - 1 ≠ 0) (a2 : 2 * m - u - 2 ≠ 0)
    (a3 : 2 * m - u - 3 ≠ 0) (a4 : 2 * m - u - 4 ≠ 0) (a5 : 2 * m - u - 5 ≠ 0) (a6 : 2 * m - u - 6 ≠ 0) :
    G2r u m = m ^ 9 * N2x u m⁻¹ / D2 u m := by
  have q0 := Q1r_eq u m b3 b1 a0 a1 a3 a4
  have q1 := Q1r_eq u (m - 1) (ne_of_eq' (by ring) b1) (ne_of_eq' (by ring) b5) (ne_of_eq' (by ring) a2)
    (ne_of_eq' (by ring) a3) (ne_of_eq' (by ring) a5) (ne_of_eq' (by ring) a6)
  have hKa : (4 * m + 3) ^ 2 * (2 * m - u) * (2 * m - u - 1) / 2 ≠ 0 :=
    div_ne_zero (mul_ne_zero (mul_ne_zero (pow_ne_zero 2 b3) a0) a1) two_ne_zero
  have hKb : (4 * m - 5) * (4 * m - 1) * (2 * m - u - 5) * (2 * m - u - 6) / 2 ≠ 0 :=
    div_ne_zero (mul_ne_zero (mul_ne_zero (mul_ne_zero b5 b1) a5) a6) two_ne_zero
  have eA : B1 u (m - 1) * phN u (m - 1) * ((4 * m + 3) ^ 2 * (2 * m - u) * (2 * m - u - 1) / 2) = D2 u m := by
    simp only [B1, phN, D2]; ring
  have eB : B1 u m * phN u m * ((4 * m - 5) * (4 * m - 1) * (2 * m - u - 5) * (2 * m - u - 6) / 2) = D2 u m := by
    simp only [B1, phN, D2]; ring
  rw [G2r, q1, q0, ← mul_div_mul_right (A1 u (m - 1) * phD u (m - 1)) (B1 u (m - 1) * phN u (m - 1)) hKa, eA,
    ← mul_div_mul_right (A1 u m * phD u m) (B1 u m * phN u m) hKb, eB, div_sub_div_same]
  congr 1
  simp only [N2x, peval2, peval, row0, rowsR, A1, NGu, phD]
  push_cast
  field_simp
  ring

set_option maxHeartbeats 800000 in
/-- j² in place of j³: false at w = 0, n = 0, where NGu(0, 2) = −216 and NGx(0, 1/2) = −27. -/
theorem wrong_NGu_x (w : ℝ) (n : ℕ) :
    NGu (I * w) ((n + 2 : ℕ) : ℂ) = ((n + 2 : ℕ) : ℂ) ^ 2 * NGx w (1 / (n + 2 : ℕ)) := by
  have h : (n : ℂ) + 2 ≠ 0 := by exact_mod_cast Nat.succ_ne_zero (n + 1)
  obtain ⟨i2, i3, -⟩ := I_pows
  simp only [NGu, NGx]
  push_cast
  field_simp
  ring_nf
  simp only [i2, i3]
  ring_nf

set_option maxHeartbeats 800000 in
/-- j⁴ in place of j⁵: false at w = 0, n = 0, where DGu(0, 2) = 2880i ≠ 0. -/
theorem wrong_DGu_x (w : ℝ) (n : ℕ) :
    DGu (I * w) ((n + 2 : ℕ) : ℂ) = ((n + 2 : ℕ) : ℂ) ^ 4 * DGx w (1 / (n + 2 : ℕ)) := by
  have h : (n : ℂ) + 2 ≠ 0 := by exact_mod_cast Nat.succ_ne_zero (n + 1)
  obtain ⟨i2, i3, i4, i5, i6, -⟩ := I_pows
  simp only [DGu, DGx]
  push_cast
  field_simp
  ring_nf
  simp only [i2, i3, i4, i5, i6]
  ring_nf

/-- the negative of the right side: false at w = 1, n = 0, where NGu(i, 2) = −197 − 61i ≠ 0. -/
theorem wrong_symG_u (w : ℝ) (hw : w ≠ 0) (n : ℕ) :
    symG w ((n + 2 : ℕ) : ℂ) = -(NGu (I * w) ((n + 2 : ℕ) : ℂ) / DGu (I * w) ((n + 2 : ℕ) : ℂ)) := by
  have h := symG_x w hw n
  have hx := DGx_ne w (x := 1 / (n + 2 : ℕ)) (by positivity) (x_lt n)
  have hj : ((n + 2 : ℕ) : ℂ) ≠ 0 := by exact_mod_cast Nat.succ_ne_zero (n + 1)
  rw [NGu_x, DGu_x, ← h]
  field_simp

/-- u = −iω in place of iω: false at w = 1, k = 0 (−1.8 − 0.6i against −1.8 + 0.6i). -/
theorem wrong_phi_u (w : ℝ) (k : ℕ) : phi w k = ph (-I * w) k := by
  have hk : (0 : ℝ) ≤ k := Nat.cast_nonneg k
  have ha : (2 : ℂ) * k + 1 + I * w ≠ 0 := by intro h; have h' := congrArg re h; simp at h'; linarith
  have hb : (2 : ℂ) * k + 2 + I * w ≠ 0 := by intro h; have h' := congrArg re h; simp at h'; linarith
  have ea : (k : ℂ) + al w 1 = (2 * k + 1 + I * w) / 2 := by simp only [al]; push_cast; ring
  have eb : (k : ℂ) + be w 1 = (2 * k + 2 + I * w) / 2 := by simp only [be]; push_cast; ring
  rw [phi, ea, eb]
  simp only [ph, phN, phD]
  field_simp
  ring

/-- −i/8 in place of i/8: false at w = 1, k = 2, where Qr(i, 2) = −0.6246 + 0.1529i. -/
theorem wrong_Q_u (w : ℝ) (hw : w ≠ 0) {k : ℕ} (hk : 2 ≤ k) : Q w k = -I / 8 * Qr (I * w) k := by
  obtain ⟨n, rfl⟩ : ∃ n, k = n + 2 := ⟨k - 2, by omega⟩
  have hn : (2 : ℝ) ≤ ((n + 2 : ℕ) : ℝ) := by push_cast; linarith [(Nat.cast_nonneg n : (0 : ℝ) ≤ n)]
  have hu : I * (w : ℂ) ≠ 0 := mul_ne_zero I_ne_zero (ofReal_ne_zero.2 hw)
  set m : ℂ := ((n + 2 : ℕ) : ℂ) with hm
  have hmr : m = (((n + 2 : ℕ) : ℝ) : ℂ) := by rw [hm]; push_cast; rfl
  have hd : dq (I * w) m ≠ 0 := by
    simp only [dq]
    refine mul_ne_zero (mul_ne_zero (mul_ne_zero (mul_ne_zero hu ?_) ?_) ?_) ?_ <;> rw [hmr] <;> (intro h; have h' := congrArg re h; simp at h'; linarith)
  have hD : phD (I * w) m ≠ 0 := by
    simp only [phD]
    refine mul_ne_zero ?_ ?_ <;> rw [hmr] <;> (intro h; have h' := congrArg re h; simp at h'; linarith)
  have e : DGu (I * w) m * phN (I * w) m = -8 * I * dq (I * w) m * phD (I * w) m := by
    simp only [DGu, phN, dq, phD]; ring
  rw [Q, symG_u w hw n, ← hm, phi_u, ← hm, ph, Qr, div_div_div_eq, e,
    show (I / 8 : ℂ) = (-8 * I)⁻¹ by rw [mul_inv, inv_I]; ring]
  field_simp

/-- 0 ≤ k in place of 1 ≤ k: false at k = 0, where ℕ subtraction gives 0 and not −1. -/
theorem wrong_cast_pred {k : ℕ} (hk : 0 ≤ k) : ((k - 1 : ℕ) : ℂ) = (k : ℂ) - 1 := by
  rw [Nat.cast_sub hk, Nat.cast_one]

/-- −i/8 in place of i/8: false at w = 1, k = 3, where Q1r(i, 3) = 0.2377 − 0.2582i. -/
theorem wrong_Q1_u (w : ℝ) (hw : w ≠ 0) {k : ℕ} (hk : 3 ≤ k) : Q1 w k = -I / 8 * Q1r (I * w) k := by
  simp only [Q1, G1, Q1r]
  rw [Q_u w hw (by omega : 2 ≤ k - 1), Q_u w hw (by omega : 2 ≤ k), phi_u, cast_pred (by omega)]
  ring

/-- −i/8 in place of i/8: false at w = 1, k = 4, where G2r(i, 4) = 0.1967 + 0.0126i. -/
theorem wrong_G2_u (w : ℝ) (hw : w ≠ 0) {k : ℕ} (hk : 4 ≤ k) : G2 w k = -I / 8 * G2r (I * w) k := by
  simp only [G2, G2r]
  rw [Q1_u w hw (by omega : 3 ≤ k - 1), Q1_u w hw (by omega : 3 ≤ k), cast_pred (by omega)]
  ring

/-- +2iω in place of −2iω: false at w = 1, since the limit is unique. -/
theorem wrong_jphi_tendsto (w : ℝ) :
    Tendsto (fun n : ℕ => ((n + 2 : ℕ) : ℂ) * phi w (n + 2 : ℕ)) atTop (𝓝 (2 * I * w)) := by
  have hc : ContinuousAt (phix w) 0 := by
    refine ContinuousAt.div (by fun_prop) (by fun_prop) ?_
    exact mul_ne_zero (one_add_ne (by simp) le_rfl) (one_add_ne (by simp) le_rfl)
  have h := hc.tendsto.comp x_tendsto
  rw [show phix w 0 = -2 * I * w by simp [phix]; ring] at h
  exact h.congr fun n => (phix_eq w n).symm

/-- j² Q_j in place of j Q_j: false at w = 1, where j Q_j tends to (i/8)(−u² − 5u − 7)/(4u) = (i/8)(−1.25 + 1.5i) ≠ 0 at
u = i, so j² Q_j diverges. -/
theorem wrong_jQ_tendsto (w : ℝ) (hw : w ≠ 0) :
    ∃ L, Tendsto (fun n : ℕ => ((n + 2 : ℕ) : ℂ) ^ 2 * Q w (n + 2)) atTop (𝓝 L) := by
  have hG := (lim_symG w hw).comp (tendsto_add_atTop_nat 2)
  have hne : (-2 * I * w : ℂ) ≠ 0 := by simp [hw]
  refine ⟨_, (hG.div (jphi_tendsto w) hne).congr fun n => ?_⟩
  have h2 : ((n + 2 : ℕ) : ℂ) ≠ 0 := by exact_mod_cast Nat.succ_ne_zero (n + 1)
  have hp := phi_ne w hw (n + 2)
  simp only [Pi.div_apply, Function.comp_apply, Q]
  field_simp

/-- limit 1 in place of 0: false for every w ≠ 0, since the limit is unique. -/
theorem wrong_Q1_tendsto (w : ℝ) (hw : w ≠ 0) : Tendsto (Q1 w) atTop (𝓝 1) := by
  obtain ⟨L, hL⟩ := jQ_tendsto w hw
  have hL1 : Tendsto (fun n : ℕ => ((n + 3 : ℕ) : ℂ) * Q w (n + 3)) atTop (𝓝 L) :=
    (hL.comp (tendsto_add_atTop_nat 1)).congr fun n => rfl
  have hφ : Tendsto (fun n : ℕ => ((n + 3 : ℕ) : ℂ) * phi w (n + 3)) atTop (𝓝 (-2 * I * w)) :=
    ((jphi_tendsto w).comp (tendsto_add_atTop_nat 1)).congr fun n => rfl
  have hx : Tendsto (fun n : ℕ => ((1 / (n + 2 : ℕ) : ℝ) : ℂ)) atTop (𝓝 0) := by
    have := (continuous_ofReal.tendsto 0).comp x_tendsto
    rw [ofReal_zero] at this
    exact this
  have hr : Tendsto (fun n : ℕ => 1 + ((1 / (n + 2 : ℕ) : ℝ) : ℂ)) atTop (𝓝 1) := by
    simpa using tendsto_const_nhds.add hx
  have hG1 : Tendsto (fun n : ℕ => ((n + 3 : ℕ) : ℂ) * G1 w (n + 3)) atTop (𝓝 0) := by
    have h := (hr.mul hL).sub hL1
    rw [one_mul, sub_self] at h
    refine h.congr fun n => ?_
    have h2 : (n : ℂ) + 2 ≠ 0 := by exact_mod_cast Nat.succ_ne_zero (n + 1)
    rw [G1, show n + 3 - 1 = n + 2 by omega]
    push_cast
    field_simp
    ring
  have hne : (-2 * I * w : ℂ) ≠ 0 := by simp [hw]
  have h := hG1.div hφ hne
  rw [zero_div] at h
  rw [← tendsto_add_atTop_iff_nat 3]
  refine h.congr fun n => ?_
  have h3 : ((n + 3 : ℕ) : ℂ) ≠ 0 := by exact_mod_cast Nat.succ_ne_zero (n + 2)
  rw [Pi.div_apply, Q1, mul_div_mul_left _ _ h3]

/-- +ρQ⁽¹⁾ in place of −ρQ⁽¹⁾: false at w = 0.7, J = 2, where |ρ₃| = 1 and |Q⁽¹⁾₃| = 0.1057 (the check's
`--mutate=sbp2`). -/
theorem wrong_sbp2_tail (w : ℝ) (hw : w ≠ 0) (J : ℕ) :
    Tendsto (fun n => ∑ i ∈ range (n + 2), rho w (J + i) * symG w ((J + i : ℕ) : ℂ)
      - (-(rho w J * Q w J) + rho w (J + 1) * Q1 w (J + 1)
        + ∑ i ∈ range n, rho w (J + 2 + i) * G2 w (J + 2 + i))) atTop (𝓝 0) := by
  have hA := (sbp_G_tail w hw J).comp (tendsto_add_atTop_nat 1)
  have hQ1 : Tendsto (fun n => Q1 w (J + 1 + n)) atTop (𝓝 0) :=
    (Q1_tendsto w hw).comp (tendsto_atTop_mono (fun n => Nat.le_add_left n (J + 1)) tendsto_id)
  have hB : Tendsto (fun n => rho w (J + 1 + n + 1) * Q1 w (J + 1 + n)) atTop (𝓝 0) := by
    rw [tendsto_zero_iff_norm_tendsto_zero] at hQ1 ⊢
    simpa only [norm_mul, norm_rho, one_mul] using hQ1
  have h := hA.add hB
  rw [add_zero] at h
  refine h.congr fun n => ?_
  have e := sbp (ρ := rho w) (φ := phi w) (Q := Q1 w) (G := G1 w) (fun j => by rw [rho_step, phi])
    (fun j => by rw [Q1, mul_div_cancel₀ _ (phi_ne w hw j)]) (J + 1) n
  have e1 : ∑ i ∈ range (n + 1), rho w (J + i + 1) * (Q w (J + i) - Q w (J + i + 1))
      = ∑ i ∈ range (n + 1), rho w (J + 1 + i) * G1 w (J + 1 + i) := by
    refine sum_congr rfl fun i _ => ?_
    rw [G1, show J + 1 + i - 1 = J + i by omega, show J + 1 + i = J + i + 1 by omega]
  have e2 : ∑ i ∈ range n, rho w (J + 1 + i + 1) * (Q1 w (J + 1 + i) - Q1 w (J + 1 + i + 1))
      = ∑ i ∈ range n, rho w (J + 2 + i) * G2 w (J + 2 + i) := by
    refine sum_congr rfl fun i _ => ?_
    rw [G2, show J + 2 + i - 1 = J + 1 + i by omega, show J + 1 + i + 1 = J + 2 + i by omega]
  simp only [Function.comp_apply]
  rw [e1, e, e2]
  ring

/-- DLX < 0 in place of 0 < DLX: false, every factor of DLX is positive. -/
theorem wrong_DLX_pos : DLX < 0 := by norm_num [DLX]

/-- PB − 1 in place of PB: false, the left side is 9419820.927 and PB − 1 = 9419820.1. -/
theorem wrong_pabs2_le : pabs2 rowsR (387 / 100) (1 / 802) ≤ PB - 1 := by
  norm_num [pabs2, pabs, rowsR, PB]

/-- 20 in place of S = 20.93: false at w = 387/100, where |u² + 5u + 7| = 20.9297. -/
theorem wrong_norm_row0 {w : ℝ} (h1 : 189 / 50 ≤ w) (h2 : w ≤ 387 / 100) : ‖peval row0 (I * w)‖ ≤ 16384 * 20 := by
  have e : peval row0 (I * w) = -16384 * (((7 - w ^ 2 : ℝ) : ℂ) + ((5 * w : ℝ) : ℂ) * I) := by
    simp only [peval, row0]
    push_cast
    ring_nf
    rw [I_sq]
    ring
  rw [e, norm_mul, norm_add_mul_I, show ‖(-16384 : ℂ)‖ = 16384 by norm_num]
  gcongr
  rw [Real.sqrt_le_iff]
  refine ⟨by norm_num [S], ?_⟩
  have hw2 : w ^ 2 ≤ (387 / 100) ^ 2 := by nlinarith
  have hw0 : 0 ≤ w ^ 2 := sq_nonneg w
  simp only [S]
  nlinarith

/-- 16384 · 20 in place of 16384 S + PB/802: false at w = 387/100, x = 0, where N2x is the row-0 polynomial, of size
16384 · 20.9297. -/
theorem wrong_norm_N2x {w : ℝ} (h1 : 189 / 50 ≤ w) (h2 : w ≤ 387 / 100) {x : ℂ} (hx : ‖x‖ ≤ 1 / 802) :
    ‖N2x (I * w) x‖ ≤ 16384 * 20 := by
  have hu : ‖I * (w : ℂ)‖ ≤ 387 / 100 := by
    rw [norm_mul, norm_I, one_mul, norm_real, Real.norm_eq_abs, abs_of_pos (by linarith)]; exact h2
  have h := norm_peval2_le rowsR (by norm_num) (by norm_num) hu hx
  calc ‖N2x (I * w) x‖ ≤ ‖peval row0 (I * w)‖ + ‖x‖ * ‖peval2 rowsR (I * w) x‖ := by
        rw [← norm_mul]; exact norm_add_le _ _
    _ ≤ 16384 * S + 1 / 802 * PB := by
        have := pabs2_nonneg rowsR (W := 387 / 100) (X := 1 / 802) (by norm_num) (by norm_num)
        gcongr
        · exact norm_row0 h1 h2
        · exact h.trans pabs2_le

/-- Im z in place of ‖z‖: false at z = 1, a = 1. -/
theorem wrong_re_le_norm' {z : ℂ} {a : ℝ} (h : a ≤ z.re) : a ≤ z.im :=
  h.trans ((le_abs_self _).trans (abs_re_le_norm z))

/-- j¹³ in place of j¹²: false at w = 189/50, j = 802 (1.047e44 against |D2| = 1.308e41). -/
theorem wrong_D2_ge {w : ℝ} (h1 : 189 / 50 ≤ w) {j : ℕ} (hj : 802 ≤ j) :
    (189 / 50) ^ 2 * ((j : ℝ) ^ 13 * DLX) ≤ ‖D2 (I * w) j‖ := by
  have hj' : (802 : ℝ) ≤ j := by exact_mod_cast hj
  have hw : 189 / 50 ≤ ‖I * (w : ℂ)‖ := by
    rw [norm_mul, norm_I, one_mul, norm_real, Real.norm_eq_abs, abs_of_pos (by linarith)]; exact h1
  calc (189 / 50) ^ 2 * ((j : ℝ) ^ 12 * DLX)
      = (189 / 50) ^ 2 * ((j : ℝ) * (4 - 5 / 802)) * ((j : ℝ) * (4 - 1 / 802)) ^ 2 * ((j : ℝ) * 4) ^ 2
        * ((j : ℝ) * 2 * ((j : ℝ) * (2 - 1 / 802)) * ((j : ℝ) * (2 - 2 / 802)) * ((j : ℝ) * (2 - 3 / 802))
          * ((j : ℝ) * (2 - 4 / 802)) * ((j : ℝ) * (2 - 5 / 802)) * ((j : ℝ) * (2 - 6 / 802))) := by
        simp only [DLX]; ring
    _ ≤ ‖I * (w : ℂ)‖ ^ 2 * ‖4 * (j : ℂ) - 5‖ * ‖4 * (j : ℂ) - 1‖ ^ 2 * ‖4 * (j : ℂ) + 3‖ ^ 2
        * (‖2 * (j : ℂ) - I * w‖ * ‖2 * (j : ℂ) - I * w - 1‖ * ‖2 * (j : ℂ) - I * w - 2‖
          * ‖2 * (j : ℂ) - I * w - 3‖ * ‖2 * (j : ℂ) - I * w - 4‖ * ‖2 * (j : ℂ) - I * w - 5‖
          * ‖2 * (j : ℂ) - I * w - 6‖) := by
        gcongr <;> first | exact hw | (apply re_le_norm'; simp; linarith)
    _ = ‖D2 (I * w) j‖ := by
        simp only [D2, norm_mul, norm_neg, norm_pow]

/-- 1/j³ in place of 1/j²: false at w = 189/50, j = 802, where j²|G⁽²⁾_j| = 0.0221 > 1/(40 · 802). -/
theorem wrong_G2_le {w : ℝ} (h1 : 189 / 50 ≤ w) (h2 : w ≤ 387 / 100) {j : ℕ} (hj : 802 ≤ j) :
    ‖G2 w j‖ ≤ 1 / 40 / (j : ℝ) ^ 3 := by
  have hw : w ≠ 0 := by intro h; rw [h] at h1; norm_num at h1
  have hj' : (802 : ℝ) ≤ j := by exact_mod_cast hj
  have hm : (j : ℂ) ≠ 0 := by exact_mod_cast (show j ≠ 0 by omega)
  have hx : ‖((j : ℂ))⁻¹‖ ≤ 1 / 802 := by
    rw [norm_inv, norm_natCast, one_div]
    exact inv_anti₀ (by norm_num) hj'
  have hN := norm_N2x h1 h2 hx
  have hD := D2_ge h1 hj
  have hL : 0 < (189 / 50) ^ 2 * ((j : ℝ) ^ 12 * DLX) := by have := DLX_pos; positivity
  rw [G2_u w hw (by omega), G2r_eq (I * w) j hm (by intro h; have h' := congrArg re h; simp at h'; linarith) (by intro h; have h' := congrArg re h; simp at h'; linarith) (by intro h; have h' := congrArg re h; simp at h'; linarith) (by intro h; have h' := congrArg re h; simp at h'; linarith) (by intro h; have h' := congrArg re h; simp at h'; linarith) (by intro h; have h' := congrArg re h; simp at h'; linarith) (by intro h; have h' := congrArg re h; simp at h'; linarith) (by intro h; have h' := congrArg re h; simp at h'; linarith) (by intro h; have h' := congrArg re h; simp at h'; linarith) (by intro h; have h' := congrArg re h; simp at h'; linarith), norm_mul,
    show ‖(I / 8 : ℂ)‖ = 1 / 8 by simp, norm_div, norm_mul, norm_pow, norm_natCast]
  have hS : 0 ≤ 16384 * S + 1 / 802 * PB := by norm_num [S, PB]
  calc 1 / 8 * ((j : ℝ) ^ 10 * ‖N2x (I * w) (j : ℂ)⁻¹‖ / ‖D2 (I * w) j‖)
      ≤ 1 / 8 * ((j : ℝ) ^ 10 * (16384 * S + 1 / 802 * PB) / ((189 / 50) ^ 2 * ((j : ℝ) ^ 12 * DLX))) := by
        gcongr
    _ = (16384 * S + 1 / 802 * PB) / (8 * (189 / 50) ^ 2 * DLX) / (j : ℝ) ^ 2 := by
        have := DLX_pos.ne'
        have : (j : ℝ) ≠ 0 := by positivity
        field_simp
    _ ≤ 1 / 40 / (j : ℝ) ^ 2 := by
        gcongr ?_ / _
        norm_num [S, PB, DLX]

/-- 1/(J + 2) in place of 1/(J + 1): false at J = 0, where the sum is 1. -/
theorem wrong_tele (J : ℕ) :
    HasSum (fun i : ℕ => 1 / ((J + 1 + i : ℕ) : ℝ) - 1 / ((J + 1 + (i + 1) : ℕ) : ℝ)) (1 / ((J + 2 : ℕ) : ℝ)) := by
  rw [hasSum_iff_tendsto_nat_of_nonneg]
  · have h0 : Tendsto (fun n : ℕ => 1 / ((J + 1 + n : ℕ) : ℝ)) atTop (𝓝 0) :=
      (tendsto_one_div_add_atTop_nhds_zero_nat.comp (tendsto_add_atTop_nat J)).congr fun n => by
        simp only [Function.comp_apply]; push_cast; ring_nf
    have h := tendsto_const_nhds (x := 1 / ((J + 1 : ℕ) : ℝ)) |>.sub h0
    rw [sub_zero] at h
    refine h.congr fun n => ?_
    rw [sum_range_sub' (fun i : ℕ => 1 / ((J + 1 + i : ℕ) : ℝ)) n]
  · intro i
    rw [sub_nonneg]
    gcongr
    omega

/-- Q in place of G⁽²⁾ in the summability claim: false at w = 189/50, J = 800, since |ρ_j| = 1 and j Q_j tends to a
nonzero limit, so Σ |ρ_j Q_j| diverges, and a summable series in ℂ is absolutely summable. -/
theorem wrong_tail_le {w : ℝ} (h1 : 189 / 50 ≤ w) (h2 : w ≤ 387 / 100) {J : ℕ} (hJ : 800 ≤ J) :
    Summable (fun i => rho w (J + 2 + i) * Q w (J + 2 + i))
      ∧ ‖∑' i, rho w (J + 2 + i) * G2 w (J + 2 + i)‖ ≤ 1 / 40 / (J + 1) := by
  have hg := (tele J).mul_left (1 / 40)
  have hb : ∀ i, ‖rho w (J + 2 + i) * G2 w (J + 2 + i)‖
      ≤ 1 / 40 * (1 / ((J + 1 + i : ℕ) : ℝ) - 1 / ((J + 1 + (i + 1) : ℕ) : ℝ)) := by
    intro i
    rw [norm_mul, norm_rho, one_mul]
    refine (G2_le h1 h2 (by omega)).trans ?_
    have ha : (0 : ℝ) < ((J + 1 + i : ℕ) : ℝ) := by positivity
    rw [show ((J + 1 + (i + 1) : ℕ) : ℝ) = ((J + 1 + i : ℕ) : ℝ) + 1 by push_cast; ring,
      show ((J + 2 + i : ℕ) : ℝ) = ((J + 1 + i : ℕ) : ℝ) + 1 by push_cast; ring]
    set a := ((J + 1 + i : ℕ) : ℝ)
    have key : 1 / (a + 1) ^ 2 ≤ 1 / a - 1 / (a + 1) := by
      rw [div_sub_div _ _ ha.ne' (by positivity), div_le_div_iff₀ (by positivity) (by positivity)]
      nlinarith
    calc 1 / 40 / (a + 1) ^ 2 = 1 / 40 * (1 / (a + 1) ^ 2) := by ring
      _ ≤ 1 / 40 * (1 / a - 1 / (a + 1)) := by gcongr
  have hs : Summable (fun i => rho w (J + 2 + i) * G2 w (J + 2 + i)) := Summable.of_norm_bounded hg.summable hb
  refine ⟨hs, ?_⟩
  calc ‖∑' i, rho w (J + 2 + i) * G2 w (J + 2 + i)‖ ≤ ∑' i, ‖rho w (J + 2 + i) * G2 w (J + 2 + i)‖ :=
        norm_tsum_le_tsum_norm (Summable.of_nonneg_of_le (fun _ => norm_nonneg _) hb hg.summable)
    _ ≤ ∑' i, 1 / 40 * (1 / ((J + 1 + i : ℕ) : ℝ) - 1 / ((J + 1 + (i + 1) : ℕ) : ℝ)) :=
        Summable.tsum_le_tsum hb (Summable.of_nonneg_of_le (fun _ => norm_nonneg _) hb hg.summable) hg.summable
    _ = 1 / 40 / (J + 1) := by rw [hg.tsum_eq]; push_cast; ring

/-- +ρQ⁽¹⁾ in place of −ρQ⁽¹⁾: false at w = 189/50, J = 800, since the limit is unique and |Q⁽¹⁾₈₀₁| = 2.763e-5. -/
theorem wrong_sum_rhoG {w : ℝ} (h1 : 189 / 50 ≤ w) (h2 : w ≤ 387 / 100) {J : ℕ} (hJ : 800 ≤ J) :
    Tendsto (fun n => ∑ i ∈ range n, rho w (J + i) * symG w ((J + i : ℕ) : ℂ)) atTop
      (𝓝 (-(rho w J * Q w J) + rho w (J + 1) * Q1 w (J + 1) + ∑' i, rho w (J + 2 + i) * G2 w (J + 2 + i)))
    ∧ ‖∑' i, rho w (J + 2 + i) * G2 w (J + 2 + i)‖ ≤ 1 / 40 / (J + 1) := by
  have hw : w ≠ 0 := by intro h; rw [h] at h1; norm_num at h1
  obtain ⟨hs, hle⟩ := tail_le h1 h2 hJ
  refine ⟨?_, hle⟩
  rw [← tendsto_add_atTop_iff_nat 2]
  have h := (sbp2_tail w hw J).add
    (hs.hasSum.tendsto_sum_nat.const_add (-(rho w J * Q w J) - rho w (J + 1) * Q1 w (J + 1)))
  rw [zero_add] at h
  exact h.congr fun n => sub_add_cancel _ _

/-- +ρQ⁽¹⁾ in place of −ρQ⁽¹⁾: false at c = 1, J = 800, where |Q⁽¹⁾₈₀₁| = 2.744e-5 at ω∞. -/
theorem wrong_sum_rhoG_omega {c : ℝ} (hc1 : 99 / 100 ≤ c) (hc2 : c ≤ 101 / 100) {J : ℕ} (hJ : 800 ≤ J) :
    Tendsto (fun n => ∑ i ∈ range n, rho (c * DSS.Route3.ω) (J + i) * symG (c * DSS.Route3.ω) ((J + i : ℕ) : ℂ))
      atTop (𝓝 (-(rho (c * DSS.Route3.ω) J * Q (c * DSS.Route3.ω) J)
        + rho (c * DSS.Route3.ω) (J + 1) * Q1 (c * DSS.Route3.ω) (J + 1)
        + ∑' i, rho (c * DSS.Route3.ω) (J + 2 + i) * G2 (c * DSS.Route3.ω) (J + 2 + i)))
    ∧ ‖∑' i, rho (c * DSS.Route3.ω) (J + 2 + i) * G2 (c * DSS.Route3.ω) (J + 2 + i)‖ ≤ 1 / 40 / (J + 1) := by
  have h1 := DSS.Route3.ω_ge
  have h2 := DSS.Route3.ω_le
  exact sum_rhoG (by nlinarith) (by nlinarith) hJ

end

end DSS.DarbouxSigmaC
