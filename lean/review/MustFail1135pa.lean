import DSS

/-!
#1135: 14 mutated statements under the proof scripts of the true ones in `DSS/Proposition4Product.lean` (the asymptotic
series at 0⁺, the factor (1 + ε)^β and the Gevrey bound of c; FORMAL.md row 8). This file must NOT compile. From
`lean/`:

    lake env lean review/MustFail1135pa.lean      -- exit 1, with 15 errors (a script can fail at several steps)

It shows that those proof scripts do not close a false goal. Each mutated statement is false at the point its docstring
names. Made by the scratch script `mkreview1135pa.py`, which copies each true theorem and changes only its statement;
the controls are not copied.
-/

open Complex Filter Topology Set Asymptotics

noncomputable section

namespace DSS.Proposition4Product

open DSS.Proposition4Binet (eval_trunc isBigO_cpow_nat pow_isBigO_pow wsum wsum_mul term_le_wsum wsum_nonneg)

/-- O(ε) in place of O(1): false at f = 1, u = (1, 0, 0, …), where 1 is not O(ε). -/
theorem Asymp.wrong_isBigO_one {f : ℝ → ℂ} {u : ℕ → ℂ} (hf : Asymp f u) :
    f =O[𝓝[>] (0 : ℝ)] fun ε : ℝ => ε := by
  simpa using hf 0

/-- O(ε) in place of O(1): false at p = 1, where 1 is not O(ε). -/
theorem wrong_isBigO_poly (p : Polynomial ℂ) : (fun ε : ℝ => p.eval (ε : ℂ)) =O[𝓝[>] (0 : ℝ)] fun ε : ℝ => ε :=
  ((((p.continuous).comp Complex.continuous_ofReal).tendsto 0).mono_left nhdsWithin_le_nhds).isBigO_one ℝ

/-- the sum of the series in place of their product: false at f = g = 1, u = v = (1, 0, 0, …), N = 1, where fg − 2 = −1
is not O(ε). -/
theorem wrong_asymp_mul {f g : ℝ → ℂ} {u v : ℕ → ℂ} (hf : Asymp f u) (hg : Asymp g v) :
    Asymp (fun ε => f ε * g ε) fun j => PowerSeries.coeff j (PowerSeries.mk u + PowerSeries.mk v) := by
  intro N
  set Tu := PowerSeries.trunc N (PowerSeries.mk u) with hTu
  set Tv := PowerSeries.trunc N (PowerSeries.mk v) with hTv
  set s : Polynomial ℂ := ∑ j ∈ Finset.range N,
    Polynomial.C (PowerSeries.coeff j (PowerSeries.mk u * PowerSeries.mk v)) * Polynomial.X ^ j with hs
  have hdvd : Polynomial.X ^ N ∣ Tu * Tv - s := by
    rw [Polynomial.X_pow_dvd_iff]
    intro d hd
    rw [Polynomial.coeff_sub, sub_eq_zero]
    simp only [hs, Polynomial.finsetSum_coeff, Polynomial.coeff_C_mul, Polynomial.coeff_X_pow, mul_ite,
      mul_one, mul_zero, Finset.sum_ite_eq, Finset.mem_range, hd, ↓reduceIte]
    rw [← Polynomial.coeff_coe, Polynomial.coe_mul, hTu, hTv,
      ← PowerSeries.coeff_mul_eq_coeff_trunc_mul_trunc _ _ hd]
  obtain ⟨r, hr⟩ := hdvd
  have hev : ∀ ε : ℝ, (∑ j ∈ Finset.range N, u j * (ε : ℂ) ^ j) * (∑ j ∈ Finset.range N, v j * (ε : ℂ) ^ j) -
      ∑ j ∈ Finset.range N, PowerSeries.coeff j (PowerSeries.mk u * PowerSeries.mk v) * (ε : ℂ) ^ j =
      (ε : ℂ) ^ N * r.eval (ε : ℂ) := by
    intro ε
    have h := congrArg (Polynomial.eval (ε : ℂ)) hr
    simp only [Polynomial.eval_sub, Polynomial.eval_mul, Polynomial.eval_pow, Polynomial.eval_X, hs,
      Polynomial.eval_finsetSum, Polynomial.eval_C, hTu, hTv, eval_trunc] at h
    exact h
  have hU : (fun ε : ℝ => ∑ j ∈ Finset.range N, u j * (ε : ℂ) ^ j) =O[𝓝[>] (0 : ℝ)] fun _ => (1 : ℝ) :=
    (isBigO_poly Tu).congr_left fun ε => by rw [hTu, eval_trunc]
  have h1 := (hf N).mul hg.isBigO_one
  have h2 := hU.mul (hg N)
  have h3 := (isBigO_cpow_nat N).mul (isBigO_poly r)
  simp only [mul_one, one_mul] at h1 h2 h3
  refine ((h1.add h2).add (h3.congr_left fun ε => (hev ε).symm)).congr_left fun ε => ?_
  ring

/-- c + u_j in place of c u_j: false at f = 0, u = 0, c = 1, N = 1, where 0 − 1 is not O(ε). -/
theorem Asymp.wrong_const_mul {f : ℝ → ℂ} {u : ℕ → ℂ} (hf : Asymp f u) (c : ℂ) :
    Asymp (fun ε => c * f ε) fun j => c + u j := by
  intro N
  refine ((hf N).const_mul_left c).congr_left fun ε => ?_
  simp only [mul_sub, Finset.mul_sum, mul_assoc]

/-- agreement left of 0 in place of right of 0: false at f = 0, u = 0 and g the indicator of (0, ∞), N = 1. -/
theorem Asymp.wrong_congr {f g : ℝ → ℂ} {u : ℕ → ℂ} (hf : Asymp f u) (h : f =ᶠ[𝓝[<] (0 : ℝ)] g) : Asymp g u :=
  fun N => (hf N).congr' (h.sub EventuallyEq.rfl) EventuallyEq.rfl

/-- the shifted coefficients: false at f(z) = z and its series, N = 1, where ε − 1 is not O(ε). -/
theorem wrong_asymp_of_hasFPowerSeriesAt {f : ℂ → ℂ} {p : FormalMultilinearSeries ℂ ℂ ℂ}
    (hf : HasFPowerSeriesAt f p 0) : Asymp (fun ε => f ε) fun j => p.coeff (j + 1) := by
  intro N
  have ht : Tendsto (fun ε : ℝ => (ε : ℂ)) (𝓝[>] 0) (𝓝 0) :=
    (Complex.continuous_ofReal.tendsto' 0 0 Complex.ofReal_zero).mono_left nhdsWithin_le_nhds
  have h := (hf.isBigO_sub_partialSum_pow N).comp_tendsto ht
  refine (h.trans (isBigO_of_le _ fun ε => ?_)).congr_left fun ε => ?_
  · simp [norm_pow]
  · simp only [Function.comp, zero_add, Proposition4Watson.partialSum_eq, Proposition4Watson.psum]

/-- ≠ in place of =: false at f = 0, u = v = 0. -/
theorem wrong_asymp_unique {f : ℝ → ℂ} {u v : ℕ → ℂ} (hu : Asymp f u) (hv : Asymp f v) : u ≠ v := by
  funext k
  induction k using Nat.strong_induction_on with
  | _ k ih =>
    have h := (hv (k + 1)).sub (hu (k + 1))
    have hs : ∀ ε : ℝ, (f ε - ∑ j ∈ Finset.range (k + 1), v j * (ε : ℂ) ^ j) -
        (f ε - ∑ j ∈ Finset.range (k + 1), u j * (ε : ℂ) ^ j) = (u k - v k) * (ε : ℂ) ^ k := by
      intro ε
      have hsum : ∑ j ∈ Finset.range k, u j * (ε : ℂ) ^ j = ∑ j ∈ Finset.range k, v j * (ε : ℂ) ^ j :=
        Finset.sum_congr rfl fun j hj => by rw [ih j (Finset.mem_range.1 hj)]
      rw [Finset.sum_range_succ, Finset.sum_range_succ, hsum]
      ring
    obtain ⟨C, hC⟩ := h.bound
    have hle : ∀ᶠ ε in 𝓝[>] (0 : ℝ), ‖u k - v k‖ ≤ C * ε := by
      filter_upwards [hC, self_mem_nhdsWithin] with ε hε hpos
      rw [hs, norm_mul, norm_pow, Complex.norm_real, Real.norm_eq_abs, abs_of_pos hpos, norm_pow,
        Real.norm_eq_abs, abs_of_pos hpos, pow_succ, ← mul_assoc] at hε
      exact le_of_mul_le_mul_right (by linarith) (pow_pos hpos k)
    have hlim : Tendsto (fun ε : ℝ => C * ε) (𝓝[>] 0) (𝓝 0) := by
      have h0 : Tendsto (fun ε : ℝ => C * ε) (𝓝 0) (𝓝 (C * 0)) :=
        (continuous_const.mul continuous_id).tendsto 0
      rw [mul_zero] at h0
      exact h0.mono_left nhdsWithin_le_nhds
    have h0 : ‖u k - v k‖ ≤ 0 := ge_of_tendsto hlim hle
    exact sub_eq_zero.1 (norm_le_zero_iff.1 h0)

/-- 0 in place of 1: false at every β. -/
theorem wrong_dcoef_zero (β : ℂ) : dcoef β 0 = 0 := by simp [dcoef]

/-- β + 1 in place of β: false at β = 0, N = 2, where 1 − (1 + ε) = −ε is not O(ε²). -/
theorem wrong_asymp_one_add_cpow (β : ℂ) : Asymp (fun ε => ((1 + ε : ℝ) : ℂ) ^ β) (dcoef (β + 1)) := by
  have h := asymp_of_hasFPowerSeriesAt (Complex.one_add_cpow_hasFPowerSeriesAt_zero (a := β))
  refine fun N => ((h N).congr_left fun ε => ?_)
  simp only [binomialSeries, FormalMultilinearSeries.coeff_ofScalars, dcoef, Complex.ofReal_add,
    Complex.ofReal_one]

/-- 1/2 in place of 2: false at β = −1, where ‖dcoef β j‖ = ‖(−1)^j‖ = 1 for every j. -/
theorem wrong_dcoef_bound (β : ℂ) : ∃ K : ℝ, 0 < K ∧ ∀ j, ‖dcoef β j‖ ≤ K * (1 / 2) ^ j := by
  have hr : ((1 / 2 : NNReal) : ENNReal) < (binomialSeries ℂ β).radius :=
    lt_of_lt_of_le (by norm_num) binomialSeries_radius_ge_one
  obtain ⟨K, hK, h⟩ := (binomialSeries ℂ β).norm_mul_pow_le_of_lt_radius hr
  refine ⟨K, hK, fun j => ?_⟩
  have hj := h j
  rw [FormalMultilinearSeries.norm_apply_eq_norm_coef, binomialSeries,
    FormalMultilinearSeries.coeff_ofScalars] at hj
  have h2 : (0 : ℝ) < ((1 / 2 : NNReal) : ℝ) ^ j := by positivity
  have e : ((1 / 2 : NNReal) : ℝ) ^ j * 2 ^ j = 1 := by
    rw [← mul_pow]; norm_num
  calc ‖dcoef β j‖ = ‖dcoef β j‖ * (((1 / 2 : NNReal) : ℝ) ^ j * 2 ^ j) := by rw [e, mul_one]
    _ = ‖dcoef β j‖ * ((1 / 2 : NNReal) : ℝ) ^ j * 2 ^ j := by ring
    _ ≤ K * 2 ^ j := by gcongr; exact hj

/-- 0 in place of 1: false at every β. -/
theorem wrong_ccoef_zero (β : ℂ) : ccoef β 0 = 0 := by
  simp [ccoef, PowerSeries.coeff_mul, Proposition4Binet.bcoef_zero, dcoef_zero]

/-- e^r in place of e^{2r}: false at d_j = 2^j, K = r = 1, n = 2, where the sum is 1 + 2 + 2 = 5 > e. -/
theorem wrong_wsum_le_of_geom {d : ℕ → ℂ} {K r : ℝ} (hr : 0 ≤ r) (hd : ∀ j, ‖d j‖ ≤ K * 2 ^ j) (n : ℕ) :
    wsum r n (PowerSeries.mk d) ≤ K * Real.exp r := by
  have hK : 0 ≤ K := by simpa using (norm_nonneg _).trans (hd 0)
  calc wsum r n (PowerSeries.mk d) ≤ ∑ j ∈ Finset.range (n + 1), K * ((2 * r) ^ j / (j.factorial : ℝ)) := by
        refine Finset.sum_le_sum fun j _ => ?_
        rw [PowerSeries.coeff_mk, mul_pow, mul_div_assoc, ← mul_assoc]
        exact mul_le_mul_of_nonneg_right (hd j) (by positivity)
    _ = K * ∑ j ∈ Finset.range (n + 1), (2 * r) ^ j / (j.factorial : ℝ) := by rw [Finset.mul_sum]
    _ ≤ K * Real.exp (2 * r) := mul_le_mul_of_nonneg_left (Real.sum_le_exp_of_nonneg (by positivity) _) hK

/-- D in place of D/(1 − r/R): false at b_j = j!, D = R = 1, r = 1/2, n = 1, where the sum is 3/2. -/
theorem wrong_wsum_le_of_gevrey {b : ℕ → ℂ} {D r R : ℝ} (hr : 0 ≤ r) (hrR : r < R)
    (hb : ∀ j, ‖b j‖ ≤ D * j.factorial / R ^ j) (n : ℕ) :
    wsum r n (PowerSeries.mk b) ≤ D := by
  have hR : 0 < R := hr.trans_lt hrR
  have hD : 0 ≤ D := by simpa using (norm_nonneg _).trans (hb 0)
  set q := r / R with hq
  have hq0 : 0 ≤ q := by positivity
  have hq1 : q < 1 := (div_lt_one hR).2 hrR
  calc wsum r n (PowerSeries.mk b) ≤ ∑ j ∈ Finset.range (n + 1), D * q ^ j := by
        refine Finset.sum_le_sum fun j _ => ?_
        rw [PowerSeries.coeff_mk]
        calc ‖b j‖ * (r ^ j / (j.factorial : ℝ)) ≤ D * j.factorial / R ^ j * (r ^ j / (j.factorial : ℝ)) :=
              mul_le_mul_of_nonneg_right (hb j) (by positivity)
          _ = D * q ^ j := by
              rw [hq, div_pow]
              have : (j.factorial : ℝ) ≠ 0 := by positivity
              have : R ^ j ≠ 0 := by positivity
              field_simp
    _ = D * ∑ j ∈ Finset.range (n + 1), q ^ j := by rw [Finset.mul_sum]
    _ ≤ D * (1 - q)⁻¹ := by
        refine mul_le_mul_of_nonneg_left ?_ hD
        rw [← tsum_geometric_of_lt_one hq0 hq1]
        exact (summable_geometric_of_lt_one hq0 hq1).sum_le_tsum _ fun j _ => by positivity
    _ = D / (1 - q) := (div_eq_mul_inv D (1 - q)).symm

/-- r = 0 allowed: false at β = i, r = 0, j = 1, where D · 1!/0 = 0 in Lean and c₁ = b₁ + d₁ = −β(β + 1) + β = −β² = 1.
-/
theorem wrong_ccoef_bound (β : ℂ) {r : ℝ} (hr : 0 ≤ r) (hrπ : r < Real.pi) :
    ∃ D : ℝ, ∀ j, ‖ccoef β j‖ ≤ D * j.factorial / r ^ j := by
  set R := (r + Real.pi) / 2 with hR
  have hrR : r < R := by rw [hR]; linarith
  obtain ⟨D, hD⟩ := Proposition4Binet.bcoef_bound β (r := R) (by linarith) (by rw [hR]; linarith)
  obtain ⟨K, -, hd⟩ := dcoef_bound β
  refine ⟨D / (1 - r / R) * (K * Real.exp (2 * r)), fun n => ?_⟩
  have h1 := term_le_wsum hr.le n (PowerSeries.mk (Proposition4Binet.bcoef β) * PowerSeries.mk (dcoef β))
  have h2 := wsum_mul hr.le n (PowerSeries.mk (Proposition4Binet.bcoef β)) (PowerSeries.mk (dcoef β))
  have h3 : wsum r n (PowerSeries.mk (Proposition4Binet.bcoef β)) * wsum r n (PowerSeries.mk (dcoef β)) ≤
      D / (1 - r / R) * (K * Real.exp (2 * r)) :=
    mul_le_mul (wsum_le_of_gevrey hr.le hrR hD n) (wsum_le_of_geom hr.le hd n) (wsum_nonneg r hr.le n _)
      (le_trans (wsum_nonneg r hr.le n _) (wsum_le_of_gevrey hr.le hrR hD n))
  have hpos : 0 < r ^ n / (n.factorial : ℝ) := by positivity
  calc ‖ccoef β n‖ = ‖ccoef β n‖ * (r ^ n / (n.factorial : ℝ)) / (r ^ n / (n.factorial : ℝ)) := by
        field_simp
    _ ≤ D / (1 - r / R) * (K * Real.exp (2 * r)) / (r ^ n / (n.factorial : ℝ)) :=
        div_le_div_of_nonneg_right (h1.trans (h2.trans h3)) hpos.le
    _ = D / (1 - r / R) * (K * Real.exp (2 * r)) * n.factorial / r ^ n := by field_simp

open DSS.Proposition4 (tau Kc gfac)

end DSS.Proposition4Product

end
