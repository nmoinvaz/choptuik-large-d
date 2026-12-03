import DSS.Proposition4Binet
import DSS.DarbouxH

/-!
# Proposition 4 of the math paper, step (v) and eq:prop4 (#1135, FORMAL.md row 8)

Draft header; rewritten when the file is complete.
-/

open Complex Filter Topology Set Asymptotics

noncomputable section

namespace DSS.Proposition4Product

open DSS.Proposition4Binet (eval_trunc isBigO_cpow_nat pow_isBigO_pow wsum wsum_mul term_le_wsum wsum_nonneg)

/-! ## 1. Asymptotic series at 0⁺ -/

/-- f has the asymptotic series Σ u_j ε^j as ε → 0⁺, to every order. -/
def Asymp (f : ℝ → ℂ) (u : ℕ → ℂ) : Prop :=
  ∀ N : ℕ, (fun ε : ℝ => f ε - ∑ j ∈ Finset.range N, u j * (ε : ℂ) ^ j) =O[𝓝[>] (0 : ℝ)] fun ε : ℝ => ε ^ N

lemma Asymp.isBigO_one {f : ℝ → ℂ} {u : ℕ → ℂ} (hf : Asymp f u) :
    f =O[𝓝[>] (0 : ℝ)] fun _ => (1 : ℝ) := by
  simpa using hf 0

lemma isBigO_poly (p : Polynomial ℂ) : (fun ε : ℝ => p.eval (ε : ℂ)) =O[𝓝[>] (0 : ℝ)] fun _ => (1 : ℝ) :=
  ((((p.continuous).comp Complex.continuous_ofReal).tendsto 0).mono_left nhdsWithin_le_nhds).isBigO_one ℝ

/-- The product of two asymptotic series is their Cauchy product. -/
theorem asymp_mul {f g : ℝ → ℂ} {u v : ℕ → ℂ} (hf : Asymp f u) (hg : Asymp g v) :
    Asymp (fun ε => f ε * g ε) fun j => PowerSeries.coeff j (PowerSeries.mk u * PowerSeries.mk v) := by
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

lemma Asymp.const_mul {f : ℝ → ℂ} {u : ℕ → ℂ} (hf : Asymp f u) (c : ℂ) :
    Asymp (fun ε => c * f ε) fun j => c * u j := by
  intro N
  refine ((hf N).const_mul_left c).congr_left fun ε => ?_
  simp only [mul_sub, Finset.mul_sum, mul_assoc]

lemma Asymp.congr {f g : ℝ → ℂ} {u : ℕ → ℂ} (hf : Asymp f u) (h : f =ᶠ[𝓝[>] (0 : ℝ)] g) : Asymp g u :=
  fun N => (hf N).congr' (h.sub EventuallyEq.rfl) EventuallyEq.rfl

/-- A function with a power series p at 0 has the asymptotic series Σ p_j ε^j at 0⁺. -/
lemma asymp_of_hasFPowerSeriesAt {f : ℂ → ℂ} {p : FormalMultilinearSeries ℂ ℂ ℂ}
    (hf : HasFPowerSeriesAt f p 0) : Asymp (fun ε => f ε) fun j => p.coeff j := by
  intro N
  have ht : Tendsto (fun ε : ℝ => (ε : ℂ)) (𝓝[>] 0) (𝓝 0) :=
    (Complex.continuous_ofReal.tendsto' 0 0 Complex.ofReal_zero).mono_left nhdsWithin_le_nhds
  have h := (hf.isBigO_sub_partialSum_pow N).comp_tendsto ht
  refine (h.trans (isBigO_of_le _ fun ε => ?_)).congr_left fun ε => ?_
  · simp [norm_pow]
  · simp only [Function.comp, zero_add, Proposition4Watson.partialSum_eq, Proposition4Watson.psum]

/-- Uniqueness: two asymptotic series of the same function at 0⁺ have the same coefficients. -/
theorem asymp_unique {f : ℝ → ℂ} {u v : ℕ → ℂ} (hu : Asymp f u) (hv : Asymp f v) : u = v := by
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

/-! ## 2. The factor (1 + ε)^β -/

/-- The binomial coefficients of (1 + ε)^β. -/
def dcoef (β : ℂ) (j : ℕ) : ℂ := Ring.choose β j

lemma dcoef_zero (β : ℂ) : dcoef β 0 = 1 := by simp [dcoef]

lemma asymp_one_add_cpow (β : ℂ) : Asymp (fun ε => ((1 + ε : ℝ) : ℂ) ^ β) (dcoef β) := by
  have h := asymp_of_hasFPowerSeriesAt (Complex.one_add_cpow_hasFPowerSeriesAt_zero (a := β))
  refine fun N => ((h N).congr_left fun ε => ?_)
  simp only [binomialSeries, FormalMultilinearSeries.coeff_ofScalars, dcoef, Complex.ofReal_add,
    Complex.ofReal_one]

/-- ‖d_j‖ ≤ K 2^j: the binomial series has radius at least 1. -/
lemma dcoef_bound (β : ℂ) : ∃ K : ℝ, 0 < K ∧ ∀ j, ‖dcoef β j‖ ≤ K * 2 ^ j := by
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

/-! ## 3. The series of Q(ε)(1 + ε)^β and its Gevrey bound -/

/-- The coefficients of Q(ε)(1 + ε)^β: the Cauchy product of Binet's b and the binomial d. -/
def ccoef (β : ℂ) (j : ℕ) : ℂ :=
  PowerSeries.coeff j (PowerSeries.mk (Proposition4Binet.bcoef β) * PowerSeries.mk (dcoef β))

lemma ccoef_zero (β : ℂ) : ccoef β 0 = 1 := by
  simp [ccoef, PowerSeries.coeff_mul, Proposition4Binet.bcoef_zero, dcoef_zero]

/-- Σ_{j≤n} ‖d_j‖ r^j/j! ≤ K e^{2r} when ‖d_j‖ ≤ K 2^j. -/
lemma wsum_le_of_geom {d : ℕ → ℂ} {K r : ℝ} (hr : 0 ≤ r) (hd : ∀ j, ‖d j‖ ≤ K * 2 ^ j) (n : ℕ) :
    wsum r n (PowerSeries.mk d) ≤ K * Real.exp (2 * r) := by
  have hK : 0 ≤ K := by simpa using (norm_nonneg _).trans (hd 0)
  calc wsum r n (PowerSeries.mk d) ≤ ∑ j ∈ Finset.range (n + 1), K * ((2 * r) ^ j / (j.factorial : ℝ)) := by
        refine Finset.sum_le_sum fun j _ => ?_
        rw [PowerSeries.coeff_mk, mul_pow, mul_div_assoc, ← mul_assoc]
        exact mul_le_mul_of_nonneg_right (hd j) (by positivity)
    _ = K * ∑ j ∈ Finset.range (n + 1), (2 * r) ^ j / (j.factorial : ℝ) := by rw [Finset.mul_sum]
    _ ≤ K * Real.exp (2 * r) := mul_le_mul_of_nonneg_left (Real.sum_le_exp_of_nonneg (by positivity) _) hK

/-- Σ_{j≤n} ‖b_j‖ r^j/j! ≤ D/(1 − r/R) when ‖b_j‖ ≤ D j!/R^j and r < R. -/
lemma wsum_le_of_gevrey {b : ℕ → ℂ} {D r R : ℝ} (hr : 0 ≤ r) (hrR : r < R)
    (hb : ∀ j, ‖b j‖ ≤ D * j.factorial / R ^ j) (n : ℕ) :
    wsum r n (PowerSeries.mk b) ≤ D / (1 - r / R) := by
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

/-- ‖c_j‖ ≤ D j!/r^j for every 0 < r < π. -/
theorem ccoef_bound (β : ℂ) {r : ℝ} (hr : 0 < r) (hrπ : r < Real.pi) :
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

/-! ## 4. The series of y (step (v)) -/

/-- y(ε) = x ₂F₁(α, β; κ(ε); x²), with α = (1 + s)/2, β = (2 + s)/2 and κ = (1 + 1/ε)/2. -/
def yfun (x : ℝ) (s : ℂ) (ε : ℝ) : ℂ :=
  (x : ℂ) * ₂F₁ ((1 + s) / 2) ((2 + s) / 2) (Proposition4Rate.kap ε : ℂ) ((x : ℂ) ^ 2)

/-- K₀ = x 2^{1−β}/Γ(β), where 1 − β = −s/2. -/
def K0 (x : ℝ) (s : ℂ) : ℂ := (x : ℂ) * (2 : ℂ) ^ (-s / 2) / Complex.Gamma ((2 + s) / 2)

/-- a_m = H_m Γ(m + β), for a power series p of H at 0. -/
def acoef (p : FormalMultilinearSeries ℂ ℂ ℂ) (s : ℂ) (m : ℕ) : ℂ :=
  p.coeff m * Complex.Gamma (m + (2 + s) / 2)

/-- y_k = K₀ Σ_{j≤k} c_j a_{k−j}. -/
def ycoef (x : ℝ) (s : ℂ) (p : FormalMultilinearSeries ℂ ℂ ℂ) (k : ℕ) : ℂ :=
  K0 x s * PowerSeries.coeff k (PowerSeries.mk (ccoef ((2 + s) / 2)) * PowerSeries.mk (acoef p s))

lemma P_ne_zero {β : ℂ} (hβ : β.im ≠ 0) {ε : ℝ} (hε : 0 < ε) :
    Proposition4Euler.P β (Proposition4Rate.kap ε) ≠ 0 := by
  unfold Proposition4Euler.P
  refine div_ne_zero (Complex.Gamma_ne_zero_of_re_pos ?_)
    (mul_ne_zero (Proposition4Rate.Gamma_ne_zero_of_im hβ) (Proposition4Rate.Gamma_sub_ne_zero hβ _))
  rw [Complex.ofReal_re]
  exact Proposition4Rate.kap_pos hε

/-- Step (v): y(ε) = Σ_{k<N} y_kε^k + O(ε^N) as ε → 0⁺ for every N, with y_k = K₀ Σ_{j≤k} c_j a_{k−j}. Watson's
series of step (ii) is x P(κ)(2Σ_m a_mε^{m+β} + O(ε^{N+Re β})), and x P(κ)ε^β = K₀ Q(ε)(1 + ε)^β/2, so the powers
ε^{±β} cancel and y = K₀ Q(ε)(1 + ε)^β A(ε) with A(ε) = Σ_m a_mε^m + O(ε^N). -/
theorem y_asymp {x : ℝ} (h0 : 0 < x) (h1 : x < 1) {s : ℂ} (hs : s.im ≠ 0) (hre : -1 < s.re) :
    ∃ p : FormalMultilinearSeries ℂ ℂ ℂ, HasFPowerSeriesAt (Proposition4.Hg x s) p 0 ∧
      Asymp (yfun x s) (ycoef x s p) := by
  have hβ : 0 < ((2 + s) / 2).re := by rw [Proposition4Watson.re_beta]; linarith
  have hβim : ((2 + s) / 2).im ≠ 0 := by
    have : ((2 + s) / 2).im = s.im / 2 := by simp
    rw [this]; exact div_ne_zero hs two_ne_zero
  obtain ⟨p, hp, hW⟩ := Proposition4Watson.y_watson h0 h1 s hβ
  refine ⟨p, hp, ?_⟩
  have hD : ∀ ε : ℝ, 0 < ε → 2 * (x : ℂ) * Proposition4Euler.P ((2 + s) / 2) (Proposition4Rate.kap ε) *
      (ε : ℂ) ^ ((2 + s) / 2) ≠ 0 := fun ε hε =>
    mul_ne_zero (mul_ne_zero (mul_ne_zero two_ne_zero (by exact_mod_cast h0.ne')) (P_ne_zero hβim hε))
      (Proposition4Watson.cpow_ofReal_ne_zero hε _)
  set A : ℝ → ℂ := fun ε => yfun x s ε / (2 * (x : ℂ) * Proposition4Euler.P ((2 + s) / 2)
    (Proposition4Rate.kap ε) * (ε : ℂ) ^ ((2 + s) / 2)) with hA
  have hAs : Asymp A (acoef p s) := by
    intro N
    obtain ⟨R, hR, hev⟩ := hW N
    have hc : (fun ε : ℝ => (ε : ℂ) ^ (-((2 + s) / 2))) =O[𝓝[>] (0 : ℝ)]
        fun ε : ℝ => ε ^ (-((2 + s) / 2).re) := by
      refine IsBigO.of_bound 1 ?_
      filter_upwards [self_mem_nhdsWithin] with ε hε
      rw [one_mul, Complex.norm_cpow_eq_rpow_re_of_pos hε, Real.norm_of_nonneg (Real.rpow_nonneg hε.le _),
        Complex.neg_re]
    have hrem : (fun ε : ℝ => (1 / 2 : ℂ) * ((ε : ℂ) ^ (-((2 + s) / 2)) * R ε)) =O[𝓝[>] (0 : ℝ)]
        fun ε : ℝ => ε ^ N := by
      refine ((hc.mul hR).const_mul_left _).trans (IsBigO.of_bound 1 ?_)
      filter_upwards [self_mem_nhdsWithin] with ε hε
      rw [one_mul, ← Real.rpow_add hε, show -((2 + s) / 2).re + ((N : ℝ) + ((2 + s) / 2).re) = N by ring,
        Real.rpow_natCast]
    refine hrem.congr' ?_ EventuallyEq.rfl
    filter_upwards [hev, self_mem_nhdsWithin] with ε hε hpos
    have hε0 : (ε : ℂ) ≠ 0 := Complex.ofReal_ne_zero.2 hpos.ne'
    have hcp : ∀ m : ℕ, (ε : ℂ) ^ ((m : ℂ) + (2 + s) / 2) = (ε : ℂ) ^ m * (ε : ℂ) ^ ((2 + s) / 2) := fun m => by
      rw [Complex.cpow_add _ _ hε0, Complex.cpow_natCast]
    have hinv : (ε : ℂ) ^ ((2 + s) / 2) * (ε : ℂ) ^ (-((2 + s) / 2)) = 1 := by
      rw [Complex.cpow_neg, mul_inv_cancel₀ (Proposition4Watson.cpow_ofReal_ne_zero hpos _)]
    have hsum : ∑ m ∈ Finset.range N, p.coeff m * Complex.Gamma (m + (2 + s) / 2) * (ε : ℂ) ^ (m + (2 + s) / 2) =
        (∑ m ∈ Finset.range N, acoef p s m * (ε : ℂ) ^ m) * (ε : ℂ) ^ ((2 + s) / 2) := by
      rw [Finset.sum_mul]
      refine Finset.sum_congr rfl fun m _ => ?_
      rw [hcp, acoef]
      ring
    have hy : yfun x s ε = (2 * (x : ℂ) * Proposition4Euler.P ((2 + s) / 2) (Proposition4Rate.kap ε) *
        (ε : ℂ) ^ ((2 + s) / 2)) * (∑ m ∈ Finset.range N, acoef p s m * (ε : ℂ) ^ m +
          (1 / 2 : ℂ) * ((ε : ℂ) ^ (-((2 + s) / 2)) * R ε)) := by
      rw [yfun, hε, hsum]
      linear_combination (-((x : ℂ) * Proposition4Euler.P ((2 + s) / 2) (Proposition4Rate.kap ε) * R ε)) * hinv
    simp only [hA]
    rw [hy, mul_div_cancel_left₀ _ (hD ε hpos)]
    ring
  have hy : yfun x s =ᶠ[𝓝[>] (0 : ℝ)] fun ε =>
      K0 x s * ((Proposition4Rate.Q ((2 + s) / 2) ε * ((1 + ε : ℝ) : ℂ) ^ ((2 + s) / 2)) * A ε) := by
    filter_upwards [self_mem_nhdsWithin] with ε hε
    have hB : ((1 + ε : ℝ) : ℂ) ^ (-((2 + s) / 2)) * ((1 + ε : ℝ) : ℂ) ^ ((2 + s) / 2) = 1 := by
      rw [Complex.cpow_neg, inv_mul_cancel₀ (Proposition4Rate.ofReal_cpow_ne_zero (by linarith [hε.out]) _)]
    have h2 : ((2 * ε : ℝ) : ℂ) ^ ((2 + s) / 2) = (2 : ℂ) ^ ((2 + s) / 2) * (ε : ℂ) ^ ((2 + s) / 2) := by
      rw [Complex.ofReal_mul, Complex.mul_cpow_ofReal_nonneg (by norm_num) (le_of_lt hε), Complex.ofReal_ofNat]
    have h22 : (2 : ℂ) ^ (-s / 2) * (2 : ℂ) ^ ((2 + s) / 2) = 2 := by
      rw [← Complex.cpow_add _ _ two_ne_zero, show -s / 2 + (2 + s) / 2 = 1 by ring, Complex.cpow_one]
    have hG := Proposition4Rate.Gamma_ne_zero_of_im hβim
    have hKQ : K0 x s * (Proposition4Rate.Q ((2 + s) / 2) ε * ((1 + ε : ℝ) : ℂ) ^ ((2 + s) / 2)) =
        2 * (x : ℂ) * Proposition4Euler.P ((2 + s) / 2) (Proposition4Rate.kap ε) * (ε : ℂ) ^ ((2 + s) / 2) := by
      calc K0 x s * (Proposition4Rate.Q ((2 + s) / 2) ε * ((1 + ε : ℝ) : ℂ) ^ ((2 + s) / 2))
          = (x : ℂ) * ((2 : ℂ) ^ (-s / 2) * (2 : ℂ) ^ ((2 + s) / 2)) *
              Proposition4Euler.P ((2 + s) / 2) (Proposition4Rate.kap ε) * (ε : ℂ) ^ ((2 + s) / 2) *
              (((1 + ε : ℝ) : ℂ) ^ (-((2 + s) / 2)) * ((1 + ε : ℝ) : ℂ) ^ ((2 + s) / 2)) *
              (Complex.Gamma ((2 + s) / 2) / Complex.Gamma ((2 + s) / 2)) := by
            rw [K0, Proposition4Euler.Q_eq_P, h2]; ring
        _ = _ := by rw [h22, hB, div_self hG]; ring
    rw [← mul_assoc, hKQ, hA]
    exact (mul_div_cancel₀ _ (hD ε hε)).symm
  have hQB : Asymp (fun ε => Proposition4Rate.Q ((2 + s) / 2) ε * ((1 + ε : ℝ) : ℂ) ^ ((2 + s) / 2))
      (ccoef ((2 + s) / 2)) :=
    asymp_mul (Proposition4Binet.Q_asymp hβim) (asymp_one_add_cpow _)
  exact ((asymp_mul hQB hAs).const_mul (K0 x s)).congr hy.symm

/-- The y_k are unique: any asymptotic series of y at 0⁺ to every order has the coefficients y_k. -/
theorem y_unique {x : ℝ} {s : ℂ} {p : FormalMultilinearSeries ℂ ℂ ℂ} (hp : Asymp (yfun x s) (ycoef x s p))
    {u : ℕ → ℂ} (hu : Asymp (yfun x s) u) : u = ycoef x s p :=
  asymp_unique hu hp

end DSS.Proposition4Product
