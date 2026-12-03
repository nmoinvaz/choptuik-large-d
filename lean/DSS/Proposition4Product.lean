import DSS.Proposition4Binet
import DSS.DarbouxH

/-!
# Proposition 4 of the math paper, step (v) and eq:prop4 (#1135, FORMAL.md row 8)

For 0 < x < 1, s with Im s ≠ 0 and −1 < Re s < 1, α = (1 + s)/2, β = (2 + s)/2 and κ(ε) = (1 + 1/ε)/2, let
y(ε) = x ₂F₁(α, β; κ(ε); x²) (`yfun`). Every power is principal. This file proves:

1. asymptotic series at 0⁺ (`Asymp`): the series of a product is the Cauchy product (`asymp_mul`), a function
   analytic at 0 has its Taylor series (`asymp_of_hasFPowerSeriesAt`), and the coefficients are unique
   (`asymp_unique`);
2. the binomial series d of (1 + ε)^β, with ‖d_j‖ ≤ K 2^j (`asymp_one_add_cpow`, `dcoef_bound`);
3. the series c = b * d of Q(ε)(1 + ε)^β, with b Binet's series of step (iv) (`Proposition4Binet.Q_asymp`), and for
   every 0 < r < π a D with ‖c_j‖ ≤ D j!/r^j (`ccoef_bound`, through `wsum_mul`);
4. step (v): y = K₀ Q(ε)(1 + ε)^β A(ε) with K₀ = x2^{−s/2}/Γ(β) = x2^{1−β}/Γ(β) (`K0`) and A(ε) ~ Σ a_mε^m,
   a_m = H_mΓ(m + β), H_m the Taylor coefficients of `Proposition4.Hg` at 0, from Watson's series of step (ii)
   (`Proposition4Watson.y_watson`); so y(ε) = Σ_{k<N} y_kε^k + O(ε^N) for every N with y_k = K₀ (c * a)_k
   (`y_asymp`), and these y_k are unique (`y_unique`);
5. step (vi) and eq:prop4, for |Φ(x)| < (√3/2)π, that is |τ₀| < π (`Proposition4.norm_tau0_lt_pi_iff`). With
   T_ℓ(k) = K_ℓ τ_ℓ^{−(k+s+½)} x²(1 − x²)^{−1−s} Γ(k + s + ½)/(Γ(α)Γ(β)) (`T`, K_ℓ = `Proposition4.Kc s ℓ`) and
   M_k = T₀(k) + T₋₁(k) (`Mk`, `Mk_eq`): K₀Γ(k + β) times the ℓ-th Darboux term of H_k is T_ℓ(k) times the Gamma
   ratio Γ(k + α)Γ(k + β)/(k!Γ(k + s + ½)) (`T_identity`), so step (iii)'s H_k = Σ_ℓ term_ℓ(k)(1 + O(1/k))
   (`DarbouxH.step_iii_paper`) gives K₀a_k (`K0_acoef`); ‖T₋₁(k)‖ = W‖T₀(k)‖ with W ≠ 1 (`norm_T_neg_one`,
   `weight_ne_one`), so ‖M_k‖ ≥ |1 − W|‖T₀(k)‖ > 0 (`norm_Mk_ge`, `Mk_ne_zero`); ‖T₀(k)‖ is a fixed multiple of
   k!(k + 1)^{Re s − ½}/|τ₀|^k times a factor that tends to 1 (`norm_T_zero`, `gamma_gfac`, `R_eventually`), so a is
   bounded by that Gevrey sequence and Lemma product (`Proposition4.product_bound`, with r between |τ₀| and π)
   gives y_k = K₀a_k + O(gfac/k). `eq_prop4`: y has an asymptotic series Σ y_kε^k at 0⁺ to every order, its
   coefficients are unique, and ‖y_k − M_k‖ ≤ C‖M_k‖/k for every k ≥ 1;
6. controls, false statements proved false: eq:prop4 without the ℓ = −1 term (`control_drop_neg_one`, at every
   admissible x and s); eq:prop4 with K and K′ both multiplied by 2^{s/2}, the factor 2^{1−β} of K₀ read as 2
   (`control_K_scale`, at s = i and every admissible x, through `scaled_not_asymp`); the combining step at W = 1,
   where T₋₁ = −T₀ is allowed (`control_combine`).

Not proved here: the case |Φ(x)| > (√3/2)π, for which the paper states no formula.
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

/-! ## 5. Step (vi) and eq:prop4 -/

open DSS.Proposition4 (tau Kc gfac)

/-- An eventual bound u ≤ C g with g > 0 extends to every k with a larger constant. -/
lemma all_of_eventually {u g : ℕ → ℝ} (hg : ∀ k, 0 < g k) {C : ℝ} (h : ∀ᶠ k in atTop, u k ≤ C * g k) :
    ∃ C' : ℝ, ∀ k, u k ≤ C' * g k := by
  obtain ⟨N, hN⟩ := eventually_atTop.1 h
  have hnn : ∀ j, 0 ≤ |u j| / g j := fun j => div_nonneg (abs_nonneg _) (hg j).le
  refine ⟨|C| + ∑ j ∈ Finset.range N, |u j| / g j, fun k => ?_⟩
  have hs : 0 ≤ ∑ j ∈ Finset.range N, |u j| / g j := Finset.sum_nonneg fun j _ => hnn j
  rcases lt_or_ge k N with hk | hk
  · have h1 : |u k| / g k ≤ ∑ j ∈ Finset.range N, |u j| / g j :=
      Finset.single_le_sum (f := fun j => |u j| / g j) (fun j _ => hnn j) (Finset.mem_range.2 hk)
    calc u k ≤ |u k| / g k * g k := by rw [div_mul_cancel₀ _ (hg k).ne']; exact le_abs_self _
      _ ≤ _ := mul_le_mul_of_nonneg_right (by linarith [abs_nonneg C]) (hg k).le
  · calc u k ≤ C * g k := hN k hk
      _ ≤ _ := mul_le_mul_of_nonneg_right (by linarith [le_abs_self C]) (hg k).le

/-- The same for every k ≥ 1, with g > 0 there. -/
lemma all_of_eventually_one {u g : ℕ → ℝ} (hg : ∀ k, 1 ≤ k → 0 < g k) {C : ℝ}
    (h : ∀ᶠ k in atTop, u k ≤ C * g k) : ∃ C' : ℝ, ∀ k, 1 ≤ k → u k ≤ C' * g k := by
  obtain ⟨C', hC'⟩ := all_of_eventually (u := fun k => u (k + 1)) (g := fun k => g (k + 1))
    (fun k => hg (k + 1) (by omega)) (C := C) ((tendsto_add_atTop_nat 1).eventually h)
  refine ⟨C', fun k hk => ?_⟩
  obtain ⟨j, rfl⟩ : ∃ j, k = j + 1 := ⟨k - 1, by omega⟩
  exact hC' j

/-- The factor x²(1 − x²)^{−1−s}/(Γ(α)Γ(β)) of eq:prop4. -/
def Lc (x : ℝ) (s : ℂ) : ℂ :=
  (x : ℂ) ^ 2 * ((1 - x ^ 2 : ℝ) : ℂ) ^ (-1 - s) / (Complex.Gamma ((1 + s) / 2) * Complex.Gamma ((2 + s) / 2))

/-- The ℓ-th term of eq:prop4, K_ℓ τ_ℓ^{−(k+s+½)} x²(1 − x²)^{−1−s} Γ(k + s + ½)/(Γ(α)Γ(β)), with
K_ℓ = `Kc s ℓ`. -/
def T (x : ℝ) (s : ℂ) (l : ℤ) (k : ℕ) : ℂ :=
  Kc s l * tau x l ^ (-((k : ℂ) + s + 1 / 2)) * (Lc x s * Complex.Gamma (s + 1 / 2 + k))

/-- M_k of eq:prop4: x²(1 − x²)^{−1−s} Γ(k + s + ½)(K τ₀^{−(k+s+½)} + K′ τ₋₁^{−(k+s+½)}), with
K = `Kc s 0`/(Γ(α)Γ(β)) and K′ = `Kc s (-1)`/(Γ(α)Γ(β)). -/
def Mk (x : ℝ) (s : ℂ) (k : ℕ) : ℂ :=
  (x : ℂ) ^ 2 * ((1 - x ^ 2 : ℝ) : ℂ) ^ (-1 - s) * Complex.Gamma (k + s + 1 / 2) *
    (Kc s 0 / (Complex.Gamma ((1 + s) / 2) * Complex.Gamma ((2 + s) / 2)) * tau x 0 ^ (-((k : ℂ) + s + 1 / 2))
      + Kc s (-1) / (Complex.Gamma ((1 + s) / 2) * Complex.Gamma ((2 + s) / 2))
        * tau x (-1) ^ (-((k : ℂ) + s + 1 / 2)))

lemma Mk_eq (x : ℝ) (s : ℂ) (k : ℕ) : Mk x s k = T x s 0 k + T x s (-1) k := by
  rw [Mk, T, T, Lc, show (k : ℂ) + s + 1 / 2 = s + 1 / 2 + k by ring]
  ring

lemma Gamma_alpha_ne_zero {s : ℂ} (hs : s.im ≠ 0) : Complex.Gamma ((1 + s) / 2) ≠ 0 :=
  Proposition4Rate.Gamma_ne_zero_of_im (by simpa using hs)

lemma Gamma_beta_ne_zero {s : ℂ} (hs : s.im ≠ 0) : Complex.Gamma ((2 + s) / 2) ≠ 0 :=
  Proposition4Rate.Gamma_ne_zero_of_im (by simpa using hs)

lemma Gamma_gamma_ne_zero {s : ℂ} (hs : s.im ≠ 0) (k : ℕ) : Complex.Gamma (s + 1 / 2 + k) ≠ 0 :=
  Proposition4Rate.Gamma_ne_zero_of_im (by simpa using hs)

lemma Lc_ne_zero {x : ℝ} (h0 : 0 < x) (h1 : x < 1) {s : ℂ} (hs : s.im ≠ 0) : Lc x s ≠ 0 := by
  have hz : 0 < 1 - x ^ 2 := by nlinarith
  exact div_ne_zero (mul_ne_zero (pow_ne_zero 2 (Complex.ofReal_ne_zero.2 h0.ne'))
    (Proposition4Rate.ofReal_cpow_ne_zero hz _)) (mul_ne_zero (Gamma_alpha_ne_zero hs) (Gamma_beta_ne_zero hs))

lemma T_ne_zero {x : ℝ} (h0 : 0 < x) (h1 : x < 1) {s : ℂ} (hs : s.im ≠ 0) (l : ℤ) (k : ℕ) : T x s l k ≠ 0 :=
  mul_ne_zero (mul_ne_zero (Proposition4.Kc_ne_zero s l) (Proposition4.tau_cpow_ne_zero x l _))
    (mul_ne_zero (Lc_ne_zero h0 h1 hs) (Gamma_gamma_ne_zero hs k))

lemma K0_ne_zero {x : ℝ} (h0 : 0 < x) {s : ℂ} (hs : s.im ≠ 0) : K0 x s ≠ 0 :=
  div_ne_zero (mul_ne_zero (Complex.ofReal_ne_zero.2 h0.ne')
    (by rw [Ne, Complex.cpow_eq_zero_iff]; exact fun h => two_ne_zero h.1)) (Gamma_beta_ne_zero hs)

/-- Step (vi)'s identity: K₀Γ(k + β) times the ℓ-th Darboux term of H_k is the ℓ-th term of eq:prop4 times
Γ(k + α)Γ(k + β)/(Γ(k + 1)Γ(k + s + ½)) (`Proposition4Rate.ratio`). -/
lemma T_identity {x : ℝ} (h0 : 0 < x) (h1 : x < 1) {l : ℤ} (hl : l = 0 ∨ l = -1) {s : ℂ} (hs : s.im ≠ 0)
    (k : ℕ) : K0 x s * Complex.Gamma ((k : ℂ) + (2 + s) / 2) * DarbouxH.term x s l k =
      T x s l k * Proposition4Rate.ratio s k := by
  have hti := Proposition4.term_identity h0 h1 hl s (k : ℂ)
  have hα := Gamma_alpha_ne_zero hs
  have hβ := Gamma_beta_ne_zero hs
  have hγ := Gamma_gamma_ne_zero hs k
  have hf : (k.factorial : ℂ) ≠ 0 := by exact_mod_cast k.factorial_ne_zero
  have h1k : Complex.Gamma (1 + (k : ℂ)) = k.factorial := by rw [add_comm, Complex.Gamma_nat_eq_factorial]
  have hτ : (tau x l)⁻¹ ^ k = tau x l ^ (-(k : ℂ)) := by
    rw [Complex.cpow_neg, Complex.cpow_natCast, inv_pow]
  rw [DarbouxH.term, hτ, Proposition4Rate.ratio, Proposition4Rate.Fr, h1k, T, Lc, K0,
    show (k : ℂ) + (2 + s) / 2 = (2 + s) / 2 + k by ring]
  linear_combination (norm := skip) (Complex.Gamma ((2 + s) / 2 + k) * Complex.Gamma ((1 + s) / 2 + k) /
    (Complex.Gamma ((2 + s) / 2) * Complex.Gamma ((1 + s) / 2) * k.factorial)) * hti
  generalize Complex.Gamma (s + 1 / 2 + k) = G at hγ ⊢
  field_simp
  ring

/-- ‖T₋₁(k)‖ = W‖T₀(k)‖ with W = e^{−2 Im s(π − arg τ₋₁)} (`Proposition4.weight`). -/
lemma norm_T_neg_one (x : ℝ) (s : ℂ) (k : ℕ) :
    ‖T x s (-1) k‖ = Real.exp (-2 * s.im * (Real.pi - (tau x (-1)).arg)) * ‖T x s 0 k‖ := by
  have hw := Proposition4.weight x s (k : ℂ) (by simp)
  simp only [T]
  rw [norm_mul (Kc s (-1) * tau x (-1) ^ (-((k : ℂ) + s + 1 / 2))),
    norm_mul (Kc s 0 * tau x 0 ^ (-((k : ℂ) + s + 1 / 2))), hw]
  ring

/-- W ≠ 1 for Im s ≠ 0, since 0 < arg τ₋₁ < π. -/
lemma weight_ne_one (x : ℝ) {s : ℂ} (hs : s.im ≠ 0) :
    Real.exp (-2 * s.im * (Real.pi - (tau x (-1)).arg)) ≠ 1 := by
  have hθ := (Proposition4.arg_tau_neg_one_mem x).2
  rw [Ne, Real.exp_eq_one_iff]
  exact mul_ne_zero (mul_ne_zero (by norm_num) hs) (sub_pos.2 hθ).ne'

/-- The two terms of eq:prop4 do not cancel: ‖M_k‖ ≥ |1 − W| ‖T₀(k)‖. -/
lemma norm_Mk_ge (x : ℝ) (s : ℂ) (k : ℕ) :
    |1 - Real.exp (-2 * s.im * (Real.pi - (tau x (-1)).arg))| * ‖T x s 0 k‖ ≤ ‖Mk x s k‖ := by
  have h := abs_norm_sub_norm_le (T x s 0 k) (-T x s (-1) k)
  rw [norm_neg, sub_neg_eq_add, ← Mk_eq, norm_T_neg_one,
    show ‖T x s 0 k‖ - Real.exp (-2 * s.im * (Real.pi - (tau x (-1)).arg)) * ‖T x s 0 k‖ =
      (1 - Real.exp (-2 * s.im * (Real.pi - (tau x (-1)).arg))) * ‖T x s 0 k‖ by ring,
    abs_mul, abs_of_nonneg (norm_nonneg _)] at h
  exact h

/-- ‖T₀(k)‖ = c₀‖Γ(k + s + ½)‖/|τ₀|^k. -/
lemma norm_T_zero (x : ℝ) (s : ℂ) (k : ℕ) :
    ‖T x s 0 k‖ = ‖Kc s 0 * tau x 0 ^ (-(s + 1 / 2)) * Lc x s‖ *
      (‖Complex.Gamma (s + 1 / 2 + k)‖ / ‖tau x 0‖ ^ k) := by
  have hτ := Proposition4.tau_ne_zero x 0
  have hsplit : tau x 0 ^ (-((k : ℂ) + s + 1 / 2)) = tau x 0 ^ (-(s + 1 / 2)) * (tau x 0 ^ k)⁻¹ := by
    rw [show -((k : ℂ) + s + 1 / 2) = -(s + 1 / 2) + -(k : ℂ) by ring, Complex.cpow_add _ _ hτ]
    congr 1
    rw [Complex.cpow_neg, Complex.cpow_natCast]
  rw [T, hsplit]
  simp only [norm_mul, norm_inv, norm_pow]
  ring

/-- ‖Γ(k + s + ½)‖/ρ^k = ‖R_{s−3/2}(k + 1)‖ g(k), with g(k) = k!(k + 1)^{Re s − ½}/ρ^k (`Proposition4.gfac`). -/
lemma gamma_gfac (s : ℂ) {ρ : ℝ} (hρ : 0 < ρ) (k : ℕ) :
    ‖Complex.Gamma (s + 1 / 2 + k)‖ / ρ ^ k =
      ‖Proposition4.R (s - 3 / 2) (k + 1)‖ * gfac ρ (s.re - 1 / 2) k := by
  have hk : (0 : ℝ) < (k : ℝ) + 1 := by positivity
  have hre : (s - 3 / 2).re = s.re - 1 / 2 - 1 := by simp; ring
  rw [Proposition4.R, norm_div, norm_mul, Complex.norm_natCast_cpow_of_pos (Nat.succ_pos k), Complex.norm_natCast,
    gfac, show s - 3 / 2 + ((k + 1 : ℕ) : ℂ) + 1 = s + 1 / 2 + k by push_cast; ring, Nat.factorial_succ, hre]
  push_cast
  rw [Real.rpow_sub_one hk.ne']
  have hp : 0 < ((k : ℝ) + 1) ^ (s.re - 1 / 2) := Real.rpow_pos_of_pos hk _
  have hf : (0 : ℝ) < k.factorial := by exact_mod_cast k.factorial_pos
  field_simp

/-- R_{s−3/2}(k + 1) → 1, so it lies in [1/2, 2] for large k. -/
lemma R_eventually {s : ℂ} (hs : s.im ≠ 0) :
    ∀ᶠ k : ℕ in atTop, 1 / 2 ≤ ‖Proposition4.R (s - 3 / 2) (k + 1)‖ ∧
      ‖Proposition4.R (s - 3 / 2) (k + 1)‖ ≤ 2 := by
  have h := ((Proposition4.R_tendsto (s - 3 / 2) (Proposition4.add_nat_ne_zero (by simpa using hs))).comp
    (tendsto_add_atTop_nat 1)).norm
  rw [norm_one] at h
  filter_upwards [h.eventually (Icc_mem_nhds (show (1 / 2 : ℝ) < 1 by norm_num) (show (1 : ℝ) < 2 by norm_num))]
    with k hk
  exact hk

/-- K₀ a_k = ρ(k)(T₀(k)(1 + δ₀(k)) + T₋₁(k)(1 + δ₁(k))), with ρ(k) the Gamma ratio, from step (iii)'s
H_k = Σ_ℓ term_ℓ(k)(1 + δ_ℓ(k)). -/
lemma K0_acoef {x : ℝ} (h0 : 0 < x) (h1 : x < 1) {s : ℂ} (hs : s.im ≠ 0) {p : FormalMultilinearSeries ℂ ℂ ℂ}
    {δ₀ δ₁ : ℕ → ℂ} (hc : ∀ m, p.coeff m = DarbouxH.term x s 0 m * (1 + δ₀ m) +
      DarbouxH.term x s (-1) m * (1 + δ₁ m)) (k : ℕ) :
    K0 x s * acoef p s k =
      Proposition4Rate.ratio s k * (T x s 0 k * (1 + δ₀ k) + T x s (-1) k * (1 + δ₁ k)) := by
  have e0 := T_identity h0 h1 (Or.inl rfl) hs k
  have e1 := T_identity h0 h1 (Or.inr rfl) hs k
  rw [acoef, hc k]
  linear_combination (1 + δ₀ k) * e0 + (1 + δ₁ k) * e1

lemma ycoef_eq (x : ℝ) (s : ℂ) (p : FormalMultilinearSeries ℂ ℂ ℂ) (k : ℕ) :
    ycoef x s p k = K0 x s * ∑ j ∈ Finset.range (k + 1), ccoef ((2 + s) / 2) j * acoef p s (k - j) := by
  rw [ycoef, PowerSeries.coeff_mul, Finset.Nat.sum_antidiagonal_eq_sum_range_succ_mk]
  simp only [PowerSeries.coeff_mk]

/-- ‖ρ(k)‖ ≤ 1 + |c| when ‖ρ(k) − 1‖ ≤ |c|/k and k ≥ 1. -/
lemma norm_le_one_add {r : ℂ} {k c : ℝ} (hk : 1 ≤ k) (h : ‖r - 1‖ ≤ |c| / k) : ‖r‖ ≤ 1 + |c| := by
  have h1 : |c| / k ≤ |c| := div_le_self (abs_nonneg c) hk
  calc ‖r‖ = ‖(r - 1) + 1‖ := by rw [sub_add_cancel]
    _ ≤ ‖r - 1‖ + ‖(1 : ℂ)‖ := norm_add_le _ _
    _ ≤ 1 + |c| := by rw [norm_one]; linarith

/-- The upper bound of a_k at one k: from K₀a_k = ρ(k)(T₀(1 + δ₀) + T₋₁(1 + δ₁)) and ‖T₋₁‖ = W‖T₀‖. -/
lemma upper_at {Ka rt T0 T1 d0 d1 : ℂ} {k cr Cd W : ℝ} (hKa : Ka = rt * (T0 * (1 + d0) + T1 * (1 + d1)))
    (hk : 1 ≤ k) (hrt : ‖rt - 1‖ ≤ |cr| / k) (hd0 : ‖d0‖ ≤ |Cd| / k) (hd1 : ‖d1‖ ≤ |Cd| / k)
    (hT1 : ‖T1‖ = W * ‖T0‖) (hW : 0 ≤ W) : ‖Ka‖ ≤ (1 + |cr|) * (1 + |Cd|) * (1 + W) * ‖T0‖ := by
  have hr := norm_le_one_add hk hrt
  have hd : ∀ d : ℂ, ‖d‖ ≤ |Cd| / k → ‖1 + d‖ ≤ 1 + |Cd| := fun d h => by
    calc ‖1 + d‖ ≤ ‖(1 : ℂ)‖ + ‖d‖ := norm_add_le _ _
      _ ≤ 1 + |Cd| := by rw [norm_one]; linarith [div_le_self (abs_nonneg Cd) hk]
  have a0 := hd _ hd0
  have a1 := hd _ hd1
  rw [hKa]
  calc ‖rt * (T0 * (1 + d0) + T1 * (1 + d1))‖ ≤ ‖rt‖ * (‖T0‖ * ‖1 + d0‖ + ‖T1‖ * ‖1 + d1‖) := by
        rw [norm_mul, ← norm_mul T0, ← norm_mul T1]; gcongr; exact norm_add_le _ _
    _ ≤ (1 + |cr|) * (‖T0‖ * (1 + |Cd|) + W * ‖T0‖ * (1 + |Cd|)) := by
        rw [hT1]; gcongr
    _ = (1 + |cr|) * (1 + |Cd|) * (1 + W) * ‖T0‖ := by ring

/-- The error of eq:prop4 at one k: from y_k − M_k = K₀S + (ρ(k) − 1)M_k + ρ(k)(T₀δ₀ + T₋₁δ₁) with S the remainder of
Lemma product, ‖T₋₁‖ = W‖T₀‖, |1 − W|‖T₀‖ ≤ ‖M_k‖ and c₀g(k) ≤ 2‖T₀‖. -/
lemma error_at {Y M T0 T1 Sd rt d0 d1 K0 : ℂ} {g k cr Cd W c0 u E : ℝ}
    (hdec : Y - M = K0 * Sd + (rt - 1) * M + rt * (T0 * d0 + T1 * d1)) (hk : 1 ≤ k)
    (hSd : ‖Sd‖ ≤ E * g / k) (hrt : ‖rt - 1‖ ≤ |cr| / k) (hd0 : ‖d0‖ ≤ |Cd| / k) (hd1 : ‖d1‖ ≤ |Cd| / k)
    (hT1 : ‖T1‖ = W * ‖T0‖) (hW : 0 ≤ W) (hu : 0 < u) (hM : u * ‖T0‖ ≤ ‖M‖) (hc0 : 0 < c0)
    (hg : c0 * g ≤ 2 * ‖T0‖) (hE : 0 ≤ E) :
    ‖Y - M‖ ≤ (2 * ‖K0‖ * E / (c0 * u) + |cr| + (1 + |cr|) * |Cd| * (1 + W) / u) * (‖M‖ / k) := by
  have hk0 : 0 < k := by linarith
  have hr := norm_le_one_add hk hrt
  have hT0M : ‖T0‖ ≤ ‖M‖ / u := by rw [le_div_iff₀ hu]; linarith
  have hgM : g ≤ 2 * ‖M‖ / (c0 * u) := by
    rw [le_div_iff₀ (mul_pos hc0 hu)]; nlinarith
  have h1 : ‖Y - M‖ ≤ ‖K0‖ * ‖Sd‖ + ‖rt - 1‖ * ‖M‖ + ‖rt‖ * (‖T0‖ * ‖d0‖ + ‖T1‖ * ‖d1‖) := by
    rw [hdec]
    refine (norm_add₃_le).trans ?_
    rw [norm_mul, norm_mul, norm_mul rt, ← norm_mul T0, ← norm_mul T1]
    gcongr
    exact norm_add_le _ _
  have e1 : ‖K0‖ * ‖Sd‖ ≤ 2 * ‖K0‖ * E / (c0 * u) * (‖M‖ / k) := by
    calc ‖K0‖ * ‖Sd‖ ≤ ‖K0‖ * (E * (2 * ‖M‖ / (c0 * u)) / k) := by
          gcongr; exact hSd.trans (by gcongr)
      _ = 2 * ‖K0‖ * E / (c0 * u) * (‖M‖ / k) := by ring
  have e2 : ‖rt - 1‖ * ‖M‖ ≤ |cr| * (‖M‖ / k) := by
    calc ‖rt - 1‖ * ‖M‖ ≤ |cr| / k * ‖M‖ := by gcongr
      _ = |cr| * (‖M‖ / k) := by ring
  have e3 : ‖rt‖ * (‖T0‖ * ‖d0‖ + ‖T1‖ * ‖d1‖) ≤ (1 + |cr|) * |Cd| * (1 + W) / u * (‖M‖ / k) := by
    calc ‖rt‖ * (‖T0‖ * ‖d0‖ + ‖T1‖ * ‖d1‖) ≤ (1 + |cr|) * (‖T0‖ * (|Cd| / k) + W * ‖T0‖ * (|Cd| / k)) := by
          rw [hT1]; gcongr
      _ = (1 + |cr|) * ((1 + W) * |Cd| / k * ‖T0‖) := by ring
      _ ≤ (1 + |cr|) * ((1 + W) * |Cd| / k * (‖M‖ / u)) := by gcongr
      _ = (1 + |cr|) * |Cd| * (1 + W) / u * (‖M‖ / k) := by ring
  have hsplit : (2 * ‖K0‖ * E / (c0 * u) + |cr| + (1 + |cr|) * |Cd| * (1 + W) / u) * (‖M‖ / k) =
      2 * ‖K0‖ * E / (c0 * u) * (‖M‖ / k) + |cr| * (‖M‖ / k) + (1 + |cr|) * |Cd| * (1 + W) / u * (‖M‖ / k) := by
    ring
  rw [hsplit]
  linarith

lemma gfac_pos {ρ : ℝ} (hρ : 0 < ρ) (p : ℝ) (k : ℕ) : 0 < gfac ρ p k :=
  div_pos (mul_pos (Nat.cast_pos.2 k.factorial_pos) (Real.rpow_pos_of_pos (by positivity) _)) (pow_pos hρ _)

/-- **eq:prop4** (Proposition 4, |Φ| < (√3/2)π): y(ε) = x ₂F₁(α, β; κ(ε); x²) has an asymptotic series Σ y_kε^k at
ε → 0⁺ to every order, its coefficients are unique, and ‖y_k − M_k‖ ≤ C‖M_k‖/k for every k ≥ 1. -/
theorem eq_prop4 {x : ℝ} (h0 : 0 < x) (h1 : x < 1) (hP : |Proposition4.Phi x| < Real.sqrt 3 / 2 * Real.pi)
    {s : ℂ} (hs : s.im ≠ 0) (hs0 : -1 < s.re) (hs1 : s.re < 1) :
    ∃ y : ℕ → ℂ, Asymp (yfun x s) y ∧ (∀ u : ℕ → ℂ, Asymp (yfun x s) u → u = y) ∧
      ∃ C : ℝ, ∀ k : ℕ, 1 ≤ k → ‖y k - Mk x s k‖ ≤ C * ‖Mk x s k‖ / k := by
  obtain ⟨p, hp, hy⟩ := y_asymp h0 h1 hs hs0
  refine ⟨ycoef x s p, hy, fun u hu => y_unique hy hu, ?_⟩
  obtain ⟨Cd, δ₀, δ₁, hδ, hc⟩ := DarbouxH.step_iii_paper h0 h1 hP hs0 hs1 hp
  obtain ⟨cr, hcr0⟩ := (Proposition4Rate.ratio_isBigO hs).bound
  have hcr : ∀ᶠ k : ℕ in atTop, ‖Proposition4Rate.ratio s k - 1‖ ≤ cr * ‖1 / (k : ℝ)‖ := hcr0
  have hρ : 0 < ‖tau x 0‖ := norm_pos_iff.2 (Proposition4.tau_ne_zero x 0)
  have hρπ : ‖tau x 0‖ < Real.pi := (Proposition4.norm_tau0_lt_pi_iff x).2 hP
  obtain ⟨D, hD⟩ := ccoef_bound ((2 + s) / 2) (r := (‖tau x 0‖ + Real.pi) / 2) (by linarith) (by linarith)
  have hW0 : 0 < Real.exp (-2 * s.im * (Real.pi - (tau x (-1)).arg)) := Real.exp_pos _
  have hu : 0 < |1 - Real.exp (-2 * s.im * (Real.pi - (tau x (-1)).arg))| :=
    abs_pos.2 (sub_ne_zero.2 (weight_ne_one x hs).symm)
  have hc0 : 0 < ‖Kc s 0 * tau x 0 ^ (-(s + 1 / 2)) * Lc x s‖ :=
    norm_pos_iff.2 (mul_ne_zero (mul_ne_zero (Proposition4.Kc_ne_zero s 0) (Proposition4.tau_cpow_ne_zero x 0 _))
      (Lc_ne_zero h0 h1 hs))
  have hK : 0 < ‖K0 x s‖ := norm_pos_iff.2 (K0_ne_zero h0 hs)
  have hT0 : ∀ k : ℕ, ‖T x s 0 k‖ = ‖Kc s 0 * tau x 0 ^ (-(s + 1 / 2)) * Lc x s‖ *
      (‖Proposition4.R (s - 3 / 2) (k + 1)‖ * gfac ‖tau x 0‖ (s.re - 1 / 2) k) := fun k => by
    rw [norm_T_zero, gamma_gfac s hρ]
  have hMk : ∀ k : ℕ, |1 - Real.exp (-2 * s.im * (Real.pi - (tau x (-1)).arg))| * ‖T x s 0 k‖ ≤ ‖Mk x s k‖ :=
    norm_Mk_ge x s
  have hT1 : ∀ k : ℕ, ‖T x s (-1) k‖ = Real.exp (-2 * s.im * (Real.pi - (tau x (-1)).arg)) * ‖T x s 0 k‖ :=
    norm_T_neg_one x s
  have hKa : ∀ k : ℕ, K0 x s * acoef p s k = Proposition4Rate.ratio s k *
      (T x s 0 k * (1 + δ₀ k) + T x s (-1) k * (1 + δ₁ k)) := K0_acoef h0 h1 hs hc
  generalize Real.exp (-2 * s.im * (Real.pi - (tau x (-1)).arg)) = W at hW0 hu hMk hT1
  generalize ‖Kc s 0 * tau x 0 ^ (-(s + 1 / 2)) * Lc x s‖ = c0 at hc0 hT0
  generalize |1 - W| = u at hu hMk
  -- The four eventual facts at k: k ≥ 1, the δ bounds, the ratio bound, and R ∈ [1/2, 2].
  have hev : ∀ᶠ k : ℕ in atTop, 1 ≤ (k : ℝ) ∧ (‖δ₀ k‖ ≤ |Cd| / k ∧ ‖δ₁ k‖ ≤ |Cd| / k) ∧
      ‖Proposition4Rate.ratio s k - 1‖ ≤ |cr| / k ∧
      (1 / 2 ≤ ‖Proposition4.R (s - 3 / 2) (k + 1)‖ ∧ ‖Proposition4.R (s - 3 / 2) (k + 1)‖ ≤ 2) := by
    filter_upwards [eventually_ge_atTop 1, hδ, hcr, R_eventually hs] with k hk hd hr hR
    have hk1 : (1 : ℝ) ≤ k := by exact_mod_cast hk
    have hk0 : (0 : ℝ) ≤ k := by linarith
    refine ⟨hk1, ⟨hd.1.trans (by gcongr; exact le_abs_self _), hd.2.trans (by gcongr; exact le_abs_self _)⟩, ?_, hR⟩
    rw [Real.norm_of_nonneg (by positivity), ← mul_div_assoc, mul_one] at hr
    exact hr.trans (by gcongr; exact le_abs_self _)
  -- Upper bound on a_k for every k.
  obtain ⟨CA, hCA⟩ := all_of_eventually (u := fun k => ‖acoef p s k‖) (g := gfac ‖tau x 0‖ (s.re - 1 / 2))
    (gfac_pos hρ _) (C := (1 + |cr|) * (1 + |Cd|) * (1 + W) * (2 * c0) / ‖K0 x s‖) (by
      filter_upwards [hev] with k hk
      obtain ⟨hk1, ⟨hd0, hd1⟩, hrt, -, hR2⟩ := hk
      have hup := upper_at (hKa k) hk1 hrt hd0 hd1 (hT1 k) hW0.le
      have hT0le : ‖T x s 0 k‖ ≤ 2 * c0 * gfac ‖tau x 0‖ (s.re - 1 / 2) k := by
        rw [hT0 k]
        nlinarith [mul_le_mul_of_nonneg_left hR2 (mul_pos hc0 (gfac_pos hρ (s.re - 1 / 2) k)).le]
      rw [norm_mul] at hup
      show ‖acoef p s k‖ ≤ _
      rw [div_mul_eq_mul_div, le_div_iff₀ hK]
      have hA : 0 ≤ (1 + |cr|) * (1 + |Cd|) * (1 + W) := by positivity
      nlinarith [norm_nonneg (acoef p s k)])
  obtain ⟨E, hE, hprod⟩ := Proposition4.product_bound (a := acoef p s) (b := ccoef ((2 + s) / 2)) hρ
    (show ‖tau x 0‖ < (‖tau x 0‖ + Real.pi) / 2 by linarith) hCA hD
  -- The error bound eventually, then for every k ≥ 1.
  obtain ⟨C, hC⟩ := all_of_eventually_one (u := fun k => ‖ycoef x s p k - Mk x s k‖) (g := fun k => ‖Mk x s k‖ / k)
    (fun k hk => div_pos ((mul_pos hu (norm_pos_iff.2 (T_ne_zero h0 h1 hs 0 k))).trans_le (hMk k))
      (by exact_mod_cast hk))
    (C := 2 * ‖K0 x s‖ * E / (c0 * u) + |cr| + (1 + |cr|) * |Cd| * (1 + W) / u) (by
      filter_upwards [hev, eventually_ge_atTop 1] with k hk hk1'
      obtain ⟨hk1, ⟨hd0, hd1⟩, hrt, hR1, -⟩ := hk
      have hdec : ycoef x s p k - Mk x s k = K0 x s * ((∑ j ∈ Finset.range (k + 1),
          ccoef ((2 + s) / 2) j * acoef p s (k - j)) - ccoef ((2 + s) / 2) 0 * acoef p s k) +
          (Proposition4Rate.ratio s k - 1) * Mk x s k +
          Proposition4Rate.ratio s k * (T x s 0 k * δ₀ k + T x s (-1) k * δ₁ k) := by
        rw [ycoef_eq, ccoef_zero]
        linear_combination hKa k - Proposition4Rate.ratio s k * Mk_eq x s k
      have hg : c0 * gfac ‖tau x 0‖ (s.re - 1 / 2) k ≤ 2 * ‖T x s 0 k‖ := by
        rw [hT0 k]
        nlinarith [mul_le_mul_of_nonneg_left hR1 (mul_pos hc0 (gfac_pos hρ (s.re - 1 / 2) k)).le]
      exact error_at hdec hk1 (hprod k hk1') hrt hd0 hd1 (hT1 k) hW0.le hu (hMk k) hc0 hg hE)
  exact ⟨C, fun k hk => by rw [mul_div_assoc]; exact hC k hk⟩

/-- M_k ≠ 0: the two terms of eq:prop4 never cancel. -/
theorem Mk_ne_zero {x : ℝ} (h0 : 0 < x) (h1 : x < 1) {s : ℂ} (hs : s.im ≠ 0) (k : ℕ) : Mk x s k ≠ 0 := by
  have hu : 0 < |1 - Real.exp (-2 * s.im * (Real.pi - (tau x (-1)).arg))| :=
    abs_pos.2 (sub_ne_zero.2 (weight_ne_one x hs).symm)
  exact norm_pos_iff.1 ((mul_pos hu (norm_pos_iff.2 (T_ne_zero h0 h1 hs 0 k))).trans_le (norm_Mk_ge x s k))

/-- Two relative O(1/k) approximations of y_k, by M_k and by V_k, cannot both hold when ‖M_k − V_k‖ ≥ θ‖V_k‖
with θ > 0 and ‖M_k‖ ≤ Λ‖V_k‖. -/
lemma two_bounds_absurd {y M V : ℕ → ℂ} {θ Λ C C' : ℝ} (hθ : 0 < θ) (hV : ∀ k, 1 ≤ k → V k ≠ 0)
    (hMV : ∀ k, 1 ≤ k → θ * ‖V k‖ ≤ ‖M k - V k‖) (hM : ∀ k, 1 ≤ k → ‖M k‖ ≤ Λ * ‖V k‖)
    (h1 : ∀ k, 1 ≤ k → ‖y k - M k‖ ≤ C' * ‖M k‖ / k) (h2 : ∀ k, 1 ≤ k → ‖y k - V k‖ ≤ C * ‖V k‖ / k) :
    False := by
  obtain ⟨n, hn⟩ := exists_nat_gt ((|C'| * Λ + |C|) / θ)
  have hk : 1 ≤ n + 1 := by omega
  have hk0 : (0 : ℝ) < ((n + 1 : ℕ) : ℝ) := by positivity
  have hVk := norm_pos_iff.2 (hV _ hk)
  have tri : ‖M (n + 1) - V (n + 1)‖ ≤ ‖y (n + 1) - M (n + 1)‖ + ‖y (n + 1) - V (n + 1)‖ := by
    calc ‖M (n + 1) - V (n + 1)‖ = ‖(y (n + 1) - V (n + 1)) - (y (n + 1) - M (n + 1))‖ := by ring_nf
      _ ≤ ‖y (n + 1) - V (n + 1)‖ + ‖y (n + 1) - M (n + 1)‖ := norm_sub_le _ _
      _ = _ := add_comm _ _
  have e1 : C' * ‖M (n + 1)‖ ≤ |C'| * (Λ * ‖V (n + 1)‖) :=
    (mul_le_mul_of_nonneg_right (le_abs_self _) (norm_nonneg _)).trans
      (mul_le_mul_of_nonneg_left (hM _ hk) (abs_nonneg _))
  have e2 : C * ‖V (n + 1)‖ ≤ |C| * ‖V (n + 1)‖ := mul_le_mul_of_nonneg_right (le_abs_self _) (norm_nonneg _)
  have key : θ * ‖V (n + 1)‖ * ((n + 1 : ℕ) : ℝ) ≤ C' * ‖M (n + 1)‖ + C * ‖V (n + 1)‖ := by
    have h := (hMV _ hk).trans (tri.trans (add_le_add (h1 _ hk) (h2 _ hk)))
    rw [← add_div, le_div_iff₀ hk0] at h
    exact h
  have hθk : |C'| * Λ + |C| < θ * ((n + 1 : ℕ) : ℝ) := by
    rw [div_lt_iff₀ hθ] at hn
    push_cast at hn ⊢
    nlinarith
  nlinarith [mul_lt_mul_of_pos_right hθk hVk]

/-- Control: eq:prop4 without the ℓ = −1 term is false. No asymptotic series of y has ‖y_k − T₀(k)‖ ≤ C‖T₀(k)‖/k for
every k ≥ 1, since ‖T₋₁(k)‖ = W‖T₀(k)‖ with W > 0. -/
theorem control_drop_neg_one {x : ℝ} (h0 : 0 < x) (h1 : x < 1)
    (hP : |Proposition4.Phi x| < Real.sqrt 3 / 2 * Real.pi) {s : ℂ} (hs : s.im ≠ 0) (hs0 : -1 < s.re)
    (hs1 : s.re < 1) :
    ¬ ∃ y : ℕ → ℂ, Asymp (yfun x s) y ∧ ∃ C : ℝ, ∀ k : ℕ, 1 ≤ k → ‖y k - T x s 0 k‖ ≤ C * ‖T x s 0 k‖ / k := by
  rintro ⟨y, hy, C, hC⟩
  obtain ⟨y', -, huniq, C', hC'⟩ := eq_prop4 h0 h1 hP hs hs0 hs1
  obtain rfl := huniq y hy
  have hT1 := norm_T_neg_one x s
  refine two_bounds_absurd (M := Mk x s) (V := T x s 0) (θ := Real.exp (-2 * s.im * (Real.pi - (tau x (-1)).arg)))
    (Λ := 1 + Real.exp (-2 * s.im * (Real.pi - (tau x (-1)).arg))) (Real.exp_pos _)
    (fun k _ => T_ne_zero h0 h1 hs 0 k) (fun k _ => ?_) (fun k _ => ?_) hC' hC
  · rw [Mk_eq, add_sub_cancel_left, hT1 k]
  · rw [Mk_eq, add_mul, one_mul, ← hT1 k]
    exact norm_add_le _ _

/-- Control: eq:prop4 with M_k multiplied by c ≠ 1 is false. -/
theorem scaled_not_asymp {x : ℝ} (h0 : 0 < x) (h1 : x < 1)
    (hP : |Proposition4.Phi x| < Real.sqrt 3 / 2 * Real.pi) {s : ℂ} (hs : s.im ≠ 0) (hs0 : -1 < s.re)
    (hs1 : s.re < 1) {c : ℂ} (hc0 : c ≠ 0) (hc : c ≠ 1) :
    ¬ ∃ y : ℕ → ℂ, Asymp (yfun x s) y ∧ ∃ C : ℝ, ∀ k : ℕ, 1 ≤ k →
      ‖y k - c * Mk x s k‖ ≤ C * ‖c * Mk x s k‖ / k := by
  rintro ⟨y, hy, C, hC⟩
  obtain ⟨y', -, huniq, C', hC'⟩ := eq_prop4 h0 h1 hP hs hs0 hs1
  obtain rfl := huniq y hy
  have hcn : 0 < ‖c‖ := norm_pos_iff.2 hc0
  refine two_bounds_absurd (M := Mk x s) (V := fun k => c * Mk x s k) (θ := ‖1 - c‖ / ‖c‖) (Λ := 1 / ‖c‖)
    (div_pos (norm_pos_iff.2 (sub_ne_zero.2 hc.symm)) hcn)
    (fun k _ => mul_ne_zero hc0 (Mk_ne_zero h0 h1 hs k)) (fun k _ => le_of_eq ?_) (fun k _ => le_of_eq ?_) hC' hC
  · rw [show Mk x s k - c * Mk x s k = (1 - c) * Mk x s k by ring, norm_mul, norm_mul]
    field_simp
  · rw [norm_mul]
    field_simp

/-- 2^{i/2} ≠ 1, since 0 < (ln 2)/2 < 2π. -/
lemma two_cpow_I_half_ne_one : (2 : ℂ) ^ (Complex.I / 2) ≠ 1 := by
  rw [Complex.cpow_def_of_ne_zero two_ne_zero, Ne, Complex.exp_eq_one_iff]
  rintro ⟨n, hn⟩
  have hlog : Complex.log 2 = ((Real.log 2 : ℝ) : ℂ) := by
    rw [Complex.ofReal_log (by norm_num : (0 : ℝ) ≤ 2)]; norm_num
  rw [hlog] at hn
  have him := congrArg Complex.im hn
  simp at him
  rw [Complex.log_re, Complex.norm_ofNat] at him
  have hl0 : 0 < Real.log 2 := Real.log_pos one_lt_two
  have hl1 : Real.log 2 < 1 := by have := Real.log_two_lt_d9; linarith
  have hπ := Real.pi_gt_three
  rcases le_or_gt n 0 with h | h
  · have : (n : ℝ) ≤ 0 := by exact_mod_cast h
    nlinarith
  · have : (1 : ℝ) ≤ n := by exact_mod_cast h
    nlinarith

/-- Control: eq:prop4 with K and K′ both multiplied by 2^{s/2} (the factor 2^{1−β} of K₀ read as 2) is false, at
s = i and every admissible x. -/
theorem control_K_scale {x : ℝ} (h0 : 0 < x) (h1 : x < 1)
    (hP : |Proposition4.Phi x| < Real.sqrt 3 / 2 * Real.pi) :
    ¬ ∃ y : ℕ → ℂ, Asymp (yfun x Complex.I) y ∧ ∃ C : ℝ, ∀ k : ℕ, 1 ≤ k →
      ‖y k - (2 : ℂ) ^ (Complex.I / 2) * Mk x Complex.I k‖ ≤ C * ‖(2 : ℂ) ^ (Complex.I / 2) * Mk x Complex.I k‖ / k :=
  scaled_not_asymp h0 h1 hP (by simp) (by simp) (by simp)
    (by rw [Ne, Complex.cpow_eq_zero_iff]; exact fun h => two_ne_zero h.1) two_cpow_I_half_ne_one

/-- Control: the combining step fails at W = 1. No c > 0 has c‖a‖ ≤ ‖a + b‖ whenever ‖b‖ = 1·‖a‖ (a = 1, b = −1). -/
theorem control_combine : ¬ ∃ c : ℝ, 0 < c ∧ ∀ a b : ℂ, ‖b‖ = 1 * ‖a‖ → c * ‖a‖ ≤ ‖a + b‖ := by
  rintro ⟨c, hc, h⟩
  have := h 1 (-1) (by simp)
  simp at this
  linarith

end DSS.Proposition4Product
