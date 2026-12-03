import DSS.Proposition4Watson

/-!
# Proposition 4 of the math paper, step (iv): Binet's series of the prefactor (#1135, FORMAL.md row 8)

Work in progress; the file header is completed with section 5.
-/

open Complex Filter Topology Set MeasureTheory Asymptotics

noncomputable section

namespace DSS.Proposition4Binet

/-! ## 1. The formal exponential and its Gevrey bound -/

/-- The n-th coefficient of exp of the formal series Σ ℓ_j X^j; with ℓ_0 = 0 the powers k > n add nothing. -/
def pexp (ℓ : ℕ → ℂ) (n : ℕ) : ℂ :=
  ∑ k ∈ Finset.range (n + 1), PowerSeries.coeff n (PowerSeries.mk ℓ ^ k) / (k.factorial : ℂ)

/-- Σ_{j≤n} ‖f_j‖ r^j/j!, submultiplicative under the Cauchy product (`wsum_mul`). -/
def wsum (r : ℝ) (n : ℕ) (f : PowerSeries ℂ) : ℝ :=
  ∑ j ∈ Finset.range (n + 1), ‖PowerSeries.coeff j f‖ * (r ^ j / (j.factorial : ℝ))

lemma weight_le {r : ℝ} (hr : 0 ≤ r) {i j : ℕ} (h : i ≤ j) :
    r ^ j / (j.factorial : ℝ) ≤ r ^ i / (i.factorial : ℝ) * (r ^ (j - i) / ((j - i).factorial : ℝ)) := by
  obtain ⟨k, rfl⟩ := Nat.exists_eq_add_of_le h
  rw [Nat.add_sub_cancel_left, div_mul_div_comm, ← pow_add]
  apply div_le_div_of_nonneg_left (by positivity) (by positivity)
  exact_mod_cast Nat.le_of_dvd (Nat.factorial_pos _) (Nat.factorial_mul_factorial_dvd_factorial_add i k)

lemma norm_coeff_mul_le (f g : PowerSeries ℂ) (j : ℕ) :
    ‖PowerSeries.coeff j (f * g)‖ ≤
      ∑ i ∈ Finset.range (j + 1), ‖PowerSeries.coeff i f‖ * ‖PowerSeries.coeff (j - i) g‖ := by
  rw [PowerSeries.coeff_mul, Finset.Nat.sum_antidiagonal_eq_sum_range_succ_mk]
  refine (norm_sum_le _ _).trans (le_of_eq ?_)
  exact Finset.sum_congr rfl fun i _ => norm_mul _ _

lemma wsum_nonneg (r : ℝ) (hr : 0 ≤ r) (n : ℕ) (f : PowerSeries ℂ) : 0 ≤ wsum r n f :=
  Finset.sum_nonneg fun _ _ => by positivity

lemma wsum_mul {r : ℝ} (hr : 0 ≤ r) (n : ℕ) (f g : PowerSeries ℂ) :
    wsum r n (f * g) ≤ wsum r n f * wsum r n g := by
  set a : ℕ → ℝ := fun i => ‖PowerSeries.coeff i f‖ * (r ^ i / (i.factorial : ℝ)) with ha
  set b : ℕ → ℝ := fun i => ‖PowerSeries.coeff i g‖ * (r ^ i / (i.factorial : ℝ)) with hb
  have ha0 : ∀ i, 0 ≤ a i := fun i => by positivity
  have hb0 : ∀ i, 0 ≤ b i := fun i => by positivity
  calc wsum r n (f * g)
      ≤ ∑ j ∈ Finset.range (n + 1), ∑ i ∈ Finset.range (j + 1), a i * b (j - i) := by
        refine Finset.sum_le_sum fun j _ => ?_
        calc ‖PowerSeries.coeff j (f * g)‖ * (r ^ j / (j.factorial : ℝ))
            ≤ (∑ i ∈ Finset.range (j + 1), ‖PowerSeries.coeff i f‖ * ‖PowerSeries.coeff (j - i) g‖) *
                (r ^ j / (j.factorial : ℝ)) :=
              mul_le_mul_of_nonneg_right (norm_coeff_mul_le f g j) (by positivity)
          _ = ∑ i ∈ Finset.range (j + 1), ‖PowerSeries.coeff i f‖ * ‖PowerSeries.coeff (j - i) g‖ *
                (r ^ j / (j.factorial : ℝ)) := Finset.sum_mul _ _ _
          _ ≤ _ := by
              refine Finset.sum_le_sum fun i hi => ?_
              have hij : i ≤ j := Nat.lt_succ_iff.1 (Finset.mem_range.1 hi)
              have hw := weight_le hr hij
              simp only [ha, hb]
              calc ‖PowerSeries.coeff i f‖ * ‖PowerSeries.coeff (j - i) g‖ * (r ^ j / (j.factorial : ℝ))
                  ≤ ‖PowerSeries.coeff i f‖ * ‖PowerSeries.coeff (j - i) g‖ *
                      (r ^ i / (i.factorial : ℝ) * (r ^ (j - i) / ((j - i).factorial : ℝ))) :=
                    mul_le_mul_of_nonneg_left hw (by positivity)
                _ = _ := by ring
    _ = ∑ i ∈ Finset.range (n + 1), ∑ k ∈ Finset.range (n + 1 - i), a i * b k :=
        Finset.sum_range_diag_flip (n + 1) fun i k => a i * b k
    _ ≤ ∑ i ∈ Finset.range (n + 1), ∑ k ∈ Finset.range (n + 1), a i * b k := by
        refine Finset.sum_le_sum fun i _ => ?_
        exact Finset.sum_le_sum_of_subset_of_nonneg (Finset.range_mono (Nat.sub_le _ _))
          fun k _ _ => mul_nonneg (ha0 i) (hb0 k)
    _ = wsum r n f * wsum r n g := by rw [wsum, wsum, Finset.sum_mul_sum]

lemma wsum_one (r : ℝ) (n : ℕ) : wsum r n 1 = 1 := by
  rw [wsum, Finset.sum_eq_single 0]
  · simp
  · intro j _ hj
    simp [PowerSeries.coeff_one, hj]
  · intro h; simp at h

lemma wsum_pow {r : ℝ} (hr : 0 ≤ r) (n : ℕ) (f : PowerSeries ℂ) (k : ℕ) :
    wsum r n (f ^ k) ≤ wsum r n f ^ k := by
  induction k with
  | zero => simp [wsum_one]
  | succ k ih =>
    rw [pow_succ, pow_succ]
    exact (wsum_mul hr n _ _).trans
      (mul_le_mul_of_nonneg_right ih (wsum_nonneg r hr n f))

lemma term_le_wsum {r : ℝ} (hr : 0 ≤ r) (n : ℕ) (f : PowerSeries ℂ) :
    ‖PowerSeries.coeff n f‖ * (r ^ n / (n.factorial : ℝ)) ≤ wsum r n f :=
  Finset.single_le_sum (f := fun j => ‖PowerSeries.coeff j f‖ * (r ^ j / (j.factorial : ℝ)))
    (fun j _ => by positivity) (Finset.self_mem_range_succ n)

/-- If ℓ_0 = 0 and ‖ℓ_j‖ ≤ C j!/R^j, the coefficients of exp(Σℓ_jX^j) satisfy ‖p_n‖ ≤ exp(C/(1 − r/R)) n!/r^n
for every 0 < r < R. -/
theorem pexp_bound {ℓ : ℕ → ℂ} {C R r : ℝ} (hC : 0 ≤ C) (hr : 0 < r) (hrR : r < R)
    (hℓ : ∀ j, ‖ℓ j‖ ≤ C * j.factorial / R ^ j) (n : ℕ) :
    ‖pexp ℓ n‖ ≤ Real.exp (C / (1 - r / R)) * n.factorial / r ^ n := by
  have hR : 0 < R := hr.trans hrR
  set q := r / R with hq
  have hq0 : 0 ≤ q := by positivity
  have hq1 : q < 1 := (div_lt_one hR).2 hrR
  set S := C / (1 - q)
  have hS : 0 ≤ S := div_nonneg hC (by linarith)
  have hW : wsum r n (PowerSeries.mk ℓ) ≤ S := by
    calc wsum r n (PowerSeries.mk ℓ) ≤ ∑ j ∈ Finset.range (n + 1), C * q ^ j := by
          refine Finset.sum_le_sum fun j _ => ?_
          rw [PowerSeries.coeff_mk]
          calc ‖ℓ j‖ * (r ^ j / (j.factorial : ℝ)) ≤ C * j.factorial / R ^ j * (r ^ j / (j.factorial : ℝ)) :=
                mul_le_mul_of_nonneg_right (hℓ j) (by positivity)
            _ = C * q ^ j := by
                rw [hq, div_pow]
                have : (j.factorial : ℝ) ≠ 0 := by positivity
                have : R ^ j ≠ 0 := by positivity
                field_simp
      _ = C * ∑ j ∈ Finset.range (n + 1), q ^ j := by rw [Finset.mul_sum]
      _ ≤ C * (1 - q)⁻¹ := by
          refine mul_le_mul_of_nonneg_left ?_ hC
          rw [← tsum_geometric_of_lt_one hq0 hq1]
          exact (summable_geometric_of_lt_one hq0 hq1).sum_le_tsum _ fun j _ => by positivity
      _ = S := (div_eq_mul_inv C (1 - q)).symm
  have hsum : ‖pexp ℓ n‖ * (r ^ n / (n.factorial : ℝ)) ≤ Real.exp S := by
    calc ‖pexp ℓ n‖ * (r ^ n / (n.factorial : ℝ))
        ≤ ∑ k ∈ Finset.range (n + 1), ‖PowerSeries.coeff n (PowerSeries.mk ℓ ^ k)‖ / (k.factorial : ℝ) *
            (r ^ n / (n.factorial : ℝ)) := by
          rw [← Finset.sum_mul]
          refine mul_le_mul_of_nonneg_right ((norm_sum_le _ _).trans (le_of_eq ?_)) (by positivity)
          refine Finset.sum_congr rfl fun k _ => ?_
          rw [norm_div, Complex.norm_natCast]
      _ ≤ ∑ k ∈ Finset.range (n + 1), S ^ k / (k.factorial : ℝ) := by
          refine Finset.sum_le_sum fun k _ => ?_
          rw [div_mul_eq_mul_div, mul_comm]
          rw [mul_div_assoc] at *
          have h1 := term_le_wsum hr.le n (PowerSeries.mk ℓ ^ k)
          have h2 := wsum_pow hr.le n (PowerSeries.mk ℓ) k
          have h3 : wsum r n (PowerSeries.mk ℓ) ^ k ≤ S ^ k :=
            pow_le_pow_left₀ (wsum_nonneg r hr.le n _) hW k
          calc r ^ n / (n.factorial : ℝ) * (‖PowerSeries.coeff n (PowerSeries.mk ℓ ^ k)‖ / (k.factorial : ℝ))
              = ‖PowerSeries.coeff n (PowerSeries.mk ℓ ^ k)‖ * (r ^ n / (n.factorial : ℝ)) /
                  (k.factorial : ℝ) := by ring
            _ ≤ S ^ k / (k.factorial : ℝ) :=
                div_le_div_of_nonneg_right (h1.trans (h2.trans h3)) (by positivity)
      _ ≤ Real.exp S := Real.sum_le_exp_of_nonneg hS (n + 1)
  have hpos : 0 < r ^ n / (n.factorial : ℝ) := by positivity
  calc ‖pexp ℓ n‖ = ‖pexp ℓ n‖ * (r ^ n / (n.factorial : ℝ)) / (r ^ n / (n.factorial : ℝ)) := by
        field_simp
    _ ≤ Real.exp S / (r ^ n / (n.factorial : ℝ)) := div_le_div_of_nonneg_right hsum hpos.le
    _ = Real.exp S * n.factorial / r ^ n := by field_simp

/-! ## 2. exp of an asymptotic series -/

lemma isBigO_cpow_nat (N : ℕ) :
    (fun ε : ℝ => (ε : ℂ) ^ N) =O[𝓝[>] (0 : ℝ)] fun ε : ℝ => ε ^ N :=
  isBigO_of_le _ fun ε => by simp [norm_pow]

lemma pow_isBigO_pow {m k : ℕ} (h : m ≤ k) :
    (fun ε : ℝ => ε ^ k) =O[𝓝[>] (0 : ℝ)] fun ε : ℝ => ε ^ m := by
  refine IsBigO.of_bound 1 ?_
  filter_upwards [Ioo_mem_nhdsGT (zero_lt_one' ℝ)] with ε hε
  rw [one_mul, norm_pow, norm_pow]
  exact pow_le_pow_of_le_one (norm_nonneg _) (by rw [Real.norm_eq_abs, abs_of_pos hε.1]; exact hε.2.le) h

lemma tendsto_pow_nhdsGT {N : ℕ} (hN : 0 < N) :
    Tendsto (fun ε : ℝ => ε ^ N) (𝓝[>] 0) (𝓝 0) := by
  have h : Tendsto (fun ε : ℝ => ε ^ N) (𝓝 0) (𝓝 (0 ^ N)) := (continuous_pow N).tendsto 0
  rw [zero_pow hN.ne'] at h
  exact h.mono_left nhdsWithin_le_nhds

lemma coeff_mk_pow_eq_zero {ℓ : ℕ → ℂ} (hℓ0 : ℓ 0 = 0) {d k : ℕ} (h : d < k) :
    PowerSeries.coeff d (PowerSeries.mk ℓ ^ k) = 0 := by
  have hX : (PowerSeries.X : PowerSeries ℂ) ∣ PowerSeries.mk ℓ := by
    rw [PowerSeries.X_dvd_iff, ← PowerSeries.coeff_zero_eq_constantCoeff_apply, PowerSeries.coeff_mk, hℓ0]
  exact (PowerSeries.X_pow_dvd_iff.1 (pow_dvd_pow_of_dvd hX k)) d h

lemma pexp_eq_sum {ℓ : ℕ → ℂ} (hℓ0 : ℓ 0 = 0) {d N : ℕ} (h : d < N) :
    pexp ℓ d = ∑ k ∈ Finset.range N, PowerSeries.coeff d (PowerSeries.mk ℓ ^ k) / (k.factorial : ℂ) := by
  refine Finset.sum_subset (Finset.range_mono h) fun k _ hk' => ?_
  rw [coeff_mk_pow_eq_zero hℓ0 (by simp only [Finset.mem_range, not_lt] at hk'; omega), zero_div]

lemma coeff_trunc_pow (f : PowerSeries ℂ) {N d : ℕ} (h : d < N) (k : ℕ) :
    ((PowerSeries.trunc N f) ^ k).coeff d = PowerSeries.coeff d (f ^ k) := by
  have h1 := congrArg (fun p : Polynomial ℂ => p.coeff d) (PowerSeries.trunc_trunc_pow f N k)
  simp only [PowerSeries.coeff_trunc, ite_eq_left h] at h1
  rw [← Polynomial.coeff_coe, Polynomial.coe_pow, h1]

lemma eval_trunc (ℓ : ℕ → ℂ) (N : ℕ) (x : ℂ) :
    (PowerSeries.trunc N (PowerSeries.mk ℓ)).eval x = ∑ j ∈ Finset.range N, ℓ j * x ^ j := by
  cases N with
  | zero => simp
  | succ n =>
    rw [Polynomial.eval_eq_sum_range' (PowerSeries.natDegree_trunc_lt _ n)]
    refine Finset.sum_congr rfl fun j hj => ?_
    rw [PowerSeries.coeff_trunc, ite_eq_left (Finset.mem_range.1 hj), PowerSeries.coeff_mk]

/-- If L(ε) has the asymptotic series Σℓ_jε^j with ℓ_0 = 0 as ε → 0⁺, to every order, then exp(L(ε)) has the series
Σ pexp(ℓ)_j ε^j, to every order. -/
theorem exp_asymp {L : ℝ → ℂ} {ℓ : ℕ → ℂ} (hℓ0 : ℓ 0 = 0)
    (hL : ∀ N : ℕ, (fun ε : ℝ => L ε - ∑ j ∈ Finset.range N, ℓ j * (ε : ℂ) ^ j) =O[𝓝[>] (0 : ℝ)]
      fun ε : ℝ => ε ^ N) (N : ℕ) :
    (fun ε : ℝ => Complex.exp (L ε) - ∑ j ∈ Finset.range N, pexp ℓ j * (ε : ℂ) ^ j) =O[𝓝[>] (0 : ℝ)]
      fun ε : ℝ => ε ^ N := by
  suffices H : ∀ n : ℕ, (fun ε : ℝ => Complex.exp (L ε) - ∑ j ∈ Finset.range (n + 1), pexp ℓ j * (ε : ℂ) ^ j)
      =O[𝓝[>] (0 : ℝ)] fun ε : ℝ => ε ^ (n + 1) by
    cases N with
    | zero =>
      have h := (H 0).trans (pow_isBigO_pow (Nat.zero_le 1))
      simp only [pow_zero] at h
      have h2 : (fun _ : ℝ => pexp ℓ 0) =O[𝓝[>] (0 : ℝ)] fun _ : ℝ => (1 : ℝ) :=
        isBigO_const_const _ one_ne_zero _
      simpa using h.add h2
    | succ n => exact H n
  intro n
  have hN : 0 < n + 1 := Nat.succ_pos n
  set P : ℝ → ℂ := fun ε => ∑ j ∈ Finset.range (n + 1), ℓ j * (ε : ℂ) ^ j with hP
  have hD := hL (n + 1)
  have hP1 : P =O[𝓝[>] (0 : ℝ)] fun ε : ℝ => ε := by
    have h1 := hL 1
    simp only [Finset.sum_range_one, pow_zero, mul_one, hℓ0, sub_zero] at h1
    have h2 : (fun ε : ℝ => L ε - P ε) =O[𝓝[>] (0 : ℝ)] fun ε : ℝ => ε ^ 1 :=
      hD.trans (pow_isBigO_pow (by omega))
    simpa using h1.sub h2
  have hPt : Tendsto P (𝓝[>] 0) (𝓝 0) :=
    hP1.trans_tendsto (tendsto_id.mono_left nhdsWithin_le_nhds)
  have hexpP : (fun ε => Complex.exp (P ε)) =O[𝓝[>] (0 : ℝ)] fun _ : ℝ => (1 : ℝ) :=
    ((Complex.continuous_exp.tendsto 0).comp hPt).isBigO_one ℝ
  have hDt : Tendsto (fun ε => L ε - P ε) (𝓝[>] 0) (𝓝 0) := hD.trans_tendsto (tendsto_pow_nhdsGT hN)
  have hDn : Tendsto (fun ε => ‖L ε - P ε‖) (𝓝[>] 0) (𝓝 0) := by simpa using hDt.norm
  have ha1 : (fun ε => Complex.exp (L ε - P ε) - 1) =O[𝓝[>] (0 : ℝ)] fun ε => L ε - P ε := by
    refine IsBigO.of_bound 2 ?_
    filter_upwards [hDn.eventually (eventually_le_nhds zero_lt_one)] with ε hε
    exact Complex.norm_exp_sub_one_le hε
  have ha : (fun ε => Complex.exp (L ε) - Complex.exp (P ε)) =O[𝓝[>] (0 : ℝ)] fun ε : ℝ => ε ^ (n + 1) := by
    have h := hexpP.mul (ha1.trans hD)
    simp only [one_mul] at h
    refine h.congr_left fun ε => ?_
    rw [mul_sub, mul_one, ← Complex.exp_add, add_sub_cancel]
  have hb : (fun ε => Complex.exp (P ε) - ∑ m ∈ Finset.range (n + 1), P ε ^ m / (m.factorial : ℂ))
      =O[𝓝[>] (0 : ℝ)] fun ε : ℝ => ε ^ (n + 1) := by
    have hPn : Tendsto (fun ε => ‖P ε‖) (𝓝[>] 0) (𝓝 0) := by simpa using hPt.norm
    obtain ⟨K, hK⟩ : ∃ K : ℝ, ∀ x : ℂ, ‖x‖ ≤ 1 →
        ‖Complex.exp x - ∑ m ∈ Finset.range (n + 1), x ^ m / (m.factorial : ℂ)‖ ≤ ‖x‖ ^ (n + 1) * K :=
      ⟨_, fun x hx => Complex.exp_bound hx hN⟩
    have h1 : (fun ε => Complex.exp (P ε) - ∑ m ∈ Finset.range (n + 1), P ε ^ m / (m.factorial : ℂ))
        =O[𝓝[>] (0 : ℝ)] fun ε => P ε ^ (n + 1) := by
      refine IsBigO.of_bound K ?_
      filter_upwards [hPn.eventually (eventually_le_nhds zero_lt_one)] with ε hε
      exact (hK _ hε).trans (le_of_eq (by rw [norm_pow]; ring))
    exact h1.trans (hP1.pow (n + 1))
  have hc : (fun ε : ℝ => ∑ m ∈ Finset.range (n + 1), P ε ^ m / (m.factorial : ℂ) -
      ∑ j ∈ Finset.range (n + 1), pexp ℓ j * (ε : ℂ) ^ j) =O[𝓝[>] (0 : ℝ)] fun ε : ℝ => ε ^ (n + 1) := by
    set T := PowerSeries.trunc (n + 1) (PowerSeries.mk ℓ) with hT
    set q : Polynomial ℂ := ∑ k ∈ Finset.range (n + 1), Polynomial.C ((k.factorial : ℂ)⁻¹) * T ^ k with hq
    set s : Polynomial ℂ := ∑ j ∈ Finset.range (n + 1), Polynomial.C (pexp ℓ j) * Polynomial.X ^ j with hs
    have hdvd : Polynomial.X ^ (n + 1) ∣ q - s := by
      rw [Polynomial.X_pow_dvd_iff]
      intro d hd
      rw [Polynomial.coeff_sub, sub_eq_zero]
      simp only [hq, hs, Polynomial.finsetSum_coeff, Polynomial.coeff_C_mul, Polynomial.coeff_X_pow, mul_ite,
        mul_one, mul_zero, Finset.sum_ite_eq, Finset.mem_range, hd, ↓reduceIte]
      rw [pexp_eq_sum hℓ0 hd]
      refine Finset.sum_congr rfl fun k _ => ?_
      rw [hT, coeff_trunc_pow _ hd]
      ring
    obtain ⟨r, hr⟩ := hdvd
    have hev : ∀ ε : ℝ, ∑ m ∈ Finset.range (n + 1), P ε ^ m / (m.factorial : ℂ) -
        ∑ j ∈ Finset.range (n + 1), pexp ℓ j * (ε : ℂ) ^ j = (ε : ℂ) ^ (n + 1) * r.eval (ε : ℂ) := by
      intro ε
      have h := congrArg (Polynomial.eval (ε : ℂ)) hr
      simp only [Polynomial.eval_sub, Polynomial.eval_mul, Polynomial.eval_pow, Polynomial.eval_X, hq, hs,
        Polynomial.eval_finsetSum, Polynomial.eval_C, hT, eval_trunc] at h
      rw [← h, hP]
      simp only [div_eq_mul_inv]
      congr 1
      exact Finset.sum_congr rfl fun k _ => mul_comm _ _
    have hr0 : (fun ε : ℝ => r.eval (ε : ℂ)) =O[𝓝[>] (0 : ℝ)] fun _ => (1 : ℝ) :=
      ((((r.continuous).comp Complex.continuous_ofReal).tendsto 0).mono_left nhdsWithin_le_nhds).isBigO_one ℝ
    have h := (isBigO_cpow_nat (n + 1)).mul hr0
    simp only [mul_one] at h
    exact h.congr_left fun ε => (hev ε).symm
  refine ((ha.add hb).add hc).congr_left fun ε => ?_
  ring


/-! ## 3. Binet's density -/

/-- E(t) = (1 − e^{−t})/t, with E(0) = 1. -/
def E : ℂ → ℂ := dslope (fun t => 1 - Complex.exp (-t)) 0

lemma hasDerivAt_one_sub_exp_neg (t : ℂ) :
    HasDerivAt (fun t : ℂ => 1 - Complex.exp (-t)) (Complex.exp (-t)) t := by
  convert ((hasDerivAt_neg t).cexp).const_sub 1 using 1; ring

lemma E_of_ne {t : ℂ} (ht : t ≠ 0) : E t = (1 - Complex.exp (-t)) / t := by
  rw [E, dslope_of_ne _ ht, slope_def_module]
  simp [div_eq_inv_mul]

lemma E_zero : E 0 = 1 := by
  rw [E, dslope_same, (hasDerivAt_one_sub_exp_neg 0).deriv]; simp

lemma differentiable_E : Differentiable ℂ E := by
  have hd : Differentiable ℂ (fun t : ℂ => 1 - Complex.exp (-t)) :=
    fun t => (hasDerivAt_one_sub_exp_neg t).differentiableAt
  rw [← differentiableOn_univ] at hd ⊢
  exact (differentiableOn_dslope Filter.univ_mem).2 hd

/-- E has no zero in the disc of radius 2π: its zeros are 2πim, m ≠ 0. -/
lemma E_ne_zero {z : ℂ} (hz : ‖z‖ < 2 * Real.pi) : E z ≠ 0 := by
  rcases eq_or_ne z 0 with rfl | hz0
  · simp [E_zero]
  rw [E_of_ne hz0, div_ne_zero_iff]
  refine ⟨fun h => ?_, hz0⟩
  obtain ⟨n, hn⟩ := Complex.exp_eq_one_iff.1 (sub_eq_zero.1 h).symm
  have hn0 : n ≠ 0 := by rintro rfl; apply hz0; simpa using hn
  have hzn : ‖z‖ = |(n : ℝ)| * (2 * Real.pi) := by
    rw [← norm_neg, hn]; simp [abs_of_pos Real.pi_pos]
  have h1 : (1 : ℝ) ≤ |(n : ℝ)| := by exact_mod_cast Int.one_le_abs hn0
  nlinarith [Real.pi_pos]

lemma exp_neg_lt_one {t : ℝ} (ht : 0 < t) : Real.exp (-t) < 1 := by
  rw [← Real.exp_zero]; exact Real.exp_lt_exp.2 (by linarith)

lemma one_sub_exp_ofReal {t : ℝ} : (1 : ℂ) - Complex.exp (-(t : ℂ)) = ((1 - Real.exp (-t) : ℝ) : ℂ) := by
  rw [Complex.ofReal_sub, Complex.ofReal_one, Complex.ofReal_exp, Complex.ofReal_neg]

lemma E_ofReal_ne_zero {t : ℝ} (ht : 0 < t) : E t ≠ 0 := by
  rw [E_of_ne (by exact_mod_cast ht.ne')]
  refine div_ne_zero ?_ (by exact_mod_cast ht.ne')
  rw [one_sub_exp_ofReal]
  exact_mod_cast (sub_pos.2 (exp_neg_lt_one ht)).ne'

/-- N(t) = (e^{βt} − 1) − β(1 − e^{−t}). -/
def Nn (β : ℂ) (t : ℂ) : ℂ := (Complex.exp (β * t) - 1) - β * (1 - Complex.exp (-t))

lemma hasDerivAt_Nn (β t : ℂ) :
    HasDerivAt (Nn β) (β * Complex.exp (β * t) - β * Complex.exp (-t)) t := by
  have h1 : HasDerivAt (fun t : ℂ => Complex.exp (β * t)) (Complex.exp (β * t) * β) t := by
    simpa using ((hasDerivAt_id' t).const_mul β).cexp
  have h2 := (hasDerivAt_one_sub_exp_neg t).const_mul β
  have h := (h1.sub_const 1).sub h2
  rw [show Complex.exp (β * t) * β - β * Complex.exp (-t) = β * Complex.exp (β * t) - β * Complex.exp (-t) by
    ring] at h
  exact h

lemma Nn_zero (β : ℂ) : Nn β 0 = 0 := by simp [Nn]

lemma differentiable_Nn (β : ℂ) : Differentiable ℂ (Nn β) := fun t => (hasDerivAt_Nn β t).differentiableAt

/-- M(t) = N(t)/t², by two slopes at 0. -/
def M (β : ℂ) : ℂ → ℂ := dslope (dslope (Nn β) 0) 0

lemma dslope_Nn_zero (β : ℂ) : dslope (Nn β) 0 0 = 0 := by
  rw [dslope_same, (hasDerivAt_Nn β 0).deriv]; simp

lemma M_of_ne (β : ℂ) {t : ℂ} (ht : t ≠ 0) : M β t = Nn β t / t ^ 2 := by
  rw [M, dslope_of_ne _ ht, slope_def_module, dslope_Nn_zero, dslope_of_ne _ ht, slope_def_module]
  simp only [sub_zero, smul_eq_mul, Nn_zero]
  field_simp

lemma differentiable_M (β : ℂ) : Differentiable ℂ (M β) := by
  have h := differentiable_Nn β
  rw [← differentiableOn_univ] at h ⊢
  exact (differentiableOn_dslope Filter.univ_mem).2 ((differentiableOn_dslope Filter.univ_mem).2 h)

lemma Nn_sub (β t : ℂ) : Nn β t - (β ^ 2 + β) / 2 * t ^ 2 =
    (Complex.exp (β * t) - ∑ m ∈ Finset.range 3, (β * t) ^ m / (m.factorial : ℂ)) +
      β * (Complex.exp (-t) - ∑ m ∈ Finset.range 3, (-t) ^ m / (m.factorial : ℂ)) := by
  simp only [Nn, Finset.sum_range_succ, Finset.sum_range_zero, Nat.factorial, Nat.cast_one,
    Nat.succ_eq_add_one, zero_add, Nat.mul_one]
  ring

/-- M(0) = (β² + β)/2, from N(t) − (β² + β)t²/2 = O(t³). -/
lemma M_zero (β : ℂ) : M β 0 = (β ^ 2 + β) / 2 := by
  set K := ‖β‖ ^ 3 * Real.exp ‖β‖ + ‖β‖ * Real.exp 1 with hK
  have hb : ∀ t : ℂ, t ≠ 0 → ‖t‖ ≤ 1 → ‖M β t - (β ^ 2 + β) / 2‖ ≤ K * ‖t‖ := by
    intro t ht ht1
    have htn : 0 < ‖t‖ := norm_pos_iff.2 ht
    have e : M β t - (β ^ 2 + β) / 2 = (Nn β t - (β ^ 2 + β) / 2 * t ^ 2) / t ^ 2 := by
      rw [M_of_ne β ht]; field_simp
    rw [e, Nn_sub, norm_div, norm_pow, div_le_iff₀ (by positivity)]
    have h1 := Complex.norm_exp_sub_sum_le_norm_mul_exp (β * t) 3
    have h2 := Complex.norm_exp_sub_sum_le_norm_mul_exp (-t) 3
    rw [norm_mul] at h1
    rw [norm_neg] at h2
    have e1 : Real.exp (‖β‖ * ‖t‖) ≤ Real.exp ‖β‖ :=
      Real.exp_le_exp.2 (by nlinarith [norm_nonneg β])
    have e2 : Real.exp ‖t‖ ≤ Real.exp 1 := Real.exp_le_exp.2 ht1
    calc ‖(Complex.exp (β * t) - ∑ m ∈ Finset.range 3, (β * t) ^ m / (m.factorial : ℂ)) +
            β * (Complex.exp (-t) - ∑ m ∈ Finset.range 3, (-t) ^ m / (m.factorial : ℂ))‖
        ≤ ‖Complex.exp (β * t) - ∑ m ∈ Finset.range 3, (β * t) ^ m / (m.factorial : ℂ)‖ +
            ‖β‖ * ‖Complex.exp (-t) - ∑ m ∈ Finset.range 3, (-t) ^ m / (m.factorial : ℂ)‖ := by
          rw [← norm_mul]; exact norm_add_le _ _
      _ ≤ (‖β‖ * ‖t‖) ^ 3 * Real.exp ‖β‖ + ‖β‖ * (‖t‖ ^ 3 * Real.exp 1) := by
          gcongr
          · exact h1.trans (mul_le_mul_of_nonneg_left e1 (by positivity))
          · exact h2.trans (mul_le_mul_of_nonneg_left e2 (by positivity))
      _ = K * ‖t‖ * ‖t‖ ^ 2 := by rw [hK]; ring
  have hlim : Tendsto (M β) (𝓝[≠] 0) (𝓝 ((β ^ 2 + β) / 2)) := by
    refine tendsto_sub_nhds_zero_iff.1 (squeeze_zero_norm' (a := fun t => K * ‖t‖) ?_ ?_)
    · filter_upwards [self_mem_nhdsWithin,
        nhdsWithin_le_nhds (Metric.closedBall_mem_nhds (0 : ℂ) one_pos)] with t ht ht1
      exact hb t ht (mem_closedBall_zero_iff.1 ht1)
    · have : Tendsto (fun t : ℂ => K * ‖t‖) (𝓝 0) (𝓝 (K * ‖(0 : ℂ)‖)) :=
        (continuous_const.mul continuous_norm).tendsto 0
      simpa using this.mono_left nhdsWithin_le_nhds
  exact tendsto_nhds_unique
    ((differentiable_M β).continuous.continuousAt.tendsto.mono_left nhdsWithin_le_nhds) hlim

/-- Binet's density F(t) = N(t)/(t(1 − e^{−t})) = M(t)/E(t). -/
def F (β : ℂ) (z : ℂ) : ℂ := M β z / E z

lemma F_zero (β : ℂ) : F β 0 = (β ^ 2 + β) / 2 := by rw [F, M_zero, E_zero, div_one]

lemma differentiableAt_F (β : ℂ) {z : ℂ} (hz : E z ≠ 0) : DifferentiableAt ℂ (F β) z :=
  ((differentiable_M β) z).div (differentiable_E z) hz

lemma norm_exp_sub_one_sub_le (x : ℂ) : ‖Complex.exp x - 1 - x‖ ≤ ‖x‖ ^ 2 * Real.exp ‖x‖ := by
  simpa [Finset.sum_range_succ, sub_sub] using Complex.norm_exp_sub_sum_le_norm_mul_exp x 2

lemma norm_exp_sub_one_le' (x : ℂ) : ‖Complex.exp x - 1‖ ≤ ‖x‖ * Real.exp ‖x‖ := by
  simpa using Complex.norm_exp_sub_sum_le_norm_mul_exp x 1

lemma F_ofReal (β : ℂ) {t : ℝ} (ht : 0 < t) :
    F β t = Nn β t / ((t * (1 - Real.exp (-t)) : ℝ) : ℂ) := by
  have ht0 : (t : ℂ) ≠ 0 := by exact_mod_cast ht.ne'
  have hu : ((1 - Real.exp (-t) : ℝ) : ℂ) ≠ 0 := by
    exact_mod_cast (sub_pos.2 (exp_neg_lt_one ht)).ne'
  rw [F, M_of_ne β ht0, E_of_ne ht0, one_sub_exp_ofReal, Complex.ofReal_mul]
  field_simp

/-- ‖F(t)‖ ≤ (‖β‖² + ‖β‖)e^{(‖β‖+2)t} for real t > 0. -/
lemma norm_F_le (β : ℂ) {t : ℝ} (ht : 0 < t) :
    ‖F β t‖ ≤ (‖β‖ ^ 2 + ‖β‖) * Real.exp ((‖β‖ + 2) * t) := by
  have hu : 0 < 1 - Real.exp (-t) := sub_pos.2 (exp_neg_lt_one ht)
  have hN : ‖Nn β t‖ ≤ (‖β‖ ^ 2 + ‖β‖) * (t ^ 2 * Real.exp ((‖β‖ + 1) * t)) := by
    have e : Nn β t = (Complex.exp (β * t) - 1 - β * t) +
        β * (Complex.exp (-(t : ℂ)) - 1 - (-(t : ℂ))) := by unfold Nn; ring
    have h1 := norm_exp_sub_one_sub_le (β * t)
    have h2 := norm_exp_sub_one_sub_le (-(t : ℂ))
    rw [norm_mul, Complex.norm_of_nonneg ht.le] at h1
    rw [norm_neg, Complex.norm_of_nonneg ht.le] at h2
    have e1 : Real.exp (‖β‖ * t) ≤ Real.exp ((‖β‖ + 1) * t) := Real.exp_le_exp.2 (by nlinarith)
    have e2 : Real.exp t ≤ Real.exp ((‖β‖ + 1) * t) :=
      Real.exp_le_exp.2 (by nlinarith [norm_nonneg β])
    rw [e]
    calc ‖(Complex.exp (β * t) - 1 - β * t) + β * (Complex.exp (-(t : ℂ)) - 1 - (-(t : ℂ)))‖
        ≤ ‖Complex.exp (β * t) - 1 - β * t‖ + ‖β‖ * ‖Complex.exp (-(t : ℂ)) - 1 - (-(t : ℂ))‖ := by
          rw [← norm_mul]; exact norm_add_le _ _
      _ ≤ (‖β‖ * t) ^ 2 * Real.exp ((‖β‖ + 1) * t) + ‖β‖ * (t ^ 2 * Real.exp ((‖β‖ + 1) * t)) := by
          gcongr
          · exact h1.trans (mul_le_mul_of_nonneg_left e1 (by positivity))
          · exact h2.trans (mul_le_mul_of_nonneg_left e2 (by positivity))
      _ = _ := by ring
  have hkey : t ^ 2 * Real.exp (-t) ≤ t * (1 - Real.exp (-t)) := by
    have he : Real.exp (-t) * Real.exp t = 1 := by rw [← Real.exp_add]; simp
    have h3 : 0 ≤ t * Real.exp (-t) * (Real.exp t - 1 - t) :=
      mul_nonneg (mul_nonneg ht.le (Real.exp_pos _).le) (by linarith [Real.add_one_le_exp t])
    have h4 : t * Real.exp (-t) * (Real.exp t - 1 - t) = t * (1 - Real.exp (-t)) - t ^ 2 * Real.exp (-t) := by
      linear_combination t * he
    linarith
  rw [F_ofReal β ht, norm_div, Complex.norm_of_nonneg (mul_pos ht hu).le, div_le_iff₀ (mul_pos ht hu)]
  have hexp : Real.exp ((‖β‖ + 1) * t) = Real.exp ((‖β‖ + 2) * t) * Real.exp (-t) := by
    rw [← Real.exp_add]; ring_nf
  calc ‖Nn β t‖ ≤ (‖β‖ ^ 2 + ‖β‖) * (t ^ 2 * Real.exp ((‖β‖ + 1) * t)) := hN
    _ = (‖β‖ ^ 2 + ‖β‖) * Real.exp ((‖β‖ + 2) * t) * (t ^ 2 * Real.exp (-t)) := by rw [hexp]; ring
    _ ≤ _ := by gcongr

lemma continuousOn_F (β : ℂ) : ContinuousOn (fun t : ℝ => F β t) (Ioi 0) := fun _ ht =>
  ((differentiableAt_F β (E_ofReal_ne_zero ht)).continuousAt.comp
    Complex.continuous_ofReal.continuousAt).continuousWithinAt

lemma norm_cexp_neg_mul (κ t : ℝ) : ‖Complex.exp (-(κ : ℂ) * t)‖ = Real.exp (-κ * t) := by
  rw [← Complex.ofReal_neg, ← Complex.ofReal_mul, Complex.norm_exp_ofReal]

lemma norm_exp_mul_F_le (β : ℂ) (κ : ℝ) {t : ℝ} (ht : 0 < t) :
    ‖Complex.exp (-(κ : ℂ) * t) * F β t‖ ≤ (‖β‖ ^ 2 + ‖β‖) * Real.exp (-(κ - (‖β‖ + 2)) * t) := by
  rw [norm_mul, norm_cexp_neg_mul]
  have he : Real.exp (-κ * t) * Real.exp ((‖β‖ + 2) * t) = Real.exp (-(κ - (‖β‖ + 2)) * t) := by
    rw [← Real.exp_add]; ring_nf
  calc Real.exp (-κ * t) * ‖F β t‖ ≤ Real.exp (-κ * t) * ((‖β‖ ^ 2 + ‖β‖) * Real.exp ((‖β‖ + 2) * t)) :=
        mul_le_mul_of_nonneg_left (norm_F_le β ht) (Real.exp_pos _).le
    _ = _ := by rw [mul_left_comm, he]

/-- e^{−κt}F(t) is integrable on (0, ∞) for κ > ‖β‖ + 2. -/
lemma integrableOn_F {β : ℂ} {κ : ℝ} (hκ : ‖β‖ + 2 < κ) :
    IntegrableOn (fun t : ℝ => Complex.exp (-(κ : ℂ) * t) * F β t) (Ioi 0) := by
  have hm : AEStronglyMeasurable (fun t : ℝ => Complex.exp (-(κ : ℂ) * t) * F β t)
      (volume.restrict (Ioi 0)) :=
    ((by fun_prop : Continuous fun t : ℝ => Complex.exp (-(κ : ℂ) * t)).continuousOn.mul
      (continuousOn_F β)).aestronglyMeasurable measurableSet_Ioi
  refine Integrable.mono' ((exp_neg_integrableOn_Ioi 0 (sub_pos.2 hκ)).const_mul (‖β‖ ^ 2 + ‖β‖)) hm ?_
  exact (ae_restrict_mem measurableSet_Ioi).mono fun t ht => norm_exp_mul_F_le β κ ht

/-- H(z) = e^{−z/2}F(z), analytic on the disc of radius 2π. -/
def H (β : ℂ) (z : ℂ) : ℂ := Complex.exp (-z / 2) * F β z

lemma differentiableOn_H (β : ℂ) {R : ℝ} (hR : R < 2 * Real.pi) :
    DifferentiableOn ℂ (H β) (Metric.closedBall 0 R) := fun z hz =>
  (((by fun_prop : Differentiable ℂ fun z : ℂ => Complex.exp (-z / 2)) z).mul
    (differentiableAt_F β (E_ne_zero (lt_of_le_of_lt (mem_closedBall_zero_iff.1 hz) hR)))).differentiableWithinAt

/-! ## 4. Binet's representation -/

lemma laplace_term (κ : ℝ) (k : ℕ) (t : ℝ) :
    Complex.exp (-(t : ℂ) / ((1 / κ : ℝ) : ℂ)) * (t : ℂ) ^ ((k : ℂ) + 1 - 1) =
      Complex.exp (-(κ : ℂ) * t) * (t : ℂ) ^ k := by
  rw [add_sub_cancel_right, Complex.cpow_natCast]
  congr 2
  push_cast; simp only [one_div, div_inv_eq_mul]; ring

lemma re_nat_add_one (k : ℕ) : 0 < ((k : ℂ) + 1).re := by
  rw [Complex.add_re, Complex.natCast_re, Complex.one_re]; positivity

/-- ∫₀^∞ e^{−κt}t^k dt = k!/κ^{k+1}. -/
lemma laplace_nat {κ : ℝ} (hκ : 0 < κ) (k : ℕ) :
    ∫ t in Ioi (0 : ℝ), Complex.exp (-(κ : ℂ) * t) * (t : ℂ) ^ k = (k.factorial : ℂ) / (κ : ℂ) ^ (k + 1) := by
  have h := DSS.Proposition4Watson.laplace_cpow (re_nat_add_one k) (ε := 1 / κ) (by positivity)
  simp_rw [laplace_term] at h
  rw [h, Complex.Gamma_nat_eq_factorial, show (k : ℂ) + 1 = ((k + 1 : ℕ) : ℂ) by push_cast; ring,
    Complex.cpow_natCast]
  push_cast
  ring

lemma integrableOn_laplace_nat {κ : ℝ} (hκ : 0 < κ) (k : ℕ) :
    IntegrableOn (fun t : ℝ => Complex.exp (-(κ : ℂ) * t) * (t : ℂ) ^ k) (Ioi 0) :=
  (DSS.Proposition4Watson.integrableOn_laplace_cpow (re_nat_add_one k) (ε := 1 / κ)
    (by positivity)).congr_fun (fun t _ => laplace_term κ k t) measurableSet_Ioi

lemma laplace_nat_real {κ : ℝ} (hκ : 0 < κ) (k : ℕ) :
    ∫ t in Ioi (0 : ℝ), Real.exp (-κ * t) * t ^ k = (k.factorial : ℝ) / κ ^ (k + 1) := by
  have h := laplace_nat hκ k
  have e : ∀ t : ℝ, Complex.exp (-(κ : ℂ) * t) * (t : ℂ) ^ k = ((Real.exp (-κ * t) * t ^ k : ℝ) : ℂ) := by
    intro t; push_cast; ring
  simp_rw [e, integral_complex_ofReal] at h
  exact_mod_cast h

/-- Frullani's integral: ∫₀^∞ e^{−κt}(e^{ct} − 1)/t dt = −Log(1 − c/κ) for ‖c‖ < κ, termwise. -/
lemma frullani {c : ℂ} {κ : ℝ} (hc : ‖c‖ < κ) :
    ∫ t in Ioi (0 : ℝ), Complex.exp (-(κ : ℂ) * t) * ((Complex.exp (c * t) - 1) / t) =
      -Complex.log (1 - c / κ) := by
  have hκ : 0 < κ := (norm_nonneg c).trans_lt hc
  set f : ℕ → ℝ → ℂ := fun k t =>
    Complex.exp (-(κ : ℂ) * t) * (t : ℂ) ^ k * (c ^ (k + 1) / ((k + 1).factorial : ℂ)) with hf
  have hint : ∀ k, Integrable (f k) (volume.restrict (Ioi 0)) := fun k =>
    (integrableOn_laplace_nat hκ k).mul_const _
  have hI : ∀ k, ∫ t in Ioi (0 : ℝ), f k t = (c / κ) ^ (k + 1) / ((k + 1 : ℕ) : ℂ) := by
    intro k
    rw [integral_mul_const, laplace_nat hκ k, Nat.factorial_succ]
    have hk : (k.factorial : ℂ) ≠ 0 := by exact_mod_cast (Nat.factorial_pos k).ne'
    have hκ' : (κ : ℂ) ≠ 0 := by exact_mod_cast hκ.ne'
    push_cast
    field_simp
    rw [← mul_pow]; congr 1; field_simp
  have hN : ∀ k, ∫ t in Ioi (0 : ℝ), ‖f k t‖ = (‖c‖ / κ) ^ (k + 1) / ((k + 1 : ℕ) : ℝ) := by
    intro k
    have e : ∀ t ∈ Ioi (0 : ℝ), ‖f k t‖ =
        Real.exp (-κ * t) * t ^ k * (‖c‖ ^ (k + 1) / ((k + 1).factorial : ℝ)) := by
      intro t ht
      simp only [hf, norm_mul, norm_div, norm_pow, norm_cexp_neg_mul, Complex.norm_of_nonneg (le_of_lt ht),
        Complex.norm_natCast]
    rw [setIntegral_congr_fun measurableSet_Ioi e, integral_mul_const, laplace_nat_real hκ k, Nat.factorial_succ]
    have hk : (k.factorial : ℝ) ≠ 0 := by exact_mod_cast (Nat.factorial_pos k).ne'
    have hκ0 : κ ≠ 0 := hκ.ne'
    push_cast
    field_simp
    rw [← mul_pow]; congr 1; field_simp
  have hq : ‖c‖ / κ < 1 := (div_lt_one hκ).2 hc
  have hS : Summable fun k => ∫ t in Ioi (0 : ℝ), ‖f k t‖ := by
    simp_rw [hN]
    refine Summable.of_nonneg_of_le (fun k => by positivity) (fun k => ?_)
      ((summable_geometric_of_lt_one (by positivity) hq).mul_left (‖c‖ / κ))
    rw [← pow_succ']
    exact div_le_self (by positivity) (by norm_cast; omega)
  have hsum := integral_tsum_of_summable_integral_norm hint hS
  have hpt : ∀ t ∈ Ioi (0 : ℝ),
      ∑' k, f k t = Complex.exp (-(κ : ℂ) * t) * ((Complex.exp (c * t) - 1) / t) := by
    intro t ht
    have ht0 : (t : ℂ) ≠ 0 := by exact_mod_cast (ne_of_gt ht)
    have h1 := NormedSpace.expSeries_div_hasSum_exp (c * (t : ℂ))
    rw [← Complex.exp_eq_exp_ℂ] at h1
    have h2 := (hasSum_nat_add_iff' 1).2 h1
    simp only [Finset.range_one, Finset.sum_singleton, pow_zero, Nat.factorial_zero, Nat.cast_one,
      div_one] at h2
    have h3 := h2.mul_left (Complex.exp (-(κ : ℂ) * t) / t)
    have h4 : HasSum (fun k => f k t) (Complex.exp (-(κ : ℂ) * t) * ((Complex.exp (c * t) - 1) / t)) := by
      convert h3 using 1
      · funext k
        simp only [hf]
        rw [mul_pow, pow_succ (t : ℂ)]
        field_simp
      · ring
    exact h4.tsum_eq
  have hz : ‖c / (κ : ℂ)‖ < 1 := by
    rw [norm_div, Complex.norm_of_nonneg hκ.le]; exact hq
  have hlog : HasSum (fun k : ℕ => (c / κ) ^ (k + 1) / ((k + 1 : ℕ) : ℂ)) (-Complex.log (1 - c / κ)) := by
    have := (hasSum_nat_add_iff' 1).2 (Complex.hasSum_taylorSeries_neg_log hz)
    simpa using this
  rw [← setIntegral_congr_fun measurableSet_Ioi hpt, ← hsum]
  simp_rw [hI]
  exact hlog.tsum_eq

lemma integrableOn_frullani {c : ℂ} {κ : ℝ} (hc : ‖c‖ < κ) :
    IntegrableOn (fun t : ℝ => Complex.exp (-(κ : ℂ) * t) * ((Complex.exp (c * t) - 1) / t)) (Ioi 0) := by
  have hm : AEStronglyMeasurable (fun t : ℝ => Complex.exp (-(κ : ℂ) * t) * ((Complex.exp (c * t) - 1) / t))
      (volume.restrict (Ioi 0)) := by
    refine ContinuousOn.aestronglyMeasurable ?_ measurableSet_Ioi
    refine ContinuousOn.mul (by fun_prop) (ContinuousOn.div (by fun_prop) (by fun_prop) fun t ht => ?_)
    exact_mod_cast (ne_of_gt ht)
  refine Integrable.mono' ((exp_neg_integrableOn_Ioi 0 (sub_pos.2 hc)).const_mul ‖c‖) hm ?_
  refine (ae_restrict_mem measurableSet_Ioi).mono fun t ht => ?_
  have ht' : (0 : ℝ) < t := ht
  rw [norm_mul, norm_cexp_neg_mul, norm_div, Complex.norm_of_nonneg ht'.le]
  have h1 := norm_exp_sub_one_le' (c * t)
  rw [norm_mul, Complex.norm_of_nonneg ht'.le] at h1
  have h2 : ‖Complex.exp (c * t) - 1‖ / t ≤ ‖c‖ * Real.exp (‖c‖ * t) := by
    rw [div_le_iff₀ ht']; exact h1.trans_eq (by ring)
  calc Real.exp (-κ * t) * (‖Complex.exp (c * t) - 1‖ / t) ≤ Real.exp (-κ * t) * (‖c‖ * Real.exp (‖c‖ * t)) :=
        mul_le_mul_of_nonneg_left h2 (Real.exp_pos _).le
    _ = ‖c‖ * Real.exp (-(κ - ‖c‖) * t) := by rw [mul_left_comm, ← Real.exp_add]; ring_nf

/-- Binet's integral I(κ) = ∫₀^∞ e^{−κt}F(t) dt. -/
def I (β : ℂ) (κ : ℝ) : ℂ := ∫ t in Ioi (0 : ℝ), Complex.exp (-(κ : ℂ) * t) * F β t

lemma norm_I_le {β : ℂ} {κ : ℝ} (hκ : ‖β‖ + 2 < κ) :
    ‖I β κ‖ ≤ (‖β‖ ^ 2 + ‖β‖) / (κ - (‖β‖ + 2)) := by
  have ha : 0 < κ - (‖β‖ + 2) := sub_pos.2 hκ
  refine (norm_integral_le_of_norm_le ((exp_neg_integrableOn_Ioi 0 ha).const_mul (‖β‖ ^ 2 + ‖β‖))
    ((ae_restrict_mem measurableSet_Ioi).mono fun t ht => norm_exp_mul_F_le β κ ht)).trans_eq ?_
  rw [integral_const_mul, integral_exp_mul_Ioi (by linarith) 0, mul_zero, Real.exp_zero]
  field_simp

lemma I_sub {β : ℂ} {κ : ℝ} (hκ : ‖β‖ + 2 < κ) :
    I β κ - I β (κ + 1) = -Complex.log (1 - β / κ) + β * -Complex.log (1 - (-1) / κ) := by
  have hκ1 : ‖β‖ + 2 < κ + 1 := by linarith
  have h1 : ‖β‖ < κ := by linarith
  have h2 : ‖(-1 : ℂ)‖ < κ := by rw [norm_neg, norm_one]; linarith [norm_nonneg β]
  rw [I, I, ← integral_sub (integrableOn_F hκ) (integrableOn_F hκ1), ← frullani h1, ← frullani h2,
    ← integral_const_mul, ← integral_add (integrableOn_frullani h1) ((integrableOn_frullani h2).const_mul β)]
  refine setIntegral_congr_fun measurableSet_Ioi fun t ht => ?_
  have ht' : (0 : ℝ) < t := ht
  have ht0 : (t : ℂ) ≠ 0 := by exact_mod_cast ht'.ne'
  have hu : (1 : ℂ) - Complex.exp (-(t : ℂ)) ≠ 0 := by
    rw [one_sub_exp_ofReal]; exact_mod_cast (sub_pos.2 (exp_neg_lt_one ht')).ne'
  have he : Complex.exp (-((κ + 1 : ℝ) : ℂ) * t) = Complex.exp (-(κ : ℂ) * t) * Complex.exp (-(t : ℂ)) := by
    rw [← Complex.exp_add]; push_cast; ring_nf
  simp only [F, M_of_ne β ht0, E_of_ne ht0, Nn, he]
  field_simp
  ring

/-- exp(−(I(κ) − I(κ + 1))) is `g_step`'s factor (1 − β/κ)(1 + 1/κ)^β. -/
lemma step_factor {β : ℂ} {κ : ℝ} (hκ : ‖β‖ + 2 < κ) :
    Complex.exp (-(I β κ - I β (κ + 1))) = (1 - β * ((1 / κ : ℝ) : ℂ)) * ((1 + 1 / κ : ℝ) : ℂ) ^ β := by
  have hκ0 : 0 < κ := by linarith [norm_nonneg β]
  have hz : ‖β / (κ : ℂ)‖ < 1 := by
    rw [norm_div, Complex.norm_of_nonneg hκ0.le, div_lt_one hκ0]; linarith
  have hA : (1 : ℂ) - β / κ ≠ 0 := fun h => by
    rw [sub_eq_zero] at h; rw [← h, norm_one] at hz; exact lt_irrefl _ hz
  have eB : (1 : ℂ) - (-1) / κ = ((1 + 1 / κ : ℝ) : ℂ) := by push_cast; ring
  have hB : ((1 + 1 / κ : ℝ) : ℂ) ≠ 0 := by exact_mod_cast (by positivity : (0 : ℝ) < 1 + 1 / κ).ne'
  rw [I_sub hκ, eB, Complex.cpow_def_of_ne_zero hB,
    show -(-Complex.log (1 - β / κ) + β * -Complex.log ((1 + 1 / κ : ℝ) : ℂ)) =
      Complex.log (1 - β / κ) + Complex.log ((1 + 1 / κ : ℝ) : ℂ) * β by ring,
    Complex.exp_add, Complex.exp_log hA]
  push_cast; ring

/-- Binet's representation: g(κ) = exp(−I(κ)) for κ > ‖β‖ + 2. -/
theorem g_eq {β : ℂ} (hβ : β.im ≠ 0) {κ : ℝ} (hκ : ‖β‖ + 2 < κ) :
    Proposition4Rate.g β κ = Complex.exp (-I β κ) := by
  set r : ℝ → ℂ := fun x => Proposition4Rate.g β x * Complex.exp (I β x) with hr
  have hstep : ∀ x, ‖β‖ + 2 < x → r x = r (x + 1) := by
    intro x hx
    have hx0 : 0 < x := by linarith [norm_nonneg β]
    simp only [hr]
    rw [Proposition4Rate.g_step hβ hx0, ← step_factor hx, mul_assoc, ← Complex.exp_add]
    congr 2; ring
  have hper : ∀ n : ℕ, r (κ + n) = r κ := by
    intro n
    induction n with
    | zero => simp
    | succ n ih =>
      rw [Nat.cast_succ, ← add_assoc, ← hstep (κ + n) (by linarith [(Nat.cast_nonneg n : (0 : ℝ) ≤ n)]), ih]
  have hlimI : Tendsto (fun n : ℕ => I β (κ + n)) atTop (𝓝 0) := by
    refine squeeze_zero_norm (fun n => norm_I_le (by linarith [(Nat.cast_nonneg n : (0 : ℝ) ≤ n)])) ?_
    have hg : Tendsto (fun n : ℕ => κ + (n : ℝ) - (‖β‖ + 2)) atTop atTop :=
      (tendsto_atTop_add_const_right _ (κ - (‖β‖ + 2)) tendsto_natCast_atTop_atTop).congr fun n => by ring
    exact tendsto_const_nhds.div_atTop hg
  have hlim : Tendsto (fun n : ℕ => r (κ + n)) atTop (𝓝 1) := by
    have := (Proposition4Rate.g_tendsto hβ (by linarith [norm_nonneg β] : 1 < κ)).mul
      ((Complex.continuous_exp.tendsto 0).comp hlimI)
    simp only [hr]
    simpa using this
  have hr1 : r κ = 1 := by
    simp_rw [hper] at hlim
    exact tendsto_nhds_unique tendsto_const_nhds hlim
  have hr1' : Proposition4Rate.g β κ * Complex.exp (I β κ) = 1 := hr1
  calc Proposition4Rate.g β κ = Proposition4Rate.g β κ * Complex.exp (I β κ) * Complex.exp (-I β κ) := by
        rw [mul_assoc, ← Complex.exp_add, add_neg_cancel, Complex.exp_zero, mul_one]
    _ = Complex.exp (-I β κ) := by rw [hr1', one_mul]

end DSS.Proposition4Binet
