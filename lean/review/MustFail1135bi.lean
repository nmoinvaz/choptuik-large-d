import DSS

/-!
#1135: 16 mutated statements under the proof scripts of the true ones in `DSS/Proposition4Binet.lean` (the formal
exponential, its Gevrey bound and exp of an asymptotic series; Proposition 4 step (iv), FORMAL.md row 8). This file must
NOT compile. From `lean/`:

    lake env lean review/MustFail1135bi.lean      -- exit 1, with 19 errors (a script can fail at several steps)

It shows that those proof scripts do not close a false goal. Each mutated statement is false at the point its docstring
names. Made by the scratch script `mkreview1135bi.py`, which copies each true theorem and changes only its statement;
the controls are not copied.
-/

open Complex Filter Topology Set MeasureTheory Asymptotics

noncomputable section

namespace DSS.Proposition4Binet

/-- < in place of ≤: false at r = 0, i = j = 0, where both sides are 1. -/
theorem wrong_weight_le {r : ℝ} (hr : 0 ≤ r) {i j : ℕ} (h : i ≤ j) :
    r ^ j / (j.factorial : ℝ) < r ^ i / (i.factorial : ℝ) * (r ^ (j - i) / ((j - i).factorial : ℝ)) := by
  obtain ⟨k, rfl⟩ := Nat.exists_eq_add_of_le h
  rw [Nat.add_sub_cancel_left, div_mul_div_comm, ← pow_add]
  apply div_le_div_of_nonneg_left (by positivity) (by positivity)
  exact_mod_cast Nat.le_of_dvd (Nat.factorial_pos _) (Nat.factorial_mul_factorial_dvd_factorial_add i k)

/-- range j in place of range (j + 1): false at f = g = 1, j = 0, 1 against the empty sum 0. -/
theorem wrong_norm_coeff_mul_le (f g : PowerSeries ℂ) (j : ℕ) :
    ‖PowerSeries.coeff j (f * g)‖ ≤
      ∑ i ∈ Finset.range j, ‖PowerSeries.coeff i f‖ * ‖PowerSeries.coeff (j - i) g‖ := by
  rw [PowerSeries.coeff_mul, Finset.Nat.sum_antidiagonal_eq_sum_range_succ_mk]
  refine (norm_sum_le _ _).trans (le_of_eq ?_)
  exact Finset.sum_congr rfl fun i _ => norm_mul _ _

/-- < in place of ≤: false at f = 0. -/
theorem wrong_wsum_nonneg (r : ℝ) (hr : 0 ≤ r) (n : ℕ) (f : PowerSeries ℂ) : 0 < wsum r n f :=
  Finset.sum_nonneg fun _ _ => by positivity

/-- < in place of ≤: false at f = g = 1, where both sides are 1 (`wsum_one`). -/
theorem wrong_wsum_mul {r : ℝ} (hr : 0 ≤ r) (n : ℕ) (f g : PowerSeries ℂ) :
    wsum r n (f * g) < wsum r n f * wsum r n g := by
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

/-- n + 1 in place of 1: false at r = 0, n = 1, where the sum is 1 + 0. -/
theorem wrong_wsum_one (r : ℝ) (n : ℕ) : wsum r n 1 = (n : ℝ) + 1 := by
  rw [wsum, Finset.sum_eq_single 0]
  · simp
  · intro j _ hj
    simp [PowerSeries.coeff_one, hj]
  · intro h; simp at h

/-- k + 1 in place of k: false at f = 0, k = 0, where f⁰ = 1 has weighted sum 1. -/
theorem wrong_wsum_pow {r : ℝ} (hr : 0 ≤ r) (n : ℕ) (f : PowerSeries ℂ) (k : ℕ) :
    wsum r n (f ^ k) ≤ wsum r n f ^ (k + 1) := by
  induction k with
  | zero => simp [wsum_one]
  | succ k ih =>
    rw [pow_succ, pow_succ]
    exact (wsum_mul hr n _ _).trans
      (mul_le_mul_of_nonneg_right ih (wsum_nonneg r hr n f))

/-- n − 1 in place of n: false at n = 1, r = 1, f = X, 1 against 0. -/
theorem wrong_term_le_wsum {r : ℝ} (hr : 0 ≤ r) (n : ℕ) (f : PowerSeries ℂ) :
    ‖PowerSeries.coeff n f‖ * (r ^ n / (n.factorial : ℝ)) ≤ wsum r (n - 1) f :=
  Finset.single_le_sum (f := fun j => ‖PowerSeries.coeff j f‖ * (r ^ j / (j.factorial : ℝ)))
    (fun j _ => by positivity) (Finset.self_mem_range_succ n)

/-- r = 0 allowed: false at r = 0, C = R = 1, ℓ₁ = 1 and ℓ_j = 0 otherwise, n = 1, where b₁ = 1 and the bound is e ·
1!/0 = 0 in Lean. -/
theorem wrong_pexp_bound {ℓ : ℕ → ℂ} {C R r : ℝ} (hC : 0 ≤ C) (hr : 0 ≤ r) (hrR : r < R)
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

/-- ε^(N + 1) in place of ε^N: false at N = 0, where 1 is not O(ε). -/
theorem wrong_isBigO_cpow_nat (N : ℕ) :
    (fun ε : ℝ => (ε : ℂ) ^ N) =O[𝓝[>] (0 : ℝ)] fun ε : ℝ => ε ^ (N + 1) :=
  isBigO_of_le _ fun ε => by simp [norm_pow]

/-- k ≤ m in place of m ≤ k: false at k = 0, m = 1. -/
theorem wrong_pow_isBigO_pow {m k : ℕ} (h : k ≤ m) :
    (fun ε : ℝ => ε ^ k) =O[𝓝[>] (0 : ℝ)] fun ε : ℝ => ε ^ m := by
  refine IsBigO.of_bound 1 ?_
  filter_upwards [Ioo_mem_nhdsGT (zero_lt_one' ℝ)] with ε hε
  rw [one_mul, norm_pow, norm_pow]
  exact pow_le_pow_of_le_one (norm_nonneg _) (by rw [Real.norm_eq_abs, abs_of_pos hε.1]; exact hε.2.le) h

/-- N = 0 allowed: false at N = 0, where ε⁰ = 1. -/
theorem wrong_tendsto_pow_nhdsGT {N : ℕ} (hN : 0 ≤ N) :
    Tendsto (fun ε : ℝ => ε ^ N) (𝓝[>] 0) (𝓝 0) := by
  have h : Tendsto (fun ε : ℝ => ε ^ N) (𝓝 0) (𝓝 (0 ^ N)) := (continuous_pow N).tendsto 0
  rw [zero_pow hN.ne'] at h
  exact h.mono_left nhdsWithin_le_nhds

/-- d = k allowed: false at d = k = 1, ℓ₁ = 1 and ℓ_j = 0 otherwise, where the coefficient of X in X is 1. -/
theorem wrong_coeff_mk_pow_eq_zero {ℓ : ℕ → ℂ} (hℓ0 : ℓ 0 = 0) {d k : ℕ} (h : d ≤ k) :
    PowerSeries.coeff d (PowerSeries.mk ℓ ^ k) = 0 := by
  have hX : (PowerSeries.X : PowerSeries ℂ) ∣ PowerSeries.mk ℓ := by
    rw [PowerSeries.X_dvd_iff, ← PowerSeries.coeff_zero_eq_constantCoeff_apply, PowerSeries.coeff_mk, hℓ0]
  exact (PowerSeries.X_pow_dvd_iff.1 (pow_dvd_pow_of_dvd hX k)) d h

/-- d = N allowed: false at d = N = 1, ℓ₁ = 1 and ℓ_j = 0 otherwise, where b₁ = 1 and the sum over k < 1 is 0. -/
theorem wrong_pexp_eq_sum {ℓ : ℕ → ℂ} (hℓ0 : ℓ 0 = 0) {d N : ℕ} (h : d ≤ N) :
    pexp ℓ d = ∑ k ∈ Finset.range N, PowerSeries.coeff d (PowerSeries.mk ℓ ^ k) / (k.factorial : ℂ) := by
  refine Finset.sum_subset (Finset.range_mono h) fun k _ hk' => ?_
  rw [coeff_mk_pow_eq_zero hℓ0 (by simp only [Finset.mem_range, not_lt] at hk'; omega), zero_div]

/-- d = N allowed: false at d = N = 1, k = 1, f = X, where the truncation of X below degree 1 is 0. -/
theorem wrong_coeff_trunc_pow (f : PowerSeries ℂ) {N d : ℕ} (h : d ≤ N) (k : ℕ) :
    ((PowerSeries.trunc N f) ^ k).coeff d = PowerSeries.coeff d (f ^ k) := by
  have h1 := congrArg (fun p : Polynomial ℂ => p.coeff d) (PowerSeries.trunc_trunc_pow f N k)
  simp only [PowerSeries.coeff_trunc, ite_eq_left h] at h1
  rw [← Polynomial.coeff_coe, Polynomial.coe_pow, h1]

/-- range (N + 1) in place of range N: false at N = 0, ℓ₀ = 1, x = 0, 0 against 1. -/
theorem wrong_eval_trunc (ℓ : ℕ → ℂ) (N : ℕ) (x : ℂ) :
    (PowerSeries.trunc N (PowerSeries.mk ℓ)).eval x = ∑ j ∈ Finset.range (N + 1), ℓ j * x ^ j := by
  cases N with
  | zero => simp
  | succ n =>
    rw [Polynomial.eval_eq_sum_range' (PowerSeries.natDegree_trunc_lt _ n)]
    refine Finset.sum_congr rfl fun j hj => ?_
    rw [PowerSeries.coeff_trunc, ite_eq_left (Finset.mem_range.1 hj), PowerSeries.coeff_mk]

/-- ℓ in place of its exponential: false at L = 0, ℓ = 0, N = 1, where exp L − 0 = 1 is not O(ε). -/
theorem wrong_exp_asymp {L : ℝ → ℂ} {ℓ : ℕ → ℂ} (hℓ0 : ℓ 0 = 0)
    (hL : ∀ N : ℕ, (fun ε : ℝ => L ε - ∑ j ∈ Finset.range N, ℓ j * (ε : ℂ) ^ j) =O[𝓝[>] (0 : ℝ)]
      fun ε : ℝ => ε ^ N) (N : ℕ) :
    (fun ε : ℝ => Complex.exp (L ε) - ∑ j ∈ Finset.range N, ℓ j * (ε : ℂ) ^ j) =O[𝓝[>] (0 : ℝ)]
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

end DSS.Proposition4Binet

end
