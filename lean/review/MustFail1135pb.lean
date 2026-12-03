import DSS

/-!
#1135: 12 mutated statements under the proof scripts of the true ones in `DSS/Proposition4Product.lean` (the series of y
(step (v)) and the nonvanishing of step (vi)'s factors; FORMAL.md row 8). This file must NOT compile. From `lean/`:

    lake env lean review/MustFail1135pb.lean      -- exit 1, with 17 errors (a script can fail at several steps)

It shows that those proof scripts do not close a false goal. Each mutated statement is false at the point its docstring
names. Made by the scratch script `mkreview1135pa.py`, which copies each true theorem and changes only its statement;
the controls are not copied.
-/

open Complex Filter Topology Set Asymptotics

noncomputable section

namespace DSS.Proposition4Product

open DSS.Proposition4Binet (eval_trunc isBigO_cpow_nat pow_isBigO_pow wsum wsum_mul term_le_wsum wsum_nonneg)

/-- Re β ≠ 0 in place of Im β ≠ 0: false at β = 1, ε = 1, where κ = 1 and Γ(κ − β) = Γ(0) = 0, so P = 1/0 = 0 in Lean.
-/
theorem wrong_P_ne_zero {β : ℂ} (hβ : β.re ≠ 0) {ε : ℝ} (hε : 0 < ε) :
    Proposition4Euler.P β (Proposition4Rate.kap ε) ≠ 0 := by
  unfold Proposition4Euler.P
  refine div_ne_zero (Complex.Gamma_ne_zero_of_re_pos ?_)
    (mul_ne_zero (Proposition4Rate.Gamma_ne_zero_of_im hβ) (Proposition4Rate.Gamma_sub_ne_zero hβ _))
  rw [Complex.ofReal_re]
  exact Proposition4Rate.kap_pos hε

/-- 2y_k in place of y_k: false at x = 1/2, s = i, since the series is unique (`asymp_unique`) and y₀ = lim y(ε) = x ≠ 0
as ε → 0⁺, where κ → ∞ and ₂F₁ → 1 (`check_stepv_mp.py --part=points`). -/
theorem wrong_y_asymp {x : ℝ} (h0 : 0 < x) (h1 : x < 1) {s : ℂ} (hs : s.im ≠ 0) (hre : -1 < s.re) :
    ∃ p : FormalMultilinearSeries ℂ ℂ ℂ, HasFPowerSeriesAt (Proposition4.Hg x s) p 0 ∧
      Asymp (yfun x s) (fun k => 2 * ycoef x s p k) := by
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

/-- 2y_k in place of y_k: false at x = 1/2, s = i with u = y, where y₀ = x ≠ 0 (`check_stepv_mp.py --part=points`). -/
theorem wrong_y_unique {x : ℝ} {s : ℂ} {p : FormalMultilinearSeries ℂ ℂ ℂ} (hp : Asymp (yfun x s) (ycoef x s p))
    {u : ℕ → ℂ} (hu : Asymp (yfun x s) u) : u = fun k => 2 * ycoef x s p k :=
  asymp_unique hu hp

open DSS.Proposition4 (tau Kc gfac)

/-- g = 0 allowed: false at g = (0, 1, 1, …), u = (1, 0, 0, …), C = 0, where k = 0 asks 1 ≤ 0. -/
theorem wrong_all_of_eventually {u g : ℕ → ℝ} (hg : ∀ k, 0 ≤ g k) {C : ℝ} (h : ∀ᶠ k in atTop, u k ≤ C * g k) :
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

/-- g = 0 allowed: false at g = (0, 0, 1, 1, …), u = (0, 1, 0, 0, …), C = 0, where k = 1 asks 1 ≤ 0. -/
theorem wrong_all_of_eventually_one {u g : ℕ → ℝ} (hg : ∀ k, 1 ≤ k → 0 ≤ g k) {C : ℝ}
    (h : ∀ᶠ k in atTop, u k ≤ C * g k) : ∃ C' : ℝ, ∀ k, 1 ≤ k → u k ≤ C' * g k := by
  obtain ⟨C', hC'⟩ := all_of_eventually (u := fun k => u (k + 1)) (g := fun k => g (k + 1))
    (fun k => hg (k + 1) (by omega)) (C := C) ((tendsto_add_atTop_nat 1).eventually h)
  refine ⟨C', fun k hk => ?_⟩
  obtain ⟨j, rfl⟩ : ∃ j, k = j + 1 := ⟨k - 1, by omega⟩
  exact hC' j

/-- T₀ − T₋₁ in place of T₀ + T₋₁: false at x = 1/2, s = i, k = 0, where T₋₁ ≠ 0 (`T_ne_zero`). -/
theorem wrong_Mk_eq (x : ℝ) (s : ℂ) (k : ℕ) : Mk x s k = T x s 0 k - T x s (-1) k := by
  rw [Mk, T, T, Lc, show (k : ℂ) + s + 1 / 2 = s + 1 / 2 + k by ring]
  ring

/-- Re s ≠ 0 in place of Im s ≠ 0: false at s = −1, where Γ(0) = 0 in Lean. -/
theorem wrong_Gamma_alpha_ne_zero {s : ℂ} (hs : s.re ≠ 0) : Complex.Gamma ((1 + s) / 2) ≠ 0 :=
  Proposition4Rate.Gamma_ne_zero_of_im (by simpa using hs)

/-- Re s ≠ 0 in place of Im s ≠ 0: false at s = −2, where Γ(0) = 0 in Lean. -/
theorem wrong_Gamma_beta_ne_zero {s : ℂ} (hs : s.re ≠ 0) : Complex.Gamma ((2 + s) / 2) ≠ 0 :=
  Proposition4Rate.Gamma_ne_zero_of_im (by simpa using hs)

/-- Re s ≠ 0 in place of Im s ≠ 0: false at s = −1/2, k = 0, where Γ(0) = 0 in Lean. -/
theorem wrong_Gamma_gamma_ne_zero {s : ℂ} (hs : s.re ≠ 0) (k : ℕ) : Complex.Gamma (s + 1 / 2 + k) ≠ 0 :=
  Proposition4Rate.Gamma_ne_zero_of_im (by simpa using hs)

/-- x = 1 allowed: false at x = 1, s = i, where (1 − x²)^{−1−s} = 0^{−1−i} = 0 in Lean. -/
theorem wrong_Lc_ne_zero {x : ℝ} (h0 : 0 < x) (h1 : x ≤ 1) {s : ℂ} (hs : s.im ≠ 0) : Lc x s ≠ 0 := by
  have hz : 0 < 1 - x ^ 2 := by nlinarith
  exact div_ne_zero (mul_ne_zero (pow_ne_zero 2 (Complex.ofReal_ne_zero.2 h0.ne'))
    (Proposition4Rate.ofReal_cpow_ne_zero hz _)) (mul_ne_zero (Gamma_alpha_ne_zero hs) (Gamma_beta_ne_zero hs))

/-- x = 1 allowed: false at x = 1, s = i, every ℓ and k, where L = 0 (`Lc` has the factor 0^{−1−i} = 0). -/
theorem wrong_T_ne_zero {x : ℝ} (h0 : 0 < x) (h1 : x ≤ 1) {s : ℂ} (hs : s.im ≠ 0) (l : ℤ) (k : ℕ) : T x s l k ≠ 0 :=
  mul_ne_zero (mul_ne_zero (Proposition4.Kc_ne_zero s l) (Proposition4.tau_cpow_ne_zero x l _))
    (mul_ne_zero (Lc_ne_zero h0 h1 hs) (Gamma_gamma_ne_zero hs k))

/-- −1 < x in place of 0 < x: false at x = 0, s = i. -/
theorem wrong_K0_ne_zero {x : ℝ} (h0 : -1 < x) {s : ℂ} (hs : s.im ≠ 0) : K0 x s ≠ 0 :=
  div_ne_zero (mul_ne_zero (Complex.ofReal_ne_zero.2 h0.ne')
    (by rw [Ne, Complex.cpow_eq_zero_iff]; exact fun h => two_ne_zero h.1)) (Gamma_beta_ne_zero hs)

end DSS.Proposition4Product

end
