import DSS

/-!
#1135: 37 mutated statements under the proof scripts of the true ones in `DSS/DarbouxSigmaB.lean` (row 16 part B of
proof/FORMAL.md, §6 of paper/physics: the bound C₃ = 110.3 on the rest; the controls are not copied). This file must NOT
compile. From `lean/`:

    lake env lean review/MustFail1135v.lean      -- exit 1, with 41 errors (a script can fail at several steps)

It shows that those proof scripts do not close a false goal. Each mutated statement is false at the point its
docstring names. Made by the scratch script `mkmustfail1135u.py`, which copies each true theorem and
changes only its statement.
-/

namespace DSS.DarbouxSigmaB

open Complex Finset DSS.Route3Cancel DSS.DarbouxSigma

noncomputable section

local notation "iv" => DSS.Route3.invk

/-- 2 in place of 1: false, T₀ = 1. -/
theorem wrong_t_zero (w : ℝ) : t w 0 = 2 := by simp [t, T_zero]

/-- 1 ≤ in place of 0 ≤: false at w = 0, l = 1, where t₁ = 1/2. -/
theorem wrong_t_nonneg (w : ℝ) (l : ℕ) : 1 ≤ t w l := (t_pos w l).le

/-- 2t in place of t: false at l = 0, where ‖d̃¹₀‖ = t₀ = 1. -/
theorem wrong_norm_d1p (w : ℝ) (l : ℕ) : ‖d1 w 1 l‖ = 2 * t w l := by
  simp [d1, dz, t]

/-- 2t in place of t: false at l = 0, where ‖d̃¹₀‖ = t₀ = 1. -/
theorem wrong_norm_d1m (w : ℝ) (l : ℕ) : ‖d1 w (-1) l‖ = 2 * t w l := by
  simp [d1, dz, t, T_conj]

/-- |λ| ≤ 2 in place of |λ| = 1: false at l = 0, λ = 2, w = 1 (√5 against 2). -/
theorem wrong_norm_lin (l : ℕ) (lam w : ℝ) (hl : |lam| ≤ 2) :
    ‖(2 * (l : ℂ) + 1 + I * lam * w)‖ ≤ 2 * l + 1 + |w| := by
  refine (norm_add_le _ _).trans (le_of_eq ?_)
  have e : (2 * (l : ℂ) + 1) = ((2 * l + 1 : ℕ) : ℂ) := by push_cast; ring
  rw [e, Complex.norm_natCast]
  simp [hl]

/-- 2l + |ω| in place of 2l + 1 + |ω|: false at w = 0, l = 0 (1 against 0). -/
theorem wrong_norm_s1p (w : ℝ) (l : ℕ) : ‖s1 w 1 l‖ ≤ (2 * l + |w|) * t w l := by
  rw [s1, norm_mul, norm_d1p]
  exact mul_le_mul_of_nonneg_right (norm_lin l 1 w (by simp)) (t_nonneg w l)

/-- 2l + |ω| in place of 2l + 1 + |ω|: false at w = 0, l = 0 (1 against 0). -/
theorem wrong_norm_s1m (w : ℝ) (l : ℕ) : ‖s1 w (-1) l‖ ≤ (2 * l + |w|) * t w l := by
  rw [s1, norm_mul, norm_d1m]
  exact mul_le_mul_of_nonneg_right (norm_lin l (-1) w (by simp)) (t_nonneg w l)

/-- 1/4 in place of 1/2: false at w = 0, j = 1, where c_j = 1/2. -/
theorem wrong_norm_cj_le (w : ℝ) {j : ℕ} (hj : 1 ≤ j) :
    ‖cj w 1 (j : ℂ)‖ ≤ 1 / 4 + |w| * (1 / (j : ℝ)) / (4 * (1 + 1 / (j : ℝ))) := by
  have hj0 : (0 : ℝ) < j := by exact_mod_cast hj
  have hnum : ‖(2 * (j : ℂ) + 2 + I * (1 : ℝ) * w)‖ ≤ 2 * j + 2 + |w| := by
    refine (norm_add_le _ _).trans (le_of_eq ?_)
    have e : (2 * (j : ℂ) + 2) = ((2 * j + 2 : ℕ) : ℂ) := by push_cast; ring
    rw [e, Complex.norm_natCast]
    simp
  have hden : ‖(4 * ((j : ℂ) + 1))‖ = 4 * (j + 1) := by
    have e : (4 * ((j : ℂ) + 1)) = ((4 * (j + 1) : ℕ) : ℂ) := by push_cast; ring
    rw [e, Complex.norm_natCast]; push_cast; ring
  rw [cj, norm_div, hden, div_le_iff₀ (by positivity)]
  refine hnum.trans (le_of_eq ?_)
  field_simp
  ring

/-- the sides swapped: false at w = 0, k = 1, l = 2, n = 4 (t₁t₃ = 15/16 against t₂² = 9/16). -/
theorem wrong_t_prod_le_k (w : ℝ) (hw : w ^ 2 ≤ 20) {k l n : ℕ} (hk : 1 ≤ k) (hkl : k ≤ l) (hln : l + k ≤ n) :
    t w k * t w (n - k) ≤ t w l * t w (n - l) := by
  rcases le_or_gt (2 * l) n with h | h
  · exact t_prod_anti w hw hk hkl h
  · have := t_prod_anti w hw (l := k) (l' := n - l) (n := n) hk (by omega) (by omega)
    rwa [show n - (n - l) = l by omega, mul_comm (t w (n - l))] at this

/-- 2t₁ in place of 2 + t₁: false at w = 0, n = 1 (1 against 1/2). -/
theorem wrong_lapse (w : ℝ) (hw : w ^ 2 ≤ 20) (n : ℕ) :
    ∑ i ∈ range (n + 1), t w i * t w (n - i) ≤ (2 * t w 1) * t w n := by
  rcases Nat.eq_zero_or_pos n with rfl | hn
  · simp [t_zero]; linarith [t_pos w 1]
  rw [range_ends hn, sum_insert (by simp; omega), sum_insert (by simp)]
  simp only [Nat.sub_zero, Nat.sub_self, t_zero, one_mul, mul_one]
  have hint : ∑ i ∈ Ioo 0 n, t w i * t w (n - i) ≤ ((n : ℝ) - 1) * (t w 1 * t w (n - 1)) := by
    calc ∑ i ∈ Ioo 0 n, t w i * t w (n - i) ≤ ∑ _i ∈ Ioo 0 n, t w 1 * t w (n - 1) :=
          sum_le_sum fun i hi => by
            simp only [mem_Ioo] at hi
            exact t_prod_le_ends w hw (by omega) (by omega)
      _ = ((n : ℝ) - 1) * (t w 1 * t w (n - 1)) := by
          rw [sum_const, Nat.card_Ioo, nsmul_eq_mul, show n - 0 - 1 = n - 1 by omega,
            Nat.cast_sub (by omega : 1 ≤ n), Nat.cast_one]
  have hstep : ((n : ℝ) - 1) * t w (n - 1) ≤ t w n := by
    have e := t_succ w (n - 1)
    rw [show n - 1 + 1 = n by omega] at e
    have hr := r_ge w (n - 1)
    rw [Nat.cast_sub (by omega : 1 ≤ n), Nat.cast_one] at hr
    rw [e]
    nlinarith [t_pos w (n - 1)]
  nlinarith [t_pos w 1, t_pos w (n - 1)]

/-- 8n in place of 8(n + 1): false at n = 0. -/
theorem wrong_norm_8 (n : ℕ) : ‖(8 * ((n + 1 : ℕ) : ℂ))‖ = 8 * (n : ℝ) := by
  have e : (8 * ((n + 1 : ℕ) : ℂ)) = ((8 * (n + 1) : ℕ) : ℂ) := by push_cast; ring
  rw [e, Complex.norm_natCast]; push_cast; ring

/-- no factor 2: false at w = 0, n = 1 (|g⁰₂| = 1/8 against 5/64). -/
theorem wrong_norm_g0_le (w : ℝ) (hw : w ^ 2 ≤ 20) (n : ℕ) :
    ‖g0 w (n + 1)‖ ≤ ((2 + t w 1) * t w n) / (8 * ((n : ℝ) + 1)) := by
  rw [g0, norm_div, norm_8]
  gcongr
  calc ‖∑ i ∈ range (n + 1), (d1 w 1 i * d1 w (-1) (n + 1 - 1 - i) + d1 w (-1) i * d1 w 1 (n + 1 - 1 - i))‖
      ≤ ∑ i ∈ range (n + 1), ‖d1 w 1 i * d1 w (-1) (n + 1 - 1 - i) + d1 w (-1) i * d1 w 1 (n + 1 - 1 - i)‖ :=
        norm_sum_le _ _
    _ ≤ ∑ i ∈ range (n + 1), 2 * (t w i * t w (n - i)) := by
        refine sum_le_sum fun i _ => (norm_add_le _ _).trans (le_of_eq ?_)
        rw [norm_mul, norm_mul, norm_d1p, norm_d1m, norm_d1p, norm_d1m, Nat.add_sub_cancel]
        ring
    _ = 2 * ∑ i ∈ range (n + 1), t w i * t w (n - i) := (mul_sum _ _ _).symm
    _ ≤ 2 * ((2 + t w 1) * t w n) := by gcongr; exact lapse w hw n

/-- no factor 2 + t₁: false at w = 0, n = 1 (|g²₂| = 1/16 against 1/32). -/
theorem wrong_norm_g2_le (w : ℝ) (hw : w ^ 2 ≤ 20) (n : ℕ) :
    ‖g2 w (n + 1)‖ ≤ t w n / (8 * ((n : ℝ) + 1)) := by
  rw [g2, norm_div, norm_8]
  gcongr
  calc ‖∑ i ∈ range (n + 1), d1 w 1 i * d1 w 1 (n + 1 - 1 - i)‖
      ≤ ∑ i ∈ range (n + 1), ‖d1 w 1 i * d1 w 1 (n + 1 - 1 - i)‖ := norm_sum_le _ _
    _ = ∑ i ∈ range (n + 1), t w i * t w (n - i) := by
        refine sum_congr rfl fun i _ => ?_
        rw [norm_mul, norm_d1p, norm_d1p, Nat.add_sub_cancel]
    _ ≤ (2 + t w 1) * t w n := lapse w hw n

/-- 1/i² in place of 1/i: false at w = 0, i = 2 (3/16 against 15/128). -/
theorem wrong_norm_g_le (w : ℝ) (hw : w ^ 2 ≤ 20) {i : ℕ} (hi : 1 ≤ i) :
    ‖g0 w i‖ + ‖g2 w i‖ ≤ gam (t w 1) * t w (i - 1) / i ^ 2 := by
  obtain ⟨n, rfl⟩ : ∃ n, i = n + 1 := ⟨i - 1, by omega⟩
  have h0 := norm_g0_le w hw n
  have h2 := norm_g2_le w hw n
  rw [Nat.add_sub_cancel]
  push_cast
  have e : gam (t w 1) * t w n / ((n : ℝ) + 1)
      = 2 * ((2 + t w 1) * t w n) / (8 * ((n : ℝ) + 1)) + (2 + t w 1) * t w n / (8 * ((n : ℝ) + 1)) := by
    rw [gam]; field_simp; ring
  rw [e]; linarith

/-- 2l + |ω| in place of 2l + 1 + |ω|: false at w = 0, i = 1, l = 0 (3/8 against 0). -/
theorem wrong_ss_term (w : ℝ) (hw : w ^ 2 ≤ 20) {i : ℕ} (hi : 1 ≤ i) (l : ℕ) :
    ‖g0 w i * s1 w 1 l + g2 w i * s1 w (-1) l‖
      ≤ gam (t w 1) * t w (i - 1) / i * ((2 * l + |w|) * t w l) := by
  have hs : 0 ≤ (2 * (l : ℝ) + 1 + |w|) * t w l := mul_nonneg (by positivity) (t_nonneg w l)
  calc ‖g0 w i * s1 w 1 l + g2 w i * s1 w (-1) l‖ ≤ ‖g0 w i‖ * ‖s1 w 1 l‖ + ‖g2 w i‖ * ‖s1 w (-1) l‖ := by
        refine (norm_add_le _ _).trans (le_of_eq ?_); rw [norm_mul, norm_mul]
    _ ≤ ‖g0 w i‖ * ((2 * l + 1 + |w|) * t w l) + ‖g2 w i‖ * ((2 * l + 1 + |w|) * t w l) :=
        add_le_add (mul_le_mul_of_nonneg_left (norm_s1p w l) (norm_nonneg _))
          (mul_le_mul_of_nonneg_left (norm_s1m w l) (norm_nonneg _))
    _ = (‖g0 w i‖ + ‖g2 w i‖) * ((2 * l + 1 + |w|) * t w l) := by ring
    _ ≤ _ := mul_le_mul_of_nonneg_right (norm_g_le w hw hi) hs

/-- a factor 1/4: false at w = 0, i = 1, l = 0 (3/8 against 15/64). -/
theorem wrong_sd_term (w : ℝ) (hw : w ^ 2 ≤ 20) {i : ℕ} (hi : 1 ≤ i) (l : ℕ) :
    ‖g0 w i * d1 w 1 l + g2 w i * d1 w (-1) l‖ ≤ gam (t w 1) * t w (i - 1) / i * t w l / 4 := by
  calc ‖g0 w i * d1 w 1 l + g2 w i * d1 w (-1) l‖ ≤ ‖g0 w i‖ * t w l + ‖g2 w i‖ * t w l := by
        refine (norm_add_le _ _).trans (le_of_eq ?_); rw [norm_mul, norm_mul, norm_d1p, norm_d1m]
    _ = (‖g0 w i‖ + ‖g2 w i‖) * t w l := by ring
    _ ≤ _ := mul_le_mul_of_nonneg_right (norm_g_le w hw hi) (t_nonneg w l)

/-- T_{l+1} in place of T_l: false at w = 0, λ = 1, l = 0 (1 against 1/2). -/
theorem wrong_T_eq (w lam : ℝ) (l : ℕ) : T w lam l = DSS.Route3.T w lam (l + 1) := by
  induction l with
  | zero => simp [T_zero, DSS.Route3.T]
  | succ l ih =>
    rw [T_succ, ih, DSS.Route3.T, DSS.Route3.T, prod_range_succ]
    congr 1
    simp only [A, DSS.Route3.a, al, be, DSS.Route3.alpha, DSS.Route3.beta]
    ring

/-- t_{l+1} in place of t_l: false at w = 0, l = 0 (1 against 1/2). -/
theorem wrong_t_eq (w : ℝ) (l : ℕ) : t w l = DSS.Route3.t w (l + 1) := by
  rw [DSS.Route3.t_eq_norm_T, t, T_eq]

/-- x^{k+2} in place of x^{k+1}: false at w = 0, j = 2, k = 0, where the true bound is an equality (3/4 against 3/8). -/
theorem wrong_t_le_ratio (w : ℝ) {j k : ℕ} (hj : 1 ≤ j) (hk : k ≤ j) :
    t w (j - k) ≤ t w (j + 1) * ((1 / (j : ℝ)) ^ (k + 2) * DSS.Route3.invk (1 / (j : ℝ)) k) := by
  have h := DSS.Route3.t_ratio_invk w j k hj hk
  rw [← t_eq, ← t_eq, div_le_iff₀ (t_pos w _)] at h
  linarith

/-- 1 < γ in place of 0 < γ: false at w = 0, where γ = 15/16. -/
theorem wrong_gam_pos (w : ℝ) : 1 < gam (t w 1) := by unfold gam; linarith [t_pos w 1]

/-- x ≤ 1 in place of x ≤ 1/10: false at x = 1, k = 2, where inv(1, 2) = −8/3. -/
theorem wrong_iv_pos {x : ℝ} (hx0 : 0 ≤ x) (hx1 : x ≤ 1) (k : ℕ) (hk : k ≤ 10) : 0 < iv x k :=
  (DSS.Route3.invk_le x hx0 hx1 k hk).1

/-- 2l + |ω| in place of 2l + 1 + |ω|: false at w = 0, i = 1, l = 0, B₁ = B₂ = 1 (3/8 against 0). -/
theorem wrong_ss_piece (w : ℝ) (hw : w ^ 2 ≤ 20) {i l : ℕ} (hi : 1 ≤ i) {B1 B2 : ℝ} (h1 : t w (i - 1) ≤ B1)
    (h2 : t w l ≤ B2) :
    ‖g0 w i * s1 w 1 l + g2 w i * s1 w (-1) l‖ ≤ gam (t w 1) * B1 / i * ((2 * l + |w|) * B2) := by
  refine (ss_term w hw hi l).trans ?_
  have hg := gam_pos w
  have hB1 : 0 ≤ B1 := (t_pos w _).le.trans h1
  have ht := t_pos w l
  gcongr

/-- a factor 1/4: false at w = 0, i = 1, l = 0, B₁ = B₂ = 1 (3/8 against 15/64). -/
theorem wrong_sd_piece (w : ℝ) (hw : w ^ 2 ≤ 20) {i l : ℕ} (hi : 1 ≤ i) {B1 B2 : ℝ} (h1 : t w (i - 1) ≤ B1)
    (h2 : t w l ≤ B2) :
    ‖g0 w i * d1 w 1 l + g2 w i * d1 w (-1) l‖ ≤ gam (t w 1) * B1 / i * B2 / 4 := by
  refine (sd_term w hw hi l).trans ?_
  have hg := gam_pos w
  have hB1 : 0 ≤ B1 := (t_pos w _).le.trans h1
  have ht := t_pos w l
  gcongr

/-- x³⁰ in place of x³: false at w = 0, j = 10 (12179 against 1.7e-23). -/
theorem wrong_SsR_le (w : ℝ) (hw : w ^ 2 ≤ 20) {j : ℕ} (hj : 10 ≤ j) :
    ‖∑ i ∈ Icc 3 j, (g0 w i * s1 w 1 (j - i) + g2 w i * s1 w (-1) (j - i))‖
      ≤ t w (j + 1) * ((1 / (j : ℝ)) ^ 30 * PA |w| (t w 1) (t w 2) (t w 3) (1 / j)) := by
  have hj1 : 1 ≤ j := by omega
  have hJ : (10 : ℝ) ≤ j := by exact_mod_cast hj
  have hJ0 : (j : ℝ) ≠ 0 := by positivity
  have hx0 : 0 ≤ 1 / (j : ℝ) := by positivity
  have hx1 : 1 / (j : ℝ) ≤ 1 / 10 := one_div_le_one_div_of_le (by norm_num) hJ
  have hg := gam_pos w
  have i3 := iv_pos hx0 hx1 3 (by norm_num)
  have i4 := iv_pos hx0 hx1 4 (by norm_num)
  have hT := t_pos w (j + 1)
  have ht3 := t_pos w 3
  set f : ℕ → ℂ := fun i => g0 w i * s1 w 1 (j - i) + g2 w i * s1 w (-1) (j - i) with hf
  have hsplit : Icc 3 j = insert 3 (insert (j - 2) (insert (j - 1) (insert j (Icc 4 (j - 3))))) := by
    ext i; simp only [mem_insert, mem_Icc]; omega
  rw [hsplit, sum_insert (by simp; omega), sum_insert (by simp; omega), sum_insert (by simp; omega),
    sum_insert (by simp; omega)]
  -- i = 3
  have b1 : ‖f 3‖ ≤ t w (j + 1) * ((1 / (j : ℝ)) ^ 3
      * (gam (t w 1) / 3 * t w 2 * (2 - 5 * (1 / (j : ℝ)) + |w| * (1 / (j : ℝ))) * iv (1 / (j : ℝ)) 3)) := by
    refine (ss_piece w hw (i := 3) (l := j - 3) (by norm_num) (B1 := t w 2) le_rfl
      (t_le_ratio w (k := 3) hj1 (by omega))).trans (le_of_eq ?_)
    rw [Nat.cast_sub (by omega : 3 ≤ j)]; push_cast; field_simp; ring
  -- i = j − 2
  have b2 : ‖f (j - 2)‖ ≤ t w (j + 1) * ((1 / (j : ℝ)) ^ 3
      * (gam (t w 1) * (5 + |w|) * t w 2 * (1 / (j : ℝ) * (1 / (j : ℝ)) / (1 - 2 * (1 / (j : ℝ))))
        * iv (1 / (j : ℝ)) 3)) := by
    have hl : t w (j - (j - 2)) ≤ t w 2 := le_of_eq (by rw [show j - (j - 2) = 2 by omega])
    have hr := t_le_ratio w (k := 3) hj1 (by omega)
    rw [show j - 3 = j - 2 - 1 by omega] at hr
    refine (ss_piece w hw (i := j - 2) (l := j - (j - 2)) (by omega) hr hl).trans (le_of_eq ?_)
    have h2 : (j : ℝ) - 2 ≠ 0 := by linarith
    rw [show j - (j - 2) = 2 by omega, Nat.cast_sub (by omega : 2 ≤ j)]; push_cast; field_simp; ring
  -- i = j − 1
  have b3 : ‖f (j - 1)‖ ≤ t w (j + 1) * ((1 / (j : ℝ)) ^ 3
      * (gam (t w 1) * (3 + |w|) * t w 1 * (1 / (j : ℝ) / (1 - 1 / (j : ℝ))) * iv (1 / (j : ℝ)) 2)) := by
    have hl : t w (j - (j - 1)) ≤ t w 1 := le_of_eq (by rw [show j - (j - 1) = 1 by omega])
    have hr := t_le_ratio w (k := 2) hj1 (by omega)
    rw [show j - 2 = j - 1 - 1 by omega] at hr
    refine (ss_piece w hw (i := j - 1) (l := j - (j - 1)) (by omega) hr hl).trans (le_of_eq ?_)
    have h2 : (j : ℝ) - 1 ≠ 0 := by linarith
    rw [show j - (j - 1) = 1 by omega, Nat.cast_sub (by omega : 1 ≤ j)]; push_cast; field_simp; ring
  -- i = j
  have b4 : ‖f j‖ ≤ t w (j + 1) * ((1 / (j : ℝ)) ^ 3 * (gam (t w 1) * (1 + |w|) * iv (1 / (j : ℝ)) 1)) := by
    have hl : t w (j - j) ≤ 1 := le_of_eq (by rw [Nat.sub_self, t_zero])
    have hr := t_le_ratio w (k := 1) hj1 (by omega)
    refine (ss_piece w hw (i := j) (l := j - j) (by omega) hr hl).trans (le_of_eq ?_)
    rw [Nat.sub_self]; push_cast; field_simp; ring
  -- 4 ≤ i ≤ j − 3: j − 6 terms, each at most γ t₃ t_{j−4} (2j + |ω|)/4
  have b5 : ‖∑ i ∈ Icc 4 (j - 3), f i‖ ≤ t w (j + 1) * ((1 / (j : ℝ)) ^ 3
      * (gam (t w 1) / 4 * (2 + |w| * (1 / (j : ℝ))) * (1 - 6 * (1 / (j : ℝ))) * t w 3 * iv (1 / (j : ℝ)) 4)) := by
    have hr := t_le_ratio w (k := 4) hj1 (by omega)
    set c : ℝ := gam (t w 1) * (t w 3 * (t w (j + 1) * ((1 / (j : ℝ)) ^ (4 + 1) * iv (1 / (j : ℝ)) 4)))
      * ((2 * j + |w|) / 4) with hc
    refine (norm_sum_le _ _).trans ((sum_le_card_nsmul _ _ c fun i hi => ?_).trans (le_of_eq ?_))
    · simp only [mem_Icc] at hi
      have hi4 : (4 : ℝ) ≤ i := by exact_mod_cast hi.1
      have hij : (i : ℝ) + 3 ≤ j := by exact_mod_cast (by omega : i + 3 ≤ j)
      have hp := t_prod_le_k w hw (k := 3) (l := i - 1) (n := j - 1) (by norm_num) (by omega) (by omega)
      rw [show j - 1 - (i - 1) = j - i by omega, show j - 1 - 3 = j - 4 by omega] at hp
      have hq : (2 * ((j - i : ℕ) : ℝ) + 1 + |w|) / i ≤ (2 * j + |w|) / 4 := by
        rw [Nat.cast_sub (by omega : i ≤ j), div_le_div_iff₀ (by linarith) (by norm_num)]
        nlinarith [abs_nonneg w]
      have hti := t_pos w (i - 1)
      have htj := t_pos w (j - i)
      have hq0 : 0 ≤ (2 * ((j - i : ℕ) : ℝ) + 1 + |w|) / i := by positivity
      have e : gam (t w 1) * t w (i - 1) / i * ((2 * ((j - i : ℕ) : ℝ) + 1 + |w|) * t w (j - i))
          = gam (t w 1) * (t w (i - 1) * t w (j - i)) * ((2 * ((j - i : ℕ) : ℝ) + 1 + |w|) / i) := by ring
      refine (ss_term w hw (by omega : 1 ≤ i) (j - i)).trans ?_
      rw [e, hc]
      refine mul_le_mul (mul_le_mul_of_nonneg_left (hp.trans (mul_le_mul_of_nonneg_left hr ht3.le)) hg.le) hq hq0
        (mul_pos hg (mul_pos ht3 (mul_pos hT (mul_pos (by positivity) i4)))).le
    · rw [Nat.card_Icc, nsmul_eq_mul, show j - 3 + 1 - 4 = j - 6 by omega, Nat.cast_sub (by omega : 6 ≤ j), hc]
      push_cast; field_simp
  have n1 := norm_add_le (f 3) (f (j - 2) + (f (j - 1) + (f j + ∑ i ∈ Icc 4 (j - 3), f i)))
  have n2 := norm_add_le (f (j - 2)) (f (j - 1) + (f j + ∑ i ∈ Icc 4 (j - 3), f i))
  have n3 := norm_add_le (f (j - 1)) (f j + ∑ i ∈ Icc 4 (j - 3), f i)
  have n4 := norm_add_le (f j) (∑ i ∈ Icc 4 (j - 3), f i)
  have e : t w (j + 1) * ((1 / (j : ℝ)) ^ 3 * PA |w| (t w 1) (t w 2) (t w 3) (1 / j))
      = t w (j + 1) * ((1 / (j : ℝ)) ^ 3
          * (gam (t w 1) / 3 * t w 2 * (2 - 5 * (1 / (j : ℝ)) + |w| * (1 / (j : ℝ))) * iv (1 / (j : ℝ)) 3))
        + t w (j + 1) * ((1 / (j : ℝ)) ^ 3
          * (gam (t w 1) / 4 * (2 + |w| * (1 / (j : ℝ))) * (1 - 6 * (1 / (j : ℝ))) * t w 3 * iv (1 / (j : ℝ)) 4))
        + t w (j + 1) * ((1 / (j : ℝ)) ^ 3
          * (gam (t w 1) * (5 + |w|) * t w 2 * (1 / (j : ℝ) * (1 / (j : ℝ)) / (1 - 2 * (1 / (j : ℝ))))
            * iv (1 / (j : ℝ)) 3))
        + t w (j + 1) * ((1 / (j : ℝ)) ^ 3
          * (gam (t w 1) * (3 + |w|) * t w 1 * (1 / (j : ℝ) / (1 - 1 / (j : ℝ))) * iv (1 / (j : ℝ)) 2))
        + t w (j + 1) * ((1 / (j : ℝ)) ^ 3 * (gam (t w 1) * (1 + |w|) * iv (1 / (j : ℝ)) 1)) := by
    rw [PA]; ring
  rw [e]
  linarith

/-- x³⁰ in place of x³: false at w = 0, j = 10 (6090 against 7.9e-24). -/
theorem wrong_SdR_le (w : ℝ) (hw : w ^ 2 ≤ 20) {j : ℕ} (hj : 10 ≤ j) :
    ‖∑ i ∈ Icc 3 j, (g0 w i * d1 w 1 (j + 1 - i) + g2 w i * d1 w (-1) (j + 1 - i))‖
      ≤ t w (j + 1) * ((1 / (j : ℝ)) ^ 30 * PB (t w 1) (t w 2) (t w 3) (1 / j)) := by
  have hj1 : 1 ≤ j := by omega
  have hJ : (10 : ℝ) ≤ j := by exact_mod_cast hj
  have hJ0 : (j : ℝ) ≠ 0 := by positivity
  have hx0 : 0 ≤ 1 / (j : ℝ) := by positivity
  have hx1 : 1 / (j : ℝ) ≤ 1 / 10 := one_div_le_one_div_of_le (by norm_num) hJ
  have hg := gam_pos w
  have i3 := iv_pos hx0 hx1 3 (by norm_num)
  have hT := t_pos w (j + 1)
  have ht3 := t_pos w 3
  set f : ℕ → ℂ := fun i => g0 w i * d1 w 1 (j + 1 - i) + g2 w i * d1 w (-1) (j + 1 - i) with hf
  have hsplit : Icc 3 j = insert 3 (insert (j - 1) (insert j (Icc 4 (j - 2)))) := by
    ext i; simp only [mem_insert, mem_Icc]; omega
  rw [hsplit, sum_insert (by simp; omega), sum_insert (by simp; omega), sum_insert (by simp; omega)]
  -- i = 3
  have b1 : ‖f 3‖ ≤ t w (j + 1) * ((1 / (j : ℝ)) ^ 3 * (gam (t w 1) / 3 * t w 2 * iv (1 / (j : ℝ)) 2)) := by
    have hr := t_le_ratio w (k := 2) hj1 (by omega)
    rw [show j - 2 = j + 1 - 3 by omega] at hr
    refine (sd_piece w hw (i := 3) (l := j + 1 - 3) (by norm_num) (B1 := t w 2) le_rfl hr).trans (le_of_eq ?_)
    push_cast; field_simp
  -- i = j − 1
  have b2 : ‖f (j - 1)‖ ≤ t w (j + 1) * ((1 / (j : ℝ)) ^ 3
      * (gam (t w 1) * t w 2 * (1 / (j : ℝ) / (1 - 1 / (j : ℝ))) * iv (1 / (j : ℝ)) 2)) := by
    have hr := t_le_ratio w (k := 2) hj1 (by omega)
    rw [show j - 2 = j - 1 - 1 by omega] at hr
    have hl : t w (j + 1 - (j - 1)) ≤ t w 2 := le_of_eq (by rw [show j + 1 - (j - 1) = 2 by omega])
    refine (sd_piece w hw (i := j - 1) (l := j + 1 - (j - 1)) (by omega) hr hl).trans (le_of_eq ?_)
    have h2 : (j : ℝ) - 1 ≠ 0 := by linarith
    rw [Nat.cast_sub (by omega : 1 ≤ j)]; push_cast; field_simp
  -- i = j
  have b3 : ‖f j‖ ≤ t w (j + 1) * ((1 / (j : ℝ)) ^ 3 * (gam (t w 1) * t w 1 * iv (1 / (j : ℝ)) 1)) := by
    have hr := t_le_ratio w (k := 1) hj1 (by omega)
    have hl : t w (j + 1 - j) ≤ t w 1 := le_of_eq (by rw [show j + 1 - j = 1 by omega])
    refine (sd_piece w hw (i := j) (l := j + 1 - j) (by omega) hr hl).trans (le_of_eq ?_)
    generalize iv (1 / (j : ℝ)) 1 = I1
    simp only [Nat.reduceAdd]; field_simp
  -- 4 ≤ i ≤ j − 2: j − 5 terms, each at most γ t₃ t_{j−3}/4
  have b4 : ‖∑ i ∈ Icc 4 (j - 2), f i‖ ≤ t w (j + 1) * ((1 / (j : ℝ)) ^ 3
      * (gam (t w 1) / 4 * t w 3 * (1 - 5 * (1 / (j : ℝ))) * iv (1 / (j : ℝ)) 3)) := by
    have hr := t_le_ratio w (k := 3) hj1 (by omega)
    set c : ℝ := gam (t w 1) * (t w 3 * (t w (j + 1) * ((1 / (j : ℝ)) ^ (3 + 1) * iv (1 / (j : ℝ)) 3)))
      * (1 / 4) with hc
    refine (norm_sum_le _ _).trans ((sum_le_card_nsmul _ _ c fun i hi => ?_).trans (le_of_eq ?_))
    · simp only [mem_Icc] at hi
      have hi4 : (4 : ℝ) ≤ i := by exact_mod_cast hi.1
      have hp := t_prod_le_k w hw (k := 3) (l := i - 1) (n := j) (by norm_num) (by omega) (by omega)
      rw [show j - (i - 1) = j + 1 - i by omega] at hp
      have e : gam (t w 1) * t w (i - 1) / i * t w (j + 1 - i)
          = gam (t w 1) * (t w (i - 1) * t w (j + 1 - i)) * (1 / i) := by ring
      refine (sd_term w hw (by omega : 1 ≤ i) (j + 1 - i)).trans ?_
      rw [e, hc]
      exact mul_le_mul (mul_le_mul_of_nonneg_left (hp.trans (mul_le_mul_of_nonneg_left hr ht3.le)) hg.le)
        (one_div_le_one_div_of_le (by norm_num) hi4) (by positivity)
        (mul_pos hg (mul_pos ht3 (mul_pos hT (mul_pos (by positivity) i3)))).le
    · rw [Nat.card_Icc, nsmul_eq_mul, show j - 2 + 1 - 4 = j - 5 by omega, Nat.cast_sub (by omega : 5 ≤ j), hc]
      push_cast; field_simp
  have n1 := norm_add_le (f 3) (f (j - 1) + (f j + ∑ i ∈ Icc 4 (j - 2), f i))
  have n2 := norm_add_le (f (j - 1)) (f j + ∑ i ∈ Icc 4 (j - 2), f i)
  have n3 := norm_add_le (f j) (∑ i ∈ Icc 4 (j - 2), f i)
  have e : t w (j + 1) * ((1 / (j : ℝ)) ^ 3 * PB (t w 1) (t w 2) (t w 3) (1 / j))
      = t w (j + 1) * ((1 / (j : ℝ)) ^ 3 * (gam (t w 1) / 3 * t w 2 * iv (1 / (j : ℝ)) 2))
        + t w (j + 1) * ((1 / (j : ℝ)) ^ 3
          * (gam (t w 1) / 4 * t w 3 * (1 - 5 * (1 / (j : ℝ))) * iv (1 / (j : ℝ)) 3))
        + t w (j + 1) * ((1 / (j : ℝ)) ^ 3
          * (gam (t w 1) * t w 2 * (1 / (j : ℝ) / (1 - 1 / (j : ℝ))) * iv (1 / (j : ℝ)) 2))
        + t w (j + 1) * ((1 / (j : ℝ)) ^ 3 * (gam (t w 1) * t w 1 * iv (1 / (j : ℝ)) 1)) := by
    rw [PB]; ring
  rw [e]
  linarith

/-- 8j in place of 8(j + 1): false at j = 0. -/
theorem wrong_norm_8' (j : ℕ) : ‖(8 * ((j : ℂ) + 1))‖ = 8 * (j : ℝ) := by
  rw [show (j : ℂ) + 1 = ((j + 1 : ℕ) : ℂ) by push_cast; ring]; exact norm_8 j

/-- x³⁰ in place of x³: false at w = 0, j = 10 (2937 against 3.7e-24). -/
theorem wrong_C_le (w : ℝ) (hw : w ^ 2 ≤ 20) {j : ℕ} (hj : 10 ≤ j) :
    ‖(∑ l ∈ Ioo 0 j, (d1 w 1 l * d1 w (-1) (j - l) + d1 w (-1) l * d1 w 1 (j - l))) / (8 * (j + 1)) * d1 w 1 0
      + (∑ l ∈ Ioo 0 j, d1 w 1 l * d1 w 1 (j - l)) / (8 * (j + 1)) * d1 w (-1) 0‖
      ≤ t w (j + 1) * ((1 / (j : ℝ)) ^ 30 * PC (t w 1) (t w 2) (1 / j)) := by
  have hj1 : 1 ≤ j := by omega
  have hJ : (10 : ℝ) ≤ j := by exact_mod_cast hj
  have hJ0 : (j : ℝ) ≠ 0 := by positivity
  have hJ1 : (j : ℝ) + 1 ≠ 0 := by positivity
  have hx0 : 0 ≤ 1 / (j : ℝ) := by positivity
  have hx1 : 1 / (j : ℝ) ≤ 1 / 10 := one_div_le_one_div_of_le (by norm_num) hJ
  set X1 := ∑ l ∈ Ioo 0 j, (d1 w 1 l * d1 w (-1) (j - l) + d1 w (-1) l * d1 w 1 (j - l)) with hX1
  set X2 := ∑ l ∈ Ioo 0 j, d1 w 1 l * d1 w 1 (j - l) with hX2
  set S := ∑ l ∈ Ioo 0 j, t w l * t w (j - l) with hS
  have h1 : ‖X1‖ ≤ 2 * S := by
    rw [hX1, hS, mul_sum]
    refine (norm_sum_le _ _).trans (sum_le_sum fun l _ => (norm_add_le _ _).trans (le_of_eq ?_))
    rw [norm_mul, norm_mul, norm_d1p, norm_d1m, norm_d1m, norm_d1p]; ring
  have h2 : ‖X2‖ ≤ S := by
    rw [hX2, hS]
    refine (norm_sum_le _ _).trans (sum_le_sum fun l _ => le_of_eq ?_)
    rw [norm_mul, norm_d1p, norm_d1p]
  have hsplit : Ioo 0 j = insert 1 (insert (j - 1) (Icc 2 (j - 2))) := by
    ext i; simp only [mem_insert, mem_Ioo, mem_Icc]; omega
  have hS2 : S ≤ 2 * t w 1 * t w (j - 1) + ((j : ℝ) - 3) * (t w 2 * t w (j - 2)) := by
    rw [hS, hsplit, sum_insert (by simp; omega), sum_insert (by simp; omega), show j - (j - 1) = 1 by omega]
    have hc := sum_le_card_nsmul (Icc 2 (j - 2)) (fun l => t w l * t w (j - l)) (t w 2 * t w (j - 2))
      fun l hl => by
        simp only [mem_Icc] at hl
        exact t_prod_le_k w hw (k := 2) (l := l) (n := j) (by norm_num) hl.1 (by omega)
    rw [Nat.card_Icc, nsmul_eq_mul, show j - 2 + 1 - 2 = j - 3 by omega, Nat.cast_sub (by omega : 3 ≤ j)] at hc
    push_cast at hc
    linarith
  have hT := t_pos w (j + 1)
  have r1 := t_le_ratio w (k := 1) hj1 (by omega)
  have r2 := t_le_ratio w (k := 2) hj1 (by omega)
  have ht1 := t_pos w 1
  have ht2 := t_pos w 2
  have hj3 : (0 : ℝ) ≤ (j : ℝ) - 3 := by linarith
  have h8 : (0 : ℝ) < 8 * ((j : ℝ) + 1) := by positivity
  have e1 : ‖X1 / (8 * ((j : ℂ) + 1)) * d1 w 1 0‖ = ‖X1‖ / (8 * ((j : ℝ) + 1)) := by
    rw [norm_mul, norm_div, norm_d1p, t_zero, norm_8', mul_one]
  have e2 : ‖X2 / (8 * ((j : ℂ) + 1)) * d1 w (-1) 0‖ = ‖X2‖ / (8 * ((j : ℝ) + 1)) := by
    rw [norm_mul, norm_div, norm_d1m, t_zero, norm_8', mul_one]
  refine (norm_add_le _ _).trans ?_
  rw [e1, e2]
  have q1 := mul_le_mul_of_nonneg_left r1 (by positivity : (0 : ℝ) ≤ 2 * t w 1)
  have q2 := mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left r2 ht2.le) hj3
  have h3a : (0 : ℝ) ≤ 3 / (8 * ((j : ℝ) + 1)) := by positivity
  calc ‖X1‖ / (8 * ((j : ℝ) + 1)) + ‖X2‖ / (8 * ((j : ℝ) + 1))
      ≤ 2 * S / (8 * ((j : ℝ) + 1)) + S / (8 * ((j : ℝ) + 1)) := by gcongr
    _ = 3 / (8 * ((j : ℝ) + 1)) * S := by ring
    _ ≤ 3 / (8 * ((j : ℝ) + 1)) * (2 * t w 1 * (t w (j + 1) * ((1 / (j : ℝ)) ^ (1 + 1) * iv (1 / (j : ℝ)) 1))
          + ((j : ℝ) - 3) * (t w 2 * (t w (j + 1) * ((1 / (j : ℝ)) ^ (2 + 1) * iv (1 / (j : ℝ)) 2)))) :=
        mul_le_mul_of_nonneg_left (by linarith) h3a
    _ = _ := by
      rw [PC]; generalize iv (1 / (j : ℝ)) 1 = I1; generalize iv (1 / (j : ℝ)) 2 = I2
      simp only [Nat.reduceAdd]; field_simp

/-- x³⁰ in place of x³: false at ω = ω∞, j = 800, where j³‖r_j/T_{j+1}‖ = 4.332. -/
theorem wrong_rest_le (w : ℝ) (hw : w ^ 2 ≤ 20) {j : ℕ} (hj : 10 ≤ j) :
    ‖rest w j / T w 1 (j + 1)‖ ≤ (1 / (j : ℝ)) ^ 30 * Bx |w| (t w 1) (t w 2) (t w 3) (1 / j) := by
  have hT := t_pos w (j + 1)
  have hs := SsR_le w hw hj
  have hd := SdR_le w hw hj
  have hc := C_le w hw hj
  have hcj : ‖cj w 1 (j : ℂ)‖ ≤ cjx |w| (1 / (j : ℝ)) := norm_cj_le w (by omega : 1 ≤ j)
  have h4 : ∀ a b c d : ℂ, ‖a + b + c + d‖ ≤ ‖a‖ + ‖b‖ + ‖c + d‖ := fun a b c d => by
    rw [add_assoc (a + b)]; exact (norm_add_le _ _).trans (by gcongr; exact norm_add_le _ _)
  have hk : 0 ≤ cjx |w| (1 / (j : ℝ)) := by unfold cjx; positivity
  have hm := mul_le_mul hcj hs (norm_nonneg _) hk
  rw [norm_div]
  change ‖rest w j‖ / t w (j + 1) ≤ _
  rw [div_le_iff₀ hT, rest]
  refine (h4 _ _ _ _).trans ?_
  rw [norm_mul]
  have e : (1 / (j : ℝ)) ^ 3 * Bx |w| (t w 1) (t w 2) (t w 3) (1 / j) * t w (j + 1)
      = cjx |w| (1 / (j : ℝ)) * (t w (j + 1) * ((1 / (j : ℝ)) ^ 3 * PA |w| (t w 1) (t w 2) (t w 3) (1 / j)))
        + t w (j + 1) * ((1 / (j : ℝ)) ^ 3 * PB (t w 1) (t w 2) (t w 3) (1 / j))
        + t w (j + 1) * ((1 / (j : ℝ)) ^ 3 * PC (t w 1) (t w 2) (1 / j)) := by
    rw [Bx]; ring
  rw [e]
  linarith

/-- the sides swapped: false at x = 0, X = 1/10, k = 1 (20/19 against 1). -/
theorem wrong_invk_le' {x X : ℝ} (hx0 : 0 ≤ x) (hxX : x ≤ X) (hX : X ≤ 1 / 10) (k : ℕ) (hk : k ≤ 10) :
    IX X k ≤ iv x k := by
  have hX0 : 0 ≤ X := hx0.trans hxX
  have hlo : ∀ q ∈ range (k + 1), 0 < loX X q := by
    intro q hq
    have hq' : (q : ℝ) ≤ 10 := by exact_mod_cast (show q ≤ 10 by have := mem_range.1 hq; omega)
    unfold loX; split_ifs
    · norm_num
    · nlinarith [mul_nonneg (sub_nonneg.2 hq') hX0]
  have hf : ∀ q ∈ range (k + 1), loX X q ≤ 1 - ((q : ℝ) - 1 / 2) * x := by
    intro q _; unfold loX; split_ifs with h
    · subst h; norm_num; linarith
    · have : (1 : ℝ) ≤ q := by exact_mod_cast Nat.one_le_iff_ne_zero.2 h
      nlinarith [mul_le_mul_of_nonneg_left hxX (by linarith : (0 : ℝ) ≤ (q : ℝ) - 1 / 2)]
  have hP : 0 < ∏ q ∈ range (k + 1), loX X q := prod_pos hlo
  exact inv_anti₀ hP (prod_le_prod₀ (fun q hq => (hlo q hq).le) hf)

/-- half the upper end: false with every argument 0, where Bx = BHi = 3/8. -/
theorem wrong_Bx_le_BHi {om t1 t2 t3 x OM T1 T2 T3 X : ℝ} (hom : 0 ≤ om) (hOM : om ≤ OM) (h1 : 0 ≤ t1)
    (hT1 : t1 ≤ T1) (h2 : 0 ≤ t2) (hT2 : t2 ≤ T2) (h3 : 0 ≤ t3) (hT3 : t3 ≤ T3) (hx0 : 0 ≤ x) (hxX : x ≤ X)
    (hX : X ≤ 1 / 10) : Bx om t1 t2 t3 x ≤ BHi OM T1 T2 T3 X / 2 := by
  have hX0 : 0 ≤ X := hx0.trans hxX
  have hx1 : x ≤ 1 / 10 := hxX.trans hX
  have i1 := invk_le' hx0 hxX hX 1 (by norm_num)
  have i2 := invk_le' hx0 hxX hX 2 (by norm_num)
  have i3 := invk_le' hx0 hxX hX 3 (by norm_num)
  have i4 := invk_le' hx0 hxX hX 4 (by norm_num)
  have p1 := iv_pos hx0 hx1 1 (by norm_num)
  have p2 := iv_pos hx0 hx1 2 (by norm_num)
  have p3 := iv_pos hx0 hx1 3 (by norm_num)
  have p4 := iv_pos hx0 hx1 4 (by norm_num)
  have q1 := p1.trans_le i1
  have q2 := p2.trans_le i2
  have q3 := p3.trans_le i3
  have q4 := p4.trans_le i4
  have hOM0 : 0 ≤ OM := hom.trans hOM
  have hT10 : 0 ≤ T1 := h1.trans hT1
  have hT20 : 0 ≤ T2 := h2.trans hT2
  have hT30 : 0 ≤ T3 := h3.trans hT3
  have hg : gam t1 ≤ gam T1 := by unfold gam; linarith
  have hg0 : 0 < gam t1 := by unfold gam; linarith
  have hG0 : 0 < gam T1 := by unfold gam; linarith
  have a1 : 0 < 1 - x := by linarith
  have a2 : 0 < 1 - 2 * x := by linarith
  have a3 : 0 ≤ 1 - 3 * x := by linarith
  have a5 : 0 ≤ 1 - 5 * x := by linarith
  have a6 : 0 ≤ 1 - 6 * x := by linarith
  have a7 : 0 ≤ 2 - 5 * x + om * x := by nlinarith
  have b1 : 0 < 1 - X := by linarith
  have b2 : 0 < 1 - 2 * X := by linarith
  have c1 : (0 : ℝ) < 2 - 5 * 0 + OM * X := by norm_num; positivity
  have c3 : (0 : ℝ) < 1 - 3 * 0 := by norm_num
  have c5 : (0 : ℝ) < 1 - 5 * 0 := by norm_num
  have c6 : (0 : ℝ) < 1 - 6 * 0 := by norm_num
  have c0 : (0 : ℝ) < 1 + 0 := by norm_num
  unfold Bx PA PB PC cjx BHi
  gcongr

/-- 100 in place of 110.3: false, BHi > 110.2 (`control_BHi_1102`). -/
theorem wrong_BHi_800 : BHi OM0 T10 T20 T30 (1 / 800) ≤ 100 := by
  norm_num [BHi, IX, loX, gam, prod_range_succ]

/-- 1 in place of 110.3: false at j = 800, where j³‖r_j/T_{j+1}‖ = 4.332. -/
theorem wrong_C3 {j : ℕ} (hj : 800 ≤ j) :
    ‖rest DSS.Route3.ω j / T DSS.Route3.ω 1 (j + 1)‖ ≤ 1 / (j : ℝ) ^ 3 := by
  have hw : DSS.Route3.ω ^ 2 ≤ 20 := DSS.Route3.ω_sq_le.trans (by norm_num)
  have h := rest_le DSS.Route3.ω hw (by omega : 10 ≤ j)
  have hJ : (800 : ℝ) ≤ j := by exact_mod_cast hj
  have hx0 : 0 ≤ 1 / (j : ℝ) := by positivity
  have hxX : 1 / (j : ℝ) ≤ 1 / 800 := one_div_le_one_div_of_le (by norm_num) hJ
  obtain ⟨u1, u2, u3⟩ := DSS.Route3.t_le
  rw [← t_eq] at u1 u2 u3
  have hB := Bx_le_BHi (abs_nonneg DSS.Route3.ω) ((abs_of_pos DSS.Route3.ω_pos).le.trans DSS.Route3.ω_le)
    (t_nonneg _ 1) u1 (t_nonneg _ 2) u2 (t_nonneg _ 3) u3 hx0 hxX (by norm_num)
  calc _ ≤ _ := h
    _ ≤ (1 / (j : ℝ)) ^ 3 * (1103 / 10) := by gcongr; exact hB.trans BHi_800
    _ = _ := by ring

/-- 1/j² in place of 1/j³: false at j = 3 (1/9 against 5/72). -/
theorem wrong_inv_cube_le {j : ℕ} (hj : 2 ≤ j) :
    1 / (j : ℝ) ^ 2 ≤ 1 / (2 * ((j : ℝ) - 1) ^ 2) - 1 / (2 * (j : ℝ) ^ 2) := by
  have hJ : (2 : ℝ) ≤ j := by exact_mod_cast hj
  have hj1 : 0 < (j : ℝ) - 1 := by linarith
  have hj0 : 0 < (j : ℝ) := by linarith
  rw [div_sub_div _ _ (by positivity) (by positivity), div_le_div_iff₀ (by positivity) (by positivity)]
  nlinarith [mul_nonneg (mul_nonneg hj0.le hj0.le) (by linarith : (0 : ℝ) ≤ 3 * j - 2)]

/-- J in place of J − 1: false at J = 2, N = 4 (1/8 + 1/27 against 1/8). -/
theorem wrong_sum_inv_cube {J : ℕ} (hJ : 2 ≤ J) (N : ℕ) :
    ∑ j ∈ Ico J N, 1 / (j : ℝ) ^ 3 ≤ 1 / (2 * (J : ℝ) ^ 2) := by
  have key : ∀ N, J ≤ N →
      ∑ j ∈ Ico J N, 1 / (j : ℝ) ^ 3 ≤ 1 / (2 * ((J : ℝ) - 1) ^ 2) - 1 / (2 * ((N : ℝ) - 1) ^ 2) := by
    intro N hN
    induction N, hN using Nat.le_induction with
    | base => simp
    | succ n hn ih =>
      rw [sum_Ico_succ_top hn]
      have := inv_cube_le (j := n) (by omega)
      simp only [Nat.cast_add, Nat.cast_one, add_sub_cancel_right]
      linarith
  rcases le_or_gt J N with h | h
  · have := key N h
    have : 0 ≤ 1 / (2 * ((N : ℝ) - 1) ^ 2) := by positivity
    linarith
  · rw [Ico_eq_empty_of_le h.le, sum_empty]; positivity

/-- (J − 1)⁴ in place of 2(J − 1)²: false at J = 800, N = 801 (8.46e-9 against 2.71e-10). -/
theorem wrong_rest_sum {J : ℕ} (hJ : 800 ≤ J) (N : ℕ) :
    ∑ j ∈ Ico J N, ‖rest DSS.Route3.ω j / T DSS.Route3.ω 1 (j + 1)‖
      ≤ 1103 / 10 / ((J : ℝ) - 1) ^ 4 := by
  calc _ ≤ ∑ j ∈ Ico J N, 1103 / 10 * (1 / (j : ℝ) ^ 3) := sum_le_sum fun j hj => by
          rw [mem_Ico] at hj; rw [← div_eq_mul_one_div]; exact C3 (by omega)
    _ = 1103 / 10 * ∑ j ∈ Ico J N, 1 / (j : ℝ) ^ 3 := by rw [mul_sum]
    _ ≤ 1103 / 10 * (1 / (2 * ((J : ℝ) - 1) ^ 2)) := by gcongr; exact sum_inv_cube (by omega) N
    _ = _ := by ring

/-- (J − 1)⁴ in place of 2(J − 1)²: false at J = 800, where the first term alone is 8.46e-9 > 2.71e-10. -/
theorem wrong_rest_tsum {J : ℕ} (hJ : 800 ≤ J) :
    Summable (fun n : ℕ => ‖rest DSS.Route3.ω (J + n) / T DSS.Route3.ω 1 (J + n + 1)‖) ∧
      ∑' n : ℕ, ‖rest DSS.Route3.ω (J + n) / T DSS.Route3.ω 1 (J + n + 1)‖
        ≤ 1103 / 10 / ((J : ℝ) - 1) ^ 4 := by
  have h : ∀ n, ∑ i ∈ range n, ‖rest DSS.Route3.ω (J + i) / T DSS.Route3.ω 1 (J + i + 1)‖
      ≤ 1103 / 10 / (2 * ((J : ℝ) - 1) ^ 2) := by
    intro n
    have := rest_sum hJ (J + n)
    rwa [sum_Ico_eq_sum_range, show J + n - J = n by omega] at this
  exact ⟨summable_of_sum_range_le (fun _ => norm_nonneg _) h,
    Real.tsum_le_of_sum_range_le (fun _ => norm_nonneg _) h⟩

/-- 1/4 in place of 1/2: false, t₁ = 1/2 at ω = 0. -/
theorem wrong_t_one_zero : t 0 1 = 1 / 4 := by
  simp [t, T_succ, T_zero, A, al, be]

end

end DSS.DarbouxSigmaB
