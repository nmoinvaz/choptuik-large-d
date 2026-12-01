import DSS

/-!
#1135: 33 mutated statements under the proof scripts of the true ones in `DSS/Route3Tail.lean` and
`DSS/Route3Head.lean`. This file must NOT compile. From `lean/`:

    lake env lean review/MustFail1135b.lean      -- exit 1, with 41 errors (a script can fail at several steps)

It shows that those proof scripts do not close a false goal. Each mutated statement is false at the point its
docstring names. The numbers there are at the physical ω = 2π/1.64389375 = 3.82213589... (the T's and Ω are the
rational upper bounds of `CrHi3`), and the head and whole ratios are max over ν of the entry (plus the tail term) over
Λ e^{0.736ν}, at the mutated Λ. Made by the scratch script `mkmustfail1135b.py`, which copies each true theorem and
changes only its statement.
-/

namespace DSS.Route3

section Tail

open Complex Finset Finset.HasAntidiagonal

noncomputable section

/-- B1 with m + 1: false at w = 0, where |a_m| = m + 1/2. -/
theorem wrong_B1_lower (w lam : ℝ) (m : ℕ) : (m : ℝ) + 1 ≤ ‖a w lam m‖ := by
  rw [norm_a]
  have hm : (0 : ℝ) < m + 1 := by positivity
  have hh : (0 : ℝ) ≤ m + 1 / 2 := by positivity
  rw [le_div_iff₀ hm]
  have e1 : (m : ℝ) + 1 / 2 ≤ √(((m : ℝ) + 1 / 2) ^ 2 + (lam * w / 2) ^ 2) :=
    (Real.le_sqrt hh (by positivity)).2 (by nlinarith [sq_nonneg (lam * w / 2)])
  have e2 : (m : ℝ) + 1 ≤ √(((m : ℝ) + 1) ^ 2 + (lam * w / 2) ^ 2) :=
    (Real.le_sqrt hm.le (by positivity)).2 (by nlinarith [sq_nonneg (lam * w / 2)])
  exact mul_le_mul e1 e2 hm.le (hh.trans e1)

/-- B1's monotonicity reversed: false at w = 1, λ = 1, ν = 0. -/
theorem wrong_B1_mono (w lam nu : ℝ) (m : ℕ) (h : |nu| ≤ |lam|) : ‖a w lam m‖ ≤ ‖a w nu m‖ := by
  rw [norm_a, norm_a]
  have hsq : (lam * w / 2) ^ 2 ≤ (nu * w / 2) ^ 2 := by
    have : lam ^ 2 ≤ nu ^ 2 := sq_le_sq.2 h
    have hw : 0 ≤ (w / 2) ^ 2 := sq_nonneg _
    calc (lam * w / 2) ^ 2 = lam ^ 2 * (w / 2) ^ 2 := by ring
      _ ≤ nu ^ 2 * (w / 2) ^ 2 := mul_le_mul_of_nonneg_right this hw
      _ = (nu * w / 2) ^ 2 := by ring
  have hm : (0 : ℝ) < m + 1 := by positivity
  gcongr

/-- r_m increasing from m = 0: false at ω, `r_le_succ_control`. -/
theorem wrong_r_le_succ (w : ℝ) (hw : w ^ 2 ≤ 16) (m : ℕ) (hm : 0 ≤ m) : r w m ≤ r w (m + 1) := by
  have h0 := (r_pos w m).le
  have h1 := (r_pos w (m + 1)).le
  refine (pow_le_pow_iff_left₀ h0 h1 two_ne_zero).1 ?_
  rw [r_sq, r_sq]
  set v := w ^ 2 / 4 with hv
  have v0 : 0 ≤ v := by positivity
  have v4 : v ≤ 4 := by rw [hv]; linarith
  have hM : (1 : ℝ) ≤ m := by exact_mod_cast hm
  push_cast
  have p1 : (0 : ℝ) < (m + 1) ^ 2 := by positivity
  have p2 : (0 : ℝ) < (m + 1 + 1) ^ 2 := by positivity
  rw [div_le_div_iff₀ p1 p2]
  rcases eq_or_lt_of_le hm with h | h
  · subst h; norm_num
    nlinarith [mul_nonneg v0 v0]
  · have hM2 : (2 : ℝ) ≤ m := by exact_mod_cast h
    -- f(m) ≤ (m + 3/2)² + v ≤ f(m + 1)
    have k1 : ((m + 1 / 2) ^ 2 + v) * ((m + 1) ^ 2 + v) ≤ ((m + 3 / 2) ^ 2 + v) * (m + 1) ^ 2 := by
      nlinarith [mul_nonneg v0 v0, mul_nonneg v0 (sub_nonneg.2 v4), mul_nonneg (sub_nonneg.2 hM2) v0,
        mul_nonneg (sub_nonneg.2 hM2) (sub_nonneg.2 hM2), mul_nonneg (mul_nonneg (sub_nonneg.2 hM2)
        (sub_nonneg.2 hM2)) (sub_nonneg.2 hM2)]
    have k2 : ((m + 3 / 2) ^ 2 + v) * (m + 1 + 1) ^ 2 ≤ ((m + 1 + 1 / 2) ^ 2 + v) * ((m + 1 + 1) ^ 2 + v) := by
      nlinarith [mul_nonneg v0 (by positivity : (0 : ℝ) ≤ (m + 3 / 2) ^ 2 + v)]
    nlinarith [mul_le_mul_of_nonneg_right k1 p2.le, mul_le_mul_of_nonneg_right k2 p1.le]

/-- The lapse sum with 1 + t₁: false at w = 0, n = 1 (1 > 3/4). -/
theorem wrong_lapse_sum (w : ℝ) (hw : w ^ 2 ≤ 16) (n : ℕ) :
    ∑ p ∈ antidiagonal n, t w p.1 * t w p.2 ≤ (1 + t w 1) * t w n := by
  have t0 : t w 0 = 1 := prod_range_zero _
  have h1 := (t_pos w 1).le
  match n with
  | 0 => simp [t0]; linarith
  | 1 => simp [Finset.Nat.sum_antidiagonal_succ, t0]; nlinarith
  | n + 2 =>
    rw [Finset.Nat.sum_antidiagonal_succ, Finset.Nat.sum_antidiagonal_succ']
    simp only [t0, one_mul, mul_one]
    have inner : ∑ p ∈ antidiagonal n, t w (p.1 + 1) * t w (p.2 + 1) ≤
        ∑ p ∈ antidiagonal n, t w 1 * t w (n + 1) := by
      refine sum_le_sum fun p hp => ?_
      have hs : p.1 + p.2 = n := mem_antidiagonal.1 hp
      have := t_mul_le w hw p.1 (p.2 + 1) (by omega)
      rw [show 1 + p.1 = p.1 + 1 by omega, show p.2 + 1 + p.1 = n + 1 by omega] at this
      exact this
    rw [sum_const, Finset.Nat.card_antidiagonal, nsmul_eq_mul] at inner
    have hr : ((n : ℝ) + 1) ≤ r w (n + 1) := by have := r_ge w (n + 1); push_cast at this; linarith
    have ht : ((n : ℝ) + 1) * t w (n + 1) ≤ t w (n + 2) := by
      rw [show t w (n + 2) = t w (n + 1) * r w (n + 1) from t_succ w (n + 1)]
      have := (t_pos w (n + 1)).le; nlinarith
    push_cast at inner
    nlinarith [mul_le_mul_of_nonneg_left ht h1]

/-- The ratio with j - q + 1: false at w = 0, j = 1, k = 0. -/
theorem wrong_t_ratio' (w : ℝ) (j k : ℕ) (hk : k ≤ j) :
    t w (j - k) / t w (j + 1) ≤ ∏ q ∈ range (k + 1), ((j : ℝ) - q + 1)⁻¹ := by
  have h := t_ratio w (j - k) k
  rw [show j - k + (k + 1) = j + 1 by omega] at h
  refine h.trans (le_of_eq ?_)
  rw [← prod_range_reflect]
  refine prod_congr rfl fun q hq => ?_
  have hq' : q < k + 1 := mem_range.1 hq
  congr 1
  rw [show j - k + (k + 1 - 1 - q) = j - q by omega, Nat.cast_sub (by omega)]

/-- B4 without ω/κ: false at w = ν = κ = j = 1. -/
theorem wrong_B4_c (w nu j κ : ℝ) (hw : 0 ≤ w) (hnu : 0 ≤ nu) (hκ : 0 < κ) (hj : 0 < j) (hjk : κ * nu ≤ j) :
    ‖cj w nu j‖ ≤ (2 + 2 * (1 / j)) / (4 * (1 + 1 / j)) := by
  have hn : ‖(2 * j + 2 + nu * w * I : ℂ)‖ ≤ 2 * j + 2 + nu * w := by
    refine (norm_add_le _ _).trans (le_of_eq ?_)
    rw [show (2 * j + 2 : ℂ) = ((2 * j + 2 : ℝ) : ℂ) by push_cast; ring,
      show (nu * w * I : ℂ) = ((nu * w : ℝ) : ℂ) * I by push_cast; ring, norm_mul, Complex.norm_I,
      Complex.norm_real, Complex.norm_real, Real.norm_of_nonneg (by positivity),
      Real.norm_of_nonneg (by positivity)]
    ring
  have hd : ‖(4 * (j + 1) : ℂ)‖ = 4 * (j + 1) := by
    rw [show (4 * (j + 1) : ℂ) = ((4 * (j + 1) : ℝ) : ℂ) by push_cast; ring, Complex.norm_real,
      Real.norm_of_nonneg (by positivity)]
  have hnu' : nu * w ≤ j * w / κ := by
    rw [le_div_iff₀ hκ]; nlinarith
  rw [cj, norm_div, hd]
  have e : (2 + 2 * (1 / j) + w / κ) / (4 * (1 + 1 / j)) = (2 * j + 2 + j * w / κ) / (4 * (j + 1)) := by
    field_simp
  rw [e]
  gcongr
  exact hn.trans (by linarith)

/-- B4 for s with ν in place of ν + 2: false at l = 0, w = 1, ν = 0, λ = 2. -/
theorem wrong_B4_s (w lam nu : ℝ) (l : ℕ) (hw : 0 ≤ w) (hl : |lam| ≤ nu + 2) :
    ‖(2 * l + 1 + lam * w * I : ℂ)‖ ≤ 2 * l + 1 + nu * w := by
  refine (norm_add_le _ _).trans ?_
  rw [show (2 * l + 1 : ℂ) = ((2 * l + 1 : ℝ) : ℂ) by push_cast; ring,
    show (lam * w * I : ℂ) = ((lam * w : ℝ) : ℂ) * I by push_cast; ring, norm_mul, Complex.norm_I,
    Complex.norm_real, Complex.norm_real, Real.norm_of_nonneg (by positivity), Real.norm_eq_abs, abs_mul,
    abs_of_nonneg hw]
  nlinarith

/-- ω ≤ 3.8221356: false, ω = 3.82213589... -/
theorem wrong_ω_le : ω ≤ 9555339 / 2500000 := by
  unfold ω; rw [div_le_iff₀ (by norm_num)]; nlinarith [Real.pi_lt_d6]

/-- inv(k) on [0, 1]: false at x = 1, k = 10, where inv < 0. -/
theorem wrong_invk_le (x : ℝ) (hx0 : 0 ≤ x) (hx1 : x ≤ 1) (k : ℕ) (hk : k ≤ 10) :
    0 < invk x k ∧ invk x k ≤ (∏ q ∈ range (k + 1), lo q)⁻¹ := by
  have hlo : ∀ q ∈ range (k + 1), 0 < lo q := by
    intro q hq
    have hq' : (q : ℝ) ≤ 10 := by exact_mod_cast (show q ≤ 10 by have := mem_range.1 hq; omega)
    unfold lo; split_ifs
    · norm_num
    · linarith
  have hf : ∀ q ∈ range (k + 1), lo q ≤ 1 - ((q : ℝ) - 1 / 2) * x := by
    intro q _; unfold lo; split_ifs with h
    · subst h; norm_num; linarith
    · have : (1 : ℝ) ≤ q := by exact_mod_cast Nat.one_le_iff_ne_zero.2 h
      nlinarith
  have hP : 0 < ∏ q ∈ range (k + 1), lo q := prod_pos hlo
  have hle := prod_le_prod₀ (fun q hq => (hlo q hq).le) hf
  exact ⟨inv_pos.2 (hP.trans_le hle), inv_anti₀ hP hle⟩

/-- The surrogate with ω up to 2Ω: false at 3 triples, x = 1/10, the T's, ω = 2Ω (27.01 > 22.61). -/
theorem wrong_CrTot_le (ntr om t1 t2 t3 x OM T1 T2 T3 : ℝ) (hntr : 0 ≤ ntr) (hx0 : 0 ≤ x) (hx1 : x ≤ 1 / 10)
    (ho : 0 ≤ om) (hoU : om ≤ 2 * OM) (h1 : 0 ≤ t1) (h1U : t1 ≤ T1) (h2 : 0 ≤ t2) (h2U : t2 ≤ T2)
    (h3 : 0 ≤ t3) (h3U : t3 ≤ T3) : CrTot ntr 2 om t1 t2 t3 x ≤ CrHi ntr OM T1 T2 T3 := by
  obtain ⟨i1, I1⟩ := invk_le x hx0 hx1 1 (by norm_num)
  obtain ⟨i2, I2⟩ := invk_le x hx0 hx1 2 (by norm_num)
  obtain ⟨i3, I3⟩ := invk_le x hx0 hx1 3 (by norm_num)
  obtain ⟨i4, I4⟩ := invk_le x hx0 hx1 4 (by norm_num)
  simp only [prod_range_succ, prod_range_zero, lo] at I1 I2 I3 I4
  norm_num at I1 I2 I3 I4
  have hOM : 0 ≤ OM := ho.trans hoU
  have hT1 : 0 ≤ T1 := h1.trans h1U
  have hT2 : 0 ≤ T2 := h2.trans h2U
  have hT3 : 0 ≤ T3 := h3.trans h3U
  have hL : 0 ≤ (1 / 2 + 2 * x) * om := by positivity
  have hLU : (1 / 2 + 2 * x) * om ≤ (1 / 2 + 2 * (1 / 10)) * OM := by gcongr
  have s1 : 0 ≤ 2 - 5 * x + (1 / 2 + 2 * x) * om := by linarith
  have s2 : 0 ≤ 1 - 6 * x := by linarith
  have s3 : 0 < 1 - 2 * x := by linarith
  have s4 : 0 < 1 - x := by linarith
  have s5 : 0 ≤ 1 - 5 * x := by linarith
  have s6 : 0 ≤ 1 - 3 * x := by linarith
  simp only [CrTot, CrHi]
  gcongr
  all_goals first | assumption | positivity | linarith

/-- CrHi with 3 triples ≤ 22.608: false, `CrHi3_control`. -/
theorem wrong_CrHi3 : CrHi 3 (9555341 / 2500000) (4260711 / 1000000) (4260711 / 1000000 * (16801147 / 5000000))
    (4260711 / 1000000 * (16801147 / 5000000) * (18655071 / 5000000)) ≤ 22608 / 1000 := by
  norm_num [CrHi]

/-- CrHi with 6 triples ≤ 45.216: false, CrHi6 = 45.216264... -/
theorem wrong_CrHi6 : CrHi 6 (9555341 / 2500000) (4260711 / 1000000) (4260711 / 1000000 * (16801147 / 5000000))
    (4260711 / 1000000 * (16801147 / 5000000) * (18655071 / 5000000)) ≤ 45216 / 1000 := by
  norm_num [CrHi]

/-- The 3-triple bound for 6 triples: false at x = 1/10 (24.05). -/
theorem wrong_Cr_three (x : ℝ) (hx0 : 0 ≤ x) (hx1 : x ≤ 1 / 10) :
    CrTot 6 2 ω (t ω 1) (t ω 2) (t ω 3) x ≤ 22609 / 1000 := by
  obtain ⟨h1, h2, h3⟩ := t_le
  exact (CrTot_le _ _ _ _ _ _ _ _ _ _ (by norm_num) hx0 hx1 ω_pos.le ω_le (t_pos _ _).le h1 (t_pos _ _).le h2
    (t_pos _ _).le h3).trans CrHi3

/-- The 6-triple bound for 12 triples: false at x = 1/10 (48.11). -/
theorem wrong_Cr_six (x : ℝ) (hx0 : 0 ≤ x) (hx1 : x ≤ 1 / 10) :
    CrTot 12 2 ω (t ω 1) (t ω 2) (t ω 3) x ≤ 45217 / 1000 := by
  obtain ⟨h1, h2, h3⟩ := t_le
  exact (CrTot_le _ _ _ _ _ _ _ _ _ _ (by norm_num) hx0 hx1 ω_pos.le ω_le (t_pos _ _).le h1 (t_pos _ _).le h2
    (t_pos _ _).le h3).trans CrHi6

/-- The product with x^k: false at j = 2, k = 0 (2/5 vs 4/5). -/
theorem wrong_prod_inv_eq (j : ℝ) (hj : 0 < j) (k : ℕ) :
    ∏ q ∈ range (k + 1), (j - q + 1 / 2)⁻¹ = (1 / j) ^ k * invk (1 / j) k := by
  have e : ∀ q ∈ range (k + 1), (j - (q : ℝ) + 1 / 2)⁻¹ = (1 / j) / (1 - ((q : ℝ) - 1 / 2) * (1 / j)) :=
    fun q _ => inv_factor j q hj
  rw [prod_congr rfl e, prod_div_distrib, prod_const, card_range, invk,
    div_eq_mul_inv]

/-- The ratio with x^(k+2): false at w = 0, j = 2, k = 0 (2/5 vs 1/5). -/
theorem wrong_t_ratio_invk (w : ℝ) (j k : ℕ) (hj : 1 ≤ j) (hk : k ≤ j) :
    t w (j - k) / t w (j + 1) ≤ (1 / (j : ℝ)) ^ (k + 2) * invk (1 / (j : ℝ)) k := by
  rw [← prod_inv_eq _ (by exact_mod_cast hj) k]
  exact t_ratio' w j k hk

/-- The assembly without P_μ: false at s = ∅, Cr = 1, P = 2, ν = j = p = 1, r = 2. -/
theorem wrong_assembly {ι : Type*} (s : Finset ι) (C ρ : ι → ℂ) (S w : ι → ℝ) (d : ι → ℕ) (rj : ℂ)
    (nu j p Cr Pm : ℝ) (hnu : 0 < nu)
    (hC : ∀ i ∈ s, ‖C i‖ ≤ S i * |p| * nu ^ d i / j ^ 2)
    (hρ : ∀ i ∈ s, ‖ρ i‖ * nu ^ d i ≤ w i * nu)
    (hr : ‖rj‖ ≤ Cr * nu * Pm * |p| / j ^ 2) :
    ‖∑ i ∈ s, C i * ρ i + rj‖ ≤ ((∑ i ∈ s, S i * w i) + Cr) * |p| * nu / j ^ 2 := by
  have term : ∀ i ∈ s, ‖C i * ρ i‖ ≤ S i * w i * (|p| * nu / j ^ 2) := by
    intro i hi
    have hd : 0 < nu ^ d i := pow_pos hnu _
    have hCi : ‖C i‖ ≤ S i * |p| / j ^ 2 * nu ^ d i := by
      rw [show S i * |p| / j ^ 2 * nu ^ d i = S i * |p| * nu ^ d i / j ^ 2 by ring]; exact hC i hi
    have K0 : 0 ≤ S i * |p| / j ^ 2 := by nlinarith [norm_nonneg (C i)]
    rw [norm_mul]
    calc ‖C i‖ * ‖ρ i‖ ≤ S i * |p| / j ^ 2 * nu ^ d i * ‖ρ i‖ := by gcongr
      _ = S i * |p| / j ^ 2 * (‖ρ i‖ * nu ^ d i) := by ring
      _ ≤ S i * |p| / j ^ 2 * (w i * nu) := mul_le_mul_of_nonneg_left (hρ i hi) K0
      _ = S i * w i * (|p| * nu / j ^ 2) := by ring
  calc ‖∑ i ∈ s, C i * ρ i + rj‖ ≤ ∑ i ∈ s, ‖C i * ρ i‖ + ‖rj‖ :=
        (norm_add_le _ _).trans (by gcongr; exact norm_sum_le _ _)
    _ ≤ ∑ i ∈ s, S i * w i * (|p| * nu / j ^ 2) + Cr * nu * Pm * |p| / j ^ 2 := by
        gcongr with i hi; exact term i hi
    _ = ((∑ i ∈ s, S i * w i) + Cr * Pm) * |p| * nu / j ^ 2 := by rw [← sum_mul]; ring

/-- The tail sum over j₀: false at f = 1/j², Cν = 1, j₀ = 2, N = 8, `tail_sum_control`. -/
theorem wrong_tail_sum (f : ℕ → ℝ) (C nu : ℝ) (j0 N : ℕ) (hj0 : 2 ≤ j0) (hCnu : 0 ≤ C * nu)
    (hf : ∀ j, j0 ≤ j → f j ≤ C * nu / (j : ℝ) ^ 2) :
    ∑ j ∈ Ico j0 N, f j ≤ C * nu / (j0 : ℝ) := by
  have h2 : (2 : ℝ) ≤ j0 := by exact_mod_cast hj0
  rcases le_or_gt N j0 with h | h
  · rw [Ico_eq_empty_of_le h, sum_empty]; exact div_nonneg hCnu (by linarith)
  obtain ⟨n, rfl⟩ := Nat.exists_eq_add_of_le h.le
  calc ∑ j ∈ Ico j0 (j0 + n), f j ≤ ∑ j ∈ Ico j0 (j0 + n), C * nu * (1 / (j : ℝ) ^ 2) := by
        gcongr with j hj
        rw [mul_one_div]; exact hf j (mem_Ico.1 hj).1
    _ = C * nu * ∑ j ∈ Ico j0 (j0 + n), 1 / (j : ℝ) ^ 2 := by rw [mul_sum]
    _ ≤ C * nu * (1 / ((j0 : ℝ) - 1)) := by
        gcongr
        refine (sum_inv_sq_aux j0 hj0 n).trans ?_
        have : 0 < (j0 : ℝ) + n - 1 := by have : (0 : ℝ) ≤ n := n.cast_nonneg; linarith
        have := one_div_pos.2 this
        linarith
    _ = C * nu / ((j0 : ℝ) - 1) := by rw [mul_one_div]

/-- ν/(j₀ - 1) ≤ 1/2: false at ν = 5, `nu_div_j0_control`. -/
theorem wrong_nu_div_j0 (nu : ℕ) (h : 3 ≤ nu) : (nu : ℝ) / ((max (2 * nu) 10 : ℕ) - 1 : ℝ) ≤ 1 / 2 := by
  have h3 : (3 : ℝ) ≤ nu := by exact_mod_cast h
  rcases le_total (2 * nu) 10 with h10 | h10
  · rw [max_eq_right h10]
    have : (nu : ℝ) ≤ 5 := by have : (2 * nu : ℝ) ≤ 10 := by exact_mod_cast h10
                              linarith
    rw [div_le_iff₀ (by norm_num)]; push_cast; linarith
  · rw [max_eq_left h10, div_le_iff₀ (by push_cast; linarith)]; push_cast; linarith

/-- μ = ν - 2 with ρ^{ν-2} not divided by ν: false at ν = 100, j = 200, ρ₀ = 100, C₀ at its bound. -/
theorem wrong_tail_minus (nu j : ℕ) (p : ℝ) (hnu : 1 ≤ nu) (hj : 10 ≤ j) (C ρ : Fin 2 → ℂ) (rj : ℂ)
    (hC : ∀ i, ‖C i‖ ≤ ![56383 / 100000, 92291 / 100000] i * |p| * (nu : ℝ) ^ ![1, 2] i / (j : ℝ) ^ 2)
    (hρ : ∀ i, ‖ρ i‖ * (nu : ℝ) ^ ![0, 2] i ≤ ![1, Wsup] i * nu)
    (hr : ‖rj‖ ≤ CrTot 3 2 ω (t ω 1) (t ω 2) (t ω 3) (1 / j) * nu * 1 * |p| / (j : ℝ) ^ 2) :
    ‖∑ i, C i * ρ i + rj‖ ≤ 284492 / 10000 * |p| * nu / (j : ℝ) ^ 2 := by
  have hr' := Cr_at nu j p 1 3 (22609 / 1000) zero_le_one hj Cr_three rj hr
  refine (assembly univ C ρ _ _ _ rj nu j p _ 1 (by exact_mod_cast hnu) (fun i _ => hC i) (fun i _ => hρ i)
    hr').trans ?_
  gcongr
  simp [Fin.sum_univ_two, Wsup]
  norm_num

/-- μ = ν with ρ^{ν-2} not divided by ν: false at ν = 100, j = 200, ρ₀ = 100, C₀ at its bound. -/
theorem wrong_tail_zero (nu j : ℕ) (p : ℝ) (hnu : 1 ≤ nu) (hj : 10 ≤ j) (C ρ : Fin 3 → ℂ) (rj : ℂ)
    (hC : ∀ i, ‖C i‖ ≤ ![11028 / 10000, 10454 / 10000, 95300 / 100000] i * |p| * (nu : ℝ) ^ ![1, 2, 2] i /
      (j : ℝ) ^ 2)
    (hρ : ∀ i, ‖ρ i‖ * (nu : ℝ) ^ ![0, 2, 2] i ≤ ![1, Wsup, Wsup] i * nu)
    (hr : ‖rj‖ ≤ CrTot 6 2 ω (t ω 1) (t ω 2) (t ω 3) (1 / j) * nu * 1 * |p| / (j : ℝ) ^ 2) :
    ‖∑ i, C i * ρ i + rj‖ ≤ 568735 / 10000 * |p| * nu / (j : ℝ) ^ 2 := by
  have hr' := Cr_at nu j p 1 6 (45217 / 1000) zero_le_one hj Cr_six rj hr
  refine (assembly univ C ρ _ _ _ rj nu j p _ 1 (by exact_mod_cast hnu) (fun i _ => hC i) (fun i _ => hρ i)
    hr').trans ?_
  gcongr
  simp [Fin.sum_univ_three, Wsup]
  norm_num

/-- μ = ν + 2 with ρ^ν not divided by ν: false at ν = 100, j = 200, ρ₀ = Pν, C₀ at its bound. -/
theorem wrong_tail_plus (nu j : ℕ) (p : ℝ) (hnu : 1 ≤ nu) (hj : 10 ≤ j) (C ρ : Fin 2 → ℂ) (rj : ℂ)
    (hC : ∀ i, ‖C i‖ ≤ ![11776 / 10000, 26324 / 10000] i * |p| * (nu : ℝ) ^ ![1, 2] i / (j : ℝ) ^ 2)
    (hρ : ∀ i, ‖ρ i‖ * (nu : ℝ) ^ ![0, 2] i ≤ ![Psup, Wsup] i * nu)
    (hr : ‖rj‖ ≤ CrTot 3 2 ω (t ω 1) (t ω 2) (t ω 3) (1 / j) * nu * Psup * |p| / (j : ℝ) ^ 2) :
    ‖∑ i, C i * ρ i + rj‖ ≤ 4766110 * |p| * nu / (j : ℝ) ^ 2 := by
  have hr' := Cr_at nu j p Psup 3 (22609 / 1000) (by norm_num [Psup]) hj Cr_three rj hr
  refine (assembly univ C ρ _ _ _ rj nu j p _ Psup (by exact_mod_cast hnu) (fun i _ => hC i)
    (fun i _ => hρ i) hr').trans ?_
  gcongr
  simp [Fin.sum_univ_two, Wsup, Psup]
  norm_num

/-- The tail with 1/2: false at ν = 5, N = 1000, f = C|p|ν/j² (0.5208). -/
theorem wrong_tail_total (f : ℕ → ℝ) (C p : ℝ) (nu N : ℕ) (hnu : 3 ≤ nu) (hC : 0 ≤ C)
    (hf : ∀ j, max (2 * nu) 10 ≤ j → f j ≤ C * |p| * nu / (j : ℝ) ^ 2) :
    ∑ j ∈ Ico (max (2 * nu) 10) N, f j ≤ 1 / 2 * C * |p| := by
  have h10 : 10 ≤ max (2 * nu) 10 := le_max_right _ _
  have hj0 : (10 : ℝ) ≤ ((max (2 * nu) 10 : ℕ) : ℝ) := by exact_mod_cast h10
  refine (tail_sum f (C * |p|) nu _ N (by omega) (by positivity) hf).trans ?_
  have := nu_div_j0 nu hnu
  rw [mul_div_assoc]
  calc C * |p| * (nu / (((max (2 * nu) 10 : ℕ) : ℝ) - 1)) ≤ C * |p| * (3 / 5) := by gcongr
    _ = 3 / 5 * C * |p| := by ring

end

end Tail

section Head

open Finset

/-- L ≤ e^{0.735}: false (2.08757 > 2.08548). -/
theorem wrong_Lexp_le : (Lexp : ℝ) ≤ Real.exp (735 / 1000) := by
  refine le_trans ?_ (Real.sum_le_exp_of_nonneg (by norm_num) 20)
  norm_num [Lexp, Finset.sum_range_succ, Nat.factorial]

/-- The cover for even ν: false at ν = 4. -/
theorem wrong_mem_oddNu (nu : ℕ) (hodd : Even nu) (h3 : 3 ≤ nu) (h99 : nu ≤ 99) : nu ∈ oddNu := by
  obtain ⟨k, rfl⟩ := hodd
  exact List.mem_map.2 ⟨k - 1, List.mem_range.2 (by omega), by omega⟩

/-- The head test with beyond ≤ 2Λ: false at entries 0, Λ = 1, beyond = 2, ν = 101. -/
theorem wrong_head_le (l : List (ℕ × ℚ)) (Λ beyond : ℚ) (H : ℕ → ℝ) (hcov : l.map Prod.fst = oddNu)
    (hchk : headCheck Λ l = true) (hΛ : 0 ≤ Λ) (hb : beyond ≤ 2 * Λ) (hE : HeadEnclOK l beyond H) (nu : ℕ)
    (hodd : Odd nu) (h3 : 3 ≤ nu) : H nu ≤ Λ * Real.exp (736 / 1000 * nu) := by
  have hΛ' : (0 : ℝ) ≤ Λ := by exact_mod_cast hΛ
  rcases le_or_gt nu 99 with h99 | h99
  · obtain ⟨h, hm⟩ := entry_of_cover l hcov nu hodd h3 h99
    have hq : h ≤ Λ * Lexp ^ nu := of_decide_eq_true (List.all_eq_true.1 hchk _ hm)
    have hq' : (h : ℝ) ≤ Λ * (Lexp : ℝ) ^ nu := by exact_mod_cast hq
    calc H nu ≤ h := hE.1 _ hm
      _ ≤ Λ * (Lexp : ℝ) ^ nu := hq'
      _ ≤ Λ * Real.exp (736 / 1000 * nu) := by gcongr; exact Lpow_le nu
  · calc H nu ≤ beyond * Real.exp (736 / 1000 * nu) := hE.2 nu hodd (odd_ge_101 nu hodd h99)
      _ ≤ Λ * Real.exp (736 / 1000 * nu) := by gcongr

/-- The far test one power too high: false at entries 0, Λ = 1, beyond = 1 - L⁻⁹⁹, C = L³, ν = 101 (L·101/201 > 1). -/
theorem wrong_whole_le (l : List (ℕ × ℚ)) (Λ C beyond : ℚ) (H T : ℕ → ℝ) (hcov : l.map Prod.fst = oddNu)
    (hchk : wholeCheck Λ C l = true) (hΛ : 0 ≤ Λ) (hC : 0 ≤ C) (hb : beyond ≤ Λ)
    (hfar : C ≤ (Λ - beyond) * Lexp ^ 102) (hE : HeadEnclOK l beyond H)
    (hT : ∀ nu, 3 ≤ nu → T nu ≤ C * nu / (((max (2 * nu) 10 : ℕ) : ℝ) - 1)) (nu : ℕ) (hodd : Odd nu)
    (h3 : 3 ≤ nu) : H nu + T nu ≤ Λ * Real.exp (736 / 1000 * nu) := by
  have hΛ' : (0 : ℝ) ≤ Λ := by exact_mod_cast hΛ
  have hC' : (0 : ℝ) ≤ C := by exact_mod_cast hC
  have hT' := hT nu h3
  rcases le_or_gt nu 99 with h99 | h99
  · obtain ⟨h, hm⟩ := entry_of_cover l hcov nu hodd h3 h99
    have hq : h + C * nu / ((max (2 * nu) 10 : ℕ) - 1 : ℚ) ≤ Λ * Lexp ^ nu :=
      of_decide_eq_true (List.all_eq_true.1 hchk _ hm)
    have hq' : (h : ℝ) + C * nu / (((max (2 * nu) 10 : ℕ) : ℝ) - 1) ≤ Λ * (Lexp : ℝ) ^ nu := by
      have := (Rat.cast_le (K := ℝ)).2 hq
      push_cast at this ⊢
      exact this
    calc H nu + T nu ≤ h + C * nu / (((max (2 * nu) 10 : ℕ) : ℝ) - 1) := add_le_add (hE.1 _ hm) hT'
      _ ≤ Λ * (Lexp : ℝ) ^ nu := hq'
      _ ≤ Λ * Real.exp (736 / 1000 * nu) := by gcongr; exact Lpow_le nu
  · have h101 := odd_ge_101 nu hodd h99
    have hj0 : max (2 * nu) 10 = 2 * nu := max_eq_left (by omega)
    have hn : (101 : ℝ) ≤ nu := by exact_mod_cast h101
    have hTC : T nu ≤ C := by
      refine hT'.trans ?_
      rw [hj0, div_le_iff₀ (by push_cast; linarith)]
      push_cast
      nlinarith
    have hL1 : (1 : ℝ) ≤ Lexp := by norm_num [Lexp]
    have hfar' : (C : ℝ) ≤ (Λ - beyond) * Real.exp (736 / 1000 * nu) := by
      have h1 : (C : ℝ) ≤ (Λ - beyond) * (Lexp : ℝ) ^ 101 := by exact_mod_cast hfar
      have h2 : (0 : ℝ) ≤ Λ - beyond := by have : (beyond : ℝ) ≤ Λ := by exact_mod_cast hb
                                           linarith
      refine h1.trans (mul_le_mul_of_nonneg_left ?_ h2)
      exact (pow_le_pow_right₀ hL1 h101).trans (Lpow_le nu)
    have := hE.2 nu hodd h101
    nlinarith

/-- Head μ = ν - 2 at 0.011012: false at ν = 3 (ratio 1.00004). -/
theorem wrong_head_minus (H : ℕ → ℝ) (hE : HeadEnclOK headMinus beyondMinus H) (nu : ℕ) (hodd : Odd nu)
    (h3 : 3 ≤ nu) : H nu ≤ 11012 / 1000000 * Real.exp (736 / 1000 * nu) := by
  have := head_le headMinus (11013 / 1000000) _ H (by decide +kernel) (by decide +kernel) (by norm_num)
    (by norm_num [beyondMinus]) hE nu hodd h3
  push_cast at this
  exact this

/-- Head μ = ν at 0.058817: false at ν = 3 (ratio 1.000017). -/
theorem wrong_head_zero (H : ℕ → ℝ) (hE : HeadEnclOK headZero beyondZero H) (nu : ℕ) (hodd : Odd nu)
    (h3 : 3 ≤ nu) : H nu ≤ 58817 / 1000000 * Real.exp (736 / 1000 * nu) := by
  have := head_le headZero (58818 / 1000000) _ H (by decide +kernel) (by decide +kernel) (by norm_num)
    (by norm_num [beyondZero]) hE nu hodd h3
  push_cast at this
  exact this

/-- Head μ = ν + 2 at 3.3072: false at ν = 3 (ratio 1.000024). -/
theorem wrong_head_plus (H : ℕ → ℝ) (hE : HeadEnclOK headPlus beyondPlus H) (nu : ℕ) (hodd : Odd nu)
    (h3 : 3 ≤ nu) : H nu ≤ 33072 / 10000 * Real.exp (736 / 1000 * nu) := by
  have := head_le headPlus (33073 / 10000) _ H (by decide +kernel) (by decide +kernel) (by norm_num)
    (by norm_num [beyondPlus]) hE nu hodd h3
  push_cast at this
  exact this

/-- Whole μ = ν - 2 at 1.0533: false at ν = 3 (ratio 1.00009). -/
theorem wrong_whole_minus (H T : ℕ → ℝ) (hE : HeadEnclOK headMinus beyondMinus H)
    (hT : ∀ nu, 3 ≤ nu → T nu ≤ (284492 / 10000 : ℚ) * nu / (((max (2 * nu) 10 : ℕ) : ℝ) - 1)) (nu : ℕ)
    (hodd : Odd nu) (h3 : 3 ≤ nu) : H nu + T nu ≤ 10533 / 10000 * Real.exp (736 / 1000 * nu) := by
  have := whole_le headMinus (10534 / 10000) (284492 / 10000) _ H T (by decide +kernel) (by decide +kernel)
    (by norm_num) (by norm_num) (by norm_num [beyondMinus]) (by decide +kernel) hE hT nu hodd h3
  push_cast at this
  exact this

/-- Whole μ = ν at 2.1426: false at ν = 3 (ratio 1.00003). -/
theorem wrong_whole_zero (H T : ℕ → ℝ) (hE : HeadEnclOK headZero beyondZero H)
    (hT : ∀ nu, 3 ≤ nu → T nu ≤ (568735 / 10000 : ℚ) * nu / (((max (2 * nu) 10 : ℕ) : ℝ) - 1)) (nu : ℕ)
    (hodd : Odd nu) (h3 : 3 ≤ nu) : H nu + T nu ≤ 21426 / 10000 * Real.exp (736 / 1000 * nu) := by
  have := whole_le headZero (21427 / 10000) (568735 / 10000) _ H T (by decide +kernel) (by decide +kernel)
    (by norm_num) (by norm_num) (by norm_num [beyondZero]) (by decide +kernel) hE hT nu hodd h3
  push_cast at this
  exact this

/-- Whole μ = ν + 2 at 174630: false at ν = 3 (ratio 1.00002). -/
theorem wrong_whole_plus (H T : ℕ → ℝ) (hE : HeadEnclOK headPlus beyondPlus H)
    (hT : ∀ nu, 3 ≤ nu → T nu ≤ (4766110 : ℚ) * nu / (((max (2 * nu) 10 : ℕ) : ℝ) - 1)) (nu : ℕ)
    (hodd : Odd nu) (h3 : 3 ≤ nu) : H nu + T nu ≤ 174630 * Real.exp (736 / 1000 * nu) := by
  have := whole_le headPlus 174640 4766110 _ H T (by decide +kernel) (by decide +kernel)
    (by norm_num) (by norm_num) (by norm_num [beyondPlus]) (by decide +kernel) hE hT nu hodd h3
  push_cast at this
  exact this

end Head

end DSS.Route3
