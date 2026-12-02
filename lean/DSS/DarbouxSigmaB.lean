import DSS.DarbouxSigma
import DSS.Route3Tail

/-!
# σ₁'s remainder bound C₃ (proof/D_entire.md §6.3; FORMAL.md row 16, part B; #1135)

Part A (`DSS.DarbouxSigma`) proves the exact split ΔR_j/K = F(j) + ρ_j G(j) − r_j/T_{j+1} with the rest r_j (`rest`).
Here the rest is bounded: |r_j/T_{j+1}| ≤ B(1/j)/j³ for j ≥ 10 and ω² ≤ 20, with B (`Bx`) the rational function
of x = 1/j that `exact_sigma.remainder_sup` evaluates in arb. At ω∞ = 2π/1.64389375 (`DSS.Route3.ω`,
exact_sigma.py's wf = 1), B ≤ 110.3 on x ∈ [0, 1/800], so sup_{j≥800} j³|r_j/T_{j+1}| ≤ C₃ = 110.3 (`C3`), and
Σ_{j≥J} |r_j/T_{j+1}| ≤ C₃/(2(J−1)²) for J ≥ 800 (`rest_tsum`).

Not proved here: the bound at other ω, as a function of ω (the factor-wise constants `T10`–`T30` are ω∞'s).
-/

namespace DSS.DarbouxSigmaB

open Complex Finset DSS.Route3Cancel DSS.DarbouxSigma

noncomputable section

/-! ## Norms of the order-1 sequences -/

theorem t_zero (w : ℝ) : t w 0 = 1 := by simp [t, T_zero]

theorem t_nonneg (w : ℝ) (l : ℕ) : 0 ≤ t w l := (t_pos w l).le

theorem norm_d1p (w : ℝ) (l : ℕ) : ‖d1 w 1 l‖ = t w l := by
  simp [d1, dz, t]

theorem norm_d1m (w : ℝ) (l : ℕ) : ‖d1 w (-1) l‖ = t w l := by
  simp [d1, dz, t, T_conj]

theorem norm_lin (l : ℕ) (lam w : ℝ) (hl : |lam| = 1) :
    ‖(2 * (l : ℂ) + 1 + I * lam * w)‖ ≤ 2 * l + 1 + |w| := by
  refine (norm_add_le _ _).trans (le_of_eq ?_)
  have e : (2 * (l : ℂ) + 1) = ((2 * l + 1 : ℕ) : ℂ) := by push_cast; ring
  rw [e, Complex.norm_natCast]
  simp [hl]

theorem norm_s1p (w : ℝ) (l : ℕ) : ‖s1 w 1 l‖ ≤ (2 * l + 1 + |w|) * t w l := by
  rw [s1, norm_mul, norm_d1p]
  exact mul_le_mul_of_nonneg_right (norm_lin l 1 w (by simp)) (t_nonneg w l)

theorem norm_s1m (w : ℝ) (l : ℕ) : ‖s1 w (-1) l‖ ≤ (2 * l + 1 + |w|) * t w l := by
  rw [s1, norm_mul, norm_d1m]
  exact mul_le_mul_of_nonneg_right (norm_lin l (-1) w (by simp)) (t_nonneg w l)

/-- |c_j| ≤ 1/2 + |ω|x/(4(1 + x)), x = 1/j (`remainder_sup`'s (2 + 2x + |ω|x)/(4(1 + x))). -/
theorem norm_cj_le (w : ℝ) {j : ℕ} (hj : 1 ≤ j) :
    ‖cj w 1 (j : ℂ)‖ ≤ 1 / 2 + |w| * (1 / (j : ℝ)) / (4 * (1 + 1 / (j : ℝ))) := by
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

/-! ## The lapse sum and the g bounds -/

/-- t_l t_{n−l} ≤ t_k t_{n−k} for 1 ≤ k ≤ l and l + k ≤ n (ω² ≤ 20), from `t_prod_anti`. -/
theorem t_prod_le_k (w : ℝ) (hw : w ^ 2 ≤ 20) {k l n : ℕ} (hk : 1 ≤ k) (hkl : k ≤ l) (hln : l + k ≤ n) :
    t w l * t w (n - l) ≤ t w k * t w (n - k) := by
  rcases le_or_gt (2 * l) n with h | h
  · exact t_prod_anti w hw hk hkl h
  · have := t_prod_anti w hw (l := k) (l' := n - l) (n := n) hk (by omega) (by omega)
    rwa [show n - (n - l) = l by omega, mul_comm (t w (n - l))] at this

/-- **The lapse sum:** Σ_{i≤n} t_i t_{n−i} ≤ (2 + t₁) t_n (ω² ≤ 20): the two ends give 2t_n, the n − 1 interior
terms are at most t₁t_{n−1} each, and (n − 1)t_{n−1} ≤ t_n since r_{n−1} ≥ n − 1/2. -/
theorem lapse (w : ℝ) (hw : w ^ 2 ≤ 20) (n : ℕ) :
    ∑ i ∈ range (n + 1), t w i * t w (n - i) ≤ (2 + t w 1) * t w n := by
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

/-- γ = 3(2 + t₁)/8: |g^{[0]}_i| + |g^{[2]}_i| ≤ γ t_{i−1}/i (n₀ = 2, n₂ = 1). -/
def gam (t1 : ℝ) : ℝ := 3 * (2 + t1) / 8

theorem norm_8 (n : ℕ) : ‖(8 * ((n + 1 : ℕ) : ℂ))‖ = 8 * ((n : ℝ) + 1) := by
  have e : (8 * ((n + 1 : ℕ) : ℂ)) = ((8 * (n + 1) : ℕ) : ℂ) := by push_cast; ring
  rw [e, Complex.norm_natCast]; push_cast; ring

/-- |g^{[0]}_{n+1}| ≤ 2(2 + t₁)t_n/(8(n + 1)). -/
theorem norm_g0_le (w : ℝ) (hw : w ^ 2 ≤ 20) (n : ℕ) :
    ‖g0 w (n + 1)‖ ≤ 2 * ((2 + t w 1) * t w n) / (8 * ((n : ℝ) + 1)) := by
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

/-- |g^{[2]}_{n+1}| ≤ (2 + t₁)t_n/(8(n + 1)). -/
theorem norm_g2_le (w : ℝ) (hw : w ^ 2 ≤ 20) (n : ℕ) :
    ‖g2 w (n + 1)‖ ≤ (2 + t w 1) * t w n / (8 * ((n : ℝ) + 1)) := by
  rw [g2, norm_div, norm_8]
  gcongr
  calc ‖∑ i ∈ range (n + 1), d1 w 1 i * d1 w 1 (n + 1 - 1 - i)‖
      ≤ ∑ i ∈ range (n + 1), ‖d1 w 1 i * d1 w 1 (n + 1 - 1 - i)‖ := norm_sum_le _ _
    _ = ∑ i ∈ range (n + 1), t w i * t w (n - i) := by
        refine sum_congr rfl fun i _ => ?_
        rw [norm_mul, norm_d1p, norm_d1p, Nat.add_sub_cancel]
    _ ≤ (2 + t w 1) * t w n := lapse w hw n

/-- **The g bound** of §6.3: |g^{[0]}_i| + |g^{[2]}_i| ≤ γ t_{i−1}/i for i ≥ 1. -/
theorem norm_g_le (w : ℝ) (hw : w ^ 2 ≤ 20) {i : ℕ} (hi : 1 ≤ i) :
    ‖g0 w i‖ + ‖g2 w i‖ ≤ gam (t w 1) * t w (i - 1) / i := by
  obtain ⟨n, rfl⟩ : ∃ n, i = n + 1 := ⟨i - 1, by omega⟩
  have h0 := norm_g0_le w hw n
  have h2 := norm_g2_le w hw n
  rw [Nat.add_sub_cancel]
  push_cast
  have e : gam (t w 1) * t w n / ((n : ℝ) + 1)
      = 2 * ((2 + t w 1) * t w n) / (8 * ((n : ℝ) + 1)) + (2 + t w 1) * t w n / (8 * ((n : ℝ) + 1)) := by
    rw [gam]; field_simp; ring
  rw [e]; linarith

/-- A term of 𝒮^s: |g^{[0]}_i s̃¹_l[+] + g^{[2]}_i s̃¹_l[−]| ≤ γ t_{i−1}/i (2l + 1 + |ω|) t_l. -/
theorem ss_term (w : ℝ) (hw : w ^ 2 ≤ 20) {i : ℕ} (hi : 1 ≤ i) (l : ℕ) :
    ‖g0 w i * s1 w 1 l + g2 w i * s1 w (-1) l‖
      ≤ gam (t w 1) * t w (i - 1) / i * ((2 * l + 1 + |w|) * t w l) := by
  have hs : 0 ≤ (2 * (l : ℝ) + 1 + |w|) * t w l := mul_nonneg (by positivity) (t_nonneg w l)
  calc ‖g0 w i * s1 w 1 l + g2 w i * s1 w (-1) l‖ ≤ ‖g0 w i‖ * ‖s1 w 1 l‖ + ‖g2 w i‖ * ‖s1 w (-1) l‖ := by
        refine (norm_add_le _ _).trans (le_of_eq ?_); rw [norm_mul, norm_mul]
    _ ≤ ‖g0 w i‖ * ((2 * l + 1 + |w|) * t w l) + ‖g2 w i‖ * ((2 * l + 1 + |w|) * t w l) :=
        add_le_add (mul_le_mul_of_nonneg_left (norm_s1p w l) (norm_nonneg _))
          (mul_le_mul_of_nonneg_left (norm_s1m w l) (norm_nonneg _))
    _ = (‖g0 w i‖ + ‖g2 w i‖) * ((2 * l + 1 + |w|) * t w l) := by ring
    _ ≤ _ := mul_le_mul_of_nonneg_right (norm_g_le w hw hi) hs

/-- A term of 𝒮^d: |g^{[0]}_i d̃¹_l[+] + g^{[2]}_i d̃¹_l[−]| ≤ γ t_{i−1}/i t_l. -/
theorem sd_term (w : ℝ) (hw : w ^ 2 ≤ 20) {i : ℕ} (hi : 1 ≤ i) (l : ℕ) :
    ‖g0 w i * d1 w 1 l + g2 w i * d1 w (-1) l‖ ≤ gam (t w 1) * t w (i - 1) / i * t w l := by
  calc ‖g0 w i * d1 w 1 l + g2 w i * d1 w (-1) l‖ ≤ ‖g0 w i‖ * t w l + ‖g2 w i‖ * t w l := by
        refine (norm_add_le _ _).trans (le_of_eq ?_); rw [norm_mul, norm_mul, norm_d1p, norm_d1m]
    _ = (‖g0 w i‖ + ‖g2 w i‖) * t w l := by ring
    _ ≤ _ := mul_le_mul_of_nonneg_right (norm_g_le w hw hi) (t_nonneg w l)

/-! ## The ratio bound in x = 1/j -/

theorem T_eq (w lam : ℝ) (l : ℕ) : T w lam l = DSS.Route3.T w lam l := by
  induction l with
  | zero => simp [T_zero, DSS.Route3.T]
  | succ l ih =>
    rw [T_succ, ih, DSS.Route3.T, DSS.Route3.T, prod_range_succ]
    congr 1
    simp only [A, DSS.Route3.a, al, be, DSS.Route3.alpha, DSS.Route3.beta]
    ring

/-- `DarbouxSigma.t` is Route3Tail's t. -/
theorem t_eq (w : ℝ) (l : ℕ) : t w l = DSS.Route3.t w l := by
  rw [DSS.Route3.t_eq_norm_T, t, T_eq]

/-- t_{j−k} ≤ t_{j+1} x^{k+1} inv(k), x = 1/j (Route3Tail's `t_ratio_invk`). -/
theorem t_le_ratio (w : ℝ) {j k : ℕ} (hj : 1 ≤ j) (hk : k ≤ j) :
    t w (j - k) ≤ t w (j + 1) * ((1 / (j : ℝ)) ^ (k + 1) * DSS.Route3.invk (1 / (j : ℝ)) k) := by
  have h := DSS.Route3.t_ratio_invk w j k hj hk
  rw [← t_eq, ← t_eq, div_le_iff₀ (t_pos w _)] at h
  linarith

/-! ## The three parts of r_j -/

local notation "iv" => DSS.Route3.invk

theorem gam_pos (w : ℝ) : 0 < gam (t w 1) := by unfold gam; linarith [t_pos w 1]

theorem iv_pos {x : ℝ} (hx0 : 0 ≤ x) (hx1 : x ≤ 1 / 10) (k : ℕ) (hk : k ≤ 10) : 0 < iv x k :=
  (DSS.Route3.invk_le x hx0 hx1 k hk).1

/-- `ss_term` with t_{i−1} ≤ B₁ and t_l ≤ B₂. -/
theorem ss_piece (w : ℝ) (hw : w ^ 2 ≤ 20) {i l : ℕ} (hi : 1 ≤ i) {B1 B2 : ℝ} (h1 : t w (i - 1) ≤ B1)
    (h2 : t w l ≤ B2) :
    ‖g0 w i * s1 w 1 l + g2 w i * s1 w (-1) l‖ ≤ gam (t w 1) * B1 / i * ((2 * l + 1 + |w|) * B2) := by
  refine (ss_term w hw hi l).trans ?_
  have hg := gam_pos w
  have hB1 : 0 ≤ B1 := (t_pos w _).le.trans h1
  have ht := t_pos w l
  gcongr

/-- `sd_term` with t_{i−1} ≤ B₁ and t_l ≤ B₂. -/
theorem sd_piece (w : ℝ) (hw : w ^ 2 ≤ 20) {i l : ℕ} (hi : 1 ≤ i) {B1 B2 : ℝ} (h1 : t w (i - 1) ≤ B1)
    (h2 : t w l ≤ B2) :
    ‖g0 w i * d1 w 1 l + g2 w i * d1 w (-1) l‖ ≤ gam (t w 1) * B1 / i * B2 := by
  refine (sd_term w hw hi l).trans ?_
  have hg := gam_pos w
  have hB1 : 0 ≤ B1 := (t_pos w _).le.trans h1
  have ht := t_pos w l
  gcongr

/-- `remainder_sup`'s 𝒮^s bracket (without c_j): i = 3, 4 ≤ i ≤ j − 3, i = j − 2, j − 1, j. -/
def PA (om t1 t2 t3 x : ℝ) : ℝ :=
  gam t1 / 3 * t2 * (2 - 5 * x + om * x) * iv x 3 + gam t1 / 4 * (2 + om * x) * (1 - 6 * x) * t3 * iv x 4
    + gam t1 * (5 + om) * t2 * (x * x / (1 - 2 * x)) * iv x 3 + gam t1 * (3 + om) * t1 * (x / (1 - x)) * iv x 2
    + gam t1 * (1 + om) * iv x 1

/-- `remainder_sup`'s 𝒮^d bracket: i = 3, 4 ≤ i ≤ j − 2, i = j − 1, j. -/
def PB (t1 t2 t3 x : ℝ) : ℝ :=
  gam t1 / 3 * t2 * iv x 2 + gam t1 / 4 * t3 * (1 - 5 * x) * iv x 3 + gam t1 * t2 * (x / (1 - x)) * iv x 2
    + gam t1 * t1 * iv x 1

/-- `remainder_sup`'s interior of g_{j+1}: l = 1, j − 1 and 2 ≤ l ≤ j − 2. -/
def PC (t1 t2 x : ℝ) : ℝ := 3 / 8 / (1 + x) * (2 * t1 * iv x 1 + (1 - 3 * x) * t2 * iv x 2)

/-- |c_j| ≤ 1/2 + |ω|x/(4(1 + x)) = (2 + 2x + |ω|x)/(4(1 + x)). -/
def cjx (om x : ℝ) : ℝ := 1 / 2 + om * x / (4 * (1 + x))

/-- **B(x)**, `remainder_sup`'s bound on j³|r_j/T_{j+1}| at x = 1/j. -/
def Bx (om t1 t2 t3 x : ℝ) : ℝ := PA om t1 t2 t3 x * cjx om x + PB t1 t2 t3 x + PC t1 t2 x

theorem SsR_le (w : ℝ) (hw : w ^ 2 ≤ 20) {j : ℕ} (hj : 10 ≤ j) :
    ‖∑ i ∈ Icc 3 j, (g0 w i * s1 w 1 (j - i) + g2 w i * s1 w (-1) (j - i))‖
      ≤ t w (j + 1) * ((1 / (j : ℝ)) ^ 3 * PA |w| (t w 1) (t w 2) (t w 3) (1 / j)) := by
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

theorem SdR_le (w : ℝ) (hw : w ^ 2 ≤ 20) {j : ℕ} (hj : 10 ≤ j) :
    ‖∑ i ∈ Icc 3 j, (g0 w i * d1 w 1 (j + 1 - i) + g2 w i * d1 w (-1) (j + 1 - i))‖
      ≤ t w (j + 1) * ((1 / (j : ℝ)) ^ 3 * PB (t w 1) (t w 2) (t w 3) (1 / j)) := by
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

theorem norm_8' (j : ℕ) : ‖(8 * ((j : ℂ) + 1))‖ = 8 * ((j : ℝ) + 1) := by
  rw [show (j : ℂ) + 1 = ((j + 1 : ℕ) : ℂ) by push_cast; ring]; exact norm_8 j

/-- The interior 0 < l < j of g_{j+1}'s convolution: ≤ 3/(8(j + 1)) Σ t_l t_{j−l}, with the ends l = 1, j − 1
and 2 ≤ l ≤ j − 2 bounded by t₂ t_{j−2}. -/
theorem C_le (w : ℝ) (hw : w ^ 2 ≤ 20) {j : ℕ} (hj : 10 ≤ j) :
    ‖(∑ l ∈ Ioo 0 j, (d1 w 1 l * d1 w (-1) (j - l) + d1 w (-1) l * d1 w 1 (j - l))) / (8 * (j + 1)) * d1 w 1 0
      + (∑ l ∈ Ioo 0 j, d1 w 1 l * d1 w 1 (j - l)) / (8 * (j + 1)) * d1 w (-1) 0‖
      ≤ t w (j + 1) * ((1 / (j : ℝ)) ^ 3 * PC (t w 1) (t w 2) (1 / j)) := by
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

/-- **‖r_j/T_{j+1}‖ ≤ B(1/j)/j³** for j ≥ 10 (remainder_sup's bound). -/
theorem rest_le (w : ℝ) (hw : w ^ 2 ≤ 20) {j : ℕ} (hj : 10 ≤ j) :
    ‖rest w j / T w 1 (j + 1)‖ ≤ (1 / (j : ℝ)) ^ 3 * Bx |w| (t w 1) (t w 2) (t w 3) (1 / j) := by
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

/-! ## The constant C₃ at ω∞ -/

/-- Factor q's lower end on [0, X]: 1 at q = 0, 1 − (q − ½)X above. -/
def loX (X : ℝ) (q : ℕ) : ℝ := if q = 0 then 1 else 1 - ((q : ℝ) - 1 / 2) * X

/-- The upper end of inv(k) on [0, X]. -/
def IX (X : ℝ) (k : ℕ) : ℝ := (∏ q ∈ range (k + 1), loX X q)⁻¹

theorem invk_le' {x X : ℝ} (hx0 : 0 ≤ x) (hxX : x ≤ X) (hX : X ≤ 1 / 10) (k : ℕ) (hk : k ≤ 10) :
    iv x k ≤ IX X k := by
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

/-- B's factor-wise upper end on x ∈ [0, X]: each increasing piece at X, each decreasing piece at 0, inv(k) at
`IX X k`, and ω, t₁, t₂, t₃ at upper bounds. -/
def BHi (OM T1 T2 T3 X : ℝ) : ℝ :=
  (gam T1 / 3 * T2 * (2 - 5 * 0 + OM * X) * IX X 3 + gam T1 / 4 * (2 + OM * X) * (1 - 6 * 0) * T3 * IX X 4
      + gam T1 * (5 + OM) * T2 * (X * X / (1 - 2 * X)) * IX X 3 + gam T1 * (3 + OM) * T1 * (X / (1 - X)) * IX X 2
      + gam T1 * (1 + OM) * IX X 1) * (1 / 2 + OM * X / (4 * (1 + 0)))
    + (gam T1 / 3 * T2 * IX X 2 + gam T1 / 4 * T3 * (1 - 5 * 0) * IX X 3 + gam T1 * T2 * (X / (1 - X)) * IX X 2
      + gam T1 * T1 * IX X 1)
    + 3 / 8 / (1 + 0) * (2 * T1 * IX X 1 + (1 - 3 * 0) * T2 * IX X 2)

theorem Bx_le_BHi {om t1 t2 t3 x OM T1 T2 T3 X : ℝ} (hom : 0 ≤ om) (hOM : om ≤ OM) (h1 : 0 ≤ t1)
    (hT1 : t1 ≤ T1) (h2 : 0 ≤ t2) (hT2 : t2 ≤ T2) (h3 : 0 ≤ t3) (hT3 : t3 ≤ T3) (hx0 : 0 ≤ x) (hxX : x ≤ X)
    (hX : X ≤ 1 / 10) : Bx om t1 t2 t3 x ≤ BHi OM T1 T2 T3 X := by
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

/-- The upper bounds of ω∞, t₁, t₂, t₃ (Route3Tail's `ω_le`, `t_le`). -/
abbrev OM0 : ℝ := 9555341 / 2500000
abbrev T10 : ℝ := 4260711 / 1000000
abbrev T20 : ℝ := 4260711 / 1000000 * (16801147 / 5000000)
abbrev T30 : ℝ := 4260711 / 1000000 * (16801147 / 5000000) * (18655071 / 5000000)

/-- B's upper end at X = 1/800: 110.2554... ≤ 110.3. -/
theorem BHi_800 : BHi OM0 T10 T20 T30 (1 / 800) ≤ 1103 / 10 := by
  norm_num [BHi, IX, loX, gam, prod_range_succ]

/-- **C₃ = 110.3**: j³‖r_j/T_{j+1}‖ ≤ 110.3 for j ≥ 800 at ω = ω∞ (D_entire.md §6.3). -/
theorem C3 {j : ℕ} (hj : 800 ≤ j) :
    ‖rest DSS.Route3.ω j / T DSS.Route3.ω 1 (j + 1)‖ ≤ 1103 / 10 / (j : ℝ) ^ 3 := by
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

theorem inv_cube_le {j : ℕ} (hj : 2 ≤ j) :
    1 / (j : ℝ) ^ 3 ≤ 1 / (2 * ((j : ℝ) - 1) ^ 2) - 1 / (2 * (j : ℝ) ^ 2) := by
  have hJ : (2 : ℝ) ≤ j := by exact_mod_cast hj
  have hj1 : 0 < (j : ℝ) - 1 := by linarith
  have hj0 : 0 < (j : ℝ) := by linarith
  rw [div_sub_div _ _ (by positivity) (by positivity), div_le_div_iff₀ (by positivity) (by positivity)]
  nlinarith [mul_nonneg (mul_nonneg hj0.le hj0.le) (by linarith : (0 : ℝ) ≤ 3 * j - 2)]

/-- Σ_{J ≤ j < N} 1/j³ ≤ 1/(2(J − 1)²) by telescoping. -/
theorem sum_inv_cube {J : ℕ} (hJ : 2 ≤ J) (N : ℕ) :
    ∑ j ∈ Ico J N, 1 / (j : ℝ) ^ 3 ≤ 1 / (2 * ((J : ℝ) - 1) ^ 2) := by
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

/-- **Σ_{J ≤ j < N} ‖r_j/T_{j+1}‖ ≤ C₃/(2(J − 1)²)** for J ≥ 800 at ω = ω∞ (D_entire.md §6.3). -/
theorem rest_sum {J : ℕ} (hJ : 800 ≤ J) (N : ℕ) :
    ∑ j ∈ Ico J N, ‖rest DSS.Route3.ω j / T DSS.Route3.ω 1 (j + 1)‖
      ≤ 1103 / 10 / (2 * ((J : ℝ) - 1) ^ 2) := by
  calc _ ≤ ∑ j ∈ Ico J N, 1103 / 10 * (1 / (j : ℝ) ^ 3) := sum_le_sum fun j hj => by
          rw [mem_Ico] at hj; rw [← div_eq_mul_one_div]; exact C3 (by omega)
    _ = 1103 / 10 * ∑ j ∈ Ico J N, 1 / (j : ℝ) ^ 3 := by rw [mul_sum]
    _ ≤ 1103 / 10 * (1 / (2 * ((J : ℝ) - 1) ^ 2)) := by gcongr; exact sum_inv_cube (by omega) N
    _ = _ := by ring

/-- The tail series: Σ_{j ≥ J} ‖r_j/T_{j+1}‖ converges and is at most C₃/(2(J − 1)²), J ≥ 800, ω = ω∞. -/
theorem rest_tsum {J : ℕ} (hJ : 800 ≤ J) :
    Summable (fun n : ℕ => ‖rest DSS.Route3.ω (J + n) / T DSS.Route3.ω 1 (J + n + 1)‖) ∧
      ∑' n : ℕ, ‖rest DSS.Route3.ω (J + n) / T DSS.Route3.ω 1 (J + n + 1)‖
        ≤ 1103 / 10 / (2 * ((J : ℝ) - 1) ^ 2) := by
  have h : ∀ n, ∑ i ∈ range n, ‖rest DSS.Route3.ω (J + i) / T DSS.Route3.ω 1 (J + i + 1)‖
      ≤ 1103 / 10 / (2 * ((J : ℝ) - 1) ^ 2) := by
    intro n
    have := rest_sum hJ (J + n)
    rwa [sum_Ico_eq_sum_range, show J + n - J = n by omega] at this
  exact ⟨summable_of_sum_range_le (fun _ => norm_nonneg _) h,
    Real.tsum_le_of_sum_range_le (fun _ => norm_nonneg _) h⟩

/-! ## Controls: statements proved false -/

theorem t_one_zero : t 0 1 = 1 / 2 := by
  simp [t, T_succ, T_zero, A, al, be]

/-- The lapse factor 2 + t₁ cannot be lowered to 1 + t₁ (w = 0, n = 1: 2t₁ = 1 > 3/4). -/
theorem control_lapse :
    ¬ ∀ w : ℝ, w ^ 2 ≤ 20 → ∀ n, ∑ i ∈ range (n + 1), t w i * t w (n - i) ≤ (1 + t w 1) * t w n := by
  intro h
  have h1 := h 0 (by norm_num) 1
  simp only [sum_range_succ, sum_range_zero] at h1
  norm_num [t_zero, t_one_zero] at h1

/-- 110.2 is not a bound of B's upper end at X = 1/800. -/
theorem control_BHi_1102 : ¬ BHi OM0 T10 T20 T30 (1 / 800) ≤ 1102 / 10 := by
  norm_num [BHi, IX, loX, gam, prod_range_succ]

/-- The upper end at X = 1/400 (J = 400) exceeds 110.3. -/
theorem control_BHi_400 : ¬ BHi OM0 T10 T20 T30 (1 / 400) ≤ 1103 / 10 := by
  norm_num [BHi, IX, loX, gam, prod_range_succ]

/-- The tail bound needs the 2(J − 1)² of the telescope: 1/8 = 1/(2J²) at J = 2 fails. -/
theorem control_tail : ¬ ∀ N : ℕ, ∑ j ∈ Ico 2 N, 1 / (j : ℝ) ^ 3 ≤ 1 / 8 := by
  intro h
  have h4 := h 4
  simp [sum_Ico_succ_top] at h4
  norm_num at h4

end

end DSS.DarbouxSigmaB
