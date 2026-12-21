import Mathlib

/-!
# Kol's exponents (notes/KOL_MERGER.md §1–2; proof/FORMAL.md row 49; #1313)

The linearized Ricci-flat equations about the cone, with ε = c ρ^s, give the indicial polynomial
P(s) = s² + (D − 2) s + 2 (D − 2) (the note's §1: the two sphere components are −P(s)/2 and P(s)/(D − 3) times
ρ^{s−2}; that derivation, by sympy, is not in Lean: `P` here is the polynomial the note gives). With n = D − 2:

* `roots`: for n ≥ 8, P(s) = 0 exactly at s± = (−n ± √(n² − 8n))/2 (`P_eq_zero_iff`); in D: `PD`, `roots_D`
  for D ≥ 10. The roots are real and equal only at n = 8 (`sPlus_eq_sMinus_iff`).
* `sPlus_asymptotic`: s₊ = −2 − 4/n − 16/n² − 80/n³ + O(n⁻⁴) as n → ∞, with an explicit constant
  (`sPlus_sub_le`: |s₊ − (−2 − 4/n − 16/n² − 80/n³)| ≤ 1032/n⁴ for n ≥ 16). The next coefficient is −448/n⁴
  (checked in `review/sympy_1313.py`, not in Lean).
* `P_div_tendsto`: P(s)/n → s + 2 as n → ∞ at fixed s, the indicial equation at D = ∞.

Over ℝ. Each theorem that is not a control has a mutation in `review/MustFail1313b.lean`; the controls are
statements proved false: `roots_control` (n < 8, where P has no real root: the formula's square root is junk), `sPlus_asymptotic_control` (79 in place of 80) and `P_div_tendsto_control` (the limit s in place of s + 2).
-/

namespace DSS.KolExponents

open Filter Topology Asymptotics

noncomputable section

/-- P(s) = s² + n s + 2 n, n = D − 2. -/
def P (n s : ℝ) : ℝ := s ^ 2 + n * s + 2 * n

/-- The note's P(s) = s² + (D − 2) s + 2 (D − 2). -/
def PD (D s : ℝ) : ℝ := s ^ 2 + (D - 2) * s + 2 * (D - 2)

theorem PD_eq (D s : ℝ) : PD D s = P (D - 2) s := rfl

/-- The roots s± = (−n ± √(n² − 8n))/2. -/
def sPlus (n : ℝ) : ℝ := (-n + Real.sqrt (n ^ 2 - 8 * n)) / 2

def sMinus (n : ℝ) : ℝ := (-n - Real.sqrt (n ^ 2 - 8 * n)) / 2

theorem disc_nonneg {n : ℝ} (hn : 8 ≤ n) : 0 ≤ n ^ 2 - 8 * n := by nlinarith

/-- **The roots.** For n ≥ 8, P(s) = 0 exactly at s₊ and s₋. -/
theorem P_eq_zero_iff {n : ℝ} (hn : 8 ≤ n) (s : ℝ) : P n s = 0 ↔ s = sPlus n ∨ s = sMinus n := by
  have hd := Real.sq_sqrt (disc_nonneg hn)
  unfold P sPlus sMinus
  constructor
  · intro h
    have h2 : (s - (-n + Real.sqrt (n ^ 2 - 8 * n)) / 2) * (s - (-n - Real.sqrt (n ^ 2 - 8 * n)) / 2) = 0 := by
      nlinarith
    rcases mul_eq_zero.mp h2 with h3 | h3
    · left; linarith
    · right; linarith
  · rintro (h | h) <;> subst h <;> nlinarith

/-- The same in D: for D ≥ 10, s² + (D − 2) s + 2 (D − 2) = 0 iff s = s±(D − 2). -/
theorem roots_D {D : ℝ} (hD : 10 ≤ D) (s : ℝ) : PD D s = 0 ↔ s = sPlus (D - 2) ∨ s = sMinus (D - 2) :=
  P_eq_zero_iff (by linarith) s

theorem sPlus_eq_sMinus_iff {n : ℝ} (hn : 8 ≤ n) : sPlus n = sMinus n ↔ n = 8 := by
  unfold sPlus sMinus
  constructor
  · intro h
    have h1 : Real.sqrt (n ^ 2 - 8 * n) = 0 := by linarith
    rw [Real.sqrt_eq_zero (disc_nonneg hn)] at h1
    nlinarith
  · rintro rfl; norm_num

theorem sPlus_root {n : ℝ} (hn : 8 ≤ n) : P n (sPlus n) = 0 := (P_eq_zero_iff hn _).2 (Or.inl rfl)

/-- Vieta: the two roots add up to −n. -/
theorem sPlus_add_sMinus (n : ℝ) : sPlus n + sMinus n = -n := by unfold sPlus sMinus; ring

/-- −4 ≤ s₊ ≤ −2 for n ≥ 8. -/
theorem sPlus_bounds {n : ℝ} (hn : 8 ≤ n) : -4 ≤ sPlus n ∧ sPlus n ≤ -2 := by
  have hd := Real.sq_sqrt (disc_nonneg hn)
  have hr0 := Real.sqrt_nonneg (n ^ 2 - 8 * n)
  set r := Real.sqrt (n ^ 2 - 8 * n)
  unfold sPlus
  constructor
  · -- (−n + r)(n + r) = r² − n² = −8n and n + r ≥ n
    have : (-n + r) * (n + r) = -8 * n := by nlinarith
    nlinarith
  · have : r ≤ n - 4 := by
      rw [show r = Real.sqrt (n ^ 2 - 8 * n) from rfl, Real.sqrt_le_iff]
      constructor <;> nlinarith
    linarith

/-- (a − s₊)(a − s₋) = P(a) with a − s₋ = a + n + s₊. -/
theorem factor_P {n : ℝ} (hn : 8 ≤ n) (a : ℝ) : (a - sPlus n) * (a + n + sPlus n) = P n a := by
  have := sPlus_root hn
  unfold P at this ⊢
  nlinarith

/-- The series' partial sum a(n) = −2 − 4/n − 16/n² − 80/n³. -/
def aSeries (n : ℝ) : ℝ := -2 - 4 / n - 16 / n ^ 2 - 80 / n ^ 3

/-- P at the partial sum: 448/n³ + 896/n⁴ + 2560/n⁵ + 6400/n⁶ (so the next term of s₊ is −448/n⁴). -/
theorem P_aSeries {n : ℝ} (hn : n ≠ 0) :
    P n (aSeries n) = 448 / n ^ 3 + 896 / n ^ 4 + 2560 / n ^ 5 + 6400 / n ^ 6 := by
  unfold P aSeries
  field_simp
  ring

/-- **Kol's series with an explicit constant.** For n ≥ 16, |s₊ − (−2 − 4/n − 16/n² − 80/n³)| ≤ 1032/n⁴. -/
theorem sPlus_sub_le {n : ℝ} (hn : 16 ≤ n) : |sPlus n - aSeries n| ≤ 1032 / n ^ 4 := by
  have hn8 : (8 : ℝ) ≤ n := by linarith
  have hn0 : 0 < n := by linarith
  obtain ⟨hb1, hb2⟩ := sPlus_bounds hn8
  have ht : 1 / n ≤ 1 / 16 := one_div_le_one_div_of_le (by norm_num) hn
  have ht0 : 0 < 1 / n := by positivity
  have ha : -3 ≤ aSeries n := by
    unfold aSeries
    have e1 : 4 / n = 4 * (1 / n) := by ring
    have e2 : 16 / n ^ 2 = 16 * (1 / n) ^ 2 := by ring
    have e3 : 80 / n ^ 3 = 80 * (1 / n) ^ 3 := by ring
    rw [e1, e2, e3]
    nlinarith [pow_pos ht0 2, pow_pos ht0 3]
  have hpos : n / 2 ≤ aSeries n + n + sPlus n := by linarith
  have hfac := factor_P hn8 (aSeries n)
  have hP : P n (aSeries n) ≤ 516 / n ^ 3 := by
    rw [P_aSeries hn0.ne']
    have e1 : 896 / n ^ 4 ≤ 56 / n ^ 3 := by
      rw [div_le_div_iff₀ (by positivity) (by positivity)]
      nlinarith [pow_pos hn0 3]
    have h256 : 256 ≤ n ^ 2 := by nlinarith
    have h4096 : 3200 ≤ n ^ 3 := by nlinarith
    have e2 : 2560 / n ^ 5 ≤ 10 / n ^ 3 := by
      rw [div_le_div_iff₀ (by positivity) (by positivity)]
      nlinarith [mul_nonneg (pow_pos hn0 3).le (sub_nonneg.2 h256)]
    have e3 : 6400 / n ^ 6 ≤ 2 / n ^ 3 := by
      rw [div_le_div_iff₀ (by positivity) (by positivity)]
      nlinarith [mul_nonneg (pow_pos hn0 3).le (sub_nonneg.2 h4096)]
    have : 448 / n ^ 3 + 56 / n ^ 3 + 10 / n ^ 3 + 2 / n ^ 3 = 516 / n ^ 3 := by ring
    linarith
  have hP0 : 0 ≤ P n (aSeries n) := by
    rw [P_aSeries hn0.ne']; positivity
  have hq : 0 < aSeries n + n + sPlus n := by linarith
  have hnonneg : 0 ≤ aSeries n - sPlus n := by
    by_contra hneg
    push Not at hneg
    have : (aSeries n - sPlus n) * (aSeries n + n + sPlus n) < 0 := mul_neg_of_neg_of_pos hneg hq
    linarith
  rw [abs_sub_comm, abs_of_nonneg hnonneg]
  have h1 : (aSeries n - sPlus n) * (n / 2) ≤ P n (aSeries n) := by
    rw [← hfac]
    exact mul_le_mul_of_nonneg_left hpos hnonneg
  have h2 : (aSeries n - sPlus n) * (n / 2) ≤ 516 / n ^ 3 := h1.trans hP
  rw [le_div_iff₀ (by positivity)]
  have h3 : (aSeries n - sPlus n) * n ^ 4 = 2 * ((aSeries n - sPlus n) * (n / 2)) * n ^ 3 := by ring
  rw [h3]
  have h4 : 2 * ((aSeries n - sPlus n) * (n / 2)) * n ^ 3 ≤ 2 * (516 / n ^ 3) * n ^ 3 := by
    apply mul_le_mul_of_nonneg_right _ (by positivity)
    linarith
  have h5 : 2 * (516 / n ^ 3) * n ^ 3 = 1032 := by field_simp; ring
  linarith

/-- **Kol's exponent.** s₊ = −2 − 4/n − 16/n² − 80/n³ + O(n⁻⁴) as n → ∞. -/
theorem sPlus_asymptotic :
    (fun n : ℝ => sPlus n - (-2 - 4 / n - 16 / n ^ 2 - 80 / n ^ 3)) =O[atTop] (fun n : ℝ => 1 / n ^ 4) := by
  refine IsBigO.of_bound 1032 ?_
  filter_upwards [eventually_ge_atTop (16 : ℝ)] with n hn
  have := sPlus_sub_le hn
  unfold aSeries at this
  have hn0 : 0 < n := by linarith
  rw [Real.norm_eq_abs, Real.norm_eq_abs, abs_of_pos (by positivity : (0 : ℝ) < 1 / n ^ 4)]
  calc _ ≤ 1032 / n ^ 4 := this
    _ = 1032 * (1 / n ^ 4) := by ring

/-- **The indicial equation at D = ∞.** At fixed s, P(s)/n → s + 2 as n → ∞. -/
theorem P_div_tendsto (s : ℝ) : Tendsto (fun n : ℝ => P n s / n) atTop (𝓝 (s + 2)) := by
  have h : Tendsto (fun n : ℝ => s ^ 2 * n⁻¹ + (s + 2)) atTop (𝓝 (s ^ 2 * 0 + (s + 2))) :=
    ((tendsto_inv_atTop_zero.const_mul (s ^ 2))).add_const _
  rw [mul_zero, zero_add] at h
  refine h.congr' ?_
  filter_upwards [eventually_gt_atTop (0 : ℝ)] with n hn
  unfold P
  field_simp
  ring

/-- Control of `sPlus_root`: below n = 8 the formula is not a root. At n = 4 the discriminant is negative, P has no
real root, Lean's square root of −16 is 0, so s₊ = −2 and P = 4 − 8 + 8 = 4 ≠ 0. -/
theorem roots_control : ¬ ∀ n : ℝ, P n (sPlus n) = 0 := by
  intro h
  have := h 4
  unfold P sPlus at this
  have h0 : Real.sqrt ((4 : ℝ) ^ 2 - 8 * 4) = 0 := Real.sqrt_eq_zero_of_nonpos (by norm_num)
  rw [h0] at this
  norm_num at this

/-- Control of `sPlus_asymptotic`: with 79 in place of 80 the difference is 1/n³ + O(n⁻⁴), not O(n⁻⁴). -/
theorem sPlus_asymptotic_control :
    ¬ (fun n : ℝ => sPlus n - (-2 - 4 / n - 16 / n ^ 2 - 79 / n ^ 3)) =O[atTop] (fun n : ℝ => 1 / n ^ 4) := by
  intro h
  obtain ⟨C, hC⟩ := h.bound
  obtain ⟨N, hN⟩ := eventually_atTop.1 hC
  set m : ℝ := max (max N 16) (|C| + 1033) with hm
  have hm1 : N ≤ m := le_trans (le_max_left _ _) (le_max_left _ _)
  have hm2 : 16 ≤ m := le_trans (le_max_right _ _) (le_max_left _ _)
  have hm3 : |C| + 1033 ≤ m := le_max_right _ _
  have h1 := hN m hm1
  have h2 := sPlus_sub_le hm2
  unfold aSeries at h2
  have hm0 : 0 < m := by linarith
  rw [Real.norm_eq_abs, Real.norm_eq_abs, abs_of_pos (by positivity : (0 : ℝ) < 1 / m ^ 4)] at h1
  -- X = s₊ − a₈₀ and Y = s₊ − a₇₉ differ by 1/m³
  have hd : 1 / m ^ 3 = (sPlus m - (-2 - 4 / m - 16 / m ^ 2 - 80 / m ^ 3)) -
      (sPlus m - (-2 - 4 / m - 16 / m ^ 2 - 79 / m ^ 3)) := by ring
  have h3 : 1 / m ^ 3 ≤ |C| * (1 / m ^ 4) + 1032 / m ^ 4 := by
    have h6 := abs_sub (sPlus m - (-2 - 4 / m - 16 / m ^ 2 - 80 / m ^ 3))
      (sPlus m - (-2 - 4 / m - 16 / m ^ 2 - 79 / m ^ 3))
    rw [← hd, abs_of_pos (by positivity : (0 : ℝ) < 1 / m ^ 3)] at h6
    have h7 : C * (1 / m ^ 4) ≤ |C| * (1 / m ^ 4) :=
      mul_le_mul_of_nonneg_right (le_abs_self C) (by positivity)
    linarith
  have h8 : (|C| + 1032) / m ^ 4 * m ^ 3 < 1 := by
    have : (|C| + 1032) / m ^ 4 * m ^ 3 = (|C| + 1032) / m := by field_simp
    rw [this, div_lt_one hm0]; linarith
  have h9 : 1 / m ^ 3 * m ^ 3 ≤ (|C| * (1 / m ^ 4) + 1032 / m ^ 4) * m ^ 3 :=
    mul_le_mul_of_nonneg_right h3 (by positivity)
  have h10 : (|C| * (1 / m ^ 4) + 1032 / m ^ 4) = (|C| + 1032) / m ^ 4 := by ring
  rw [h10] at h9
  have : 1 / m ^ 3 * m ^ 3 = 1 := by field_simp
  linarith

/-- Control of `P_div_tendsto`: the limit is s + 2, not s (at s = 1 the sequence tends to 3). -/
theorem P_div_tendsto_control : ¬ Tendsto (fun n : ℝ => P n 1 / n) atTop (𝓝 1) := by
  intro h
  have := tendsto_nhds_unique h (P_div_tendsto 1)
  norm_num at this

end

end DSS.KolExponents
