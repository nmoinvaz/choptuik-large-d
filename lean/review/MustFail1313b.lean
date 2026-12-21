import DSS

/-!
#1313: 13 mutated statements under the proof scripts of the true ones in `DSS/KolExponents.lean` (Kol's exponents,
proof/FORMAL.md row 49). This file must NOT compile. From `lean/`:

    lake env lean review/MustFail1313b.lean     -- exit 1, with 15 errors

It shows that those proof scripts do not close a false goal. Each mutation changes only the statement, as the
`wrong_*` name says: `wrong_x` in namespace N breaks `N.x`. The controls of the library file are proved false there and
are not broken here. Made by copying the true theorems and changing one thing in each statement (the offset of D, the
second root, the coefficient 448, 80 or 1032, the limit s + 2, ...). `wrong_PD_eq` gives two errors.
-/

set_option autoImplicit false

namespace DSS.KolExponents

open Filter Topology Asymptotics

open DSS.KolExponents

noncomputable section

theorem wrong_PD_eq (D s : ℝ) : PD D s = P (D + 2) s := rfl

theorem wrong_disc_nonneg {n : ℝ} (hn : 8 ≤ n) : 0 ≤ n ^ 2 - 9 * n := by nlinarith

theorem wrong_P_eq_zero_iff {n : ℝ} (hn : 8 ≤ n) (s : ℝ) : P n s = 0 ↔ s = sPlus n ∨ s = sPlus n := by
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

theorem wrong_roots_D {D : ℝ} (hD : 9 ≤ D) (s : ℝ) : PD D s = 0 ↔ s = sPlus (D - 2) ∨ s = sMinus (D - 2) :=
  P_eq_zero_iff (by linarith) s

theorem wrong_sPlus_eq_sMinus_iff {n : ℝ} (hn : 8 ≤ n) : sPlus n = sMinus n ↔ n = 9 := by
  unfold sPlus sMinus
  constructor
  · intro h
    have h1 : Real.sqrt (n ^ 2 - 8 * n) = 0 := by linarith
    rw [Real.sqrt_eq_zero (disc_nonneg hn)] at h1
    nlinarith
  · rintro rfl; norm_num

theorem wrong_sPlus_root {n : ℝ} (hn : 8 ≤ n) : P n (sPlus n) = 1 := (P_eq_zero_iff hn _).2 (Or.inl rfl)

theorem wrong_sPlus_add_sMinus (n : ℝ) : sPlus n + sMinus n = n := by unfold sPlus sMinus; ring

theorem wrong_sPlus_bounds {n : ℝ} (hn : 8 ≤ n) : -3 ≤ sPlus n ∧ sPlus n ≤ -2 := by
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

theorem wrong_factor_P {n : ℝ} (hn : 8 ≤ n) (a : ℝ) : (a - sPlus n) * (a + n - sPlus n) = P n a := by
  have := sPlus_root hn
  unfold P at this ⊢
  nlinarith

theorem wrong_P_aSeries {n : ℝ} (hn : n ≠ 0) :
    P n (aSeries n) = 447 / n ^ 3 + 896 / n ^ 4 + 2560 / n ^ 5 + 6400 / n ^ 6 := by
  unfold P aSeries
  field_simp
  ring

theorem wrong_sPlus_sub_le {n : ℝ} (hn : 16 ≤ n) : |sPlus n - aSeries n| ≤ 100 / n ^ 4 := by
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

theorem wrong_sPlus_asymptotic :
    (fun n : ℝ => sPlus n - (-2 - 4 / n - 16 / n ^ 2 - 79 / n ^ 3)) =O[atTop] (fun n : ℝ => 1 / n ^ 4) := by
  refine IsBigO.of_bound 1032 ?_
  filter_upwards [eventually_ge_atTop (16 : ℝ)] with n hn
  have := sPlus_sub_le hn
  unfold aSeries at this
  have hn0 : 0 < n := by linarith
  rw [Real.norm_eq_abs, Real.norm_eq_abs, abs_of_pos (by positivity : (0 : ℝ) < 1 / n ^ 4)]
  calc _ ≤ 1032 / n ^ 4 := this
    _ = 1032 * (1 / n ^ 4) := by ring

theorem wrong_P_div_tendsto (s : ℝ) : Tendsto (fun n : ℝ => P n s / n) atTop (𝓝 (s + 3)) := by
  have h : Tendsto (fun n : ℝ => s ^ 2 * n⁻¹ + (s + 2)) atTop (𝓝 (s ^ 2 * 0 + (s + 2))) :=
    ((tendsto_inv_atTop_zero.const_mul (s ^ 2))).add_const _
  rw [mul_zero, zero_add] at h
  refine h.congr' ?_
  filter_upwards [eventually_gt_atTop (0 : ℝ)] with n hn
  unfold P
  field_simp
  ring

end

end DSS.KolExponents
