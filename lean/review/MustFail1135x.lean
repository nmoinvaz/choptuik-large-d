import DSS

/-!
#1135: 17 mutated statements under the proof scripts of the true ones in `DSS/DarbouxSigmaBw.lean` (row 16 part B of
proof/FORMAL.md, proof/D_entire.md §6.3 and §6.5: C₃ at 0.99, 1 and 1.01 ω∞; the controls are not copied). This file
must NOT compile. From `lean/`:

    lake env lean review/MustFail1135x.lean      -- exit 1, with 17 errors (a script can fail at several steps)

It shows that those proof scripts do not close a false goal. Each mutated statement is false at the point its
docstring names. Made by the scratch script `mkmustfail1135x.py`, which copies each true theorem and
changes only its statement.
-/

namespace DSS.DarbouxSigmaBw

open Finset DSS.DarbouxSigma DSS.DarbouxSigmaB

noncomputable section


/-- 2R² in place of R²: false at w = Ω = 0, m = 0, R = 1/√8, where r₀ = 1/2 > R and the closed form is 1/4 = 2R². -/
theorem wrong_r_le_of {w OM R : ℝ} (m : ℕ) (hw : |w| ≤ OM) (hR : 0 ≤ R)
    (h : (((m : ℝ) + 1 / 2) ^ 2 + OM ^ 2 / 4) * (((m : ℝ) + 1) ^ 2 + OM ^ 2 / 4) / ((m : ℝ) + 1) ^ 2 ≤ 2 * R ^ 2) :
    DSS.Route3.r w m ≤ R := by
  have hw2 : w ^ 2 ≤ OM ^ 2 := by rw [← sq_abs]; exact pow_le_pow_left₀ (abs_nonneg w) hw 2
  exact DSS.Route3.r_le_of_sq _ _ _ hR ((DSS.Route3.r_sq_le _ _ m hw2).trans h)

/-- j⁴ in place of j³: false at w = ω∞ with C3_100's Ω, R_m and C = 109.80, J = j = 1600, where j⁴‖r_j/T_{j+1}‖ =
9063.98. -/
theorem wrong_C3_of {w OM R0 R1 R2 C : ℝ} {J j : ℕ} (hw : |w| ≤ OM) (hOM : OM ^ 2 ≤ 20)
    (h0 : DSS.Route3.r w 0 ≤ R0) (h1 : DSS.Route3.r w 1 ≤ R1) (h2 : DSS.Route3.r w 2 ≤ R2) (hJ : 10 ≤ J)
    (hjJ : J ≤ j) (hB : BHi OM R0 (R0 * R1) (R0 * R1 * R2) (1 / (J : ℝ)) ≤ C) :
    ‖rest w j / T w 1 (j + 1)‖ ≤ C / (j : ℝ) ^ 4 := by
  have hw2 : w ^ 2 ≤ 20 := by
    have : w ^ 2 ≤ OM ^ 2 := by rw [← sq_abs]; exact pow_le_pow_left₀ (abs_nonneg w) hw 2
    linarith
  have h := rest_le w hw2 (by omega : 10 ≤ j)
  have hJ' : (J : ℝ) ≤ j := by exact_mod_cast hjJ
  have hJ0 : (0 : ℝ) < J := by exact_mod_cast (by omega : 0 < J)
  have hx0 : 0 ≤ 1 / (j : ℝ) := by positivity
  have hxX : 1 / (j : ℝ) ≤ 1 / J := one_div_le_one_div_of_le hJ0 hJ'
  have hX : 1 / (J : ℝ) ≤ 1 / 10 := one_div_le_one_div_of_le (by norm_num) (by exact_mod_cast hJ)
  have p0 := (DSS.Route3.r_pos w 0).le
  have p1 := (DSS.Route3.r_pos w 1).le
  have p2 := (DSS.Route3.r_pos w 2).le
  have q01 : DSS.Route3.r w 0 * DSS.Route3.r w 1 ≤ R0 * R1 := mul_le_mul h0 h1 p1 (p0.trans h0)
  have q012 : DSS.Route3.r w 0 * DSS.Route3.r w 1 * DSS.Route3.r w 2 ≤ R0 * R1 * R2 :=
    mul_le_mul q01 h2 p2 ((mul_nonneg p0 p1).trans q01)
  have u1 : t w 1 ≤ R0 := by rw [t_eq, DSS.Route3.t_one]; exact h0
  have u2 : t w 2 ≤ R0 * R1 := by rw [t_eq, DSS.Route3.t_two]; exact q01
  have u3 : t w 3 ≤ R0 * R1 * R2 := by rw [t_eq, DSS.Route3.t_three]; exact q012
  have hB' := Bx_le_BHi (abs_nonneg w) hw (t_nonneg _ 1) u1 (t_nonneg _ 2) u2 (t_nonneg _ 3) u3 hx0 hxX hX
  calc _ ≤ _ := h
    _ ≤ (1 / (j : ℝ)) ^ 3 * C := by gcongr; exact hB'.trans hB
    _ = _ := by ring

/-- J ≥ 1 in place of J ≥ 2: false at w = ω∞, J = 1, N = 11, C = sup_{j ≥ 1} j³‖r_j/T_{j+1}‖ (finite by `rest_le`),
where the bound is C/0 = 0 and ‖r_10/T_11‖ = 2.95e-3. -/
theorem wrong_rest_sum_of {w C : ℝ} {J : ℕ} (hJ : 1 ≤ J)
    (hC : ∀ j, J ≤ j → ‖rest w j / T w 1 (j + 1)‖ ≤ C / (j : ℝ) ^ 3) (N : ℕ) :
    ∑ j ∈ Ico J N, ‖rest w j / T w 1 (j + 1)‖ ≤ C / (2 * ((J : ℝ) - 1) ^ 2) := by
  have hC0 : 0 ≤ C := by
    have h := (norm_nonneg _).trans (hC J le_rfl)
    have hJ0 : (0 : ℝ) < (J : ℝ) ^ 3 := by positivity
    rwa [le_div_iff₀ hJ0, zero_mul] at h
  calc _ ≤ ∑ j ∈ Ico J N, C * (1 / (j : ℝ) ^ 3) := sum_le_sum fun j hj => by
          rw [mem_Ico] at hj; rw [← div_eq_mul_one_div]; exact hC j hj.1
    _ = C * ∑ j ∈ Ico J N, 1 / (j : ℝ) ^ 3 := by rw [mul_sum]
    _ ≤ C * (1 / (2 * ((J : ℝ) - 1) ^ 2)) := by gcongr; exact sum_inv_cube hJ N
    _ = _ := by ring

/-- (J − 1)³ in place of (J − 1)²: false at w = ω∞, J = 1600, C = 109.80 (hC by C3_100), where the terms 1600 ≤ j ≤ 1700
alone sum to 1.23e-7 > 109.80/(2 · 1599³) = 1.34e-8. -/
theorem wrong_rest_tsum_of {w C : ℝ} {J : ℕ} (hJ : 2 ≤ J)
    (hC : ∀ j, J ≤ j → ‖rest w j / T w 1 (j + 1)‖ ≤ C / (j : ℝ) ^ 3) :
    Summable (fun n : ℕ => ‖rest w (J + n) / T w 1 (J + n + 1)‖) ∧
      ∑' n : ℕ, ‖rest w (J + n) / T w 1 (J + n + 1)‖ ≤ C / (2 * ((J : ℝ) - 1) ^ 3) := by
  have h : ∀ n, ∑ i ∈ range n, ‖rest w (J + i) / T w 1 (J + i + 1)‖ ≤ C / (2 * ((J : ℝ) - 1) ^ 2) := by
    intro n
    have := rest_sum_of hJ hC (J + n)
    rwa [sum_Ico_eq_sum_range, show J + n - J = n by omega] at this
  exact ⟨summable_of_sum_range_le (fun _ => norm_nonneg _) h,
    Real.tsum_le_of_sum_range_le (fun _ => norm_nonneg _) h⟩

/-- 3.8 in place of 3.8221364: false at c = 1, since ω∞ = 3.8221359. -/
theorem wrong_abs_cw {c : ℝ} (hc : 0 < c) : |c * DSS.Route3.ω| ≤ c * (38 / 10) := by
  rw [abs_of_pos (mul_pos hc DSS.Route3.ω_pos)]
  exact mul_le_mul_of_nonneg_left DSS.Route3.ω_le hc.le

/-- X = 1/800 in place of 1/1600: false, B's upper end is 105.885 there. -/
theorem wrong_BHi_99 :
    BHi OM99 R0_99 (R0_99 * R1_99) (R0_99 * R1_99 * R2_99) (1 / 800) ≤ 10545 / 100 := by
  norm_num [BHi, IX, loX, gam, prod_range_succ]

/-- Ω = 1.01 · 3.8221364 in place of 3.8221364 with ω∞'s R_m: false, B's upper end is 109.843 there. -/
theorem wrong_BHi_100 :
    BHi OM101 R0_100 (R0_100 * R1_100) (R0_100 * R1_100 * R2_100) (1 / 1600) ≤ 10980 / 100 := by
  norm_num [BHi, IX, loX, gam, prod_range_succ]

/-- 114.31 in place of 114.32: false, B's upper end is 114.3188. -/
theorem wrong_BHi_101 :
    BHi OM101 R0_101 (R0_101 * R1_101) (R0_101 * R1_101 * R2_101) (1 / 1600) ≤ 11431 / 100 := by
  norm_num [BHi, IX, loX, gam, prod_range_succ]

/-- X = 1/100 in place of 1/200: false, B's upper end is 116.99 there. -/
theorem wrong_BHi_100_200 :
    BHi OM0 R0_100 (R0_100 * R1_100) (R0_100 * R1_100 * R2_100) (1 / 100) ≤ 11307 / 100 := by
  norm_num [BHi, IX, loX, gam, prod_range_succ]

/-- j⁴ in place of j³: false at w = 0.99 ω∞, j = 1600, where j⁴‖r_j/T_{j+1}‖ = 9262.78. -/
theorem wrong_C3_99 {w : ℝ} (hw : |w| ≤ OM99) {j : ℕ} (hj : 1600 ≤ j) :
    ‖rest w j / T w 1 (j + 1)‖ ≤ 10545 / 100 / (j : ℝ) ^ 4 :=
  C3_of (R0 := R0_99) (R1 := R1_99) (R2 := R2_99) hw (by norm_num) (r_le_of 0 hw (by norm_num) (by norm_num))
    (r_le_of 1 hw (by norm_num) (by norm_num)) (r_le_of 2 hw (by norm_num) (by norm_num)) (by norm_num) hj
    (by exact_mod_cast BHi_99)

/-- C = 5 in place of 109.80: false at w = ω∞, j = 1600, where j³‖r_j/T_{j+1}‖ = 5.665. -/
theorem wrong_C3_100 {w : ℝ} (hw : |w| ≤ OM0) {j : ℕ} (hj : 1600 ≤ j) :
    ‖rest w j / T w 1 (j + 1)‖ ≤ 5 / 1 / (j : ℝ) ^ 3 :=
  C3_of (R0 := R0_100) (R1 := R1_100) (R2 := R2_100) hw (by norm_num) (r_le_of 0 hw (by norm_num) (by norm_num))
    (r_le_of 1 hw (by norm_num) (by norm_num)) (r_le_of 2 hw (by norm_num) (by norm_num)) (by norm_num) hj
    (by exact_mod_cast BHi_100)

/-- C = 5 in place of 114.32: false at w = 1.01 ω∞, j = 1600, where j³‖r_j/T_{j+1}‖ = 5.2024. -/
theorem wrong_C3_101 {w : ℝ} (hw : |w| ≤ OM101) {j : ℕ} (hj : 1600 ≤ j) :
    ‖rest w j / T w 1 (j + 1)‖ ≤ 5 / 1 / (j : ℝ) ^ 3 :=
  C3_of (R0 := R0_101) (R1 := R1_101) (R2 := R2_101) hw (by norm_num) (r_le_of 0 hw (by norm_num) (by norm_num))
    (r_le_of 1 hw (by norm_num) (by norm_num)) (r_le_of 2 hw (by norm_num) (by norm_num)) (by norm_num) hj
    (by exact_mod_cast BHi_101)

/-- j⁴ in place of j³: false at w = ω∞, j = 200, where j⁴‖r_j/T_{j+1}‖ = 158.91. -/
theorem wrong_C3_100_200 {w : ℝ} (hw : |w| ≤ OM0) {j : ℕ} (hj : 200 ≤ j) :
    ‖rest w j / T w 1 (j + 1)‖ ≤ 11307 / 100 / (j : ℝ) ^ 4 :=
  C3_of (R0 := R0_100) (R1 := R1_100) (R2 := R2_100) hw (by norm_num) (r_le_of 0 hw (by norm_num) (by norm_num))
    (r_le_of 1 hw (by norm_num) (by norm_num)) (r_le_of 2 hw (by norm_num) (by norm_num)) (by norm_num) hj
    (by exact_mod_cast BHi_100_200)

/-- (J − 1)³ in place of (J − 1)²: false at J = 1600, where the terms 1600 ≤ j ≤ 1700 alone sum to 1.29e-7 > 105.45/(2 ·
1599³) = 1.29e-8. -/
theorem wrong_rest_tsum_99 {J : ℕ} (hJ : 1600 ≤ J) :
    Summable (fun n : ℕ => ‖rest w99 (J + n) / T w99 1 (J + n + 1)‖) ∧
      ∑' n : ℕ, ‖rest w99 (J + n) / T w99 1 (J + n + 1)‖ ≤ 10545 / 100 / (2 * ((J : ℝ) - 1) ^ 3) :=
  rest_tsum_of (by omega) fun _ hj => C3_99 (abs_cw (by norm_num)) (by omega)

/-- C = 0.01 in place of 109.80: false at J = 1600, where the terms 1600 ≤ j ≤ 1700 alone sum to 1.23e-7 > 0.01/(2 ·
1599²) = 1.96e-9. -/
theorem wrong_rest_tsum_100 {J : ℕ} (hJ : 1600 ≤ J) :
    Summable (fun n : ℕ => ‖rest DSS.Route3.ω (J + n) / T DSS.Route3.ω 1 (J + n + 1)‖) ∧
      ∑' n : ℕ, ‖rest DSS.Route3.ω (J + n) / T DSS.Route3.ω 1 (J + n + 1)‖
        ≤ 1 / 100 / (2 * ((J : ℝ) - 1) ^ 2) :=
  rest_tsum_of (by omega) fun _ hj =>
    C3_100 ((abs_of_pos DSS.Route3.ω_pos).le.trans DSS.Route3.ω_le) (by omega)

/-- C = 0.01 in place of 114.32: false at J = 1600, where the terms 1600 ≤ j ≤ 1700 alone sum to 1.09e-7 > 0.01/(2 ·
1599²) = 1.96e-9. -/
theorem wrong_rest_tsum_101 {J : ℕ} (hJ : 1600 ≤ J) :
    Summable (fun n : ℕ => ‖rest w101 (J + n) / T w101 1 (J + n + 1)‖) ∧
      ∑' n : ℕ, ‖rest w101 (J + n) / T w101 1 (J + n + 1)‖ ≤ 1 / 100 / (2 * ((J : ℝ) - 1) ^ 2) :=
  rest_tsum_of (by omega) fun _ hj => C3_101 (abs_cw (by norm_num)) (by omega)

/-- (J − 1)³ in place of (J − 1)²: false at J = 200, where the terms 200 ≤ j ≤ 300 alone sum to 2.63e-5 > 113.07/(2 ·
199³) = 7.17e-6. -/
theorem wrong_rest_tsum_100_200 {J : ℕ} (hJ : 200 ≤ J) :
    Summable (fun n : ℕ => ‖rest DSS.Route3.ω (J + n) / T DSS.Route3.ω 1 (J + n + 1)‖) ∧
      ∑' n : ℕ, ‖rest DSS.Route3.ω (J + n) / T DSS.Route3.ω 1 (J + n + 1)‖
        ≤ 11307 / 100 / (2 * ((J : ℝ) - 1) ^ 3) :=
  rest_tsum_of (by omega) fun _ hj =>
    C3_100_200 ((abs_of_pos DSS.Route3.ω_pos).le.trans DSS.Route3.ω_le) (by omega)

end

end DSS.DarbouxSigmaBw
