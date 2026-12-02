import DSS.DarbouxSigmaB

/-!
# C₃ at the ω of §6.5's table (proof/D_entire.md §6.3, §6.5; FORMAL.md row 16, part B; #1135)

`DSS.DarbouxSigmaB` bounds the rest, ‖r_j/T_{j+1}‖ ≤ B(1/j)/j³ for j ≥ 10 and ω² ≤ 20 (`rest_le`), and evaluates B
factor-wise at ω∞ only (`C3`). Here the factor-wise evaluation takes any |ω| ≤ Ω: r_m² is increasing in ω², so
upper bounds R_m of r_m at Ω bound r_m on all of |ω| ≤ Ω, and t₁ ≤ R₀, t₂ ≤ R₀R₁, t₃ ≤ R₀R₁R₂ (`C3_of`). With
Ω = c · 3.8221364 ≥ c ω∞ for c = 0.99, 1 and 1.01 and J = 1600 (and c = 1, J = 200), the constants are those of
§6.5's rows, each at most the value `exact_sigma.remainder_sup` gives there:

    ω/ω∞   J      C₃ here (factor-wise)       remainder_sup
    0.99   1600   105.45   (105.4478)          105.477
    1.00   1600   109.80   (109.7972)          109.828
    1.01   1600   114.32   (114.3188)          114.351
    1.00   200    113.07   (113.0680)          113.336

Each holds for every |ω| ≤ Ω, so the 1.01 constant covers the whole interval [0, 1.01 ω∞]. The tail sums
Σ_{j≥J} ‖r_j/T_{j+1}‖ ≤ C₃/(2(J − 1)²) follow as in `rest_tsum`.
-/

namespace DSS.DarbouxSigmaBw

open Finset DSS.DarbouxSigma DSS.DarbouxSigmaB

noncomputable section

/-- r_m ≤ R for every |w| ≤ Ω whenever R² is at least r_m²'s closed form at Ω. -/
theorem r_le_of {w OM R : ℝ} (m : ℕ) (hw : |w| ≤ OM) (hR : 0 ≤ R)
    (h : (((m : ℝ) + 1 / 2) ^ 2 + OM ^ 2 / 4) * (((m : ℝ) + 1) ^ 2 + OM ^ 2 / 4) / ((m : ℝ) + 1) ^ 2 ≤ R ^ 2) :
    DSS.Route3.r w m ≤ R := by
  have hw2 : w ^ 2 ≤ OM ^ 2 := by rw [← sq_abs]; exact pow_le_pow_left₀ (abs_nonneg w) hw 2
  exact DSS.Route3.r_le_of_sq _ _ _ hR ((DSS.Route3.r_sq_le _ _ m hw2).trans h)

/-- **j³‖r_j/T_{j+1}‖ ≤ C** for j ≥ J ≥ 10 and |w| ≤ Ω with Ω² ≤ 20, given R_m ≥ r_m (m = 0, 1, 2) and B's
factor-wise upper end at most C on [0, 1/J]. -/
theorem C3_of {w OM R0 R1 R2 C : ℝ} {J j : ℕ} (hw : |w| ≤ OM) (hOM : OM ^ 2 ≤ 20)
    (h0 : DSS.Route3.r w 0 ≤ R0) (h1 : DSS.Route3.r w 1 ≤ R1) (h2 : DSS.Route3.r w 2 ≤ R2) (hJ : 10 ≤ J)
    (hjJ : J ≤ j) (hB : BHi OM R0 (R0 * R1) (R0 * R1 * R2) (1 / (J : ℝ)) ≤ C) :
    ‖rest w j / T w 1 (j + 1)‖ ≤ C / (j : ℝ) ^ 3 := by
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

/-- Σ_{J ≤ j < N} ‖r_j/T_{j+1}‖ ≤ C/(2(J − 1)²) from j³‖r_j/T_{j+1}‖ ≤ C on j ≥ J ≥ 2. -/
theorem rest_sum_of {w C : ℝ} {J : ℕ} (hJ : 2 ≤ J)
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

/-- The tail series converges and Σ_{j ≥ J} ‖r_j/T_{j+1}‖ ≤ C/(2(J − 1)²), from j³‖r_j/T_{j+1}‖ ≤ C on j ≥ J ≥ 2. -/
theorem rest_tsum_of {w C : ℝ} {J : ℕ} (hJ : 2 ≤ J)
    (hC : ∀ j, J ≤ j → ‖rest w j / T w 1 (j + 1)‖ ≤ C / (j : ℝ) ^ 3) :
    Summable (fun n : ℕ => ‖rest w (J + n) / T w 1 (J + n + 1)‖) ∧
      ∑' n : ℕ, ‖rest w (J + n) / T w 1 (J + n + 1)‖ ≤ C / (2 * ((J : ℝ) - 1) ^ 2) := by
  have h : ∀ n, ∑ i ∈ range n, ‖rest w (J + i) / T w 1 (J + i + 1)‖ ≤ C / (2 * ((J : ℝ) - 1) ^ 2) := by
    intro n
    have := rest_sum_of hJ hC (J + n)
    rwa [sum_Ico_eq_sum_range, show J + n - J = n by omega] at this
  exact ⟨summable_of_sum_range_le (fun _ => norm_nonneg _) h,
    Real.tsum_le_of_sum_range_le (fun _ => norm_nonneg _) h⟩

/-- |c ω∞| ≤ c · 3.8221364 for c > 0 (Route3Tail's `ω_le`). -/
theorem abs_cw {c : ℝ} (hc : 0 < c) : |c * DSS.Route3.ω| ≤ c * OM0 := by
  rw [abs_of_pos (mul_pos hc DSS.Route3.ω_pos)]
  exact mul_le_mul_of_nonneg_left DSS.Route3.ω_le hc.le

/-! ## The constants: Ω = c · 3.8221364 and R_m ≥ r_m at Ω -/

abbrev OM99 : ℝ := 99 / 100 * OM0
abbrev R0_99 : ℝ := 10469367 / 2500000
abbrev R1_99 : ℝ := 16617901 / 5000000
abbrev R2_99 : ℝ := 579157 / 156250

abbrev R0_100 : ℝ := 4260711 / 1000000
abbrev R1_100 : ℝ := 16801147 / 5000000
abbrev R2_100 : ℝ := 18655071 / 5000000

abbrev OM101 : ℝ := 101 / 100 * OM0
abbrev R0_101 : ℝ := 10835997 / 2500000
abbrev R1_101 : ℝ := 33972403 / 10000000
abbrev R2_101 : ℝ := 18778333 / 5000000

/-- B's upper end at 0.99 ω∞, X = 1/1600: 105.4478 ≤ 105.45. -/
theorem BHi_99 :
    BHi OM99 R0_99 (R0_99 * R1_99) (R0_99 * R1_99 * R2_99) (1 / 1600) ≤ 10545 / 100 := by
  norm_num [BHi, IX, loX, gam, prod_range_succ]

/-- B's upper end at ω∞, X = 1/1600: 109.7972 ≤ 109.80. -/
theorem BHi_100 :
    BHi OM0 R0_100 (R0_100 * R1_100) (R0_100 * R1_100 * R2_100) (1 / 1600) ≤ 10980 / 100 := by
  norm_num [BHi, IX, loX, gam, prod_range_succ]

/-- B's upper end at 1.01 ω∞, X = 1/1600: 114.3188 ≤ 114.32. -/
theorem BHi_101 :
    BHi OM101 R0_101 (R0_101 * R1_101) (R0_101 * R1_101 * R2_101) (1 / 1600) ≤ 11432 / 100 := by
  norm_num [BHi, IX, loX, gam, prod_range_succ]

/-- B's upper end at ω∞, X = 1/200: 113.0680 ≤ 113.07. -/
theorem BHi_100_200 :
    BHi OM0 R0_100 (R0_100 * R1_100) (R0_100 * R1_100 * R2_100) (1 / 200) ≤ 11307 / 100 := by
  norm_num [BHi, IX, loX, gam, prod_range_succ]

/-! ## C₃ for every |ω| ≤ Ω -/

/-- **C₃ = 105.45 at 0.99 ω∞**: j³‖r_j/T_{j+1}‖ ≤ 105.45 for j ≥ 1600 and every |ω| ≤ 0.99 · 3.8221364. -/
theorem C3_99 {w : ℝ} (hw : |w| ≤ OM99) {j : ℕ} (hj : 1600 ≤ j) :
    ‖rest w j / T w 1 (j + 1)‖ ≤ 10545 / 100 / (j : ℝ) ^ 3 :=
  C3_of (R0 := R0_99) (R1 := R1_99) (R2 := R2_99) hw (by norm_num) (r_le_of 0 hw (by norm_num) (by norm_num))
    (r_le_of 1 hw (by norm_num) (by norm_num)) (r_le_of 2 hw (by norm_num) (by norm_num)) (by norm_num) hj
    (by exact_mod_cast BHi_99)

/-- **C₃ = 109.80 at ω∞ for J = 1600**: j³‖r_j/T_{j+1}‖ ≤ 109.80 for j ≥ 1600 and every |ω| ≤ 3.8221364. -/
theorem C3_100 {w : ℝ} (hw : |w| ≤ OM0) {j : ℕ} (hj : 1600 ≤ j) :
    ‖rest w j / T w 1 (j + 1)‖ ≤ 10980 / 100 / (j : ℝ) ^ 3 :=
  C3_of (R0 := R0_100) (R1 := R1_100) (R2 := R2_100) hw (by norm_num) (r_le_of 0 hw (by norm_num) (by norm_num))
    (r_le_of 1 hw (by norm_num) (by norm_num)) (r_le_of 2 hw (by norm_num) (by norm_num)) (by norm_num) hj
    (by exact_mod_cast BHi_100)

/-- **C₃ = 114.32 at 1.01 ω∞**: j³‖r_j/T_{j+1}‖ ≤ 114.32 for j ≥ 1600 and every |ω| ≤ 1.01 · 3.8221364. -/
theorem C3_101 {w : ℝ} (hw : |w| ≤ OM101) {j : ℕ} (hj : 1600 ≤ j) :
    ‖rest w j / T w 1 (j + 1)‖ ≤ 11432 / 100 / (j : ℝ) ^ 3 :=
  C3_of (R0 := R0_101) (R1 := R1_101) (R2 := R2_101) hw (by norm_num) (r_le_of 0 hw (by norm_num) (by norm_num))
    (r_le_of 1 hw (by norm_num) (by norm_num)) (r_le_of 2 hw (by norm_num) (by norm_num)) (by norm_num) hj
    (by exact_mod_cast BHi_101)

/-- **C₃ = 113.07 at ω∞ for J = 200**: j³‖r_j/T_{j+1}‖ ≤ 113.07 for j ≥ 200 and every |ω| ≤ 3.8221364. -/
theorem C3_100_200 {w : ℝ} (hw : |w| ≤ OM0) {j : ℕ} (hj : 200 ≤ j) :
    ‖rest w j / T w 1 (j + 1)‖ ≤ 11307 / 100 / (j : ℝ) ^ 3 :=
  C3_of (R0 := R0_100) (R1 := R1_100) (R2 := R2_100) hw (by norm_num) (r_le_of 0 hw (by norm_num) (by norm_num))
    (r_le_of 1 hw (by norm_num) (by norm_num)) (r_le_of 2 hw (by norm_num) (by norm_num)) (by norm_num) hj
    (by exact_mod_cast BHi_100_200)

/-! ## The tail sums at the ω of §6.5's table -/

/-- 0.99 ω∞ and 1.01 ω∞, exact_sigma.py's wf = 0.99 and 1.01. -/
abbrev w99 : ℝ := 99 / 100 * DSS.Route3.ω
abbrev w101 : ℝ := 101 / 100 * DSS.Route3.ω

/-- **Σ_{j≥J} ‖r_j/T_{j+1}‖ ≤ 105.45/(2(J − 1)²)** for J ≥ 1600 at ω = 0.99 ω∞ (§6.5's row 0.99, 1600). -/
theorem rest_tsum_99 {J : ℕ} (hJ : 1600 ≤ J) :
    Summable (fun n : ℕ => ‖rest w99 (J + n) / T w99 1 (J + n + 1)‖) ∧
      ∑' n : ℕ, ‖rest w99 (J + n) / T w99 1 (J + n + 1)‖ ≤ 10545 / 100 / (2 * ((J : ℝ) - 1) ^ 2) :=
  rest_tsum_of (by omega) fun _ hj => C3_99 (abs_cw (by norm_num)) (by omega)

/-- **Σ_{j≥J} ‖r_j/T_{j+1}‖ ≤ 109.80/(2(J − 1)²)** for J ≥ 1600 at ω = ω∞ (§6.5's row 1.00, 1600). -/
theorem rest_tsum_100 {J : ℕ} (hJ : 1600 ≤ J) :
    Summable (fun n : ℕ => ‖rest DSS.Route3.ω (J + n) / T DSS.Route3.ω 1 (J + n + 1)‖) ∧
      ∑' n : ℕ, ‖rest DSS.Route3.ω (J + n) / T DSS.Route3.ω 1 (J + n + 1)‖
        ≤ 10980 / 100 / (2 * ((J : ℝ) - 1) ^ 2) :=
  rest_tsum_of (by omega) fun _ hj =>
    C3_100 ((abs_of_pos DSS.Route3.ω_pos).le.trans DSS.Route3.ω_le) (by omega)

/-- **Σ_{j≥J} ‖r_j/T_{j+1}‖ ≤ 114.32/(2(J − 1)²)** for J ≥ 1600 at ω = 1.01 ω∞ (§6.5's row 1.01, 1600). -/
theorem rest_tsum_101 {J : ℕ} (hJ : 1600 ≤ J) :
    Summable (fun n : ℕ => ‖rest w101 (J + n) / T w101 1 (J + n + 1)‖) ∧
      ∑' n : ℕ, ‖rest w101 (J + n) / T w101 1 (J + n + 1)‖ ≤ 11432 / 100 / (2 * ((J : ℝ) - 1) ^ 2) :=
  rest_tsum_of (by omega) fun _ hj => C3_101 (abs_cw (by norm_num)) (by omega)

/-- **Σ_{j≥J} ‖r_j/T_{j+1}‖ ≤ 113.07/(2(J − 1)²)** for J ≥ 200 at ω = ω∞ (§6.5's row 1.00, 200). -/
theorem rest_tsum_100_200 {J : ℕ} (hJ : 200 ≤ J) :
    Summable (fun n : ℕ => ‖rest DSS.Route3.ω (J + n) / T DSS.Route3.ω 1 (J + n + 1)‖) ∧
      ∑' n : ℕ, ‖rest DSS.Route3.ω (J + n) / T DSS.Route3.ω 1 (J + n + 1)‖
        ≤ 11307 / 100 / (2 * ((J : ℝ) - 1) ^ 2) :=
  rest_tsum_of (by omega) fun _ hj =>
    C3_100_200 ((abs_of_pos DSS.Route3.ω_pos).le.trans DSS.Route3.ω_le) (by omega)

/-! ## Controls: statements proved false -/

/-- 105.44 is not a bound of B's upper end at 0.99 ω∞, X = 1/1600. -/
theorem control_BHi_99 :
    ¬ BHi OM99 R0_99 (R0_99 * R1_99) (R0_99 * R1_99 * R2_99) (1 / 1600) ≤ 10544 / 100 := by
  norm_num [BHi, IX, loX, gam, prod_range_succ]

/-- 114.31 is not a bound of B's upper end at 1.01 ω∞, X = 1/1600. -/
theorem control_BHi_101 :
    ¬ BHi OM101 R0_101 (R0_101 * R1_101) (R0_101 * R1_101 * R2_101) (1 / 1600) ≤ 11431 / 100 := by
  norm_num [BHi, IX, loX, gam, prod_range_succ]

/-- 0.99 ω∞'s constant does not serve ω∞: B's upper end there exceeds 105.45 (109.80). -/
theorem control_BHi_omega :
    ¬ BHi OM0 R0_100 (R0_100 * R1_100) (R0_100 * R1_100 * R2_100) (1 / 1600) ≤ 10545 / 100 := by
  norm_num [BHi, IX, loX, gam, prod_range_succ]

/-- 0.99 ω∞'s R₀ is not an upper bound of r₀'s closed form at Ω = 1.01 · 3.8221364: R₀ depends on Ω. -/
theorem control_R0 :
    ¬ ((((0 : ℕ) : ℝ) + 1 / 2) ^ 2 + OM101 ^ 2 / 4) * ((((0 : ℕ) : ℝ) + 1) ^ 2 + OM101 ^ 2 / 4)
        / (((0 : ℕ) : ℝ) + 1) ^ 2 ≤ R0_99 ^ 2 := by
  norm_num

/-- J = 1600 is needed: at X = 1/800 B's upper end at 0.99 ω∞ exceeds 105.45 (105.885). -/
theorem control_BHi_99_800 :
    ¬ BHi OM99 R0_99 (R0_99 * R1_99) (R0_99 * R1_99 * R2_99) (1 / 800) ≤ 10545 / 100 := by
  norm_num [BHi, IX, loX, gam, prod_range_succ]

/-- 113.06 is not a bound of B's upper end at ω∞, X = 1/200. -/
theorem control_BHi_100_200 :
    ¬ BHi OM0 R0_100 (R0_100 * R1_100) (R0_100 * R1_100 * R2_100) (1 / 200) ≤ 11306 / 100 := by
  norm_num [BHi, IX, loX, gam, prod_range_succ]

end

end DSS.DarbouxSigmaBw
