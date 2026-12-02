import DSS

/-!
#1135: 21 mutated statements under the proof scripts of the true ones in `DSS/Route3W.lean` (B6's weight W at j₀ on
route 3, FORMAL.md row 21; the controls are not copied). This file must NOT compile. From `lean/`:

    lake env lean review/MustFail1135zi.lean      -- exit 1, with 27 errors (a script can fail at several steps)

It shows that those proof scripts do not close a false goal. Each mutated statement is false at the point its
docstring names. Made by the scratch script `mkmustfail1135zi.py`, which copies each true theorem and changes only its
statement.
-/

namespace DSS.Route3W

open Complex Finset DSS.Route3 DSS.Route3Split DSS.Route3Interior

noncomputable section

/-- fac ≤ 0 in place of 0 ≤ fac: false at X = c = 1, m = 0, where fac = 1 (check_w.py, part 4). -/
theorem wrong_fac_nonneg {X c : ℝ} (hX : 0 ≤ X) (hc : 0 ≤ c) (m : ℕ) : fac X c m ≤ 0 := by
  unfold fac; positivity

/-- G ≤ 0 in place of 0 ≤ G: false at l = 0, where G = 1 (check_w.py, part 4). -/
theorem wrong_G_nonneg {X c : ℝ} (hX : 0 ≤ X) (hc : 0 ≤ c) (l : ℕ) : G X c l ≤ 0 :=
  prod_nonneg fun m _ => fac_nonneg hX hc m

/-- c = ν in place of ν²: false at w = 2, ν = 2, l = 1, where ‖ρ‖² = 2/17 and G(1, 2, 1) = 10/27 (check_w.py, part 4).
-/
theorem wrong_norm_rho_sq (w nu : ℝ) (l : ℕ) : ‖rho w 1 nu l‖ ^ 2 = G ((w / 2) ^ 2) nu l := by
  induction l with
  | zero => simp [rho_zero, G]
  | succ l ih =>
    have h1 : (0 : ℝ) < ((l : ℝ) + 1 / 2) ^ 2 + (nu * w / 2) ^ 2 := by positivity
    have h2 : (0 : ℝ) < ((l : ℝ) + 1) ^ 2 + (nu * w / 2) ^ 2 := by positivity
    have h3 : (0 : ℝ) < ((l : ℝ) + 1) ^ 2 := by positivity
    rw [norm_rho_succ, mul_pow, ih]
    simp only [G, prod_range_succ]
    congr 1
    rw [div_pow (‖a w 1 l‖), norm_a_sq, norm_a_sq]
    unfold fac
    field_simp

/-- c ≥ 0 in place of c ≥ 1: false at A = X = 1, Y = 2, c = 0, where 3 ≤ 2 is claimed (check_w.py, part 4). -/
theorem wrong_ratio_anti {A X Y c : ℝ} (hA : 0 ≤ A) (hX : 0 < X) (hXY : X ≤ Y) (hc : 0 ≤ c) :
    (A + Y) / (A + c * Y) ≤ (A + X) / (A + c * X) := by
  rw [div_le_div_iff₀ (by nlinarith) (by nlinarith)]
  nlinarith [mul_nonneg hA (mul_nonneg (sub_nonneg.2 hc) (sub_nonneg.2 hXY))]

/-- the order reversed: false at X = 1, Y = 2, c = 4, m = 0, where fac X = 2/17 and fac Y = 1/11 (check_w.py, part 4).
-/
theorem wrong_fac_anti {X Y c : ℝ} (hX : 0 < X) (hXY : X ≤ Y) (hc : 1 ≤ c) (m : ℕ) : fac X c m ≤ fac Y c m := by
  have hY : 0 < Y := hX.trans_le hXY
  unfold fac
  rw [mul_div_mul_comm, mul_div_mul_comm]
  exact mul_le_mul (ratio_anti (by positivity) hX hXY hc) (ratio_anti (by positivity) hX hXY hc)
    (div_nonneg (by positivity) (by nlinarith)) (div_nonneg (by positivity) (by nlinarith))

/-- the order reversed: false at X = 1, Y = 2, c = 4, l = 1, where G X = 2/17 and G Y = 1/11 (check_w.py, part 4). -/
theorem wrong_G_anti {X Y c : ℝ} (hX : 0 < X) (hXY : X ≤ Y) (hc : 1 ≤ c) (l : ℕ) : G X c l ≤ G Y c l :=
  prod_le_prod₀ (fun m _ => fac_nonneg (hX.trans_le hXY).le (by linarith) m) fun m _ => fac_anti hX hXY hc m

/-- 1.6438937 in place of 1.64389375: false, since π ≠ 0 (check_w.py, part 4). -/
theorem wrong_half_ω : ω / 2 = Real.pi / 1.6438937 := by unfold ω; ring

/-- 3.6522 in place of 3.6521: false, (ω/2)² = 3.6521807 (check_w.py, part 4). -/
theorem wrong_X_ge : (36522 / 10000 : ℝ) ≤ (ω / 2) ^ 2 := by
  rw [half_ω, div_pow, le_div_iff₀ (by norm_num)]
  nlinarith [Real.pi_gt_d6]

/-- 3.6521 in place of 3.6522: false, (ω/2)² = 3.6521807 (check_w.py, part 4). -/
theorem wrong_X_le : (ω / 2) ^ 2 ≤ (36521 / 10000 : ℝ) := by
  rw [half_ω, div_pow, div_le_iff₀ (by norm_num)]
  nlinarith [Real.pi_gt_d6, Real.pi_lt_d6]

/-- 0.99 W² in place of W²: false, 9‖ρ^{+1}_{10}‖² = 0.99965 W² at ν = 3 (check_w.py, part 4). -/
theorem wrong_W_three : (3 : ℝ) ^ 2 * G ((ω / 2) ^ 2) ((3 : ℝ) ^ 2) 10 ≤ Wsup ^ 2 * 99 / 100 := by
  refine (mul_le_mul_of_nonneg_left (G_anti (by norm_num) X_ge (by norm_num) 10) (by norm_num)).trans ?_
  simp only [G, fac, prod_range_succ, prod_range_zero, Wsup]
  norm_num

/-- W²/1000 in place of W²: false, 16‖ρ^{+1}_{10}‖² = 0.0011912 W² at ν = 4 (check_w.py, part 4). -/
theorem wrong_W_four : (4 : ℝ) ^ 2 * G ((ω / 2) ^ 2) ((4 : ℝ) ^ 2) 10 ≤ Wsup ^ 2 / 1000 := by
  refine (mul_le_mul_of_nonneg_left (G_anti (by norm_num) X_ge (by norm_num) 10) (by norm_num)).trans ?_
  simp only [G, fac, prod_range_succ, prod_range_zero, Wsup]
  norm_num

/-- c³ in place of c²: false at X₀ = X = 1, c = 2, m = 0, where fac = 10/27 and the bound is 5/16 (check_w.py, part 4).
-/
theorem wrong_fac_le_crude {X₀ X c : ℝ} (h0 : 0 < X₀) (hX : X₀ ≤ X) (hc : 0 < c) (m : ℕ) :
    fac X c m ≤ (1 + ((m : ℝ) + 1 / 2) ^ 2 / X₀) * (1 + ((m : ℝ) + 1) ^ 2 / X₀) / c ^ 3 := by
  have hX' : 0 < X := h0.trans_le hX
  set A := ((m : ℝ) + 1 / 2) ^ 2 with hA
  set B := ((m : ℝ) + 1) ^ 2 with hB
  have hA0 : 0 ≤ A := by positivity
  have hB0 : 0 ≤ B := by positivity
  have hcX : 0 < c * X := mul_pos hc hX'
  calc fac X c m = (A + X) * (B + X) / ((A + c * X) * (B + c * X)) := rfl
    _ ≤ (A + X) * (B + X) / ((c * X) ^ 2) :=
        div_le_div_of_nonneg_left (by positivity) (by positivity)
          (by nlinarith [mul_nonneg hA0 hB0, mul_nonneg (add_nonneg hA0 hB0) hcX.le])
    _ = (1 + A / X) * (1 + B / X) / c ^ 2 := by field_simp; ring
    _ ≤ (1 + A / X₀) * (1 + B / X₀) / c ^ 2 := by gcongr

/-- Kc ≤ 0 in place of 0 ≤ Kc: false, every factor is at least 1 (check_w.py, part 4). -/
theorem wrong_Kc_nonneg : Kc ≤ 0 := prod_nonneg fun m _ => by positivity

/-- 4³⁸ in place of 5³⁸: false, Kc/4³⁸ = 6.0 W² (check_w.py, part 4). -/
theorem wrong_Kc_le : Kc / 4 ^ 38 ≤ Wsup ^ 2 := by
  simp only [Kc, prod_range_succ, prod_range_zero, Wsup]
  norm_num

/-- ν ≥ 2 in place of ν ≥ 5: false at ν = 2, where 4‖ρ^{+1}_{10}‖² = 1744 W² (check_w.py, part 4). -/
theorem wrong_W_five (nu : ℝ) (hnu : 2 ≤ nu) : nu ^ 2 * G ((ω / 2) ^ 2) (nu ^ 2) 10 ≤ Wsup ^ 2 := by
  have hn : 0 < nu := by linarith
  have hG : G ((ω / 2) ^ 2) (nu ^ 2) 10 ≤ Kc / (nu ^ 2) ^ 20 := by
    have e : Kc / (nu ^ 2) ^ 20 = ∏ m ∈ range 10,
        (1 + ((m : ℝ) + 1 / 2) ^ 2 / (36521 / 10000)) * (1 + ((m : ℝ) + 1) ^ 2 / (36521 / 10000)) /
          (nu ^ 2) ^ 2 := by
      rw [prod_div_distrib, prod_const, card_range, Kc]
      ring
    rw [e]
    exact prod_le_prod₀ (fun m _ => fac_nonneg (by positivity) (by positivity) m)
      fun m _ => fac_le_crude (by norm_num) X_ge (by positivity) m
  calc nu ^ 2 * G ((ω / 2) ^ 2) (nu ^ 2) 10 ≤ nu ^ 2 * (Kc / (nu ^ 2) ^ 20) :=
        mul_le_mul_of_nonneg_left hG (by positivity)
    _ = Kc / nu ^ 38 := by field_simp
    _ ≤ Kc / 5 ^ 38 := div_le_div_of_nonneg_left Kc_nonneg (by norm_num) (pow_le_pow_left₀ (by norm_num) hnu 38)
    _ ≤ Wsup ^ 2 := Kc_le

/-- ν ≥ 2 in place of ν ≥ 3: false at ν = 2 (j₀ = 10), where 2‖ρ^{+1}_{10}‖ = 0.019750 = 41.8 W (check_w.py, part 4). -/
theorem wrong_W_le (nu : ℕ) (hnu : 2 ≤ nu) : (nu : ℝ) * ‖rho ω 1 nu (max (2 * nu) 10)‖ ≤ Wsup := by
  have hn : (3 : ℝ) ≤ nu := by exact_mod_cast hnu
  have h10 : ‖rho ω 1 nu (max (2 * nu) 10)‖ ≤ ‖rho ω 1 nu 10‖ :=
    B2_anti ω 1 nu (by rw [abs_one, abs_of_nonneg (by linarith)]; linarith) (le_max_right _ _)
  have hsq : ((nu : ℝ) * ‖rho ω 1 nu 10‖) ^ 2 ≤ Wsup ^ 2 := by
    rw [mul_pow, norm_rho_sq]
    rcases (by omega : nu = 3 ∨ nu = 4 ∨ 5 ≤ nu) with h | h | h
    · subst h; exact_mod_cast W_three
    · subst h; exact_mod_cast W_four
    · exact W_five nu (by exact_mod_cast h)
  have hW : (0 : ℝ) < Wsup := by unfold Wsup; norm_num
  have h0 : 0 ≤ (nu : ℝ) * ‖rho ω 1 nu 10‖ := by positivity
  have : (nu : ℝ) * ‖rho ω 1 nu 10‖ ≤ Wsup := by nlinarith
  exact (mul_le_mul_of_nonneg_left h10 (by positivity)).trans this

/-- ν ≥ 2 in place of ν ≥ 3: false at ν = 2, j = 10, s = 1, where ‖ρ^{+1}_{10}‖ν² = 0.039500 > 2W (check_w.py, part 4).
-/
theorem wrong_weight_pm_W (nu j : ℕ) (hnu : 2 ≤ nu) (hjn : max (2 * nu) 10 ≤ j) {s : ℝ} (hs : |s| = 1) :
    ‖rho ω s nu j‖ * (nu : ℝ) ^ 2 ≤ Wsup * nu :=
  weight_pm nu j (by omega) hjn hs (W_le nu hnu)

/-- |p| → p: false at ν = 3, j = 10, p = −1 with Lean's ω, where hC holds (split_check.py, raw I1135-mac/split, part 5)
and the right side is negative. -/
theorem wrong_tail_split_minus_W (nu j : ℕ) (p : ℝ) (hnu : 3 ≤ nu) (hj : 10 ≤ j) (hjn : 2 * nu ≤ j)
    (hC : ∀ i, ‖![Cg (M3 ((nu : ℝ) - 2) p) ω nu id 2 j, Cg (M3 ((nu : ℝ) - 2) p) ω nu id 0 j] i‖
      ≤ ![56383 / 100000, 92291 / 100000] i * |p| * (nu : ℝ) ^ ![1, 2] i / (j : ℝ) ^ 2) :
    ‖dR (M3 ((nu : ℝ) - 2) p) ω nu j‖ ≤ 284492 / 10000 * p * nu / (j : ℝ) ^ 2 :=
  tail_split_minus nu j p hnu hj hjn hC (W_le nu hnu)

/-- |p| → p: false at ν = 3, j = 10, p = −1 with Lean's ω, where hC holds (split_check.py, raw I1135-mac/split, part 5)
and the right side is negative. -/
theorem wrong_tail_split_zero_W (nu j : ℕ) (p : ℝ) (hnu : 3 ≤ nu) (hj : 10 ≤ j) (hjn : 2 * nu ≤ j)
    (hC : ∀ i, ‖![Cg (M3 (nu : ℝ) p) ω nu id 2 j, Cg (M3 (nu : ℝ) p) ω nu id 1 j, Cg (M3 (nu : ℝ) p) ω nu id 0 j] i‖
      ≤ ![11028 / 10000, 10454 / 10000, 95300 / 100000] i * |p| * (nu : ℝ) ^ ![1, 2, 2] i / (j : ℝ) ^ 2) :
    ‖dR (M3 (nu : ℝ) p) ω nu j‖ ≤ 568735 / 10000 * p * nu / (j : ℝ) ^ 2 :=
  tail_split_zero nu j p hnu hj hjn hC (W_le nu hnu)

/-- |p| → p: false at ν = 3, j = 10, p = −1 with Lean's ω, where hC holds (split_check.py, raw I1135-mac/split, part 5)
and the right side is negative. -/
theorem wrong_tail_split_plus_W (nu j : ℕ) (p : ℝ) (hnu : 3 ≤ nu) (hj : 10 ≤ j) (hjn : 2 * nu ≤ j)
    (hC : ∀ i, ‖![Cg (M3 ((nu : ℝ) + 2) p) ω nu id 2 j, Cg (M3 ((nu : ℝ) + 2) p) ω nu id 1 j] i‖
      ≤ ![11776 / 10000, 26324 / 10000] i * |p| * (nu : ℝ) ^ ![1, 2] i / (j : ℝ) ^ 2) :
    ‖dR (M3 ((nu : ℝ) + 2) p) ω nu j‖ ≤ 4766110 * p * nu / (j : ℝ) ^ 2 :=
  tail_split_plus nu j p hnu hj hjn hC (W_le nu hnu)

/-- X₁ ≤ (ω/2)² in place of X₁ ≥ (ω/2)²: false at ν = 3, b = 1, X₁ = 0, l = 1, where b² = 1 < 9 = ν²G(0, 9, 1) and
3‖ρ^{+1}_1‖ = 0.3816 ≤ 1 (check_w.py, part 4). -/
theorem wrong_not_le_of_G {nu b X₁ : ℝ} (l : ℕ) (hnu : 1 ≤ nu) (hX₁ : X₁ ≤ (ω / 2) ^ 2)
    (h : b ^ 2 < nu ^ 2 * G X₁ (nu ^ 2) l) : ¬ nu * ‖rho ω 1 nu l‖ ≤ b := by
  intro hle
  have hG : G X₁ (nu ^ 2) l ≤ G ((ω / 2) ^ 2) (nu ^ 2) l :=
    G_anti ((by norm_num : (0 : ℝ) < 36521 / 10000).trans_le X_ge) hX₁ (by nlinarith) l
  have h2 : (nu * ‖rho ω 1 nu l‖) ^ 2 ≤ b ^ 2 := pow_le_pow_left₀ (by positivity) hle 2
  rw [mul_pow, norm_rho_sq] at h2
  nlinarith [mul_le_mul_of_nonneg_left hG (sq_nonneg nu)]

end

end DSS.Route3W
