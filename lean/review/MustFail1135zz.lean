import DSS

/-!
#1135: 22 mutated statements under the proof scripts of the true ones in `DSS/Route3HeadBound.lean` and
`DSS/Route3HeadChecks.lean` (the far range, the head checks and the whole bounds; the controls and the `chk_*` instances
are not copied: the controls are the mutations of those instances; FORMAL.md row 21). This file must NOT compile. From
`lean/`:

    lake env lean review/MustFail1135zz.lean      -- exit 1, with 28 errors (a script can fail at several steps)

It shows that those proof scripts do not close a false goal. Each mutated statement is false at the point its docstring
names. Made by the scratch script `mkreview1135zv.py`, which copies each true theorem and changes only its statement.
-/

namespace DSS.Route3HeadBound

open Finset DSS.Route3 DSS.Route3Interior DSS.Route3Split DSS.Route3HeadB7 DSS.Route3.HeadK

noncomputable section

/-- 3 in place of 2: false, L < 2.09. -/
theorem wrong_two_le_L : (3 : ℝ) ≤ (Lexp : ℝ) := by
  rw [show (Lexp : ℝ) = 208756851758619 / 100000000000000 by simp [Lexp]]; norm_num

/-- without L: false at N = P = 1, ν = 2, where G increases with ν. -/
theorem wrong_Gq_step (N P nu : ℝ) (hN : 0 ≤ N) (hP : 0 ≤ P) (hnu : 2 ≤ nu) :
    Gq N P (nu + 1) ≤ Gq N P nu := by
  have hg : gpoly (nu + 1) ≤ 2 * gpoly nu := by
    unfold gpoly WH; nlinarith
  have hg0 : 0 ≤ gpoly nu := by unfold gpoly WH; nlinarith
  have hA : 0 ≤ N * P * ((2 + T1H) ^ 2 / 8) := by unfold T1H; positivity
  have hW : 0 ≤ 27 * P / (2 * WL) := by unfold WL; positivity
  have hG0 : 0 ≤ Gq N P nu := by unfold Gq; have : 0 ≤ 2 * nu := by linarith
                                 positivity
  calc Gq N P (nu + 1) = N * P * ((2 + T1H) ^ 2 / 8) * gpoly (nu + 1) + 2 * (nu + 1) * (27 * P / (2 * WL)) := rfl
    _ ≤ N * P * ((2 + T1H) ^ 2 / 8) * (2 * gpoly nu) + 2 * (2 * nu) * (27 * P / (2 * WL)) :=
        add_le_add (mul_le_mul_of_nonneg_left hg hA) (mul_le_mul_of_nonneg_right (by linarith) hW)
    _ = 2 * Gq N P nu := by unfold Gq; ring
    _ ≤ (Lexp : ℝ) * Gq N P nu := mul_le_mul_of_nonneg_right two_le_L hG0

/-- L^{n₁} in place of L^n: false at N = P = 1, n₁ = 2, n = 3, Λ = G(2)/L², G(3) against G(2). -/
theorem wrong_Gq_le_pow (N P Λ : ℝ) (hN : 0 ≤ N) (hP : 0 ≤ P) (n1 : ℕ) (h2 : 2 ≤ n1)
    (hb : Gq N P n1 ≤ Λ * (Lexp : ℝ) ^ n1) {n : ℕ} (hn : n1 ≤ n) : Gq N P n ≤ Λ * (Lexp : ℝ) ^ n1 := by
  induction n, hn using Nat.le_induction with
  | base => exact hb
  | succ m hm ih =>
    have hL0 : (0 : ℝ) ≤ Lexp := le_trans (by norm_num) two_le_L
    push_cast
    calc Gq N P ((m : ℝ) + 1) ≤ (Lexp : ℝ) * Gq N P m := Gq_step N P m hN hP (by exact_mod_cast h2.trans hm)
      _ ≤ (Lexp : ℝ) * (Λ * (Lexp : ℝ) ^ m) := mul_le_mul_of_nonneg_left ih hL0
      _ = Λ * (Lexp : ℝ) ^ (m + 1) := by ring

/-- ν = 19 in place of 21: false by `control_base_minus`. -/
theorem wrong_base_minus : Gq 3 1 (19 : ℕ) ≤ 11013 / 1000000 * (Lexp : ℝ) ^ 19 := by
  rw [show (Lexp : ℝ) = 208756851758619 / 100000000000000 by simp [Lexp]]
  simp only [Gq, gpoly, WH, WL, T1H]; norm_num

/-- ν = 17 in place of 19: false by `control_base_zero`. -/
theorem wrong_base_zero : Gq 6 1 (17 : ℕ) ≤ 58818 / 1000000 * (Lexp : ℝ) ^ 17 := by
  rw [show (Lexp : ℝ) = 208756851758619 / 100000000000000 by simp [Lexp]]
  simp only [Gq, gpoly, WH, WL, T1H]; norm_num

/-- ν = 29 in place of 31: false by `control_base_plus`. -/
theorem wrong_base_plus : Gq 3 Psup (29 : ℕ) ≤ 33073 / 10000 * (Lexp : ℝ) ^ 29 := by
  rw [show (Lexp : ℝ) = 208756851758619 / 100000000000000 by simp [Lexp]]
  simp only [Gq, gpoly, WH, WL, T1H, Psup]; norm_num

/-- the sides exchanged: false at sh = 0, ν = 5, P = 1 (`rho_self`), where G = 5553.0 and H = 0.436437
(`check_head_arb.py`, `mutpoints.py`). -/
theorem wrong_Hmu_le_Gq (sh : ℤ) (hsh : |sh| ≤ 2) (nu : ℕ) (hnu : 5 ≤ nu) {P : ℝ} (hP1 : 1 ≤ P)
    (hP : ∀ l, ‖rho ω ((nu : ℝ) + sh) nu l‖ ≤ P) :
    Gq (trip nu ((nu : ℝ) + sh)).card P nu ≤ Hmu sh nu := by
  have hw0 := ω_pos
  have hw2 : ω ^ 2 ≤ 20 := by linarith [ω_sq_le]
  have hnu5 : (5 : ℝ) ≤ nu := by exact_mod_cast hnu
  have hnu3 : (3 : ℝ) ≤ nu := by linarith
  have hshR : |(sh : ℝ)| ≤ 2 := by rw [← Int.cast_abs]; exact_mod_cast hsh
  have hmu : |(nu : ℝ) + sh| ≤ nu + 2 := by
    refine (abs_add_le _ _).trans ?_
    rw [abs_of_nonneg (by positivity : (0 : ℝ) ≤ nu)]; linarith
  have hgap : (nu : ℝ) + sh ≠ nu → 1 ≤ |(nu : ℝ) - (nu + sh)| := by
    intro h
    have h0 : sh ≠ 0 := by rintro rfl; simp at h
    rw [show (nu : ℝ) - (nu + sh) = -(sh : ℝ) by ring, abs_neg, ← Int.cast_abs]
    exact_mod_cast Int.one_le_abs h0
  have hsum := sum_dR_le ω hw0 hw2 (1 : ℂ) (by simp) hnu3 hmu hgap hP1 hP (2 * nu - 1)
  have hn : ((2 * nu - 1 : ℕ) : ℝ) = 2 * nu - 1 := by
    rw [Nat.cast_sub (by omega)]; push_cast; ring
  rw [hn] at hsum
  unfold Hmu
  rw [max_eq_left (by omega : 10 ≤ 2 * nu), show 2 * nu = 2 * nu - 1 + 1 by omega]
  refine hsum.trans ?_
  have hwH : ω ≤ WH := by unfold WH; exact ω_le
  have hwL : WL ≤ ω := by unfold WL; exact ω_ge
  have ht1 : t ω 1 ≤ T1H := by rw [t_one]; unfold T1H; exact r0_le
  have ht0 : 0 ≤ t ω 1 := (t_pos ω 1).le
  have hA : (2 + t ω 1) ^ 2 / 8 ≤ (2 + T1H) ^ 2 / 8 :=
    div_le_div_of_nonneg_right (pow_le_pow_left₀ (by linarith) (by linarith) 2) (by norm_num)
  have hK : 0 ≤ ((trip nu ((nu : ℝ) + sh)).card : ℝ) * P := mul_nonneg (Nat.cast_nonneg _) (by linarith)
  have hc0 := c2_nonneg ω nu hw0.le (by positivity)
  have hpos : (0 : ℝ) < 2 * nu - 1 + 1 / 2 := by linarith
  have hfr0 : 0 ≤ 1 / ((2 * nu : ℝ) - 1 + 1 / 2) := by positivity
  have hfr2 : 1 / ((2 * nu : ℝ) - 1 + 1 / 2) ≤ 2 := by rw [div_le_iff₀ hpos]; linarith
  have hB0 : 0 ≤ 2 + 4 * (2 * (nu : ℝ) - 1) / 3 + c2 ω nu * (2 - 1 / (2 * (nu : ℝ) - 1 + 1 / 2)) := by
    have := mul_nonneg hc0 (by linarith : (0 : ℝ) ≤ 2 - 1 / (2 * (nu : ℝ) - 1 + 1 / 2))
    linarith
  have hB : 2 + 4 * (2 * (nu : ℝ) - 1) / 3 + c2 ω nu * (2 - 1 / (2 * (nu : ℝ) - 1 + 1 / 2)) ≤ gpoly nu := by
    have h1 : c2 ω nu * (2 - 1 / (2 * (nu : ℝ) - 1 + 1 / 2)) ≤ c2 ω nu * 2 :=
      mul_le_mul_of_nonneg_left (by linarith) hc0
    have hsq : ω ^ 2 ≤ WH ^ 2 := pow_le_pow_left₀ hw0.le hwH 2
    have h2 : c2 ω nu * 2 ≤ (2 * nu + 2) * WH + nu * (nu + 2) * WH ^ 2 / 4 := by
      unfold c2
      have e1 := mul_le_mul_of_nonneg_left hwH (by positivity : (0 : ℝ) ≤ 2 * nu + 2)
      have e2 := mul_le_mul_of_nonneg_left hsq (by positivity : (0 : ℝ) ≤ nu * (nu + 2) / 4)
      nlinarith
    unfold gpoly; linarith
  have hD : 27 * P / (2 * ω) ≤ 27 * P / (2 * WL) :=
    div_le_div_of_nonneg_left (by linarith) (by unfold WL; norm_num) (by linarith)
  have e1 : ((trip nu ((nu : ℝ) + sh)).card : ℝ) * P * ((2 + t ω 1) ^ 2 / 8)
        * (2 + 4 * (2 * (nu : ℝ) - 1) / 3 + c2 ω nu * (2 - 1 / (2 * (nu : ℝ) - 1 + 1 / 2)))
      ≤ ((trip nu ((nu : ℝ) + sh)).card : ℝ) * P * ((2 + T1H) ^ 2 / 8) * gpoly nu :=
    mul_le_mul (mul_le_mul_of_nonneg_left hA hK) hB hB0 (mul_nonneg hK (by unfold T1H; positivity))
  have e2 : (2 * (nu : ℝ) - 1 + 1) * (27 * P / (2 * ω)) ≤ 2 * nu * (27 * P / (2 * WL)) := by
    rw [show (2 * (nu : ℝ) - 1 + 1) = 2 * nu by ring]
    exact mul_le_mul_of_nonneg_left hD (by positivity)
  unfold Gq
  linarith

/-- L⁻ᵛ in place of Lᵛ: false at ν = 21, where 0.011013 L⁻²¹ < 3 · 10⁻⁹ and H = 0.0392152 (`check_head_arb.py`,
`mutpoints.py`). -/
theorem wrong_head_minus_far (nu : ℕ) (hnu : 21 ≤ nu) : Hmu (-2) nu ≤ 11013 / 1000000 * (Lexp : ℝ)⁻¹ ^ nu := by
  have h5 : (5 : ℝ) ≤ nu := by exact_mod_cast (show 5 ≤ nu by omega)
  have e : (nu : ℝ) + ((-2 : ℤ) : ℝ) = nu - 2 := by push_cast; ring
  have hP : ∀ l, ‖rho ω ((nu : ℝ) + ((-2 : ℤ) : ℝ)) nu l‖ ≤ 1 := fun l => by
    rw [e]; refine B2_le_one ω _ _ ?_ l
    rw [abs_of_nonneg (by linarith), abs_of_nonneg (by linarith)]; linarith
  refine (Hmu_le_Gq (-2) (by norm_num) nu (by omega) le_rfl hP).trans ?_
  rw [e, card_trip_minus, Nat.cast_ofNat]
  exact Gq_le_pow 3 1 _ (by norm_num) (by norm_num) 21 (by norm_num) base_minus hnu

/-- L⁻ᵛ in place of Lᵛ: false at ν = 19, where 0.058818 L⁻¹⁹ < 10⁻⁷ and H = 0.411916 (`check_head_arb.py`,
`mutpoints.py`). -/
theorem wrong_head_zero_far (nu : ℕ) (hnu : 19 ≤ nu) : Hmu 0 nu ≤ 58818 / 1000000 * (Lexp : ℝ)⁻¹ ^ nu := by
  have e : (nu : ℝ) + ((0 : ℤ) : ℝ) = nu := by push_cast; ring
  have hP : ∀ l, ‖rho ω ((nu : ℝ) + ((0 : ℤ) : ℝ)) nu l‖ ≤ 1 := fun l => by
    rw [e, rho_self, norm_one]
  refine (Hmu_le_Gq 0 (by norm_num) nu (by omega) le_rfl hP).trans ?_
  rw [e, card_trip_zero, Nat.cast_ofNat]
  exact Gq_le_pow 6 1 _ (by norm_num) (by norm_num) 19 (by norm_num) base_zero hnu

/-- L⁻ᵛ in place of Lᵛ: false at ν = 31, where 3.3073 L⁻³¹ < 10⁻⁹ and H = 13.6283 (`check_head_arb.py`, `mutpoints.py`).
-/
theorem wrong_head_plus_far (nu : ℕ) (hnu : 31 ≤ nu) : Hmu 2 nu ≤ 33073 / 10000 * (Lexp : ℝ)⁻¹ ^ nu := by
  have h5 : (5 : ℝ) ≤ nu := by exact_mod_cast (show 5 ≤ nu by omega)
  have e : (nu : ℝ) + ((2 : ℤ) : ℝ) = nu + 2 := by push_cast; ring
  have hP : ∀ l, ‖rho ω ((nu : ℝ) + ((2 : ℤ) : ℝ)) nu l‖ ≤ Psup := fun l => by
    rw [e]
    refine (B2_le_Plim ω _ _ ?_ l).trans (P_le nu (by linarith))
    rw [abs_of_nonneg (by linarith), abs_of_nonneg (by linarith)]; linarith
  refine (Hmu_le_Gq 2 (by norm_num) nu (by omega) (by unfold Psup; norm_num) hP).trans ?_
  rw [e, card_trip_plus, Nat.cast_ofNat]
  exact Gq_le_pow 3 Psup _ (by norm_num) (by unfold Psup; norm_num) 31 (by norm_num) base_plus hnu

end

end DSS.Route3HeadBound

namespace DSS.Route3HeadBound

open DSS.Route3 DSS.Route3.HeadK

/-- half the bound: false at ν = 3, sh = −2, num/den = 11013/10⁶ (`chk_minus_3`), where 0.0055065 L³ < 1/10 < H
(`control_head_tenth`). -/
theorem wrong_chk_le {nu : ℕ} {sh : ℤ} {num den : ℕ} (hden : 0 < den) (h : chk nu sh num den = true) :
    Hmu sh nu ≤ (num : ℝ) / den / 2 * (Lexp : ℝ) ^ nu := chk_sound nu sh num den hden h

/-- one unit lower: false at ν = 3 by `control_head_unit`. -/
theorem wrong_head_minus_L (nu : ℕ) (hodd : Odd nu) (h3 : 3 ≤ nu) :
    Hmu (-2) nu ≤ 11012 / 1000000 * (Lexp : ℝ) ^ nu := by
  rcases lt_or_ge nu 21 with h | h
  · have key := @chk_le nu (-2) 11013 1000000 (by norm_num)
    push_cast at key
    apply key
    obtain ⟨k, rfl⟩ := hodd
    have hk1 : 1 ≤ k := by omega
    have hk2 : k ≤ 9 := by omega
    interval_cases k
    exacts [chk_minus_3, chk_minus_5, chk_minus_7, chk_minus_9, chk_minus_11, chk_minus_13, chk_minus_15,
      chk_minus_17, chk_minus_19]
  · exact head_minus_far nu h

/-- a tenth: false at ν = 3, where H = 0.535097 (`check_head_arb.py`) and 0.0058818 L³ = 0.0535097 (`mutpoints.py`). -/
theorem wrong_head_zero_L (nu : ℕ) (hodd : Odd nu) (h3 : 3 ≤ nu) :
    Hmu 0 nu ≤ 58818 / 10000000 * (Lexp : ℝ) ^ nu := by
  rcases lt_or_ge nu 19 with h | h
  · have key := @chk_le nu 0 58818 1000000 (by norm_num)
    push_cast at key
    apply key
    obtain ⟨k, rfl⟩ := hodd
    have hk1 : 1 ≤ k := by omega
    have hk2 : k ≤ 8 := by omega
    interval_cases k
    exacts [chk_zero_3, chk_zero_5, chk_zero_7, chk_zero_9, chk_zero_11, chk_zero_13, chk_zero_15,
      chk_zero_17]
  · exact head_zero_far nu h

/-- a tenth: false at ν = 3, where H = 30.0880 (`check_head_arb.py`) and 0.33073 L³ = 3.00882 (`mutpoints.py`). -/
theorem wrong_head_plus_L (nu : ℕ) (hodd : Odd nu) (h3 : 3 ≤ nu) :
    Hmu 2 nu ≤ 33073 / 100000 * (Lexp : ℝ) ^ nu := by
  rcases lt_or_ge nu 31 with h | h
  · have key := @chk_le nu 2 33073 10000 (by norm_num)
    push_cast at key
    apply key
    obtain ⟨k, rfl⟩ := hodd
    have hk1 : 1 ≤ k := by omega
    have hk2 : k ≤ 14 := by omega
    interval_cases k
    exacts [chk_plus_3, chk_plus_5, chk_plus_7, chk_plus_9, chk_plus_11, chk_plus_13, chk_plus_15,
      chk_plus_17, chk_plus_19, chk_plus_21, chk_plus_23, chk_plus_25, chk_plus_27, chk_plus_29]
  · exact head_plus_far nu h

/-- 0.735 in place of 0.736: false at Λ = 1, ν = 1, e^0.735 < 2.0855 < L. -/
theorem wrong_L_le_exp (Λ : ℝ) (hΛ : 0 ≤ Λ) (nu : ℕ) : Λ * (Lexp : ℝ) ^ nu ≤ Λ * Real.exp (735 / 1000 * nu) :=
  mul_le_mul_of_nonneg_left (Lpow_le nu) hΛ

/-- a tenth: false at ν = 3, 0.0011013 e^2.208 < 1/10 < H (`control_head_tenth`). -/
theorem wrong_head_minus_le (nu : ℕ) (hodd : Odd nu) (h3 : 3 ≤ nu) :
    Hmu (-2) nu ≤ 11013 / 10000000 * Real.exp (736 / 1000 * nu) :=
  (head_minus_L nu hodd h3).trans (L_le_exp _ (by norm_num) nu)

/-- a tenth: false at ν = 3, where H = 0.535097 (`check_head_arb.py`) and 0.0058818 e^2.208 = 0.0535097
(`mutpoints.py`). -/
theorem wrong_head_zero_le (nu : ℕ) (hodd : Odd nu) (h3 : 3 ≤ nu) :
    Hmu 0 nu ≤ 58818 / 10000000 * Real.exp (736 / 1000 * nu) :=
  (head_zero_L nu hodd h3).trans (L_le_exp _ (by norm_num) nu)

/-- a tenth: false at ν = 3, where H = 30.0880 (`check_head_arb.py`) and 0.33073 e^2.208 = 3.00882 (`mutpoints.py`). -/
theorem wrong_head_plus_le (nu : ℕ) (hodd : Odd nu) (h3 : 3 ≤ nu) :
    Hmu 2 nu ≤ 33073 / 100000 * Real.exp (736 / 1000 * nu) :=
  (head_plus_L nu hodd h3).trans (L_le_exp _ (by norm_num) nu)

/-- ν ≥ 1 in place of ν ≥ 3: false at Λh = Λw = 1, C = 0, T = 0, H = 3 at ν = 1 and 0 elsewhere, 3 against e^0.736. -/
theorem wrong_whole_of_L (Λh Λw C : ℝ) (H T : ℕ → ℝ) (hC : 0 ≤ C) (hΛw : 0 ≤ Λw) (hΛ : Λh ≤ Λw)
    (hH : ∀ nu, Odd nu → 3 ≤ nu → H nu ≤ Λh * (Lexp : ℝ) ^ nu)
    (hT : ∀ nu, 3 ≤ nu → T nu ≤ C * nu / (((max (2 * nu) 10 : ℕ) : ℝ) - 1))
    (h3 : Λh * (Lexp : ℝ) ^ 3 + C * 3 / 9 ≤ Λw * (Lexp : ℝ) ^ 3) (hfar : C ≤ (Λw - Λh) * (Lexp : ℝ) ^ 5)
    (nu : ℕ) (hodd : Odd nu) (hnu : 1 ≤ nu) : H nu + T nu ≤ Λw * Real.exp (736 / 1000 * nu) := by
  refine le_trans ?_ (L_le_exp Λw hΛw nu)
  have hHn := hH nu hodd hnu
  have hTn := hT nu hnu
  rcases (show nu = 3 ∨ 5 ≤ nu by obtain ⟨k, rfl⟩ := hodd; omega) with rfl | h5
  · norm_num at hTn
    linarith
  · have hj : (((max (2 * nu) 10 : ℕ) : ℝ) - 1) = 2 * nu - 1 := by
      rw [max_eq_left (by omega)]; push_cast; ring
    have hnu5 : (5 : ℝ) ≤ nu := by exact_mod_cast h5
    have hT1 : T nu ≤ C := by
      rw [hj] at hTn
      refine hTn.trans ?_
      rw [div_le_iff₀ (by linarith)]
      nlinarith
    have hL1 : (1 : ℝ) ≤ Lexp := le_trans (by norm_num) two_le_L
    have hLp : (Lexp : ℝ) ^ 5 ≤ (Lexp : ℝ) ^ nu := pow_le_pow_right₀ hL1 h5
    have := mul_le_mul_of_nonneg_left hLp (by linarith : 0 ≤ Λw - Λh)
    nlinarith

/-- a tenth: false at ν = 3 with T at its bound, T(3) = 9.48 > 0.10534 e^2.208. -/
theorem wrong_whole_minus_le (T : ℕ → ℝ)
    (hT : ∀ nu, 3 ≤ nu → T nu ≤ (284492 / 10000 : ℚ) * nu / (((max (2 * nu) 10 : ℕ) : ℝ) - 1)) (nu : ℕ)
    (hodd : Odd nu) (h3 : 3 ≤ nu) : Hmu (-2) nu + T nu ≤ 10534 / 100000 * Real.exp (736 / 1000 * nu) := by
  have hT' : ∀ n, 3 ≤ n → T n ≤ (284492 / 10000 : ℝ) * n / (((max (2 * n) 10 : ℕ) : ℝ) - 1) := fun n hn => by
    have h := hT n hn
    push_cast at h ⊢
    exact h
  refine whole_of_L (11013 / 1000000) (10534 / 10000) (284492 / 10000) (Hmu (-2)) T (by norm_num) (by norm_num)
    (by norm_num) head_minus_L
    hT' ?_ ?_ nu hodd h3 <;>
  · rw [show (Lexp : ℝ) = 208756851758619 / 100000000000000 by simp [Lexp]]; norm_num

/-- a tenth: false at ν = 3 with T at its bound, T(3) = 18.96 > 0.21427 e^2.208. -/
theorem wrong_whole_zero_le (T : ℕ → ℝ)
    (hT : ∀ nu, 3 ≤ nu → T nu ≤ (568735 / 10000 : ℚ) * nu / (((max (2 * nu) 10 : ℕ) : ℝ) - 1)) (nu : ℕ)
    (hodd : Odd nu) (h3 : 3 ≤ nu) : Hmu 0 nu + T nu ≤ 21427 / 100000 * Real.exp (736 / 1000 * nu) := by
  have hT' : ∀ n, 3 ≤ n → T n ≤ (568735 / 10000 : ℝ) * n / (((max (2 * n) 10 : ℕ) : ℝ) - 1) := fun n hn => by
    have h := hT n hn
    push_cast at h ⊢
    exact h
  refine whole_of_L (58818 / 1000000) (21427 / 10000) (568735 / 10000) (Hmu 0) T (by norm_num) (by norm_num)
    (by norm_num) head_zero_L
    hT' ?_ ?_ nu hodd h3 <;>
  · rw [show (Lexp : ℝ) = 208756851758619 / 100000000000000 by simp [Lexp]]; norm_num

/-- a tenth: false at ν = 3 with T at its bound, T(3) = 1588703 > 17464 e^2.208. -/
theorem wrong_whole_plus_le (T : ℕ → ℝ)
    (hT : ∀ nu, 3 ≤ nu → T nu ≤ (4766110 : ℚ) * nu / (((max (2 * nu) 10 : ℕ) : ℝ) - 1)) (nu : ℕ)
    (hodd : Odd nu) (h3 : 3 ≤ nu) : Hmu 2 nu + T nu ≤ 17464 * Real.exp (736 / 1000 * nu) := by
  have hT' : ∀ n, 3 ≤ n → T n ≤ (4766110 : ℝ) * n / (((max (2 * n) 10 : ℕ) : ℝ) - 1) := fun n hn => by
    have h := hT n hn
    push_cast at h ⊢
    exact h
  refine whole_of_L (33073 / 10000) (174640) (4766110) (Hmu 2) T (by norm_num) (by norm_num) (by norm_num) head_plus_L
    hT' ?_ ?_ nu hodd h3 <;>
  · rw [show (Lexp : ℝ) = 208756851758619 / 100000000000000 by simp [Lexp]]; norm_num

end DSS.Route3HeadBound
