import DSS.Route3HeadBound

/-!
# P6 route 3: the head enclosures proved (notes/P6_route3.md §11, #1135)

The head H_μ(ν) = Σ_{j<j₀} ‖ΔR_j/K_ν‖ of the model `M3 μ 1` (`Route3HeadKernel.Hmu`, from `Route3Split.dR`) is at most
Λ^head e^{0.736ν} for every odd ν ≥ 3, with the constants of `Route3Head` and without its `HeadEnclOK`. For odd ν below
the closed form's range the kernel evaluates H on fixed-point balls (`chk_*`, `decide +kernel`, read through
`chk_sound`); from ν = 21, 19 and 31 on, `Route3HeadBound` bounds it by B7's closed form.

What is proved, for every odd ν ≥ 3:

1. `head_minus_le`, `head_zero_le`, `head_plus_le`: H_{ν−2}(ν) ≤ 0.011013 e^{0.736ν}, H_ν(ν) ≤ 0.058818 e^{0.736ν},
   H_{ν+2}(ν) ≤ 3.3073 e^{0.736ν}.
2. `whole_minus_le`, `whole_zero_le`, `whole_plus_le`: with §10's tail T_ν ≤ C ν/(j₀ − 1) as a hypothesis, as in
   `Route3Head.whole_*`, H + T ≤ Λ^whole e^{0.736ν}.

The controls are false statements proved false by the kernel's lower ends (`above_sound`): H_{ν−2}(3) ≤ 0.1, and
H_{ν−2}(3) ≤ 0.011012 L³, the head check at ν = 3 one unit below its constant.
-/

namespace DSS.Route3HeadBound

open DSS.Route3 DSS.Route3.HeadK

theorem chk_minus_3 : chk 3 (-2) 11013 1000000 = true := by decide +kernel
theorem chk_minus_5 : chk 5 (-2) 11013 1000000 = true := by decide +kernel
theorem chk_minus_7 : chk 7 (-2) 11013 1000000 = true := by decide +kernel
theorem chk_minus_9 : chk 9 (-2) 11013 1000000 = true := by decide +kernel
theorem chk_minus_11 : chk 11 (-2) 11013 1000000 = true := by decide +kernel
theorem chk_minus_13 : chk 13 (-2) 11013 1000000 = true := by decide +kernel
theorem chk_minus_15 : chk 15 (-2) 11013 1000000 = true := by decide +kernel
theorem chk_minus_17 : chk 17 (-2) 11013 1000000 = true := by decide +kernel
theorem chk_minus_19 : chk 19 (-2) 11013 1000000 = true := by decide +kernel

theorem chk_zero_3 : chk 3 (0) 58818 1000000 = true := by decide +kernel
theorem chk_zero_5 : chk 5 (0) 58818 1000000 = true := by decide +kernel
theorem chk_zero_7 : chk 7 (0) 58818 1000000 = true := by decide +kernel
theorem chk_zero_9 : chk 9 (0) 58818 1000000 = true := by decide +kernel
theorem chk_zero_11 : chk 11 (0) 58818 1000000 = true := by decide +kernel
theorem chk_zero_13 : chk 13 (0) 58818 1000000 = true := by decide +kernel
theorem chk_zero_15 : chk 15 (0) 58818 1000000 = true := by decide +kernel
theorem chk_zero_17 : chk 17 (0) 58818 1000000 = true := by decide +kernel

theorem chk_plus_3 : chk 3 (2) 33073 10000 = true := by decide +kernel
theorem chk_plus_5 : chk 5 (2) 33073 10000 = true := by decide +kernel
theorem chk_plus_7 : chk 7 (2) 33073 10000 = true := by decide +kernel
theorem chk_plus_9 : chk 9 (2) 33073 10000 = true := by decide +kernel
theorem chk_plus_11 : chk 11 (2) 33073 10000 = true := by decide +kernel
theorem chk_plus_13 : chk 13 (2) 33073 10000 = true := by decide +kernel
theorem chk_plus_15 : chk 15 (2) 33073 10000 = true := by decide +kernel
theorem chk_plus_17 : chk 17 (2) 33073 10000 = true := by decide +kernel
theorem chk_plus_19 : chk 19 (2) 33073 10000 = true := by decide +kernel
theorem chk_plus_21 : chk 21 (2) 33073 10000 = true := by decide +kernel
theorem chk_plus_23 : chk 23 (2) 33073 10000 = true := by decide +kernel
theorem chk_plus_25 : chk 25 (2) 33073 10000 = true := by decide +kernel
theorem chk_plus_27 : chk 27 (2) 33073 10000 = true := by decide +kernel
theorem chk_plus_29 : chk 29 (2) 33073 10000 = true := by decide +kernel
/-- Control: H_{ν−2}(3) > 1/10. -/
theorem control_head_tenth : ¬ Hmu (-2) 3 ≤ 1 / 10 := by
  have h := above_sound 3 (-2) 1 10 (by norm_num) (by decide +kernel)
  push_cast at h
  exact not_le.2 h

/-- Control: H_{ν−2}(3) > 0.011012 L³, one unit below the head constant. -/
theorem control_head_unit : ¬ Hmu (-2) 3 ≤ 11012 / 1000000 * (Lexp : ℝ) ^ 3 := by
  have h := above_sound 3 (-2) (11012 * 208756851758619 ^ 3) (1000000 * 100000000000000 ^ 3) (by norm_num)
    (by decide +kernel)
  rw [show (Lexp : ℝ) = 208756851758619 / 100000000000000 by simp [Lexp]]
  push_cast at h
  refine not_le.2 (lt_of_eq_of_lt ?_ h)
  ring

theorem chk_le {nu : ℕ} {sh : ℤ} {num den : ℕ} (hden : 0 < den) (h : chk nu sh num den = true) :
    Hmu sh nu ≤ (num : ℝ) / den * (Lexp : ℝ) ^ nu := chk_sound nu sh num den hden h

theorem head_minus_L (nu : ℕ) (hodd : Odd nu) (h3 : 3 ≤ nu) :
    Hmu (-2) nu ≤ 11013 / 1000000 * (Lexp : ℝ) ^ nu := by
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

theorem head_zero_L (nu : ℕ) (hodd : Odd nu) (h3 : 3 ≤ nu) :
    Hmu 0 nu ≤ 58818 / 1000000 * (Lexp : ℝ) ^ nu := by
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

theorem head_plus_L (nu : ℕ) (hodd : Odd nu) (h3 : 3 ≤ nu) :
    Hmu 2 nu ≤ 33073 / 10000 * (Lexp : ℝ) ^ nu := by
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

theorem L_le_exp (Λ : ℝ) (hΛ : 0 ≤ Λ) (nu : ℕ) : Λ * (Lexp : ℝ) ^ nu ≤ Λ * Real.exp (736 / 1000 * nu) :=
  mul_le_mul_of_nonneg_left (Lpow_le nu) hΛ

/-- **The head, μ = ν − 2.** For every odd ν ≥ 3, H_{ν−2}(ν) ≤ 0.011013 e^{0.736ν}. -/
theorem head_minus_le (nu : ℕ) (hodd : Odd nu) (h3 : 3 ≤ nu) :
    Hmu (-2) nu ≤ 11013 / 1000000 * Real.exp (736 / 1000 * nu) :=
  (head_minus_L nu hodd h3).trans (L_le_exp _ (by norm_num) nu)

/-- **The head, μ = ν.** H_ν(ν) ≤ 0.058818 e^{0.736ν}. -/
theorem head_zero_le (nu : ℕ) (hodd : Odd nu) (h3 : 3 ≤ nu) :
    Hmu 0 nu ≤ 58818 / 1000000 * Real.exp (736 / 1000 * nu) :=
  (head_zero_L nu hodd h3).trans (L_le_exp _ (by norm_num) nu)

/-- **The head, μ = ν + 2.** H_{ν+2}(ν) ≤ 3.3073 e^{0.736ν}. -/
theorem head_plus_le (nu : ℕ) (hodd : Odd nu) (h3 : 3 ≤ nu) :
    Hmu 2 nu ≤ 33073 / 10000 * Real.exp (736 / 1000 * nu) :=
  (head_plus_L nu hodd h3).trans (L_le_exp _ (by norm_num) nu)

/-- H ≤ Λh L^ν and T ≤ C ν/(j₀ − 1) give H + T ≤ Λw e^{0.736ν}: at ν = 3 by the stated check, and for ν ≥ 5
through ν/(2ν − 1) ≤ 1 and C ≤ (Λw − Λh) L⁵. -/
theorem whole_of_L (Λh Λw C : ℝ) (H T : ℕ → ℝ) (hC : 0 ≤ C) (hΛw : 0 ≤ Λw) (hΛ : Λh ≤ Λw)
    (hH : ∀ nu, Odd nu → 3 ≤ nu → H nu ≤ Λh * (Lexp : ℝ) ^ nu)
    (hT : ∀ nu, 3 ≤ nu → T nu ≤ C * nu / (((max (2 * nu) 10 : ℕ) : ℝ) - 1))
    (h3 : Λh * (Lexp : ℝ) ^ 3 + C * 3 / 9 ≤ Λw * (Lexp : ℝ) ^ 3) (hfar : C ≤ (Λw - Λh) * (Lexp : ℝ) ^ 5)
    (nu : ℕ) (hodd : Odd nu) (hnu : 3 ≤ nu) : H nu + T nu ≤ Λw * Real.exp (736 / 1000 * nu) := by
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

/-- **The whole Darboux sum, μ = ν − 2.** With the tail T_ν ≤ 28.4492 ν/(j₀ − 1) (§10, `tail_minus` and
`tail_sum`), H + T ≤ 1.0534 e^{0.736ν} for every odd ν ≥ 3. -/
theorem whole_minus_le (T : ℕ → ℝ)
    (hT : ∀ nu, 3 ≤ nu → T nu ≤ (284492 / 10000 : ℚ) * nu / (((max (2 * nu) 10 : ℕ) : ℝ) - 1)) (nu : ℕ)
    (hodd : Odd nu) (h3 : 3 ≤ nu) : Hmu (-2) nu + T nu ≤ 10534 / 10000 * Real.exp (736 / 1000 * nu) := by
  have hT' : ∀ n, 3 ≤ n → T n ≤ (284492 / 10000 : ℝ) * n / (((max (2 * n) 10 : ℕ) : ℝ) - 1) := fun n hn => by
    have h := hT n hn
    push_cast at h ⊢
    exact h
  refine whole_of_L (11013 / 1000000) (10534 / 10000) (284492 / 10000) (Hmu (-2)) T (by norm_num) (by norm_num)
    (by norm_num) head_minus_L hT' ?_ ?_ nu hodd h3 <;>
  · rw [show (Lexp : ℝ) = 208756851758619 / 100000000000000 by simp [Lexp]]; norm_num

/-- **The whole Darboux sum, μ = ν.** H + T ≤ 2.1427 e^{0.736ν}, with C_ν = 56.8735. -/
theorem whole_zero_le (T : ℕ → ℝ)
    (hT : ∀ nu, 3 ≤ nu → T nu ≤ (568735 / 10000 : ℚ) * nu / (((max (2 * nu) 10 : ℕ) : ℝ) - 1)) (nu : ℕ)
    (hodd : Odd nu) (h3 : 3 ≤ nu) : Hmu 0 nu + T nu ≤ 21427 / 10000 * Real.exp (736 / 1000 * nu) := by
  have hT' : ∀ n, 3 ≤ n → T n ≤ (568735 / 10000 : ℝ) * n / (((max (2 * n) 10 : ℕ) : ℝ) - 1) := fun n hn => by
    have h := hT n hn
    push_cast at h ⊢
    exact h
  refine whole_of_L (58818 / 1000000) (21427 / 10000) (568735 / 10000) (Hmu 0) T (by norm_num) (by norm_num)
    (by norm_num) head_zero_L hT' ?_ ?_ nu hodd h3 <;>
  · rw [show (Lexp : ℝ) = 208756851758619 / 100000000000000 by simp [Lexp]]; norm_num

/-- **The whole Darboux sum, μ = ν + 2.** H + T ≤ 1.7464×10⁵ e^{0.736ν}, with C_{ν+2} = 4.76611×10⁶. -/
theorem whole_plus_le (T : ℕ → ℝ)
    (hT : ∀ nu, 3 ≤ nu → T nu ≤ (4766110 : ℚ) * nu / (((max (2 * nu) 10 : ℕ) : ℝ) - 1)) (nu : ℕ)
    (hodd : Odd nu) (h3 : 3 ≤ nu) : Hmu 2 nu + T nu ≤ 174640 * Real.exp (736 / 1000 * nu) := by
  have hT' : ∀ n, 3 ≤ n → T n ≤ (4766110 : ℝ) * n / (((max (2 * n) 10 : ℕ) : ℝ) - 1) := fun n hn => by
    have h := hT n hn
    push_cast at h ⊢
    exact h
  refine whole_of_L (33073 / 10000) (174640) (4766110) (Hmu 2) T (by norm_num) (by norm_num) (by norm_num) head_plus_L
    hT' ?_ ?_ nu hodd h3 <;>
  · rw [show (Lexp : ℝ) = 208756851758619 / 100000000000000 by simp [Lexp]]; norm_num

end DSS.Route3HeadBound
