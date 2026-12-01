import DSS.Route3HeadData

/-! # P6 route 3, the head j < 2ν (notes/P6_route3.md §11, #1135)

H_μ(ν) = Σ_{j<j₀} |ΔR_j/K_ν|/|p| is a finite sum, enclosed in ball arithmetic for odd ν = 3..99
(`Route3HeadData`) and bounded by lemma B7's closed form beyond. Both stay outside Lean as `HeadEnclOK`. Lean
checks the final test (`head_minus`, `head_zero`, `head_plus`): every entry is at most Λ L^ν with L ≤ e^{0.736} from
its Taylor sum (`Lexp_le`), the entries' ν are exactly the odd 3..99 (`oddNu`), and the beyond-bound is at most Λ.
With §10's tail as a hypothesis, the whole Darboux sum is at most Λ_whole e^{0.736ν} (`whole_minus`, `whole_zero`,
`whole_plus`). The controls show each check failing one unit below its constant, and the cover failing without its
first entry. -/

namespace DSS.Route3

open Finset

/-- L = 2.08756851758619, a lower bound of e^{0.736} (its Taylor sum to order 19). -/
def Lexp : ℚ := 208756851758619 / 100000000000000

theorem Lexp_pos : (0 : ℝ) < Lexp := by norm_num [Lexp]

theorem Lexp_le : (Lexp : ℝ) ≤ Real.exp (736 / 1000) := by
  refine le_trans ?_ (Real.sum_le_exp_of_nonneg (by norm_num) 20)
  norm_num [Lexp, Finset.sum_range_succ, Nat.factorial]

theorem Lpow_le (n : ℕ) : (Lexp : ℝ) ^ n ≤ Real.exp (736 / 1000 * n) := by
  rw [mul_comm, Real.exp_nat_mul]
  exact pow_le_pow_left₀ Lexp_pos.le Lexp_le n

/-- The odd ν from 3 to 99. -/
def oddNu : List ℕ := (List.range 49).map fun i => 2 * i + 3

theorem mem_oddNu (nu : ℕ) (hodd : Odd nu) (h3 : 3 ≤ nu) (h99 : nu ≤ 99) : nu ∈ oddNu := by
  obtain ⟨k, rfl⟩ := hodd
  exact List.mem_map.2 ⟨k - 1, List.mem_range.2 (by omega), by omega⟩

/-- Every entry (ν, h) has h ≤ Λ L^ν. -/
def headCheck (Λ : ℚ) (l : List (ℕ × ℚ)) : Bool := l.all fun e => decide (e.2 ≤ Λ * Lexp ^ e.1)

/-- Every entry has h + C ν/(j₀ − 1) ≤ Λ L^ν, with j₀ = max(2ν, 10). -/
def wholeCheck (Λ C : ℚ) (l : List (ℕ × ℚ)) : Bool :=
  l.all fun e => decide (e.2 + C * e.1 / ((max (2 * e.1) 10 : ℕ) - 1 : ℚ) ≤ Λ * Lexp ^ e.1)

/-- What the head's enclosures assert: H ν ≤ h for each saved entry (ν, h) (route3_head.py, arb), and
H ν ≤ beyond · e^{0.736ν} for odd ν ≥ 101 (lemma B7's closed form, decreasing in ν, by hand; its value at ν = 101
in arb). -/
def HeadEnclOK (l : List (ℕ × ℚ)) (beyond : ℚ) (H : ℕ → ℝ) : Prop :=
  (∀ e ∈ l, H e.1 ≤ e.2) ∧ ∀ nu, Odd nu → 101 ≤ nu → H nu ≤ beyond * Real.exp (736 / 1000 * nu)

theorem entry_of_cover (l : List (ℕ × ℚ)) (hcov : l.map Prod.fst = oddNu) (nu : ℕ) (hodd : Odd nu)
    (h3 : 3 ≤ nu) (h99 : nu ≤ 99) : ∃ h, (nu, h) ∈ l := by
  have : nu ∈ l.map Prod.fst := hcov ▸ mem_oddNu nu hodd h3 h99
  obtain ⟨⟨a, b⟩, hm, rfl⟩ := List.mem_map.1 this
  exact ⟨b, hm⟩

theorem odd_ge_101 (nu : ℕ) (hodd : Odd nu) (h : 99 < nu) : 101 ≤ nu := by
  obtain ⟨k, rfl⟩ := hodd; omega

theorem head_le (l : List (ℕ × ℚ)) (Λ beyond : ℚ) (H : ℕ → ℝ) (hcov : l.map Prod.fst = oddNu)
    (hchk : headCheck Λ l = true) (hΛ : 0 ≤ Λ) (hb : beyond ≤ Λ) (hE : HeadEnclOK l beyond H) (nu : ℕ)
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

theorem whole_le (l : List (ℕ × ℚ)) (Λ C beyond : ℚ) (H T : ℕ → ℝ) (hcov : l.map Prod.fst = oddNu)
    (hchk : wholeCheck Λ C l = true) (hΛ : 0 ≤ Λ) (hC : 0 ≤ C) (hb : beyond ≤ Λ)
    (hfar : C ≤ (Λ - beyond) * Lexp ^ 101) (hE : HeadEnclOK l beyond H)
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

/-- **The head, μ = ν − 2.** For every odd ν ≥ 3, H_{ν−2}(ν) ≤ 0.011013 e^{0.736ν}. -/
theorem head_minus (H : ℕ → ℝ) (hE : HeadEnclOK headMinus beyondMinus H) (nu : ℕ) (hodd : Odd nu)
    (h3 : 3 ≤ nu) : H nu ≤ 11013 / 1000000 * Real.exp (736 / 1000 * nu) := by
  have := head_le headMinus (11013 / 1000000) _ H (by decide +kernel) (by decide +kernel) (by norm_num)
    (by norm_num [beyondMinus]) hE nu hodd h3
  push_cast at this
  exact this

/-- **The head, μ = ν.** H_ν(ν) ≤ 0.058818 e^{0.736ν}. -/
theorem head_zero (H : ℕ → ℝ) (hE : HeadEnclOK headZero beyondZero H) (nu : ℕ) (hodd : Odd nu)
    (h3 : 3 ≤ nu) : H nu ≤ 58818 / 1000000 * Real.exp (736 / 1000 * nu) := by
  have := head_le headZero (58818 / 1000000) _ H (by decide +kernel) (by decide +kernel) (by norm_num)
    (by norm_num [beyondZero]) hE nu hodd h3
  push_cast at this
  exact this

/-- **The head, μ = ν + 2.** H_{ν+2}(ν) ≤ 3.3073 e^{0.736ν}. -/
theorem head_plus (H : ℕ → ℝ) (hE : HeadEnclOK headPlus beyondPlus H) (nu : ℕ) (hodd : Odd nu)
    (h3 : 3 ≤ nu) : H nu ≤ 33073 / 10000 * Real.exp (736 / 1000 * nu) := by
  have := head_le headPlus (33073 / 10000) _ H (by decide +kernel) (by decide +kernel) (by norm_num)
    (by norm_num [beyondPlus]) hE nu hodd h3
  push_cast at this
  exact this

/-- **The whole Darboux sum, μ = ν − 2.** With the tail T_ν ≤ 28.4492 ν/(j₀ − 1) (§10, `tail_minus` and
`tail_sum`), H + T ≤ 1.0534 e^{0.736ν} for every odd ν ≥ 3. -/
theorem whole_minus (H T : ℕ → ℝ) (hE : HeadEnclOK headMinus beyondMinus H)
    (hT : ∀ nu, 3 ≤ nu → T nu ≤ (284492 / 10000 : ℚ) * nu / (((max (2 * nu) 10 : ℕ) : ℝ) - 1)) (nu : ℕ)
    (hodd : Odd nu) (h3 : 3 ≤ nu) : H nu + T nu ≤ 10534 / 10000 * Real.exp (736 / 1000 * nu) := by
  have := whole_le headMinus (10534 / 10000) (284492 / 10000) _ H T (by decide +kernel) (by decide +kernel)
    (by norm_num) (by norm_num) (by norm_num [beyondMinus]) (by decide +kernel) hE hT nu hodd h3
  push_cast at this
  exact this

/-- **The whole Darboux sum, μ = ν.** H + T ≤ 2.1427 e^{0.736ν}, with C_ν = 56.8735. -/
theorem whole_zero (H T : ℕ → ℝ) (hE : HeadEnclOK headZero beyondZero H)
    (hT : ∀ nu, 3 ≤ nu → T nu ≤ (568735 / 10000 : ℚ) * nu / (((max (2 * nu) 10 : ℕ) : ℝ) - 1)) (nu : ℕ)
    (hodd : Odd nu) (h3 : 3 ≤ nu) : H nu + T nu ≤ 21427 / 10000 * Real.exp (736 / 1000 * nu) := by
  have := whole_le headZero (21427 / 10000) (568735 / 10000) _ H T (by decide +kernel) (by decide +kernel)
    (by norm_num) (by norm_num) (by norm_num [beyondZero]) (by decide +kernel) hE hT nu hodd h3
  push_cast at this
  exact this

/-- **The whole Darboux sum, μ = ν + 2.** H + T ≤ 1.7464×10⁵ e^{0.736ν}, with C_{ν+2} = 4.76611×10⁶. -/
theorem whole_plus (H T : ℕ → ℝ) (hE : HeadEnclOK headPlus beyondPlus H)
    (hT : ∀ nu, 3 ≤ nu → T nu ≤ (4766110 : ℚ) * nu / (((max (2 * nu) 10 : ℕ) : ℝ) - 1)) (nu : ℕ)
    (hodd : Odd nu) (h3 : 3 ≤ nu) : H nu + T nu ≤ 174640 * Real.exp (736 / 1000 * nu) := by
  have := whole_le headPlus 174640 4766110 _ H T (by decide +kernel) (by decide +kernel)
    (by norm_num) (by norm_num) (by norm_num [beyondPlus]) (by decide +kernel) hE hT nu hodd h3
  push_cast at this
  exact this

/-! ## Controls: each check fails one unit below the stated constant, and without its first entry -/

theorem headCheck_control_minus : headCheck (11012 / 1000000) headMinus = false := by decide +kernel
theorem headCheck_control_zero : headCheck (58817 / 1000000) headZero = false := by decide +kernel
theorem headCheck_control_plus : headCheck (33072 / 10000) headPlus = false := by decide +kernel
theorem wholeCheck_control_minus : wholeCheck (10533 / 10000) (284492 / 10000) headMinus = false := by
  decide +kernel
theorem wholeCheck_control_zero : wholeCheck (21426 / 10000) (568735 / 10000) headZero = false := by
  decide +kernel
theorem wholeCheck_control_plus : wholeCheck 174630 4766110 headPlus = false := by decide +kernel
theorem cover_control : headMinus.tail.map Prod.fst ≠ oddNu := by decide +kernel

end DSS.Route3
