import DSS

/-!
#1135: 17 mutated statements under the proof scripts of the true ones in `DSS/Route3Whole.lean` (the tails for every
complex p, the join and the whole sums; FORMAL.md row 21). This file must NOT compile. From `lean/`:

    lake env lean review/MustFail1135wb.lean      -- exit 1, with 17 errors (a script can fail at several steps)

It shows that those proof scripts do not close a false goal. Each mutated statement is false at the point its docstring
names. Made by the scratch script `mkreview1135wa.py`, which copies each true theorem and changes only its statement;
the controls are not copied.
-/

namespace DSS.Route3Whole

open Finset DSS.Route3 DSS.Route3Split DSS.Route3.HeadK DSS.Route3HeadBound DSS.Route3Linear

noncomputable section

/-- 1/j₀ in place of 1/(j₀ − 1): false at f j = 1/j² for j ≥ 2 (f 0 = f 1 = 0), C = ν = 1, j₀ = 2, where the tail is
π²/6 − 1 = 0.6449 > 1/2. -/
theorem wrong_join (f : ℕ → ℝ) (hf0 : ∀ j, 0 ≤ f j) (C nu : ℝ) (j0 : ℕ) (hj0 : 2 ≤ j0) (hCnu : 0 ≤ C * nu)
    (hf : ∀ j, j0 ≤ j → f j ≤ C * nu / (j : ℝ) ^ 2) :
    Summable f ∧ ∑' j, f j = ∑ j ∈ range j0, f j + ∑' i, f (i + j0) ∧
      ∑' i, f (i + j0) ≤ C * nu / (j0 : ℝ) := by
  have hpart : ∀ n, ∑ i ∈ range n, f (i + j0) ≤ C * nu / ((j0 : ℝ) - 1) := fun n => by
    have h := tail_sum f C nu j0 (j0 + n) hj0 hCnu hf
    rw [sum_Ico_eq_sum_range, Nat.add_sub_cancel_left] at h
    simpa only [add_comm j0] using h
  have hs : Summable fun i => f (i + j0) := summable_of_sum_range_le (fun _ => hf0 _) hpart
  have hsf : Summable f := (summable_nat_add_iff j0).1 hs
  exact ⟨hsf, (hsf.sum_add_tsum_nat_add j0).symm, Real.tsum_le_of_sum_range_le (fun _ => hf0 _) hpart⟩

/-- ν + 2 in place of ν − 2: false at every ν, the labels differ. -/
theorem wrong_Mh_minus (nu : ℕ) : Mh nu (-2) = M3 ((nu : ℝ) + 2) 1 := by
  simp only [Mh]
  congr 1
  push_cast
  ring

/-- ν + 1 in place of ν: false at every ν, the labels differ. -/
theorem wrong_Mh_zero (nu : ℕ) : Mh nu 0 = M3 ((nu : ℝ) + 1) 1 := by
  simp [Mh]

/-- ν − 2 in place of ν + 2: false at every ν, the labels differ. -/
theorem wrong_Mh_plus (nu : ℕ) : Mh nu 2 = M3 ((nu : ℝ) - 2) 1 := by
  simp only [Mh]
  congr 1

/-- without ‖p‖: false at μ = 1, ν = 3, j = 1, C = |ΔR_1|/3 (h1 at equality), p = 2, where |ΔR_1| = 0.0105323
(`check_whole_arb.py`), 0.0210646 against 0.0105323. -/
theorem wrong_tail_of (mu : ℝ) (C nu : ℝ) (j : ℕ) (p : ℂ)
    (h1 : ‖dR (M3 mu ((1 : ℝ) : ℂ)) ω nu j‖ ≤ C * |(1 : ℝ)| * nu / (j : ℝ) ^ 2) :
    ‖dR (M3 mu p) ω nu j‖ ≤ C * nu / (j : ℝ) ^ 2 := by
  rw [norm_dR_M3]
  simp only [Complex.ofReal_one, abs_one, mul_one] at h1
  calc ‖p‖ * ‖dR (M3 mu 1) ω nu j‖ ≤ ‖p‖ * (C * nu / (j : ℝ) ^ 2) :=
        mul_le_mul_of_nonneg_left h1 (norm_nonneg _)
    _ = C * ‖p‖ * nu / (j : ℝ) ^ 2 := by ring

/-- every j ≥ 0: false at ν = 3, j = 0, p = 1, where the right side is C·3/0 = 0 and |ΔR_0| = 0.0857722
(`check_whole_arb.py`). -/
theorem wrong_tail_minus (nu j : ℕ) (p : ℂ) (hnu : 3 ≤ nu) (hj : 0 ≤ j) :
    ‖dR (M3 ((nu : ℝ) - 2) p) ω nu j‖ ≤ 284492 / 10000 * ‖p‖ * nu / (j : ℝ) ^ 2 :=
  tail_of _ _ _ _ p (Route3SupMinus.tail_split_minus_WC nu j 1 hnu (le_of_max_le_right hj) (le_of_max_le_left hj))

/-- every j ≥ 0: false at ν = 3, j = 0, p = 1, where the right side is C·3/0 = 0 and |ΔR_0| = 0.171544
(`check_whole_arb.py`). -/
theorem wrong_tail_zero (nu j : ℕ) (p : ℂ) (hnu : 3 ≤ nu) (hj : 0 ≤ j) :
    ‖dR (M3 (nu : ℝ) p) ω nu j‖ ≤ 568735 / 10000 * ‖p‖ * nu / (j : ℝ) ^ 2 :=
  tail_of _ _ _ _ p (Route3SupZero.tail_split_zero_WC nu j 1 hnu (le_of_max_le_right hj) (le_of_max_le_left hj))

/-- every j ≥ 0: false at ν = 3, j = 0, p = 1, where the right side is C·3/0 = 0 and |ΔR_0| = 0.0857722
(`check_whole_arb.py`). -/
theorem wrong_tail_plus (nu j : ℕ) (p : ℂ) (hnu : 3 ≤ nu) (hj : 0 ≤ j) :
    ‖dR (M3 ((nu : ℝ) + 2) p) ω nu j‖ ≤ 4766110 * ‖p‖ * nu / (j : ℝ) ^ 2 :=
  tail_of _ _ _ _ p (Route3SupPlus.tail_split_plus_WC nu j 1 hnu (le_of_max_le_right hj) (le_of_max_le_left hj))

/-- ‖p‖² in place of ‖p‖: false at sh = −2, ν = 3, μ = 1 (`Mh_minus`), p = 2, where H > 1/10 (`control_head_tenth`), 2H
against 4H. -/
theorem wrong_head_eq (sh : ℤ) (nu : ℕ) (mu : ℝ) (hmu : Mh nu sh = M3 mu 1) (p : ℂ) :
    ∑ j ∈ range (max (2 * nu) 10), ‖dR (M3 mu p) ω nu j‖ = ‖p‖ ^ 2 * Hmu sh nu := by
  rw [Hmu, hmu, mul_sum]
  exact sum_congr rfl fun j _ => norm_dR_M3 _ _ _ _ _

/-- without ‖p‖: false with `whole_minus`'s arguments at ν = 3, p = 1000, by `control_whole_p`. -/
theorem wrong_whole_of (sh : ℤ) (mu : ℕ → ℝ) (hmu : ∀ n : ℕ, Mh n sh = M3 (mu n) 1) (C Λw : ℝ) (hC : 0 ≤ C)
    (htail : ∀ n j : ℕ, 3 ≤ n → max (2 * n) 10 ≤ j →
      ‖dR (M3 (mu n) ((1 : ℝ) : ℂ)) ω n j‖ ≤ C * |(1 : ℝ)| * n / (j : ℝ) ^ 2)
    (hwhole : ∀ T : ℕ → ℝ, (∀ n, 3 ≤ n → T n ≤ C * n / (((max (2 * n) 10 : ℕ) : ℝ) - 1)) →
      ∀ n, Odd n → 3 ≤ n → Hmu sh n + T n ≤ Λw * Real.exp (736 / 1000 * n))
    (nu : ℕ) (hodd : Odd nu) (h3 : 3 ≤ nu) (p : ℂ) :
    Summable (fun j => ‖dR (M3 (mu nu) p) ω nu j‖) ∧
      ∑' j, ‖dR (M3 (mu nu) p) ω nu j‖ ≤ Λw * Real.exp (736 / 1000 * nu) := by
  have hj : ∀ n : ℕ, 3 ≤ n → Summable (fun j => ‖dR (M3 (mu n) 1) ω n j‖) ∧
      ∑' j, ‖dR (M3 (mu n) 1) ω n j‖ = ∑ j ∈ range (max (2 * n) 10), ‖dR (M3 (mu n) 1) ω n j‖
        + ∑' i, ‖dR (M3 (mu n) 1) ω n (i + max (2 * n) 10)‖ ∧
      ∑' i, ‖dR (M3 (mu n) 1) ω n (i + max (2 * n) 10)‖ ≤ C * n / (((max (2 * n) 10 : ℕ) : ℝ) - 1) :=
    fun n hn => join (fun j => ‖dR (M3 (mu n) 1) ω n j‖) (fun _ => norm_nonneg _) C n (max (2 * n) 10)
      (le_max_of_le_right (by norm_num)) (mul_nonneg hC (Nat.cast_nonneg n))
      (fun j hjn => by simpa only [norm_one, mul_one] using tail_of (mu n) C n j 1 (htail n j hn hjn))
  have hw := hwhole (fun n => ∑' i, ‖dR (M3 (mu n) 1) ω n (i + max (2 * n) 10)‖)
    (fun n hn => (hj n hn).2.2) nu hodd h3
  obtain ⟨hs, heq, -⟩ := hj nu h3
  have hH := head_eq sh nu (mu nu) (hmu nu) 1
  rw [norm_one, one_mul] at hH
  have hfun : (fun j => ‖dR (M3 (mu nu) p) ω nu j‖) = fun j => ‖p‖ * ‖dR (M3 (mu nu) 1) ω nu j‖ :=
    funext fun j => norm_dR_M3 _ _ _ _ _
  rw [hfun]
  refine ⟨hs.mul_left _, ?_⟩
  rw [tsum_mul_left, heq, hH]
  calc ‖p‖ * (Hmu sh nu + ∑' i, ‖dR (M3 (mu nu) 1) ω nu (i + max (2 * nu) 10)‖)
      ≤ ‖p‖ * (Λw * Real.exp (736 / 1000 * nu)) := mul_le_mul_of_nonneg_left hw (norm_nonneg _)
    _ = Λw * ‖p‖ * Real.exp (736 / 1000 * nu) := by ring

/-- a tenth: false at ν = 3, p = 1, 0.0011013 e^2.208 < 1/10 < H (`control_head_tenth`). -/
theorem wrong_head_minus (nu : ℕ) (hodd : Odd nu) (h3 : 3 ≤ nu) (p : ℂ) :
    ∑ j ∈ range (max (2 * nu) 10), ‖dR (M3 ((nu : ℝ) - 2) p) ω nu j‖
      ≤ 11013 / 10000000 * ‖p‖ * Real.exp (736 / 1000 * nu) := by
  rw [head_eq (-2) nu _ (Mh_minus nu) p]
  have := mul_le_mul_of_nonneg_left (head_minus_le nu hodd h3) (norm_nonneg p)
  linarith

/-- a tenth: false at ν = 3, p = 1, where H = 0.535097 (`check_whole_arb.py`) and 0.0058818 e^2.208 = 0.0535097. -/
theorem wrong_head_zero (nu : ℕ) (hodd : Odd nu) (h3 : 3 ≤ nu) (p : ℂ) :
    ∑ j ∈ range (max (2 * nu) 10), ‖dR (M3 (nu : ℝ) p) ω nu j‖
      ≤ 58818 / 10000000 * ‖p‖ * Real.exp (736 / 1000 * nu) := by
  rw [head_eq 0 nu _ (Mh_zero nu) p]
  have := mul_le_mul_of_nonneg_left (head_zero_le nu hodd h3) (norm_nonneg p)
  linarith

/-- a tenth: false at ν = 3, p = 1, where H = 30.0880 (`check_whole_arb.py`) and 0.33073 e^2.208 = 3.00882. -/
theorem wrong_head_plus (nu : ℕ) (hodd : Odd nu) (h3 : 3 ≤ nu) (p : ℂ) :
    ∑ j ∈ range (max (2 * nu) 10), ‖dR (M3 ((nu : ℝ) + 2) p) ω nu j‖
      ≤ 33073 / 100000 * ‖p‖ * Real.exp (736 / 1000 * nu) := by
  rw [head_eq 2 nu _ (Mh_plus nu) p]
  have := mul_le_mul_of_nonneg_left (head_plus_le nu hodd h3) (norm_nonneg p)
  linarith

/-- a hundredth: false at ν = 3, p = 1, where the sum is at least H > 1/10 (`control_head_tenth`) and 0.010534 e^2.208 =
0.0958. -/
theorem wrong_whole_minus (nu : ℕ) (hodd : Odd nu) (h3 : 3 ≤ nu) (p : ℂ) :
    Summable (fun j => ‖dR (M3 ((nu : ℝ) - 2) p) ω nu j‖) ∧
      ∑' j, ‖dR (M3 ((nu : ℝ) - 2) p) ω nu j‖ ≤ 10534 / 1000000 * ‖p‖ * Real.exp (736 / 1000 * nu) :=
  whole_of (-2) (fun n => (n : ℝ) - 2) Mh_minus (284492 / 10000) (10534 / 10000) (by norm_num)
    (fun n j hn hj => Route3SupMinus.tail_split_minus_WC n j 1 hn (le_of_max_le_right hj) (le_of_max_le_left hj))
    (fun T hT n hn h3 => whole_minus_le T (fun m hm => by have h := hT m hm; push_cast at h ⊢; exact h) n hn h3)
    nu hodd h3 p

/-- a hundredth: false at ν = 3, p = 1, where the sum is at least H = 0.535097 (`check_whole_arb.py`) and 0.021427
e^2.208 = 0.1949. -/
theorem wrong_whole_zero (nu : ℕ) (hodd : Odd nu) (h3 : 3 ≤ nu) (p : ℂ) :
    Summable (fun j => ‖dR (M3 (nu : ℝ) p) ω nu j‖) ∧
      ∑' j, ‖dR (M3 (nu : ℝ) p) ω nu j‖ ≤ 21427 / 1000000 * ‖p‖ * Real.exp (736 / 1000 * nu) :=
  whole_of 0 (fun n => (n : ℝ)) Mh_zero (568735 / 10000) (21427 / 10000) (by norm_num)
    (fun n j hn hj => Route3SupZero.tail_split_zero_WC n j 1 hn (le_of_max_le_right hj) (le_of_max_le_left hj))
    (fun T hT n hn h3 => whole_zero_le T (fun m hm => by have h := hT m hm; push_cast at h ⊢; exact h) n hn h3)
    nu hodd h3 p

/-- 10⁻⁵ of Λw: false at ν = 3, p = 1, where the sum is at least H = 30.0880 (`check_whole_arb.py`) and 1.7464 e^2.208 =
15.888. -/
theorem wrong_whole_plus (nu : ℕ) (hodd : Odd nu) (h3 : 3 ≤ nu) (p : ℂ) :
    Summable (fun j => ‖dR (M3 ((nu : ℝ) + 2) p) ω nu j‖) ∧
      ∑' j, ‖dR (M3 ((nu : ℝ) + 2) p) ω nu j‖ ≤ 174640 / 100000 * ‖p‖ * Real.exp (736 / 1000 * nu) :=
  whole_of 2 (fun n => (n : ℝ) + 2) Mh_plus 4766110 174640 (by norm_num)
    (fun n j hn hj => Route3SupPlus.tail_split_plus_WC n j 1 hn (le_of_max_le_right hj) (le_of_max_le_left hj))
    (fun T hT n hn h3 => whole_plus_le T (fun m hm => by have h := hT m hm; push_cast at h ⊢; exact h) n hn h3)
    nu hodd h3 p

/-- 9 in place of 27: false, e^2.208 = 9.0975. -/
theorem wrong_exp_3_lt : Real.exp (736 / 1000 * (3 : ℕ)) < 9 := by
  have h1 : Real.exp (736 / 1000 * (3 : ℕ)) ≤ Real.exp 1 ^ 3 := by
    rw [Real.exp_one_pow]
    exact Real.exp_le_exp.2 (by norm_num)
  have h2 : Real.exp 1 ^ 3 < 3 ^ 3 :=
    pow_lt_pow_left₀ (Real.exp_one_lt_d9.trans (by norm_num)) (Real.exp_pos 1).le (by norm_num)
  linarith

end

end DSS.Route3Whole
