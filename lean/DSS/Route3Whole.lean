import DSS.Route3HeadChecks
import DSS.Route3SupMinus
import DSS.Route3SupZero
import DSS.Route3SupPlus
import DSS.Route3Linear

/-!
# P6 route 3: the whole Darboux sum for every complex p (notes/P6_route3.md §11; #1135)

§11's statement, with nothing taken as given: for every odd ν ≥ 3, every complex p and μ = ν − 2, ν, ν + 2, the series
Σ_{j≥0} ‖ΔR_j/K_ν‖ of `Route3Split.dR (M3 μ p)` at ω converges, and its sum is at most Λ^whole |p| e^{0.736ν}, with
Λ^whole = 1.0534, 2.1427 and 1.7464×10⁵ (`whole_minus`, `whole_zero`, `whole_plus`). The head over j < j₀ =
max(2ν, 10) is at most Λ^head |p| e^{0.736ν}, with Λ^head = 0.011013, 0.058818 and 3.3073 (`head_minus`, `head_zero`,
`head_plus`).

The links:

1. `tail_minus`, `tail_zero`, `tail_plus`: ‖ΔR_j‖ ≤ C_μ |p| ν/j² for j ≥ j₀ and every complex p, from
   `tail_split_*_WC` at p = 1 (Route3SupMinus, SupZero, SupPlus) and the linearity `Route3Linear.dR_M3`.
2. `join`: a nonnegative series with f_j ≤ C ν/j² for j ≥ j₀ ≥ 2 converges, splits into its head over j < j₀ and its
   shifted tail, and the tail's sum is at most C ν/(j₀ − 1), from `Route3.tail_sum`'s bound on every partial sum.
3. `whole_of`: the tail of 2 at p = 1 is the T of `Route3HeadBound.whole_*_le`, the head is `HeadK.Hmu`, and the sum
   for p is |p| times the sum for 1.

Controls, false statements proved false:

- `control_whole_p`: the whole bound without |p| fails at p = 1000 and ν = 3. The sum is at least its head,
  1000 H_{ν−2}(3) > 100, so it is not the value 0 that Lean gives a divergent series.
- `control_head_p`: the head bound without |p| fails at p = 10 and ν = 3.
-/

namespace DSS.Route3Whole

open Finset DSS.Route3 DSS.Route3Split DSS.Route3.HeadK DSS.Route3HeadBound DSS.Route3Linear

noncomputable section

/-- **The join.** If 0 ≤ f_j and f_j ≤ C ν/j² for j ≥ j₀ ≥ 2, the series of f converges, its sum is the head over
j < j₀ plus the shifted tail Σ_i f_{i+j₀}, and the tail is at most C ν/(j₀ − 1). -/
theorem join (f : ℕ → ℝ) (hf0 : ∀ j, 0 ≤ f j) (C nu : ℝ) (j0 : ℕ) (hj0 : 2 ≤ j0) (hCnu : 0 ≤ C * nu)
    (hf : ∀ j, j0 ≤ j → f j ≤ C * nu / (j : ℝ) ^ 2) :
    Summable f ∧ ∑' j, f j = ∑ j ∈ range j0, f j + ∑' i, f (i + j0) ∧
      ∑' i, f (i + j0) ≤ C * nu / ((j0 : ℝ) - 1) := by
  have hpart : ∀ n, ∑ i ∈ range n, f (i + j0) ≤ C * nu / ((j0 : ℝ) - 1) := fun n => by
    have h := tail_sum f C nu j0 (j0 + n) hj0 hCnu hf
    rw [sum_Ico_eq_sum_range, Nat.add_sub_cancel_left] at h
    simpa only [add_comm j0] using h
  have hs : Summable fun i => f (i + j0) := summable_of_sum_range_le (fun _ => hf0 _) hpart
  have hsf : Summable f := (summable_nat_add_iff j0).1 hs
  exact ⟨hsf, (hsf.sum_add_tsum_nat_add j0).symm, Real.tsum_le_of_sum_range_le (fun _ => hf0 _) hpart⟩

/-- The head's inputs `Mh ν sh` are §10's at p = 1 with μ = ν + sh. -/
theorem Mh_minus (nu : ℕ) : Mh nu (-2) = M3 ((nu : ℝ) - 2) 1 := by
  simp only [Mh]
  congr 1
  push_cast
  ring

theorem Mh_zero (nu : ℕ) : Mh nu 0 = M3 (nu : ℝ) 1 := by
  simp [Mh]

theorem Mh_plus (nu : ℕ) : Mh nu 2 = M3 ((nu : ℝ) + 2) 1 := by
  simp only [Mh]
  congr 1

/-- The tail bound at p = 1 gives it for every complex p, by ΔR_j(p) = p ΔR_j(1). -/
theorem tail_of (mu : ℝ) (C nu : ℝ) (j : ℕ) (p : ℂ)
    (h1 : ‖dR (M3 mu ((1 : ℝ) : ℂ)) ω nu j‖ ≤ C * |(1 : ℝ)| * nu / (j : ℝ) ^ 2) :
    ‖dR (M3 mu p) ω nu j‖ ≤ C * ‖p‖ * nu / (j : ℝ) ^ 2 := by
  rw [norm_dR_M3]
  simp only [Complex.ofReal_one, abs_one, mul_one] at h1
  calc ‖p‖ * ‖dR (M3 mu 1) ω nu j‖ ≤ ‖p‖ * (C * nu / (j : ℝ) ^ 2) :=
        mul_le_mul_of_nonneg_left h1 (norm_nonneg _)
    _ = C * ‖p‖ * nu / (j : ℝ) ^ 2 := by ring

/-- **The tail, μ = ν − 2, complex p.** ‖ΔR_j‖ ≤ 28.4492 |p| ν/j² for j ≥ max(2ν, 10). -/
theorem tail_minus (nu j : ℕ) (p : ℂ) (hnu : 3 ≤ nu) (hj : max (2 * nu) 10 ≤ j) :
    ‖dR (M3 ((nu : ℝ) - 2) p) ω nu j‖ ≤ 284492 / 10000 * ‖p‖ * nu / (j : ℝ) ^ 2 :=
  tail_of _ _ _ _ p (Route3SupMinus.tail_split_minus_WC nu j 1 hnu (le_of_max_le_right hj) (le_of_max_le_left hj))

/-- **The tail, μ = ν, complex p.** ‖ΔR_j‖ ≤ 56.8735 |p| ν/j² for j ≥ max(2ν, 10). -/
theorem tail_zero (nu j : ℕ) (p : ℂ) (hnu : 3 ≤ nu) (hj : max (2 * nu) 10 ≤ j) :
    ‖dR (M3 (nu : ℝ) p) ω nu j‖ ≤ 568735 / 10000 * ‖p‖ * nu / (j : ℝ) ^ 2 :=
  tail_of _ _ _ _ p (Route3SupZero.tail_split_zero_WC nu j 1 hnu (le_of_max_le_right hj) (le_of_max_le_left hj))

/-- **The tail, μ = ν + 2, complex p.** ‖ΔR_j‖ ≤ 4766110 |p| ν/j² for j ≥ max(2ν, 10). -/
theorem tail_plus (nu j : ℕ) (p : ℂ) (hnu : 3 ≤ nu) (hj : max (2 * nu) 10 ≤ j) :
    ‖dR (M3 ((nu : ℝ) + 2) p) ω nu j‖ ≤ 4766110 * ‖p‖ * nu / (j : ℝ) ^ 2 :=
  tail_of _ _ _ _ p (Route3SupPlus.tail_split_plus_WC nu j 1 hnu (le_of_max_le_right hj) (le_of_max_le_left hj))

/-- The head of the model at p is |p| times `Hmu`. -/
theorem head_eq (sh : ℤ) (nu : ℕ) (mu : ℝ) (hmu : Mh nu sh = M3 mu 1) (p : ℂ) :
    ∑ j ∈ range (max (2 * nu) 10), ‖dR (M3 mu p) ω nu j‖ = ‖p‖ * Hmu sh nu := by
  rw [Hmu, hmu, mul_sum]
  exact sum_congr rfl fun j _ => norm_dR_M3 _ _ _ _ _

/-- The whole sum for one family, from its tail bound at p = 1 and `whole_*_le`. -/
theorem whole_of (sh : ℤ) (mu : ℕ → ℝ) (hmu : ∀ n : ℕ, Mh n sh = M3 (mu n) 1) (C Λw : ℝ) (hC : 0 ≤ C)
    (htail : ∀ n j : ℕ, 3 ≤ n → max (2 * n) 10 ≤ j →
      ‖dR (M3 (mu n) ((1 : ℝ) : ℂ)) ω n j‖ ≤ C * |(1 : ℝ)| * n / (j : ℝ) ^ 2)
    (hwhole : ∀ T : ℕ → ℝ, (∀ n, 3 ≤ n → T n ≤ C * n / (((max (2 * n) 10 : ℕ) : ℝ) - 1)) →
      ∀ n, Odd n → 3 ≤ n → Hmu sh n + T n ≤ Λw * Real.exp (736 / 1000 * n))
    (nu : ℕ) (hodd : Odd nu) (h3 : 3 ≤ nu) (p : ℂ) :
    Summable (fun j => ‖dR (M3 (mu nu) p) ω nu j‖) ∧
      ∑' j, ‖dR (M3 (mu nu) p) ω nu j‖ ≤ Λw * ‖p‖ * Real.exp (736 / 1000 * nu) := by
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

/-! ## The heads and the whole sums for every complex p -/

/-- **The head, μ = ν − 2.** Σ_{j<j₀} ‖ΔR_j‖ ≤ 0.011013 |p| e^{0.736ν}. -/
theorem head_minus (nu : ℕ) (hodd : Odd nu) (h3 : 3 ≤ nu) (p : ℂ) :
    ∑ j ∈ range (max (2 * nu) 10), ‖dR (M3 ((nu : ℝ) - 2) p) ω nu j‖
      ≤ 11013 / 1000000 * ‖p‖ * Real.exp (736 / 1000 * nu) := by
  rw [head_eq (-2) nu _ (Mh_minus nu) p]
  have := mul_le_mul_of_nonneg_left (head_minus_le nu hodd h3) (norm_nonneg p)
  linarith

/-- **The head, μ = ν.** Σ_{j<j₀} ‖ΔR_j‖ ≤ 0.058818 |p| e^{0.736ν}. -/
theorem head_zero (nu : ℕ) (hodd : Odd nu) (h3 : 3 ≤ nu) (p : ℂ) :
    ∑ j ∈ range (max (2 * nu) 10), ‖dR (M3 (nu : ℝ) p) ω nu j‖
      ≤ 58818 / 1000000 * ‖p‖ * Real.exp (736 / 1000 * nu) := by
  rw [head_eq 0 nu _ (Mh_zero nu) p]
  have := mul_le_mul_of_nonneg_left (head_zero_le nu hodd h3) (norm_nonneg p)
  linarith

/-- **The head, μ = ν + 2.** Σ_{j<j₀} ‖ΔR_j‖ ≤ 3.3073 |p| e^{0.736ν}. -/
theorem head_plus (nu : ℕ) (hodd : Odd nu) (h3 : 3 ≤ nu) (p : ℂ) :
    ∑ j ∈ range (max (2 * nu) 10), ‖dR (M3 ((nu : ℝ) + 2) p) ω nu j‖
      ≤ 33073 / 10000 * ‖p‖ * Real.exp (736 / 1000 * nu) := by
  rw [head_eq 2 nu _ (Mh_plus nu) p]
  have := mul_le_mul_of_nonneg_left (head_plus_le nu hodd h3) (norm_nonneg p)
  linarith

/-- **The whole sum, μ = ν − 2.** Σ_{j≥0} ‖ΔR_j‖ converges and is at most 1.0534 |p| e^{0.736ν}. -/
theorem whole_minus (nu : ℕ) (hodd : Odd nu) (h3 : 3 ≤ nu) (p : ℂ) :
    Summable (fun j => ‖dR (M3 ((nu : ℝ) - 2) p) ω nu j‖) ∧
      ∑' j, ‖dR (M3 ((nu : ℝ) - 2) p) ω nu j‖ ≤ 10534 / 10000 * ‖p‖ * Real.exp (736 / 1000 * nu) :=
  whole_of (-2) (fun n => (n : ℝ) - 2) Mh_minus (284492 / 10000) (10534 / 10000) (by norm_num)
    (fun n j hn hj => Route3SupMinus.tail_split_minus_WC n j 1 hn (le_of_max_le_right hj) (le_of_max_le_left hj))
    (fun T hT n hn h3 => whole_minus_le T (fun m hm => by have h := hT m hm; push_cast at h ⊢; exact h) n hn h3)
    nu hodd h3 p

/-- **The whole sum, μ = ν.** Σ_{j≥0} ‖ΔR_j‖ converges and is at most 2.1427 |p| e^{0.736ν}. -/
theorem whole_zero (nu : ℕ) (hodd : Odd nu) (h3 : 3 ≤ nu) (p : ℂ) :
    Summable (fun j => ‖dR (M3 (nu : ℝ) p) ω nu j‖) ∧
      ∑' j, ‖dR (M3 (nu : ℝ) p) ω nu j‖ ≤ 21427 / 10000 * ‖p‖ * Real.exp (736 / 1000 * nu) :=
  whole_of 0 (fun n => (n : ℝ)) Mh_zero (568735 / 10000) (21427 / 10000) (by norm_num)
    (fun n j hn hj => Route3SupZero.tail_split_zero_WC n j 1 hn (le_of_max_le_right hj) (le_of_max_le_left hj))
    (fun T hT n hn h3 => whole_zero_le T (fun m hm => by have h := hT m hm; push_cast at h ⊢; exact h) n hn h3)
    nu hodd h3 p

/-- **The whole sum, μ = ν + 2.** Σ_{j≥0} ‖ΔR_j‖ converges and is at most 1.7464×10⁵ |p| e^{0.736ν}. -/
theorem whole_plus (nu : ℕ) (hodd : Odd nu) (h3 : 3 ≤ nu) (p : ℂ) :
    Summable (fun j => ‖dR (M3 ((nu : ℝ) + 2) p) ω nu j‖) ∧
      ∑' j, ‖dR (M3 ((nu : ℝ) + 2) p) ω nu j‖ ≤ 174640 * ‖p‖ * Real.exp (736 / 1000 * nu) :=
  whole_of 2 (fun n => (n : ℝ) + 2) Mh_plus 4766110 174640 (by norm_num)
    (fun n j hn hj => Route3SupPlus.tail_split_plus_WC n j 1 hn (le_of_max_le_right hj) (le_of_max_le_left hj))
    (fun T hT n hn h3 => whole_plus_le T (fun m hm => by have h := hT m hm; push_cast at h ⊢; exact h) n hn h3)
    nu hodd h3 p

/-! ## Controls: false statements proved false -/

theorem exp_3_lt : Real.exp (736 / 1000 * (3 : ℕ)) < 27 := by
  have h1 : Real.exp (736 / 1000 * (3 : ℕ)) ≤ Real.exp 1 ^ 3 := by
    rw [Real.exp_one_pow]
    exact Real.exp_le_exp.2 (by norm_num)
  have h2 : Real.exp 1 ^ 3 < 3 ^ 3 :=
    pow_lt_pow_left₀ (Real.exp_one_lt_d9.trans (by norm_num)) (Real.exp_pos 1).le (by norm_num)
  linarith

/-- Control: the whole bound without |p| is false, at p = 1000 and ν = 3: the sum is at least its head, which
exceeds 1000/10 by `control_head_tenth`, while 1.0534 e^{2.208} < 29. -/
theorem control_whole_p : ¬ ∀ p : ℂ,
    ∑' j, ‖dR (M3 (((3 : ℕ) : ℝ) - 2) p) ω (3 : ℕ) j‖ ≤ 10534 / 10000 * Real.exp (736 / 1000 * (3 : ℕ)) := by
  intro h
  have hb := h 1000
  have hs := (whole_minus 3 (by decide) le_rfl 1000).1
  have hle := hs.sum_le_tsum (range (max (2 * 3) 10)) (fun _ _ => norm_nonneg _)
  rw [head_eq (-2) 3 _ (Mh_minus 3) 1000] at hle
  have hn : ‖(1000 : ℂ)‖ = 1000 := by simp
  rw [hn] at hle
  have hc := hle.trans hb
  have hH := not_le.1 control_head_tenth
  have he := exp_3_lt
  linarith

/-- Control: the head bound without |p| is false, at p = 10 and ν = 3. -/
theorem control_head_p : ¬ ∀ p : ℂ,
    ∑ j ∈ range (max (2 * 3) 10), ‖dR (M3 (((3 : ℕ) : ℝ) - 2) p) ω (3 : ℕ) j‖
      ≤ 11013 / 1000000 * Real.exp (736 / 1000 * (3 : ℕ)) := by
  intro h
  have hb := h 10
  rw [head_eq (-2) 3 _ (Mh_minus 3) 10] at hb
  have hn : ‖(10 : ℂ)‖ = 10 := by simp
  rw [hn] at hb
  have hH := not_le.1 control_head_tenth
  have he := exp_3_lt
  linarith

end

end DSS.Route3Whole
