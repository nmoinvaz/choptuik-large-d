import DSS.NKCertLocal

/-!
# A chain of boxes: the gluing for any finite list (proof/A_all.md §7; proof/FORMAL.md row 106; #1329)

`NKCertLocal.certificate'` glues four boxes by writing out three joins. `chain_branch` is the same argument for `n` boxes,
by induction on the number of boxes: end points `a 0 ≤ a 1 ≤ ... ≤ a n`, the numbers `nums i` of the box on
`[a i, a (i+1)]` (`Nums.check`), the stored distance `δ i` of the centers of boxes `i` and `i + 1` at `a (i+1)`
(`Joined`, then `NKCertificate.joined_nested`), and the enclosure of each box (`BoxData.Encl`, `BoxData.Cont`, and the
continuity of `F e' x` in `e'` at the zeros, as in `box_branch'`). Conclusion: one continuous `z` on `[a 0, a n]`, the
unique zero in the ball of each box, with connected image and `F e (z e) = 0` for every `e` there.

What stays a hypothesis is the list of `certificate'`, for each box: `BoxData.Encl`, `BoxData.Cont`, the continuity of `F`
in `e`, and `dist (x₀ᵢ (a (i+1))) (x₀ᵢ₊₁ (a (i+1))) ≤ δ i`. The numbers `Nums.check` and `Joined` are decided by the
kernel for the stored boxes (`NKFiveNums.lean`).
-/

namespace DSS.NKFive

open Metric Set DSS.NKCert DSS.NKBox DSS.NKNumbers DSS.NKCertificate

variable {𝕜 : Type*} [RCLike 𝕜] {E : Type*} [NormedAddCommGroup E] [NormedSpace 𝕜 E] [CompleteSpace E]

theorem chain_mono {n : ℕ} {a : ℕ → ℝ} (ha : ∀ i < n, a i ≤ a (i + 1)) :
    ∀ i j, i ≤ j → j ≤ n → a i ≤ a j := by
  intro i j hij
  induction j, hij using Nat.le_induction with
  | base => intro _; exact le_rfl
  | succ j hij ih => intro hj; exact (ih (by omega)).trans (ha j (by omega))

/-- Every `e ∈ [a 0, a n]` lies in a box `[a i, a (i+1)]`, `i < n`. -/
theorem exists_box {n : ℕ} {a : ℕ → ℝ} (ha : ∀ i < n, a i ≤ a (i + 1)) (hn : 0 < n) :
    ∀ e ∈ Icc (a 0) (a n), ∃ i < n, e ∈ Icc (a i) (a (i + 1)) := by
  revert ha
  induction n, hn using Nat.le_induction with
  | base => intro _ e he; exact ⟨0, by omega, he⟩
  | succ n hn ih =>
    intro ha e he
    rcases le_or_gt e (a n) with h | h
    · obtain ⟨i, hi, hie⟩ := ih (fun i hi => ha i (by omega)) e ⟨he.1, h⟩
      exact ⟨i, by omega, hie⟩
    · exact ⟨n, by omega, h.le, he.2⟩

/-- **The gluing of `n` boxes.** -/
theorem chain_branch (F : ℝ → E → E) (n : ℕ) (a : ℕ → ℝ) (nums : ℕ → Nums) (d : ℕ → BoxData 𝕜 E) (δ : ℕ → ℚ)
    (ha : ∀ i < n, a i ≤ a (i + 1))
    (hchk : ∀ i < n, (nums i).check)
    (hE : ∀ i < n, (d i).Encl F (Icc (a i) (a (i + 1))) (nums i))
    (hC : ∀ i < n, (d i).Cont (Icc (a i) (a (i + 1))))
    (hF : ∀ i < n, ∀ e ∈ Icc (a i) (a (i + 1)), ∀ x, UniqueZero (F e) ((d i).x₀ e) (nums i).r x →
      ContinuousWithinAt (fun e' => F e' x) (Icc (a i) (a (i + 1))) e)
    (hJ : ∀ i, i + 1 < n → Joined (nums i).r (nums (i + 1)).r (δ i))
    (hD : ∀ i, i + 1 < n → dist ((d i).x₀ (a (i + 1))) ((d (i + 1)).x₀ (a (i + 1))) ≤ δ i) (hn : 0 < n) :
    ∃ z : ℝ → E, ContinuousOn z (Icc (a 0) (a n)) ∧ IsPreconnected (z '' Icc (a 0) (a n)) ∧
      (∀ i < n, IsBranch F (Icc (a i) (a (i + 1))) (d i).x₀ (nums i).r z) ∧
      ∀ e ∈ Icc (a 0) (a n), F e (z e) = 0 := by
  have hmono := chain_mono ha
  have hbox : ∀ i < n, ∃ w : ℝ → E, IsBranch F (Icc (a i) (a (i + 1))) (d i).x₀ (nums i).r w ∧
      ContinuousOn w (Icc (a i) (a (i + 1))) := fun i hi =>
    box_branch' (hE i hi) ((Nums.check_iff _).1 (hchk i hi)) (hC i hi).1 (hC i hi).2 (hF i hi)
  have key : ∀ k, k + 1 ≤ n → ∃ z : ℝ → E, ContinuousOn z (Icc (a 0) (a (k + 1))) ∧
      ∀ i < k + 1, IsBranch F (Icc (a i) (a (i + 1))) (d i).x₀ (nums i).r z := by
    intro k
    induction k with
    | zero =>
      intro hk
      obtain ⟨w, hw, hwc⟩ := hbox 0 (by omega)
      refine ⟨w, hwc, fun i hi => ?_⟩
      obtain rfl : i = 0 := by omega
      exact hw
    | succ k ih =>
      intro hk
      obtain ⟨z, hzc, hz⟩ := ih (by omega)
      obtain ⟨w, hw, hwc⟩ := hbox (k + 1) (by omega)
      have hk1 : a (k + 1) ≤ a (k + 1 + 1) := ha (k + 1) (by omega)
      have hk0 : a 0 ≤ a (k + 1) := hmono 0 (k + 1) (by omega) (by omega)
      have hagree : z (a (k + 1)) = w (a (k + 1)) :=
        (hz k (by omega) (a (k + 1)) ⟨ha k (by omega), le_rfl⟩).eq_of_subset_or (hw (a (k + 1)) ⟨le_rfl, hk1⟩)
          (joined_nested (hJ k (by omega)) (hD k (by omega)))
      obtain ⟨y, hyc, hya, hyb⟩ := paste_Icc hk0 hk1 hzc hwc hagree
      refine ⟨y, hyc, fun i hi => ?_⟩
      rcases Nat.lt_succ_iff_lt_or_eq.1 hi with h | rfl
      · intro e he
        have hmem : e ∈ Icc (a 0) (a (k + 1)) :=
          ⟨(hmono 0 i (by omega) (by omega)).trans he.1, he.2.trans (hmono (i + 1) (k + 1) (by omega) (by omega))⟩
        rw [hya e hmem]; exact hz i h e he
      · intro e he
        rw [hyb e he]; exact hw e he
  obtain ⟨z, hzc, hz⟩ := key (n - 1) (by omega)
  have hn1 : n - 1 + 1 = n := by omega
  rw [hn1] at hzc hz
  refine ⟨z, hzc, isPreconnected_Icc.image z hzc, fun i hi => hz i hi, fun e he => ?_⟩
  obtain ⟨i, hi, hie⟩ := exists_box ha hn e he
  exact (hz i hi e hie).2.1

end DSS.NKFive
