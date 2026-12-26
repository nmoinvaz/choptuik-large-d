import DSS.NKBindBox

/-!
# Two boxes with a common end: one branch over both (proof/A_all.md §7; `nk_box_join.py`, `nk_box_joins.csv`; #1329, leanbind)

`box_join`: if the two boxes `[a₁, b]` and `[b, b₂]` each have the conclusion of `box_certificate` (`BoxConcl`), and the centers at `b` are at
distance `δ` with `δ + r₁ ≤ r₂` or `δ + r₂ ≤ r₁` (one ball inside the other), the two branches agree at `b`, and one continuous `z` on
`[a₁, b₂]` is the unique zero in the ball of each box and a real, smooth solution at every `e`. The stored distances are the `center_distance`
column of `nk_box_joins.csv`.
-/

set_option linter.unusedSectionVars false

namespace DSS.NKBindJoin

open Metric Set DSS.NKAlgebra DSS.NKConcrete DSS.NKCert DSS.NKBox DSS.NKReal DSS.NKFinalSmooth DSS.NKCenters DSS.NKBindNums DSS.NKBindBox

variable {ρ : ℝ} [Fact (0 < ρ)]

theorem box_join {n₁ n₂ : BoxNumbers} (hb : n₁.b = n₂.a) (hab₁ : n₁.a ≤ n₁.b) (hab₂ : n₂.a ≤ n₂.b)
    {cx₁ cx₂ : ℕ → EOdd ρ} (h₁ : BoxConcl ρ n₁ cx₁) (h₂ : BoxConcl ρ n₂ cx₂)
    (hjoin : dist (chebPoly n₁.K cx₁ n₁.a n₁.b (n₁.b : ℝ)) (chebPoly n₂.K cx₂ n₂.a n₂.b (n₁.b : ℝ)) + n₁.r ≤ n₂.r ∨
      dist (chebPoly n₁.K cx₁ n₁.a n₁.b (n₁.b : ℝ)) (chebPoly n₂.K cx₂ n₂.a n₂.b (n₁.b : ℝ)) + n₂.r ≤ n₁.r) :
    ∃ z : ℝ → EOdd ρ, ContinuousOn z (Icc (n₁.a : ℝ) n₂.b) ∧
      (∀ e ∈ Icc (n₁.a : ℝ) n₁.b, UniqueZero (Fodd ρ e (parityPres e)) (chebPoly n₁.K cx₁ n₁.a n₁.b e) (n₁.r : ℝ) (z e)) ∧
      (∀ e ∈ Icc (n₂.a : ℝ) n₂.b, UniqueZero (Fodd ρ e (parityPres e)) (chebPoly n₂.K cx₂ n₂.a n₂.b e) (n₂.r : ℝ) (z e)) ∧
      ∀ e ∈ Icc (n₁.a : ℝ) n₂.b, RealSolution ρ e (z e) ∧ SmoothSol ρ e (z e) := by
  obtain ⟨z₁, hc₁, hu₁, hs₁⟩ := h₁
  obtain ⟨z₂, hc₂, hu₂, hs₂⟩ := h₂
  have hbr : (n₁.b : ℝ) = n₂.a := by exact_mod_cast hb
  have hb₁ : (n₁.b : ℝ) ∈ Icc (n₁.a : ℝ) n₁.b := ⟨by exact_mod_cast hab₁, le_rfl⟩
  have hb₂ : (n₁.b : ℝ) ∈ Icc (n₂.a : ℝ) n₂.b := ⟨hbr.ge, by rw [hbr]; exact_mod_cast hab₂⟩
  have heq : z₁ n₁.b = z₂ n₁.b := by
    refine (hu₁ _ hb₁).eq_of_subset_or (hu₂ _ hb₂) ?_
    rcases hjoin with h | h
    · exact Or.inl (subset_of_dist (by exact_mod_cast h))
    · exact Or.inr (subset_of_dist (by rw [dist_comm] at h; exact_mod_cast h))
  have hc₂' : ContinuousOn z₂ (Icc (n₁.b : ℝ) n₂.b) := by rw [hbr]; exact hc₂
  obtain ⟨z, hzc, hz1, hz2⟩ := paste_Icc (a := (n₁.a : ℝ)) (b := n₁.b) (c := n₂.b) (by exact_mod_cast hab₁)
    (by rw [hbr]; exact_mod_cast hab₂) hc₁ hc₂' heq
  have hz2' : ∀ e ∈ Icc (n₂.a : ℝ) n₂.b, z e = z₂ e := fun e he => hz2 e (by rw [hbr]; exact he)
  refine ⟨z, hzc, fun e he => ?_, fun e he => ?_, fun e he => ?_⟩
  · rw [hz1 e he]; exact hu₁ e he
  · rw [hz2' e he]; exact hu₂ e he
  · rcases le_or_gt e n₁.b with h | h
    · rw [hz1 e ⟨he.1, h⟩]; exact hs₁ e ⟨he.1, h⟩
    · have : e ∈ Icc (n₂.a : ℝ) n₂.b := ⟨by rw [← hbr]; exact h.le, he.2⟩
      rw [hz2' e this]; exact hs₂ e this

end DSS.NKBindJoin
