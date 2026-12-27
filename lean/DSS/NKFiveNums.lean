import DSS.NKStored

/-!
# The fifth box: what the kernel decides about its range and its join (proof/FORMAL.md row 106; #1329)

`cover5`: every real `D ≥ 175` has `e = 1/(D − 2)` in `[0, 1/173]`, the union of the five boxes. The controls: a box 5 whose
radius is that of box 4 does not join box 4 at `delta45` (a ball of the same radius is inside the other only at distance 0),
a distance of 10⁻¹² does not join, and the range `[0, 1/174]` leaves `D = 175` out.
-/

namespace DSS.NKFiveNums

open Set DSS.NKNumbers DSS.NKStored

theorem cover5 {D : ℝ} (hD : 175 ≤ D) : 1 / (D - 2) ∈ Icc (0 : ℝ) (1 / 173) :=
  ⟨one_div_nonneg.2 (by linarith), one_div_le_one_div_of_le (by norm_num) (by linarith)⟩

/-- Box 5 with the radius of box 4 does not join box 4. -/
theorem control_join45_radius_not : ¬ Joined box4.r ({ box5 with r := box4.r } : Nums).r delta45 := by
  decide +kernel

/-- A distance of the centers of 10⁻¹² is too large for the join of boxes 4 and 5. -/
theorem control_join45_delta_not : ¬ Joined box4.r box5.r (1 / 1000000000000 : ℚ) := by decide +kernel

/-- The range `[0, 1/174]` does not hold every `D ≥ 175`. -/
theorem control_end174_not : ¬ (∀ D : ℝ, 175 ≤ D → 1 / (D - 2) ∈ Icc (0 : ℝ) (1 / 174)) := by
  intro h
  have := (h 175 le_rfl).2
  norm_num at this

end DSS.NKFiveNums
