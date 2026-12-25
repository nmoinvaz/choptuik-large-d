import DSS.EchoFreeS

/-!
# S(n) has a late sign for 5 ≤ n ≤ 20 (proof/FORMAL.md row 58; #1329, part 3)

One `decide +kernel` for each group of n (n = D − 2), grouped so that the kernel's memory stays under 2 GB over the imports.
-/

set_option autoImplicit false
set_option maxRecDepth 100000

namespace DSS.EchoFreeS

theorem check_5_8 : ∀ n ∈ ([5, 6, 7, 8] : List ℕ), check n = true := by decide +kernel
theorem check_9_12 : ∀ n ∈ ([9, 10, 11, 12] : List ℕ), check n = true := by decide +kernel
theorem check_13_16 : ∀ n ∈ ([13, 14, 15, 16] : List ℕ), check n = true := by decide +kernel
theorem check_17_18 : ∀ n ∈ ([17, 18] : List ℕ), check n = true := by decide +kernel
theorem check_19 : ∀ n ∈ ([19] : List ℕ), check n = true := by decide +kernel
theorem check_20 : ∀ n ∈ ([20] : List ℕ), check n = true := by decide +kernel

theorem check_range (n : ℕ) (h1 : 5 ≤ n) (h2 : n ≤ 20) : check n = true := by
  have h : n = 5 ∨ n = 6 ∨ n = 7 ∨ n = 8 ∨ n = 9 ∨ n = 10 ∨ n = 11 ∨ n = 12 ∨ n = 13 ∨ n = 14 ∨ n = 15 ∨ n = 16 ∨ n = 17 ∨ n = 18 ∨ n = 19 ∨ n = 20 := by omega
  rcases h with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl
  · exact check_5_8 5 (by simp)
  · exact check_5_8 6 (by simp)
  · exact check_5_8 7 (by simp)
  · exact check_5_8 8 (by simp)
  · exact check_9_12 9 (by simp)
  · exact check_9_12 10 (by simp)
  · exact check_9_12 11 (by simp)
  · exact check_9_12 12 (by simp)
  · exact check_13_16 13 (by simp)
  · exact check_13_16 14 (by simp)
  · exact check_13_16 15 (by simp)
  · exact check_13_16 16 (by simp)
  · exact check_17_18 17 (by simp)
  · exact check_17_18 18 (by simp)
  · exact check_19 19 (by simp)
  · exact check_20 20 (by simp)

/-- S(n) has a late sign for every whole n with 5 ≤ n ≤ 20 (n = D − 2, so D from 7 to 22). -/
theorem lateSign_range (n : ℕ) (h1 : 5 ≤ n) (h2 : n ≤ 20) : LateSign n :=
  lateSign_of_check n h1 (check_range n h1 h2)

end DSS.EchoFreeS
