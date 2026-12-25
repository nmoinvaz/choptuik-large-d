import DSS.EchoFreeS

/-!
# S(n) has a late sign for 5 ≤ n ≤ 20 (proof/FORMAL.md row 58; #1329, part 3)

One `decide +kernel` per n (n = D − 2). Times and peak memory of the whole process, on the sprite: see lean/README.md row.
-/

set_option autoImplicit false
set_option maxRecDepth 100000

namespace DSS.EchoFreeS

theorem check_5 : check 5 = true := by decide +kernel
theorem check_6 : check 6 = true := by decide +kernel
theorem check_7 : check 7 = true := by decide +kernel
theorem check_8 : check 8 = true := by decide +kernel
theorem check_9 : check 9 = true := by decide +kernel
theorem check_10 : check 10 = true := by decide +kernel
theorem check_11 : check 11 = true := by decide +kernel
theorem check_12 : check 12 = true := by decide +kernel
theorem check_13 : check 13 = true := by decide +kernel
theorem check_14 : check 14 = true := by decide +kernel
theorem check_15 : check 15 = true := by decide +kernel
theorem check_16 : check 16 = true := by decide +kernel
theorem check_17 : check 17 = true := by decide +kernel
theorem check_18 : check 18 = true := by decide +kernel
theorem check_19 : check 19 = true := by decide +kernel
theorem check_20 : check 20 = true := by decide +kernel

theorem check_range (n : ℕ) (h1 : 5 ≤ n) (h2 : n ≤ 20) : check n = true := by
  have h : n = 5 ∨ n = 6 ∨ n = 7 ∨ n = 8 ∨ n = 9 ∨ n = 10 ∨ n = 11 ∨ n = 12 ∨ n = 13 ∨ n = 14 ∨ n = 15 ∨ n = 16 ∨ n = 17 ∨ n = 18 ∨ n = 19 ∨ n = 20 := by omega
  rcases h with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl
  · exact check_5
  · exact check_6
  · exact check_7
  · exact check_8
  · exact check_9
  · exact check_10
  · exact check_11
  · exact check_12
  · exact check_13
  · exact check_14
  · exact check_15
  · exact check_16
  · exact check_17
  · exact check_18
  · exact check_19
  · exact check_20

/-- S(n) has a late sign for every whole n with 5 ≤ n ≤ 20 (n = D − 2, so D from 7 to 22). -/
theorem lateSign_range (n : ℕ) (h1 : 5 ≤ n) (h2 : n ≤ 20) : LateSign n :=
  lateSign_of_check n h1 (check_range n h1 h2)

end DSS.EchoFreeS
