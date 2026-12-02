import DSS.Route3SupMinus
import DSS.Route3SupZero
import DSS.Route3SupPlus

/-!
# P6 route 3: controls for §10.2's six remaining sups (notes/P6_route3.md §10.2; #1135)

False statements proved false, two per family of `Route3SupMinus.lean`, `Route3SupZero.lean` and
`Route3SupPlus.lean`:
1. `control_cover_X`: the family's check fails on the grid with four rows and four columns fewer, from one failing
   row (`cover_false_of_row`, the row by `decide +kernel`).
2. `control_S_X`: the family's bound with S lowered to S′ fails at one natural point (ν, j) with p = 1, from the
   evaluator's lower side on the point's box (`Fam.bad_sound`) and the norm identity `norm_C_sq_X`.
-/

namespace DSS.Route3SupCtl

open Complex DSS.Route3 DSS.Route3Split DSS.Route3Interior DSS.Route3Sup DSS.Route3SupG
open DSS.Route3SupMinus DSS.Route3SupZero DSS.Route3SupPlus

/-- A cover with a failing row is false. -/
theorem cover_false_of_row (f : Fam) {n : ℕ} {w0 w1 : ℚ} {a : ℕ} (ha : a < n + 1)
    (h : rowOk f n w0 w1 a = false) : f.cover n w0 w1 = false := by
  rw [Bool.eq_false_iff] at h ⊢
  intro hc
  apply h
  simp only [Fam.cover, List.all_eq_true, List.mem_range] at hc
  simpa only [rowOk, List.all_eq_true, List.mem_range] using hc a ha

/-! ## The family m2 -/

/-- The family m2's check fails on the 25 × 25 grid (row 23). -/
theorem control_cover_m2 : famM2.cover 24 (38221 / 10000) (38222 / 10000) = false :=
  cover_false_of_row famM2 (a := 23) (by norm_num) (by decide +kernel)

/-- The family m2 with S = 0.47. -/
def famM2c : Fam := { famM2 with K := 16 * (47 / 100) ^ 2 }

/-- The point ν = 1000, j = 1000000 as a box in s = 1/ν and u = ν/j. -/
def box_m2 : Box :=
  ⟨1 / 1000, 1 / 1000, 1000 / 1000000, 1000 / 1000000, 38221 / 10000, 38222 / 10000⟩

theorem box_m2_bad : famM2c.bad box_m2 = true := by decide +kernel

/-- **Control:** j²‖C‖ ≤ 0.47|p|ν^1 fails for the family m2 at ν = 1000, j = 1000000, p = 1
(there j²‖C‖/ν^1 = 0.47609), so 0.56383 cannot be replaced by 0.47. -/
theorem control_S_m2 :
    ¬ ‖Cg (M3 (((1000 : ℕ) : ℝ) - 2) (1 : ℝ)) ω (1000 : ℕ) id 2 (1000000 : ℕ)‖
      ≤ 47 / 100 * |(1 : ℝ)| * ((1000 : ℕ) : ℝ) / ((1000000 : ℕ) : ℝ) ^ 2 := by
  intro hle
  rw [show ((1000000 : ℕ) : ℂ) = (((1000000 : ℕ) : ℝ) : ℂ) from (Complex.ofReal_natCast _).symm] at hle
  have hn0 : (0 : ℝ) < ((1000 : ℕ) : ℝ) := by norm_num
  have hj : (2 : ℝ) < ((1000000 : ℕ) : ℝ) := by norm_num
  have hw : ω ≠ 0 := (lt_of_lt_of_le (by norm_num) Route3Sup.ω_ge).ne'
  have hE := evP_pos_m2 _ _ ω hn0 hj
  have hsq := norm_C_sq_m2 ((1000 : ℕ) : ℝ) ((1000000 : ℕ) : ℝ) ω 1 (by norm_num) hj hw
  have hmem : box_m2.mem (1 / ((1000 : ℕ) : ℝ)) (((1000 : ℕ) : ℝ) / ((1000000 : ℕ) : ℝ)) ω := by
    simp only [Box.mem, box_m2]
    norm_num
    exact ⟨by linarith [Route3Sup.ω_ge], by linarith [Route3Sup.ω_le]⟩
  have hbad := famM2c.bad_sound hmem box_m2_bad
  have hK : ((famM2c.K : ℚ) : ℝ) = 16 * (47 / 100) ^ 2 := by
    simp only [famM2c]
    push_cast
    ring
  have e1 : famM2c.Fs = famM2.Fs := rfl
  have e2 : famM2c.nR = famM2.nR := rfl
  have e3 : famM2c.nI = famM2.nI := rfl
  rw [hK, e1, e2, e3] at hbad
  have hsq' := pow_le_pow_left₀ (norm_nonneg _) hle 2
  norm_num at hsq hsq' hbad hE
  nlinarith [mul_le_mul_of_nonneg_right hsq' (mul_pos (by norm_num : (0 : ℝ) < 16 * 1000000 ^ 4) hE).le]

/-! ## The family m0 -/

/-- The family m0's check fails on the 9 × 9 grid (row 0). -/
theorem control_cover_m0 : famM0.cover 8 (38221 / 10000) (38222 / 10000) = false :=
  cover_false_of_row famM0 (a := 0) (by norm_num) (by decide +kernel)

/-- The family m0 with S = 0.9. -/
def famM0c : Fam := { famM0 with K := 4 * (9 / 10) ^ 2 }

/-- The point ν = 1000, j = 1000000 as a box in s = 1/ν and u = ν/j. -/
def box_m0 : Box :=
  ⟨1 / 1000, 1 / 1000, 1000 / 1000000, 1000 / 1000000, 38221 / 10000, 38222 / 10000⟩

theorem box_m0_bad : famM0c.bad box_m0 = true := by decide +kernel

/-- **Control:** j²‖C‖ ≤ 0.9|p|ν^2 fails for the family m0 at ν = 1000, j = 1000000, p = 1
(there j²‖C‖/ν^2 = 0.90939), so 0.92291 cannot be replaced by 0.9. -/
theorem control_S_m0 :
    ¬ ‖Cg (M3 (((1000 : ℕ) : ℝ) - 2) (1 : ℝ)) ω (1000 : ℕ) id 0 (1000000 : ℕ)‖
      ≤ 9 / 10 * |(1 : ℝ)| * ((1000 : ℕ) : ℝ) ^ 2 / ((1000000 : ℕ) : ℝ) ^ 2 := by
  intro hle
  rw [show ((1000000 : ℕ) : ℂ) = (((1000000 : ℕ) : ℝ) : ℂ) from (Complex.ofReal_natCast _).symm] at hle
  have hn0 : (0 : ℝ) < ((1000 : ℕ) : ℝ) := by norm_num
  have hj : (2 : ℝ) < ((1000000 : ℕ) : ℝ) := by norm_num
  have hw : ω ≠ 0 := (lt_of_lt_of_le (by norm_num) Route3Sup.ω_ge).ne'
  have hE := evP_pos_m0 _ _ ω hn0 hj
  have hsq := norm_C_sq_m0 ((1000 : ℕ) : ℝ) ((1000000 : ℕ) : ℝ) ω 1 (by norm_num) hj hw
  have hmem : box_m0.mem (1 / ((1000 : ℕ) : ℝ)) (((1000 : ℕ) : ℝ) / ((1000000 : ℕ) : ℝ)) ω := by
    simp only [Box.mem, box_m0]
    norm_num
    exact ⟨by linarith [Route3Sup.ω_ge], by linarith [Route3Sup.ω_le]⟩
  have hbad := famM0c.bad_sound hmem box_m0_bad
  have hK : ((famM0c.K : ℚ) : ℝ) = 4 * (9 / 10) ^ 2 := by
    simp only [famM0c]
    push_cast
    ring
  have e1 : famM0c.Fs = famM0.Fs := rfl
  have e2 : famM0c.nR = famM0.nR := rfl
  have e3 : famM0c.nI = famM0.nI := rfl
  rw [hK, e1, e2, e3] at hbad
  have hsq' := pow_le_pow_left₀ (norm_nonneg _) hle 2
  norm_num at hsq hsq' hbad hE
  nlinarith [mul_le_mul_of_nonneg_right hsq' (mul_pos (by norm_num : (0 : ℝ) < 4 * 1000000 ^ 4) hE).le]

/-! ## The family z1 -/

/-- The family z1's check fails on the 29 × 29 grid (row 28). -/
theorem control_cover_z1 : famZ1.cover 28 (38221 / 10000) (38222 / 10000) = false :=
  cover_false_of_row famZ1 (a := 28) (by norm_num) (by decide +kernel)

/-- The family z1 with S = 1.01. -/
def famZ1c : Fam := { famZ1 with K := 4 * (101 / 100) ^ 2 }

/-- The point ν = 3, j = 1000000 as a box in s = 1/ν and u = ν/j. -/
def box_z1 : Box :=
  ⟨1 / 3, 1 / 3, 3 / 1000000, 3 / 1000000, 38221 / 10000, 38222 / 10000⟩

theorem box_z1_bad : famZ1c.bad box_z1 = true := by decide +kernel

/-- **Control:** j²‖C‖ ≤ 1.01|p|ν^2 fails for the family z1 at ν = 3, j = 1000000, p = 1
(there j²‖C‖/ν^2 = 1.01081), so 1.0454 cannot be replaced by 1.01. -/
theorem control_S_z1 :
    ¬ ‖Cg (M3 ((3 : ℕ) : ℝ) (1 : ℝ)) ω (3 : ℕ) id 1 (1000000 : ℕ)‖
      ≤ 101 / 100 * |(1 : ℝ)| * ((3 : ℕ) : ℝ) ^ 2 / ((1000000 : ℕ) : ℝ) ^ 2 := by
  intro hle
  rw [show ((1000000 : ℕ) : ℂ) = (((1000000 : ℕ) : ℝ) : ℂ) from (Complex.ofReal_natCast _).symm] at hle
  have hn0 : (0 : ℝ) < ((3 : ℕ) : ℝ) := by norm_num
  have hj : (2 : ℝ) < ((1000000 : ℕ) : ℝ) := by norm_num
  have hw : ω ≠ 0 := (lt_of_lt_of_le (by norm_num) Route3Sup.ω_ge).ne'
  have hE := evP_pos_z1 _ _ ω hn0 hj
  have hsq := norm_C_sq_z1 ((3 : ℕ) : ℝ) ((1000000 : ℕ) : ℝ) ω 1 (by norm_num) hj hw
  have hmem : box_z1.mem (1 / ((3 : ℕ) : ℝ)) (((3 : ℕ) : ℝ) / ((1000000 : ℕ) : ℝ)) ω := by
    simp only [Box.mem, box_z1]
    norm_num
    exact ⟨by linarith [Route3Sup.ω_ge], by linarith [Route3Sup.ω_le]⟩
  have hbad := famZ1c.bad_sound hmem box_z1_bad
  have hK : ((famZ1c.K : ℚ) : ℝ) = 4 * (101 / 100) ^ 2 := by
    simp only [famZ1c]
    push_cast
    ring
  have e1 : famZ1c.Fs = famZ1.Fs := rfl
  have e2 : famZ1c.nR = famZ1.nR := rfl
  have e3 : famZ1c.nI = famZ1.nI := rfl
  rw [hK, e1, e2, e3] at hbad
  have hsq' := pow_le_pow_left₀ (norm_nonneg _) hle 2
  norm_num at hsq hsq' hbad hE
  nlinarith [mul_le_mul_of_nonneg_right hsq' (mul_pos (by norm_num : (0 : ℝ) < 4 * 1000000 ^ 4) hE).le]

/-! ## The family z0 -/

/-- The family z0's check fails on the 17 × 17 grid (row 14). -/
theorem control_cover_z0 : famZ0.cover 16 (38221 / 10000) (38222 / 10000) = false :=
  cover_false_of_row famZ0 (a := 14) (by norm_num) (by decide +kernel)

/-- The family z0 with S = 0.91. -/
def famZ0c : Fam := { famZ0 with K := 4 * (91 / 100) ^ 2 }

/-- The point ν = 3, j = 1000000 as a box in s = 1/ν and u = ν/j. -/
def box_z0 : Box :=
  ⟨1 / 3, 1 / 3, 3 / 1000000, 3 / 1000000, 38221 / 10000, 38222 / 10000⟩

theorem box_z0_bad : famZ0c.bad box_z0 = true := by decide +kernel

/-- **Control:** j²‖C‖ ≤ 0.91|p|ν^2 fails for the family z0 at ν = 3, j = 1000000, p = 1
(there j²‖C‖/ν^2 = 0.91881), so 0.953 cannot be replaced by 0.91. -/
theorem control_S_z0 :
    ¬ ‖Cg (M3 ((3 : ℕ) : ℝ) (1 : ℝ)) ω (3 : ℕ) id 0 (1000000 : ℕ)‖
      ≤ 91 / 100 * |(1 : ℝ)| * ((3 : ℕ) : ℝ) ^ 2 / ((1000000 : ℕ) : ℝ) ^ 2 := by
  intro hle
  rw [show ((1000000 : ℕ) : ℂ) = (((1000000 : ℕ) : ℝ) : ℂ) from (Complex.ofReal_natCast _).symm] at hle
  have hn0 : (0 : ℝ) < ((3 : ℕ) : ℝ) := by norm_num
  have hj : (2 : ℝ) < ((1000000 : ℕ) : ℝ) := by norm_num
  have hw : ω ≠ 0 := (lt_of_lt_of_le (by norm_num) Route3Sup.ω_ge).ne'
  have hE := evP_pos_z0 _ _ ω hn0 hj
  have hsq := norm_C_sq_z0 ((3 : ℕ) : ℝ) ((1000000 : ℕ) : ℝ) ω 1 (by norm_num) hj hw
  have hmem : box_z0.mem (1 / ((3 : ℕ) : ℝ)) (((3 : ℕ) : ℝ) / ((1000000 : ℕ) : ℝ)) ω := by
    simp only [Box.mem, box_z0]
    norm_num
    exact ⟨by linarith [Route3Sup.ω_ge], by linarith [Route3Sup.ω_le]⟩
  have hbad := famZ0c.bad_sound hmem box_z0_bad
  have hK : ((famZ0c.K : ℚ) : ℝ) = 4 * (91 / 100) ^ 2 := by
    simp only [famZ0c]
    push_cast
    ring
  have e1 : famZ0c.Fs = famZ0.Fs := rfl
  have e2 : famZ0c.nR = famZ0.nR := rfl
  have e3 : famZ0c.nI = famZ0.nI := rfl
  rw [hK, e1, e2, e3] at hbad
  have hsq' := pow_le_pow_left₀ (norm_nonneg _) hle 2
  norm_num at hsq hsq' hbad hE
  nlinarith [mul_le_mul_of_nonneg_right hsq' (mul_pos (by norm_num : (0 : ℝ) < 4 * 1000000 ^ 4) hE).le]

/-! ## The family p2 -/

/-- The family p2's check fails on the 13 × 13 grid (row 12). -/
theorem control_cover_p2 : famP2.cover 12 (38221 / 10000) (38222 / 10000) = false :=
  cover_false_of_row famP2 (a := 12) (by norm_num) (by decide +kernel)

/-- The family p2 with S = 1.04. -/
def famP2c : Fam := { famP2 with K := 16 * (104 / 100) ^ 2 }

/-- The point ν = 3, j = 1000000 as a box in s = 1/ν and u = ν/j. -/
def box_p2 : Box :=
  ⟨1 / 3, 1 / 3, 3 / 1000000, 3 / 1000000, 38221 / 10000, 38222 / 10000⟩

theorem box_p2_bad : famP2c.bad box_p2 = true := by decide +kernel

/-- **Control:** j²‖C‖ ≤ 1.04|p|ν^1 fails for the family p2 at ν = 3, j = 1000000, p = 1
(there j²‖C‖/ν^1 = 1.04722), so 1.1776 cannot be replaced by 1.04. -/
theorem control_S_p2 :
    ¬ ‖Cg (M3 (((3 : ℕ) : ℝ) + 2) (1 : ℝ)) ω (3 : ℕ) id 2 (1000000 : ℕ)‖
      ≤ 104 / 100 * |(1 : ℝ)| * ((3 : ℕ) : ℝ) / ((1000000 : ℕ) : ℝ) ^ 2 := by
  intro hle
  rw [show ((1000000 : ℕ) : ℂ) = (((1000000 : ℕ) : ℝ) : ℂ) from (Complex.ofReal_natCast _).symm] at hle
  have hn0 : (0 : ℝ) < ((3 : ℕ) : ℝ) := by norm_num
  have hj : (2 : ℝ) < ((1000000 : ℕ) : ℝ) := by norm_num
  have hw : ω ≠ 0 := (lt_of_lt_of_le (by norm_num) Route3Sup.ω_ge).ne'
  have hE := evP_pos_p2 _ _ ω hn0 hj
  have hsq := norm_C_sq_p2 ((3 : ℕ) : ℝ) ((1000000 : ℕ) : ℝ) ω 1 (by norm_num) hj hw
  have hmem : box_p2.mem (1 / ((3 : ℕ) : ℝ)) (((3 : ℕ) : ℝ) / ((1000000 : ℕ) : ℝ)) ω := by
    simp only [Box.mem, box_p2]
    norm_num
    exact ⟨by linarith [Route3Sup.ω_ge], by linarith [Route3Sup.ω_le]⟩
  have hbad := famP2c.bad_sound hmem box_p2_bad
  have hK : ((famP2c.K : ℚ) : ℝ) = 16 * (104 / 100) ^ 2 := by
    simp only [famP2c]
    push_cast
    ring
  have e1 : famP2c.Fs = famP2.Fs := rfl
  have e2 : famP2c.nR = famP2.nR := rfl
  have e3 : famP2c.nI = famP2.nI := rfl
  rw [hK, e1, e2, e3] at hbad
  have hsq' := pow_le_pow_left₀ (norm_nonneg _) hle 2
  norm_num at hsq hsq' hbad hE
  nlinarith [mul_le_mul_of_nonneg_right hsq' (mul_pos (by norm_num : (0 : ℝ) < 16 * 1000000 ^ 4) hE).le]

/-! ## The family p1 -/

/-- The family p1's check fails on the 57 × 57 grid (row 56). -/
theorem control_cover_p1 : famP1.cover 56 (38221 / 10000) (38222 / 10000) = false :=
  cover_false_of_row famP1 (a := 56) (by norm_num) (by decide +kernel)

/-- The family p1 with S = 2.57. -/
def famP1c : Fam := { famP1 with K := 4 * (257 / 100) ^ 2 }

/-- The point ν = 3, j = 1000000 as a box in s = 1/ν and u = ν/j. -/
def box_p1 : Box :=
  ⟨1 / 3, 1 / 3, 3 / 1000000, 3 / 1000000, 38221 / 10000, 38222 / 10000⟩

theorem box_p1_bad : famP1c.bad box_p1 = true := by decide +kernel

/-- **Control:** j²‖C‖ ≤ 2.57|p|ν^2 fails for the family p1 at ν = 3, j = 1000000, p = 1
(there j²‖C‖/ν^2 = 2.57572), so 2.6324 cannot be replaced by 2.57. -/
theorem control_S_p1 :
    ¬ ‖Cg (M3 (((3 : ℕ) : ℝ) + 2) (1 : ℝ)) ω (3 : ℕ) id 1 (1000000 : ℕ)‖
      ≤ 257 / 100 * |(1 : ℝ)| * ((3 : ℕ) : ℝ) ^ 2 / ((1000000 : ℕ) : ℝ) ^ 2 := by
  intro hle
  rw [show ((1000000 : ℕ) : ℂ) = (((1000000 : ℕ) : ℝ) : ℂ) from (Complex.ofReal_natCast _).symm] at hle
  have hn0 : (0 : ℝ) < ((3 : ℕ) : ℝ) := by norm_num
  have hj : (2 : ℝ) < ((1000000 : ℕ) : ℝ) := by norm_num
  have hw : ω ≠ 0 := (lt_of_lt_of_le (by norm_num) Route3Sup.ω_ge).ne'
  have hE := evP_pos_p1 _ _ ω hn0 hj
  have hsq := norm_C_sq_p1 ((3 : ℕ) : ℝ) ((1000000 : ℕ) : ℝ) ω 1 (by norm_num) hj hw
  have hmem : box_p1.mem (1 / ((3 : ℕ) : ℝ)) (((3 : ℕ) : ℝ) / ((1000000 : ℕ) : ℝ)) ω := by
    simp only [Box.mem, box_p1]
    norm_num
    exact ⟨by linarith [Route3Sup.ω_ge], by linarith [Route3Sup.ω_le]⟩
  have hbad := famP1c.bad_sound hmem box_p1_bad
  have hK : ((famP1c.K : ℚ) : ℝ) = 4 * (257 / 100) ^ 2 := by
    simp only [famP1c]
    push_cast
    ring
  have e1 : famP1c.Fs = famP1.Fs := rfl
  have e2 : famP1c.nR = famP1.nR := rfl
  have e3 : famP1c.nI = famP1.nI := rfl
  rw [hK, e1, e2, e3] at hbad
  have hsq' := pow_le_pow_left₀ (norm_nonneg _) hle 2
  norm_num at hsq hsq' hbad hE
  nlinarith [mul_le_mul_of_nonneg_right hsq' (mul_pos (by norm_num : (0 : ℝ) < 4 * 1000000 ^ 4) hE).le]

end DSS.Route3SupCtl
