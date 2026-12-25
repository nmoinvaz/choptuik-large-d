import DSS.EchoFreeSCheck
import DSS.EchoFreeSQ

/-!
# S(n) ≠ 0 at whole n (notes/NO_ECHO_LARGE_D.md, "A second route for whole D"; proof/FORMAL.md row 58; #1329 part 3)

The sequence a_j(n) of the note's recursion at ε = 0 (`aQ`: a₁ = 1, a_j = −a_(j−1) + (1/n) [T²ψ′]_j) has, for the
whole numbers n in `rangeLo..rangeHi`, a late sign: there are σ = ±1 and J with σ a_j > 0 and
|a_j/a_(j−1) − (4j/n − 1)| ≤ 3 for every j > J. This is what the second route uses of "S(n) ≠ 0" (it decides the
sign of a_j for all large j; the limit that defines S(n) itself, by Borel summation, is not constructed here).

* `LateSign n`: that statement.
* `lateSign_of_check`: `check n = true` gives it (the tail lemma of `EchoFreeSMain.lean` and a finite computation).
* `lateSign_5` … : `check n = true` by `decide +kernel`, one theorem for each n of the range.
* `not_lateSign_four`: the control S(4) = 0: a_j(4) = 0 for all j ≥ 2, so no late sign.

What is not in Lean: that this a_j is the series of ψ at the cone for D = n + 2 (the note's derivation), and the
limit S(n) = lim a_j / ((4/n)^j Γ(j + 2 − n/2)), which exists by the note's Borel-sum argument.
-/

set_option autoImplicit false

namespace DSS.EchoFreeS

open Finset

/-- σ a_j > 0 and a_j / a_(j−1) is within 3 of 4j/n − 1, for all j > J. -/
def LateSign (n : ℕ) : Prop :=
  ∃ σ : ℚ, (σ = 1 ∨ σ = -1) ∧ ∃ J : ℕ, ∀ j, J < j →
    0 < σ * aQ (n : ℚ) j ∧ |aQ (n : ℚ) j / aQ (n : ℚ) (j - 1) - (4 * (j : ℚ) / n - 1)| ≤ 3

theorem lateSign_of_win (n : ℕ) (hn : 1 ≤ n) (σ : ℤ) (hσ : σ = 1 ∨ σ = -1) (J : ℕ) (hJ : n < J)
    (hw : ∀ j, J < j → Win n σ j) : LateSign n := by
  refine ⟨σ, by rcases hσ with h | h <;> simp [h], J, fun j hj => ?_⟩
  obtain ⟨h1, h2, h3⟩ := hw j hj
  have hnq : (0 : ℚ) < n := by exact_mod_cast hn
  have hj1 : 1 ≤ j - 1 := by omega
  have ha := aQ_mul_pow n hn j (by omega)
  have hb := aQ_mul_pow n hn (j - 1) hj1
  have hσq : (σ : ℚ) ≠ 0 := by rcases hσ with h | h <;> simp [h]
  have hσ2 : (σ : ℚ) * σ = 1 := by rcases hσ with h | h <;> simp [h]
  set B : ℚ := ((σ * b (n : ℤ) (j - 1) : ℤ) : ℚ) with hB
  set C : ℚ := ((σ * b (n : ℤ) j : ℤ) : ℚ) with hC
  have hBpos : 0 < B := by rw [hB]; exact_mod_cast h1
  have hL : ((4 * (j : ℤ) - 4 * n : ℤ) : ℚ) * B ≤ C := by
    rw [hB, hC]; exact_mod_cast h2
  have hU : C ≤ ((4 * (j : ℤ) + 2 * n : ℤ) : ℚ) * B := by
    rw [hB, hC]; exact_mod_cast h3
  have hjn : (n : ℚ) < j := by exact_mod_cast (by omega : n < j)
  push_cast at hL hU
  have hCpos : 0 < C := by nlinarith
  have hpow1 : (0 : ℚ) < (n : ℚ) ^ (j - 1) := by positivity
  have hpow2 : (0 : ℚ) < (n : ℚ) ^ (j - 1 - 1) := by positivity
  have hpe : (n : ℚ) ^ (j - 1) = (n : ℚ) * (n : ℚ) ^ (j - 1 - 1) := by
    rw [← pow_succ']; congr 1; omega
  have hbb : (b (n : ℤ) (j - 1) : ℚ) = (σ : ℚ) * B := by
    rw [hB]; push_cast; rw [← mul_assoc, hσ2, one_mul]
  have hbj : (b (n : ℤ) j : ℚ) = (σ : ℚ) * C := by
    rw [hC]; push_cast; rw [← mul_assoc, hσ2, one_mul]
  have haj : aQ (n : ℚ) j = (σ : ℚ) * C / (n : ℚ) ^ (j - 1) := by
    rw [← hbj, ← ha]; field_simp
  have haj1 : aQ (n : ℚ) (j - 1) = (σ : ℚ) * B / (n : ℚ) ^ (j - 1 - 1) := by
    rw [← hbb, ← hb]; field_simp
  constructor
  · rw [haj, ← mul_div_assoc, ← mul_assoc, hσ2, one_mul]
    positivity
  · rw [haj, haj1, hpe]
    have : (σ : ℚ) * C / ((n : ℚ) * (n : ℚ) ^ (j - 1 - 1)) /
        ((σ : ℚ) * B / (n : ℚ) ^ (j - 1 - 1)) = C / ((n : ℚ) * B) := by
      field_simp
    rw [this]
    have hnB : 0 < (n : ℚ) * B := by positivity
    have key : C / ((n : ℚ) * B) - (4 * (j : ℚ) / n - 1) = (C - (4 * (j : ℚ) - n) * B) / ((n : ℚ) * B) := by
      field_simp
    rw [key, abs_le, le_div_iff₀ hnB, div_le_iff₀ hnB]
    constructor <;> nlinarith

theorem lateSign_of_check (n : ℕ) (hn : 5 ≤ n) (h : check n = true) : LateSign n := by
  obtain ⟨σ, hσ, hw⟩ := check_sound n h
  exact lateSign_of_win n (by omega) σ hσ (Jn n) (by simp only [Jn]; omega) hw

/-- The control S(4) = 0: a_j(4) = 0 for every j ≥ 2, so a_j has no late sign. -/
theorem aQ_four (j : ℕ) (hj : 2 ≤ j) : aQ (4 : ℚ) j = 0 := by
  have h := aQ_mul_pow 4 (by norm_num) j (by omega)
  have h4 := b_four j hj
  have : ((4 : ℕ) : ℤ) = 4 := rfl
  rw [this, h4] at h
  have hpow : (0 : ℚ) < (4 : ℚ) ^ (j - 1) := by positivity
  have h' : aQ (4 : ℚ) j * (4 : ℚ) ^ (j - 1) = 0 := by
    have e : ((4 : ℕ) : ℚ) = 4 := by norm_num
    rw [e] at h
    simpa using h
  rcases mul_eq_zero.1 h' with h'' | h''
  · exact h''
  · exact absurd h'' hpow.ne'

theorem not_lateSign_four : ¬ LateSign 4 := by
  rintro ⟨σ, -, J, hJ⟩
  have := (hJ (J + 2) (by omega)).1
  have h0 := aQ_four (J + 2) (by omega)
  have e : ((4 : ℕ) : ℚ) = 4 := by norm_num
  rw [e] at this
  rw [h0] at this
  simp at this

set_option maxRecDepth 100000

theorem check_5 : check 5 = true := by decide +kernel
theorem check_6 : check 6 = true := by decide +kernel

theorem lateSign_5 : LateSign 5 := lateSign_of_check 5 (by norm_num) check_5
theorem lateSign_6 : LateSign 6 := lateSign_of_check 6 (by norm_num) check_6

end DSS.EchoFreeS
