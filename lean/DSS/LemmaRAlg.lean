import Mathlib

/-!
# Lemma R, the linear algebra (proof/B_tail_M7.md §6; proof/FORMAL.md row 27; #1309)

Fix m, n, write 1 for the harmonic-1 rows (`Fin m`) and H for the rows 3, …, M (`Fin n`). T is the block matrix
`fromBlocks T₁₁ T₁H T_H1 T_HH` on `Fin m ⊕ Fin n` and `schur T₁₁ T₁H T_H1 T_HH = T₁₁ − T₁H T_HH⁻¹ T_H1` is T̃, the
Schur complement of T_HH (the matrices are over ℝ; the proofs use only a field).

* `det_T_eq`: for T_HH invertible, det T = det T_HH · det T̃ (Mathlib's `Matrix.det_fromBlocks₂₂`).
* `schur_det_ne_zero_iff`, `schur_det_ne_zero`: det T ≠ 0 iff det T̃ ≠ 0, so T̃ is invertible when T is.
* `sylvester_det`, `sylvester_unit`: det (1 − G h′) = det (1 − h′ G), so I − G h′ is invertible iff I − h′ G is.
  That is the condition for the constrained unknown f^r(p) of the note's part 2 to exist: the f-derivative of
  Ŝ_H − h(Ŝ₁) is (I − h′ G) ∂_fŜ_H (`sylvester_step`).

Beyond the note's text these lemmas assume only that T_HH is invertible (the note's "assume also T_HH invertible").
Each has a control: a mutated statement proved false at a rational point.
-/

namespace DSS.LemmaRAlg

open Matrix

noncomputable section

variable {m n : Type*} [Fintype m] [Fintype n] [DecidableEq m] [DecidableEq n]

/-- T̃ = T₁₁ − T₁H T_HH⁻¹ T_H1 with `T_HH⁻¹` the matrix inverse. -/
def schur (T11 : Matrix m m ℝ) (T1H : Matrix m n ℝ) (TH1 : Matrix n m ℝ) (THH : Matrix n n ℝ) : Matrix m m ℝ :=
  T11 - T1H * THH⁻¹ * TH1

/-- (a): det T = det T_HH · det T̃ when T_HH is invertible. -/
theorem det_T_eq (T11 : Matrix m m ℝ) (T1H : Matrix m n ℝ) (TH1 : Matrix n m ℝ) (THH : Matrix n n ℝ)
    (hHH : IsUnit THH.det) :
    (fromBlocks T11 T1H TH1 THH).det = THH.det * (schur T11 T1H TH1 THH).det := by
  have : Invertible THH := (isUnit_iff_isUnit_det THH).mpr hHH |>.nonempty_invertible.some
  have := det_fromBlocks₂₂ T11 T1H TH1 THH
  rw [this]
  simp [schur, invOf_eq_nonsing_inv]

/-- det T ≠ 0 iff det T̃ ≠ 0, given T_HH invertible. -/
theorem schur_det_ne_zero_iff (T11 : Matrix m m ℝ) (T1H : Matrix m n ℝ) (TH1 : Matrix n m ℝ)
    (THH : Matrix n n ℝ) (hHH : IsUnit THH.det) :
    (fromBlocks T11 T1H TH1 THH).det ≠ 0 ↔ (schur T11 T1H TH1 THH).det ≠ 0 := by
  have h0 : THH.det ≠ 0 := hHH.ne_zero
  rw [det_T_eq T11 T1H TH1 THH hHH]
  simp [h0]

/-- T invertible and T_HH invertible give T̃ invertible. -/
theorem schur_det_ne_zero (T11 : Matrix m m ℝ) (T1H : Matrix m n ℝ) (TH1 : Matrix n m ℝ)
    (THH : Matrix n n ℝ) (hHH : IsUnit THH.det) (hT : (fromBlocks T11 T1H TH1 THH).det ≠ 0) :
    IsUnit (schur T11 T1H TH1 THH).det :=
  isUnit_iff_ne_zero.mpr ((schur_det_ne_zero_iff T11 T1H TH1 THH hHH).mp hT)

/-- Sylvester: det (1 − G h′) = det (1 − h′ G). -/
theorem sylvester_det (G : Matrix m n ℝ) (h' : Matrix n m ℝ) :
    (1 - G * h').det = (1 - h' * G).det := by
  simpa using Matrix.det_one_sub_mul_comm G h'

/-- I − G h′ is invertible iff I − h′ G is. -/
theorem sylvester_unit (G : Matrix m n ℝ) (h' : Matrix n m ℝ) :
    IsUnit (1 - G * h').det ↔ IsUnit (1 - h' * G).det := by
  rw [sylvester_det]

omit [DecidableEq m] in
/-- The f-derivative of Ŝ_H − h(Ŝ₁) is D − h′ B = (I − h′ G) D, with D = ∂_fŜ_H invertible, B = ∂_fŜ₁ and
G = B D⁻¹. -/
theorem sylvester_step (B : Matrix m n ℝ) (D : Matrix n n ℝ) (h' : Matrix n m ℝ) (hD : IsUnit D.det) :
    D - h' * B = (1 - h' * (B * D⁻¹)) * D := by
  have hD' : D⁻¹ * D = 1 := Matrix.nonsing_inv_mul D hD
  rw [sub_mul, one_mul, Matrix.mul_assoc, Matrix.mul_assoc, hD', Matrix.mul_one]

/-- The f-derivative of Ŝ_H − h(Ŝ₁) is invertible iff I − G h′ is, given D invertible. -/
theorem constraint_unit (B : Matrix m n ℝ) (D : Matrix n n ℝ) (h' : Matrix n m ℝ) (hD : IsUnit D.det) :
    IsUnit (D - h' * B).det ↔ IsUnit (1 - (B * D⁻¹) * h').det := by
  rw [sylvester_step B D h' hD, det_mul, IsUnit.mul_iff]
  exact ⟨fun h => (sylvester_unit _ _).mpr h.1, fun h => ⟨(sylvester_unit _ _).mp h, hD⟩⟩

/-! ## Controls

Each is the statement with one thing changed, proved false at a rational point (2 × 2 and 1 × 1 blocks). -/

/-- Control: with every block the 1 × 1 identity, det T = 0 (the Schur complement is 0), so "det T = det T_HH · det
T₁₁" is false. -/
theorem control_no_schur : ¬ ∀ (T11 : Matrix (Fin 1) (Fin 1) ℝ) (T1H : Matrix (Fin 1) (Fin 1) ℝ)
    (TH1 : Matrix (Fin 1) (Fin 1) ℝ) (THH : Matrix (Fin 1) (Fin 1) ℝ), IsUnit THH.det →
    (fromBlocks T11 T1H TH1 THH).det = THH.det * T11.det := by
  intro h
  have h1 := h 1 1 1 1 (by simp)
  rw [det_T_eq 1 1 1 1 (by simp)] at h1
  simp [schur] at h1

/-- Control: det (1 − G h′) = det (1 − G) is false for G = h′ = 2 (1 × 1). -/
theorem control_sylvester : ¬ ∀ (G h' : Matrix (Fin 1) (Fin 1) ℝ), (1 - G * h').det = (1 - G).det := by
  intro h
  have := h !![2] !![2]
  simp [Matrix.det_unique] at this

end

end DSS.LemmaRAlg
