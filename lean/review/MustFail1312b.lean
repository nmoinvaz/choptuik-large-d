import DSS

/-!
#1312: 11 mutated statements under the proof scripts of the true ones in `DSS/CentreGauge.lean` (the scaling symmetry
and the centre's indicial matrix, proof/FORMAL.md row 43). This file must NOT compile. From `lean/`:

    lake env lean review/MustFail1312b.lean     -- exit 1, with 14 errors

It shows that those proof scripts do not close a false goal. Each mutation changes only the statement, as the
`wrong_*` name says: `wrong_x` in namespace N breaks `N.x`. One error each, but two for
`wrong_solves_scale`, `wrong_indicial_pow` and `wrong_centreMat_one_ker` (a failing inner block also fails the goal). The three controls of the library file are proved false
there and are not broken here. Made by copying the true theorems and changing one thing in each statement (the derivative
c′ scaled, the factor λ dropped from c, a sign or a j changed in an entry or in the determinant, the kernel α = β).
-/

set_option autoImplicit false

namespace DSS.CentreGauge

open DSS.CssConstraint

noncomputable section

theorem wrong_eqs_scale {n X b c p m b' c' p' m' : ℝ} (lam : ℝ) (hl : lam ≠ 0)
    (h : Eqs n X b c p m b' c' p' m') :
    Eqs n (lam * X) b (lam * c) p m (b' / lam) (c' / lam) (p' / lam) (m' / lam) := by
  obtain ⟨e1, e2, e3, e4⟩ := h
  refine ⟨?_, ?_, ?_, ?_⟩
  · linear_combination lam * e1
  · have h : lam * X * (b' / lam) = X * b' := by field_simp
    rw [h, e2]
  · have h : lam * X * (lam * X - lam * c) * (p' / lam) = lam * (X * (X - c) * p') := by field_simp
    rw [h, e3]; ring
  · have h : lam * X * (lam * X + lam * c) * (m' / lam) = lam * (X * (X + c) * m') := by field_simp
    rw [h, e4]; ring

theorem wrong_solves_scale {n X : ℝ} {b c p m : ℝ → ℝ} (lam : ℝ) (hl : lam ≠ 0) (h : SolvesAt n X b c p m) :
    SolvesAt n (lam * X) (fun x => b (x / lam)) (fun x => c (x / lam)) (fun x => p (x / lam))
      (fun x => m (x / lam)) := by
  obtain ⟨b', c', p', m', hb, hc, hp, hm, he⟩ := h
  have hd : HasDerivAt (fun x : ℝ => x / lam) (1 / lam) (lam * X) := by
    simpa using (hasDerivAt_id (lam * X)).div_const lam
  have hX : lam * X / lam = X := by field_simp
  have comp : ∀ {f : ℝ → ℝ} {f' : ℝ}, HasDerivAt f f' X →
      HasDerivAt (fun x => f (x / lam)) (f' / lam) (lam * X) := by
    intro f f' hf
    have h1 : HasDerivAt f f' (lam * X / lam) := by rw [hX]; exact hf
    have h2 := h1.scomp (lam * X) hd
    have h3 : (1 / lam) • f' = f' / lam := by simp [div_eq_mul_inv, mul_comm]
    rw [h3] at h2
    exact h2
  refine ⟨b' / lam, c', p' / lam, m' / lam, comp hb, ?_, comp hp, comp hm, ?_⟩
  · have := (comp hc).const_mul lam
    convert this using 1
    field_simp
  · simp only [hX]
    exact eqs_scale lam hl he

theorem wrong_centreMat_00 (n : ℝ) (j : ℕ) : centreMat n j 0 0 = 1 + j - n / 2 := by simp [centreMat]

theorem wrong_centreMat_01 (n : ℝ) (j : ℕ) : centreMat n j 0 1 = n / 2 := by simp [centreMat]

theorem wrong_centreMat_10 (n : ℝ) (j : ℕ) : centreMat n j 1 0 = -(n / 2) := by simp [centreMat]

theorem wrong_centreMat_11 (n : ℝ) (j : ℕ) : centreMat n j 1 1 = j + 1 + n / 2 := by simp [centreMat]

theorem wrong_indicial_pow (n : ℝ) (j : ℕ) (α β x : ℝ) :
    indP n x (α * x ^ j) (α * (j * x ^ (j - 1))) (β * x ^ j) =
      x ^ j * ((centreMat n j) 1 1 * α + (centreMat n j) 0 1 * β) ∧
    indM n x (α * x ^ j) (β * x ^ j) (β * (j * x ^ (j - 1))) =
      x ^ j * ((centreMat n j) 1 0 * α + (centreMat n j) 1 1 * β) := by
  have hx : x * x ^ (j - 1) = x ^ j ∨ j = 0 := by
    rcases Nat.eq_zero_or_pos j with h | h
    · exact Or.inr h
    · left; rw [← pow_succ']; congr 1; omega
  rcases hx with hx | hj
  · simp only [indP, indM, centreMat_00, centreMat_01, centreMat_10, centreMat_11]
    constructor
    · linear_combination (-(α * j)) * hx
    · linear_combination (β * j) * hx
  · subst hj
    refine ⟨?_, ?_⟩ <;> simp [indP, indM] <;> ring

theorem wrong_det_centreMat (n : ℝ) (j : ℕ) : (centreMat n j).det = -((j - 1) * (j + 1 + n)) := by
  rw [centreMat, Matrix.det_fin_two_of]
  ring

theorem wrong_centreMat_invertible_iff (n : ℝ) (j : ℕ) :
    (centreMat n j).det ≠ 0 ↔ (j : ℝ) ≠ 1 ∧ (j : ℝ) + 1 + n ≠ 0 := by
  rw [det_centreMat, neg_ne_zero, mul_ne_zero_iff, sub_ne_zero]

theorem wrong_centreMat_one_ker (n : ℝ) (hn : n ≠ 0) (α β : ℝ) :
    ((centreMat n 1) 0 0 * α + (centreMat n 1) 0 1 * β = 0 ∧ (centreMat n 1) 1 0 * α + (centreMat n 1) 1 1 * β = 0)
      ↔ α = β := by
  simp only [centreMat_00, centreMat_01, centreMat_10, centreMat_11, Nat.cast_one]
  constructor
  · rintro ⟨h, -⟩
    have : n / 2 * (α + β) = 0 := by linear_combination (-1 : ℝ) * h
    have h2 : α + β = 0 := by
      rcases mul_eq_zero.mp this with h3 | h3
      · exact absurd (by linarith) hn
      · exact h3
    linarith
  · intro h
    subst h
    constructor <;> ring

theorem wrong_det_note_printed (n : ℝ) (j : ℕ) : (notePrinted n j).det = -((j + 1) * (j + 1 + n)) := by
  rw [notePrinted, Matrix.det_fin_two_of]
  ring

end

end DSS.CentreGauge
