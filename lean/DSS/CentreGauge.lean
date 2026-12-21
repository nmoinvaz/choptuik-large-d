import Mathlib
import DSS.CssConstraint

/-!
# The scaling symmetry and the centre's indicial matrix (proof/B3_borel.md §2.2–2.3, Lemmas B3.2 and B3.3;
notes/NEG_N.md §1; proof/FORMAL.md row 43; #1312)

E1–E4 are the equations of `DSS/CssConstraint.lean` (`CssConstraint.Eqs`, for fields b, c, p, m of x, G = (n − 1) c (b − 1)):

* E1: x c′ = (n − 1) c (b − 1);   E2: x b′ = b (p² + m²) − (n − 1) b (b − 1);
* E3: x (x − c) p′ = G p − c p + (n/2) c (p + m);   E4: x (x + c) m′ = −G m + c m − (n/2) c (p + m).

* `eqs_scale`, `solves_scale` (Lemma B3.2). If (p, m, b, c) solves E1–E4 at x/λ, then (p, m, b, λ c)(x/λ) solves them at
  x, for λ ≠ 0 and every n. In jet variables (values and derivatives at a point as numbers) the derivatives of the
  scaled fields are b′/λ, c′, p′/λ, m′/λ; for fields differentiable at x/λ the same with `HasDerivAt`. The note's proof
  is a line per equation; this is the same line per equation.
* `centreMat`, `det_centreMat` (Lemma B3.3, the 2 × 2 system). At the centre c = 1, b = 1 and G = 0, and the part of E3,
  E4 that acts on the coefficient of x^j in (p, m) is the indicial operator `indP`, `indM`: E3 reads
  −x p′ + p − (n/2)(p + m) = 0 and E4 reads x m′ − m + (n/2)(p + m) = 0 once the terms that raise the power of x (x² p′,
  x² m′ and the lower terms of c, b, G) are dropped. On x^j (α, β) it is the matrix `centreMat n j` with determinant
  −(j − 1)(j − 1 + n) (`det_centreMat`): invertible exactly when j ≠ 1 and n ≠ 1 − j (`centreMat_invertible_iff`, for
  j ≥ 2 the poles of the note), and at j = 1 its kernel is α = −β, the free datum p₁ = −m₁ (`centreMat_one_ker`).

Not in Lean here: that the full recursion (the other terms of E1–E4, the θ-harmonics and ω of the note's M-harmonic model)
has this matrix as its indicial part, and the rational dependence of the coefficients on n (Lemma B3.3's induction).

With the signs of their lower-order terms flipped, the operators of the (p, m) system read "−x p_x − p + (n/2)(p + m)"
and "x m_x + m − (n/2)(p + m)". Their determinant on x^j is −(j + 1)(j + 1 − n), not the −(j − 1)(j − 1 + n) that E3, E4
give (`det_note_printed`, a mutated statement that shows the difference), so the determinant fixes the signs printed in
the note's proof of B3.3 (proof/C_selection.md §1 gives E3, E4). Each theorem that is not a control has a mutation in
`review/MustFail1312b.lean`; the controls are mutated statements proved false.
-/

namespace DSS.CentreGauge

open DSS.CssConstraint

noncomputable section

/-- E1–E4 at a point x (values and derivatives) hold for the fields at x. -/
def SolvesAt (n x : ℝ) (b c p m : ℝ → ℝ) : Prop :=
  ∃ b' c' p' m' : ℝ, HasDerivAt b b' x ∧ HasDerivAt c c' x ∧ HasDerivAt p p' x ∧ HasDerivAt m m' x ∧
    Eqs n x (b x) (c x) (p x) (m x) b' c' p' m'

/-- Lemma B3.2 in jet variables: the scaled jets (b′/λ, c′, p′/λ, m′/λ) satisfy E1–E4 at x = λ X with c replaced by λ c. -/
theorem eqs_scale {n X b c p m b' c' p' m' : ℝ} (lam : ℝ) (hl : lam ≠ 0)
    (h : Eqs n X b c p m b' c' p' m') :
    Eqs n (lam * X) b (lam * c) p m (b' / lam) c' (p' / lam) (m' / lam) := by
  obtain ⟨e1, e2, e3, e4⟩ := h
  refine ⟨?_, ?_, ?_, ?_⟩
  · linear_combination lam * e1
  · have h : lam * X * (b' / lam) = X * b' := by field_simp
    rw [h, e2]
  · have h : lam * X * (lam * X - lam * c) * (p' / lam) = lam * (X * (X - c) * p') := by field_simp
    rw [h, e3]; ring
  · have h : lam * X * (lam * X + lam * c) * (m' / lam) = lam * (X * (X + c) * m') := by field_simp
    rw [h, e4]; ring

/-- Lemma B3.2: if (p, m, b, c) solves E1–E4 at X, then (p, m, b, λ c)(x/λ) solves them at x = λ X. -/
theorem solves_scale {n X : ℝ} {b c p m : ℝ → ℝ} (lam : ℝ) (hl : lam ≠ 0) (h : SolvesAt n X b c p m) :
    SolvesAt n (lam * X) (fun x => b (x / lam)) (fun x => lam * c (x / lam)) (fun x => p (x / lam))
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

/-! ### The indicial matrix at the centre -/

/-- E3 at the centre (c = 1, b = 1, G = 0), without the terms that raise the power of x: −x p′ + p − (n/2)(p + m). -/
def indP (n x p p' m : ℝ) : ℝ := -x * p' + p - n / 2 * (p + m)

/-- E4 at the centre, the same way: x m′ − m + (n/2)(p + m). -/
def indM (n x p m m' : ℝ) : ℝ := x * m' - m + n / 2 * (p + m)

/-- The indicial operators on x^j (α, β): the coefficient of x^j in (E3, E4) is `centreMat n j` applied to (α, β). -/
def centreMat (n : ℝ) (j : ℕ) : Matrix (Fin 2) (Fin 2) ℝ :=
  !![1 - j - n / 2, -(n / 2); n / 2, j - 1 + n / 2]

@[simp] theorem centreMat_00 (n : ℝ) (j : ℕ) : centreMat n j 0 0 = 1 - j - n / 2 := by simp [centreMat]
@[simp] theorem centreMat_01 (n : ℝ) (j : ℕ) : centreMat n j 0 1 = -(n / 2) := by simp [centreMat]
@[simp] theorem centreMat_10 (n : ℝ) (j : ℕ) : centreMat n j 1 0 = n / 2 := by simp [centreMat]
@[simp] theorem centreMat_11 (n : ℝ) (j : ℕ) : centreMat n j 1 1 = j - 1 + n / 2 := by simp [centreMat]

theorem indicial_pow (n : ℝ) (j : ℕ) (α β x : ℝ) :
    indP n x (α * x ^ j) (α * (j * x ^ (j - 1))) (β * x ^ j) =
      x ^ j * ((centreMat n j) 0 0 * α + (centreMat n j) 0 1 * β) ∧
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

/-- Lemma B3.3's 2 × 2 determinant. -/
theorem det_centreMat (n : ℝ) (j : ℕ) : (centreMat n j).det = -((j - 1) * (j - 1 + n)) := by
  rw [centreMat, Matrix.det_fin_two_of]
  ring

/-- It is invertible exactly when j ≠ 1 and n ≠ 1 − j. -/
theorem centreMat_invertible_iff (n : ℝ) (j : ℕ) :
    (centreMat n j).det ≠ 0 ↔ (j : ℝ) ≠ 1 ∧ (j : ℝ) - 1 + n ≠ 0 := by
  rw [det_centreMat, neg_ne_zero, mul_ne_zero_iff, sub_ne_zero]

/-- At j = 1 the kernel is α = −β: the free datum p₁ = −m₁ of the centre. -/
theorem centreMat_one_ker (n : ℝ) (hn : n ≠ 0) (α β : ℝ) :
    ((centreMat n 1) 0 0 * α + (centreMat n 1) 0 1 * β = 0 ∧ (centreMat n 1) 1 0 * α + (centreMat n 1) 1 1 * β = 0)
      ↔ α = -β := by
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

/-- The operators with the lower-order signs flipped, on x^j (α, β): determinant −(j + 1)(j + 1 − n). -/
def notePrinted (n : ℝ) (j : ℕ) : Matrix (Fin 2) (Fin 2) ℝ :=
  !![-(j : ℝ) - 1 + n / 2, n / 2; -(n / 2), j + 1 - n / 2]

theorem det_note_printed (n : ℝ) (j : ℕ) : (notePrinted n j).det = -((j + 1) * (j + 1 - n)) := by
  rw [notePrinted, Matrix.det_fin_two_of]
  ring

/-! ### Controls -/

/-- Control: without the factor λ on c the scaling is false (n = 2, X = 1, λ = 2, b = 3, c = 1, p = m = 0). -/
theorem control_scale_no_c : ¬ ∀ (n X b c p m b' c' p' m' lam : ℝ), lam ≠ 0 → Eqs n X b c p m b' c' p' m' →
    Eqs n (lam * X) b c p m (b' / lam) c' (p' / lam) (m' / lam) := by
  intro h
  have := h 2 1 3 1 0 0 (-6) 2 0 0 2 (by norm_num) ⟨by norm_num, by norm_num, by norm_num, by norm_num⟩
  obtain ⟨e1, -⟩ := this
  norm_num at e1

/-- Control: the determinant −(j − 1)(j + 1 + n) is false at n = 1, j = 2 (the true value is −2). -/
theorem control_det_sign : ¬ ∀ (n : ℝ) (j : ℕ), (centreMat n j).det = -((j - 1) * (j + 1 + n)) := by
  intro h
  have := h 1 2
  rw [det_centreMat] at this
  norm_num at this

/-- Control: the matrix of the flipped operators is not the one of E3, E4 (at n = 1, j = 2 the determinants are
−2 and −6). -/
theorem control_note_printed : ¬ ∀ (n : ℝ) (j : ℕ), (notePrinted n j).det = (centreMat n j).det := by
  intro h
  have := h 1 2
  rw [det_note_printed, det_centreMat] at this
  norm_num at this

end

end DSS.CentreGauge
