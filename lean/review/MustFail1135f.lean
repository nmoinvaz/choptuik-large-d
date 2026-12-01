import DSS

/-!
#1135: 12 mutated statements under the proof scripts of the true ones in `DSS/FastEigenvalues.lean` (row 11 of
proof/FORMAL.md, Lemma B2(M); the controls are not copied). This file must NOT compile. From `lean/`:

    lake env lean review/MustFail1135f.lean      -- exit 1, with 16 errors (a script can fail at several steps)

It shows that those proof scripts do not close a false goal. Each mutated statement is false at the point its
docstring names. Made by the scratch script `mkmustfail1135f.py`, which copies each true theorem and changes only its
statement.
-/

namespace DSS.FastEigenvalues

open Matrix Polynomial

noncomputable section

/-- x c_x = n c (b − 1): false at Y = (0, 0, 2, 1), x = 2, where x c_x = n − 1. -/
theorem wrong_rhs_eqs (n x : ℝ) (Y : Fin 4 → ℝ) (hx : x ≠ 0) (h1 : x - Y 3 ≠ 0) (h2 : x + Y 3 ≠ 0) :
    x * (x - Y 3) * rhs n x Y 0
        = (n - 1) * Y 3 * (Y 2 - 1) * Y 0 - Y 3 * Y 0 + n / 2 * Y 3 * (Y 0 + Y 1) ∧
      x * (x + Y 3) * rhs n x Y 1
        = -((n - 1) * Y 3 * (Y 2 - 1) * Y 1) + Y 3 * Y 1 - n / 2 * Y 3 * (Y 0 + Y 1) ∧
      x * rhs n x Y 2 = Y 2 * (Y 0 ^ 2 + Y 1 ^ 2) - (n - 1) * Y 2 * (Y 2 - 1) ∧
      x * rhs n x Y 3 = n * Y 3 * (Y 2 - 1) := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> simp only [rhs] <;> simp <;> field_simp

/-- rhs = (n + 1) 𝓕₁ + 𝓕₀: false at Y = (0, 0, 2, 1), x = 2, where 𝓕₁'s c component is 1/2. -/
theorem wrong_rhs_split (n x : ℝ) (Y : Fin 4 → ℝ) : rhs n x Y = (n + 1) • F1 x Y + F0 x Y := by
  ext i
  fin_cases i <;> simp [rhs, F1, F0] <;> ring

/-- 𝓕₁ = 0 exactly where b = 1 and p − m = 0: false at Y = (1, −1, 1, 1), x = 2, where 𝓕₁ = 0 and p − m = 2. -/
theorem wrong_F1_eq_zero_iff (x : ℝ) (Y : Fin 4 → ℝ) (hc : Y 3 ≠ 0) (hx : x ≠ 0) (h1 : x - Y 3 ≠ 0) :
    F1 x Y = 0 ↔ Y 2 = 1 ∧ Y 0 - Y 1 = 0 := by
  constructor
  · intro h
    have h3 := congrFun h 3
    have h0 := congrFun h 0
    simp [F1, hx, hc, sub_eq_zero] at h3
    simp [F1, h3, hx, h1, hc] at h0
    exact ⟨h3, h0⟩
  · rintro ⟨hb, hu⟩
    ext i
    fin_cases i <;> simp [F1, hb, hu]

/-- (N/d)′ with the sign of the d′ term changed: false at N = 1, d = Z₀ + 1, Y = 0, where the derivative of 1/(Z₀ + 1)
is v ↦ −v₀, not v ↦ v₀. -/
theorem wrong_quot_hasFDerivAt {N d : (Fin 4 → ℝ) → ℝ} {N' d' : (Fin 4 → ℝ) →L[ℝ] ℝ} {Y : Fin 4 → ℝ}
    (hN : HasFDerivAt N N' Y) (hd : HasFDerivAt d d' Y) (h0 : d Y ≠ 0) :
    HasFDerivAt (fun Z => N Z / d Z) ((d Y)⁻¹ • N' + (N Y / d Y ^ 2) • d') Y := by
  have h := hN.mul ((hasFDerivAt_inv h0).comp Y hd)
  have hf : (fun Z => N Z / d Z) = N * ((fun x => x⁻¹) ∘ d) := by
    funext Z; simp [div_eq_mul_inv]
  rw [hf]
  refine h.congr_fderiv ?_
  ext v
  simp
  field_simp
  ring

/-- The derivative at (p, p, 1, c): false at x = 2, p = c = 1, where ∂𝓕₁,₁/∂b = −c m/(x (x + c)) = −1/6 and `jac`'s
entry (1, 2) is 1/6. -/
theorem wrong_hasFDerivAt_F1 (x p c : ℝ) (hx : x ≠ 0) (h1 : x - c ≠ 0) (h2 : x + c ≠ 0) :
    HasFDerivAt (F1 x) (LinearMap.toContinuousLinearMap (Matrix.toLin' (jac x p c))) ![p, p, 1, c] := by
  rw [hasFDerivAt_pi']
  have e : ∀ i, HasFDerivAt (fun Y : Fin 4 → ℝ => Y i) (ContinuousLinearMap.proj i : (Fin 4 → ℝ) →L[ℝ] ℝ)
      ![p, -p, 1, c] := fun i => hasFDerivAt_apply i _
  intro i
  fin_cases i
  · have hN := (((e 3).mul ((e 2).sub_const 1)).mul (e 0)).add
      (((e 3).mul ((e 0).add (e 1))).mul_const (1 / 2))
    have hd := ((e 3).const_sub x).const_mul x
    refine ((quot_hasFDerivAt hN hd (by simpa using mul_ne_zero hx h1)).congr_fderiv ?_).congr_of_eventuallyEq
      (Filter.Eventually.of_forall fun Z => ?_)
    · ext v
      simp [jac, dotProduct, Fin.sum_univ_four]
      field_simp
      ring
    · simp [F1]
      ring
  · have hN := ((((e 3).mul ((e 2).sub_const 1)).mul (e 1)).neg).sub
      (((e 3).mul ((e 0).add (e 1))).mul_const (1 / 2))
    have hd := ((e 3).const_add x).const_mul x
    refine ((quot_hasFDerivAt hN hd (by simpa using mul_ne_zero hx h2)).congr_fderiv ?_).congr_of_eventuallyEq
      (Filter.Eventually.of_forall fun Z => ?_)
    · ext v
      simp [jac, dotProduct, Fin.sum_univ_four]
      field_simp
      ring
    · simp [F1]
      ring
  · have hN := ((e 2).mul ((e 2).sub_const 1)).neg
    refine ((hN.mul_const x⁻¹).congr_fderiv ?_).congr_of_eventuallyEq (Filter.Eventually.of_forall fun Z => ?_)
    · ext v
      simp [jac, dotProduct, Fin.sum_univ_four]
      field_simp
    · simp [F1, div_eq_mul_inv]
  · have hN := (e 3).mul ((e 2).sub_const 1)
    refine ((hN.mul_const x⁻¹).congr_fderiv ?_).congr_of_eventuallyEq (Filter.Eventually.of_forall fun Z => ?_)
    · ext v
      simp [jac, dotProduct, Fin.sum_univ_four]
      field_simp
    · simp [F1, div_eq_mul_inv]

/-- The root A + B: false at A = 0, B = 1, P = Q = L = K = 0, where the polynomial is X³ (X + 1). -/
theorem wrong_charpoly_shape (A B P Q L K : ℝ) :
    (!![A, A, P, 0; -B, -B, Q, 0; 0, 0, L, 0; 0, 0, K, 0] : Matrix (Fin 4) (Fin 4) ℝ).charpoly
      = X ^ 2 * (X - C L) * (X - C (A + B)) := by
  simp (config := {decide := true}) [Matrix.charpoly, Matrix.charmatrix, Matrix.det_succ_row_zero,
    Fin.sum_univ_succ, Fin.succAbove]
  ring

/-- The eigenvalue +1/x: false at x = 2, p = 0, c = 1, where −1/2 is a root and 1/2 is not. -/
theorem wrong_charpoly_jac (x p c : ℝ) (hx : x ≠ 0) (h1 : x - c ≠ 0) (h2 : x + c ≠ 0) :
    (jac x p c).charpoly = X ^ 2 * (X - C (1 / x)) * (X - C (lamU x c)) := by
  have hl : lamU x c = c / (2 * x * (x - c)) - c / (2 * x * (x + c)) := by
    have h3 : x ^ 2 - c ^ 2 ≠ 0 := by
      rw [show x ^ 2 - c ^ 2 = (x - c) * (x + c) by ring]; exact mul_ne_zero h1 h2
    simp only [lamU]
    field_simp
    ring
  have hb : X + C (1 / x) = X - C (-1 / x) := by
    rw [neg_div, map_neg, sub_neg_eq_add]
  rw [jac, charpoly_shape, hl, hb]

/-- Eigenvalue 1/x for (−cp, −cp, x, −cx): false at x = 2, p = 0, c = 1, where entry (2, 1) is −1 on the left and 1 on
the right. -/
theorem wrong_jac_right (x p c : ℝ) (hx : x ≠ 0) (h1 : x - c ≠ 0) (h2 : x + c ≠ 0) :
    jac x p c * R x p c = R x p c * diagonal ![lamU x c, 1 / x, 0, 0] := by
  have h3 : x ^ 2 - c ^ 2 ≠ 0 := by
    rw [show x ^ 2 - c ^ 2 = (x - c) * (x + c) by ring]; exact mul_ne_zero h1 h2
  have hl : lamU x c = c / (2 * x * (x - c)) - c / (2 * x * (x + c)) := by
    simp only [lamU]; field_simp; ring
  rw [hl]
  ext i j
  fin_cases i <;> fin_cases j <;> simp [jac, R, Matrix.mul_apply, Fin.sum_univ_four] <;> field_simp <;> ring

/-- det R = c x: false at x = c = 1, p = 0, where det R = 2. -/
theorem wrong_det_R (x p c : ℝ) : (R x p c).det = c * x := by
  simp (config := {decide := true}) [R, Matrix.det_succ_row_zero, Fin.sum_univ_succ, Fin.succAbove]
  ring

/-- Eigenvalue 1/x for the left vector (0, 0, 1, 0): false at x = 2, p = 0, c = 1, where entry (1, 2) is −1/2 on the
left and 1/2 on the right. -/
theorem wrong_jac_left (x p c : ℝ) (hx : x ≠ 0) (h1 : x - c ≠ 0) (h2 : x + c ≠ 0) :
    L x p c * jac x p c = diagonal ![lamU x c, 1 / x, 0, 0] * L x p c := by
  have h3 : x ^ 2 - c ^ 2 ≠ 0 := by
    rw [show x ^ 2 - c ^ 2 = (x - c) * (x + c) by ring]; exact mul_ne_zero h1 h2
  have hl : lamU x c = c / (2 * x * (x - c)) - c / (2 * x * (x + c)) := by
    simp only [lamU]; field_simp; ring
  rw [hl]
  ext i j
  fin_cases i <;> fin_cases j <;> simp [jac, L, Matrix.mul_apply, Fin.sum_univ_four] <;> field_simp <;> ring

/-- det L = 2 c x: false at x = c = 1, p = 0, where det L = −2. -/
theorem wrong_det_L (x p c : ℝ) : (L x p c).det = 2 * c * x := by
  simp (config := {decide := true}) [L, Matrix.det_succ_row_zero, Fin.sum_univ_succ, Fin.succAbove]
  ring

/-- Φ′ = λ_u: false at x = 1/2, where λ_u = −8/3 and Φ′ = 8/3. -/
theorem wrong_hasDerivAt_Phi (x : ℝ) (hx : x ≠ 0) (h1 : x ^ 2 ≠ 1) :
    HasDerivAt (fun y => Real.log y - Real.log (1 - y ^ 2) / 2) (lamU x 1) x := by
  have h1' : 1 - x ^ 2 ≠ 0 := fun h => h1 (by linarith)
  have hd := (Real.hasDerivAt_log hx).sub ((((hasDerivAt_pow 2 x).const_sub 1).log h1').div_const 2)
  refine hd.congr_deriv ?_
  have h3 : x ^ 2 - 1 ≠ 0 := sub_ne_zero.2 h1
  simp only [lamU]
  field_simp
  ring

end

end DSS.FastEigenvalues
