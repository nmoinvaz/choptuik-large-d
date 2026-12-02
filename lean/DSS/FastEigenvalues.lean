import Mathlib

/-!
# Lemma B2(M): the fast eigenvalues of the order-n part (proof/C_selection.md §3.2; FORMAL.md row 11; #1135)

The self-similar system of C_selection.md §1 at one point θ, with Y = (p, m, b, c), n = D − 2 and
G = (n − 1) c (b − 1):

  x c_x = (n − 1) c (b − 1),   x b_x = b (p² + m²) − (n − 1) b (b − 1),
  x (x − c) p_x = −ω x p_θ + G p − c p + (n/2) c (p + m),
  x (x + c) m_x = −ω x m_θ − G m + c m − (n/2) c (p + m).

`rhs n x Y` is (p_x, m_x, b_x, c_x) without the θ-transport terms, as `solver/proof/fast_eigenvalues.py` writes it
(`rhs_eqs`); those terms carry no n. What is proved:

1. `rhs_split`: rhs = n 𝓕₁ + 𝓕₀ exactly, so 𝓕₁ is the order-n part and J(rhs)/n = J(𝓕₁) + J(𝓕₀)/n;
2. `F1_eq_zero_iff`: for c ≠ 0, 𝓕₁ vanishes exactly on b = 1, p + m = 0, the slow manifold at leading order;
3. `hasFDerivAt_F1`: at (p, −p, 1, c) the Fréchet derivative of 𝓕₁ is the matrix `jac x p c`;
4. `charpoly_jac`: its characteristic polynomial is X² (X + 1/x) (X − λ_u), λ_u = c²/(x (x² − c²)), so the
   eigenvalues are λ_u, λ_b = −1/x, 0, 0 (Lemma B2);
5. `jac_right`, `det_R`: right eigenvectors (x + c, c − x, 0, 0) for λ_u, (−cp, −cp, x, −cx) for λ_b, and
   (1, −1, 0, 0), (0, 0, 0, 1) for 0; they form a basis when c x ≠ 0, so the zero eigenvalue is semisimple;
6. `jac_left`, `det_L`: left eigenvectors (x, x, 2cp, 0) for λ_u, (0, 0, 1, 0) for λ_b, and (x − c, x + c, 2cp, 0),
   (0, 0, c, 1) for 0;
7. `hasDerivAt_Phi`: at c = 1, λ_u = −Φ′(x) with Φ = ln x − ½ ln(1 − x²) (Mathlib's log is ln |·|).

So in Lemma B2's sentence on eigenvectors, "u = p + m (with a b-component)" and "b − 1" are the coordinates of the two
fast modes (left eigenvectors: x δu + 2cp δb and δb in the perturbation, δu = δp + δm, δv = δp − δm), while "v = p − m
and c are slow" holds for directions (right eigenvectors): the slow coordinates are x δu − c δv + 2cp δb and
c δb + δc, not δv and δc.

The M-harmonic model's Jacobian, with def:Mmodel's projected products, is `DSS/FastEigenvaluesM.lean`. These blocks
are its blocks harmonic by harmonic only when [c ·] is a multiple of the identity, as for constant c.

Every theorem has a control or a MustFail break; `charpoly_control` and `jacobian_control` are mutated statements proved
false.
-/

namespace DSS.FastEigenvalues

open Matrix Polynomial

noncomputable section

/-- (p_x, m_x, b_x, c_x) of C_selection.md §1 at one θ, without the θ-transport terms. Y = (p, m, b, c). -/
def rhs (n x : ℝ) (Y : Fin 4 → ℝ) : Fin 4 → ℝ :=
  ![((n - 1) * Y 3 * (Y 2 - 1) * Y 0 - Y 3 * Y 0 + n * Y 3 * (Y 0 + Y 1) / 2) / (x * (x - Y 3)),
    (-((n - 1) * Y 3 * (Y 2 - 1) * Y 1) + Y 3 * Y 1 - n * Y 3 * (Y 0 + Y 1) / 2) / (x * (x + Y 3)),
    (Y 2 * (Y 0 ^ 2 + Y 1 ^ 2) - (n - 1) * Y 2 * (Y 2 - 1)) / x,
    (n - 1) * Y 3 * (Y 2 - 1) / x]

/-- 𝓕₁, the coefficient of n in `rhs`. -/
def F1 (x : ℝ) (Y : Fin 4 → ℝ) : Fin 4 → ℝ :=
  ![(Y 3 * (Y 2 - 1) * Y 0 + Y 3 * (Y 0 + Y 1) / 2) / (x * (x - Y 3)),
    (-(Y 3 * (Y 2 - 1) * Y 1) - Y 3 * (Y 0 + Y 1) / 2) / (x * (x + Y 3)),
    -(Y 2 * (Y 2 - 1)) / x,
    Y 3 * (Y 2 - 1) / x]

/-- 𝓕₀, the rest of `rhs`. -/
def F0 (x : ℝ) (Y : Fin 4 → ℝ) : Fin 4 → ℝ :=
  ![(-(Y 3 * (Y 2 - 1) * Y 0) - Y 3 * Y 0) / (x * (x - Y 3)),
    (Y 3 * (Y 2 - 1) * Y 1 + Y 3 * Y 1) / (x * (x + Y 3)),
    (Y 2 * (Y 0 ^ 2 + Y 1 ^ 2) + Y 2 * (Y 2 - 1)) / x,
    -(Y 3 * (Y 2 - 1)) / x]

/-- `rhs` solves C_selection.md §1's four equations without their θ-terms, where the left factors are not 0. -/
theorem rhs_eqs (n x : ℝ) (Y : Fin 4 → ℝ) (hx : x ≠ 0) (h1 : x - Y 3 ≠ 0) (h2 : x + Y 3 ≠ 0) :
    x * (x - Y 3) * rhs n x Y 0
        = (n - 1) * Y 3 * (Y 2 - 1) * Y 0 - Y 3 * Y 0 + n / 2 * Y 3 * (Y 0 + Y 1) ∧
      x * (x + Y 3) * rhs n x Y 1
        = -((n - 1) * Y 3 * (Y 2 - 1) * Y 1) + Y 3 * Y 1 - n / 2 * Y 3 * (Y 0 + Y 1) ∧
      x * rhs n x Y 2 = Y 2 * (Y 0 ^ 2 + Y 1 ^ 2) - (n - 1) * Y 2 * (Y 2 - 1) ∧
      x * rhs n x Y 3 = (n - 1) * Y 3 * (Y 2 - 1) := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> simp only [rhs] <;> simp <;> field_simp

/-- **The order-n part.** rhs = n 𝓕₁ + 𝓕₀ for every n, x and Y. -/
theorem rhs_split (n x : ℝ) (Y : Fin 4 → ℝ) : rhs n x Y = n • F1 x Y + F0 x Y := by
  ext i
  fin_cases i <;> simp [rhs, F1, F0] <;> ring

/-- **The slow manifold.** For c ≠ 0 (and x ≠ 0, x ≠ ±c), 𝓕₁ vanishes exactly where b = 1 and p + m = 0. -/
theorem F1_eq_zero_iff (x : ℝ) (Y : Fin 4 → ℝ) (hc : Y 3 ≠ 0) (hx : x ≠ 0) (h1 : x - Y 3 ≠ 0) :
    F1 x Y = 0 ↔ Y 2 = 1 ∧ Y 0 + Y 1 = 0 := by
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

/-- (N/d)′ = N′/d − (N/d²) d′ for maps of ℝ⁴ to ℝ, where d ≠ 0. -/
theorem quot_hasFDerivAt {N d : (Fin 4 → ℝ) → ℝ} {N' d' : (Fin 4 → ℝ) →L[ℝ] ℝ} {Y : Fin 4 → ℝ}
    (hN : HasFDerivAt N N' Y) (hd : HasFDerivAt d d' Y) (h0 : d Y ≠ 0) :
    HasFDerivAt (fun Z => N Z / d Z) ((d Y)⁻¹ • N' - (N Y / d Y ^ 2) • d') Y := by
  have h := hN.mul ((hasFDerivAt_inv h0).comp Y hd)
  have hf : (fun Z => N Z / d Z) = N * ((fun x => x⁻¹) ∘ d) := by
    funext Z; simp [div_eq_mul_inv]
  rw [hf]
  refine h.congr_fderiv ?_
  ext v
  simp
  field_simp
  ring

/-- The Jacobian of 𝓕₁ at a point (p, −p, 1, c) of the slow manifold. -/
def jac (x p c : ℝ) : Matrix (Fin 4) (Fin 4) ℝ :=
  !![c / (2 * x * (x - c)), c / (2 * x * (x - c)), c * p / (x * (x - c)), 0;
     -(c / (2 * x * (x + c))), -(c / (2 * x * (x + c))), c * p / (x * (x + c)), 0;
     0, 0, -1 / x, 0;
     0, 0, c / x, 0]

/-- **The Jacobian.** At (p, −p, 1, c), with x ≠ 0 and x ≠ ±c, the Fréchet derivative of 𝓕₁ is `jac x p c`. -/
theorem hasFDerivAt_F1 (x p c : ℝ) (hx : x ≠ 0) (h1 : x - c ≠ 0) (h2 : x + c ≠ 0) :
    HasFDerivAt (F1 x) (LinearMap.toContinuousLinearMap (Matrix.toLin' (jac x p c))) ![p, -p, 1, c] := by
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

/-- The fast eigenvalue λ_u = c²/(x (x² − c²)). -/
def lamU (x c : ℝ) : ℝ := c ^ 2 / (x * (x ^ 2 - c ^ 2))

/-- The characteristic polynomial of the shape of `jac`: X² (X − L) (X − (A − B)). -/
theorem charpoly_shape (A B P Q L K : ℝ) :
    (!![A, A, P, 0; -B, -B, Q, 0; 0, 0, L, 0; 0, 0, K, 0] : Matrix (Fin 4) (Fin 4) ℝ).charpoly
      = X ^ 2 * (X - C L) * (X - C (A - B)) := by
  simp (config := {decide := true}) [Matrix.charpoly, Matrix.charmatrix, Matrix.det_succ_row_zero,
    Fin.sum_univ_succ, Fin.succAbove]
  ring

/-- **Lemma B2's eigenvalues.** For x ≠ 0 and x ≠ ±c the characteristic polynomial of the Jacobian of 𝓕₁ on the slow
manifold is X² (X + 1/x) (X − λ_u): eigenvalues λ_u = c²/(x (x² − c²)), λ_b = −1/x, 0, 0. -/
theorem charpoly_jac (x p c : ℝ) (hx : x ≠ 0) (h1 : x - c ≠ 0) (h2 : x + c ≠ 0) :
    (jac x p c).charpoly = X ^ 2 * (X + C (1 / x)) * (X - C (lamU x c)) := by
  have hl : lamU x c = c / (2 * x * (x - c)) - c / (2 * x * (x + c)) := by
    have h3 : x ^ 2 - c ^ 2 ≠ 0 := by
      rw [show x ^ 2 - c ^ 2 = (x - c) * (x + c) by ring]; exact mul_ne_zero h1 h2
    simp only [lamU]
    field_simp
    ring
  have hb : X + C (1 / x) = X - C (-1 / x) := by
    rw [neg_div, map_neg, sub_neg_eq_add]
  rw [jac, charpoly_shape, hl, hb]

/-- Right eigenvectors as columns: (x + c, c − x, 0, 0) for λ_u, (−cp, −cp, x, −cx) for −1/x, (1, −1, 0, 0) and
(0, 0, 0, 1) for 0. -/
def R (x p c : ℝ) : Matrix (Fin 4) (Fin 4) ℝ :=
  !![x + c, -(c * p), 1, 0;
     c - x, -(c * p), -1, 0;
     0, x, 0, 0;
     0, -(c * x), 0, 1]

/-- Left eigenvectors as rows: (x, x, 2cp, 0) for λ_u, (0, 0, 1, 0) for −1/x, (x − c, x + c, 2cp, 0) and (0, 0, c, 1)
for 0. -/
def L (x p c : ℝ) : Matrix (Fin 4) (Fin 4) ℝ :=
  !![x, x, 2 * c * p, 0;
     0, 0, 1, 0;
     x - c, x + c, 2 * c * p, 0;
     0, 0, c, 1]

/-- **Right eigenvectors.** jac R = R diag(λ_u, −1/x, 0, 0). -/
theorem jac_right (x p c : ℝ) (hx : x ≠ 0) (h1 : x - c ≠ 0) (h2 : x + c ≠ 0) :
    jac x p c * R x p c = R x p c * diagonal ![lamU x c, -1 / x, 0, 0] := by
  have h3 : x ^ 2 - c ^ 2 ≠ 0 := by
    rw [show x ^ 2 - c ^ 2 = (x - c) * (x + c) by ring]; exact mul_ne_zero h1 h2
  have hl : lamU x c = c / (2 * x * (x - c)) - c / (2 * x * (x + c)) := by
    simp only [lamU]; field_simp; ring
  rw [hl]
  ext i j
  fin_cases i <;> fin_cases j <;> simp [jac, R, Matrix.mul_apply, Fin.sum_univ_four] <;> field_simp <;> ring

/-- det R = 2 c x, so the right eigenvectors form a basis when c x ≠ 0. -/
theorem det_R (x p c : ℝ) : (R x p c).det = 2 * c * x := by
  simp (config := {decide := true}) [R, Matrix.det_succ_row_zero, Fin.sum_univ_succ, Fin.succAbove]
  ring

/-- **Left eigenvectors.** L jac = diag(λ_u, −1/x, 0, 0) L. -/
theorem jac_left (x p c : ℝ) (hx : x ≠ 0) (h1 : x - c ≠ 0) (h2 : x + c ≠ 0) :
    L x p c * jac x p c = diagonal ![lamU x c, -1 / x, 0, 0] * L x p c := by
  have h3 : x ^ 2 - c ^ 2 ≠ 0 := by
    rw [show x ^ 2 - c ^ 2 = (x - c) * (x + c) by ring]; exact mul_ne_zero h1 h2
  have hl : lamU x c = c / (2 * x * (x - c)) - c / (2 * x * (x + c)) := by
    simp only [lamU]; field_simp; ring
  rw [hl]
  ext i j
  fin_cases i <;> fin_cases j <;> simp [jac, L, Matrix.mul_apply, Fin.sum_univ_four] <;> field_simp <;> ring

/-- det L = −2 c x. -/
theorem det_L (x p c : ℝ) : (L x p c).det = -(2 * c * x) := by
  simp (config := {decide := true}) [L, Matrix.det_succ_row_zero, Fin.sum_univ_succ, Fin.succAbove]
  ring

/-- **λ_u = −Φ′ at c = 1**, Φ = ln x − ½ ln(1 − x²), the singulant of Proposition 3, for x ≠ 0, x² ≠ 1. -/
theorem hasDerivAt_Phi (x : ℝ) (hx : x ≠ 0) (h1 : x ^ 2 ≠ 1) :
    HasDerivAt (fun y => Real.log y - Real.log (1 - y ^ 2) / 2) (-lamU x 1) x := by
  have h1' : 1 - x ^ 2 ≠ 0 := fun h => h1 (by linarith)
  have hd := (Real.hasDerivAt_log hx).sub ((((hasDerivAt_pow 2 x).const_sub 1).log h1').div_const 2)
  refine hd.congr_deriv ?_
  have h3 : x ^ 2 - 1 ≠ 0 := sub_ne_zero.2 h1
  simp only [lamU]
  field_simp
  ring

/-- Control of `charpoly_jac`: with λ_u's x² − c² replaced by x² + c² the factorization fails (at x = 2, c = 1, p = 0
the two sides differ at X = 1: 5/4 against 27/20). -/
theorem charpoly_control :
    ¬ ∀ x p c : ℝ, x ≠ 0 → x - c ≠ 0 → x + c ≠ 0 →
      (jac x p c).charpoly = X ^ 2 * (X + C (1 / x)) * (X - C (c ^ 2 / (x * (x ^ 2 + c ^ 2)))) := by
  intro h
  have e := congrArg (Polynomial.eval 1) ((charpoly_jac 2 0 1 (by norm_num) (by norm_num) (by norm_num)).symm.trans
    (h 2 0 1 (by norm_num) (by norm_num) (by norm_num)))
  simp [lamU] at e
  norm_num at e

/-- Control of `hasFDerivAt_F1`: the matrix without the p-dependence of its b column (`jac x 0 c`) is not the
derivative at p = 1 (x = 2, c = 1: entry (0, 2) is 1/2, not 0). -/
theorem jacobian_control :
    ¬ ∀ x p c : ℝ, x ≠ 0 → x - c ≠ 0 → x + c ≠ 0 →
      HasFDerivAt (F1 x) (LinearMap.toContinuousLinearMap (Matrix.toLin' (jac x 0 c))) ![p, -p, 1, c] := by
  intro h
  have hu := (h 2 1 1 (by norm_num) (by norm_num) (by norm_num)).unique
    (hasFDerivAt_F1 2 1 1 (by norm_num) (by norm_num) (by norm_num))
  have e := congrArg (fun T : (Fin 4 → ℝ) →L[ℝ] (Fin 4 → ℝ) => T (Pi.single 2 1) 0) hu
  simp [jac, Matrix.mulVec, dotProduct, Fin.sum_univ_four] at e
  norm_num at e

end

end DSS.FastEigenvalues
