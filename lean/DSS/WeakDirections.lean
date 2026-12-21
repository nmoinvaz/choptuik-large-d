import Mathlib

/-!
# Weak directions and the grip on Δ (notes/FACTORED_HORIZON.md §2; proof/FORMAL.md row 48; #1312)

For an invertible Jacobian J and a unit vector e = e_Δ the note bounds the row vector e_Δᵀ J⁻¹ (the change of Δ per unit
change of each row) from below by the weak directions of J, and the smallest singular value of any reparameterization
that keeps Δ from above by the same quantity.

Singular values: Mathlib has no named notion. Here the right singular vectors of J are the vectors `rightVec J i` of the
orthonormal eigenbasis of the Gram matrix JᵀJ (`Matrix.IsHermitian.eigenvectorBasis`), and the singular values are the
square roots `sv J i` of its eigenvalues (`Matrix.IsHermitian.eigenvalues`), indexed by `n` and not sorted. The smallest
one is `sigmaMin J` (the infimum over `n`, for `n` non-empty). "The k weakest directions" is a finset `S` of indices
with `sv J i ≤ s` on `S`; the bound does not use the cardinality of `S`, nor that `S` holds the smallest values, only
that `s` bounds the singular values of the directions in `S` (k = 4 in the note, s = σ₄). `projV J S e` is the
orthogonal projection of e on the span of `rightVec J i`, i ∈ S (`projV_mem`, `projV_orth`); `l2 v = √(v ⬝ᵥ v)` is the
2-norm.

* `rowNorm_sq`: for J invertible, ‖eᵀ J⁻¹‖² = Σᵢ (vᵢ · e)² / σᵢ² (vᵢ the right singular vectors).
* `weak_bound`: ‖eᵀ J⁻¹‖ ≥ |P_V e| / s, for every S on which σᵢ ≤ s.
* `sigmaMin_le`: for |e| = 1, σ₁(J) ≤ 1/‖eᵀ J⁻¹‖.
* `grip_invariant`: for T invertible with eᵀ T = eᵀ (the other unknowns replaced by an invertible linear function of
  themselves, Δ kept), eᵀ (J T)⁻¹ = eᵀ J⁻¹. For a nonlinear change z = z(y) with z_Δ = y_Δ, T is its Jacobian at the
  point, and the identity is the note's "at a point".
* `reparam_bound`: σ₁(J T) ≤ s/|P_V e| when P_V e ≠ 0: the note's "no reparameterization of the horizon data can lift the
  smallest σ above the old σ₄ by more than 1/|P_V e| − 1" (0.03% at |P_V e|² = 0.99949, a measured number, #694).

Not in Lean: the number |P_V e_Δ|² = 0.99949 and that the four weakest singular values of the horizon Jacobian are
those of the note (numerical facts of the note); that the rows (F) are unchanged by the reformulation (the hypothesis
of the note's "given the rows unchanged": a row change F → S F replaces J by S J and the bound by the one for S J).
Over ℝ. Each theorem that is not a control has a mutation in `review/MustFail1312.lean`; the controls are mutated
statements proved false.
-/

namespace DSS.WeakDirections

open Matrix Finset

noncomputable section

variable {n : Type*} [Fintype n] [DecidableEq n]

/-- The 2-norm. -/
def l2 (v : n → ℝ) : ℝ := Real.sqrt (v ⬝ᵥ v)

omit [DecidableEq n] in
theorem gram_isHermitian (J : Matrix n n ℝ) : (Jᵀ * J).IsHermitian := by
  simpa [conjTranspose_eq_transpose_of_trivial] using isHermitian_conjTranspose_mul_self J

/-- The eigenvalues of JᵀJ (the squares of the singular values). -/
def lam (J : Matrix n n ℝ) (i : n) : ℝ := (gram_isHermitian J).eigenvalues i

/-- The singular values of J, indexed by `n`. -/
def sv (J : Matrix n n ℝ) (i : n) : ℝ := Real.sqrt (lam J i)

/-- The right singular vectors of J: an orthonormal eigenbasis of JᵀJ. -/
def rightVec (J : Matrix n n ℝ) (i : n) : n → ℝ := ⇑((gram_isHermitian J).eigenvectorBasis i)

/-- The smallest singular value. -/
def sigmaMin [Nonempty n] (J : Matrix n n ℝ) : ℝ := Finset.univ.inf' Finset.univ_nonempty (sv J)

/-- The coordinate of e along the right singular vector i. -/
def coeff (J : Matrix n n ℝ) (e : n → ℝ) (i : n) : ℝ := rightVec J i ⬝ᵥ e

/-- The orthogonal projection of e on the span of the right singular vectors in S. -/
def projV (J : Matrix n n ℝ) (S : Finset n) (e : n → ℝ) : n → ℝ := ∑ i ∈ S, coeff J e i • rightVec J i

theorem rightVec_orthonormal (J : Matrix n n ℝ) (i j : n) :
    rightVec J i ⬝ᵥ rightVec J j = if i = j then 1 else 0 := by
  have h := (gram_isHermitian J).eigenvectorBasis.orthonormal
  rw [orthonormal_iff_ite] at h
  have := h i j
  rw [EuclideanSpace.inner_eq_star_dotProduct] at this
  simpa [rightVec, dotProduct_comm] using this

theorem gram_mulVec_rightVec (J : Matrix n n ℝ) (i : n) :
    (Jᵀ * J) *ᵥ rightVec J i = lam J i • rightVec J i := by
  simpa [rightVec, lam] using (gram_isHermitian J).mulVec_eigenvectorBasis i


theorem parseval (J : Matrix n n ℝ) (x y : n → ℝ) :
    ∑ i, (rightVec J i ⬝ᵥ x) * (rightVec J i ⬝ᵥ y) = x ⬝ᵥ y := by
  have := (gram_isHermitian J).eigenvectorBasis.sum_inner_mul_inner (WithLp.toLp 2 x) (WithLp.toLp 2 y)
  simp only [EuclideanSpace.inner_eq_star_dotProduct, star_trivial] at this
  simpa [rightVec, dotProduct_comm] using this

theorem isUnit_gram {J : Matrix n n ℝ} (hJ : IsUnit J.det) : IsUnit (Jᵀ * J).det := by
  rw [det_mul, det_transpose]; exact hJ.mul hJ

theorem lam_eq (J : Matrix n n ℝ) (i : n) :
    lam J i = (J *ᵥ rightVec J i) ⬝ᵥ (J *ᵥ rightVec J i) := by
  have h1 : rightVec J i ⬝ᵥ rightVec J i = 1 := by simpa using rightVec_orthonormal J i i
  have h2 := gram_mulVec_rightVec J i
  calc lam J i = lam J i * (rightVec J i ⬝ᵥ rightVec J i) := by rw [h1, mul_one]
    _ = rightVec J i ⬝ᵥ (lam J i • rightVec J i) := by rw [dotProduct_smul, smul_eq_mul, mul_comm]
    _ = rightVec J i ⬝ᵥ ((Jᵀ * J) *ᵥ rightVec J i) := by rw [h2]
    _ = (J *ᵥ rightVec J i) ⬝ᵥ (J *ᵥ rightVec J i) := by
      rw [← mulVec_mulVec, dotProduct_mulVec, vecMul_transpose]

theorem lam_pos {J : Matrix n n ℝ} (hJ : IsUnit J.det) (i : n) : 0 < lam J i := by
  have h0 : 0 ≤ lam J i := by rw [lam_eq]; exact dotProduct_self_star_nonneg _
  refine lt_of_le_of_ne h0 fun h => ?_
  have hz : (J *ᵥ rightVec J i) ⬝ᵥ (J *ᵥ rightVec J i) = 0 := by rw [← lam_eq, ← h]
  have hJ0 : J *ᵥ rightVec J i = 0 := dotProduct_self_eq_zero.mp hz
  have hv : rightVec J i = 0 :=
    eq_zero_of_mulVec_eq_zero (by simpa [isUnit_iff_ne_zero] using hJ) hJ0
  have h1 := rightVec_orthonormal J i i
  simp [hv] at h1

theorem inv_gram_mulVec {J : Matrix n n ℝ} (hJ : IsUnit J.det) (i : n) :
    (Jᵀ * J)⁻¹ *ᵥ rightVec J i = (lam J i)⁻¹ • rightVec J i := by
  have hl := (lam_pos hJ i).ne'
  have h1 : (Jᵀ * J)⁻¹ *ᵥ ((Jᵀ * J) *ᵥ rightVec J i) = rightVec J i := by
    rw [mulVec_mulVec, nonsing_inv_mul (Jᵀ * J) (isUnit_gram hJ), one_mulVec]
  rw [gram_mulVec_rightVec, mulVec_smul] at h1
  calc (Jᵀ * J)⁻¹ *ᵥ rightVec J i = ((lam J i)⁻¹ * lam J i) • ((Jᵀ * J)⁻¹ *ᵥ rightVec J i) := by
        rw [inv_mul_cancel₀ hl, one_smul]
    _ = (lam J i)⁻¹ • (lam J i • ((Jᵀ * J)⁻¹ *ᵥ rightVec J i)) := by rw [mul_smul]
    _ = (lam J i)⁻¹ • rightVec J i := by rw [h1]

theorem rowNorm_sq_gram (J : Matrix n n ℝ) (e : n → ℝ) :
    (e ᵥ* J⁻¹) ⬝ᵥ (e ᵥ* J⁻¹) = e ⬝ᵥ ((Jᵀ * J)⁻¹ *ᵥ e) := by
  rw [Matrix.mul_inv_rev, ← transpose_nonsing_inv, ← mulVec_mulVec, dotProduct_mulVec, mulVec_transpose]

/-- ‖eᵀ J⁻¹‖² = Σᵢ (vᵢ · e)² / σᵢ², over the right singular vectors vᵢ. -/
theorem rowNorm_sq {J : Matrix n n ℝ} (hJ : IsUnit J.det) (e : n → ℝ) :
    (e ᵥ* J⁻¹) ⬝ᵥ (e ᵥ* J⁻¹) = ∑ i, coeff J e i ^ 2 / lam J i := by
  rw [rowNorm_sq_gram, ← parseval J e]
  refine Finset.sum_congr rfl fun i _ => ?_
  have hsym : ((Jᵀ * J)⁻¹)ᵀ = (Jᵀ * J)⁻¹ := by
    rw [transpose_nonsing_inv, transpose_mul, transpose_transpose]
  have h2 : rightVec J i ⬝ᵥ ((Jᵀ * J)⁻¹ *ᵥ e) = (lam J i)⁻¹ * coeff J e i := by
    rw [dotProduct_mulVec, ← mulVec_transpose, hsym, inv_gram_mulVec hJ, smul_dotProduct, smul_eq_mul]
    rfl
  rw [h2]
  simp only [coeff]
  ring

theorem projV_sq (J : Matrix n n ℝ) (S : Finset n) (e : n → ℝ) :
    projV J S e ⬝ᵥ projV J S e = ∑ i ∈ S, coeff J e i ^ 2 := by
  simp only [projV, sum_dotProduct, dotProduct_sum, smul_dotProduct, dotProduct_smul, smul_eq_mul,
    rightVec_orthonormal]
  refine Finset.sum_congr rfl fun i hi => ?_
  rw [Finset.sum_eq_single i]
  · simp [sq]
  · intro j _ hji; simp [hji]
  · intro h; exact absurd hi h

theorem projV_mem (J : Matrix n n ℝ) (S : Finset n) (e : n → ℝ) :
    projV J S e ∈ Submodule.span ℝ (rightVec J '' (S : Set n)) :=
  Submodule.sum_mem _ fun i hi =>
    Submodule.smul_mem _ _ (Submodule.subset_span ⟨i, hi, rfl⟩)

theorem projV_orth (J : Matrix n n ℝ) (S : Finset n) (e : n → ℝ) {j : n} (hj : j ∈ S) :
    (e - projV J S e) ⬝ᵥ rightVec J j = 0 := by
  rw [sub_dotProduct, sub_eq_zero]
  simp only [projV, sum_dotProduct, smul_dotProduct, rightVec_orthonormal, smul_eq_mul]
  rw [Finset.sum_eq_single j]
  · simp [coeff, dotProduct_comm]
  · intro i _ hij; simp [hij]
  · intro h; exact absurd hj h

/-- ‖e‖² as a sum over the right singular vectors (Parseval). -/
theorem norm_sq_coeff (J : Matrix n n ℝ) (e : n → ℝ) : ∑ i, coeff J e i ^ 2 = e ⬝ᵥ e := by
  rw [← parseval J e e]
  exact Finset.sum_congr rfl fun i _ => by simp only [coeff, sq]

/-- The weak-direction bound: ‖eᵀ J⁻¹‖ ≥ |P_V e| / s when σᵢ ≤ s on the directions of V. -/
theorem weak_bound {J : Matrix n n ℝ} (hJ : IsUnit J.det) (S : Finset n) {s : ℝ} (hs : 0 ≤ s)
    (hS : ∀ i ∈ S, sv J i ≤ s) (e : n → ℝ) :
    l2 (projV J S e) ≤ s * l2 (e ᵥ* J⁻¹) := by
  have key : ∑ i ∈ S, coeff J e i ^ 2 ≤ s ^ 2 * ∑ i, coeff J e i ^ 2 / lam J i := by
    rw [Finset.mul_sum]
    calc ∑ i ∈ S, coeff J e i ^ 2 ≤ ∑ i ∈ S, s ^ 2 * (coeff J e i ^ 2 / lam J i) := by
          refine Finset.sum_le_sum fun i hi => ?_
          have hl := lam_pos hJ i
          have : lam J i ≤ s ^ 2 := by
            have := (Real.sqrt_le_left hs).mp (hS i hi)
            simpa [sv] using this
          rw [← mul_div_assoc, le_div_iff₀ hl]
          nlinarith [sq_nonneg (coeff J e i)]
      _ ≤ ∑ i, s ^ 2 * (coeff J e i ^ 2 / lam J i) :=
          Finset.sum_le_sum_of_subset_of_nonneg (Finset.subset_univ _) fun i _ _ =>
            mul_nonneg (sq_nonneg s) (div_nonneg (sq_nonneg _) (lam_pos hJ i).le)
  unfold l2
  rw [projV_sq, rowNorm_sq hJ]
  calc √(∑ i ∈ S, coeff J e i ^ 2) ≤ √(s ^ 2 * ∑ i, coeff J e i ^ 2 / lam J i) := Real.sqrt_le_sqrt key
    _ = s * √(∑ i, coeff J e i ^ 2 / lam J i) := by rw [Real.sqrt_mul (sq_nonneg s), Real.sqrt_sq hs]

/-- The same, divided: |P_V e| / s ≤ ‖eᵀ J⁻¹‖ for s > 0. -/
theorem weak_bound_div {J : Matrix n n ℝ} (hJ : IsUnit J.det) (S : Finset n) {s : ℝ} (hs : 0 < s)
    (hS : ∀ i ∈ S, sv J i ≤ s) (e : n → ℝ) :
    l2 (projV J S e) / s ≤ l2 (e ᵥ* J⁻¹) := by
  rw [div_le_iff₀ hs, mul_comm]
  exact weak_bound hJ S hs.le hS e

theorem sigmaMin_nonneg [Nonempty n] (J : Matrix n n ℝ) : 0 ≤ sigmaMin J :=
  (Finset.le_inf'_iff _ _).mpr fun _ _ => Real.sqrt_nonneg _

/-- For |e| = 1: σ₁(J) ‖eᵀ J⁻¹‖ ≤ 1, that is σ₁(J) ≤ 1/‖eᵀ J⁻¹‖. -/
theorem sigmaMin_le [Nonempty n] {J : Matrix n n ℝ} (hJ : IsUnit J.det) {e : n → ℝ} (he : e ⬝ᵥ e = 1) :
    sigmaMin J * l2 (e ᵥ* J⁻¹) ≤ 1 := by
  have h0 := sigmaMin_nonneg J
  have hle : ∀ i, sigmaMin J ^ 2 ≤ lam J i := fun i => by
    have h := Finset.inf'_le (sv J) (Finset.mem_univ i)
    have h2 : sigmaMin J ≤ sv J i := h
    have := pow_le_pow_left₀ h0 h2 2
    simpa [sv, Real.sq_sqrt (lam_pos hJ i).le] using this
  have key : sigmaMin J ^ 2 * ∑ i, coeff J e i ^ 2 / lam J i ≤ 1 := by
    rw [Finset.mul_sum]
    calc ∑ i, sigmaMin J ^ 2 * (coeff J e i ^ 2 / lam J i) ≤ ∑ i, coeff J e i ^ 2 := by
          refine Finset.sum_le_sum fun i _ => ?_
          have hl := lam_pos hJ i
          rw [← mul_div_assoc, div_le_iff₀ hl]
          nlinarith [sq_nonneg (coeff J e i), hle i]
      _ = 1 := by rw [norm_sq_coeff, he]
  unfold l2
  rw [rowNorm_sq hJ]
  calc sigmaMin J * √(∑ i, coeff J e i ^ 2 / lam J i)
      = √(sigmaMin J ^ 2 * ∑ i, coeff J e i ^ 2 / lam J i) := by
        rw [Real.sqrt_mul (sq_nonneg _), Real.sqrt_sq h0]
    _ ≤ 1 := Real.sqrt_le_one.mpr key

/-- Keeping Δ and replacing the other unknowns by an invertible linear function of themselves does not change the row
eᵀ J⁻¹. -/
theorem grip_invariant (J T : Matrix n n ℝ) (hT : IsUnit T.det) {e : n → ℝ} (heT : e ᵥ* T = e) :
    e ᵥ* (J * T)⁻¹ = e ᵥ* J⁻¹ := by
  have h1 : e ᵥ* T⁻¹ = e := by
    conv_lhs => rw [← heT]
    rw [vecMul_vecMul, mul_nonsing_inv T hT, vecMul_one]
  rw [Matrix.mul_inv_rev, ← vecMul_vecMul, h1]

/-- The note's bound: no reparameterization that keeps Δ lifts the smallest σ above σ_k/|P_V e|. -/
theorem reparam_bound [Nonempty n] {J T : Matrix n n ℝ} (hJ : IsUnit J.det) (hT : IsUnit T.det)
    {e : n → ℝ} (he : e ⬝ᵥ e = 1) (heT : e ᵥ* T = e) (S : Finset n) {s : ℝ} (hs : 0 ≤ s)
    (hS : ∀ i ∈ S, sv J i ≤ s) (hP : 0 < l2 (projV J S e)) :
    sigmaMin (J * T) ≤ s / l2 (projV J S e) := by
  have hJT : IsUnit (J * T).det := by rw [det_mul]; exact hJ.mul hT
  have h1 := sigmaMin_le hJT he
  rw [grip_invariant J T hT heT] at h1
  have h2 := weak_bound hJ S hs hS e
  rw [le_div_iff₀ hP]
  calc sigmaMin (J * T) * l2 (projV J S e) ≤ sigmaMin (J * T) * (s * l2 (e ᵥ* J⁻¹)) :=
        mul_le_mul_of_nonneg_left h2 (sigmaMin_nonneg _)
    _ = s * (sigmaMin (J * T) * l2 (e ᵥ* J⁻¹)) := by ring
    _ ≤ s * 1 := mul_le_mul_of_nonneg_left h1 hs
    _ = s := mul_one s

/-! ### Controls: mutated statements, proved false -/

theorem sv_one (i : Fin 2) : sv (1 : Matrix (Fin 2) (Fin 2) ℝ) i = 1 := by
  have h := lam_eq (1 : Matrix (Fin 2) (Fin 2) ℝ) i
  have h1 : rightVec (1 : Matrix (Fin 2) (Fin 2) ℝ) i ⬝ᵥ rightVec 1 i = 1 := by
    simpa using rightVec_orthonormal (1 : Matrix (Fin 2) (Fin 2) ℝ) i i
  simp only [one_mulVec, h1] at h
  simp [sv, h]

/-- Control: without `e ᵥ* T = e` the row changes: J = 1, T = diag(2, 1), e = (1, 0). -/
theorem control_grip : ¬ ∀ (J T : Matrix (Fin 2) (Fin 2) ℝ) (e : Fin 2 → ℝ), IsUnit T.det →
    e ᵥ* (J * T)⁻¹ = e ᵥ* J⁻¹ := by
  intro h
  have hT : IsUnit (!![2, 0; 0, 1] : Matrix (Fin 2) (Fin 2) ℝ).det := by
    simp [det_fin_two_of]
  have hinv : (!![2, 0; 0, 1] : Matrix (Fin 2) (Fin 2) ℝ)⁻¹ = !![1 / 2, 0; 0, 1] := by
    refine inv_eq_right_inv ?_
    ext i j; fin_cases i <;> fin_cases j <;> simp [Matrix.mul_apply, Fin.sum_univ_two]
  have := congrFun (h 1 !![2, 0; 0, 1] ![1, 0] hT) 0
  simp [hinv, vecMul, dotProduct, Fin.sum_univ_two] at this

/-- Control: the weak bound with s/2 in place of s is false at J = 1 (all singular values 1), V everything, e = (1, 0). -/
theorem control_weak_half : ¬ ∀ (S : Finset (Fin 2)) (s : ℝ), 0 ≤ s → (∀ i ∈ S, sv (1 : Matrix (Fin 2) (Fin 2) ℝ) i ≤ s) →
    ∀ e : Fin 2 → ℝ, l2 (projV (1 : Matrix (Fin 2) (Fin 2) ℝ) S e) ≤ s / 2 * l2 (e ᵥ* (1 : Matrix (Fin 2) (Fin 2) ℝ)⁻¹) := by
  intro h
  have := h Finset.univ 1 zero_le_one (fun i _ => (sv_one i).le) ![1, 0]
  have hp : projV (1 : Matrix (Fin 2) (Fin 2) ℝ) Finset.univ ![1, 0] ⬝ᵥ projV 1 Finset.univ ![1, 0] = 1 := by
    rw [projV_sq, norm_sq_coeff]; simp [dotProduct, Fin.sum_univ_two]
  simp only [l2, hp, inv_one, vecMul_one] at this
  simp [dotProduct, Fin.sum_univ_two] at this
  norm_num at this

/-- Control: σ₁ ‖eᵀ J⁻¹‖ ≤ 1/2 is false at J = 1, e = (1, 0). -/
theorem control_sigmaMin_half : ¬ ∀ (e : Fin 2 → ℝ), e ⬝ᵥ e = 1 →
    sigmaMin (1 : Matrix (Fin 2) (Fin 2) ℝ) * l2 (e ᵥ* (1 : Matrix (Fin 2) (Fin 2) ℝ)⁻¹) ≤ 1 / 2 := by
  intro h
  have := h ![1, 0] (by simp [dotProduct, Fin.sum_univ_two])
  have hs : sigmaMin (1 : Matrix (Fin 2) (Fin 2) ℝ) = 1 := by
    simp [sigmaMin, sv_one]
  simp only [hs, inv_one, vecMul_one, l2] at this
  simp [dotProduct, Fin.sum_univ_two] at this
  norm_num at this

end

end DSS.WeakDirections
