import DSS

/-!
#1312: 21 mutated statements under the proof scripts of the true ones in `DSS/WeakDirections.lean` (the weak-direction
bound, the grip on Δ and its invariance, proof/FORMAL.md row 48). This file must NOT compile. From `lean/`:

    lake env lean review/MustFail1312.lean     -- exit 1, with 22 errors

It shows that those proof scripts do not close a false goal. Each mutation changes only the statement, as the
`wrong_*` name says: `wrong_x` in namespace N breaks `N.x`. One error each, but two for `wrong_norm_sq_coeff`
(its inner `by` block fails as well). The three controls of the library file are proved false
there and are not broken here. Made by copying the true theorems and changing one thing in each statement (a square
dropped, the Gram matrix replaced by Jᵀ + J, the factor s halved, the product order of J T reversed, ...).
-/

set_option autoImplicit false

namespace DSS.WeakDirections

open Matrix Finset

noncomputable section

variable {n : Type*} [Fintype n] [DecidableEq n]

omit [DecidableEq n] in
theorem wrong_gram_isHermitian (J : Matrix n n ℝ) : (J * J).IsHermitian := by
  simpa [conjTranspose_eq_transpose_of_trivial] using isHermitian_conjTranspose_mul_self J

theorem wrong_rightVec_orthonormal (J : Matrix n n ℝ) (i j : n) :
    rightVec J i ⬝ᵥ rightVec J j = if i = j then 2 else 0 := by
  have h := (gram_isHermitian J).eigenvectorBasis.orthonormal
  rw [orthonormal_iff_ite] at h
  have := h i j
  rw [EuclideanSpace.inner_eq_star_dotProduct] at this
  simpa [rightVec, dotProduct_comm] using this

theorem wrong_gram_mulVec_rightVec (J : Matrix n n ℝ) (i : n) :
    (Jᵀ * J) *ᵥ rightVec J i = (lam J i + 1) • rightVec J i := by
  simpa [rightVec, lam] using (gram_isHermitian J).mulVec_eigenvectorBasis i


theorem wrong_parseval (J : Matrix n n ℝ) (x y : n → ℝ) :
    ∑ i, (rightVec J i ⬝ᵥ x) * (rightVec J i ⬝ᵥ y) = 2 * (x ⬝ᵥ y) := by
  have := (gram_isHermitian J).eigenvectorBasis.sum_inner_mul_inner (WithLp.toLp 2 x) (WithLp.toLp 2 y)
  simp only [EuclideanSpace.inner_eq_star_dotProduct, star_trivial] at this
  simpa [rightVec, dotProduct_comm] using this

theorem wrong_isUnit_gram {J : Matrix n n ℝ} (hJ : IsUnit J.det) : IsUnit (Jᵀ + J).det := by
  rw [det_mul, det_transpose]; exact hJ.mul hJ

theorem wrong_lam_eq (J : Matrix n n ℝ) (i : n) :
    lam J i = (J *ᵥ rightVec J i) ⬝ᵥ rightVec J i := by
  have h1 : rightVec J i ⬝ᵥ rightVec J i = 1 := by simpa using rightVec_orthonormal J i i
  have h2 := gram_mulVec_rightVec J i
  calc lam J i = lam J i * (rightVec J i ⬝ᵥ rightVec J i) := by rw [h1, mul_one]
    _ = rightVec J i ⬝ᵥ (lam J i • rightVec J i) := by rw [dotProduct_smul, smul_eq_mul, mul_comm]
    _ = rightVec J i ⬝ᵥ ((Jᵀ * J) *ᵥ rightVec J i) := by rw [h2]
    _ = (J *ᵥ rightVec J i) ⬝ᵥ (J *ᵥ rightVec J i) := by
      rw [← mulVec_mulVec, dotProduct_mulVec, vecMul_transpose]

theorem wrong_lam_pos {J : Matrix n n ℝ} (hJ : IsUnit J.det) (i : n) : lam J i < 0 := by
  have h0 : 0 ≤ lam J i := by rw [lam_eq]; exact dotProduct_self_star_nonneg _
  refine lt_of_le_of_ne h0 fun h => ?_
  have hz : (J *ᵥ rightVec J i) ⬝ᵥ (J *ᵥ rightVec J i) = 0 := by rw [← lam_eq, ← h]
  have hJ0 : J *ᵥ rightVec J i = 0 := dotProduct_self_eq_zero.mp hz
  have hv : rightVec J i = 0 :=
    eq_zero_of_mulVec_eq_zero (by simpa [isUnit_iff_ne_zero] using hJ) hJ0
  have h1 := rightVec_orthonormal J i i
  simp [hv] at h1

theorem wrong_inv_gram_mulVec {J : Matrix n n ℝ} (hJ : IsUnit J.det) (i : n) :
    (Jᵀ * J)⁻¹ *ᵥ rightVec J i = lam J i • rightVec J i := by
  have hl := (lam_pos hJ i).ne'
  have h1 : (Jᵀ * J)⁻¹ *ᵥ ((Jᵀ * J) *ᵥ rightVec J i) = rightVec J i := by
    rw [mulVec_mulVec, nonsing_inv_mul (Jᵀ * J) (isUnit_gram hJ), one_mulVec]
  rw [gram_mulVec_rightVec, mulVec_smul] at h1
  calc (Jᵀ * J)⁻¹ *ᵥ rightVec J i = ((lam J i)⁻¹ * lam J i) • ((Jᵀ * J)⁻¹ *ᵥ rightVec J i) := by
        rw [inv_mul_cancel₀ hl, one_smul]
    _ = (lam J i)⁻¹ • (lam J i • ((Jᵀ * J)⁻¹ *ᵥ rightVec J i)) := by rw [mul_smul]
    _ = (lam J i)⁻¹ • rightVec J i := by rw [h1]

theorem wrong_rowNorm_sq_gram (J : Matrix n n ℝ) (e : n → ℝ) :
    (e ᵥ* J⁻¹) ⬝ᵥ (e ᵥ* J⁻¹) = e ⬝ᵥ ((Jᵀ * J) *ᵥ e) := by
  rw [Matrix.mul_inv_rev, ← transpose_nonsing_inv, ← mulVec_mulVec, dotProduct_mulVec, mulVec_transpose]

theorem wrong_rowNorm_sq {J : Matrix n n ℝ} (hJ : IsUnit J.det) (e : n → ℝ) :
    (e ᵥ* J⁻¹) ⬝ᵥ (e ᵥ* J⁻¹) = ∑ i, coeff J e i ^ 2 / sv J i := by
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

theorem wrong_projV_sq (J : Matrix n n ℝ) (S : Finset n) (e : n → ℝ) :
    projV J S e ⬝ᵥ projV J S e = ∑ i ∈ S, coeff J e i ^ 3 := by
  simp only [projV, sum_dotProduct, dotProduct_sum, smul_dotProduct, dotProduct_smul, smul_eq_mul,
    rightVec_orthonormal]
  refine Finset.sum_congr rfl fun i hi => ?_
  rw [Finset.sum_eq_single i]
  · simp [sq]
  · intro j _ hji; simp [hji]
  · intro h; exact absurd hi h

theorem wrong_projV_mem (J : Matrix n n ℝ) (S : Finset n) (e : n → ℝ) :
    projV J S e ∈ Submodule.span ℝ (rightVec J '' ((Finset.univ \ S : Finset n) : Set n)) :=
  Submodule.sum_mem _ fun i hi =>
    Submodule.smul_mem _ _ (Submodule.subset_span ⟨i, hi, rfl⟩)

theorem wrong_projV_orth (J : Matrix n n ℝ) (S : Finset n) (e : n → ℝ) {j : n} (hj : j ∈ S) :
    (e - projV J S e) ⬝ᵥ rightVec J j = coeff J e j := by
  rw [sub_dotProduct, sub_eq_zero]
  simp only [projV, sum_dotProduct, smul_dotProduct, rightVec_orthonormal, smul_eq_mul]
  rw [Finset.sum_eq_single j]
  · simp [coeff, dotProduct_comm]
  · intro i _ hij; simp [hij]
  · intro h; exact absurd hj h

theorem wrong_norm_sq_coeff (J : Matrix n n ℝ) (e : n → ℝ) : ∑ i, coeff J e i ^ 2 = 2 * (e ⬝ᵥ e) := by
  rw [← parseval J e e]
  exact Finset.sum_congr rfl fun i _ => by simp only [coeff, sq]

theorem wrong_weak_bound {J : Matrix n n ℝ} (hJ : IsUnit J.det) (S : Finset n) {s : ℝ} (hs : 0 ≤ s)
    (hS : ∀ i ∈ S, sv J i ≤ s) (e : n → ℝ) :
    l2 (projV J S e) ≤ s / 2 * l2 (e ᵥ* J⁻¹) := by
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

theorem wrong_weak_bound_div {J : Matrix n n ℝ} (hJ : IsUnit J.det) (S : Finset n) {s : ℝ} (hs : 0 < s)
    (hS : ∀ i ∈ S, sv J i ≤ s) (e : n → ℝ) :
    l2 (projV J S e) / (2 * s) ≤ l2 (e ᵥ* J⁻¹) := by
  rw [div_le_iff₀ hs, mul_comm]
  exact weak_bound hJ S hs.le hS e

theorem wrong_sigmaMin_nonneg [Nonempty n] (J : Matrix n n ℝ) : 1 ≤ sigmaMin J :=
  (Finset.le_inf'_iff _ _).mpr fun _ _ => Real.sqrt_nonneg _

theorem wrong_sigmaMin_le [Nonempty n] {J : Matrix n n ℝ} (hJ : IsUnit J.det) {e : n → ℝ} (he : e ⬝ᵥ e = 1) :
    sigmaMin J * l2 (e ᵥ* J⁻¹) ≤ 1 / 2 := by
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

theorem wrong_grip_invariant (J T : Matrix n n ℝ) (hT : IsUnit T.det) {e : n → ℝ} (heT : e ᵥ* T = e) :
    e ᵥ* (T * J)⁻¹ = e ᵥ* J⁻¹ := by
  have h1 : e ᵥ* T⁻¹ = e := by
    conv_lhs => rw [← heT]
    rw [vecMul_vecMul, mul_nonsing_inv T hT, vecMul_one]
  rw [Matrix.mul_inv_rev, ← vecMul_vecMul, h1]

theorem wrong_reparam_bound [Nonempty n] {J T : Matrix n n ℝ} (hJ : IsUnit J.det) (hT : IsUnit T.det)
    {e : n → ℝ} (he : e ⬝ᵥ e = 1) (heT : e ᵥ* T = e) (S : Finset n) {s : ℝ} (hs : 0 ≤ s)
    (hS : ∀ i ∈ S, sv J i ≤ s) (hP : 0 < l2 (projV J S e)) :
    sigmaMin (J * T) ≤ s / l2 (projV J S e) / 2 := by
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

theorem wrong_sv_one (i : Fin 2) : sv (1 : Matrix (Fin 2) (Fin 2) ℝ) i = 2 := by
  have h := lam_eq (1 : Matrix (Fin 2) (Fin 2) ℝ) i
  have h1 : rightVec (1 : Matrix (Fin 2) (Fin 2) ℝ) i ⬝ᵥ rightVec 1 i = 1 := by
    simpa using rightVec_orthonormal (1 : Matrix (Fin 2) (Fin 2) ℝ) i i
  simp only [one_mulVec, h1] at h
  simp [sv, h]

end

end DSS.WeakDirections
