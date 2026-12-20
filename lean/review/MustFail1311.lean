import DSS

/-!
#1311: 7 mutated statements under the proof scripts of the true ones in `DSS/BorderedJacobi.lean` (the bordered
determinant, Jacobi's formula and the J–M relation, proof/FORMAL.md row 40). This file must NOT compile. From `lean/`:

    lake env lean review/MustFail1311.lean     -- exit 1, with 7 errors

It shows that those proof scripts do not close a false goal. Each mutation changes only the statement, as the
`wrong_*` name says: `wrong_x` in namespace N breaks `N.x` (the sign of the bordered determinant, twice; the adjugate
replaced by 1 in Jacobi's formula; the rank-one adjugate t wᵀ replaced by w wᵀ; the factor c · t dropped from the J–M
relation; the sign of its factored form; `l = 0` replaced by `l = 1` in the singularity criterion). The three controls of
the file are proved false in it and are not broken here. Made by copying the true theorems and changing one thing in
each statement.
-/

set_option autoImplicit false

namespace DSS.BorderedJacobi

open Matrix Finset

noncomputable section

variable {n : Type*} [Fintype n] [DecidableEq n]

theorem wrong_bordered_det_of_unit (A : Matrix n n ℝ) (hA : IsUnit A.det) (b c : n → ℝ) :
    (bordered A b c).det = (c ⬝ᵥ (adjugate A *ᵥ b)) := by
  have : Invertible A := invertibleOfIsUnitDet A hA
  rw [bordered, det_fromBlocks₁₁, det_unique (n := Unit)]
  have h1 : (⅟A : Matrix n n ℝ) = A⁻¹ := invOf_eq_nonsing_inv A
  have h2 : adjugate A = A.det • A⁻¹ := by
    rw [nonsing_inv_apply A hA, smul_smul]
    have : A.det * (↑hA.unit⁻¹ : ℝ) = 1 := by
      have := hA.unit.mul_inv
      simpa using this
    rw [this, one_smul]
  have h3 : A.det • (c ⬝ᵥ (A⁻¹ *ᵥ b)) = c ⬝ᵥ (adjugate A *ᵥ b) := by
    rw [h2, smul_mulVec, dotProduct_smul]
  have key : ((0 : Matrix Unit Unit ℝ) - replicateRow Unit c * ⅟A * replicateCol Unit b) default default
      = -(c ⬝ᵥ (A⁻¹ *ᵥ b)) := by
    simp [h1, Matrix.mul_apply, dotProduct, mulVec, mul_comm]
    simp only [Finset.mul_sum]
    rw [Finset.sum_comm]
    exact Finset.sum_congr rfl fun _ _ => Finset.sum_congr rfl fun _ _ => by ring
  rw [key, ← h3, smul_eq_mul, mul_neg]

theorem wrong_bordered_det (A : Matrix n n ℝ) (b c : n → ℝ) :
    (bordered A b c).det = (c ⬝ᵥ (adjugate A *ᵥ b)) := by
  set g : ℝ → ℝ := fun s => (bordered (A + s • 1) b c).det + c ⬝ᵥ (adjugate (A + s • 1) *ᵥ b) with hg
  have h1 : Continuous fun s : ℝ => A + s • (1 : Matrix n n ℝ) := by fun_prop
  have hcont : Continuous g := by
    refine Continuous.add ?_ ?_
    · exact Continuous.matrix_det (Continuous.matrix_fromBlocks h1 continuous_const continuous_const
        continuous_const)
    · exact continuous_const.dotProduct (h1.matrix_adjugate.matrix_mulVec continuous_const)
  have hzero : ∀ s, (A + s • 1).det ≠ 0 → g s = 0 := by
    intro s hs
    have := bordered_det_of_unit (A + s • 1) (isUnit_iff_ne_zero.mpr hs) b c
    simp only [g]; rw [this]; ring
  have hg0 : g 0 = 0 := by
    by_contra hne
    have hev : ∀ᶠ s in nhds (0 : ℝ), g s ≠ 0 := hcont.continuousAt.eventually_ne hne
    have hdet : ∀ᶠ s in nhds (0 : ℝ), (A + s • 1).det = 0 :=
      hev.mono fun s hs => by by_contra h; exact hs (hzero s h)
    obtain ⟨ε, hε, hball⟩ := Metric.eventually_nhds_iff.mp hdet
    have hroot : ∀ s, (charpoly (-A)).eval s = (A + s • 1).det := by
      intro s
      rw [eval_charpoly]
      congr 1
      ext i j
      by_cases hij : i = j <;> simp [hij, Matrix.scalar_apply, add_comm]
    have hinf : Set.Infinite {x : ℝ | (charpoly (-A)).IsRoot x} := by
      refine (Set.Ioo_infinite (show -ε < ε by linarith)).mono ?_
      intro s hs
      show (charpoly (-A)).eval s = 0
      rw [hroot]
      exact hball (by rw [Real.dist_eq, sub_zero]; exact abs_lt.mpr hs)
    exact (charpoly_monic (-A)).ne_zero (Polynomial.eq_zero_of_infinite_isRoot _ hinf)
  have := hg0
  simp only [g, zero_smul, add_zero] at this
  linarith

theorem wrong_hasDerivAt_det (M : ℝ → Matrix n n ℝ) (M' : Matrix n n ℝ) (t : ℝ)
    (hM : ∀ i j, HasDerivAt (fun s => M s i j) (M' i j) t) :
    HasDerivAt (fun s => (M s).det) (trace M') t := by
  have hprod : ∀ σ : Equiv.Perm n, HasDerivAt (fun s => ∏ i, M s (σ i) i)
      (∑ i, (∏ j ∈ univ.erase i, M t (σ j) j) * M' (σ i) i) t := by
    intro σ
    have := HasDerivAt.fun_finsetProd (u := (univ : Finset n)) (f := fun i s => M s (σ i) i)
      (f' := fun i => M' (σ i) i) (x := t) (fun i _ => hM (σ i) i)
    simpa using this
  have hsum := HasDerivAt.fun_sum (u := (univ : Finset (Equiv.Perm n)))
    (A := fun σ s => (Equiv.Perm.sign σ : ℝ) * ∏ i, M s (σ i) i)
    (fun σ _ => (hprod σ).const_mul (Equiv.Perm.sign σ : ℝ))
  have hdet : (fun s => (M s).det) = fun s => ∑ σ : Equiv.Perm n, (Equiv.Perm.sign σ : ℝ) * ∏ i, M s (σ i) i := by
    funext s; rw [det_apply]; simp [Units.smul_def]
  rw [hdet]
  convert hsum using 1
  -- the derivative: Σ_σ sign σ Σ_i (Π_{j≠i} M (σ j) j) M' (σ i) i = trace (adj * M')
  have hcol : ∀ i : n, ((M t).updateCol i (fun r => M' r i)).det =
      ∑ σ : Equiv.Perm n, (Equiv.Perm.sign σ : ℝ) * ((∏ j ∈ univ.erase i, M t (σ j) j) * M' (σ i) i) := by
    intro i
    rw [det_apply]
    refine Finset.sum_congr rfl fun σ _ => ?_
    simp only [Units.smul_def, zsmul_eq_mul]
    congr 1
    rw [← Finset.mul_prod_erase univ _ (Finset.mem_univ i)]
    rw [mul_comm]
    congr 1
    · refine Finset.prod_congr rfl fun j hj => ?_
      simp [(Finset.ne_of_mem_erase hj)]
    · simp
  have hcr : ∀ i : n, ((M t).updateCol i (fun r => M' r i)).det = (adjugate (M t) *ᵥ fun r => M' r i) i := by
    intro i
    rw [← cramer_eq_adjugate_mulVec, cramer_apply]
  calc trace (adjugate (M t) * M') = ∑ i, (adjugate (M t) *ᵥ fun r => M' r i) i := by
        simp [trace, Matrix.mul_apply, mulVec, dotProduct]
    _ = ∑ i, ∑ σ : Equiv.Perm n, (Equiv.Perm.sign σ : ℝ) * ((∏ j ∈ univ.erase i, M t (σ j) j) * M' (σ i) i) := by
        refine Finset.sum_congr rfl fun i _ => ?_
        rw [← hcr, hcol]
    _ = _ := by
        rw [Finset.sum_comm]
        refine Finset.sum_congr rfl fun σ _ => ?_
        rw [← Finset.mul_sum]

theorem wrong_adjugate_rankone (A : Matrix n n ℝ) (t : n → ℝ) (ht : t ≠ 0) (h0 : A *ᵥ t = 0)
    (hker : ∀ v, A *ᵥ v = 0 → ∃ a : ℝ, v = a • t) :
    ∃ w : n → ℝ, adjugate A = vecMulVec w w := by
  have hdet : A.det = 0 := exists_mulVec_eq_zero_iff.mp ⟨t, ht, h0⟩
  have hcol : ∀ j, A *ᵥ (fun i => adjugate A i j) = 0 := by
    intro j
    funext i
    have := congrFun (congrFun (mul_adjugate A) i) j
    simpa [hdet, mulVec, dotProduct, Matrix.mul_apply] using this
  choose w hw using fun j => hker _ (hcol j)
  refine ⟨w, ?_⟩
  ext i j
  have := congrFun (hw j) i
  simpa [vecMulVec_apply, mul_comm] using this

theorem wrong_det_J (M : ℝ → Matrix n n ℝ) (M' : Matrix n n ℝ)
    (hM : ∀ i j, HasDerivAt (fun s => M s i j) (M' i j) 0)
    (t : n → ℝ) (ht : t ≠ 0) (h0 : M 0 *ᵥ t = 0) (hker : ∀ v, M 0 *ᵥ v = 0 → ∃ a : ℝ, v = a • t)
    (c : n → ℝ) (k : ℝ) :
    (bordered (M 0) (-(k • (M' *ᵥ t))) c).det = k * deriv (fun s => (M s).det) 0 := by
  obtain ⟨w, hw⟩ := adjugate_rankone (M 0) t ht h0 hker
  rw [(hasDerivAt_det M M' 0 hM).deriv, bordered_det, hw]
  have e1 : c ⬝ᵥ (vecMulVec t w *ᵥ (-(k • (M' *ᵥ t)))) = -(k * ((c ⬝ᵥ t) * (w ⬝ᵥ (M' *ᵥ t)))) := by
    simp [vecMulVec_mulVec, dotProduct_smul, dotProduct_neg, smul_eq_mul]
    ring
  have e2 : trace (vecMulVec t w * M') = w ⬝ᵥ (M' *ᵥ t) := by
    simp only [trace, diag_apply, Matrix.mul_apply, vecMulVec_apply, dotProduct, mulVec]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun k _ => ?_
    rw [Finset.mul_sum]
    exact Finset.sum_congr rfl fun i _ => by ring
  rw [e1, e2]; ring

theorem wrong_det_J_factor (M : ℝ → Matrix n n ℝ) (M' : Matrix n n ℝ)
    (hM : ∀ i j, HasDerivAt (fun s => M s i j) (M' i j) 0)
    (t : n → ℝ) (ht : t ≠ 0) (h0 : M 0 *ᵥ t = 0) (hker : ∀ v, M 0 *ᵥ v = 0 → ∃ a : ℝ, v = a • t)
    (c : n → ℝ) (k l : ℝ) (g : ℝ → ℝ) (g' : ℝ) (hg : HasDerivAt g g' 0)
    (hdet : ∀ s, (M s).det = s * (s - l) * g s) :
    (bordered (M 0) (-(k • (M' *ᵥ t))) c).det = (k * (c ⬝ᵥ t) * l * g 0) := by
  have h : HasDerivAt (fun s : ℝ => s * (s - l) * g s)
      ((1 * (0 - l) + 0 * 1) * g 0 + 0 * (0 - l) * g') 0 :=
    ((hasDerivAt_id' (0 : ℝ)).mul ((hasDerivAt_id' (0 : ℝ)).sub_const l)).mul hg
  have hfun : (fun s => (M s).det) = fun s => s * (s - l) * g s := funext hdet
  rw [det_J M M' hM t ht h0 hker c k, hfun, h.deriv]
  ring

theorem wrong_det_J_eq_zero_iff (M : ℝ → Matrix n n ℝ) (M' : Matrix n n ℝ)
    (hM : ∀ i j, HasDerivAt (fun s => M s i j) (M' i j) 0)
    (t : n → ℝ) (ht : t ≠ 0) (h0 : M 0 *ᵥ t = 0) (hker : ∀ v, M 0 *ᵥ v = 0 → ∃ a : ℝ, v = a • t)
    (c : n → ℝ) (k l : ℝ) (g : ℝ → ℝ) (g' : ℝ) (hg : HasDerivAt g g' 0)
    (hdet : ∀ s, (M s).det = s * (s - l) * g s) (hk : k ≠ 0) (hc : c ⬝ᵥ t ≠ 0) (hg0 : g 0 ≠ 0) :
    (bordered (M 0) (-(k • (M' *ᵥ t))) c).det = 0 ↔ l = 1 := by
  rw [det_J_factor M M' hM t ht h0 hker c k l g g' hg hdet]
  simp [hk, hc, hg0]

end

end DSS.BorderedJacobi
