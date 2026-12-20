import Mathlib

/-!
# The bordered determinant, Jacobi's formula and the J–M relation
(notes/L1_BRANCH_OVERLAP.md §1; proof/FORMAL.md row 40; #1311)

In `dss_ell.py`, J = [[M(0), b], [e_pᵀ, 0]] with b = −(2π/Δ²) M′(0) t, M(0) t = 0 (t the translation mode) and M(0)
of rank n − 1. The note derives

  det J = (2π/Δ²) (e_p · t) (d/dλ) det M(λ) at λ = 0,

from three facts, each a theorem here (over ℝ, for any finite index type `n`):

* `bordered_det`: det [[A, b], [cᵀ, 0]] = −cᵀ adj(A) b for every square A, singular or not. Mathlib has the matrix
  determinant lemma only for a unit determinant. The proof is the unit case (`bordered_det_of_unit`, by the Schur
  complement) and continuity: the identity holds on {A + s·1 invertible}, which is dense since the characteristic
  polynomial of −A is monic.
* `hasDerivAt_det`: Jacobi's formula, (det M)′ = tr(adj M · M′) for a path of matrices differentiable at a point.
* `adjugate_rankone`: when the kernel of A is the line ℝ t, adj A = t wᵀ for some w.

`det_J` joins them. `det_J_factor` and `det_J_eq_zero_iff` read off the note's sentence "the derivative carries the
factor (0 − λ₁)": if det M(s) = s (s − l) g(s) with g differentiable at 0, then det J = −k (e_p · t) l g(0), so J is
singular exactly when l = 0, given k, e_p · t and g(0) all non-zero (the note's "generic, Jordan-type crossing").

What the Lean statements do not contain: that the `dss_ell.py` matrices satisfy (R1)–(R4) (numerical facts of the
note, §1), and that M(λ) is differentiable (a hypothesis). Each theorem that is not a control has a mutation in
`review/MustFail1311.lean`; the controls are mutated statements proved false at a rational point.
-/

namespace DSS.BorderedJacobi

open Matrix Finset

noncomputable section

variable {n : Type*} [Fintype n] [DecidableEq n]

def bordered (A : Matrix n n ℝ) (b c : n → ℝ) : Matrix (n ⊕ Unit) (n ⊕ Unit) ℝ :=
  fromBlocks A (replicateCol Unit b) (replicateRow Unit c) 0

theorem bordered_det_of_unit (A : Matrix n n ℝ) (hA : IsUnit A.det) (b c : n → ℝ) :
    (bordered A b c).det = -(c ⬝ᵥ (adjugate A *ᵥ b)) := by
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

theorem bordered_det (A : Matrix n n ℝ) (b c : n → ℝ) :
    (bordered A b c).det = -(c ⬝ᵥ (adjugate A *ᵥ b)) := by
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

/-- Jacobi's formula at a point. -/
theorem hasDerivAt_det (M : ℝ → Matrix n n ℝ) (M' : Matrix n n ℝ) (t : ℝ)
    (hM : ∀ i j, HasDerivAt (fun s => M s i j) (M' i j) t) :
    HasDerivAt (fun s => (M s).det) (trace (adjugate (M t) * M')) t := by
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

/-- If the kernel of A is the line ℝ t, the adjugate of A is the rank-one matrix t wᵀ. -/
theorem adjugate_rankone (A : Matrix n n ℝ) (t : n → ℝ) (ht : t ≠ 0) (h0 : A *ᵥ t = 0)
    (hker : ∀ v, A *ᵥ v = 0 → ∃ a : ℝ, v = a • t) :
    ∃ w : n → ℝ, adjugate A = vecMulVec t w := by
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

/-- The J–M relation. -/
theorem det_J (M : ℝ → Matrix n n ℝ) (M' : Matrix n n ℝ)
    (hM : ∀ i j, HasDerivAt (fun s => M s i j) (M' i j) 0)
    (t : n → ℝ) (ht : t ≠ 0) (h0 : M 0 *ᵥ t = 0) (hker : ∀ v, M 0 *ᵥ v = 0 → ∃ a : ℝ, v = a • t)
    (c : n → ℝ) (k : ℝ) :
    (bordered (M 0) (-(k • (M' *ᵥ t))) c).det = k * (c ⬝ᵥ t) * deriv (fun s => (M s).det) 0 := by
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

/-- The note's "the derivative carries the factor (0 − λ₁)": det M(s) = s (s − l) g(s). -/
theorem det_J_factor (M : ℝ → Matrix n n ℝ) (M' : Matrix n n ℝ)
    (hM : ∀ i j, HasDerivAt (fun s => M s i j) (M' i j) 0)
    (t : n → ℝ) (ht : t ≠ 0) (h0 : M 0 *ᵥ t = 0) (hker : ∀ v, M 0 *ᵥ v = 0 → ∃ a : ℝ, v = a • t)
    (c : n → ℝ) (k l : ℝ) (g : ℝ → ℝ) (g' : ℝ) (hg : HasDerivAt g g' 0)
    (hdet : ∀ s, (M s).det = s * (s - l) * g s) :
    (bordered (M 0) (-(k • (M' *ᵥ t))) c).det = -(k * (c ⬝ᵥ t) * l * g 0) := by
  have h : HasDerivAt (fun s : ℝ => s * (s - l) * g s)
      ((1 * (0 - l) + 0 * 1) * g 0 + 0 * (0 - l) * g') 0 :=
    ((hasDerivAt_id' (0 : ℝ)).mul ((hasDerivAt_id' (0 : ℝ)).sub_const l)).mul hg
  have hfun : (fun s => (M s).det) = fun s => s * (s - l) * g s := funext hdet
  rw [det_J M M' hM t ht h0 hker c k, hfun, h.deriv]
  ring

/-- J is singular exactly when l = 0. -/
theorem det_J_eq_zero_iff (M : ℝ → Matrix n n ℝ) (M' : Matrix n n ℝ)
    (hM : ∀ i j, HasDerivAt (fun s => M s i j) (M' i j) 0)
    (t : n → ℝ) (ht : t ≠ 0) (h0 : M 0 *ᵥ t = 0) (hker : ∀ v, M 0 *ᵥ v = 0 → ∃ a : ℝ, v = a • t)
    (c : n → ℝ) (k l : ℝ) (g : ℝ → ℝ) (g' : ℝ) (hg : HasDerivAt g g' 0)
    (hdet : ∀ s, (M s).det = s * (s - l) * g s) (hk : k ≠ 0) (hc : c ⬝ᵥ t ≠ 0) (hg0 : g 0 ≠ 0) :
    (bordered (M 0) (-(k • (M' *ᵥ t))) c).det = 0 ↔ l = 0 := by
  rw [det_J_factor M M' hM t ht h0 hker c k l g g' hg hdet]
  simp [hk, hc, hg0]

/-- Control: with the sign of the bordered determinant flipped, the formula is false at A = 1, b = c = 1. -/
theorem control_bordered_sign : ¬ ∀ (A : Matrix (Fin 1) (Fin 1) ℝ) (b c : Fin 1 → ℝ),
    (bordered A b c).det = c ⬝ᵥ (adjugate A *ᵥ b) := by
  intro h
  have h1 := h 1 (fun _ => 1) (fun _ => 1)
  rw [bordered_det] at h1
  simp [dotProduct] at h1
  try norm_num at h1

/-- Control: Jacobi's formula without the adjugate (tr M′) is false at A = diag(2, 3), M′ = 1. -/
theorem control_jacobi_no_adj : ¬ ∀ A M' : Matrix (Fin 2) (Fin 2) ℝ, trace (adjugate A * M') = trace M' := by
  intro h
  have h1 := h !![2, 0; 0, 3] !![1, 0; 0, 1]
  simp [adjugate_fin_two_of, trace, Fin.sum_univ_two] at h1
  norm_num at h1

/-- Control: with the sign of the J–M relation flipped, it is false at M(s) = s (1 × 1), t = c = 1, k = 1. -/
theorem control_detJ_sign : ¬ ∀ (M : ℝ → Matrix (Fin 1) (Fin 1) ℝ) (M' : Matrix (Fin 1) (Fin 1) ℝ)
    (_ : ∀ i j, HasDerivAt (fun s => M s i j) (M' i j) 0) (t : Fin 1 → ℝ) (_ : t ≠ 0)
    (_ : M 0 *ᵥ t = 0) (_ : ∀ v, M 0 *ᵥ v = 0 → ∃ a : ℝ, v = a • t) (c : Fin 1 → ℝ) (k : ℝ),
    (bordered (M 0) (-(k • (M' *ᵥ t))) c).det = -(k * (c ⬝ᵥ t) * deriv (fun s => (M s).det) 0) := by
  intro h
  have hM : ∀ i j : Fin 1, HasDerivAt (fun s : ℝ => (Matrix.of fun _ _ => s : Matrix (Fin 1) (Fin 1) ℝ) i j)
      ((Matrix.of fun _ _ => (1 : ℝ) : Matrix (Fin 1) (Fin 1) ℝ) i j) 0 := fun i j => by
    simpa using hasDerivAt_id' (0 : ℝ)
  have ht : (fun _ : Fin 1 => (1 : ℝ)) ≠ 0 := fun h => by simpa using congrFun h 0
  have h0 : (Matrix.of fun _ _ => (0 : ℝ) : Matrix (Fin 1) (Fin 1) ℝ) *ᵥ (fun _ : Fin 1 => (1 : ℝ)) = 0 := by
    ext i; simp [mulVec, dotProduct]
  have hker : ∀ v : Fin 1 → ℝ, (Matrix.of fun _ _ => (0 : ℝ) : Matrix (Fin 1) (Fin 1) ℝ) *ᵥ v = 0 →
      ∃ a : ℝ, v = a • fun _ : Fin 1 => (1 : ℝ) := fun v _ => ⟨v 0, by
    funext i; simp [Subsingleton.elim i 0]⟩
  have h1 := h (fun s => Matrix.of fun _ _ => s) (Matrix.of fun _ _ => 1) hM (fun _ => 1) ht
    (by simpa using h0) (by simpa using hker) (fun _ => 1) 1
  have h2 := det_J (fun s => (Matrix.of fun _ _ => s : Matrix (Fin 1) (Fin 1) ℝ)) (Matrix.of fun _ _ => 1) hM
    (fun _ => 1) ht (by simpa using h0) (by simpa using hker) (fun _ => 1) 1
  rw [h2] at h1
  have hd : deriv (fun s : ℝ => ((Matrix.of fun _ _ => s : Matrix (Fin 1) (Fin 1) ℝ)).det) 0 = 1 := by
    simp [det_unique]
  rw [hd] at h1
  simp [dotProduct] at h1
  try norm_num at h1

end

end DSS.BorderedJacobi
