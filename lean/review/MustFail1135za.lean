import DSS

/-!
#1135: 38 mutated statements under the proof scripts of the true ones in `DSS/FastEigenvaluesM.lean` (row 11 of
proof/FORMAL.md: Lemma B2(M) for the M-harmonic model; the controls are not copied). This file must NOT compile. From
`lean/`:

    lake env lean review/MustFail1135za.lean      -- exit 1, with 46 errors (a script can fail at several steps)

It shows that those proof scripts do not close a false goal. Each mutated statement is false at the point its
docstring names. The scalar model is V = W = ℂ with every product the product of numbers, 1 = 1 and ∂_θ = 0; the
harmonic model is `harm M`. Made by the scratch script `mkmustfail1135za.py`, which copies each true theorem and changes
only its statement.
-/

namespace DSS.FastEigenvaluesM

open Polynomial

noncomputable section


section Charpoly

variable {R M₁ M₂ ι : Type*} [Field R] [AddCommGroup M₁] [Module R M₁] [FiniteDimensional R M₁]
  [AddCommGroup M₂] [Module R M₂] [FiniteDimensional R M₂]


/-- f(0 × M₂) ⊆ M₁ × 0 in place of 0 × M₂: false for the swap (a, b) ↦ (b, a) of ℚ², whose characteristic polynomial is
X² − 1 while both diagonal blocks are 0. -/
theorem wrong_charpoly_prod_of_snd (f : M₁ × M₂ →ₗ[R] M₁ × M₂) (h : ∀ y, (f (0, y)).2 = 0) :
    f.charpoly = (LinearMap.fst R M₁ M₂ ∘ₗ f ∘ₗ LinearMap.inl R M₁ M₂).charpoly *
      (LinearMap.snd R M₁ M₂ ∘ₗ f ∘ₗ LinearMap.inr R M₁ M₂).charpoly := by
  classical
  let b₁ := Module.finBasis R M₁
  let b₂ := Module.finBasis R M₂
  rw [← LinearMap.charpoly_toMatrix f (b₁.prod b₂),
    ← LinearMap.charpoly_toMatrix (LinearMap.fst R M₁ M₂ ∘ₗ f ∘ₗ LinearMap.inl R M₁ M₂) b₁,
    ← LinearMap.charpoly_toMatrix (LinearMap.snd R M₁ M₂ ∘ₗ f ∘ₗ LinearMap.inr R M₁ M₂) b₂]
  have hm : LinearMap.toMatrix (b₁.prod b₂) (b₁.prod b₂) f = Matrix.fromBlocks
      (LinearMap.toMatrix b₁ b₁ (LinearMap.fst R M₁ M₂ ∘ₗ f ∘ₗ LinearMap.inl R M₁ M₂)) 0
      (LinearMap.toMatrix b₁ b₂ (LinearMap.snd R M₁ M₂ ∘ₗ f ∘ₗ LinearMap.inl R M₁ M₂))
      (LinearMap.toMatrix b₂ b₂ (LinearMap.snd R M₁ M₂ ∘ₗ f ∘ₗ LinearMap.inr R M₁ M₂)) := by
    ext (i | i) (j | j) <;>
      simp [LinearMap.toMatrix_apply, Module.Basis.prod_repr_inl, Module.Basis.prod_repr_inr, Module.Basis.prod_apply, h]
  rw [hm, Matrix.charpoly_fromBlocks_zero₁₂]

/-- f(M₁ × 0) ⊆ 0 × M₂ in place of M₁ × 0: false for the swap of ℚ², X² − 1 against X². -/
theorem wrong_charpoly_prod_of_fst (f : M₁ × M₂ →ₗ[R] M₁ × M₂) (h : ∀ x, (f (x, 0)).1 = 0) :
    f.charpoly = (LinearMap.fst R M₁ M₂ ∘ₗ f ∘ₗ LinearMap.inl R M₁ M₂).charpoly *
      (LinearMap.snd R M₁ M₂ ∘ₗ f ∘ₗ LinearMap.inr R M₁ M₂).charpoly := by
  classical
  let b₁ := Module.finBasis R M₁
  let b₂ := Module.finBasis R M₂
  rw [← LinearMap.charpoly_toMatrix f (b₁.prod b₂),
    ← LinearMap.charpoly_toMatrix (LinearMap.fst R M₁ M₂ ∘ₗ f ∘ₗ LinearMap.inl R M₁ M₂) b₁,
    ← LinearMap.charpoly_toMatrix (LinearMap.snd R M₁ M₂ ∘ₗ f ∘ₗ LinearMap.inr R M₁ M₂) b₂]
  have hm : LinearMap.toMatrix (b₁.prod b₂) (b₁.prod b₂) f = Matrix.fromBlocks
      (LinearMap.toMatrix b₁ b₁ (LinearMap.fst R M₁ M₂ ∘ₗ f ∘ₗ LinearMap.inl R M₁ M₂))
      (LinearMap.toMatrix b₂ b₁ (LinearMap.fst R M₁ M₂ ∘ₗ f ∘ₗ LinearMap.inr R M₁ M₂)) 0
      (LinearMap.toMatrix b₂ b₂ (LinearMap.snd R M₁ M₂ ∘ₗ f ∘ₗ LinearMap.inr R M₁ M₂)) := by
    ext (i | i) (j | j) <;>
      simp [LinearMap.toMatrix_apply, Module.Basis.prod_repr_inl, Module.Basis.prod_repr_inr, Module.Basis.prod_apply, h]
  rw [hm, Matrix.charpoly_fromBlocks_zero₂₁]

/-- X + dᵢ in place of X − dᵢ: false for f = id on ℚ with d = 1, X − 1 against X + 1. -/
theorem wrong_charpoly_of_eigenbasis [Fintype ι] [DecidableEq ι] (b : Module.Basis ι R M₁) (f : M₁ →ₗ[R] M₁) (d : ι → R)
    (h : ∀ i, f (b i) = d i • b i) : f.charpoly = ∏ i, (X + C (d i)) := by
  rw [← LinearMap.charpoly_toMatrix f b]
  have hm : LinearMap.toMatrix b b f = Matrix.diagonal d := by
    ext i j
    simp [LinearMap.toMatrix_apply, h, Matrix.diagonal_apply, Finsupp.single_apply, eq_comm]
    split_ifs with hij <;> simp_all
  rw [hm, Matrix.charpoly_diagonal]

/-- X in place of X − a: false for a = 1 on ℚ, X − 1 against X. -/
theorem wrong_charpoly_smul_id (a : R) : (a • LinearMap.id : M₁ →ₗ[R] M₁).charpoly = X ^ Module.finrank R M₁ := by
  classical
  rw [charpoly_of_eigenbasis (Module.finBasis R M₁) _ (fun _ => a) (fun i => by simp),
    Finset.prod_const, Finset.card_univ, Fintype.card_fin]

end Charpoly


section Model

variable {𝕜 : Type*} [RCLike 𝕜]
variable {V W : Type*} [NormedAddCommGroup V] [NormedSpace 𝕜 V] [NormedAddCommGroup W] [NormedSpace 𝕜 W]
variable (P : Products 𝕜 V W)


/-- x² + x[c ·] in place of x² − x[c ·] in the p equation: false in the scalar model at n = ω = 0, x = 1, Y = (1, 0, 1,
1/2), where the left side is −3/2 and the right −1/2. -/
theorem wrong_rhs_eqs (n x ω : 𝕜) (Y : V × V × W × W) (hx : x ≠ 0) (hA : IsUnit (Aop P x Y.2.2.2))
    (hB : IsUnit (Bop P x Y.2.2.2)) :
    x ^ 2 • (rhs P n x ω Y).1 + x • P.Meo Y.2.2.2 (rhs P n x ω Y).1
        = -(ω * x) • P.Dθ Y.1 + (n - 1) • P.Meo (P.Mee Y.2.2.2 (Y.2.2.1 - P.one)) Y.1
          - P.Meo Y.2.2.2 Y.1 + (n / 2) • P.Meo Y.2.2.2 (Y.1 + Y.2.1) ∧
      x ^ 2 • (rhs P n x ω Y).2.1 + x • P.Meo Y.2.2.2 (rhs P n x ω Y).2.1
        = -(ω * x) • P.Dθ Y.2.1 - (n - 1) • P.Meo (P.Mee Y.2.2.2 (Y.2.2.1 - P.one)) Y.2.1
          + P.Meo Y.2.2.2 Y.2.1 - (n / 2) • P.Meo Y.2.2.2 (Y.1 + Y.2.1) ∧
      x • (rhs P n x ω Y).2.2.1
        = P.Mee Y.2.2.1 (P.Moo Y.1 Y.1 + P.Moo Y.2.1 Y.2.1) - (n - 1) • P.Mee Y.2.2.1 (Y.2.2.1 - P.one) ∧
      x • (rhs P n x ω Y).2.2.2 = (n - 1) • P.Mee Y.2.2.2 (Y.2.2.1 - P.one) := by
  have ha : ∀ v, Aop P x Y.2.2.2 (Ring.inverse (Aop P x Y.2.2.2) v) = v := fun v => by
    simpa using DFunLike.congr_fun (Ring.mul_inverse_cancel _ hA) v
  have hb : ∀ v, Bop P x Y.2.2.2 (Ring.inverse (Bop P x Y.2.2.2) v) = v := fun v => by
    simpa using DFunLike.congr_fun (Ring.mul_inverse_cancel _ hB) v
  refine ⟨?_, ?_, ?_, ?_⟩
  · rw [← ha (-(ω * x) • P.Dθ Y.1 + (n - 1) • P.Meo (P.Mee Y.2.2.2 (Y.2.2.1 - P.one)) Y.1
      - P.Meo Y.2.2.2 Y.1 + (n / 2) • P.Meo Y.2.2.2 (Y.1 + Y.2.1))]
    simp [Aop, rhs]
  · rw [← hb (-(ω * x) • P.Dθ Y.2.1 - (n - 1) • P.Meo (P.Mee Y.2.2.2 (Y.2.2.1 - P.one)) Y.2.1
      + P.Meo Y.2.2.2 Y.2.1 - (n / 2) • P.Meo Y.2.2.2 (Y.1 + Y.2.1))]
    simp [Bop, rhs]
  · simp [rhs, smul_smul, hx]
  · simp [rhs, smul_smul, hx]

/-- −𝓕₀ in place of +𝓕₀: false in the scalar model at n = ω = 0, x = 1, Y = (1, 0, 1, 1/2), where 𝓕₀'s first entry is
−1. -/
theorem wrong_rhs_split (n x ω : 𝕜) (Y : V × V × W × W) : rhs P n x ω Y = n • F1 P x Y - F0 P x ω Y := by
  simp only [rhs, F1, F0, Prod.smul_mk, Prod.mk_add_mk]
  refine Prod.ext ?_ (Prod.ext ?_ (Prod.ext ?_ ?_)) <;> dsimp only
  · rw [← (Ring.inverse (Aop P x Y.2.2.2)).map_smul n, ← (Ring.inverse (Aop P x Y.2.2.2)).map_add]
    congr 1
    module
  · rw [← (Ring.inverse (Bop P x Y.2.2.2)).map_smul n, ← (Ring.inverse (Bop P x Y.2.2.2)).map_add]
    congr 1
    module
  · module
  · module

/-- m = p in place of m = −p: false in the scalar model at x = 1, p = 1, c = 1/2, where 𝓕₁'s first entry is 1. -/
theorem wrong_F1_slow (x : 𝕜) (p : V) (c : W) : F1 P x (p, p, P.one, c) = 0 := by
  simp [F1]

/-- +δb/x in place of −δb/x: false in the scalar model at x = 1, p = 0, c = 1/2, h = (0, 0, 1, 0). -/
theorem wrong_jac_apply (x : 𝕜) (p : V) (c : W) (h : V × V × W × W) :
    jac P x p c h = (Ring.inverse (Aop P x c) (P.Meo (P.Mee c h.2.2.1) p + (1 / 2 : 𝕜) • P.Meo c (h.1 + h.2.1)),
      Ring.inverse (Bop P x c) (P.Meo (P.Mee c h.2.2.1) p - (1 / 2 : 𝕜) • P.Meo c (h.1 + h.2.1)),
      (x⁻¹ • h.2.2.1), x⁻¹ • P.Mee c h.2.2.1) := by
  simp [jac, Kop]

end Model


section Deriv

variable {𝕜 : Type*} [RCLike 𝕜]
variable {V W : Type*} [NormedAddCommGroup V] [NormedSpace 𝕜 V] [NormedAddCommGroup W] [NormedSpace 𝕜 W]
variable (P : Products 𝕜 V W)


/-- The point (p, p, 1, c) in place of (p, −p, 1, c): false in the scalar model at x = 2, p = 1, c = 1, where ∂𝓕₁/∂c has
first entry 1 and `jac` has none. -/
theorem wrong_hasFDerivAt_F1 [FiniteDimensional 𝕜 V] (x : 𝕜) (p : V) (c : W) (hone : ∀ w, P.Mee P.one w = w)
    (hA : IsUnit (Aop P x c)) (hB : IsUnit (Bop P x c)) :
    HasFDerivAt (F1 P x) (jac P x p c) (p, p, P.one, c) := by
  have : CompleteSpace V := FiniteDimensional.complete 𝕜 V
  set Y₀ : V × V × W × W := (p, -p, P.one, c) with hY₀
  have hp : HasFDerivAt (fun Y : V × V × W × W => Y.1) (ContinuousLinearMap.fst 𝕜 V (V × W × W)) Y₀ :=
    hasFDerivAt_fst
  have hm : HasFDerivAt (fun Y : V × V × W × W => Y.2.1)
      ((ContinuousLinearMap.fst 𝕜 V (W × W)).comp (ContinuousLinearMap.snd 𝕜 V (V × W × W))) Y₀ :=
    ((ContinuousLinearMap.fst 𝕜 V (W × W)).comp (ContinuousLinearMap.snd 𝕜 V (V × W × W))).hasFDerivAt
  have hb : HasFDerivAt (fun Y : V × V × W × W => Y.2.2.1)
      ((ContinuousLinearMap.fst 𝕜 W W).comp ((ContinuousLinearMap.snd 𝕜 V (W × W)).comp
        (ContinuousLinearMap.snd 𝕜 V (V × W × W)))) Y₀ :=
    ((ContinuousLinearMap.fst 𝕜 W W).comp ((ContinuousLinearMap.snd 𝕜 V (W × W)).comp
        (ContinuousLinearMap.snd 𝕜 V (V × W × W)))).hasFDerivAt
  have hc : HasFDerivAt (fun Y : V × V × W × W => Y.2.2.2)
      ((ContinuousLinearMap.snd 𝕜 W W).comp ((ContinuousLinearMap.snd 𝕜 V (W × W)).comp
        (ContinuousLinearMap.snd 𝕜 V (V × W × W)))) Y₀ :=
    ((ContinuousLinearMap.snd 𝕜 W W).comp ((ContinuousLinearMap.snd 𝕜 V (W × W)).comp
        (ContinuousLinearMap.snd 𝕜 V (V × W × W)))).hasFDerivAt
  have hAd : DifferentiableAt 𝕜 (fun Y : V × V × W × W => Aop P x Y.2.2.2) Y₀ := by
    unfold Aop; fun_prop
  have hBd : DifferentiableAt 𝕜 (fun Y : V × V × W × W => Bop P x Y.2.2.2) Y₀ := by
    unfold Bop; fun_prop
  have hAi := ((differentiableAt_inverse (𝕜 := 𝕜) hA).comp Y₀ hAd).hasFDerivAt
  have hBi := ((differentiableAt_inverse (𝕜 := 𝕜) hB).comp Y₀ hBd).hasFDerivAt
  have hcb := P.Mee.hasFDerivAt_of_bilinear hc (hb.sub_const P.one)
  have hs1 := (P.Meo.hasFDerivAt_of_bilinear hcb hp).add
    ((P.Meo.hasFDerivAt_of_bilinear hc (hp.add hm)).const_smul (1 / 2 : 𝕜))
  have hs2 := ((P.Meo.hasFDerivAt_of_bilinear hcb hm).neg).sub
    ((P.Meo.hasFDerivAt_of_bilinear hc (hp.add hm)).const_smul (1 / 2 : 𝕜))
  have h1 := hAi.clm_apply hs1
  have h2 := hBi.clm_apply hs2
  have h3 := ((P.Mee.hasFDerivAt_of_bilinear hb (hb.sub_const P.one)).const_smul x⁻¹).neg
  have h4 := hcb.const_smul x⁻¹
  refine (h1.prodMk (h2.prodMk (h3.prodMk h4))).congr_fderiv ?_
  clear h1 h2 h3 h4 hs1 hs2 hcb hAi hBi hAd hBd hp hm hb hc
  refine ContinuousLinearMap.ext fun h => ?_
  simp only [hY₀]
  simp [jac_apply, hone]

end Deriv


section Spectrum

variable {𝕜 : Type*} [RCLike 𝕜]
variable {V W : Type*} [NormedAddCommGroup V] [NormedSpace 𝕜 V] [NormedAddCommGroup W] [NormedSpace 𝕜 W]
variable (P : Products 𝕜 V W)


/-- λ_b = +1/x in place of −1/x: false in the scalar model at x = 1, p = c = 0, X³(X + 1) against X³(X − 1). -/
theorem wrong_charpoly_jac [FiniteDimensional 𝕜 V] [FiniteDimensional 𝕜 W] (x : 𝕜) (p : V) (c : W) :
    (jac P x p c : (V × V × W × W) →ₗ[𝕜] (V × V × W × W)).charpoly =
      (lamU P x c : V →ₗ[𝕜] V).charpoly * (X - C (x⁻¹)) ^ Module.finrank 𝕜 W *
        X ^ (Module.finrank 𝕜 V + Module.finrank 𝕜 W) := by
  set J' := (Φ (𝕜 := 𝕜) (V := V) (W := W)).conj (jac P x p c : (V × V × W × W) →ₗ[𝕜] (V × V × W × W))
    with hJ'
  have h0 : LinearMap.snd 𝕜 (V × W) (V × W) ∘ₗ J' ∘ₗ LinearMap.inr 𝕜 (V × W) (V × W) = 0 := by
    refine LinearMap.ext fun z => ?_
    simp [hJ', LinearEquiv.conj_apply, Φ, jac_apply]
  have h1 : LinearMap.fst 𝕜 V W ∘ₗ (LinearMap.fst 𝕜 (V × W) (V × W) ∘ₗ J' ∘ₗ LinearMap.inl 𝕜 (V × W) (V × W)) ∘ₗ
      LinearMap.inl 𝕜 V W = (lamU P x c : V →ₗ[𝕜] V) := by
    refine LinearMap.ext fun u => ?_
    simp [hJ', LinearEquiv.conj_apply, Φ, jac_apply, lamU]
    module
  have h2 : LinearMap.snd 𝕜 V W ∘ₗ (LinearMap.fst 𝕜 (V × W) (V × W) ∘ₗ J' ∘ₗ LinearMap.inl 𝕜 (V × W) (V × W)) ∘ₗ
      LinearMap.inr 𝕜 V W = (-x⁻¹) • LinearMap.id := by
    refine LinearMap.ext fun b => ?_
    simp [hJ', LinearEquiv.conj_apply, Φ, jac_apply]
  have h3 : ∀ u, ((LinearMap.fst 𝕜 (V × W) (V × W) ∘ₗ J' ∘ₗ LinearMap.inl 𝕜 (V × W) (V × W)) (u, 0)).2 = 0 := by
    intro u
    simp [hJ', LinearEquiv.conj_apply, Φ, jac_apply]
  rw [← LinearEquiv.charpoly_conj (Φ (𝕜 := 𝕜) (V := V) (W := W)), ← hJ', charpoly_prod_of_snd J',
    charpoly_prod_of_fst _ h3, h0, h1, h2, charpoly_smul_id, LinearMap.charpoly_zero, Module.finrank_prod]
  · rintro ⟨v, w⟩
    simp [hJ', LinearEquiv.conj_apply, Φ, jac_apply]

end Spectrum


section Eigen

variable {𝕜 : Type*} [RCLike 𝕜]
variable {V W : Type*} [NormedAddCommGroup V] [NormedSpace 𝕜 V] [NormedAddCommGroup W] [NormedSpace 𝕜 W]
variable (P : Products 𝕜 V W)


/-- T ≠ 0 in place of T invertible: false for T = diag(1, 0) on ℂ², v = (1, 0), where Ring.inverse T = 0. -/
theorem wrong_inverse_apply_cancel {T : V →L[𝕜] V} (hT : T ≠ 0) (v : V) : Ring.inverse T (T v) = v := by
  simpa using DFunLike.congr_fun (Ring.inverse_mul_cancel _ hT) v

/-- T ≠ 0 in place of T invertible: false for T = diag(1, 0) on ℂ², v = (1, 0), where Ring.inverse T = 0. -/
theorem wrong_apply_inverse_cancel {T : V →L[𝕜] V} (hT : T ≠ 0) (v : V) : T (Ring.inverse T v) = v := by
  simpa using DFunLike.congr_fun (Ring.mul_inverse_cancel _ hT) v

/-- +v/x in place of −v/x: false in the scalar model at x = 1, c = 1/2, v = 1, 1 against 3. -/
theorem wrong_invA_C (x : 𝕜) (c : W) (hx : x ≠ 0) (hA : IsUnit (Aop P x c)) (v : V) :
    Ring.inverse (Aop P x c) (P.Meo c v) = x • Ring.inverse (Aop P x c) v + x⁻¹ • v := by
  have h : P.Meo c v = x • v - x⁻¹ • Aop P x c v := by
    have hA' : Aop P x c v = x ^ 2 • v - x • P.Meo c v := by simp [Aop]
    rw [hA', smul_sub, smul_smul, smul_smul, show x⁻¹ * x ^ 2 = x by field_simp,
      inv_mul_cancel₀ hx, one_smul]
    abel
  rw [h, map_sub, map_smul, map_smul, inverse_apply_cancel hA]

/-- +x B⁻¹v in place of −x B⁻¹v: false in the scalar model at x = 1, c = 1/2, v = 1, 1/3 against 5/3. -/
theorem wrong_invB_C (x : 𝕜) (c : W) (hx : x ≠ 0) (hB : IsUnit (Bop P x c)) (v : V) :
    Ring.inverse (Bop P x c) (P.Meo c v) = x⁻¹ • v + x • Ring.inverse (Bop P x c) v := by
  have h : P.Meo c v = x⁻¹ • Bop P x c v - x • v := by
    have hB' : Bop P x c v = x ^ 2 • v + x • P.Meo c v := by simp [Bop]
    rw [hB', smul_add, smul_smul, smul_smul, show x⁻¹ * x ^ 2 = x by field_simp,
      inv_mul_cancel₀ hx, one_smul]
    abel
  rw [h, map_sub, map_smul, map_smul, inverse_apply_cancel hB]

/-- B⁻¹ in place of A⁻¹ on the right: false in the scalar model at x = 1, c = 1/2, w = 1, 1 against 1/3. -/
theorem wrong_Meo_invA (x : 𝕜) (c : W) (hA : IsUnit (Aop P x c)) (w : V) :
    P.Meo c (Ring.inverse (Aop P x c) w) = Ring.inverse (Bop P x c) (P.Meo c w) := by
  obtain ⟨u, rfl⟩ : ∃ u, w = Aop P x c u := ⟨_, (apply_inverse_cancel hA w).symm⟩
  have hcomm : P.Meo c (Aop P x c u) = Aop P x c (P.Meo c u) := by simp [Aop]
  rw [inverse_apply_cancel hA, hcomm, inverse_apply_cancel hA]

/-- A⁻¹ in place of B⁻¹ on the right: false in the scalar model at x = 1, c = 1/2, w = 1, 1/3 against 1. -/
theorem wrong_Meo_invB (x : 𝕜) (c : W) (hB : IsUnit (Bop P x c)) (w : V) :
    P.Meo c (Ring.inverse (Bop P x c) w) = Ring.inverse (Aop P x c) (P.Meo c w) := by
  obtain ⟨u, rfl⟩ : ∃ u, w = Bop P x c u := ⟨_, (apply_inverse_cancel hB w).symm⟩
  have hcomm : P.Meo c (Bop P x c u) = Bop P x c (P.Meo c u) := by simp [Bop]
  rw [inverse_apply_cancel hB, hcomm, inverse_apply_cancel hB]

/-- 2Λ_u in place of Λ_u: false in the scalar model at x = 1, p = 0, c = 1/2, h = (1, 0, 0, 0), 1/3 against 2/3. -/
theorem wrong_ell_jac (x : 𝕜) (p : V) (c : W) (hx : x ≠ 0) (hA : IsUnit (Aop P x c)) (hB : IsUnit (Bop P x c))
    (h : V × V × W × W) :
    ell P x p c (jac P x p c h) = (2 : 𝕜) • lamU P x c (ell P x p c h) ∧ (jac P x p c h).2.2.1 = (-x⁻¹) • h.2.2.1 := by
  refine ⟨?_, by simp [jac_apply]⟩
  simp [ell, jac_apply, lamU, Kop, invA_C P x c hx hA, invB_C P x c hx hB]
  module

/-- Y_u(a) in place of Y_u(Λ_u a): false in the scalar model at x = 1, p = 0, c = 1/2, a = 1, where Λ_u = 1/3. -/
theorem wrong_jac_right (x : 𝕜) (p : V) (c : W) (hx : x ≠ 0) (hA : IsUnit (Aop P x c)) (hB : IsUnit (Bop P x c)) :
    (∀ a, jac P x p c (Yu P x c a) = Yu P x c a) ∧
    (∀ β, jac P x p c (Yb P x p c β) = (-x⁻¹) • Yb P x p c β) ∧
    (∀ ν κ, jac P x p c (ν, -ν, 0, κ) = 0) := by
  refine ⟨fun a => ?_, fun β => ?_, fun ν κ => by simp [jac_apply]⟩
  · refine Prod.ext ?_ (Prod.ext ?_ (Prod.ext (by simp [Yu, jac_apply]) (by simp [Yu, jac_apply])))
    · simp [Yu, jac_apply, lamU, Meo_invA P x c hA, Meo_invB P x c hB, invA_C P x c hx hA, invB_C P x c hx hB]
      module
    · simp [Yu, jac_apply, lamU, Meo_invA P x c hA, Meo_invB P x c hB, invA_C P x c hx hA, invB_C P x c hx hB]
      module
  · refine Prod.ext ?_ (Prod.ext ?_ (Prod.ext (by simp [Yb, jac_apply]) (by simp [Yb, jac_apply])))
    · simp [Yb, jac_apply, Kop, invA_C P x c hx hA]
      match_scalars <;> field_simp <;> ring
    · simp [Yb, jac_apply, Kop, invB_C P x c hx hB]
      match_scalars <;> field_simp <;> ring

end Eigen


section Kernel

variable {𝕜 : Type*} [RCLike 𝕜]
variable {V W : Type*} [NormedAddCommGroup V] [NormedSpace 𝕜 V] [NormedAddCommGroup W] [NormedSpace 𝕜 W]
variable (P : Products 𝕜 V W)


/-- Without [c ·] injective: false in the scalar model at x = 1, c = 0, where Λ_u = 0. -/
theorem wrong_lamU_injective (x : 𝕜) (c : W) (hx : x ≠ 0) (hA : IsUnit (Aop P x c)) (hB : IsUnit (Bop P x c))
    (hC : True) : Function.Injective (lamU P x c) := by
  refine (injective_iff_map_eq_zero (lamU P x c)).2 fun a ha => ?_
  set w := P.Meo c a with hw
  set z := Ring.inverse (Bop P x c) w with hz
  have hBz : Bop P x c z = w := apply_inverse_cancel hB w
  have hAz : Ring.inverse (Aop P x c) w = z := by simpa [lamU, sub_eq_zero] using ha
  have hAz' : Aop P x c z = w := by rw [← hAz, apply_inverse_cancel hA]
  have hCz : P.Meo c z = 0 := by
    have h2 : Aop P x c z - Bop P x c z = (-(2 * x)) • P.Meo c z := by
      simp [Aop, Bop]
      module
    rw [hAz', hBz, sub_self] at h2
    exact (smul_eq_zero.1 h2.symm).resolve_left (by simp [hx])
  have hz0 : z = 0 := hC (by rw [hCz, map_zero])
  have hw0 : w = 0 := by rw [← hBz, hz0, map_zero]
  exact hC (by rw [map_zero]; exact hw0)

/-- δv = 0 in place of δu = 0: false in the scalar model at x = 1, p = 0, c = 1/2, h = (1, −1, 0, 0). -/
theorem wrong_jac_eq_zero_iff (x : 𝕜) (p : V) (c : W) (hx : x ≠ 0) (hA : IsUnit (Aop P x c)) (hB : IsUnit (Bop P x c))
    (hC : Function.Injective (P.Meo c)) (h : V × V × W × W) :
    jac P x p c h = 0 ↔ h.1 - h.2.1 = 0 ∧ h.2.2.1 = 0 := by
  constructor
  · intro h0
    have hb : h.2.2.1 = 0 := by
      have := congrArg (fun Y : V × V × W × W => Y.2.2.1) h0
      simpa [jac_apply, hx] using this
    have hl := (ell_jac P x p c hx hA hB h).1
    rw [h0] at hl
    have hl0 : ell P x p c h = 0 :=
      lamU_injective P x c hx hA hB hC (by rw [← hl, map_zero]; simp [ell])
    have h3 : x • (h.1 + h.2.1) = 0 := by
      simpa only [ell, hb, map_zero, smul_zero, add_zero] using hl0
    exact ⟨(smul_eq_zero.1 h3).resolve_left hx, hb⟩
  · rintro ⟨hu, hb⟩
    simp [jac_apply, hu, hb]

/-- h = 0 in place of 𝒥h = 0: false in the scalar model at x = 1, p = 0, c = 1/2, h = (1, −1, 0, 0). -/
theorem wrong_jac_sq_eq_zero (x : 𝕜) (p : V) (c : W) (hx : x ≠ 0) (hA : IsUnit (Aop P x c)) (hB : IsUnit (Bop P x c))
    (hC : Function.Injective (P.Meo c)) (h : V × V × W × W) (hh : jac P x p c (jac P x p c h) = 0) :
    h = 0 := by
  obtain ⟨hu, hb⟩ := (jac_eq_zero_iff P x p c hx hA hB hC _).1 hh
  have hb' : h.2.2.1 = 0 := by simpa [jac_apply, hx] using hb
  have e : (jac P x p c h).1 + (jac P x p c h).2.1 = lamU P x c (h.1 + h.2.1) := by
    simp [jac_apply, hb', lamU]
    module
  rw [e] at hu
  exact (jac_eq_zero_iff P x p c hx hA hB hC h).2
    ⟨lamU_injective P x c hx hA hB hC (hu.trans (map_zero _).symm), hb'⟩

end Kernel


section Eigenbasis

variable {𝕜 : Type*} [RCLike 𝕜]
variable {V W : Type*} [NormedAddCommGroup V] [NormedSpace 𝕜 V] [NormedAddCommGroup W] [NormedSpace 𝕜 W]
variable (P : Products 𝕜 V W)


/-- dᵢ in place of dᵢ⁻¹: false for T = 2 on ℂ, e = 1, d = 2, 1/2 against 2. -/
theorem wrong_isUnit_of_eigenbasis [FiniteDimensional 𝕜 V] {ι : Type*} [Fintype ι] (e : Module.Basis ι 𝕜 V)
    (T : V →L[𝕜] V) (d : ι → 𝕜) (hT : ∀ i, T (e i) = d i • e i) (hd : ∀ i, d i ≠ 0) :
    IsUnit T ∧ ∀ i, Ring.inverse T (e i) = d i • e i := by
  let S : V →L[𝕜] V := LinearMap.toContinuousLinearMap (e.constr 𝕜 fun i => (d i)⁻¹ • e i)
  have hS : ∀ i, S (e i) = (d i)⁻¹ • e i := fun i => e.constr_basis 𝕜 (fun i => (d i)⁻¹ • e i) i
  have hTS : T * S = 1 := by
    apply ContinuousLinearMap.coe_injective
    refine e.ext fun i => ?_
    simp [hS, hT, smul_smul, hd i]
  have hST : S * T = 1 := by
    apply ContinuousLinearMap.coe_injective
    refine e.ext fun i => ?_
    simp [hS, hT, smul_smul, hd i]
  let u : (V →L[𝕜] V)ˣ := ⟨T, S, hTS, hST⟩
  have hinv : Ring.inverse T = S := by
    rw [show T = (u : V →L[𝕜] V) from rfl, Ring.inverse_unit]
    rfl
  exact ⟨⟨u, rfl⟩, fun i => by rw [hinv, hS]⟩

/-- λ_u(2γᵢ) in place of λ_u(γᵢ): false in the scalar model at x = 1, c = γ = 1/2, e = 1, 1/3 against lam 1 1 = 0
(division by zero is 0 in Lean). -/
theorem wrong_lamU_of_eigenbasis [FiniteDimensional 𝕜 V] {ι : Type*} [Fintype ι] (e : Module.Basis ι 𝕜 V) (x : 𝕜)
    (c : W) (γ : ι → 𝕜) (hC : ∀ i, P.Meo c (e i) = γ i • e i) (hx : x ≠ 0) (hγ : ∀ i, x ^ 2 ≠ γ i ^ 2) :
    IsUnit (Aop P x c) ∧ IsUnit (Bop P x c) ∧ ∀ i, lamU P x c (e i) = lam x (2 * γ i) • e i := by
  have h1 : ∀ i, x - γ i ≠ 0 := fun i h => hγ i (by rw [sub_eq_zero.1 h])
  have h2 : ∀ i, x + γ i ≠ 0 := fun i h => hγ i (by rw [eq_neg_of_add_eq_zero_left h]; ring)
  have hAe : ∀ i, Aop P x c (e i) = (x * (x - γ i)) • e i := fun i => by
    simp [Aop, hC, smul_smul]
    module
  have hBe : ∀ i, Bop P x c (e i) = (x * (x + γ i)) • e i := fun i => by
    simp [Bop, hC, smul_smul]
    module
  obtain ⟨hA, hAi⟩ := isUnit_of_eigenbasis e _ _ hAe fun i => mul_ne_zero hx (h1 i)
  obtain ⟨hB, hBi⟩ := isUnit_of_eigenbasis e _ _ hBe fun i => mul_ne_zero hx (h2 i)
  refine ⟨hA, hB, fun i => ?_⟩
  have hl : lamU P x c (e i) = (1 / 2 : 𝕜) • (Ring.inverse (Aop P x c) (P.Meo c (e i))
      - Ring.inverse (Bop P x c) (P.Meo c (e i))) := rfl
  have := h1 i
  have := h2 i
  have : x ^ 2 - γ i ^ 2 ≠ 0 := sub_ne_zero.2 (hγ i)
  rw [hl, hC, map_smul, map_smul, hAi, hBi]
  unfold lam
  match_scalars
  field_simp
  ring

/-- X + λ_u in place of X − λ_u: false in the scalar model at x = 1, p = 0, c = γ = 1/2, e = 1, where λ_u = 1/3. -/
theorem wrong_charpoly_jac_of_eigenbasis [FiniteDimensional 𝕜 V] [FiniteDimensional 𝕜 W] {ι : Type*} [Fintype ι]
    [DecidableEq ι] (e : Module.Basis ι 𝕜 V) (x : 𝕜) (p : V) (c : W) (γ : ι → 𝕜)
    (hC : ∀ i, P.Meo c (e i) = γ i • e i) (hx : x ≠ 0) (hγ : ∀ i, x ^ 2 ≠ γ i ^ 2) :
    (jac P x p c : (V × V × W × W) →ₗ[𝕜] (V × V × W × W)).charpoly =
      (∏ i, (X + C (lam x (γ i)))) * (X - C (-x⁻¹)) ^ Module.finrank 𝕜 W *
        X ^ (Module.finrank 𝕜 V + Module.finrank 𝕜 W) := by
  rw [charpoly_jac, charpoly_of_eigenbasis e _ (fun i => lam x (γ i))
    (fun i => (lamU_of_eigenbasis P e x c γ hC hx hγ).2.2 i)]

/-- dim W values λ_u in place of dim V: false in the harmonic model at M = 1, x = 1, p = 0, c = 1/2 (constant), γ = 1/2,
degree 10 against 11. -/
theorem wrong_charpoly_jac_const [FiniteDimensional 𝕜 V] [FiniteDimensional 𝕜 W] (x : 𝕜) (p : V) (c : W) (γ : 𝕜)
    (hC : ∀ v, P.Meo c v = γ • v) (hx : x ≠ 0) (hγ : x ^ 2 ≠ γ ^ 2) :
    (jac P x p c : (V × V × W × W) →ₗ[𝕜] (V × V × W × W)).charpoly =
      (X - C (lam x γ)) ^ Module.finrank 𝕜 W * (X - C (-x⁻¹)) ^ Module.finrank 𝕜 W *
        X ^ (Module.finrank 𝕜 V + Module.finrank 𝕜 W) := by
  classical
  rw [charpoly_jac_of_eigenbasis P (Module.finBasis 𝕜 V) x p c (fun _ => γ) (fun i => hC _) hx (fun _ => hγ),
    Finset.prod_const, Finset.card_univ, Fintype.card_fin]

end Eigenbasis


section Harmonic

open Matrix


/-- 1 in place of 0: false for every M, 1 is odd. -/
theorem wrong_zero_mem_Ev (M : ℕ) : (1 : ℤ) ∈ Ev M := by
  simp only [Ev, Finset.mem_filter, Finset.mem_Icc]
  exact ⟨⟨by omega, by omega⟩, ⟨0, rfl⟩⟩

/-- μ + ν in place of μ − ν: false for S = {0}, T = U = {1}, a = b = 1, 1 against a₂ = 0. -/
theorem wrong_prodL_apply (S T U : Finset ℤ) (a : EuclideanSpace ℂ S) (b : EuclideanSpace ℂ T) (μ : U) :
    prodL S T U a b μ = ∑ ν : T, ext0 S a (μ + ν) * b ν := by
  simp [prodL, bil, cmatL, Matrix.mulVec, dotProduct]

/-- 1 in place of w: false for every M at w = 0. -/
theorem wrong_harm_one (M : ℕ) (w : EuclideanSpace ℂ (Ev M)) : (harm M).Mee (harm M).one w = (harm M).one := by
  ext μ
  change prodL _ _ _ _ _ μ = _
  rw [prodL_apply]
  have h : ∀ ν : Ev M, ext0 (Ev M) (harm M).one ((μ : ℤ) - ν) = if ν = μ then 1 else 0 := fun ν => by
    simp only [ext0, harm]
    split_ifs with h1 h2 h2
    · subst h2
      simp
    · have h4 : (μ : ℤ) - ν ≠ 0 := fun h => h2 (Subtype.ext (sub_eq_zero.1 h).symm)
      simp [h4]
    · exact absurd (by simpa [h2] using zero_mem_Ev M) h1
    · rfl
  simp [h]

/-- Without c real: false at M = 1, c = i (constant), where the matrix is i·1. -/
theorem wrong_cmat_herm (M : ℕ) (c : EuclideanSpace ℂ (Ev M)) (hc : True) :
    (cmatL (Ev M) (Od M) (Od M) c).IsHermitian := by
  ext μ ν
  simp only [Matrix.conjTranspose_apply, cmatL, LinearMap.coe_mk, AddHom.coe_mk, Matrix.of_apply]
  rw [← hc, neg_sub]

/-- −γⱼ in place of γⱼ: false at M = 1, c = 1 (constant), where every γⱼ is 1. -/
theorem wrong_harm_eig (M : ℕ) (c : EuclideanSpace ℂ (Ev M)) (hc : IsReal (Ev M) c) (j : Od M) :
    (harm M).Meo c ((cmat_herm M c hc).eigenvectorBasis j) =
      (-((cmat_herm M c hc).eigenvalues j : ℂ)) • (cmat_herm M c hc).eigenvectorBasis j := by
  have h := (cmat_herm M c hc).mulVec_eigenvectorBasis j
  ext μ
  have h2 := congrFun h μ
  change prodL _ _ _ _ _ μ = _
  rw [prodL_apply]
  simp only [Matrix.mulVec, dotProduct, cmatL, LinearMap.coe_mk, AddHom.coe_mk, Matrix.of_apply,
    Pi.smul_apply] at h2
  refine h2.trans ?_
  simp [Complex.real_smul]
  congr 1

/-- One dᵢ ≠ 0 in place of all: false for T = diag(1, 0) on ℂ², e the standard basis, d = (1, 0). -/
theorem wrong_injective_of_eigenbasis {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [FiniteDimensional ℂ V]
    {ι : Type*} [Fintype ι] (e : Module.Basis ι ℂ V) (T : V →L[ℂ] V) (d : ι → ℂ) (hT : ∀ i, T (e i) = d i • e i)
    (hd : ∃ i, d i ≠ 0) : Function.Injective T := by
  have hU := (isUnit_of_eigenbasis e T d hT hd).1
  intro a b hab
  rw [← inverse_apply_cancel hU a, hab, inverse_apply_cancel hU b]

/-- One λ_b per odd harmonic: false at M = 1, x = 1, p = 0, c = 1/2 (constant), degree 10 against 9. -/
theorem wrong_lemmaB2M (M : ℕ) (x : ℂ) (p : EuclideanSpace ℂ (Od M)) (c : EuclideanSpace ℂ (Ev M))
    (hc : IsReal (Ev M) c) (hx : x ≠ 0) (hγ : ∀ i, x ^ 2 ≠ ((cmat_herm M c hc).eigenvalues i : ℂ) ^ 2) :
    HasFDerivAt (F1 (harm M) x) (jac (harm M) x p c) (p, -p, (harm M).one, c) ∧
      (jac (harm M) x p c : (Vo M × Vo M × We M × We M) →ₗ[ℂ] (Vo M × Vo M × We M × We M)).charpoly =
        (∏ i, (X - C (lam x ((cmat_herm M c hc).eigenvalues i : ℂ)))) * (X - C (-x⁻¹)) ^ (Od M).card *
          X ^ ((Od M).card + (Ev M).card) := by
  have hC : ∀ i, (harm M).Meo c ((cmat_herm M c hc).eigenvectorBasis.toBasis i) =
      ((cmat_herm M c hc).eigenvalues i : ℂ) • (cmat_herm M c hc).eigenvectorBasis.toBasis i := fun i => by
    simpa using harm_eig M c hc i
  obtain ⟨hA, hB, -⟩ := lamU_of_eigenbasis (harm M) _ x c _ hC hx hγ
  refine ⟨hasFDerivAt_F1 _ x p c (harm_one M) hA hB, ?_⟩
  rw [charpoly_jac_of_eigenbasis (harm M) _ x p c _ hC hx hγ]
  simp [finrank_euclideanSpace]

/-- One γᵢ ≠ 0 in place of all: false at M = 1, x = 1, p = 0, c = 1 + 2 cos 2θ (γ = 0, 2), h = (v, v, 0, 0) with v =
e^{−iθ} − e^{iθ}, where 𝒥h = 0 and δu = 2v. -/
theorem wrong_lemmaB2M_kernel (M : ℕ) (x : ℂ) (p : EuclideanSpace ℂ (Od M)) (c : EuclideanSpace ℂ (Ev M))
    (hc : IsReal (Ev M) c) (hx : x ≠ 0) (hγ : ∀ i, x ^ 2 ≠ ((cmat_herm M c hc).eigenvalues i : ℂ) ^ 2)
    (hγ0 : ∃ i, (cmat_herm M c hc).eigenvalues i ≠ 0) :
    (∀ h, jac (harm M) x p c h = 0 ↔ h.1 + h.2.1 = 0 ∧ h.2.2.1 = 0) ∧
      ∀ h, jac (harm M) x p c (jac (harm M) x p c h) = 0 → jac (harm M) x p c h = 0 := by
  have hC : ∀ i, (harm M).Meo c ((cmat_herm M c hc).eigenvectorBasis.toBasis i) =
      ((cmat_herm M c hc).eigenvalues i : ℂ) • (cmat_herm M c hc).eigenvectorBasis.toBasis i := fun i => by
    simpa using harm_eig M c hc i
  obtain ⟨hA, hB, -⟩ := lamU_of_eigenbasis (harm M) _ x c _ hC hx hγ
  have hI := injective_of_eigenbasis _ _ _ hC fun i => by exact_mod_cast hγ0 i
  exact ⟨jac_eq_zero_iff (harm M) x p c hx hA hB hI, jac_sq_eq_zero (harm M) x p c hx hA hB hI⟩

/-- 3 in place of 4: Od 3 = {−3, −1, 1, 3}. -/
theorem wrong_card_Od_3 : (Od 3).card = 3 := by decide

/-- 4 in place of 5: Ev 3 = {−4, −2, 0, 2, 4}. -/
theorem wrong_card_Ev_3 : (Ev 3).card = 4 := by decide

end Harmonic


section Controls


/-- 1 in place of 2: Od 1 = {−1, 1}. -/
theorem wrong_card_Od_1 : (Od 1).card = 1 := by decide

/-- 2 in place of 3: Ev 1 = {−2, 0, 2}. -/
theorem wrong_card_Ev_1 : (Ev 1).card = 2 := by decide

/-- Od in place of Ev: false at every M, k = 0. -/
theorem wrong_mem_Ev_neg (M : ℕ) (k : ℤ) : -k ∈ Ev M ↔ k ∈ Od M := by
  simp only [Ev, Finset.mem_filter, Finset.mem_Icc, even_neg]
  constructor <;> rintro ⟨⟨h1, h2⟩, h3⟩ <;> exact ⟨⟨by omega, by omega⟩, h3⟩

end Controls


end

end DSS.FastEigenvaluesM
