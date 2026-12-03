import DSS

/-!
#1135: 21 mutated statements under the proof scripts of the true ones in `DSS/FastEigenvaluesMRealKer.lean` (the eigen-
equations, the kernel, the eigenbasis and the helpers of the controls; the controls are not copied; FORMAL.md row 11).
This file must NOT compile. From `lean/`:

    lake env lean review/MustFail1135zu.lean      -- exit 1, with 22 errors (a script can fail at several steps)

It shows that those proof scripts do not close a false goal. Each mutated statement is false at the point its
docstring names, where `check_b2ker.py` (part 5) evaluates it. Made by the scratch script `mkmustfail1135zt.py`, which
copies each true theorem and changes only its statement.
-/

namespace DSS.FastEigenvaluesM

open Polynomial

noncomputable section

/-- x ≠ 1 in place of x ≠ 0: false at M = 1, x = 0, c = 1 (γ = 1), where A = x² − x[c ·] = 0. -/
theorem wrong_AB_units (M : ℕ) (x : ℂ) (c : We M) (hc : IsReal (Ev M) c) (hx : x ≠ 1)
    (hγ : ∀ i, x ^ 2 ≠ ((cmat_herm M c hc).eigenvalues i : ℂ) ^ 2) :
    IsUnit (Aop (harm M) x c) ∧ IsUnit (Bop (harm M) x c) := by
  have hC : ∀ i, (harm M).Meo c ((cmat_herm M c hc).eigenvectorBasis.toBasis i) =
      ((cmat_herm M c hc).eigenvalues i : ℂ) • (cmat_herm M c hc).eigenvectorBasis.toBasis i := fun i => by
    simpa using harm_eig M c hc i
  obtain ⟨hA, hB, -⟩ := lamU_of_eigenbasis (harm M) _ x c _ hC hx hγ
  exact ⟨hA, hB⟩

/-- λ_u at 2x in place of x: false at M = 1, x = 2, c = 1, d = 1, a = 2 cos θ, where Λ_u a = a/6 and λ_u(4, 1) = 1/60.
-/
theorem wrong_lamU_eig (M : ℕ) (x : ℂ) (c : We M) (hA : IsUnit (Aop (harm M) x c)) (hB : IsUnit (Bop (harm M) x c))
    (hx : x ≠ 0) (d : ℂ) (hd : x ^ 2 ≠ d ^ 2) (a : Vo M) (ha : (harm M).Meo c a = d • a) :
    lamU (harm M) x c a = lam (2 * x) d • a := by
  have h1 : x - d ≠ 0 := fun h => hd (by rw [sub_eq_zero.1 h])
  have h2 : x + d ≠ 0 := fun h => hd (by rw [eq_neg_of_add_eq_zero_left h]; ring)
  have hAe : Aop (harm M) x c a = (x * (x - d)) • a := by
    simp [Aop, ha, smul_smul]
    module
  have hBe : Bop (harm M) x c a = (x * (x + d)) • a := by
    simp [Bop, ha, smul_smul]
    module
  have hAi : Ring.inverse (Aop (harm M) x c) a = (x * (x - d))⁻¹ • a := by
    have := inverse_apply_cancel hA ((x * (x - d))⁻¹ • a)
    rwa [map_smul, hAe, smul_smul, inv_mul_cancel₀ (mul_ne_zero hx h1), one_smul] at this
  have hBi : Ring.inverse (Bop (harm M) x c) a = (x * (x + d))⁻¹ • a := by
    have := inverse_apply_cancel hB ((x * (x + d))⁻¹ • a)
    rwa [map_smul, hBe, smul_smul, inv_mul_cancel₀ (mul_ne_zero hx h2), one_smul] at this
  have hl : lamU (harm M) x c a = (1 / 2 : ℂ) • (Ring.inverse (Aop (harm M) x c) ((harm M).Meo c a)
      - Ring.inverse (Bop (harm M) x c) ((harm M).Meo c a)) := rfl
  have : x ^ 2 - d ^ 2 ≠ 0 := sub_ne_zero.2 hd
  rw [hl, ha, map_smul, map_smul, hAi, hBi]
  unfold lam
  match_scalars
  field_simp
  ring

/-- X + γᵢ in place of X − γᵢ: false at M = 1, c = 1, (X − 1)² against (X + 1)². -/
theorem wrong_charpoly_CR (M : ℕ) (c : We M) (hc : IsReal (Ev M) c) :
    (CR M c hc).charpoly = ∏ i, (X + C ((cmat_herm M c hc).eigenvalues i)) := by
  classical
  rw [charpoly_of_eigenbasis ((CR_sym M c hc).eigenvectorBasis (finrank_VR M)).toBasis (CR M c hc)
    (fun j => (CR_sym M c hc).eigenvalues (finrank_VR M) j) fun j => by
      simpa using (CR_sym M c hc).apply_eigenvectorBasis (finrank_VR M) j]
  exact eig_real M c hc

/-- without a ≠ 0: false at M = 1, c = 1, a = 0, d = 5, where every γᵢ is 1. -/
theorem wrong_eig_of_vec (M : ℕ) (c : We M) (hc : IsReal (Ev M) c) (a : VR M) (ha : a = a) (d : ℝ)
    (h : CR M c hc a = d • a) : ∃ i, d = (cmat_herm M c hc).eigenvalues i := by
  have hE : Module.End.HasEigenvalue (CR M c hc) d :=
    Module.End.hasEigenvalue_of_hasEigenvector (Module.End.hasEigenvector_iff.2 ⟨Module.End.mem_eigenspace_iff.2 h, ha⟩)
  rw [Module.End.hasEigenvalue_iff_isRoot_charpoly, charpoly_CR] at hE
  simpa [Polynomial.IsRoot, Polynomial.eval_prod, Finset.prod_eq_zero_iff, sub_eq_zero] using hE

/-- iδc in place of δc: false at M = 1, Y = (0, 0, 0, 1). -/
theorem wrong_comp_mem (M : ℕ) (Y : realY M) : (Y : Ys M).1 ∈ VR M ∧ (Y : Ys M).2.1 ∈ VR M ∧
    (Y : Ys M).2.2.1 ∈ WR M ∧ Complex.I • (Y : Ys M).2.2.2 ∈ WR M := by
  have h := Y.2
  rw [mem_fixSub, conjY_apply] at h
  simp only [Prod.ext_iff] at h
  exact ⟨h.1, h.2.1, h.2.2.1, h.2.2.2⟩

/-- x and d exchanged on the right: false at x = 2, d = 1, 1/6 against −4/3. -/
theorem wrong_lam_ofReal (x d : ℝ) : lam (x : ℂ) (d : ℂ) = ((lam d x : ℝ) : ℂ) := by
  simp [lam]

/-- λ_u(d) + 1 in place of λ_u(d): false at M = 1, x = 2, p = 0, c = 1, a = 2 cos θ, d = 1, where 𝒥Y_u(a) = Y_u(a)/6 ≠
0. -/
theorem wrong_Yu_eig (M : ℕ) (x : ℝ) (p : Vo M) (c : We M) (hc : IsReal (Ev M) c) (hx : x ≠ 0)
    (hγ : ∀ i, x ^ 2 ≠ (cmat_herm M c hc).eigenvalues i ^ 2) (a : VR M) (d : ℝ) (h : CR M c hc a = d • a) :
    jac (harm M) (x : ℂ) p c (Yu (harm M) (x : ℂ) c a) = (lam x d + 1) • Yu (harm M) (x : ℂ) c a := by
  obtain ⟨hA, hB⟩ := AB_units M x c hc (by exact_mod_cast hx) fun i => by exact_mod_cast hγ i
  by_cases ha : a = 0
  · subst ha
    simp [show Yu (harm M) (x : ℂ) c 0 = 0 from (YuL M x c).map_zero]
  obtain ⟨i, rfl⟩ := eig_of_vec M c hc a ha d h
  have hC : (harm M).Meo c a = ((cmat_herm M c hc).eigenvalues i : ℂ) • (a : Vo M) := by
    have := congrArg Subtype.val h
    rw [CR_apply] at this
    rw [this, Submodule.coe_smul, Complex.coe_smul]
  rw [(jac_right (harm M) (x : ℂ) p c (by exact_mod_cast hx) hA hB).1,
    lamU_eig M x c hA hB (by exact_mod_cast hx) _ (by exact_mod_cast hγ i) _ hC,
    show Yu (harm M) (x : ℂ) c (lam (x : ℂ) ((cmat_herm M c hc).eigenvalues i : ℂ) • (a : Vo M)) =
      lam (x : ℂ) ((cmat_herm M c hc).eigenvalues i : ℂ) • Yu (harm M) (x : ℂ) c a from (YuL M x c).map_smul _ _,
    lam_ofReal, Complex.coe_smul]

/-- +1/x in place of −1/x: false at M = 1, x = 2, p = 0, c = 1, β = 1, where 𝒥Y_b(β) has δb = −1/2. -/
theorem wrong_Yb_eig (M : ℕ) (x : ℝ) (p : Vo M) (c : We M) (hc : IsReal (Ev M) c) (hx : x ≠ 0)
    (hγ : ∀ i, x ^ 2 ≠ (cmat_herm M c hc).eigenvalues i ^ 2) (β : We M) :
    jac (harm M) (x : ℂ) p c (Yb (harm M) (x : ℂ) p c β) = (x⁻¹) • Yb (harm M) (x : ℂ) p c β := by
  obtain ⟨hA, hB⟩ := AB_units M x c hc (by exact_mod_cast hx) fun i => by exact_mod_cast hγ i
  rw [(jac_right (harm M) (x : ℂ) p c (by exact_mod_cast hx) hA hB).2.1, ← Complex.coe_smul]
  push_cast
  rfl

/-- −x in place of x: false at M = 1, x = 1, c = 1, a = 2 cos θ, where δp = 2 cos θ against 0. -/
theorem wrong_Psi_u (M : ℕ) (x : ℝ) (p : Vo M) (c : We M) (hp : IsReal (Od M) p) (hc : IsReal (Ev M) c) (a : VR M) :
    (Psi M x p c hp hc ((a, 0), 0) : Ys M) = Yu (harm M) (-x : ℂ) c a := by
  simp [Psi, PsiL_apply, show Yb (harm M) (x : ℂ) p c 0 = 0 from (YbL M x p c).map_zero]

/-- −x in place of x: false at M = 1, x = 1, c = 1, p = 2 cos θ, β = 1, where δp = −2 cos θ against 2 cos θ. -/
theorem wrong_Psi_b (M : ℕ) (x : ℝ) (p : Vo M) (c : We M) (hp : IsReal (Od M) p) (hc : IsReal (Ev M) c) (β : WR M) :
    (Psi M x p c hp hc ((0, β), 0) : Ys M) = Yb (harm M) (-x : ℂ) p c β := by
  simp [Psi, PsiL_apply, show Yu (harm M) (x : ℂ) c 0 = 0 from (YuL M x c).map_zero]

/-- ν in place of −ν: false at M = 1, ν = 2 cos θ, κ = 0. -/
theorem wrong_Psi_k (M : ℕ) (x : ℝ) (p : Vo M) (c : We M) (hp : IsReal (Od M) p) (hc : IsReal (Ev M) c) (ν : VR M)
    (κ : WR M) : (Psi M x p c hp hc (0, (ν, κ)) : Ys M) = ((ν : Vo M), (ν : Vo M), 0, (κ : We M)) := by
  simp [Psi, PsiL_apply, show Yu (harm M) (x : ℂ) c 0 = 0 from (YuL M x c).map_zero,
    show Yb (harm M) (x : ℂ) p c 0 = 0 from (YbL M x p c).map_zero]

/-- one more: false at every M, 10 against 11 at M = 1. -/
theorem wrong_finrank_dom (M : ℕ) :
    Module.finrank ℝ ((VR M × WR M) × (VR M × WR M)) = 2 * ((Od M).card + (Ev M).card) + 1 := by
  rw [Module.finrank_prod, Module.finrank_prod, finrank_VR, finrank_WR]
  ring

/-- the directions Y_u, Y_b in place of the kernel's: false at M = 1, x = 2, p = 0, c = 1, where Y_b(1) is in the image
and 𝒥Y_b(1) = −Y_b(1)/2 ≠ 0. -/
theorem wrong_ker_jacR (M : ℕ) (x : ℝ) (p : Vo M) (c : We M) (hp : IsReal (Od M) p) (hc : IsReal (Ev M) c)
    (hx : x ≠ 0) (hγ : ∀ i, x ^ 2 ≠ (cmat_herm M c hc).eigenvalues i ^ 2)
    (hγ0 : ∀ i, (cmat_herm M c hc).eigenvalues i ≠ 0) :
    LinearMap.ker (jacR M x p c hp hc : realY M →ₗ[ℝ] realY M) =
      LinearMap.range ((Psi M x p c hp hc).comp (LinearMap.inl ℝ _ _)) := by
  have hK := (kernel_real M x p c hp hc hx hγ hγ0).1
  ext Y
  rw [LinearMap.mem_ker, ContinuousLinearMap.coe_coe, LinearMap.mem_range, hK]
  constructor
  · rintro ⟨h1, h3⟩
    obtain ⟨hv, -, -, hk⟩ := comp_mem M Y
    refine ⟨(⟨_, hv⟩, ⟨_, hk⟩), Subtype.ext ?_⟩
    rw [LinearMap.comp_apply, LinearMap.inr_apply, Psi_k]
    refine Prod.ext rfl (Prod.ext ?_ (Prod.ext h3.symm rfl))
    exact (neg_eq_of_add_eq_zero_right h1)
  · rintro ⟨⟨ν, κ⟩, rfl⟩
    rw [LinearMap.comp_apply, LinearMap.inr_apply, Psi_k]
    simp

/-- one more: false at M = 1, x = 2, p = 0, c = 1, where the real kernel has dimension 5 against 6. -/
theorem wrong_finrank_ker (M : ℕ) (x : ℝ) (p : Vo M) (c : We M) (hp : IsReal (Od M) p) (hc : IsReal (Ev M) c)
    (hx : x ≠ 0) (hγ : ∀ i, x ^ 2 ≠ (cmat_herm M c hc).eigenvalues i ^ 2)
    (hγ0 : ∀ i, (cmat_herm M c hc).eigenvalues i ≠ 0) :
    Module.finrank ℝ (LinearMap.ker (jacR M x p c hp hc : realY M →ₗ[ℝ] realY M)) = (Od M).card + (Ev M).card + 1 := by
  rw [ker_jacR M x p c hp hc hx hγ hγ0, LinearMap.finrank_range_of_inj
    (f := (Psi M x p c hp hc).comp (LinearMap.inr ℝ _ _))
    (by rw [LinearMap.coe_comp]; exact (Psi_inj M x p c hp hc hγ0).comp LinearMap.inr_injective),
    Module.finrank_prod, finrank_VR, finrank_WR]

/-- one γᵢ ≠ 0 in place of every γᵢ: false at M = 1, x = 1, p = 0, c = 1 + 2 cos 2θ (γ = 0, 2), where λ_u(0) = 0 makes 0
a root of multiplicity 6 against 5. -/
theorem wrong_rootMult_zero (M : ℕ) (x : ℝ) (p : Vo M) (c : We M) (hp : IsReal (Od M) p) (hc : IsReal (Ev M) c)
    (hx : x ≠ 0) (hγ : ∀ i, x ^ 2 ≠ (cmat_herm M c hc).eigenvalues i ^ 2)
    (hγ0 : ∃ i, (cmat_herm M c hc).eigenvalues i ≠ 0) :
    (jacR M x p c hp hc : realY M →ₗ[ℝ] realY M).charpoly.rootMultiplicity 0 = (Od M).card + (Ev M).card := by
  rw [(lemmaB2M_real M x p c hp hc hx hγ).2.1]
  have hl : ∀ i, lam x ((cmat_herm M c hc).eigenvalues i) ≠ 0 := fun i =>
    div_ne_zero (pow_ne_zero 2 (hγ0 i)) (mul_ne_zero hx (sub_ne_zero.2 (hγ i)))
  have hq : ¬ ((∏ i, (X - C (lam x ((cmat_herm M c hc).eigenvalues i)))) * (X - C (-x⁻¹)) ^ (Ev M).card).IsRoot 0 := by
    simp [Polynomial.IsRoot, Polynomial.eval_prod, Finset.prod_eq_zero_iff, hl, hx]
  have hq0 : (∏ i, (X - C (lam x ((cmat_herm M c hc).eigenvalues i)))) * (X - C (-x⁻¹)) ^ (Ev M).card ≠ 0 :=
    fun h => hq (by rw [h]; simp)
  rw [Polynomial.rootMultiplicity_mul (mul_ne_zero hq0 (pow_ne_zero _ Polynomial.X_ne_zero)),
    Polynomial.rootMultiplicity_eq_zero hq, zero_add]
  simpa using Polynomial.rootMultiplicity_X_sub_C_pow (0 : ℝ) ((Od M).card + (Ev M).card)

/-- +1/x in place of −1/x: false at M = 1, x = 2, p = 0, c = 1, β = 1, as for `Yb_eig`. -/
theorem wrong_dirs_real (M : ℕ) (x : ℝ) (p : Vo M) (c : We M) (hp : IsReal (Od M) p) (hc : IsReal (Ev M) c)
    (hx : x ≠ 0) (hγ : ∀ i, x ^ 2 ≠ (cmat_herm M c hc).eigenvalues i ^ 2) :
    (∀ (a : VR M) (d : ℝ), CR M c hc a = d • a → ∃ Y : realY M,
      (Y : Ys M).1 + (Y : Ys M).2.1 = (d : ℂ) • (a : Vo M) ∧ (Y : Ys M).1 - (Y : Ys M).2.1 = (x : ℂ) • (a : Vo M) ∧
        (Y : Ys M).2.2 = 0 ∧ jacR M x p c hp hc Y = lam x d • Y) ∧
    (∀ β : WR M, ∃ Y : realY M, (Y : Ys M) = Yb (harm M) (x : ℂ) p c β ∧ jacR M x p c hp hc Y = (x⁻¹) • Y) ∧
    ∀ Y : realY M, ell (harm M) (x : ℂ) p c Y ∈ VR M ∧
      ell (harm M) (x : ℂ) p c (jacR M x p c hp hc Y) = lamU (harm M) (x : ℂ) c (ell (harm M) (x : ℂ) p c Y) := by
  refine ⟨fun a d h => ⟨Psi M x p c hp hc ((a, 0), 0), ?_, ?_, ?_, ?_⟩, fun β => ⟨Psi M x p c hp hc ((0, β), 0),
    Psi_b M x p c hp hc β, ?_⟩, fun Y => ⟨?_, ?_⟩⟩
  · have hC : (harm M).Meo c a = (d : ℂ) • (a : Vo M) := by
      have := congrArg Subtype.val h
      rw [CR_apply] at this
      rw [this, Submodule.coe_smul, Complex.coe_smul]
    rw [Psi_u]
    simp only [Yu, hC]
    module
  · rw [Psi_u]
    simp only [Yu]
    module
  · rw [Psi_u]
    rfl
  · apply Subtype.ext
    rw [jacR_apply, Psi_u, Submodule.coe_smul, Psi_u]
    exact Yu_eig M x p c hc hx hγ a d h
  · apply Subtype.ext
    rw [jacR_apply, Psi_b, Submodule.coe_smul, Psi_b]
    exact Yb_eig M x p c hc hx hγ β
  · obtain ⟨h1, h2, h3, -⟩ := comp_mem M Y
    rw [mem_fixSub] at h1 h2 h3 ⊢
    simp only [ell, Kop, map_add, LinearMap.map_smulₛₗ, ContinuousLinearMap.comp_apply, ContinuousLinearMap.flip_apply,
      ← (harm_real M).meo, ← (harm_real M).mee, cj_c M c hc, cj_p M p hp, h1, h2, h3, Complex.conj_ofReal, map_ofNat]
  · obtain ⟨hA, hB⟩ := AB_units M x c hc (by exact_mod_cast hx) fun i => by exact_mod_cast hγ i
    rw [jacR_apply]
    exact (ell_jac (harm M) (x : ℂ) p c (by exact_mod_cast hx) hA hB Y).1

/-- +1/x in place of −1/x: false at M = 1, x = 2, p = 0, c = 1, where the eigenvalues of 𝒥 are 1/6, −1/2 and 0, so no
non-zero Y has 𝒥Y = Y/2. -/
theorem wrong_eigenbasis_real (M : ℕ) (x : ℝ) (p : Vo M) (c : We M) (hp : IsReal (Od M) p) (hc : IsReal (Ev M) c)
    (hx : x ≠ 0) (hγ : ∀ i, x ^ 2 ≠ (cmat_herm M c hc).eigenvalues i ^ 2)
    (hγ0 : ∀ i, (cmat_herm M c hc).eigenvalues i ≠ 0) :
    ∃ b : Module.Basis ((Fin (Od M).card ⊕ Fin (Ev M).card) ⊕ (Fin (Od M).card ⊕ Fin (Ev M).card)) ℝ (realY M),
      (∀ j, jacR M x p c hp hc (b (.inl (.inl j))) =
        lam x ((CR_sym M c hc).eigenvalues (finrank_VR M) j) • b (.inl (.inl j))) ∧
      (∀ k, jacR M x p c hp hc (b (.inl (.inr k))) = (x⁻¹) • b (.inl (.inr k))) ∧
      ∀ k, jacR M x p c hp hc (b (.inr k)) = 0 := by
  set eA := ((CR_sym M c hc).eigenvectorBasis (finrank_VR M)).toBasis
  set eW := Module.finBasisOfFinrankEq ℝ (WR M) (finrank_WR M)
  set eV := Module.finBasisOfFinrankEq ℝ (VR M) (finrank_VR M)
  have hdim : Module.finrank ℝ ((VR M × WR M) × (VR M × WR M)) = Module.finrank ℝ (realY M) := by
    rw [finrank_dom, (lemmaB2M_real M x p c hp hc hx hγ).2.2]
  let E := (Psi M x p c hp hc).linearEquivOfInjective (Psi_inj M x p c hp hc hγ0) hdim
  refine ⟨((eA.prod eW).prod (eV.prod eW)).map E, fun j => ?_, fun k => ?_, fun k => ?_⟩
  · have hj : CR M c hc (eA j) = (CR_sym M c hc).eigenvalues (finrank_VR M) j • eA j := by
      simpa [eA] using (CR_sym M c hc).apply_eigenvectorBasis (finrank_VR M) j
    apply Subtype.ext
    simp only [Module.Basis.map_apply, Module.Basis.prod_apply, Sum.elim_inl, Function.comp_apply,
      LinearMap.coe_inl, E, LinearMap.linearEquivOfInjective_apply]
    rw [jacR_apply, Submodule.coe_smul, show (((eA j, 0), 0) : (VR M × WR M) × (VR M × WR M)) = ((eA j, 0), 0) from rfl,
      Psi_u]
    exact Yu_eig M x p c hc hx hγ _ _ hj
  · apply Subtype.ext
    simp only [Module.Basis.map_apply, Module.Basis.prod_apply, Sum.elim_inl, Sum.elim_inr, Function.comp_apply,
      LinearMap.coe_inl, LinearMap.coe_inr, E, LinearMap.linearEquivOfInjective_apply]
    rw [jacR_apply, Submodule.coe_smul, Psi_b]
    exact Yb_eig M x p c hc hx hγ _
  · rw [(kernel_real M x p c hp hc hx hγ hγ0).1]
    have hv : ((((eA.prod eW).prod (eV.prod eW)).map E (.inr k) : realY M) : Ys M) =
        Psi M x p c hp hc (0, (((eV.prod eW) k).1, ((eV.prod eW) k).2)) := by
      simp only [Module.Basis.map_apply, Module.Basis.prod_apply, Sum.elim_inr, Function.comp_apply,
        LinearMap.coe_inr, E, LinearMap.linearEquivOfInjective_apply]
    rw [hv, Psi_k]
    simp

/-- {−1} in place of {−1, 1}: false, since 1 is odd and |1| ≤ 1. -/
theorem wrong_univ_Od1 : (Finset.univ : Finset (Od 1)) = {⟨-1, by decide⟩} := by decide

/-- c₋₂ in place of c₂ in the harmonic 1: false at c = e^{2iθ}, a = e^{−iθ}, 1 against 0. -/
theorem wrong_meo1 (c : We 1) (a : Vo 1) :
    (harm 1).Meo c a ⟨1, by decide⟩ = ext0 (Ev 1) c (-2) * a ⟨-1, by decide⟩ + ext0 (Ev 1) c 0 * a ⟨1, by decide⟩ ∧
    (harm 1).Meo c a ⟨-1, by decide⟩ =
      ext0 (Ev 1) c 0 * a ⟨-1, by decide⟩ + ext0 (Ev 1) c (-2) * a ⟨1, by decide⟩ := by
  constructor <;>
  · change prodL _ _ _ _ _ _ = _
    rw [prodL_apply, univ_Od1, Finset.sum_pair (by decide)]
    norm_num

/-- the harmonic 1 twice in place of ±1: false at a = e^{−iθ}. -/
theorem wrong_vo1_ext (a : Vo 1) (h1 : a ⟨1, by decide⟩ = 0) (h2 : a ⟨1, by decide⟩ = 0) : a = 0 := by
  ext μ
  have hμ := Finset.mem_univ μ
  rw [univ_Od1] at hμ
  simp only [Finset.mem_insert, Finset.mem_singleton] at hμ
  rcases hμ with rfl | rfl
  · simpa using h2
  · simpa using h1

/-- 2v in place of v: false at M = 1, v = 2 cos θ. -/
theorem wrong_meo_one (M : ℕ) (v : Vo M) : (harm M).Meo (harm M).one v = 2 • v := by
  ext μ
  change prodL _ _ _ _ _ μ = _
  rw [prodL_apply]
  have h : ∀ ν : Od M, ext0 (Ev M) (harm M).one ((μ : ℤ) - ν) = if ν = μ then 1 else 0 := fun ν => by
    simp only [ext0, harm]
    split_ifs with h1 h2 h2
    · subst h2
      simp
    · have h4 : (μ : ℤ) - ν ≠ 0 := fun h => h2 (Subtype.ext (sub_eq_zero.1 h).symm)
      simp [h4]
    · exact absurd (by simpa [h2] using zero_mem_Ev M) h1
    · rfl
  simp [h]

end

end DSS.FastEigenvaluesM
