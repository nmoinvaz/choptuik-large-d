import DSS.FastEigenvaluesMReal

/-!
# Lemma B2(M) on the real fields: the kernel and the eigenvectors (paper/math Lemma B2(M); FORMAL.md row 11; #1135)

`FastEigenvaluesMReal.lean` restricts 𝒥 to the real fields (`jacR`) and proves its characteristic polynomial there.
This file proves its kernel and its eigenvectors there. What is proved:

1. `kernel_real`, `finrank_ker`, `rootMult_zero`: with no γᵢ = 0, a real perturbation Y has 𝒥Y = 0 exactly when
   δp + δm = 0 and δb = 0, and 𝒥²Y = 0 gives 𝒥Y = 0. The real kernel has real dimension #odd + #even, the
   multiplicity of the root 0 of the characteristic polynomial of `jacR` over ℝ.
2. `meo_mem`, `CR`, `CR_sym`, `eig_real`, `charpoly_CR`: [c ·] maps the real odd fields `VR` to themselves and is
   symmetric there for the real inner product. So it has a real orthonormal eigenbasis aⱼ with real eigenvalues dⱼ,
   and ∏ⱼ (X − dⱼ) = ∏ᵢ (X − γᵢ): the eigenvalues of the complex coefficients, with their multiplicities.
3. `dirs_real`: for a real a with [c a] = d a, the real perturbation with (δu, δv) = (d a, x a) and δb = δc = 0 has
   𝒥Y = λ_u(d) Y. For a real β, Y_b(β) is real and 𝒥Y_b(β) = −Y_b(β)/x. The left coordinate x δu + 2[[c δb] p]
   (`ell`) of a real perturbation is a real odd field and moves by Λ_u.
4. `eigenbasis_real`: with no γᵢ = 0, the directions of 3 for the eigenbasis aⱼ of 2 and for a real basis of the even
   fields, with the kernel's (ν, −ν, 0, 0) and (0, 0, 0, κ), form a real basis of the real system (`Psi`, `Psi_inj`).
   In it `jacR` is diagonal, with the entries λ_u(dⱼ), −1/x and 0, so 𝒥 is diagonalizable over ℝ.

The hypotheses are those of `lemmaB2M_real`: p and c real, x ≠ 0 real and x² ≠ γᵢ². Items 1 and 4 also take that of
`lemmaB2M_kernel`, no γᵢ = 0.

Controls, mutated statements proved false: `control_kernel_needs_gamma` (item 1 without "no γᵢ = 0": at M = 1, x = 1
and c = 1 + 2 cos 2θ, whose γᵢ are 0 and 2, the real perturbation (2 sin θ, 2 sin θ, 0, 0) has 𝒥Y = 0 and
δp + δm ≠ 0), `control_meo_real` (item 2 without c real: c = i maps the real field 2 cos θ to 2i cos θ) and
`control_exchanged` (item 3 with δu and δv exchanged: at M = 1, x = 2, c = 1 and a = 2 cos θ no real perturbation
with (δu, δv) = (x a, d a) and δb = δc = 0 has 𝒥Y = λ_u(d) Y).
-/

namespace DSS.FastEigenvaluesM

open Polynomial

noncomputable section

theorem inner_re (S : Finset ℤ) (a b : EuclideanSpace ℂ S) :
    (inner ℝ a b : ℝ) = Complex.re (inner ℂ a b) := by
  simp only [PiLp.inner_apply, Complex.re_sum]
  refine Finset.sum_congr rfl fun i _ => ?_
  exact real_inner_eq_re_inner (𝕜 := ℂ) _ _

/-- The real odd fields: a ∈ `VR M` when a₋ₖ = conj aₖ, so that Σ aₖ e^{ikθ} is real. -/
abbrev VR (M : ℕ) : Submodule ℝ (Vo M) := fixSub (cj (Od M))

theorem meo_mem (M : ℕ) (c : We M) (hc : IsReal (Ev M) c) (a : Vo M) (ha : a ∈ VR M) :
    (harm M).Meo c a ∈ VR M := by
  rw [mem_fixSub] at ha ⊢
  have hc' : cj (Ev M) c = c := (isReal_iff_cj _ (mem_Ev_neg M) c).1 hc
  rw [← (harm_real M).meo c a, hc', ha]

/-- [c ·] restricted to the real odd fields, for real c (`meo_mem`). -/
def CR (M : ℕ) (c : We M) (hc : IsReal (Ev M) c) : VR M →ₗ[ℝ] VR M :=
  (((harm M).Meo c : Vo M →ₗ[ℂ] Vo M).restrictScalars ℝ).restrict fun a ha => meo_mem M c hc a ha

theorem CR_apply (M : ℕ) (c : We M) (hc : IsReal (Ev M) c) (a : VR M) :
    (CR M c hc a : Vo M) = (harm M).Meo c a := rfl

/-- [c ·] is symmetric on the real odd fields for the real inner product Re⟨a, b⟩. -/
theorem CR_sym (M : ℕ) (c : We M) (hc : IsReal (Ev M) c) : LinearMap.IsSymmetric (𝕜 := ℝ) (E := VR M) (CR M c hc) := by
  intro a b
  have hS := Matrix.isSymmetric_toEuclideanLin_iff.2 (cmat_herm M c hc)
  rw [Submodule.coe_inner, Submodule.coe_inner, CR_apply, CR_apply, inner_re, inner_re]
  exact congrArg Complex.re (hS a b)

theorem finrank_VR (M : ℕ) : Module.finrank ℝ (VR M) = (Od M).card := by
  rw [(charpoly_fix (cj (Od M)) (cj_cj _ (mem_Od_neg M)) LinearMap.id LinearMap.id fun r => rfl).2,
    finrank_euclideanSpace, Fintype.card_coe]

/-- The real eigenvalues dⱼ of [c ·] on the real fields are the γᵢ with their multiplicities. -/
theorem eig_real (M : ℕ) (c : We M) (hc : IsReal (Ev M) c) :
    ∏ j, (X - C ((CR_sym M c hc).eigenvalues (finrank_VR M) j)) =
      ∏ i, (X - C ((cmat_herm M c hc).eigenvalues i)) := by
  classical
  have hR := charpoly_of_eigenbasis ((CR_sym M c hc).eigenvectorBasis (finrank_VR M)).toBasis (CR M c hc)
    (fun j => (CR_sym M c hc).eigenvalues (finrank_VR M) j) fun j => by
      simpa using (CR_sym M c hc).apply_eigenvectorBasis (finrank_VR M) j
  have hC := charpoly_of_eigenbasis (cmat_herm M c hc).eigenvectorBasis.toBasis
    ((harm M).Meo c : Vo M →ₗ[ℂ] Vo M) (fun i => ((cmat_herm M c hc).eigenvalues i : ℂ)) fun i => by
      simpa using harm_eig M c hc i
  have hF := (charpoly_fix (cj (Od M)) (cj_cj _ (mem_Od_neg M)) ((harm M).Meo c : Vo M →ₗ[ℂ] Vo M)
    (CR M c hc) fun r => rfl).1
  rw [hR, hC] at hF
  refine Polynomial.map_injective (algebraMap ℝ ℂ) (algebraMap ℝ ℂ).injective ?_
  rw [Polynomial.map_prod] at hF
  rw [Polynomial.map_prod, hF, Polynomial.map_prod]
  simp

/-- Item 1: with no γᵢ = 0, a real perturbation Y has 𝒥Y = 0 exactly when δp + δm = 0 and δb = 0, and
𝒥²Y = 0 gives 𝒥Y = 0. -/
theorem kernel_real (M : ℕ) (x : ℝ) (p : Vo M) (c : We M) (hp : IsReal (Od M) p) (hc : IsReal (Ev M) c)
    (hx : x ≠ 0) (hγ : ∀ i, x ^ 2 ≠ (cmat_herm M c hc).eigenvalues i ^ 2)
    (hγ0 : ∀ i, (cmat_herm M c hc).eigenvalues i ≠ 0) :
    (∀ Y : realY M, jacR M x p c hp hc Y = 0 ↔ (Y : Ys M).1 + (Y : Ys M).2.1 = 0 ∧ (Y : Ys M).2.2.1 = 0) ∧
      ∀ Y : realY M, jacR M x p c hp hc (jacR M x p c hp hc Y) = 0 → jacR M x p c hp hc Y = 0 := by
  have hK := lemmaB2M_kernel M x p c hc (by exact_mod_cast hx) (fun i => by exact_mod_cast hγ i) hγ0
  refine ⟨fun Y => ?_, fun Y hY => ?_⟩
  · rw [← hK.1 Y]
    exact ⟨fun h => congrArg Subtype.val h, fun h => Subtype.ext h⟩
  · exact Subtype.ext (hK.2 Y (congrArg Subtype.val hY))

/-- The real even fields: β ∈ `WR M` when β₋ₖ = conj βₖ. -/
abbrev WR (M : ℕ) : Submodule ℝ (We M) := fixSub (cj (Ev M))

theorem finrank_WR (M : ℕ) : Module.finrank ℝ (WR M) = (Ev M).card := by
  rw [(charpoly_fix (cj (Ev M)) (cj_cj _ (mem_Ev_neg M)) LinearMap.id LinearMap.id fun r => rfl).2,
    finrank_euclideanSpace, Fintype.card_coe]

theorem cj_c (M : ℕ) (c : We M) (hc : IsReal (Ev M) c) : cj (Ev M) c = c :=
  (isReal_iff_cj _ (mem_Ev_neg M) c).1 hc

theorem cj_p (M : ℕ) (p : Vo M) (hp : IsReal (Od M) p) : cj (Od M) p = p :=
  (isReal_iff_cj _ (mem_Od_neg M) p).1 hp

theorem Yu_mem (M : ℕ) (x : ℝ) (c : We M) (hc : IsReal (Ev M) c) (a : Vo M) (ha : a ∈ VR M) :
    Yu (harm M) (x : ℂ) c a ∈ realY M := by
  rw [mem_fixSub] at ha ⊢
  simp only [Yu, conjY_apply, map_add, map_sub, map_zero, LinearMap.map_smulₛₗ, ← (harm_real M).meo, cj_c M c hc,
    ha, map_div₀, map_one, map_ofNat, Complex.conj_ofReal]

theorem Yb_mem (M : ℕ) (x : ℝ) (p : Vo M) (c : We M) (hp : IsReal (Od M) p) (hc : IsReal (Ev M) c) (β : We M)
    (hβ : β ∈ WR M) : Yb (harm M) (x : ℂ) p c β ∈ realY M := by
  rw [mem_fixSub] at hβ ⊢
  simp only [Yb, Kop, conjY_apply, map_neg, LinearMap.map_smulₛₗ, ContinuousLinearMap.comp_apply,
    ContinuousLinearMap.flip_apply, ← (harm_real M).meo, ← (harm_real M).mee, cj_c M c hc, cj_p M p hp, hβ,
    map_inv₀, Complex.conj_ofReal]

theorem K_mem (M : ℕ) (ν : Vo M) (κ : We M) (hν : ν ∈ VR M) (hκ : κ ∈ WR M) :
    ((ν, -ν, 0, κ) : Ys M) ∈ realY M := by
  rw [mem_fixSub] at hν hκ ⊢
  simp [conjY_apply, hν, hκ]

def YuL (M : ℕ) (x : ℂ) (c : We M) : Vo M →ₗ[ℂ] Ys M where
  toFun := Yu (harm M) x c
  map_add' a b := by
    refine Prod.ext ?_ (Prod.ext ?_ (Prod.ext ?_ ?_)) <;> simp [Yu] <;> module
  map_smul' r a := by
    refine Prod.ext ?_ (Prod.ext ?_ (Prod.ext ?_ ?_)) <;> simp [Yu] <;> module

def YbL (M : ℕ) (x : ℂ) (p : Vo M) (c : We M) : We M →ₗ[ℂ] Ys M where
  toFun := Yb (harm M) x p c
  map_add' a b := by
    refine Prod.ext ?_ (Prod.ext ?_ (Prod.ext ?_ ?_)) <;> simp [Yb] <;> module
  map_smul' r a := by
    refine Prod.ext ?_ (Prod.ext ?_ (Prod.ext ?_ ?_)) <;> simp [Yb] <;> module

def KνL (M : ℕ) : Vo M →ₗ[ℂ] Ys M := LinearMap.prod LinearMap.id (LinearMap.prod (-LinearMap.id) 0)

def KκL (M : ℕ) : We M →ₗ[ℂ] Ys M := LinearMap.prod 0 (LinearMap.prod 0 (LinearMap.prod 0 LinearMap.id))

def PsiL (M : ℕ) (x : ℝ) (p : Vo M) (c : We M) : (VR M × WR M) × (VR M × WR M) →ₗ[ℝ] Ys M :=
  LinearMap.coprod
    (LinearMap.coprod (((YuL M x c).restrictScalars ℝ).comp (VR M).subtype)
      (((YbL M x p c).restrictScalars ℝ).comp (WR M).subtype))
    (LinearMap.coprod (((KνL M).restrictScalars ℝ).comp (VR M).subtype)
      (((KκL M).restrictScalars ℝ).comp (WR M).subtype))

theorem PsiL_apply (M : ℕ) (x : ℝ) (p : Vo M) (c : We M) (z : (VR M × WR M) × (VR M × WR M)) :
    PsiL M x p c z = Yu (harm M) (x : ℂ) c z.1.1 + Yb (harm M) (x : ℂ) p c z.1.2 +
      ((z.2.1 : Vo M), -(z.2.1 : Vo M), (0 : We M), (z.2.2 : We M)) := by
  simp [PsiL, YuL, YbL, KνL, KκL, add_assoc]

/-- The real system from (a, β, ν, κ): Y_u(a) + Y_b(β) + (ν, −ν, 0, κ), for real fields a, ν odd and β, κ even. -/
def Psi (M : ℕ) (x : ℝ) (p : Vo M) (c : We M) (hp : IsReal (Od M) p) (hc : IsReal (Ev M) c) :
    (VR M × WR M) × (VR M × WR M) →ₗ[ℝ] realY M :=
  (PsiL M x p c).codRestrict (realY M) fun z => by
    rw [PsiL_apply]
    exact add_mem (add_mem (Yu_mem M x c hc _ z.1.1.2) (Yb_mem M x p c hp hc _ z.1.2.2)) (K_mem M _ _ z.2.1.2 z.2.2.2)

theorem meo_inj (M : ℕ) (c : We M) (hc : IsReal (Ev M) c) (hγ0 : ∀ i, (cmat_herm M c hc).eigenvalues i ≠ 0) :
    Function.Injective ((harm M).Meo c) := by
  have hC : ∀ i, (harm M).Meo c ((cmat_herm M c hc).eigenvectorBasis.toBasis i) =
      ((cmat_herm M c hc).eigenvalues i : ℂ) • (cmat_herm M c hc).eigenvectorBasis.toBasis i := fun i => by
    simpa using harm_eig M c hc i
  exact injective_of_eigenbasis _ _ _ hC fun i => by exact_mod_cast hγ0 i

/-- With no γᵢ = 0, `Psi` is injective. -/
theorem Psi_inj (M : ℕ) (x : ℝ) (p : Vo M) (c : We M) (hp : IsReal (Od M) p) (hc : IsReal (Ev M) c)
    (hγ0 : ∀ i, (cmat_herm M c hc).eigenvalues i ≠ 0) : Function.Injective (Psi M x p c hp hc) := by
  rw [← LinearMap.ker_eq_bot, LinearMap.ker_eq_bot']
  rintro ⟨⟨a, β⟩, ν, κ⟩ hz
  have h := congrArg Subtype.val hz
  simp only [Psi, LinearMap.codRestrict_apply, PsiL_apply, ZeroMemClass.coe_zero] at h
  simp only [Yu, Yb, Prod.mk_add_mk, Prod.mk_eq_zero, add_zero, zero_add] at h
  obtain ⟨h1, h2, h3, h4⟩ := h
  have hβ : β = 0 := Subtype.ext h3
  subst hβ
  simp only [ZeroMemClass.coe_zero, map_zero, smul_zero, neg_zero, zero_add, add_zero] at h1 h2 h4
  have hCa : (harm M).Meo c a = 0 := by
    have := congrArg₂ (· + ·) h1 h2
    simp only [add_zero] at this
    rw [← this]
    module
  have ha : a = 0 := Subtype.ext (meo_inj M c hc hγ0 (by rw [hCa, ZeroMemClass.coe_zero, map_zero]))
  subst ha
  have hν : ν = 0 := Subtype.ext (by simpa using h1)
  have hκ : κ = 0 := Subtype.ext (by simpa using h4)
  simp [hν, hκ]

theorem AB_units (M : ℕ) (x : ℂ) (c : We M) (hc : IsReal (Ev M) c) (hx : x ≠ 0)
    (hγ : ∀ i, x ^ 2 ≠ ((cmat_herm M c hc).eigenvalues i : ℂ) ^ 2) :
    IsUnit (Aop (harm M) x c) ∧ IsUnit (Bop (harm M) x c) := by
  have hC : ∀ i, (harm M).Meo c ((cmat_herm M c hc).eigenvectorBasis.toBasis i) =
      ((cmat_herm M c hc).eigenvalues i : ℂ) • (cmat_herm M c hc).eigenvectorBasis.toBasis i := fun i => by
    simpa using harm_eig M c hc i
  obtain ⟨hA, hB, -⟩ := lamU_of_eigenbasis (harm M) _ x c _ hC hx hγ
  exact ⟨hA, hB⟩

theorem lamU_eig (M : ℕ) (x : ℂ) (c : We M) (hA : IsUnit (Aop (harm M) x c)) (hB : IsUnit (Bop (harm M) x c))
    (hx : x ≠ 0) (d : ℂ) (hd : x ^ 2 ≠ d ^ 2) (a : Vo M) (ha : (harm M).Meo c a = d • a) :
    lamU (harm M) x c a = lam x d • a := by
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

/-- The characteristic polynomial of [c ·] over ℝ on the real odd fields is ∏ᵢ (X − γᵢ). -/
theorem charpoly_CR (M : ℕ) (c : We M) (hc : IsReal (Ev M) c) :
    (CR M c hc).charpoly = ∏ i, (X - C ((cmat_herm M c hc).eigenvalues i)) := by
  classical
  rw [charpoly_of_eigenbasis ((CR_sym M c hc).eigenvectorBasis (finrank_VR M)).toBasis (CR M c hc)
    (fun j => (CR_sym M c hc).eigenvalues (finrank_VR M) j) fun j => by
      simpa using (CR_sym M c hc).apply_eigenvectorBasis (finrank_VR M) j]
  exact eig_real M c hc

theorem eig_of_vec (M : ℕ) (c : We M) (hc : IsReal (Ev M) c) (a : VR M) (ha : a ≠ 0) (d : ℝ)
    (h : CR M c hc a = d • a) : ∃ i, d = (cmat_herm M c hc).eigenvalues i := by
  have hE : Module.End.HasEigenvalue (CR M c hc) d :=
    Module.End.hasEigenvalue_of_hasEigenvector (Module.End.hasEigenvector_iff.2 ⟨Module.End.mem_eigenspace_iff.2 h, ha⟩)
  rw [Module.End.hasEigenvalue_iff_isRoot_charpoly, charpoly_CR] at hE
  simpa [Polynomial.IsRoot, Polynomial.eval_prod, Finset.prod_eq_zero_iff, sub_eq_zero] using hE

theorem comp_mem (M : ℕ) (Y : realY M) : (Y : Ys M).1 ∈ VR M ∧ (Y : Ys M).2.1 ∈ VR M ∧
    (Y : Ys M).2.2.1 ∈ WR M ∧ (Y : Ys M).2.2.2 ∈ WR M := by
  have h := Y.2
  rw [mem_fixSub, conjY_apply] at h
  simp only [Prod.ext_iff] at h
  exact ⟨h.1, h.2.1, h.2.2.1, h.2.2.2⟩

theorem lam_ofReal (x d : ℝ) : lam (x : ℂ) (d : ℂ) = ((lam x d : ℝ) : ℂ) := by
  simp [lam]

theorem Yu_eig (M : ℕ) (x : ℝ) (p : Vo M) (c : We M) (hc : IsReal (Ev M) c) (hx : x ≠ 0)
    (hγ : ∀ i, x ^ 2 ≠ (cmat_herm M c hc).eigenvalues i ^ 2) (a : VR M) (d : ℝ) (h : CR M c hc a = d • a) :
    jac (harm M) (x : ℂ) p c (Yu (harm M) (x : ℂ) c a) = (lam x d) • Yu (harm M) (x : ℂ) c a := by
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

theorem Yb_eig (M : ℕ) (x : ℝ) (p : Vo M) (c : We M) (hc : IsReal (Ev M) c) (hx : x ≠ 0)
    (hγ : ∀ i, x ^ 2 ≠ (cmat_herm M c hc).eigenvalues i ^ 2) (β : We M) :
    jac (harm M) (x : ℂ) p c (Yb (harm M) (x : ℂ) p c β) = (-x⁻¹) • Yb (harm M) (x : ℂ) p c β := by
  obtain ⟨hA, hB⟩ := AB_units M x c hc (by exact_mod_cast hx) fun i => by exact_mod_cast hγ i
  rw [(jac_right (harm M) (x : ℂ) p c (by exact_mod_cast hx) hA hB).2.1, ← Complex.coe_smul]
  push_cast
  rfl

theorem Psi_u (M : ℕ) (x : ℝ) (p : Vo M) (c : We M) (hp : IsReal (Od M) p) (hc : IsReal (Ev M) c) (a : VR M) :
    (Psi M x p c hp hc ((a, 0), 0) : Ys M) = Yu (harm M) (x : ℂ) c a := by
  simp [Psi, PsiL_apply, show Yb (harm M) (x : ℂ) p c 0 = 0 from (YbL M x p c).map_zero]

theorem Psi_b (M : ℕ) (x : ℝ) (p : Vo M) (c : We M) (hp : IsReal (Od M) p) (hc : IsReal (Ev M) c) (β : WR M) :
    (Psi M x p c hp hc ((0, β), 0) : Ys M) = Yb (harm M) (x : ℂ) p c β := by
  simp [Psi, PsiL_apply, show Yu (harm M) (x : ℂ) c 0 = 0 from (YuL M x c).map_zero]

theorem Psi_k (M : ℕ) (x : ℝ) (p : Vo M) (c : We M) (hp : IsReal (Od M) p) (hc : IsReal (Ev M) c) (ν : VR M)
    (κ : WR M) : (Psi M x p c hp hc (0, (ν, κ)) : Ys M) = ((ν : Vo M), -(ν : Vo M), 0, (κ : We M)) := by
  simp [Psi, PsiL_apply, show Yu (harm M) (x : ℂ) c 0 = 0 from (YuL M x c).map_zero,
    show Yb (harm M) (x : ℂ) p c 0 = 0 from (YbL M x p c).map_zero]

theorem finrank_dom (M : ℕ) :
    Module.finrank ℝ ((VR M × WR M) × (VR M × WR M)) = 2 * ((Od M).card + (Ev M).card) := by
  rw [Module.finrank_prod, Module.finrank_prod, finrank_VR, finrank_WR]
  ring

/-- With no γᵢ = 0, the real kernel of `jacR` is the image of the (ν, −ν, 0, κ). -/
theorem ker_jacR (M : ℕ) (x : ℝ) (p : Vo M) (c : We M) (hp : IsReal (Od M) p) (hc : IsReal (Ev M) c)
    (hx : x ≠ 0) (hγ : ∀ i, x ^ 2 ≠ (cmat_herm M c hc).eigenvalues i ^ 2)
    (hγ0 : ∀ i, (cmat_herm M c hc).eigenvalues i ≠ 0) :
    LinearMap.ker (jacR M x p c hp hc : realY M →ₗ[ℝ] realY M) =
      LinearMap.range ((Psi M x p c hp hc).comp (LinearMap.inr ℝ _ _)) := by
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

/-- Item 1: with no γᵢ = 0, the real kernel of `jacR` has real dimension #odd + #even. -/
theorem finrank_ker (M : ℕ) (x : ℝ) (p : Vo M) (c : We M) (hp : IsReal (Od M) p) (hc : IsReal (Ev M) c)
    (hx : x ≠ 0) (hγ : ∀ i, x ^ 2 ≠ (cmat_herm M c hc).eigenvalues i ^ 2)
    (hγ0 : ∀ i, (cmat_herm M c hc).eigenvalues i ≠ 0) :
    Module.finrank ℝ (LinearMap.ker (jacR M x p c hp hc : realY M →ₗ[ℝ] realY M)) = (Od M).card + (Ev M).card := by
  rw [ker_jacR M x p c hp hc hx hγ hγ0, LinearMap.finrank_range_of_inj
    (f := (Psi M x p c hp hc).comp (LinearMap.inr ℝ _ _))
    (by rw [LinearMap.coe_comp]; exact (Psi_inj M x p c hp hc hγ0).comp LinearMap.inr_injective),
    Module.finrank_prod, finrank_VR, finrank_WR]

/-- Item 1: with no γᵢ = 0, 0 is a root of multiplicity #odd + #even of the characteristic polynomial of `jacR`
over ℝ, the real dimension of its kernel (`finrank_ker`). -/
theorem rootMult_zero (M : ℕ) (x : ℝ) (p : Vo M) (c : We M) (hp : IsReal (Od M) p) (hc : IsReal (Ev M) c)
    (hx : x ≠ 0) (hγ : ∀ i, x ^ 2 ≠ (cmat_herm M c hc).eigenvalues i ^ 2)
    (hγ0 : ∀ i, (cmat_herm M c hc).eigenvalues i ≠ 0) :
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

/-- Item 3: for real a with [c a] = d a, a real Y with (δu, δv) = (d a, x a) and δb = δc = 0 has 𝒥Y = λ_u(d) Y; for
real β, Y_b(β) is real with 𝒥Y_b(β) = −Y_b(β)/x; and `ell` of a real Y is real and moves by Λ_u. -/
theorem dirs_real (M : ℕ) (x : ℝ) (p : Vo M) (c : We M) (hp : IsReal (Od M) p) (hc : IsReal (Ev M) c)
    (hx : x ≠ 0) (hγ : ∀ i, x ^ 2 ≠ (cmat_herm M c hc).eigenvalues i ^ 2) :
    (∀ (a : VR M) (d : ℝ), CR M c hc a = d • a → ∃ Y : realY M,
      (Y : Ys M).1 + (Y : Ys M).2.1 = (d : ℂ) • (a : Vo M) ∧ (Y : Ys M).1 - (Y : Ys M).2.1 = (x : ℂ) • (a : Vo M) ∧
        (Y : Ys M).2.2 = 0 ∧ jacR M x p c hp hc Y = lam x d • Y) ∧
    (∀ β : WR M, ∃ Y : realY M, (Y : Ys M) = Yb (harm M) (x : ℂ) p c β ∧ jacR M x p c hp hc Y = (-x⁻¹) • Y) ∧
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

/-- Item 4: with no γᵢ = 0, the real system has a basis of eigenvectors of `jacR`, with the eigenvalues λ_u(dⱼ)
(dⱼ the real eigenvalues of [c ·]), −1/x for each even harmonic and 0 for the #odd + #even kernel directions. -/
theorem eigenbasis_real (M : ℕ) (x : ℝ) (p : Vo M) (c : We M) (hp : IsReal (Od M) p) (hc : IsReal (Ev M) c)
    (hx : x ≠ 0) (hγ : ∀ i, x ^ 2 ≠ (cmat_herm M c hc).eigenvalues i ^ 2)
    (hγ0 : ∀ i, (cmat_herm M c hc).eigenvalues i ≠ 0) :
    ∃ b : Module.Basis ((Fin (Od M).card ⊕ Fin (Ev M).card) ⊕ (Fin (Od M).card ⊕ Fin (Ev M).card)) ℝ (realY M),
      (∀ j, jacR M x p c hp hc (b (.inl (.inl j))) =
        lam x ((CR_sym M c hc).eigenvalues (finrank_VR M) j) • b (.inl (.inl j))) ∧
      (∀ k, jacR M x p c hp hc (b (.inl (.inr k))) = (-x⁻¹) • b (.inl (.inr k))) ∧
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

section Controls

theorem univ_Od1 : (Finset.univ : Finset (Od 1)) = {⟨-1, by decide⟩, ⟨1, by decide⟩} := by decide

/-- [c a] at M = 1 in components: the harmonics ±1 of c a, with c₀ and c_{±2}. -/
theorem meo1 (c : We 1) (a : Vo 1) :
    (harm 1).Meo c a ⟨1, by decide⟩ = ext0 (Ev 1) c 2 * a ⟨-1, by decide⟩ + ext0 (Ev 1) c 0 * a ⟨1, by decide⟩ ∧
    (harm 1).Meo c a ⟨-1, by decide⟩ =
      ext0 (Ev 1) c 0 * a ⟨-1, by decide⟩ + ext0 (Ev 1) c (-2) * a ⟨1, by decide⟩ := by
  constructor <;>
  · change prodL _ _ _ _ _ _ = _
    rw [prodL_apply, univ_Od1, Finset.sum_pair (by decide)]
    norm_num

theorem vo1_ext (a : Vo 1) (h1 : a ⟨1, by decide⟩ = 0) (h2 : a ⟨-1, by decide⟩ = 0) : a = 0 := by
  ext μ
  have hμ := Finset.mem_univ μ
  rw [univ_Od1] at hμ
  simp only [Finset.mem_insert, Finset.mem_singleton] at hμ
  rcases hμ with rfl | rfl
  · simpa using h2
  · simpa using h1

theorem meo_one (M : ℕ) (v : Vo M) : (harm M).Meo (harm M).one v = v := by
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

/-- Control: the kernel of item 1 needs no γᵢ = 0, not only c ≠ 0. At M = 1, x = 1 and c = 1 + 2 cos 2θ, whose γᵢ
are 0 and 2, the real perturbation (2 sin θ, 2 sin θ, 0, 0) has 𝒥Y = 0 and δp + δm = 4 sin θ. -/
theorem control_kernel_needs_gamma :
    ¬ ∀ (x : ℝ) (p : Vo 1) (c : We 1) (hp : IsReal (Od 1) p) (hc : IsReal (Ev 1) c), x ≠ 0 →
      (∀ i, x ^ 2 ≠ (cmat_herm 1 c hc).eigenvalues i ^ 2) →
      ∀ Y : realY 1, jacR 1 x p c hp hc Y = 0 → (Y : Ys 1).1 + (Y : Ys 1).2.1 = 0 ∧ (Y : Ys 1).2.2.1 = 0 := by
  intro H
  let c : We 1 := EuclideanSpace.single (⟨0, by decide⟩ : Ev 1) (1 : ℂ) +
    EuclideanSpace.single (⟨2, by decide⟩ : Ev 1) (1 : ℂ) + EuclideanSpace.single (⟨-2, by decide⟩ : Ev 1) (1 : ℂ)
  have hc : IsReal (Ev 1) c := by
    intro k
    simp only [ext0, c, mem_Ev_neg]
    split_ifs with hk
    · simp only [PiLp.add_apply, PiLp.single_apply, Subtype.mk.injEq]
      split_ifs <;> simp <;> omega
    · simp
  have hc0 : ext0 (Ev 1) c 0 = 1 := by
    rw [ext0, dite_eq_left (by decide)]
    simp [c]
  have hc2 : ext0 (Ev 1) c 2 = 1 := by
    rw [ext0, dite_eq_left (by decide)]
    simp [c]
  have hcm2 : ext0 (Ev 1) c (-2) = 1 := by
    rw [ext0, dite_eq_left (by decide)]
    simp [c]
  have hγ : ∀ i, (1 : ℝ) ^ 2 ≠ (cmat_herm 1 c hc).eigenvalues i ^ 2 := by
    intro i hi
    have he := harm_eig 1 c hc i
    obtain ⟨h1, h2⟩ := meo1 c ((cmat_herm 1 c hc).eigenvectorBasis i)
    have h1' := congrArg (fun v : Vo 1 => v ⟨1, by decide⟩) he
    have h2' := congrArg (fun v : Vo 1 => v ⟨-1, by decide⟩) he
    simp only [PiLp.smul_apply, smul_eq_mul] at h1' h2'
    rw [h1, hc2, hc0] at h1'
    rw [h2, hc0, hcm2] at h2'
    have hq : ((cmat_herm 1 c hc).eigenvalues i - 1) * ((cmat_herm 1 c hc).eigenvalues i + 1) = 0 := by
      linear_combination -hi
    have h0 : (cmat_herm 1 c hc).eigenvectorBasis i = 0 := by
      rcases mul_eq_zero.1 hq with h | h
      · rw [show (cmat_herm 1 c hc).eigenvalues i = 1 by linarith] at h1' h2'
        push_cast at h1' h2'
        exact vo1_ext _ (by linear_combination h2') (by linear_combination h1')
      · rw [show (cmat_herm 1 c hc).eigenvalues i = -1 by linarith] at h1' h2'
        push_cast at h1' h2'
        exact vo1_ext _ (by linear_combination (2 * h1' - h2') / 3) (by linear_combination (2 * h2' - h1') / 3)
    exact (cmat_herm 1 c hc).eigenvectorBasis.orthonormal.ne_zero i h0
  let a : Vo 1 := EuclideanSpace.single (⟨-1, by decide⟩ : Od 1) Complex.I +
    EuclideanSpace.single (⟨1, by decide⟩ : Od 1) (-Complex.I)
  have ha : IsReal (Od 1) a := by
    intro k
    simp only [ext0, a, mem_Od_neg]
    split_ifs with hk
    · simp only [PiLp.add_apply, PiLp.single_apply, Subtype.mk.injEq]
      split_ifs <;> simp <;> omega
    · simp
  have haR : cj (Od 1) a = a := (isReal_iff_cj _ (mem_Od_neg 1) a).1 ha
  have hY : ((a, a, 0, 0) : Ys 1) ∈ realY 1 := by
    rw [mem_fixSub]
    simp [conjY_apply, haR]
  have hMa : (harm 1).Meo c a = 0 := by
    obtain ⟨h1, h2⟩ := meo1 c a
    apply vo1_ext
    · rw [h1, hc2, hc0]
      simp [a]
    · rw [h2, hc0, hcm2]
      simp [a]
  have hp : IsReal (Od 1) (0 : Vo 1) := fun k => by simp [ext0]
  have hJ : jacR 1 1 0 c hp hc ⟨_, hY⟩ = 0 := by
    apply Subtype.ext
    rw [jacR_apply]
    simp [jac_apply, hMa]
  have h := congrArg (fun v : Vo 1 => v ⟨1, by decide⟩) (H 1 0 c hp hc one_ne_zero hγ ⟨_, hY⟩ hJ).1
  simp [a] at h

/-- Control: item 2 needs c real. At M = 1, c = i maps the real field 2 cos θ to 2i cos θ, which is not real. -/
theorem control_meo_real : ¬ ∀ (c : We 1) (a : Vo 1), a ∈ VR 1 → (harm 1).Meo c a ∈ VR 1 := by
  intro H
  let c : We 1 := EuclideanSpace.single (⟨0, by decide⟩ : Ev 1) Complex.I
  let a : Vo 1 := EuclideanSpace.single (⟨-1, by decide⟩ : Od 1) (1 : ℂ) +
    EuclideanSpace.single (⟨1, by decide⟩ : Od 1) (1 : ℂ)
  have ha : IsReal (Od 1) a := by
    intro k
    simp only [ext0, a, mem_Od_neg]
    split_ifs with hk
    · simp only [PiLp.add_apply, PiLp.single_apply, Subtype.mk.injEq]
      split_ifs <;> simp <;> omega
    · simp
  have h := H c a ((isReal_iff_cj _ (mem_Od_neg 1) a).1 ha)
  rw [mem_fixSub] at h
  have h1 := congrArg (fun v : Vo 1 => v ⟨1, by decide⟩) h
  obtain ⟨m1, m2⟩ := meo1 c a
  simp only [cj_apply] at h1
  rw [ext0, dite_eq_left (by decide)] at h1
  rw [show ((⟨-((⟨1, by decide⟩ : Od 1) : ℤ), by decide⟩ : Od 1)) = ⟨-1, by decide⟩ from rfl, m2, m1] at h1
  simp [c, a, ext0, zero_mem_Ev 1] at h1
  exact absurd (congrArg Complex.im h1) (by norm_num)

/-- Control: item 3 with δu and δv exchanged. At M = 1, x = 2, c = 1 (every γᵢ = 1) and a = 2 cos θ with d = 1, no
real perturbation with (δu, δv) = (x a, d a) and δb = δc = 0 has 𝒥Y = λ_u(d) Y. -/
theorem control_exchanged :
    ¬ ∀ (x : ℝ) (p : Vo 1) (c : We 1) (hp : IsReal (Od 1) p) (hc : IsReal (Ev 1) c), x ≠ 0 →
      (∀ i, x ^ 2 ≠ (cmat_herm 1 c hc).eigenvalues i ^ 2) → ∀ (a : VR 1) (d : ℝ), CR 1 c hc a = d • a →
      ∃ Y : realY 1, (Y : Ys 1).1 + (Y : Ys 1).2.1 = (x : ℂ) • (a : Vo 1) ∧
        (Y : Ys 1).1 - (Y : Ys 1).2.1 = (d : ℂ) • (a : Vo 1) ∧ (Y : Ys 1).2.2 = 0 ∧
        jacR 1 x p c hp hc Y = lam x d • Y := by
  intro H
  have hc : IsReal (Ev 1) (harm 1).one := (isReal_iff_cj _ (mem_Ev_neg 1) _).2 (harm_real 1).one
  have hp : IsReal (Od 1) (0 : Vo 1) := fun k => by simp [ext0]
  have hγ1 : ∀ i, (cmat_herm 1 (harm 1).one hc).eigenvalues i = 1 := by
    intro i
    have he := harm_eig 1 (harm 1).one hc i
    rw [meo_one] at he
    have h0 : ((1 : ℂ) - (cmat_herm 1 (harm 1).one hc).eigenvalues i) •
        (cmat_herm 1 (harm 1).one hc).eigenvectorBasis i = 0 := by
      rw [sub_smul, one_smul, ← he, sub_self]
    rcases smul_eq_zero.1 h0 with h | h
    · exact_mod_cast (sub_eq_zero.1 h).symm
    · exact absurd h ((cmat_herm 1 (harm 1).one hc).eigenvectorBasis.orthonormal.ne_zero i)
  have hγ : ∀ i, (2 : ℝ) ^ 2 ≠ (cmat_herm 1 (harm 1).one hc).eigenvalues i ^ 2 := fun i => by
    rw [hγ1 i]
    norm_num
  have hγ0 : ∀ i, (cmat_herm 1 (harm 1).one hc).eigenvalues i ≠ 0 := fun i => by
    rw [hγ1 i]
    norm_num
  let a : Vo 1 := EuclideanSpace.single (⟨-1, by decide⟩ : Od 1) (1 : ℂ) +
    EuclideanSpace.single (⟨1, by decide⟩ : Od 1) (1 : ℂ)
  have ha : IsReal (Od 1) a := by
    intro k
    simp only [ext0, a, mem_Od_neg]
    split_ifs with hk
    · simp only [PiLp.add_apply, PiLp.single_apply, Subtype.mk.injEq]
      split_ifs <;> simp <;> omega
    · simp
  have haR : a ∈ VR 1 := (isReal_iff_cj _ (mem_Od_neg 1) a).1 ha
  have hCa : CR 1 (harm 1).one hc ⟨a, haR⟩ = (1 : ℝ) • ⟨a, haR⟩ := by
    rw [one_smul]
    exact Subtype.ext (meo_one 1 a)
  obtain ⟨Y, h1, h2, h3, h4⟩ := H 2 0 (harm 1).one hp hc two_ne_zero hγ ⟨a, haR⟩ 1 hCa
  obtain ⟨Y', h1', h2', h3', h4'⟩ := (dirs_real 1 2 0 (harm 1).one hp hc two_ne_zero hγ).1 ⟨a, haR⟩ 1 hCa
  have hk : jacR 1 2 0 (harm 1).one hp hc (Y - (2 : ℝ) • Y') = 0 := by
    refine ((kernel_real 1 2 0 (harm 1).one hp hc two_ne_zero hγ hγ0).1 _).2 ⟨?_, ?_⟩
    · have hs : ((Y - (2 : ℝ) • Y' : realY 1) : Ys 1).1 + ((Y - (2 : ℝ) • Y' : realY 1) : Ys 1).2.1 =
          ((Y : Ys 1).1 + (Y : Ys 1).2.1) - ((2 : ℝ) : ℂ) • ((Y' : Ys 1).1 + (Y' : Ys 1).2.1) := by
        simp only [Submodule.coe_sub, Submodule.coe_smul, Prod.fst_sub, Prod.snd_sub, Prod.smul_fst,
          Prod.smul_snd, ← Complex.coe_smul]
        module
      rw [hs, h1, h1']
      push_cast
      module
    · simp only [Submodule.coe_sub, Submodule.coe_smul, Prod.snd_sub, Prod.fst_sub, Prod.smul_snd, Prod.smul_fst,
        congrArg Prod.fst h3, congrArg Prod.fst h3', Prod.fst_zero, smul_zero, sub_zero]
  have hJ : lam (2 : ℝ) 1 • Y = lam (2 : ℝ) 1 • ((2 : ℝ) • Y') := by
    rw [map_sub, map_smul, sub_eq_zero, h4, h4'] at hk
    rw [hk, smul_comm]
  have hL : lam (2 : ℝ) 1 ≠ 0 := by norm_num [lam]
  have hY := smul_right_injective (realY 1) hL hJ
  rw [hY] at h2
  simp only [Submodule.coe_smul, Prod.smul_fst, Prod.smul_snd, ← smul_sub, h2'] at h2
  have h := congrArg (fun v : Vo 1 => v ⟨1, by decide⟩) h2
  simp [a, Complex.real_smul] at h
  norm_num at h

end Controls

end

end DSS.FastEigenvaluesM
