import DSS

/-!
#1135: 16 mutated statements under the proof scripts of the true ones in `DSS/FastEigenvaluesMRealKer.lean` (the real
fields, [c ·] on them and the map `Psi`; FORMAL.md row 11). This file must NOT compile. From `lean/`:

    lake env lean review/MustFail1135zt.lean      -- exit 1, with 17 errors (a script can fail at several steps)

It shows that those proof scripts do not close a false goal. Each mutated statement is false at the point its
docstring names, where `check_b2ker.py` (part 5) evaluates it. Made by the scratch script `mkmustfail1135zt.py`, which
copies each true theorem and changes only its statement.
-/

namespace DSS.FastEigenvaluesM

open Polynomial

noncomputable section

/-- Im in place of Re: false at S = {0} and a = b the unit vector, 1 against 0. -/
theorem wrong_inner_re (S : Finset ℤ) (a b : EuclideanSpace ℂ S) :
    (inner ℝ a b : ℝ) = Complex.im (inner ℂ a b) := by
  simp only [PiLp.inner_apply, Complex.re_sum]
  refine Finset.sum_congr rfl fun i _ => ?_
  exact real_inner_eq_re_inner (𝕜 := ℂ) _ _

/-- i[c a] in place of [c a]: false at M = 1, c = 1, a = 2 cos θ, where i[c a] = 2i cos θ is not real. -/
theorem wrong_meo_mem (M : ℕ) (c : We M) (hc : IsReal (Ev M) c) (a : Vo M) (ha : a ∈ VR M) :
    Complex.I • (harm M).Meo c a ∈ VR M := by
  rw [mem_fixSub] at ha ⊢
  have hc' : cj (Ev M) c = c := (isReal_iff_cj _ (mem_Ev_neg M) c).1 hc
  rw [← (harm_real M).meo c a, hc', ha]

/-- [c a] + a in place of [c a]: false at M = 1, c = 1, a = 2 cos θ, 2 cos θ against 4 cos θ. -/
theorem wrong_CR_apply (M : ℕ) (c : We M) (hc : IsReal (Ev M) c) (a : VR M) :
    (CR M c hc a : Vo M) = (harm M).Meo c a + a := rfl

/-- antisymmetric in place of symmetric: false at M = 1, c = 1, a = b = 2 cos θ, where ⟨[c a], a⟩ = 2 against −2. -/
theorem wrong_CR_sym (M : ℕ) (c : We M) (hc : IsReal (Ev M) c) : ∀ a b : VR M, inner ℝ (CR M c hc a) b = -inner ℝ a
    (CR M c hc b) := by
  intro a b
  have hS := Matrix.isSymmetric_toEuclideanLin_iff.2 (cmat_herm M c hc)
  rw [Submodule.coe_inner, Submodule.coe_inner, CR_apply, CR_apply, inner_re, inner_re]
  exact congrArg Complex.re (hS a b)

/-- #even in place of #odd: false at M = 1, 2 against 3. -/
theorem wrong_finrank_VR (M : ℕ) : Module.finrank ℝ (VR M) = (Ev M).card := by
  rw [(charpoly_fix (cj (Od M)) (cj_cj _ (mem_Od_neg M)) LinearMap.id LinearMap.id fun r => rfl).2,
    finrank_euclideanSpace, Fintype.card_coe]

/-- X + γᵢ in place of X − γᵢ: false at M = 1, c = 1, where every dⱼ and γᵢ is 1, (X − 1)² against (X + 1)². -/
theorem wrong_eig_real (M : ℕ) (c : We M) (hc : IsReal (Ev M) c) :
    ∏ j, (X - C ((CR_sym M c hc).eigenvalues (finrank_VR M) j)) =
      ∏ i, (X + C ((cmat_herm M c hc).eigenvalues i)) := by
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

/-- δp − δm in place of δp + δm: false at M = 1, x = 2, p = 0, c = 1, Y = (2 cos θ, −2 cos θ, 0, 0), which 𝒥 maps to 0
and whose δp − δm is 4 cos θ. -/
theorem wrong_kernel_real (M : ℕ) (x : ℝ) (p : Vo M) (c : We M) (hp : IsReal (Od M) p) (hc : IsReal (Ev M) c)
    (hx : x ≠ 0) (hγ : ∀ i, x ^ 2 ≠ (cmat_herm M c hc).eigenvalues i ^ 2)
    (hγ0 : ∀ i, (cmat_herm M c hc).eigenvalues i ≠ 0) :
    (∀ Y : realY M, jacR M x p c hp hc Y = 0 ↔ (Y : Ys M).1 - (Y : Ys M).2.1 = 0 ∧ (Y : Ys M).2.2.1 = 0) ∧
      ∀ Y : realY M, jacR M x p c hp hc (jacR M x p c hp hc Y) = 0 → jacR M x p c hp hc Y = 0 := by
  have hK := lemmaB2M_kernel M x p c hc (by exact_mod_cast hx) (fun i => by exact_mod_cast hγ i) hγ0
  refine ⟨fun Y => ?_, fun Y hY => ?_⟩
  · rw [← hK.1 Y]
    exact ⟨fun h => congrArg Subtype.val h, fun h => Subtype.ext h⟩
  · exact Subtype.ext (hK.2 Y (congrArg Subtype.val hY))

/-- #odd in place of #even: false at M = 1, 3 against 2. -/
theorem wrong_finrank_WR (M : ℕ) : Module.finrank ℝ (WR M) = (Od M).card := by
  rw [(charpoly_fix (cj (Ev M)) (cj_cj _ (mem_Ev_neg M)) LinearMap.id LinearMap.id fun r => rfl).2,
    finrank_euclideanSpace, Fintype.card_coe]

/-- −c in place of c: false at M = 1, c = 1. -/
theorem wrong_cj_c (M : ℕ) (c : We M) (hc : IsReal (Ev M) c) : cj (Ev M) c = -c :=
  (isReal_iff_cj _ (mem_Ev_neg M) c).1 hc

/-- −p in place of p: false at M = 1, p = 2 cos θ. -/
theorem wrong_cj_p (M : ℕ) (p : Vo M) (hp : IsReal (Od M) p) : cj (Od M) p = -p :=
  (isReal_iff_cj _ (mem_Od_neg M) p).1 hp

/-- ix in place of x: false at M = 1, x = 1, c = 1, a = 2 cos θ, where δp = (1 + i) cos θ is not real. -/
theorem wrong_Yu_mem (M : ℕ) (x : ℝ) (c : We M) (hc : IsReal (Ev M) c) (a : Vo M) (ha : a ∈ VR M) :
    Yu (harm M) (Complex.I * x) c a ∈ realY M := by
  rw [mem_fixSub] at ha ⊢
  simp only [Yu, conjY_apply, map_add, map_sub, map_zero, LinearMap.map_smulₛₗ, ← (harm_real M).meo, cj_c M c hc,
    ha, map_div₀, map_one, map_ofNat, Complex.conj_ofReal]

/-- ix in place of x: false at M = 1, x = 1, c = 1, p = 2 cos θ, β = 1, where δp = −(ix)⁻¹[[c β] p] = 2i cos θ is not
real. -/
theorem wrong_Yb_mem (M : ℕ) (x : ℝ) (p : Vo M) (c : We M) (hp : IsReal (Od M) p) (hc : IsReal (Ev M) c) (β : We M)
    (hβ : β ∈ WR M) : Yb (harm M) (Complex.I * x) p c β ∈ realY M := by
  rw [mem_fixSub] at hβ ⊢
  simp only [Yb, Kop, conjY_apply, map_neg, LinearMap.map_smulₛₗ, ContinuousLinearMap.comp_apply,
    ContinuousLinearMap.flip_apply, ← (harm_real M).meo, ← (harm_real M).mee, cj_c M c hc, cj_p M p hp, hβ,
    map_inv₀, Complex.conj_ofReal]

/-- iκ in place of κ: false at M = 1, ν = 0, κ = 1. -/
theorem wrong_K_mem (M : ℕ) (ν : Vo M) (κ : We M) (hν : ν ∈ VR M) (hκ : κ ∈ WR M) :
    ((ν, -ν, 0, Complex.I • κ) : Ys M) ∈ realY M := by
  rw [mem_fixSub] at hν hκ ⊢
  simp [conjY_apply, hν, hκ]

/-- ν in place of −ν: false at M = 1, z = ((0, 0), (ν, 0)) with ν = 2 cos θ. -/
theorem wrong_PsiL_apply (M : ℕ) (x : ℝ) (p : Vo M) (c : We M) (z : (VR M × WR M) × (VR M × WR M)) :
    PsiL M x p c z = Yu (harm M) (x : ℂ) c z.1.1 + Yb (harm M) (x : ℂ) p c z.1.2 +
      ((z.2.1 : Vo M), (z.2.1 : Vo M), (0 : We M), (z.2.2 : We M)) := by
  simp [PsiL, YuL, YbL, KνL, KκL, add_assoc]

/-- one γᵢ ≠ 0 in place of every γᵢ: false at M = 1, c = 1 + 2 cos 2θ (γ = 0, 2), which maps sin θ to 0. -/
theorem wrong_meo_inj (M : ℕ) (c : We M) (hc : IsReal (Ev M) c) (hγ0 : ∃ i, (cmat_herm M c hc).eigenvalues i ≠ 0) :
    Function.Injective ((harm M).Meo c) := by
  have hC : ∀ i, (harm M).Meo c ((cmat_herm M c hc).eigenvectorBasis.toBasis i) =
      ((cmat_herm M c hc).eigenvalues i : ℂ) • (cmat_herm M c hc).eigenvectorBasis.toBasis i := fun i => by
    simpa using harm_eig M c hc i
  exact injective_of_eigenbasis _ _ _ hC fun i => by exact_mod_cast hγ0 i

/-- one γᵢ ≠ 0 in place of every γᵢ: false at M = 1, x = 1, p = 0, c = 1 + 2 cos 2θ (γ = 0, 2), where a = 2 sin θ and ν
= −sin θ give Y_u(a) + (ν, −ν, 0, 0) = 0. -/
theorem wrong_Psi_inj (M : ℕ) (x : ℝ) (p : Vo M) (c : We M) (hp : IsReal (Od M) p) (hc : IsReal (Ev M) c)
    (hγ0 : ∃ i, (cmat_herm M c hc).eigenvalues i ≠ 0) : Function.Injective (Psi M x p c hp hc) := by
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

end

end DSS.FastEigenvaluesM
