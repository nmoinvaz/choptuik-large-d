import DSS

/-!
#1310: 7 mutated statements under the proof scripts of the true ones in `DSS/LemmaRExist.lean` (the existence of
f^r in Lemma R, proof/FORMAL.md row 27). This file must NOT compile. From `lean/`:

    lake env lean review/MustFail1310.lean     -- exit 1, with 8 errors

It shows that those proof scripts do not close a false goal. Each mutation changes only the statement, as the
`wrong_*` name says: `wrong_x` in namespace N breaks `N.x` (W⁻¹ dropped from the inverse, a doubled right side, a
sign in the fiber map, a doubled term, a negated derivative block, r₁ in place of r_H, the factor W⁻¹ dropped from
the derivative of r₁). The two controls of the file are proved false in it and are not broken here. Made by
copying the true theorems with their sections and changing one thing in each statement.
-/

set_option linter.unusedSectionVars false
set_option autoImplicit false

namespace DSS.LemmaRExist

open Filter Topology ContinuousLinearMap DSS.LemmaRLocal DSS.LemmaRJac

noncomputable section

variable {E F P : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] [NormedAddCommGroup F] [NormedSpace ℝ F]
  [NormedAddCommGroup P] [NormedSpace ℝ P]

section alg

variable (B : F →L[ℝ] E) (De : F ≃L[ℝ] F) (h' : E →L[ℝ] F) (W : E ≃L[ℝ] E)
  (hW : ∀ x, W x = x - B (De.symm (h' x)))
include hW

/-- Left inverse: D⁻¹ (z + h′ W⁻¹ B D⁻¹ z) undoes D − h′B, where z = (D − h′B) u. -/
theorem wrong_alg_left (u : F) :
    De.symm ((De u - h' (B u)) + h' (B (De.symm (De u - h' (B u))))) = u := by
  have h1 : B (De.symm (De u - h' (B u))) = W (B u) := by
    rw [hW (B u), map_sub, ContinuousLinearEquiv.symm_apply_apply]
    rw [map_sub]
  rw [h1, ContinuousLinearEquiv.symm_apply_apply]
  simp

/-- Right inverse: (D − h′B) D⁻¹ (z + h′ W⁻¹ B D⁻¹ z) = z. -/
theorem wrong_alg_right (z : F) :
    De (De.symm (z + h' (W.symm (B (De.symm z))))) - h' (B (De.symm (z + h' (W.symm (B (De.symm z)))))) = z + z := by
  set w := W.symm (B (De.symm z)) with hw
  have h1 : W w = B (De.symm z) := by simp [hw]
  have h2 := hW w
  rw [h1] at h2
  have h3 : B (De.symm (z + h' w)) = w := by
    rw [map_add, map_add, h2]
    abel
  rw [h3, ContinuousLinearEquiv.apply_symm_apply]
  abel

end alg

/-- ∂_f r_H = T_H1 B + T_HH D, as the map `fiberEquiv`. -/
theorem wrong_fiberEquiv_apply (B : F →L[ℝ] E) (De : F ≃L[ℝ] F) (Q : F ≃L[ℝ] F) (h' : E →L[ℝ] F) (W : E ≃L[ℝ] E)
    (hW : ∀ x, W x = x - B (De.symm (h' x))) (f : F) :
    fiberEquiv B De Q h' W hW f = Q (De f + h' (B f)) := rfl

section main

variable [CompleteSpace P] [CompleteSpace E] [CompleteSpace F]

omit [CompleteSpace P] [CompleteSpace F] in
theorem wrong_Lq_split (Lq : P × F →L[ℝ] F) (a : P) (f : F) : Lq (a, f) = Lq (a, 0) + Lq (0, f) + Lq (0, f) := by
  have h : (a, f) = (a, 0) + (0, f) := by simp
  rw [h, map_add]

omit [CompleteSpace P] [CompleteSpace F] in
theorem wrong_psiPEquiv_coe (Lq : P × F →L[ℝ] F) (Cf : F ≃L[ℝ] F) (hCf : ∀ f, Cf f = Lq (0, f)) :
    (psiPEquiv Lq Cf hCf : P × F →L[ℝ] P × F) = (fst ℝ P F).prod (-Lq) := by
  ext s <;> simp [psiPEquiv]

omit [CompleteSpace E] in
/-- The implicit function theorem for r_H(p, f) = 0 in f, when I − G h′ is invertible. -/
theorem wrong_lemmaR_exists {Φ : E × F → E × F} {T : E × F →L[ℝ] E × F} (Q : F ≃L[ℝ] F)
    (hQ : ∀ y, Q y = THH T y) (hΦ : ContDiffAt ℝ 1 Φ 0) (h0 : Φ 0 = 0) (hT : HasFDerivAt Φ T 0)
    {S1 : P × F → E} {SH : P × F → F} {S1' : P × F →L[ℝ] E} {SH' : P × F →L[ℝ] F} {p₀ : P} {f₀ : F}
    (hS1c : ContDiffAt ℝ 1 S1 (p₀, f₀)) (hSHc : ContDiffAt ℝ 1 SH (p₀, f₀))
    (hS1 : HasFDerivAt S1 S1' (p₀, f₀)) (hSH : HasFDerivAt SH SH' (p₀, f₀))
    (h1 : S1 (p₀, f₀) = 0) (hH : SH (p₀, f₀) = 0)
    (De : F ≃L[ℝ] F) (hD : (De : F →L[ℝ] F) = SH' ∘L inr ℝ P F)
    (W : E ≃L[ℝ] E) (hW : (W : E →L[ℝ] E) = ContinuousLinearMap.id ℝ E - Gmap S1' De ∘L hDeriv T Q) :
    ∃ (φ : P → F) (φ' : P →L[ℝ] F), HasFDerivAt φ φ' p₀ ∧ φ p₀ = f₀ ∧
      ∀ᶠ p in 𝓝 p₀, (Φ (S1 (p, φ p), SH (p, φ p))).1 = 0 := by
  have hs0 : (S1 (p₀, f₀), SH (p₀, f₀)) = 0 := by rw [h1, hH]; rfl
  have hpair : HasFDerivAt (fun s => (S1 s, SH s)) (S1'.prod SH') (p₀, f₀) := hS1.prodMk hSH
  have hT' : HasFDerivAt Φ T (S1 (p₀, f₀), SH (p₀, f₀)) := by rw [hs0]; exact hT
  have hΦ' : ContDiffAt ℝ 1 Φ (S1 (p₀, f₀), SH (p₀, f₀)) := by rw [hs0]; exact hΦ
  have hc : HasFDerivAt (fun s => Φ (S1 s, SH s)) (T ∘L (S1'.prod SH')) (p₀, f₀) :=
    HasFDerivAt.comp (g := Φ) (p₀, f₀) hT' hpair
  set Lq : P × F →L[ℝ] F := snd ℝ E F ∘L T ∘L (S1'.prod SH') with hLq
  have hΨd : HasFDerivAt (PsiP Φ S1 SH) ((fst ℝ P F).prod Lq) (p₀, f₀) :=
    (hasFDerivAt_fst).prodMk ((snd ℝ E F).hasFDerivAt.comp (p₀, f₀) hc)
  set B : F →L[ℝ] E := S1' ∘L inr ℝ P F with hB
  set h' : E →L[ℝ] F := hDeriv T Q with hh'
  have hW' : ∀ x, W x = x - B (De.symm (h' x)) := by
    intro x
    have := DFunLike.congr_fun hW x
    simpa [Gmap, hB, hh'] using this
  set Cf := fiberEquiv B De Q h' W hW' with hCfdef
  have hCf : ∀ f, Cf f = Lq (0, f) := by
    intro f
    have e1 : SH' (0, f) = De f := by
      have := DFunLike.congr_fun hD f
      simpa using this.symm
    have e2 : Q (h' (B f)) = -(TH1 T (S1' (0, f))) := by
      simp [hh', hB, hDeriv_apply]
    have e3 : Lq (0, f) = TH1 T (S1' (0, f)) + THH T (SH' (0, f)) := by
      simp [hLq, T_apply]
    rw [hCfdef, fiberEquiv_apply, map_sub, e2, e3, e1, hQ (De f)]
    abel
  have hΨd' : HasFDerivAt (PsiP Φ S1 SH) (psiPEquiv Lq Cf hCf : P × F →L[ℝ] P × F) (p₀, f₀) := by
    rw [psiPEquiv_coe]; exact hΨd
  have hΨc : ContDiffAt ℝ 1 (PsiP Φ S1 SH) (p₀, f₀) :=
    contDiffAt_fst.prodMk (contDiffAt_snd.comp (p₀, f₀) (ContDiffAt.comp (p₀, f₀) hΦ' (hS1c.prodMk hSHc)))
  have hn : (1 : WithTop ℕ∞) ≠ 0 := one_ne_zero
  have hS : HasStrictFDerivAt (PsiP Φ S1 SH) (psiPEquiv Lq Cf hCf : P × F →L[ℝ] P × F) (p₀, f₀) :=
    hΨc.hasStrictFDerivAt' hΨd' hn
  set L := hΨc.localInverse hΨd' hn with hL
  have hΨ0 : PsiP Φ S1 SH (p₀, f₀) = (p₀, 0) := by
    show (p₀, (Φ (S1 (p₀, f₀), SH (p₀, f₀))).2) = (p₀, 0)
    rw [hs0, h0]; rfl
  have hL0 : L (PsiP Φ S1 SH (p₀, f₀)) = (p₀, f₀) := hΨc.localInverse_apply_image hΨd' hn
  have hLd : HasFDerivAt L ((psiPEquiv Lq Cf hCf).symm : P × F →L[ℝ] P × F) (PsiP Φ S1 SH (p₀, f₀)) :=
    hS.to_localInverse.hasFDerivAt
  have hright : ∀ᶠ y in 𝓝 (PsiP Φ S1 SH (p₀, f₀)), PsiP Φ S1 SH (L y) = y := hS.eventually_right_inverse
  rw [hΨ0] at hL0 hLd hright
  have hpair' : HasFDerivAt (fun x : P => (x, (0 : F))) ((ContinuousLinearMap.id ℝ P).prod 0) p₀ :=
    (hasFDerivAt_id p₀).prodMk (hasFDerivAt_const (0 : F) p₀)
  refine ⟨fun p => (L (p, 0)).2,
    snd ℝ P F ∘L ((psiPEquiv Lq Cf hCf).symm : P × F →L[ℝ] P × F) ∘L (ContinuousLinearMap.id ℝ P).prod 0,
    ?_, ?_, ?_⟩
  · have h2 : HasFDerivAt (fun x : P => L (x, 0)) (((psiPEquiv Lq Cf hCf).symm : P × F →L[ℝ] P × F).comp
        ((ContinuousLinearMap.id ℝ P).prod 0)) p₀ := HasFDerivAt.comp (g := L) p₀ hLd hpair'
    exact (snd ℝ P F).hasFDerivAt.comp p₀ h2
  · show (L (p₀, 0)).2 = f₀
    rw [hL0]
  · have hc' : Tendsto (fun p : P => (p, (0 : F))) (𝓝 p₀) (𝓝 (p₀, 0)) :=
      (continuous_id.prodMk continuous_const).tendsto p₀
    filter_upwards [hc'.eventually hright] with p hp
    have h3 : (Φ (S1 (L (p, 0)), SH (L (p, 0)))).2 = 0 := congrArg Prod.snd hp
    have h4 : (L (p, 0)).1 = p := congrArg Prod.fst hp
    have h5 : L (p, 0) = (p, (L (p, 0)).2) := Prod.ext h4 rfl
    show (Φ (S1 (p, (L (p, 0)).2), SH (p, (L (p, 0)).2))).2 = 0
    rw [← h5]
    exact h3

variable [FiniteDimensional ℝ E]

/-- Lemma R's parts 1 and 2 without a given f^r: the constrained solution exists, and the derivative of r₁ along
it is T̃ W⁻¹ J. -/
theorem wrong_lemmaR_full {Φ : E × F → E × F} {T : E × F →L[ℝ] E × F} (Q : F ≃L[ℝ] F)
    (hQ : ∀ y, Q y = THH T y) (hΦ : ContDiffAt ℝ 1 Φ 0) (h0 : Φ 0 = 0) (hT : HasFDerivAt Φ T 0)
    (hTinj : Function.Injective T)
    {S1 : P × F → E} {SH : P × F → F} {S1' : P × F →L[ℝ] E} {SH' : P × F →L[ℝ] F} {p₀ : P} {f₀ : F}
    (hS1c : ContDiffAt ℝ 1 S1 (p₀, f₀)) (hSHc : ContDiffAt ℝ 1 SH (p₀, f₀))
    (hS1 : HasFDerivAt S1 S1' (p₀, f₀)) (hSH : HasFDerivAt SH SH' (p₀, f₀))
    (h1 : S1 (p₀, f₀) = 0) (hH : SH (p₀, f₀) = 0)
    (De : F ≃L[ℝ] F) (hD : (De : F →L[ℝ] F) = SH' ∘L inr ℝ P F)
    (W : E ≃L[ℝ] E) (hW : (W : E →L[ℝ] E) = ContinuousLinearMap.id ℝ E - Gmap S1' De ∘L hDeriv T Q) :
    ∃ (φ : P → F) (φ' : P →L[ℝ] F), HasFDerivAt φ φ' p₀ ∧ φ p₀ = f₀ ∧
      (∀ᶠ p in 𝓝 p₀, (Φ (S1 (p, φ p), SH (p, φ p))).2 = 0) ∧
      HasFDerivAt (fun p => (Φ (S1 (p, φ p), SH (p, φ p))).1)
        (schur T Q ∘L Jmap S1' SH' De) p₀ := by
  obtain ⟨φ, φ', hφ, hφ0, hcons⟩ := lemmaR_exists Q hQ hΦ h0 hT hS1c hSHc hS1 hSH h1 hH De hD W hW
  exact ⟨φ, φ', hφ, hφ0, hcons,
    lemmaR_jacobian Q hQ hΦ h0 hT hTinj hS1 hSH h1 hH De hD hφ hφ0 hcons W hW⟩

end main

end

end DSS.LemmaRExist
