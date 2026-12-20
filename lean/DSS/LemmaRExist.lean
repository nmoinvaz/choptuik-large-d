import DSS.LemmaRJac

/-!
# Lemma R, the existence of f^r (proof/B_tail_M7.md §6, part 2; proof/FORMAL.md row 27; #1310)

Notation of `LemmaRLocal` and `LemmaRJac`. The note's part 2 takes a differentiable f^r with r_H(p, f^r(p)) = 0
near the zero and says it exists when I − G h′ is invertible. This file proves that.

Here r_H(p, f) = (Φ (Ŝ₁(p, f), Ŝ_H(p, f))).2, with Ŝ and Φ C¹ at the zero, B = ∂_fŜ₁, D = ∂_fŜ_H (invertible,
`De`), G = B D⁻¹, h′ = −T_HH⁻¹ T_H1 and W = I − G h′ (invertible).

* `alg_left`, `alg_right`, `fiberEquiv`: the operator form of the Sylvester step. T_HH (D − h′ B) = T_HH (I − h′ G) D
  is invertible, with inverse D⁻¹ (I + h′ W⁻¹ G) T_HH⁻¹ (the matrix form is `LemmaRAlg.sylvester_unit`).
* `fiber_apply`: ∂_f r_H = T_H1 B + T_HH D = T_HH (D − h′ B).
* `lemmaR_exists`: there is φ : P → F, differentiable at p₀, with φ p₀ = f₀ and r_H(p, φ p) = 0 for p near p₀
  (the implicit function theorem, through the inverse function theorem for (p, f) ↦ (p, r_H(p, f))).
* `lemmaR_full`: with `LemmaRJac.lemmaR_jacobian`, that φ has p ↦ r₁(p, φ p) of derivative T̃ W⁻¹ J at p₀, with
  no f^r given.

Beyond the note's text these assume that Ŝ is C¹ at the zero (not only differentiable) and that P, E, F are
complete.
-/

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
theorem alg_left (u : F) :
    De.symm ((De u - h' (B u)) + h' (W.symm (B (De.symm (De u - h' (B u)))))) = u := by
  have h1 : B (De.symm (De u - h' (B u))) = W (B u) := by
    rw [hW (B u), map_sub, ContinuousLinearEquiv.symm_apply_apply]
    rw [map_sub]
  rw [h1, ContinuousLinearEquiv.symm_apply_apply]
  simp

/-- Right inverse: (D − h′B) D⁻¹ (z + h′ W⁻¹ B D⁻¹ z) = z. -/
theorem alg_right (z : F) :
    De (De.symm (z + h' (W.symm (B (De.symm z))))) - h' (B (De.symm (z + h' (W.symm (B (De.symm z)))))) = z := by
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

/-- The operator form of the Sylvester step: T_HH (D − h′B) is invertible when W = I − B D⁻¹ h′ is. -/
def fiberEquiv (B : F →L[ℝ] E) (De : F ≃L[ℝ] F) (Q : F ≃L[ℝ] F) (h' : E →L[ℝ] F) (W : E ≃L[ℝ] E)
    (hW : ∀ x, W x = x - B (De.symm (h' x))) : F ≃L[ℝ] F :=
  ContinuousLinearEquiv.equivOfInverse
    ((Q : F →L[ℝ] F) ∘L ((De : F →L[ℝ] F) - h' ∘L B))
    ((((De.symm : F →L[ℝ] F) + (De.symm : F →L[ℝ] F) ∘L h' ∘L (W.symm : E →L[ℝ] E) ∘L B ∘L
      (De.symm : F →L[ℝ] F))) ∘L (Q.symm : F →L[ℝ] F))
    (by
      intro u
      have := alg_left B De h' W hW u
      simpa [map_add] using this)
    (by
      intro y
      have h := alg_right B De h' W hW (Q.symm y)
      have hv : ((De.symm : F →L[ℝ] F) + (De.symm : F →L[ℝ] F) ∘L h' ∘L (W.symm : E →L[ℝ] E) ∘L B ∘L
          (De.symm : F →L[ℝ] F)) (Q.symm y) =
          De.symm (Q.symm y + h' (W.symm (B (De.symm (Q.symm y))))) := by
        simp [map_add]
      simp only [comp_apply, ContinuousLinearEquiv.coe_coe]
      rw [hv]
      simp only [sub_apply, comp_apply, ContinuousLinearEquiv.coe_coe]
      rw [h]
      simp)

/-- ∂_f r_H = T_H1 B + T_HH D, as the map `fiberEquiv`. -/
theorem fiberEquiv_apply (B : F →L[ℝ] E) (De : F ≃L[ℝ] F) (Q : F ≃L[ℝ] F) (h' : E →L[ℝ] F) (W : E ≃L[ℝ] E)
    (hW : ∀ x, W x = x - B (De.symm (h' x))) (f : F) :
    fiberEquiv B De Q h' W hW f = Q (De f - h' (B f)) := rfl

section main

variable [CompleteSpace P] [CompleteSpace E] [CompleteSpace F]

/-- (p, f) ↦ (p, r_H(p, f)) with r_H = (Φ (Ŝ₁, Ŝ_H)).2. -/
def PsiP (Φ : E × F → E × F) (S1 : P × F → E) (SH : P × F → F) (s : P × F) : P × F :=
  (s.1, (Φ (S1 s, SH s)).2)

omit [CompleteSpace P] [CompleteSpace F] in
theorem Lq_split (Lq : P × F →L[ℝ] F) (a : P) (f : F) : Lq (a, f) = Lq (a, 0) + Lq (0, f) := by
  have h : (a, f) = (a, 0) + (0, f) := by simp
  rw [h, map_add]

/-- The derivative of (p, f) ↦ (p, r_H(p, f)): (a, f) ↦ (a, L (a, 0) + C f) with C = ∂_f r_H invertible. -/
def psiPEquiv (Lq : P × F →L[ℝ] F) (Cf : F ≃L[ℝ] F) (hCf : ∀ f, Cf f = Lq (0, f)) : (P × F) ≃L[ℝ] (P × F) :=
  ContinuousLinearEquiv.equivOfInverse
    ((fst ℝ P F).prod Lq)
    ((fst ℝ P F).prod ((Cf.symm : F →L[ℝ] F) ∘L (snd ℝ P F - (Lq ∘L inl ℝ P F) ∘L fst ℝ P F)))
    (by
      rintro ⟨a, f⟩
      have h := Lq_split Lq a f
      simp only [prod_apply, comp_apply, sub_apply, coe_fst', coe_snd', inl_apply, ContinuousLinearEquiv.coe_coe]
      rw [h, ← hCf f]
      simp)
    (by
      rintro ⟨a, b⟩
      simp only [prod_apply, comp_apply, sub_apply, coe_fst', coe_snd', inl_apply, ContinuousLinearEquiv.coe_coe]
      rw [Lq_split Lq a, ← hCf]
      simp)

omit [CompleteSpace P] [CompleteSpace F] in
theorem psiPEquiv_coe (Lq : P × F →L[ℝ] F) (Cf : F ≃L[ℝ] F) (hCf : ∀ f, Cf f = Lq (0, f)) :
    (psiPEquiv Lq Cf hCf : P × F →L[ℝ] P × F) = (fst ℝ P F).prod Lq := by
  ext s <;> simp [psiPEquiv]

omit [CompleteSpace E] in
/-- The implicit function theorem for r_H(p, f) = 0 in f, when I − G h′ is invertible. -/
theorem lemmaR_exists {Φ : E × F → E × F} {T : E × F →L[ℝ] E × F} (Q : F ≃L[ℝ] F)
    (hQ : ∀ y, Q y = THH T y) (hΦ : ContDiffAt ℝ 1 Φ 0) (h0 : Φ 0 = 0) (hT : HasFDerivAt Φ T 0)
    {S1 : P × F → E} {SH : P × F → F} {S1' : P × F →L[ℝ] E} {SH' : P × F →L[ℝ] F} {p₀ : P} {f₀ : F}
    (hS1c : ContDiffAt ℝ 1 S1 (p₀, f₀)) (hSHc : ContDiffAt ℝ 1 SH (p₀, f₀))
    (hS1 : HasFDerivAt S1 S1' (p₀, f₀)) (hSH : HasFDerivAt SH SH' (p₀, f₀))
    (h1 : S1 (p₀, f₀) = 0) (hH : SH (p₀, f₀) = 0)
    (De : F ≃L[ℝ] F) (hD : (De : F →L[ℝ] F) = SH' ∘L inr ℝ P F)
    (W : E ≃L[ℝ] E) (hW : (W : E →L[ℝ] E) = ContinuousLinearMap.id ℝ E - Gmap S1' De ∘L hDeriv T Q) :
    ∃ (φ : P → F) (φ' : P →L[ℝ] F), HasFDerivAt φ φ' p₀ ∧ φ p₀ = f₀ ∧
      ∀ᶠ p in 𝓝 p₀, (Φ (S1 (p, φ p), SH (p, φ p))).2 = 0 := by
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
theorem lemmaR_full {Φ : E × F → E × F} {T : E × F →L[ℝ] E × F} (Q : F ≃L[ℝ] F)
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
        (schur T Q ∘L (W.symm : E →L[ℝ] E) ∘L Jmap S1' SH' De) p₀ := by
  obtain ⟨φ, φ', hφ, hφ0, hcons⟩ := lemmaR_exists Q hQ hΦ h0 hT hS1c hSHc hS1 hSH h1 hH De hD W hW
  exact ⟨φ, φ', hφ, hφ0, hcons,
    lemmaR_jacobian Q hQ hΦ h0 hT hTinj hS1 hSH h1 hH De hD hφ hφ0 hcons W hW⟩

end main

section control

/-- E = F = P = ℝ, Φ (x, y) = (x, y + x) (T_H1 = T_HH = 1, h′ = −1), Ŝ (p, f) = (p − f, f) (B = −1, D = 1, so
G h′ = 1 and W = I − G h′ = 0). Then r_H (p, f) = p. -/
def ctlΦ (s : ℝ × ℝ) : ℝ × ℝ := (s.1, s.2 + s.1)

def ctlS1 (s : ℝ × ℝ) : ℝ := s.1 - s.2

def ctlSH (s : ℝ × ℝ) : ℝ := s.2

/-- Control: with W singular there is no f^r, however the rest of the hypotheses hold. -/
theorem control_no_fr :
    ¬ ∃ φ : ℝ → ℝ, ∀ᶠ p in 𝓝 (0 : ℝ), (ctlΦ (ctlS1 (p, φ p), ctlSH (p, φ p))).2 = 0 := by
  rintro ⟨φ, h⟩
  have h0 : ∀ᶠ p in 𝓝 (0 : ℝ), p = 0 := by
    refine h.mono fun p hp => ?_
    simp only [ctlΦ, ctlS1, ctlSH] at hp
    linarith
  obtain ⟨ε, hε, h1⟩ := Metric.eventually_nhds_iff.mp h0
  have h2 := h1 (y := ε / 2) (by rw [Real.dist_eq, sub_zero, abs_of_pos (half_pos hε)]; linarith)
  linarith

/-- Control: the inverse of I − h′G is not I + h′G (here h′ = −1, G = 1: (1 + 1)(1 − 1) = 0 ≠ 1). -/
theorem control_inverse : ¬ ((1 : ℝ) - (-1) * 1) * (1 + (-1) * 1) = 1 := by norm_num

end control

end

end DSS.LemmaRExist
