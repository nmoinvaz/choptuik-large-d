import DSS.LemmaRLocal

/-!
# Lemma R, the Jacobian identity (proof/B_tail_M7.md §6, parts 2 and 3; proof/FORMAL.md row 27; #1309)

Notation of `LemmaRLocal`. P is the outer-parameter space, F the space of the inner unknowns f (dim f = dim of the
H rows), E the harmonic-1 rows. Ŝ = (S₁, S_H) : P × F → E × F with derivative blocks A = ∂_pS₁, B = ∂_fS₁, C = ∂_pS_H,
D = ∂_fS_H (D invertible, `De`), G = B D⁻¹ (`Gmap`), J = A − G C (`Jmap`, the Jacobian of s_M), h′ = `hDeriv T Q`.

* `jac_alg`: from a = A + B f′ and C + D f′ = h′ a, a = J + G h′ a.
* `jac_inv`: and, with W = I − G h′ invertible, a = W⁻¹ J.
* `lemmaR_jacobian` (part 2): if f^r : P → F is differentiable at p₀ with f^r(p₀) = f₀ (the zero), Ŝ is differentiable
  at (p₀, f₀) with Ŝ(p₀, f₀) = 0, and r_H(p, f^r(p)) = 0 for p near p₀, then p ↦ r₁(p, f^r(p)) has derivative
  T̃ W⁻¹ J at p₀ (r = Φ ∘ Ŝ).
* `lemmaR_part3`: for K = T DŜ and f′ with K_H(dp, f′ dp) = 0, K₁(dp, f′ dp) = T̃ W⁻¹ J dp (no calculus).
* `simple_iff`: for P = E, T̃ W⁻¹ J is bijective iff J is, so the zero is simple for one iff for the other.
* `constraint_equiv`: D − h′B = (I − h′ G) D, so the constraint Ŝ_H − h(Ŝ₁) = 0 can be solved for f exactly when
  I − G h′ is invertible (the note's hypothesis; the matrix form is `LemmaRAlg.constraint_unit`).

Beyond the note's text these assume that T is injective, T_HH is invertible (Q), D is invertible, and that a
differentiable f^r with r_H(p, f^r(p)) = 0 is given; the existence of f^r is not proved here.
-/

namespace DSS.LemmaRJac

open Filter Topology ContinuousLinearMap DSS.LemmaRLocal

noncomputable section

variable {E F P : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] [NormedAddCommGroup F] [NormedSpace ℝ F]
  [NormedAddCommGroup P] [NormedSpace ℝ P]

/-- G = ∂_fS₁ (∂_fS_H)⁻¹. -/
def Gmap (S1' : P × F →L[ℝ] E) (De : F ≃L[ℝ] F) : F →L[ℝ] E :=
  (S1' ∘L inr ℝ P F) ∘L (De.symm : F →L[ℝ] F)

/-- J = ∂_pS₁ − G ∂_pS_H, the Jacobian of s_M. -/
def Jmap (S1' : P × F →L[ℝ] E) (SH' : P × F →L[ℝ] F) (De : F ≃L[ℝ] F) : P →L[ℝ] E :=
  S1' ∘L inl ℝ P F - Gmap S1' De ∘L (SH' ∘L inl ℝ P F)

theorem comp_graph {X : Type*} [NormedAddCommGroup X] [NormedSpace ℝ X] (L : P × F →L[ℝ] X) (φ' : P →L[ℝ] F) :
    L ∘L (ContinuousLinearMap.id ℝ P).prod φ' = L ∘L inl ℝ P F + (L ∘L inr ℝ P F) ∘L φ' := by
  ext p
  simp [← map_add]

/-- From a = A + B f′ and C + D f′ = h′ a: a = J + G h′ a. -/
theorem jac_alg (A : P →L[ℝ] E) (B : F →L[ℝ] E) (C : P →L[ℝ] F) (De : F ≃L[ℝ] F) (h' : E →L[ℝ] F)
    (φ' : P →L[ℝ] F) (a : P →L[ℝ] E) (ha : a = A + B ∘L φ')
    (hc : C + (De : F →L[ℝ] F) ∘L φ' = h' ∘L a) :
    a = (A - ((B ∘L (De.symm : F →L[ℝ] F)) ∘L C)) + ((B ∘L (De.symm : F →L[ℝ] F)) ∘L h') ∘L a := by
  ext p
  have h1 := DFunLike.congr_fun hc p
  have h2 := DFunLike.congr_fun ha p
  simp only [add_apply, comp_apply, ContinuousLinearEquiv.coe_coe] at h1 h2
  have hφ : φ' p = De.symm (h' (a p) - C p) := by
    rw [ContinuousLinearEquiv.eq_symm_apply, ← h1]
    abel
  simp only [add_apply, sub_apply, comp_apply, ContinuousLinearEquiv.coe_coe]
  conv_lhs => rw [h2, hφ]
  rw [map_sub, map_sub]
  abel

/-- With W = I − G h′ invertible (as `W`), a = W⁻¹ J. -/
theorem jac_inv (A : P →L[ℝ] E) (B : F →L[ℝ] E) (C : P →L[ℝ] F) (De : F ≃L[ℝ] F) (h' : E →L[ℝ] F)
    (φ' : P →L[ℝ] F) (a : P →L[ℝ] E) (ha : a = A + B ∘L φ')
    (hc : C + (De : F →L[ℝ] F) ∘L φ' = h' ∘L a) (W : E ≃L[ℝ] E)
    (hW : (W : E →L[ℝ] E) = ContinuousLinearMap.id ℝ E - (B ∘L (De.symm : F →L[ℝ] F)) ∘L h') :
    a = (W.symm : E →L[ℝ] E) ∘L (A - ((B ∘L (De.symm : F →L[ℝ] F)) ∘L C)) := by
  have h := jac_alg A B C De h' φ' a ha hc
  ext p
  rw [comp_apply, ContinuousLinearEquiv.coe_coe, ContinuousLinearEquiv.eq_symm_apply]
  have hWa : W (a p) = a p - (((B ∘L (De.symm : F →L[ℝ] F)) ∘L h') ∘L a) p := by
    have := DFunLike.congr_fun hW (a p)
    simpa using this
  rw [hWa]
  have := DFunLike.congr_fun h p
  simp only [add_apply, sub_apply, comp_apply, ContinuousLinearEquiv.coe_coe] at this ⊢
  rw [sub_eq_iff_eq_add]
  nth_rewrite 1 [this]
  abel

/-- The f-derivative of Ŝ_H − h(Ŝ₁) is D − h′B = (I − h′G) D. -/
theorem constraint_equiv (B : F →L[ℝ] E) (De : F ≃L[ℝ] F) (h' : E →L[ℝ] F) :
    (De : F →L[ℝ] F) - h' ∘L B = (ContinuousLinearMap.id ℝ F - h' ∘L (B ∘L (De.symm : F →L[ℝ] F))) ∘L
      (De : F →L[ℝ] F) := by
  ext f
  simp

/-- The graph-direction identity: with a = S₁′ (id, φ′) and C + D φ′ = h′ a, a = W⁻¹ J. -/
theorem graph_inv (S1' : P × F →L[ℝ] E) (SH' : P × F →L[ℝ] F) (De : F ≃L[ℝ] F)
    (hD : (De : F →L[ℝ] F) = SH' ∘L inr ℝ P F) (h' : E →L[ℝ] F) (φ' : P →L[ℝ] F) (W : E ≃L[ℝ] E)
    (hW : (W : E →L[ℝ] E) = ContinuousLinearMap.id ℝ E - Gmap S1' De ∘L h')
    (hc : SH' ∘L inl ℝ P F + (SH' ∘L inr ℝ P F) ∘L φ' = h' ∘L (S1' ∘L (ContinuousLinearMap.id ℝ P).prod φ')) :
    S1' ∘L (ContinuousLinearMap.id ℝ P).prod φ' = (W.symm : E →L[ℝ] E) ∘L Jmap S1' SH' De := by
  refine jac_inv (S1' ∘L inl ℝ P F) (S1' ∘L inr ℝ P F) (SH' ∘L inl ℝ P F) De h' φ' _ (comp_graph S1' φ') ?_ W ?_
  · rw [hD]; exact hc
  · rw [hW]; rfl

/-- Part 3: for K = T DŜ and f′ with K_H(dp, f′ dp) = 0 for all dp, K₁(dp, f′ dp) = T̃ W⁻¹ J dp. -/
theorem lemmaR_part3 (T : E × F →L[ℝ] E × F) (Q : F ≃L[ℝ] F) (hQ : ∀ y, Q y = THH T y)
    (S1' : P × F →L[ℝ] E) (SH' : P × F →L[ℝ] F) (De : F ≃L[ℝ] F) (hD : (De : F →L[ℝ] F) = SH' ∘L inr ℝ P F)
    (φ' : P →L[ℝ] F)
    (hK : snd ℝ E F ∘L (T ∘L (S1'.prod SH')) ∘L (ContinuousLinearMap.id ℝ P).prod φ' = 0)
    (W : E ≃L[ℝ] E)
    (hW : (W : E →L[ℝ] E) = ContinuousLinearMap.id ℝ E - Gmap S1' De ∘L hDeriv T Q) :
    fst ℝ E F ∘L (T ∘L (S1'.prod SH')) ∘L (ContinuousLinearMap.id ℝ P).prod φ' =
      schur T Q ∘L (W.symm : E →L[ℝ] E) ∘L Jmap S1' SH' De := by
  have hy : ∀ p, SH' (p, φ' p) = hDeriv T Q (S1' (p, φ' p)) := by
    intro p
    have h1 := DFunLike.congr_fun hK p
    simp only [comp_apply, prod_apply, zero_apply, id_apply] at h1
    rw [T_apply] at h1
    have h2 : TH1 T (S1' (p, φ' p)) + THH T (SH' (p, φ' p)) = 0 := h1
    rw [hDeriv_apply, ← map_neg, ContinuousLinearEquiv.eq_symm_apply, hQ]
    exact eq_neg_of_add_eq_zero_right h2
  have hc : SH' ∘L (ContinuousLinearMap.id ℝ P).prod φ' = hDeriv T Q ∘L (S1' ∘L (ContinuousLinearMap.id ℝ P).prod φ') := by
    ext p
    exact hy p
  have hg := graph_inv S1' SH' De hD (hDeriv T Q) φ' W hW (by rw [← comp_graph]; exact hc)
  have hL : fst ℝ E F ∘L (T ∘L (S1'.prod SH')) ∘L (ContinuousLinearMap.id ℝ P).prod φ' =
      schur T Q ∘L (S1' ∘L (ContinuousLinearMap.id ℝ P).prod φ') := by
    ext p
    have h3 := hy p
    simp only [comp_apply, prod_apply, id_apply]
    rw [T_apply, h3, hDeriv_apply, schur_apply]
    simp [sub_eq_add_neg]
  rw [hL, hg]

variable [CompleteSpace E] [CompleteSpace F] [FiniteDimensional ℝ E]

/-- Part 2: D_p(r₁ on {r_H = 0}) = T̃ (I − G h′)⁻¹ J_s at the zero. -/
theorem lemmaR_jacobian {Φ : E × F → E × F} {T : E × F →L[ℝ] E × F} (Q : F ≃L[ℝ] F)
    (hQ : ∀ y, Q y = THH T y) (hΦ : ContDiffAt ℝ 1 Φ 0) (h0 : Φ 0 = 0) (hT : HasFDerivAt Φ T 0)
    (hTinj : Function.Injective T)
    {S1 : P × F → E} {SH : P × F → F} {S1' : P × F →L[ℝ] E} {SH' : P × F →L[ℝ] F} {p₀ : P} {f₀ : F}
    (hS1 : HasFDerivAt S1 S1' (p₀, f₀)) (hSH : HasFDerivAt SH SH' (p₀, f₀))
    (h1 : S1 (p₀, f₀) = 0) (hH : SH (p₀, f₀) = 0)
    (De : F ≃L[ℝ] F) (hD : (De : F →L[ℝ] F) = SH' ∘L inr ℝ P F)
    {φ : P → F} {φ' : P →L[ℝ] F} (hφ : HasFDerivAt φ φ' p₀) (hφ0 : φ p₀ = f₀)
    (hcons : ∀ᶠ p in 𝓝 p₀, (Φ (S1 (p, φ p), SH (p, φ p))).2 = 0)
    (W : E ≃L[ℝ] E) (hW : (W : E →L[ℝ] E) = ContinuousLinearMap.id ℝ E - Gmap S1' De ∘L hDeriv T Q) :
    HasFDerivAt (fun p => (Φ (S1 (p, φ p), SH (p, φ p))).1)
      (schur T Q ∘L (W.symm : E →L[ℝ] E) ∘L Jmap S1' SH' De) p₀ := by
  obtain ⟨h, τ, -, hh0, hhd, -, hτ0, hτd, hgr, -⟩ := tau_exists Q hQ hΦ h0 hT hTinj
  have hpair : HasFDerivAt (fun p : P => (p, φ p)) ((ContinuousLinearMap.id ℝ P).prod φ') p₀ :=
    (hasFDerivAt_id p₀).prodMk hφ
  have hS1' : HasFDerivAt S1 S1' (p₀, φ p₀) := by rw [hφ0]; exact hS1
  have hSH' : HasFDerivAt SH SH' (p₀, φ p₀) := by rw [hφ0]; exact hSH
  have hA : HasFDerivAt (fun p => S1 (p, φ p)) (S1' ∘L (ContinuousLinearMap.id ℝ P).prod φ') p₀ :=
    HasFDerivAt.comp (g := S1) p₀ hS1' hpair
  have hC : HasFDerivAt (fun p => SH (p, φ p)) (SH' ∘L (ContinuousLinearMap.id ℝ P).prod φ') p₀ :=
    HasFDerivAt.comp (g := SH) p₀ hSH' hpair
  have hs : ContinuousAt (fun p => (S1 (p, φ p), SH (p, φ p))) p₀ := hA.continuousAt.prodMk hC.continuousAt
  have hs0 : (S1 (p₀, φ p₀), SH (p₀, φ p₀)) = 0 := by
    rw [hφ0, h1, hH]; rfl
  have hgr' : ∀ᶠ p in 𝓝 p₀, ((Φ (S1 (p, φ p), SH (p, φ p))).2 = 0 ↔ SH (p, φ p) = h (S1 (p, φ p))) ∧
      ((Φ (S1 (p, φ p), SH (p, φ p))).2 = 0 → (Φ (S1 (p, φ p), SH (p, φ p))).1 = τ (S1 (p, φ p))) := by
    have : ∀ᶠ s in 𝓝 (S1 (p₀, φ p₀), SH (p₀, φ p₀)),
        ((Φ s).2 = 0 ↔ s.2 = h s.1) ∧ ((Φ s).2 = 0 → (Φ s).1 = τ s.1) := by
      rw [hs0]; exact hgr
    exact hs.tendsto.eventually this
  have hev : ∀ᶠ p in 𝓝 p₀, h (S1 (p, φ p)) = SH (p, φ p) := by
    filter_upwards [hgr', hcons] with p hp hc
    exact (hp.1.mp hc).symm
  have hh' : HasFDerivAt (fun p => h (S1 (p, φ p)))
      (hDeriv T Q ∘L (S1' ∘L (ContinuousLinearMap.id ℝ P).prod φ')) p₀ :=
    HasFDerivAt.comp (g := h) p₀ (by rw [hφ0, h1]; exact hhd) hA
  have hcc : SH' ∘L (ContinuousLinearMap.id ℝ P).prod φ' =
      hDeriv T Q ∘L (S1' ∘L (ContinuousLinearMap.id ℝ P).prod φ') :=
    (hC.congr_of_eventuallyEq hev).unique hh'
  have hg := graph_inv S1' SH' De hD (hDeriv T Q) φ' W hW (by rw [← comp_graph]; exact hcc)
  have hτ' : HasFDerivAt τ (schur T Q) (S1 (p₀, φ p₀)) := by rw [hφ0, h1]; exact hτd
  have hr := HasFDerivAt.comp (g := τ) p₀ hτ' hA
  rw [hg] at hr
  refine hr.congr_of_eventuallyEq ?_
  filter_upwards [hgr', hcons] with p hp hc
  exact hp.2 hc

omit [CompleteSpace E] [FiniteDimensional ℝ E] in
/-- The zero is simple for one iff for the other: for P = E, T̃ W⁻¹ J is bijective iff J is. -/
theorem simple_iff (eT W : E ≃L[ℝ] E) (J : E →L[ℝ] E) :
    Function.Bijective ((eT : E →L[ℝ] E) ∘L (W.symm : E →L[ℝ] E) ∘L J) ↔ Function.Bijective J := by
  have h : ⇑((eT : E →L[ℝ] E) ∘L (W.symm : E →L[ℝ] E) ∘L J) = (eT ∘ W.symm) ∘ ⇑J := rfl
  rw [h]
  exact Function.Bijective.of_comp_iff' (eT.bijective.comp W.symm.bijective) _

end

end DSS.LemmaRJac
