import DSS

/-!
#1309: 32 mutated statements under the proof scripts of the true ones in `DSS/LemmaRAlg.lean`,
`DSS/LemmaRLocal.lean` and `DSS/LemmaRJac.lean` (Lemma R, proof/FORMAL.md row 27). This file must NOT compile.
From `lean/`:

    lake env lean review/MustFail1309.lean     -- exit 1, with 35 errors

It shows that those proof scripts do not close a false goal. Each mutation changes only the statement, as the
`wrong_*` name says: `wrong_x` in namespace N breaks `N.x` (a sign, a dropped Schur term, a dropped W⁻¹, a missing
derivative). Made by the scratch script `mkmf.py`, which copies each true theorem and changes one thing in its
statement. The controls of `LemmaRAlg` and the global counterexample are in their own files' theorems and are broken
here too, as `counterexample_global`.
-/

set_option linter.unusedSectionVars false
set_option autoImplicit false

namespace DSS.LemmaRAlg

noncomputable section

open Matrix
variable {m n : Type*} [Fintype m] [Fintype n] [DecidableEq m] [DecidableEq n]

theorem wrong_det_T_eq (T11 : Matrix m m ℝ) (T1H : Matrix m n ℝ) (TH1 : Matrix n m ℝ) (THH : Matrix n n ℝ)
    (hHH : IsUnit THH.det) :
    (fromBlocks T11 T1H TH1 THH).det = THH.det * T11.det := by
  have : Invertible THH := (isUnit_iff_isUnit_det THH).mpr hHH |>.nonempty_invertible.some
  have := det_fromBlocks₂₂ T11 T1H TH1 THH
  rw [this]
  simp [schur, invOf_eq_nonsing_inv]

theorem wrong_schur_det_ne_zero_iff (T11 : Matrix m m ℝ) (T1H : Matrix m n ℝ) (TH1 : Matrix n m ℝ)
    (THH : Matrix n n ℝ) (hHH : IsUnit THH.det) :
    (fromBlocks T11 T1H TH1 THH).det ≠ 0 ↔ T11.det ≠ 0 := by
  have h0 : THH.det ≠ 0 := hHH.ne_zero
  rw [det_T_eq T11 T1H TH1 THH hHH]
  simp [h0]

theorem wrong_schur_det_ne_zero (T11 : Matrix m m ℝ) (T1H : Matrix m n ℝ) (TH1 : Matrix n m ℝ)
    (THH : Matrix n n ℝ) (hHH : IsUnit THH.det) (hT : (fromBlocks T11 T1H TH1 THH).det ≠ 0) :
    IsUnit T11.det :=
  isUnit_iff_ne_zero.mpr ((schur_det_ne_zero_iff T11 T1H TH1 THH hHH).mp hT)

theorem wrong_sylvester_det (G : Matrix m n ℝ) (h' : Matrix n m ℝ) :
    (1 - G * h').det = (1 + h' * G).det := by
  simpa using Matrix.det_one_sub_mul_comm G h'

theorem wrong_sylvester_unit (G : Matrix m n ℝ) (h' : Matrix n m ℝ) :
    IsUnit (1 - G * h').det ↔ IsUnit (1 + h' * G).det := by
  rw [sylvester_det]

theorem wrong_sylvester_step (B : Matrix m n ℝ) (D : Matrix n n ℝ) (h' : Matrix n m ℝ) (hD : IsUnit D.det) :
    D - h' * B = (1 + h' * (B * D⁻¹)) * D := by
  have hD' : D⁻¹ * D = 1 := Matrix.nonsing_inv_mul D hD
  rw [sub_mul, one_mul, Matrix.mul_assoc, Matrix.mul_assoc, hD', Matrix.mul_one]

theorem wrong_constraint_unit (B : Matrix m n ℝ) (D : Matrix n n ℝ) (h' : Matrix n m ℝ) (hD : IsUnit D.det) :
    IsUnit (D - h' * B).det ↔ IsUnit (1 + (B * D⁻¹) * h').det := by
  rw [sylvester_step B D h' hD, det_mul, IsUnit.mul_iff]
  exact ⟨fun h => (sylvester_unit _ _).mpr h.1, fun h => ⟨(sylvester_unit _ _).mp h, hD⟩⟩

end

end DSS.LemmaRAlg

namespace DSS.LemmaRLocal

noncomputable section

open Filter Topology ContinuousLinearMap
variable {E F : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] [NormedAddCommGroup F] [NormedSpace ℝ F]
  [CompleteSpace E] [CompleteSpace F]

theorem wrong_T_apply (T : E × F →L[ℝ] E × F) (x : E) (y : F) :
    T (x, y) = (T11 T x + T1H T y, TH1 T x - THH T y) := by
  have h : (x, y) = (x, 0) + (0, y) := by simp
  rw [h, map_add]
  simp [T11, T1H, TH1, THH]
  rfl

theorem wrong_schur_apply (T : E × F →L[ℝ] E × F) (Q : F ≃L[ℝ] F) (x : E) :
    schur T Q x = T11 T x + T1H T (Q.symm (TH1 T x)) := by
  simp [schur]

theorem wrong_hDeriv_apply (T : E × F →L[ℝ] E × F) (Q : F ≃L[ℝ] F) (x : E) :
    hDeriv T Q x = Q.symm (TH1 T x) := by
  simp [hDeriv]

theorem wrong_fst_T_graph (T : E × F →L[ℝ] E × F) (h' : E →L[ℝ] F) :
    fst ℝ E F ∘L T ∘L (ContinuousLinearMap.id ℝ E).prod h' = T11 T - T1H T ∘L h' := by
  ext x
  simp [T_apply]

theorem wrong_schur_injective (T : E × F →L[ℝ] E × F) (Q : F ≃L[ℝ] F) (hQ : ∀ y, Q y = THH T y)
    (hT : Function.Injective T) : Function.Injective (T11 T) := by
  rw [injective_iff_map_eq_zero]
  intro x hx
  have h1 : T (x, -(Q.symm (TH1 T x))) = T 0 := by
    rw [T_apply, map_zero]
    refine Prod.ext ?_ ?_
    · simp only [map_neg, Prod.fst_zero]
      rw [schur_apply] at hx
      rw [← sub_eq_add_neg]
      exact hx
    · simp only [map_neg, Prod.snd_zero]
      rw [← hQ, ContinuousLinearEquiv.apply_symm_apply]
      abel
  have := hT h1
  exact (Prod.ext_iff.mp this).1

theorem wrong_schur_equiv [FiniteDimensional ℝ E] (T : E × F →L[ℝ] E × F) (Q : F ≃L[ℝ] F) (hQ : ∀ y, Q y = THH T y)
    (hT : Function.Injective T) : ∃ e : E ≃L[ℝ] E, ∀ x, e x = T11 T x := by
  have hinj := schur_injective T Q hQ hT
  refine ⟨(LinearEquiv.ofInjectiveEndo (schur T Q : E →ₗ[ℝ] E) hinj).toContinuousLinearEquiv, ?_⟩
  intro x
  rfl

theorem wrong_psiEquiv_coe (T : E × F →L[ℝ] E × F) (Q : F ≃L[ℝ] F) (hQ : ∀ y, Q y = THH T y) :
    (psiEquiv T Q hQ : E × F →L[ℝ] E × F) = (fst ℝ E F).prod (snd ℝ E F) := by
  ext s <;> simp [psiEquiv]

theorem wrong_psiEquiv_apply (T : E × F →L[ℝ] E × F) (Q : F ≃L[ℝ] F) (hQ : ∀ y, Q y = THH T y) (x : E) (y : F) :
    psiEquiv T Q hQ (x, y) = (x, TH1 T x - THH T y) := by
  simp [psiEquiv, T_apply]

theorem wrong_psiEquiv_symm_apply (T : E × F →L[ℝ] E × F) (Q : F ≃L[ℝ] F) (hQ : ∀ y, Q y = THH T y) (x : E)
    (z : F) : (psiEquiv T Q hQ).symm (x, z) = (x, Q.symm (z + TH1 T x)) := by
  rw [ContinuousLinearEquiv.symm_apply_eq, psiEquiv_apply, ← hQ, ContinuousLinearEquiv.apply_symm_apply]
  simp

theorem wrong_hasFDerivAt_psi {Φ : E × F → E × F} {T : E × F →L[ℝ] E × F} (hT : HasFDerivAt Φ T 0) :
    HasFDerivAt (psi Φ) ((fst ℝ E F).prod (snd ℝ E F)) 0 :=
  (hasFDerivAt_fst).prodMk ((snd ℝ E F).hasFDerivAt.comp 0 hT)

theorem wrong_contDiffAt_psi {Φ : E × F → E × F} (hΦ : ContDiffAt ℝ 1 Φ 0) : ContDiffAt ℝ 1 (fun s => (Φ s).2) 0 :=
  contDiffAt_fst.prodMk (contDiffAt_snd.comp 0 hΦ)

theorem wrong_graph_exists {Φ : E × F → E × F} {T : E × F →L[ℝ] E × F} (Q : F ≃L[ℝ] F)
    (hQ : ∀ y, Q y = THH T y) (hΦ : ContDiffAt ℝ 1 Φ 0) (h0 : Φ 0 = 0) (hT : HasFDerivAt Φ T 0) :
    ∃ h : E → F, ContDiffAt ℝ 1 h 0 ∧ h 0 = 0 ∧ HasFDerivAt h (-(hDeriv T Q)) 0 ∧
      ∀ᶠ s in 𝓝 (0 : E × F), ((Φ s).2 = 0 ↔ s.2 = h s.1) := by
  have hΨ0 : psi Φ 0 = 0 := by simp [psi, h0]
  have hΨc : ContDiffAt ℝ 1 (psi Φ) 0 := contDiffAt_psi hΦ
  have hΨd : HasFDerivAt (psi Φ) (psiEquiv T Q hQ : E × F →L[ℝ] E × F) 0 := by
    rw [psiEquiv_coe]; exact hasFDerivAt_psi hT
  have hn : (1 : WithTop ℕ∞) ≠ 0 := one_ne_zero
  have hS : HasStrictFDerivAt (psi Φ) (psiEquiv T Q hQ : E × F →L[ℝ] E × F) 0 :=
    hΨc.hasStrictFDerivAt' hΨd hn
  set L := hΨc.localInverse hΨd hn with hL
  have hL0 : L (psi Φ 0) = 0 := hΨc.localInverse_apply_image hΨd hn
  have hLc : ContDiffAt ℝ 1 L (psi Φ 0) := hΨc.to_localInverse hΨd hn
  have hLd : HasFDerivAt L ((psiEquiv T Q hQ).symm : E × F →L[ℝ] E × F) (psi Φ 0) := hS.to_localInverse.hasFDerivAt
  rw [hΨ0] at hL0 hLc hLd
  have hpair : HasFDerivAt (fun x : E => (x, (0 : F))) ((ContinuousLinearMap.id ℝ E).prod 0) 0 :=
    (hasFDerivAt_id (0 : E)).prodMk (hasFDerivAt_const (0 : F) 0)
  have hL0' : L ((0 : E), (0 : F)) = 0 := hL0
  have hLc' : ContDiffAt ℝ 1 L ((0 : E), (0 : F)) := hLc
  have hLd' : HasFDerivAt L ((psiEquiv T Q hQ).symm : (E × F) →L[ℝ] (E × F)) ((0 : E), (0 : F)) := hLd
  refine ⟨fun x => (L (x, 0)).2, ?_, ?_, ?_, ?_⟩
  · have h1 : ContDiffAt ℝ 1 (fun x : E => (x, (0 : F))) 0 := contDiffAt_id.prodMk contDiffAt_const
    have h2 : ContDiffAt ℝ 1 (fun x : E => L (x, 0)) 0 := ContDiffAt.comp (g := L) 0 hLc' h1
    exact ContDiffAt.comp (g := Prod.snd) (f := fun x : E => L (x, 0)) 0 contDiffAt_snd h2
  · simpa using congrArg Prod.snd hL0'
  · have h2 : HasFDerivAt (fun x : E => L (x, 0)) (((psiEquiv T Q hQ).symm : (E × F) →L[ℝ] (E × F)).comp
        ((ContinuousLinearMap.id ℝ E).prod 0)) 0 := HasFDerivAt.comp (g := L) 0 hLd' hpair
    have h3 := HasFDerivAt.comp (g := Prod.snd) (f := fun x : E => L (x, 0)) 0 (snd ℝ E F).hasFDerivAt h2
    have e : hDeriv T Q = snd ℝ E F ∘L ((psiEquiv T Q hQ).symm : (E × F) →L[ℝ] (E × F)) ∘L
        (ContinuousLinearMap.id ℝ E).prod 0 := by
      ext x
      simp [psiEquiv_symm_apply, hDeriv_apply]
    rw [e]
    exact h3
  · have hleft : ∀ᶠ s in 𝓝 (0 : E × F), L (psi Φ s) = s := hS.eventually_left_inverse
    have hright : ∀ᶠ y in 𝓝 (psi Φ 0), psi Φ (L y) = y := hS.eventually_right_inverse
    have hc : Tendsto (fun s : E × F => (s.1, (0 : F))) (𝓝 0) (𝓝 (psi Φ 0)) := by
      rw [hΨ0]
      have : Continuous (fun s : E × F => (s.1, (0 : F))) := continuous_fst.prodMk continuous_const
      exact this.tendsto 0
    filter_upwards [hleft, hc.eventually hright] with s h1 h2
    constructor
    · intro h
      have hs : psi Φ s = (s.1, 0) := by
        show (s.1, (Φ s).2) = (s.1, 0)
        rw [h]
      rw [hs] at h1
      show s.2 = (L (s.1, 0)).2
      rw [h1]
    · intro h
      have h3 : psi Φ (L (s.1, 0)) = (s.1, 0) := h2
      have hw1 : (L (s.1, 0)).1 = s.1 := by
        have := congrArg Prod.fst h3
        exact this
      have hw2 : (Φ (L (s.1, 0))).2 = 0 := by
        have := congrArg Prod.snd h3
        exact this
      have hw : L (s.1, 0) = s := Prod.ext hw1 h.symm
      rw [hw] at hw2
      exact hw2

theorem wrong_tau_exists [FiniteDimensional ℝ E] {Φ : E × F → E × F} {T : E × F →L[ℝ] E × F} (Q : F ≃L[ℝ] F)
    (hQ : ∀ y, Q y = THH T y) (hΦ : ContDiffAt ℝ 1 Φ 0) (h0 : Φ 0 = 0) (hT : HasFDerivAt Φ T 0)
    (hTinj : Function.Injective T) :
    ∃ (h : E → F) (τ : E → E), ContDiffAt ℝ 1 h 0 ∧ h 0 = 0 ∧ HasFDerivAt h (hDeriv T Q) 0 ∧
      ContDiffAt ℝ 1 τ 0 ∧ τ 0 = 0 ∧ HasFDerivAt τ (T11 T) 0 ∧
      (∀ᶠ s in 𝓝 (0 : E × F), ((Φ s).2 = 0 ↔ s.2 = h s.1) ∧ ((Φ s).2 = 0 → (Φ s).1 = τ s.1)) ∧
      (∀ᶠ x in 𝓝 (0 : E), τ x = 0 → x = 0) := by
  obtain ⟨h, hhc, hh0, hhd, hgr⟩ := graph_exists Q hQ hΦ h0 hT
  have hn : (1 : WithTop ℕ∞) ≠ 0 := one_ne_zero
  have hτc : ContDiffAt ℝ 1 (fun x : E => (Φ (x, h x)).1) 0 := by
    have hΦ' : ContDiffAt ℝ 1 Φ ((0 : E), h 0) := by rw [hh0]; exact hΦ
    have h1 : ContDiffAt ℝ 1 (fun x : E => (x, h x)) 0 := contDiffAt_id.prodMk hhc
    have h2 : ContDiffAt ℝ 1 (fun x : E => Φ (x, h x)) 0 := ContDiffAt.comp (g := Φ) 0 hΦ' h1
    exact ContDiffAt.comp (g := Prod.fst) (f := fun x : E => Φ (x, h x)) 0 contDiffAt_fst h2
  have hτ0 : (fun x : E => (Φ (x, h x)).1) 0 = 0 := by
    show (Φ (0, h 0)).1 = 0
    rw [hh0]
    show (Φ 0).1 = 0
    rw [h0]
    rfl
  have hτd : HasFDerivAt (fun x : E => (Φ (x, h x)).1) (schur T Q) 0 := by
    have hT' : HasFDerivAt Φ T ((0 : E), h 0) := by rw [hh0]; exact hT
    have h1 : HasFDerivAt (fun x : E => (x, h x)) ((ContinuousLinearMap.id ℝ E).prod (hDeriv T Q)) 0 :=
      (hasFDerivAt_id (0 : E)).prodMk hhd
    have h2 : HasFDerivAt (fun x : E => Φ (x, h x)) (T ∘L (ContinuousLinearMap.id ℝ E).prod (hDeriv T Q)) 0 :=
      HasFDerivAt.comp (g := Φ) 0 hT' h1
    have h3 := HasFDerivAt.comp (g := Prod.fst) (f := fun x : E => Φ (x, h x)) 0 (fst ℝ E F).hasFDerivAt h2
    have e : schur T Q = fst ℝ E F ∘L T ∘L (ContinuousLinearMap.id ℝ E).prod (hDeriv T Q) := by
      rw [fst_T_graph]
      ext x
      simp [schur_apply, hDeriv_apply, sub_eq_add_neg]
    rw [e]
    exact h3
  refine ⟨h, fun x => (Φ (x, h x)).1, hhc, hh0, hhd, hτc, hτ0, hτd, ?_, ?_⟩
  · filter_upwards [hgr] with s hs
    refine ⟨hs, fun h2 => ?_⟩
    have : s = (s.1, h s.1) := Prod.ext rfl (hs.mp h2)
    show (Φ s).1 = (Φ (s.1, h s.1)).1
    rw [← this]
  · obtain ⟨e, he⟩ := schur_equiv T Q hQ hTinj
    have hec : (e : E →L[ℝ] E) = schur T Q := by ext x; exact he x
    have hτS : HasStrictFDerivAt (fun x : E => (Φ (x, h x)).1) (e : E →L[ℝ] E) 0 :=
      hτc.hasStrictFDerivAt' (by rw [hec]; exact hτd) hn
    have h00 := hτS.localInverse_apply_image
    have hτ0' : (Φ (0, h 0)).1 = 0 := hτ0
    rw [hτ0'] at h00
    filter_upwards [hτS.eventually_left_inverse] with x hx hτx
    rw [show (Φ (x, h x)).1 = 0 from hτx] at hx
    exact hx.symm.trans h00

theorem wrong_lemmaR_part1_local [FiniteDimensional ℝ E] {Φ : E × F → E × F} {T : E × F →L[ℝ] E × F}
    (Q : F ≃L[ℝ] F) (hQ : ∀ y, Q y = THH T y) (hΦ : ContDiffAt ℝ 1 Φ 0) (h0 : Φ 0 = 0)
    (hT : HasFDerivAt Φ T 0) (hTinj : Function.Injective T) :
    ∀ᶠ s in 𝓝 (0 : E × F), (Φ s = 0 ↔ s.1 = 0) ∧ ((Φ s).2 = 0 → ((Φ s).1 = 0 ↔ s.1 = 0)) := by
  obtain ⟨h, τ, -, hh0, -, -, hτ0, -, hgr, hinj⟩ := tau_exists Q hQ hΦ h0 hT hTinj
  have hinj' : ∀ᶠ s in 𝓝 (0 : E × F), τ s.1 = 0 → s.1 = 0 :=
    (continuous_fst.tendsto (0 : E × F)).eventually hinj
  filter_upwards [hgr, hinj'] with s hs hi
  have key : (Φ s).2 = 0 → ((Φ s).1 = 0 ↔ s.1 = 0) := by
    intro h2
    rw [hs.2 h2]
    constructor
    · intro h3
      exact hi h3
    · intro h3
      rw [h3]
      exact hτ0
  refine ⟨⟨fun h2 => ?_, fun h2 => by rw [h2]; exact h0⟩, key⟩
  have hH : (Φ s).2 = 0 := by rw [h2]; rfl
  have h1 : s.1 = 0 := (key hH).mp (by rw [h2]; rfl)
  refine Prod.ext h1 ?_
  show s.2 = 0
  rw [hs.1.mp hH, h1, hh0]

theorem wrong_part1_local_u [FiniteDimensional ℝ E] {X : Type*} [TopologicalSpace X] {Φ : E × F → E × F}
    {T : E × F →L[ℝ] E × F} (Q : F ≃L[ℝ] F) (hQ : ∀ y, Q y = THH T y) (hΦ : ContDiffAt ℝ 1 Φ 0)
    (h0 : Φ 0 = 0) (hT : HasFDerivAt Φ T 0) (hTinj : Function.Injective T) {u₀ : X} (Sh : X → E × F)
    (hc : ContinuousAt Sh u₀) (hS0 : Sh u₀ = 0) :
    ∀ᶠ u in 𝓝 u₀, (Φ (Sh u) = 0 ↔ Sh u ≠ 0) ∧
      ((Φ (Sh u)).2 = 0 → ((Φ (Sh u)).1 = 0 ↔ (Sh u).1 = 0)) := by
  have := lemmaR_part1_local Q hQ hΦ h0 hT hTinj
  have this' : ∀ᶠ s in 𝓝 (Sh u₀), (Φ s = 0 ↔ s = 0) ∧ ((Φ s).2 = 0 → ((Φ s).1 = 0 ↔ s.1 = 0)) := by
    rw [hS0]
    exact this
  exact hc.tendsto.eventually this'

theorem wrong_part1_box {X : Type*} {Φ : E × F → E × F} (h0 : Φ 0 = 0) (Sh : X → E × F)
    (hbox : ∀ u, Φ (Sh u) = 0 → Sh u = 0) (u : X) : Φ (Sh u) = 0 ↔ Sh u ≠ 0 :=
  ⟨hbox u, fun h => by rw [h]; exact h0⟩

theorem wrong_counterexample_global :
    ∃ Φ : ℝ × ℝ → ℝ × ℝ, ContDiff ℝ 1 Φ ∧ Φ 0 = 0 ∧
      HasFDerivAt Φ (ContinuousLinearMap.id ℝ (ℝ × ℝ)) 0 ∧ ∃ s, Φ s = 0 ∧ s = 0 := by
  refine ⟨fun s => (s.1 - s.1 ^ 3, s.2), ?_, by simp, ?_, (1, 0), by simp, by simp⟩
  · exact (contDiff_fst.sub (contDiff_fst.pow 3)).prodMk contDiff_snd
  · have h1 : HasFDerivAt (fun s : ℝ × ℝ => s.1 ^ 3) (0 : ℝ × ℝ →L[ℝ] ℝ) 0 := by
      have := ((hasDerivAt_pow 3 (0 : ℝ)).hasFDerivAt).comp (0 : ℝ × ℝ)
        (hasFDerivAt_fst (𝕜 := ℝ) (E := ℝ) (F := ℝ) (p := (0 : ℝ × ℝ)))
      refine HasFDerivAt.congr_fderiv this (ContinuousLinearMap.ext fun x => ?_)
      simp
    have h2 := (hasFDerivAt_fst.sub h1).prodMk (hasFDerivAt_snd (𝕜 := ℝ) (E := ℝ) (F := ℝ) (p := (0 : ℝ × ℝ)))
    convert h2 using 1
    ext <;> simp

end

end DSS.LemmaRLocal

namespace DSS.LemmaRJac

noncomputable section

open Filter Topology ContinuousLinearMap DSS.LemmaRLocal
variable {E F P : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] [NormedAddCommGroup F] [NormedSpace ℝ F]
  [NormedAddCommGroup P] [NormedSpace ℝ P] [CompleteSpace E] [CompleteSpace F] [FiniteDimensional ℝ E]


theorem wrong_comp_graph {X : Type*} [NormedAddCommGroup X] [NormedSpace ℝ X] (L : P × F →L[ℝ] X) (φ' : P →L[ℝ] F) :
    L ∘L (ContinuousLinearMap.id ℝ P).prod φ' = L ∘L inl ℝ P F - (L ∘L inr ℝ P F) ∘L φ' := by
  ext p
  simp [← map_add]

theorem wrong_jac_alg (A : P →L[ℝ] E) (B : F →L[ℝ] E) (C : P →L[ℝ] F) (De : F ≃L[ℝ] F) (h' : E →L[ℝ] F)
    (φ' : P →L[ℝ] F) (a : P →L[ℝ] E) (ha : a = A + B ∘L φ')
    (hc : C + (De : F →L[ℝ] F) ∘L φ' = h' ∘L a) :
    a = (A - ((B ∘L (De.symm : F →L[ℝ] F)) ∘L C)) - ((B ∘L (De.symm : F →L[ℝ] F)) ∘L h') ∘L a := by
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

theorem wrong_jac_inv (A : P →L[ℝ] E) (B : F →L[ℝ] E) (C : P →L[ℝ] F) (De : F ≃L[ℝ] F) (h' : E →L[ℝ] F)
    (φ' : P →L[ℝ] F) (a : P →L[ℝ] E) (ha : a = A + B ∘L φ')
    (hc : C + (De : F →L[ℝ] F) ∘L φ' = h' ∘L a) (W : E ≃L[ℝ] E)
    (hW : (W : E →L[ℝ] E) = ContinuousLinearMap.id ℝ E - (B ∘L (De.symm : F →L[ℝ] F)) ∘L h') :
    a = (W.symm : E →L[ℝ] E) ∘L (A + ((B ∘L (De.symm : F →L[ℝ] F)) ∘L C)) := by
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

theorem wrong_constraint_equiv (B : F →L[ℝ] E) (De : F ≃L[ℝ] F) (h' : E →L[ℝ] F) :
    (De : F →L[ℝ] F) - h' ∘L B = (ContinuousLinearMap.id ℝ F + h' ∘L (B ∘L (De.symm : F →L[ℝ] F))) ∘L
      (De : F →L[ℝ] F) := by
  ext f
  simp

theorem wrong_graph_inv (S1' : P × F →L[ℝ] E) (SH' : P × F →L[ℝ] F) (De : F ≃L[ℝ] F)
    (hD : (De : F →L[ℝ] F) = SH' ∘L inr ℝ P F) (h' : E →L[ℝ] F) (φ' : P →L[ℝ] F) (W : E ≃L[ℝ] E)
    (hW : (W : E →L[ℝ] E) = ContinuousLinearMap.id ℝ E - Gmap S1' De ∘L h')
    (hc : SH' ∘L inl ℝ P F + (SH' ∘L inr ℝ P F) ∘L φ' = h' ∘L (S1' ∘L (ContinuousLinearMap.id ℝ P).prod φ')) :
    S1' ∘L (ContinuousLinearMap.id ℝ P).prod φ' = (W : E →L[ℝ] E) ∘L Jmap S1' SH' De := by
  refine jac_inv (S1' ∘L inl ℝ P F) (S1' ∘L inr ℝ P F) (SH' ∘L inl ℝ P F) De h' φ' _ (comp_graph S1' φ') ?_ W ?_
  · rw [hD]; exact hc
  · rw [hW]; rfl

theorem wrong_lemmaR_part3 (T : E × F →L[ℝ] E × F) (Q : F ≃L[ℝ] F) (hQ : ∀ y, Q y = THH T y)
    (S1' : P × F →L[ℝ] E) (SH' : P × F →L[ℝ] F) (De : F ≃L[ℝ] F) (hD : (De : F →L[ℝ] F) = SH' ∘L inr ℝ P F)
    (φ' : P →L[ℝ] F)
    (hK : snd ℝ E F ∘L (T ∘L (S1'.prod SH')) ∘L (ContinuousLinearMap.id ℝ P).prod φ' = 0)
    (W : E ≃L[ℝ] E)
    (hW : (W : E →L[ℝ] E) = ContinuousLinearMap.id ℝ E - Gmap S1' De ∘L hDeriv T Q) :
    fst ℝ E F ∘L (T ∘L (S1'.prod SH')) ∘L (ContinuousLinearMap.id ℝ P).prod φ' =
      T11 T ∘L (W.symm : E →L[ℝ] E) ∘L Jmap S1' SH' De := by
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

theorem wrong_lemmaR_jacobian {Φ : E × F → E × F} {T : E × F →L[ℝ] E × F} (Q : F ≃L[ℝ] F)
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
      (schur T Q ∘L Jmap S1' SH' De) p₀ := by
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

theorem wrong_simple_iff (eT W : E ≃L[ℝ] E) (J : E →L[ℝ] E) :
    Function.Bijective ((eT : E →L[ℝ] E) ∘L (W.symm : E →L[ℝ] E) ∘L J) ↔ Function.Bijective (0 : E →L[ℝ] E) := by
  have h : ⇑((eT : E →L[ℝ] E) ∘L (W.symm : E →L[ℝ] E) ∘L J) = (eT ∘ W.symm) ∘ ⇑J := rfl
  rw [h]
  exact Function.Bijective.of_comp_iff' (eT.bijective.comp W.symm.bijective) _

end

end DSS.LemmaRJac
