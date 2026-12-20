import Mathlib

/-!
# Lemma R, the implicit-function part (proof/B_tail_M7.md §6; proof/FORMAL.md row 27; #1309)

Spaces: E (the harmonic-1 rows, dimension m), F (the rows 3, …, M, dimension n), both finite-dimensional real
normed spaces (`EuclideanSpace ℝ (Fin m)` is one). Φ : E × F → E × F is the map of (H_6a^M), Φ_u, with Φ 0 = 0 and
derivative T = DΦ(0) at 0 (a `ContinuousLinearMap`); its blocks are `T11`, `T1H`, `TH1`, `THH`. Q is T_HH as a
`ContinuousLinearEquiv` (T_HH invertible). `schur T Q = T₁₁ − T₁H T_HH⁻¹ T_H1` is T̃.

What is proved (all *near 0*, `∀ᶠ s in 𝓝 0`; nothing is claimed on a whole box):

* `schur_equiv`: T injective (invertible) and T_HH invertible give T̃ invertible (the CLM form of
  `LemmaRAlg.det_T_eq`).
* `graph_exists` (part 1, first half): if Φ is C¹ at 0 then there is a map h : E → F, C¹ at 0, with h 0 = 0 and
  h′(0) = −T_HH⁻¹ T_H1, such that near 0, Φ_H s = 0 iff s.2 = h s.1 (the set {r_H = 0} is the graph of h).
* `tau_exists`: with τ x = Φ₁(x, h x): τ 0 = 0, τ is C¹ at 0 with τ′(0) = T̃, and near 0, Φ_H s = 0 gives
  Φ₁ s = τ s.1.
* `lemmaR_part1_local`: near 0, Φ s = 0 iff s = 0; and on {Φ_H = 0}, Φ₁ s = 0 iff s.1 = 0. This is the local form of
  "the zero of hier's residual is the zero of s_M". `counterexample_global` shows it does not hold on a whole box under
  the formal list of (H_6a^M) (Φ C¹, Φ 0 = 0, T invertible): Φ(x, y) = (x − x³, y) has the zero (1, 0).
* `part1_box`: with the extra hypothesis "Φ s = 0 only if s = 0" the equivalence holds on every set where it is
  assumed, in particular r(u) = 0 ⇔ Ŝ(u) = 0 for all u in a box.

Beyond the note's text, `graph_exists` and `tau_exists` assume that T_HH is invertible (as the note's proof does),
and `lemmaR_part1_local` that T is injective. Each theorem is stated for Φ on E × F; the map u ↦ Ŝ(u) of the note
enters in `LemmaRJac.lean`.
-/

namespace DSS.LemmaRLocal

open Filter Topology ContinuousLinearMap

noncomputable section

variable {E F : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] [NormedAddCommGroup F] [NormedSpace ℝ F]

/-- T₁₁. -/
def T11 (T : E × F →L[ℝ] E × F) : E →L[ℝ] E := fst ℝ E F ∘L T ∘L inl ℝ E F

/-- T₁H. -/
def T1H (T : E × F →L[ℝ] E × F) : F →L[ℝ] E := fst ℝ E F ∘L T ∘L inr ℝ E F

/-- T_H1. -/
def TH1 (T : E × F →L[ℝ] E × F) : E →L[ℝ] F := snd ℝ E F ∘L T ∘L inl ℝ E F

/-- T_HH. -/
def THH (T : E × F →L[ℝ] E × F) : F →L[ℝ] F := snd ℝ E F ∘L T ∘L inr ℝ E F

theorem T_apply (T : E × F →L[ℝ] E × F) (x : E) (y : F) :
    T (x, y) = (T11 T x + T1H T y, TH1 T x + THH T y) := by
  have h : (x, y) = (x, 0) + (0, y) := by simp
  rw [h, map_add]
  simp [T11, T1H, TH1, THH]
  rfl

/-- T̃ = T₁₁ − T₁H T_HH⁻¹ T_H1, with T_HH the equivalence `Q`. -/
def schur (T : E × F →L[ℝ] E × F) (Q : F ≃L[ℝ] F) : E →L[ℝ] E :=
  T11 T - T1H T ∘L (Q.symm : F →L[ℝ] F) ∘L TH1 T

theorem schur_apply (T : E × F →L[ℝ] E × F) (Q : F ≃L[ℝ] F) (x : E) :
    schur T Q x = T11 T x - T1H T (Q.symm (TH1 T x)) := by
  simp [schur]

/-- h′(0) = −T_HH⁻¹ T_H1. -/
def hDeriv (T : E × F →L[ℝ] E × F) (Q : F ≃L[ℝ] F) : E →L[ℝ] F := -((Q.symm : F →L[ℝ] F) ∘L TH1 T)

theorem hDeriv_apply (T : E × F →L[ℝ] E × F) (Q : F ≃L[ℝ] F) (x : E) :
    hDeriv T Q x = -(Q.symm (TH1 T x)) := by
  simp [hDeriv]

/-- For any h′, the first row of T on the graph direction x ↦ (x, h′ x) is T₁₁ + T₁H h′. -/
theorem fst_T_graph (T : E × F →L[ℝ] E × F) (h' : E →L[ℝ] F) :
    fst ℝ E F ∘L T ∘L (ContinuousLinearMap.id ℝ E).prod h' = T11 T + T1H T ∘L h' := by
  ext x
  simp [T_apply]

/-- T̃ is injective when T is injective and T_HH = Q. -/
theorem schur_injective (T : E × F →L[ℝ] E × F) (Q : F ≃L[ℝ] F) (hQ : ∀ y, Q y = THH T y)
    (hT : Function.Injective T) : Function.Injective (schur T Q) := by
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

/-- (a), the CLM form: T invertible and T_HH invertible give T̃ invertible. -/
theorem schur_equiv [FiniteDimensional ℝ E] (T : E × F →L[ℝ] E × F) (Q : F ≃L[ℝ] F) (hQ : ∀ y, Q y = THH T y)
    (hT : Function.Injective T) : ∃ e : E ≃L[ℝ] E, ∀ x, e x = schur T Q x := by
  have hinj := schur_injective T Q hQ hT
  refine ⟨(LinearEquiv.ofInjectiveEndo (schur T Q : E →ₗ[ℝ] E) hinj).toContinuousLinearEquiv, ?_⟩
  intro x
  rfl

/-- Ψ s = (s.1, Φ_H s). -/
def psi (Φ : E × F → E × F) (s : E × F) : E × F := (s.1, (Φ s).2)

/-- The derivative of Ψ at 0, (x, y) ↦ (x, T_H1 x + T_HH y), as an equivalence. -/
def psiEquiv (T : E × F →L[ℝ] E × F) (Q : F ≃L[ℝ] F) (hQ : ∀ y, Q y = THH T y) : (E × F) ≃L[ℝ] (E × F) :=
  ContinuousLinearEquiv.equivOfInverse
    ((fst ℝ E F).prod (snd ℝ E F ∘L T))
    ((fst ℝ E F).prod ((Q.symm : F →L[ℝ] F) ∘L (snd ℝ E F - TH1 T ∘L fst ℝ E F)))
    (by
      rintro ⟨x, y⟩
      simp [T_apply, ← hQ])
    (by
      rintro ⟨x, z⟩
      simp [T_apply, ← hQ])

theorem psiEquiv_coe (T : E × F →L[ℝ] E × F) (Q : F ≃L[ℝ] F) (hQ : ∀ y, Q y = THH T y) :
    (psiEquiv T Q hQ : E × F →L[ℝ] E × F) = (fst ℝ E F).prod (snd ℝ E F ∘L T) := by
  ext s <;> simp [psiEquiv]

theorem psiEquiv_apply (T : E × F →L[ℝ] E × F) (Q : F ≃L[ℝ] F) (hQ : ∀ y, Q y = THH T y) (x : E) (y : F) :
    psiEquiv T Q hQ (x, y) = (x, TH1 T x + THH T y) := by
  simp [psiEquiv, T_apply]

theorem psiEquiv_symm_apply (T : E × F →L[ℝ] E × F) (Q : F ≃L[ℝ] F) (hQ : ∀ y, Q y = THH T y) (x : E)
    (z : F) : (psiEquiv T Q hQ).symm (x, z) = (x, Q.symm (z - TH1 T x)) := by
  rw [ContinuousLinearEquiv.symm_apply_eq, psiEquiv_apply, ← hQ, ContinuousLinearEquiv.apply_symm_apply]
  simp

theorem hasFDerivAt_psi {Φ : E × F → E × F} {T : E × F →L[ℝ] E × F} (hT : HasFDerivAt Φ T 0) :
    HasFDerivAt (psi Φ) ((fst ℝ E F).prod (snd ℝ E F ∘L T)) 0 :=
  (hasFDerivAt_fst).prodMk ((snd ℝ E F).hasFDerivAt.comp 0 hT)

theorem contDiffAt_psi {Φ : E × F → E × F} (hΦ : ContDiffAt ℝ 1 Φ 0) : ContDiffAt ℝ 1 (psi Φ) 0 :=
  contDiffAt_fst.prodMk (contDiffAt_snd.comp 0 hΦ)

variable [CompleteSpace E] [CompleteSpace F]

/-- (b), first half: near 0, {Φ_H = 0} is the graph of a C¹ map h with h 0 = 0 and h′(0) = −T_HH⁻¹ T_H1. -/
theorem graph_exists {Φ : E × F → E × F} {T : E × F →L[ℝ] E × F} (Q : F ≃L[ℝ] F)
    (hQ : ∀ y, Q y = THH T y) (hΦ : ContDiffAt ℝ 1 Φ 0) (h0 : Φ 0 = 0) (hT : HasFDerivAt Φ T 0) :
    ∃ h : E → F, ContDiffAt ℝ 1 h 0 ∧ h 0 = 0 ∧ HasFDerivAt h (hDeriv T Q) 0 ∧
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

/-- (b), second half: τ x = Φ₁(x, h x) is C¹ at 0 with τ 0 = 0 and τ′(0) = T̃; near 0, Φ_H s = 0 gives
Φ₁ s = τ s.1; and τ x = 0 only for x = 0 near 0 (T̃ is invertible). -/
theorem tau_exists [FiniteDimensional ℝ E] {Φ : E × F → E × F} {T : E × F →L[ℝ] E × F} (Q : F ≃L[ℝ] F)
    (hQ : ∀ y, Q y = THH T y) (hΦ : ContDiffAt ℝ 1 Φ 0) (h0 : Φ 0 = 0) (hT : HasFDerivAt Φ T 0)
    (hTinj : Function.Injective T) :
    ∃ (h : E → F) (τ : E → E), ContDiffAt ℝ 1 h 0 ∧ h 0 = 0 ∧ HasFDerivAt h (hDeriv T Q) 0 ∧
      ContDiffAt ℝ 1 τ 0 ∧ τ 0 = 0 ∧ HasFDerivAt τ (schur T Q) 0 ∧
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

/-- Part 1, local form: near 0, Φ s = 0 iff s = 0, and on {Φ_H = 0}, Φ₁ s = 0 iff s.1 = 0. So the zero of
`hier.py`'s residual (r₁ = 0 on r_H = 0) is the zero of s_M (Ŝ₁ = 0 on Ŝ_H = 0) for Ŝ near 0. -/
theorem lemmaR_part1_local [FiniteDimensional ℝ E] {Φ : E × F → E × F} {T : E × F →L[ℝ] E × F}
    (Q : F ≃L[ℝ] F) (hQ : ∀ y, Q y = THH T y) (hΦ : ContDiffAt ℝ 1 Φ 0) (h0 : Φ 0 = 0)
    (hT : HasFDerivAt Φ T 0) (hTinj : Function.Injective T) :
    ∀ᶠ s in 𝓝 (0 : E × F), (Φ s = 0 ↔ s = 0) ∧ ((Φ s).2 = 0 → ((Φ s).1 = 0 ↔ s.1 = 0)) := by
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

/-- The same at the level of u: for Ŝ continuous at u₀ with Ŝ u₀ = 0, the equivalences hold for every u near u₀
(r = Φ ∘ Ŝ). -/
theorem part1_local_u [FiniteDimensional ℝ E] {X : Type*} [TopologicalSpace X] {Φ : E × F → E × F}
    {T : E × F →L[ℝ] E × F} (Q : F ≃L[ℝ] F) (hQ : ∀ y, Q y = THH T y) (hΦ : ContDiffAt ℝ 1 Φ 0)
    (h0 : Φ 0 = 0) (hT : HasFDerivAt Φ T 0) (hTinj : Function.Injective T) {u₀ : X} (Sh : X → E × F)
    (hc : ContinuousAt Sh u₀) (hS0 : Sh u₀ = 0) :
    ∀ᶠ u in 𝓝 u₀, (Φ (Sh u) = 0 ↔ Sh u = 0) ∧
      ((Φ (Sh u)).2 = 0 → ((Φ (Sh u)).1 = 0 ↔ (Sh u).1 = 0)) := by
  have := lemmaR_part1_local Q hQ hΦ h0 hT hTinj
  have this' : ∀ᶠ s in 𝓝 (Sh u₀), (Φ s = 0 ↔ s = 0) ∧ ((Φ s).2 = 0 → ((Φ s).1 = 0 ↔ s.1 = 0)) := by
    rw [hS0]
    exact this
  exact hc.tendsto.eventually this'

omit [NormedSpace ℝ E] [NormedSpace ℝ F] [CompleteSpace E] [CompleteSpace F] in
/-- With the extra hypothesis "Φ s = 0 only if s = 0" (the parenthesis of (H_6a^M)), the equivalence holds at every
u, not only near a zero. -/
theorem part1_box {X : Type*} {Φ : E × F → E × F} (h0 : Φ 0 = 0) (Sh : X → E × F)
    (hbox : ∀ u, Φ (Sh u) = 0 → Sh u = 0) (u : X) : Φ (Sh u) = 0 ↔ Sh u = 0 :=
  ⟨hbox u, fun h => by rw [h]; exact h0⟩

/-- The formal list of (H_6a^M) (Φ C¹, Φ 0 = 0, T = DΦ(0) invertible) does not give the equivalence on a whole box:
Φ(x, y) = (x − x³, y) has the zero (1, 0) ≠ 0. -/
theorem counterexample_global :
    ∃ Φ : ℝ × ℝ → ℝ × ℝ, ContDiff ℝ 1 Φ ∧ Φ 0 = 0 ∧
      HasFDerivAt Φ (ContinuousLinearMap.id ℝ (ℝ × ℝ)) 0 ∧ ∃ s, Φ s = 0 ∧ s ≠ 0 := by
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
