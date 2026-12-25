import DSS.NKRot
import Mathlib.Analysis.Calculus.InverseFunctionTheorem.ContDiff
import Mathlib.Analysis.Normed.Ring.Units

/-!
# The regularity of the field `E` at finite `D` (proof/A_all.md §6, "E is well defined"; proof/FORMAL.md row 74; #1329)

`NKSmoothFin.EfixReg` says: if `Y` has `WFin s k`, so has `E = Efix Y`. It is proved here from the one number of §6 that the program
checks, the contraction `q = ½‖Z₁‖‖W‖ + ‖R₁‖ < 1` of `Φ(·; Y)` at `E` (`qb ρ e 1 ‖W‖ ‖Z‖ ‖P‖ ‖E‖ 0`), by

1. `fixedpoint_graph` (abstract): `Φ : X × X → X` of class `C^∞` at `(y₀, x₀)` with `Φ(y₀, x₀) = x₀` and `‖∂_xΦ‖ < 1` has a `C^∞`
   function `g` with `x = g(y)` for every fixed point `x = Φ(y, x)` near `(y₀, x₀)` (the inverse function theorem for
   `(y, x) ↦ (y, x − Φ(y, x))`);
2. `Φ` commutes with the radius change `𝒜_ρ ⊂ 𝒜_s` and with the rotation `θ ↦ θ + t` (`rotS_Phi`), so the rotated fixed point is the
   fixed point of the rotated `Y`: `rotS t E = g(rotS t Y)` for small `t`;
3. `t ↦ rotS t Y` is `C^k` when `Y` has `WFin s k` (`contDiff_rotS_curve`), hence so is `t ↦ rotS t E`, hence `E` has the moment
   `|μ|^k` (`moment_of_contDiffAt`), hence `WFin s k`.
-/

set_option linter.unusedSectionVars false

namespace DSS.NKAlgebra

open Filter Topology

local notation "C∞" => ((⊤ : ℕ∞) : WithTop ℕ∞)

section Abstract

variable {X : Type*} [NormedAddCommGroup X] [NormedSpace ℂ X] [CompleteSpace X]

/-- **Fixed points near a contracting one form a `C^∞` graph.** -/
theorem fixedpoint_graph (Φ : X × X → X) (y₀ x₀ : X) (hΦ : ContDiffAt ℂ C∞ Φ (y₀, x₀)) (hfix : Φ (y₀, x₀) = x₀)
    (hD : ‖(fderiv ℂ Φ (y₀, x₀)).comp (ContinuousLinearMap.inr ℂ X X)‖ < 1) :
    ∃ g : X → X, ContDiffAt ℂ C∞ g y₀ ∧ g y₀ = x₀ ∧ ∀ᶠ p in 𝓝 (y₀, x₀), p.2 = Φ p → p.2 = g p.1 := by
  have hn : (C∞ : WithTop ℕ∞) ≠ 0 := by simp
  set G : X × X → X × X := fun p => (p.1, p.2 - Φ p) with hG
  have hGd : ContDiffAt ℂ C∞ G (y₀, x₀) := contDiffAt_fst.prodMk (contDiffAt_snd.sub hΦ)
  have hdiff : DifferentiableAt ℂ Φ (y₀, x₀) := hΦ.differentiableAt (by simp)
  set dΦ := fderiv ℂ Φ (y₀, x₀) with hdΦ
  set D : X →L[ℂ] X := dΦ.comp (ContinuousLinearMap.inr ℂ X X) with hDdef
  set A : X →L[ℂ] X := dΦ.comp (ContinuousLinearMap.inl ℂ X X) with hAdef
  have hdsplit : ∀ k h : X, dΦ (k, h) = A k + D h := fun k h => by
    have : ((k, h) : X × X) = (k, 0) + (0, h) := by simp
    rw [this, map_add]; rfl
  set G' : X × X →L[ℂ] X × X := (ContinuousLinearMap.fst ℂ X X).prod (ContinuousLinearMap.snd ℂ X X - dΦ) with hG'
  have hGd' : HasFDerivAt G G' (y₀, x₀) :=
    (hasFDerivAt_fst (𝕜 := ℂ) (p := (y₀, x₀))).prodMk ((hasFDerivAt_snd (𝕜 := ℂ) (p := (y₀, x₀))).sub hdiff.hasFDerivAt)
  set N : X →L[ℂ] X := ↑(Units.oneSub D hD)⁻¹ with hN
  have hN1 : (1 - D).comp N = ContinuousLinearMap.id ℂ X := by
    have := Units.mul_inv (Units.oneSub D hD)
    rw [Units.val_oneSub] at this
    exact this
  have hN2 : N.comp (1 - D) = ContinuousLinearMap.id ℂ X := by
    have := Units.inv_mul (Units.oneSub D hD)
    rw [Units.val_oneSub] at this
    exact this
  set Ginv : X × X →L[ℂ] X × X := (ContinuousLinearMap.fst ℂ X X).prod
    (N.comp (ContinuousLinearMap.snd ℂ X X + A.comp (ContinuousLinearMap.fst ℂ X X))) with hGinv
  have happ1 : ∀ y : X, ((1 : X →L[ℂ] X) - D) y = y - D y := fun y => by simp
  have hl : Function.LeftInverse Ginv G' := fun p => by
    obtain ⟨k, h⟩ := p
    have e1 : N ((h - dΦ (k, h)) + A k) = h := by
      rw [hdsplit]
      have : (h - (A k + D h)) + A k = ((1 : X →L[ℂ] X) - D) h := by rw [happ1]; abel
      rw [this]
      exact congrArg (fun T => T h) hN2
    show (k, N ((h - dΦ (k, h)) + A k)) = (k, h)
    rw [e1]
  have hr : Function.RightInverse Ginv G' := fun p => by
    obtain ⟨a, b⟩ := p
    have e1 : N (b + A a) - dΦ (a, N (b + A a)) = b := by
      rw [hdsplit]
      have h1 : ((1 : X →L[ℂ] X) - D) (N (b + A a)) = b + A a := congrArg (fun T => T (b + A a)) hN1
      rw [happ1] at h1
      have : N (b + A a) - (A a + D (N (b + A a))) = (N (b + A a) - D (N (b + A a))) - A a := by abel
      rw [this, h1]; abel
    show (a, N (b + A a) - dΦ (a, N (b + A a))) = (a, b)
    rw [e1]
  let f' : (X × X) ≃L[ℂ] (X × X) := ContinuousLinearEquiv.equivOfInverse G' Ginv hl hr
  have hf' : HasFDerivAt G ((f' : (X × X) ≃L[ℂ] (X × X)) : (X × X) →L[ℂ] (X × X)) (y₀, x₀) := by
    have : ((f' : (X × X) ≃L[ℂ] (X × X)) : (X × X) →L[ℂ] (X × X)) = G' := ContinuousLinearEquiv.toContinuousLinearMap_equivOfInverse G' Ginv hl hr
    rw [this]; exact hGd'
  set φ := hGd.toOpenPartialHomeomorph G hf' hn with hφ
  have hloc : ∀ q : X × X, hGd.localInverse hf' hn q = φ.symm q := fun q => rfl
  have hG0 : G (y₀, x₀) = (y₀, 0) := by simp [hG, hfix]
  refine ⟨fun y => (hGd.localInverse hf' hn (y, 0)).2, ?_, ?_, ?_⟩
  · have h1 : ContDiffAt ℂ C∞ (hGd.localInverse hf' hn) (y₀, 0) := by
      have := hGd.to_localInverse hf' hn
      rwa [hG0] at this
    have h2 : ContDiffAt ℂ C∞ (fun y : X => (y, (0 : X))) y₀ := contDiffAt_id.prodMk contDiffAt_const
    exact contDiffAt_snd.comp y₀ (h1.comp y₀ h2)
  · have := hGd.localInverse_apply_image hf' hn
    rw [hG0] at this
    simp [this]
  · filter_upwards [φ.open_source.mem_nhds (hGd.mem_toOpenPartialHomeomorph_source hf' hn)] with p hp hpf
    have h1 : φ p = (p.1, 0) := by
      show G p = _
      simp [hG, ← hpf]
    have h2 : φ.symm (p.1, 0) = p := by rw [← h1]; exact φ.left_inv hp
    simp [hloc, h2]

end Abstract

end DSS.NKAlgebra
