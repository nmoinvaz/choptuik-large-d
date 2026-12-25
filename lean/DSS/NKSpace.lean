import DSS.NKField
import Mathlib.Analysis.Normed.Lp.ProdLp
import Mathlib.Analysis.Calculus.Deriv.Slope
import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Mul

/-!
# The space `X = 𝒜₁ × ℂ` of the note, and `F` on it (proof/A_all.md §2; proof/FORMAL.md row 62; #1329)

`XP ρ = WithLp 1 (𝒜 × ℂ)` has the norm `|(Y, ω)| = ‖Y‖ + |ω|` of §2. `Xodd ρ` is its closed subspace of the pairs
whose `Y` has only odd harmonics (`coef (j, μ) Y = 0` for even `μ`), the space `𝒜₁ × ℂ` of the note, and `EOdd ρ` that
subspace as a complete normed space over `ℂ`, which is where Lemma 2 is applied.

`Fx e` is `Fmap ρ e` on `XP`. `hasFDerivAt_sub` is the general fact used to restrict `F` to a closed subspace `V` that
it maps into itself: then `F′(x)` maps `V` into `V` for `x ∈ V` (difference quotients of `V`-values stay in the closed
`V`), and the restriction is differentiable on `V` with the restricted derivative.

**Hypothesis (named, not proved here):** `ParityPres e`, that `F` maps `𝒜₁ × ℂ` into itself. The note uses it
(`c` is even, `Y` odd, so `cZ` and `Y − A(cZ)` are odd); here it is a hypothesis of `Fodd`.
-/

set_option linter.unusedSectionVars false

namespace DSS.NKAlgebra

open Complex Filter Topology Metric

section Sub

variable {𝕜 : Type*} [NontriviallyNormedField 𝕜] {X : Type*} [NormedAddCommGroup X] [NormedSpace 𝕜 X]

/-- `F′(x)` maps a closed subspace `V` into itself if `F` does and `x ∈ V`. -/
theorem fderiv_mem_of_maps {V : Submodule 𝕜 X} (hV : IsClosed (V : Set X)) {f : X → X} {L : X →L[𝕜] X} {x : X}
    (hx : x ∈ V) (hf : HasFDerivAt f L x) (hmaps : ∀ y ∈ V, f y ∈ V) {h : X} (hh : h ∈ V) : L h ∈ V := by
  have hd : HasDerivAt (fun t : 𝕜 => f (x + t • h)) (L h) 0 := by
    have h1 : HasDerivAt (fun t : 𝕜 => x + t • h) h 0 := by
      simpa using HasDerivAt.const_add x (HasDerivAt.smul_const (hasDerivAt_id (0 : 𝕜)) h)
    have h2 : HasFDerivAt f L ((fun t : 𝕜 => x + t • h) 0) := by simpa using hf
    exact h2.comp_hasDerivAt (0 : 𝕜) h1
  have hs := (hasDerivAt_iff_tendsto_slope.1 hd)
  have hmem : ∀ᶠ t in 𝓝[≠] (0 : 𝕜), slope (fun t : 𝕜 => f (x + t • h)) 0 t ∈ V := by
    filter_upwards [self_mem_nhdsWithin] with t ht
    rw [slope_def_module]
    refine V.smul_mem _ (V.sub_mem (hmaps _ (V.add_mem hx (V.smul_mem _ hh))) ?_)
    simpa using hmaps x hx
  exact hV.mem_of_tendsto hs hmem

/-- The restriction of `f` to a closed subspace `V` that it maps into itself is differentiable, with the restricted
derivative. -/
theorem hasFDerivAt_subtype {V : Submodule 𝕜 X} (hV : IsClosed (V : Set X)) {f : X → X} {L : X →L[𝕜] X} {x : X}
    (hx : x ∈ V) (hf : HasFDerivAt f L x) (hmaps : ∀ y ∈ V, f y ∈ V) :
    ∃ LV : V →L[𝕜] V, HasFDerivAt (fun y : V => (⟨f y, hmaps y y.2⟩ : V)) LV ⟨x, hx⟩ ∧
      ∀ h : V, (LV h : X) = L h := by
  have hmem : ∀ h : V, L h ∈ V := fun h => fderiv_mem_of_maps hV hx hf hmaps h.2
  refine ⟨(L.comp V.subtypeL).codRestrict V hmem, ?_, fun h => rfl⟩
  rw [hasFDerivAt_iff_isLittleO_nhds_zero, Asymptotics.isLittleO_iff]
  intro c hc
  have hf' := (hasFDerivAt_iff_isLittleO_nhds_zero.1 hf).def hc
  have ht : Filter.Tendsto (fun h : V => (h : X)) (𝓝 0) (𝓝 0) := by
    simpa using V.subtypeL.continuous.tendsto 0
  filter_upwards [ht.eventually hf'] with h hh
  exact hh

end Sub

variable (ρ : ℝ) [Fact (0 < ρ)]

/-- `X = 𝒜 × ℂ` with the sum norm `‖Y‖ + |ω|`. -/
abbrev XP : Type := WithLp 1 (S ρ × ℂ)

/-- The identification `XP ≃ 𝒜 × ℂ`. -/
noncomputable def thetaX : XP ρ ≃L[ℂ] S ρ × ℂ := WithLp.prodContinuousLinearEquiv 1 ℂ (S ρ) ℂ

theorem norm_XP (x : XP ρ) : ‖x‖ = ‖(thetaX ρ x).1‖ + ‖(thetaX ρ x).2‖ := WithLp.prod_norm_eq_of_L1 x

/-- `F` on `X`. -/
noncomputable def Fx (e : ℝ) (x : XP ρ) : XP ρ := (thetaX ρ).symm (Fmap ρ e (thetaX ρ x))

theorem hasFDerivAt_Fx {e : ℝ} {x : XP ρ} {L : S ρ × ℂ →L[ℂ] S ρ × ℂ} (h : HasFDerivAt (Fmap ρ e) L (thetaX ρ x)) :
    HasFDerivAt (Fx ρ e) (((thetaX ρ).symm : S ρ × ℂ →L[ℂ] XP ρ).comp (L.comp (thetaX ρ : XP ρ →L[ℂ] S ρ × ℂ))) x := by
  have h1 := (thetaX ρ).hasFDerivAt (x := x)
  have h2 := HasFDerivAt.comp (𝕜 := ℂ) (g := Fmap ρ e) x h h1
  exact (thetaX ρ).symm.hasFDerivAt.comp x h2

/-- The closed subspace `𝒜₁ × ℂ` of `X`: `Y` has only odd harmonics. -/
noncomputable def Xodd : Submodule ℂ (XP ρ) where
  carrier := {x | ∀ (j : ℕ) (μ : ℤ), Even μ → Alg.coef (j, μ) (thetaX ρ x).1 = 0}
  add_mem' := fun {a b} ha hb j μ hμ => by simp [ha j μ hμ, hb j μ hμ]
  zero_mem' := fun j μ _ => by simp
  smul_mem' := fun c x hx j μ hμ => by simp [hx j μ hμ]

theorem isClosed_Xodd : IsClosed (Xodd ρ : Set (XP ρ)) := by
  have : (Xodd ρ : Set (XP ρ)) = ⋂ (j : ℕ) (μ : ℤ) (_ : Even μ),
      {x : XP ρ | Alg.coef (j, μ) (thetaX ρ x).1 = 0} := by
    ext x; simp [Xodd]
  rw [this]
  exact isClosed_iInter fun j => isClosed_iInter fun μ => isClosed_iInter fun _ =>
    isClosed_eq ((Alg.coef (j, μ)).continuous.comp (continuous_fst.comp (thetaX ρ).continuous)) continuous_const

/-- The note's space `𝒜₁ × ℂ`, with the norm `‖Y‖ + |ω|`. Complete. -/
abbrev EOdd : Type := ↥(Xodd ρ)

instance : CompleteSpace (EOdd ρ) := (isClosed_Xodd ρ).completeSpace_coe

/-- **Hypothesis** (parity, §2): `F` maps `𝒜₁ × ℂ` into itself. -/
def ParityPres (e : ℝ) : Prop := ∀ x ∈ Xodd ρ, Fx ρ e x ∈ Xodd ρ

/-- `F` on `𝒜₁ × ℂ` (given the parity hypothesis). -/
noncomputable def Fodd (e : ℝ) (hp : ParityPres ρ e) (x : EOdd ρ) : EOdd ρ := ⟨Fx ρ e x, hp x x.2⟩

end DSS.NKAlgebra
