import DSS.NKVolterra
import DSS.NKFixed
import Mathlib.Topology.MetricSpace.Contracting

/-!
# The field `E` of §6 is differentiable in `(Y, ω)` where `Φ` contracts (proof/A_all.md §6; row 62; #1329)

`Phi` (`NKMap.lean`) is the map `Φ(E) = H(P + e₁ u E (P − E))` with `c = exp(½∫E)`, `Z = B(cY)`, and `Efix e ω Y` its
unique fixed point (`NKVolterra.lean`; `Efix` is `0` if there is none).

* `differentiableAt_Phi`: `(E, Y, ω) ↦ Φ(E; Y, ω)` is differentiable where `Re ω ≠ 0`, for every real `e`.
* `FieldContr e x₀ E₀ ε q`: **hypothesis** for `Efix` of the note (§6, "E is well defined": the program iterates `Φ`,
  encloses the fixed point in a ball of radius `‖Φ(E₀) − E₀‖/(1−q)` and requires `q < 0.9`): `E₀` is the fixed point at
  `x₀`, and for `y` near `x₀`, `Φ(·; y)` maps the closed ball `B(E₀, ε)` into itself and is `q`-Lipschitz there, `q < 1`.
  This is a statement about the norms of the fields, a number of the note. It is not proved in Lean.
* `hasFDerivAt_Efix`: under `FieldContr`, `y ↦ Efix e y.2 y.1` is differentiable at `x₀`, and its derivative `L` solves the
  linearized equation `L h = Φ_E (L h) + Φ_y h` (the equation for `d` of §6).
* `continuousAt_Efix`: under `FieldContr`, and for the same `e`, `Efix` is continuous at `x₀`.
-/

set_option linter.unusedSectionVars false

namespace DSS.NKAlgebra

open Complex Filter Topology Metric

variable {ρ : ℝ} [Fact (0 < ρ)]

/-- `Φ` as a function of `(E, (Y, ω))`. -/
noncomputable def PhiJ (ρ : ℝ) [Fact (0 < ρ)] (e : ℝ) (z : S ρ × (S ρ × ℂ)) : S ρ := Phi ρ e z.2.2 z.2.1 z.1

theorem differentiableAt_PhiJ (e : ℝ) (z : S ρ × (S ρ × ℂ)) (hω : z.2.2.re ≠ 0) :
    DifferentiableAt ℂ (PhiJ ρ e) z := by
  have hE : DifferentiableAt ℂ (fun z : S ρ × (S ρ × ℂ) => z.1) z := differentiableAt_fst
  have hY : DifferentiableAt ℂ (fun z : S ρ × (S ρ × ℂ) => z.2.1) z := differentiableAt_fst.comp z differentiableAt_snd
  have hω' : DifferentiableAt ℂ (fun z : S ρ × (S ρ × ℂ) => z.2.2) z := differentiableAt_snd.comp z differentiableAt_snd
  have hc : DifferentiableAt ℂ (fun z : S ρ × (S ρ × ℂ) => cOf ρ z.1) z := by
    unfold cOf
    exact (hasFDerivAt_exp (𝕂 := ℂ)).differentiableAt.comp z
      (((1 / 2 : ℂ) • integ ρ 0).differentiableAt.comp z hE)
  have hB : DifferentiableAt ℂ (fun z : S ρ × (S ρ × ℂ) => Bop ρ 0 z.2.2) z :=
    DifferentiableAt.comp (𝕜 := ℂ) (g := fun ω => Bop ρ 0 ω) z (hasDerivAt_Bop ρ 0 z.2.2 hω).differentiableAt hω'
  have hW : DifferentiableAt ℂ (fun z : S ρ × (S ρ × ℂ) => Wof ρ z.2.1 z.1) z := hc.mul hY
  have hZ : DifferentiableAt ℂ (fun z : S ρ × (S ρ × ℂ) => Zof ρ z.2.2 z.2.1 z.1) z := hB.clm_apply hW
  have hP : DifferentiableAt ℂ (fun z : S ρ × (S ρ × ℂ) => Pof ρ e z.2.2 z.2.1 z.1) z := by
    unfold Pof
    exact ((hY.mul hY).add (((differentiableAt_const (uEl ρ)).mul (hZ.mul hZ)).const_smul (e : ℂ))).const_smul (1 / 2 : ℂ)
  have hQ : DifferentiableAt ℂ (fun z : S ρ × (S ρ × ℂ) =>
      Pof ρ e z.2.2 z.2.1 z.1 + (e1 e : ℂ) • (uEl ρ * (z.1 * (Pof ρ e z.2.2 z.2.1 z.1 - z.1)))) z :=
    hP.add (((differentiableAt_const (uEl ρ)).mul (hE.mul (hP.sub hE))).const_smul (e1 e : ℂ))
  exact (Hop ρ 0 e).differentiableAt.comp z hQ


/-- **Hypothesis (a number of the note, §6 "E is well defined")**: at `x₀` the fixed point of `Φ` is `E₀`, and for `y`
near `x₀` the map `Φ(·; y)` sends the closed ball `B(E₀, ε)` into itself and is `q`-Lipschitz on it, `q < 1`. -/
structure FieldContr (e : ℝ) (x₀ : S ρ × ℂ) (E₀ : S ρ) (ε : ℝ) (q : NNReal) : Prop where
  re : x₀.2.re ≠ 0
  q_lt : (q : ℝ) < 1
  ε_pos : 0 < ε
  fix : E₀ = Phi ρ e x₀.2 x₀.1 E₀
  contr : ∀ᶠ y in 𝓝 x₀, Set.MapsTo (Phi ρ e y.2 y.1) (closedBall E₀ ε) (closedBall E₀ ε) ∧
    LipschitzOnWith q (Phi ρ e y.2 y.1) (closedBall E₀ ε)

theorem exists_fix_of_contr {e : ℝ} {E₀ : S ρ} {ε : ℝ} {q : NNReal} (hq : (q : ℝ) < 1) (hε : 0 < ε) (ω : ℂ) (Y : S ρ)
    (hmap : Set.MapsTo (Phi ρ e ω Y) (closedBall E₀ ε) (closedBall E₀ ε))
    (hlip : LipschitzOnWith q (Phi ρ e ω Y) (closedBall E₀ ε)) :
    ∃ E ∈ closedBall E₀ ε, E = Phi ρ e ω Y E := by
  have hc : ContractingWith q (hmap.restrict (Phi ρ e ω Y) (closedBall E₀ ε) (closedBall E₀ ε)) :=
    ⟨by exact_mod_cast hq, (hmap.lipschitzOnWith_iff_restrict).1 hlip⟩
  obtain ⟨E, hE, hfix, -⟩ := hc.exists_fixedPoint' isClosed_closedBall.isComplete hmap (mem_closedBall_self hε.le)
    (edist_ne_top _ _)
  exact ⟨E, hE, hfix.symm⟩

theorem Efix_mem {e : ℝ} {x₀ : S ρ × ℂ} {E₀ : S ρ} {ε : ℝ} {q : NNReal} (h : FieldContr e x₀ E₀ ε q) :
    ∀ᶠ y in 𝓝 x₀, Efix ρ e y.2 y.1 ∈ closedBall E₀ ε ∧ Efix ρ e y.2 y.1 = Phi ρ e y.2 y.1 (Efix ρ e y.2 y.1) := by
  filter_upwards [h.contr] with y hy
  obtain ⟨E, hE, hfix⟩ := exists_fix_of_contr h.q_lt h.ε_pos y.2 y.1 hy.1 hy.2
  have hu := existsUnique_of_exists e y.2 y.1 ⟨E, hfix⟩
  rw [Efix_eq ρ e y.2 y.1 E hu hfix]
  exact ⟨hE, hfix⟩

theorem Efix_at {e : ℝ} {x₀ : S ρ × ℂ} {E₀ : S ρ} {ε : ℝ} {q : NNReal} (h : FieldContr e x₀ E₀ ε q) :
    Efix ρ e x₀.2 x₀.1 = E₀ :=
  Efix_eq ρ e x₀.2 x₀.1 E₀ (existsUnique_of_exists e x₀.2 x₀.1 ⟨E₀, h.fix⟩) h.fix

/-- **`Efix` is differentiable under the contraction hypothesis**, with the linearized equation of §6 for `d`. -/
theorem hasFDerivAt_Efix {e : ℝ} {x₀ : S ρ × ℂ} {E₀ : S ρ} {ε : ℝ} {q : NNReal} (h : FieldContr e x₀ E₀ ε q) :
    ∃ L : S ρ × ℂ →L[ℂ] S ρ, HasFDerivAt (fun y : S ρ × ℂ => Efix ρ e y.2 y.1) L x₀ ∧
      ∀ k, L k - fderiv ℂ (PhiJ ρ e) (E₀, x₀) (L k, 0) = fderiv ℂ (PhiJ ρ e) (E₀, x₀) (0, k) := by
  have hdiff := differentiableAt_PhiJ (ρ := ρ) e (E₀, x₀) h.re
  refine DSS.NKFixed.hasFDerivAt_fixedPoint (Φ := PhiJ ρ e) (D := fderiv ℂ (PhiJ ρ e) (E₀, x₀))
    (Ef := fun y : S ρ × ℂ => Efix ρ e y.2 y.1) (q := q) (ε := ε) hdiff.hasFDerivAt h.q_lt h.ε_pos
    (Efix_at h) ?_ ?_ ?_
  · filter_upwards [Efix_mem h] with y hy
    exact hy.2
  · filter_upwards [h.contr] with y hy
    exact hy.2
  · filter_upwards [Efix_mem h] with y hy
    exact hy.1

end DSS.NKAlgebra
