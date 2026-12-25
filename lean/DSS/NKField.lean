import DSS.NKVolterra
import DSS.NKFixed
import Mathlib.Topology.MetricSpace.Contracting
import Mathlib.Analysis.Normed.Group.Tannery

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


/-! ### Continuity in `e` -/

theorem hBdd_apply (e : ℝ) (he : 0 ≤ e ∧ e < 1) (p : Idx) :
    hBdd e p = ((1 / (1 + e1 e * (2 * (p.1 : ℝ) + 2)) : ℝ) : ℂ) := by
  simp [hBdd, he]

theorem continuousOn_e1 : ContinuousOn e1 (Set.Ico (0 : ℝ) 1) := by
  unfold e1
  refine ContinuousOn.div continuousOn_id (continuousOn_const.sub continuousOn_id) fun e he => ?_
  have := he.2; show (1 : ℝ) - e ≠ 0; linarith

theorem continuousOn_hBdd (p : Idx) : ContinuousOn (fun e => hBdd e p) (Set.Ico 0 1) := by
  have h1 : ContinuousOn (fun e : ℝ => ((1 / (1 + e1 e * (2 * (p.1 : ℝ) + 2)) : ℝ) : ℂ)) (Set.Ico 0 1) := by
    refine Complex.continuous_ofReal.comp_continuousOn (ContinuousOn.div continuousOn_const
      (continuousOn_const.add (continuousOn_e1.mul continuousOn_const)) fun e he => ?_)
    have h0 : 0 ≤ e1 e := div_nonneg he.1 (by linarith [he.2])
    nlinarith [(Nat.cast_nonneg p.1 : (0 : ℝ) ≤ p.1)]
  exact h1.congr fun e he => hBdd_apply e ⟨he.1, he.2⟩ p

theorem norm_hBdd_le (e : ℝ) : ‖hBdd e‖ ≤ 1 := by
  unfold hBdd; split_ifs with h
  · exact BoundedContinuousFunction.norm_ofNormedAddCommGroup_le _ zero_le_one _
  · simp

/-- `e ↦ H_e f` is continuous on `[0, 1)` for each `f` (strongly, not in the operator norm: `‖H_e − 1‖ = 1`). -/
theorem continuousOn_Hop (f : S ρ) : ContinuousOn (fun e => Hop ρ 0 e f) (Set.Ico 0 1) := by
  intro e₀ he₀
  rw [ContinuousWithinAt, tendsto_iff_norm_sub_tendsto_zero]
  have hnorm : ∀ e : ℝ, ‖Hop ρ 0 e f - Hop ρ 0 e₀ f‖ =
      ∑' p : Idx, ‖(hBdd e p - hBdd e₀ p)‖ * (‖Alg.coef p f‖ * wt ρ 0 p) := by
    intro e
    rw [Alg.norm_eq_tsum]
    refine tsum_congr fun p => ?_
    have : Alg.coef p (Hop ρ 0 e f - Hop ρ 0 e₀ f) = (hBdd e p - hBdd e₀ p) * Alg.coef p f := by
      rw [map_sub]; unfold Hop; rw [coef_diagA, coef_diagA]; ring
    rw [this, norm_mul]; ring
  have hle : ∀ e : ℝ, ∀ p : Idx,
      ‖‖(hBdd e p - hBdd e₀ p)‖ * (‖Alg.coef p f‖ * wt ρ 0 p)‖ ≤ 2 * (‖Alg.coef p f‖ * wt ρ 0 p) := by
    intro e p
    have hnn : 0 ≤ ‖(hBdd e p - hBdd e₀ p)‖ * (‖Alg.coef p f‖ * wt ρ 0 p) :=
      mul_nonneg (norm_nonneg _) (mul_nonneg (norm_nonneg _) (Weight.pos p).le)
    rw [Real.norm_of_nonneg hnn]
    refine mul_le_mul_of_nonneg_right ?_ (mul_nonneg (norm_nonneg _) (Weight.pos p).le)
    calc ‖hBdd e p - hBdd e₀ p‖ ≤ ‖hBdd e p‖ + ‖hBdd e₀ p‖ := norm_sub_le _ _
      _ ≤ ‖hBdd e‖ + ‖hBdd e₀‖ := add_le_add (BoundedContinuousFunction.norm_coe_le_norm _ _)
          (BoundedContinuousFunction.norm_coe_le_norm _ _)
      _ ≤ 1 + 1 := add_le_add (norm_hBdd_le e) (norm_hBdd_le e₀)
      _ = 2 := by norm_num
  have hlim : ∀ p : Idx, Tendsto (fun e => ‖(hBdd e p - hBdd e₀ p)‖ * (‖Alg.coef p f‖ * wt ρ 0 p))
      (𝓝[Set.Ico 0 1] e₀) (𝓝 (0 * (‖Alg.coef p f‖ * wt ρ 0 p))) := by
    intro p
    have hc := continuousOn_hBdd p e₀ he₀
    have h2 : Tendsto (fun e => hBdd e p - hBdd e₀ p) (𝓝[Set.Ico 0 1] e₀) (𝓝 0) := by
      simpa using hc.tendsto.sub_const (hBdd e₀ p)
    exact (tendsto_norm_zero.comp h2 |>.mul_const _ |> fun h => by simpa using h)
  have := tendsto_tsum_of_dominated_convergence (𝓕 := 𝓝[Set.Ico 0 1] e₀)
    (bound := fun p : Idx => 2 * (‖Alg.coef p f‖ * wt ρ 0 p)) ((Alg.summable_coef f).mul_left 2) hlim
    (Eventually.of_forall hle)
  simpa [hnorm] using this


theorem continuousOn_Hop_comp {s : Set ℝ} (hs : s ⊆ Set.Ico 0 1) {Q : ℝ → S ρ} (hQ : ContinuousOn Q s) :
    ContinuousOn (fun e => Hop ρ 0 e (Q e)) s := by
  intro e₀ he₀
  rw [ContinuousWithinAt, tendsto_iff_norm_sub_tendsto_zero]
  have h1 : Tendsto (fun e => ‖Q e - Q e₀‖) (𝓝[s] e₀) (𝓝 0) := by
    exact tendsto_iff_norm_sub_tendsto_zero.1 (hQ e₀ he₀)
  have h2 : Tendsto (fun e => ‖Hop ρ 0 e (Q e₀) - Hop ρ 0 e₀ (Q e₀)‖) (𝓝[s] e₀) (𝓝 0) := by
    exact tendsto_iff_norm_sub_tendsto_zero.1 (((continuousOn_Hop (Q e₀)).mono hs) e₀ he₀)
  have h3 := h1.add h2
  rw [add_zero] at h3
  refine squeeze_zero (fun e => norm_nonneg _) (fun e => ?_) h3
  have : Hop ρ 0 e (Q e) - Hop ρ 0 e₀ (Q e₀) =
      Hop ρ 0 e (Q e - Q e₀) + (Hop ρ 0 e (Q e₀) - Hop ρ 0 e₀ (Q e₀)) := by rw [map_sub]; abel
  rw [this]
  refine (norm_add_le _ _).trans (add_le_add ?_ le_rfl)
  calc ‖Hop ρ 0 e (Q e - Q e₀)‖ ≤ ‖Hop ρ 0 e‖ * ‖Q e - Q e₀‖ := (Hop ρ 0 e).le_opNorm _
    _ ≤ 1 * ‖Q e - Q e₀‖ := mul_le_mul_of_nonneg_right (norm_Hop_le ρ 0 e) (norm_nonneg _)
    _ = _ := one_mul _

theorem continuousOn_Phi (ω : ℂ) (Y E : S ρ) : ContinuousOn (fun e => Phi ρ e ω Y E) (Set.Ico 0 1) := by
  unfold Phi
  refine continuousOn_Hop_comp subset_rfl ?_
  have hP : ContinuousOn (fun e : ℝ => Pof ρ e ω Y E) (Set.Ico 0 1) := by
    unfold Pof
    have hc : Continuous (fun e : ℝ => Y * Y + (e : ℂ) • (uEl ρ * (Zof ρ ω Y E * Zof ρ ω Y E))) :=
      continuous_const.add (Complex.continuous_ofReal.smul continuous_const)
    exact (hc.const_smul (1 / 2 : ℂ)).continuousOn
  have he1 : ContinuousOn (fun e : ℝ => (e1 e : ℂ)) (Set.Ico 0 1) :=
    Complex.continuous_ofReal.comp_continuousOn continuousOn_e1
  exact hP.add (he1.smul (continuousOn_const.mul (continuousOn_const.mul (hP.sub continuousOn_const))))


theorem continuous_nuB : Continuous nuB := by
  have : LipschitzWith 1 nuB := LipschitzWith.of_dist_le_mul fun e e' => by
    rw [NNReal.coe_one, one_mul, BoundedContinuousFunction.dist_le (dist_nonneg)]
    intro p
    rw [nuB_apply, nuB_apply, Complex.dist_eq, ← Complex.ofReal_sub, Complex.norm_real, Real.dist_eq]
    simp
  exact this.continuous

theorem continuous_Aop (ω : ℂ) : Continuous (fun e : ℝ => Aop ρ 0 e ω) :=
  (diagCLM (w := wt ρ 0)).continuous.comp (continuous_nuB.mul continuous_const)

theorem continuous_cOf : Continuous (cOf ρ) := by
  unfold cOf
  have hexp : Continuous (NormedSpace.exp : S ρ → S ρ) :=
    continuous_iff_continuousAt.2 fun x => (hasFDerivAt_exp (𝕂 := ℂ) (x := x)).continuousAt
  exact hexp.comp (((1 / 2 : ℂ) • integ ρ 0).continuous)

theorem continuous_Gof (ω : ℂ) (Y : S ρ) : Continuous (fun E : S ρ => Gof ρ ω Y E) := by
  unfold Gof Zof Wof
  exact (continuous_cOf).mul ((Bop ρ 0 ω).continuous.comp ((continuous_cOf).mul continuous_const))

/-- **Hypothesis** (as `FieldContr`, and also for `e'` near `e` inside the box `P`). -/
structure FieldContrE (P : Set ℝ) (e : ℝ) (x : S ρ × ℂ) (E₀ : S ρ) (ε : ℝ) (q : NNReal) : Prop
    extends FieldContr e x E₀ ε q where
  contr_e : ∀ᶠ e' in 𝓝[P] e, Set.MapsTo (Phi ρ e' x.2 x.1) (closedBall E₀ ε) (closedBall E₀ ε) ∧
    LipschitzOnWith q (Phi ρ e' x.2 x.1) (closedBall E₀ ε)

theorem continuousWithinAt_Efix_e {P : Set ℝ} (hP : P ⊆ Set.Ico 0 1) {e : ℝ} (he : e ∈ P) {x : S ρ × ℂ}
    {E₀ : S ρ} {ε : ℝ} {q : NNReal} (h : FieldContrE P e x E₀ ε q) :
    ContinuousWithinAt (fun e' => Efix ρ e' x.2 x.1) P e := by
  rw [ContinuousWithinAt, Efix_at h.toFieldContr, tendsto_iff_norm_sub_tendsto_zero]
  have hq0 : 0 < 1 - (q : ℝ) := by linarith [h.q_lt]
  have hδ : Tendsto (fun e' => ‖Phi ρ e' x.2 x.1 E₀ - Phi ρ e x.2 x.1 E₀‖) (𝓝[P] e) (𝓝 0) :=
    tendsto_iff_norm_sub_tendsto_zero.1 (((continuousOn_Phi x.2 x.1 E₀).mono hP) e he)
  have hδ' := hδ.div_const (1 - (q : ℝ))
  rw [zero_div] at hδ'
  refine squeeze_zero' (Eventually.of_forall fun e' => norm_nonneg _) ?_ hδ'
  filter_upwards [h.contr_e] with e' hy
  obtain ⟨E, hE, hfix⟩ := exists_fix_of_contr h.q_lt h.ε_pos x.2 x.1 hy.1 hy.2
  have hu := existsUnique_of_exists e' x.2 x.1 ⟨E, hfix⟩
  rw [Efix_eq ρ e' x.2 x.1 E hu hfix]
  have hlip := hy.2.dist_le_mul E hE E₀ (mem_closedBall_self h.ε_pos.le)
  rw [dist_eq_norm, dist_eq_norm] at hlip
  have h0 : E₀ = Phi ρ e x.2 x.1 E₀ := h.fix
  have : E - E₀ = (Phi ρ e' x.2 x.1 E - Phi ρ e' x.2 x.1 E₀) + (Phi ρ e' x.2 x.1 E₀ - Phi ρ e x.2 x.1 E₀) := by
    rw [sub_add_sub_cancel, ← hfix, ← h0]
  have h1 : ‖E - E₀‖ ≤ ‖Phi ρ e' x.2 x.1 E - Phi ρ e' x.2 x.1 E₀‖ + ‖Phi ρ e' x.2 x.1 E₀ - Phi ρ e x.2 x.1 E₀‖ := by
    rw [this]; exact norm_add_le _ _
  rw [le_div_iff₀ hq0]
  nlinarith [norm_nonneg (E - E₀)]


/-- **`F` is differentiable under the contraction hypothesis, with the note's derivative**: `L h = dFgen` with `d` the
solution of the linearized equation for `E` (`hasFDerivAt_Efix`). -/
theorem hasFDerivAt_Fmap {e : ℝ} {x₀ : S ρ × ℂ} {E₀ : S ρ} {ε : ℝ} {q : NNReal} (h : FieldContr e x₀ E₀ ε q) :
    ∃ (L : S ρ × ℂ →L[ℂ] S ρ × ℂ) (dE : S ρ × ℂ →L[ℂ] S ρ), HasFDerivAt (Fmap ρ e) L x₀ ∧
      HasFDerivAt (fun y : S ρ × ℂ => Efix ρ e y.2 y.1) dE x₀ ∧
      (∀ k, dE k - fderiv ℂ (PhiJ ρ e) (E₀, x₀) (dE k, 0) = fderiv ℂ (PhiJ ρ e) (E₀, x₀) (0, k)) ∧
      ∀ k, L k = dFgen ρ e x₀ E₀ dE k := by
  obtain ⟨dE, hdE, heq⟩ := hasFDerivAt_Efix h
  obtain ⟨L, hL, hLf⟩ := hasFDerivAt_Fgen ρ e x₀ h.re (fun y : S ρ × ℂ => Efix ρ e y.2 y.1) dE hdE
  refine ⟨L, dE, hL, hdE, heq, fun k => ?_⟩
  rw [hLf k, Efix_at h]

theorem continuousWithinAt_Fmap_e {P : Set ℝ} (hP : P ⊆ Set.Ico 0 1) {e : ℝ} (he : e ∈ P) {x : S ρ × ℂ}
    {E₀ : S ρ} {ε : ℝ} {q : NNReal} (h : FieldContrE P e x E₀ ε q) :
    ContinuousWithinAt (fun e' => Fmap ρ e' x) P e := by
  have hE := continuousWithinAt_Efix_e hP he h
  have hG : ContinuousWithinAt (fun e' => Gof ρ x.2 x.1 (Efix ρ e' x.2 x.1)) P e :=
    (continuous_Gof x.2 x.1).continuousAt.comp_continuousWithinAt hE
  have hA : ContinuousWithinAt (fun e' => Aop ρ 0 e' x.2 (Gof ρ x.2 x.1 (Efix ρ e' x.2 x.1))) P e :=
    ((continuous_Aop x.2).continuousWithinAt).clm_apply hG
  exact (continuousWithinAt_const.sub hA).prodMk continuousWithinAt_const

end DSS.NKAlgebra
