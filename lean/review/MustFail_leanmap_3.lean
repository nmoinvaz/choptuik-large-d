import DSS.NKFinal
import DSS.NKCertLocal
import DSS.NKLemma1

/-!
#1329 (leanmap, proof/FORMAL.md rows 61 to 63): for every theorem of `DSS/NKField.lean`, `DSS/NKSpace.lean`, `DSS/NKCertLocal.lean`, `DSS/NKConcrete.lean`, a copy `wrong_<name>` whose
conclusion `P` is replaced by `¬ P`, under the proof script of the true theorem. This file must NOT compile.
From `lean/`:

    lake env lean review/MustFail_leanmap_3.lean     -- exit 1, with 40 errors

Made by `review/make_mustfail_leanmap.py` from the sources.
-/

-- NKField
set_option linter.unusedSectionVars false
namespace DSS.NKAlgebra
open Complex Filter Topology Metric
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_differentiableAt_PhiJ (e : ℝ) (z : S ρ × (S ρ × ℂ)) (hω : z.2.2.re ≠ 0) : ¬ (DifferentiableAt ℂ (PhiJ ρ e) z) := by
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
theorem wrong_exists_fix_of_contr {e : ℝ} {E₀ : S ρ} {ε : ℝ} {q : NNReal} (hq : (q : ℝ) < 1) (hε : 0 < ε) (ω : ℂ) (Y : S ρ)
    (hmap : Set.MapsTo (Phi ρ e ω Y) (closedBall E₀ ε) (closedBall E₀ ε))
    (hlip : LipschitzOnWith q (Phi ρ e ω Y) (closedBall E₀ ε)) : ¬ (∃ E ∈ closedBall E₀ ε, E = Phi ρ e ω Y E) := by
  have hc : ContractingWith q (hmap.restrict (Phi ρ e ω Y) (closedBall E₀ ε) (closedBall E₀ ε)) :=
    ⟨by exact_mod_cast hq, (hmap.lipschitzOnWith_iff_restrict).1 hlip⟩
  obtain ⟨E, hE, hfix, -⟩ := hc.exists_fixedPoint' isClosed_closedBall.isComplete hmap (mem_closedBall_self hε.le)
    (edist_ne_top _ _)
  exact ⟨E, hE, hfix.symm⟩
theorem wrong_Efix_mem {e : ℝ} {x₀ : S ρ × ℂ} {E₀ : S ρ} {ε : ℝ} {q : NNReal} (h : FieldContr e x₀ E₀ ε q) : ¬ (∀ᶠ y in 𝓝 x₀, Efix ρ e y.2 y.1 ∈ closedBall E₀ ε ∧ Efix ρ e y.2 y.1 = Phi ρ e y.2 y.1 (Efix ρ e y.2 y.1)) := by
  filter_upwards [h.contr] with y hy
  obtain ⟨E, hE, hfix⟩ := exists_fix_of_contr h.q_lt h.ε_pos y.2 y.1 hy.1 hy.2
  have hu := existsUnique_of_exists e y.2 y.1 ⟨E, hfix⟩
  rw [Efix_eq ρ e y.2 y.1 E hu hfix]
  exact ⟨hE, hfix⟩
theorem wrong_Efix_at {e : ℝ} {x₀ : S ρ × ℂ} {E₀ : S ρ} {ε : ℝ} {q : NNReal} (h : FieldContr e x₀ E₀ ε q) : ¬ (Efix ρ e x₀.2 x₀.1 = E₀) :=
  Efix_eq ρ e x₀.2 x₀.1 E₀ (existsUnique_of_exists e x₀.2 x₀.1 ⟨E₀, h.fix⟩) h.fix
theorem wrong_hasFDerivAt_Efix {e : ℝ} {x₀ : S ρ × ℂ} {E₀ : S ρ} {ε : ℝ} {q : NNReal} (h : FieldContr e x₀ E₀ ε q) : ¬ (∃ L : S ρ × ℂ →L[ℂ] S ρ, HasFDerivAt (fun y : S ρ × ℂ => Efix ρ e y.2 y.1) L x₀ ∧
      ∀ k, L k - fderiv ℂ (PhiJ ρ e) (E₀, x₀) (L k, 0) = fderiv ℂ (PhiJ ρ e) (E₀, x₀) (0, k)) := by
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
theorem wrong_hBdd_apply (e : ℝ) (he : 0 ≤ e ∧ e < 1) (p : Idx) : ¬ (hBdd e p = ((1 / (1 + e1 e * (2 * (p.1 : ℝ) + 2)) : ℝ) : ℂ)) := by
  simp [hBdd, he]
theorem wrong_continuousOn_e1 : ¬ (ContinuousOn e1 (Set.Ico (0 : ℝ) 1)) := by
  unfold e1
  refine ContinuousOn.div continuousOn_id (continuousOn_const.sub continuousOn_id) fun e he => ?_
  have := he.2; show (1 : ℝ) - e ≠ 0; linarith
theorem wrong_continuousOn_hBdd (p : Idx) : ¬ (ContinuousOn (fun e => hBdd e p) (Set.Ico 0 1)) := by
  have h1 : ContinuousOn (fun e : ℝ => ((1 / (1 + e1 e * (2 * (p.1 : ℝ) + 2)) : ℝ) : ℂ)) (Set.Ico 0 1) := by
    refine Complex.continuous_ofReal.comp_continuousOn (ContinuousOn.div continuousOn_const
      (continuousOn_const.add (continuousOn_e1.mul continuousOn_const)) fun e he => ?_)
    have h0 : 0 ≤ e1 e := div_nonneg he.1 (by linarith [he.2])
    nlinarith [(Nat.cast_nonneg p.1 : (0 : ℝ) ≤ p.1)]
  exact h1.congr fun e he => hBdd_apply e ⟨he.1, he.2⟩ p
theorem wrong_norm_hBdd_le (e : ℝ) : ¬ (‖hBdd e‖ ≤ 1) := by
  unfold hBdd; split_ifs with h
  · exact BoundedContinuousFunction.norm_ofNormedAddCommGroup_le _ zero_le_one _
  · simp
theorem wrong_continuousOn_Hop (f : S ρ) : ¬ (ContinuousOn (fun e => Hop ρ 0 e f) (Set.Ico 0 1)) := by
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
theorem wrong_continuousOn_Hop_comp {s : Set ℝ} (hs : s ⊆ Set.Ico 0 1) {Q : ℝ → S ρ} (hQ : ContinuousOn Q s) : ¬ (ContinuousOn (fun e => Hop ρ 0 e (Q e)) s) := by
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
theorem wrong_continuousOn_Phi (ω : ℂ) (Y E : S ρ) : ¬ (ContinuousOn (fun e => Phi ρ e ω Y E) (Set.Ico 0 1)) := by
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
theorem wrong_continuous_nuB : ¬ (Continuous nuB) := by
  have : LipschitzWith 1 nuB := LipschitzWith.of_dist_le_mul fun e e' => by
    rw [NNReal.coe_one, one_mul, BoundedContinuousFunction.dist_le (dist_nonneg)]
    intro p
    rw [nuB_apply, nuB_apply, Complex.dist_eq, ← Complex.ofReal_sub, Complex.norm_real, Real.dist_eq]
    simp
  exact this.continuous
theorem wrong_continuous_Aop (ω : ℂ) : ¬ (Continuous (fun e : ℝ => Aop ρ 0 e ω)) :=
  (diagCLM (w := wt ρ 0)).continuous.comp (continuous_nuB.mul continuous_const)
theorem wrong_continuous_cOf : ¬ (Continuous (cOf ρ)) := by
  unfold cOf
  have hexp : Continuous (NormedSpace.exp : S ρ → S ρ) :=
    continuous_iff_continuousAt.2 fun x => (hasFDerivAt_exp (𝕂 := ℂ) (x := x)).continuousAt
  exact hexp.comp (((1 / 2 : ℂ) • integ ρ 0).continuous)
theorem wrong_continuous_Gof (ω : ℂ) (Y : S ρ) : ¬ (Continuous (fun E : S ρ => Gof ρ ω Y E)) := by
  unfold Gof Zof Wof
  exact (continuous_cOf).mul ((Bop ρ 0 ω).continuous.comp ((continuous_cOf).mul continuous_const))
theorem wrong_continuousWithinAt_Efix_e {P : Set ℝ} (hP : P ⊆ Set.Ico 0 1) {e : ℝ} (he : e ∈ P) {x : S ρ × ℂ}
    {E₀ : S ρ} {ε : ℝ} {q : NNReal} (h : FieldContrE P e x E₀ ε q) : ¬ (ContinuousWithinAt (fun e' => Efix ρ e' x.2 x.1) P e) := by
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
theorem wrong_hasFDerivAt_Fmap {e : ℝ} {x₀ : S ρ × ℂ} {E₀ : S ρ} {ε : ℝ} {q : NNReal} (h : FieldContr e x₀ E₀ ε q) : ¬ (∃ (L : S ρ × ℂ →L[ℂ] S ρ × ℂ) (dE : S ρ × ℂ →L[ℂ] S ρ), HasFDerivAt (Fmap ρ e) L x₀ ∧
      HasFDerivAt (fun y : S ρ × ℂ => Efix ρ e y.2 y.1) dE x₀ ∧
      (∀ k, dE k - fderiv ℂ (PhiJ ρ e) (E₀, x₀) (dE k, 0) = fderiv ℂ (PhiJ ρ e) (E₀, x₀) (0, k)) ∧
      ∀ k, L k = dFgen ρ e x₀ E₀ dE k) := by
  obtain ⟨dE, hdE, heq⟩ := hasFDerivAt_Efix h
  obtain ⟨L, hL, hLf⟩ := hasFDerivAt_Fgen ρ e x₀ h.re (fun y : S ρ × ℂ => Efix ρ e y.2 y.1) dE hdE
  refine ⟨L, dE, hL, hdE, heq, fun k => ?_⟩
  rw [hLf k, Efix_at h]
theorem wrong_continuousWithinAt_Fmap_e {P : Set ℝ} (hP : P ⊆ Set.Ico 0 1) {e : ℝ} (he : e ∈ P) {x : S ρ × ℂ}
    {E₀ : S ρ} {ε : ℝ} {q : NNReal} (h : FieldContrE P e x E₀ ε q) : ¬ (ContinuousWithinAt (fun e' => Fmap ρ e' x) P e) := by
  have hE := continuousWithinAt_Efix_e hP he h
  have hG : ContinuousWithinAt (fun e' => Gof ρ x.2 x.1 (Efix ρ e' x.2 x.1)) P e :=
    (continuous_Gof x.2 x.1).continuousAt.comp_continuousWithinAt hE
  have hA : ContinuousWithinAt (fun e' => Aop ρ 0 e' x.2 (Gof ρ x.2 x.1 (Efix ρ e' x.2 x.1))) P e :=
    ((continuous_Aop x.2).continuousWithinAt).clm_apply hG
  exact (continuousWithinAt_const.sub hA).prodMk continuousWithinAt_const
end DSS.NKAlgebra

-- NKSpace
set_option linter.unusedSectionVars false
namespace DSS.NKAlgebra
open Complex Filter Topology Metric
section Sub
variable {𝕜 : Type*} [NontriviallyNormedField 𝕜] {X : Type*} [NormedAddCommGroup X] [NormedSpace 𝕜 X]
theorem wrong_fderiv_mem_of_maps {V : Submodule 𝕜 X} (hV : IsClosed (V : Set X)) {f : X → X} {L : X →L[𝕜] X} {x : X}
    (hx : x ∈ V) (hf : HasFDerivAt f L x) (hmaps : ∀ y ∈ V, f y ∈ V) {h : X} (hh : h ∈ V) : ¬ (L h ∈ V) := by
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
theorem wrong_hasFDerivAt_subtype {V : Submodule 𝕜 X} (hV : IsClosed (V : Set X)) {f : X → X} {L : X →L[𝕜] X} {x : X}
    (hx : x ∈ V) (hf : HasFDerivAt f L x) (hmaps : ∀ y ∈ V, f y ∈ V) : ¬ (∃ LV : V →L[𝕜] V, HasFDerivAt (fun y : V => (⟨f y, hmaps y y.2⟩ : V)) LV ⟨x, hx⟩ ∧
      ∀ h : V, (LV h : X) = L h) := by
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
theorem wrong_norm_XP (x : XP ρ) : ¬ (‖x‖ = ‖(thetaX ρ x).1‖ + ‖(thetaX ρ x).2‖) := WithLp.prod_norm_eq_of_L1 x
theorem wrong_hasFDerivAt_Fx {e : ℝ} {x : XP ρ} {L : S ρ × ℂ →L[ℂ] S ρ × ℂ} (h : HasFDerivAt (Fmap ρ e) L (thetaX ρ x)) : ¬ (HasFDerivAt (Fx ρ e) (((thetaX ρ).symm : S ρ × ℂ →L[ℂ] XP ρ).comp (L.comp (thetaX ρ : XP ρ →L[ℂ] S ρ × ℂ))) x) := by
  have h1 := (thetaX ρ).hasFDerivAt (x := x)
  have h2 := HasFDerivAt.comp (𝕜 := ℂ) (g := Fmap ρ e) x h h1
  exact (thetaX ρ).symm.hasFDerivAt.comp x h2
theorem wrong_isClosed_Xodd : ¬ (IsClosed (Xodd ρ : Set (XP ρ))) := by
  have : (Xodd ρ : Set (XP ρ)) = ⋂ (j : ℕ) (μ : ℤ) (_ : Even μ),
      {x : XP ρ | Alg.coef (j, μ) (thetaX ρ x).1 = 0} := by
    ext x; simp [Xodd]
  rw [this]
  exact isClosed_iInter fun j => isClosed_iInter fun μ => isClosed_iInter fun _ =>
    isClosed_eq ((Alg.coef (j, μ)).continuous.comp (continuous_fst.comp (thetaX ρ).continuous)) continuous_const
end DSS.NKAlgebra

-- NKCertLocal
namespace DSS.NKCertificate
open Metric Set Filter Topology DSS.NKCert DSS.NKBox DSS.NKNumbers DSS.NKStored
section Box'
variable {𝕜 : Type*} [RCLike 𝕜] {E : Type*} [NormedAddCommGroup E] [NormedSpace 𝕜 E] [CompleteSpace E]
variable {α : Type*} [TopologicalSpace α]
variable {F : α → E → E} {P : Set α} {x₀ : α → E} {X : α → E →L[𝕜] E} {F' : α → E → E →L[𝕜] E} {R Z C r : ℝ}
theorem wrong_box_branch' (hB : BoxEncl F P x₀ X F' R Z C r) (hc : Closes R Z C r)
    (hx₀ : ContinuousOn x₀ P) (hX : ContinuousOn X P) (hF : ∀ e ∈ P, ∀ x, UniqueZero (F e) (x₀ e) r x → ContinuousWithinAt (fun e' => F e' x) P e) : ¬ (∃ z : α → E, IsBranch F P x₀ r z ∧ ContinuousOn z P) := by
  have hex : ∀ e, ∃ x, e ∈ P → UniqueZero (F e) (x₀ e) r x := fun e => by
    by_cases he : e ∈ P
    · obtain ⟨z, hz⟩ := (hB e he).existsUnique hc
      exact ⟨z, fun _ => hz⟩
    · exact ⟨0, fun h => absurd h he⟩
  choose z hz using hex
  refine ⟨z, fun e he => hz e he, fun e he => ?_⟩
  set D := 1 - Z - C * r / 2 with hD
  have hDpos : 0 < D := margin_pos hc
  have hRD : R < D * r := R_lt hc
  have hK : 0 < 1 - (Z + C * r) := by linarith [hc.2.2.2]
  have hzn : ‖z e - x₀ e‖ * D ≤ R := (hB e he).zero_norm_le hc (hz e he).1 (hz e he).2.1
  set δ := r - R / D with hδ
  have hδpos : 0 < δ := by
    rw [hδ, sub_pos, div_lt_iff₀ hDpos]; linarith
  have hzr : ‖z e - x₀ e‖ ≤ r - δ := by
    have : ‖z e - x₀ e‖ ≤ R / D := by rw [le_div_iff₀ hDpos]; exact hzn
    linarith
  have hnear : ∀ᶠ e' in 𝓝[P] e, e' ∈ P ∧ dist (x₀ e') (x₀ e) < δ :=
    eventually_mem_nhdsWithin.and ((hx₀ e he).tendsto.eventually (Metric.ball_mem_nhds _ hδpos))
  have hg : Tendsto (fun e' => ‖X e' (F e' (z e))‖) (𝓝[P] e) (𝓝 0) := by
    have h1 : ContinuousWithinAt (fun e' => X e' (F e' (z e))) P e :=
      (hX e he).clm_apply (hF e he (z e) (hz e he))
    have h2 := h1.norm.tendsto
    have h3 : ‖X e (F e (z e))‖ = 0 := by rw [(hz e he).2.1]; simp
    rwa [h3] at h2
  rw [ContinuousWithinAt, tendsto_iff_norm_sub_tendsto_zero]
  refine squeeze_zero' (Eventually.of_forall fun _ => norm_nonneg _) ?_ (by simpa using hg.div_const (1 - (Z + C * r)))
  filter_upwards [hnear] with e' ⟨he', hd⟩
  have hmem : z e ∈ closedBall (x₀ e') r := by
    rw [mem_closedBall, dist_eq_norm]
    calc ‖z e - x₀ e'‖ = ‖(z e - x₀ e) + (x₀ e - x₀ e')‖ := by congr 1; abel
      _ ≤ ‖z e - x₀ e‖ + ‖x₀ e - x₀ e'‖ := norm_add_le _ _
      _ ≤ r := by
        have hd' : ‖x₀ e - x₀ e'‖ < δ := by rw [norm_sub_rev, ← dist_eq_norm]; exact hd
        linarith
  have := (hB e' he').dist_le hc hmem (hz e' he').1 (hz e' he').2.1
  rw [le_div_iff₀ hK, mul_comm]
  simpa [norm_sub_rev] using this
end Box'
section Cert'
variable {𝕜 : Type*} [RCLike 𝕜] {E : Type*} [NormedAddCommGroup E] [NormedSpace 𝕜 E] [CompleteSpace E]
theorem wrong_certificate' (F : ℝ → E → E) (d₁ d₂ d₃ d₄ : BoxData 𝕜 E)
    (h₁ : d₁.Encl F (Icc 0 (1 / 2000)) box1) (h₂ : d₂.Encl F (Icc (1 / 2000) (13 / 10000)) box2)
    (h₃ : d₃.Encl F (Icc (13 / 10000) (21 / 6250)) box3) (h₄ : d₄.Encl F (Icc (21 / 6250) (1 / 198)) box4)
    (c₁ : d₁.Cont (Icc 0 (1 / 2000))) (c₂ : d₂.Cont (Icc (1 / 2000) (13 / 10000)))
    (c₃ : d₃.Cont (Icc (13 / 10000) (21 / 6250))) (c₄ : d₄.Cont (Icc (21 / 6250) (1 / 198)))
    (hF₁ : ∀ e ∈ Icc (0 : ℝ) (1 / 2000), ∀ x, UniqueZero (F e) (d₁.x₀ e) box1.r x →
      ContinuousWithinAt (fun e' => F e' x) (Icc 0 (1 / 2000)) e)
    (hF₂ : ∀ e ∈ Icc (1 / 2000 : ℝ) (13 / 10000), ∀ x, UniqueZero (F e) (d₂.x₀ e) box2.r x →
      ContinuousWithinAt (fun e' => F e' x) (Icc (1 / 2000) (13 / 10000)) e)
    (hF₃ : ∀ e ∈ Icc (13 / 10000 : ℝ) (21 / 6250), ∀ x, UniqueZero (F e) (d₃.x₀ e) box3.r x →
      ContinuousWithinAt (fun e' => F e' x) (Icc (13 / 10000) (21 / 6250)) e)
    (hF₄ : ∀ e ∈ Icc (21 / 6250 : ℝ) (1 / 198), ∀ x, UniqueZero (F e) (d₄.x₀ e) box4.r x →
      ContinuousWithinAt (fun e' => F e' x) (Icc (21 / 6250) (1 / 198)) e)
    (j₁₂ : dist (d₁.x₀ (1 / 2000)) (d₂.x₀ (1 / 2000)) ≤ delta12)
    (j₂₃ : dist (d₂.x₀ (13 / 10000)) (d₃.x₀ (13 / 10000)) ≤ delta23)
    (j₃₄ : dist (d₃.x₀ (21 / 6250)) (d₄.x₀ (21 / 6250)) ≤ delta34) : ¬ (∃ z : ℝ → E, ContinuousOn z (Icc 0 (1 / 198)) ∧ IsPreconnected (z '' Icc 0 (1 / 198)) ∧
      IsBranch F (Icc 0 (1 / 2000)) d₁.x₀ box1.r z ∧ IsBranch F (Icc (1 / 2000) (13 / 10000)) d₂.x₀ box2.r z ∧
      IsBranch F (Icc (13 / 10000) (21 / 6250)) d₃.x₀ box3.r z ∧
      IsBranch F (Icc (21 / 6250) (1 / 198)) d₄.x₀ box4.r z ∧
      F 0 (z 0) = 0 ∧ ∀ D : ℝ, 200 ≤ D → F (1 / (D - 2)) (z (1 / (D - 2))) = 0) := by
  have hc₁ := (Nums.check_iff _).1 box1_check
  have hc₂ := (Nums.check_iff _).1 box2_check
  have hc₃ := (Nums.check_iff _).1 box3_check
  have hc₄ := (Nums.check_iff _).1 box4_check
  obtain ⟨z₁, hz₁, hz₁c⟩ := box_branch' h₁ hc₁ c₁.1 c₁.2 hF₁
  obtain ⟨z₂, hz₂, hz₂c⟩ := box_branch' h₂ hc₂ c₂.1 c₂.2 hF₂
  obtain ⟨z₃, hz₃, hz₃c⟩ := box_branch' h₃ hc₃ c₃.1 c₃.2 hF₃
  obtain ⟨z₄, hz₄, hz₄c⟩ := box_branch' h₄ hc₄ c₄.1 c₄.2 hF₄
  have e₁₂ : z₁ (1 / 2000) = z₂ (1 / 2000) :=
    (hz₁ _ ⟨by norm_num, le_rfl⟩).eq_of_subset_or (hz₂ _ ⟨le_rfl, by norm_num⟩)
      (joined_nested delta12_joined j₁₂)
  have e₂₃ : z₂ (13 / 10000) = z₃ (13 / 10000) :=
    (hz₂ _ ⟨by norm_num, le_rfl⟩).eq_of_subset_or (hz₃ _ ⟨le_rfl, by norm_num⟩)
      (joined_nested delta23_joined j₂₃)
  have e₃₄ : z₃ (21 / 6250) = z₄ (21 / 6250) :=
    (hz₃ _ ⟨by norm_num, le_rfl⟩).eq_of_subset_or (hz₄ _ ⟨le_rfl, by norm_num⟩)
      (joined_nested delta34_joined j₃₄)
  obtain ⟨y₂, hy₂c, hy₂a, hy₂b⟩ := paste_Icc (a := 0) (b := 1 / 2000) (c := 13 / 10000)
    (by norm_num) (by norm_num) hz₁c hz₂c e₁₂
  obtain ⟨y₃, hy₃c, hy₃a, hy₃b⟩ := paste_Icc (a := 0) (b := 13 / 10000) (c := 21 / 6250)
    (by norm_num) (by norm_num) hy₂c hz₃c (by rw [hy₂b _ ⟨by norm_num, le_rfl⟩]; exact e₂₃)
  obtain ⟨z, hzc, hza, hzb⟩ := paste_Icc (a := 0) (b := 21 / 6250) (c := 1 / 198)
    (by norm_num) (by norm_num) hy₃c hz₄c (by rw [hy₃b _ ⟨by norm_num, le_rfl⟩]; exact e₃₄)
  have q₁ : ∀ e ∈ Icc (0 : ℝ) (1 / 2000), z e = z₁ e := fun e he => by
    rw [hza e ⟨he.1, he.2.trans (by norm_num)⟩, hy₃a e ⟨he.1, he.2.trans (by norm_num)⟩, hy₂a e he]
  have q₂ : ∀ e ∈ Icc (1 / 2000 : ℝ) (13 / 10000), z e = z₂ e := fun e he => by
    rw [hza e ⟨he.1.trans' (by norm_num), he.2.trans (by norm_num)⟩,
      hy₃a e ⟨he.1.trans' (by norm_num), he.2⟩, hy₂b e he]
  have q₃ : ∀ e ∈ Icc (13 / 10000 : ℝ) (21 / 6250), z e = z₃ e := fun e he => by
    rw [hza e ⟨he.1.trans' (by norm_num), he.2⟩, hy₃b e he]
  have hzero : ∀ e ∈ Icc (0 : ℝ) (1 / 198), F e (z e) = 0 := fun e he => by
    rcases le_or_gt e (1 / 2000) with h | h
    · rw [q₁ e ⟨he.1, h⟩]; exact (hz₁ e ⟨he.1, h⟩).2.1
    rcases le_or_gt e (13 / 10000) with h' | h'
    · rw [q₂ e ⟨h.le, h'⟩]; exact (hz₂ e ⟨h.le, h'⟩).2.1
    rcases le_or_gt e (21 / 6250) with h'' | h''
    · rw [q₃ e ⟨h'.le, h''⟩]; exact (hz₃ e ⟨h'.le, h''⟩).2.1
    · rw [hzb e ⟨h''.le, he.2⟩]; exact (hz₄ e ⟨h''.le, he.2⟩).2.1
  refine ⟨z, hzc, isPreconnected_Icc.image z hzc, fun e he => ?_, fun e he => ?_, fun e he => ?_, fun e he => ?_,
    hzero 0 ⟨le_rfl, by norm_num⟩, fun D hD => hzero _ ⟨?_, ?_⟩⟩
  · rw [q₁ e he]; exact hz₁ e he
  · rw [q₂ e he]; exact hz₂ e he
  · rw [q₃ e he]; exact hz₃ e he
  · rw [hzb e he]; exact hz₄ e he
  · exact one_div_nonneg.2 (by linarith)
  · exact one_div_le_one_div_of_le (by norm_num) (by linarith)
end Cert'
end DSS.NKCertificate

-- NKConcrete
namespace DSS.NKConcrete
open Metric Set Filter Topology DSS.NKCert DSS.NKBox DSS.NKNumbers DSS.NKStored DSS.NKCertificate DSS.NKAlgebra
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_hasFDerivAt_Fodd (hp : ∀ e, ParityPres ρ e) {P : Set ℝ} {e : ℝ} {x : EOdd ρ} {E₀ : S ρ} {ε : ℝ}
    {q : NNReal} (h : FieldContrE P e (thetaX ρ (x : XP ρ)) E₀ ε q) : ¬ (HasFDerivAt (Fodd ρ e (hp e)) (dFodd hp e x) x) := by
  obtain ⟨L, dE, hL, -⟩ := hasFDerivAt_Fmap h.toFieldContr
  have h1 := hasFDerivAt_Fx ρ hL
  have h2 := hasFDerivAt_subtype (V := Xodd ρ) (isClosed_Xodd ρ) x.2 h1 (hp e)
  obtain ⟨LV, hLV, -⟩ := h2
  exact hLV.differentiableAt.hasFDerivAt
theorem wrong_continuousWithinAt_Fodd (hp : ∀ e, ParityPres ρ e) {P : Set ℝ} (hP : P ⊆ Set.Ico 0 1) {e : ℝ} (he : e ∈ P)
    {x : EOdd ρ} {E₀ : S ρ} {ε : ℝ} {q : NNReal} (h : FieldContrE P e (thetaX ρ (x : XP ρ)) E₀ ε q) : ¬ (ContinuousWithinAt (fun e' => Fodd ρ e' (hp e') x) P e) := by
  have h1 := continuousWithinAt_Fmap_e hP he h
  have h2 : ContinuousWithinAt (fun e' => Fx ρ e' (x : XP ρ)) P e :=
    (thetaX ρ).symm.continuous.continuousAt.comp_continuousWithinAt h1
  exact (Topology.IsInducing.subtypeVal.continuousWithinAt_iff).2 h2
theorem wrong_BoxHyp_boxEncl {hp : ∀ e, ParityPres ρ e} {P : Set ℝ} {x₀ : ℝ → EOdd ρ} {X : ℝ → EOdd ρ →L[ℂ] EOdd ρ}
    {R Z C r : ℝ} (h : BoxHyp hp P x₀ X R Z C r) : ¬ (BoxEncl (fun e => Fodd ρ e (hp e)) P x₀ X (dFodd hp) R Z C r) := fun e he =>
  { idfin := h.idfin e he
    diff := fun x hx => by
      obtain ⟨E₀, ε, q, hq⟩ := h.wf e he x hx
      exact (hasFDerivAt_Fodd hp hq).hasFDerivWithinAt
    res := h.res e he
    contr := h.contr e he
    curv := h.curv e he }
theorem wrong_BoxHyp_local_cont {hp : ∀ e, ParityPres ρ e} {P : Set ℝ} {x₀ : ℝ → EOdd ρ}
    {X : ℝ → EOdd ρ →L[ℂ] EOdd ρ} {R Z C r : ℝ} (h : BoxHyp hp P x₀ X R Z C r) : ¬ (∀ e ∈ P, ∀ x, UniqueZero (Fodd ρ e (hp e)) (x₀ e) r x →
      ContinuousWithinAt (fun e' => Fodd ρ e' (hp e') x) P e) := fun e he x hx => by
  obtain ⟨E₀, ε, q, hq⟩ := h.wf e he x hx.1
  exact continuousWithinAt_Fodd hp h.sub he hq
theorem wrong_certificate_concrete (hp : ∀ e, ParityPres ρ e)
    (x₁ x₂ x₃ x₄ : ℝ → EOdd ρ) (X₁ X₂ X₃ X₄ : ℝ → EOdd ρ →L[ℂ] EOdd ρ)
    (h₁ : BoxHyp hp (Icc 0 (1 / 2000)) x₁ X₁ (box1.R : ℝ) box1.Z box1.C box1.r)
    (h₂ : BoxHyp hp (Icc (1 / 2000) (13 / 10000)) x₂ X₂ (box2.R : ℝ) box2.Z box2.C box2.r)
    (h₃ : BoxHyp hp (Icc (13 / 10000) (21 / 6250)) x₃ X₃ (box3.R : ℝ) box3.Z box3.C box3.r)
    (h₄ : BoxHyp hp (Icc (21 / 6250) (1 / 198)) x₄ X₄ (box4.R : ℝ) box4.Z box4.C box4.r)
    (c₁ : ContinuousOn x₁ (Icc 0 (1 / 2000)) ∧ ContinuousOn X₁ (Icc 0 (1 / 2000)))
    (c₂ : ContinuousOn x₂ (Icc (1 / 2000) (13 / 10000)) ∧ ContinuousOn X₂ (Icc (1 / 2000) (13 / 10000)))
    (c₃ : ContinuousOn x₃ (Icc (13 / 10000) (21 / 6250)) ∧ ContinuousOn X₃ (Icc (13 / 10000) (21 / 6250)))
    (c₄ : ContinuousOn x₄ (Icc (21 / 6250) (1 / 198)) ∧ ContinuousOn X₄ (Icc (21 / 6250) (1 / 198)))
    (j₁₂ : dist (x₁ (1 / 2000)) (x₂ (1 / 2000)) ≤ delta12)
    (j₂₃ : dist (x₂ (13 / 10000)) (x₃ (13 / 10000)) ≤ delta23)
    (j₃₄ : dist (x₃ (21 / 6250)) (x₄ (21 / 6250)) ≤ delta34) : ¬ (∃ z : ℝ → EOdd ρ, ContinuousOn z (Icc 0 (1 / 198)) ∧ IsPreconnected (z '' Icc 0 (1 / 198)) ∧
      IsBranch (fun e => Fodd ρ e (hp e)) (Icc 0 (1 / 2000)) x₁ box1.r z ∧
      IsBranch (fun e => Fodd ρ e (hp e)) (Icc (1 / 2000) (13 / 10000)) x₂ box2.r z ∧
      IsBranch (fun e => Fodd ρ e (hp e)) (Icc (13 / 10000) (21 / 6250)) x₃ box3.r z ∧
      IsBranch (fun e => Fodd ρ e (hp e)) (Icc (21 / 6250) (1 / 198)) x₄ box4.r z ∧
      Fodd ρ 0 (hp 0) (z 0) = 0 ∧
        ∀ D : ℝ, 200 ≤ D → Fodd ρ (1 / (D - 2)) (hp _) (z (1 / (D - 2))) = 0) := by
  have := certificate' (𝕜 := ℂ) (E := EOdd ρ) (fun e => Fodd ρ e (hp e))
    ⟨x₁, X₁, dFodd hp⟩ ⟨x₂, X₂, dFodd hp⟩ ⟨x₃, X₃, dFodd hp⟩ ⟨x₄, X₄, dFodd hp⟩
    h₁.boxEncl h₂.boxEncl h₃.boxEncl h₄.boxEncl c₁ c₂ c₃ c₄
    h₁.local_cont h₂.local_cont h₃.local_cont h₄.local_cont j₁₂ j₂₃ j₃₄
  exact this
end DSS.NKConcrete
