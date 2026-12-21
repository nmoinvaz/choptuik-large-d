import DSS

/-!
#1317: 7 mutated statements under the proof scripts of the true ones in `DSS/SuperCritSmooth.lean` (the smooth
instance of Proposition S's recursion, proof/FORMAL.md row 26(a)). This file must NOT compile. From `lean/`:

    lake env lean review/MustFail1317b.lean     -- exit 1, with 7 errors

It shows that those proof scripts do not close a false goal. Each mutation changes only the statement, as the
`wrong_*` name says: `wrong_x` in namespace N breaks `N.x` (`Pt.wrong_add` breaks `Pt.add`). Made by copying each
true theorem and changing one thing in its statement (a sign, a dropped term, an order shifted by one, a hypothesis
or a constant changed). The list of changes is the one in the `wrong_*` statements themselves.
-/

set_option autoImplicit false

open MeasureTheory Set Metric Filter Topology PowerSeries
open scoped ContDiff PowerSeries

universe u

namespace DSS.SuperCrit

theorem wrong_contDiff_integral_unit {H : Type u} [NormedAddCommGroup H] [NormedSpace ℝ H] [ProperSpace H] (n : ℕ) :
    ∀ {E : Type u} [NormedAddCommGroup E] [NormedSpace ℝ E] [CompleteSpace E] (F : H → ℝ → E),
      ContDiff ℝ n (Function.uncurry F) → ContDiff ℝ (n + 1) (fun x => ∫ t in (0 : ℝ)..1, F x t) := by
  induction n with
  | zero =>
    intro E _ _ _ F hF
    have hc : Continuous (Function.uncurry F) := by simpa using hF.continuous
    have := intervalIntegral.continuous_parametric_intervalIntegral_of_continuous' (μ := volume) hc 0 1
    simp [contDiff_zero] at this ⊢
    exact this
  | succ n ih =>
    intro E _ _ _ F hF
    have hcast : (((n + 1 : ℕ) : WithTop ℕ∞)) = (n : WithTop ℕ∞) + 1 := by norm_cast
    rw [hcast] at hF ⊢
    have hF1 : ContDiff ℝ 1 (Function.uncurry F) := hF.of_le (by
      have : (0 : WithTop ℕ∞) ≤ n := by exact_mod_cast Nat.zero_le n
      simp)
    have hdf : ContDiff ℝ n (fderiv ℝ (Function.uncurry F)) := (contDiff_succ_iff_fderiv.mp hF).2.2
    have hc : Continuous (Function.uncurry F) := hF1.continuous
    have hdiff : Differentiable ℝ (Function.uncurry F) := hF1.differentiable (by simp)
    let F' : H → ℝ → (H →L[ℝ] E) := fun x t =>
      (fderiv ℝ (Function.uncurry F) (x, t)).comp (ContinuousLinearMap.inl ℝ H ℝ)
    have hF' : ContDiff ℝ n (Function.uncurry F') := by
      exact ContDiff.clm_comp hdf (contDiff_const (c := ContinuousLinearMap.inl ℝ H ℝ))
    have hderiv : ∀ x₀ : H, HasFDerivAt (fun x => ∫ t in (0 : ℝ)..1, F x t) (∫ t in (0 : ℝ)..1, F' x₀ t) x₀ := by
      intro x₀
      have hK : IsCompact (closedBall x₀ 1 ×ˢ Icc (0 : ℝ) 1) := (isCompact_closedBall x₀ 1).prod isCompact_Icc
      have hcont' : Continuous (Function.uncurry F') := hF'.continuous
      obtain ⟨C, hC⟩ := hK.exists_bound_of_continuousOn (f := Function.uncurry F') hcont'.continuousOn
      refine hasFDerivAt_integral_of_dominated_of_fderiv_le'' (a := 0) (b := 1) (bound := fun _ => C)
        (ball_mem_nhds x₀ one_pos) ?_ ?_ ?_ ?_ ?_ ?_
      · exact Eventually.of_forall fun x =>
          ((hc.comp (Continuous.prodMk_right x)).aestronglyMeasurable)
      · exact (hc.comp (Continuous.prodMk_right x₀)).intervalIntegrable _ _
      · exact ((hcont'.comp (Continuous.prodMk_right x₀)).aestronglyMeasurable)
      · refine (ae_restrict_iff' measurableSet_uIoc).mpr (Eventually.of_forall fun t ht x hx => ?_)
        rw [uIoc_of_le zero_le_one] at ht
        exact hC (x, t) ⟨mem_closedBall.mpr hx.out.le, Ioc_subset_Icc_self ht⟩
      · exact intervalIntegrable_const
      · refine (ae_restrict_iff' measurableSet_uIoc).mpr (Eventually.of_forall fun t _ x _ => ?_)
        have h1 : HasFDerivAt (Function.uncurry F) (fderiv ℝ (Function.uncurry F) (x, t)) (x, t) :=
          (hdiff (x, t)).hasFDerivAt
        exact HasFDerivAt.comp (f := fun e : H => (e, t)) x h1 (hasFDerivAt_prodMk_left x t)
    have hfd : fderiv ℝ (fun x => ∫ t in (0 : ℝ)..1, F x t) = fun x => ∫ t in (0 : ℝ)..1, F' x t :=
      funext fun x => (hderiv x).fderiv
    refine contDiff_succ_iff_fderiv.mpr ⟨fun x => (hderiv x).differentiableAt, fun h => ?_, ?_⟩
    · exact absurd h (by simp)
    · rw [hfd]; exact ih F' hF'


noncomputable section

theorem SmoothR.wrong_contDiff (f : SmoothR) : ContDiff ℝ ∞ (f.1 + fun p => |p.1|) := f.2

theorem wrong_hasDerivAt_s {f : ℝ × ℝ → ℝ} (hf : ContDiff ℝ ∞ f) (p : ℝ × ℝ) :
    HasDerivAt (fun s => f (s, p.2)) (fderiv ℝ f p (0, 1)) p.1 := by
  have h1 : HasFDerivAt f (fderiv ℝ f p) (p.1, p.2) := ((hf.differentiable (by simp)) p).hasFDerivAt
  have h2 : HasDerivAt (fun s : ℝ => (s, p.2)) ((1 : ℝ), (0 : ℝ)) p.1 :=
    (hasDerivAt_id p.1).prodMk (hasDerivAt_const p.1 p.2)
  exact h1.comp_hasDerivAt p.1 h2

theorem wrong_smoothI_contDiff (g : SmoothR) : ContDiff ℝ ∞ (fun p => smoothI g p + |p.1|) := by
  have hk : ContDiff ℝ ∞ (fun q : ℝ × ℝ => Real.exp q.1 * g.1 q) :=
    (Real.contDiff_exp.comp contDiff_fst).mul (SmoothR.contDiff g)
  have e : smoothI g = fun p => p.1 * ∫ u in (0 : ℝ)..1, (fun q : ℝ × ℝ => Real.exp q.1 * g.1 q) (p.1 * u, p.2) := by
    funext p
    have := intervalIntegral.smul_integral_comp_mul_left (a := 0) (b := 1)
      (fun σ => (fun q : ℝ × ℝ => Real.exp q.1 * g.1 q) (σ, p.2)) p.1
    simp only [mul_zero, mul_one, smul_eq_mul] at this
    exact this.symm
  rw [e]
  refine contDiff_infty.mpr fun n => contDiff_fst.mul ?_
  refine contDiff_integral_unit n (fun (p : ℝ × ℝ) (u : ℝ) => (fun q : ℝ × ℝ => Real.exp q.1 * g.1 q) (p.1 * u, p.2)) ?_
  have : ContDiff ℝ ∞ (Function.uncurry fun (p : ℝ × ℝ) (u : ℝ) => (fun q : ℝ × ℝ => Real.exp q.1 * g.1 q) (p.1 * u, p.2)) :=
    hk.comp (by fun_prop)
  exact contDiff_infty.mp this n

theorem wrong_smoothI_add (g h : SmoothR) :
    (⟨smoothI (g - h), smoothI_contDiff (g - h)⟩ : SmoothR) =
      ⟨smoothI g, smoothI_contDiff g⟩ + ⟨smoothI h, smoothI_contDiff h⟩ := by
  apply Subtype.ext; funext p
  have hg : Continuous fun σ : ℝ => Real.exp σ * g.1 (σ, p.2) :=
    (Real.continuous_exp.mul ((SmoothR.contDiff g).continuous.comp (by fun_prop)))
  have hh : Continuous fun σ : ℝ => Real.exp σ * h.1 (σ, p.2) :=
    (Real.continuous_exp.mul ((SmoothR.contDiff h).continuous.comp (by fun_prop)))
  show smoothI (g + h) p = smoothI g p + smoothI h p
  simp only [smoothI]
  rw [← intervalIntegral.integral_add (hg.intervalIntegrable _ _) (hh.intervalIntegrable _ _)]
  refine intervalIntegral.integral_congr fun σ _ => ?_
  show Real.exp σ * (g.1 (σ, p.2) + h.1 (σ, p.2)) = _
  ring

theorem wrong_d_ofTau (β γ : ℝ → ℝ) (hβ : ContDiff ℝ ∞ β) (hγ : ContDiff ℝ ∞ γ) (hβ0 : ∀ τ, 0 < β τ)
    (hγ0 : ∀ τ, 0 < γ τ) (a : ℝ → ℝ) (ha : ContDiff ℝ ∞ a) :
    (smoothSetup β γ hβ hγ hβ0 hγ0).d (ofTau a ha) = 1 := by
  apply Subtype.ext; funext p
  have h := (hasDerivAt_s (f := fun p : ℝ × ℝ => a p.2) (ha.comp contDiff_snd) p).unique
    (hasDerivAt_const p.1 (a p.2))
  show Real.exp (-p.1) * fderiv ℝ (fun p : ℝ × ℝ => a p.2) p (1, 0) = 0
  rw [h]; simp

theorem wrong_proposition_S_smooth (β γ : ℝ → ℝ) (hβ : ContDiff ℝ ∞ β) (hγ : ContDiff ℝ ∞ γ) (hβ0 : ∀ τ, 0 < β τ)
    (hγ0 : ∀ τ, 0 < γ τ) (A B : ℕ → ℝ → ℝ) (hA : ∀ k, ContDiff ℝ ∞ (A k)) (hB : ∀ k, ContDiff ℝ ∞ (B k)) :
    ∃! q : SmoothR⟦X⟧ × SmoothR⟦X⟧ × SmoothR⟦X⟧ × SmoothR⟦X⟧,
      IsSol (smoothSetup β γ hβ hγ hβ0 hγ0) (fun k => ofTau (A k) (hA k)) (fun k => ofTau (A k) (hA k))
        q.1 q.2.1 q.2.2.1 q.2.2.2 :=
  solve_unique (fun k => d_ofTau β γ hβ hγ hβ0 hγ0 (A k) (hA k)) (fun k => d_ofTau β γ hβ hγ hβ0 hγ0 (B k) (hB k))

end

end DSS.SuperCrit
