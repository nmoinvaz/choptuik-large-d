import DSS.KoebeFinal

/-!
# The bounds are attained, and the hypotheses are not vacuous (#1329, leankoebe)

* `control_joukowski_injOn`, `control_area_attained`: `G z = z + 1/z` is one to one on `|z| > 1` and has `|s₂| = 1`,
  so the area theorem's hypotheses are met and its bound is attained.
* `control_koebe_sharp`: `f z = z/(1 − z)²` is holomorphic and one to one on the unit disc, `f 0 = 0`, `f'(0) = 1`,
  and omits `−1/4`: the constant `1/4` of `koebe_quarter_thm` cannot be improved.
* `control_lemma1_example`: the hypotheses of `lemma1_line_thm` are met by `ζ = id` on the upper half plane.
* `control_reflection_needs_real`: without realness on the axis the reflected function is not holomorphic
  (`f z = z + i`), so the hypothesis `hr` of `reflection_core` is needed.
-/

namespace DSS.Koebe

open Complex Set Metric Filter Topology
open scoped ComplexConjugate

theorem control_joukowski_injOn :
    InjOn (Gfun 0 1 (fun _ => (0 : ℂ))) {z : ℂ | 1 < ‖z‖} := by
  intro z hz w hw h
  have hz : 1 < ‖z‖ := hz
  have hw : 1 < ‖w‖ := hw
  obtain ⟨hz0, -⟩ := outside_facts hz
  obtain ⟨hw0, -⟩ := outside_facts hw
  simp only [Gfun, one_mul, mul_zero, add_zero] at h
  have h2 : (z - w) * (z * w - 1) = 0 := by
    field_simp at h
    linear_combination h
  rcases mul_eq_zero.1 h2 with h1 | h1
  · exact sub_eq_zero.1 h1
  · exfalso
    have h3 : z * w = 1 := sub_eq_zero.1 h1
    have h4 : 1 < ‖z * w‖ := by
      rw [norm_mul]; nlinarith
    rw [h3, norm_one] at h4
    exact lt_irrefl _ h4

theorem control_area_attained :
    ∃ (s₁ s₂ : ℂ) (τ : ℂ → ℂ), DifferentiableOn ℂ τ (ball 0 1) ∧
      InjOn (Gfun s₁ s₂ τ) {z | 1 < ‖z‖} ∧ ‖s₂‖ = 1 :=
  ⟨0, 1, fun _ => 0, differentiableOn_const _, control_joukowski_injOn, by simp⟩

theorem control_koebe_sharp :
    ∃ f : ℂ → ℂ, DifferentiableOn ℂ f (ball 0 1) ∧ InjOn f (ball 0 1) ∧ f 0 = 0 ∧ deriv f 0 = 1 ∧
      ∃ w : ℂ, (∀ z ∈ ball (0 : ℂ) 1, f z ≠ w) ∧ ‖w‖ = 1 / 4 := by
  have hne : ∀ z ∈ ball (0 : ℂ) 1, (1 - z) ≠ 0 := by
    intro z hz h
    have : z = 1 := by linear_combination -h
    rw [this] at hz; simp at hz
  refine ⟨fun z => z / (1 - z) ^ 2, ?_, ?_, by simp, ?_, -1 / 4, ?_, by simp⟩
  · intro z hz
    exact (DifferentiableAt.div differentiableAt_id
      (DifferentiableAt.pow (DifferentiableAt.sub (differentiableAt_const (1 : ℂ)) differentiableAt_id) 2)
      (pow_ne_zero 2 (hne z hz))).differentiableWithinAt
  · intro z hz w hw h
    have hz' := hne z hz
    have hw' := hne w hw
    simp only at h
    have h2 : (z - w) * (1 - z * w) = 0 := by
      field_simp at h
      linear_combination h
    rcases mul_eq_zero.1 h2 with h1 | h1
    · exact sub_eq_zero.1 h1
    · exfalso
      have h3 : z * w = 1 := by linear_combination -h1
      have h4 : ‖z * w‖ < 1 := by
        rw [norm_mul]
        have := mem_ball_zero_iff.1 hz
        have := mem_ball_zero_iff.1 hw
        nlinarith [norm_nonneg z, norm_nonneg w]
      rw [h3, norm_one] at h4
      exact lt_irrefl _ h4
  · have h2 : HasDerivAt (fun z : ℂ => (1 - z) ^ 2) (-2) 0 :=
      (((hasDerivAt_id (0 : ℂ)).const_sub (1 : ℂ)).pow 2).congr_deriv (by norm_num)
    have h1 := (hasDerivAt_id (0 : ℂ)).div h2 (by norm_num)
    exact (h1.congr_deriv (by norm_num)).deriv
  · intro z hz h
    have hz' := hne z hz
    simp only at h
    have h2 : (1 + z) ^ 2 = 0 := by
      field_simp at h
      linear_combination h
    have h3 : z = -1 := by
      have := pow_eq_zero_iff (two_ne_zero) |>.1 h2
      linear_combination this
    rw [h3] at hz; simp at hz

theorem control_reflection_needs_real :
    ¬ DifferentiableAt ℂ (DSS.Reflection.ext (fun z => z + I)) 0 := by
  intro h
  have hc := h.continuousAt
  have hlim : Tendsto (fun t : ℝ => -((t : ℂ) * I)) (𝓝[>] (0 : ℝ)) (𝓝 (0 : ℂ)) := by
    have : Tendsto (fun t : ℝ => -((t : ℂ) * I)) (𝓝 (0 : ℝ)) (𝓝 (-(((0 : ℝ) : ℂ) * I))) :=
      (by fun_prop : Continuous (fun t : ℝ => -((t : ℂ) * I))).tendsto 0
    simpa using this.mono_left nhdsWithin_le_nhds
  have h1 := hc.tendsto.comp hlim
  have h2 : ∀ᶠ t : ℝ in 𝓝[>] 0, (DSS.Reflection.ext (fun z => z + I) ∘ fun t : ℝ => -((t : ℂ) * I)) t
      = -((t : ℂ) * I) - I := by
    filter_upwards [self_mem_nhdsWithin] with t ht
    have ht : 0 < t := ht
    simp only [Function.comp, DSS.Reflection.ext]
    rw [ite_eq_right (by simp; exact ht)]
    simp
    ring
  have h3 : Tendsto (fun t : ℝ => -((t : ℂ) * I) - I) (𝓝[>] (0 : ℝ)) (𝓝 (-I)) := by
    have : Tendsto (fun t : ℝ => -((t : ℂ) * I) - I) (𝓝 (0 : ℝ)) (𝓝 (-(((0 : ℝ) : ℂ) * I) - I)) :=
      (by fun_prop : Continuous (fun t : ℝ => -((t : ℂ) * I) - I)).tendsto 0
    simpa using this.mono_left nhdsWithin_le_nhds
  have h4 := tendsto_nhds_unique (h1.congr' h2) h3
  have h5 : DSS.Reflection.ext (fun z => z + I) 0 = I := by
    simp [DSS.Reflection.ext]
  rw [h5] at h4
  have := congrArg Complex.im h4
  simp at this
  linarith

theorem control_lemma1_example :
    ∃ F : ℂ → ℂ, DifferentiableOn ℂ F (ball I (1 / 2)) ∧ (1 / 2 : ℝ) * ‖deriv F I‖ ≤ 4 * ‖I - 1‖ := by
  obtain ⟨F, hF, -, hbound⟩ := lemma1_line_thm (ω := I) (a := 0) (b := 1) (d := 1 / 2) (ζ := id)
    (by norm_num) (by simp) (by simp) continuousOn_id differentiableOn_id
    (fun w _ h => by simpa using h) (fun w _ h => by simpa using h) (Function.injective_id.injOn)
  refine ⟨F, hF, ?_⟩
  have := hbound 1 (fun w hw _ h => by
    have h1 : ‖w - I‖ < 1 / 2 := by simpa [dist_eq_norm] using hw
    have h2 : w = 1 := by simpa using h
    rw [h2] at h1
    have : ‖(1 : ℂ) - I‖ = Real.sqrt 2 := by
      rw [Complex.norm_def, Complex.normSq_apply]; simp; norm_num
    rw [this] at h1
    have : (1 : ℝ) < Real.sqrt 2 := by
      rw [show (1 : ℝ) = Real.sqrt 1 by simp]
      exact Real.sqrt_lt_sqrt (by norm_num) (by norm_num)
    linarith)
  simpa using this

end DSS.Koebe
