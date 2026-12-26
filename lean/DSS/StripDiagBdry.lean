import DSS.StripDiagInt

/-!
# The ODE on a boundary line (#1329, leandiag)

If `f` is continuous on a closed slab `y₀ ≤ Im ≤ y₀ + δ`, `a ≤ Re ≤ b`, solves `f' = Φ(f)` with `Φ` continuous on the
slab in its interior, then `t ↦ f(t + i y₀)` on the boundary line is differentiable with the derivative `Φ(t + i y₀)`.
For `ε > 0` the difference of `f` at two points of the line `Im = y₀ + ε` is the integral of `Φ` between them (the
fundamental theorem along the line, inside the slab); both sides tend to the same expression for `ε → 0`, by continuity
of `f` and by dominated convergence for the integral.  Step 3 of Theorem A needs the ODE of `f_c` on the top line,
where `f_c` is only known to be holomorphic inside the strip.
-/

set_option autoImplicit false
set_option linter.unnecessarySeqFocus false

namespace DSS.Strip

open Set Filter Topology MeasureTheory Complex
open scoped Interval

theorem boundary_ode (f Φ : ℂ → ℂ) (y₀ δ a b : ℝ) (hδ : 0 < δ)
    (hfc : ContinuousOn f {z : ℂ | y₀ ≤ z.im ∧ z.im ≤ y₀ + δ ∧ a ≤ z.re ∧ z.re ≤ b})
    (hΦc : ContinuousOn Φ {z : ℂ | y₀ ≤ z.im ∧ z.im ≤ y₀ + δ ∧ a ≤ z.re ∧ z.re ≤ b})
    (hd : ∀ z : ℂ, y₀ < z.im → z.im ≤ y₀ + δ → a < z.re → z.re < b → HasDerivAt f (Φ z) z) :
    ∀ x : ℝ, a < x → x < b →
      HasDerivAt (fun t : ℝ => f ((t : ℂ) + (y₀ : ℂ) * Complex.I)) (Φ ((x : ℂ) + (y₀ : ℂ) * Complex.I)) x := by
  set S : Set ℂ := {z : ℂ | y₀ ≤ z.im ∧ z.im ≤ y₀ + δ ∧ a ≤ z.re ∧ z.re ≤ b} with hS
  set g : ℝ → ℂ := fun t => f ((t : ℂ) + (y₀ : ℂ) * Complex.I) with hg
  have hmem : ∀ (t ε : ℝ), a ≤ t → t ≤ b → 0 ≤ ε → ε ≤ δ → (t : ℂ) + ((y₀ + ε : ℝ) : ℂ) * Complex.I ∈ S := by
    intro t ε h1 h2 h3 h4
    refine ⟨?_, ?_, ?_, ?_⟩ <;> simp <;> linarith
  have hcont_ε : ∀ t : ℝ, a ≤ t → t ≤ b →
      ContinuousOn (fun ε : ℝ => f ((t : ℂ) + ((y₀ + ε : ℝ) : ℂ) * Complex.I)) (Icc 0 δ) := by
    intro t h1 h2
    refine hfc.comp (by fun_prop) (fun ε hε => hmem t ε h1 h2 hε.1 hε.2)
  have hcontΦ_ε : ∀ t : ℝ, a ≤ t → t ≤ b →
      ContinuousOn (fun ε : ℝ => Φ ((t : ℂ) + ((y₀ + ε : ℝ) : ℂ) * Complex.I)) (Icc 0 δ) := by
    intro t h1 h2
    refine hΦc.comp (by fun_prop) (fun ε hε => hmem t ε h1 h2 hε.1 hε.2)
  have hSc : IsCompact S := by
    refine (isCompact_closedBall (0 : ℂ) (|a| + |b| + |y₀| + |y₀ + δ|)).of_isClosed_subset ?_ ?_
    · have : S = {z : ℂ | y₀ ≤ z.im} ∩ ({z : ℂ | z.im ≤ y₀ + δ} ∩ ({z : ℂ | a ≤ z.re} ∩ {z : ℂ | z.re ≤ b})) := by
        ext z; simp [hS]
      rw [this]
      exact (isClosed_le continuous_const Complex.continuous_im).inter
        ((isClosed_le Complex.continuous_im continuous_const).inter
          ((isClosed_le continuous_const Complex.continuous_re).inter
            (isClosed_le Complex.continuous_re continuous_const)))
    · intro z hz
      obtain ⟨h1, h2, h3, h4⟩ := hz
      rw [mem_closedBall_zero_iff]
      have := Complex.norm_le_abs_re_add_abs_im z
      have e1 : |z.re| ≤ |a| + |b| := by
        rw [abs_le]; constructor <;> cases abs_cases a <;> cases abs_cases b <;> linarith
      have e2 : |z.im| ≤ |y₀| + |y₀ + δ| := by
        rw [abs_le]; constructor <;> cases abs_cases y₀ <;> cases abs_cases (y₀ + δ) <;> linarith
      linarith
  obtain ⟨C, hC⟩ := hSc.exists_bound_of_continuousOn hΦc
  have : (𝓝[Ioc 0 δ] (0 : ℝ)).NeBot := by
    rw [nhdsWithin_Ioc_eq_nhdsGT hδ]; infer_instance
  have key : ∀ t₁ t₂ : ℝ, a < t₁ → t₁ ≤ t₂ → t₂ < b →
      g t₂ - g t₁ = ∫ τ in t₁..t₂, Φ ((τ : ℂ) + (y₀ : ℂ) * Complex.I) := by
    intro t₁ t₂ h1 h12 h2
    have hεeq : ∀ ε ∈ Ioc 0 δ, f ((t₂ : ℂ) + ((y₀ + ε : ℝ) : ℂ) * Complex.I) -
        f ((t₁ : ℂ) + ((y₀ + ε : ℝ) : ℂ) * Complex.I) =
        ∫ τ in t₁..t₂, Φ ((τ : ℂ) + ((y₀ + ε : ℝ) : ℂ) * Complex.I) := by
      intro ε hε
      have hcontτ : ContinuousOn (fun τ : ℝ => Φ ((τ : ℂ) + ((y₀ + ε : ℝ) : ℂ) * Complex.I)) (uIcc t₁ t₂) := by
        refine hΦc.comp (by fun_prop) (fun τ hτ => ?_)
        rw [uIcc_of_le h12] at hτ
        exact hmem τ ε (by linarith [hτ.1]) (by linarith [hτ.2]) hε.1.le hε.2
      refine (intervalIntegral.integral_eq_sub_of_hasDerivAt (f := fun t : ℝ => f ((t : ℂ) + ((y₀ + ε : ℝ) : ℂ) *
        Complex.I)) (fun τ hτ => ?_) hcontτ.intervalIntegrable).symm
      rw [uIcc_of_le h12] at hτ
      have hz := hd ((τ : ℂ) + ((y₀ + ε : ℝ) : ℂ) * Complex.I) (by simp [hε.1]) (by simp [hε.2])
        (by simp; linarith [hτ.1]) (by simp; linarith [hτ.2])
      exact ((hz.comp_add_const (τ : ℂ) (((y₀ + ε : ℝ) : ℂ) * Complex.I))).comp_ofReal
    have hT1 : ∀ t : ℝ, a ≤ t → t ≤ b → Tendsto (fun ε : ℝ => f ((t : ℂ) + ((y₀ + ε : ℝ) : ℂ) * Complex.I))
        (𝓝[Ioc 0 δ] (0 : ℝ)) (𝓝 (g t)) := by
      intro t ht1 ht2
      have := ((hcont_ε t ht1 ht2) 0 ⟨le_rfl, hδ.le⟩).mono (Ioc_subset_Icc_self (a := 0) (b := δ))
      simpa [hg] using this.tendsto
    have hlim1 : Tendsto (fun ε : ℝ => f ((t₂ : ℂ) + ((y₀ + ε : ℝ) : ℂ) * Complex.I) -
        f ((t₁ : ℂ) + ((y₀ + ε : ℝ) : ℂ) * Complex.I)) (𝓝[Ioc 0 δ] (0 : ℝ)) (𝓝 (g t₂ - g t₁)) :=
      (hT1 t₂ (by linarith) h2.le).sub (hT1 t₁ h1.le (by linarith))
    have hlim2 : Tendsto (fun ε : ℝ => ∫ τ in t₁..t₂, Φ ((τ : ℂ) + ((y₀ + ε : ℝ) : ℂ) * Complex.I))
        (𝓝[Ioc 0 δ] (0 : ℝ)) (𝓝 (∫ τ in t₁..t₂, Φ ((τ : ℂ) + (y₀ : ℂ) * Complex.I))) := by
      refine intervalIntegral.tendsto_integral_filter_of_dominated_convergence (fun _ => C) ?_ ?_
        intervalIntegrable_const ?_
      · filter_upwards [self_mem_nhdsWithin] with ε hε
        refine ContinuousOn.aestronglyMeasurable ?_ measurableSet_uIoc
        refine (hΦc.comp (by fun_prop) (fun τ hτ => ?_))
        have hτ' : τ ∈ Icc t₁ t₂ := by
          have := uIoc_subset_uIcc hτ
          rwa [uIcc_of_le h12] at this
        exact hmem τ ε (by linarith [hτ'.1]) (by linarith [hτ'.2]) hε.1.le hε.2
      · filter_upwards [self_mem_nhdsWithin] with ε hε
        refine Filter.Eventually.of_forall fun τ hτ => ?_
        have hτ' : τ ∈ Icc t₁ t₂ := by
          have := uIoc_subset_uIcc hτ
          rwa [uIcc_of_le h12] at this
        exact hC _ (hmem τ ε (by linarith [hτ'.1]) (by linarith [hτ'.2]) hε.1.le hε.2)
      · refine Filter.Eventually.of_forall fun τ hτ => ?_
        have hτ' : τ ∈ Icc t₁ t₂ := by
          have := uIoc_subset_uIcc hτ
          rwa [uIcc_of_le h12] at this
        have := ((hcontΦ_ε τ (by linarith [hτ'.1]) (by linarith [hτ'.2])) 0 ⟨le_rfl, hδ.le⟩).mono
          (Ioc_subset_Icc_self (a := 0) (b := δ))
        simpa using this.tendsto
    have hev : (fun ε : ℝ => f ((t₂ : ℂ) + ((y₀ + ε : ℝ) : ℂ) * Complex.I) -
        f ((t₁ : ℂ) + ((y₀ + ε : ℝ) : ℂ) * Complex.I)) =ᶠ[𝓝[Ioc 0 δ] (0 : ℝ)]
        fun ε : ℝ => ∫ τ in t₁..t₂, Φ ((τ : ℂ) + ((y₀ + ε : ℝ) : ℂ) * Complex.I) := by
      filter_upwards [self_mem_nhdsWithin] with ε hε
      exact hεeq ε hε
    exact tendsto_nhds_unique (hlim1.congr' hev) hlim2
  intro x hx1 hx2
  set t₁ : ℝ := (a + x) / 2 with ht₁
  have ht1a : a < t₁ := by rw [ht₁]; linarith
  have ht1x : t₁ < x := by rw [ht₁]; linarith
  set ψ : ℝ → ℂ := fun τ => Φ ((τ : ℂ) + (y₀ : ℂ) * Complex.I) with hψ
  have hψc : ContinuousOn ψ (Icc a b) := by
    refine hΦc.comp (by fun_prop) (fun τ hτ => ?_)
    have := hmem τ 0 hτ.1 hτ.2 le_rfl hδ.le
    simpa using this
  have hF : HasDerivAt (fun t : ℝ => g t₁ + ∫ τ in t₁..t, ψ τ) (ψ x) x := by
    have hint : IntervalIntegrable ψ volume t₁ x :=
      (hψc.mono (by rw [uIcc_of_le ht1x.le]; exact Icc_subset_Icc ht1a.le hx2.le)).intervalIntegrable
    have hopen : IsOpen (Ioo a b) := isOpen_Ioo
    have hψo : ContinuousOn ψ (Ioo a b) := hψc.mono Ioo_subset_Icc_self
    have hmeas := hψo.stronglyMeasurableAtFilter (μ := volume) hopen x ⟨hx1, hx2⟩
    have hat : ContinuousAt ψ x := hψo.continuousAt (hopen.mem_nhds ⟨hx1, hx2⟩)
    exact (intervalIntegral.integral_hasDerivAt_right hint hmeas hat).const_add (g t₁)
  refine hF.congr_of_eventuallyEq ?_
  filter_upwards [Ioo_mem_nhds ht1x hx2] with t ht
  have := key t₁ t ht1a ht.1.le ht.2
  rw [← this]
  ring

end DSS.Strip
