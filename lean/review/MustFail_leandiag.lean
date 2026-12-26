import DSS.StripDiagStep3

/-!
#1329 leandiag: mutated statements of `DSS/StripDiagCR.lean`, `DSS/StripDiagGlue.lean`, `DSS/StripDiagInt.lean`, `DSS/StripDiagBdry.lean` (proof/FORMAL.md rows 91 to 93).
This file must NOT compile. From `lean/`:

    lake env lean review/MustFail_leandiag.lean     -- exit 1, with 19 errors

Each `wrong_x`, declared in the namespace of the library's `x`, is its statement changed so that it is false or
unprovable (a changed constant, a dropped hypothesis), or, for a helper lemma, its conclusion with a false conjunct
`0 = 1` added. The proof is `apply x <;> assumption`, which cannot close it, so every break fails for that reason and
not because a name is unknown. Made by `review/gen_leandiag.py`.
-/

set_option autoImplicit false

namespace DSS.Strip
open Real Set Filter Topology Metric MeasureTheory BoundedContinuousFunction
open DSS.EchoFreeContract (bfun)
open scoped ComplexConjugate Interval

theorem wrong_norm_cdir  :
    (‖cdir‖ = Real.sqrt 2) ∧ (0 : ℕ) = 1 := by
  apply norm_cdir <;> assumption

theorem wrong_cd_of_partials (f D : ℂ → ℂ) (ω₀ : ℂ) (hD : ContinuousAt D ω₀)
    (h1 : ∀ᶠ ω in 𝓝 ω₀, HasDerivAt (fun t : ℝ => f (ω + (t : ℂ))) (D ω) 0)
    (h2 : ∀ᶠ ω in 𝓝 ω₀, HasDerivAt (fun t : ℝ => f (ω + (t : ℂ) * cdir)) (cdir * D ω) 0) :
    HasDerivAt f (-D ω₀) ω₀ := by
  apply cd_of_partials <;> assumption

theorem wrong_glue_bd_upper {U : Set ℂ} (hU : IsOpen U) (y₀ : ℝ) {f : ℂ → ℂ} (hc : ContinuousOn f U)
    (hd : DifferentiableOn ℂ f (U ∩ {z | y₀ < z.im})) {z w : ℂ} (hR : Complex.Rectangle z w ⊆ U) (hz : y₀ ≤ z.im)
    (hw : y₀ ≤ w.im) :
    (DSS.Reflection.bd f z w = 0) ∧ (0 : ℕ) = 1 := by
  apply glue_bd_upper <;> assumption

theorem wrong_glue_bd_lower {U : Set ℂ} (hU : IsOpen U) (y₀ : ℝ) {f : ℂ → ℂ} (hc : ContinuousOn f U)
    (hd : DifferentiableOn ℂ f (U ∩ {z | z.im < y₀})) {z w : ℂ} (hR : Complex.Rectangle z w ⊆ U) (hz : z.im ≤ y₀)
    (hw : w.im ≤ y₀) :
    (DSS.Reflection.bd f z w = 0) ∧ (0 : ℕ) = 1 := by
  apply glue_bd_lower <;> assumption

theorem wrong_glue_horizontal {U : Set ℂ} (hU : IsOpen U) (y₀ : ℝ) {f : ℂ → ℂ} (hc : ContinuousOn f U)
    (hd1 : DifferentiableOn ℂ f (U ∩ {z | z.im < y₀})) (hd2 : DifferentiableOn ℂ f (U ∩ {z | y₀ < z.im})) :
    DifferentiableOn ℂ f (U ∪ {z | z.im = y₀ + 1}) := by
  apply glue_horizontal <;> assumption

theorem wrong_ray_re (s σ : ℝ) :
    ((ray s σ).re = s + σ) ∧ (0 : ℕ) = 1 := by
  apply ray_re <;> assumption

theorem wrong_ray_im (s σ : ℝ) :
    ((ray s σ).im = σ) ∧ (0 : ℕ) = 1 := by
  apply ray_im <;> assumption

theorem wrong_ray_self (ω : ℂ) :
    (ray (ω.re - ω.im) ω.im = ω) ∧ (0 : ℕ) = 1 := by
  apply ray_self <;> assumption

theorem wrong_ray_R (s R : ℝ) :
    (ray s R = (((s + R : ℝ) : ℂ)) + (R : ℂ) * Complex.I) ∧ (0 : ℕ) = 1 := by
  apply ray_R <;> assumption

theorem wrong_Kd_hasDerivAt (G : ℂ → ℂ) (R : ℝ) (hc : Continuous fun σ : ℝ => G ((σ : ℂ) + (R : ℂ) * Complex.I))
    (hint : ∀ ξ : ℝ, IntegrableOn (fun σ : ℝ => G ((σ : ℂ) + (R : ℂ) * Complex.I)) (Ioi ξ)) (ξ : ℝ) :
    HasDerivAt (Kd G R) (G ((ξ : ℂ) + (R : ℂ) * Complex.I)) ξ := by
  apply Kd_hasDerivAt <;> assumption

theorem wrong_continuous_ray (s : ℝ) :
    (Continuous (ray s)) ∧ (0 : ℕ) = 1 := by
  apply continuous_ray <;> assumption

theorem wrong_hasDerivAt_ray_σ (s σ : ℝ) :
    (HasDerivAt (ray s) cdir σ) ∧ (0 : ℕ) = 1 := by
  apply hasDerivAt_ray_σ <;> assumption

theorem wrong_hasDerivAt_ray_s (s σ t : ℝ) :
    (HasDerivAt (fun t : ℝ => ray (s + t) σ) 1 t) ∧ (0 : ℕ) = 1 := by
  apply hasDerivAt_ray_s <;> assumption

theorem wrong_Jd_dirc (G : ℂ → ℂ) (R : ℝ) (ω : ℂ) (V : Set ℂ) (hV : IsOpen V) (hG : DifferentiableOn ℂ G V)
    (hseg : ∀ σ ∈ Icc ω.im R, ray (ω.re - ω.im) σ ∈ V) (hy : ω.im ≤ R) :
    HasDerivAt (fun t : ℝ => Jd G R (ω + (t : ℂ) * cdir)) (cdir * G ω) 0 := by
  apply Jd_dirc <;> assumption

theorem wrong_Jd_dir1 (G : ℂ → ℂ) (R : ℝ) (ω : ℂ) (V : Set ℂ) (hV : IsOpen V) (hG : DifferentiableOn ℂ G V)
    (hseg : ∀ σ ∈ Icc ω.im R, ray (ω.re - ω.im) σ ∈ V) (hy : ω.im ≤ R) :
    HasDerivAt (fun t : ℝ => Jd G R (ω + (t : ℂ))) (G (ray (ω.re - ω.im) R) + G ω) 0 := by
  apply Jd_dir1 <;> assumption

theorem wrong_Hd_dir_one (G : ℂ → ℂ) (R : ℝ) (ω : ℂ) (V : Set ℂ) (hV : IsOpen V) (hG : DifferentiableOn ℂ G V)
    (hseg : ∀ σ ∈ Icc ω.im R, ray (ω.re - ω.im) σ ∈ V) (hy : ω.im ≤ R)
    (hlc : Continuous fun σ : ℝ => G ((σ : ℂ) + (R : ℂ) * Complex.I))
    (hlint : ∀ ξ : ℝ, IntegrableOn (fun σ : ℝ => G ((σ : ℂ) + (R : ℂ) * Complex.I)) (Ioi ξ)) :
    HasDerivAt (fun t : ℝ => Hd G R (ω + (t : ℂ))) (G ω) 0 := by
  apply Hd_dir_one <;> assumption

theorem wrong_Hd_dir_c (G : ℂ → ℂ) (R : ℝ) (ω : ℂ) (V : Set ℂ) (hV : IsOpen V) (hG : DifferentiableOn ℂ G V)
    (hseg : ∀ σ ∈ Icc ω.im R, ray (ω.re - ω.im) σ ∈ V) (hy : ω.im ≤ R) :
    HasDerivAt (fun t : ℝ => Hd G R (ω + (t : ℂ) * cdir)) (-G ω) 0 := by
  apply Hd_dir_c <;> assumption

theorem wrong_diag_hasDerivAt (G : ℂ → ℂ) (R : ℝ) (V O : Set ℂ) (hV : IsOpen V) (hO : IsOpen O)
    (hG : DifferentiableOn ℂ G V) (hOR : ∀ ω ∈ O, ω.im ≤ R)
    (hseg : ∀ ω ∈ O, ∀ σ ∈ Icc ω.im R, ray (ω.re - ω.im) σ ∈ V)
    (hlc : Continuous fun σ : ℝ => G ((σ : ℂ) + (R : ℂ) * Complex.I))
    (hlint : ∀ ξ : ℝ, IntegrableOn (fun σ : ℝ => G ((σ : ℂ) + (R : ℂ) * Complex.I)) (Ioi ξ)) :
    ∀ ω ∈ O, HasDerivAt (Hd G R) (G ω) ω := by
  apply diag_hasDerivAt <;> assumption

theorem wrong_boundary_ode (f Φ : ℂ → ℂ) (y₀ δ a b : ℝ) (hδ : 0 < δ)
    (hfc : ContinuousOn f {z : ℂ | y₀ ≤ z.im ∧ z.im ≤ y₀ + δ ∧ a ≤ z.re ∧ z.re ≤ b})
    (hΦc : ContinuousOn Φ {z : ℂ | y₀ ≤ z.im ∧ z.im ≤ y₀ + δ ∧ a ≤ z.re ∧ z.re ≤ b})
    (hd : ∀ z : ℂ, y₀ < z.im → z.im ≤ y₀ + δ → a < z.re → z.re < b → HasDerivAt f (Φ z) z) :
    ∀ x : ℝ, a < x → x < b →
      HasDerivAt (fun t : ℝ => f ((t : ℂ) + (y₀ : ℂ) * Complex.I)) (-Φ ((x : ℂ) + (y₀ : ℂ) * Complex.I)) x := by
  apply boundary_ode <;> assumption

end DSS.Strip
