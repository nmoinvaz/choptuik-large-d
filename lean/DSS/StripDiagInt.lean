import DSS.StripDiagCR
import Mathlib.Analysis.Calculus.ParametricIntervalIntegral
import Mathlib.MeasureTheory.Integral.IntegralEqImproper
import Mathlib.Analysis.Complex.CauchyIntegral

/-!
# The diagonal part of step 2: path independence by the Cauchy–Riemann equations (#1329, leandiag)

notes/NO_ECHO_LARGE_D.md, step 2.  Let `c = 1 + i`, `G` holomorphic, `R` real.  For `ω = x + iy` with `y ≤ R` the note's
path goes from `ω` along `ω + tc` to the line `Im = R` and then to the right.  With `s = x − y` the integral of `G` along it
is

`Hd ω = ∫_y^R G(s + σc) c dσ + ∫_{s+R}^∞ G(σ + iR) dσ`.

`diag_hasDerivAt`: `Hd` is complex differentiable with derivative `−G`, so the integral does not depend on the path.
The proof is the one of `~/outleanstrip/next_diagonal.md`: along the direction `c` (`s` fixed) the derivative is
`−c G(ω)` (fundamental theorem), along the direction `1` it is `−G(ω)` (differentiation under the integral, then the
fundamental theorem along the ray, and the derivative of the tail); `cd_of_partials` turns the two into a complex
derivative.  The hypotheses are on `G` only: holomorphic on an open set `V` that contains the rays, continuous and
integrable on the line `Im = R`.
-/

set_option autoImplicit false
set_option linter.unnecessarySeqFocus false

namespace DSS.Strip

open Set Filter Topology Metric MeasureTheory Complex
open scoped Interval

/-- The point `s + σ c` of the diagonal ray with the real parameters `s`, `σ`. -/
noncomputable def ray (s σ : ℝ) : ℂ := (s : ℂ) + (σ : ℂ) * cdir

theorem ray_re (s σ : ℝ) : (ray s σ).re = s + σ := by simp [ray, cdir]
theorem ray_im (s σ : ℝ) : (ray s σ).im = σ := by simp [ray, cdir]

theorem ray_self (ω : ℂ) : ray (ω.re - ω.im) ω.im = ω := by
  apply Complex.ext <;> simp [ray_re, ray_im]

/-- The part of the path along the ray. -/
noncomputable def Jd (G : ℂ → ℂ) (R : ℝ) (ω : ℂ) : ℂ :=
  ∫ σ in ω.im..R, G (ray (ω.re - ω.im) σ) * cdir

/-- The tail along the line `Im = R`. -/
noncomputable def Kd (G : ℂ → ℂ) (R : ℝ) (ξ : ℝ) : ℂ :=
  ∫ σ in Ioi ξ, G ((σ : ℂ) + (R : ℂ) * Complex.I)

/-- The integral of `G` from `ω` along the note's diagonal path. -/
noncomputable def Hd (G : ℂ → ℂ) (R : ℝ) (ω : ℂ) : ℂ := Jd G R ω + Kd G R (ω.re - ω.im + R)

theorem ray_R (s R : ℝ) : ray s R = (((s + R : ℝ) : ℂ)) + (R : ℂ) * Complex.I := by
  unfold ray cdir; push_cast; ring

theorem Kd_hasDerivAt (G : ℂ → ℂ) (R : ℝ) (hc : Continuous fun σ : ℝ => G ((σ : ℂ) + (R : ℂ) * Complex.I))
    (hint : ∀ ξ : ℝ, IntegrableOn (fun σ : ℝ => G ((σ : ℂ) + (R : ℂ) * Complex.I)) (Ioi ξ)) (ξ : ℝ) :
    HasDerivAt (Kd G R) (-G ((ξ : ℂ) + (R : ℂ) * Complex.I)) ξ := by
  have hK : ∀ ξ' : ℝ, Kd G R ξ' = Kd G R 0 - ∫ x in (0 : ℝ)..ξ', G ((x : ℂ) + (R : ℂ) * Complex.I) := by
    intro ξ'
    have h := intervalIntegral.integral_Ioi_sub_Ioi' (hint 0) (hint ξ')
    unfold Kd
    linear_combination (-1 : ℂ) * h
  have h1 : HasDerivAt (fun u : ℝ => ∫ x in (0 : ℝ)..u, G ((x : ℂ) + (R : ℂ) * Complex.I))
      (G ((ξ : ℂ) + (R : ℂ) * Complex.I)) ξ :=
    (hc.integral_hasStrictDerivAt 0 ξ).hasDerivAt
  have h2 := h1.const_sub (Kd G R 0)
  have : Kd G R = fun u => Kd G R 0 - ∫ x in (0 : ℝ)..u, G ((x : ℂ) + (R : ℂ) * Complex.I) := funext hK
  rw [this]
  exact h2

theorem continuous_ray (s : ℝ) : Continuous (ray s) := by
  unfold ray; fun_prop

theorem hasDerivAt_ray_σ (s σ : ℝ) : HasDerivAt (ray s) cdir σ := by
  have h := (((hasDerivAt_id σ).ofReal_comp.mul_const cdir).const_add (s : ℂ))
  unfold ray
  exact h.congr_deriv (by simp)

theorem hasDerivAt_ray_s (s σ t : ℝ) : HasDerivAt (fun t : ℝ => ray (s + t) σ) 1 t := by
  have := ((((hasDerivAt_id t).const_add s).ofReal_comp).add_const ((σ : ℂ) * cdir))
  convert this using 1
  funext u; simp [ray]

theorem Jd_dirc (G : ℂ → ℂ) (R : ℝ) (ω : ℂ) (V : Set ℂ) (hV : IsOpen V) (hG : DifferentiableOn ℂ G V)
    (hseg : ∀ σ ∈ Icc ω.im R, ray (ω.re - ω.im) σ ∈ V) (hy : ω.im ≤ R) :
    HasDerivAt (fun t : ℝ => Jd G R (ω + (t : ℂ) * cdir)) (-(cdir * G ω)) 0 := by
  set s := ω.re - ω.im with hs
  have hF : ContinuousOn (fun σ : ℝ => G (ray s σ) * cdir) (Icc ω.im R) :=
    (hG.continuousOn.comp (continuous_ray s).continuousOn hseg).mul continuousOn_const
  have hint : IntervalIntegrable (fun σ : ℝ => G (ray s σ) * cdir) volume ω.im R :=
    (hF.mono (by rw [uIcc_of_le hy])).intervalIntegrable
  have hU : IsOpen (ray s ⁻¹' V) := hV.preimage (continuous_ray s)
  have hFU : ContinuousOn (fun σ : ℝ => G (ray s σ) * cdir) (ray s ⁻¹' V) :=
    (hG.continuousOn.comp (continuous_ray s).continuousOn (fun σ hσ => hσ)).mul continuousOn_const
  have hy0 : ω.im ∈ ray s ⁻¹' V := hseg _ ⟨le_rfl, hy⟩
  have hmeas := hFU.stronglyMeasurableAtFilter (μ := volume) hU ω.im hy0
  have hat : ContinuousAt (fun σ : ℝ => G (ray s σ) * cdir) ω.im :=
    (hFU.continuousAt (hU.mem_nhds hy0))
  have h1 := intervalIntegral.integral_hasDerivAt_left hint hmeas hat
  have h2 : HasDerivAt (fun u : ℝ => ∫ x in (ω.im + u)..R, G (ray s x) * cdir) (-(G (ray s ω.im) * cdir)) 0 := by
    have := HasDerivAt.comp_const_add ω.im 0 (show HasDerivAt (fun u : ℝ => ∫ x in u..R, G (ray s x) * cdir)
      (-(G (ray s ω.im) * cdir)) (ω.im + 0) by rw [add_zero]; exact h1)
    exact this
  have hfun : (fun t : ℝ => Jd G R (ω + (t : ℂ) * cdir)) =
      fun u : ℝ => ∫ x in (ω.im + u)..R, G (ray s x) * cdir := by
    funext t
    unfold Jd
    have e1 : (ω + (t : ℂ) * cdir).im = ω.im + t := by simp [cdir]
    have e2 : (ω + (t : ℂ) * cdir).re - (ω + (t : ℂ) * cdir).im = s := by simp [cdir, hs]
    rw [e2, e1]
  rw [hfun]
  rw [ray_self] at h2
  exact h2.congr_deriv (by ring)

theorem Jd_dir1 (G : ℂ → ℂ) (R : ℝ) (ω : ℂ) (V : Set ℂ) (hV : IsOpen V) (hG : DifferentiableOn ℂ G V)
    (hseg : ∀ σ ∈ Icc ω.im R, ray (ω.re - ω.im) σ ∈ V) (hy : ω.im ≤ R) :
    HasDerivAt (fun t : ℝ => Jd G R (ω + (t : ℂ))) (G (ray (ω.re - ω.im) R) - G ω) 0 := by
  set s := ω.re - ω.im with hs
  have hK : IsCompact (ray s '' Icc ω.im R) := isCompact_Icc.image (continuous_ray s)
  have hKV : ray s '' Icc ω.im R ⊆ V := by
    rintro _ ⟨σ, hσ, rfl⟩; exact hseg σ hσ
  obtain ⟨δ, hδ, hth⟩ := hK.exists_cthickening_subset_open hV hKV
  have hKc : IsCompact (cthickening δ (ray s '' Icc ω.im R)) := hK.cthickening
  have hD : ContinuousOn (deriv G) V := (hG.analyticOnNhd hV).deriv.continuousOn
  obtain ⟨C, hC⟩ := hKc.exists_bound_of_continuousOn (hD.mono hth)
  have hnear : ∀ t : ℝ, |t| < δ → ∀ σ ∈ Icc ω.im R,
      ray (s + t) σ ∈ cthickening δ (ray s '' Icc ω.im R) := by
    intro t ht σ hσ
    refine mem_cthickening_of_dist_le (ray (s + t) σ) (ray s σ) δ _ ⟨σ, hσ, rfl⟩ ?_
    rw [dist_eq_norm]
    have : ray (s + t) σ - ray s σ = (t : ℂ) := by unfold ray; push_cast; ring
    rw [this, Complex.norm_real, Real.norm_eq_abs]
    exact ht.le
  have hcont : ∀ t : ℝ, |t| < δ → ContinuousOn (fun σ : ℝ => G (ray (s + t) σ) * cdir) (Icc ω.im R) := by
    intro t ht
    refine ContinuousOn.mul ?_ continuousOn_const
    refine hG.continuousOn.comp (continuous_ray (s + t)).continuousOn (fun σ hσ => hth (hnear t ht σ hσ))
  have hcont' : ContinuousOn (fun σ : ℝ => deriv G (ray s σ) * cdir) (Icc ω.im R) :=
    ((hD.comp (continuous_ray s).continuousOn hseg)).mul continuousOn_const
  have hsub : uIoc ω.im R ⊆ Icc ω.im R := by
    rw [uIoc_of_le hy]; exact Ioc_subset_Icc_self
  have hmain := intervalIntegral.hasDerivAt_integral_of_dominated_loc_of_deriv_le (a := ω.im) (b := R)
    (μ := volume) (F := fun (t : ℝ) (σ : ℝ) => G (ray (s + t) σ) * cdir)
    (F' := fun (t : ℝ) (σ : ℝ) => deriv G (ray (s + t) σ) * cdir) (x₀ := (0 : ℝ))
    (s := Metric.ball (0 : ℝ) δ) (bound := fun _ => C * ‖cdir‖) (Metric.ball_mem_nhds 0 hδ) ?_ ?_ ?_ ?_ ?_ ?_
  · have hftc : ∫ σ in ω.im..R, deriv G (ray s σ) * cdir = G (ray s R) - G ω := by
      have := intervalIntegral.integral_eq_sub_of_hasDerivAt (f := fun σ : ℝ => G (ray s σ))
        (f' := fun σ : ℝ => deriv G (ray s σ) * cdir) (a := ω.im) (b := R) (fun σ hσ => by
          rw [uIcc_of_le hy] at hσ
          have hz := hseg σ hσ
          have hGd : HasDerivAt G (deriv G (ray s σ)) (ray s σ) := (hG.differentiableAt (hV.mem_nhds hz)).hasDerivAt
          have := hGd.scomp σ (hasDerivAt_ray_σ s σ)
          exact this.congr_deriv (by rw [smul_eq_mul, mul_comm])) (hcont'.mono (by rw [uIcc_of_le hy])).intervalIntegrable
      rw [this, ray_self]
    have hfun : (fun t : ℝ => Jd G R (ω + (t : ℂ))) = fun t : ℝ => ∫ σ in ω.im..R, G (ray (s + t) σ) * cdir := by
      funext t
      unfold Jd
      have e1 : (ω + (t : ℂ)).im = ω.im := by simp
      have e2 : (ω + (t : ℂ)).re - (ω + (t : ℂ)).im = s + t := by simp [hs]; ring
      rw [e2, e1]
    rw [hfun]
    have h0 := hmain.2
    simp only [add_zero] at h0
    rw [hftc] at h0
    exact h0
  · filter_upwards [Metric.ball_mem_nhds (0 : ℝ) hδ] with t ht
    rw [Metric.mem_ball, dist_zero_right, Real.norm_eq_abs] at ht
    exact ((hcont t ht).mono hsub).aestronglyMeasurable measurableSet_uIoc
  · have h0 := hcont 0 (by simpa using hδ)
    simp only [add_zero] at h0 ⊢
    exact (h0.mono (by rw [uIcc_of_le hy])).intervalIntegrable
  · have := hcont'
    simp only [add_zero]
    exact (this.mono hsub).aestronglyMeasurable measurableSet_uIoc
  · refine Filter.Eventually.of_forall fun σ hσ t ht => ?_
    rw [Metric.mem_ball, dist_zero_right, Real.norm_eq_abs] at ht
    have hσ' := hsub hσ
    rw [norm_mul]
    exact mul_le_mul_of_nonneg_right (hC _ (hnear t ht σ hσ')) (norm_nonneg _)
  · exact intervalIntegrable_const
  · refine Filter.Eventually.of_forall fun σ hσ t ht => ?_
    rw [Metric.mem_ball, dist_zero_right, Real.norm_eq_abs] at ht
    have hσ' := hsub hσ
    have hz : ray (s + t) σ ∈ V := hth (hnear t ht σ hσ')
    have hGd : HasDerivAt G (deriv G (ray (s + t) σ)) (ray (s + t) σ) :=
      ((hG.differentiableAt (hV.mem_nhds hz))).hasDerivAt
    have := (hGd.scomp t (hasDerivAt_ray_s s σ t))
    simpa using this.mul_const cdir

theorem Hd_dir_one (G : ℂ → ℂ) (R : ℝ) (ω : ℂ) (V : Set ℂ) (hV : IsOpen V) (hG : DifferentiableOn ℂ G V)
    (hseg : ∀ σ ∈ Icc ω.im R, ray (ω.re - ω.im) σ ∈ V) (hy : ω.im ≤ R)
    (hlc : Continuous fun σ : ℝ => G ((σ : ℂ) + (R : ℂ) * Complex.I))
    (hlint : ∀ ξ : ℝ, IntegrableOn (fun σ : ℝ => G ((σ : ℂ) + (R : ℂ) * Complex.I)) (Ioi ξ)) :
    HasDerivAt (fun t : ℝ => Hd G R (ω + (t : ℂ))) (-G ω) 0 := by
  set s := ω.re - ω.im with hs
  have hJ := Jd_dir1 G R ω V hV hG hseg hy
  have hK0 := Kd_hasDerivAt G R hlc hlint (s + 0 + R)
  have hin : HasDerivAt (fun t : ℝ => s + t + R) 1 0 := by
    simpa using ((hasDerivAt_id (0 : ℝ)).const_add s).add_const R
  have hK : HasDerivAt (fun t : ℝ => Kd G R (s + t + R)) (-G ((((s + 0 + R : ℝ)) : ℂ) + (R : ℂ) * Complex.I)) 0 := by
    refine (hK0.scomp (0 : ℝ) hin).congr_deriv ?_
    simp
  have hsum := hJ.add hK
  have hfun : (fun t : ℝ => Hd G R (ω + (t : ℂ))) = fun t : ℝ => Jd G R (ω + (t : ℂ)) + Kd G R (s + t + R) := by
    funext t
    unfold Hd
    congr 2
    simp [hs]
    ring
  rw [hfun]
  refine hsum.congr_deriv ?_
  have : ray s R = (((s + R : ℝ) : ℂ)) + (R : ℂ) * Complex.I := ray_R s R
  simp only [add_zero] at this ⊢
  rw [this]
  ring

theorem Hd_dir_c (G : ℂ → ℂ) (R : ℝ) (ω : ℂ) (V : Set ℂ) (hV : IsOpen V) (hG : DifferentiableOn ℂ G V)
    (hseg : ∀ σ ∈ Icc ω.im R, ray (ω.re - ω.im) σ ∈ V) (hy : ω.im ≤ R) :
    HasDerivAt (fun t : ℝ => Hd G R (ω + (t : ℂ) * cdir)) (-(cdir * G ω)) 0 := by
  have hJ := Jd_dirc G R ω V hV hG hseg hy
  have hfun : (fun t : ℝ => Hd G R (ω + (t : ℂ) * cdir)) =
      fun t : ℝ => Jd G R (ω + (t : ℂ) * cdir) + Kd G R (ω.re - ω.im + R) := by
    funext t
    unfold Hd
    congr 2
    simp [cdir]
  rw [hfun]
  simpa using hJ.add_const (Kd G R (ω.re - ω.im + R))

/-- **Path independence.** `Hd` is holomorphic with derivative `−G` on every open set whose points have their rays in the
open set `V` where `G` is holomorphic. -/
theorem diag_hasDerivAt (G : ℂ → ℂ) (R : ℝ) (V O : Set ℂ) (hV : IsOpen V) (hO : IsOpen O)
    (hG : DifferentiableOn ℂ G V) (hOR : ∀ ω ∈ O, ω.im ≤ R)
    (hseg : ∀ ω ∈ O, ∀ σ ∈ Icc ω.im R, ray (ω.re - ω.im) σ ∈ V)
    (hlc : Continuous fun σ : ℝ => G ((σ : ℂ) + (R : ℂ) * Complex.I))
    (hlint : ∀ ξ : ℝ, IntegrableOn (fun σ : ℝ => G ((σ : ℂ) + (R : ℂ) * Complex.I)) (Ioi ξ)) :
    ∀ ω ∈ O, HasDerivAt (Hd G R) (-G ω) ω := by
  intro ω₀ hω₀
  have hωV : ω₀ ∈ V := by
    have := hseg ω₀ hω₀ ω₀.im ⟨le_rfl, hOR ω₀ hω₀⟩
    rwa [ray_self] at this
  have hcont : ContinuousAt (fun ω => -G ω) ω₀ := (hG.continuousOn.continuousAt (hV.mem_nhds hωV)).neg
  refine cd_of_partials (Hd G R) (fun ω => -G ω) ω₀ hcont ?_ ?_
  · filter_upwards [hO.mem_nhds hω₀] with ω hω
    exact Hd_dir_one G R ω V hV hG (hseg ω hω) (hOR ω hω) hlc hlint
  · filter_upwards [hO.mem_nhds hω₀] with ω hω
    exact (Hd_dir_c G R ω V hV hG (hseg ω hω) (hOR ω hω)).congr_deriv (by ring)

end DSS.Strip
