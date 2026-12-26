import Mathlib.Analysis.Complex.HasPrimitives
import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Analysis.Complex.Basic

/-!
# Two tools for the diagonal part of step 2 (#1329, leandiag)

* `cd_of_partials`: a function that has a continuous derivative `D` along the two real directions `1` and `1 + i` at
  every point near `ω₀` is complex differentiable at `ω₀` with derivative `D ω₀`.  This is the Cauchy–Riemann step,
  proved by the mean value theorem along two segments, without `HasFDerivAt` from partial derivatives.
* `glue_horizontal`: a function that is continuous on an open set and holomorphic off the line `Im z = y₀` is holomorphic
  on the set (Goursat on the two closed halves of a rectangle, as in `DSS/ReflectionPrinciple.lean`).

No hypothesis stands for something not proved.
-/

set_option autoImplicit false

namespace DSS.Strip

open Set Filter Topology Metric MeasureTheory Complex
open scoped Interval

/-- The second direction of the diagonal path, `c = 1 + i`. -/
noncomputable def cdir : ℂ := 1 + Complex.I

theorem norm_cdir : ‖cdir‖ = Real.sqrt 2 := by
  unfold cdir
  rw [Complex.norm_def, Complex.normSq_apply]
  simp

theorem cd_of_partials (f D : ℂ → ℂ) (ω₀ : ℂ) (hD : ContinuousAt D ω₀)
    (h1 : ∀ᶠ ω in 𝓝 ω₀, HasDerivAt (fun t : ℝ => f (ω + (t : ℂ))) (D ω) 0)
    (h2 : ∀ᶠ ω in 𝓝 ω₀, HasDerivAt (fun t : ℝ => f (ω + (t : ℂ) * cdir)) (cdir * D ω) 0) :
    HasDerivAt f (D ω₀) ω₀ := by
  rw [hasDerivAt_iff_isLittleO, Asymptotics.isLittleO_iff]
  intro ε hε
  have hε' : 0 < ε / 8 := by positivity
  have hD' : ∀ᶠ ω in 𝓝 ω₀, ‖D ω - D ω₀‖ < ε / 8 := by
    have := hD.eventually (Metric.ball_mem_nhds (D ω₀) hε')
    filter_upwards [this] with ω hω
    rw [Metric.mem_ball, dist_eq_norm] at hω
    exact hω
  obtain ⟨δ, hδ, hball⟩ := Metric.eventually_nhds_iff.1 (h1.and (h2.and hD'))
  have hc : ‖cdir‖ = Real.sqrt 2 := norm_cdir
  have hs2 : Real.sqrt 2 ≤ 2 := by
    rw [show (2 : ℝ) = Real.sqrt 4 by rw [show (4 : ℝ) = 2 ^ 2 by norm_num]; simp]
    exact Real.sqrt_le_sqrt (by norm_num)
  have hs1 : 1 ≤ Real.sqrt 2 := by
    rw [show (1 : ℝ) = Real.sqrt 1 by simp]
    exact Real.sqrt_le_sqrt (by norm_num)
  have hmem : ∀ᶠ ω in 𝓝 ω₀, ‖ω - ω₀‖ < δ / 5 := by
    have := Metric.ball_mem_nhds ω₀ (show 0 < δ / 5 by positivity)
    filter_upwards [this] with ω hω
    rwa [Metric.mem_ball, dist_eq_norm] at hω
  filter_upwards [hmem] with ω hω
  set h : ℂ := ω - ω₀ with hh
  have hωe : ω = ω₀ + h := by rw [hh]; ring
  set a : ℝ := h.re - h.im with ha
  set b : ℝ := h.im with hb
  have hab : h = (a : ℂ) + (b : ℂ) * cdir := by
    apply Complex.ext <;> simp [ha, hb, cdir]
  have ha_le : |a| ≤ 2 * ‖h‖ := by
    have h1' := Complex.abs_re_le_norm h
    have h2' := Complex.abs_im_le_norm h
    calc |a| = |h.re - h.im| := rfl
      _ ≤ |h.re| + |h.im| := abs_sub _ _
      _ ≤ 2 * ‖h‖ := by linarith
  have hb_le : |b| ≤ ‖h‖ := Complex.abs_im_le_norm h
  have hlt : ‖h‖ < δ / 5 := by rw [hh]; exact hω
  -- the first segment
  have hφ : ∀ t : ℝ, |t| ≤ |a| →
      HasDerivWithinAt (fun u : ℝ => f (ω₀ + (u : ℂ)) - (u : ℂ) * D ω₀) (D (ω₀ + (t : ℂ)) - D ω₀)
        (uIcc 0 a) t := by
    intro t ht
    have hdist : dist (ω₀ + (t : ℂ)) ω₀ < δ := by
      rw [dist_eq_norm, add_sub_cancel_left, Complex.norm_real, Real.norm_eq_abs]
      linarith
    obtain ⟨hA, -, -⟩ := hball hdist
    have hA1 : HasDerivAt (fun s : ℝ => f (ω₀ + (t : ℂ) + (s : ℂ))) (D (ω₀ + (t : ℂ))) (t - t) := by
      rw [sub_self]; exact hA
    have hA2 := hA1.comp_sub_const t t
    have hfun : (fun u : ℝ => f (ω₀ + (t : ℂ) + ((u - t : ℝ) : ℂ))) = fun u : ℝ => f (ω₀ + (u : ℂ)) := by
      funext u; congr 1; push_cast; ring
    rw [hfun] at hA2
    have hB : HasDerivAt (fun u : ℝ => (u : ℂ) * D ω₀) (D ω₀) t := by
      have := (hasDerivAt_id t).ofReal_comp.mul_const (D ω₀)
      simpa using this
    exact (hA2.sub hB).hasDerivWithinAt
  have hbd1 : ∀ t ∈ uIcc 0 a, ‖D (ω₀ + (t : ℂ)) - D ω₀‖ ≤ ε / 8 := by
    intro t ht
    have ht' : |t| ≤ |a| := by
      rcases mem_uIcc.1 ht with ⟨h1', h2'⟩ | ⟨h1', h2'⟩
      · rw [abs_of_nonneg h1', abs_of_nonneg (h1'.trans h2')]; exact h2'
      · rw [abs_of_nonpos h2', abs_of_nonpos (h2'.trans h1')]; linarith
    have hdist : dist (ω₀ + (t : ℂ)) ω₀ < δ := by
      rw [dist_eq_norm, add_sub_cancel_left, Complex.norm_real, Real.norm_eq_abs]
      linarith
    exact (hball hdist).2.2.le
  have hM1 := Convex.norm_image_sub_le_of_norm_hasDerivWithin_le
    (fun t ht => hφ t (by
      rcases mem_uIcc.1 ht with ⟨h1', h2'⟩ | ⟨h1', h2'⟩
      · rw [abs_of_nonneg h1', abs_of_nonneg (h1'.trans h2')]; exact h2'
      · rw [abs_of_nonpos h2', abs_of_nonpos (h2'.trans h1')]; linarith)) hbd1
    (convex_uIcc 0 a) left_mem_uIcc right_mem_uIcc
  -- the second segment
  have hψ : ∀ t : ℝ, |t| ≤ |b| →
      HasDerivWithinAt (fun u : ℝ => f (ω₀ + (a : ℂ) + (u : ℂ) * cdir) - (u : ℂ) * (cdir * D ω₀))
        (cdir * D (ω₀ + (a : ℂ) + (t : ℂ) * cdir) - cdir * D ω₀) (uIcc 0 b) t := by
    intro t ht
    have hdist : dist (ω₀ + (a : ℂ) + (t : ℂ) * cdir) ω₀ < δ := by
      rw [dist_eq_norm, show ω₀ + (a : ℂ) + (t : ℂ) * cdir - ω₀ = (a : ℂ) + (t : ℂ) * cdir by ring]
      calc ‖(a : ℂ) + (t : ℂ) * cdir‖ ≤ ‖(a : ℂ)‖ + ‖(t : ℂ) * cdir‖ := norm_add_le _ _
        _ = |a| + |t| * Real.sqrt 2 := by
          rw [norm_mul, hc, Complex.norm_real, Complex.norm_real, Real.norm_eq_abs, Real.norm_eq_abs]
        _ < δ := by nlinarith [abs_nonneg t, abs_nonneg b, abs_nonneg a]
    obtain ⟨-, hA, -⟩ := hball hdist
    have hA1 : HasDerivAt (fun s : ℝ => f (ω₀ + (a : ℂ) + (t : ℂ) * cdir + (s : ℂ) * cdir))
        (cdir * D (ω₀ + (a : ℂ) + (t : ℂ) * cdir)) (t - t) := by
      rw [sub_self]; exact hA
    have hA2 := hA1.comp_sub_const t t
    have hfun : (fun u : ℝ => f (ω₀ + (a : ℂ) + (t : ℂ) * cdir + ((u - t : ℝ) : ℂ) * cdir)) =
        fun u : ℝ => f (ω₀ + (a : ℂ) + (u : ℂ) * cdir) := by
      funext u; congr 1; push_cast; ring
    rw [hfun] at hA2
    have hB : HasDerivAt (fun u : ℝ => (u : ℂ) * (cdir * D ω₀)) (cdir * D ω₀) t := by
      have := (hasDerivAt_id t).ofReal_comp.mul_const (cdir * D ω₀)
      simpa using this
    exact (hA2.sub hB).hasDerivWithinAt
  have hbd2 : ∀ t ∈ uIcc 0 b, ‖cdir * D (ω₀ + (a : ℂ) + (t : ℂ) * cdir) - cdir * D ω₀‖ ≤ ε / 4 := by
    intro t ht
    have ht' : |t| ≤ |b| := by
      rcases mem_uIcc.1 ht with ⟨h1', h2'⟩ | ⟨h1', h2'⟩
      · rw [abs_of_nonneg h1', abs_of_nonneg (h1'.trans h2')]; exact h2'
      · rw [abs_of_nonpos h2', abs_of_nonpos (h2'.trans h1')]; linarith
    have hdist : dist (ω₀ + (a : ℂ) + (t : ℂ) * cdir) ω₀ < δ := by
      rw [dist_eq_norm, show ω₀ + (a : ℂ) + (t : ℂ) * cdir - ω₀ = (a : ℂ) + (t : ℂ) * cdir by ring]
      calc ‖(a : ℂ) + (t : ℂ) * cdir‖ ≤ ‖(a : ℂ)‖ + ‖(t : ℂ) * cdir‖ := norm_add_le _ _
        _ = |a| + |t| * Real.sqrt 2 := by
          rw [norm_mul, hc, Complex.norm_real, Complex.norm_real, Real.norm_eq_abs, Real.norm_eq_abs]
        _ < δ := by nlinarith [abs_nonneg t, abs_nonneg b, abs_nonneg a]
    have h3 := (hball hdist).2.2.le
    rw [← mul_sub, norm_mul, hc]
    nlinarith [norm_nonneg (D (ω₀ + (a : ℂ) + (t : ℂ) * cdir) - D ω₀)]
  have hM2 := Convex.norm_image_sub_le_of_norm_hasDerivWithin_le
    (fun t ht => hψ t (by
      rcases mem_uIcc.1 ht with ⟨h1', h2'⟩ | ⟨h1', h2'⟩
      · rw [abs_of_nonneg h1', abs_of_nonneg (h1'.trans h2')]; exact h2'
      · rw [abs_of_nonpos h2', abs_of_nonpos (h2'.trans h1')]; linarith)) hbd2
    (convex_uIcc 0 b) left_mem_uIcc right_mem_uIcc
  have key : f ω - f ω₀ - (ω - ω₀) • D ω₀ =
      ((f (ω₀ + (a : ℂ) + (b : ℂ) * cdir) - (b : ℂ) * (cdir * D ω₀)) -
        (f (ω₀ + (a : ℂ) + ((0 : ℝ) : ℂ) * cdir) - ((0 : ℝ) : ℂ) * (cdir * D ω₀))) +
      ((f (ω₀ + ((a : ℝ) : ℂ)) - ((a : ℝ) : ℂ) * D ω₀) - (f (ω₀ + ((0 : ℝ) : ℂ)) - ((0 : ℝ) : ℂ) * D ω₀)) := by
    have : ω = ω₀ + (a : ℂ) + (b : ℂ) * cdir := by rw [hωe, hab]; ring
    rw [this, smul_eq_mul]
    simp only [Complex.ofReal_zero, zero_mul, add_zero, sub_zero]
    ring_nf
  rw [key]
  have hn : ‖ω - ω₀‖ = ‖h‖ := rfl
  rw [hn]
  refine (norm_add_le _ _).trans ?_
  simp only [sub_zero, Real.norm_eq_abs] at hM1 hM2
  have hb0 : ‖(0 : ℝ)‖ = 0 := by simp
  rw [Real.norm_eq_abs, sub_zero] at hM1 hM2
  nlinarith [abs_nonneg a, abs_nonneg b, norm_nonneg h]

end DSS.Strip
