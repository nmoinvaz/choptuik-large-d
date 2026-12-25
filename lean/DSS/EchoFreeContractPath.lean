import DSS.EchoFreeContract

/-!
# Step 2 of Theorem A: the region Ω₁ and the path (proof/FORMAL.md row 60; #1329 part 3)

Ω₁ is the set of ω = x + iy with y ≥ R, or x − y ≤ −2R, or 0 ≤ y ≤ R and x ≥ R (the part of the slit strip above the
slit; the strip's own bounds are not used by these elementary facts). The path from ω to +∞ goes in direction 1 + i
until y = R (when y < R and x < R), then horizontally. See `EchoFreeContract.lean`.
-/

set_option autoImplicit false

namespace DSS.EchoFreeContract

open Complex

def OmegaOne (R : ℝ) (w : ℂ) : Prop :=
  R ≤ w.im ∨ w.re - w.im ≤ -2 * R ∨ (0 ≤ w.im ∧ w.im ≤ R ∧ R ≤ w.re)

/-- The path of step 2, parametrized by t ≥ 0 with Re = x + t. -/
noncomputable def pathPt (R : ℝ) (w : ℂ) (t : ℝ) : ℂ :=
  if w.im < R ∧ w.re < R then
    (if t ≤ R - w.im then w + (t : ℂ) * (1 + I) else (⟨w.re + t, R⟩ : ℂ))
  else w + (t : ℂ)

theorem path_re (R : ℝ) (w : ℂ) (t : ℝ) : (pathPt R w t).re = w.re + t := by
  unfold pathPt
  split_ifs <;> simp

theorem norm_ge_of_sq (R : ℝ) (z : ℂ) (h : R ^ 2 ≤ z.re ^ 2 + z.im ^ 2) : R ≤ ‖z‖ := by
  have h1 : ‖z‖ ^ 2 = z.re ^ 2 + z.im ^ 2 := by
    rw [Complex.sq_norm, Complex.normSq_apply]; ring
  by_contra hc
  have hc' := not_le.1 hc
  nlinarith [norm_nonneg z]

theorem hy_of (R : ℝ) (hR : 0 ≤ R) (w : ℂ) (hc : ¬ (w.im < R ∧ w.re < R)) (h : w.re - w.im ≤ -2 * R) :
    R ≤ w.im := by
  by_contra hy
  have hy' := not_le.1 hy
  have : R ≤ w.re := by
    by_contra hx
    exact hc ⟨hy', not_le.1 hx⟩
  linarith

theorem hw2_of (R : ℝ) (w : ℂ) (hc : w.im < R ∧ w.re < R) (hw : OmegaOne R w) : w.re - w.im ≤ -2 * R := by
  rcases hw with h | h | h
  · exact absurd h (not_le.2 hc.1)
  · exact h
  · exact absurd h.2.2 (not_le.2 hc.2)

theorem path_norm_ge (R : ℝ) (hR : 0 ≤ R) (w : ℂ) (hw : OmegaOne R w) (t : ℝ) (ht : 0 ≤ t) :
    R ≤ ‖pathPt R w t‖ := by
  apply norm_ge_of_sq R
  unfold pathPt
  by_cases hc : w.im < R ∧ w.re < R
  · rw [ite_eq_left hc]
    have hw2 := hw2_of R w hc hw
    by_cases hs : t ≤ R - w.im
    · rw [ite_eq_left hs]
      simp only [add_re, mul_re, ofReal_re, ofReal_im, add_im, one_re, I_re, one_im, I_im, mul_im]
      nlinarith [sq_nonneg (w.re + t - (w.im + t))]
    · rw [ite_eq_right hs]
      simp only
      nlinarith
  · rw [ite_eq_right hc]
    simp only [add_re, ofReal_re, add_im, ofReal_im, add_zero]
    rcases hw with h | h | h
    · nlinarith
    · have := hy_of R hR w hc h
      nlinarith
    · nlinarith [h.1, h.2.2]

theorem path_mem (R : ℝ) (hR : 0 ≤ R) (w : ℂ) (hw : OmegaOne R w) (t : ℝ) (ht : 0 ≤ t) :
    OmegaOne R (pathPt R w t) := by
  unfold OmegaOne pathPt
  by_cases hc : w.im < R ∧ w.re < R
  · rw [ite_eq_left hc]
    have hw2 := hw2_of R w hc hw
    by_cases hs : t ≤ R - w.im
    · rw [ite_eq_left hs]
      right; left
      simp only [add_re, mul_re, ofReal_re, ofReal_im, add_im, one_re, I_re, one_im, I_im, mul_im]
      linarith
    · rw [ite_eq_right hs]
      left; simp
  · rw [ite_eq_right hc]
    rcases hw with h | h | h
    · left; simpa using h
    · left
      have := hy_of R hR w hc h
      simpa using this
    · right; right
      simp only [add_re, ofReal_re, add_im, ofReal_im, add_zero]
      exact ⟨h.1, h.2.1, by linarith [h.2.2]⟩

theorem norm_one_add_I : ‖(1 + I : ℂ)‖ = Real.sqrt 2 := by
  rw [Complex.norm_def, Complex.normSq_apply]
  simp
  norm_num

theorem path_lip (R : ℝ) (w : ℂ) (t s : ℝ) :
    ‖pathPt R w t - pathPt R w s‖ ≤ Real.sqrt 2 * |t - s| := by
  have h2 : (1 : ℝ) ≤ Real.sqrt 2 := by
    rw [show (1 : ℝ) = Real.sqrt 1 by simp]
    exact Real.sqrt_le_sqrt (by norm_num)
  unfold pathPt
  by_cases hc : w.im < R ∧ w.re < R
  · rw [ite_eq_left hc, ite_eq_left hc]
    by_cases h1 : t ≤ R - w.im <;> by_cases h2' : s ≤ R - w.im
    · rw [ite_eq_left h1, ite_eq_left h2']
      have e : w + (t : ℂ) * (1 + I) - (w + (s : ℂ) * (1 + I)) = ((t - s : ℝ) : ℂ) * (1 + I) := by
        apply Complex.ext <;> simp
      rw [e, norm_mul, norm_one_add_I, Complex.norm_real, Real.norm_eq_abs, mul_comm]
    · rw [ite_eq_left h1, ite_eq_right h2']
      have e : (w + (t : ℂ) * (1 + I)) - ⟨w.re + s, R⟩ =
          -(((s - (R - w.im) : ℝ) : ℂ) + (((R - w.im) - t : ℝ) : ℂ) * (1 + I)) := by
        apply Complex.ext
        · simp
        · simp; ring
      rw [e, norm_neg]
      refine (norm_add_le _ _).trans ?_
      rw [norm_mul, norm_one_add_I, Complex.norm_real, Complex.norm_real]
      rw [Real.norm_eq_abs, Real.norm_eq_abs]
      have h2'' := not_le.1 h2'
      rw [abs_of_nonneg (by linarith), abs_of_nonneg (by linarith), abs_of_nonpos (by linarith)]
      nlinarith [Real.sqrt_nonneg 2]
    · rw [ite_eq_right h1, ite_eq_left h2']
      have h1' := not_le.1 h1
      have e : (⟨w.re + t, R⟩ : ℂ) - (w + (s : ℂ) * (1 + I)) =
          (((t - (R - w.im) : ℝ) : ℂ) + (((R - w.im) - s : ℝ) : ℂ) * (1 + I)) := by
        apply Complex.ext
        · simp
        · simp; ring
      rw [e]
      refine (norm_add_le _ _).trans ?_
      rw [norm_mul, norm_one_add_I, Complex.norm_real, Complex.norm_real]
      rw [Real.norm_eq_abs, Real.norm_eq_abs]
      rw [abs_of_nonneg (by linarith), abs_of_nonneg (by linarith), abs_of_nonneg (by linarith)]
      nlinarith [Real.sqrt_nonneg 2]
    · rw [ite_eq_right h1, ite_eq_right h2']
      have e : (⟨w.re + t, R⟩ : ℂ) - ⟨w.re + s, R⟩ = ((t - s : ℝ) : ℂ) := by
        apply Complex.ext <;> simp
      rw [e, Complex.norm_real, Real.norm_eq_abs]
      nlinarith [abs_nonneg (t - s)]
  · rw [ite_eq_right hc, ite_eq_right hc]
    have e : (w + (t : ℂ)) - (w + (s : ℂ)) = ((t - s : ℝ) : ℂ) := by
      apply Complex.ext <;> simp
    rw [e, Complex.norm_real, Real.norm_eq_abs]
    nlinarith [abs_nonneg (t - s)]

theorem d_ge (R lam : ℝ) (hR : 0 ≤ R) (hl : 2 * R ≤ lam) (z : ℂ) (hz : R ≤ ‖z‖) :
    R ≤ min ‖z‖ (Real.pi * lam / 4) := by
  refine le_min hz ?_
  have := Real.two_le_pi
  nlinarith

end DSS.EchoFreeContract
