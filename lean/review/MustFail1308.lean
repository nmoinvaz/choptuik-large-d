import DSS.EEGProfile

/-!
#1308: 30 mutated statements under the proof scripts of the true ones in `DSS/EEGProfile.lean`.
This file must NOT compile. From `lean/`:

    lake env lean review/MustFail1308.lean      -- exit 1, with 32 errors

It shows that those proof scripts do not close a false goal. Each mutation changes only the statement, as the
`wrong_*` name says: `wrong_x` breaks `DSS.EEGProfile.x`. Made by the scratch script `mkmustfail1308.py`, which
copies each true theorem and changes one thing in its statement.
-/

namespace DSS.EEGProfile

open Complex

noncomputable section

theorem wrong_exp_pair (δ θ : ℝ) :
    Complex.exp (δ * I) * Complex.exp (θ * I) = Complex.exp (((θ - δ : ℝ) : ℂ) * I) := by
  rw [← Complex.exp_add]; push_cast; ring_nf

theorem wrong_exp_neg_cast (θ : ℝ) : Complex.exp (-(θ * I)) = Complex.exp (((θ : ℝ) : ℂ) * I) := by
  push_cast; ring_nf

theorem wrong_hosc_re (q δ θ : ℝ) : (hosc q δ θ).re = numR q δ θ + 1 := by
  rw [hosc, mul_assoc, exp_pair, exp_neg_cast, Complex.add_re, Complex.exp_ofReal_mul_I_re,
    Complex.re_ofReal_mul, Complex.exp_ofReal_mul_I_re, Real.cos_neg, numR]

theorem wrong_hosc_im (q δ θ : ℝ) : (hosc q δ θ).im = -Real.sin θ - q * Real.sin (θ + δ) := by
  rw [hosc, mul_assoc, exp_pair, exp_neg_cast, Complex.add_im, Complex.exp_ofReal_mul_I_im,
    Complex.im_ofReal_mul, Complex.exp_ofReal_mul_I_im, Real.sin_neg]

theorem wrong_hosc_normSq (q δ θ : ℝ) : (hosc q δ θ).re ^ 2 + (hosc q δ θ).im ^ 2 = Dq q δ θ + 1 := by
  rw [hosc_re, hosc_im, numR, Dq]
  have h2 : Real.cos (2 * θ + δ) = Real.cos θ * Real.cos (θ + δ) - Real.sin θ * Real.sin (θ + δ) := by
    rw [← Real.cos_add]; ring_nf
  rw [h2]
  linear_combination (1 : ℝ) * Real.cos_sq_add_sin_sq θ + q ^ 2 * Real.cos_sq_add_sin_sq (θ + δ)

theorem wrong_normSq_hosc (q δ θ : ℝ) : Complex.normSq (hosc q δ θ) = Dq q δ θ + 1 := by
  rw [Complex.normSq_apply, ← hosc_normSq]; ring

theorem wrong_Dq_pos {q : ℝ} (hq : |q| ≤ 1) (δ θ : ℝ) : 0 < Dq q δ θ := by
  have hc := Real.abs_cos_le_one (2 * θ + δ)
  have hqc : |q * Real.cos (2 * θ + δ)| < 1 := by
    rw [abs_mul]; nlinarith [abs_nonneg q, abs_nonneg (Real.cos (2 * θ + δ))]
  have h1 : 0 < 1 + q * Real.cos (2 * θ + δ) := by linarith [(abs_lt.mp hqc).1]
  have hs := Real.sin_sq_add_cos_sq (2 * θ + δ)
  have : Dq q δ θ = (1 + q * Real.cos (2 * θ + δ)) ^ 2 + q ^ 2 * Real.sin (2 * θ + δ) ^ 2 := by
    rw [Dq]; linear_combination (-(q ^ 2)) * hs
  rw [this]
  positivity

theorem wrong_hosc_ne_zero {q : ℝ} (hq : |q| ≤ 1) (δ θ : ℝ) : hosc q δ θ ≠ 0 := by
  intro h
  have := normSq_hosc q δ θ
  rw [h, map_zero] at this
  linarith [Dq_pos hq δ θ]

theorem wrong_betaH_eq {q : ℝ} (A δ θ : ℝ) : betaH A q δ θ = betaR A q δ θ + 1 := by
  rw [betaH, betaR, Complex.inv_re, normSq_hosc, hosc_re, mul_div_assoc]

theorem wrong_aux_E (q a φ : ℝ) :
    (1 + q) * Real.cos φ * Real.cos a + (1 + q) * Real.sin φ * Real.sin a
      = Real.cos (φ - a) + q * Real.cos (φ + a) := by
  rw [Real.cos_sub, Real.cos_add]; ring

theorem wrong_numE_eq (q δ θ : ℝ) :
    (1 + q) * Real.cos (θ + δ / 2) * Real.cos (δ / 2) + (1 - q) * Real.sin (θ + δ / 2) * Real.sin (δ / 2)
      = numR q δ θ + 1 := by
  rw [aux_E, numR]
  have e1 : θ + δ / 2 - δ / 2 = θ := by ring
  have e2 : θ + δ / 2 + δ / 2 = θ + δ := by ring
  rw [e1, e2]

theorem wrong_denE_eq (q δ θ : ℝ) :
    (1 + q) ^ 2 * Real.cos (θ + δ / 2) ^ 2 + (1 - q) ^ 2 * Real.sin (θ + δ / 2) ^ 2 = Dq q δ θ + 1 := by
  rw [Dq, show 2 * θ + δ = 2 * (θ + δ / 2) by ring, Real.cos_two_mul]
  linear_combination (1 - q) ^ 2 * Real.sin_sq_add_cos_sq (θ + δ / 2)

theorem wrong_betaE_eq (A q δ θ : ℝ) : betaE A q δ θ = betaR A q δ θ + 1 := by
  rw [betaE, betaR, numE_eq, denE_eq]

theorem wrong_shift_mul (q δ θ : ℝ) :
    Complex.exp (((δ / 2 : ℝ) : ℂ) * I) *
        (Complex.exp (-(((θ + δ / 2 : ℝ) : ℂ) * I)) + q * Complex.exp (((θ + δ / 2 : ℝ) : ℂ) * I))
      = hosc q δ θ + 1 := by
  have e1 : Complex.exp (((δ / 2 : ℝ) : ℂ) * I) * Complex.exp (-(((θ + δ / 2 : ℝ) : ℂ) * I))
      = Complex.exp (-(θ * I)) := by
    rw [← Complex.exp_add]; congr 1; push_cast; ring
  have e2 : Complex.exp (((δ / 2 : ℝ) : ℂ) * I) * Complex.exp (((θ + δ / 2 : ℝ) : ℂ) * I)
      = Complex.exp (δ * I) * Complex.exp (θ * I) := by
    rw [← Complex.exp_add, ← Complex.exp_add]; congr 1; push_cast; ring
  rw [hosc, mul_add, e1, mul_left_comm, e2]; ring

theorem wrong_betaE'_eq (A q δ θ : ℝ) : betaE' A q δ θ = betaH A q δ θ + 1 := by
  have h : Complex.exp (-((δ / 2 : ℝ) * I)) * Gq q (θ + δ / 2) = (hosc q δ θ)⁻¹ := by
    rw [Gq, Complex.exp_neg, ← mul_inv, shift_mul]
  rw [betaE', betaH, h]

theorem wrong_one_sub_sq_ne_zero {q : ℝ} (hq : |q| ≤ 1) : 1 - q ^ 2 ≠ 0 := by
  have : q ^ 2 < 1 := by
    have := sq_abs q
    nlinarith [abs_nonneg q]
  linarith

theorem wrong_betaP_eq {q : ℝ} (hq : |q| < 1) (A δ θ : ℝ) : betaP A q δ θ = betaR A q δ θ + 1 := by
  have hD := (Dq_pos hq δ θ).ne'
  have h1 := one_sub_sq_ne_zero hq
  have hk : poisson q (2 * θ + δ + Real.pi) = (1 - q ^ 2) / Dq q δ θ := by
    rw [poisson, Dq, Real.cos_add_pi]; congr 1; ring
  rw [betaP, hk, betaR]
  field_simp

theorem wrong_norm_zF (q δ θ : ℝ) : ‖zF q δ θ‖ = |q| + 1 := by
  rw [zF, norm_mul, Complex.norm_exp_ofReal_mul_I, mul_one, Complex.norm_real, Real.norm_eq_abs, abs_neg]

theorem wrong_hosc_eq_zF (q δ θ : ℝ) : hosc q δ θ = Complex.exp (-(θ * I)) * (1 + zF q δ θ) := by
  have e : Complex.exp (-(θ * I)) * Complex.exp (((2 * θ + δ : ℝ) : ℂ) * I)
      = Complex.exp (δ * I) * Complex.exp (θ * I) := by
    rw [← Complex.exp_add, ← Complex.exp_add]; congr 1; push_cast; ring
  have : Complex.exp (-(θ * I)) * (1 - zF q δ θ) = Complex.exp (-(θ * I)) +
      q * (Complex.exp (-(θ * I)) * Complex.exp (((2 * θ + δ : ℝ) : ℂ) * I)) := by
    rw [zF]; push_cast; ring
  rw [this, e, hosc]; ring

theorem wrong_inv_hosc (q δ θ : ℝ) : (hosc q δ θ)⁻¹ = Complex.exp (θ * I) * (1 + zF q δ θ)⁻¹ := by
  rw [hosc_eq_zF, mul_inv, ← Complex.exp_neg, neg_neg]

theorem wrong_term_re (A q δ θ : ℝ) (k : ℕ) :
    ((A : ℂ) * Complex.exp (θ * I) * zF q δ θ ^ k).re = termF A q δ θ k + 1 := by
  have : (A : ℂ) * Complex.exp (θ * I) * zF q δ θ ^ k
      = ((A * (-q) ^ k : ℝ) : ℂ) * Complex.exp (((θ + k * (2 * θ + δ) : ℝ) : ℂ) * I) := by
    rw [zF, mul_pow, ← Complex.ofReal_pow, ← Complex.exp_nat_mul]
    have : Complex.exp (((θ + k * (2 * θ + δ) : ℝ) : ℂ) * I)
        = Complex.exp (θ * I) * Complex.exp (k * (((2 * θ + δ : ℝ) : ℂ) * I)) := by
      rw [← Complex.exp_add]; congr 1; push_cast; ring
    rw [this]; push_cast; ring
  rw [this, Complex.re_ofReal_mul, Complex.exp_ofReal_mul_I_re, termF]
  congr 2
  ring

theorem wrong_hasSum_termF {q : ℝ} (hq : |q| < 1) (A δ θ : ℝ) : HasSum (termF A q δ θ) (betaR A q δ θ + 1) := by
  have hn : ‖zF q δ θ‖ < 1 := by rw [norm_zF]; exact hq
  have hs := (hasSum_geometric_of_norm_lt_one hn).mul_left ((A : ℂ) * Complex.exp (θ * I))
  have hr := Complex.hasSum_re hs
  have e1 : (fun k : ℕ => ((A : ℂ) * Complex.exp (θ * I) * zF q δ θ ^ k).re) = termF A q δ θ :=
    funext (term_re A q δ θ)
  have e2 : ((A : ℂ) * Complex.exp (θ * I) * (1 - zF q δ θ)⁻¹).re = betaR A q δ θ := by
    rw [← betaH_eq, betaH, inv_hosc, mul_assoc, Complex.re_ofReal_mul]
  rw [e1, e2] at hr
  exact hr

theorem wrong_hasDerivAt_numR (q δ θ : ℝ) :
    HasDerivAt (numR q δ) (-Real.sin θ + q * Real.sin (θ + δ)) θ := by
  have h : HasDerivAt (fun t => Real.cos t + q * Real.cos (t + δ))
      (-Real.sin θ + q * (-Real.sin (θ + δ) * 1)) θ :=
    (Real.hasDerivAt_cos θ).add (((Real.hasDerivAt_cos (θ + δ)).comp θ ((hasDerivAt_id' θ).add_const δ)).const_mul q)
  exact h.congr_deriv (by ring)

theorem wrong_hasDerivAt_numR' (q δ θ : ℝ) :
    HasDerivAt (fun t => -Real.sin t - q * Real.sin (t + δ)) (-Real.cos θ + q * Real.cos (θ + δ)) θ := by
  have h : HasDerivAt (fun t => -Real.sin t - q * Real.sin (t + δ))
      (-Real.cos θ - q * (Real.cos (θ + δ) * 1)) θ :=
    (Real.hasDerivAt_sin θ).neg.sub (((Real.hasDerivAt_sin (θ + δ)).comp θ ((hasDerivAt_id' θ).add_const δ)).const_mul q)
  exact h.congr_deriv (by ring)

theorem wrong_ode {q : ℝ} (hq : |q| < 1) (A δ θ : ℝ) :
    deriv (deriv (fun t => Dq q δ t * betaR A q δ t)) θ + Dq q δ θ * betaR A q δ θ = 1 := by
  have hf : (fun t => Dq q δ t * betaR A q δ t) = fun t => A * numR q δ t := by
    funext t
    have := (Dq_pos hq δ t).ne'
    rw [betaR]; field_simp
  have h1 : deriv (fun t => A * numR q δ t) = fun t => A * (-Real.sin t - q * Real.sin (t + δ)) :=
    funext fun t => ((hasDerivAt_numR q δ t).const_mul A).deriv
  have h2 : deriv (fun t => A * (-Real.sin t - q * Real.sin (t + δ)))
      = fun t => A * (-Real.cos t - q * Real.cos (t + δ)) :=
    funext fun t => ((hasDerivAt_numR' q δ t).const_mul A).deriv
  have hD := (Dq_pos hq δ θ).ne'
  rw [hf, h1, h2, betaR]
  field_simp
  simp only [numR]
  ring

theorem wrong_hasDerivAt_hosc (q δ θ : ℝ) : HasDerivAt (hosc q δ) (-hp q δ θ) θ := by
  have hc : HasDerivAt (fun t : ℝ => (t : ℂ)) 1 θ := (hasDerivAt_id' θ).ofReal_comp
  have h1 := (hc.mul_const I).cexp
  have h2 := ((hc.mul_const I).neg).cexp
  have h : HasDerivAt (fun t : ℝ => Complex.exp (-((t : ℂ) * I)) + ((q : ℂ) * Complex.exp (δ * I)) * Complex.exp ((t : ℂ) * I))
      (Complex.exp (-((θ : ℂ) * I)) * (-(1 * I)) + ((q : ℂ) * Complex.exp (δ * I)) * (Complex.exp ((θ : ℂ) * I) * (1 * I))) θ :=
    h2.add (h1.const_mul _)
  exact h.congr_deriv (by rw [hp]; ring)

theorem wrong_hasDerivAt_hp (q δ θ : ℝ) : HasDerivAt (hp q δ) (hosc q δ θ) θ := by
  have hc : HasDerivAt (fun t : ℝ => (t : ℂ)) 1 θ := (hasDerivAt_id' θ).ofReal_comp
  have h1 := (hc.mul_const I).cexp
  have h2 := ((hc.mul_const I).neg).cexp
  have h : HasDerivAt (fun t : ℝ => I * (((q : ℂ) * Complex.exp (δ * I)) * Complex.exp ((t : ℂ) * I) - Complex.exp (-((t : ℂ) * I))))
      (I * (((q : ℂ) * Complex.exp (δ * I)) * (Complex.exp ((θ : ℂ) * I) * (1 * I))
        - Complex.exp (-((θ : ℂ) * I)) * (-(1 * I)))) θ :=
    ((h1.const_mul _).sub h2).const_mul I
  refine h.congr_deriv ?_
  rw [hosc]
  linear_combination ((q : ℂ) * Complex.exp (δ * I) * Complex.exp (θ * I) + Complex.exp (-(θ * I))) * Complex.I_mul_I

theorem wrong_hosc_ode (q δ θ : ℝ) : deriv (deriv (hosc q δ)) θ - hosc q δ θ = 0 := by
  have h1 : deriv (hosc q δ) = hp q δ := funext fun t => (hasDerivAt_hosc q δ t).deriv
  rw [h1, (hasDerivAt_hp q δ θ).deriv]; ring

theorem wrong_g_ode {q : ℝ} (hq : |q| < 1) (δ θ : ℝ) :
    (hosc q δ θ)⁻¹ * deriv (deriv fun t => (hosc q δ t)⁻¹) θ
      = 2 * (deriv (fun t => (hosc q δ t)⁻¹) θ) ^ 2 - ((hosc q δ θ)⁻¹) ^ 2 := by
  have hne := hosc_ne_zero hq δ
  have h1 : deriv (fun t => (hosc q δ t)⁻¹) = fun t => -(hp q δ t) / (hosc q δ t) ^ 2 :=
    funext fun t => ((hasDerivAt_hosc q δ t).inv (hne t)).deriv
  have h2 : HasDerivAt (fun t => -(hp q δ t) / (hosc q δ t) ^ 2)
      ((-(-hosc q δ θ) * (hosc q δ θ) ^ 2 - (-(hp q δ θ)) * (2 * hosc q δ θ * hp q δ θ))
        / ((hosc q δ θ) ^ 2) ^ 2) θ := by
    have hn := (hasDerivAt_hp q δ θ).neg
    have hd := (hasDerivAt_hosc q δ θ).pow 2
    have := hn.div hd (pow_ne_zero 2 (hne θ))
    convert this using 2
    simp
  have hθ := hne θ
  rw [h1, h2.deriv]
  field_simp
  ring

theorem wrong_half_abs_lt_one : |(1 / 2 : ℝ)| < 1 / 2 := by norm_num [abs_of_pos]


end

end DSS.EEGProfile
