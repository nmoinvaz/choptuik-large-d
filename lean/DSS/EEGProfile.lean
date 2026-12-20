import Mathlib

/-!
# The echo profile's closed forms (notes/EEG_PROFILE.md §2; proof/FORMAL.md row 25; #1308)

For real A, q, δ and θ, with |q| < 1 (the note has 0 ≤ q < 1), the profile of Eq. (16) of arXiv:2611.07007,
β̃ = A Re 1/(e^{−iθ} + w e^{iθ}), w = q e^{iδ}, has the forms below. Each is written from the note, not from another.

* (R) `betaR`: A (cos θ + q cos(θ + δ)) / D_q, D_q = 1 + q² + 2 q cos(2θ + δ).
* (H) `betaH`: A Re[1/h], h = `hosc` = e^{−iθ} + q e^{iδ} e^{iθ}.
* (F) `termF`: the terms A (−q)^k cos((2k + 1) θ + k δ), which `hasSum_termF` sums to (R).
* (E) `betaE`: the quotient in φ = θ + δ/2, and `betaE'` = A Re[e^{−iδ/2} G_q(φ)], G_q = 1/(e^{−iφ} + q e^{iφ}).
* (P) `betaP`: A (cos θ + q cos(θ + δ)) P_q(2θ + δ + π)/(1 − q²), P_ρ(x) = (1 − ρ²)/(1 − 2 ρ cos x + ρ²).
* (ODE) `ode`: (d²/dθ² + 1)[D_q β̃] = 0. Also h″ + h = 0 (`hosc_ode`) and g g″ = 2 g′² + g² for g = 1/h (`g_ode`).

`Dq_pos` and `hosc_ne_zero` give what the note's sympy check assumes: D_q > 0 and h ≠ 0 for |q| < 1.
Every statement has a control: a mutated statement proved false at a rational point.
-/

namespace DSS.EEGProfile

open Complex

noncomputable section

/-- D_q = 1 + q² + 2 q cos(2θ + δ). -/
def Dq (q δ θ : ℝ) : ℝ := 1 + q ^ 2 + 2 * q * Real.cos (2 * θ + δ)

/-- The first harmonic cos θ + q cos(θ + δ). -/
def numR (q δ θ : ℝ) : ℝ := Real.cos θ + q * Real.cos (θ + δ)

/-- (R) The real closed form. -/
def betaR (A q δ θ : ℝ) : ℝ := A * numR q δ θ / Dq q δ θ

/-- The oscillator h = e^{−iθ} + w e^{iθ}, w = q e^{iδ}. -/
def hosc (q δ θ : ℝ) : ℂ := Complex.exp (-(θ * I)) + q * Complex.exp (δ * I) * Complex.exp (θ * I)

/-- (H) A Re[1/h]. -/
def betaH (A q δ θ : ℝ) : ℝ := A * (hosc q δ θ)⁻¹.re

/-- (F) The k-th term of the Fourier series. -/
def termF (A q δ θ : ℝ) (k : ℕ) : ℝ := A * (-q) ^ k * Real.cos ((2 * k + 1) * θ + k * δ)

/-- (E) The shifted form, as a quotient, with φ = θ + δ/2. -/
def betaE (A q δ θ : ℝ) : ℝ :=
  A * ((1 + q) * Real.cos (θ + δ / 2) * Real.cos (δ / 2) + (1 - q) * Real.sin (θ + δ / 2) * Real.sin (δ / 2)) /
    ((1 + q) ^ 2 * Real.cos (θ + δ / 2) ^ 2 + (1 - q) ^ 2 * Real.sin (θ + δ / 2) ^ 2)

/-- G_q(φ) = 1/(e^{−iφ} + q e^{iφ}). -/
def Gq (q φ : ℝ) : ℂ := (Complex.exp (-(φ * I)) + q * Complex.exp (φ * I))⁻¹

/-- (E) The shifted form, as A Re[e^{−iδ/2} G_q(φ)]. -/
def betaE' (A q δ θ : ℝ) : ℝ := A * (Complex.exp (-((δ / 2 : ℝ) * I)) * Gq q (θ + δ / 2)).re

/-- The Poisson kernel P_ρ(x) = (1 − ρ²)/(1 − 2 ρ cos x + ρ²). -/
def poisson (ρ x : ℝ) : ℝ := (1 - ρ ^ 2) / (1 - 2 * ρ * Real.cos x + ρ ^ 2)

/-- (P) The Poisson-kernel form. -/
def betaP (A q δ θ : ℝ) : ℝ := A * numR q δ θ * poisson q (2 * θ + δ + Real.pi) / (1 - q ^ 2)

/-! ## The oscillator -/

theorem exp_pair (δ θ : ℝ) :
    Complex.exp (δ * I) * Complex.exp (θ * I) = Complex.exp (((θ + δ : ℝ) : ℂ) * I) := by
  rw [← Complex.exp_add]; push_cast; ring_nf

theorem exp_neg_cast (θ : ℝ) : Complex.exp (-(θ * I)) = Complex.exp (((-θ : ℝ) : ℂ) * I) := by
  push_cast; ring_nf

theorem hosc_re (q δ θ : ℝ) : (hosc q δ θ).re = numR q δ θ := by
  rw [hosc, mul_assoc, exp_pair, exp_neg_cast, Complex.add_re, Complex.exp_ofReal_mul_I_re,
    Complex.re_ofReal_mul, Complex.exp_ofReal_mul_I_re, Real.cos_neg, numR]

theorem hosc_im (q δ θ : ℝ) : (hosc q δ θ).im = -Real.sin θ + q * Real.sin (θ + δ) := by
  rw [hosc, mul_assoc, exp_pair, exp_neg_cast, Complex.add_im, Complex.exp_ofReal_mul_I_im,
    Complex.im_ofReal_mul, Complex.exp_ofReal_mul_I_im, Real.sin_neg]

/-- |h|² = D_q. -/
theorem hosc_normSq (q δ θ : ℝ) : (hosc q δ θ).re ^ 2 + (hosc q δ θ).im ^ 2 = Dq q δ θ := by
  rw [hosc_re, hosc_im, numR, Dq]
  have h2 : Real.cos (2 * θ + δ) = Real.cos θ * Real.cos (θ + δ) - Real.sin θ * Real.sin (θ + δ) := by
    rw [← Real.cos_add]; ring_nf
  rw [h2]
  linear_combination (1 : ℝ) * Real.cos_sq_add_sin_sq θ + q ^ 2 * Real.cos_sq_add_sin_sq (θ + δ)

theorem normSq_hosc (q δ θ : ℝ) : Complex.normSq (hosc q δ θ) = Dq q δ θ := by
  rw [Complex.normSq_apply, ← hosc_normSq]; ring

/-- D_q > 0 for |q| < 1. -/
theorem Dq_pos {q : ℝ} (hq : |q| < 1) (δ θ : ℝ) : 0 < Dq q δ θ := by
  have hc := Real.abs_cos_le_one (2 * θ + δ)
  have hqc : |q * Real.cos (2 * θ + δ)| < 1 := by
    rw [abs_mul]; nlinarith [abs_nonneg q, abs_nonneg (Real.cos (2 * θ + δ))]
  have h1 : 0 < 1 + q * Real.cos (2 * θ + δ) := by linarith [(abs_lt.mp hqc).1]
  have hs := Real.sin_sq_add_cos_sq (2 * θ + δ)
  have : Dq q δ θ = (1 + q * Real.cos (2 * θ + δ)) ^ 2 + q ^ 2 * Real.sin (2 * θ + δ) ^ 2 := by
    rw [Dq]; linear_combination (-(q ^ 2)) * hs
  rw [this]
  positivity

/-- h ≠ 0 for |q| < 1. -/
theorem hosc_ne_zero {q : ℝ} (hq : |q| < 1) (δ θ : ℝ) : hosc q δ θ ≠ 0 := by
  intro h
  have := normSq_hosc q δ θ
  rw [h, map_zero] at this
  linarith [Dq_pos hq δ θ]

/-! ## (H) = (R) -/

/-- (H) = (R). -/
theorem betaH_eq {q : ℝ} (A δ θ : ℝ) : betaH A q δ θ = betaR A q δ θ := by
  rw [betaH, betaR, Complex.inv_re, normSq_hosc, hosc_re, mul_div_assoc]

/-! ## (E) -/

theorem aux_E (q a φ : ℝ) :
    (1 + q) * Real.cos φ * Real.cos a + (1 - q) * Real.sin φ * Real.sin a
      = Real.cos (φ - a) + q * Real.cos (φ + a) := by
  rw [Real.cos_sub, Real.cos_add]; ring

/-- The numerator of (E) is the first harmonic of (R). -/
theorem numE_eq (q δ θ : ℝ) :
    (1 + q) * Real.cos (θ + δ / 2) * Real.cos (δ / 2) + (1 - q) * Real.sin (θ + δ / 2) * Real.sin (δ / 2)
      = numR q δ θ := by
  rw [aux_E, numR]
  have e1 : θ + δ / 2 - δ / 2 = θ := by ring
  have e2 : θ + δ / 2 + δ / 2 = θ + δ := by ring
  rw [e1, e2]

/-- The denominator of (E) is D_q. -/
theorem denE_eq (q δ θ : ℝ) :
    (1 + q) ^ 2 * Real.cos (θ + δ / 2) ^ 2 + (1 - q) ^ 2 * Real.sin (θ + δ / 2) ^ 2 = Dq q δ θ := by
  rw [Dq, show 2 * θ + δ = 2 * (θ + δ / 2) by ring, Real.cos_two_mul]
  linear_combination (1 - q) ^ 2 * Real.sin_sq_add_cos_sq (θ + δ / 2)

/-- (E), as a quotient, equals (R); no condition on q. -/
theorem betaE_eq (A q δ θ : ℝ) : betaE A q δ θ = betaR A q δ θ := by
  rw [betaE, betaR, numE_eq, denE_eq]

theorem shift_mul (q δ θ : ℝ) :
    Complex.exp (((δ / 2 : ℝ) : ℂ) * I) *
        (Complex.exp (-(((θ + δ / 2 : ℝ) : ℂ) * I)) + q * Complex.exp (((θ + δ / 2 : ℝ) : ℂ) * I))
      = hosc q δ θ := by
  have e1 : Complex.exp (((δ / 2 : ℝ) : ℂ) * I) * Complex.exp (-(((θ + δ / 2 : ℝ) : ℂ) * I))
      = Complex.exp (-(θ * I)) := by
    rw [← Complex.exp_add]; congr 1; push_cast; ring
  have e2 : Complex.exp (((δ / 2 : ℝ) : ℂ) * I) * Complex.exp (((θ + δ / 2 : ℝ) : ℂ) * I)
      = Complex.exp (δ * I) * Complex.exp (θ * I) := by
    rw [← Complex.exp_add, ← Complex.exp_add]; congr 1; push_cast; ring
  rw [hosc, mul_add, e1, mul_left_comm, e2]; ring

/-- (E), as A Re[e^{−iδ/2} G_q(φ)], equals (H); no condition on q. -/
theorem betaE'_eq (A q δ θ : ℝ) : betaE' A q δ θ = betaH A q δ θ := by
  have h : Complex.exp (-((δ / 2 : ℝ) * I)) * Gq q (θ + δ / 2) = (hosc q δ θ)⁻¹ := by
    rw [Gq, Complex.exp_neg, ← mul_inv, shift_mul]
  rw [betaE', betaH, h]

/-! ## (P) -/

theorem one_sub_sq_ne_zero {q : ℝ} (hq : |q| < 1) : 1 - q ^ 2 ≠ 0 := by
  have : q ^ 2 < 1 := by
    have := sq_abs q
    nlinarith [abs_nonneg q]
  linarith

/-- (P) equals (R). -/
theorem betaP_eq {q : ℝ} (hq : |q| < 1) (A δ θ : ℝ) : betaP A q δ θ = betaR A q δ θ := by
  have hD := (Dq_pos hq δ θ).ne'
  have h1 := one_sub_sq_ne_zero hq
  have hk : poisson q (2 * θ + δ + Real.pi) = (1 - q ^ 2) / Dq q δ θ := by
    rw [poisson, Dq, Real.cos_add_pi]; congr 1; ring
  rw [betaP, hk, betaR]
  field_simp

/-! ## (F) -/

/-- z = −q e^{i(2θ + δ)}, the ratio of the series. -/
def zF (q δ θ : ℝ) : ℂ := ((-q : ℝ) : ℂ) * Complex.exp (((2 * θ + δ : ℝ) : ℂ) * I)

theorem norm_zF (q δ θ : ℝ) : ‖zF q δ θ‖ = |q| := by
  rw [zF, norm_mul, Complex.norm_exp_ofReal_mul_I, mul_one, Complex.norm_real, Real.norm_eq_abs, abs_neg]

theorem hosc_eq_zF (q δ θ : ℝ) : hosc q δ θ = Complex.exp (-(θ * I)) * (1 - zF q δ θ) := by
  have e : Complex.exp (-(θ * I)) * Complex.exp (((2 * θ + δ : ℝ) : ℂ) * I)
      = Complex.exp (δ * I) * Complex.exp (θ * I) := by
    rw [← Complex.exp_add, ← Complex.exp_add]; congr 1; push_cast; ring
  have : Complex.exp (-(θ * I)) * (1 - zF q δ θ) = Complex.exp (-(θ * I)) +
      q * (Complex.exp (-(θ * I)) * Complex.exp (((2 * θ + δ : ℝ) : ℂ) * I)) := by
    rw [zF]; push_cast; ring
  rw [this, e, hosc]; ring

theorem inv_hosc (q δ θ : ℝ) : (hosc q δ θ)⁻¹ = Complex.exp (θ * I) * (1 - zF q δ θ)⁻¹ := by
  rw [hosc_eq_zF, mul_inv, ← Complex.exp_neg, neg_neg]

theorem term_re (A q δ θ : ℝ) (k : ℕ) :
    ((A : ℂ) * Complex.exp (θ * I) * zF q δ θ ^ k).re = termF A q δ θ k := by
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

/-- (F): the Fourier series sums to (R), for |q| < 1. -/
theorem hasSum_termF {q : ℝ} (hq : |q| < 1) (A δ θ : ℝ) : HasSum (termF A q δ θ) (betaR A q δ θ) := by
  have hn : ‖zF q δ θ‖ < 1 := by rw [norm_zF]; exact hq
  have hs := (hasSum_geometric_of_norm_lt_one hn).mul_left ((A : ℂ) * Complex.exp (θ * I))
  have hr := Complex.hasSum_re hs
  have e1 : (fun k : ℕ => ((A : ℂ) * Complex.exp (θ * I) * zF q δ θ ^ k).re) = termF A q δ θ :=
    funext (term_re A q δ θ)
  have e2 : ((A : ℂ) * Complex.exp (θ * I) * (1 - zF q δ θ)⁻¹).re = betaR A q δ θ := by
    rw [← betaH_eq, betaH, inv_hosc, mul_assoc, Complex.re_ofReal_mul]
  rw [e1, e2] at hr
  exact hr

/-! ## (ODE) -/

theorem hasDerivAt_numR (q δ θ : ℝ) :
    HasDerivAt (numR q δ) (-Real.sin θ - q * Real.sin (θ + δ)) θ := by
  have h : HasDerivAt (fun t => Real.cos t + q * Real.cos (t + δ))
      (-Real.sin θ + q * (-Real.sin (θ + δ) * 1)) θ :=
    (Real.hasDerivAt_cos θ).add ((((hasDerivAt_id' θ).add_const δ).cos).const_mul q)
  exact h.congr_deriv (by ring)

theorem hasDerivAt_numR' (q δ θ : ℝ) :
    HasDerivAt (fun t => -Real.sin t - q * Real.sin (t + δ)) (-Real.cos θ - q * Real.cos (θ + δ)) θ := by
  have h : HasDerivAt (fun t => -Real.sin t - q * Real.sin (t + δ))
      (-Real.cos θ - q * (Real.cos (θ + δ) * 1)) θ :=
    (Real.hasDerivAt_sin θ).neg.sub ((((hasDerivAt_id' θ).add_const δ).sin).const_mul q)
  exact h.congr_deriv (by ring)

/-- (ODE): (d²/dθ² + 1)[D_q β̃] = 0. -/
theorem ode {q : ℝ} (hq : |q| < 1) (A δ θ : ℝ) :
    deriv (deriv (fun t => Dq q δ t * betaR A q δ t)) θ + Dq q δ θ * betaR A q δ θ = 0 := by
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

/-! ## The oscillator's equations -/

/-- h′ = i (w e^{iθ} − e^{−iθ}). -/
def hp (q δ θ : ℝ) : ℂ := I * (q * Complex.exp (δ * I) * Complex.exp (θ * I) - Complex.exp (-(θ * I)))

theorem hasDerivAt_hosc (q δ θ : ℝ) : HasDerivAt (hosc q δ) (hp q δ θ) θ := by
  have hc : HasDerivAt (fun t : ℝ => (t : ℂ)) 1 θ := (hasDerivAt_id' θ).ofReal_comp
  have h1 := (hc.mul_const I).cexp
  have h2 := ((hc.mul_const I).neg).cexp
  have h : HasDerivAt (fun t : ℝ => Complex.exp (-((t : ℂ) * I)) + ((q : ℂ) * Complex.exp (δ * I)) * Complex.exp ((t : ℂ) * I))
      (Complex.exp (-((θ : ℂ) * I)) * (-(1 * I)) + ((q : ℂ) * Complex.exp (δ * I)) * (Complex.exp ((θ : ℂ) * I) * (1 * I))) θ :=
    h2.add (h1.const_mul _)
  exact h.congr_deriv (by rw [hp]; ring)

theorem hasDerivAt_hp (q δ θ : ℝ) : HasDerivAt (hp q δ) (-hosc q δ θ) θ := by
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

/-- h″ + h = 0. -/
theorem hosc_ode (q δ θ : ℝ) : deriv (deriv (hosc q δ)) θ + hosc q δ θ = 0 := by
  have h1 : deriv (hosc q δ) = hp q δ := funext fun t => (hasDerivAt_hosc q δ t).deriv
  rw [h1, (hasDerivAt_hp q δ θ).deriv]; ring

/-- g = 1/h solves g g″ = 2 g′² + g². -/
theorem g_ode {q : ℝ} (hq : |q| < 1) (δ θ : ℝ) :
    (hosc q δ θ)⁻¹ * deriv (deriv fun t => (hosc q δ t)⁻¹) θ
      = 2 * (deriv (fun t => (hosc q δ t)⁻¹) θ) ^ 2 + ((hosc q δ θ)⁻¹) ^ 2 := by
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

/-! ## Controls: each statement with one thing changed, proved false at a rational point -/

theorem half_abs_lt_one : |(1 / 2 : ℝ)| < 1 := by norm_num [abs_of_pos]

/-- Control of `betaH_eq`: with −q in the first harmonic (H) and (R) differ, at A = 1, q = 1/2, δ = 0, θ = 0
(2/3 against 2/9). -/
theorem control_sign_q :
    ¬ ∀ A q δ θ : ℝ, |q| < 1 →
      betaH A q δ θ = A * (Real.cos θ - q * Real.cos (θ + δ)) / Dq q δ θ := by
  intro h
  have h1 := h 1 (1 / 2) 0 0 half_abs_lt_one
  rw [betaH_eq, betaR, numR] at h1
  norm_num [Dq] at h1

/-- Control of `hasSum_termF`: the series does not sum to the (R) with −q, at the same point. -/
theorem control_F_value :
    ¬ ∀ A q δ θ : ℝ, |q| < 1 →
      HasSum (termF A q δ θ) (A * (Real.cos θ - q * Real.cos (θ + δ)) / Dq q δ θ) := by
  intro h
  have h1 := (h 1 (1 / 2) 0 0 half_abs_lt_one).unique (hasSum_termF half_abs_lt_one 1 0 0)
  rw [betaR, numR] at h1
  norm_num [Dq] at h1

/-- Control of `hasSum_termF`: with q^k for (−q)^k the terms sum to 2 at A = 1, q = 1/2, δ = 0, θ = 0, and (R) is
2/3. -/
theorem control_F_sign :
    ¬ ∀ A q δ θ : ℝ, |q| < 1 →
      HasSum (fun k : ℕ => A * q ^ k * Real.cos ((2 * k + 1) * θ + k * δ)) (betaR A q δ θ) := by
  intro h
  have h1 := h 1 (1 / 2) 0 0 half_abs_lt_one
  simp only [mul_zero, add_zero, Real.cos_zero, mul_one, one_mul] at h1
  have h2 := h1.unique hasSum_geometric_two
  norm_num [betaR, numR, Dq] at h2

/-- Control of `betaE_eq`: with (1 + q) for (1 − q) in the second term of the numerator the quotient is 6, not
2, at A = 1, q = 1/2, δ = π, θ = 0. -/
theorem control_E :
    ¬ ∀ A q δ θ : ℝ,
      A * ((1 + q) * Real.cos (θ + δ / 2) * Real.cos (δ / 2) +
          (1 + q) * Real.sin (θ + δ / 2) * Real.sin (δ / 2)) /
        ((1 + q) ^ 2 * Real.cos (θ + δ / 2) ^ 2 + (1 - q) ^ 2 * Real.sin (θ + δ / 2) ^ 2)
        = betaR A q δ θ := by
  intro h
  have h1 := h 1 (1 / 2) Real.pi 0
  norm_num [betaR, numR, Dq] at h1

/-- Control of `betaP_eq`: without the shift by π in the kernel's argument (P) is 6, not 2/3, at A = 1, q = 1/2,
δ = 0, θ = 0. -/
theorem control_P :
    ¬ ∀ A q δ θ : ℝ, |q| < 1 →
      A * numR q δ θ * poisson q (2 * θ + δ) / (1 - q ^ 2) = betaR A q δ θ := by
  intro h
  have h1 := h 1 (1 / 2) 0 0 half_abs_lt_one
  norm_num [betaR, numR, Dq, poisson] at h1

/-- Control of `Dq_pos`: |q| < 1 cannot be relaxed to |q| ≤ 1: D_1 = 0 at δ = 0, θ = π/2. -/
theorem control_Dq_pos : ¬ ∀ q : ℝ, |q| ≤ 1 → ∀ δ θ : ℝ, 0 < Dq q δ θ := by
  intro h
  have := h 1 (by norm_num) 0 (Real.pi / 2)
  norm_num [Dq] at this
  rw [show 2 * (Real.pi / 2) = Real.pi by ring, Real.cos_pi] at this
  norm_num at this

/-- Control of `ode`: with d²/dθ² − 1 in place of d²/dθ² + 1 it fails at A = 1, q = 0, δ = 0, θ = 0. -/
theorem control_ode :
    ¬ ∀ A q δ θ : ℝ, |q| < 1 →
      deriv (deriv (fun t => Dq q δ t * betaR A q δ t)) θ - Dq q δ θ * betaR A q δ θ = 0 := by
  intro h
  have h1 := h 1 0 0 0 (by norm_num)
  have h2 := ode (q := 0) (by norm_num) 1 0 0
  have h3 : Dq 0 0 0 * betaR 1 0 0 0 = 0 := by linarith
  norm_num [Dq, betaR, numR] at h3

/-- Control of `hosc_ode`: h″ − h = 0 is false, since h ≠ 0. -/
theorem control_hosc_ode : ¬ ∀ q δ θ : ℝ, deriv (deriv (hosc q δ)) θ - hosc q δ θ = 0 := by
  intro h
  have h1 := h 0 0 0
  have h2 := hosc_ode 0 0 0
  have h3 : hosc 0 0 0 = 0 := by linear_combination (h2 - h1) / 2
  exact hosc_ne_zero (by norm_num) 0 0 h3

/-- Control of `g_ode`: with −g² in place of +g² it would force g = 0. -/
theorem control_g_ode :
    ¬ ∀ q δ θ : ℝ, |q| < 1 →
      (hosc q δ θ)⁻¹ * deriv (deriv fun t => (hosc q δ t)⁻¹) θ
        = 2 * (deriv (fun t => (hosc q δ t)⁻¹) θ) ^ 2 - ((hosc q δ θ)⁻¹) ^ 2 := by
  intro h
  have h1 := h 0 0 0 (by norm_num)
  have h2 := g_ode (q := 0) (by norm_num) 0 0
  have h3 : ((hosc 0 0 0)⁻¹) ^ 2 = 0 := by linear_combination (h1 - h2) / 2
  have h4 := inv_ne_zero (hosc_ne_zero (q := 0) (by norm_num) 0 0)
  exact h4 (pow_eq_zero_iff (two_ne_zero) |>.mp h3)

end

end DSS.EEGProfile
