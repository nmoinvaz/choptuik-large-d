import DSS

/-!
#1135: 38 mutated statements under the proof scripts of the true ones in `DSS/LemmaB51Kappa.lean` (row 13 of
proof/FORMAL.md: Lemma B5.1 (3)–(4) and κ; the controls are not copied). This file must NOT compile. From `lean/`:

    lake env lean review/MustFail1135z.lean      -- exit 1, with 45 errors (a script can fail at several steps)

It shows that those proof scripts do not close a false goal. Each mutated statement is false at the point its
docstring names; D(c, r) is the open disc. Made by the scratch script `mkmustfail1135z.py`, which copies each true
theorem and changes only its statement.
-/

namespace DSS.LemmaB51

open Complex Filter Topology Set intervalIntegral MeasureTheory

noncomputable section


/-- 4 in place of 1: false at x = 2. -/
theorem wrong_sq_sub_one_ne {x : ℂ} (h1 : x ≠ 1) (h2 : x ≠ -1) : x ^ 2 - 4 ≠ 0 := by
  have : x ^ 2 - 1 = (x - 1) * (x + 1) := by ring
  rw [this]
  exact mul_ne_zero (sub_ne_zero.2 h1) (fun h => h2 (by linear_combination h))

/-- A + B in place of A − B: false at x = 2, where the left side is −4/3 and yfac 2 = −8/3. -/
theorem wrong_fast_y {x : ℂ} (h1 : x ≠ 1) (h2 : x ≠ -1) :
    x / (1 - x) * (1 + (1 - x) / (1 + x)) = yfac x := by
  have h1' : 1 - x ≠ 0 := sub_ne_zero.2 (Ne.symm h1)
  have h2' : 1 + x ≠ 0 := fun h => h2 (by linear_combination h)
  have h3 := sq_sub_one_ne h1 h2
  unfold yfac
  field_simp
  ring

/-- A − B in place of A + B: false at n = 1, x = 2, where the left side is −8/3 and sfac 1 2 = −4/3. -/
theorem wrong_fast_sigma (n : ℝ) {x : ℂ} (h1 : x ≠ 1) (h2 : x ≠ -1) :
    (Real.sqrt n : ℂ) * (x / (1 - x) * (1 - (1 - x) / (1 + x))) = sfac n x := by
  have h1' : 1 - x ≠ 0 := sub_ne_zero.2 (Ne.symm h1)
  have h2' : 1 + x ≠ 0 := fun h => h2 (by linear_combination h)
  have h3 := sq_sub_one_ne h1 h2
  unfold sfac
  field_simp
  ring

/-- 2 in place of −2: false at x = 2, m = 4, where yfac 2 = −8/3. -/
theorem wrong_yfac_eq {x m : ℂ} (hx : x ^ 2 = m) (hm : m ≠ 0) (hm1 : m ≠ 1) : yfac x = 2 * (1 - m⁻¹)⁻¹ := by
  have h1 : m - 1 ≠ 0 := sub_ne_zero.2 hm1
  have h2 : 1 - m⁻¹ ≠ 0 := by
    rw [sub_ne_zero]
    intro h
    exact hm1 (inv_eq_one.1 h.symm)
  unfold yfac
  rw [hx]
  field_simp

/-- The series from k = 1: false at x = 2, m = 4, where it sums to −2/3 and yfac 2 = −8/3. -/
theorem wrong_yfac_hasSum {x m : ℂ} (hx : x ^ 2 = m) (h : 1 < ‖m‖) :
    HasSum (fun k : ℕ => -2 * m⁻¹ ^ (k + 1)) (yfac x) := by
  have hm : m ≠ 0 := by
    rintro rfl
    norm_num at h
  have hm1 : m ≠ 1 := by
    rintro rfl
    norm_num at h
  have ht : ‖m⁻¹‖ < 1 := by
    rw [norm_inv]
    exact inv_lt_one_of_one_lt₀ h
  rw [yfac_eq hx hm hm1]
  exact (hasSum_geometric_of_norm_lt_one ht).mul_left (-2)

/-- |m|⁻³ in place of |m|⁻²: false at x = 2, m = 4, where the left side is 1/6 and the right 1/16. -/
theorem wrong_yfac_sub_le {x m : ℂ} (hx : x ^ 2 = m) (h : 2 ≤ ‖m‖) :
    ‖yfac x + 2 * (1 + m⁻¹)‖ ≤ 4 * ‖m⁻¹‖ ^ 3 := by
  have hm : m ≠ 0 := by
    rintro rfl
    norm_num at h
  have hm1 : m ≠ 1 := by
    rintro rfl
    norm_num at h
  set t := m⁻¹ with htdef
  have ht : ‖t‖ ≤ 1 / 2 := by
    rw [htdef, norm_inv]
    rw [inv_eq_one_div]
    exact one_div_le_one_div_of_le (by norm_num) h
  have h1t : 1 / 2 ≤ ‖1 - t‖ := by
    have := norm_sub_norm_le (1 : ℂ) t
    rw [norm_one] at this
    linarith
  have hne : 1 - t ≠ 0 := by
    intro h0
    rw [h0, norm_zero] at h1t
    norm_num at h1t
  have hmt : m * t = 1 := mul_inv_cancel₀ hm
  have e : yfac x + 2 * (1 + t) = -2 * t ^ 2 * (1 - t)⁻¹ := by
    rw [yfac_eq hx hm hm1, ← htdef]
    field_simp
    ring
  rw [e]
  have hpos : 0 < ‖1 - t‖ := by linarith
  have : ‖1 - t‖⁻¹ ≤ 2 := by
    rw [inv_le_comm₀ hpos (by norm_num)]
    linarith
  calc ‖-2 * t ^ 2 * (1 - t)⁻¹‖ = 2 * ‖t‖ ^ 2 * ‖1 - t‖⁻¹ := by
        rw [norm_mul, norm_mul, norm_neg, Complex.norm_two, norm_pow, norm_inv (1 - t)]
    _ ≤ 2 * ‖t‖ ^ 2 * 2 := by gcongr
    _ = 4 * ‖t‖ ^ 2 := by ring

/-- 3π in place of 2π: false at u = 1, v = 2πi, where log 1 = 0. -/
theorem wrong_log_eq_of_exp_eq {u v : ℂ} (h : exp v = u) (hb : |arg u - v.im| < 3 * Real.pi) : log u = v := by
  have hu : u ≠ 0 := h ▸ exp_ne_zero v
  obtain ⟨k, hk⟩ := exp_eq_exp_iff_exists_int.1 (show exp (log u) = exp v by rw [exp_log hu, h])
  have him : arg u - v.im = k * (2 * Real.pi) := by
    have := congrArg Complex.im hk
    rw [log_im] at this
    rw [this]
    simp
  rw [him, abs_mul, abs_of_pos (by positivity : (0 : ℝ) < 2 * Real.pi)] at hb
  have hk1 : |(k : ℝ)| < 1 := by nlinarith [Real.pi_pos]
  have hk0 : k = 0 := by
    obtain ⟨h1, h2⟩ := abs_lt.1 hk1
    have h1' : -1 < k := by exact_mod_cast h1
    have h2' : k < 1 := by exact_mod_cast h2
    omega
  rw [hk, hk0]
  simp

/-- Re ξ ≥ 0 in place of Re ξ > 0: false at ξ = 0. -/
theorem wrong_ne_zero_of_re_pos {ξ : ℂ} (hre : 0 ≤ ξ.re) : ξ ≠ 0 := by
  rintro rfl
  simp at hre

/-- Re ξ ≥ 0 in place of Re ξ > 0: false at ξ = −i, where log((−i)²) = iπ and 2 log(−i) = −iπ. -/
theorem wrong_log_sq {ξ : ℂ} (hre : 0 ≤ ξ.re) : log (ξ ^ 2) = 2 * log ξ := by
  have hξ := ne_zero_of_re_pos hre
  apply log_eq_of_exp_eq
  · rw [show (2 : ℂ) * log ξ = log ξ + log ξ by ring, exp_add, exp_log hξ]
    ring
  · have h1 := abs_lt.1 (abs_arg_lt_pi_div_two_iff.2 (Or.inl hre))
    have h2 := neg_pi_lt_arg (ξ ^ 2)
    have h3 := arg_le_pi (ξ ^ 2)
    have : (2 * log ξ).im = 2 * arg ξ := by simp [log_im]
    rw [this, abs_lt]
    constructor <;> linarith

/-- |ξ| in place of |ξ|²: false at n = 1, ξ = 2. -/
theorem wrong_norm_t {n : ℝ} (hn : 0 < n) (ξ : ℂ) : ‖((n : ℂ) * ξ ^ 2)⁻¹‖ = 1 / (n * ‖ξ‖) := by
  rw [norm_inv, norm_mul, norm_pow, Complex.norm_of_nonneg hn.le, one_div]

/-- ξ in place of ξ²: false at n = 1, ξ = 2. -/
theorem wrong_sqrt_mul_sq {n : ℝ} (hn : 0 < n) (ξ : ℂ) : ((Real.sqrt n : ℂ) * ξ) ^ 2 = n * ξ := by
  rw [mul_pow, ← ofReal_pow, Real.sq_sqrt hn.le]

/-- +isπ in place of −isπ: false at n = 100, s = 1, ξ = 1 + i, where the two sides differ by 2πi. -/
theorem wrong_log_one_sub_sq {n s : ℝ} (hn : 0 < n) (hs : s = 1 ∨ s = -1) {ξ : ℂ} (hre : 0 < ξ.re)
    (him : 0 < s * ξ.im) (h2 : 2 ≤ n * ‖ξ‖ ^ 2) :
    log (1 - ((Real.sqrt n : ℂ) * ξ) ^ 2) =
      Real.log n + 2 * log ξ + s * Real.pi * I + log (1 - ((n : ℂ) * ξ ^ 2)⁻¹) := by
  have hξ := ne_zero_of_re_pos hre
  have hm : (n : ℂ) * ξ ^ 2 ≠ 0 := mul_ne_zero (ofReal_ne_zero.2 hn.ne') (pow_ne_zero 2 hξ)
  have ht : ‖((n : ℂ) * ξ ^ 2)⁻¹‖ ≤ 1 / 2 := by
    rw [norm_t hn]
    exact one_div_le_one_div_of_le (by norm_num) h2
  have ht1 : 0 < (1 - ((n : ℂ) * ξ ^ 2)⁻¹).re := by
    rw [sub_re, one_re]
    have := re_le_norm ((n : ℂ) * ξ ^ 2)⁻¹
    linarith
  have h1t : 1 - ((n : ℂ) * ξ ^ 2)⁻¹ ≠ 0 := fun h => by rw [h, zero_re] at ht1; exact lt_irrefl 0 ht1
  have hsI : exp (s * Real.pi * I) = -1 := by
    rcases hs with rfl | rfl
    · rw [ofReal_one, one_mul]
      exact exp_pi_mul_I
    · rw [ofReal_neg, ofReal_one, neg_one_mul, neg_mul, exp_neg, exp_pi_mul_I]
      norm_num
  have hsq : (1 - (n : ℂ) * ξ ^ 2).im = -(n * (2 * ξ.re * ξ.im)) := by
    rw [sub_im, one_im, im_ofReal_mul, pow_two, mul_im]
    ring
  have hn' : (n : ℂ) ≠ 0 := ofReal_ne_zero.2 hn.ne'
  rw [sqrt_mul_sq hn]
  apply log_eq_of_exp_eq
  · rw [exp_add, exp_sub, exp_add, ← ofReal_exp, Real.exp_log hn, exp_log h1t, hsI,
      show (2 : ℂ) * log ξ = log ξ + log ξ by ring, exp_add, exp_log hξ]
    field_simp
    ring
  · have hR : (↑(Real.log n) + 2 * log ξ - ↑s * ↑Real.pi * I + log (1 - ((n : ℂ) * ξ ^ 2)⁻¹)).im =
        2 * arg ξ - s * Real.pi + arg (1 - ((n : ℂ) * ξ ^ 2)⁻¹) := by
      simp [log_im]
    rw [hR]
    have hA := abs_lt.1 (abs_arg_lt_pi_div_two_iff.2 (Or.inl ht1))
    have hX := abs_lt.1 (abs_arg_lt_pi_div_two_iff.2 (Or.inl hre))
    have hl := neg_pi_lt_arg (1 - (n : ℂ) * ξ ^ 2)
    have hu := arg_le_pi (1 - (n : ℂ) * ξ ^ 2)
    rw [abs_lt]
    rcases hs with rfl | rfl
    · have hi : 0 ≤ ξ.im := by linarith
      have h0 : 0 ≤ arg ξ := arg_nonneg_iff.2 hi
      have h1 : arg (1 - (n : ℂ) * ξ ^ 2) < 0 := by
        rw [arg_neg_iff, hsq]
        have : 0 < ξ.im := by linarith
        have := mul_pos (mul_pos two_pos hre) this
        nlinarith
      constructor <;> linarith
    · have hi : ξ.im < 0 := by linarith
      have h0 : arg ξ < 0 := arg_neg_iff.2 hi
      have h1 : 0 ≤ arg (1 - (n : ℂ) * ξ ^ 2) := by
        rw [arg_nonneg_iff, hsq]
        have := mul_neg_of_pos_of_neg (mul_pos two_pos hre) hi
        nlinarith
      constructor <;> linarith

/-- −isπω in place of +isπω: false at n = 100, s = 1, ξ = 1 + i, ω = 1, θ = 0. -/
theorem wrong_label_eq {n s : ℝ} (hn : 0 < n) (hs : s = 1 ∨ s = -1) {ξ : ℂ} (hre : 0 < ξ.re)
    (him : 0 < s * ξ.im) (h2 : 2 ≤ n * ‖ξ‖ ^ 2) (ω θ : ℂ) :
    θ - ω * log (1 - ((Real.sqrt n : ℂ) * ξ) ^ 2) =
      θ - 2 * ω * log ξ - ω * Real.log n - I * s * Real.pi * ω - ω * log (1 - ((n : ℂ) * ξ ^ 2)⁻¹) := by
  rw [log_one_sub_sq hn hs hre him h2]
  ring

/-- e^{isπa} in place of e^{−isπa}: false at n = 100, s = 1, ξ = 1 + i, a = 1/2, where the ratio of the two sides is
e^{iπ} = −1. -/
theorem wrong_gravity_eq {n s : ℝ} (hn : 0 < n) (hs : s = 1 ∨ s = -1) {ξ : ℂ} (hre : 0 < ξ.re)
    (him : 0 < s * ξ.im) (h2 : 2 ≤ n * ‖ξ‖ ^ 2) (a : ℂ) :
    exp (a * log (1 - ((Real.sqrt n : ℂ) * ξ) ^ 2)) =
      exp (s * (Real.pi * a * I)) * (n : ℂ) ^ a * (ξ ^ 2) ^ a * exp (a * log (1 - ((n : ℂ) * ξ ^ 2)⁻¹)) := by
  have hξ := ne_zero_of_re_pos hre
  rw [log_one_sub_sq hn hs hre him h2, cpow_def_of_ne_zero (ofReal_ne_zero.2 hn.ne'),
    cpow_def_of_ne_zero (pow_ne_zero 2 hξ), log_sq hre, ← ofReal_log hn.le, ← exp_add, ← exp_add, ← exp_add]
  congr 1
  ring

/-- Π with a plus sign: false at q = 1 + cos, Π = sin, p = cos, a = ω = 1, θ₀ = 0, x = 1/2, since sin ln(3/4) ≠ 0. -/
theorem wrong_gauge_integral {q Pi p : ℝ → ℝ} {a ω : ℝ} (hq : Continuous q) (hPi : ∀ y, HasDerivAt Pi (p y) y)
    (hqp : ∀ y, q y = a + ω * p y) (θ₀ : ℝ) {x : ℝ} (h0 : 0 ≤ x) (h1 : x < 1) :
    ∫ t in (0 : ℝ)..x, 2 * t * q (θ₀ + ω * Real.log (1 - t ^ 2)) / (1 - t ^ 2) =
      -(a * Real.log (1 - x ^ 2)) + (Pi (θ₀ + ω * Real.log (1 - x ^ 2)) - Pi θ₀) := by
  have hpos : ∀ t ∈ uIcc 0 x, 0 < 1 - t ^ 2 := by
    intro t ht
    rw [uIcc_of_le h0] at ht
    nlinarith [ht.1, ht.2]
  have hderiv : ∀ t ∈ uIcc 0 x, HasDerivAt
      (fun t => -(a * Real.log (1 - t ^ 2)) - Pi (θ₀ + ω * Real.log (1 - t ^ 2)))
      (2 * t * q (θ₀ + ω * Real.log (1 - t ^ 2)) / (1 - t ^ 2)) t := by
    intro t ht
    have hne := (hpos t ht).ne'
    have hg : HasDerivAt (fun t : ℝ => 1 - t ^ 2) (-(2 * t)) t := by
      simpa using ((hasDerivAt_id t).pow 2).const_sub 1
    have hL := hg.log hne
    have hP := (hPi (θ₀ + ω * Real.log (1 - t ^ 2))).comp t ((hL.const_mul ω).const_add θ₀)
    convert (hL.const_mul a).neg.sub hP using 1
    · rfl
    · rw [hqp]
      field_simp
      ring
  have hcont : ContinuousOn (fun t => 2 * t * q (θ₀ + ω * Real.log (1 - t ^ 2)) / (1 - t ^ 2)) (uIcc 0 x) := by
    intro t ht
    have hne := (hpos t ht).ne'
    apply ContinuousAt.continuousWithinAt
    refine ContinuousAt.div (ContinuousAt.mul (by fun_prop) ?_) (by fun_prop) hne
    exact hq.continuousAt.comp
      (continuousAt_const.add (continuousAt_const.mul ((by fun_prop : ContinuousAt (fun t : ℝ => 1 - t ^ 2) t).log hne)))
  rw [integral_eq_sub_of_hasDerivAt hderiv hcont.intervalIntegrable]
  simp
  ring

/-- e^{Π(θ₀)} in place of e^{−Π(θ₀)}: false at q = 1 + cos, Π = sin, p = cos, a = ω = 1, θ₀ = π/2, x = 1/2, where the
ratio of the two sides is e². -/
theorem wrong_gauge_exp {q Pi p : ℝ → ℝ} {a ω : ℝ} (hq : Continuous q) (hPi : ∀ y, HasDerivAt Pi (p y) y)
    (hqp : ∀ y, q y = a + ω * p y) (θ₀ : ℝ) {x : ℝ} (h0 : 0 ≤ x) (h1 : x < 1) :
    Real.exp (-∫ t in (0 : ℝ)..x, 2 * t * q (θ₀ + ω * Real.log (1 - t ^ 2)) / (1 - t ^ 2)) =
      Real.exp (a * Real.log (1 - x ^ 2)) * Real.exp (Pi (θ₀ + ω * Real.log (1 - x ^ 2))) * Real.exp (Pi θ₀) := by
  rw [gauge_integral hq hPi hqp θ₀ h0 h1, ← Real.exp_add, ← Real.exp_sub]
  congr 1
  ring

/-- x/(1 + x) in place of x/(1 − x): false at q = 1 + cos, Π = sin, p = cos, a = ω = 1, μ = θ = 0, x = 1/2. -/
theorem wrong_amp_split {q Pi p : ℝ → ℝ} {a ω : ℝ} (hq : Continuous q) (hPi : ∀ y, HasDerivAt Pi (p y) y)
    (hqp : ∀ y, q y = a + ω * p y) (μ θ : ℝ) {x : ℝ} (h0 : 0 < x) (h1 : x < 1) :
    Amp q Pi μ ω θ x = exp (I * μ * (θ - ω * log (1 - (x : ℂ) ^ 2))) * exp (a * log (1 - (x : ℂ) ^ 2)) *
      exp ((Pi θ : ℝ) : ℂ) * ((x : ℂ) / (1 + x)) := by
  have hx2 : 0 < 1 - x ^ 2 := by nlinarith
  have hth : th0 ω θ x + ω * Real.log (1 - x ^ 2) = θ := by unfold th0; ring
  have hlog : log (1 - (x : ℂ) ^ 2) = (Real.log (1 - x ^ 2) : ℂ) := by
    rw [ofReal_log hx2.le]
    push_cast
    rfl
  unfold Amp
  rw [gauge_exp hq hPi hqp (th0 ω θ x) h0.le h1, hth, hlog]
  unfold th0
  push_cast
  field_simp

/-- a + 1 in place of a: false at n = 1, q = 1 + cos, Π = sin, p = cos, a = ω = 1, μ = θ = 0, x = 1/2, where the ratio
of the two sides is 1 − x² = 3/4. -/
theorem wrong_Yout_eq {q Pi p : ℝ → ℝ} {a ω : ℝ} (hq : Continuous q) (hPi : ∀ y, HasDerivAt Pi (p y) y)
    (hqp : ∀ y, q y = a + ω * p y) (n μ θ : ℝ) {x : ℝ} (h0 : 0 < x) (h1 : x < 1) :
    Yout n q Pi μ ω θ x = Gy n (a + 1) μ ω θ (Pi θ) x := by
  have hx1 : (x : ℂ) ≠ 1 := fun h => by rw [← ofReal_one, ofReal_inj] at h; linarith
  have hx2 : (x : ℂ) ≠ -1 := fun h => by rw [← ofReal_one, ← ofReal_neg, ofReal_inj] at h; linarith
  unfold Yout Gy
  rw [amp_split hq hPi hqp μ θ h0 h1, Phi_real h0 h1, ← fast_y hx1 hx2]
  push_cast
  ring

/-- a + 1 in place of a: false at n = 1, q = 1 + cos, Π = sin, p = cos, a = ω = 1, μ = θ = 0, x = 1/2. -/
theorem wrong_Sout_eq {q Pi p : ℝ → ℝ} {a ω : ℝ} (hq : Continuous q) (hPi : ∀ y, HasDerivAt Pi (p y) y)
    (hqp : ∀ y, q y = a + ω * p y) (n μ θ : ℝ) {x : ℝ} (h0 : 0 < x) (h1 : x < 1) :
    Sout n q Pi μ ω θ x = Gs n (a + 1) μ ω θ (Pi θ) x := by
  have hx1 : (x : ℂ) ≠ 1 := fun h => by rw [← ofReal_one, ofReal_inj] at h; linarith
  have hx2 : (x : ℂ) ≠ -1 := fun h => by rw [← ofReal_one, ← ofReal_neg, ofReal_inj] at h; linarith
  unfold Sout Gs
  rw [amp_split hq hPi hqp μ θ h0 h1, Phi_real h0 h1, ← fast_sigma n hx1 hx2]
  push_cast
  ring

/-- z² + 1 in place of z² − 1: false at z = i ∈ V. -/
theorem wrong_sq_ne_one_of_mem_V {z : ℂ} (hz : z ∈ V) : z ^ 2 + 1 ≠ 0 := by
  intro h
  apply slitPlane_ne_zero hz.2
  linear_combination -h

/-- ℂ in place of V: false at n = 0, a = μ = ω = θ = P = 0, where Gy = yfac has a pole at x = 1. -/
theorem wrong_Gy_differentiableOn (n : ℝ) (a μ ω θ P : ℂ) : DifferentiableOn ℂ (Gy n a μ ω θ P) univ := by
  intro z hz
  apply DifferentiableAt.differentiableWithinAt
  have hL : DifferentiableAt ℂ (fun t : ℂ => log (1 - t ^ 2)) z :=
    (by fun_prop : DifferentiableAt ℂ (fun t : ℂ => 1 - t ^ 2) z).clog hz.2
  have hP : DifferentiableAt ℂ Phi z := Phi_differentiableOn.differentiableAt (isOpen_V.mem_nhds hz)
  have hy : DifferentiableAt ℂ yfac z :=
    (by fun_prop : DifferentiableAt ℂ (fun t : ℂ => -2 * t ^ 2) z).div (by fun_prop) (sq_ne_one_of_mem_V hz)
  exact ((((hP.const_mul (n : ℂ)).neg.cexp.mul hy).mul
    (((hL.const_mul ω).const_sub θ).const_mul (I * μ)).cexp).mul (hL.const_mul a).cexp).mul_const _

/-- ℂ in place of V: false at n = 1, a = μ = ω = θ = P = 0, where Gs x = 2(1 − x²)^{−1/2} on 0 < x < 1, unbounded near x
= 1. -/
theorem wrong_Gs_differentiableOn (n : ℝ) (a μ ω θ P : ℂ) : DifferentiableOn ℂ (Gs n a μ ω θ P) univ := by
  intro z hz
  apply DifferentiableAt.differentiableWithinAt
  have hL : DifferentiableAt ℂ (fun t : ℂ => log (1 - t ^ 2)) z :=
    (by fun_prop : DifferentiableAt ℂ (fun t : ℂ => 1 - t ^ 2) z).clog hz.2
  have hP : DifferentiableAt ℂ Phi z := Phi_differentiableOn.differentiableAt (isOpen_V.mem_nhds hz)
  have hy : DifferentiableAt ℂ (sfac n) z :=
    (by fun_prop : DifferentiableAt ℂ (fun t : ℂ => -2 * (Real.sqrt n : ℂ) * t) z).div (by fun_prop)
      (sq_ne_one_of_mem_V hz)
  exact ((((hP.const_mul (n : ℂ)).neg.cexp.mul hy).mul
    (((hL.const_mul ω).const_sub θ).const_mul (I * μ)).cexp).mul (hL.const_mul a).cexp).mul_const _

/-- U not connected: false at U = D(0, 1) ∪ D(5i, 1), f = 0 and g = 0 on D(0, 1), 1 on D(5i, 1). -/
theorem wrong_eqOn_of_real {U : Set ℂ} (hU : IsOpen U) (hc : True) {f g : ℂ → ℂ}
    (hf : DifferentiableOn ℂ f U) (hg : DifferentiableOn ℂ g U) {x₀ : ℝ} (hx₀ : (x₀ : ℂ) ∈ U)
    (h : ∀ x : ℝ, (x : ℂ) ∈ U → f x = g x) : EqOn f g U := by
  have hev : ∀ᶠ x : ℝ in 𝓝 x₀, (x : ℂ) ∈ U :=
    continuous_ofReal.continuousAt.preimage_mem_nhds (hU.mem_nhds hx₀)
  have h1 : ∃ᶠ x : ℝ in 𝓝[≠] x₀, f x = g x := by
    refine Eventually.frequently ?_
    filter_upwards [nhdsWithin_le_nhds hev] with x hx
    exact h x hx
  have ht : Tendsto (fun x : ℝ => (x : ℂ)) (𝓝[≠] x₀) (𝓝[≠] (x₀ : ℂ)) := by
    refine tendsto_nhdsWithin_of_tendsto_nhds_of_eventually_within _
      (continuous_ofReal.continuousAt.tendsto.mono_left nhdsWithin_le_nhds) ?_
    filter_upwards [self_mem_nhdsWithin] with x hx
    exact fun h => hx (ofReal_injective h)
  exact (hf.analyticOnNhd hU).eqOn_of_preconnected_of_frequently_eq (hg.analyticOnNhd hU) hc hx₀
    (ht.frequently h1)

/-- a + 1 in place of a: false at n = 1, q = 1 + cos, Π = sin, p = cos, a = ω = 1, μ = θ = 0, U = D(1/2, 1/4), g = Gy 1
1 0 1 0 0, at x = 1/2. -/
theorem wrong_continuation_Gy {q Pi p : ℝ → ℝ} {a ω : ℝ} (hq : Continuous q) (hPi : ∀ y, HasDerivAt Pi (p y) y)
    (hqp : ∀ y, q y = a + ω * p y) (n μ θ : ℝ) {U : Set ℂ} (hU : IsOpen U) (hc : IsPreconnected U)
    (hUV : U ⊆ V) {g : ℂ → ℂ} (hg : DifferentiableOn ℂ g U) {x₀ : ℝ} (hx₀ : (x₀ : ℂ) ∈ U)
    (hreal : ∀ x : ℝ, (x : ℂ) ∈ U → g x = Yout n q Pi μ ω θ x) :
    EqOn g (Gy n (a + 1) μ ω θ (Pi θ)) U := by
  refine eqOn_of_real hU hc hg ((Gy_differentiableOn _ _ _ _ _ _).mono hUV) hx₀ fun x hx => ?_
  obtain ⟨h0, h1⟩ := V_real (hUV hx) (ofReal_im x)
  rw [ofReal_re] at h0 h1
  rw [hreal x hx, Yout_eq hq hPi hqp n μ θ h0 h1]

/-- a + 1 in place of a: false at n = 1, q = 1 + cos, Π = sin, p = cos, a = ω = 1, μ = θ = 0, U = D(1/2, 1/4), g = Gs 1
1 0 1 0 0, at x = 1/2. -/
theorem wrong_continuation_Gs {q Pi p : ℝ → ℝ} {a ω : ℝ} (hq : Continuous q) (hPi : ∀ y, HasDerivAt Pi (p y) y)
    (hqp : ∀ y, q y = a + ω * p y) (n μ θ : ℝ) {U : Set ℂ} (hU : IsOpen U) (hc : IsPreconnected U)
    (hUV : U ⊆ V) {g : ℂ → ℂ} (hg : DifferentiableOn ℂ g U) {x₀ : ℝ} (hx₀ : (x₀ : ℂ) ∈ U)
    (hreal : ∀ x : ℝ, (x : ℂ) ∈ U → g x = Sout n q Pi μ ω θ x) :
    EqOn g (Gs n (a + 1) μ ω θ (Pi θ)) U := by
  refine eqOn_of_real hU hc hg ((Gs_differentiableOn _ _ _ _ _ _).mono hUV) hx₀ fun x hx => ?_
  obtain ⟨h0, h1⟩ := V_real (hUV hx) (ofReal_im x)
  rw [ofReal_re] at h0 h1
  rw [hreal x hx, Sout_eq hq hPi hqp n μ θ h0 h1]

/-- −sπ/2 in place of +sπ/2: false at s = 1, x = 2 + i. -/
theorem wrong_Phi_sign {s : ℝ} (hs : s = 1 ∨ s = -1) {x : ℂ} (hre : 0 < x.re) (him : 0 < s * x.im) :
    Phi x = wC x - s * (Real.pi / 2) * I := by
  rcases hs with rfl | rfl
  · rw [Phi_upper ⟨hre, by linarith⟩]
    push_cast
    ring
  · rw [Phi_lower ⟨hre, by linarith⟩]
    push_cast
    ring

/-- κ of the other side: false at n = 100, s = 1, ξ = 1 + i, a = 0, μ = ω = 1, θ = P = 0, where κ^{−1}/κ^{1} = e^{2π}
and the bound is below 0.03. -/
theorem wrong_kappa_core {n s : ℝ} (hn : 0 < n) (hs : s = 1 ∨ s = -1) {ξ : ℂ} (hre : 0 < ξ.re)
    (him : 0 < s * ξ.im) (h2 : 2 ≤ n * ‖ξ‖ ^ 2) (h4 : 1 ≤ n * ‖ξ‖ ^ 4) (a μ ω θ P : ℂ)
    (hc : 3 * ‖a - 1 - I * μ * ω‖ ≤ 2 * n * ‖ξ‖ ^ 2) :
    ∃ r : ℂ, Gy n a μ ω θ P ((Real.sqrt n : ℂ) * ξ) = Yin a μ ω θ P ξ * kappa (-s) n a μ ω * (1 + r) ∧
      ‖r‖ ≤ 1 / (n * ‖ξ‖ ^ 4) + 3 * ‖a - 1 - I * μ * ω‖ / (n * ‖ξ‖ ^ 2) * (1 + 1 / (n * ‖ξ‖ ^ 4)) := by
  have hξ := ne_zero_of_re_pos hre
  have hsq : 0 < Real.sqrt n := Real.sqrt_pos.2 hn
  set x : ℂ := (Real.sqrt n : ℂ) * ξ with hxdef
  set t : ℂ := ((n : ℂ) * ξ ^ 2)⁻¹ with htdef
  have hx2 : x ^ 2 = n * ξ ^ 2 := sqrt_mul_sq hn ξ
  have hm : (n : ℂ) * ξ ^ 2 ≠ 0 := mul_ne_zero (ofReal_ne_zero.2 hn.ne') (pow_ne_zero 2 hξ)
  have hN2 : 0 < n * ‖ξ‖ ^ 2 := by linarith
  have hN4 : 0 < n * ‖ξ‖ ^ 4 := by linarith
  have htn : ‖t‖ = 1 / (n * ‖ξ‖ ^ 2) := norm_t hn ξ
  have ht : ‖t‖ ≤ 1 / 2 := by
    rw [htn]
    exact one_div_le_one_div_of_le (by norm_num) h2
  have hm1 : (n : ℂ) * ξ ^ 2 ≠ 1 := by
    intro h
    rw [htdef, h, inv_one, norm_one] at ht
    norm_num at ht
  have h1t : 1 - t ≠ 0 := by
    intro h
    have := norm_sub_norm_le (1 : ℂ) t
    rw [h, norm_zero, norm_one] at this
    linarith
  -- e^{−nΦ} = e^{−isnπ/2} e^{−1/(2z)} (1 + r₁)
  have hxre : 0 < x.re := by
    rw [hxdef, re_ofReal_mul]
    positivity
  have hxim : 0 < s * x.im := by
    rw [hxdef, im_ofReal_mul]
    nlinarith
  obtain ⟨r₁, hr₁, hr₁b⟩ := exp_nw (n := (n : ℂ)) (u := ξ ^ 2)
    (by rw [norm_mul, Complex.norm_of_nonneg hn.le, norm_pow]; exact h2)
    (by rw [Complex.norm_of_nonneg hn.le, norm_pow]; nlinarith)
  rw [Complex.norm_of_nonneg hn.le, norm_pow, ← pow_mul] at hr₁b
  have hE : exp (-(n * Phi x)) = exp (-(s * (n * Real.pi / 2 * I))) * (exp (-(1 / (2 * ξ ^ 2))) * (1 + r₁)) := by
    rw [Phi_sign hs hxre hxim, ← hr₁, ← nw_of_sq hx2, ← exp_add]
    congr 1
    ring
  have hY : yfac x = -2 * exp (-log (1 - t)) := by
    rw [exp_neg, exp_log h1t, yfac_eq hx2 hm hm1]
  have hL : log (1 - x ^ 2) = Real.log n + 2 * log ξ - s * Real.pi * I + log (1 - t) :=
    log_one_sub_sq hn hs hre him h2
  have hz : (ξ ^ 2) ^ a = exp (2 * log ξ * a) := by
    rw [cpow_def_of_ne_zero (pow_ne_zero 2 hξ), log_sq hre]
  have hnp : (n : ℂ) ^ (a - I * μ * ω) = exp (Real.log n * (a - I * μ * ω)) := by
    rw [cpow_def_of_ne_zero (ofReal_ne_zero.2 hn.ne'), ← ofReal_log hn.le]
  -- the remaining factor (1 − t)^c, c = a − 1 − iμω
  have hlt : ‖log (1 - t)‖ ≤ 3 / 2 * ‖t‖ := by
    have := norm_log_one_add_half_le_self (z := -t) (by rw [norm_neg]; exact ht)
    rwa [← sub_eq_add_neg, norm_neg] at this
  have hcl : ‖(a - 1 - I * μ * ω) * log (1 - t)‖ ≤ 1 := by
    rw [norm_mul]
    calc ‖a - 1 - I * μ * ω‖ * ‖log (1 - t)‖ ≤ ‖a - 1 - I * μ * ω‖ * (3 / 2 * ‖t‖) := by gcongr
      _ = 3 * ‖a - 1 - I * μ * ω‖ / (2 * (n * ‖ξ‖ ^ 2)) := by rw [htn]; ring
      _ ≤ 1 := by
        rw [div_le_one (by positivity)]
        linarith
  have hr₂ : ‖exp ((a - 1 - I * μ * ω) * log (1 - t)) - 1‖ ≤ 3 * ‖a - 1 - I * μ * ω‖ * ‖t‖ := by
    refine (norm_exp_sub_one_le hcl).trans ?_
    rw [norm_mul]
    nlinarith [norm_nonneg (a - 1 - I * μ * ω)]
  refine ⟨(1 + r₁) * exp ((a - 1 - I * μ * ω) * log (1 - t)) - 1, ?_, ?_⟩
  · rw [add_sub_cancel]
    unfold Gy Yin kappa
    rw [hE, hY, hL, hz, hnp]
    have key : -(s * (n * Real.pi / 2 * I)) + -(1 / (2 * ξ ^ 2)) + -log (1 - t) +
        I * μ * (θ - ω * (Real.log n + 2 * log ξ - s * Real.pi * I + log (1 - t))) +
        a * (Real.log n + 2 * log ξ - s * Real.pi * I + log (1 - t)) + P =
        -(1 / (2 * ξ ^ 2)) + 2 * log ξ * a + P + I * μ * (θ - 2 * ω * log ξ) + -(s * (n * Real.pi / 2 * I)) +
        -(s * (Real.pi * a * I)) + Real.log n * (a - I * μ * ω) + -(s * (Real.pi * μ * ω)) +
        (a - 1 - I * μ * ω) * log (1 - t) := by
      linear_combination (s * Real.pi * μ * ω) * I_sq
    calc _ = -2 * (1 + r₁) * exp (-(s * (n * Real.pi / 2 * I)) + -(1 / (2 * ξ ^ 2)) + -log (1 - t) +
        I * μ * (θ - ω * (Real.log n + 2 * log ξ - s * Real.pi * I + log (1 - t))) +
        a * (Real.log n + 2 * log ξ - s * Real.pi * I + log (1 - t)) + P) := by
          simp only [exp_add]
          ring
      _ = _ := by
          rw [key]
          simp only [exp_add]
          ring
  · have hr₁' : ‖r₁‖ ≤ 1 / (n * ‖ξ‖ ^ 4) := hr₁b
    calc ‖(1 + r₁) * exp ((a - 1 - I * μ * ω) * log (1 - t)) - 1‖
        = ‖r₁ + (exp ((a - 1 - I * μ * ω) * log (1 - t)) - 1) * (1 + r₁)‖ := by congr 1; ring
      _ ≤ ‖r₁‖ + ‖exp ((a - 1 - I * μ * ω) * log (1 - t)) - 1‖ * (1 + ‖r₁‖) := by
          refine (norm_add_le _ _).trans ?_
          rw [norm_mul]
          gcongr
          exact (norm_add_le _ _).trans (by rw [norm_one])
      _ ≤ 1 / (n * ‖ξ‖ ^ 4) + 3 * ‖a - 1 - I * μ * ω‖ * ‖t‖ * (1 + 1 / (n * ‖ξ‖ ^ 4)) := by gcongr
      _ = _ := by rw [htn]; ring

/-- z^{1/2} in place of z^{−1/2}: false at n = 1, ξ = 2, where sfac 1 2 = −4/3 and 2 yfac 2 = −16/3. -/
theorem wrong_sfac_eq {n : ℝ} (hn : 0 < n) {ξ : ℂ} (hre : 0 < ξ.re) (h1 : (n : ℂ) * ξ ^ 2 ≠ 1) :
    sfac n ((Real.sqrt n : ℂ) * ξ) = (ξ ^ 2) ^ ((1 / 2) : ℂ) * yfac ((Real.sqrt n : ℂ) * ξ) := by
  have hξ := ne_zero_of_re_pos hre
  have hp : (ξ ^ 2) ^ (-(1 / 2) : ℂ) = ξ⁻¹ := by
    rw [cpow_def_of_ne_zero (pow_ne_zero 2 hξ), log_sq hre, show 2 * log ξ * (-(1 / 2)) = -log ξ by ring,
      exp_neg, exp_log hξ]
  have hs2 : (Real.sqrt n : ℂ) * Real.sqrt n = n := by rw [← ofReal_mul, Real.mul_self_sqrt hn.le]
  have hd : (n : ℂ) * ξ ^ 2 - 1 ≠ 0 := sub_ne_zero.2 h1
  unfold sfac yfac
  rw [hp, sqrt_mul_sq hn, show -2 * (Real.sqrt n : ℂ) * (Real.sqrt n * ξ) = -2 * (Real.sqrt n * Real.sqrt n) * ξ by
    ring, hs2]
  field_simp

/-- z^{1/2} in place of z^{−1/2}: false at n = 100, s = 1, ξ = 1 + i, a = 0, μ = ω = 1, θ = P = 0, where the ratio of
the two is z = 2i. -/
theorem wrong_kappa_sigma {n s : ℝ} (hn : 0 < n) (hs : s = 1 ∨ s = -1) {ξ : ℂ} (hre : 0 < ξ.re)
    (him : 0 < s * ξ.im) (h2 : 2 ≤ n * ‖ξ‖ ^ 2) (h4 : 1 ≤ n * ‖ξ‖ ^ 4) (a μ ω θ P : ℂ)
    (hc : 3 * ‖a - 1 - I * μ * ω‖ ≤ 2 * n * ‖ξ‖ ^ 2) :
    ∃ r : ℂ, Gs n a μ ω θ P ((Real.sqrt n : ℂ) * ξ) =
        Yin a μ ω θ P ξ * kappa s n a μ ω * (ξ ^ 2) ^ ((1 / 2) : ℂ) * (1 + r) ∧
      ‖r‖ ≤ 1 / (n * ‖ξ‖ ^ 4) + 3 * ‖a - 1 - I * μ * ω‖ / (n * ‖ξ‖ ^ 2) * (1 + 1 / (n * ‖ξ‖ ^ 4)) := by
  obtain ⟨r, hr, hb⟩ := kappa_core hn hs hre him h2 h4 a μ ω θ P hc
  have h1 : (n : ℂ) * ξ ^ 2 ≠ 1 := by
    intro h
    have := congrArg norm h
    rw [norm_mul, Complex.norm_of_nonneg hn.le, norm_pow, norm_one] at this
    linarith
  refine ⟨r, ?_, hb⟩
  have : Gs n a μ ω θ P ((Real.sqrt n : ℂ) * ξ) =
      (ξ ^ 2) ^ (-(1 / 2) : ℂ) * Gy n a μ ω θ P ((Real.sqrt n : ℂ) * ξ) := by
    unfold Gs Gy
    rw [sfac_eq hn hre h1]
    ring
  rw [this, hr]
  ring

/-- 5|c| in place of 6|c|: false at n = 1, ξ = 1, C = 1, where the left side is 7. -/
theorem wrong_kappa_small {n : ℝ} {ξ : ℂ} (h4 : 1 ≤ n * ‖ξ‖ ^ 4) (h1 : ‖ξ‖ ≤ 1) (C : ℝ) (hC : 0 ≤ C) :
    1 / (n * ‖ξ‖ ^ 4) + 3 * C / (n * ‖ξ‖ ^ 2) * (1 + 1 / (n * ‖ξ‖ ^ 4)) ≤ (1 + 5 * C) / (n * (‖ξ‖ ^ 2) ^ 2) := by
  have hN4 : 0 < n * ‖ξ‖ ^ 4 := by linarith
  have h42 : ‖ξ‖ ^ 4 ≤ ‖ξ‖ ^ 2 := pow_le_pow_of_le_one (norm_nonneg ξ) h1 (by norm_num)
  have hn : 0 < n := by
    by_contra h
    push Not at h
    nlinarith [pow_nonneg (norm_nonneg ξ) 4]
  have hN24 : n * ‖ξ‖ ^ 4 ≤ n * ‖ξ‖ ^ 2 := by gcongr
  have e1 : 1 / (n * ‖ξ‖ ^ 4) ≤ 1 := by rw [div_le_one hN4]; exact h4
  have e2 : 3 * C / (n * ‖ξ‖ ^ 2) ≤ 3 * C / (n * ‖ξ‖ ^ 4) :=
    div_le_div_of_nonneg_left (by positivity) hN4 hN24
  have e3 : 0 ≤ 3 * C / (n * ‖ξ‖ ^ 2) := by positivity
  rw [show (‖ξ‖ ^ 2) ^ 2 = ‖ξ‖ ^ 4 by ring]
  calc 1 / (n * ‖ξ‖ ^ 4) + 3 * C / (n * ‖ξ‖ ^ 2) * (1 + 1 / (n * ‖ξ‖ ^ 4))
      ≤ 1 / (n * ‖ξ‖ ^ 4) + 3 * C / (n * ‖ξ‖ ^ 4) * (1 + 1) := by gcongr
    _ = (1 + 6 * C) / (n * ‖ξ‖ ^ 4) := by ring

/-- −2 in place of 0: false at s = 1, n = 4, a = μ = ω = 0, where κ = −2 e^{−2πi} = −2. -/
theorem wrong_kappa_ne_zero (s : ℝ) {n : ℝ} (hn : 0 < n) (a μ ω : ℂ) : kappa s n a μ ω ≠ -2 := by
  have : (n : ℂ) ^ (a - I * μ * ω) ≠ 0 := by
    rw [cpow_def_of_ne_zero (ofReal_ne_zero.2 hn.ne')]
    exact exp_ne_zero _
  exact mul_ne_zero (mul_ne_zero (mul_ne_zero (mul_ne_zero (by norm_num) (exp_ne_zero _)) (exp_ne_zero _)) this)
    (exp_ne_zero _)

/-- ξ ≠ 1 in place of ξ ≠ 0: false at ξ = 0, a = 1, where (ξ²)^a = 0. -/
theorem wrong_Yin_ne_zero (a μ ω θ P : ℂ) {ξ : ℂ} (hξ : ξ ≠ 1) : Yin a μ ω θ P ξ ≠ 0 := by
  have : (ξ ^ 2) ^ a ≠ 0 := by
    rw [cpow_def_of_ne_zero (pow_ne_zero 2 hξ)]
    exact exp_ne_zero _
  exact mul_ne_zero (mul_ne_zero (mul_ne_zero (exp_ne_zero _) this) (exp_ne_zero _)) (exp_ne_zero _)

/-- κ of the other side: false at n = 100, s = 1, ξ = 1 + i, q = 1 + cos, Π = sin, p = cos, a = ω = 1, μ = 1, θ = 0, U =
V, g = Gy, where κ^{−1}/κ^{1} = e^{2π}. -/
theorem wrong_lemmaB51_34 {q Pi p : ℝ → ℝ} {a ω : ℝ} (hq : Continuous q) (hPi : ∀ y, HasDerivAt Pi (p y) y)
    (hqp : ∀ y, q y = a + ω * p y) (μ θ : ℝ) {n s : ℝ} (hn : 0 < n) (hs : s = 1 ∨ s = -1) {ξ : ℂ}
    (hre : 0 < ξ.re) (him : 0 < s * ξ.im) (h2 : 2 ≤ n * ‖ξ‖ ^ 2) (h4 : 1 ≤ n * ‖ξ‖ ^ 4)
    (hc : 3 * ‖(a : ℂ) - 1 - I * μ * ω‖ ≤ 2 * n * ‖ξ‖ ^ 2) {U : Set ℂ} (hU : IsOpen U) (hcU : IsPreconnected U)
    (hUV : U ⊆ V) {g : ℂ → ℂ} (hg : DifferentiableOn ℂ g U) {x₀ : ℝ} (hx₀ : (x₀ : ℂ) ∈ U)
    (hreal : ∀ x : ℝ, (x : ℂ) ∈ U → g x = Yout n q Pi μ ω θ x) (hξU : (Real.sqrt n : ℂ) * ξ ∈ U) :
    ∃ r : ℂ, g ((Real.sqrt n : ℂ) * ξ) = Yin a μ ω θ (Pi θ) ξ * kappa (-s) n a μ ω * (1 + r) ∧
      ‖r‖ ≤ 1 / (n * ‖ξ‖ ^ 4) + 3 * ‖(a : ℂ) - 1 - I * μ * ω‖ / (n * ‖ξ‖ ^ 2) * (1 + 1 / (n * ‖ξ‖ ^ 4)) := by
  rw [continuation_Gy hq hPi hqp n μ θ hU hcU hUV hg hx₀ hreal hξU]
  exact kappa_core hn hs hre him h2 h4 a μ ω θ (Pi θ) hc

/-- κ of the other side: false at n = 100, s = 1, ξ = 1 + i, q = 1 + cos, Π = sin, p = cos, a = ω = 1, μ = 1, θ = 0, U =
V, g = Gs, where κ^{−1}/κ^{1} = e^{2π}. -/
theorem wrong_lemmaB51_34_sigma {q Pi p : ℝ → ℝ} {a ω : ℝ} (hq : Continuous q) (hPi : ∀ y, HasDerivAt Pi (p y) y)
    (hqp : ∀ y, q y = a + ω * p y) (μ θ : ℝ) {n s : ℝ} (hn : 0 < n) (hs : s = 1 ∨ s = -1) {ξ : ℂ}
    (hre : 0 < ξ.re) (him : 0 < s * ξ.im) (h2 : 2 ≤ n * ‖ξ‖ ^ 2) (h4 : 1 ≤ n * ‖ξ‖ ^ 4)
    (hc : 3 * ‖(a : ℂ) - 1 - I * μ * ω‖ ≤ 2 * n * ‖ξ‖ ^ 2) {U : Set ℂ} (hU : IsOpen U) (hcU : IsPreconnected U)
    (hUV : U ⊆ V) {g : ℂ → ℂ} (hg : DifferentiableOn ℂ g U) {x₀ : ℝ} (hx₀ : (x₀ : ℂ) ∈ U)
    (hreal : ∀ x : ℝ, (x : ℂ) ∈ U → g x = Sout n q Pi μ ω θ x) (hξU : (Real.sqrt n : ℂ) * ξ ∈ U) :
    ∃ r : ℂ, g ((Real.sqrt n : ℂ) * ξ) =
        Yin a μ ω θ (Pi θ) ξ * kappa (-s) n a μ ω * (ξ ^ 2) ^ (-(1 / 2) : ℂ) * (1 + r) ∧
      ‖r‖ ≤ 1 / (n * ‖ξ‖ ^ 4) + 3 * ‖(a : ℂ) - 1 - I * μ * ω‖ / (n * ‖ξ‖ ^ 2) * (1 + 1 / (n * ‖ξ‖ ^ 4)) := by
  rw [continuation_Gs hq hPi hqp n μ θ hU hcU hUV hg hx₀ hreal hξU]
  exact kappa_sigma hn hs hre him h2 h4 a μ ω θ (Pi θ) hc

/-- 1 + i in place of 0: false. -/
theorem wrong_one_add_I_ne_zero : (1 + I : ℂ) ≠ 1 + I := fun h => by
  have := congrArg re h
  simp at this

/-- 1/100 in place of 1/2: false at C = 2 and R = 1/400 + 3/100 · 401/400, about 0.033. -/
theorem wrong_bound_num {C R : ℝ} (hC : C ≤ 2) (hR : R ≤ 1 / (100 * 4) + 3 * C / (100 * 2) * (1 + 1 / (100 * 4))) :
    R ≤ 1 / 100 := by
  norm_num at hR
  linarith

/-- 1 − r in place of 1 + r: false at Y = k = u = r₀ = r = 1. -/
theorem wrong_ratio_of_two {Y k u r₀ r : ℂ} (hY : Y ≠ 0) (hk : k ≠ 0) (h : Y * k * (1 + r₀) = Y * (k * u) * (1 + r)) :
    1 + r₀ = u * (1 - r) := by
  have h' : (Y * k) * (1 + r₀) = (Y * k) * (u * (1 + r)) := by rw [h]; ring
  exact mul_left_cancel₀ (mul_ne_zero hY hk) h'

/-- 1 in place of 2: false. -/
theorem wrong_norm_one_add_I_sq : ‖(1 + I : ℂ)‖ ^ 2 = 1 := by
  rw [Complex.sq_norm, normSq_apply]
  simp
  norm_num

end

end DSS.LemmaB51
