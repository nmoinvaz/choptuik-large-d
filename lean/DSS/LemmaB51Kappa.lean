import DSS.LemmaB51

/-!
# Lemma B5.1 (3)–(4) and the matching factor κ of paper/math (#1135, FORMAL.md row 13)

Notation of `DSS/LemmaB51.lean`: Φ = log x − ½ log(1 − x²) (`Phi`), w = −½ log(1 − x⁻²) (`wC`), the quadrants `Qup`
and `Qdn`, and V = ℂ ∖ ((−∞, 0] ∪ [1, ∞)). Inner variables: x = √n ξ with n > 0 and Re ξ > 0, z = ξ² (so x² = nz)
and t = 1/(nz). Logarithms and powers are principal. The sign s is +1 for the upper quadrant and −1 for the lower one.

The outer fast mode (Proposition 3, eq:transportsol). On 0 < x < 1 let q = F², a = ⟨F²⟩ and Π′ = (F² − ⟨F²⟩)/ω, so
that q = a + ωΠ′; let θ₀ = θ − ω ln(1 − x²) (`th0`) and A₀(θ₀) = e^{iμθ₀} e^{Π(θ₀)}, the gauge Ã₀ = A₀e^{−Π} = e^{iμθ₀}.
Then A = A₀(θ₀) x/(1 − x) exp(−∫₀ˣ 2t q(θ₀ + ω ln(1 − t²))/(1 − t²) dt) (`Amp`), B = (1 − x)/(1 + x) A, and the
mode is δy = e^{−nΦ}(A − B) (`Yout`) and δσ = √n e^{−nΦ}(A + B) (`Sout`).

(3) The amplitude factors.
- `fast_y`, `fast_sigma`: x/(1 − x)·(1 − (1 − x)/(1 + x)) = −2x²/(x² − 1) (`yfac`) and
  √n x/(1 − x)·(1 + (1 − x)/(1 + x)) = −2√n x/(x² − 1) (`sfac`).
- `yfac_eq`, `yfac_hasSum`, `yfac_sub_le`: with x² = m, yfac = −2(1 − 1/m)⁻¹ = −2 Σ_k m^{−k}, and
  |yfac + 2(1 + 1/m)| ≤ 4/|m|² for |m| ≥ 2. `sfac_eq`: at x = √n ξ, sfac = z^{−1/2} yfac.

(4) The label and the gravity factor.
- `gauge_integral`, `gauge_exp`: for 0 ≤ x < 1, ∫₀ˣ 2t q(θ₀ + ω ln(1 − t²))/(1 − t²) dt
  = −a ln(1 − x²) − (Π(θ₀ + ω ln(1 − x²)) − Π(θ₀)), so the gravity factor is (1 − x²)^a e^{Π(θ)} e^{−Π(θ₀)}.
- `Yout_eq`, `Sout_eq`: on (0, 1), δy and δσ are `Gy` and `Gs`, the products of e^{−nΦ}, yfac (sfac), e^{iμθ₀},
  (1 − x²)^a = e^{a log(1 − x²)} and e^{Π(θ)}, which are analytic on V (`Gy_differentiableOn`, `Gs_differentiableOn`).
- `continuation_Gy`, `continuation_Gs`: every analytic continuation of δy (δσ) from the real points of a connected open
  U ⊆ V is `Gy` (`Gs`) on U, by the identity theorem (`eqOn_of_real`).
- `log_one_sub_sq`: at x = √n ξ with sξ in the upper half plane and n|ξ|² ≥ 2,
  log(1 − x²) = ln n + 2 log ξ − isπ + log(1 − t). So θ₀ = θ − 2ω log ξ − ω ln n + isπω − ω log(1 − t) (`label_eq`),
  and (1 − x²)^a = e^{−isπa} n^a z^a (1 − t)^a (`gravity_eq`). `log_sq`: log z = 2 log ξ.

κ.
- `kappa_core`: if n|ξ|² ≥ 2, n|ξ|⁴ ≥ 1 and 3|c| ≤ 2n|ξ|², with c = a − 1 − iμω, then `Gy` at x = √n ξ is
  Y_in κ^s (1 + r) with Y_in = e^{−1/(2z)} z^a e^{P} e^{iμ(θ − 2ω log ξ)} (`Yin`, P = Π(θ)),
  κ^s = −2 e^{−isnπ/2} e^{−isπa} n^{a − iμω} e^{−sπμω} (`kappa`) and |r| ≤ 1/(n|ξ|⁴) + 3|c|/(n|ξ|²)·(1 + 1/(n|ξ|⁴)).
  `kappa_sigma`: `Gs` there is Y_in κ^s z^{−1/2} (1 + r), with the same r.
- `kappa_small`: for |ξ| ≤ 1 the bound is at most (1 + 6|c|)/(n|z|²), eq:kappa's O(1/(n|z|²)).
- `kappa_ne_zero`, `Yin_ne_zero`.
- `lemmaB51_34`, `lemmaB51_34_sigma`: the continuation of δy (δσ) through U, evaluated at a point x = √n ξ of U, is
  Y_in κ^s (1 + r) (times z^{−1/2}), with the bound of `kappa_core`.

Controls, false statements proved false: `control_label_sign` (the label's half-monodromy is −isπ, not +isπ),
`control_yfac_rate` (yfac + 2 is not O(1/|m|²)), `control_gauge` (Π enters with a minus sign), `control_kappa_stokes`
(κ without e^{−sπμω} fails even with |r| ≤ 1/2), `control_kappa_grav` (κ with e^{+isπa} fails), `control_log_sq`
(log z = 2 log ξ fails at ξ = −1).
-/

open Complex Filter Topology Set intervalIntegral MeasureTheory

noncomputable section

namespace DSS.LemmaB51

/-! ## 1. The amplitude factors (3) -/

/-- The fast mode's factor in y: −2x²/(x² − 1). -/
def yfac (x : ℂ) : ℂ := -2 * x ^ 2 / (x ^ 2 - 1)

/-- The fast mode's factor in σ: −2√n x/(x² − 1). -/
def sfac (n : ℝ) (x : ℂ) : ℂ := -2 * (Real.sqrt n : ℂ) * x / (x ^ 2 - 1)

lemma sq_sub_one_ne {x : ℂ} (h1 : x ≠ 1) (h2 : x ≠ -1) : x ^ 2 - 1 ≠ 0 := by
  have : x ^ 2 - 1 = (x - 1) * (x + 1) := by ring
  rw [this]
  exact mul_ne_zero (sub_ne_zero.2 h1) (fun h => h2 (by linear_combination h))

/-- A − B = A·(1 − x)/x · yfac, with B = (1 − x)/(1 + x) A. -/
theorem fast_y {x : ℂ} (h1 : x ≠ 1) (h2 : x ≠ -1) :
    x / (1 - x) * (1 - (1 - x) / (1 + x)) = yfac x := by
  have h1' : 1 - x ≠ 0 := sub_ne_zero.2 (Ne.symm h1)
  have h2' : 1 + x ≠ 0 := fun h => h2 (by linear_combination h)
  have h3 := sq_sub_one_ne h1 h2
  unfold yfac
  field_simp
  ring

/-- √n(A + B) = A·(1 − x)/x · sfac. -/
theorem fast_sigma (n : ℝ) {x : ℂ} (h1 : x ≠ 1) (h2 : x ≠ -1) :
    (Real.sqrt n : ℂ) * (x / (1 - x) * (1 + (1 - x) / (1 + x))) = sfac n x := by
  have h1' : 1 - x ≠ 0 := sub_ne_zero.2 (Ne.symm h1)
  have h2' : 1 + x ≠ 0 := fun h => h2 (by linear_combination h)
  have h3 := sq_sub_one_ne h1 h2
  unfold sfac
  field_simp
  ring

/-- With x² = m: yfac = −2(1 − 1/m)⁻¹. -/
theorem yfac_eq {x m : ℂ} (hx : x ^ 2 = m) (hm : m ≠ 0) (hm1 : m ≠ 1) : yfac x = -2 * (1 - m⁻¹)⁻¹ := by
  have h1 : m - 1 ≠ 0 := sub_ne_zero.2 hm1
  have h2 : 1 - m⁻¹ ≠ 0 := by
    rw [sub_ne_zero]
    intro h
    exact hm1 (inv_eq_one.1 h.symm)
  unfold yfac
  rw [hx]
  field_simp

/-- yfac = −2 Σ_k m^{−k} for |m| > 1. -/
theorem yfac_hasSum {x m : ℂ} (hx : x ^ 2 = m) (h : 1 < ‖m‖) :
    HasSum (fun k : ℕ => -2 * m⁻¹ ^ k) (yfac x) := by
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

/-- |yfac + 2(1 + 1/m)| ≤ 4/|m|² for |m| ≥ 2: the factor is −2(1 + 1/(nz) + O(1/(n|z|)²)). -/
theorem yfac_sub_le {x m : ℂ} (hx : x ^ 2 = m) (h : 2 ≤ ‖m‖) :
    ‖yfac x + 2 * (1 + m⁻¹)‖ ≤ 4 * ‖m⁻¹‖ ^ 2 := by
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

/-! ## 2. Principal logarithms in inner variables -/

/-- A logarithm is fixed by its exponential and its imaginary part to within 2π. -/
lemma log_eq_of_exp_eq {u v : ℂ} (h : exp v = u) (hb : |arg u - v.im| < 2 * Real.pi) : log u = v := by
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

lemma ne_zero_of_re_pos {ξ : ℂ} (hre : 0 < ξ.re) : ξ ≠ 0 := by
  rintro rfl
  simp at hre

/-- log z = 2 log ξ for z = ξ², Re ξ > 0. -/
theorem log_sq {ξ : ℂ} (hre : 0 < ξ.re) : log (ξ ^ 2) = 2 * log ξ := by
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

lemma norm_t {n : ℝ} (hn : 0 < n) (ξ : ℂ) : ‖((n : ℂ) * ξ ^ 2)⁻¹‖ = 1 / (n * ‖ξ‖ ^ 2) := by
  rw [norm_inv, norm_mul, norm_pow, Complex.norm_of_nonneg hn.le, one_div]

lemma sqrt_mul_sq {n : ℝ} (hn : 0 < n) (ξ : ℂ) : ((Real.sqrt n : ℂ) * ξ) ^ 2 = n * ξ ^ 2 := by
  rw [mul_pow, ← ofReal_pow, Real.sq_sqrt hn.le]

/-- (4), the label: at x = √n ξ, log(1 − x²) = ln n + 2 log ξ − isπ + log(1 − t), t = 1/(nz). -/
theorem log_one_sub_sq {n s : ℝ} (hn : 0 < n) (hs : s = 1 ∨ s = -1) {ξ : ℂ} (hre : 0 < ξ.re)
    (him : 0 < s * ξ.im) (h2 : 2 ≤ n * ‖ξ‖ ^ 2) :
    log (1 - ((Real.sqrt n : ℂ) * ξ) ^ 2) =
      Real.log n + 2 * log ξ - s * Real.pi * I + log (1 - ((n : ℂ) * ξ ^ 2)⁻¹) := by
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

/-- (4), the label θ₀ = θ − ω log(1 − x²) in inner variables. -/
theorem label_eq {n s : ℝ} (hn : 0 < n) (hs : s = 1 ∨ s = -1) {ξ : ℂ} (hre : 0 < ξ.re)
    (him : 0 < s * ξ.im) (h2 : 2 ≤ n * ‖ξ‖ ^ 2) (ω θ : ℂ) :
    θ - ω * log (1 - ((Real.sqrt n : ℂ) * ξ) ^ 2) =
      θ - 2 * ω * log ξ - ω * Real.log n + I * s * Real.pi * ω - ω * log (1 - ((n : ℂ) * ξ ^ 2)⁻¹) := by
  rw [log_one_sub_sq hn hs hre him h2]
  ring

/-- (4), the gravity factor: (1 − x²)^a = e^{−isπa} n^a z^a (1 − t)^a. -/
theorem gravity_eq {n s : ℝ} (hn : 0 < n) (hs : s = 1 ∨ s = -1) {ξ : ℂ} (hre : 0 < ξ.re)
    (him : 0 < s * ξ.im) (h2 : 2 ≤ n * ‖ξ‖ ^ 2) (a : ℂ) :
    exp (a * log (1 - ((Real.sqrt n : ℂ) * ξ) ^ 2)) =
      exp (-(s * (Real.pi * a * I))) * (n : ℂ) ^ a * (ξ ^ 2) ^ a * exp (a * log (1 - ((n : ℂ) * ξ ^ 2)⁻¹)) := by
  have hξ := ne_zero_of_re_pos hre
  rw [log_one_sub_sq hn hs hre him h2, cpow_def_of_ne_zero (ofReal_ne_zero.2 hn.ne'),
    cpow_def_of_ne_zero (pow_ne_zero 2 hξ), log_sq hre, ← ofReal_log hn.le, ← exp_add, ← exp_add, ← exp_add]
  congr 1
  ring

/-! ## 3. The gauge integral (4) -/

/-- The label along the characteristic: θ₀ = θ − ω ln(1 − x²). -/
def th0 (ω θ x : ℝ) : ℝ := θ - ω * Real.log (1 - x ^ 2)

/-- eq:transportsol's integral in closed form: with q = a + ωΠ′ and 0 ≤ x < 1,
∫₀ˣ 2t q(θ₀ + ω ln(1 − t²))/(1 − t²) dt = −a ln(1 − x²) − (Π(θ₀ + ω ln(1 − x²)) − Π(θ₀)). -/
theorem gauge_integral {q Pi p : ℝ → ℝ} {a ω : ℝ} (hq : Continuous q) (hPi : ∀ y, HasDerivAt Pi (p y) y)
    (hqp : ∀ y, q y = a + ω * p y) (θ₀ : ℝ) {x : ℝ} (h0 : 0 ≤ x) (h1 : x < 1) :
    ∫ t in (0 : ℝ)..x, 2 * t * q (θ₀ + ω * Real.log (1 - t ^ 2)) / (1 - t ^ 2) =
      -(a * Real.log (1 - x ^ 2)) - (Pi (θ₀ + ω * Real.log (1 - x ^ 2)) - Pi θ₀) := by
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

/-- The gravity factor: exp(−∫…) = (1 − x²)^a e^{Π(θ₀ + ω ln(1 − x²))} e^{−Π(θ₀)}. -/
theorem gauge_exp {q Pi p : ℝ → ℝ} {a ω : ℝ} (hq : Continuous q) (hPi : ∀ y, HasDerivAt Pi (p y) y)
    (hqp : ∀ y, q y = a + ω * p y) (θ₀ : ℝ) {x : ℝ} (h0 : 0 ≤ x) (h1 : x < 1) :
    Real.exp (-∫ t in (0 : ℝ)..x, 2 * t * q (θ₀ + ω * Real.log (1 - t ^ 2)) / (1 - t ^ 2)) =
      Real.exp (a * Real.log (1 - x ^ 2)) * Real.exp (Pi (θ₀ + ω * Real.log (1 - x ^ 2))) / Real.exp (Pi θ₀) := by
  rw [gauge_integral hq hPi hqp θ₀ h0 h1, ← Real.exp_add, ← Real.exp_sub]
  congr 1
  ring

/-! ## 4. The outer fast mode and its continuation -/

/-- eq:transportsol's A on 0 < x < 1, with A₀(θ₀) = e^{iμθ₀} e^{Π(θ₀)} and q = F². -/
def Amp (q Pi : ℝ → ℝ) (μ ω θ x : ℝ) : ℂ :=
  exp (I * μ * (th0 ω θ x : ℂ)) * exp ((Pi (th0 ω θ x) : ℝ) : ℂ) * ((x / (1 - x) : ℝ) : ℂ) *
    ((Real.exp (-∫ t in (0 : ℝ)..x, 2 * t * q (th0 ω θ x + ω * Real.log (1 - t ^ 2)) / (1 - t ^ 2)) : ℝ) : ℂ)

/-- δy = e^{−nΦ}(A − B), B = (1 − x)/(1 + x) A. -/
def Yout (n : ℝ) (q Pi : ℝ → ℝ) (μ ω θ x : ℝ) : ℂ :=
  ((Real.exp (-(n * (Real.log x - Real.log (1 - x ^ 2) / 2))) : ℝ) : ℂ) *
    (Amp q Pi μ ω θ x - (((1 - x) / (1 + x) : ℝ) : ℂ) * Amp q Pi μ ω θ x)

/-- δσ = √n e^{−nΦ}(A + B). -/
def Sout (n : ℝ) (q Pi : ℝ → ℝ) (μ ω θ x : ℝ) : ℂ :=
  (Real.sqrt n : ℂ) * ((Real.exp (-(n * (Real.log x - Real.log (1 - x ^ 2) / 2))) : ℝ) : ℂ) *
    (Amp q Pi μ ω θ x + (((1 - x) / (1 + x) : ℝ) : ℂ) * Amp q Pi μ ω θ x)

/-- The continuation of δy: e^{−nΦ} yfac e^{iμθ₀} (1 − x²)^a e^{P}, P = Π(θ). -/
def Gy (n : ℝ) (a μ ω θ P : ℂ) (x : ℂ) : ℂ :=
  exp (-(n * Phi x)) * yfac x * exp (I * μ * (θ - ω * log (1 - x ^ 2))) * exp (a * log (1 - x ^ 2)) * exp P

/-- The continuation of δσ: e^{−nΦ} sfac e^{iμθ₀} (1 − x²)^a e^{P}. -/
def Gs (n : ℝ) (a μ ω θ P : ℂ) (x : ℂ) : ℂ :=
  exp (-(n * Phi x)) * sfac n x * exp (I * μ * (θ - ω * log (1 - x ^ 2))) * exp (a * log (1 - x ^ 2)) * exp P

lemma amp_split {q Pi p : ℝ → ℝ} {a ω : ℝ} (hq : Continuous q) (hPi : ∀ y, HasDerivAt Pi (p y) y)
    (hqp : ∀ y, q y = a + ω * p y) (μ θ : ℝ) {x : ℝ} (h0 : 0 < x) (h1 : x < 1) :
    Amp q Pi μ ω θ x = exp (I * μ * (θ - ω * log (1 - (x : ℂ) ^ 2))) * exp (a * log (1 - (x : ℂ) ^ 2)) *
      exp ((Pi θ : ℝ) : ℂ) * ((x : ℂ) / (1 - x)) := by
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

/-- On (0, 1), δy is `Gy` with P = Π(θ). -/
theorem Yout_eq {q Pi p : ℝ → ℝ} {a ω : ℝ} (hq : Continuous q) (hPi : ∀ y, HasDerivAt Pi (p y) y)
    (hqp : ∀ y, q y = a + ω * p y) (n μ θ : ℝ) {x : ℝ} (h0 : 0 < x) (h1 : x < 1) :
    Yout n q Pi μ ω θ x = Gy n a μ ω θ (Pi θ) x := by
  have hx1 : (x : ℂ) ≠ 1 := fun h => by rw [← ofReal_one, ofReal_inj] at h; linarith
  have hx2 : (x : ℂ) ≠ -1 := fun h => by rw [← ofReal_one, ← ofReal_neg, ofReal_inj] at h; linarith
  unfold Yout Gy
  rw [amp_split hq hPi hqp μ θ h0 h1, Phi_real h0 h1, ← fast_y hx1 hx2]
  push_cast
  ring

/-- On (0, 1), δσ is `Gs` with P = Π(θ). -/
theorem Sout_eq {q Pi p : ℝ → ℝ} {a ω : ℝ} (hq : Continuous q) (hPi : ∀ y, HasDerivAt Pi (p y) y)
    (hqp : ∀ y, q y = a + ω * p y) (n μ θ : ℝ) {x : ℝ} (h0 : 0 < x) (h1 : x < 1) :
    Sout n q Pi μ ω θ x = Gs n a μ ω θ (Pi θ) x := by
  have hx1 : (x : ℂ) ≠ 1 := fun h => by rw [← ofReal_one, ofReal_inj] at h; linarith
  have hx2 : (x : ℂ) ≠ -1 := fun h => by rw [← ofReal_one, ← ofReal_neg, ofReal_inj] at h; linarith
  unfold Sout Gs
  rw [amp_split hq hPi hqp μ θ h0 h1, Phi_real h0 h1, ← fast_sigma n hx1 hx2]
  push_cast
  ring

lemma sq_ne_one_of_mem_V {z : ℂ} (hz : z ∈ V) : z ^ 2 - 1 ≠ 0 := by
  intro h
  apply slitPlane_ne_zero hz.2
  linear_combination -h

theorem Gy_differentiableOn (n : ℝ) (a μ ω θ P : ℂ) : DifferentiableOn ℂ (Gy n a μ ω θ P) V := by
  intro z hz
  apply DifferentiableAt.differentiableWithinAt
  have hL : DifferentiableAt ℂ (fun t : ℂ => log (1 - t ^ 2)) z :=
    (by fun_prop : DifferentiableAt ℂ (fun t : ℂ => 1 - t ^ 2) z).clog hz.2
  have hP : DifferentiableAt ℂ Phi z := Phi_differentiableOn.differentiableAt (isOpen_V.mem_nhds hz)
  have hy : DifferentiableAt ℂ yfac z :=
    (by fun_prop : DifferentiableAt ℂ (fun t : ℂ => -2 * t ^ 2) z).div (by fun_prop) (sq_ne_one_of_mem_V hz)
  exact ((((hP.const_mul (n : ℂ)).neg.cexp.mul hy).mul
    (((hL.const_mul ω).const_sub θ).const_mul (I * μ)).cexp).mul (hL.const_mul a).cexp).mul_const _

theorem Gs_differentiableOn (n : ℝ) (a μ ω θ P : ℂ) : DifferentiableOn ℂ (Gs n a μ ω θ P) V := by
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

/-- The identity theorem from real points: two analytic functions on a connected open U that agree at the real
points of U agree on U, if U meets the real axis. -/
theorem eqOn_of_real {U : Set ℂ} (hU : IsOpen U) (hc : IsPreconnected U) {f g : ℂ → ℂ}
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

/-- Every analytic continuation of δy from the real points of a connected open U ⊆ V is `Gy` on U. -/
theorem continuation_Gy {q Pi p : ℝ → ℝ} {a ω : ℝ} (hq : Continuous q) (hPi : ∀ y, HasDerivAt Pi (p y) y)
    (hqp : ∀ y, q y = a + ω * p y) (n μ θ : ℝ) {U : Set ℂ} (hU : IsOpen U) (hc : IsPreconnected U)
    (hUV : U ⊆ V) {g : ℂ → ℂ} (hg : DifferentiableOn ℂ g U) {x₀ : ℝ} (hx₀ : (x₀ : ℂ) ∈ U)
    (hreal : ∀ x : ℝ, (x : ℂ) ∈ U → g x = Yout n q Pi μ ω θ x) :
    EqOn g (Gy n a μ ω θ (Pi θ)) U := by
  refine eqOn_of_real hU hc hg ((Gy_differentiableOn _ _ _ _ _ _).mono hUV) hx₀ fun x hx => ?_
  obtain ⟨h0, h1⟩ := V_real (hUV hx) (ofReal_im x)
  rw [ofReal_re] at h0 h1
  rw [hreal x hx, Yout_eq hq hPi hqp n μ θ h0 h1]

/-- Every analytic continuation of δσ from the real points of a connected open U ⊆ V is `Gs` on U. -/
theorem continuation_Gs {q Pi p : ℝ → ℝ} {a ω : ℝ} (hq : Continuous q) (hPi : ∀ y, HasDerivAt Pi (p y) y)
    (hqp : ∀ y, q y = a + ω * p y) (n μ θ : ℝ) {U : Set ℂ} (hU : IsOpen U) (hc : IsPreconnected U)
    (hUV : U ⊆ V) {g : ℂ → ℂ} (hg : DifferentiableOn ℂ g U) {x₀ : ℝ} (hx₀ : (x₀ : ℂ) ∈ U)
    (hreal : ∀ x : ℝ, (x : ℂ) ∈ U → g x = Sout n q Pi μ ω θ x) :
    EqOn g (Gs n a μ ω θ (Pi θ)) U := by
  refine eqOn_of_real hU hc hg ((Gs_differentiableOn _ _ _ _ _ _).mono hUV) hx₀ fun x hx => ?_
  obtain ⟨h0, h1⟩ := V_real (hUV hx) (ofReal_im x)
  rw [ofReal_re] at h0 h1
  rw [hreal x hx, Sout_eq hq hPi hqp n μ θ h0 h1]

/-! ## 5. κ -/

/-- The inner fast mode e^{−1/(2z)} z^a e^{P} e^{iμθ₀ⁱⁿ}, z = ξ², θ₀ⁱⁿ = θ − 2ω log ξ. -/
def Yin (a μ ω θ P ξ : ℂ) : ℂ :=
  exp (-(1 / (2 * ξ ^ 2))) * (ξ ^ 2) ^ a * exp P * exp (I * μ * (θ - 2 * ω * log ξ))

/-- eq:kappa: κ^s = −2 e^{−isnπ/2} e^{−isπa} n^{a − iμω} e^{−sπμω}. -/
def kappa (s n : ℝ) (a μ ω : ℂ) : ℂ :=
  -2 * exp (-(s * (n * Real.pi / 2 * I))) * exp (-(s * (Real.pi * a * I))) * (n : ℂ) ^ (a - I * μ * ω) *
    exp (-(s * (Real.pi * μ * ω)))

lemma Phi_sign {s : ℝ} (hs : s = 1 ∨ s = -1) {x : ℂ} (hre : 0 < x.re) (him : 0 < s * x.im) :
    Phi x = wC x + s * (Real.pi / 2) * I := by
  rcases hs with rfl | rfl
  · rw [Phi_upper ⟨hre, by linarith⟩]
    push_cast
    ring
  · rw [Phi_lower ⟨hre, by linarith⟩]
    push_cast
    ring

/-- κ: the continued δy at x = √n ξ is Y_in κ^s (1 + r), |r| ≤ 1/(n|ξ|⁴) + 3|c|/(n|ξ|²)(1 + 1/(n|ξ|⁴)). -/
theorem kappa_core {n s : ℝ} (hn : 0 < n) (hs : s = 1 ∨ s = -1) {ξ : ℂ} (hre : 0 < ξ.re)
    (him : 0 < s * ξ.im) (h2 : 2 ≤ n * ‖ξ‖ ^ 2) (h4 : 1 ≤ n * ‖ξ‖ ^ 4) (a μ ω θ P : ℂ)
    (hc : 3 * ‖a - 1 - I * μ * ω‖ ≤ 2 * n * ‖ξ‖ ^ 2) :
    ∃ r : ℂ, Gy n a μ ω θ P ((Real.sqrt n : ℂ) * ξ) = Yin a μ ω θ P ξ * kappa s n a μ ω * (1 + r) ∧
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

/-- σ: sfac = z^{−1/2} yfac at x = √n ξ. -/
theorem sfac_eq {n : ℝ} (hn : 0 < n) {ξ : ℂ} (hre : 0 < ξ.re) (h1 : (n : ℂ) * ξ ^ 2 ≠ 1) :
    sfac n ((Real.sqrt n : ℂ) * ξ) = (ξ ^ 2) ^ (-(1 / 2) : ℂ) * yfac ((Real.sqrt n : ℂ) * ξ) := by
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

/-- κ for σ: the continued δσ at x = √n ξ is Y_in κ^s z^{−1/2} (1 + r), with `kappa_core`'s r. -/
theorem kappa_sigma {n s : ℝ} (hn : 0 < n) (hs : s = 1 ∨ s = -1) {ξ : ℂ} (hre : 0 < ξ.re)
    (him : 0 < s * ξ.im) (h2 : 2 ≤ n * ‖ξ‖ ^ 2) (h4 : 1 ≤ n * ‖ξ‖ ^ 4) (a μ ω θ P : ℂ)
    (hc : 3 * ‖a - 1 - I * μ * ω‖ ≤ 2 * n * ‖ξ‖ ^ 2) :
    ∃ r : ℂ, Gs n a μ ω θ P ((Real.sqrt n : ℂ) * ξ) =
        Yin a μ ω θ P ξ * kappa s n a μ ω * (ξ ^ 2) ^ (-(1 / 2) : ℂ) * (1 + r) ∧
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

/-- For |ξ| ≤ 1 the bound of `kappa_core` is at most (1 + 6|c|)/(n|z|²): eq:kappa's O(1/(n|z|²)). -/
theorem kappa_small {n : ℝ} {ξ : ℂ} (h4 : 1 ≤ n * ‖ξ‖ ^ 4) (h1 : ‖ξ‖ ≤ 1) (C : ℝ) (hC : 0 ≤ C) :
    1 / (n * ‖ξ‖ ^ 4) + 3 * C / (n * ‖ξ‖ ^ 2) * (1 + 1 / (n * ‖ξ‖ ^ 4)) ≤ (1 + 6 * C) / (n * (‖ξ‖ ^ 2) ^ 2) := by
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

theorem kappa_ne_zero (s : ℝ) {n : ℝ} (hn : 0 < n) (a μ ω : ℂ) : kappa s n a μ ω ≠ 0 := by
  have : (n : ℂ) ^ (a - I * μ * ω) ≠ 0 := by
    rw [cpow_def_of_ne_zero (ofReal_ne_zero.2 hn.ne')]
    exact exp_ne_zero _
  exact mul_ne_zero (mul_ne_zero (mul_ne_zero (mul_ne_zero (by norm_num) (exp_ne_zero _)) (exp_ne_zero _)) this)
    (exp_ne_zero _)

theorem Yin_ne_zero (a μ ω θ P : ℂ) {ξ : ℂ} (hξ : ξ ≠ 0) : Yin a μ ω θ P ξ ≠ 0 := by
  have : (ξ ^ 2) ^ a ≠ 0 := by
    rw [cpow_def_of_ne_zero (pow_ne_zero 2 hξ)]
    exact exp_ne_zero _
  exact mul_ne_zero (mul_ne_zero (mul_ne_zero (exp_ne_zero _) this) (exp_ne_zero _)) (exp_ne_zero _)

/-- Lemma B5.1 (3)–(4) with eq:kappa: the continuation of δy through U, at a point x = √n ξ of U with sξ in the
upper half plane, is Y_in κ^s (1 + r). -/
theorem lemmaB51_34 {q Pi p : ℝ → ℝ} {a ω : ℝ} (hq : Continuous q) (hPi : ∀ y, HasDerivAt Pi (p y) y)
    (hqp : ∀ y, q y = a + ω * p y) (μ θ : ℝ) {n s : ℝ} (hn : 0 < n) (hs : s = 1 ∨ s = -1) {ξ : ℂ}
    (hre : 0 < ξ.re) (him : 0 < s * ξ.im) (h2 : 2 ≤ n * ‖ξ‖ ^ 2) (h4 : 1 ≤ n * ‖ξ‖ ^ 4)
    (hc : 3 * ‖(a : ℂ) - 1 - I * μ * ω‖ ≤ 2 * n * ‖ξ‖ ^ 2) {U : Set ℂ} (hU : IsOpen U) (hcU : IsPreconnected U)
    (hUV : U ⊆ V) {g : ℂ → ℂ} (hg : DifferentiableOn ℂ g U) {x₀ : ℝ} (hx₀ : (x₀ : ℂ) ∈ U)
    (hreal : ∀ x : ℝ, (x : ℂ) ∈ U → g x = Yout n q Pi μ ω θ x) (hξU : (Real.sqrt n : ℂ) * ξ ∈ U) :
    ∃ r : ℂ, g ((Real.sqrt n : ℂ) * ξ) = Yin a μ ω θ (Pi θ) ξ * kappa s n a μ ω * (1 + r) ∧
      ‖r‖ ≤ 1 / (n * ‖ξ‖ ^ 4) + 3 * ‖(a : ℂ) - 1 - I * μ * ω‖ / (n * ‖ξ‖ ^ 2) * (1 + 1 / (n * ‖ξ‖ ^ 4)) := by
  rw [continuation_Gy hq hPi hqp n μ θ hU hcU hUV hg hx₀ hreal hξU]
  exact kappa_core hn hs hre him h2 h4 a μ ω θ (Pi θ) hc

/-- The same for δσ: Y_in κ^s z^{−1/2} (1 + r). -/
theorem lemmaB51_34_sigma {q Pi p : ℝ → ℝ} {a ω : ℝ} (hq : Continuous q) (hPi : ∀ y, HasDerivAt Pi (p y) y)
    (hqp : ∀ y, q y = a + ω * p y) (μ θ : ℝ) {n s : ℝ} (hn : 0 < n) (hs : s = 1 ∨ s = -1) {ξ : ℂ}
    (hre : 0 < ξ.re) (him : 0 < s * ξ.im) (h2 : 2 ≤ n * ‖ξ‖ ^ 2) (h4 : 1 ≤ n * ‖ξ‖ ^ 4)
    (hc : 3 * ‖(a : ℂ) - 1 - I * μ * ω‖ ≤ 2 * n * ‖ξ‖ ^ 2) {U : Set ℂ} (hU : IsOpen U) (hcU : IsPreconnected U)
    (hUV : U ⊆ V) {g : ℂ → ℂ} (hg : DifferentiableOn ℂ g U) {x₀ : ℝ} (hx₀ : (x₀ : ℂ) ∈ U)
    (hreal : ∀ x : ℝ, (x : ℂ) ∈ U → g x = Sout n q Pi μ ω θ x) (hξU : (Real.sqrt n : ℂ) * ξ ∈ U) :
    ∃ r : ℂ, g ((Real.sqrt n : ℂ) * ξ) =
        Yin a μ ω θ (Pi θ) ξ * kappa s n a μ ω * (ξ ^ 2) ^ (-(1 / 2) : ℂ) * (1 + r) ∧
      ‖r‖ ≤ 1 / (n * ‖ξ‖ ^ 4) + 3 * ‖(a : ℂ) - 1 - I * μ * ω‖ / (n * ‖ξ‖ ^ 2) * (1 + 1 / (n * ‖ξ‖ ^ 4)) := by
  rw [continuation_Gs hq hPi hqp n μ θ hU hcU hUV hg hx₀ hreal hξU]
  exact kappa_sigma hn hs hre him h2 h4 a μ ω θ (Pi θ) hc

/-! ## 6. Controls -/

/-- The label's half-monodromy is −isπ: with +isπ the identity of `log_one_sub_sq` is false. -/
theorem control_label_sign {n s : ℝ} (hn : 0 < n) (hs : s = 1 ∨ s = -1) {ξ : ℂ} (hre : 0 < ξ.re)
    (him : 0 < s * ξ.im) (h2 : 2 ≤ n * ‖ξ‖ ^ 2) :
    log (1 - ((Real.sqrt n : ℂ) * ξ) ^ 2) ≠
      Real.log n + 2 * log ξ + s * Real.pi * I + log (1 - ((n : ℂ) * ξ ^ 2)⁻¹) := by
  rw [log_one_sub_sq hn hs hre him h2]
  intro h
  have h' : 2 * (s : ℂ) * Real.pi * I = 0 := by linear_combination -h
  have hs0 : s ≠ 0 := by rcases hs with rfl | rfl <;> norm_num
  simp [hs0, Real.pi_ne_zero, I_ne_zero] at h'

/-- yfac + 2 is not O(1/|m|²): at x = 2, m = 4, |yfac + 2| = 2/3 > 4/|m|² = 1/4. -/
theorem control_yfac_rate : ¬ ‖yfac 2 + 2‖ ≤ 4 * ‖(4 : ℂ)⁻¹‖ ^ 2 := by
  have : yfac 2 + 2 = ((-2 / 3 : ℝ) : ℂ) := by
    unfold yfac
    push_cast
    norm_num
  rw [this, norm_real, norm_inv, Complex.norm_ofNat]
  norm_num [abs_div]

/-- Π enters the gauge integral with a minus sign: with q = 1 + cos, Π = sin, a = ω = 1, θ₀ = 0 and x = 1/2 the
integral is −ln(3/4) − sin ln(3/4), not −ln(3/4) + sin ln(3/4). -/
theorem control_gauge :
    (∫ t in (0 : ℝ)..(1 / 2), 2 * t * (1 + Real.cos (Real.log (1 - t ^ 2))) / (1 - t ^ 2)) ≠
      -Real.log (1 - (1 / 2 : ℝ) ^ 2) + Real.sin (Real.log (1 - (1 / 2 : ℝ) ^ 2)) := by
  have h := gauge_integral (q := fun y => 1 + Real.cos y) (Pi := Real.sin) (p := Real.cos) (a := 1) (ω := 1)
    (by fun_prop) Real.hasDerivAt_sin (fun y => by ring) 0 (x := 1 / 2) (by norm_num) (by norm_num)
  simp only [zero_add, one_mul, Real.sin_zero, sub_zero] at h
  rw [h]
  intro h'
  have hs : Real.sin (Real.log (1 - (1 / 2 : ℝ) ^ 2)) = 0 := by linarith
  have hL0 : Real.log (1 - (1 / 2 : ℝ) ^ 2) < 0 := Real.log_neg (by norm_num) (by norm_num)
  have hL1 : -Real.pi < Real.log (1 - (1 / 2 : ℝ) ^ 2) := by
    have h3 := Real.one_sub_inv_le_log_of_pos (x := 1 - (1 / 2 : ℝ) ^ 2) (by norm_num)
    have := Real.pi_gt_three
    norm_num at h3 ⊢
    linarith
  exact (Real.sin_neg_of_neg_of_neg_pi_lt hL0 hL1).ne hs

lemma ratio_of_two {Y k u r₀ r : ℂ} (hY : Y ≠ 0) (hk : k ≠ 0) (h : Y * k * (1 + r₀) = Y * (k * u) * (1 + r)) :
    1 + r₀ = u * (1 + r) := by
  have h' : (Y * k) * (1 + r₀) = (Y * k) * (u * (1 + r)) := by rw [h]; ring
  exact mul_left_cancel₀ (mul_ne_zero hY hk) h'

lemma one_add_I_ne_zero : (1 + I : ℂ) ≠ 0 := fun h => by
  have := congrArg re h
  simp at this

lemma bound_num {C R : ℝ} (hC : C ≤ 2) (hR : R ≤ 1 / (100 * 4) + 3 * C / (100 * 2) * (1 + 1 / (100 * 4))) :
    R ≤ 1 / 2 := by
  norm_num at hR
  linarith

lemma norm_one_add_I_sq : ‖(1 + I : ℂ)‖ ^ 2 = 2 := by
  rw [Complex.sq_norm, normSq_apply]
  simp
  norm_num

/-- κ needs its Stokes factor e^{−sπμω}: at n = 100, ξ = 1 + i, a = 0, μ = ω = 1, θ = P = 0, s = 1, κ e^{πμω} in place
of κ fails even with |r| ≤ 1/2. -/
theorem control_kappa_stokes :
    ¬ ∃ r : ℂ, Gy 100 0 1 1 0 0 ((Real.sqrt 100 : ℂ) * (1 + I)) =
      Yin 0 1 1 0 0 (1 + I) * (kappa 1 100 0 1 1 * exp (Real.pi * 1 * 1)) * (1 + r) ∧ ‖r‖ ≤ 1 / 2 := by
  rintro ⟨r, hr, hrb⟩
  have h2 := norm_one_add_I_sq
  have h4 : ‖(1 + I : ℂ)‖ ^ 4 = 4 := by rw [show ‖(1 + I : ℂ)‖ ^ 4 = (‖(1 + I : ℂ)‖ ^ 2) ^ 2 by ring, h2]; norm_num
  have hc2 : ‖(0 : ℂ) - 1 - I * 1 * 1‖ ^ 2 = 2 := by
    rw [Complex.sq_norm, normSq_apply]
    simp
    norm_num
  have hc : ‖(0 : ℂ) - 1 - I * 1 * 1‖ ≤ 2 := by nlinarith [norm_nonneg ((0 : ℂ) - 1 - I * 1 * 1)]
  obtain ⟨r₀, hr₀, hr₀b⟩ := kappa_core (n := 100) (s := 1) (ξ := 1 + I) (by norm_num) (Or.inl rfl) (by simp)
    (by simp) (by rw [h2]; norm_num) (by rw [h4]; norm_num) 0 1 1 0 0 (by rw [h2]; linarith)
  rw [h2, h4] at hr₀b
  have hr₀' : ‖r₀‖ ≤ 1 / 2 := bound_num hc hr₀b
  have key := ratio_of_two (Yin_ne_zero 0 1 1 0 0 one_add_I_ne_zero) (kappa_ne_zero 1 (by norm_num) 0 1 1)
    (hr₀.symm.trans hr)
  have hl : ‖1 + r₀‖ ≤ 3 / 2 := (norm_add_le _ _).trans (by rw [norm_one]; linarith)
  have hr1 : 1 / 2 ≤ ‖1 + r‖ := by
    have := norm_sub_norm_le (1 : ℂ) (-r)
    rw [norm_one, norm_neg, sub_neg_eq_add] at this
    linarith
  have he : 4 < ‖exp (Real.pi * 1 * 1 : ℂ)‖ := by
    rw [norm_exp]
    simp only [mul_one, ofReal_re]
    linarith [Real.add_one_le_exp Real.pi, Real.pi_gt_three]
  rw [key, norm_mul] at hl
  nlinarith

/-- κ's gravity phase is e^{−isπa}: at n = 100, ξ = 1 + i, a = 1/2, μ = ω = 0, θ = P = 0, s = 1, κ e^{2iπa} (that is,
e^{+iπa}) in place of κ fails even with |r| ≤ 1/2. -/
theorem control_kappa_grav :
    ¬ ∃ r : ℂ, Gy 100 (1 / 2) 0 0 0 0 ((Real.sqrt 100 : ℂ) * (1 + I)) =
      Yin (1 / 2) 0 0 0 0 (1 + I) * (kappa 1 100 (1 / 2) 0 0 * exp (2 * Real.pi * (1 / 2) * I)) * (1 + r) ∧
        ‖r‖ ≤ 1 / 2 := by
  rintro ⟨r, hr, hrb⟩
  have h2 := norm_one_add_I_sq
  have h4 : ‖(1 + I : ℂ)‖ ^ 4 = 4 := by rw [show ‖(1 + I : ℂ)‖ ^ 4 = (‖(1 + I : ℂ)‖ ^ 2) ^ 2 by ring, h2]; norm_num
  have hc : ‖(1 / 2 : ℂ) - 1 - I * 0 * 0‖ = 1 / 2 := by
    rw [show (1 / 2 : ℂ) - 1 - I * 0 * 0 = ((-1 / 2 : ℝ) : ℂ) by push_cast; ring, norm_real]
    norm_num [abs_div]
  obtain ⟨r₀, hr₀, hr₀b⟩ := kappa_core (n := 100) (s := 1) (ξ := 1 + I) (by norm_num) (Or.inl rfl) (by simp)
    (by simp) (by rw [h2]; norm_num) (by rw [h4]; norm_num) (1 / 2) 0 0 0 0 (by rw [h2, hc]; norm_num)
  rw [h2, h4, hc] at hr₀b
  have hr₀' : ‖r₀‖ ≤ 1 / 2 := bound_num (by norm_num) hr₀b
  have key := ratio_of_two (Yin_ne_zero (1 / 2) 0 0 0 0 one_add_I_ne_zero) (kappa_ne_zero 1 (by norm_num) (1 / 2) 0 0)
    (hr₀.symm.trans hr)
  rw [show (2 : ℂ) * Real.pi * (1 / 2) * I = Real.pi * I by ring, exp_pi_mul_I] at key
  have h0 : (2 : ℂ) = -(r₀ + r) := by linear_combination key
  have := congrArg norm h0
  rw [Complex.norm_two, norm_neg] at this
  linarith [norm_add_le r₀ r]

/-- log z = 2 log ξ needs Re ξ > 0: at ξ = −1, log((−1)²) = 0 and 2 log(−1) = 2πi. -/
theorem control_log_sq : log ((-1 : ℂ) ^ 2) ≠ 2 * log (-1) := by
  rw [log_neg_one]
  norm_num [Real.pi_ne_zero, I_ne_zero]

end DSS.LemmaB51
