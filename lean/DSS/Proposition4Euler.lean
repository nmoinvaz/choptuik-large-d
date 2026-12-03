import DSS.Proposition4Rate

/-!
# Proposition 4 of the math paper, step (i): Euler's integral and its τ form (#1135, FORMAL.md row 8)

Here ₂F₁ is Mathlib's `ordinaryHypergeometric` (the series Σ (a)_n(b)_n/((c)_n n!) zⁿ), Γ is `Complex.Gamma`, and
every power is Mathlib's principal `cpow`. This file proves:

1. the binomial series (1 − u)^{−a} = Σ (a)_n uⁿ/n! for ‖u‖ < 1, from Mathlib's binomial series
   (`binom_hasSum`);
2. Euler's integral: for ‖z‖ < 1, Re b > 0 and Re(c − b) > 0,
   ₂F₁(a, b; c; z) = Γ(c)/(Γ(b)Γ(c − b)) ∫₀¹ t^{b−1}(1 − t)^{c−b−1}(1 − zt)^{−a} dt (`euler`), by integrating
   the binomial series term by term (dominated convergence) against Mathlib's Beta integral;
3. the substitution 1 − t = e^{−2τ}: for every a, b, c, z,
   ∫₀¹ t^{b−1}(1 − t)^{c−b−1}(1 − zt)^{−a} dt = 2∫₀^∞ e^{−2(c−b)τ}(1 − e^{−2τ})^{b−1}(1 − z + ze^{−2τ})^{−a} dτ
   (`euler_tau`; both sides are Bochner integrals, 0 when the integrand is not integrable);
4. step (i) in the paper's notation: with z = x², α = (1 + s)/2, β = (2 + s)/2, κ = (1 + 1/ε)/2, 0 < x < 1 and
   0 < Re β < κ, y = x ₂F₁(α, β; κ; x²) = x P(κ) · 2∫₀^∞ e^{−τ/ε}G(τ) dτ, with P = Γ(κ)/(Γ(β)Γ(κ − β)) and
   G = e^{(2β−1)τ}(1 − e^{−2τ})^{β−1}(1 − z + ze^{−2τ})^{−α} (`y_tau`); G = τ^{β−1}H on τ > 0 with row 8's H
   (`G_eq_Hg`, from `Proposition4.Hg_real`); step (iv)'s prefactor is P(κ)(2ε)^β(1 + ε)^{−β}Γ(β) with this P
   (`Q_eq_P`);
5. controls, false statements proved false: without the Jacobian's factor 2 the τ form fails (`control_two`, at
   a = 0, b = 1, c = 2, z = 0); Euler's formula fails without Re(c − b) > 0 (`control_hcb`, at b = c = 1); the
   binomial series does not sum to (1 + u)^{−a} (`control_sign`, at a = 1, u = 1/2).

Watson's lemma (step (ii)) is in `DSS/Proposition4Watson.lean`, Darboux's theorem (step (iii)) in `DSS/DarbouxH.lean`,
and Binet's series of step (iv) in `DSS/Proposition4Binet.lean`.
-/

open Complex Filter Topology Set MeasureTheory
open scoped Nat

noncomputable section

namespace DSS.Proposition4Euler

open DSS.Proposition4 (w Hg Hg_real)
open DSS.Proposition4Rate (kap Q)

/-! ## 1. The binomial series -/

/-- The binomial coefficient of (1 − u)^{−a}: (a)_n/n!. -/
def A (a : ℂ) (n : ℕ) : ℂ := (n ! : ℂ)⁻¹ * (ascPochhammer ℂ n).eval a

lemma choose_eq (a : ℂ) (n : ℕ) : Ring.choose (a + n - 1) n = A a n := by
  have h := Ring.descPochhammer_eq_factorial_smul_choose (a + n - 1) n
  rw [Polynomial.descPochhammer_smeval_eq_ascPochhammer, Polynomial.ascPochhammer_smeval_eq_eval,
    show a + n - 1 - n + 1 = a by ring, nsmul_eq_mul] at h
  rw [A, h, ← mul_assoc, inv_mul_cancel₀ (by exact_mod_cast n.factorial_ne_zero), one_mul]

lemma binom_series (a : ℂ) :
    HasFPowerSeriesOnBall (fun u => (1 - u) ^ (-a)) (FormalMultilinearSeries.ofScalars ℂ (A a)) 0 1 := by
  have h := one_div_one_sub_cpow_hasFPowerSeriesOnBall_zero a
  simp only [choose_eq] at h
  refine h.congr ?_
  intro u _
  simp [cpow_neg]

theorem binom_hasSum (a : ℂ) {u : ℂ} (hu : ‖u‖ < 1) :
    HasSum (fun n => A a n * u ^ n) ((1 - u) ^ (-a)) := by
  have h := (binom_series a).hasSum (y := u) (by
    rw [Metric.mem_eball, edist_zero_right, ← ofReal_norm, ENNReal.ofReal_lt_one]; exact hu)
  simpa [FormalMultilinearSeries.ofScalars_apply_eq, mul_comm] using h

theorem summable_A (a : ℂ) {r : ℝ} (hr0 : 0 ≤ r) (hr : r < 1) :
    Summable fun n => ‖A a n‖ * r ^ n := by
  set q : NNReal := ⟨r, hr0⟩
  have hq : (q : ENNReal) < (FormalMultilinearSeries.ofScalars ℂ (A a)).radius :=
    lt_of_lt_of_le (by rw [ENNReal.coe_lt_one_iff, ← NNReal.coe_lt_coe]; exact hr) (binom_series a).r_le
  refine ((FormalMultilinearSeries.ofScalars ℂ (A a)).summable_norm_mul_pow hq).congr fun n => ?_
  rw [FormalMultilinearSeries.ofScalars_norm]; rfl

/-! ## 2. Euler's integral -/

/-- The integrand of Euler's integral, t^{b−1}(1 − t)^{c−b−1}(1 − zt)^{−a}. -/
def eul (a b c z : ℂ) (t : ℝ) : ℂ := (t : ℂ) ^ (b - 1) * (1 - (t : ℂ)) ^ (c - b - 1) * (1 - z * t) ^ (-a)

lemma not_pole {b : ℂ} (hb : 0 < b.re) : ∀ k : ℕ, b ≠ -k := by
  intro k h
  have := congrArg Complex.re h
  simp at this
  linarith [(k.cast_nonneg : (0 : ℝ) ≤ k)]

lemma re_add_nat_pos {b : ℂ} (hb : 0 < b.re) (n : ℕ) : 0 < (b + n).re := by
  simp only [add_re, natCast_re]; positivity

lemma Gamma_add_nat_eq {b : ℂ} (hb : 0 < b.re) (n : ℕ) :
    Gamma (b + n) = Gamma b * (ascPochhammer ℂ n).eval b := by
  rw [← Gamma_add_nat_div_Gamma_eq b (not_pole hb), mul_div_cancel₀ _ (Gamma_ne_zero_of_re_pos hb)]

lemma poch_ne_zero {c : ℂ} (hc : 0 < c.re) (n : ℕ) : (ascPochhammer ℂ n).eval c ≠ 0 := by
  intro h
  have := Gamma_add_nat_eq hc n
  rw [h, mul_zero] at this
  exact Gamma_ne_zero_of_re_pos (re_add_nat_pos hc n) this

/-- The n-th term integrates to Γ(b)Γ(c − b)/Γ(c) times the n-th term of ₂F₁. -/
lemma beta_term (a : ℂ) {b c : ℂ} (z : ℂ) (hb : 0 < b.re) (hcb : 0 < (c - b).re) (n : ℕ) :
    ∫ t in Ioc (0 : ℝ) 1, A a n * z ^ n * ((t : ℂ) ^ ((b + n) - 1) * (1 - (t : ℂ)) ^ (c - b - 1)) =
      Gamma b * Gamma (c - b) / Gamma c * (ordinaryHypergeometricCoefficient a b c n * z ^ n) := by
  have hc : 0 < c.re := by have := add_pos hb hcb; simpa using this
  rw [integral_const_mul, ← intervalIntegral.integral_of_le zero_le_one]
  change A a n * z ^ n * betaIntegral (b + n) (c - b) = _
  rw [betaIntegral_eq_Gamma_mul_div _ _ (re_add_nat_pos hb n) hcb, show b + n + (c - b) = c + n by ring,
    Gamma_add_nat_eq hb, Gamma_add_nat_eq hc]
  have hG := Gamma_ne_zero_of_re_pos hc
  have hP := poch_ne_zero hc n
  simp only [A, ordinaryHypergeometricCoefficient]
  field_simp

theorem euler {a b c z : ℂ} (hz : ‖z‖ < 1) (hb : 0 < b.re) (hcb : 0 < (c - b).re) :
    ₂F₁ a b c z = Gamma c / (Gamma b * Gamma (c - b)) * ∫ t in (0 : ℝ)..1, eul a b c z t := by
  set g : ℝ → ℂ := fun t => (t : ℂ) ^ (b - 1) * (1 - (t : ℂ)) ^ (c - b - 1) with hg_def
  have hg : IntegrableOn g (Ioc 0 1) :=
    (intervalIntegrable_iff_integrableOn_Ioc_of_le zero_le_one).1 (betaIntegral_convergent hb hcb)
  have hsplit : ∀ t : ℝ, t ∈ Ioc (0 : ℝ) 1 → ∀ n : ℕ,
      A a n * z ^ n * ((t : ℂ) ^ ((b + n) - 1) * (1 - (t : ℂ)) ^ (c - b - 1)) = g t * (A a n * (z * t) ^ n) := by
    intro t ht n
    have ht0 : (t : ℂ) ≠ 0 := by exact_mod_cast ht.1.ne'
    rw [show (b + n) - 1 = (b - 1) + n by ring, cpow_add _ _ ht0, cpow_natCast, hg_def]
    ring
  clear_value g
  have key : HasSum (fun n => ∫ t in Ioc (0 : ℝ) 1,
      A a n * z ^ n * ((t : ℂ) ^ ((b + n) - 1) * (1 - (t : ℂ)) ^ (c - b - 1)))
      (∫ t in Ioc (0 : ℝ) 1, eul a b c z t) := by
    refine hasSum_integral_of_dominated_convergence (fun n t => ‖A a n‖ * ‖z‖ ^ n * ‖g t‖) ?_ ?_ ?_ ?_ ?_
    · intro n
      exact (((intervalIntegrable_iff_integrableOn_Ioc_of_le zero_le_one).1
        (betaIntegral_convergent (re_add_nat_pos hb n) hcb)).aestronglyMeasurable).const_mul _
    · intro n
      refine (ae_restrict_iff' measurableSet_Ioc).2 (Eventually.of_forall fun t ht => ?_)
      rw [hsplit t ht n]
      have h1 : ‖(t : ℂ)‖ ^ n ≤ 1 := by
        refine pow_le_one₀ (norm_nonneg _) ?_
        rw [Complex.norm_real, Real.norm_eq_abs, abs_of_pos ht.1]; exact ht.2
      have hzn : ‖A a n * (z * t) ^ n‖ ≤ ‖A a n‖ * ‖z‖ ^ n := by
        rw [norm_mul, norm_pow, norm_mul, mul_pow]
        have := mul_le_mul_of_nonneg_left h1 (pow_nonneg (norm_nonneg z) n)
        rw [mul_one] at this
        exact mul_le_mul_of_nonneg_left this (norm_nonneg _)
      calc ‖g t * (A a n * (z * t) ^ n)‖ = ‖A a n * (z * t) ^ n‖ * ‖g t‖ := by rw [norm_mul, mul_comm]
        _ ≤ ‖A a n‖ * ‖z‖ ^ n * ‖g t‖ := mul_le_mul_of_nonneg_right hzn (norm_nonneg _)
    · exact Eventually.of_forall fun t => (summable_A a (norm_nonneg z) hz).mul_right _
    · simp_rw [tsum_mul_right]
      exact hg.norm.const_mul _
    · refine (ae_restrict_iff' measurableSet_Ioc).2 (Eventually.of_forall fun t ht => ?_)
      have hzt : ‖z * t‖ < 1 := by
        rw [norm_mul, Complex.norm_real, Real.norm_eq_abs, abs_of_pos ht.1]
        nlinarith [norm_nonneg z, ht.2]
      have := (binom_hasSum a hzt).mul_left (g t)
      rw [show eul a b c z t = g t * (1 - z * t) ^ (-a) by simp only [eul, hg_def]]
      exact this.congr_fun fun n => hsplit t ht n
  simp_rw [beta_term a z hb hcb] at key
  have hc : 0 < c.re := by have := add_pos hb hcb; simpa using this
  have hK : Gamma b * Gamma (c - b) / Gamma c ≠ 0 :=
    div_ne_zero (mul_ne_zero (Gamma_ne_zero_of_re_pos hb) (Gamma_ne_zero_of_re_pos hcb))
      (Gamma_ne_zero_of_re_pos hc)
  have h2 := key.mul_left (Gamma b * Gamma (c - b) / Gamma c)⁻¹
  simp only [← mul_assoc, inv_mul_cancel₀ hK, one_mul] at h2
  have hF : ₂F₁ a b c z = ∑' n, ordinaryHypergeometricCoefficient a b c n * z ^ n := by
    rw [ordinaryHypergeometric, ordinaryHypergeometric_sum_eq]; rfl
  rw [hF, h2.tsum_eq, intervalIntegral.integral_of_le zero_le_one, inv_div]

/-! ## 3. The substitution 1 − t = e^{−2τ} -/

/-- The integrand after 1 − t = e^{−2τ}, without the Jacobian's factor 2. -/
def tauI (a b c z : ℂ) (τ : ℝ) : ℂ :=
  Complex.exp (-2 * (c - b) * τ) * (1 - Complex.exp (-2 * τ)) ^ (b - 1) * (1 - z + z * Complex.exp (-2 * τ)) ^ (-a)

lemma exp_real_cpow (r : ℝ) (w : ℂ) : Complex.exp r ^ w = Complex.exp (r * w) := by
  rw [cpow_def_of_ne_zero (Complex.exp_ne_zero _), Complex.log_exp (by simp [Real.pi_pos])
    (by simp [Real.pi_pos.le])]

lemma image_f : (fun τ : ℝ => 1 - Real.exp (-2 * τ)) '' Ioi 0 = Ioo 0 1 := by
  ext t
  simp only [mem_image, mem_Ioi, mem_Ioo]
  constructor
  · rintro ⟨τ, hτ, rfl⟩
    refine ⟨?_, ?_⟩
    · have : Real.exp (-2 * τ) < 1 := by rw [Real.exp_lt_one_iff]; linarith
      linarith
    · linarith [Real.exp_pos (-2 * τ)]
  · rintro ⟨h0, h1⟩
    refine ⟨-Real.log (1 - t) / 2, ?_, ?_⟩
    · have : Real.log (1 - t) < 0 := Real.log_neg (by linarith) (by linarith)
      linarith
    · rw [show -2 * (-Real.log (1 - t) / 2) = Real.log (1 - t) by ring, Real.exp_log (by linarith)]
      ring

lemma hasDerivAt_f (τ : ℝ) :
    HasDerivAt (fun τ : ℝ => 1 - Real.exp (-2 * τ)) (2 * Real.exp (-2 * τ)) τ := by
  have h : HasDerivAt (fun u : ℝ => -2 * u) (-2) τ := by
    simpa using (hasDerivAt_id τ).const_mul (-2 : ℝ)
  convert h.exp.const_sub 1 using 1; ring

lemma injOn_f : InjOn (fun τ : ℝ => 1 - Real.exp (-2 * τ)) (Ioi 0) := by
  intro u _ v _ h
  have h' : Real.exp (-2 * u) = Real.exp (-2 * v) := by simp only at h; linarith
  have := Real.exp_injective h'
  linarith

/-- Pointwise: the substituted integrand times the Jacobian 2e^{−2τ} is 2 tauI. -/
lemma subst_pt (a b c z : ℂ) (τ : ℝ) :
    |2 * Real.exp (-2 * τ)| • eul a b c z (1 - Real.exp (-2 * τ)) = 2 * tauI a b c z τ := by
  rw [abs_of_pos (by positivity), Complex.real_smul]
  simp only [eul, tauI]
  push_cast
  rw [show (1 : ℂ) - (1 - Complex.exp (-2 * τ)) = Complex.exp ((-2 * τ : ℝ) : ℂ) by push_cast; ring,
    exp_real_cpow, show (1 : ℂ) - z * (1 - Complex.exp (-2 * τ)) = 1 - z + z * Complex.exp (-2 * τ) by ring]
  have he : Complex.exp (-2 * (c - b) * τ) =
      Complex.exp (-2 * τ) * Complex.exp (((-2 * τ : ℝ) : ℂ) * (c - b - 1)) := by
    rw [← Complex.exp_add]; congr 1; push_cast; ring
  rw [he]; ring

theorem euler_tau (a b c z : ℂ) :
    ∫ t in (0 : ℝ)..1, eul a b c z t = 2 * ∫ τ in Ioi (0 : ℝ), tauI a b c z τ := by
  rw [intervalIntegral.integral_of_le zero_le_one, integral_Ioc_eq_integral_Ioo, ← image_f,
    integral_image_eq_integral_abs_deriv_smul measurableSet_Ioi
      (fun τ _ => (hasDerivAt_f τ).hasDerivWithinAt) injOn_f, ← integral_const_mul]
  exact integral_congr_ae (Eventually.of_forall fun τ => subst_pt a b c z τ)

/-! ## 4. Step (i) in the paper's notation -/

/-- P(κ) = Γ(κ)/(Γ(β)Γ(κ − β)). -/
def P (β κ : ℂ) : ℂ := Complex.Gamma κ / (Complex.Gamma β * Complex.Gamma (κ - β))

lemma Q_eq_P (β : ℂ) (ε : ℝ) :
    Q β ε = P β (kap ε) * ((2 * ε : ℝ) : ℂ) ^ β * ((1 + ε : ℝ) : ℂ) ^ (-β) * Complex.Gamma β := rfl

/-- G = e^{(2β−1)τ}(1 − e^{−2τ})^{β−1}(1 − z + ze^{−2τ})^{−α} with z = x², α = (1 + s)/2,
β = (2 + s)/2. -/
def G (x : ℝ) (s : ℂ) (τ : ℝ) : ℂ :=
  Complex.exp ((1 + s) * τ) * (1 - Complex.exp (-2 * τ)) ^ (s / 2) * w x τ ^ (-((1 + s) / 2))

lemma tauI_kap (x : ℝ) (s : ℂ) (ε : ℝ) (τ : ℝ) :
    tauI ((1 + s) / 2) ((2 + s) / 2) (kap ε) ((x : ℂ) ^ 2) τ = Complex.exp (-τ / ε) * G x s τ := by
  simp only [tauI, G, w, kap]
  rw [show (2 + s) / 2 - 1 = s / 2 by ring]
  have he : Complex.exp (-2 * ((((1 + 1 / ε) / 2 : ℝ)) - (2 + s) / 2) * τ) =
      Complex.exp (-τ / ε) * Complex.exp ((1 + s) * τ) := by
    rw [← Complex.exp_add]; congr 1; push_cast; field_simp; ring
  rw [he]; ring

/-- G = τ^{β−1}H on τ > 0, with row 8's H (`Hg`). -/
theorem G_eq_Hg {x : ℝ} (h0 : 0 < x) (h1 : x < 1) (s : ℂ) {τ : ℝ} (hτ : 0 < τ) :
    G x s τ = (τ : ℂ) ^ (s / 2) * Hg x s τ := by
  have he : Real.exp (-2 * τ) < 1 := by rw [Real.exp_lt_one_iff]; linarith
  have hz : 0 < 1 - x ^ 2 := by nlinarith
  have hq : 0 < 1 - Real.exp (-2 * τ) := by linarith
  have hw : 0 < 1 - x ^ 2 + x ^ 2 * Real.exp (-2 * τ) := by positivity
  have hq' : (1 : ℂ) - Complex.exp (-2 * τ) = ((1 - Real.exp (-2 * τ) : ℝ) : ℂ) := by push_cast; rfl
  have hw' : w x τ = ((1 - x ^ 2 + x ^ 2 * Real.exp (-2 * τ) : ℝ) : ℂ) := by simp only [w]; push_cast; rfl
  rw [G, Hg_real h0 h1 s hτ, hq', hw', cpow_def_of_ne_zero (by exact_mod_cast hq.ne'),
    cpow_def_of_ne_zero (by exact_mod_cast hw.ne'), cpow_def_of_ne_zero (by exact_mod_cast hτ.ne'),
    ← Complex.ofReal_log hq.le, ← Complex.ofReal_log hw.le, ← Complex.ofReal_log hτ.le,
    ← Complex.exp_add, ← Complex.exp_add, ← Complex.exp_add]
  congr 1; ring

/-- Step (i): y = x ₂F₁(α, β; κ; x²) = x P(κ) · 2∫₀^∞ e^{−τ/ε}G(τ) dτ for 0 < x < 1 and
0 < Re β < κ. -/
theorem y_tau {x : ℝ} (h0 : 0 < x) (h1 : x < 1) (s : ℂ) {ε : ℝ} (hβ : 0 < ((2 + s) / 2).re)
    (hκ : ((2 + s) / 2).re < kap ε) :
    (x : ℂ) * ₂F₁ ((1 + s) / 2) ((2 + s) / 2) (kap ε : ℂ) ((x : ℂ) ^ 2) =
      x * P ((2 + s) / 2) (kap ε) * (2 * ∫ τ in Ioi (0 : ℝ), Complex.exp (-τ / ε) * G x s τ) := by
  have hz : ‖(x : ℂ) ^ 2‖ < 1 := by
    rw [norm_pow, Complex.norm_real, Real.norm_eq_abs, abs_of_pos h0]; nlinarith
  have hcb : 0 < ((kap ε : ℂ) - (2 + s) / 2).re := by rw [sub_re, ofReal_re]; linarith
  rw [euler hz hβ hcb, euler_tau]
  simp_rw [tauI_kap]
  rw [P, mul_assoc]

/-! ## 5. Controls -/

/-- Control: without the Jacobian's factor 2 the τ form is false (a = 0, b = 1, c = 2, z = 0, where the integral
over (0, 1) is 1). -/
theorem control_two :
    ¬ ∀ a b c z : ℂ, ∫ t in (0 : ℝ)..1, eul a b c z t = ∫ τ in Ioi (0 : ℝ), tauI a b c z τ := by
  intro h
  have h1 := h 0 1 2 0
  have h2 := euler_tau 0 1 2 0
  have hI : ∫ t in (0 : ℝ)..1, eul 0 1 2 0 t = 1 := by
    simp only [eul]; norm_num
  rw [hI] at h1 h2
  rw [← h1] at h2
  norm_num at h2

/-- Control: Euler's formula needs Re(c − b) > 0; at a = 0, b = c = 1, z = 0 the left side is 1 and the right side
is 0, since Γ(0) = 0 in Mathlib (and ∫₀¹ (1 − t)^{−1} dt diverges). -/
theorem control_hcb : ¬ ∀ a b c z : ℂ, ‖z‖ < 1 → 0 < b.re →
    ₂F₁ a b c z = Gamma c / (Gamma b * Gamma (c - b)) * ∫ t in (0 : ℝ)..1, eul a b c z t := by
  intro h
  have h1 := h 0 1 1 0 (by simp) (by simp)
  rw [ordinaryHypergeometric_zero, sub_self, Complex.Gamma_zero] at h1
  simp at h1

/-- Control: the binomial series sums to (1 − u)^{−a}, not (1 + u)^{−a} (a = 1, u = 1/2: 2 against 2/3). -/
theorem control_sign : ¬ ∀ (a u : ℂ), ‖u‖ < 1 → HasSum (fun n => A a n * u ^ n) ((1 + u) ^ (-a)) := by
  intro h
  have hu : ‖(1 / 2 : ℂ)‖ < 1 := by norm_num
  have h1 := (h 1 (1 / 2) hu).unique (binom_hasSum 1 hu)
  rw [cpow_neg_one, cpow_neg_one] at h1
  norm_num at h1

end DSS.Proposition4Euler

end
