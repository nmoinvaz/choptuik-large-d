import DSS.HorizonRate

/-!
# From the slope to the field at the Cauchy horizon (#1329; proof/FORMAL.md row 114)

The note's sentence: "near the horizon the field has a part (distance)^(1 + ε)". This file proves the integral statement
behind it, and chains it with the ODE statements of `HorizonExponent.lean`, `HorizonRate.lean`.

**The derivation** (checked with sympy in `review/derive_leanhorizon2.py` from the definitions of `solver/cauchy/equations.py`:
metric `−2 f du dv + r² dΩ`, `s = ln (r/(−u))`, `τ = −ln (−u)`, `K = r/(u ∂ᵤ r)`, `p`, `m` the slopes `r ∂φ/∂r` along the outgoing and
the ingoing ray). Along an ingoing ray (`v = const`), `dτ = −du/u`, so

    d ln r = (∂ᵤ r / r) du = −(u ∂ᵤ r / r) dτ = −dτ/K,         dφ = m d ln r = −(m/K) dτ,         ds = (1 − 1/K) dτ.

So with `K(τ)`, `m(τ)` taken on the ray, `ln r` decreases with `τ`, and its limit `ℓ∞` exists when `1/K` is integrable. The
distance to the horizon in `ln r` is `y(τ) = ln r − ℓ∞ = ∫_τ^∞ dτ'/K`, and `φ(τ) − φ∞ = ∫_τ^∞ (m/K) dτ'` (`ftc_tail`).

**Which line each statement is on.** `HorizonExponent.lean`, `HorizonRate.lean` are statements on a line `τ = const`, `s → ∞`
(the limit functions `g_per`, `p_per`, `m_P` are periodic in `s` there, being functions of `ln r = s − τ` alone). The field
statements are on an ingoing ray, where `s = τ + ln r → ∞` together with `τ` while `ln r → ℓ∞`. The step between them needs
the constants of the line statements to be the same on every line (the data are periodic in `τ`, and `HorizonRate.lean` has
explicit constants for this), and that the ray stays at `ln r ≥ ℓ_lo` (`hℓlo` of `horizon_field`).

* `ftc_tail`: `φ' = −h` and `h` integrable on `(τ₀, ∞)` give `φ(τ) − φ∞ = ∫_τ^∞ h`.
* `dist_bounds`, `dist_K_bounds` (distance): if `c₁ exp (a τ) ≤ K ≤ c₂ exp (a τ)` for `τ ≥ τ₀`, `a > 0`, then
  `c₁/(a c₂) · 1/K ≤ y ≤ c₂/(a c₁) · 1/K`.
* `field_upper`, `field_lower` (the exponent): `|μ| ≤ C K^(−ε)`, `ε > −1` give `|∫_τ^∞ μ/K| ≤ C' y^(1+ε)`; with `μ` of one
  sign and `|μ| ≥ c K^(−ε)` also `≥ c' y^(1+ε)`. The condition `ε > −1` is needed: for `ε = −1`, `μ = K` gives `μ/K = 1`, not integrable.
* `horizon_field` (capstone): chains `horizon_exponent` (`1 + ε = (D − 2)/(2 (1 − x))`, mean of `g_per` = x), `rate_K_bounds`,
  `w_limit` (items 2, 3) and the two above. Its named hypotheses are listed in its docstring.
-/

namespace DSS.HorizonField

open Set Filter Topology MeasureTheory Real intervalIntegral DSS.HorizonExponent DSS.HorizonPerturbed DSS.HorizonRate

noncomputable section

/-- `∫_{(τ, ∞)} exp (−β t) = exp (−β τ)/β`. -/
theorem exp_tail {β : ℝ} (hβ : 0 < β) (τ : ℝ) :
    ∫ t in Ioi τ, Real.exp (-β * t) = Real.exp (-β * τ) / β := by
  rw [integral_exp_mul_Ioi (by linarith) τ]
  field_simp

/-- A function dominated by `R exp (−β t)` on `(τ, ∞)` (and measurable there) is integrable. -/
theorem integrable_of_exp_dom {h : ℝ → ℝ} {R β τ : ℝ} (hβ : 0 < β) (hm : ContinuousOn h (Ioi τ))
    (hb : ∀ t, τ < t → |h t| ≤ R * Real.exp (-β * t)) : IntegrableOn h (Ioi τ) := by
  have h1 : IntegrableOn (fun t => R * Real.exp ((-β) * t)) (Ioi τ) :=
    (integrableOn_exp_mul_Ioi (by linarith) τ).const_mul _
  refine Integrable.mono' h1 (hm.aestronglyMeasurable measurableSet_Ioi) ?_
  refine (ae_restrict_iff' measurableSet_Ioi).2 (Filter.Eventually.of_forall fun t ht => ?_)
  rw [Real.norm_eq_abs]
  exact hb t ht

/-- The derivation: `φ' = −h` with `h` integrable on `(τ₀, ∞)` gives a limit `φ∞` and `φ(τ) − φ∞ = ∫_τ^∞ h`. -/
theorem ftc_tail {ph h : ℝ → ℝ} {τ₀ : ℝ} (hph : ∀ t, τ₀ ≤ t → HasDerivAt ph (-h t) t)
    (hint : IntegrableOn h (Ioi τ₀)) :
    ∃ phI : ℝ, Tendsto ph atTop (𝓝 phI) ∧ ∀ τ, τ₀ ≤ τ → ph τ - phI = ∫ t in Ioi τ, h t := by
  have hd : ∀ x ∈ Ioi τ₀, HasDerivAt ph (-h x) x := fun x hx => hph x (le_of_lt hx)
  have hint' : IntegrableOn (fun t => -h t) (Ioi τ₀) := hint.neg
  have hlim := tendsto_limUnder_of_hasDerivAt_of_integrableOn_Ioi hd hint'
  refine ⟨atTop.limUnder ph, hlim, fun τ hτ => ?_⟩
  have hi : IntegrableOn (fun t => -h t) (Ioi τ) := hint'.mono_set (Ioi_subset_Ioi hτ)
  have := integral_Ioi_of_hasDerivAt_of_tendsto (f := ph) (f' := fun t => -h t) (a := τ)
    (hph τ hτ).continuousAt.continuousWithinAt
    (fun x hx => hph x (hτ.trans (le_of_lt hx))) hi hlim
  rw [MeasureTheory.integral_neg] at this
  linarith

section Dist

variable {K : ℝ → ℝ} {c₁ c₂ a τ₀ : ℝ}

theorem K_pos_of_lo (hc₁ : 0 < c₁) (hlo : ∀ τ, τ₀ ≤ τ → c₁ * Real.exp (a * τ) ≤ K τ) {τ : ℝ} (hτ : τ₀ ≤ τ) :
    0 < K τ := lt_of_lt_of_le (by positivity) (hlo τ hτ)

/-- `1/K` is integrable on `(τ, ∞)`, and `∫_τ^∞ 1/K` lies between `exp (−a τ)/(a c₂)` and `exp (−a τ)/(a c₁)`. -/
theorem dist_bounds (hc₁ : 0 < c₁) (ha : 0 < a) (hKc : ContinuousOn K (Ici τ₀))
    (hlo : ∀ τ, τ₀ ≤ τ → c₁ * Real.exp (a * τ) ≤ K τ) (hhi : ∀ τ, τ₀ ≤ τ → K τ ≤ c₂ * Real.exp (a * τ))
    {τ : ℝ} (hτ : τ₀ ≤ τ) :
    IntegrableOn (fun t => 1 / K t) (Ioi τ) ∧
      1 / (a * c₂) * Real.exp (-a * τ) ≤ ∫ t in Ioi τ, 1 / K t ∧
      ∫ t in Ioi τ, 1 / K t ≤ 1 / (a * c₁) * Real.exp (-a * τ) := by
  have hKp : ∀ t, τ₀ ≤ t → 0 < K t := fun t ht => K_pos_of_lo hc₁ hlo ht
  have hc₂ : 0 < c₂ := by
    have := (hlo τ₀ le_rfl).trans (hhi τ₀ le_rfl)
    nlinarith [Real.exp_pos (a * τ₀), mul_pos hc₁ (Real.exp_pos (a * τ₀))]
  have hcont : ContinuousOn (fun t => 1 / K t) (Ioi τ) :=
    (continuousOn_const.div (hKc.mono (Ioi_subset_Ici hτ)) (fun t ht => (hKp t (hτ.trans (le_of_lt ht))).ne'))
  have hup : ∀ t, τ < t → |1 / K t| ≤ 1 / c₁ * Real.exp (-a * t) := by
    intro t ht
    have hk := hKp t (hτ.trans (le_of_lt ht))
    rw [abs_of_pos (by positivity)]
    have h1 := hlo t (hτ.trans (le_of_lt ht))
    have : 1 / K t ≤ 1 / (c₁ * Real.exp (a * t)) := one_div_le_one_div_of_le (by positivity) h1
    refine this.trans (le_of_eq ?_)
    rw [neg_mul, Real.exp_neg]; field_simp
  have hint := integrable_of_exp_dom ha hcont hup
  refine ⟨hint, ?_, ?_⟩
  · have h2 : IntegrableOn (fun t => 1 / c₂ * Real.exp ((-a) * t)) (Ioi τ) :=
      (integrableOn_exp_mul_Ioi (by linarith) τ).const_mul _
    have := setIntegral_mono_on h2 hint measurableSet_Ioi (fun t ht => by
      have hk := hKp t (hτ.trans (le_of_lt ht))
      have h1 := hhi t (hτ.trans (le_of_lt ht))
      have : 1 / (c₂ * Real.exp (a * t)) ≤ 1 / K t := one_div_le_one_div_of_le hk h1
      refine le_trans (le_of_eq ?_) this
      rw [neg_mul, Real.exp_neg]; field_simp)
    rw [MeasureTheory.integral_const_mul, exp_tail ha] at this
    refine le_trans (le_of_eq ?_) this
    field_simp
  · have h2 : IntegrableOn (fun t => 1 / c₁ * Real.exp ((-a) * t)) (Ioi τ) :=
      (integrableOn_exp_mul_Ioi (by linarith) τ).const_mul _
    have := setIntegral_mono_on hint h2 measurableSet_Ioi (fun t ht => by
      have := hup t ht
      rwa [abs_of_pos (by have := hKp t (hτ.trans (le_of_lt ht)); positivity)] at this)
    rw [MeasureTheory.integral_const_mul, exp_tail ha] at this
    refine this.trans (le_of_eq ?_)
    field_simp

/-- The distance `y(τ) = ∫_τ^∞ 1/K` is between `c₁/(a c₂) · 1/K(τ)` and `c₂/(a c₁) · 1/K(τ)`. -/
theorem dist_K_bounds (hc₁ : 0 < c₁) (ha : 0 < a) (hKc : ContinuousOn K (Ici τ₀))
    (hlo : ∀ τ, τ₀ ≤ τ → c₁ * Real.exp (a * τ) ≤ K τ) (hhi : ∀ τ, τ₀ ≤ τ → K τ ≤ c₂ * Real.exp (a * τ))
    {τ : ℝ} (hτ : τ₀ ≤ τ) :
    c₁ / (a * c₂) * (1 / K τ) ≤ ∫ t in Ioi τ, 1 / K t ∧
      ∫ t in Ioi τ, 1 / K t ≤ c₂ / (a * c₁) * (1 / K τ) := by
  obtain ⟨-, h1, h2⟩ := dist_bounds hc₁ ha hKc hlo hhi hτ
  have hk := K_pos_of_lo hc₁ hlo hτ
  have hc₂ : 0 < c₂ := by
    have := (hlo τ₀ le_rfl).trans (hhi τ₀ le_rfl)
    nlinarith [Real.exp_pos (a * τ₀), mul_pos hc₁ (Real.exp_pos (a * τ₀))]
  have e1 : c₁ * Real.exp (a * τ) ≤ K τ := hlo τ hτ
  have e2 : K τ ≤ c₂ * Real.exp (a * τ) := hhi τ hτ
  have eneg : Real.exp (-a * τ) = (Real.exp (a * τ))⁻¹ := by rw [neg_mul, Real.exp_neg]
  have ep := Real.exp_pos (a * τ)
  constructor
  · refine le_trans ?_ h1
    have : c₁ / K τ ≤ Real.exp (-a * τ) := by
      rw [eneg, ← one_div, div_le_div_iff₀ hk ep]; linarith
    calc c₁ / (a * c₂) * (1 / K τ) = 1 / (a * c₂) * (c₁ / K τ) := by field_simp
      _ ≤ _ := mul_le_mul_of_nonneg_left this (by positivity)
  · refine h2.trans ?_
    have : Real.exp (-a * τ) ≤ c₂ / K τ := by
      rw [eneg, ← one_div, div_le_div_iff₀ ep hk]; linarith
    calc 1 / (a * c₁) * Real.exp (-a * τ) ≤ 1 / (a * c₁) * (c₂ / K τ) :=
          mul_le_mul_of_nonneg_left this (by positivity)
      _ = c₂ / (a * c₁) * (1 / K τ) := by field_simp

end Dist

section Field

variable {K μ : ℝ → ℝ} {c₁ c₂ a τ₀ : ℝ}

/-- `K^(−q)` lies between `c₂^(−q) exp (−a q t)` and `c₁^(−q) exp (−a q t)` for `q ≥ 0`. -/
theorem Kpow_bounds (hc₁ : 0 < c₁) (hc₂ : 0 < c₂) {q : ℝ} (hq : 0 ≤ q)
    (hlo : ∀ τ, τ₀ ≤ τ → c₁ * Real.exp (a * τ) ≤ K τ) (hhi : ∀ τ, τ₀ ≤ τ → K τ ≤ c₂ * Real.exp (a * τ))
    {t : ℝ} (ht : τ₀ ≤ t) :
    c₂ ^ (-q) * Real.exp (-(a * q) * t) ≤ K t ^ (-q) ∧ K t ^ (-q) ≤ c₁ ^ (-q) * Real.exp (-(a * q) * t) := by
  have hk := K_pos_of_lo hc₁ hlo ht
  have e1 : (c₁ * Real.exp (a * t)) ^ (-q) = c₁ ^ (-q) * Real.exp (-(a * q) * t) := by
    rw [Real.mul_rpow hc₁.le (Real.exp_pos _).le, ← Real.exp_mul]; congr 2; ring
  have e2 : (c₂ * Real.exp (a * t)) ^ (-q) = c₂ ^ (-q) * Real.exp (-(a * q) * t) := by
    rw [Real.mul_rpow hc₂.le (Real.exp_pos _).le, ← Real.exp_mul]; congr 2; ring
  constructor
  · rw [← e2]
    exact Real.rpow_le_rpow_of_nonpos hk (hhi t ht) (by linarith)
  · rw [← e1]
    exact Real.rpow_le_rpow_of_nonpos (by positivity) (hlo t ht) (by linarith)

theorem K_div_pow {K0 ε : ℝ} (hK : 0 < K0) : K0 ^ (-ε) / K0 = K0 ^ (-(1 + ε)) := by
  have : K0 ^ (-(1 + ε)) = K0 ^ (-ε) * K0 ^ (-1 : ℝ) := by
    rw [← Real.rpow_add hK]; congr 1; ring
  rw [this, Real.rpow_neg_one, div_eq_mul_inv]

/-- The exponent of the field, upper bound. With `y(τ) = ∫_τ^∞ 1/K`, `ε > −1` and `|μ| ≤ Cμ K^(−ε)`: `μ/K` is integrable on
`(τ, ∞)` and `|∫_τ^∞ μ/K| ≤ ∫_τ^∞ |μ/K| ≤ C' y^(1 + ε)`. -/
theorem field_upper {Cμ ε : ℝ} (hc₁ : 0 < c₁) (ha : 0 < a) (hε : -1 < ε) (hCμ : 0 ≤ Cμ)
    (hKc : ContinuousOn K (Ici τ₀)) (hμc : ContinuousOn μ (Ici τ₀))
    (hlo : ∀ τ, τ₀ ≤ τ → c₁ * Real.exp (a * τ) ≤ K τ) (hhi : ∀ τ, τ₀ ≤ τ → K τ ≤ c₂ * Real.exp (a * τ))
    (hμ : ∀ τ, τ₀ ≤ τ → |μ τ| ≤ Cμ * K τ ^ (-ε)) {τ : ℝ} (hτ : τ₀ ≤ τ) :
    IntegrableOn (fun t => μ t / K t) (Ioi τ) ∧
      ∫ t in Ioi τ, |μ t / K t| ≤
        Cμ * c₁ ^ (-(1 + ε)) / (a * (1 + ε)) / (1 / (a * c₂)) ^ (1 + ε) * (∫ t in Ioi τ, 1 / K t) ^ (1 + ε) ∧
      |∫ t in Ioi τ, μ t / K t| ≤
        Cμ * c₁ ^ (-(1 + ε)) / (a * (1 + ε)) / (1 / (a * c₂)) ^ (1 + ε) * (∫ t in Ioi τ, 1 / K t) ^ (1 + ε) := by
  have hq : 0 < 1 + ε := by linarith
  have hc₂ : 0 < c₂ := by
    have := (hlo τ₀ le_rfl).trans (hhi τ₀ le_rfl)
    nlinarith [Real.exp_pos (a * τ₀), mul_pos hc₁ (Real.exp_pos (a * τ₀))]
  have hKp : ∀ t, τ₀ ≤ t → 0 < K t := fun t ht => K_pos_of_lo hc₁ hlo ht
  have hpt : ∀ t, τ < t → |μ t / K t| ≤ Cμ * c₁ ^ (-(1 + ε)) * Real.exp (-(a * (1 + ε)) * t) := by
    intro t ht
    have ht0 := hτ.trans (le_of_lt ht)
    have hk := hKp t ht0
    rw [abs_div, abs_of_pos hk]
    have h1 : |μ t| / K t ≤ Cμ * K t ^ (-ε) / K t := div_le_div_of_nonneg_right (hμ t ht0) hk.le
    have h2 : Cμ * K t ^ (-ε) / K t = Cμ * K t ^ (-(1 + ε)) := by rw [mul_div_assoc, K_div_pow hk]
    have h3 := (Kpow_bounds hc₁ hc₂ hq.le hlo hhi ht0).2
    calc |μ t| / K t ≤ Cμ * K t ^ (-(1 + ε)) := h1.trans (le_of_eq h2)
      _ ≤ Cμ * (c₁ ^ (-(1 + ε)) * Real.exp (-(a * (1 + ε)) * t)) := mul_le_mul_of_nonneg_left h3 hCμ
      _ = _ := by ring
  have hcont : ContinuousOn (fun t => μ t / K t) (Ioi τ) :=
    (hμc.mono (Ioi_subset_Ici hτ)).div (hKc.mono (Ioi_subset_Ici hτ))
      (fun t ht => (hKp t (hτ.trans (le_of_lt ht))).ne')
  have hbeta : 0 < a * (1 + ε) := by positivity
  have hint : IntegrableOn (fun t => μ t / K t) (Ioi τ) := by
    refine integrable_of_exp_dom hbeta hcont hpt
  have hint' : IntegrableOn (fun t => |μ t / K t|) (Ioi τ) := hint.abs
  have hbound : ∫ t in Ioi τ, |μ t / K t| ≤
      Cμ * c₁ ^ (-(1 + ε)) / (a * (1 + ε)) * Real.exp (-(a * (1 + ε)) * τ) := by
    have h2 : IntegrableOn (fun t => Cμ * c₁ ^ (-(1 + ε)) * Real.exp ((-(a * (1 + ε))) * t)) (Ioi τ) :=
      (integrableOn_exp_mul_Ioi (by linarith) τ).const_mul _
    have := setIntegral_mono_on hint' h2 measurableSet_Ioi (fun t ht => hpt t ht)
    rw [MeasureTheory.integral_const_mul, exp_tail hbeta] at this
    refine this.trans (le_of_eq ?_)
    field_simp
  obtain ⟨-, hy1, -⟩ := dist_bounds hc₁ ha hKc hlo hhi hτ
  have hy0 : 0 ≤ 1 / (a * c₂) * Real.exp (-a * τ) := by positivity
  have hyq : (1 / (a * c₂)) ^ (1 + ε) * Real.exp (-(a * (1 + ε)) * τ) ≤ (∫ t in Ioi τ, 1 / K t) ^ (1 + ε) := by
    have := Real.rpow_le_rpow hy0 hy1 hq.le
    refine le_trans (le_of_eq ?_) this
    rw [Real.mul_rpow (by positivity) (Real.exp_pos _).le, ← Real.exp_mul]; congr 2; ring
  have hD : 0 < (1 / (a * c₂)) ^ (1 + ε) := Real.rpow_pos_of_pos (by positivity) _
  have hfin : ∫ t in Ioi τ, |μ t / K t| ≤
      Cμ * c₁ ^ (-(1 + ε)) / (a * (1 + ε)) / (1 / (a * c₂)) ^ (1 + ε) * (∫ t in Ioi τ, 1 / K t) ^ (1 + ε) := by
    refine hbound.trans ?_
    have hnn : 0 ≤ Cμ * c₁ ^ (-(1 + ε)) / (a * (1 + ε)) := by
      have : 0 < c₁ ^ (-(1 + ε)) := Real.rpow_pos_of_pos hc₁ _
      positivity
    calc Cμ * c₁ ^ (-(1 + ε)) / (a * (1 + ε)) * Real.exp (-(a * (1 + ε)) * τ)
        = Cμ * c₁ ^ (-(1 + ε)) / (a * (1 + ε)) / (1 / (a * c₂)) ^ (1 + ε) *
          ((1 / (a * c₂)) ^ (1 + ε) * Real.exp (-(a * (1 + ε)) * τ)) := by field_simp
      _ ≤ _ := mul_le_mul_of_nonneg_left hyq (by positivity)
  refine ⟨hint, hfin, ?_⟩
  have := MeasureTheory.norm_integral_le_integral_norm (μ := volume.restrict (Ioi τ)) (fun t => μ t / K t)
  simp only [Real.norm_eq_abs] at this
  exact this.trans hfin

/-- If `μ` has one sign, `|∫_τ^∞ μ/K| = ∫_τ^∞ |μ/K|`. -/
theorem abs_int_eq_int_abs (hK : ∀ t, τ₀ ≤ t → 0 < K t)
    (hs : (∀ t, τ₀ ≤ t → 0 ≤ μ t) ∨ (∀ t, τ₀ ≤ t → μ t ≤ 0)) {τ : ℝ} (hτ : τ₀ ≤ τ) :
    |∫ t in Ioi τ, μ t / K t| = ∫ t in Ioi τ, |μ t / K t| := by
  rcases hs with h | h
  · have e : ∫ t in Ioi τ, |μ t / K t| = ∫ t in Ioi τ, μ t / K t :=
      setIntegral_congr_fun measurableSet_Ioi (fun t ht => by
        have ht0 := hτ.trans (le_of_lt ht)
        exact abs_of_nonneg (div_nonneg (h t ht0) (hK t ht0).le))
    rw [e]
    exact abs_of_nonneg (setIntegral_nonneg measurableSet_Ioi (fun t ht => by
      have ht0 := hτ.trans (le_of_lt ht)
      exact div_nonneg (h t ht0) (hK t ht0).le))
  · have e : ∫ t in Ioi τ, |μ t / K t| = -∫ t in Ioi τ, μ t / K t := by
      rw [← MeasureTheory.integral_neg]
      exact setIntegral_congr_fun measurableSet_Ioi (fun t ht => by
        have ht0 := hτ.trans (le_of_lt ht)
        rw [abs_of_nonpos (div_nonpos_of_nonpos_of_nonneg (h t ht0) (hK t ht0).le)])
    rw [e]
    refine abs_of_nonpos (setIntegral_nonpos measurableSet_Ioi (fun t ht => ?_))
    have ht0 := hτ.trans (le_of_lt ht)
    exact div_nonpos_of_nonpos_of_nonneg (h t ht0) (hK t ht0).le

/-- The exponent of the field, lower bound: with also `μ` of one sign and `cμ K^(−ε) ≤ |μ|`, `|∫_τ^∞ μ/K| ≥ c' y^(1 + ε)`. -/
theorem field_lower {Cμ cμ ε : ℝ} (hc₁ : 0 < c₁) (ha : 0 < a) (hε : -1 < ε) (hCμ : 0 ≤ Cμ) (hcμ : 0 ≤ cμ)
    (hKc : ContinuousOn K (Ici τ₀)) (hμc : ContinuousOn μ (Ici τ₀))
    (hlo : ∀ τ, τ₀ ≤ τ → c₁ * Real.exp (a * τ) ≤ K τ) (hhi : ∀ τ, τ₀ ≤ τ → K τ ≤ c₂ * Real.exp (a * τ))
    (hμ : ∀ τ, τ₀ ≤ τ → |μ τ| ≤ Cμ * K τ ^ (-ε)) (hμl : ∀ τ, τ₀ ≤ τ → cμ * K τ ^ (-ε) ≤ |μ τ|)
    (hs : (∀ t, τ₀ ≤ t → 0 ≤ μ t) ∨ (∀ t, τ₀ ≤ t → μ t ≤ 0)) {τ : ℝ} (hτ : τ₀ ≤ τ) :
    cμ * c₂ ^ (-(1 + ε)) / (a * (1 + ε)) / (1 / (a * c₁)) ^ (1 + ε) * (∫ t in Ioi τ, 1 / K t) ^ (1 + ε) ≤
      |∫ t in Ioi τ, μ t / K t| := by
  have hq : 0 < 1 + ε := by linarith
  have hc₂ : 0 < c₂ := by
    have := (hlo τ₀ le_rfl).trans (hhi τ₀ le_rfl)
    nlinarith [Real.exp_pos (a * τ₀), mul_pos hc₁ (Real.exp_pos (a * τ₀))]
  have hKp : ∀ t, τ₀ ≤ t → 0 < K t := fun t ht => K_pos_of_lo hc₁ hlo ht
  obtain ⟨hint, -, -⟩ := field_upper hc₁ ha hε hCμ hKc hμc hlo hhi hμ hτ
  have hint' : IntegrableOn (fun t => |μ t / K t|) (Ioi τ) := hint.abs
  rw [abs_int_eq_int_abs hKp hs hτ]
  have hbeta : 0 < a * (1 + ε) := by positivity
  have h2 : IntegrableOn (fun t => cμ * c₂ ^ (-(1 + ε)) * Real.exp ((-(a * (1 + ε))) * t)) (Ioi τ) :=
    (integrableOn_exp_mul_Ioi (by linarith) τ).const_mul _
  have hlow := setIntegral_mono_on h2 hint' measurableSet_Ioi (fun t ht => by
    have ht0 := hτ.trans (le_of_lt ht)
    have hk := hKp t ht0
    rw [abs_div, abs_of_pos hk]
    have h1 : cμ * K t ^ (-ε) / K t ≤ |μ t| / K t := div_le_div_of_nonneg_right (hμl t ht0) hk.le
    have h3 : cμ * K t ^ (-ε) / K t = cμ * K t ^ (-(1 + ε)) := by rw [mul_div_assoc, K_div_pow hk]
    have h4 := (Kpow_bounds hc₁ hc₂ hq.le hlo hhi ht0).1
    calc cμ * c₂ ^ (-(1 + ε)) * Real.exp (-(a * (1 + ε)) * t)
        = cμ * (c₂ ^ (-(1 + ε)) * Real.exp (-(a * (1 + ε)) * t)) := by ring
      _ ≤ cμ * K t ^ (-(1 + ε)) := mul_le_mul_of_nonneg_left h4 hcμ
      _ ≤ _ := by rw [← h3]; exact h1)
  rw [MeasureTheory.integral_const_mul, exp_tail hbeta] at hlow
  obtain ⟨-, -, hy2⟩ := dist_bounds hc₁ ha hKc hlo hhi hτ
  have hy0 : 0 ≤ ∫ t in Ioi τ, 1 / K t :=
    setIntegral_nonneg measurableSet_Ioi (fun t ht => by
      have := hKp t (hτ.trans (le_of_lt ht)); positivity)
  have hyq : (∫ t in Ioi τ, 1 / K t) ^ (1 + ε) ≤ (1 / (a * c₁)) ^ (1 + ε) * Real.exp (-(a * (1 + ε)) * τ) := by
    have := Real.rpow_le_rpow hy0 hy2 hq.le
    refine this.trans (le_of_eq ?_)
    rw [Real.mul_rpow (by positivity) (Real.exp_pos _).le, ← Real.exp_mul]; congr 2; ring
  have hD : 0 < (1 / (a * c₁)) ^ (1 + ε) := Real.rpow_pos_of_pos (by positivity) _
  have hnn : 0 ≤ cμ * c₂ ^ (-(1 + ε)) / (a * (1 + ε)) := by
    have : 0 < c₂ ^ (-(1 + ε)) := Real.rpow_pos_of_pos hc₂ _
    positivity
  calc cμ * c₂ ^ (-(1 + ε)) / (a * (1 + ε)) / (1 / (a * c₁)) ^ (1 + ε) * (∫ t in Ioi τ, 1 / K t) ^ (1 + ε)
      ≤ cμ * c₂ ^ (-(1 + ε)) / (a * (1 + ε)) / (1 / (a * c₁)) ^ (1 + ε) *
          ((1 / (a * c₁)) ^ (1 + ε) * Real.exp (-(a * (1 + ε)) * τ)) :=
        mul_le_mul_of_nonneg_left hyq (by positivity)
    _ = cμ * c₂ ^ (-(1 + ε)) * (Real.exp (-(a * (1 + ε)) * τ) / (a * (1 + ε))) := by field_simp
    _ ≤ _ := hlow

/-- A continuous function without a zero on `[τ₁, ∞)` keeps one sign there. -/
theorem const_sign {μ : ℝ → ℝ} {τ₁ : ℝ} (hc : ContinuousOn μ (Ici τ₁)) (hne : ∀ t, τ₁ ≤ t → μ t ≠ 0) :
    (∀ t, τ₁ ≤ t → 0 ≤ μ t) ∨ (∀ t, τ₁ ≤ t → μ t ≤ 0) := by
  rcases lt_or_gt_of_ne (hne τ₁ le_rfl) with h | h
  · right
    intro t ht
    by_contra hpos
    push Not at hpos
    have hcI : ContinuousOn μ (Icc τ₁ t) := hc.mono (fun x hx => hx.1)
    obtain ⟨c, hc', hc0⟩ := intermediate_value_Icc ht hcI ⟨h.le, hpos.le⟩
    exact hne c hc'.1 hc0
  · left
    intro t ht
    by_contra hneg
    push Not at hneg
    have hcI : ContinuousOn μ (Icc τ₁ t) := hc.mono (fun x hx => hx.1)
    obtain ⟨c, hc', hc0⟩ := intermediate_value_Icc' ht hcI ⟨hneg.le, h.le⟩
    exact hne c hc'.1 hc0

/-- Item 5, the capstone: from the limit system on every line `τ = const` to the exponent of the field along an ingoing ray.

**Lines** (`τ ≥ τ₀`; `γ τ`, `pP τ`, `b τ` the limit functions of the line, `g τ`, `p τ`, `K τ`, `m τ` the solution, `s ≥ 0`):
the hypotheses of `horizon_exponent` for the limit system (`hT … hbd`, `hxdef`), with `x < 1` (`hx`, a number of the note); the
solution satisfies the equations of the note on `s ≥ 0` (`hK`, `hm`) with `K = 1` on the past cone (`hKcone`); the same constants on
every line (`B` bounds `Pf`, `C` the rate, `c`, `a` the growth, `Bm` bounds the periodic solution `mP τ` of the limit equation,
`W₀` bounds the data on the cone); the rate `|g − γ|, |p − pP| ≤ C/K` (`hrate`, `hratep`); the growth `K ≥ c exp (a s)` (`hgrow`,
see `HorizonRate.lean` for why a rate alone is not enough).

**Uniformity in `τ`.** `B, C, c, a, Bm, W₀, A₀` and `K = 1` on the cone do not depend on `τ`. For the real solution every function is
periodic in `τ` with the period of the echo (discrete self-similarity) and continuous, so the constants of one period serve every
line; that is assumed here (`hB`, `hBm`, `hW₀`, `hA`, ...), not proved. The statements of `HorizonRate.lean` carry explicit
constants (`rate_K_bounds`, `E_K_bounds`, `w_limit`) so that they are the same on every such line.

**The free part** `m − mP` has, on each line, the limit `A τ` of `(m − mP)/E` (`hAlim`, the number of `w_limit`), and `A ≠ 0`
uniformly: `|A τ| ≥ A₀ > 0` (`hA`). This is the assumption about the free part. `ε < 1` (`hε1`, i.e. `D < 6 − 4x`): for larger
`D` the corrections of size `1/K` (`g − γ`, `p − pP`) are larger than the free part (`w_bound_gt_one`), so a part of the field
of size `y^(1 + ε)` cannot be read from sizes; the note's sentence for `D > 6 − 4x` (`D > 6` at `x = 0`) needs the smoothness of
the corrections in `y`, which is not proved here.

**The ray** (`ℓ = ln r` along it, `Kr τ = K τ (τ + ℓ τ)`, `μr τ = (m − mP) τ (τ + ℓ τ)`): `ℓ' = −1/Kr` (`hℓ`), the ray stays in `s ≥ 0`
(`hray`) and at `ln r ≥ ℓlo` (`hℓlo`: it does not run into `r = 0`), `Kr` and `μr` are continuous in `τ` (`hKrc`, `hμc`), and the
field's free part `ph` has `d ph = μr d ln r`, i.e. `ph' = −μr/Kr` (`hph`).

**Conclusion.** `y(τ) = ∫_τ^∞ 1/Kr` is the distance to the horizon in `ln r` (`ℓ − ℓ∞ = y`), and for `τ ≥ τ₁`,
`c' y^e ≤ |ph − ph∞| ≤ C' y^e` with `e = (D − 2)/(2 (1 − x)) = 1 + ε`. -/
theorem horizon_field {D T x τ₀ B C c a Bm W₀ A₀ : ℝ} {γ pP b g p K m mP : ℝ → ℝ → ℝ} {A Kr μr ℓ ph : ℝ → ℝ}
    (hT : 0 < T) (hD : 2 < D) (hx : x < 1)
    (hγc : ∀ τ, τ₀ ≤ τ → Continuous (γ τ)) (hγp : ∀ τ, τ₀ ≤ τ → Function.Periodic (γ τ) T)
    (hpPc : ∀ τ, τ₀ ≤ τ → Continuous (pP τ)) (hpPp : ∀ τ, τ₀ ≤ τ → Function.Periodic (pP τ) T)
    (hbpos : ∀ τ, τ₀ ≤ τ → ∀ s, 0 < b τ s) (hbper : ∀ τ, τ₀ ≤ τ → Function.Periodic (b τ) T)
    (hbd : ∀ τ, τ₀ ≤ τ → ∀ s, HasDerivAt (b τ) (b τ s * (2 * pP τ s ^ 2 - γ τ s)) s)
    (hxdef : ∀ τ, τ₀ ≤ τ → x = mean T (fun s => 2 * pP τ s ^ 2))
    (hgc : ∀ τ, τ₀ ≤ τ → Continuous (g τ)) (hpc : ∀ τ, τ₀ ≤ τ → Continuous (p τ))
    (hK : ∀ τ, τ₀ ≤ τ → ∀ s, 0 ≤ s → HasDerivWithinAt (K τ) (K τ s * (1 - g τ s)) (Ici 0) s)
    (hKcone : ∀ τ, τ₀ ≤ τ → K τ 0 = 1) (hc : 0 < c) (ha : 0 < a)
    (hB : ∀ τ, τ₀ ≤ τ → ∀ s, |Pf T (γ τ) s| ≤ B)
    (hgrow : ∀ τ, τ₀ ≤ τ → ∀ s, 0 ≤ s → c * Real.exp (a * s) ≤ K τ s)
    (hrate : ∀ τ, τ₀ ≤ τ → ∀ s, 0 ≤ s → |g τ s - γ τ s| ≤ C / K τ s)
    (hratep : ∀ τ, τ₀ ≤ τ → ∀ s, 0 ≤ s → |p τ s - pP τ s| ≤ C / K τ s)
    (hmP : ∀ τ, τ₀ ≤ τ → ∀ s, HasDerivAt (mP τ) ((1 - γ τ s - (D - 2) / 2) * mP τ s - (D - 2) / 2 * pP τ s) s)
    (hBm : ∀ τ, τ₀ ≤ τ → ∀ s, |mP τ s| ≤ Bm)
    (hm : ∀ τ, τ₀ ≤ τ → ∀ s, 0 ≤ s →
      HasDerivWithinAt (m τ) ((1 - g τ s - (D - 2) / 2) * m τ s - (D - 2) / 2 * p τ s) (Ici 0) s)
    (hW₀ : ∀ τ, τ₀ ≤ τ → |m τ 0 - mP τ 0| ≤ W₀)
    (hε1 : eps (D - 2) x < 1) (hA₀ : 0 < A₀)
    (hAlim : ∀ τ, τ₀ ≤ τ →
      Tendsto (fun s => (m τ s - mP τ s) / Eg (D - 2) (g τ) s) atTop (𝓝 (A τ)))
    (hA : ∀ τ, τ₀ ≤ τ → A₀ ≤ |A τ|)
    (hKr : ∀ τ, τ₀ ≤ τ → Kr τ = K τ (τ + ℓ τ)) (hμr : ∀ τ, τ₀ ≤ τ → μr τ = m τ (τ + ℓ τ) - mP τ (τ + ℓ τ))
    (hℓ : ∀ τ, τ₀ ≤ τ → HasDerivAt ℓ (-(1 / Kr τ)) τ) (hray : ∀ τ, τ₀ ≤ τ → 0 ≤ τ + ℓ τ)
    (hℓlo : ∃ ℓlo : ℝ, ∀ τ, τ₀ ≤ τ → ℓlo ≤ ℓ τ)
    (hKrc : ContinuousOn Kr (Ici τ₀)) (hμc : ContinuousOn μr (Ici τ₀))
    (hph : ∀ τ, τ₀ ≤ τ → HasDerivAt ph (-(μr τ / Kr τ)) τ) :
    (∃ ℓinf : ℝ, Tendsto ℓ atTop (𝓝 ℓinf) ∧ ∀ τ, τ₀ ≤ τ → ℓ τ - ℓinf = ∫ t in Ioi τ, 1 / Kr t) ∧
    ∃ c' C' τ₁ phI : ℝ, 0 < c' ∧ τ₀ ≤ τ₁ ∧ Tendsto ph atTop (𝓝 phI) ∧ ∀ τ, τ₁ ≤ τ →
      c' * (∫ t in Ioi τ, 1 / Kr t) ^ ((D - 2) / (2 * (1 - x))) ≤ |ph τ - phI| ∧
      |ph τ - phI| ≤ C' * (∫ t in Ioi τ, 1 / Kr t) ^ ((D - 2) / (2 * (1 - x))) := by
  set n : ℝ := D - 2 with hn
  set ε : ℝ := eps n x with hεdef
  set κ : ℝ := 1 - x with hκdef
  set M : ℝ := B + C / (c * a) with hMdef
  have hκ : 0 < κ := by rw [hκdef]; linarith
  have hn0 : 0 < n := by rw [hn]; linarith
  have hqe : 1 + ε = n / (2 * (1 - x)) := one_add_eps hx
  have hq : 0 < 1 + ε := by rw [hqe]; positivity
  have hε1' : -1 < ε := by linarith
  -- the limit system on a line: the mean of γ is x
  have hmean : ∀ τ, τ₀ ≤ τ → mean T (γ τ) = x := by
    intro τ hτ
    have hac : Continuous fun t => 1 - γ τ t := by have := hγc τ hτ; fun_prop
    have := horizon_exponent (D := D) (x := x) (K := Eint fun t => 1 - γ τ t) hT (hγc τ hτ) (hγp τ hτ)
      (hpPc τ hτ) (hpPp τ hτ) (hbpos τ hτ) (hbper τ hτ) (hbd τ hτ)
      (fun s => by simpa [mul_comm] using Eint_hasDerivAt hac s) (fun s => Eint_pos _ s) (hxdef τ hτ) hx
    exact this.1
  have hK0 : ∀ τ, τ₀ ≤ τ → 0 < K τ 0 := fun τ hτ => by rw [hKcone τ hτ]; exact one_pos
  have hKb : ∀ τ, τ₀ ≤ τ → ∀ s, 0 ≤ s →
      Real.exp (-M) * Real.exp (κ * s) ≤ K τ s ∧ K τ s ≤ Real.exp M * Real.exp (κ * s) := by
    intro τ hτ s hs
    have := rate_K_bounds (T := T) (hgc τ hτ) (hγc τ hτ) hc ha (hK τ hτ) (hK0 τ hτ) (hB τ hτ)
      (hgrow τ hτ) (hrate τ hτ) hs
    rw [hmean τ hτ, hKcone τ hτ] at this
    simpa only [one_mul] using this
  obtain ⟨ℓlo, hℓlo'⟩ := hℓlo
  have hKrpos : ∀ τ, τ₀ ≤ τ → 0 < Kr τ := by
    intro τ hτ
    rw [hKr τ hτ]
    exact lt_of_lt_of_le (by positivity) (hKb τ hτ _ (hray τ hτ)).1
  have hℓanti : AntitoneOn ℓ (Ici τ₀) := by
    refine antitoneOn_of_deriv_nonpos (convex_Ici τ₀) ?_ ?_ ?_
    · exact fun t ht => (hℓ t ht).continuousAt.continuousWithinAt
    · intro t ht
      rw [interior_Ici] at ht
      exact (hℓ t (le_of_lt ht)).differentiableAt.differentiableWithinAt
    · intro t ht
      rw [interior_Ici] at ht
      rw [(hℓ t (le_of_lt ht)).deriv]
      have := hKrpos t (le_of_lt ht)
      have : 0 ≤ 1 / Kr t := by positivity
      linarith
  have hℓup : ∀ τ, τ₀ ≤ τ → ℓ τ ≤ ℓ τ₀ := fun τ hτ => hℓanti (mem_Ici.2 le_rfl) (mem_Ici.2 hτ) hτ
  -- Kr between two multiples of exp (κ τ)
  set c₁' : ℝ := Real.exp (-M) * Real.exp (κ * ℓlo) with hc₁'
  set c₂' : ℝ := Real.exp M * Real.exp (κ * ℓ τ₀) with hc₂'
  have hc₁'pos : 0 < c₁' := by positivity
  have hc₂'pos : 0 < c₂' := by positivity
  have hKrlo : ∀ τ, τ₀ ≤ τ → c₁' * Real.exp (κ * τ) ≤ Kr τ := by
    intro τ hτ
    rw [hKr τ hτ]
    refine le_trans ?_ (hKb τ hτ _ (hray τ hτ)).1
    have h1 : Real.exp (κ * ℓlo) ≤ Real.exp (κ * ℓ τ) := Real.exp_le_exp.2 (by nlinarith [hℓlo' τ hτ])
    have h2 : Real.exp (κ * (τ + ℓ τ)) = Real.exp (κ * τ) * Real.exp (κ * ℓ τ) := by
      rw [← Real.exp_add]; congr 1; ring
    rw [h2, hc₁']
    nlinarith [Real.exp_pos (-M), Real.exp_pos (κ * τ), mul_le_mul_of_nonneg_left h1
      (mul_pos (Real.exp_pos (-M)) (Real.exp_pos (κ * τ))).le]
  have hKrhi : ∀ τ, τ₀ ≤ τ → Kr τ ≤ c₂' * Real.exp (κ * τ) := by
    intro τ hτ
    rw [hKr τ hτ]
    refine le_trans (hKb τ hτ _ (hray τ hτ)).2 ?_
    have h1 : Real.exp (κ * ℓ τ) ≤ Real.exp (κ * ℓ τ₀) := Real.exp_le_exp.2 (by nlinarith [hℓup τ hτ])
    have h2 : Real.exp (κ * (τ + ℓ τ)) = Real.exp (κ * τ) * Real.exp (κ * ℓ τ) := by
      rw [← Real.exp_add]; congr 1; ring
    rw [h2, hc₂']
    nlinarith [Real.exp_pos M, Real.exp_pos (κ * τ), mul_le_mul_of_nonneg_left h1
      (mul_pos (Real.exp_pos M) (Real.exp_pos (κ * τ))).le]
  -- the distance in ln r
  obtain ⟨-, -, -⟩ := dist_bounds hc₁'pos hκ hKrc hKrlo hKrhi (le_refl τ₀)
  have hint0 : IntegrableOn (fun t => 1 / Kr t) (Ioi τ₀) := (dist_bounds hc₁'pos hκ hKrc hKrlo hKrhi (le_refl τ₀)).1
  obtain ⟨ℓinf, hℓlim, hℓeq⟩ := ftc_tail (ph := ℓ) (h := fun t => 1 / Kr t) hℓ hint0
  -- the free part on a line, with the constants of the line statements, the same on every line
  set R0 : ℝ := tailR n C Bm 1 ε M c / ((1 - ε) * a) with hR0
  set η : ℝ := (1 - ε) * a with hη
  have hη0 : 0 < η := by rw [hη]; apply mul_pos (by linarith) ha
  set El1 : ℝ := Elo 1 ε M with hEl1
  set Eh1 : ℝ := Ehi 1 ε M with hEh1
  have hEl1pos : 0 < El1 := Elo_pos ε M one_pos
  have hC0 : 0 ≤ C := rate_C_nonneg hc (hgrow τ₀ le_rfl) (hrate τ₀ le_rfl)
  have hBm0 : 0 ≤ Bm := (abs_nonneg _).trans (hBm τ₀ le_rfl 0)
  have hR0nn : 0 ≤ R0 := by rw [hR0]; unfold tailR; have := Elo_pos ε M (one_pos : (0 : ℝ) < 1); positivity
  have hline : ∀ τ, τ₀ ≤ τ →
      (∀ s, 0 ≤ s → R0 * Real.exp (-η * s) ≤ |A τ| / 2 →
        |A τ| / 2 * El1 ≤ |m τ s - mP τ s| * K τ s ^ ε ∧
          |m τ s - mP τ s| * K τ s ^ ε ≤ 3 / 2 * |A τ| * Eh1) ∧
      |A τ| ≤ |m τ 0 - mP τ 0| + R0 := by
    intro τ hτ
    have hx' : mean T (γ τ) < 1 := by rw [hmean τ hτ]; exact hx
    obtain ⟨A', hlim', -, h3, h4⟩ := w_limit (T := T) (n := n) (hgc τ hτ) (hγc τ hτ) (hpc τ hτ) (hpPc τ hτ) hx'
      hc ha (hK τ hτ) (hK0 τ hτ) (hB τ hτ) (hgrow τ hτ) (hrate τ hτ) (hratep τ hτ) (hmP τ hτ) (hBm τ hτ)
      (hm τ hτ) (by rw [hmean τ hτ]; exact hε1)
    have hAA : A' = A τ := tendsto_nhds_unique hlim' (hAlim τ hτ)
    rw [hAA, hmean τ hτ, hKcone τ hτ] at h3 h4
    exact ⟨h4, h3⟩
  obtain ⟨S₀, hS₀⟩ := exp_small (R := R0) (η := η) hη0 (r := A₀ / 2) (by positivity)
  set τ₁ : ℝ := max τ₀ (S₀ - ℓlo) with hτ₁
  have hτ₁0 : τ₀ ≤ τ₁ := le_max_left _ _
  have hray_big : ∀ τ, τ₁ ≤ τ → S₀ ≤ τ + ℓ τ := by
    intro τ hτ
    have h1 : S₀ - ℓlo ≤ τ := (le_max_right _ _).trans hτ
    have := hℓlo' τ (hτ₁0.trans hτ)
    linarith
  set cμ : ℝ := A₀ / 2 * El1 with hcμ
  set Cμ : ℝ := 3 / 2 * (W₀ + R0) * Eh1 with hCμ
  have hW0nn : 0 ≤ W₀ := (abs_nonneg _).trans (hW₀ τ₀ le_rfl)
  have hEh1nn : 0 ≤ Eh1 := by rw [hEh1]; unfold Ehi; positivity
  have hcμpos : 0 < cμ := by positivity
  have hCμnn : 0 ≤ Cμ := by positivity
  have hray2 : ∀ τ, τ₁ ≤ τ → cμ ≤ |μr τ| * Kr τ ^ ε ∧ |μr τ| * Kr τ ^ ε ≤ Cμ := by
    intro τ hτ
    have hτ0 := hτ₁0.trans hτ
    obtain ⟨h1, h2⟩ := hline τ hτ0
    have hs := hray_big τ hτ
    have hs0 := hray τ hτ0
    have hAτ := hA τ hτ0
    have hsm : R0 * Real.exp (-η * (τ + ℓ τ)) ≤ |A τ| / 2 := (hS₀ _ hs).trans (by linarith)
    obtain ⟨l, u⟩ := h1 _ hs0 hsm
    rw [hKr τ hτ0, hμr τ hτ0]
    constructor
    · refine le_trans ?_ l
      exact mul_le_mul_of_nonneg_right (by linarith) hEl1pos.le
    · refine u.trans ?_
      have := hW₀ τ hτ0
      exact mul_le_mul_of_nonneg_right (by linarith) hEh1nn
  have hμlo : ∀ τ, τ₁ ≤ τ → cμ * Kr τ ^ (-ε) ≤ |μr τ| := by
    intro τ hτ
    have hk := hKrpos τ (hτ₁0.trans hτ)
    have h1 : Kr τ ^ ε * Kr τ ^ (-ε) = 1 := by rw [← Real.rpow_add hk]; simp
    have := mul_le_mul_of_nonneg_right (hray2 τ hτ).1 (Real.rpow_nonneg hk.le (-ε))
    calc cμ * Kr τ ^ (-ε) ≤ |μr τ| * Kr τ ^ ε * Kr τ ^ (-ε) := this
      _ = |μr τ| := by rw [mul_assoc, h1, mul_one]
  have hμhi : ∀ τ, τ₁ ≤ τ → |μr τ| ≤ Cμ * Kr τ ^ (-ε) := by
    intro τ hτ
    have hk := hKrpos τ (hτ₁0.trans hτ)
    have h1 : Kr τ ^ ε * Kr τ ^ (-ε) = 1 := by rw [← Real.rpow_add hk]; simp
    have := mul_le_mul_of_nonneg_right (hray2 τ hτ).2 (Real.rpow_nonneg hk.le (-ε))
    calc |μr τ| = |μr τ| * Kr τ ^ ε * Kr τ ^ (-ε) := by rw [mul_assoc, h1, mul_one]
      _ ≤ Cμ * Kr τ ^ (-ε) := this
  have hne : ∀ t, τ₁ ≤ t → μr t ≠ 0 := by
    intro t ht h0
    have := (hray2 t ht).1
    rw [h0, abs_zero, zero_mul] at this
    linarith
  have hKc1 : ContinuousOn Kr (Ici τ₁) := hKrc.mono (Ici_subset_Ici.2 hτ₁0)
  have hμc1 : ContinuousOn μr (Ici τ₁) := hμc.mono (Ici_subset_Ici.2 hτ₁0)
  have hsign := const_sign hμc1 hne
  have hlo1 : ∀ τ, τ₁ ≤ τ → c₁' * Real.exp (κ * τ) ≤ Kr τ := fun τ hτ => hKrlo τ (hτ₁0.trans hτ)
  have hhi1 : ∀ τ, τ₁ ≤ τ → Kr τ ≤ c₂' * Real.exp (κ * τ) := fun τ hτ => hKrhi τ (hτ₁0.trans hτ)
  obtain ⟨hint1, -, -⟩ := field_upper (c₁ := c₁') (c₂ := c₂') (a := κ) hc₁'pos hκ hε1' hCμnn hKc1 hμc1 hlo1 hhi1
    hμhi (le_refl τ₁)
  obtain ⟨phI, hphlim, hpheq⟩ := ftc_tail (ph := ph) (h := fun t => μr t / Kr t) (τ₀ := τ₁)
    (fun t ht => hph t (hτ₁0.trans ht)) hint1
  refine ⟨⟨ℓinf, hℓlim, hℓeq⟩, ?_⟩
  refine ⟨cμ * c₂' ^ (-(1 + ε)) / (κ * (1 + ε)) / (1 / (κ * c₁')) ^ (1 + ε),
    Cμ * c₁' ^ (-(1 + ε)) / (κ * (1 + ε)) / (1 / (κ * c₂')) ^ (1 + ε), τ₁, phI, ?_, hτ₁0, hphlim, fun τ hτ => ?_⟩
  · have h1 : 0 < c₂' ^ (-(1 + ε)) := Real.rpow_pos_of_pos hc₂'pos _
    have h2 : 0 < (1 / (κ * c₁')) ^ (1 + ε) := Real.rpow_pos_of_pos (by positivity) _
    positivity
  have hup := field_upper (c₁ := c₁') (c₂ := c₂') (a := κ) hc₁'pos hκ hε1' hCμnn hKc1 hμc1 hlo1 hhi1 hμhi hτ
  have hlow := field_lower (c₁ := c₁') (c₂ := c₂') (a := κ) hc₁'pos hκ hε1' hCμnn hcμpos.le hKc1 hμc1 hlo1 hhi1
    hμhi hμlo hsign hτ
  have hpe : (D - 2) / (2 * (1 - x)) = 1 + ε := hqe.symm
  rw [hpheq τ hτ, hpe]
  exact ⟨hlow, hup.2.2⟩

end Field

end

end DSS.HorizonField
