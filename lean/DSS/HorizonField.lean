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

end Field

end

end DSS.HorizonField
