import DSS.HorizonPerturbed

/-!
# The rate, and the whole `m` of the solution (#1329; proof/FORMAL.md row 113)

`HorizonExponent.lean` proves the exponent for the limit system (`g`, `p` periodic) and `HorizonPerturbed.lean` for the free
part when `g` differs from the periodic one by an integrable function. This file adds two steps. Everything is on one line
`τ = const`, in `s ≥ 0` (right derivatives), with `γ = g_per`, `pP = p_per` continuous and `T`-periodic.

**Item 2, the rate.** `K' = K (1 − g)` on `s ≥ 0`, `K(0) > 0`, `mean T γ < 1`, `|g − γ| ≤ C/K`.

* The statement with only these hypotheses is FALSE: `γ = 0`, `g = 1`, `K = 1` has `|g − γ| = 1 ≤ C/K` with `C = 1`, and
  `g − γ` is not integrable while `K` does not grow. The hypothesis `|g − γ| ≤ C/K` contains `K`, so it cannot give the growth
  of `K` by itself. The first bound that is assumed is `hgrow`: `K ≥ c exp (a s)` on `s ≥ 0`, `c, a > 0`. It is not circular:
  it uses no rate for `K` itself. It follows from `g ≤ 1 − a` on `s ≥ 0` (`grow_of_g_le`, with `c = K(0)`).
* `delta_bound`, `delta_integrable`, `delta_int_le`: `|g − γ| ≤ (C/c) exp (−a s)`, `g − γ` is integrable on `[0, ∞)`, and
  `|∫₀ˢ (g − γ)| ≤ C/(c a)`.
* `rate_K_bounds`: with `|Pf T γ| ≤ B`, `K(0) exp (−(B + C/(c a))) exp ((1 − ḡ) s) ≤ K ≤ K(0) exp (B + C/(c a)) exp ((1 − ḡ) s)`.
  The constants are explicit, so they are the same for every line whose data have the same `B, C, c, a, K(0)`.

**Item 3, the whole `m`.** `m' = (1 − g − n/2) m − (n/2) p` with `p − pP` also bounded by `C/K`, and `m_P` a bounded solution of
the limit equation (`m_P' = (1 − γ − n/2) m_P − (n/2) pP`; the periodic solution of `periodic_unique` for `ε ≠ 0`).
`E = Eint (1 − g − n/2)` is the homogeneous solution with `E(0) = 1`.

* `E_K_bounds`: `E K^ε` lies between `K(0)^ε exp (−|1 + ε| M)` and `K(0)^ε exp (|1 + ε| M)`, `M = B + C/(c a)`.
* `w_limit` (`ε < 1`): `w = m − m_P` has `w/E → A` with `|w/E − A| ≤ R exp (−η s)`, and `|w| ≤ ehi (|w(0)| + R/η) K^(−ε)`.
  `A ≠ 0` gives `|w| K^ε` between two positive constants once `R exp (−η s) ≤ |A|/2` (`w_two_sided`).
* `w_bound_lt_one` (`ε < 1`): `m − m_P` is `O(K^(−ε))`.
* `m_limit_neg` (`ε < 0`, 3 < D < 4 − 2x): `m/E → A` as well, since `m_P/E → 0`; `A ≠ 0` gives `|m| K^ε` between two positive
  constants, so `|m| → ∞` like `K^(−ε)`: the slope across the horizon grows without bound.
* `m_neg_diverges` (`ε < 0`): `A ≠ 0` gives `|m| → ∞` (`abs_tendsto_of_lower`).
* `w_bound_gt_one`, `w_bound_eq_one` (`ε ≥ 1`): `|m − m_P| ≤ C max (K^(−1), K^(−ε))`, and `≤ C (1 + s) K^(−1)` at `ε = 1`. There the
  corrections of size `1/K` (from `g − γ`, `p − pP`) are as large as the free part or larger, so the free part cannot be read from
  sizes; the split needs smoothness of the solution in `s`, not estimates of size.

Near `ε = 0` the constants are large. `m_P(0) = E(T) J(T)/(1 − E(T))` with `1 − E(T) = 1 − exp (−ε (1 − ḡ) T) ≈ ε (1 − ḡ) T`
(`periodic_unique`), so `Bm` is of order `1/|ε|` unless `J(T) = ∫₀ᵀ p/E` is small: at `ε → 0` the forced equation is resonant
(`HorizonResonant.lean`). The statements here are asymptotic in `ln K ≫ 1/|ε|`. For `D = 4` on the note (`ε = 1.47×10⁻⁶`)
that is far outside the computed range (`K ≤ 10¹⁷`, `ln K ≈ 39`), where `m` still follows the resonant growth `c s E`; the note's
`ε` at `D = 4` is the exponent of the asymptotic regime, not something the computed `m` shows. This size of `Bm` is not stated in
Lean (`review/check_leanhorizon2.py` shows it for a sample).

What is NOT proved here, and is assumed: the rate `C/K` for `g − γ` and `p − pP`; `hgrow`; that `m_P` is bounded (`hBm`); `B` bounds
`|Pf T γ|` (`Pf_bounded` proves it exists, the constant is an input so that it is the same on every line).
-/

namespace DSS.HorizonRate

open Set Filter Topology MeasureTheory Real intervalIntegral DSS.HorizonExponent DSS.HorizonPerturbed

noncomputable section

/-- `exp (∫₀ˢ a)`. -/
def Eint (a : ℝ → ℝ) (s : ℝ) : ℝ := Real.exp (∫ t in (0 : ℝ)..s, a t)

theorem Eint_pos (a : ℝ → ℝ) (s : ℝ) : 0 < Eint a s := Real.exp_pos _

theorem Eint_zero (a : ℝ → ℝ) : Eint a 0 = 1 := by simp [Eint]

theorem Eint_hasDerivAt {a : ℝ → ℝ} (ha : Continuous a) (s : ℝ) : HasDerivAt (Eint a) (a s * Eint a s) s := by
  have := ((ha.integral_hasStrictDerivAt 0 s).hasDerivAt).exp
  show HasDerivAt (fun x => Real.exp (∫ t in (0 : ℝ)..x, a t)) _ s
  convert this using 1
  simp [Eint, mul_comm]

theorem Eint_continuous {a : ℝ → ℝ} (ha : Continuous a) : Continuous (Eint a) :=
  continuous_iff_continuousAt.2 fun s => (Eint_hasDerivAt ha s).continuousAt

/-- Variation of constants on `s ≥ 0`: `w' = a w + f` gives `w = E (w(0) + ∫₀ˢ f/E)`. -/
theorem var_const {a f w : ℝ → ℝ} (ha : Continuous a) (hf : Continuous f)
    (hw : ∀ s, 0 ≤ s → HasDerivWithinAt w (a s * w s + f s) (Ici 0) s) {s : ℝ} (hs : 0 ≤ s) :
    w s = Eint a s * (w 0 + ∫ t in (0 : ℝ)..s, f t / Eint a t) := by
  have hEc := Eint_continuous ha
  have hc : Continuous fun t => f t / Eint a t := hf.div hEc (fun t => (Eint_pos a t).ne')
  have hJ : ∀ s, HasDerivAt (fun s => ∫ t in (0 : ℝ)..s, f t / Eint a t) (f s / Eint a s) s := fun s =>
    (hc.integral_hasStrictDerivAt 0 s).hasDerivAt
  set h : ℝ → ℝ := fun s => w s / Eint a s - ∫ t in (0 : ℝ)..s, f t / Eint a t with hh
  have hd : ∀ x ∈ Ico 0 s, HasDerivWithinAt h 0 (Ici x) x := by
    intro x hx
    have h1 := ((hw x hx.1).mono (Ici_subset_Ici.2 hx.1)).div
      ((Eint_hasDerivAt ha x).hasDerivWithinAt (s := Ici x)) (Eint_pos a x).ne'
    have h2 := h1.sub ((hJ x).hasDerivWithinAt (s := Ici x))
    convert h2 using 1
    have := (Eint_pos a x).ne'
    field_simp
    ring
  have hcont : ContinuousOn h (Icc 0 s) := by
    intro x hx
    have h1 := (hw x hx.1).continuousWithinAt.mono (fun z (hz : z ∈ Icc (0 : ℝ) s) => (hz.1 : (0 : ℝ) ≤ z))
    have h2 := h1.div hEc.continuousWithinAt (Eint_pos a x).ne'
    exact h2.sub (hJ x).continuousAt.continuousWithinAt
  have := constant_of_has_deriv_right_zero hcont hd s ⟨hs, le_rfl⟩
  simp only [hh, intervalIntegral.integral_same, Eint_zero, div_one, sub_zero] at this
  have h3 := (Eint_pos a s).ne'
  field_simp at this ⊢
  linarith

/-- `∫ₛᵇ R exp (−η t) ≤ (R/η) exp (−η s)`. -/
theorem exp_int_le {R η : ℝ} (hR : 0 ≤ R) (hη : 0 < η) (s b : ℝ) :
    ∫ t in s..b, R * Real.exp (-η * t) ≤ R / η * Real.exp (-η * s) := by
  have hd : ∀ t ∈ uIcc s b, HasDerivAt (fun t => -(R / η) * Real.exp (-η * t)) (R * Real.exp (-η * t)) t := by
    intro t _
    have h1 : HasDerivAt (fun t : ℝ => -η * t) (-η) t := by simpa using (hasDerivAt_id t).const_mul (-η)
    have h2 := h1.exp.const_mul (-(R / η))
    convert h2 using 1
    field_simp
  rw [integral_eq_sub_of_hasDerivAt hd
    ((continuous_const.mul (Real.continuous_exp.comp (continuous_const.mul continuous_id))).intervalIntegrable _ _)]
  have : 0 ≤ R / η * Real.exp (-η * b) := by positivity
  nlinarith

/-- `K ≥ K(0) exp (a s)` when `g ≤ 1 − a`. -/
theorem grow_of_g_le {g K : ℝ → ℝ} {a : ℝ} (hg : Continuous g)
    (hK : ∀ s, 0 ≤ s → HasDerivWithinAt K (K s * (1 - g s)) (Ici 0) s) (hK0 : 0 < K 0)
    (hga : ∀ s, 0 ≤ s → g s ≤ 1 - a) : ∀ s, 0 ≤ s → K 0 * Real.exp (a * s) ≤ K s := by
  intro s hs
  have h := ode_half (a := fun s => 1 - g s) (by fun_prop) (fun s hs => by rw [mul_comm]; exact hK s hs) hs
  rw [h]
  refine mul_le_mul_of_nonneg_left (Real.exp_le_exp.2 ?_) hK0.le
  have : ∫ t in (0 : ℝ)..s, a ≤ ∫ t in (0 : ℝ)..s, (1 - g t) :=
    intervalIntegral.integral_mono_on hs intervalIntegrable_const
      ((by fun_prop : Continuous fun t => 1 - g t).intervalIntegrable _ _) (fun t ht => by linarith [hga t ht.1])
  simpa [mul_comm] using this

/-- `|g − γ| ≤ (C/c) exp (−a s)`. -/
theorem delta_bound {γ g K : ℝ → ℝ} {C c a : ℝ} (hc : 0 < c)
    (hgrow : ∀ s, 0 ≤ s → c * Real.exp (a * s) ≤ K s)
    (hrate : ∀ s, 0 ≤ s → |g s - γ s| ≤ C / K s) :
    ∀ s, 0 ≤ s → |g s - γ s| ≤ C / c * Real.exp (-a * s) := by
  intro s hs
  have hK : ∀ s, 0 ≤ s → 0 < K s := fun s hs => lt_of_lt_of_le (by positivity) (hgrow s hs)
  have hC : 0 ≤ C := by
    by_contra hneg
    push Not at hneg
    have h1 := (abs_nonneg _).trans (hrate 0 le_rfl)
    have h2 : C / K 0 < 0 := div_neg_of_neg_of_pos hneg (hK 0 le_rfl)
    linarith
  have h1 := hrate s hs
  have h2 : C / K s ≤ C / (c * Real.exp (a * s)) :=
    div_le_div_of_nonneg_left hC (by positivity) (hgrow s hs)
  have h3 : C / (c * Real.exp (a * s)) = C / c * Real.exp (-a * s) := by
    rw [neg_mul, Real.exp_neg]; field_simp
  linarith

/-- Item 2: `g − γ` is integrable on `[0, ∞)`. -/
theorem delta_integrable {γ g K : ℝ → ℝ} {C c a : ℝ} (hg : Continuous g) (hγ : Continuous γ) (hc : 0 < c)
    (ha : 0 < a) (hgrow : ∀ s, 0 ≤ s → c * Real.exp (a * s) ≤ K s)
    (hrate : ∀ s, 0 ≤ s → |g s - γ s| ≤ C / K s) : IntegrableOn (fun s => g s - γ s) (Ici 0) := by
  have hb := delta_bound hc hgrow hrate
  have hint : IntegrableOn (fun s => C / c * Real.exp ((-a) * s)) (Ioi 0) :=
    (integrableOn_exp_mul_Ioi (by linarith) 0).const_mul _
  rw [← integrableOn_Ici_iff_integrableOn_Ioi] at hint
  refine Integrable.mono' hint (hg.sub hγ).aestronglyMeasurable ?_
  refine (ae_restrict_iff' measurableSet_Ici).2 (Filter.Eventually.of_forall fun s hs => ?_)
  rw [Real.norm_eq_abs]
  exact hb s hs

/-- Item 2: `|∫₀ˢ (g − γ)| ≤ C/(c a)`. -/
theorem delta_int_le {γ g K : ℝ → ℝ} {C c a : ℝ} (hg : Continuous g) (hγ : Continuous γ) (hc : 0 < c)
    (ha : 0 < a) (hgrow : ∀ s, 0 ≤ s → c * Real.exp (a * s) ≤ K s)
    (hrate : ∀ s, 0 ≤ s → |g s - γ s| ≤ C / K s) {s : ℝ} (hs : 0 ≤ s) :
    |∫ t in (0 : ℝ)..s, (g t - γ t)| ≤ C / (c * a) := by
  have hb := delta_bound hc hgrow hrate
  have hC : 0 ≤ C := by
    by_contra hneg
    push Not at hneg
    have hK0 : 0 < K 0 := lt_of_lt_of_le (by positivity) (hgrow 0 le_rfl)
    have h1 := (abs_nonneg _).trans (hrate 0 le_rfl)
    have h2 : C / K 0 < 0 := div_neg_of_neg_of_pos hneg hK0
    linarith
  have h1 : |∫ t in (0 : ℝ)..s, (g t - γ t)| ≤ ∫ t in (0 : ℝ)..s, |g t - γ t| :=
    intervalIntegral.abs_integral_le_integral_abs hs
  have h2 : ∫ t in (0 : ℝ)..s, |g t - γ t| ≤ ∫ t in (0 : ℝ)..s, C / c * Real.exp (-a * t) :=
    intervalIntegral.integral_mono_on hs ((hg.sub hγ).abs.intervalIntegrable _ _)
      ((continuous_const.mul (Real.continuous_exp.comp (continuous_const.mul continuous_id))).intervalIntegrable _ _)
      (fun t ht => hb t ht.1)
  have h4 : C / c / a * Real.exp (-a * 0) = C / (c * a) := by
    rw [mul_zero, Real.exp_zero, mul_one, div_div]
  have h5 := exp_int_le (R := C / c) (η := a) (by positivity) ha 0 s
  rw [h4] at h5
  exact h1.trans (h2.trans h5)

/-- `∫₀ˢ (c − g) = ∫₀ˢ (c − γ) − ∫₀ˢ (g − γ)`, with `∫₀ˢ (c − γ) = (c − ḡ) s − Pf`. -/
theorem int_c_sub_rate {T : ℝ} {γ g : ℝ → ℝ} (hg : Continuous g) (hγ : Continuous γ) (c s : ℝ) :
    ∫ t in (0 : ℝ)..s, (c - g t) =
      (c - mean T γ) * s - Pf T γ s - ∫ t in (0 : ℝ)..s, (g t - γ t) := by
  have h1 : ∫ t in (0 : ℝ)..s, (c - g t) =
      (∫ t in (0 : ℝ)..s, (c - γ t)) - ∫ t in (0 : ℝ)..s, (g t - γ t) := by
    rw [← intervalIntegral.integral_sub ((by fun_prop : Continuous fun t => c - γ t).intervalIntegrable _ _)
      ((by fun_prop : Continuous fun t => g t - γ t).intervalIntegrable _ _)]
    exact intervalIntegral.integral_congr (fun t _ => by ring)
  rw [h1, integral_c_sub hγ]
  unfold Pf; ring

/-- Item 2: `K = K(0) exp ((1 − ḡ) s − Pf − ∫₀ˢ (g − γ))` on `s ≥ 0`. -/
theorem K_form_rate {T : ℝ} {γ g K : ℝ → ℝ} (hg : Continuous g) (hγ : Continuous γ)
    (hK : ∀ s, 0 ≤ s → HasDerivWithinAt K (K s * (1 - g s)) (Ici 0) s) {s : ℝ} (hs : 0 ≤ s) :
    K s = K 0 * Real.exp ((1 - mean T γ) * s - Pf T γ s - ∫ t in (0 : ℝ)..s, (g t - γ t)) := by
  have h := ode_half (a := fun s => 1 - g s) (by fun_prop) (fun s hs => by rw [mul_comm]; exact hK s hs) hs
  rw [h, int_c_sub_rate (T := T) hg hγ]

/-- Item 2: `K exp (−(1 − ḡ) s)` lies between two positive constants, which depend only on `K(0)`, `B`, `C`, `c`, `a`. -/
theorem rate_K_bounds {T : ℝ} {γ g K : ℝ → ℝ} {B C c a : ℝ} (hg : Continuous g) (hγ : Continuous γ)
    (hc : 0 < c) (ha : 0 < a) (hK : ∀ s, 0 ≤ s → HasDerivWithinAt K (K s * (1 - g s)) (Ici 0) s)
    (hK0 : 0 < K 0) (hB : ∀ s, |Pf T γ s| ≤ B) (hgrow : ∀ s, 0 ≤ s → c * Real.exp (a * s) ≤ K s)
    (hrate : ∀ s, 0 ≤ s → |g s - γ s| ≤ C / K s) {s : ℝ} (hs : 0 ≤ s) :
    K 0 * Real.exp (-(B + C / (c * a))) * Real.exp ((1 - mean T γ) * s) ≤ K s ∧
      K s ≤ K 0 * Real.exp (B + C / (c * a)) * Real.exp ((1 - mean T γ) * s) := by
  have h1 := abs_le.1 (hB s)
  have h2 := abs_le.1 (delta_int_le hg hγ hc ha hgrow hrate hs)
  have hf := K_form_rate (T := T) hg hγ hK hs
  have hexp : Real.exp ((1 - mean T γ) * s - Pf T γ s - ∫ t in (0 : ℝ)..s, (g t - γ t)) =
      Real.exp ((1 - mean T γ) * s) * Real.exp (-Pf T γ s - ∫ t in (0 : ℝ)..s, (g t - γ t)) := by
    rw [← Real.exp_add]; congr 1; ring
  have e0 := Real.exp_pos ((1 - mean T γ) * s)
  rw [hf, hexp]
  constructor
  · have : Real.exp (-(B + C / (c * a))) ≤ Real.exp (-Pf T γ s - ∫ t in (0 : ℝ)..s, (g t - γ t)) :=
      Real.exp_le_exp.2 (by linarith)
    nlinarith [mul_le_mul_of_nonneg_left this (mul_pos hK0 e0).le]
  · have : Real.exp (-Pf T γ s - ∫ t in (0 : ℝ)..s, (g t - γ t)) ≤ Real.exp (B + C / (c * a)) :=
      Real.exp_le_exp.2 (by linarith)
    nlinarith [mul_le_mul_of_nonneg_left this (mul_pos hK0 e0).le]

/-- `E = exp (∫₀ˢ (1 − g − n/2)) = exp ((1 − n/2 − ḡ) s − Pf − ∫₀ˢ (g − γ))`. -/
theorem Eint_form {T n : ℝ} {γ g : ℝ → ℝ} (hg : Continuous g) (hγ : Continuous γ) (s : ℝ) :
    Eint (fun t => 1 - g t - n / 2) s =
      Real.exp ((1 - n / 2 - mean T γ) * s - Pf T γ s - ∫ t in (0 : ℝ)..s, (g t - γ t)) := by
  unfold Eint
  have := int_c_sub_rate (T := T) hg hγ (1 - n / 2) s
  have e : ∫ t in (0 : ℝ)..s, (1 - g t - n / 2) = ∫ t in (0 : ℝ)..s, ((1 - n / 2) - g t) :=
    intervalIntegral.integral_congr (fun t _ => by ring)
  rw [e, this]

/-- Item 3: `E K^ε = K(0)^ε exp (−(1 + ε)(Pf + ∫₀ˢ (g − γ)))`, `ε = (n/2 − 1 + ḡ)/(1 − ḡ)`. -/
theorem E_K_eps {T n : ℝ} {γ g K : ℝ → ℝ} (hg : Continuous g) (hγ : Continuous γ) (hx : mean T γ < 1)
    (hK : ∀ s, 0 ≤ s → HasDerivWithinAt K (K s * (1 - g s)) (Ici 0) s) (hK0 : 0 < K 0) {s : ℝ} (hs : 0 ≤ s) :
    Eint (fun t => 1 - g t - n / 2) s * K s ^ eps n (mean T γ) =
      K 0 ^ eps n (mean T γ) *
        Real.exp (-(1 + eps n (mean T γ)) * (Pf T γ s + ∫ t in (0 : ℝ)..s, (g t - γ t))) := by
  rw [Eint_form (T := T) hg hγ, K_form_rate (T := T) hg hγ hK hs,
    Real.mul_rpow hK0.le (Real.exp_pos _).le, ← Real.exp_mul]
  have h := lam_eq (n := n) (δ := eps n (mean T γ)) hx
  have hz : eps n (mean T γ) - eps n (mean T γ) = 0 := sub_self _
  rw [hz, mul_zero] at h
  set P := Pf T γ s
  set I := ∫ t in (0 : ℝ)..s, (g t - γ t)
  have : Real.exp ((1 - n / 2 - mean T γ) * s - P - I) * (K 0 ^ eps n (mean T γ) *
      Real.exp (((1 - mean T γ) * s - P - I) * eps n (mean T γ))) =
      K 0 ^ eps n (mean T γ) * (Real.exp ((1 - n / 2 - mean T γ) * s - P - I) *
      Real.exp (((1 - mean T γ) * s - P - I) * eps n (mean T γ))) := by ring
  rw [this, ← Real.exp_add]
  congr 2
  linear_combination s * h

/-- The homogeneous solution `E = exp (∫₀ˢ (1 − g − n/2))` of the free equation, with `E(0) = 1`. -/
def Eg (n : ℝ) (g : ℝ → ℝ) (s : ℝ) : ℝ := Eint (fun t => 1 - g t - n / 2) s

/-- The lower constant `K(0)^ε exp (−|1 + ε| M)` of `E K^ε`. -/
def Elo (K0 ε M : ℝ) : ℝ := K0 ^ ε * Real.exp (-(|1 + ε| * M))

/-- The upper constant `K(0)^ε exp (|1 + ε| M)` of `E K^ε`. -/
def Ehi (K0 ε M : ℝ) : ℝ := K0 ^ ε * Real.exp (|1 + ε| * M)

theorem Elo_pos {K0 : ℝ} (ε M : ℝ) (hK0 : 0 < K0) : 0 < Elo K0 ε M := by
  unfold Elo; positivity

theorem Elo_le_Ehi {K0 : ℝ} (ε : ℝ) {M : ℝ} (hK0 : 0 < K0) (hM : 0 ≤ M) : Elo K0 ε M ≤ Ehi K0 ε M := by
  unfold Elo Ehi
  have : 0 < K0 ^ ε := Real.rpow_pos_of_pos hK0 _
  exact mul_le_mul_of_nonneg_left (Real.exp_le_exp.2 (by nlinarith [abs_nonneg (1 + ε)])) this.le

/-- Item 3: `E K^ε` lies between `Elo` and `Ehi` with `M = B + C/(c a)`. -/
theorem E_K_bounds {T n : ℝ} {γ g K : ℝ → ℝ} {B C c a : ℝ} (hg : Continuous g) (hγ : Continuous γ)
    (hx : mean T γ < 1) (hc : 0 < c) (ha : 0 < a)
    (hK : ∀ s, 0 ≤ s → HasDerivWithinAt K (K s * (1 - g s)) (Ici 0) s) (hK0 : 0 < K 0)
    (hB : ∀ s, |Pf T γ s| ≤ B) (hgrow : ∀ s, 0 ≤ s → c * Real.exp (a * s) ≤ K s)
    (hrate : ∀ s, 0 ≤ s → |g s - γ s| ≤ C / K s) {s : ℝ} (hs : 0 ≤ s) :
    Elo (K 0) (eps n (mean T γ)) (B + C / (c * a)) ≤ Eg n g s * K s ^ eps n (mean T γ) ∧
      Eg n g s * K s ^ eps n (mean T γ) ≤ Ehi (K 0) (eps n (mean T γ)) (B + C / (c * a)) := by
  have h1 := (abs_add_le (Pf T γ s) (∫ t in (0 : ℝ)..s, (g t - γ t))).trans
    (add_le_add (hB s) (delta_int_le hg hγ hc ha hgrow hrate hs))
  have h2 : |-(1 + eps n (mean T γ)) * (Pf T γ s + ∫ t in (0 : ℝ)..s, (g t - γ t))| ≤
      |1 + eps n (mean T γ)| * (B + C / (c * a)) := by
    rw [abs_mul, abs_neg]
    exact mul_le_mul_of_nonneg_left h1 (abs_nonneg _)
  have h3 := abs_le.1 h2
  unfold Eg Elo Ehi
  rw [E_K_eps hg hγ hx hK hK0 hs]
  have hp : 0 < K 0 ^ eps n (mean T γ) := Real.rpow_pos_of_pos hK0 _
  exact ⟨mul_le_mul_of_nonneg_left (Real.exp_le_exp.2 (by linarith)) hp.le,
    mul_le_mul_of_nonneg_left (Real.exp_le_exp.2 (by linarith)) hp.le⟩

/-- The tail of a variation of constants: if `|f/E| ≤ R exp (−η s)` with `η > 0` then `w/E` has a limit `A`, `|w/E − A| ≤ (R/η) exp (−η s)`
and `|A| ≤ |w(0)| + R/η`. -/
theorem forced_tail {a f w : ℝ → ℝ} {R η : ℝ} (ha : Continuous a) (hf : Continuous f) (hR : 0 ≤ R)
    (hη : 0 < η) (hw : ∀ s, 0 ≤ s → HasDerivWithinAt w (a s * w s + f s) (Ici 0) s)
    (hF : ∀ s, 0 ≤ s → |f s / Eint a s| ≤ R * Real.exp (-η * s)) :
    ∃ A : ℝ, Tendsto (fun s => w s / Eint a s) atTop (𝓝 A) ∧
      (∀ s, 0 ≤ s → |w s / Eint a s - A| ≤ R / η * Real.exp (-η * s)) ∧ |A| ≤ |w 0| + R / η := by
  have hEc := Eint_continuous ha
  have hc : Continuous fun t => f t / Eint a t := hf.div hEc (fun t => (Eint_pos a t).ne')
  have hint : IntegrableOn (fun t => f t / Eint a t) (Ioi 0) := by
    have h1 : IntegrableOn (fun t => R * Real.exp ((-η) * t)) (Ioi 0) :=
      (integrableOn_exp_mul_Ioi (by linarith) 0).const_mul _
    refine Integrable.mono' h1 hc.aestronglyMeasurable ?_
    refine (ae_restrict_iff' measurableSet_Ioi).2 (Filter.Eventually.of_forall fun s hs => ?_)
    rw [Real.norm_eq_abs]
    exact hF s (le_of_lt hs)
  have hu : ∀ s, 0 ≤ s → w s / Eint a s = w 0 + ∫ t in (0 : ℝ)..s, f t / Eint a t := by
    intro s hs
    have := var_const ha hf hw hs
    have h3 := (Eint_pos a s).ne'
    rw [this]; field_simp
  have hlim : Tendsto (fun s => w s / Eint a s) atTop (𝓝 (w 0 + ∫ t in Ioi (0 : ℝ), f t / Eint a t)) := by
    have := (intervalIntegral_tendsto_integral_Ioi (μ := volume) 0 hint tendsto_id).const_add (w 0)
    refine this.congr' ?_
    filter_upwards [eventually_ge_atTop 0] with s hs
    rw [hu s hs]; rfl
  refine ⟨w 0 + ∫ t in Ioi (0 : ℝ), f t / Eint a t, hlim, fun s hs => ?_, ?_⟩
  · have hev : ∀ᶠ b in atTop, |w b / Eint a b - w s / Eint a s| ≤ R / η * Real.exp (-η * s) := by
      filter_upwards [eventually_ge_atTop s] with b hb
      have hb0 : 0 ≤ b := hs.trans hb
      rw [hu b hb0, hu s hs]
      have h1 : (w 0 + ∫ t in (0 : ℝ)..b, f t / Eint a t) - (w 0 + ∫ t in (0 : ℝ)..s, f t / Eint a t) =
          ∫ t in s..b, f t / Eint a t := by
        rw [← intervalIntegral.integral_add_adjacent_intervals (hc.intervalIntegrable (μ := volume) 0 s)
          (hc.intervalIntegrable (μ := volume) s b)]
        ring
      rw [h1]
      refine (intervalIntegral.abs_integral_le_integral_abs hb).trans
        ((intervalIntegral.integral_mono_on hb (hc.abs.intervalIntegrable _ _)
          ((continuous_const.mul (Real.continuous_exp.comp (continuous_const.mul continuous_id))).intervalIntegrable _ _)
          (fun t ht => hF t (hs.trans ht.1))).trans (exp_int_le hR hη s b))
    have hc2 : Tendsto (fun b => |w b / Eint a b - w s / Eint a s|) atTop
        (𝓝 |(w 0 + ∫ t in Ioi (0 : ℝ), f t / Eint a t) - w s / Eint a s|) :=
      (hlim.sub_const _).abs
    have := le_of_tendsto hc2 hev
    rwa [abs_sub_comm] at this
  · have h0 : |w 0 / Eint a 0 - (w 0 + ∫ t in Ioi (0 : ℝ), f t / Eint a t)| ≤ R / η * Real.exp (-η * 0) := by
      have hev : ∀ᶠ b in atTop, |w b / Eint a b - w 0 / Eint a 0| ≤ R / η * Real.exp (-η * 0) := by
        filter_upwards [eventually_ge_atTop 0] with b hb
        rw [hu b hb, hu 0 le_rfl]
        have h1 : (w 0 + ∫ t in (0 : ℝ)..b, f t / Eint a t) - (w 0 + ∫ t in (0 : ℝ)..0, f t / Eint a t) =
            ∫ t in (0 : ℝ)..b, f t / Eint a t := by simp
        rw [h1]
        exact (intervalIntegral.abs_integral_le_integral_abs hb).trans
          ((intervalIntegral.integral_mono_on hb (hc.abs.intervalIntegrable _ _)
            ((continuous_const.mul (Real.continuous_exp.comp (continuous_const.mul continuous_id))).intervalIntegrable _ _)
            (fun t ht => hF t ht.1)).trans (exp_int_le hR hη 0 b))
      have hc2 : Tendsto (fun b => |w b / Eint a b - w 0 / Eint a 0|) atTop
          (𝓝 |(w 0 + ∫ t in Ioi (0 : ℝ), f t / Eint a t) - w 0 / Eint a 0|) := (hlim.sub_const _).abs
      have := le_of_tendsto hc2 hev
      rwa [abs_sub_comm] at this
    rw [Eint_zero, div_one, mul_zero, Real.exp_zero, mul_one] at h0
    have h4 := abs_sub_abs_le_abs_sub (w 0 + ∫ t in Ioi (0 : ℝ), f t / Eint a t) (w 0)
    rw [abs_sub_comm] at h0
    have h5 : |w 0 - (w 0 + ∫ t in Ioi (0 : ℝ), f t / Eint a t)| = |(w 0 + ∫ t in Ioi (0 : ℝ), f t / Eint a t) - w 0| :=
      abs_sub_comm _ _
    linarith

/-- `|f/E| ≤ R exp (−η s)` from `|f| ≤ Cf/K`, `E K^ε ≥ Elo` and `K ≥ c exp (a s)`, for `ε < 1`: `R = Cf/(Elo c^(1−ε))`, `η = (1 − ε) a`. -/
theorem tail_F_bound {E K f : ℝ → ℝ} {Cf c a ε El : ℝ} (hc : 0 < c) (hε : ε < 1)
    (hEl : 0 < El) (hCf : 0 ≤ Cf) (hgrow : ∀ s, 0 ≤ s → c * Real.exp (a * s) ≤ K s)
    (hE : ∀ s, 0 ≤ s → 0 < E s ∧ El ≤ E s * K s ^ ε) (hf : ∀ s, 0 ≤ s → |f s| ≤ Cf / K s) :
    ∀ s, 0 ≤ s → |f s / E s| ≤ Cf / (El * c ^ (1 - ε)) * Real.exp (-((1 - ε) * a) * s) := by
  intro s hs
  have hKpos : 0 < K s := lt_of_lt_of_le (by positivity) (hgrow s hs)
  have hEpos := (hE s hs).1
  have hq : 0 < 1 - ε := by linarith
  have h1 : K s ^ ε * K s ^ (1 - ε) = K s := by
    rw [← Real.rpow_add hKpos]; simp
  have h2 : (c * Real.exp (a * s)) ^ (1 - ε) ≤ K s ^ (1 - ε) :=
    Real.rpow_le_rpow (by positivity) (hgrow s hs) hq.le
  have h3 : El * (c * Real.exp (a * s)) ^ (1 - ε) ≤ K s * E s := by
    have := mul_le_mul (hE s hs).2 h2 (by positivity) (by have := (hE s hs).2; positivity)
    calc El * (c * Real.exp (a * s)) ^ (1 - ε) ≤ E s * K s ^ ε * K s ^ (1 - ε) := this
      _ = K s * E s := by rw [mul_assoc, h1]; ring
  have h4 : (c * Real.exp (a * s)) ^ (1 - ε) = c ^ (1 - ε) * Real.exp ((1 - ε) * a * s) := by
    rw [Real.mul_rpow hc.le (Real.exp_pos _).le, ← Real.exp_mul]; congr 2; ring
  have hcq : 0 < c ^ (1 - ε) := Real.rpow_pos_of_pos hc _
  have hden : 0 < El * (c ^ (1 - ε) * Real.exp ((1 - ε) * a * s)) := by positivity
  rw [abs_div, abs_of_pos hEpos, div_le_iff₀ hEpos]
  have h5 : |f s| ≤ Cf / K s := hf s hs
  rw [h4] at h3
  have e : Cf / (El * c ^ (1 - ε)) * Real.exp (-((1 - ε) * a) * s) * E s =
      Cf * E s / (El * (c ^ (1 - ε) * Real.exp ((1 - ε) * a * s))) := by
    rw [neg_mul, Real.exp_neg]; field_simp
  rw [e]
  refine h5.trans ?_
  rw [div_le_div_iff₀ hKpos hden]
  nlinarith [mul_le_mul_of_nonneg_left h3 hCf]

/-- The rate constant `C` is not negative. -/
theorem rate_C_nonneg {γ g K : ℝ → ℝ} {C c a : ℝ} (hc : 0 < c)
    (hgrow : ∀ s, 0 ≤ s → c * Real.exp (a * s) ≤ K s)
    (hrate : ∀ s, 0 ≤ s → |g s - γ s| ≤ C / K s) : 0 ≤ C := by
  by_contra hneg
  push Not at hneg
  have hK0 : 0 < K 0 := lt_of_lt_of_le (by positivity) (hgrow 0 le_rfl)
  have h1 := (abs_nonneg _).trans (hrate 0 le_rfl)
  have h2 : C / K 0 < 0 := div_neg_of_neg_of_pos hneg hK0
  linarith

/-- `w = m − m_P` solves `w' = (1 − g − n/2) w + f` with `f = −(g − γ) m_P − (n/2)(p − pP)`. -/
theorem w_deriv {n : ℝ} {γ pP g p m mP : ℝ → ℝ}
    (hm : ∀ s, 0 ≤ s → HasDerivWithinAt m ((1 - g s - n / 2) * m s - n / 2 * p s) (Ici 0) s)
    (hmP : ∀ s, HasDerivAt mP ((1 - γ s - n / 2) * mP s - n / 2 * pP s) s) :
    ∀ s, 0 ≤ s → HasDerivWithinAt (fun s => m s - mP s)
      ((1 - g s - n / 2) * (m s - mP s) + (-(g s - γ s) * mP s - n / 2 * (p s - pP s))) (Ici 0) s := by
  intro s hs
  have := (hm s hs).sub (hmP s).hasDerivWithinAt
  convert this using 1
  ring

/-- `|f| ≤ (B_m + |n|/2) C/K`. -/
theorem w_f_bound {n C Bm : ℝ} {γ pP g p K mP : ℝ → ℝ}
    (hBm : ∀ s, |mP s| ≤ Bm) (hrate : ∀ s, 0 ≤ s → |g s - γ s| ≤ C / K s)
    (hratep : ∀ s, 0 ≤ s → |p s - pP s| ≤ C / K s) :
    ∀ s, 0 ≤ s → |-(g s - γ s) * mP s - n / 2 * (p s - pP s)| ≤ (Bm + |n| / 2) * C / K s := by
  intro s hs
  have h1 : |(g s - γ s) * mP s| ≤ C / K s * Bm := by
    rw [abs_mul]
    exact mul_le_mul (hrate s hs) (hBm s) (abs_nonneg _) ((abs_nonneg _).trans (hrate s hs))
  have h2 : |n / 2 * (p s - pP s)| ≤ |n| / 2 * (C / K s) := by
    rw [abs_mul, abs_div, abs_two]
    exact mul_le_mul_of_nonneg_left (hratep s hs) (by positivity)
  have h3 : |-(g s - γ s) * mP s - n / 2 * (p s - pP s)| ≤ |(g s - γ s) * mP s| + |n / 2 * (p s - pP s)| := by
    rw [neg_mul]
    have := abs_sub (-((g s - γ s) * mP s)) (n / 2 * (p s - pP s))
    rwa [abs_neg] at this
  have h4 : (Bm + |n| / 2) * C / K s = C / K s * Bm + |n| / 2 * (C / K s) := by ring
  linarith

/-- If `|y/E − A| ≤ |A|/2` and `E K^ε` is between `El ≥ 0` and `Eh`, then `|y| K^ε` is between `|A| El/2` and `3 |A| Eh/2`. -/
theorem two_sided_of_close {E K y : ℝ → ℝ} {A El Eh ε : ℝ} {s : ℝ} (hEpos : 0 < E s) (hEl : 0 ≤ El)
    (hE : El ≤ E s * K s ^ ε ∧ E s * K s ^ ε ≤ Eh) (hclose : |y s / E s - A| ≤ |A| / 2) :
    |A| / 2 * El ≤ |y s| * K s ^ ε ∧ |y s| * K s ^ ε ≤ 3 / 2 * |A| * Eh := by
  have h1 : |y s| = |y s / E s| * E s := by
    rw [abs_div, abs_of_pos hEpos]; field_simp
  have h2 : |A| / 2 ≤ |y s / E s| := by
    have := abs_sub_abs_le_abs_sub A (y s / E s)
    rw [abs_sub_comm] at this
    linarith
  have h3 : |y s / E s| ≤ 3 / 2 * |A| := by
    have := abs_sub_abs_le_abs_sub (y s / E s) A
    linarith
  have h4 : |y s| * K s ^ ε = |y s / E s| * (E s * K s ^ ε) := by rw [h1]; ring
  rw [h4]
  have hEK : 0 ≤ E s * K s ^ ε := hEl.trans hE.1
  have hy : 0 ≤ |y s / E s| := abs_nonneg _
  constructor
  · exact mul_le_mul h2 hE.1 hEl hy
  · exact mul_le_mul h3 hE.2 hEK (by linarith [abs_nonneg A])

/-- `exp (−η s) → 0`. -/
theorem exp_tendsto_zero {η : ℝ} (hη : 0 < η) : Tendsto (fun s : ℝ => Real.exp (-η * s)) atTop (𝓝 0) := by
  have := Real.tendsto_exp_neg_atTop_nhds_zero.comp (tendsto_id.const_mul_atTop hη)
  simpa [Function.comp_def, neg_mul] using this

/-- `R exp (−η s) ≤ r` for large `s`. -/
theorem exp_small {R η r : ℝ} (hη : 0 < η) (hr : 0 < r) : ∃ S : ℝ, ∀ s, S ≤ s → R * Real.exp (-η * s) ≤ r := by
  have h := (exp_tendsto_zero hη).const_mul R
  rw [mul_zero] at h
  obtain ⟨S, hS⟩ := eventually_atTop.1 (h.eventually (gt_mem_nhds hr))
  exact ⟨S, fun s hs => (hS s hs).le⟩

/-- The constant `R` of `|w/E − A| ≤ (R/η) exp (−η s)`. -/
def tailR (n C Bm K0 ε M c : ℝ) : ℝ := (Bm + |n| / 2) * C / (Elo K0 ε M * c ^ (1 - ε))

/-- Item 3b (and 3a): for `ε < 1` the free part `w = m − m_P` has `w/E → A`, `|w/E − A| ≤ (R/η) exp (−η s)`, with `R`, `η`
the explicit `tailR`, `(1 − ε) a`. -/
theorem w_limit {T n : ℝ} {γ pP g p K m mP : ℝ → ℝ} {B C c a Bm : ℝ} (hg : Continuous g)
    (hγ : Continuous γ) (hp : Continuous p) (hpP : Continuous pP) (hx : mean T γ < 1) (hc : 0 < c) (ha : 0 < a)
    (hK : ∀ s, 0 ≤ s → HasDerivWithinAt K (K s * (1 - g s)) (Ici 0) s) (hK0 : 0 < K 0)
    (hB : ∀ s, |Pf T γ s| ≤ B) (hgrow : ∀ s, 0 ≤ s → c * Real.exp (a * s) ≤ K s)
    (hrate : ∀ s, 0 ≤ s → |g s - γ s| ≤ C / K s) (hratep : ∀ s, 0 ≤ s → |p s - pP s| ≤ C / K s)
    (hmP : ∀ s, HasDerivAt mP ((1 - γ s - n / 2) * mP s - n / 2 * pP s) s) (hBm : ∀ s, |mP s| ≤ Bm)
    (hm : ∀ s, 0 ≤ s → HasDerivWithinAt m ((1 - g s - n / 2) * m s - n / 2 * p s) (Ici 0) s)
    (hε : eps n (mean T γ) < 1) :
    ∃ A : ℝ, Tendsto (fun s => (m s - mP s) / Eg n g s) atTop (𝓝 A) ∧
      (∀ s, 0 ≤ s → |(m s - mP s) / Eg n g s - A| ≤
        tailR n C Bm (K 0) (eps n (mean T γ)) (B + C / (c * a)) c / ((1 - eps n (mean T γ)) * a) *
          Real.exp (-((1 - eps n (mean T γ)) * a) * s)) ∧
      |A| ≤ |m 0 - mP 0| + tailR n C Bm (K 0) (eps n (mean T γ)) (B + C / (c * a)) c / ((1 - eps n (mean T γ)) * a) ∧
      (∀ s, 0 ≤ s → tailR n C Bm (K 0) (eps n (mean T γ)) (B + C / (c * a)) c / ((1 - eps n (mean T γ)) * a) *
          Real.exp (-((1 - eps n (mean T γ)) * a) * s) ≤ |A| / 2 →
        |A| / 2 * Elo (K 0) (eps n (mean T γ)) (B + C / (c * a)) ≤ |m s - mP s| * K s ^ eps n (mean T γ) ∧
          |m s - mP s| * K s ^ eps n (mean T γ) ≤ 3 / 2 * |A| * Ehi (K 0) (eps n (mean T γ)) (B + C / (c * a))) := by
  have hKpos : ∀ s, 0 ≤ s → 0 < K s := fun s hs => lt_of_lt_of_le (by positivity) (hgrow s hs)
  have hC := rate_C_nonneg hc hgrow hrate
  have hBm0 : 0 ≤ Bm := (abs_nonneg _).trans (hBm 0)
  have hmPc : Continuous mP := continuous_iff_continuousAt.2 fun s => (hmP s).continuousAt
  have hEl := Elo_pos (eps n (mean T γ)) (B + C / (c * a)) hK0
  have hq : 0 < 1 - eps n (mean T γ) := by linarith
  have hfc : Continuous fun s => -(g s - γ s) * mP s - n / 2 * (p s - pP s) := by fun_prop
  have hac : Continuous fun t => 1 - g t - n / 2 := by fun_prop
  have hF := tail_F_bound (E := Eint fun t => 1 - g t - n / 2) (K := K)
    (f := fun s => -(g s - γ s) * mP s - n / 2 * (p s - pP s))
    (Cf := (Bm + |n| / 2) * C) hc hε hEl (by positivity) hgrow
    (fun s hs => ⟨Eint_pos _ s, (E_K_bounds hg hγ hx hc ha hK hK0 hB hgrow hrate hs).1⟩)
    (w_f_bound hBm hrate hratep)
  obtain ⟨A, h1, h2, h3⟩ := forced_tail (a := fun t => 1 - g t - n / 2) (w := fun s => m s - mP s) hac hfc
    (R := tailR n C Bm (K 0) (eps n (mean T γ)) (B + C / (c * a)) c) (η := (1 - eps n (mean T γ)) * a)
    (by unfold tailR; positivity) (by positivity) (w_deriv hm hmP) hF
  refine ⟨A, h1, h2, h3, fun s hs hsm => ?_⟩
  have hM : 0 ≤ B + C / (c * a) := by
    have := (abs_nonneg _).trans (hB 0)
    have : 0 ≤ C / (c * a) := by positivity
    linarith
  exact two_sided_of_close (y := fun s => m s - mP s) (E := Eg n g) (K := K) (Eint_pos _ s)
    (Elo_pos _ _ hK0).le (E_K_bounds hg hγ hx hc ha hK hK0 hB hgrow hrate hs) ((h2 s hs).trans hsm)

/-- For `ε < 0`, `E ≥ El c^(−ε) exp (−ε a s)`: the homogeneous solution grows. -/
theorem E_grow_neg {E K : ℝ → ℝ} {c a ε El : ℝ} (hc : 0 < c) (hε : ε < 0)
    (hgrow : ∀ s, 0 ≤ s → c * Real.exp (a * s) ≤ K s) (hE : ∀ s, 0 ≤ s → El ≤ E s * K s ^ ε) (hEl : 0 ≤ El) :
    ∀ s, 0 ≤ s → El * c ^ (-ε) * Real.exp (-ε * a * s) ≤ E s := by
  intro s hs
  have hKpos : 0 < K s := lt_of_lt_of_le (by positivity) (hgrow s hs)
  have h1 : K s ^ ε * K s ^ (-ε) = 1 := by rw [← Real.rpow_add hKpos]; simp
  have h2 : (c * Real.exp (a * s)) ^ (-ε) ≤ K s ^ (-ε) :=
    Real.rpow_le_rpow (by positivity) (hgrow s hs) (by linarith)
  have h3 : (c * Real.exp (a * s)) ^ (-ε) = c ^ (-ε) * Real.exp (-ε * a * s) := by
    rw [Real.mul_rpow hc.le (Real.exp_pos _).le, ← Real.exp_mul]; congr 2; ring
  have h4 : El * K s ^ (-ε) ≤ E s := by
    have := mul_le_mul_of_nonneg_right (hE s hs) (Real.rpow_nonneg hKpos.le (-ε))
    calc El * K s ^ (-ε) ≤ E s * K s ^ ε * K s ^ (-ε) := this
      _ = E s := by rw [mul_assoc, h1, mul_one]
  calc El * c ^ (-ε) * Real.exp (-ε * a * s) = El * (c * Real.exp (a * s)) ^ (-ε) := by rw [h3]; ring
    _ ≤ El * K s ^ (-ε) := mul_le_mul_of_nonneg_left h2 hEl
    _ ≤ E s := h4

/-- Item 3a, `ε < 0` (`3 < D < 4 − 2x`): `m/E → A`, the same `A` as the free part, with a rate; `A ≠ 0` gives `|m| K^ε` between
two positive constants for large `s`, so `|m| → ∞` like `K^(−ε)`. -/
theorem m_limit_neg {T n : ℝ} {γ pP g p K m mP : ℝ → ℝ} {B C c a Bm : ℝ} (hg : Continuous g)
    (hγ : Continuous γ) (hp : Continuous p) (hpP : Continuous pP) (hx : mean T γ < 1) (hc : 0 < c) (ha : 0 < a)
    (hK : ∀ s, 0 ≤ s → HasDerivWithinAt K (K s * (1 - g s)) (Ici 0) s) (hK0 : 0 < K 0)
    (hB : ∀ s, |Pf T γ s| ≤ B) (hgrow : ∀ s, 0 ≤ s → c * Real.exp (a * s) ≤ K s)
    (hrate : ∀ s, 0 ≤ s → |g s - γ s| ≤ C / K s) (hratep : ∀ s, 0 ≤ s → |p s - pP s| ≤ C / K s)
    (hmP : ∀ s, HasDerivAt mP ((1 - γ s - n / 2) * mP s - n / 2 * pP s) s) (hBm : ∀ s, |mP s| ≤ Bm)
    (hm : ∀ s, 0 ≤ s → HasDerivWithinAt m ((1 - g s - n / 2) * m s - n / 2 * p s) (Ici 0) s)
    (hε : eps n (mean T γ) < 0) :
    ∃ A : ℝ, Tendsto (fun s => (m s - mP s) / Eg n g s) atTop (𝓝 A) ∧
      Tendsto (fun s => m s / Eg n g s) atTop (𝓝 A) ∧
      (∀ s, 0 ≤ s → |m s / Eg n g s - A| ≤
        (tailR n C Bm (K 0) (eps n (mean T γ)) (B + C / (c * a)) c / ((1 - eps n (mean T γ)) * a) +
          Bm / (Elo (K 0) (eps n (mean T γ)) (B + C / (c * a)) * c ^ (-eps n (mean T γ)))) *
          Real.exp (-(-eps n (mean T γ) * a) * s)) ∧
      (∀ s, 0 ≤ s →
        (tailR n C Bm (K 0) (eps n (mean T γ)) (B + C / (c * a)) c / ((1 - eps n (mean T γ)) * a) +
          Bm / (Elo (K 0) (eps n (mean T γ)) (B + C / (c * a)) * c ^ (-eps n (mean T γ)))) *
          Real.exp (-(-eps n (mean T γ) * a) * s) ≤ |A| / 2 →
        |A| / 2 * Elo (K 0) (eps n (mean T γ)) (B + C / (c * a)) ≤ |m s| * K s ^ eps n (mean T γ) ∧
          |m s| * K s ^ eps n (mean T γ) ≤ 3 / 2 * |A| * Ehi (K 0) (eps n (mean T γ)) (B + C / (c * a))) := by
  obtain ⟨A, h1, h2, -, -⟩ := w_limit hg hγ hp hpP hx hc ha hK hK0 hB hgrow hrate hratep hmP hBm hm (by linarith)
  have hEl := Elo_pos (eps n (mean T γ)) (B + C / (c * a)) hK0
  have hη2 : 0 < -eps n (mean T γ) * a := by nlinarith
  have hη1 : 0 < (1 - eps n (mean T γ)) * a := by nlinarith
  have hgrowE := E_grow_neg (E := Eg n g) hc hε hgrow
    (fun s hs => (E_K_bounds hg hγ hx hc ha hK hK0 hB hgrow hrate hs).1) hEl.le
  set X : ℝ := Elo (K 0) (eps n (mean T γ)) (B + C / (c * a)) * c ^ (-eps n (mean T γ)) with hX
  set R1 : ℝ := tailR n C Bm (K 0) (eps n (mean T γ)) (B + C / (c * a)) c / ((1 - eps n (mean T γ)) * a) with hR1def
  have hBm0 : 0 ≤ Bm := (abs_nonneg _).trans (hBm 0)
  have hXpos : 0 < X := by
    have : 0 < c ^ (-eps n (mean T γ)) := Real.rpow_pos_of_pos hc _
    positivity
  have hR1 : 0 ≤ R1 := by
    have hC := rate_C_nonneg hc hgrow hrate
    rw [hR1def]; unfold tailR; positivity
  have hbound : ∀ s, 0 ≤ s → |m s / Eg n g s - A| ≤
      (R1 + Bm / X) * Real.exp (-(-eps n (mean T γ) * a) * s) := by
    intro s hs
    have hEpos : 0 < Eg n g s := Eint_pos _ s
    have e1 : m s / Eg n g s - A = ((m s - mP s) / Eg n g s - A) + mP s / Eg n g s := by ring
    have e2 : |mP s / Eg n g s| ≤ Bm / X * Real.exp (-(-eps n (mean T γ) * a) * s) := by
      rw [abs_div, abs_of_pos hEpos, div_le_iff₀ hEpos]
      have h5 := hgrowE s hs
      set e1 := Real.exp (-(-eps n (mean T γ) * a) * s) with he1
      set e2 := Real.exp (-eps n (mean T γ) * a * s) with he2
      have h12 : e1 * e2 = 1 := by rw [he1, he2, ← Real.exp_add]; ring_nf; simp
      have e3 : Bm / X * e1 * (X * e2) ≤ Bm / X * e1 * Eg n g s :=
        mul_le_mul_of_nonneg_left h5 (by positivity)
      have e4 : Bm / X * e1 * (X * e2) = Bm := by
        field_simp
        linear_combination Bm * h12
      linarith [hBm s]
    have e5 : Real.exp (-((1 - eps n (mean T γ)) * a) * s) ≤ Real.exp (-(-eps n (mean T γ) * a) * s) := by
      apply Real.exp_le_exp.2
      nlinarith
    have e6 := h2 s hs
    rw [e1]
    calc _ ≤ |(m s - mP s) / Eg n g s - A| + |mP s / Eg n g s| := abs_add_le _ _
      _ ≤ R1 * Real.exp (-((1 - eps n (mean T γ)) * a) * s) +
          Bm / X * Real.exp (-(-eps n (mean T γ) * a) * s) := add_le_add e6 e2
      _ ≤ _ := by
        have := mul_le_mul_of_nonneg_left e5 hR1
        nlinarith
  refine ⟨A, h1, ?_, hbound, fun s hs hsm => ?_⟩
  · rw [tendsto_iff_dist_tendsto_zero]
    have hlim := (exp_tendsto_zero hη2).const_mul (R1 + Bm / X)
    rw [mul_zero] at hlim
    refine squeeze_zero' (Eventually.of_forall fun s => dist_nonneg) ?_ hlim
    filter_upwards [eventually_ge_atTop 0] with s hs
    rw [Real.dist_eq]
    simpa using hbound s hs
  · exact two_sided_of_close (y := m) (E := Eg n g) (K := K) (Eint_pos _ s) hEl.le
      (E_K_bounds hg hγ hx hc ha hK hK0 hB hgrow hrate hs) ((hbound s hs).trans hsm)

/-- `|w| ≤ E (|w(0)| + ∫₀ˢ |f/E|)`. -/
theorem w_abs_le {a f w : ℝ → ℝ} (ha : Continuous a) (hf : Continuous f)
    (hw : ∀ s, 0 ≤ s → HasDerivWithinAt w (a s * w s + f s) (Ici 0) s) {s : ℝ} (hs : 0 ≤ s) :
    |w s| ≤ Eint a s * (|w 0| + ∫ t in (0 : ℝ)..s, |f t / Eint a t|) := by
  rw [var_const ha hf hw hs, abs_mul, abs_of_pos (Eint_pos a s)]
  refine mul_le_mul_of_nonneg_left ?_ (Eint_pos a s).le
  have hc : Continuous fun t => f t / Eint a t := hf.div (Eint_continuous ha) (fun t => (Eint_pos a t).ne')
  refine (abs_add_le _ _).trans ?_
  have : |∫ t in (0 : ℝ)..s, f t / Eint a t| ≤ ∫ t in (0 : ℝ)..s, |f t / Eint a t| :=
    intervalIntegral.abs_integral_le_integral_abs hs
  have h0 : |w 0| = |w 0 / Eint a 0| := by rw [Eint_zero, div_one]
  rw [var_const ha hf hw le_rfl] at h0
  simp only [intervalIntegral.integral_same, add_zero, Eint_zero, one_mul] at h0
  linarith

/-- `∫₀ˢ R exp (β t) ≤ (R/β) exp (β s)` for `β > 0`. -/
theorem exp_int_pos {R β : ℝ} (hR : 0 ≤ R) (hβ : 0 < β) (s : ℝ) :
    ∫ t in (0 : ℝ)..s, R * Real.exp (β * t) ≤ R / β * Real.exp (β * s) := by
  have hd : ∀ t ∈ uIcc (0 : ℝ) s, HasDerivAt (fun t => (R / β) * Real.exp (β * t)) (R * Real.exp (β * t)) t := by
    intro t _
    have h1 : HasDerivAt (fun t : ℝ => β * t) β t := by simpa using (hasDerivAt_id t).const_mul β
    have h2 := h1.exp.const_mul (R / β)
    convert h2 using 1
    field_simp
  rw [integral_eq_sub_of_hasDerivAt hd
    ((continuous_const.mul (Real.continuous_exp.comp (continuous_const.mul continuous_id))).intervalIntegrable _ _)]
  have : 0 ≤ R / β := by positivity
  have h3 : 0 ≤ R / β * Real.exp (β * 0) := by positivity
  linarith

/-- For `ε ≥ 1`: `|f/E| ≤ Cf/(El c₂^(1−ε)) exp ((ε − 1) κ s)` from `K ≤ c₂ exp (κ s)`. -/
theorem tail_F_bound_up {E K f : ℝ → ℝ} {Cf c₂ κ ε El : ℝ} (hc₂ : 0 < c₂) (hε : 1 ≤ ε)
    (hEl : 0 < El) (hCf : 0 ≤ Cf) (hKpos : ∀ s, 0 ≤ s → 0 < K s)
    (hup : ∀ s, 0 ≤ s → K s ≤ c₂ * Real.exp (κ * s))
    (hE : ∀ s, 0 ≤ s → 0 < E s ∧ El ≤ E s * K s ^ ε) (hf : ∀ s, 0 ≤ s → |f s| ≤ Cf / K s) :
    ∀ s, 0 ≤ s → |f s / E s| ≤ Cf / (El * c₂ ^ (1 - ε)) * Real.exp ((ε - 1) * κ * s) := by
  intro s hs
  have hK := hKpos s hs
  have hEpos := (hE s hs).1
  have h1 : K s ^ ε * K s ^ (1 - ε) = K s := by
    rw [← Real.rpow_add hK]; simp
  have h2 : (c₂ * Real.exp (κ * s)) ^ (1 - ε) ≤ K s ^ (1 - ε) :=
    Real.rpow_le_rpow_of_nonpos hK (hup s hs) (by linarith)
  have h4 : (c₂ * Real.exp (κ * s)) ^ (1 - ε) = c₂ ^ (1 - ε) * Real.exp ((1 - ε) * κ * s) := by
    rw [Real.mul_rpow hc₂.le (Real.exp_pos _).le, ← Real.exp_mul]; congr 2; ring
  have h3 : El * (c₂ ^ (1 - ε) * Real.exp ((1 - ε) * κ * s)) ≤ K s * E s := by
    rw [← h4]
    have := mul_le_mul (hE s hs).2 h2 (by positivity) (by have := (hE s hs).2; positivity)
    calc El * (c₂ * Real.exp (κ * s)) ^ (1 - ε) ≤ E s * K s ^ ε * K s ^ (1 - ε) := this
      _ = K s * E s := by rw [mul_assoc, h1]; ring
  have hcq : 0 < c₂ ^ (1 - ε) := Real.rpow_pos_of_pos hc₂ _
  have hden : 0 < El * (c₂ ^ (1 - ε) * Real.exp ((1 - ε) * κ * s)) := by positivity
  rw [abs_div, abs_of_pos hEpos, div_le_iff₀ hEpos]
  have e : Cf / (El * c₂ ^ (1 - ε)) * Real.exp ((ε - 1) * κ * s) * E s =
      Cf * E s / (El * (c₂ ^ (1 - ε) * Real.exp ((1 - ε) * κ * s))) := by
    have : Real.exp ((ε - 1) * κ * s) = (Real.exp ((1 - ε) * κ * s))⁻¹ := by
      rw [← Real.exp_neg]; congr 1; ring
    rw [this]; field_simp
  rw [e]
  refine (hf s hs).trans ?_
  rw [div_le_div_iff₀ hK hden]
  nlinarith [mul_le_mul_of_nonneg_left h3 hCf]

/-- Item 3b for `ε > 1`: `|m − m_P| ≤ C max (K^(−1), K^(−ε))`; the part `K^(−1)` comes from `g − γ`, `p − pP`. -/
theorem w_bound_gt_one {T n : ℝ} {γ pP g p K m mP : ℝ → ℝ} {B C c a Bm : ℝ} (hg : Continuous g)
    (hγ : Continuous γ) (hp : Continuous p) (hpP : Continuous pP) (hx : mean T γ < 1) (hc : 0 < c) (ha : 0 < a)
    (hK : ∀ s, 0 ≤ s → HasDerivWithinAt K (K s * (1 - g s)) (Ici 0) s) (hK0 : 0 < K 0)
    (hB : ∀ s, |Pf T γ s| ≤ B) (hgrow : ∀ s, 0 ≤ s → c * Real.exp (a * s) ≤ K s)
    (hrate : ∀ s, 0 ≤ s → |g s - γ s| ≤ C / K s) (hratep : ∀ s, 0 ≤ s → |p s - pP s| ≤ C / K s)
    (hmP : ∀ s, HasDerivAt mP ((1 - γ s - n / 2) * mP s - n / 2 * pP s) s) (hBm : ∀ s, |mP s| ≤ Bm)
    (hm : ∀ s, 0 ≤ s → HasDerivWithinAt m ((1 - g s - n / 2) * m s - n / 2 * p s) (Ici 0) s)
    (hε : 1 < eps n (mean T γ)) :
    ∃ C₁ : ℝ, ∀ s, 0 ≤ s →
      |m s - mP s| ≤ C₁ * max (K s ^ (-1 : ℝ)) (K s ^ (-eps n (mean T γ))) := by
  set ε := eps n (mean T γ) with hεdef
  set κ : ℝ := 1 - mean T γ with hκdef
  set M : ℝ := B + C / (c * a) with hMdef
  have hκ : 0 < κ := by rw [hκdef]; linarith
  have hKpos : ∀ s, 0 ≤ s → 0 < K s := fun s hs => lt_of_lt_of_le (by positivity) (hgrow s hs)
  have hC := rate_C_nonneg hc hgrow hrate
  have hBm0 : 0 ≤ Bm := (abs_nonneg _).trans (hBm 0)
  have hM : 0 ≤ M := by
    have := (abs_nonneg _).trans (hB 0)
    have : 0 ≤ C / (c * a) := by positivity
    rw [hMdef]; linarith
  have hmPc : Continuous mP := continuous_iff_continuousAt.2 fun s => (hmP s).continuousAt
  have hEl := Elo_pos ε M hK0
  have hc₁ : 0 < K 0 * Real.exp (-M) := by positivity
  have hc₂ : 0 < K 0 * Real.exp M := by positivity
  have hKb := fun s (hs : 0 ≤ s) => rate_K_bounds (T := T) hg hγ hc ha hK hK0 hB hgrow hrate hs
  have hfc : Continuous fun s => -(g s - γ s) * mP s - n / 2 * (p s - pP s) := by fun_prop
  have hac : Continuous fun t => 1 - g t - n / 2 := by fun_prop
  have hF := tail_F_bound_up (E := Eint fun t => 1 - g t - n / 2) (K := K)
    (f := fun s => -(g s - γ s) * mP s - n / 2 * (p s - pP s)) (Cf := (Bm + |n| / 2) * C) (c₂ := K 0 * Real.exp M)
    (κ := κ) hc₂ hε.le hEl (by positivity) hKpos (fun s hs => (hKb s hs).2)
    (fun s hs => ⟨Eint_pos _ s, (E_K_bounds hg hγ hx hc ha hK hK0 hB hgrow hrate hs).1⟩)
    (w_f_bound hBm hrate hratep)
  set Rp : ℝ := (Bm + |n| / 2) * C / (Elo (K 0) ε M * (K 0 * Real.exp M) ^ (1 - ε)) with hRp
  have hRp0 : 0 ≤ Rp := by
    have : 0 < (K 0 * Real.exp M) ^ (1 - ε) := Real.rpow_pos_of_pos hc₂ _
    rw [hRp]; positivity
  have hβ : 0 < (ε - 1) * κ := by nlinarith
  have hint : ∀ s, 0 ≤ s → ∫ t in (0 : ℝ)..s, |(-(g t - γ t) * mP t - n / 2 * (p t - pP t)) / Eint (fun t => 1 - g t - n / 2) t|
      ≤ Rp / ((ε - 1) * κ) * Real.exp ((ε - 1) * κ * s) := by
    intro s hs
    refine (intervalIntegral.integral_mono_on hs
      (((hfc.div (Eint_continuous hac) (fun t => (Eint_pos _ t).ne')).abs).intervalIntegrable _ _)
      ((continuous_const.mul (Real.continuous_exp.comp (continuous_const.mul continuous_id))).intervalIntegrable _ _)
      (fun t ht => hF t ht.1)).trans ?_
    exact exp_int_pos hRp0 hβ s
  have hbound : ∀ s, 0 ≤ s → |m s - mP s| ≤ Eg n g s * (|m 0 - mP 0| + Rp / ((ε - 1) * κ) * Real.exp ((ε - 1) * κ * s)) := by
    intro s hs
    have := w_abs_le (w := fun s => m s - mP s) hac hfc (w_deriv hm hmP) hs
    refine this.trans (mul_le_mul_of_nonneg_left ?_ (Eint_pos _ s).le)
    have := hint s hs
    linarith
  refine ⟨Ehi (K 0) ε M * |m 0 - mP 0| + Ehi (K 0) ε M * (Rp / ((ε - 1) * κ) / (K 0 * Real.exp (-M)) ^ (ε - 1)), fun s hs => ?_⟩
  have hKs := hKpos s hs
  have hEh := (E_K_bounds (n := n) hg hγ hx hc ha hK hK0 hB hgrow hrate hs).2
  have hEhpos : 0 ≤ Ehi (K 0) ε M := by unfold Ehi; positivity
  have hEK : Eg n g s ≤ Ehi (K 0) ε M * K s ^ (-ε) := by
    have h1 : K s ^ ε * K s ^ (-ε) = 1 := by rw [← Real.rpow_add hKs]; simp
    have := mul_le_mul_of_nonneg_right hEh (Real.rpow_nonneg hKs.le (-ε))
    calc Eg n g s = Eg n g s * K s ^ ε * K s ^ (-ε) := by rw [mul_assoc, h1, mul_one]
      _ ≤ _ := this
  have hexp : Real.exp ((ε - 1) * κ * s) ≤ K s ^ (ε - 1) / (K 0 * Real.exp (-M)) ^ (ε - 1) := by
    have h1 : Real.exp (κ * s) ≤ K s / (K 0 * Real.exp (-M)) := by
      rw [le_div_iff₀ hc₁]; have := (hKb s hs).1; linarith
    have h2 : Real.exp ((ε - 1) * κ * s) = Real.exp (κ * s) ^ (ε - 1) := by
      rw [← Real.exp_mul]; congr 1; ring
    rw [h2, ← Real.div_rpow hKs.le hc₁.le]
    exact Real.rpow_le_rpow (Real.exp_pos _).le h1 (by linarith)
  have hKK : K s ^ (-ε) * K s ^ (ε - 1) = K s ^ (-1 : ℝ) := by
    rw [← Real.rpow_add hKs]; congr 1; ring
  have hq1 : 0 ≤ K s ^ (-1 : ℝ) := Real.rpow_nonneg hKs.le _
  have hq2 : 0 ≤ K s ^ (-ε) := Real.rpow_nonneg hKs.le _
  have hcc : 0 < (K 0 * Real.exp (-M)) ^ (ε - 1) := Real.rpow_pos_of_pos hc₁ _
  have hmx1 := le_max_left (K s ^ (-1 : ℝ)) (K s ^ (-ε))
  have hmx2 := le_max_right (K s ^ (-1 : ℝ)) (K s ^ (-ε))
  refine (hbound s hs).trans ?_
  have hRq : 0 ≤ Rp / ((ε - 1) * κ) := by positivity
  have h3 : Eg n g s * (|m 0 - mP 0| + Rp / ((ε - 1) * κ) * Real.exp ((ε - 1) * κ * s)) ≤
      Ehi (K 0) ε M * K s ^ (-ε) * (|m 0 - mP 0| + Rp / ((ε - 1) * κ) *
        (K s ^ (ε - 1) / (K 0 * Real.exp (-M)) ^ (ε - 1))) :=
    mul_le_mul hEK (by have := mul_le_mul_of_nonneg_left hexp hRq; linarith) (by positivity)
      (by positivity)
  refine h3.trans ?_
  have e : Ehi (K 0) ε M * K s ^ (-ε) * (|m 0 - mP 0| + Rp / ((ε - 1) * κ) *
        (K s ^ (ε - 1) / (K 0 * Real.exp (-M)) ^ (ε - 1))) =
      Ehi (K 0) ε M * |m 0 - mP 0| * K s ^ (-ε) +
        Ehi (K 0) ε M * (Rp / ((ε - 1) * κ) / (K 0 * Real.exp (-M)) ^ (ε - 1)) * K s ^ (-1 : ℝ) := by
    rw [← hKK]; field_simp
  rw [e]
  have hA : 0 ≤ Ehi (K 0) ε M * |m 0 - mP 0| := by positivity
  have hB' : 0 ≤ Ehi (K 0) ε M * (Rp / ((ε - 1) * κ) / (K 0 * Real.exp (-M)) ^ (ε - 1)) := by positivity
  nlinarith [mul_le_mul_of_nonneg_left hmx2 hA, mul_le_mul_of_nonneg_left hmx1 hB']

/-- Item 3b for `ε = 1`: `|m − m_P| ≤ C (1 + s) K^(−1)`. -/
theorem w_bound_eq_one {T n : ℝ} {γ pP g p K m mP : ℝ → ℝ} {B C c a Bm : ℝ} (hg : Continuous g)
    (hγ : Continuous γ) (hp : Continuous p) (hpP : Continuous pP) (hx : mean T γ < 1) (hc : 0 < c) (ha : 0 < a)
    (hK : ∀ s, 0 ≤ s → HasDerivWithinAt K (K s * (1 - g s)) (Ici 0) s) (hK0 : 0 < K 0)
    (hB : ∀ s, |Pf T γ s| ≤ B) (hgrow : ∀ s, 0 ≤ s → c * Real.exp (a * s) ≤ K s)
    (hrate : ∀ s, 0 ≤ s → |g s - γ s| ≤ C / K s) (hratep : ∀ s, 0 ≤ s → |p s - pP s| ≤ C / K s)
    (hmP : ∀ s, HasDerivAt mP ((1 - γ s - n / 2) * mP s - n / 2 * pP s) s) (hBm : ∀ s, |mP s| ≤ Bm)
    (hm : ∀ s, 0 ≤ s → HasDerivWithinAt m ((1 - g s - n / 2) * m s - n / 2 * p s) (Ici 0) s)
    (hε : eps n (mean T γ) = 1) :
    ∃ C₁ : ℝ, ∀ s, 0 ≤ s → |m s - mP s| ≤ C₁ * (1 + s) * K s ^ (-1 : ℝ) := by
  set ε := eps n (mean T γ) with hεdef
  set κ : ℝ := 1 - mean T γ with hκdef
  set M : ℝ := B + C / (c * a) with hMdef
  have hκ : 0 < κ := by rw [hκdef]; linarith
  have hKpos : ∀ s, 0 ≤ s → 0 < K s := fun s hs => lt_of_lt_of_le (by positivity) (hgrow s hs)
  have hC := rate_C_nonneg hc hgrow hrate
  have hBm0 : 0 ≤ Bm := (abs_nonneg _).trans (hBm 0)
  have hmPc : Continuous mP := continuous_iff_continuousAt.2 fun s => (hmP s).continuousAt
  have hEl := Elo_pos ε M hK0
  have hc₂ : 0 < K 0 * Real.exp M := by positivity
  have hKb := fun s (hs : 0 ≤ s) => rate_K_bounds (T := T) hg hγ hc ha hK hK0 hB hgrow hrate hs
  have hfc : Continuous fun s => -(g s - γ s) * mP s - n / 2 * (p s - pP s) := by fun_prop
  have hac : Continuous fun t => 1 - g t - n / 2 := by fun_prop
  have hF := tail_F_bound_up (E := Eint fun t => 1 - g t - n / 2) (K := K)
    (f := fun s => -(g s - γ s) * mP s - n / 2 * (p s - pP s)) (Cf := (Bm + |n| / 2) * C) (c₂ := K 0 * Real.exp M)
    (κ := κ) hc₂ hε.ge hEl (by positivity) hKpos (fun s hs => (hKb s hs).2)
    (fun s hs => ⟨Eint_pos _ s, (E_K_bounds hg hγ hx hc ha hK hK0 hB hgrow hrate hs).1⟩)
    (w_f_bound hBm hrate hratep)
  set Rp : ℝ := (Bm + |n| / 2) * C / (Elo (K 0) ε M * (K 0 * Real.exp M) ^ (1 - ε)) with hRp
  have hRp0 : 0 ≤ Rp := by
    have : 0 < (K 0 * Real.exp M) ^ (1 - ε) := Real.rpow_pos_of_pos hc₂ _
    rw [hRp]; positivity
  have hint : ∀ s, 0 ≤ s → ∫ t in (0 : ℝ)..s, |(-(g t - γ t) * mP t - n / 2 * (p t - pP t)) / Eint (fun t => 1 - g t - n / 2) t|
      ≤ Rp * s := by
    intro s hs
    have h0 : ∀ t, 0 ≤ t → |(-(g t - γ t) * mP t - n / 2 * (p t - pP t)) / Eint (fun t => 1 - g t - n / 2) t| ≤ Rp := by
      intro t ht
      have := hF t ht
      rw [hε, sub_self, zero_mul, zero_mul, Real.exp_zero, mul_one] at this
      exact this
    refine (intervalIntegral.integral_mono_on hs
      (((hfc.div (Eint_continuous hac) (fun t => (Eint_pos _ t).ne')).abs).intervalIntegrable _ _)
      (continuous_const.intervalIntegrable _ _) (fun t ht => h0 t ht.1)).trans ?_
    rw [intervalIntegral.integral_const, smul_eq_mul]
    exact le_of_eq (by ring)
  have hbound : ∀ s, 0 ≤ s → |m s - mP s| ≤ Eg n g s * (|m 0 - mP 0| + Rp * s) := by
    intro s hs
    have := w_abs_le (w := fun s => m s - mP s) hac hfc (w_deriv hm hmP) hs
    refine this.trans (mul_le_mul_of_nonneg_left ?_ (Eint_pos _ s).le)
    have := hint s hs
    linarith
  refine ⟨Ehi (K 0) ε M * (|m 0 - mP 0| + Rp), fun s hs => ?_⟩
  have hKs := hKpos s hs
  have hEh := (E_K_bounds (n := n) hg hγ hx hc ha hK hK0 hB hgrow hrate hs).2
  have hEhpos : 0 ≤ Ehi (K 0) ε M := by unfold Ehi; positivity
  have hEK : Eg n g s ≤ Ehi (K 0) ε M * K s ^ (-1 : ℝ) := by
    have h1 : K s ^ ε * K s ^ (-ε) = 1 := by rw [← Real.rpow_add hKs]; simp
    have := mul_le_mul_of_nonneg_right hEh (Real.rpow_nonneg hKs.le (-ε))
    have h2 : Eg n g s ≤ Ehi (K 0) ε M * K s ^ (-ε) := by
      calc Eg n g s = Eg n g s * K s ^ ε * K s ^ (-ε) := by rw [mul_assoc, h1, mul_one]
        _ ≤ _ := this
    have h3 : -ε = -1 := by rw [hε]
    rwa [h3] at h2
  have hq : 0 ≤ K s ^ (-1 : ℝ) := Real.rpow_nonneg hKs.le _
  refine (hbound s hs).trans ?_
  calc Eg n g s * (|m 0 - mP 0| + Rp * s) ≤ Ehi (K 0) ε M * K s ^ (-1 : ℝ) * (|m 0 - mP 0| + Rp * s) :=
        mul_le_mul_of_nonneg_right hEK (by positivity)
    _ ≤ Ehi (K 0) ε M * K s ^ (-1 : ℝ) * ((|m 0 - mP 0| + Rp) * (1 + s)) := by
        refine mul_le_mul_of_nonneg_left ?_ (by positivity)
        nlinarith [mul_nonneg (abs_nonneg (m 0 - mP 0)) hs]
    _ = Ehi (K 0) ε M * (|m 0 - mP 0| + Rp) * (1 + s) * K s ^ (-1 : ℝ) := by ring

/-- If `|m| K^ε ≥ cμ > 0` for large `s`, `ε < 0` and `K ≥ c exp (a s)`, then `|m| → ∞`. -/
theorem abs_tendsto_of_lower {m K : ℝ → ℝ} {cμ c a ε S : ℝ} (hc : 0 < c) (ha : 0 < a) (hε : ε < 0)
    (hcμ : 0 < cμ) (hgrow : ∀ s, 0 ≤ s → c * Real.exp (a * s) ≤ K s)
    (hlow : ∀ s, S ≤ s → cμ ≤ |m s| * K s ^ ε) : Tendsto (fun s => |m s|) atTop atTop := by
  have hlim : Tendsto (fun s : ℝ => cμ * c ^ (-ε) * Real.exp (-ε * a * s)) atTop atTop := by
    have h1 : Tendsto (fun s : ℝ => -ε * a * s) atTop atTop :=
      tendsto_id.const_mul_atTop (by nlinarith)
    exact (Real.tendsto_exp_atTop.comp h1).const_mul_atTop (by have := Real.rpow_pos_of_pos hc (-ε); positivity)
  refine tendsto_atTop_mono' atTop ?_ hlim
  filter_upwards [eventually_ge_atTop (max S 0)] with s hs
  have hs0 : 0 ≤ s := (le_max_right _ _).trans hs
  have hsS : S ≤ s := (le_max_left _ _).trans hs
  have hKpos : 0 < K s := lt_of_lt_of_le (by positivity) (hgrow s hs0)
  have h1 : K s ^ ε * K s ^ (-ε) = 1 := by rw [← Real.rpow_add hKpos]; simp
  have h2 : (c * Real.exp (a * s)) ^ (-ε) ≤ K s ^ (-ε) :=
    Real.rpow_le_rpow (by positivity) (hgrow s hs0) (by linarith)
  have h3 : (c * Real.exp (a * s)) ^ (-ε) = c ^ (-ε) * Real.exp (-ε * a * s) := by
    rw [Real.mul_rpow hc.le (Real.exp_pos _).le, ← Real.exp_mul]; congr 2; ring
  have h4 : cμ * K s ^ (-ε) ≤ |m s| := by
    have := mul_le_mul_of_nonneg_right (hlow s hsS) (Real.rpow_nonneg hKpos.le (-ε))
    calc cμ * K s ^ (-ε) ≤ |m s| * K s ^ ε * K s ^ (-ε) := this
      _ = |m s| := by rw [mul_assoc, h1, mul_one]
  calc cμ * c ^ (-ε) * Real.exp (-ε * a * s) = cμ * (c * Real.exp (a * s)) ^ (-ε) := by rw [h3]; ring
    _ ≤ cμ * K s ^ (-ε) := mul_le_mul_of_nonneg_left h2 hcμ.le
    _ ≤ |m s| := h4

/-- Item 3a, the last clause: for `ε < 0` and `A ≠ 0`, `|m| → ∞` (like `K^(−ε)`: see `m_limit_neg`). -/
theorem m_neg_diverges {T n : ℝ} {γ pP g p K m mP : ℝ → ℝ} {B C c a Bm : ℝ} (hg : Continuous g)
    (hγ : Continuous γ) (hp : Continuous p) (hpP : Continuous pP) (hx : mean T γ < 1) (hc : 0 < c) (ha : 0 < a)
    (hK : ∀ s, 0 ≤ s → HasDerivWithinAt K (K s * (1 - g s)) (Ici 0) s) (hK0 : 0 < K 0)
    (hB : ∀ s, |Pf T γ s| ≤ B) (hgrow : ∀ s, 0 ≤ s → c * Real.exp (a * s) ≤ K s)
    (hrate : ∀ s, 0 ≤ s → |g s - γ s| ≤ C / K s) (hratep : ∀ s, 0 ≤ s → |p s - pP s| ≤ C / K s)
    (hmP : ∀ s, HasDerivAt mP ((1 - γ s - n / 2) * mP s - n / 2 * pP s) s) (hBm : ∀ s, |mP s| ≤ Bm)
    (hm : ∀ s, 0 ≤ s → HasDerivWithinAt m ((1 - g s - n / 2) * m s - n / 2 * p s) (Ici 0) s)
    (hε : eps n (mean T γ) < 0) :
    ∃ A : ℝ, Tendsto (fun s => m s / Eg n g s) atTop (𝓝 A) ∧ (A ≠ 0 → Tendsto (fun s => |m s|) atTop atTop) := by
  obtain ⟨A, -, h2, h3, h4⟩ := m_limit_neg hg hγ hp hpP hx hc ha hK hK0 hB hgrow hrate hratep hmP hBm hm hε
  refine ⟨A, h2, fun hA => ?_⟩
  have hη2 : 0 < -eps n (mean T γ) * a := by nlinarith
  obtain ⟨S, hS⟩ := exp_small (η := -eps n (mean T γ) * a) hη2 (r := |A| / 2) (by have := abs_pos.2 hA; positivity)
    (R := tailR n C Bm (K 0) (eps n (mean T γ)) (B + C / (c * a)) c / ((1 - eps n (mean T γ)) * a) +
      Bm / (Elo (K 0) (eps n (mean T γ)) (B + C / (c * a)) * c ^ (-eps n (mean T γ))))
  refine abs_tendsto_of_lower (S := max S 0) (cμ := |A| / 2 * Elo (K 0) (eps n (mean T γ)) (B + C / (c * a))) hc ha hε
    (by have := abs_pos.2 hA; have := Elo_pos (eps n (mean T γ)) (B + C / (c * a)) hK0; positivity) hgrow ?_
  intro s hs
  have hs0 : 0 ≤ s := (le_max_right _ _).trans hs
  exact (h4 s hs0 (hS s ((le_max_left _ _).trans hs))).1

/-- Item 3b for `ε < 1`: `m − m_P` is `O(K^(−ε))`, `|m − m_P| ≤ Ehi (|w(0)| + 2 R/η) K^(−ε)` on `s ≥ 0`. -/
theorem w_bound_lt_one {T n : ℝ} {γ pP g p K m mP : ℝ → ℝ} {B C c a Bm : ℝ} (hg : Continuous g)
    (hγ : Continuous γ) (hp : Continuous p) (hpP : Continuous pP) (hx : mean T γ < 1) (hc : 0 < c) (ha : 0 < a)
    (hK : ∀ s, 0 ≤ s → HasDerivWithinAt K (K s * (1 - g s)) (Ici 0) s) (hK0 : 0 < K 0)
    (hB : ∀ s, |Pf T γ s| ≤ B) (hgrow : ∀ s, 0 ≤ s → c * Real.exp (a * s) ≤ K s)
    (hrate : ∀ s, 0 ≤ s → |g s - γ s| ≤ C / K s) (hratep : ∀ s, 0 ≤ s → |p s - pP s| ≤ C / K s)
    (hmP : ∀ s, HasDerivAt mP ((1 - γ s - n / 2) * mP s - n / 2 * pP s) s) (hBm : ∀ s, |mP s| ≤ Bm)
    (hm : ∀ s, 0 ≤ s → HasDerivWithinAt m ((1 - g s - n / 2) * m s - n / 2 * p s) (Ici 0) s)
    (hε : eps n (mean T γ) < 1) {s : ℝ} (hs : 0 ≤ s) :
    |m s - mP s| ≤ Ehi (K 0) (eps n (mean T γ)) (B + C / (c * a)) *
      (|m 0 - mP 0| + 2 * (tailR n C Bm (K 0) (eps n (mean T γ)) (B + C / (c * a)) c /
        ((1 - eps n (mean T γ)) * a))) * K s ^ (-eps n (mean T γ)) := by
  obtain ⟨A, -, h2, h3, -⟩ := w_limit hg hγ hp hpP hx hc ha hK hK0 hB hgrow hrate hratep hmP hBm hm hε
  set R1 : ℝ := tailR n C Bm (K 0) (eps n (mean T γ)) (B + C / (c * a)) c / ((1 - eps n (mean T γ)) * a) with hR1def
  have hC := rate_C_nonneg hc hgrow hrate
  have hBm0 : 0 ≤ Bm := (abs_nonneg _).trans (hBm 0)
  have hR1 : 0 ≤ R1 := by
    have := Elo_pos (eps n (mean T γ)) (B + C / (c * a)) hK0
    have hq : 0 < 1 - eps n (mean T γ) := by linarith
    rw [hR1def]; unfold tailR; positivity
  have hKs : 0 < K s := lt_of_lt_of_le (by positivity) (hgrow s hs)
  have hEpos : 0 < Eg n g s := Eint_pos _ s
  have hq : 0 < 1 - eps n (mean T γ) := by linarith
  have hex : Real.exp (-((1 - eps n (mean T γ)) * a) * s) ≤ 1 := by
    rw [Real.exp_le_one_iff]
    have : 0 ≤ (1 - eps n (mean T γ)) * a := by positivity
    nlinarith
  have h4 : |(m s - mP s) / Eg n g s| ≤ |m 0 - mP 0| + 2 * R1 := by
    have e1 := h2 s hs
    have e2 := abs_sub_abs_le_abs_sub ((m s - mP s) / Eg n g s) A
    have e3 : R1 * Real.exp (-((1 - eps n (mean T γ)) * a) * s) ≤ R1 := by
      calc _ ≤ R1 * 1 := mul_le_mul_of_nonneg_left hex hR1
        _ = R1 := mul_one _
    linarith
  have h5 : |m s - mP s| = |(m s - mP s) / Eg n g s| * Eg n g s := by
    rw [abs_div, abs_of_pos hEpos]; field_simp
  have hEh := (E_K_bounds (n := n) hg hγ hx hc ha hK hK0 hB hgrow hrate hs).2
  have hEK : Eg n g s ≤ Ehi (K 0) (eps n (mean T γ)) (B + C / (c * a)) * K s ^ (-eps n (mean T γ)) := by
    have h1 : K s ^ (eps n (mean T γ)) * K s ^ (-eps n (mean T γ)) = 1 := by rw [← Real.rpow_add hKs]; simp
    have := mul_le_mul_of_nonneg_right hEh (Real.rpow_nonneg hKs.le (-eps n (mean T γ)))
    calc Eg n g s = Eg n g s * K s ^ (eps n (mean T γ)) * K s ^ (-eps n (mean T γ)) := by rw [mul_assoc, h1, mul_one]
      _ ≤ _ := this
  rw [h5]
  calc |(m s - mP s) / Eg n g s| * Eg n g s ≤ (|m 0 - mP 0| + 2 * R1) * Eg n g s :=
        mul_le_mul_of_nonneg_right h4 hEpos.le
    _ ≤ (|m 0 - mP 0| + 2 * R1) * (Ehi (K 0) (eps n (mean T γ)) (B + C / (c * a)) * K s ^ (-eps n (mean T γ))) :=
        mul_le_mul_of_nonneg_left hEK (by positivity)
    _ = _ := by ring

end

end DSS.HorizonRate
