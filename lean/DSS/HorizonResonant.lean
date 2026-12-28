import DSS.HorizonExponent

/-!
# The resonant case of the forced equation (#1329; proof/FORMAL.md row 112)

notes/CAUCHY_HORIZON.md section 2 says the second equation `m' = (1 − g − n/2) m − (n/2) p` "has a periodic solution forced by P
and a free part". `HorizonExponent.periodic_unique` proves that for `n/2 − 1 + ḡ ≠ 0`. This file treats the case it leaves out,
`n/2 − 1 + ḡ = 0`, i.e. `ε = 0`, `D = 4 − 2x` (`HorizonExponent.eps_zero_iff`).

There the free equation has a positive `T`-periodic solution `E` (`res_E_periodic`). With `I = ∫₀ᵀ p/E`:

* `resonant_periodic_iff`: for `n ≠ 0` (for `n = 0` the forcing is 0 and `m = 0` is periodic), the equation has a periodic
  solution if and only if `I = 0`.
* `resonant_linear`: if `I ≠ 0` there is one number `c ≠ 0` such that every solution `m` has `|m(s) − c s E(s)| ≤ C` for all `s`
  (`C` depends on the solution, `c` does not).
* `resonant_unbounded`: then `|m(s)| → ∞` as `s → ∞`.
* `resonant_log`: if also `c₁ exp (κ s) ≤ K ≤ c₂ exp (κ s)` for `s ≥ 0` (`κ > 0`, item 1 of `HorizonExponent`), then `|m|` lies
  between `α ln K − C` and `β ln K + C`: it grows like `ln K`.

What it means for the field's slope. `m = dφ/d ln r` on an ingoing ray, and the distance to the horizon in `ln r` is
`y ~ 1/K` (`HorizonField.lean`). So at `D = 4 − 2x` with `I ≠ 0` the slope across the horizon is not finite: it grows like
`ln (1/y)`, and the field `φ − φ_h` is of size `y ln (1/y)`, with an infinite slope. The echoing solutions have `I = 0`: their
field changes sign after half a period, `p (s + T/2) = −p s` and `g (s + T/2) = g s`, so `E` has period `T/2` and the two halves of
the integral cancel. That step is not proved in this file. `review/check_leanhorizon2.py` has a sample without the symmetry,
where `I ≠ 0`. For `D = 4` itself `x > 0` gives `ε > 0` and the case does not arise.

Assumed, not proved: `n ≠ 0` (`D ≠ 2`) and the resonance `n/2 − 1 + ḡ = 0` (`hres`); `E` is any positive solution of the free
equation (`hE`, `hEpos`).
-/

namespace DSS.HorizonResonant

open Set Filter Topology MeasureTheory Real intervalIntegral DSS.HorizonExponent

noncomputable section

/-- Variation of constants on the whole line: `m' = a m + f` and `E' = a E` with `E > 0` give `m = E (m(0)/E(0) + ∫₀ˢ f/E)`. -/
theorem forced_full {a f E m : ℝ → ℝ} (hf : Continuous f) (hE : ∀ s, HasDerivAt E (a s * E s) s)
    (hpos : ∀ s, 0 < E s) (hm : ∀ s, HasDerivAt m (a s * m s + f s) s) (s : ℝ) :
    m s = E s * (m 0 / E 0 + ∫ t in (0 : ℝ)..s, f t / E t) := by
  have hEc : Continuous E := continuous_iff_continuousAt.2 fun s => (hE s).continuousAt
  have hc : Continuous fun t => f t / E t := hf.div hEc (fun t => (hpos t).ne')
  have hJ : ∀ s, HasDerivAt (fun s => ∫ t in (0 : ℝ)..s, f t / E t) (f s / E s) s := fun s =>
    (hc.integral_hasStrictDerivAt 0 s).hasDerivAt
  have hu : ∀ s, HasDerivAt (fun s => m s / E s - ∫ t in (0 : ℝ)..s, f t / E t) 0 s := by
    intro s
    have h1 := (hm s).div (hE s) (hpos s).ne'
    have h2 := h1.sub (hJ s)
    convert h2 using 1
    have := (hpos s).ne'
    field_simp
    ring
  have hk := is_const_of_deriv_eq_zero (fun s => (hu s).differentiableAt) (fun s => (hu s).deriv) s 0
  simp only [intervalIntegral.integral_same, sub_zero] at hk
  have := (hpos s).ne'
  have h3 : m s / E s = m 0 / E 0 + ∫ t in (0 : ℝ)..s, f t / E t := by linarith
  rw [← h3]
  field_simp

/-- At `n/2 − 1 + ḡ = 0` a positive solution of the free equation is `T`-periodic. -/
theorem res_E_periodic {T n : ℝ} {g E : ℝ → ℝ} (hT : 0 < T) (hg : Continuous g) (hgp : Function.Periodic g T)
    (hres : n / 2 - 1 + mean T g = 0) (hE : ∀ s, HasDerivAt E ((1 - g s - n / 2) * E s) s) :
    Function.Periodic E T := by
  have hf := fun s => hom_form (T := T) hg (1 - n / 2) (y := E) (fun s => by convert hE s using 2; ring) s
  have h0 : (1 - n / 2 - mean T g) = 0 := by linarith
  intro s
  rw [hf s, hf (s + T), h0]
  simp only [zero_mul, Real.exp_zero, mul_one, (Pf_periodic hT hg hgp) s]

/-- At `n/2 − 1 + ḡ = 0` a positive solution of the free equation lies between two positive constants. -/
theorem res_E_bounds {T n : ℝ} {g E : ℝ → ℝ} (hT : 0 < T) (hg : Continuous g) (hgp : Function.Periodic g T)
    (hres : n / 2 - 1 + mean T g = 0) (hE : ∀ s, HasDerivAt E ((1 - g s - n / 2) * E s) s)
    (hEpos : ∀ s, 0 < E s) : ∃ e₀ e₁ : ℝ, 0 < e₀ ∧ ∀ s, e₀ ≤ E s ∧ E s ≤ e₁ := by
  obtain ⟨B, hB⟩ := Pf_bounded hT hg hgp
  have hf := fun s => hom_form (T := T) hg (1 - n / 2) (y := E) (fun s => by convert hE s using 2; ring) s
  have h0 : (1 - n / 2 - mean T g) = 0 := by linarith
  have hE0 := hEpos 0
  refine ⟨E 0 * Real.exp (-B), E 0 * Real.exp B, by positivity, fun s => ?_⟩
  have hs := abs_le.1 (hB s)
  rw [hf s, h0]
  simp only [zero_mul, Real.exp_zero, mul_one]
  exact ⟨mul_le_mul_of_nonneg_left (Real.exp_le_exp.2 (by linarith)) hE0.le,
    mul_le_mul_of_nonneg_left (Real.exp_le_exp.2 (by linarith)) hE0.le⟩

/-- The integrand `−(n/2) p/E` of the variation of constants is continuous and `T`-periodic. -/
theorem res_h_periodic {T n : ℝ} {g p E : ℝ → ℝ} (hT : 0 < T) (hg : Continuous g) (hgp : Function.Periodic g T)
    (hpp : Function.Periodic p T) (hres : n / 2 - 1 + mean T g = 0)
    (hE : ∀ s, HasDerivAt E ((1 - g s - n / 2) * E s) s) :
    Function.Periodic (fun t => -(n / 2) * p t / E t) T := by
  have hEp := res_E_periodic hT hg hgp hres hE
  intro t
  simp only [hpp t, hEp t]

theorem res_h_continuous {n : ℝ} {g p E : ℝ → ℝ} (hpc : Continuous p)
    (hE : ∀ s, HasDerivAt E ((1 - g s - n / 2) * E s) s) (hEpos : ∀ s, 0 < E s) :
    Continuous (fun t => -(n / 2) * p t / E t) := by
  have hEc : Continuous E := continuous_iff_continuousAt.2 fun s => (hE s).continuousAt
  exact (continuous_const.mul hpc).div hEc (fun t => (hEpos t).ne')

theorem res_int_h {n : ℝ} {p E : ℝ → ℝ} (T : ℝ) :
    ∫ t in (0 : ℝ)..T, -(n / 2) * p t / E t = -(n / 2) * ∫ t in (0 : ℝ)..T, p t / E t := by
  rw [← intervalIntegral.integral_const_mul]
  exact intervalIntegral.integral_congr (fun t _ => by simp only [mul_div_assoc])

/-- `m' = (1 − g − n/2) m − (n/2) p` solved by `forced_full`. -/
theorem res_form {n : ℝ} {g p E m : ℝ → ℝ} (hpc : Continuous p)
    (hE : ∀ s, HasDerivAt E ((1 - g s - n / 2) * E s) s) (hEpos : ∀ s, 0 < E s)
    (hm : ∀ s, HasDerivAt m ((1 - g s - n / 2) * m s - n / 2 * p s) s) (s : ℝ) :
    m s = E s * (m 0 / E 0 + ∫ t in (0 : ℝ)..s, -(n / 2) * p t / E t) :=
  forced_full (a := fun s => 1 - g s - n / 2) (f := fun t => -(n / 2) * p t) (continuous_const.mul hpc) hE hEpos
    (fun s => by have := hm s; convert this using 1; ring) s

/-- The resonant case: a periodic solution exists if and only if `∫₀ᵀ p/E = 0`. -/
theorem resonant_periodic_iff {T n : ℝ} {g p E : ℝ → ℝ} (hT : 0 < T) (hg : Continuous g)
    (hgp : Function.Periodic g T) (hpc : Continuous p) (hpp : Function.Periodic p T) (hn : n ≠ 0)
    (hres : n / 2 - 1 + mean T g = 0) (hE : ∀ s, HasDerivAt E ((1 - g s - n / 2) * E s) s)
    (hEpos : ∀ s, 0 < E s) :
    (∃ m : ℝ → ℝ, Function.Periodic m T ∧ ∀ s, HasDerivAt m ((1 - g s - n / 2) * m s - n / 2 * p s) s) ↔
      ∫ t in (0 : ℝ)..T, p t / E t = 0 := by
  have hEp := res_E_periodic hT hg hgp hres hE
  have hEc : Continuous E := continuous_iff_continuousAt.2 fun s => (hE s).continuousAt
  have hhc := res_h_continuous (n := n) (g := g) hpc hE hEpos
  have hhp := res_h_periodic hT hg hgp hpp hres hE
  constructor
  · rintro ⟨m, hper, hm⟩
    have h1 := res_form hpc hE hEpos hm T
    have h2 : m T = m 0 := by have := hper 0; simpa using this
    have h3 : E T = E 0 := by have := hEp 0; simpa using this
    rw [h2, h3, res_int_h] at h1
    have hE0 := (hEpos 0).ne'
    have h4 : E 0 * (-(n / 2) * ∫ t in (0 : ℝ)..T, p t / E t) = 0 := by
      field_simp at h1 ⊢
      linarith
    rcases mul_eq_zero.1 h4 with h | h
    · exact absurd h hE0
    · rcases mul_eq_zero.1 h with h | h
      · exact absurd (by linarith : n = 0) hn
      · exact h
  · intro hI
    set J : ℝ → ℝ := fun s => ∫ t in (0 : ℝ)..s, -(n / 2) * p t / E t with hJ
    have hJd : ∀ s, HasDerivAt J (-(n / 2) * p s / E s) s := fun s =>
      (hhc.integral_hasStrictDerivAt 0 s).hasDerivAt
    refine ⟨fun s => E s * (1 + J s), ?_, ?_⟩
    · intro s
      have h1 : J (s + T) = J s + ∫ t in (0 : ℝ)..T, -(n / 2) * p t / E t := by
        have h2 : ∫ t in s..s + T, -(n / 2) * p t / E t = ∫ t in (0 : ℝ)..T, -(n / 2) * p t / E t := by
          have := hhp.intervalIntegral_add_eq s 0
          simpa using this
        have h3 := intervalIntegral.integral_add_adjacent_intervals
          (hhc.intervalIntegrable (μ := volume) 0 s) (hhc.intervalIntegrable (μ := volume) s (s + T))
        simp only [hJ]
        rw [← h3, h2]
      rw [res_int_h, hI, mul_zero, add_zero] at h1
      simp only [h1, hEp s]
    · intro s
      have := (hE s).mul ((hasDerivAt_const s (1 : ℝ)).add (hJd s))
      convert this using 1
      have := (hEpos s).ne'
      simp only [Pi.add_apply]
      field_simp
      ring

/-- The resonant case, `∫₀ᵀ p/E ≠ 0`: every solution is `c s E(s)` up to a bounded function, with one `c ≠ 0`. -/
theorem resonant_linear {T n : ℝ} {g p E : ℝ → ℝ} (hT : 0 < T) (hg : Continuous g)
    (hgp : Function.Periodic g T) (hpc : Continuous p) (hpp : Function.Periodic p T) (hn : n ≠ 0)
    (hres : n / 2 - 1 + mean T g = 0) (hE : ∀ s, HasDerivAt E ((1 - g s - n / 2) * E s) s)
    (hEpos : ∀ s, 0 < E s) (hI : ∫ t in (0 : ℝ)..T, p t / E t ≠ 0) :
    ∃ c : ℝ, c ≠ 0 ∧ ∀ m : ℝ → ℝ, (∀ s, HasDerivAt m ((1 - g s - n / 2) * m s - n / 2 * p s) s) →
      ∃ C : ℝ, ∀ s, |m s - c * s * E s| ≤ C := by
  have hhc := res_h_continuous (n := n) (g := g) hpc hE hEpos
  have hhp := res_h_periodic hT hg hgp hpp hres hE
  obtain ⟨Bh, hBh⟩ := Pf_bounded hT hhc hhp
  obtain ⟨e₀, e₁, he₀, he⟩ := res_E_bounds hT hg hgp hres hE hEpos
  have hc0 : mean T (fun t => -(n / 2) * p t / E t) ≠ 0 := by
    unfold mean
    rw [res_int_h]
    have : -(n / 2) * (∫ t in (0 : ℝ)..T, p t / E t) ≠ 0 :=
      mul_ne_zero (by intro h; apply hn; linarith) hI
    exact div_ne_zero this hT.ne'
  refine ⟨mean T (fun t => -(n / 2) * p t / E t), hc0, fun m hm => ?_⟩
  refine ⟨e₁ * (|m 0 / E 0| + Bh), fun s => ?_⟩
  have h1 := res_form hpc hE hEpos hm s
  have h2 : m s - mean T (fun t => -(n / 2) * p t / E t) * s * E s =
      E s * (m 0 / E 0 + Pf T (fun t => -(n / 2) * p t / E t) s) := by
    rw [h1]
    unfold Pf Phi
    ring
  rw [h2, abs_mul, abs_of_pos (hEpos s)]
  have h3 : |m 0 / E 0 + Pf T (fun t => -(n / 2) * p t / E t) s| ≤ |m 0 / E 0| + Bh :=
    (abs_add_le _ _).trans (by linarith [hBh s])
  have h4 : 0 ≤ |m 0 / E 0| + Bh := le_trans (abs_nonneg _) h3
  calc E s * |m 0 / E 0 + Pf T (fun t => -(n / 2) * p t / E t) s|
      ≤ E s * (|m 0 / E 0| + Bh) := mul_le_mul_of_nonneg_left h3 (hEpos s).le
    _ ≤ e₁ * (|m 0 / E 0| + Bh) := mul_le_mul_of_nonneg_right (he s).2 h4

/-- The resonant case, `∫₀ᵀ p/E ≠ 0`: every solution is unbounded, `|m(s)| → ∞`. -/
theorem resonant_unbounded {T n : ℝ} {g p E : ℝ → ℝ} (hT : 0 < T) (hg : Continuous g)
    (hgp : Function.Periodic g T) (hpc : Continuous p) (hpp : Function.Periodic p T) (hn : n ≠ 0)
    (hres : n / 2 - 1 + mean T g = 0) (hE : ∀ s, HasDerivAt E ((1 - g s - n / 2) * E s) s)
    (hEpos : ∀ s, 0 < E s) (hI : ∫ t in (0 : ℝ)..T, p t / E t ≠ 0) {m : ℝ → ℝ}
    (hm : ∀ s, HasDerivAt m ((1 - g s - n / 2) * m s - n / 2 * p s) s) :
    Tendsto (fun s => |m s|) atTop atTop := by
  obtain ⟨c, hc, hlin⟩ := resonant_linear hT hg hgp hpc hpp hn hres hE hEpos hI
  obtain ⟨C, hC⟩ := hlin m hm
  obtain ⟨e₀, e₁, he₀, he⟩ := res_E_bounds hT hg hgp hres hE hEpos
  have hlim : Tendsto (fun s : ℝ => |c| * e₀ * s - C) atTop atTop :=
    tendsto_atTop_add_const_right _ _ (tendsto_id.const_mul_atTop (by positivity))
  refine tendsto_atTop_mono' atTop ?_ hlim
  filter_upwards [eventually_ge_atTop 0] with s hs
  have h1 := hC s
  have h2 : |c * s * E s| ≤ |m s| + C := by
    have := abs_sub_abs_le_abs_sub (c * s * E s) (m s)
    rw [abs_sub_comm] at this
    linarith
  have h3 : |c * s * E s| = |c| * s * E s := by
    rw [abs_mul, abs_mul, abs_of_nonneg hs, abs_of_pos (hEpos s)]
  have h4 : |c| * e₀ * s ≤ |c| * s * E s := by
    have := (he s).1
    nlinarith [mul_nonneg (abs_nonneg c) hs]
  linarith

/-- The resonant case: `|m|` grows like `ln K` when `K` is between `c₁ exp (κ s)` and `c₂ exp (κ s)` on `s ≥ 0`. -/
theorem resonant_log {T n κ c₁ c₂ : ℝ} {g p E K : ℝ → ℝ} (hT : 0 < T) (hg : Continuous g)
    (hgp : Function.Periodic g T) (hpc : Continuous p) (hpp : Function.Periodic p T) (hn : n ≠ 0)
    (hres : n / 2 - 1 + mean T g = 0) (hE : ∀ s, HasDerivAt E ((1 - g s - n / 2) * E s) s)
    (hEpos : ∀ s, 0 < E s) (hI : ∫ t in (0 : ℝ)..T, p t / E t ≠ 0) (hκ : 0 < κ) (hc₁ : 0 < c₁)
    (hK : ∀ s, 0 ≤ s → c₁ * Real.exp (κ * s) ≤ K s ∧ K s ≤ c₂ * Real.exp (κ * s)) :
    ∃ α β : ℝ, 0 < α ∧ 0 < β ∧ ∀ m : ℝ → ℝ,
      (∀ s, HasDerivAt m ((1 - g s - n / 2) * m s - n / 2 * p s) s) →
      ∃ C : ℝ, ∀ s, 0 ≤ s → α * Real.log (K s) - C ≤ |m s| ∧ |m s| ≤ β * Real.log (K s) + C := by
  obtain ⟨c, hc, hlin⟩ := resonant_linear hT hg hgp hpc hpp hn hres hE hEpos hI
  obtain ⟨e₀, e₁, he₀, he⟩ := res_E_bounds hT hg hgp hres hE hEpos
  have hcpos : 0 < |c| := abs_pos.2 hc
  refine ⟨|c| * e₀ / κ, |c| * e₁ / κ, by positivity,
    by have := (he 0).1.trans (he 0).2; have : 0 < e₁ := lt_of_lt_of_le he₀ this; positivity, fun m hm => ?_⟩
  obtain ⟨C, hC⟩ := hlin m hm
  have he1 : 0 < e₁ := lt_of_lt_of_le he₀ ((he 0).1.trans (he 0).2)
  refine ⟨C + |c| * e₁ / κ * |Real.log c₁| + |c| * e₀ / κ * |Real.log c₂|, fun s hs => ?_⟩
  have hKpos : 0 < K s := lt_of_lt_of_le (by positivity) (hK s hs).1
  have hlo : Real.log c₁ + κ * s ≤ Real.log (K s) := by
    have := Real.log_le_log (by positivity) (hK s hs).1
    rwa [Real.log_mul hc₁.ne' (Real.exp_pos _).ne', Real.log_exp] at this
  have hhi : Real.log (K s) ≤ Real.log c₂ + κ * s := by
    have hc₂ : 0 < c₂ := by
      have := (hK s hs); nlinarith [Real.exp_pos (κ * s), mul_pos hc₁ (Real.exp_pos (κ * s))]
    have := Real.log_le_log hKpos (hK s hs).2
    rwa [Real.log_mul hc₂.ne' (Real.exp_pos _).ne', Real.log_exp] at this
  have h1 := hC s
  have h3 : |c * s * E s| = |c| * s * E s := by
    rw [abs_mul, abs_mul, abs_of_nonneg hs, abs_of_pos (hEpos s)]
  have hEs := he s
  have ha1 : |c| * e₀ * s ≤ |m s| + C := by
    have := abs_sub_abs_le_abs_sub (c * s * E s) (m s)
    rw [abs_sub_comm] at this
    nlinarith [mul_nonneg (abs_nonneg c) hs]
  have hb1 : |m s| ≤ |c| * e₁ * s + C := by
    have := abs_sub_abs_le_abs_sub (m s) (c * s * E s)
    nlinarith [mul_nonneg (abs_nonneg c) hs]
  have hs1 : s ≤ (Real.log (K s) - Real.log c₁) / κ := by
    rw [le_div_iff₀ hκ]; linarith
  have hs2 : (Real.log (K s) - Real.log c₂) / κ ≤ s := by
    rw [div_le_iff₀ hκ]; linarith
  have e1 : |c| * e₁ * s ≤ |c| * e₁ * ((Real.log (K s) - Real.log c₁) / κ) :=
    mul_le_mul_of_nonneg_left hs1 (by positivity)
  have e0 : |c| * e₀ * ((Real.log (K s) - Real.log c₂) / κ) ≤ |c| * e₀ * s :=
    mul_le_mul_of_nonneg_left hs2 (by positivity)
  have q1 : |c| * e₁ * ((Real.log (K s) - Real.log c₁) / κ) =
      |c| * e₁ / κ * Real.log (K s) - |c| * e₁ / κ * Real.log c₁ := by ring
  have q0 : |c| * e₀ * ((Real.log (K s) - Real.log c₂) / κ) =
      |c| * e₀ / κ * Real.log (K s) - |c| * e₀ / κ * Real.log c₂ := by ring
  have r1 : |c| * e₁ / κ * Real.log c₁ ≥ -(|c| * e₁ / κ * |Real.log c₁|) := by
    have := neg_abs_le (Real.log c₁)
    nlinarith [mul_le_mul_of_nonneg_left this (by positivity : 0 ≤ |c| * e₁ / κ)]
  have r0 : |c| * e₀ / κ * Real.log c₂ ≤ |c| * e₀ / κ * |Real.log c₂| :=
    mul_le_mul_of_nonneg_left (le_abs_self _) (by positivity)
  have n1 : 0 ≤ |c| * e₁ / κ * |Real.log c₁| := by positivity
  have n0 : 0 ≤ |c| * e₀ / κ * |Real.log c₂| := by positivity
  constructor
  · linarith
  · linarith

end

end DSS.HorizonResonant
