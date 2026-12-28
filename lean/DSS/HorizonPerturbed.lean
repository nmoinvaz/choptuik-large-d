import DSS.HorizonExponent
import Mathlib.MeasureTheory.Integral.IntegrableOn

/-!
# The exponent at the horizon when the coefficients only tend to the periodic ones (#1329; proof/FORMAL.md row 111)

`HorizonExponent.lean` proves the exponent for the limit system, where `g` is periodic. On the real solution `g` and `p`
approach their periodic limits like `1/K`. This file proves the step as far as it is an ordinary differential equation
statement, on `[0, ∞)`:

* `perturbed_bounded`: if `δ`, `δ₂` are continuous and integrable on `[0, ∞)`, `K' = K (1 − g + δ₂)` with `K(0) > 0`, and
  `μ' = (1 − g − n/2 + δ) μ` with `μ(0) ≠ 0` (right derivatives on `s ≥ 0`), `g` continuous and `T`-periodic with `ḡ < 1`,
  then `|μ| K^ε` lies between two positive constants on `s ≥ 0`, `ε = (n/2 − 1 + ḡ)/(1 − ḡ)`.
* `perturbed_unique`: `ε` is the only exponent with that property.
* `perturbed_bounded_K`: the same with `K' = K (1 − g)` (`δ₂ = 0`, `K` of item 1).

A function continuous on `[0, ∞)` extends continuously to `ℝ`, so `δ`, `δ₂ : ℝ → ℝ` continuous is no restriction on `[0, ∞)`.

What is NOT proved here and stays an assumption or a fact of the computation:

* that `g` and `p` of the real solution converge to periodic functions at all, and that `δ = g − g_per` and
  `δ₂` are integrable on `[0, ∞)` (a rate like `1/K` is integrable against `ds`, since `K ≥ c exp ((1 − ḡ) s)`; the rate itself
  is not proved);
* that the free part of the numerical solution is not 0 (`μ(0) ≠ 0`): `μ` is `m` minus the part forced by `p`, and the forced
  part is also perturbed. Here `μ` solves the free equation, so a perturbed forcing is a further step that is not made.
-/

namespace DSS.HorizonPerturbed

open Set Filter Topology MeasureTheory Real intervalIntegral DSS.HorizonExponent

noncomputable section

/-- A linear equation `y' = a y` on `s ≥ 0` (right derivatives): `y s = y 0 exp (∫₀^s a)`. -/
theorem ode_half {a y : ℝ → ℝ} (ha : Continuous a)
    (hy : ∀ s, 0 ≤ s → HasDerivWithinAt y (a s * y s) (Ici 0) s) {s : ℝ} (hs : 0 ≤ s) :
    y s = y 0 * Real.exp (∫ t in (0 : ℝ)..s, a t) := by
  have hA : ∀ s, HasDerivAt (fun s => ∫ t in (0 : ℝ)..s, a t) (a s) s := fun s =>
    (ha.integral_hasStrictDerivAt 0 s).hasDerivAt
  set h : ℝ → ℝ := fun s => y s * Real.exp (-∫ t in (0 : ℝ)..s, a t) with hh
  have hd : ∀ x ∈ Ico 0 s, HasDerivWithinAt h 0 (Ici x) x := by
    intro x hx
    have h1 := ((hy x hx.1).mono (Ici_subset_Ici.2 hx.1)).mul ((hA x).neg.exp.hasDerivWithinAt (s := Ici x))
    convert h1 using 1
    ring
  have hc : ContinuousOn h (Icc 0 s) := by
    intro x hx
    have h1 := (hy x hx.1).continuousWithinAt.mono (fun z (hz : z ∈ Icc (0 : ℝ) s) => (hz.1 : (0 : ℝ) ≤ z))
    have h2 : Continuous (fun s => Real.exp (-∫ t in (0 : ℝ)..s, a t)) :=
      Real.continuous_exp.comp (continuous_iff_continuousAt.2 fun s => (hA s).continuousAt).neg
    exact h1.mul h2.continuousWithinAt
  have := constant_of_has_deriv_right_zero hc hd s ⟨hs, le_rfl⟩
  simp only [hh, intervalIntegral.integral_same, neg_zero, Real.exp_zero, mul_one] at this
  have h2 : y s * Real.exp (-∫ t in (0 : ℝ)..s, a t) * Real.exp (∫ t in (0 : ℝ)..s, a t) = y s := by
    rw [mul_assoc, ← Real.exp_add]; simp
  rw [← h2, this]

/-- `|∫₀^s δ| ≤ ∫_{[0,∞)} |δ|` for `δ` integrable on `[0, ∞)`. -/
theorem int_abs_le {δ : ℝ → ℝ} (hδ : IntegrableOn δ (Ici 0)) {s : ℝ} (hs : 0 ≤ s) :
    |∫ t in (0 : ℝ)..s, δ t| ≤ ∫ t in Ici (0 : ℝ), |δ t| := by
  have h1 : |∫ t in (0 : ℝ)..s, δ t| ≤ ∫ t in (0 : ℝ)..s, |δ t| :=
    intervalIntegral.abs_integral_le_integral_abs hs
  have hI : IntegrableOn (fun t => |δ t|) (Ici 0) := hδ.abs
  have h2 : ∫ t in (0 : ℝ)..s, |δ t| = ∫ t in Ioc (0 : ℝ) s, |δ t| :=
    intervalIntegral.integral_of_le hs
  have h3 : ∫ t in Ioc (0 : ℝ) s, |δ t| ≤ ∫ t in Ici (0 : ℝ), |δ t| :=
    setIntegral_mono_set hI (Filter.Eventually.of_forall fun t => abs_nonneg _)
      (Filter.Eventually.of_forall (fun t ht => (Ioc_subset_Icc_self.trans Icc_subset_Ici_self) ht))
  linarith

theorem int_pert {g e : ℝ → ℝ} (hg : Continuous g) (he : Continuous e) (c s : ℝ) :
    ∫ t in (0 : ℝ)..s, (c - g t + e t) = c * s - Phi g s + ∫ t in (0 : ℝ)..s, e t := by
  have h1 : Continuous fun t => c - g t := by fun_prop
  rw [intervalIntegral.integral_add (h1.intervalIntegrable _ _) (he.intervalIntegrable _ _),
    integral_c_sub hg]

/-- The product `|μ| K^δ'` is `C exp (λ s) exp (W s)` with `W` bounded on `s ≥ 0` and `λ = (1 − ḡ)(δ' − ε)`. -/
theorem perturbed_form {T n : ℝ} {g δ δ₂ K μ : ℝ → ℝ} (hT : 0 < T) (hg : Continuous g)
    (hgp : Function.Periodic g T) (hx : mean T g < 1) (hδc : Continuous δ) (hδ : IntegrableOn δ (Ici 0))
    (hδ₂c : Continuous δ₂) (hδ₂ : IntegrableOn δ₂ (Ici 0))
    (hK : ∀ s, 0 ≤ s → HasDerivWithinAt K (K s * (1 - g s + δ₂ s)) (Ici 0) s) (hK0 : 0 < K 0)
    (hμ : ∀ s, 0 ≤ s → HasDerivWithinAt μ ((1 - g s - n / 2 + δ s) * μ s) (Ici 0) s) (hμ0 : μ 0 ≠ 0)
    (δ' : ℝ) :
    ∃ C M : ℝ, 0 < C ∧ ∃ W : ℝ → ℝ, (∀ s, 0 ≤ s → |W s| ≤ M) ∧
      ∀ s, 0 ≤ s → |μ s| * K s ^ δ' =
        C * Real.exp (((1 - mean T g) * (δ' - eps n (mean T g))) * s) * Real.exp (W s) := by
  obtain ⟨B, hB⟩ := Pf_bounded hT hg hgp
  set L : ℝ := ∫ t in Ici (0 : ℝ), |δ t|
  set L₂ : ℝ := ∫ t in Ici (0 : ℝ), |δ₂ t|
  have hfK : ∀ s, 0 ≤ s → K s = K 0 * Real.exp ((1 - mean T g) * s + (-Pf T g s + ∫ t in (0 : ℝ)..s, δ₂ t)) := by
    intro s hs
    have h := ode_half (a := fun s => 1 - g s + δ₂ s) (by fun_prop)
      (fun s hs => by rw [mul_comm]; exact hK s hs) hs
    rw [h, int_pert hg hδ₂c]
    congr 2
    unfold Pf; ring
  have hfμ : ∀ s, 0 ≤ s → μ s = μ 0 * Real.exp ((1 - n / 2 - mean T g) * s + (-Pf T g s + ∫ t in (0 : ℝ)..s, δ t)) := by
    intro s hs
    have h := ode_half (a := fun s => 1 - g s - n / 2 + δ s) (by fun_prop) hμ hs
    have e : ∀ t, 1 - g t - n / 2 + δ t = (1 - n / 2) - g t + δ t := fun t => by ring
    simp_rw [e] at h
    rw [h, int_pert hg hδc]
    congr 2
    unfold Pf; ring
  refine ⟨|μ 0| * K 0 ^ δ', |1 + δ'| * B + L + |δ'| * L₂, by have := abs_pos.2 hμ0; positivity,
    fun s => -(1 + δ') * Pf T g s + (∫ t in (0 : ℝ)..s, δ t) + δ' * ∫ t in (0 : ℝ)..s, δ₂ t, ?_, ?_⟩
  · intro s hs
    have h1 := int_abs_le hδ hs
    have h2 := int_abs_le hδ₂ hs
    have h3 : |(-(1 + δ') * Pf T g s)| ≤ |1 + δ'| * B := by
      rw [abs_mul, abs_neg]; exact mul_le_mul_of_nonneg_left (hB s) (abs_nonneg _)
    have h4 : |δ' * ∫ t in (0 : ℝ)..s, δ₂ t| ≤ |δ'| * L₂ := by
      rw [abs_mul]; exact mul_le_mul_of_nonneg_left h2 (abs_nonneg _)
    calc _ ≤ |(-(1 + δ') * Pf T g s) + (∫ t in (0 : ℝ)..s, δ t)| + |δ' * ∫ t in (0 : ℝ)..s, δ₂ t| := abs_add_le _ _
      _ ≤ |(-(1 + δ') * Pf T g s)| + |(∫ t in (0 : ℝ)..s, δ t)| + |δ' * ∫ t in (0 : ℝ)..s, δ₂ t| := by
          gcongr; exact abs_add_le _ _
      _ ≤ _ := by linarith
  · intro s hs
    rw [hfμ s hs, hfK s hs, abs_mul_rpow hK0]
    have h := lam_eq (n := n) (δ := δ') hx
    rw [mul_assoc _ (Real.exp _), ← Real.exp_add]
    congr 2
    linear_combination s * h

/-- Item 8: with `δ`, `δ₂` continuous and integrable on `[0, ∞)`, `|μ| K^ε` stays between two positive constants. -/
theorem perturbed_bounded {T n : ℝ} {g δ δ₂ K μ : ℝ → ℝ} (hT : 0 < T) (hg : Continuous g)
    (hgp : Function.Periodic g T) (hx : mean T g < 1) (hδc : Continuous δ) (hδ : IntegrableOn δ (Ici 0))
    (hδ₂c : Continuous δ₂) (hδ₂ : IntegrableOn δ₂ (Ici 0))
    (hK : ∀ s, 0 ≤ s → HasDerivWithinAt K (K s * (1 - g s + δ₂ s)) (Ici 0) s) (hK0 : 0 < K 0)
    (hμ : ∀ s, 0 ≤ s → HasDerivWithinAt μ ((1 - g s - n / 2 + δ s) * μ s) (Ici 0) s) (hμ0 : μ 0 ≠ 0) :
    ∃ a b : ℝ, 0 < a ∧ ∀ s, 0 ≤ s → a ≤ |μ s| * K s ^ eps n (mean T g) ∧
      |μ s| * K s ^ eps n (mean T g) ≤ b := by
  obtain ⟨C, M, hC, W, hW, hF⟩ :=
    perturbed_form hT hg hgp hx hδc hδ hδ₂c hδ₂ hK hK0 hμ hμ0 (eps n (mean T g))
  obtain ⟨a, b, ha, hab⟩ := rate_bounded (S := Ici 0) hC (W := W) (F := fun s => |μ s| * K s ^ eps n (mean T g))
    (fun s hs => hW s hs) (lam := ((1 - mean T g) * (eps n (mean T g) - eps n (mean T g)))) (by simp)
    (fun s hs => hF s hs)
  exact ⟨a, b, ha, fun s hs => hab s hs⟩

/-- Item 8: `ε` is the only exponent with that property on `s ≥ 0`. -/
theorem perturbed_unique {T n δ' : ℝ} {g δ δ₂ K μ : ℝ → ℝ} (hT : 0 < T) (hg : Continuous g)
    (hgp : Function.Periodic g T) (hx : mean T g < 1) (hδc : Continuous δ) (hδ : IntegrableOn δ (Ici 0))
    (hδ₂c : Continuous δ₂) (hδ₂ : IntegrableOn δ₂ (Ici 0))
    (hK : ∀ s, 0 ≤ s → HasDerivWithinAt K (K s * (1 - g s + δ₂ s)) (Ici 0) s) (hK0 : 0 < K 0)
    (hμ : ∀ s, 0 ≤ s → HasDerivWithinAt μ ((1 - g s - n / 2 + δ s) * μ s) (Ici 0) s) (hμ0 : μ 0 ≠ 0)
    (hb : ∃ a b : ℝ, 0 < a ∧ ∀ s, 0 ≤ s → a ≤ |μ s| * K s ^ δ' ∧ |μ s| * K s ^ δ' ≤ b) :
    δ' = eps n (mean T g) := by
  obtain ⟨C, M, hC, W, hW, hF⟩ :=
    perturbed_form hT hg hgp hx hδc hδ hδ₂c hδ₂ hK hK0 hμ hμ0 δ'
  have hz := rate_zero hC (W := W) (F := fun s => |μ s| * K s ^ δ') hW hF hb
  have h1 : 0 < 1 - mean T g := by linarith
  have := (mul_eq_zero.1 hz).resolve_left h1.ne'
  linarith

/-- Item 8 with `K` of item 1 (`K' = K (1 − g)` on `s ≥ 0`, `δ₂ = 0`). -/
theorem perturbed_bounded_K {T n : ℝ} {g δ K μ : ℝ → ℝ} (hT : 0 < T) (hg : Continuous g)
    (hgp : Function.Periodic g T) (hx : mean T g < 1) (hδc : Continuous δ) (hδ : IntegrableOn δ (Ici 0))
    (hK : ∀ s, 0 ≤ s → HasDerivWithinAt K (K s * (1 - g s)) (Ici 0) s) (hK0 : 0 < K 0)
    (hμ : ∀ s, 0 ≤ s → HasDerivWithinAt μ ((1 - g s - n / 2 + δ s) * μ s) (Ici 0) s) (hμ0 : μ 0 ≠ 0) :
    ∃ a b : ℝ, 0 < a ∧ ∀ s, 0 ≤ s → a ≤ |μ s| * K s ^ eps n (mean T g) ∧
      |μ s| * K s ^ eps n (mean T g) ≤ b :=
  perturbed_bounded (δ₂ := fun _ => 0) hT hg hgp hx hδc hδ continuous_const
    (integrableOn_zero) (fun s hs => by simpa using hK s hs) hK0 hμ hμ0

end

end DSS.HorizonPerturbed
