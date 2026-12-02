import DSS.Proposition3

/-!
# Proposition 3 of the math paper, consequences (i) and (iii) (#1135)

`DSS/Proposition3.lean` proves Proposition 3 and its consequence (ii): along the characteristic θ = θ₀ + ω ln(1 − x²)
the amplitude of the fast mode is A₀(θ₀) g(x), g = x/(1 − x)·exp(−∫₀ˣ 2tF²/(1 − t²) dt) > 0. This file proves:

1. the characteristic through (0, θ₀) passes through every x of (−1, 1) and reaches θ₀ at x = 0, and every point lies
   on exactly one of them (`chr_zero`, `tendsto_chr`, `chr_eq_iff`);
2. the gravity integral is an integral over the phase, ∫₀ˣ 2tF(θ(t))²/(1 − t²) dt = (1/ω)∫ from θ(x) to θ₀ of F², for
   continuous F and ω ≠ 0 (`int_kern_eq`); for F of period 2π it equals −⟨F²⟩ ln(1 − x²) + (H(θ₀) − H(θ(x)))/ω, with
   ⟨F²⟩ = (1/2π)∫₀^{2π} F² and H(θ) = ∫₀^θ F² − ⟨F²⟩θ periodic and bounded (`int_kern_light_cone`, `Hosc_periodic`,
   `Hosc_bound`), so the remainder is bounded uniformly in θ₀ and x (`light_cone_bound`);
3. consequence (i): the gravity factor exp(−∫₀ˣ …) multiplies the gravity-free factor x/(1 − x), does not depend on n,
   is at most 1 on 0 ≤ x < 1 (`g_eq`, `gravity_le_one`), equals (1 − x²)^⟨F²⟩ e^ψ with |ψ| ≤ C uniformly
   (`gravity_light_cone`), and tends to 0 at the light cone when ⟨F²⟩ > 0 (`gravity_tendsto_zero`); the fast mode
   δp − δm = e^(−nΦ)(A − A(1 − x)/(1 + x)) of a solution of eq:transport is, at every (x, θ),
   2A₀(θ − ω ln(1 − x²))·x^(2−n)(1 − x²)^(n/2 − 1 + ⟨F²⟩)·e^ψ with |ψ| ≤ C (`consequence_i`, from the exact form
   `fastDiff_eq`);
4. consequence (iii): along a characteristic x^(n−2)(δp − δm) → 2A₀(θ₀) as x → 0⁺, so the fast mode is the branch
   x^(2−n) (`centre_limit`); if it is bounded near x = 0 for n > 2, or tends to 0 there for n ≥ 2, then A₀(θ₀) = 0
   (`regular_of_bounded`, `regular_of_tendsto_zero`), and a differentiable solution of eq:transport with that
   property on every characteristic is 0 on 0 < x < 1 (`consequence_iii`, `consequence_iii_vanish`);
5. controls, false statements proved false: without ω ≠ 0 the remainder of item 2 is unbounded (`control_w0`); with
   the sign of ⟨F²⟩ flipped it is unbounded (`control_exponent_sign`); at n = 2 a bounded fast mode allows A₀ ≠ 0
   (`control_n2`); x^(n−1) in place of x^(n−2) does not give the limit 2A₀ (`control_centre_power`).

The statements are about the leading-order amplitude A for fixed n. That the regularity of a solution of the full
linear problem at the centre makes this leading-order term bounded there (the WKB expansion is taken at fixed x as
n → ∞, the centre limit at fixed n) is not proved here. The number "about 40 over 0.72 ≤ x ≤ 0.9" is not a statement
of this file.
-/

namespace DSS.Proposition3Cons

open Filter Topology Set intervalIntegral DSS.Proposition3

noncomputable section

/-! ## 1. The characteristics -/

theorem chr_zero (w θ0 : ℝ) : chr w θ0 0 = θ0 := by simp [chr]

/-- Every point (x, θ) lies on exactly one characteristic, the one through (0, θ − ω ln(1 − x²)). -/
theorem chr_eq_iff (w θ0 θ x : ℝ) : chr w θ0 x = θ ↔ θ0 = θ - w * Real.log (1 - x ^ 2) := by
  unfold chr
  constructor <;> intro h <;> linarith

/-- Every characteristic reaches x = 0, at its θ₀. -/
theorem tendsto_chr (w θ0 : ℝ) : Tendsto (chr w θ0) (𝓝 0) (𝓝 θ0) := by
  have := (hasDerivAt_chr w θ0 (x := 0) ⟨by norm_num, by norm_num⟩).continuousAt.tendsto
  rwa [chr_zero] at this

/-! ## 2. The gravity integral over the phase -/

theorem uIcc_sub {x : ℝ} (hx : x ∈ Ioo (-1 : ℝ) 1) : uIcc 0 x ⊆ Ioo (-1) 1 := by
  intro t ht
  rw [mem_uIcc] at ht
  rcases ht with ⟨a, b⟩ | ⟨a, b⟩ <;> constructor <;> linarith [hx.1, hx.2]

theorem kern_eq_comp (F : ℝ → ℝ) {w : ℝ} (hw : w ≠ 0) (θ0 t : ℝ) :
    kern F w θ0 t = -(1 / w) * (((fun θ => F θ ^ 2) ∘ chr w θ0) t * (-(2 * w * t) / (1 - t ^ 2))) := by
  simp only [kern, Function.comp, div_eq_mul_inv]
  field_simp

/-- The substitution θ = θ₀ + ω ln(1 − t²), dθ = −2ωt/(1 − t²) dt: the gravity integral is (1/ω)∫ from θ(x) to θ₀
of F². -/
theorem int_kern_eq {F : ℝ → ℝ} (hF : Continuous F) {w : ℝ} (hw : w ≠ 0) (θ0 : ℝ) {x : ℝ}
    (hx : x ∈ Ioo (-1 : ℝ) 1) :
    ∫ t in (0 : ℝ)..x, kern F w θ0 t = (∫ θ in chr w θ0 x..θ0, F θ ^ 2) / w := by
  have hs := uIcc_sub hx
  have hd : ∀ t ∈ uIcc 0 x, HasDerivAt (chr w θ0) (-(2 * w * t) / (1 - t ^ 2)) t :=
    fun t ht => hasDerivAt_chr w θ0 (hs ht)
  have hc : ContinuousOn (fun t : ℝ => -(2 * w * t) / (1 - t ^ 2)) (uIcc 0 x) := by
    apply ContinuousOn.div (by fun_prop) (by fun_prop)
    intro t ht
    have := hs ht
    nlinarith [this.1, this.2]
  have hsub := integral_comp_mul_deriv (g := fun θ => F θ ^ 2) hd hc (hF.pow 2)
  simp_rw [kern_eq_comp F hw θ0]
  rw [intervalIntegral.integral_const_mul, hsub, chr_zero, intervalIntegral.integral_symm]
  field_simp

/-- ⟨F²⟩ = (1/2π)∫₀^{2π} F², the mean of F² over a period. -/
def avgF2 (F : ℝ → ℝ) : ℝ := (∫ θ in (0 : ℝ)..2 * Real.pi, F θ ^ 2) / (2 * Real.pi)

/-- H(θ) = ∫₀^θ F² − ⟨F²⟩θ. -/
def Hosc (F : ℝ → ℝ) (θ : ℝ) : ℝ := (∫ φ in (0 : ℝ)..θ, F φ ^ 2) - avgF2 F * θ

theorem intervalIntegrable_sq {F : ℝ → ℝ} (hF : Continuous F) (a b : ℝ) :
    IntervalIntegrable (fun θ => F θ ^ 2) MeasureTheory.volume a b :=
  (hF.pow 2).intervalIntegrable a b

theorem Hosc_periodic {F : ℝ → ℝ} (hF : Continuous F) (hp : Function.Periodic F (2 * Real.pi)) :
    Function.Periodic (Hosc F) (2 * Real.pi) := by
  intro θ
  have hp2 : Function.Periodic (fun θ => F θ ^ 2) (2 * Real.pi) := fun θ => by simp only [hp θ]
  have hpi := Real.pi_pos
  simp only [Hosc]
  rw [← integral_add_adjacent_intervals (intervalIntegrable_sq hF 0 θ) (intervalIntegrable_sq hF θ _),
    hp2.intervalIntegral_add_eq θ 0, zero_add, avgF2]
  field_simp
  ring

theorem continuous_Hosc {F : ℝ → ℝ} (hF : Continuous F) : Continuous (Hosc F) := by
  unfold Hosc
  exact (intervalIntegral.continuous_primitive (intervalIntegrable_sq hF) 0).sub (continuous_const.mul continuous_id)

theorem Hosc_bound {F : ℝ → ℝ} (hF : Continuous F) (hp : Function.Periodic F (2 * Real.pi)) :
    ∃ C, ∀ θ, |Hosc F θ| ≤ C := by
  obtain ⟨C, hC⟩ := isBounded_iff_forall_norm_le.1
    ((Hosc_periodic hF hp).isBounded_of_continuous (by positivity) (continuous_Hosc hF))
  exact ⟨C, fun θ => by simpa using hC _ (mem_range_self θ)⟩

/-- The gravity integral is −⟨F²⟩ ln(1 − x²) plus (H(θ₀) − H(θ(x)))/ω. -/
theorem int_kern_light_cone {F : ℝ → ℝ} (hF : Continuous F) {w : ℝ} (hw : w ≠ 0) (θ0 : ℝ) {x : ℝ}
    (hx : x ∈ Ioo (-1 : ℝ) 1) :
    (∫ t in (0 : ℝ)..x, kern F w θ0 t) + avgF2 F * Real.log (1 - x ^ 2) =
      (Hosc F θ0 - Hosc F (chr w θ0 x)) / w := by
  rw [int_kern_eq hF hw θ0 hx,
    ← integral_interval_sub_left (intervalIntegrable_sq hF 0 θ0) (intervalIntegrable_sq hF 0 (chr w θ0 x))]
  simp only [Hosc, chr]
  field_simp
  ring

/-- For F of period 2π and ω ≠ 0, ∫₀ˣ 2tF(θ(t))²/(1 − t²) dt + ⟨F²⟩ ln(1 − x²) is bounded uniformly in θ₀ and x. -/
theorem light_cone_bound {F : ℝ → ℝ} (hF : Continuous F) (hp : Function.Periodic F (2 * Real.pi)) {w : ℝ}
    (hw : w ≠ 0) :
    ∃ C, ∀ θ0, ∀ x ∈ Ioo (-1 : ℝ) 1, |(∫ t in (0 : ℝ)..x, kern F w θ0 t) + avgF2 F * Real.log (1 - x ^ 2)| ≤ C := by
  obtain ⟨C, hC⟩ := Hosc_bound hF hp
  refine ⟨2 * C / |w|, fun θ0 x hx => ?_⟩
  rw [int_kern_light_cone hF hw θ0 hx, abs_div]
  have h1 := abs_le.1 (hC θ0)
  have h2 := abs_le.1 (hC (chr w θ0 x))
  gcongr
  exact abs_le.2 ⟨by linarith, by linarith⟩

/-! ## 3. Consequence (i): the size of the gravity factor -/

/-- g is the gravity-free factor x/(1 − x) times the gravity factor, which does not depend on n. -/
theorem g_eq (F : ℝ → ℝ) (w θ0 x : ℝ) :
    g F w θ0 x = x / (1 - x) * Real.exp (-∫ t in (0 : ℝ)..x, kern F w θ0 t) ∧ g 0 w θ0 x = x / (1 - x) := by
  refine ⟨rfl, ?_⟩
  simp [g, kern]

theorem kern_nonneg (F : ℝ → ℝ) (w θ0 : ℝ) {t : ℝ} (ht : t ∈ Ico (0 : ℝ) 1) : 0 ≤ kern F w θ0 t := by
  unfold kern
  have := ht.1
  apply div_nonneg (by positivity)
  nlinarith [ht.2]

/-- Gravity never increases the amplitude: the gravity factor is at most 1 on 0 ≤ x < 1. -/
theorem gravity_le_one (F : ℝ → ℝ) (w θ0 : ℝ) {x : ℝ} (hx : x ∈ Ico (0 : ℝ) 1) :
    Real.exp (-∫ t in (0 : ℝ)..x, kern F w θ0 t) ≤ 1 := by
  rw [Real.exp_le_one_iff, neg_nonpos]
  exact intervalIntegral.integral_nonneg hx.1 fun t ht => kern_nonneg F w θ0 ⟨ht.1, lt_of_le_of_lt ht.2 hx.2⟩

/-- Near the light cone the gravity factor is (1 − x²)^⟨F²⟩ times e^ψ, |ψ| ≤ C uniformly in θ₀ and x. -/
theorem gravity_light_cone {F : ℝ → ℝ} (hF : Continuous F) (hp : Function.Periodic F (2 * Real.pi)) {w : ℝ}
    (hw : w ≠ 0) :
    ∃ C, ∀ θ0, ∀ x ∈ Ioo (-1 : ℝ) 1, ∃ ψ, |ψ| ≤ C ∧
      Real.exp (-∫ t in (0 : ℝ)..x, kern F w θ0 t) = (1 - x ^ 2) ^ avgF2 F * Real.exp ψ := by
  obtain ⟨C, hC⟩ := light_cone_bound hF hp hw
  refine ⟨C, fun θ0 x hx => ⟨-((∫ t in (0 : ℝ)..x, kern F w θ0 t) + avgF2 F * Real.log (1 - x ^ 2)), ?_, ?_⟩⟩
  · rw [abs_neg]
    exact hC θ0 x hx
  · have hq : 0 < 1 - x ^ 2 := by nlinarith [hx.1, hx.2]
    rw [Real.rpow_def_of_pos hq, ← Real.exp_add]
    congr 1
    ring

/-- With ⟨F²⟩ > 0 the gravity factor tends to 0 at the light cone: gravity acts at order 1. -/
theorem gravity_tendsto_zero {F : ℝ → ℝ} (hF : Continuous F) (hp : Function.Periodic F (2 * Real.pi)) {w : ℝ}
    (hw : w ≠ 0) (θ0 : ℝ) (havg : 0 < avgF2 F) :
    Tendsto (fun x => Real.exp (-∫ t in (0 : ℝ)..x, kern F w θ0 t)) (𝓝[<] 1) (𝓝 0) := by
  obtain ⟨C, hC⟩ := gravity_light_cone hF hp hw
  have hr : Tendsto (fun x : ℝ => (1 - x ^ 2) ^ avgF2 F * Real.exp C) (𝓝[<] 1) (𝓝 0) := by
    have h1 : ContinuousAt (fun x : ℝ => (1 - x ^ 2) ^ avgF2 F) 1 :=
      (Real.continuousAt_rpow_const _ _ (Or.inr havg.le)).comp (by fun_prop)
    have := (h1.tendsto.mono_left (nhdsWithin_le_nhds (s := Iio 1))).mul_const (Real.exp C)
    simpa [Real.zero_rpow havg.ne'] using this
  refine squeeze_zero' (Eventually.of_forall fun x => (Real.exp_pos _).le) ?_ hr
  filter_upwards [Ioo_mem_nhdsLT (by norm_num : (-1 : ℝ) < 1)] with x hx
  obtain ⟨ψ, hψ, he⟩ := hC θ0 x hx
  have hq : 0 < 1 - x ^ 2 := by nlinarith [hx.1, hx.2]
  rw [he]
  gcongr
  exact (abs_le.1 hψ).2

/-! ## 4. The fast mode -/

/-- The fast mode's δp − δm at leading order, e^(−nΦ)(A − A(1 − x)/(1 + x)). -/
def fastDiff (n : ℝ) (A : ℝ × ℝ → ℝ) (x θ : ℝ) : ℝ := Real.exp (-n * Phi x) * (A (x, θ) - Bof A (x, θ))

theorem exp_nPhi {n x : ℝ} (h0 : 0 < x) (h1 : x < 1) :
    Real.exp (-n * Phi x) = x ^ (-n) * (1 - x ^ 2) ^ (n / 2) := by
  have hq : 0 < 1 - x ^ 2 := by nlinarith
  rw [Real.rpow_def_of_pos h0, Real.rpow_def_of_pos hq, ← Real.exp_add, Phi]
  congr 1
  ring

/-- Along a characteristic on which A = A₀ g: δp − δm = 2A₀ x^(2−n)(1 − x²)^(n/2 − 1)·exp(−∫₀ˣ …). -/
theorem fastDiff_eq {F : ℝ → ℝ} {w θ0 a0 n x : ℝ} {A : ℝ × ℝ → ℝ} (hx : x ∈ Ioo (0 : ℝ) 1)
    (hA : A (x, chr w θ0 x) = a0 * g F w θ0 x) :
    fastDiff n A x (chr w θ0 x) =
      2 * a0 * x ^ (2 - n) * (1 - x ^ 2) ^ (n / 2 - 1) * Real.exp (-∫ t in (0 : ℝ)..x, kern F w θ0 t) := by
  have h0 := hx.1
  have h1 := hx.2
  have hq : 0 < 1 - x ^ 2 := by nlinarith
  have e1 : (1 : ℝ) - x ≠ 0 := by linarith
  have e2 : (1 : ℝ) + x ≠ 0 := by linarith
  have hxn : 0 < x ^ n := Real.rpow_pos_of_pos h0 n
  have hqn : 0 < (1 - x ^ 2) ^ (n / 2) := Real.rpow_pos_of_pos hq _
  rw [fastDiff, Bof, hA, exp_nPhi h0 h1, Real.rpow_sub h0, Real.rpow_sub_one hq.ne', Real.rpow_neg h0.le,
    Real.rpow_two, g]
  field_simp
  ring

/-! ## 5. Consequence (iii): the centre -/

/-- At the centre the fast mode is the branch x^(2−n): x^(n−2)(δp − δm) → 2A₀(θ₀) as x → 0⁺. -/
theorem centre_limit {F : ℝ → ℝ} (hF : Continuous F) {w θ0 a0 n : ℝ} {A : ℝ × ℝ → ℝ}
    (hA : ∀ x ∈ Ioo (0 : ℝ) 1, A (x, chr w θ0 x) = a0 * g F w θ0 x) :
    Tendsto (fun x => x ^ (n - 2) * fastDiff n A x (chr w θ0 x)) (𝓝[>] 0) (𝓝 (2 * a0)) := by
  have hc : ContinuousAt (fun x : ℝ => 2 * a0 * (1 - x ^ 2) ^ (n / 2 - 1) *
      Real.exp (-∫ t in (0 : ℝ)..x, kern F w θ0 t)) 0 := by
    have h1 : ContinuousAt (fun x : ℝ => (1 - x ^ 2) ^ (n / 2 - 1)) 0 :=
      (Real.continuousAt_rpow_const _ _ (Or.inl (by norm_num))).comp (by fun_prop)
    have h2 := (hasDerivAt_int_kern hF w θ0 (x := 0) ⟨by norm_num, by norm_num⟩).continuousAt
    exact (continuousAt_const.mul h1).mul h2.neg.rexp
  have ht := hc.tendsto.mono_left (nhdsWithin_le_nhds (s := Ioi 0))
  simp only [ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow, sub_zero, Real.one_rpow, mul_one,
    intervalIntegral.integral_same, neg_zero, Real.exp_zero] at ht
  refine ht.congr' ?_
  filter_upwards [Ioo_mem_nhdsGT (by norm_num : (0 : ℝ) < 1)] with x hx
  rw [fastDiff_eq hx (hA x hx)]
  have h : x ^ (n - 2) * x ^ (2 - n) = 1 := by
    rw [← Real.rpow_add hx.1]
    simp
  linear_combination (-(2 * a0 * (1 - x ^ 2) ^ (n / 2 - 1) * Real.exp (-∫ t in (0 : ℝ)..x, kern F w θ0 t))) * h

/-- If x^(n−2)(δp − δm) → 0 at the centre along a characteristic, its A₀(θ₀) is 0. -/
theorem a0_eq_zero_of_tendsto {F : ℝ → ℝ} (hF : Continuous F) {w θ0 a0 n : ℝ} {A : ℝ × ℝ → ℝ}
    (hA : ∀ x ∈ Ioo (0 : ℝ) 1, A (x, chr w θ0 x) = a0 * g F w θ0 x)
    (h : Tendsto (fun x => x ^ (n - 2) * fastDiff n A x (chr w θ0 x)) (𝓝[>] 0) (𝓝 0)) : a0 = 0 := by
  have := tendsto_nhds_unique (centre_limit hF hA) h
  linarith

/-- For n > 2, a fast mode bounded near the centre along a characteristic has A₀(θ₀) = 0. -/
theorem regular_of_bounded {F : ℝ → ℝ} (hF : Continuous F) {w θ0 a0 n : ℝ} (hn : 2 < n) {A : ℝ × ℝ → ℝ}
    (hA : ∀ x ∈ Ioo (0 : ℝ) 1, A (x, chr w θ0 x) = a0 * g F w θ0 x)
    (hb : ∃ C δ : ℝ, 0 < δ ∧ ∀ x ∈ Ioo (0 : ℝ) δ, |fastDiff n A x (chr w θ0 x)| ≤ C) : a0 = 0 := by
  obtain ⟨C, δ, hδ, hC⟩ := hb
  apply a0_eq_zero_of_tendsto hF hA
  have ht : Tendsto (fun x : ℝ => x ^ (n - 2) * C) (𝓝[>] 0) (𝓝 0) := by
    have := (Real.continuousAt_rpow_const 0 (n - 2) (Or.inr (by linarith))).tendsto
    rw [Real.zero_rpow (by linarith)] at this
    simpa using (this.mono_left nhdsWithin_le_nhds).mul_const C
  refine squeeze_zero_norm' ?_ ht
  filter_upwards [Ioo_mem_nhdsGT hδ] with x hx
  rw [Real.norm_eq_abs, abs_mul, abs_of_nonneg (Real.rpow_nonneg hx.1.le _)]
  exact mul_le_mul_of_nonneg_left (hC x hx) (Real.rpow_nonneg hx.1.le _)

/-- For n ≥ 2, a fast mode that tends to 0 at the centre along a characteristic has A₀(θ₀) = 0. -/
theorem regular_of_tendsto_zero {F : ℝ → ℝ} (hF : Continuous F) {w θ0 a0 n : ℝ} (hn : 2 ≤ n) {A : ℝ × ℝ → ℝ}
    (hA : ∀ x ∈ Ioo (0 : ℝ) 1, A (x, chr w θ0 x) = a0 * g F w θ0 x)
    (h0 : Tendsto (fun x => fastDiff n A x (chr w θ0 x)) (𝓝[>] 0) (𝓝 0)) : a0 = 0 := by
  apply a0_eq_zero_of_tendsto hF hA
  have ht := ((Real.continuousAt_rpow_const 0 (n - 2) (Or.inr (by linarith))).tendsto).mono_left
    (nhdsWithin_le_nhds (s := Ioi 0))
  simpa using ht.mul h0

/-- **Consequence (iii).** Let F be continuous, n > 2, and A a differentiable solution of eq:transport on 0 < x < 1.
If on every characteristic the fast mode δp − δm = e^(−nΦ)(A − A(1 − x)/(1 + x)) is bounded near x = 0, then A = 0 on
0 < x < 1. -/
theorem consequence_iii {F : ℝ → ℝ} (hF : Continuous F) (w : ℝ) {n : ℝ} (hn : 2 < n) {A : ℝ × ℝ → ℝ}
    (hA : ∀ x ∈ Ioo (0 : ℝ) 1, ∀ θ, DifferentiableAt ℝ A (x, θ)) (hT : TransportEq F w A)
    (hb : ∀ θ0, ∃ C δ : ℝ, 0 < δ ∧ ∀ x ∈ Ioo (0 : ℝ) δ, |fastDiff n A x (chr w θ0 x)| ≤ C) :
    ∀ x ∈ Ioo (0 : ℝ) 1, ∀ θ, A (x, θ) = 0 := by
  obtain ⟨A0, hA0⟩ := (transport_iff_formula hF w hA).1 hT
  intro x hx θ
  have h := regular_of_bounded hF hn (hA0 (θ - w * Real.log (1 - x ^ 2))) (hb _)
  have hc := (chr_eq_iff w (θ - w * Real.log (1 - x ^ 2)) θ x).2 rfl
  rw [← hc, hA0 _ x hx, h, zero_mul]

/-- **Consequence (iii)** for n ≥ 2, with a fast mode that tends to 0 at the centre on every characteristic. -/
theorem consequence_iii_vanish {F : ℝ → ℝ} (hF : Continuous F) (w : ℝ) {n : ℝ} (hn : 2 ≤ n) {A : ℝ × ℝ → ℝ}
    (hA : ∀ x ∈ Ioo (0 : ℝ) 1, ∀ θ, DifferentiableAt ℝ A (x, θ)) (hT : TransportEq F w A)
    (h0 : ∀ θ0, Tendsto (fun x => fastDiff n A x (chr w θ0 x)) (𝓝[>] 0) (𝓝 0)) :
    ∀ x ∈ Ioo (0 : ℝ) 1, ∀ θ, A (x, θ) = 0 := by
  obtain ⟨A0, hA0⟩ := (transport_iff_formula hF w hA).1 hT
  intro x hx θ
  have h := regular_of_tendsto_zero hF hn (hA0 (θ - w * Real.log (1 - x ^ 2))) (h0 _)
  have hc := (chr_eq_iff w (θ - w * Real.log (1 - x ^ 2)) θ x).2 rfl
  rw [← hc, hA0 _ x hx, h, zero_mul]

/-- **Consequence (i).** Let F be continuous of period 2π, ω ≠ 0, and A = A₀(θ₀) g along every characteristic (the
solutions of eq:transport, `transport_iff_formula`). Then at every (x, θ) with 0 < x < 1 the fast mode is
2A₀(θ − ω ln(1 − x²))·x^(2−n)(1 − x²)^(n/2 − 1 + ⟨F²⟩)·e^ψ with |ψ| ≤ C, C independent of x, θ and n: gravity shifts
the light-cone exponent by ⟨F²⟩. -/
theorem consequence_i {F : ℝ → ℝ} (hF : Continuous F) (hp : Function.Periodic F (2 * Real.pi)) {w : ℝ} (hw : w ≠ 0)
    {A : ℝ × ℝ → ℝ} {A0 : ℝ → ℝ} (hA0 : ∀ θ0, ∀ x ∈ Ioo (0 : ℝ) 1, A (x, chr w θ0 x) = A0 θ0 * g F w θ0 x) :
    ∃ C, ∀ n : ℝ, ∀ x ∈ Ioo (0 : ℝ) 1, ∀ θ, ∃ ψ, |ψ| ≤ C ∧
      fastDiff n A x θ = 2 * A0 (θ - w * Real.log (1 - x ^ 2)) * x ^ (2 - n) *
        (1 - x ^ 2) ^ (n / 2 - 1 + avgF2 F) * Real.exp ψ := by
  obtain ⟨C, hC⟩ := gravity_light_cone hF hp hw
  refine ⟨C, fun n x hx θ => ?_⟩
  have hI : x ∈ Ioo (-1 : ℝ) 1 := ⟨by linarith [hx.1], hx.2⟩
  have hq : 0 < 1 - x ^ 2 := by nlinarith [hx.1, hx.2]
  obtain ⟨ψ, hψ, he⟩ := hC (θ - w * Real.log (1 - x ^ 2)) x hI
  refine ⟨ψ, hψ, ?_⟩
  have hc := (chr_eq_iff w (θ - w * Real.log (1 - x ^ 2)) θ x).2 rfl
  conv_lhs => rw [← hc]
  rw [fastDiff_eq hx (hA0 _ x hx), he, Real.rpow_add hq]
  ring

/-! ## 6. Controls -/

theorem integral_sin_sq_two_pi : ∫ θ in (0 : ℝ)..2 * Real.pi, Real.sin θ ^ 2 = Real.pi := by
  rw [integral_sin_sq]
  simp

theorem avgF2_sin : avgF2 Real.sin = 1 / 2 := by
  have := Real.pi_pos
  rw [avgF2, integral_sin_sq_two_pi]
  field_simp

theorem avgF2_one : avgF2 (fun _ => 1) = 1 := by
  have := Real.pi_pos
  simp [avgF2]

/-- For every C there is x in (0, 1) with ln(1 − x²) = −a, a = 2(|C| + 1). -/
theorem exists_log_eq (a : ℝ) (ha : 0 < a) : ∃ x ∈ Ioo (-1 : ℝ) 1, Real.log (1 - x ^ 2) = -a := by
  have he : Real.exp (-a) < 1 := Real.exp_lt_one_iff.2 (by linarith)
  have hp := Real.exp_pos (-a)
  refine ⟨Real.sqrt (1 - Real.exp (-a)), ⟨?_, ?_⟩, ?_⟩
  · linarith [Real.sqrt_nonneg (1 - Real.exp (-a))]
  · rw [Real.sqrt_lt' one_pos]
    linarith
  · rw [Real.sq_sqrt (by linarith), sub_sub_cancel, Real.log_exp]

/-- **Control.** Without ω ≠ 0 the remainder of the light-cone formula is unbounded: at ω = 0 the characteristic
stays at one phase (F = sin, θ₀ = 0, where ∫ = 0 and ⟨F²⟩ = 1/2). -/
theorem control_w0 : ¬ ∀ F : ℝ → ℝ, Continuous F → Function.Periodic F (2 * Real.pi) → ∀ w θ0 : ℝ,
    ∃ C, ∀ x ∈ Ioo (-1 : ℝ) 1, |(∫ t in (0 : ℝ)..x, kern F w θ0 t) + avgF2 F * Real.log (1 - x ^ 2)| ≤ C := by
  intro H
  obtain ⟨C, hC⟩ := H Real.sin Real.continuous_sin Real.sin_periodic 0 0
  obtain ⟨x, hx, hl⟩ := exists_log_eq (2 * (|C| + 1)) (by positivity)
  have := hC x hx
  have hk : (fun t => kern Real.sin 0 0 t) = fun _ => 0 := by
    funext t
    simp [kern, chr]
  rw [hk, intervalIntegral.integral_zero, avgF2_sin, hl] at this
  have h2 : |(0 : ℝ) + 1 / 2 * -(2 * (|C| + 1))| = |C| + 1 := by
    rw [abs_of_nonpos (by nlinarith [abs_nonneg C])]
    ring
  rw [h2] at this
  linarith [le_abs_self C]

/-- **Control.** With the sign of ⟨F²⟩ flipped the remainder is unbounded (F = 1, ω = 1). -/
theorem control_exponent_sign : ¬ ∀ F : ℝ → ℝ, Continuous F → Function.Periodic F (2 * Real.pi) → ∀ w : ℝ, w ≠ 0 →
    ∃ C, ∀ θ0, ∀ x ∈ Ioo (-1 : ℝ) 1,
      |(∫ t in (0 : ℝ)..x, kern F w θ0 t) - avgF2 F * Real.log (1 - x ^ 2)| ≤ C := by
  intro H
  obtain ⟨C, hC⟩ := H (fun _ => 1) continuous_const (fun _ => rfl) 1 one_ne_zero
  obtain ⟨x, hx, hl⟩ := exists_log_eq (|C| + 1) (by positivity)
  have := hC 0 x hx
  rw [int_kern_eq continuous_const one_ne_zero 0 hx] at this
  simp only [one_pow, intervalIntegral.integral_const, smul_eq_mul, mul_one, div_one, avgF2_one, chr] at this
  rw [hl] at this
  have h2 : |0 - (0 + 1 * -(|C| + 1)) - 1 * -(|C| + 1)| = 2 * (|C| + 1) := by
    rw [abs_of_nonneg (by nlinarith [abs_nonneg C])]
    ring
  rw [h2] at this
  linarith [le_abs_self C, abs_nonneg C]

/-- **Control.** At n = 2 a bounded fast mode does not force A₀ = 0 (F = 0, A = x/(1 − x), δp − δm = 2). -/
theorem control_n2 : ¬ ∀ F : ℝ → ℝ, Continuous F → ∀ (w θ0 a0 n : ℝ) (A : ℝ × ℝ → ℝ), 2 ≤ n →
    (∀ x ∈ Ioo (0 : ℝ) 1, A (x, chr w θ0 x) = a0 * g F w θ0 x) →
    (∃ C δ : ℝ, 0 < δ ∧ ∀ x ∈ Ioo (0 : ℝ) δ, |fastDiff n A x (chr w θ0 x)| ≤ C) → a0 = 0 := by
  intro H
  have hA : ∀ x ∈ Ioo (0 : ℝ) 1, (fun q : ℝ × ℝ => g 0 0 0 q.1) (x, chr 0 0 x) = 1 * g 0 0 0 x :=
    fun x _ => by simp
  have := H 0 continuous_const 0 0 1 2 (fun q => g 0 0 0 q.1) le_rfl hA ⟨2, 1, one_pos, fun x hx => ?_⟩
  · norm_num at this
  · rw [fastDiff_eq hx (hA x hx)]
    simp [kern]

/-- **Control.** At the centre the fast mode is not of the order x^(1−n): x^(n−1)(δp − δm) does not tend to 2A₀
(n = 3, F = 0, A₀ = 1). -/
theorem control_centre_power : ¬ ∀ F : ℝ → ℝ, Continuous F → ∀ (w θ0 a0 n : ℝ) (A : ℝ × ℝ → ℝ),
    (∀ x ∈ Ioo (0 : ℝ) 1, A (x, chr w θ0 x) = a0 * g F w θ0 x) →
    Tendsto (fun x => x ^ (n - 1) * fastDiff n A x (chr w θ0 x)) (𝓝[>] 0) (𝓝 (2 * a0)) := by
  intro H
  have hA : ∀ x ∈ Ioo (0 : ℝ) 1, (fun q : ℝ × ℝ => g 0 0 0 q.1) (x, chr 0 0 x) = 1 * g 0 0 0 x :=
    fun x _ => by simp
  have h1 := H 0 continuous_const 0 0 1 3 (fun q => g 0 0 0 q.1) hA
  have h2 := (centre_limit (F := 0) (w := 0) (θ0 := 0) (a0 := 1) (n := 3) (A := fun q => g 0 0 0 q.1)
    continuous_const hA).mul (tendsto_nhdsWithin_of_tendsto_nhds
    (continuous_id.tendsto 0))
  have e : (fun x : ℝ => x ^ ((3 : ℝ) - 2) * fastDiff 3 (fun q : ℝ × ℝ => g 0 0 0 q.1) x (chr 0 0 x) * id x) =ᶠ[𝓝[>] 0]
      fun x => x ^ ((3 : ℝ) - 1) * fastDiff 3 (fun q : ℝ × ℝ => g 0 0 0 q.1) x (chr 0 0 x) := by
    filter_upwards [self_mem_nhdsWithin] with x hx
    have hx0 : (0 : ℝ) < x := hx
    rw [show (3 : ℝ) - 1 = (3 - 2) + 1 by norm_num, Real.rpow_add_one hx0.ne']
    simp only [id]
    ring
  have := tendsto_nhds_unique (h2.congr' e) h1
  norm_num at this

end

end DSS.Proposition3Cons
