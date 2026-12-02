import DSS

/-!
#1135: 30 mutated statements under the proof scripts of the true ones in `DSS/Proposition3Cons.lean` (row 7 of
proof/FORMAL.md: Proposition 3, consequences (i) and (iii); the controls are not copied). This file must NOT compile.
From `lean/`:

    lake env lean review/MustFail1135zb.lean      -- exit 1, with 36 errors (a script can fail at several steps)

It shows that those proof scripts do not close a false goal. Each mutated statement is false at the point its
docstring names. Made by the scratch script `mkmustfail1135zb.py`, which copies each true theorem and changes only its
statement.
-/

namespace DSS.Proposition3Cons

open Filter Topology Set intervalIntegral DSS.Proposition3

noncomputable section


/-- θ₀ + ω in place of θ₀: false at ω = 1. -/
theorem wrong_chr_zero (w θ0 : ℝ) : chr w θ0 0 = θ0 + w := by simp [chr]

/-- θ + ω ln(1 − x²) in place of θ − ω ln(1 − x²): false at ω = 1, x = 1/2, θ = 0, θ₀ = −ln(3/4). -/
theorem wrong_chr_eq_iff (w θ0 θ x : ℝ) : chr w θ0 x = θ ↔ θ0 = θ + w * Real.log (1 - x ^ 2) := by
  unfold chr
  constructor <;> intro h <;> linarith

/-- θ₀ + 1 in place of θ₀: false for every ω, θ₀ (the limit is θ₀). -/
theorem wrong_tendsto_chr (w θ0 : ℝ) : Tendsto (chr w θ0) (𝓝 0) (𝓝 (θ0 + 1)) := by
  have := (hasDerivAt_chr w θ0 (x := 0) ⟨by norm_num, by norm_num⟩).continuousAt.tendsto
  rwa [chr_zero] at this

/-- (0, 1) in place of (−1, 1): false at x = 1/2, since 0 ∈ [0, 1/2]. -/
theorem wrong_uIcc_sub {x : ℝ} (hx : x ∈ Ioo (-1 : ℝ) 1) : uIcc 0 x ⊆ Ioo 0 1 := by
  intro t ht
  rw [mem_uIcc] at ht
  rcases ht with ⟨a, b⟩ | ⟨a, b⟩ <;> constructor <;> linarith [hx.1, hx.2]

/-- +1/ω in place of −1/ω: false at F = 1, ω = 1, θ₀ = 0, t = 1/2, 4/3 against −4/3. -/
theorem wrong_kern_eq_comp (F : ℝ → ℝ) {w : ℝ} (hw : w ≠ 0) (θ0 t : ℝ) :
    kern F w θ0 t = (1 / w) * (((fun θ => F θ ^ 2) ∘ chr w θ0) t * (-(2 * w * t) / (1 - t ^ 2))) := by
  simp only [kern, Function.comp, div_eq_mul_inv]
  field_simp

/-- × ω in place of / ω: false at F = 1, ω = 2, θ₀ = 0, x = 1/2, −ln(3/4) against −4 ln(3/4). -/
theorem wrong_int_kern_eq {F : ℝ → ℝ} (hF : Continuous F) {w : ℝ} (hw : w ≠ 0) (θ0 : ℝ) {x : ℝ}
    (hx : x ∈ Ioo (-1 : ℝ) 1) :
    ∫ t in (0 : ℝ)..x, kern F w θ0 t = (∫ θ in chr w θ0 x..θ0, F θ ^ 2) * w := by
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

/-- F continuous on x > 0 only: false at F(x) = 1/x, a = 0, b = 1, where F² = 1/x² is not integrable on [0, 1]. -/
theorem wrong_intervalIntegrable_sq {F : ℝ → ℝ} (hF : ContinuousOn F (Ioi 0)) (a b : ℝ) :
    IntervalIntegrable (fun θ => F θ ^ 2) MeasureTheory.volume a b :=
  (hF.pow 2).intervalIntegrable a b

/-- Period π in place of 2π: false at F = 1 + sin, where H = 2 − 2 cos θ − sin(2θ)/4 and H(π) − H(0) = 4. -/
theorem wrong_Hosc_periodic {F : ℝ → ℝ} (hF : Continuous F) (hp : Function.Periodic F (2 * Real.pi)) :
    Function.Periodic (Hosc F) Real.pi := by
  intro θ
  have hp2 : Function.Periodic (fun θ => F θ ^ 2) (2 * Real.pi) := fun θ => by simp only [hp θ]
  have hpi := Real.pi_pos
  simp only [Hosc]
  rw [← integral_add_adjacent_intervals (intervalIntegrable_sq hF 0 θ) (intervalIntegrable_sq hF θ _),
    hp2.intervalIntegral_add_eq θ 0, zero_add, avgF2]
  field_simp
  ring

/-- 1/H in place of H: false at F = sin, where H = −sin(2θ)/4, so 1/H → −∞ as θ → 0⁺ while Lean's 1/H(0) is 0. -/
theorem wrong_continuous_Hosc {F : ℝ → ℝ} (hF : Continuous F) : Continuous (fun θ => (Hosc F θ)⁻¹) := by
  unfold Hosc
  exact (intervalIntegral.continuous_primitive (intervalIntegrable_sq hF) 0).sub (continuous_const.mul continuous_id)

/-- Without F 2π-periodic: false at F(θ) = θ, where H = θ³/3 − 4π²θ/3 is unbounded. -/
theorem wrong_Hosc_bound {F : ℝ → ℝ} (hF : Continuous F) (hp : True) :
    ∃ C, ∀ θ, |Hosc F θ| ≤ C := by
  obtain ⟨C, hC⟩ := isBounded_iff_forall_norm_le.1
    ((Hosc_periodic hF hp).isBounded_of_continuous (by positivity) (continuous_Hosc hF))
  exact ⟨C, fun θ => by simpa using hC _ (mem_range_self θ)⟩

/-- −⟨F²⟩ ln(1 − x²) in place of +⟨F²⟩ ln(1 − x²): false at F = 1, ω = 1, θ₀ = 0, x = 1/2, where H = 0 and the left side
is −2 ln(3/4). -/
theorem wrong_int_kern_light_cone {F : ℝ → ℝ} (hF : Continuous F) {w : ℝ} (hw : w ≠ 0) (θ0 : ℝ) {x : ℝ}
    (hx : x ∈ Ioo (-1 : ℝ) 1) :
    (∫ t in (0 : ℝ)..x, kern F w θ0 t) - avgF2 F * Real.log (1 - x ^ 2) =
      (Hosc F θ0 - Hosc F (chr w θ0 x)) / w := by
  rw [int_kern_eq hF hw θ0 hx,
    ← integral_interval_sub_left (intervalIntegrable_sq hF 0 θ0) (intervalIntegrable_sq hF 0 (chr w θ0 x))]
  simp only [Hosc, chr]
  field_simp
  ring

/-- ω ≥ 0 in place of ω ≠ 0: false at F = sin, ω = 0, θ₀ = 0, where the integral is 0 and ⟨F²⟩ ln(1 − x²)/1 = ln(1 −
x²)/2 is unbounded. -/
theorem wrong_light_cone_bound {F : ℝ → ℝ} (hF : Continuous F) (hp : Function.Periodic F (2 * Real.pi)) {w : ℝ}
    (hw : 0 ≤ w) :
    ∃ C, ∀ θ0, ∀ x ∈ Ioo (-1 : ℝ) 1, |(∫ t in (0 : ℝ)..x, kern F w θ0 t) + avgF2 F * Real.log (1 - x ^ 2)| ≤ C := by
  obtain ⟨C, hC⟩ := Hosc_bound hF hp
  refine ⟨2 * C / |w|, fun θ0 x hx => ?_⟩
  rw [int_kern_light_cone hF hw θ0 hx, abs_div]
  have h1 := abs_le.1 (hC θ0)
  have h2 := abs_le.1 (hC (chr w θ0 x))
  gcongr
  exact abs_le.2 ⟨by linarith, by linarith⟩

/-- x/(1 + x) in place of x/(1 − x): false at x = 1/2, 1 against 1/3. -/
theorem wrong_g_eq (F : ℝ → ℝ) (w θ0 x : ℝ) :
    g F w θ0 x = x / (1 - x) * Real.exp (-∫ t in (0 : ℝ)..x, kern F w θ0 t) ∧ g 0 w θ0 x = x / (1 + x) := by
  refine ⟨rfl, ?_⟩
  simp [g, kern]

/-- [0, 2) in place of [0, 1): false at F = 1, t = 3/2, where the kernel is 3/(1 − 9/4) = −12/5. -/
theorem wrong_kern_nonneg (F : ℝ → ℝ) (w θ0 : ℝ) {t : ℝ} (ht : t ∈ Ico (0 : ℝ) 2) : 0 ≤ kern F w θ0 t := by
  unfold kern
  have := ht.1
  apply div_nonneg (by positivity)
  nlinarith [ht.2]

/-- < 1 in place of ≤ 1: false at x = 0, where the factor is 1. -/
theorem wrong_gravity_le_one (F : ℝ → ℝ) (w θ0 : ℝ) {x : ℝ} (hx : x ∈ Ico (0 : ℝ) 1) :
    Real.exp (-∫ t in (0 : ℝ)..x, kern F w θ0 t) < 1 := by
  rw [Real.exp_le_one_iff, neg_nonpos]
  exact intervalIntegral.integral_nonneg hx.1 fun t ht => kern_nonneg F w θ0 ⟨ht.1, lt_of_le_of_lt ht.2 hx.2⟩

/-- (1 − x²)^(2⟨F²⟩) in place of (1 − x²)^⟨F²⟩: false at F = 1, ω = 1, θ₀ = 0, where the factor is (1 − x²) exactly, so
ψ = −ln(1 − x²) is unbounded. -/
theorem wrong_gravity_light_cone {F : ℝ → ℝ} (hF : Continuous F) (hp : Function.Periodic F (2 * Real.pi)) {w : ℝ}
    (hw : w ≠ 0) :
    ∃ C, ∀ θ0, ∀ x ∈ Ioo (-1 : ℝ) 1, ∃ ψ, |ψ| ≤ C ∧
      Real.exp (-∫ t in (0 : ℝ)..x, kern F w θ0 t) = (1 - x ^ 2) ^ (2 * avgF2 F) * Real.exp ψ := by
  obtain ⟨C, hC⟩ := light_cone_bound hF hp hw
  refine ⟨C, fun θ0 x hx => ⟨-((∫ t in (0 : ℝ)..x, kern F w θ0 t) + avgF2 F * Real.log (1 - x ^ 2)), ?_, ?_⟩⟩
  · rw [abs_neg]
    exact hC θ0 x hx
  · have hq : 0 < 1 - x ^ 2 := by nlinarith [hx.1, hx.2]
    rw [Real.rpow_def_of_pos hq, ← Real.exp_add]
    congr 1
    ring

/-- ⟨F²⟩ ≥ 0 in place of ⟨F²⟩ > 0: false at F = 0, ω = 1, θ₀ = 0, where the factor is 1. -/
theorem wrong_gravity_tendsto_zero {F : ℝ → ℝ} (hF : Continuous F) (hp : Function.Periodic F (2 * Real.pi)) {w : ℝ}
    (hw : w ≠ 0) (θ0 : ℝ) (havg : 0 ≤ avgF2 F) :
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

/-- x^n in place of x^(−n): false at n = 1, x = 1/2, √3 against √3/4. -/
theorem wrong_exp_nPhi {n x : ℝ} (h0 : 0 < x) (h1 : x < 1) :
    Real.exp (-n * Phi x) = x ^ n * (1 - x ^ 2) ^ (n / 2) := by
  have hq : 0 < 1 - x ^ 2 := by nlinarith
  rw [Real.rpow_def_of_pos h0, Real.rpow_def_of_pos hq, ← Real.exp_add, Phi]
  congr 1
  ring

/-- A₀ in place of 2A₀: false at F = 0, ω = θ₀ = 0, A(x, θ) = x/(1 − x) (a solution of eq:transport, A₀ = 1), a₀ = 1, n
= 2, x = 1/2, where δp − δm = 2. -/
theorem wrong_fastDiff_eq {F : ℝ → ℝ} {w θ0 a0 n x : ℝ} {A : ℝ × ℝ → ℝ} (hx : x ∈ Ioo (0 : ℝ) 1)
    (hA : A (x, chr w θ0 x) = a0 * g F w θ0 x) :
    fastDiff n A x (chr w θ0 x) =
      a0 * x ^ (2 - n) * (1 - x ^ 2) ^ (n / 2 - 1) * Real.exp (-∫ t in (0 : ℝ)..x, kern F w θ0 t) := by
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

/-- A₀ in place of 2A₀: false at F = 0, ω = θ₀ = 0, A(x, θ) = x/(1 − x) (a solution of eq:transport, A₀ = 1), a₀ = 1, n
= 3. -/
theorem wrong_centre_limit {F : ℝ → ℝ} (hF : Continuous F) {w θ0 a0 n : ℝ} {A : ℝ × ℝ → ℝ}
    (hA : ∀ x ∈ Ioo (0 : ℝ) 1, A (x, chr w θ0 x) = a0 * g F w θ0 x) :
    Tendsto (fun x => x ^ (n - 2) * fastDiff n A x (chr w θ0 x)) (𝓝[>] 0) (𝓝 a0) := by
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

/-- Limit 2 in place of 0: false at F = 0, ω = θ₀ = 0, A(x, θ) = x/(1 − x) (a solution of eq:transport, A₀ = 1), a₀ = 1,
n = 3, where the limit is 2 and a₀ ≠ 0. -/
theorem wrong_a0_eq_zero_of_tendsto {F : ℝ → ℝ} (hF : Continuous F) {w θ0 a0 n : ℝ} {A : ℝ × ℝ → ℝ}
    (hA : ∀ x ∈ Ioo (0 : ℝ) 1, A (x, chr w θ0 x) = a0 * g F w θ0 x)
    (h : Tendsto (fun x => x ^ (n - 2) * fastDiff n A x (chr w θ0 x)) (𝓝[>] 0) (𝓝 2)) : a0 = 0 := by
  have := tendsto_nhds_unique (centre_limit hF hA) h
  linarith

/-- n ≥ 2 in place of n > 2: false at F = 0, ω = θ₀ = 0, A(x, θ) = x/(1 − x) (a solution of eq:transport, A₀ = 1), a₀ =
1, n = 2, where δp − δm = 2 is bounded. -/
theorem wrong_regular_of_bounded {F : ℝ → ℝ} (hF : Continuous F) {w θ0 a0 n : ℝ} (hn : 2 ≤ n) {A : ℝ × ℝ → ℝ}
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

/-- n ≥ 1 in place of n ≥ 2: false at F = 0, ω = θ₀ = 0, A(x, θ) = x/(1 − x) (a solution of eq:transport, A₀ = 1), a₀ =
1, n = 1, where δp − δm = 2x/√(1 − x²) → 0. -/
theorem wrong_regular_of_tendsto_zero {F : ℝ → ℝ} (hF : Continuous F) {w θ0 a0 n : ℝ} (hn : 1 ≤ n) {A : ℝ × ℝ → ℝ}
    (hA : ∀ x ∈ Ioo (0 : ℝ) 1, A (x, chr w θ0 x) = a0 * g F w θ0 x)
    (h0 : Tendsto (fun x => fastDiff n A x (chr w θ0 x)) (𝓝[>] 0) (𝓝 0)) : a0 = 0 := by
  apply a0_eq_zero_of_tendsto hF hA
  have ht := ((Real.continuousAt_rpow_const 0 (n - 2) (Or.inr (by linarith))).tendsto).mono_left
    (nhdsWithin_le_nhds (s := Ioi 0))
  simpa using ht.mul h0

/-- n ≥ 2 in place of n > 2: false at F = 0, ω = θ₀ = 0, A(x, θ) = x/(1 − x) (a solution of eq:transport, A₀ = 1), n =
2, where δp − δm = 2 on every characteristic and A ≠ 0. -/
theorem wrong_consequence_iii {F : ℝ → ℝ} (hF : Continuous F) (w : ℝ) {n : ℝ} (hn : 2 ≤ n) {A : ℝ × ℝ → ℝ}
    (hA : ∀ x ∈ Ioo (0 : ℝ) 1, ∀ θ, DifferentiableAt ℝ A (x, θ)) (hT : TransportEq F w A)
    (hb : ∀ θ0, ∃ C δ : ℝ, 0 < δ ∧ ∀ x ∈ Ioo (0 : ℝ) δ, |fastDiff n A x (chr w θ0 x)| ≤ C) :
    ∀ x ∈ Ioo (0 : ℝ) 1, ∀ θ, A (x, θ) = 0 := by
  obtain ⟨A0, hA0⟩ := (transport_iff_formula hF w hA).1 hT
  intro x hx θ
  have h := regular_of_bounded hF hn (hA0 (θ - w * Real.log (1 - x ^ 2))) (hb _)
  have hc := (chr_eq_iff w (θ - w * Real.log (1 - x ^ 2)) θ x).2 rfl
  rw [← hc, hA0 _ x hx, h, zero_mul]

/-- n ≥ 1 in place of n ≥ 2: false at F = 0, ω = θ₀ = 0, A(x, θ) = x/(1 − x) (a solution of eq:transport, A₀ = 1), n =
1, where δp − δm = 2x/√(1 − x²) → 0 and A ≠ 0. -/
theorem wrong_consequence_iii_vanish {F : ℝ → ℝ} (hF : Continuous F) (w : ℝ) {n : ℝ} (hn : 1 ≤ n) {A : ℝ × ℝ → ℝ}
    (hA : ∀ x ∈ Ioo (0 : ℝ) 1, ∀ θ, DifferentiableAt ℝ A (x, θ)) (hT : TransportEq F w A)
    (h0 : ∀ θ0, Tendsto (fun x => fastDiff n A x (chr w θ0 x)) (𝓝[>] 0) (𝓝 0)) :
    ∀ x ∈ Ioo (0 : ℝ) 1, ∀ θ, A (x, θ) = 0 := by
  obtain ⟨A0, hA0⟩ := (transport_iff_formula hF w hA).1 hT
  intro x hx θ
  have h := regular_of_tendsto_zero hF hn (hA0 (θ - w * Real.log (1 - x ^ 2))) (h0 _)
  have hc := (chr_eq_iff w (θ - w * Real.log (1 - x ^ 2)) θ x).2 rfl
  rw [← hc, hA0 _ x hx, h, zero_mul]

/-- Without the shift ⟨F²⟩: false at F = 1, ω = 1, A₀ = 1, A(x, θ) = g(x) on the characteristic through θ − ln(1 − x²),
where δp − δm = 2x^(2−n)(1 − x²)^(n/2) exactly, so ψ = ln(1 − x²) is unbounded. -/
theorem wrong_consequence_i {F : ℝ → ℝ} (hF : Continuous F) (hp : Function.Periodic F (2 * Real.pi)) {w : ℝ}
    (hw : w ≠ 0)
    {A : ℝ × ℝ → ℝ} {A0 : ℝ → ℝ} (hA0 : ∀ θ0, ∀ x ∈ Ioo (0 : ℝ) 1, A (x, chr w θ0 x) = A0 θ0 * g F w θ0 x) :
    ∃ C, ∀ n : ℝ, ∀ x ∈ Ioo (0 : ℝ) 1, ∀ θ, ∃ ψ, |ψ| ≤ C ∧
      fastDiff n A x θ = 2 * A0 (θ - w * Real.log (1 - x ^ 2)) * x ^ (2 - n) *
        (1 - x ^ 2) ^ (n / 2 - 1) * Real.exp ψ := by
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

/-- 2π in place of π: ∫₀^{2π} sin² = π. -/
theorem wrong_integral_sin_sq_two_pi : ∫ θ in (0 : ℝ)..2 * Real.pi, Real.sin θ ^ 2 = 2 * Real.pi := by
  rw [integral_sin_sq]
  simp

/-- 1 in place of 1/2: ⟨sin²⟩ = 1/2. -/
theorem wrong_avgF2_sin : avgF2 Real.sin = 1 := by
  have := Real.pi_pos
  rw [avgF2, integral_sin_sq_two_pi]
  field_simp

/-- 2 in place of 1: ⟨1⟩ = 1. -/
theorem wrong_avgF2_one : avgF2 (fun _ => 1) = 2 := by
  have := Real.pi_pos
  simp [avgF2]

/-- a > −1 in place of a > 0: false at a = −1/2, since ln(1 − x²) ≤ 0 < 1/2 on (−1, 1). -/
theorem wrong_exists_log_eq (a : ℝ) (ha : -1 < a) : ∃ x ∈ Ioo (-1 : ℝ) 1, Real.log (1 - x ^ 2) = -a := by
  have he : Real.exp (-a) < 1 := Real.exp_lt_one_iff.2 (by linarith)
  have hp := Real.exp_pos (-a)
  refine ⟨Real.sqrt (1 - Real.exp (-a)), ⟨?_, ?_⟩, ?_⟩
  · linarith [Real.sqrt_nonneg (1 - Real.exp (-a))]
  · rw [Real.sqrt_lt' one_pos]
    linarith
  · rw [Real.sq_sqrt (by linarith), sub_sub_cancel, Real.log_exp]

end

end DSS.Proposition3Cons
