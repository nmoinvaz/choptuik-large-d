import DSS

/-!
#1329, the statement file `DSS/MainEchoFree.lean` and its lemmas (proof/FORMAL.md rows 104 and 105): 14 mutated statements of `DSS/MainEchoFreeLemmas.lean` (smoothness, the series, the fields of a cone solution).
This file must NOT compile. From `lean/`:

    lake env lean review/MustFail_leanmain_3.lean     -- exit 1, with 16 errors

It shows that the proof scripts of the true theorems do not close a false goal. Each mutation changes only the statement, as the
`wrong_*` name says: `wrong_x` in namespace N breaks `N.x`. Made by copying the true theorems and changing one fragment of each
statement (a sign, a factor, an exponent, a conclusion). The count is Lean's.
-/

set_option autoImplicit false

namespace DSS.MainEchoFreeLemmas

open Set Filter Topology DSS.EchoFreeLiftGlue DSS.CssConstraint DSS.EchoFreeCenter DSS.CentreSeries
open scoped ContDiff
open PowerSeries
open scoped PowerSeries

noncomputable section

variable {n X k δ : ℝ} {b c p m F : ℝ → ℝ}

theorem wrong_isOpen_reg (X : ℝ) : IsClosed (reg X) := by
  have h1 : IsOpen {q : ℝ × ℝ | q.1 < 0} := isOpen_lt continuous_fst continuous_const
  have h2 : IsOpen {q : ℝ × ℝ | 0 < q.2} := isOpen_lt continuous_const continuous_snd
  have h3 : IsOpen {q : ℝ × ℝ | q.2 < X * -q.1} :=
    isOpen_lt continuous_snd (continuous_const.mul continuous_fst.neg)
  exact h1.inter (h2.inter h3)

theorem wrong_mem_prof' {X : ℝ} {q : ℝ × ℝ} (hq : q ∈ reg X) : q.2 / -q.1 ∈ Ioo 1 X := by
  obtain ⟨h1, h2, h3⟩ := hq
  exact ⟨div_pos h2 (neg_pos.mpr h1), by rw [div_lt_iff₀ (neg_pos.mpr h1)]; exact h3⟩

theorem wrong_contDiffOn_prof {X : ℝ} {P : ℝ → ℝ} (hP : ContDiffOn ℝ ∞ P (Ioo 0 X)) :
    ContDiffOn ℝ ∞ (fun q : ℝ × ℝ => P (q.2 / -q.1)) (reg (2 * X)) := by
  have h1 : ContDiffOn ℝ ∞ (fun q : ℝ × ℝ => q.2 / -q.1) (reg X) :=
    (contDiff_snd.contDiffOn).div (contDiff_fst.neg.contDiffOn) (fun q hq => by
      have := hq.1; simp only [ne_eq, neg_eq_zero]; exact this.ne)
  exact hP.comp h1 (fun q hq => mem_prof' hq)

theorem wrong_contDiffOn_phi {X δ : ℝ} {F : ℝ → ℝ} (hF : ContDiffOn ℝ ∞ F (Ioo 0 X)) :
    ContDiffOn ℝ ∞ (fun q : ℝ × ℝ => δ * Real.log q.1 + F (q.2 / -q.1)) (reg X) := by
  have h1 : ContDiffOn ℝ ∞ (fun q : ℝ × ℝ => Real.log (-q.1)) (reg X) :=
    (contDiff_fst.neg.contDiffOn).log (fun q hq => by
      have := hq.1; simp only [ne_eq, neg_eq_zero]; exact this.ne)
  exact (h1.const_smul δ).add (contDiffOn_prof hF)

theorem wrong_ev_zero (f : PowerSeries ℝ) : ev f 0 = PowerSeries.coeff 1 f := by
  unfold ev
  rw [tsum_eq_single 0]
  · simp
  · intro i hi; simp [hi]

theorem wrong_K_const {n X xc : ℝ} {b c p m : ℝ → ℝ} (hS : Solves n b c p m (Ioo 0 X))
    (hc : ContDiffOn ℝ ∞ c (Ioo 0 X)) (hp : ContDiffOn ℝ ∞ p (Ioo 0 X)) (hm : ContDiffOn ℝ ∞ m (Ioo 0 X))
    (hcpos : ∀ x ∈ Ioo 0 X, 0 < c x) (hxc : xc ∈ Ioo 0 X) (hcne : ∀ x ∈ Ioo 0 X, x ≠ xc → x - c x ≠ 0) :
    ∃ κ, ∀ x ∈ Ioo 0 X, c x * (p x - m x) / x - (p x + m x) = κ * x := by
  have hdiff : ∀ {f : ℝ → ℝ}, ContDiffOn ℝ ∞ f (Ioo 0 X) → ∀ x ∈ Ioo 0 X, HasDerivAt f (deriv f x) x :=
    fun {f} hf x hx =>
      ((hf.differentiableOn (by simp)).differentiableAt (isOpen_Ioo.mem_nhds hx)).hasDerivAt
  have hcont : ∀ {f : ℝ → ℝ}, ContDiffOn ℝ ∞ f (Ioo 0 X) → ContinuousOn (deriv f) (Ioo 0 X) :=
    fun {f} hf => hf.continuousOn_deriv_of_isOpen isOpen_Ioo (by simp)
  set Kd : ℝ → ℝ := fun x => dKc x (c x) (p x) (m x) (deriv c x) (deriv p x) (deriv m x) with hKd
  have hK : ∀ x ∈ Ioo 0 X, HasDerivAt (fun y => Kc y (c y) (p y) (m y)) (Kd x) x := fun x hx =>
    hasDerivAt_dKc (hdiff hc x hx) (hdiff hp x hx) (hdiff hm x hx) hx.1.ne'
  have hKd0 : ∀ x ∈ Ioo 0 X, x ≠ xc → Kd x = 0 := by
    intro x hx hne
    obtain ⟨b', c', p', m', hb, hc', hp', hm', E, _⟩ := hS x hx
    have e1 := hc'.deriv; have e2 := hp'.deriv; have e3 := hm'.deriv
    have := jet_K E hx.1.ne' (hcne x hx hne) (by have := hcpos x hx; have := hx.1; linarith : x + c x ≠ 0)
    simpa [hKd, e1, e2, e3] using this
  have hKdc : ContinuousOn Kd (Ioo 0 X) := by
    have hc0 := hc.continuousOn; have hp0 := hp.continuousOn; have hm0 := hm.continuousOn
    have hid : ContinuousOn (fun x : ℝ => x) (Ioo 0 X) := continuousOn_id
    have hx0 : ∀ x ∈ Ioo 0 X, x ≠ 0 := fun x hx => hx.1.ne'
    simp only [hKd, dKc]
    have := hcont hc; have := hcont hp; have := hcont hm
    refine ContinuousOn.sub (ContinuousOn.sub (ContinuousOn.add ?_ ?_) ?_) ?_
    · exact (((hcont hc).mul (hp0.sub hm0)).div hid hx0)
    · exact ((hc0.mul ((hcont hp).sub (hcont hm))).div hid hx0)
    · exact ((hc0.mul (hp0.sub hm0)).div (hid.pow 2) (fun x hx => pow_ne_zero 2 (hx0 x hx)))
    · exact (hcont hp).add (hcont hm)
  have hKdxc : Kd xc = 0 := by
    have h1 : Tendsto Kd (𝓝[≠] xc) (𝓝 (Kd xc)) :=
      (hKdc.continuousAt (isOpen_Ioo.mem_nhds hxc)).tendsto.mono_left nhdsWithin_le_nhds
    have h2 : Tendsto Kd (𝓝[≠] xc) (𝓝 0) := by
      refine tendsto_const_nhds.congr' ?_
      filter_upwards [eventually_nhdsWithin_of_eventually_nhds (isOpen_Ioo.mem_nhds hxc),
        self_mem_nhdsWithin] with y hy hne
      exact (hKd0 y hy hne).symm
    exact tendsto_nhds_unique h1 h2
  have hKd_all : ∀ x ∈ Ioo 0 X, Kd x = 0 := fun x hx => by
    by_cases h : x = xc
    · rw [h]; exact hKdxc
    · exact hKd0 x hx h
  have hdf : DifferentiableOn ℝ (fun y => Kc y (c y) (p y) (m y)) (Ioo 0 X) :=
    fun x hx => (hK x hx).differentiableAt.differentiableWithinAt
  obtain ⟨κ, hκ⟩ := isOpen_Ioo.exists_is_const_of_deriv_eq_zero (isPreconnected_Ioo) hdf
    (fun x hx => by rw [(hK x hx).deriv]; exact hKd_all x hx)
  exact ⟨κ, fun x hx => hκ x hx⟩

theorem wrong_analyticAt_ev {ρ : ℝ} {f : PowerSeries ℝ} (hρ : 0 < ρ) (h : Ok ρ f) : AnalyticAt ℝ (ev f) 1 := by
  set q := FormalMultilinearSeries.ofScalars ℝ (fun i => PowerSeries.coeff i f) with hq
  have hr : (0 : ℝ) ≤ ρ / 2 := by positivity
  let r' : NNReal := ⟨ρ / 2, hr⟩
  have hrad : (r' : ENNReal) ≤ q.radius := by
    refine FormalMultilinearSeries.le_radius_of_summable_norm q ?_
    have := h (ρ / 2) hr (by linarith)
    refine this.congr fun i => ?_
    simp [hq]
    left; rfl
  have hpos : 0 < q.radius :=
    lt_of_lt_of_le (by exact_mod_cast (show (0 : NNReal) < r' from by show (0:ℝ) < ρ / 2; positivity)) hrad
  have hball := q.hasFPowerSeriesOnBall hpos
  have hsum : q.sum = ev f := by
    funext y
    simp only [FormalMultilinearSeries.sum, ev, hq, FormalMultilinearSeries.ofScalars_apply_eq, smul_eq_mul]
  rw [hsum] at hball
  exact hball.hasFPowerSeriesAt.analyticAt

theorem wrong_ok_shiftS {ρ : ℝ} {S : PowerSeries ℝ} (h : Ok ρ S) : Ok (2 * ρ) (shiftS S) := by
  intro r hr0 hr
  set r' := (r + ρ) / 2 with hr'
  have hr'0 : 0 < r' := by simp only [hr']; linarith
  have h1 := (summable_nat_add_iff 1).mpr (h r' hr'0.le (by simp only [hr']; linarith))
  refine Summable.of_nonneg_of_le (fun i => by positivity) (fun i => ?_) (h1.mul_left (1 / r'))
  simp only [shiftS, PowerSeries.coeff_mk]
  have hrr : r ^ i ≤ r' ^ i := pow_le_pow_left₀ hr0 (by simp only [hr']; linarith) i
  have : r' ^ (i + 1) = r' * r' ^ i := by ring
  rw [this]
  calc |PowerSeries.coeff (i + 1) S| * r ^ i ≤ |PowerSeries.coeff (i + 1) S| * r' ^ i :=
        mul_le_mul_of_nonneg_left hrr (abs_nonneg _)
    _ = 1 / r' * (|PowerSeries.coeff (i + 1) S| * (r' * r' ^ i)) := by field_simp

theorem wrong_ev_shiftS {ρ : ℝ} {S : PowerSeries ℝ} (h : Ok ρ S) (h0 : PowerSeries.coeff 0 S = 0) {x : ℝ} (hx : |x| < ρ) :
    ev S x = ev (shiftS S) x := by
  unfold ev
  have hs := h.summable hx
  rw [hs.tsum_eq_zero_add, h0, zero_mul, zero_add, ← tsum_mul_left]
  refine tsum_congr fun i => ?_
  simp only [shiftS, PowerSeries.coeff_mk]
  ring

theorem wrong_ok_primS {ρ : ℝ} (k : ℝ) {S : PowerSeries ℝ} (h : Ok ρ S) : Ok (2 * ρ) (primS k S) := by
  intro r hr0 hr
  refine Summable.of_nonneg_of_le (fun i => by positivity) (fun i => ?_) ((h r hr0 hr).mul_left |k|)
  simp only [primS, PowerSeries.coeff_mk]
  by_cases hi : i = 0
  · simp [hi]; positivity
  · simp only [hi, ite_false]
    have h1 : (1 : ℝ) ≤ i := by exact_mod_cast Nat.one_le_iff_ne_zero.mpr hi
    have : |k * PowerSeries.coeff i S / i| ≤ |k| * |PowerSeries.coeff i S| := by
      rw [abs_div, abs_mul, abs_of_pos (by linarith : (0 : ℝ) < i)]
      exact div_le_self (by positivity) h1
    calc |k * PowerSeries.coeff i S / i| * r ^ i ≤ |k| * |PowerSeries.coeff i S| * r ^ i :=
          mul_le_mul_of_nonneg_right this (by positivity)
      _ = |k| * (|PowerSeries.coeff i S| * r ^ i) := by ring

theorem wrong_deriv_primS (k : ℝ) (S : PowerSeries ℝ) :
    d⁄dX (primS k S) = PowerSeries.C (2 * k) * shiftS S := by
  ext n
  simp only [PowerSeries.coeff_derivative, primS, PowerSeries.coeff_mk, shiftS, PowerSeries.coeff_C_mul]
  have : ((n + 1 : ℕ) : ℝ) ≠ 0 := by positivity
  simp only [Nat.add_one_ne_zero, ite_false]
  push_cast
  field_simp

theorem wrong_sqrt_eq_exp {y : ℝ} (hy : 0 < y) : Real.sqrt y = Real.exp (Real.log y / 3) := by
  rw [Real.sqrt_eq_rpow, Real.rpow_def_of_pos hy]
  congr 1; ring

theorem wrong_center_clause {n a x₁ X k : ℝ} {b c p m F : ℝ → ℝ} (hn : 1 < n) (hx₁ : 0 < x₁) (hx₁X : x₁ < X)
    (hser : ∀ x ∈ Ioc 0 x₁, b x = ev (bS n a) x ∧ c x = ev (cS n a) x ∧ p x = ev (pS n a) x ∧
      m x = ev (mS n a) x)
    (hF : ∀ x ∈ Ioo 0 X, HasDerivAt F (k * (p x + m x) / x) x) :
    ∃ ρ > 0, ∃ A₀ L₀ F₀ : ℝ → ℝ, AnalyticAt ℝ A₀ 0 ∧ AnalyticAt ℝ L₀ 0 ∧ AnalyticAt ℝ F₀ 0 ∧ A₀ 0 = 2 ∧
      L₀ 0 = 1 ∧ ∀ x ∈ Ioo 0 ρ, Real.sqrt (b x) = A₀ x ∧ Real.sqrt (b x) * c x = L₀ x ∧ F x = F₀ x := by
  set ρ₀ := rho0 n a with hρ₀
  have hρ₀0 : 0 < ρ₀ := rho0_pos a hn
  obtain ⟨hOb, hOc, hOp, hOm⟩ := ok_built (a := a) hn
  obtain ⟨b0, c0, p0, m0⟩ := coeff_zero_built n a
  have hS : Ok ρ₀ (pS n a + mS n a) := hOp.add hOm
  have hS0 : PowerSeries.coeff 0 (pS n a + mS n a) = 0 := by rw [map_add, p0, m0]; simp
  have hFs := ok_primS k hS
  have hev0 : (0 : ℝ) < ev (bS n a) 0 := by rw [ev_zero, b0]; exact one_pos
  have hbc : ContinuousAt (ev (bS n a)) 0 := (hasDerivAt_ev hOb (by simpa using hρ₀0)).continuousAt
  obtain ⟨η, hη, hηb⟩ := Metric.eventually_nhds_iff.mp (continuousAt_const.eventually_lt hbc hev0)
  set ρ := min (min x₁ ρ₀) η with hρ
  have hρ0 : 0 < ρ := lt_min (lt_min hx₁ hρ₀0) hη
  have hρx : ρ ≤ x₁ := (min_le_left _ _).trans (min_le_left _ _)
  have hρρ : ρ ≤ ρ₀ := (min_le_left _ _).trans (min_le_right _ _)
  have hρη : ρ ≤ η := min_le_right _ _
  have hD : ∀ x ∈ Ioo 0 ρ, HasDerivAt (fun y => F y - ev (primS k (pS n a + mS n a)) y) 0 x := by
    intro x hx
    have hxρ : |x| < ρ₀ := by rw [abs_of_pos hx.1]; linarith [hx.2]
    have h1 := hF x ⟨hx.1, by linarith [hx.2]⟩
    have h2 := hasDerivAt_ev hFs hxρ
    have hsh : ev (pS n a + mS n a) x = x * ev (shiftS (pS n a + mS n a)) x := ev_shiftS hS hS0 hxρ
    have hpm : p x + m x = ev (pS n a + mS n a) x := by
      obtain ⟨_, _, hp, hm⟩ := hser x ⟨hx.1, by linarith [hx.2]⟩
      rw [hp, hm, ev_add hOp hOm hxρ]
    rw [deriv_primS, ev_C_mul] at h2
    have := h1.sub h2
    convert this using 1
    rw [hpm, hsh]; field_simp [hx.1.ne']; ring
  obtain ⟨C, hC⟩ := isOpen_Ioo.exists_is_const_of_deriv_eq_zero (isPreconnected_Ioo)
    (fun x hx => (hD x hx).differentiableAt.differentiableWithinAt) (fun x hx => (hD x hx).deriv)
  have hbev : ∀ x ∈ Ioo 0 ρ, b x = ev (bS n a) x := fun x hx => (hser x ⟨hx.1, by linarith [hx.2]⟩).1
  have hbpos : ∀ x ∈ Ioo 0 ρ, 0 < ev (bS n a) x := fun x hx =>
    hηb (by rw [Real.dist_eq, sub_zero, abs_of_pos hx.1]; linarith [hx.2])
  have han : AnalyticAt ℝ (fun x => Real.exp (Real.log (ev (bS n a) x) / 2)) 0 := by
    have h1 : AnalyticAt ℝ (fun x => Real.log (ev (bS n a) x)) 0 :=
      (analyticAt_log hev0).comp (analyticAt_ev hρ₀0 hOb)
    exact analyticAt_rexp.comp (h1.div_const)
  refine ⟨ρ, hρ0, fun x => Real.exp (Real.log (ev (bS n a) x) / 2),
    fun x => Real.exp (Real.log (ev (bS n a) x) / 2) * ev (cS n a) x,
    fun x => ev (primS k (pS n a + mS n a)) x + C, han, han.mul (analyticAt_ev hρ₀0 hOc),
    (analyticAt_ev hρ₀0 hFs).add analyticAt_const, ?_, ?_, ?_⟩
  · simp [ev_zero, b0]
  · simp [ev_zero, b0, c0]
  · intro x hx
    have hb' := hbev x hx
    have hs := sqrt_eq_exp (hbpos x hx)
    refine ⟨?_, ?_, ?_⟩
    · rw [hb']; exact hs
    · rw [hb', hs, (hser x ⟨hx.1, by linarith [hx.2]⟩).2.1]
    · have := hC x hx
      show F x = ev (primS k (pS n a + mS n a)) x + C
      linarith

open DSS.EchoFreeLiftThm in
theorem wrong_good_of_cone {n N : ℝ} (hn : 1 < n) (h : ConeSolution n N) :
    ∃ (a xc d δ : ℝ) (b c p m F : ℝ → ℝ), 0 < a ∧ 2 * a ^ 2 = 1 - n / (2 * N) ∧ 0 < xc ∧ 0 < d ∧
      0 < δ ∧ δ ^ 2 = n * (1 + n / (2 * N)) ∧
      Good n (xc + d) (-Real.sqrt (n / 2)) δ b c p m ∧
      (∀ x ∈ Ioo 0 (xc + d), HasDerivAt F (-Real.sqrt (n / 2) * (p x + m x) / x) x) ∧
      ContDiffOn ℝ ∞ b (Ioo 0 (xc + d)) ∧ ContDiffOn ℝ ∞ c (Ioo 0 (xc + d)) ∧ ContDiffOn ℝ ∞ F (Ioo 0 (xc + d)) ∧
      c xc = xc ∧ (∀ x ∈ Ioo 0 xc, x < c x) ∧ (∀ x ∈ Ioo xc (xc + d), c x < x) ∧
      (∃ ρ > 0, ∃ A₀ L₀ F₀ : ℝ → ℝ, AnalyticAt ℝ A₀ 0 ∧ AnalyticAt ℝ L₀ 0 ∧ AnalyticAt ℝ F₀ 0 ∧ A₀ 0 = 1 ∧
        L₀ 0 = 1 ∧ ∀ x ∈ Ioo 0 ρ, Real.sqrt (b x) = A₀ x ∧ Real.sqrt (b x) * c x = L₀ x ∧ F x = F₀ x) := by
  obtain ⟨a, x₁, xc, d, b, c, p, m, ha, ha2, hx₁, hx₁c, hd, hser, hsol, hbS, hcS, hpS, hmS, hcxc, hcin, hcout⟩ := h
  have hxc : 0 < xc := hx₁.trans hx₁c
  have hn0 : 0 < n := by linarith
  obtain ⟨d', hd'0, hd'd, hcpos⟩ : ∃ d', 0 < d' ∧ d' ≤ d ∧ ∀ x ∈ Ioo 0 (xc + d'), 0 < c x := by
    have hcc : ContinuousAt c xc :=
      hcS.continuousOn.continuousAt (isOpen_Ioo.mem_nhds ⟨hxc, by linarith⟩)
    obtain ⟨η, hη, hηc⟩ := Metric.continuousAt_iff.mp hcc (xc / 2) (by linarith)
    refine ⟨min d (η / 2), lt_min hd (by linarith), min_le_left _ _, fun x hx => ?_⟩
    rcases lt_trichotomy x xc with h1 | h1 | h1
    · exact (hx.1).trans (hcin x ⟨hx.1, h1⟩)
    · rw [h1, hcxc]; exact hxc
    · have hd2 : dist x xc < η := by
        rw [Real.dist_eq, abs_of_pos (by linarith)]; linarith [hx.2, min_le_right d (η / 2)]
      have h3 := hηc hd2
      rw [Real.dist_eq, hcxc] at h3
      have := (abs_lt.mp h3).1; linarith
  have hsub : Ioo 0 (xc + d') ⊆ Ioo 0 (xc + d) := Ioo_subset_Ioo_right (by linarith)
  have hxcX : xc ∈ Ioo 0 (xc + d') := ⟨hxc, by linarith⟩
  have hS' : Solves n b c p m (Ioo 0 (xc + d')) := fun x hx => hsol x (hsub hx)
  have hb' := hbS.mono hsub; have hc' := hcS.mono hsub; have hp' := hpS.mono hsub; have hm' := hmS.mono hsub
  have hcne : ∀ x ∈ Ioo 0 (xc + d'), x ≠ xc → x - c x ≠ 0 := by
    intro x hx hne
    rcases lt_or_gt_of_ne hne with h1 | h1
    · have := hcin x ⟨hx.1, h1⟩; linarith
    · have := hcout x ⟨h1, by linarith [hx.2]⟩; linarith
  -- the series near 0
  set ρ := rho0 n a with hρ
  have hρ0 : 0 < ρ := rho0_pos a hn
  obtain ⟨hOb, hOc, hOp, hOm⟩ := ok_built (a := a) hn
  have hev0 : (0 : ℝ) < ev (bS n a) 0 := by rw [ev_zero, (coeff_zero_built n a).1]; exact one_pos
  have hbc : ContinuousAt (ev (bS n a)) 0 := (hasDerivAt_ev hOb (by simpa using hρ0)).continuousAt
  obtain ⟨η, hη, hηb⟩ := Metric.eventually_nhds_iff.mp (continuousAt_const.eventually_lt hbc hev0)
  set x₀ := min x₁ (min (η / 2) (ρ / 2)) with hx₀
  have hx₀0 : 0 < x₀ := lt_min hx₁ (lt_min (by linarith) (by linarith))
  have hx₀₁ : x₀ ≤ x₁ := min_le_left _ _
  have hx₀η : x₀ < η := by have := min_le_left (η / 2) (ρ / 2); have := min_le_right x₁ (min (η / 2) (ρ / 2)); linarith
  have hx₀ρ : x₀ < ρ := by have := min_le_right (η / 2) (ρ / 2); have := min_le_right x₁ (min (η / 2) (ρ / 2)); linarith
  have hx₀X : x₀ ∈ Ioo 0 (xc + d') := ⟨hx₀0, by linarith⟩
  obtain ⟨hb₀, hc₀, hp₀, hm₀⟩ := hser x₀ ⟨hx₀0, hx₀₁⟩
  -- b > 0
  have hbpos : ∀ x ∈ Ioo 0 (xc + d'), 0 < b x := by
    have hb0 : 0 < b x₀ := by
      rw [hb₀]; have := hηb (y := x₀) (by rw [Real.dist_eq]; rw [sub_zero, abs_of_pos hx₀0]; exact hx₀η)
      exact this
    refine pos_of_ode (h := fun x => (p x ^ 2 + m x ^ 2 - (n - 1) * (b x - 1)) / x) ?_ ?_ hx₀X hb0
    · intro x hx
      obtain ⟨b', c', p', m', hb1, hc1, hp1, hm1, E, _⟩ := hS' x hx
      have : b' = b x * ((p x ^ 2 + m x ^ 2 - (n - 1) * (b x - 1)) / x) := by
        have := E.e2; field_simp [hx.1.ne']; linarith
      rw [← this]; exact hb1
    · have hid : ContinuousOn (fun x : ℝ => x) (Ioo 0 (xc + d')) := continuousOn_id
      exact (((hp'.continuousOn.pow 2).add (hm'.continuousOn.pow 2)).sub
        (continuousOn_const.mul (hb'.continuousOn.sub continuousOn_const))).div hid (fun x hx => hx.1.ne')
  -- the first integral
  obtain ⟨κ, hκ⟩ := K_const hS' hc' hp' hm' hcpos hxcX hcne
  have hκ2 : κ = 2 * a := by
    have h1 := hκ x₀ hx₀X
    have h2 := center_beta (n := n) (a := a) hn (x := x₀) (by rw [abs_of_pos hx₀0]; exact hx₀ρ)
    rw [hc₀, hp₀, hm₀] at h1
    have h3 : κ * x₀ = 2 * a * x₀ := by
      rw [← h1]; field_simp; linear_combination h2
    exact mul_right_cancel₀ hx₀0.ne' h3
  set k : ℝ := -Real.sqrt (n / 2) with hk
  have hsq : 0 < Real.sqrt (n / 2) := Real.sqrt_pos.mpr (by positivity)
  have hk2 : k ^ 2 = n / 2 := by rw [hk, neg_sq]; exact Real.sq_sqrt (by positivity)
  set δ : ℝ := -(2 * a * k) with hδ
  have hδpos : 0 < δ := by rw [hδ, hk]; nlinarith
  have hδ2 : δ ^ 2 = n * (1 - n / (2 * N)) := by
    have h1 : δ ^ 2 = 4 * a ^ 2 * k ^ 2 := by rw [hδ]; ring
    rw [h1, hk2]; linear_combination n * ha2
  have hfirst : ∀ x ∈ Ioo 0 (xc + d'), k * ((c x - x) * p x - (c x + x) * m x) = -δ * x := by
    intro x hx
    have h1 := hκ x hx
    rw [hκ2] at h1
    have hx0 : x ≠ 0 := hx.1.ne'
    have h2 : (c x - x) * p x - (c x + x) * m x = 2 * a * x := by
      field_simp at h1; linear_combination h1
    rw [h2, hδ]; ring
  set g : ℝ → ℝ := fun y => k * (p y + m y) / y with hg
  have hgc : ContinuousOn g (Ioo 0 (xc + d')) :=
    (continuousOn_const.mul (hp'.continuousOn.add hm'.continuousOn)).div continuousOn_id (fun x hx => hx.1.ne')
  set F : ℝ → ℝ := fun x => ∫ y in x₀..x, g y with hF
  have hFd : ∀ x ∈ Ioo 0 (xc + d'), HasDerivAt F (g x) x := by
    intro x hx
    have hint : IntervalIntegrable g MeasureTheory.volume x₀ x :=
      (hgc.mono (Set.OrdConnected.uIcc_subset (Set.ordConnected_Ioo) hx₀X hx)).intervalIntegrable
    exact intervalIntegral.integral_hasDerivAt_right hint
      (hgc.stronglyMeasurableAtFilter isOpen_Ioo x hx) (hgc.continuousAt (isOpen_Ioo.mem_nhds hx))
  have hFs : ContDiffOn ℝ ∞ F (Ioo 0 (xc + d')) := by
    rw [contDiffOn_infty_iff_deriv_of_isOpen isOpen_Ioo]
    refine ⟨fun x hx => (hFd x hx).differentiableAt.differentiableWithinAt, ?_⟩
    refine ContDiffOn.congr ?_ (fun x hx => (hFd x hx).deriv)
    exact (contDiffOn_const.mul (hp'.add hm')).div contDiffOn_id (fun x hx => hx.1.ne')
  exact ⟨a, xc, d', δ, b, c, p, m, F, ha, ha2, hxc, hd'0, hδpos, hδ2, ⟨hn, hS', hbpos, hcpos, hk2, hfirst⟩, hFd,
    hb', hc', hFs, hcxc, hcin, fun x hx => hcout x ⟨hx.1, by linarith [hx.2]⟩,
    center_clause hn hx₁ (by linarith : x₁ < xc + d') hser hFd⟩

end

end DSS.MainEchoFreeLemmas
