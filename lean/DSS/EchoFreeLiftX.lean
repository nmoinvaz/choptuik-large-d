import DSS.EchoFreeLiftAlg
import DSS.EchoFreeStart

/-!
# Theorem 1, the lift to x, item 2: x along the plane curve (proof/FORMAL.md row 97; #1329)

A plane solution χ on (1, y₁] in the cone (0 < χ, g = 2 (y − 1) χ − (1 − χ)² > 0) has w = y − 1, ψ = 1 − χ and
q = 2a² g/(w (w + 2)) (`qw`) with 0 < q ≤ 2a² < 1, so 1 − q ≥ 1 − 2a² > 0 (`qw_bounds`). Let
`hint y = 1/(y (1 − q))` and `X y = x₁ exp (∫_y^{y₁} hint)`.

* `x_along_curve`: X y₁ = x₁, X is continuous on (1, y₁], has derivative X y/(y (q − 1)) < 0 on (1, y₁) (d ln x/d ln y =
  1/(q − 1)), is strictly decreasing in y, is bounded above, and has a limit x_c at y → 1⁺ with X y < x_c for y > 1.
  Only the continuity of χ and g > 0 are used.
* `inv_anti`: a strictly decreasing differentiable X on (1, y₁] with the limit x_c has an inverse Y on [X y₁, x_c), with
  derivative 1/X′(Y x) on the open interval and Y x → y₁ as x → X y₁ from the right.

Not in Lean: that E1–E4 are the Einstein–scalar equations. Controls: `qw_bounds_control` (the bound 1 − q ≥ 1 − 2a² is
false for a point with g ≤ 0 replaced by negative... see the theorem).
-/

namespace DSS.EchoFreeLiftX

open Set Filter Topology DSS.EchoFreeLiftAlg DSS.EchoFreeStart

noncomputable section

/-- q ≤ 2a² always (for w > 0), and 0 < q when g > 0 and a ≠ 0. -/
theorem qw_bounds {a w ψ : ℝ} (ha : a ≠ 0) (hw : 0 < w) (hg : 0 < 2 * w * (1 - ψ) - ψ ^ 2) :
    0 < qw a w ψ ∧ qw a w ψ ≤ 2 * a ^ 2 := by
  have hd : 0 < w * (w + 2) := by positivity
  have ha2 : 0 < 2 * a ^ 2 := by positivity
  unfold qw
  refine ⟨by positivity, ?_⟩
  rw [div_le_iff₀ hd]
  have : 2 * w * (1 - ψ) - ψ ^ 2 ≤ w * (w + 2) := by nlinarith [sq_nonneg (w + ψ)]
  nlinarith

/-- q along the curve: q (y) = 2a² g/(y² − 1) with w = y − 1, ψ = 1 − χ. -/
def hq (a : ℝ) (χ : ℝ → ℝ) (y : ℝ) : ℝ := qw a (y - 1) (1 - χ y)

/-- The integrand 1/(y (1 − q)). -/
def hint (a : ℝ) (χ : ℝ → ℝ) (y : ℝ) : ℝ := 1 / (y * (1 - hq a χ y))

theorem hq_eq {a : ℝ} {χ : ℝ → ℝ} {y : ℝ} :
    hq a χ y = 2 * a ^ 2 * gg y (χ y) / ((y - 1) * (y - 1 + 2)) := by
  unfold hq qw gg; congr 1; ring

theorem hq_bounds {a y₁ : ℝ} {χ : ℝ → ℝ} (ha : 0 < a)
    (hg : ∀ y ∈ Ioc 1 y₁, 0 < gg y (χ y)) {y : ℝ} (hy : y ∈ Ioc 1 y₁) :
    0 < hq a χ y ∧ hq a χ y ≤ 2 * a ^ 2 := by
  have := qw_bounds (a := a) (w := y - 1) (ψ := 1 - χ y) ha.ne' (by linarith [hy.1]) (by
    have := hg y hy; unfold gg at this; nlinarith)
  exact this

theorem hint_pos {a y₁ : ℝ} {χ : ℝ → ℝ} (ha : 0 < a) (ha1 : 2 * a ^ 2 < 1)
    (hg : ∀ y ∈ Ioc 1 y₁, 0 < gg y (χ y)) {y : ℝ} (hy : y ∈ Ioc 1 y₁) :
    0 < hint a χ y ∧ hint a χ y ≤ 1 / ((1 - 2 * a ^ 2) * y) := by
  obtain ⟨h1, h2⟩ := hq_bounds ha hg hy
  have hy0 : 0 < y := by linarith [hy.1]
  have h3 : 0 < 1 - hq a χ y := by linarith
  refine ⟨by unfold hint; positivity, ?_⟩
  unfold hint
  rw [div_le_div_iff₀ (by positivity) (by nlinarith)]
  nlinarith

theorem hint_continuousOn {a y₁ : ℝ} {χ : ℝ → ℝ} (ha : 0 < a) (ha1 : 2 * a ^ 2 < 1)
    (hχ : ContinuousOn χ (Ioc 1 y₁)) (hg : ∀ y ∈ Ioc 1 y₁, 0 < gg y (χ y)) :
    ContinuousOn (hint a χ) (Ioc 1 y₁) := by
  unfold hint hq qw
  refine continuousOn_const.div (continuousOn_id.mul (continuousOn_const.sub ?_)) ?_
  · refine ContinuousOn.div ?_ ?_ ?_
    · exact continuousOn_const.mul (by fun_prop (disch := exact hχ))
    · fun_prop
    · intro y hy; have := hy.1; nlinarith
  · intro y hy
    have h := (hq_bounds ha hg hy)
    have h1 : 0 < y := by linarith [hy.1]
    have h2 : 0 < 1 - hq a χ y := by linarith [h.2]
    have : y * (1 - hq a χ y) ≠ 0 := by positivity
    simpa [hq, qw] using this

/-- L (y) = ∫_y^{y₁} hint. -/
def Lint (a : ℝ) (χ : ℝ → ℝ) (y₁ y : ℝ) : ℝ := ∫ t in y..y₁, hint a χ t

/-- X (y) = x₁ exp (L (y)). -/
def Xf (a : ℝ) (χ : ℝ → ℝ) (x₁ y₁ y : ℝ) : ℝ := x₁ * Real.exp (Lint a χ y₁ y)

theorem Lint_hasDerivAt {a y₁ : ℝ} {χ : ℝ → ℝ} (ha : 0 < a) (ha1 : 2 * a ^ 2 < 1)
    (hχ : ContinuousOn χ (Ioc 1 y₁)) (hg : ∀ y ∈ Ioc 1 y₁, 0 < gg y (χ y)) {y : ℝ} (hy : y ∈ Ioo 1 y₁) :
    HasDerivAt (Lint a χ y₁) (-hint a χ y) y := by
  have hc := hint_continuousOn ha ha1 hχ hg
  have hsub : Icc y y₁ ⊆ Ioc 1 y₁ := fun t ht => ⟨by linarith [hy.1, ht.1], ht.2⟩
  have hII : IntervalIntegrable (hint a χ) MeasureTheory.volume y y₁ :=
    (hc.mono hsub).intervalIntegrable_of_Icc hy.2.le
  have hmeas : StronglyMeasurableAtFilter (hint a χ) (𝓝 y) :=
    (hc.mono Ioo_subset_Ioc_self).stronglyMeasurableAtFilter isOpen_Ioo y hy
  have hca : ContinuousAt (hint a χ) y :=
    (hc.mono Ioo_subset_Ioc_self).continuousAt (isOpen_Ioo.mem_nhds hy)
  exact intervalIntegral.integral_hasDerivAt_left hII hmeas hca

theorem Lint_continuousOn {a y₁ : ℝ} {χ : ℝ → ℝ} (ha : 0 < a) (ha1 : 2 * a ^ 2 < 1)
    (hχ : ContinuousOn χ (Ioc 1 y₁)) (hg : ∀ y ∈ Ioc 1 y₁, 0 < gg y (χ y)) :
    ContinuousOn (Lint a χ y₁) (Ioc 1 y₁) := by
  have hc := hint_continuousOn ha ha1 hχ hg
  intro y hy
  have hy0 : (1 + y) / 2 < y := by linarith [hy.1]
  have hsub : Icc ((1 + y) / 2) y₁ ⊆ Ioc 1 y₁ := fun t ht => ⟨by linarith [hy.1, ht.1], ht.2⟩
  have hI : MeasureTheory.IntegrableOn (hint a χ) (uIcc ((1 + y) / 2) y₁) := by
    rw [uIcc_of_le (by linarith [hy.2, hy.1])]
    exact (hc.mono hsub).integrableOn_Icc
  have h1 := (intervalIntegral.continuousOn_primitive_interval_left hI) y
    (by rw [uIcc_of_le (by linarith [hy.2, hy.1])]; exact ⟨hy0.le, hy.2⟩)
  refine h1.mono_of_mem_nhdsWithin ?_
  rw [uIcc_of_le (by linarith [hy.2, hy.1])]
  refine mem_nhdsWithin.2 ⟨Ioi ((1 + y) / 2), isOpen_Ioi, hy0, ?_⟩
  intro t ht
  exact ⟨ht.1.le, ht.2.2⟩

/-- **Item 2: x along the curve.** For a plane solution in the cone on (1, y₁] and x₁ > 0, the function X (y) with
d ln X/d ln y = 1/(q − 1) and X (y₁) = x₁ is strictly decreasing, bounded, and has a limit x_c at y → 1⁺. -/
theorem x_along_curve {a x₁ y₁ : ℝ} {χ : ℝ → ℝ} (ha : 0 < a) (ha1 : 2 * a ^ 2 < 1) (hy : 1 < y₁) (hx₁ : 0 < x₁)
    (hχ : ContinuousOn χ (Ioc 1 y₁)) (hg : ∀ y ∈ Ioc 1 y₁, 0 < gg y (χ y)) :
    ∃ xc : ℝ, Xf a χ x₁ y₁ y₁ = x₁ ∧ ContinuousOn (Xf a χ x₁ y₁) (Ioc 1 y₁) ∧
      (∀ y ∈ Ioo 1 y₁, HasDerivAt (Xf a χ x₁ y₁) (Xf a χ x₁ y₁ y / (y * (hq a χ y - 1))) y) ∧
      (∀ y ∈ Ioo 1 y₁, Xf a χ x₁ y₁ y / (y * (hq a χ y - 1)) < 0) ∧
      StrictAntiOn (Xf a χ x₁ y₁) (Ioc 1 y₁) ∧
      (∀ y ∈ Ioc 1 y₁, 0 < Xf a χ x₁ y₁ y ∧ Xf a χ x₁ y₁ y < xc) ∧
      Tendsto (Xf a χ x₁ y₁) (𝓝[>] 1) (𝓝 xc) := by
  have hc := hint_continuousOn ha ha1 hχ hg
  have hLc := Lint_continuousOn ha ha1 hχ hg
  have hLd : ∀ y ∈ Ioo 1 y₁, HasDerivAt (Lint a χ y₁) (-hint a χ y) y := fun y hy =>
    Lint_hasDerivAt ha ha1 hχ hg hy
  have hXpos : ∀ y, 0 < Xf a χ x₁ y₁ y := fun y => by unfold Xf; positivity
  have hXd : ∀ y ∈ Ioo 1 y₁, HasDerivAt (Xf a χ x₁ y₁) (Xf a χ x₁ y₁ y / (y * (hq a χ y - 1))) y := by
    intro y hy
    have h := ((hLd y hy).exp).const_mul x₁
    refine h.congr_deriv ?_
    obtain ⟨h1, h2⟩ := hq_bounds ha hg (Ioo_subset_Ioc_self hy)
    have hy0 : 0 < y := by linarith [hy.1]
    have h3 : hq a χ y - 1 ≠ 0 := by linarith
    unfold Xf hint
    have e : 1 - hq a χ y = -(hq a χ y - 1) := by ring
    rw [e]
    field_simp
  have hneg : ∀ y ∈ Ioo 1 y₁, Xf a χ x₁ y₁ y / (y * (hq a χ y - 1)) < 0 := by
    intro y hy
    obtain ⟨h1, h2⟩ := hq_bounds ha hg (Ioo_subset_Ioc_self hy)
    have hy0 : 0 < y := by linarith [hy.1]
    exact div_neg_of_pos_of_neg (hXpos y) (mul_neg_of_pos_of_neg hy0 (by linarith))
  have hXc : ContinuousOn (Xf a χ x₁ y₁) (Ioc 1 y₁) := by
    unfold Xf
    exact continuousOn_const.mul (Real.continuous_exp.comp_continuousOn hLc)
  have hanti : StrictAntiOn (Xf a χ x₁ y₁) (Ioc 1 y₁) := by
    refine strictAntiOn_of_deriv_neg (convex_Ioc 1 y₁) hXc ?_
    intro y hy
    rw [interior_Ioc] at hy
    rw [(hXd y hy).deriv]
    exact hneg y hy
  have hne : (Ioo 1 y₁).Nonempty := ⟨(1 + y₁) / 2, by constructor <;> linarith⟩
  have hbdd : BddAbove (Xf a χ x₁ y₁ '' Ioo 1 y₁) := by
    have hΦ : MonotoneOn (fun y => Lint a χ y₁ y + Real.log y / (1 - 2 * a ^ 2)) (Ioc 1 y₁) := by
      have hq0 : 0 < 1 - 2 * a ^ 2 := by linarith
      refine monotoneOn_of_deriv_nonneg (convex_Ioc 1 y₁) ?_ ?_ ?_
      · refine hLc.add ?_
        exact ((Real.continuousOn_log.mono (fun y hy => ne_of_gt (by linarith [hy.1] : (0 : ℝ) < y))).div_const _)
      · intro y hy
        rw [interior_Ioc] at hy
        have hy0 : 0 < y := by linarith [hy.1]
        exact ((hLd y hy).add ((Real.hasDerivAt_log hy0.ne').div_const _)).differentiableAt.differentiableWithinAt
      · intro y hy
        rw [interior_Ioc] at hy
        have hy0 : 0 < y := by linarith [hy.1]
        have hd : HasDerivAt (fun y => Lint a χ y₁ y + Real.log y / (1 - 2 * a ^ 2))
            (-hint a χ y + y⁻¹ / (1 - 2 * a ^ 2)) y :=
          (hLd y hy).add ((Real.hasDerivAt_log hy0.ne').div_const _)
        rw [hd.deriv]
        have := (hint_pos ha ha1 hg (Ioo_subset_Ioc_self hy)).2
        have e : 1 / ((1 - 2 * a ^ 2) * y) = y⁻¹ / (1 - 2 * a ^ 2) := by field_simp
        linarith
    refine ⟨x₁ * Real.exp (Real.log y₁ / (1 - 2 * a ^ 2)), ?_⟩
    rintro _ ⟨y, hy, rfl⟩
    have hy' : y ∈ Ioc 1 y₁ := Ioo_subset_Ioc_self hy
    have h1 := hΦ hy' ⟨hy.1.trans hy.2, le_rfl⟩ hy.2.le
    have hL1 : Lint a χ y₁ y₁ = 0 := by simp [Lint]
    have hlog : 0 ≤ Real.log y := Real.log_nonneg hy.1.le
    have hq0 : 0 < 1 - 2 * a ^ 2 := by linarith
    have : Lint a χ y₁ y ≤ Real.log y₁ / (1 - 2 * a ^ 2) := by
      simp only [hL1] at h1
      have : 0 ≤ Real.log y / (1 - 2 * a ^ 2) := by positivity
      linarith
    unfold Xf
    exact mul_le_mul_of_nonneg_left (Real.exp_le_exp.2 this) hx₁.le
  have hlim := AntitoneOn.tendsto_nhdsWithin_Ioo_right hne (hanti.antitoneOn.mono Ioo_subset_Ioc_self) hbdd
  refine ⟨sSup (Xf a χ x₁ y₁ '' Ioo 1 y₁), ?_, hXc, hXd, hneg, hanti, ?_, hlim⟩
  · simp [Xf, Lint]
  · intro y hy
    refine ⟨hXpos y, ?_⟩
    have hy2 : (1 + y) / 2 ∈ Ioo 1 y₁ := ⟨by linarith [hy.1], by linarith [hy.1, hy.2]⟩
    have h1 : Xf a χ x₁ y₁ y < Xf a χ x₁ y₁ ((1 + y) / 2) :=
      hanti ⟨by linarith [hy2.1], hy2.2.le⟩ hy (by linarith [hy.1])
    exact h1.trans_le (le_csSup hbdd ⟨_, hy2, rfl⟩)


/-- **The inverse of a strictly decreasing X on (1, y₁]** with limit x_c at 1⁺: Y is defined on [X y₁, x_c), has the
derivative 1/X′ (Y x) on the open interval, tends to y₁ at the left end and to 1 at x_c. -/
theorem inv_anti {X X' : ℝ → ℝ} {y₁ xc : ℝ} (hy : 1 < y₁)
    (hc : ContinuousOn X (Ioc 1 y₁)) (hd : ∀ y ∈ Ioo 1 y₁, HasDerivAt X (X' y) y)
    (hanti : StrictAntiOn X (Ioc 1 y₁)) (hlt : ∀ y ∈ Ioc 1 y₁, X y < xc)
    (hlim : Tendsto X (𝓝[>] 1) (𝓝 xc)) (hne : ∀ y ∈ Ioo 1 y₁, X' y ≠ 0) :
    ∃ Y : ℝ → ℝ, (∀ x ∈ Ico (X y₁) xc, Y x ∈ Ioc 1 y₁ ∧ X (Y x) = x) ∧
      (∀ x ∈ Ioo (X y₁) xc, Y x ∈ Ioo 1 y₁ ∧ HasDerivAt Y (X' (Y x))⁻¹ x) ∧
      Tendsto Y (𝓝[≥] (X y₁)) (𝓝 y₁) ∧ Tendsto Y (𝓝[<] xc) (𝓝 1) := by
  have hy1 : y₁ ∈ Ioc 1 y₁ := ⟨hy, le_rfl⟩
  have hsurj : ∀ x ∈ Ico (X y₁) xc, ∃ y ∈ Ioc 1 y₁, X y = x := by
    intro x hx
    rcases eq_or_lt_of_le hx.1 with h | h
    · exact ⟨y₁, hy1, h⟩
    · have hev : ∀ᶠ y in 𝓝[>] (1 : ℝ), x < X y := hlim.eventually (lt_mem_nhds hx.2)
      obtain ⟨y₀, hy₀, hy₀'⟩ := (hev.and (Ioo_mem_nhdsGT hy)).exists
      have hsub : Icc y₀ y₁ ⊆ Ioc 1 y₁ := fun t ht => ⟨by linarith [hy₀'.1, ht.1], ht.2⟩
      have := intermediate_value_Icc' hy₀'.2.le (hc.mono hsub) ⟨h.le, hy₀.le⟩
      obtain ⟨y, hyI, hyx⟩ := this
      exact ⟨y, hsub hyI, hyx⟩
  classical
  let Y : ℝ → ℝ := fun x => if h : ∃ y ∈ Ioc 1 y₁, X y = x then h.choose else y₁
  have hY : ∀ x ∈ Ico (X y₁) xc, Y x ∈ Ioc 1 y₁ ∧ X (Y x) = x := by
    intro x hx
    have h := hsurj x hx
    have : Y x = h.choose := by
      show (if h' : ∃ y ∈ Ioc 1 y₁, X y = x then h'.choose else y₁) = h.choose
      split_ifs
      rfl
    rw [this]
    exact h.choose_spec
  have hlt' : ∀ x ∈ Ico (X y₁) xc, ∀ s ∈ Ioc 1 y₁, X s < x → Y x < s := by
    intro x hx s hs hsx
    by_contra hcon
    push Not at hcon
    obtain ⟨h1, h2⟩ := hY x hx
    have : X (Y x) ≤ X s := hanti.antitoneOn hs h1 hcon
    linarith
  have hgt' : ∀ x ∈ Ico (X y₁) xc, ∀ s ∈ Ioc 1 y₁, x < X s → s < Y x := by
    intro x hx s hs hsx
    by_contra hcon
    push Not at hcon
    obtain ⟨h1, h2⟩ := hY x hx
    have : X s ≤ X (Y x) := hanti.antitoneOn h1 hs hcon
    linarith
  have hYy : ∀ y ∈ Ioc 1 y₁, Y (X y) = y := by
    intro y hy'
    have hx : X y ∈ Ico (X y₁) xc := ⟨hanti.antitoneOn hy' hy1 hy'.2, hlt y hy'⟩
    obtain ⟨h1, h2⟩ := hY _ hx
    exact hanti.injOn h1 hy' h2
  have hcont : ∀ x₀ ∈ Ioo (X y₁) xc, ContinuousAt Y x₀ := by
    intro x₀ hx₀
    have hx₀' : x₀ ∈ Ico (X y₁) xc := ⟨hx₀.1.le, hx₀.2⟩
    obtain ⟨h1, h2⟩ := hY x₀ hx₀'
    have hy₀1 : Y x₀ < y₁ := by
      rcases eq_or_lt_of_le h1.2 with h | h
      · exfalso; rw [h] at h2; linarith [hx₀.1]
      · exact h
    refine Metric.tendsto_nhds.2 fun ε hε => ?_
    set y₀ := Y x₀ with hy₀
    set e : ℝ := min ε (min (y₀ - 1) (y₁ - y₀)) / 2 with he
    have hepos : 0 < e := by
      have : 0 < min ε (min (y₀ - 1) (y₁ - y₀)) := lt_min hε (lt_min (by linarith [h1.1]) (by linarith))
      positivity
    have he1 : e < ε := by
      have := min_le_left ε (min (y₀ - 1) (y₁ - y₀)); linarith [min_le_left ε (min (y₀ - 1) (y₁ - y₀)),
        lt_min hε (lt_min (by linarith [h1.1] : (0:ℝ) < y₀ - 1) (by linarith : (0:ℝ) < y₁ - y₀))]
    have he2 : e < y₀ - 1 := by
      have := min_le_right ε (min (y₀ - 1) (y₁ - y₀)); have := min_le_left (y₀ - 1) (y₁ - y₀)
      have h0 := lt_min hε (lt_min (by linarith [h1.1] : (0:ℝ) < y₀ - 1) (by linarith : (0:ℝ) < y₁ - y₀))
      linarith
    have he3 : e < y₁ - y₀ := by
      have := min_le_right ε (min (y₀ - 1) (y₁ - y₀)); have := min_le_right (y₀ - 1) (y₁ - y₀)
      have h0 := lt_min hε (lt_min (by linarith [h1.1] : (0:ℝ) < y₀ - 1) (by linarith : (0:ℝ) < y₁ - y₀))
      linarith
    have hlo : y₀ + e ∈ Ioc 1 y₁ := ⟨by linarith [h1.1], by linarith⟩
    have hhi : y₀ - e ∈ Ioc 1 y₁ := ⟨by linarith, by linarith [h1.2]⟩
    have hXlo : X (y₀ + e) < x₀ := by rw [← h2]; exact hanti h1 hlo (by linarith)
    have hXhi : x₀ < X (y₀ - e) := by rw [← h2]; exact hanti hhi h1 (by linarith)
    have hXy₁ : X y₁ < X (y₀ + e) := hanti hlo hy1 (by linarith)
    filter_upwards [Ioo_mem_nhds hXlo hXhi] with x hx
    have hxI : x ∈ Ico (X y₁) xc := ⟨by linarith [hx.1], by linarith [hx.2, hlt _ hhi]⟩
    have a1 := hlt' x hxI _ hlo hx.1
    have a2 := hgt' x hxI _ hhi hx.2
    rw [Real.dist_eq, abs_lt]
    constructor <;> linarith
  refine ⟨Y, hY, ?_, ?_, ?_⟩
  · intro x hx
    have hx' : x ∈ Ico (X y₁) xc := ⟨hx.1.le, hx.2⟩
    obtain ⟨h1, h2⟩ := hY x hx'
    have hy₀1 : Y x < y₁ := by
      rcases eq_or_lt_of_le h1.2 with h | h
      · exfalso; rw [h] at h2; linarith [hx.1]
      · exact h
    have hI : Y x ∈ Ioo 1 y₁ := ⟨h1.1, hy₀1⟩
    refine ⟨hI, ?_⟩
    have hfg : ∀ᶠ z in 𝓝 x, X (Y z) = z := by
      filter_upwards [Ioo_mem_nhds hx.1 hx.2] with z hz
      exact (hY z ⟨hz.1.le, hz.2⟩).2
    exact HasDerivAt.of_local_left_inverse (hcont x hx) (hd _ hI) (hne _ hI) hfg
  · refine Metric.tendsto_nhds.2 fun ε hε => ?_
    set e : ℝ := min ε (y₁ - 1) / 2 with he
    have hmin : 0 < min ε (y₁ - 1) := lt_min hε (by linarith)
    have hepos : 0 < e := by positivity
    have he1 : e < ε := by linarith [min_le_left ε (y₁ - 1)]
    have he2 : e < y₁ - 1 := by linarith [min_le_right ε (y₁ - 1)]
    have hlo : y₁ - e ∈ Ioc 1 y₁ := ⟨by linarith, by linarith⟩
    have hXlo : X y₁ < X (y₁ - e) := hanti hlo hy1 (by linarith)
    filter_upwards [Ico_mem_nhdsGE hXlo] with x hx
    have hxI : x ∈ Ico (X y₁) xc := ⟨hx.1, by linarith [hx.2, hlt _ hlo]⟩
    have a2 := hgt' x hxI _ hlo hx.2
    have a3 := (hY x hxI).1.2
    rw [Real.dist_eq, abs_lt]
    constructor <;> linarith
  · refine Metric.tendsto_nhds.2 fun ε hε => ?_
    set e : ℝ := min ε (y₁ - 1) / 2 with he
    have hmin : 0 < min ε (y₁ - 1) := lt_min hε (by linarith)
    have hepos : 0 < e := by positivity
    have he1 : e < ε := by linarith [min_le_left ε (y₁ - 1)]
    have he2 : e < y₁ - 1 := by linarith [min_le_right ε (y₁ - 1)]
    have hhi : 1 + e ∈ Ioc 1 y₁ := ⟨by linarith, by linarith⟩
    have hXhi : X (1 + e) < xc := hlt _ hhi
    have hXy₁ : X y₁ < X (1 + e) := hanti hhi hy1 (by linarith)
    filter_upwards [Ioo_mem_nhdsLT hXhi] with x hx
    have hxI : x ∈ Ico (X y₁) xc := ⟨by linarith [hx.1], hx.2⟩
    have a1 := hlt' x hxI _ hhi hx.1
    have a3 := (hY x hxI).1.1
    rw [Real.dist_eq, abs_lt]
    constructor <;> linarith

end

end DSS.EchoFreeLiftX
