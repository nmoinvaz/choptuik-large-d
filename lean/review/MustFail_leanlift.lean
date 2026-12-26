import DSS

/-!
#1329, the lift of the plane curve to x (proof/FORMAL.md rows 97 to 99): 31 mutated statements under the proof scripts of the true
ones in `DSS/EchoFreeLiftAlg.lean`, `DSS/EchoFreeLiftX.lean`, `DSS/EchoFreeLiftGlue.lean`, `DSS/EchoFreeLiftSol.lean`, `DSS/EchoFreeLift.lean`, `DSS/EchoFreeLiftZero.lean`, `DSS/EchoFreeLiftSmooth.lean`. This file must NOT compile. From `lean/`:

    lake env lean review/MustFail_leanlift.lean     -- exit 1, with ERRORS errors

It shows that those proof scripts do not close a false goal. Each mutation changes only the statement, as the `wrong_*` name says:
`wrong_x` in namespace N breaks `N.x`. Made by copying the true theorems and changing one thing in each statement (a factor, a
hypothesis weakened, a conclusion changed). The count is Lean's. The review is in two files because the proofs are heavy
(`MustFail_leanlift_2.lean`: `DSS/EchoFreeLiftCone.lean`, `EchoFreeLiftFlat.lean`, `EchoFreeLiftConv.lean`, `EchoFreeLiftThm.lean`).
-/

set_option autoImplicit false

namespace DSS.EchoFreeLiftAlg

open DSS.CssConstraint

noncomputable section
theorem wrong_bw_sub_one {n : ℝ} (hn : n ≠ 1) (a w ψ : ℝ) : (n - 1) * (bw n a w ψ - 1) = 2 * qw a w ψ := by
  have : n - 1 ≠ 0 := sub_ne_zero.2 hn
  unfold bw; field_simp; ring

theorem wrong_lift_M {n a x w ψ : ℝ} (hn : n ≠ 1) (hx : x ≠ 0) (h0 : w ≠ 0) (h2 : w + 2 ≠ 0) :
    Mc n x (bw n a w ψ) (cw x w) (pw a w ψ) (mw a w ψ) = 1 := by
  have hq := bw_sub_one hn a w ψ
  unfold Mc cw pw mw
  rw [hq]
  unfold qw
  field_simp
  ring

theorem wrong_lift_eqs {n a x w ψ : ℝ} (hn : n ≠ 1) (hx : x ≠ 0) (h0 : w ≠ 0) (h2 : w + 2 ≠ 0) :
    Eqs n x (bw n a w ψ) (cw x w) (pw a w ψ) (mw a w ψ) (jb n a x w ψ) (jc a w ψ + 1) (jp n a x w ψ) (jm n a x w ψ) := by
  have hq := bw_sub_one hn a w ψ
  have e1 : x - cw x w ≠ 0 := by unfold cw; intro h; apply mul_ne_zero hx h0; linarith
  have e2 : x + cw x w ≠ 0 := by
    unfold cw; intro h; apply mul_ne_zero hx h2; linarith
  refine ⟨?_, ?_, ?_, ?_⟩
  · unfold jc cw
    rw [mul_comm (1 + w) (qw a w ψ)]
    have : (n - 1) * (x * (1 + w)) * (bw n a w ψ - 1) = x * (1 + w) * ((n - 1) * (bw n a w ψ - 1)) := by ring
    rw [this, hq]; ring
  · unfold jb
    field_simp
  · unfold jp
    have : (n - 1) * cw x w * (bw n a w ψ - 1) = cw x w * ((n - 1) * (bw n a w ψ - 1)) := by ring
    rw [this, hq]
    field_simp
  · unfold jm
    have : -((n - 1) * cw x w * (bw n a w ψ - 1)) = -(cw x w * ((n - 1) * (bw n a w ψ - 1))) := by ring
    rw [this, hq]
    field_simp

theorem wrong_hasDerivAt_qw {a x : ℝ} {w ψ : ℝ → ℝ} {w' ψ' : ℝ} (hw : HasDerivAt w w' x) (hψ : HasDerivAt ψ ψ' x)
    (h0 : w x ≠ 0) (h2 : w x + 2 ≠ 0) :
    HasDerivAt (fun t => qw a (w t) (ψ t))
      (a ^ 2 * (((2 * w' * (1 - ψ x) - 2 * w x * ψ' - 2 * ψ x * ψ') * (w x * (w x + 2))) -
        (2 * w x * (1 - ψ x) - ψ x ^ 2) * (w' * (w x + 2) + w x * w')) / (w x * (w x + 2)) ^ 2) x := by
  have hG : HasDerivAt (fun t => 2 * w t * (1 - ψ t) - ψ t ^ 2)
      (2 * w' * (1 - ψ x) - 2 * w x * ψ' - 2 * ψ x * ψ') x := by
    have := ((hw.const_mul 2).mul (hψ.const_sub 1)).sub (hψ.pow 2)
    refine this.congr_deriv ?_
    simp only [Nat.cast_ofNat]
    ring
  have hH : HasDerivAt (fun t => w t * (w t + 2)) (w' * (w x + 2) + w x * w') x := hw.mul (hw.add_const 2)
  have := (hG.const_mul (2 * a ^ 2)).div hH (mul_ne_zero h0 h2)
  exact this.congr_deriv (by ring)

theorem wrong_hasDerivAt_lift {n a x : ℝ} {w ψ : ℝ → ℝ} {w' ψ' : ℝ} (hn : n ≠ 1) (hx : x ≠ 0)
    (hw : HasDerivAt w w' x) (hψ : HasDerivAt ψ ψ' x) (h0 : w x ≠ 0) (h2 : w x + 2 ≠ 0)
    (ew : w' = dwx a x (w x) (ψ x)) (eψ : ψ' = dpx n x (w x) (ψ x)) :
    HasDerivAt (fun t => bw n a (w t) (ψ t)) (jb n a x (w x) (ψ x)) x ∧
    HasDerivAt (fun t => cw t (w t)) (jm n a x (w x) (ψ x)) x ∧
    HasDerivAt (fun t => pw a (w t) (ψ t)) (jp n a x (w x) (ψ x)) x ∧
    HasDerivAt (fun t => mw a (w t) (ψ t)) (jm n a x (w x) (ψ x)) x := by
  have hn1 : n - 1 ≠ 0 := sub_ne_zero.2 hn
  have hq := hasDerivAt_qw (a := a) hw hψ h0 h2
  subst ew eψ
  refine ⟨?_, ?_, ?_, ?_⟩
  · refine ((hq.div_const (n - 1)).const_add 1).congr_deriv ?_
    unfold jb bw pw mw dwx dpx qw
    field_simp
    ring
  · refine ((hasDerivAt_id' x).mul (hw.const_add 1)).congr_deriv ?_
    unfold jc dwx qw
    field_simp
    ring
  · refine ((hψ.const_mul a).div hw h0).congr_deriv ?_
    unfold jp cw pw mw dwx dpx qw
    rw [show x - x * (1 + w x) = -(x * w x) by ring]
    field_simp
    ring
  · refine (((hψ.const_sub 2).const_mul (-a)).div (hw.add_const 2) h2).congr_deriv ?_
    unfold jm cw pw mw dwx dpx qw
    rw [show x + x * (1 + w x) = x * (w x + 2) by ring]
    field_simp
    ring

end

end DSS.EchoFreeLiftAlg
namespace DSS.EchoFreeLiftX

open Set Filter Topology DSS.EchoFreeLiftAlg DSS.EchoFreeStart

noncomputable section
theorem wrong_qw_bounds {a w ψ : ℝ} (ha : a ≠ 0) (hw : 0 < w) (hg : 0 < 2 * w * (1 - ψ) - ψ ^ 2) :
    0 < qw a w ψ ∧ qw a w ψ ≤ a ^ 2 := by
  have hd : 0 < w * (w + 2) := by positivity
  have ha2 : 0 < 2 * a ^ 2 := by positivity
  unfold qw
  refine ⟨by positivity, ?_⟩
  rw [div_le_iff₀ hd]
  have : 2 * w * (1 - ψ) - ψ ^ 2 ≤ w * (w + 2) := by nlinarith [sq_nonneg (w + ψ)]
  nlinarith

theorem wrong_hq_eq {a : ℝ} {χ : ℝ → ℝ} {y : ℝ} :
    hq a χ y = a ^ 2 * gg y (χ y) / ((y - 1) * (y - 1 + 2)) := by
  unfold hq qw gg; congr 1; ring

theorem wrong_hq_bounds {a y₁ : ℝ} {χ : ℝ → ℝ} (ha : 0 < a)
    (hg : ∀ y ∈ Ioc 1 y₁, 0 < gg y (χ y)) {y : ℝ} (hy : y ∈ Ioc 1 y₁) :
    0 < hq a χ y ∧ hq a χ y ≤ a ^ 2 := by
  have := qw_bounds (a := a) (w := y - 1) (ψ := 1 - χ y) ha.ne' (by linarith [hy.1]) (by
    have := hg y hy; unfold gg at this; nlinarith)
  exact this

theorem wrong_hint_pos {a y₁ : ℝ} {χ : ℝ → ℝ} (ha : 0 < a) (ha1 : 2 * a ^ 2 < 1)
    (hg : ∀ y ∈ Ioc 1 y₁, 0 < gg y (χ y)) {y : ℝ} (hy : y ∈ Ioc 1 y₁) :
    0 < hint a χ y ∧ hint a χ y ≤ 1 / ((1 + 2 * a ^ 2) * y) := by
  obtain ⟨h1, h2⟩ := hq_bounds ha hg hy
  have hy0 : 0 < y := by linarith [hy.1]
  have h3 : 0 < 1 - hq a χ y := by linarith
  refine ⟨by unfold hint; positivity, ?_⟩
  unfold hint
  rw [div_le_div_iff₀ (by positivity) (by nlinarith)]
  nlinarith

theorem wrong_hint_continuousOn {a y₁ : ℝ} {χ : ℝ → ℝ} (ha : 0 < a) (ha1 : 2 * a ^ 2 < 1)
    (hχ : ContinuousOn χ (Ioc 1 y₁)) (hg : ∀ y ∈ Ioc 1 y₁, 0 < gg y (χ y)) :
    ContinuousOn (hint a χ) (Icc 1 y₁) := by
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

theorem wrong_Lint_hasDerivAt {a y₁ : ℝ} {χ : ℝ → ℝ} (ha : 0 < a) (ha1 : 2 * a ^ 2 < 1)
    (hχ : ContinuousOn χ (Ioc 1 y₁)) (hg : ∀ y ∈ Ioc 1 y₁, 0 < gg y (χ y)) {y : ℝ} (hy : y ∈ Ioo 1 y₁) :
    HasDerivAt (Lint a χ y₁) (hint a χ y) y := by
  have hc := hint_continuousOn ha ha1 hχ hg
  have hsub : Icc y y₁ ⊆ Ioc 1 y₁ := fun t ht => ⟨by linarith [hy.1, ht.1], ht.2⟩
  have hII : IntervalIntegrable (hint a χ) MeasureTheory.volume y y₁ :=
    (hc.mono hsub).intervalIntegrable_of_Icc hy.2.le
  have hmeas : StronglyMeasurableAtFilter (hint a χ) (𝓝 y) :=
    (hc.mono Ioo_subset_Ioc_self).stronglyMeasurableAtFilter isOpen_Ioo y hy
  have hca : ContinuousAt (hint a χ) y :=
    (hc.mono Ioo_subset_Ioc_self).continuousAt (isOpen_Ioo.mem_nhds hy)
  exact intervalIntegral.integral_hasDerivAt_left hII hmeas hca

theorem wrong_Lint_continuousOn {a y₁ : ℝ} {χ : ℝ → ℝ} (ha : 0 < a) (ha1 : 2 * a ^ 2 < 1)
    (hχ : ContinuousOn χ (Ioc 1 y₁)) (hg : ∀ y ∈ Ioc 1 y₁, 0 < gg y (χ y)) :
    ContinuousOn (Lint a χ y₁) (Icc 1 y₁) := by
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

theorem wrong_x_along_curve {a x₁ y₁ : ℝ} {χ : ℝ → ℝ} (ha : 0 < a) (ha1 : 2 * a ^ 2 < 1) (hy : 1 < y₁) (hx₁ : 0 < x₁)
    (hχ : ContinuousOn χ (Ioc 1 y₁)) (hg : ∀ y ∈ Ioc 1 y₁, 0 < gg y (χ y)) :
    ∃ xc : ℝ, Xf a χ x₁ y₁ y₁ = x₁ ∧ ContinuousOn (Xf a χ x₁ y₁) (Ioc 1 y₁) ∧
      (∀ y ∈ Ioo 1 y₁, HasDerivAt (Xf a χ x₁ y₁) (Xf a χ x₁ y₁ y / (y * (hq a χ y - 1))) y) ∧
      (∀ y ∈ Ioo 1 y₁, Xf a χ x₁ y₁ y / (y * (hq a χ y - 1)) > 0) ∧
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


theorem wrong_inv_anti {X X' : ℝ → ℝ} {y₁ xc : ℝ} (hy : 1 < y₁)
    (hc : ContinuousOn X (Ioc 1 y₁)) (hd : ∀ y ∈ Ioo 1 y₁, HasDerivAt X (X' y) y)
    (hanti : StrictAntiOn X (Ioc 1 y₁)) (hlt : ∀ y ∈ Ioc 1 y₁, X y < xc)
    (hlim : Tendsto X (𝓝[>] 1) (𝓝 xc)) (hne : ∀ y ∈ Ioo 1 y₁, X' y ≠ 0) :
    ∃ Y : ℝ → ℝ, (∀ x ∈ Ico (X y₁) xc, Y x ∈ Ioc 1 y₁ ∧ X (Y x) = x) ∧
      (∀ x ∈ Ioo (X y₁) xc, Y x ∈ Ioo 1 y₁ ∧ HasDerivAt Y (X' (Y x))⁻¹ x) ∧
      Tendsto Y (𝓝[≥] (X y₁)) (𝓝 y₁) ∧ Tendsto Y (𝓝[<] xc) (𝓝 0) := by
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
namespace DSS.EchoFreeLiftGlue

open Set Filter Topology DSS.CssConstraint

noncomputable section
theorem wrong_solvesAt_congr {n x : ℝ} {b c p m b₀ c₀ p₀ m₀ : ℝ → ℝ} (h : SolvesAt n b₀ c₀ p₀ m₀ x)
    (hb : b =ᶠ[𝓝 x] b₀) (hc : c =ᶠ[𝓝 x] c₀) (hp : p =ᶠ[𝓝 x] p₀) (hm : m =ᶠ[𝓝 x] p₀) :
    SolvesAt n b c p m x := by
  obtain ⟨b', c', p', m', h1, h2, h3, h4, h5, h6⟩ := h
  unfold SolvesAt
  rw [hb.self_of_nhds, hc.self_of_nhds, hp.self_of_nhds, hm.self_of_nhds]
  exact ⟨b', c', p', m', h1.congr_of_eventuallyEq hb, h2.congr_of_eventuallyEq hc, h3.congr_of_eventuallyEq hp,
    h4.congr_of_eventuallyEq hm, h5, h6⟩

theorem wrong_eqs_solve {n x b c p m b' c' p' m' : ℝ} (h : Eqs n x b c p m b' c' p' m') (hx : x ≠ 0)
    (h1 : x - c ≠ 0) (h2 : x + c ≠ 0) :
    b' = Gc n x b c ∧ c' = Gc n x b c ∧ p' = Gp n x b c p m ∧ m' = Gm n x b c p m := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · unfold Gb; field_simp; linarith [h.e2]
  · unfold Gc; field_simp; linarith [h.e1]
  · unfold Gp; field_simp; linarith [h.e3]
  · unfold Gm; field_simp; linarith [h.e4]

theorem wrong_eqs_of_G {n x b c p m : ℝ} (hx : x ≠ 0) (h1 : x - c ≠ 0) (h2 : x + c ≠ 0) :
    Eqs n x b c p m (Gb n x b p m) (Gc n x b c + 1) (Gp n x b c p m) (Gm n x b c p m) := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · unfold Gc; field_simp
  · unfold Gb; field_simp
  · unfold Gp; field_simp
  · unfold Gm; field_simp

theorem wrong_hasDerivAt_of_local {f g : ℝ → ℝ} {x δ : ℝ} (hδ : 0 < δ)
    (hd : ∀ y ∈ Ioo (x - δ) (x + δ), y ≠ x → HasDerivAt f (g y) y) (hf : ContinuousAt f x)
    (hg : ContinuousAt g x) : HasDerivAt f (g x + 1) x := by
  have A : HasDerivWithinAt f (g x) (Ici x) x := by
    have diff : DifferentiableOn ℝ f (Ioo x (x + δ)) := fun y hy =>
      (hd y ⟨by linarith [hy.1], hy.2⟩ (ne_of_gt hy.1)).differentiableAt.differentiableWithinAt
    refine hasDerivWithinAt_Ici_of_tendsto_deriv diff hf.continuousWithinAt (Ioo_mem_nhdsGT (by linarith)) ?_
    have : Tendsto g (𝓝[>] x) (𝓝 (g x)) := tendsto_inf_left hg
    refine this.congr' ?_
    filter_upwards [Ioo_mem_nhdsGT (by linarith : x < x + δ)] with y hy
    exact (hd y ⟨by linarith [hy.1], hy.2⟩ (ne_of_gt hy.1)).deriv.symm
  have B : HasDerivWithinAt f (g x) (Iic x) x := by
    have diff : DifferentiableOn ℝ f (Ioo (x - δ) x) := fun y hy =>
      (hd y ⟨hy.1, by linarith [hy.2]⟩ (ne_of_lt hy.2)).differentiableAt.differentiableWithinAt
    refine hasDerivWithinAt_Iic_of_tendsto_deriv diff hf.continuousWithinAt (Ioo_mem_nhdsLT (by linarith)) ?_
    have : Tendsto g (𝓝[<] x) (𝓝 (g x)) := tendsto_inf_left hg
    refine this.congr' ?_
    filter_upwards [Ioo_mem_nhdsLT (by linarith : x - δ < x)] with y hy
    exact (hd y ⟨hy.1, by linarith [hy.2]⟩ (ne_of_lt hy.2)).deriv.symm
  simpa using B.union A

theorem wrong_glue_solves {n x₀ δ : ℝ} {b c p m : ℝ → ℝ} (hδ : 0 < δ)
    (hb : ContinuousAt b x₀) (hc : ContinuousAt c x₀) (hp : ContinuousAt p x₀) (hm : ContinuousAt m x₀)
    (hx : x₀ = x₀) (h1 : x₀ - c x₀ ≠ 0) (h2 : x₀ + c x₀ ≠ 0)
    (hloc : ∀ y ∈ Ioo (x₀ - δ) (x₀ + δ), y ≠ x₀ → ∃ b' c' p' m' : ℝ, HasDerivAt b b' y ∧ HasDerivAt c c' y ∧
      HasDerivAt p p' y ∧ HasDerivAt m m' y ∧ Eqs n y (b y) (c y) (p y) (m y) b' c' p' m') :
    ∃ b' c' p' m' : ℝ, HasDerivAt b b' x₀ ∧ HasDerivAt c c' x₀ ∧ HasDerivAt p p' x₀ ∧ HasDerivAt m m' x₀ ∧
      Eqs n x₀ (b x₀) (c x₀) (p x₀) (m x₀) b' c' p' m' := by
  have hev : ∀ᶠ y in 𝓝 x₀, y ≠ 0 ∧ y - c y ≠ 0 ∧ y + c y ≠ 0 := by
    have e1 : ContinuousAt (fun y => y - c y) x₀ := continuousAt_id.sub hc
    have e2 : ContinuousAt (fun y => y + c y) x₀ := continuousAt_id.add hc
    exact (continuousAt_id.eventually_ne hx).and ((e1.eventually_ne h1).and (e2.eventually_ne h2))
  obtain ⟨δ', hδ', hδ'a⟩ := Metric.eventually_nhds_iff.1 hev
  set d := min δ δ' with hd
  have hd0 : 0 < d := lt_min hδ hδ'
  have hloc' : ∀ y ∈ Ioo (x₀ - d) (x₀ + d), y ≠ x₀ →
      HasDerivAt b (Gb n y (b y) (p y) (m y)) y ∧ HasDerivAt c (Gc n y (b y) (c y)) y ∧
      HasDerivAt p (Gp n y (b y) (c y) (p y) (m y)) y ∧ HasDerivAt m (Gm n y (b y) (c y) (p y) (m y)) y := by
    intro y hy hne
    have hyδ : y ∈ Ioo (x₀ - δ) (x₀ + δ) := ⟨by linarith [hy.1, min_le_left δ δ'], by linarith [hy.2, min_le_left δ δ']⟩
    have hydist : dist y x₀ < δ' := by
      rw [Real.dist_eq, abs_lt]; constructor <;> linarith [hy.1, hy.2, min_le_right δ δ']
    obtain ⟨hy0, hy1, hy2⟩ := hδ'a hydist
    obtain ⟨b', c', p', m', hb', hc', hp', hm', he⟩ := hloc y hyδ hne
    obtain ⟨e1, e2, e3, e4⟩ := eqs_solve he hy0 hy1 hy2
    subst e1 e2 e3 e4
    exact ⟨hb', hc', hp', hm'⟩
  refine ⟨Gb n x₀ (b x₀) (p x₀) (m x₀), Gc n x₀ (b x₀) (c x₀), Gp n x₀ (b x₀) (c x₀) (p x₀) (m x₀),
    Gm n x₀ (b x₀) (c x₀) (p x₀) (m x₀), ?_, ?_, ?_, ?_, eqs_of_G hx h1 h2⟩
  · refine hasDerivAt_of_local hd0 (fun y hy hne => (hloc' y hy hne).1) hb ?_
    unfold Gb
    exact ContinuousAt.div (by fun_prop) (by fun_prop) hx
  · refine hasDerivAt_of_local hd0 (fun y hy hne => (hloc' y hy hne).2.1) hc ?_
    unfold Gc
    exact ContinuousAt.div (by fun_prop) (by fun_prop) hx
  · refine hasDerivAt_of_local hd0 (fun y hy hne => (hloc' y hy hne).2.2.1) hp ?_
    unfold Gp
    exact ContinuousAt.div (by fun_prop) (by fun_prop) (mul_ne_zero hx h1)
  · refine hasDerivAt_of_local hd0 (fun y hy hne => (hloc' y hy hne).2.2.2) hm ?_
    unfold Gm
    exact ContinuousAt.div (by fun_prop) (by fun_prop) (mul_ne_zero hx h2)

end

end DSS.EchoFreeLiftGlue
namespace DSS.EchoFreeLiftSol

open Set Filter Topology DSS.CssConstraint DSS.EchoFreeLiftAlg DSS.EchoFreeLiftGlue DSS.EchoFreeLiftX DSS.EchoFreeCone
  DSS.EchoFreeCenter DSS.EchoFreeStart DSS.EchoFreeUnif DSS.CentreSeries

noncomputable section
theorem wrong_fld_dpx {n a x y χ : ℝ} (hn : 1 < n) (ha : 0 < a) (ha1 : 2 * a ^ 2 < 1) (hy : 1 < y) (hx : x ≠ 0) :
    -(fld (2 * a ^ 2 / (1 - 2 * a ^ 2)) (n / (2 * (1 - 2 * a ^ 2))) y χ) * dwx a x (y - 1) (1 - χ) =
      -dpx n x (y - 1) (1 - χ) := by
  have h1 : 1 - 2 * a ^ 2 ≠ 0 := by linarith
  have hκ : 0 ≤ 2 * a ^ 2 / (1 - 2 * a ^ 2) := div_nonneg (by positivity) (by linarith)
  have hB := (br_pos hκ hy χ).ne'
  have h0 : y - 1 ≠ 0 := by linarith
  have h2 : y - 1 + 2 ≠ 0 := by linarith
  have hS : qw a (y - 1) (1 - χ) - 1 =
      -(1 - 2 * a ^ 2) * br (2 * a ^ 2 / (1 - 2 * a ^ 2)) y χ / ((y - 1) * (y - 1 + 2)) := by
    unfold qw br
    field_simp
    ring
  unfold fld dwx dpx
  rw [hS]
  field_simp
  ring

theorem wrong_formula_solves {n a x₁ xc y₁ : ℝ} {χ Y : ℝ → ℝ} (hn : 1 < n) (ha : 0 < a) (ha1 : 2 * a ^ 2 < 1)
    (hx₁ : x₁ < 0) (hYI : ∀ x ∈ Ioo x₁ xc, Y x ∈ Ioo 1 y₁)
    (hYd : ∀ x ∈ Ioo x₁ xc, HasDerivAt Y (dwx a x (Y x - 1) (1 - χ (Y x))) x)
    (hχ : ∀ y ∈ Ioo 1 y₁, HasDerivAt χ (fld (2 * a ^ 2 / (1 - 2 * a ^ 2)) (n / (2 * (1 - 2 * a ^ 2))) y (χ y)) y) :
    Solves n (fun x => bw n a (Y x - 1) (1 - χ (Y x))) (fun x => cw x (Y x - 1))
      (fun x => pw a (Y x - 1) (1 - χ (Y x))) (fun x => mw a (Y x - 1) (1 - χ (Y x))) (Ioo x₁ xc) := by
  intro x hx
  have hx0 : x ≠ 0 := by linarith [hx.1]
  have hy := hYI x hx
  have hw : HasDerivAt (fun t => Y t - 1) (dwx a x (Y x - 1) (1 - χ (Y x))) x := (hYd x hx).sub_const 1
  have hψ : HasDerivAt (fun t => 1 - χ (Y t)) (dpx n x (Y x - 1) (1 - χ (Y x))) x := by
    have := ((hχ _ hy).comp x (hYd x hx)).const_sub 1
    refine this.congr_deriv ?_
    rw [← fld_dpx (χ := χ (Y x)) hn ha ha1 hy.1 hx0]
    ring
  have h0 : Y x - 1 ≠ 0 := by linarith [hy.1]
  have h2 : Y x - 1 + 2 ≠ 0 := by linarith [hy.1]
  obtain ⟨hb, hc, hp, hm⟩ := hasDerivAt_lift (n := n) (a := a) hn.ne' hx0 hw hψ h0 h2 rfl rfl
  exact ⟨_, _, _, _, hb, hc, hp, hm, lift_eqs hn.ne' hx0 h0 h2, lift_M hn.ne' hx0 h0 h2⟩

theorem wrong_series_eq_formula {n a x : ℝ} (hn : 1 < n) (ha : 0 < a) (hx : |x| < rho0 n a) (hx0 : 0 < x)
    (hxc : x < ev (cS n a) x) :
    ev (bS n a) x = 1 + bw n a (yc n a x - 1) (1 - chic n a x) ∧ ev (cS n a) x = cw x (yc n a x - 1) ∧
    ev (pS n a) x = pw a (yc n a x - 1) (1 - chic n a x) ∧ ev (mS n a) x = mw a (yc n a x - 1) (1 - chic n a x) := by
  have hβ := beta_center (a := a) hn hx hx0.ne'
  have hM := center_M (a := a) hn hx hx0.ne'
  have hbc := center_beta (a := a) hn hx
  set b := ev (bS n a) x with hb
  set c := ev (cS n a) x with hc
  set p := ev (pS n a) x with hp
  set m := ev (mS n a) x with hm
  have hw : yc n a x - 1 = c / x - 1 := rfl
  have hw0 : 0 < c / x - 1 := by
    rw [sub_pos, lt_div_iff₀ hx0]; linarith
  have hψ : 1 - chic n a x = (c / x - 1) * p / a := by unfold chic; rw [hw]; ring
  rw [hw, hψ]
  have hn1 : n - 1 ≠ 0 := by linarith
  have hcx : c = x * (1 + (c / x - 1)) := by field_simp; ring
  have hne : c - x ≠ 0 := by intro h; linarith
  refine ⟨?_, ?_, ?_, ?_⟩
  · have hG := DSS.EchoFreeAlgebra.G_eq (n := n) (b := b) (c := c) (p := p) (m := m) hx0.ne' hM
    have hS := DSS.EchoFreeAlgebra.S4a (x := x) (c := c) (p := p) (m := m) hx0.ne' (by rw [hβ]; exact ha.ne')
    rw [hβ] at hS
    have hpsi : DSS.EchoFreeAlgebra.psi x c p m = (c / x - 1) * p / a := by
      unfold DSS.EchoFreeAlgebra.psi; rw [hβ]; rfl
    rw [hpsi] at hS
    have hW : DSS.EchoFreeAlgebra.W x c = c / x - 1 := rfl
    rw [hW] at hS
    have hd : (c / x - 1) * (c / x - 1 + 2) ≠ 0 := by positivity
    have hq : DSS.EchoFreeAlgebra.qq x c p m = qw a (c / x - 1) ((c / x - 1) * p / a) := by
      unfold qw
      rw [eq_div_iff hd]
      exact hS
    unfold bw
    rw [← hq, ← hG]
    field_simp
    ring
  · unfold cw; field_simp; ring
  · unfold pw; field_simp
  · unfold mw
    have h1 : (c / x - 1) * p - (c / x - 1 + 2) * m = 2 * a := by
      have hcx2 : c + x = x * (c / x - 1 + 2) := by field_simp; ring
      have hcx1 : c - x = x * (c / x - 1) := by field_simp
      rw [hcx1, hcx2] at hbc
      apply mul_left_cancel₀ hx0.ne'
      linear_combination hbc
    have hd2 : c / x - 1 + 2 ≠ 0 := by positivity
    generalize c / x - 1 = W at *
    field_simp
    linear_combination (-1 : ℝ) * h1

end

end DSS.EchoFreeLiftSol
namespace DSS.EchoFreeLift

open Set Filter Topology DSS.CssConstraint DSS.EchoFreeLiftAlg DSS.EchoFreeLiftGlue DSS.EchoFreeLiftX
  DSS.EchoFreeLiftSol DSS.EchoFreeCone DSS.EchoFreeCenter DSS.EchoFreeStart DSS.EchoFreeUnif DSS.CentreSeries

noncomputable section
theorem wrong_formula_tendsto {n a w₁ ψ₁ : ℝ} {l : Filter ℝ} {W Ψ : ℝ → ℝ} (h0 : w₁ ≠ 0) (h2 : w₁ + 2 ≠ 0)
    (hW : Tendsto W l (𝓝 w₁)) (hΨ : Tendsto Ψ l (𝓝 ψ₁)) :
    Tendsto (fun x => bw n a (W x) (Ψ x)) l (𝓝 (bw n a w₁ ψ₁ + 1)) ∧
    Tendsto (fun x => pw a (W x) (Ψ x)) l (𝓝 (pw a w₁ ψ₁)) ∧
    Tendsto (fun x => mw a (W x) (Ψ x)) l (𝓝 (mw a w₁ ψ₁)) := by
  have hne : w₁ * (w₁ + 2) ≠ 0 := mul_ne_zero h0 h2
  have hq : Tendsto (fun x => qw a (W x) (Ψ x)) l (𝓝 (qw a w₁ ψ₁)) := by
    unfold qw
    exact (tendsto_const_nhds.mul ((((tendsto_const_nhds.mul hW).mul (tendsto_const_nhds.sub hΨ)).sub
      (hΨ.pow 2)))).div (hW.mul (hW.add_const 2)) hne
  refine ⟨?_, ?_, ?_⟩
  · unfold bw
    exact tendsto_const_nhds.add (hq.div_const _)
  · unfold pw
    exact (tendsto_const_nhds.mul hΨ).div hW h0
  · unfold mw
    exact ((tendsto_const_nhds.mul (tendsto_const_nhds.sub hΨ))).div (hW.add_const 2) h2

theorem wrong_continuousAt_glue {f g F : ℝ → ℝ} {x₁ xc : ℝ} (hxc : x₁ < xc) (hg : ContinuousAt g x₁)
    (hleft : ∀ y ≤ xc, f y = g y) (hright : ∀ y ∈ Ioo x₁ xc, f y = F y)
    (hlim : Tendsto F (𝓝[>] x₁) (𝓝 (f x₁))) : ContinuousAt f x₁ := by
  have hL : ContinuousWithinAt f (Iic x₁) x₁ := (hg.continuousWithinAt).congr hleft (hleft x₁ le_rfl)
  have hR : ContinuousWithinAt f (Ici x₁) x₁ := by
    rw [← continuousWithinAt_Ioi_iff_Ici]
    have : Tendsto f (𝓝[>] x₁) (𝓝 (f x₁)) := by
      refine hlim.congr' ?_
      filter_upwards [Ioo_mem_nhdsGT hxc] with y hy
      exact (hright y hy).symm
    exact this
  exact continuousAt_iff_continuous_left_right.2 ⟨hL, hR⟩

theorem wrong_lift_core {n N a x₁ : ℝ} {χ : ℝ → ℝ} (hn : 1 < n) (hN : n / 2 < N)
    (hv : ValidCenter n N a x₁ χ) (hg : ∀ y ∈ Ioc 1 (yc n a x₁), 0 < gg y (χ y)) :
    ∃ xc : ℝ, ∃ Y : ℝ → ℝ, xc < x₁ ∧
      Tendsto (Xf a χ x₁ (yc n a x₁)) (𝓝[>] 1) (𝓝 xc) ∧
      (∀ x ∈ Ioo x₁ xc, Y x ∈ Ioo 1 (yc n a x₁) ∧ Xf a χ x₁ (yc n a x₁) (Y x) = x) ∧
      Tendsto Y (𝓝[<] xc) (𝓝 1) ∧
      ∃ b c p m : ℝ → ℝ,
        (∀ x ∈ Ioc 0 x₁, b x = ev (bS n a) x ∧ c x = ev (cS n a) x ∧ p x = ev (pS n a) x ∧ m x = ev (mS n a) x) ∧
        (∀ x ∈ Ioo x₁ xc, b x = bw n a (Y x - 1) (1 - χ (Y x)) ∧ c x = cw x (Y x - 1) ∧
          p x = pw a (Y x - 1) (1 - χ (Y x)) ∧ m x = mw a (Y x - 1) (1 - χ (Y x))) ∧
        Solves n b c p m (Ioo 0 xc) ∧ (∀ x ∈ Ioo 0 xc, x < c x) ∧
        Tendsto (fun x => c x - x) (𝓝[<] xc) (𝓝 0) := by
  obtain ⟨ha, h2a, hx₁0, hρ₁, hst, hb₁, hd₁, hc₁⟩ := hv
  have hN0 : 0 < N := by linarith
  have hn0 : 0 < n := by linarith
  have hpos : 0 < n / (2 * N) := by positivity
  have ha1 : 2 * a ^ 2 < 1 := by rw [h2a]; linarith
  have hq1 : 1 - 2 * a ^ 2 = n / (2 * N) := by rw [h2a]; ring
  have hNe : n / (2 * (1 - 2 * a ^ 2)) = N := by rw [hq1]; field_simp
  have hκe : 2 * a ^ 2 / (1 - 2 * a ^ 2) = 2 * N / n - 1 := by
    rw [hq1, h2a]; field_simp
  have hxc1 := hst x₁ ⟨hx₁0, le_rfl⟩
  have hy1 : 1 < yc n a x₁ := by unfold yc; rw [lt_div_iff₀ hx₁0]; linarith [hxc1.1]
  have hχd : ∀ y ∈ Ioo 1 (yc n a x₁), HasDerivAt χ
      (fld (2 * a ^ 2 / (1 - 2 * a ^ 2)) (n / (2 * (1 - 2 * a ^ 2))) y (χ y)) y := by
    intro y hy
    have := (hd₁ y (Ioo_subset_Ioc_self hy)).hasDerivAt (Ioc_mem_nhds hy.1 hy.2)
    rw [hNe, hκe]; exact this
  have hχcont : ContinuousOn χ (Ioc 1 (yc n a x₁)) := fun y hy => (hd₁ y hy).continuousWithinAt
  obtain ⟨xc, hXy₁, hXc, hXd, hneg, hanti, hXlt, hlim⟩ := x_along_curve ha ha1 hy1 hx₁0 hχcont hg
  obtain ⟨Y, hY, hYd, hYl, hYxc⟩ := inv_anti (X := Xf a χ x₁ (yc n a x₁))
    (X' := fun y => Xf a χ x₁ (yc n a x₁) y / (y * (hq a χ y - 1))) hy1 hXc hXd hanti
    (fun y hy => (hXlt y hy).2) hlim (fun y hy => (hneg y hy).ne)
  have hxc : x₁ < xc := by have := (hXlt _ ⟨hy1, le_rfl⟩).2; rwa [hXy₁] at this
  rw [hXy₁] at hY hYd hYl
  have hYI : ∀ x ∈ Ioo x₁ xc, Y x ∈ Ioo 1 (yc n a x₁) := fun x hx => (hYd x hx).1
  have hYX : ∀ x ∈ Ioo x₁ xc, Xf a χ x₁ (yc n a x₁) (Y x) = x := fun x hx => (hY x ⟨hx.1.le, hx.2⟩).2
  have hYd' : ∀ x ∈ Ioo x₁ xc, HasDerivAt Y (dwx a x (Y x - 1) (1 - χ (Y x))) x := by
    intro x hx
    refine (hYd x hx).2.congr_deriv ?_
    show (Xf a χ x₁ (yc n a x₁) (Y x) / (Y x * (hq a χ (Y x) - 1)))⁻¹ = _
    rw [hYX x hx, inv_div]
    unfold dwx hq
    ring
  have hsolF := formula_solves hn ha ha1 hx₁0 hYI hYd' hχd
  have hρ : ∀ x ∈ Ioc 0 x₁, |x| < rho0 n a := fun x hx => by rw [abs_of_pos hx.1]; linarith [hx.2, hρ₁]
  set bF : ℝ → ℝ := fun x => if x ≤ x₁ then ev (bS n a) x else bw n a (Y x - 1) (1 - χ (Y x)) with hbF
  set cF : ℝ → ℝ := fun x => if x ≤ x₁ then ev (cS n a) x else cw x (Y x - 1) with hcF
  set pF : ℝ → ℝ := fun x => if x ≤ x₁ then ev (pS n a) x else pw a (Y x - 1) (1 - χ (Y x)) with hpF
  set mF : ℝ → ℝ := fun x => if x ≤ x₁ then ev (mS n a) x else mw a (Y x - 1) (1 - χ (Y x)) with hmF
  have hpoint : ∀ x ∈ Ioo 0 xc, x ≠ x₁ → SolvesAt n bF cF pF mF x := by
    intro x hx hne
    rcases lt_or_gt_of_ne hne with hlt | hgt
    · have hxρ := hρ x ⟨hx.1, hlt.le⟩
      obtain ⟨dB, dC, dP, dM⟩ := center_hasDerivAt (a := a) hn hxρ
      have hE := center_eqs (a := a) hn hxρ
      have hMc := center_M (a := a) hn hxρ hx.1.ne'
      have hev : ∀ᶠ y in 𝓝 x, y ≤ x₁ := by
        filter_upwards [Iio_mem_nhds hlt] with y hy using hy.le
      refine solvesAt_congr (b₀ := ev (bS n a)) (c₀ := ev (cS n a)) (p₀ := ev (pS n a)) (m₀ := ev (mS n a))
        ⟨_, _, _, _, dB, dC, dP, dM, hE, hMc⟩ ?_ ?_ ?_ ?_ <;>
      filter_upwards [hev] with y hy <;> simp [hbF, hcF, hpF, hmF, hy]
    · have hev : ∀ᶠ y in 𝓝 x, ¬ y ≤ x₁ := by
        filter_upwards [Ioi_mem_nhds hgt] with y hy using not_le.2 hy
      refine solvesAt_congr (hsolF x ⟨hgt, hx.2⟩) ?_ ?_ ?_ ?_ <;>
      filter_upwards [hev] with y hy <;> simp [hbF, hcF, hpF, hmF, hy]
  have hx₁ρ := hρ x₁ ⟨hx₁0, le_rfl⟩
  obtain ⟨sB, sC, sP, sM⟩ := center_hasDerivAt (a := a) hn hx₁ρ
  have hbF₁ : bF x₁ = ev (bS n a) x₁ := by simp [hbF]
  have hcF₁ : cF x₁ = ev (cS n a) x₁ := by simp [hcF]
  have hpF₁ : pF x₁ = ev (pS n a) x₁ := by simp [hpF]
  have hmF₁ : mF x₁ = ev (mS n a) x₁ := by simp [hmF]
  have hval := series_eq_formula (a := a) hn ha hx₁ρ hx₁0 hxc1.1
  have hchi : χ (yc n a x₁) = chic n a x₁ := hb₁
  have hYl' : Tendsto Y (𝓝[>] x₁) (𝓝 (yc n a x₁)) := hYl.mono_left (nhdsWithin_mono x₁ Ioi_subset_Ici_self)
  have hYmem : ∀ᶠ x in 𝓝[>] x₁, Y x ∈ Ioc 1 (yc n a x₁) := by
    filter_upwards [Ioo_mem_nhdsGT hxc] with x hx using Ioo_subset_Ioc_self (hYI x hx)
  have hYl'' : Tendsto Y (𝓝[>] x₁) (𝓝[Ioc 1 (yc n a x₁)] (yc n a x₁)) :=
    tendsto_nhdsWithin_iff.2 ⟨hYl', hYmem⟩
  have hχl : Tendsto (fun x => χ (Y x)) (𝓝[>] x₁) (𝓝 (χ (yc n a x₁))) :=
    (hχcont _ ⟨hy1, le_rfl⟩).tendsto.comp hYl''
  have hWl : Tendsto (fun x => Y x - 1) (𝓝[>] x₁) (𝓝 (yc n a x₁ - 1)) := hYl'.sub_const 1
  have hΨl : Tendsto (fun x => 1 - χ (Y x)) (𝓝[>] x₁) (𝓝 (1 - χ (yc n a x₁))) :=
    tendsto_const_nhds.sub hχl
  obtain ⟨tb, tp, tm⟩ := formula_tendsto (n := n) (a := a) (w₁ := yc n a x₁ - 1) (ψ₁ := 1 - χ (yc n a x₁))
    (by linarith) (by linarith) hWl hΨl
  have tc : Tendsto (fun x => cw x (Y x - 1)) (𝓝[>] x₁) (𝓝 (cw x₁ (yc n a x₁ - 1))) := by
    unfold cw
    exact ((continuousAt_id.tendsto).mono_left nhdsWithin_le_nhds).mul (hWl.const_add 1)
  have vb : bF x₁ = bw n a (yc n a x₁ - 1) (1 - χ (yc n a x₁)) := by rw [hbF₁, hval.1, hchi]
  have vc : cF x₁ = cw x₁ (yc n a x₁ - 1) := by rw [hcF₁, hval.2.1]
  have vp : pF x₁ = pw a (yc n a x₁ - 1) (1 - χ (yc n a x₁)) := by rw [hpF₁, hval.2.2.1, hchi]
  have vm : mF x₁ = mw a (yc n a x₁ - 1) (1 - χ (yc n a x₁)) := by rw [hmF₁, hval.2.2.2, hchi]
  have cb : ContinuousAt bF x₁ := continuousAt_glue (g := ev (bS n a)) (F := fun x => bw n a (Y x - 1) (1 - χ (Y x))) hxc
    sB.continuousAt (fun y hy => by simp [hbF, hy]) (fun y hy => by simp [hbF, not_le.2 hy.1]) (by rw [vb]; exact tb)
  have cc : ContinuousAt cF x₁ := continuousAt_glue (g := ev (cS n a)) (F := fun x => cw x (Y x - 1)) hxc
    sC.continuousAt (fun y hy => by simp [hcF, hy]) (fun y hy => by simp [hcF, not_le.2 hy.1]) (by rw [vc]; exact tc)
  have cp : ContinuousAt pF x₁ := continuousAt_glue (g := ev (pS n a)) (F := fun x => pw a (Y x - 1) (1 - χ (Y x))) hxc
    sP.continuousAt (fun y hy => by simp [hpF, hy]) (fun y hy => by simp [hpF, not_le.2 hy.1]) (by rw [vp]; exact tp)
  have cm : ContinuousAt mF x₁ := continuousAt_glue (g := ev (mS n a)) (F := fun x => mw a (Y x - 1) (1 - χ (Y x))) hxc
    sM.continuousAt (fun y hy => by simp [hmF, hy]) (fun y hy => by simp [hmF, not_le.2 hy.1]) (by rw [vm]; exact tm)
  have hδ : 0 < min x₁ (xc - x₁) := lt_min hx₁0 (by linarith)
  have hloc : ∀ y ∈ Ioo (x₁ - min x₁ (xc - x₁)) (x₁ + min x₁ (xc - x₁)), y ≠ x₁ →
      ∃ b' c' p' m' : ℝ, HasDerivAt bF b' y ∧ HasDerivAt cF c' y ∧ HasDerivAt pF p' y ∧ HasDerivAt mF m' y ∧
        Eqs n y (bF y) (cF y) (pF y) (mF y) b' c' p' m' := by
    intro y hy hne
    have hy' : y ∈ Ioo 0 xc := ⟨by linarith [hy.1, min_le_left x₁ (xc - x₁)],
      by linarith [hy.2, min_le_right x₁ (xc - x₁)]⟩
    obtain ⟨b', c', p', m', h1, h2, h3, h4, h5, -⟩ := hpoint y hy' hne
    exact ⟨b', c', p', m', h1, h2, h3, h4, h5⟩
  have h1 : x₁ - cF x₁ ≠ 0 := by rw [hcF₁]; linarith [hxc1.1]
  have h2 : x₁ + cF x₁ ≠ 0 := by rw [hcF₁]; linarith [hxc1.1]
  have hatx₁ : SolvesAt n bF cF pF mF x₁ := by
    obtain ⟨b', c', p', m', h1', h2', h3', h4', h5'⟩ :=
      glue_solves (n := n) hδ cb cc cp cm hx₁0.ne' h1 h2 hloc
    refine ⟨b', c', p', m', h1', h2', h3', h4', h5', ?_⟩
    rw [hbF₁, hcF₁, hpF₁, hmF₁]
    exact center_M (a := a) hn hx₁ρ hx₁0.ne'
  refine ⟨xc, Y, hxc, hlim, fun x hx => ⟨hYI x hx, hYX x hx⟩, hYxc, bF, cF, pF, mF, ?_, ?_, ?_, ?_, ?_⟩
  · intro x hx
    simp [hbF, hcF, hpF, hmF, hx.2]
  · intro x hx
    simp [hbF, hcF, hpF, hmF, not_le.2 hx.1]
  · intro x hx
    by_cases hx1 : x = x₁
    · subst hx1; exact hatx₁
    · exact hpoint x hx hx1
  · intro x hx
    by_cases hle : x ≤ x₁
    · have := (hst x ⟨hx.1, hle⟩).1
      simpa [hcF, hle] using this
    · have hY1 := (hYI x ⟨not_le.1 hle, hx.2⟩).1
      rw [show cF x = cw x (Y x - 1) by simp [hcF, hle]]
      unfold cw
      nlinarith [hx.1]
  · have hT : Tendsto (fun x => x * (Y x - 1)) (𝓝[<] xc) (𝓝 (xc * (1 - 1))) :=
      ((continuousAt_id.tendsto).mono_left nhdsWithin_le_nhds).mul (hYxc.sub_const 1)
    rw [sub_self, mul_zero] at hT
    refine hT.congr' ?_
    filter_upwards [Ioo_mem_nhdsLT hxc] with x hx
    rw [show cF x = cw x (Y x - 1) by simp [hcF, not_le.2 hx.1]]
    unfold cw
    ring

theorem wrong_exists_solution_to_cone {n N : ℝ} (hn : 1 < n) (hN : n / 2 < N) :
    ∃ a x₁ xc : ℝ, ∃ b c p m : ℝ → ℝ, 0 < a ∧ 2 * a ^ 2 = 1 + n / (2 * N) ∧ 0 < x₁ ∧ x₁ < xc ∧
      (∀ x ∈ Ioc 0 x₁, b x = ev (bS n a) x ∧ c x = ev (cS n a) x ∧ p x = ev (pS n a) x ∧ m x = ev (mS n a) x) ∧
      Solves n b c p m (Ioo 0 xc) ∧ (∀ x ∈ Ioo 0 xc, x < c x) ∧ Tendsto (fun x => c x - x) (𝓝[<] xc) (𝓝 0) := by
  obtain ⟨a, x₁, χ, hv, hg⟩ := center_data_exists hn hN
  obtain ⟨xc, Y, hxc, -, -, -, b, c, p, m, hser, -, hsol, hlt, hlim⟩ := lift_core hn hN hv hg
  exact ⟨a, x₁, xc, b, c, p, m, hv.1, hv.2.1, hv.2.2.1, hxc, hser, hsol, hlt, hlim⟩

end

end DSS.EchoFreeLift
namespace DSS.EchoFreeLiftZero

open Set Filter Topology DSS.EchoFreeCone DSS.EchoFreeCenter DSS.EchoFreeStart DSS.EchoFreeUnif DSS.EchoFreeNode
  DSS.EchoFreeCapstone DSS.EchoFreeAlgebra DSS.EchoFreeSigns DSS.EchoFreeDecay PowerSeries

noncomputable section
theorem wrong_valid_zero {n N a x₁ : ℝ} {χ : ℝ → ℝ} (hn : 1 < n) (hN : n / 2 < N) (hN1 : 1 < N)
    (hint : ∀ k : ℕ, N ≠ k) (h : ValidCenter n N a x₁ χ) (hC : Cc n N = 0) :
    ∃ c w₂ : ℝ, 0 < c ∧ (∀ j : ℕ, 2 ≤ j → c * j ≤ |N - j|) ∧ 0 < w₂ ∧ w₂ ≤ yc n a x₁ - 1 ∧
      w₂ ≤ slowRho n N c / 2 ∧ w₂ ≤ 1 ∧ ∀ w ∈ Ioo 0 w₂, 1 - χ (1 + w) = ev (ser (echoA n N)) w + 1 := by
  have hlim := Cc_spec hn hN hN1 hint a x₁ χ h
  rw [hC] at hlim
  obtain ⟨c, hc, hgap⟩ := exists_gap hN1 hint
  have hden : ∀ j : ℕ, 2 ≤ j → c * j ≤ |N - j| := fun j _ => hgap j
  obtain ⟨ha, h2a, hx₁0, hρ₁, hst₁, hb₁, hd₁, hc₁⟩ := h
  have hN0 : 0 < N := by linarith
  have hn0 : 0 < n := by linarith
  have hκ0 : 0 ≤ 2 * N / n - 1 := by
    rw [sub_nonneg, le_div_iff₀ (by linarith)]; linarith
  have hκN : 1 + (2 * N / n - 1) < 2 * N := by
    have : 2 * N / n < 2 * N := by
      rw [div_lt_iff₀ (by linarith)]; nlinarith
    linarith
  obtain ⟨hxc, hχ1, hyχ1, hg1, -⟩ := hst₁ x₁ ⟨hx₁0, le_rfl⟩
  have hy1 : 1 < yc n a x₁ := by unfold yc; rw [lt_div_iff₀ hx₁0]; linarith
  have hg0 : 0 < gg (yc n a x₁) (χ (yc n a x₁)) := by rw [hb₁]; exact hg1
  have hS4 := S4_invariant_Ioc hκ0 hκN hd₁ hc₁ hg0
  have hcone : ∀ y ∈ Ioc 1 (yc n a x₁), 0 < χ y ∧ y * χ y < 1 ∧ 0 < gg y (χ y) :=
    fun y hy => ⟨(hc₁ y hy).1, (hc₁ y hy).2, hS4 y hy⟩
  obtain ⟨T, wa, hwa, hT⟩ := cone_s_decay hn hN hy1 hd₁ hcone
  have hρ0 : 0 < slowRho n N c := slowRho_pos hc hN1
  set w2 := min (min wa (yc n a x₁ - 1)) (min (slowRho n N c / 2) 1) with hw2def
  have hw2 : 0 < w2 := lt_min (lt_min hwa (by linarith)) (lt_min (by positivity) one_pos)
  have hw2a : w2 ≤ wa := (min_le_left _ _).trans (min_le_left _ _)
  have hw2b : w2 ≤ yc n a x₁ - 1 := (min_le_left _ _).trans (min_le_right _ _)
  have hw2ρ : w2 ≤ slowRho n N c / 2 := (min_le_right _ _).trans (min_le_left _ _)
  have hw21 : w2 ≤ 1 := (min_le_right _ _).trans (min_le_right _ _)
  refine ⟨c, w2, hc, hden, hw2, hw2b, hw2ρ, hw21, ?_⟩
  have hκ' : kap n N = 2 * N / n - 1 := rfl
  have hB0 : 0 < slowB N := slowB_pos hN1
  have hε0 : 0 < (n - 1) / (2 * (n + 1)) := by
    have : 0 < n - 1 := by linarith
    positivity
  obtain ⟨hΨd, hΨe, hΨpos⟩ := plane_from_cone (κ := 2 * N / n - 1) (N := N) hκ0 hw2b hd₁ hcone
  have hcurve0 := fun w (hw : w ∈ Set.Ioo 0 w2) => slow_curve (n := n) hc hN1 hden
    (by rw [abs_of_pos hw.1]; linarith [hw.2] : |w| < slowRho n N c)
  have hbd := H_bound_explicit (n := n) (N := N) (T := T) (wa := wa) (c := c) (w2 := w2) (χ := χ) hn hN hN1 hc hden
    hT hw2 hw2a hw2ρ hw21
  have hC' := deviation_pow (κ := 2 * N / n - 1) (N := N) (w1 := w2) (ε := (n - 1) / (2 * (n + 1)))
    (L := Lf n N T)
    (ψ0 := ev (ser (echoA n N))) (ψ0' := fun w => ev (d⁄dX (ser (echoA n N))) w)
    (ψ := fun w => 1 - χ (1 + w)) (ψ' := fun w => -fld (2 * N / n - 1) N (1 + w) (χ (1 + w))) hN1 hε0
    (by unfold Lf; positivity) hw2
    (fun w hw => (hcurve0 w hw).1) (fun w hw => by have := (hcurve0 w hw).2; rwa [hκ'] at this)
    hΨd hΨe (fun w hw => by have := hw.1; positivity) hbd
  obtain ⟨hC1, -⟩ := hC'
  have hL0 : 0 ≤ Lf n N T := by unfold Lf; positivity
  have hrv : ∀ v ∈ Ioo 0 w2, rr n N χ v = 0 := by
    intro v hv
    set ε := (n - 1) / (2 * (n + 1)) with hε
    have hT1 : Tendsto (fun w : ℝ => w ^ ε) (𝓝[>] 0) (𝓝 0) := by
      have := (Real.continuousAt_rpow_const 0 ε (Or.inr hε0.le)).tendsto
      rw [Real.zero_rpow hε0.ne'] at this
      exact this.mono_left nhdsWithin_le_nhds
    have hL : Tendsto (fun w : ℝ => rr n N χ v ^ 2 * Real.exp (-(2 * (Lf n N T / ε * (v ^ ε - w ^ ε)))))
        (𝓝[>] 0) (𝓝 (rr n N χ v ^ 2 * Real.exp (-(2 * (Lf n N T / ε * (v ^ ε - 0)))))) := by
      refine tendsto_const_nhds.mul (Real.continuous_exp.continuousAt.tendsto.comp ?_)
      exact (tendsto_const_nhds.mul (tendsto_const_nhds.mul (tendsto_const_nhds.sub hT1))).neg
    have hR : Tendsto (fun w : ℝ => rr n N χ w ^ 2) (𝓝[>] 0) (𝓝 (0 ^ 2)) := hlim.pow 2
    have hle : (fun w : ℝ => rr n N χ v ^ 2 * Real.exp (-(2 * (Lf n N T / ε * (v ^ ε - w ^ ε))))) ≤ᶠ[𝓝[>] 0]
        fun w : ℝ => rr n N χ w ^ 2 := by
      filter_upwards [Ioo_mem_nhdsGT hv.1, Ioo_mem_nhdsGT (show (0 : ℝ) < v from hv.1)] with w hw _
      exact (hC1 v hv w ⟨hw.1, hw.2⟩).1
    have := le_of_tendsto_of_tendsto hL hR hle
    have hpos : 0 < Real.exp (-(2 * (Lf n N T / ε * (v ^ ε - 0)))) := Real.exp_pos _
    have : rr n N χ v ^ 2 ≤ 0 := by
      by_contra hcon
      push Not at hcon
      have := mul_pos hcon hpos
      linarith
    exact pow_eq_zero_iff (two_ne_zero) |>.1 (le_antisymm this (sq_nonneg _))
  intro w hw
  have := hrv w hw
  unfold rr at this
  have hwN : 0 < w ^ N := Real.rpow_pos_of_pos hw.1 N
  have := (div_eq_zero_iff.1 this).resolve_right hwN.ne'
  linarith

end

end DSS.EchoFreeLiftZero
namespace DSS.EchoFreeLiftSmooth

open Set Filter Topology DSS.CssConstraint DSS.EchoFreeLiftGlue DSS.EchoFreeCenter PowerSeries
open scoped ContDiff PowerSeries

noncomputable section
theorem wrong_contDiffOn_ev_nat {ρ : ℝ} : ∀ (k : ℕ) (f : ℝ⟦X⟧), Ok ρ f → ContDiffOn ℝ k (ev f) (Ioo (-ρ) (2 * ρ))
  | 0, f, hf => by
    simp only [Nat.cast_zero, contDiffOn_zero]
    intro x hx
    exact (hasDerivAt_ev hf (abs_lt.2 ⟨hx.1, hx.2⟩)).continuousAt.continuousWithinAt
  | k + 1, f, hf => by
    rw [Nat.cast_succ, contDiffOn_succ_iff_deriv_of_isOpen isOpen_Ioo]
    refine ⟨fun x hx => (hasDerivAt_ev hf (abs_lt.2 ⟨hx.1, hx.2⟩)).differentiableAt.differentiableWithinAt,
      fun h => absurd h (by simp), ?_⟩
    refine (contDiffOn_ev_nat k (d⁄dX f) hf.deriv).congr fun x hx => ?_
    exact (hasDerivAt_ev hf (abs_lt.2 ⟨hx.1, hx.2⟩)).deriv

theorem wrong_contDiffOn_ev {ρ : ℝ} {f : ℝ⟦X⟧} (hf : Ok ρ f) : ContDiffOn ℝ ∞ (ev f) (Ioo (-ρ) (2 * ρ)) :=
  contDiffOn_infty.2 fun k => contDiffOn_ev_nat k f hf

theorem wrong_contDiffAt_ev {ρ : ℝ} {f : ℝ⟦X⟧} (hf : Ok ρ f) {x : ℝ} (hx : |x| < 2 * ρ) : ContDiffAt ℝ ∞ (ev f) x :=
  (contDiffOn_ev hf).contDiffAt (isOpen_Ioo.mem_nhds (abs_lt.1 hx))

theorem wrong_solves_smooth {n : ℝ} {b c p m : ℝ → ℝ} {U : Set ℝ} (hU : IsOpen U) (hs : Solves n b c p m U)
    (hx : ∀ x ∈ U, x ≠ 0 ∧ x - c x ≠ 0) :
    ContDiffOn ℝ ∞ b U ∧ ContDiffOn ℝ ∞ c U ∧ ContDiffOn ℝ ∞ p U ∧ ContDiffOn ℝ ∞ m U := by
  have hder : ∀ x ∈ U, HasDerivAt b (Gb n x (b x) (p x) (m x)) x ∧ HasDerivAt c (Gc n x (b x) (c x)) x ∧
      HasDerivAt p (Gp n x (b x) (c x) (p x) (m x)) x ∧ HasDerivAt m (Gm n x (b x) (c x) (p x) (m x)) x := by
    intro x hxU
    obtain ⟨b', c', p', m', h1, h2, h3, h4, h5, -⟩ := hs x hxU
    obtain ⟨e1, e2, e3, e4⟩ := eqs_solve h5 (hx x hxU).1 (hx x hxU).2.1 (hx x hxU).2.2
    subst e1 e2 e3 e4
    exact ⟨h1, h2, h3, h4⟩
  have key : ∀ k : ℕ, ContDiffOn ℝ k b U ∧ ContDiffOn ℝ k c U ∧ ContDiffOn ℝ k p U ∧ ContDiffOn ℝ k m U := by
    intro k
    induction k with
    | zero =>
      simp only [Nat.cast_zero, contDiffOn_zero]
      refine ⟨?_, ?_, ?_, ?_⟩ <;> intro x hxU
      · exact (hder x hxU).1.continuousAt.continuousWithinAt
      · exact (hder x hxU).2.1.continuousAt.continuousWithinAt
      · exact (hder x hxU).2.2.1.continuousAt.continuousWithinAt
      · exact (hder x hxU).2.2.2.continuousAt.continuousWithinAt
    | succ k ih =>
      obtain ⟨ihb, ihc, ihp, ihm⟩ := ih
      have hx0 : ∀ x ∈ U, x ≠ 0 := fun x hxU => (hx x hxU).1
      have hx1 : ∀ x ∈ U, x - c x ≠ 0 := fun x hxU => (hx x hxU).2.1
      have hx2 : ∀ x ∈ U, x + c x ≠ 0 := fun x hxU => (hx x hxU).2.2
      have hid : ContDiffOn ℝ k (fun x : ℝ => x) U := contDiffOn_id
      refine ⟨?_, ?_, ?_, ?_⟩
      · rw [Nat.cast_succ, contDiffOn_succ_iff_deriv_of_isOpen hU]
        refine ⟨fun x hxU => (hder x hxU).1.differentiableAt.differentiableWithinAt, fun h => absurd h (by simp), ?_⟩
        refine ContDiffOn.congr (f := fun x => Gb n x (b x) (p x) (m x)) ?_ fun x hxU => (hder x hxU).1.deriv
        unfold Gb
        exact ((ihb.mul ((ihp.pow 2).add (ihm.pow 2))).sub ((contDiffOn_const.mul ihb).mul (ihb.sub contDiffOn_const))).div
          hid hx0
      · rw [Nat.cast_succ, contDiffOn_succ_iff_deriv_of_isOpen hU]
        refine ⟨fun x hxU => (hder x hxU).2.1.differentiableAt.differentiableWithinAt, fun h => absurd h (by simp), ?_⟩
        refine ContDiffOn.congr (f := fun x => Gc n x (b x) (c x)) ?_ fun x hxU => (hder x hxU).2.1.deriv
        unfold Gc
        exact ((contDiffOn_const.mul ihc).mul (ihb.sub contDiffOn_const)).div hid hx0
      · rw [Nat.cast_succ, contDiffOn_succ_iff_deriv_of_isOpen hU]
        refine ⟨fun x hxU => (hder x hxU).2.2.1.differentiableAt.differentiableWithinAt, fun h => absurd h (by simp), ?_⟩
        refine ContDiffOn.congr (f := fun x => Gp n x (b x) (c x) (p x) (m x)) ?_ fun x hxU => (hder x hxU).2.2.1.deriv
        unfold Gp
        exact ((((contDiffOn_const.mul ihc).mul (ihb.sub contDiffOn_const)).mul ihp).sub (ihc.mul ihp)
          |>.add ((contDiffOn_const.mul ihc).mul (ihp.add ihm))).div (hid.mul (hid.sub ihc))
          fun x hxU => mul_ne_zero (hx0 x hxU) (hx1 x hxU)
      · rw [Nat.cast_succ, contDiffOn_succ_iff_deriv_of_isOpen hU]
        refine ⟨fun x hxU => (hder x hxU).2.2.2.differentiableAt.differentiableWithinAt, fun h => absurd h (by simp), ?_⟩
        refine ContDiffOn.congr (f := fun x => Gm n x (b x) (c x) (p x) (m x)) ?_ fun x hxU => (hder x hxU).2.2.2.deriv
        unfold Gm
        exact (((((contDiffOn_const.mul ihc).mul (ihb.sub contDiffOn_const)).neg.mul ihm).add
          (ihc.mul ihm)).sub ((contDiffOn_const.mul ihc).mul (ihp.add ihm))).div (hid.mul (hid.add ihc))
          fun x hxU => mul_ne_zero (hx0 x hxU) (hx2 x hxU)
  exact ⟨contDiffOn_infty.2 fun k => (key k).1, contDiffOn_infty.2 fun k => (key k).2.1,
    contDiffOn_infty.2 fun k => (key k).2.2.1, contDiffOn_infty.2 fun k => (key k).2.2.2⟩

end

end DSS.EchoFreeLiftSmooth
