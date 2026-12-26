import DSS

/-!
#1329, the lift of the plane curve to x (proof/FORMAL.md rows 97 to 99): 34 mutated statements under the proof scripts of the true
ones in `DSS/EchoFreeLiftCone.lean`, `DSS/EchoFreeLiftFlat.lean`, `DSS/EchoFreeLiftConv.lean`, `DSS/EchoFreeLiftThm.lean`. This file must NOT compile. From `lean/`:

    lake env lean review/MustFail_leanlift_2.lean     -- exit 1, with 44 errors

It shows that those proof scripts do not close a false goal. Each mutation changes only the statement, as the `wrong_*` name says:
`wrong_x` in namespace N breaks `N.x`. Made by copying the true theorems and changing one thing in each statement (a factor, a
hypothesis weakened, a conclusion changed). The count is Lean's. The review is in two files because the proofs are heavy
(`MustFail_leanlift_2.lean`: `DSS/EchoFreeLiftCone.lean`, `EchoFreeLiftFlat.lean`, `EchoFreeLiftConv.lean`, `EchoFreeLiftThm.lean`).
-/

set_option autoImplicit false

namespace DSS.EchoFreeLiftCone

open Set Filter Topology DSS.CssConstraint DSS.EchoFreeLiftAlg DSS.EchoFreeLiftGlue DSS.EchoFreeLiftX DSS.EchoFreeLiftSol
  DSS.EchoFreeLiftSmooth DSS.EchoFreeLiftZero DSS.EchoFreeCone DSS.EchoFreeCenter DSS.EchoFreeStart DSS.EchoFreeUnif
  DSS.EchoFreeNode DSS.EchoFreeAlgebra DSS.EchoFreeSigns DSS.CentreSeries PowerSeries
open scoped ContDiff PowerSeries

noncomputable section
variable {n N c a : ℝ}
theorem wrong_qs_eq {a w s : ℝ} (h0 : w ≠ 0) (h2 : w + 2 ≠ 0) : qs a w s = qw a w (2 * w * s) := by
  unfold qs qw; field_simp

theorem wrong_psi0_eq {n N c w : ℝ} (hc : 0 < c) (hN1 : 1 < N) (hden : ∀ j : ℕ, 2 ≤ j → c * j ≤ |N - j|)
    (hw : |w| < slowRho n N c) : ev (ser (echoA n N)) w = 2 * w * Sf n N w := by
  have := ev_sh (slow_ok (n := n) hc hN1 hden) hw
  rw [this, coeff_ser_eq, echoA_zero, zero_add]
  rfl

theorem wrong_Sf_contDiffOn {n N c : ℝ} (hc : 0 < c) (hN1 : 1 < N) (hden : ∀ j : ℕ, 2 ≤ j → c * j ≤ |N - j|) :
    ContDiffOn ℝ ∞ (Sf n N) (Ioo (-slowRho n N c) (2 * slowRho n N c)) :=
  contDiffOn_ev (ok_sh_of (slow_ok (n := n) hc hN1 hden))

theorem wrong_exists_r0 {n N c a : ℝ} (hc : 0 < c) (hN1 : 1 < N) (hden : ∀ j : ℕ, 2 ≤ j → c * j ≤ |N - j|)
    (ha1 : 2 * a ^ 2 < 1) :
    ∃ r₀ : ℝ, 0 < r₀ ∧ r₀ ≤ slowRho n N c ∧ r₀ ≤ 1 / 2 ∧ ∀ w ∈ Ioo (-r₀) r₀, qs a w (Sf n N w) < 0 := by
  have hρ0 : 0 < slowRho n N c := slowRho_pos hc hN1
  have hS : ContinuousAt (Sf n N) 0 :=
    ((Sf_contDiffOn (n := n) hc hN1 hden).contDiffAt (isOpen_Ioo.mem_nhds (by constructor <;> linarith))).continuousAt
  have hq : ContinuousAt (fun w => qs a w (Sf n N w)) 0 := by
    unfold qs
    exact ContinuousAt.div (by fun_prop) (by fun_prop) (by norm_num)
  have hq0 : qs a 0 (Sf n N 0) = 2 * a ^ 2 := by unfold qs; norm_num
  have hev : ∀ᶠ w in 𝓝 (0 : ℝ), qs a w (Sf n N w) < 1 := hq.eventually_lt continuousAt_const (by rw [hq0]; exact ha1)
  obtain ⟨δ, hδ, hδ'⟩ := Metric.eventually_nhds_iff.1 hev
  refine ⟨min (min δ (slowRho n N c)) (1 / 2), by positivity, ?_, min_le_right _ _, ?_⟩
  · exact (min_le_left _ _).trans (min_le_right _ _)
  · intro w hw
    apply hδ'
    rw [Real.dist_eq, sub_zero, abs_lt]
    constructor <;> linarith [hw.1, hw.2, min_le_left (min δ (slowRho n N c)) (1 / 2), min_le_left δ (slowRho n N c)]

theorem wrong_Q_contDiffOn {r₀ : ℝ} (hc : 0 < c) (hN1 : 1 < N) (hden : ∀ j : ℕ, 2 ≤ j → c * j ≤ |N - j|)
    (hr₀ρ : r₀ ≤ slowRho n N c) (hr₀ : r₀ ≤ 3) :
    ContDiffOn ℝ ∞ (fun w => qs a w (Sf n N w)) (Ioo (-r₀) r₀) := by
  have hS : ContDiffOn ℝ ∞ (Sf n N) (Ioo (-r₀) r₀) :=
    (Sf_contDiffOn (n := n) hc hN1 hden).mono (Ioo_subset_Ioo (by linarith) hr₀ρ)
  unfold qs
  refine ContDiffOn.div ?_ (contDiffOn_id.add contDiffOn_const) ?_
  · exact contDiffOn_const.mul ((contDiffOn_const.mul (contDiffOn_const.sub (contDiffOn_id.mul hS))).sub
      (contDiffOn_id.mul (hS.pow 2)))
  · intro w hw; have := hw.1; linarith

theorem wrong_Gf_contDiffOn {r₀ : ℝ} (hc : 0 < c) (hN1 : 1 < N) (hden : ∀ j : ℕ, 2 ≤ j → c * j ≤ |N - j|)
    (hr₀ρ : r₀ ≤ slowRho n N c) (hr₀ : r₀ ≤ 3) (hq : ∀ w ∈ Ioo (-r₀) r₀, qs a w (Sf n N w) < 1) :
    ContDiffOn ℝ ∞ (Gf a n N) (Ioo (-r₀) r₀) := by
  unfold Gf
  refine contDiffOn_const.div ((contDiffOn_const.add contDiffOn_id).mul
    ((Q_contDiffOn hc hN1 hden hr₀ρ hr₀).sub contDiffOn_const)) ?_
  intro w hw
  have h1 : 0 < 1 + w := by linarith [hw.1]
  have := hq w hw
  exact (mul_neg_of_pos_of_neg h1 (by linarith)).ne

theorem wrong_Gf_neg {r₀ w : ℝ} (hr₀ : r₀ ≤ 1 / 2) (hw : w ∈ Ioo (-r₀) r₀) (hq : qs a w (Sf n N w) < 1) :
    0 < Gf a n N w := by
  have h1 : 0 < 1 + w := by linarith [hw.1]
  unfold Gf
  exact div_neg_of_pos_of_neg one_pos (mul_neg_of_pos_of_neg h1 (by linarith))

theorem wrong_Phi_hasDerivAt {r₀ : ℝ} (hc : 0 < c) (hN1 : 1 < N) (hden : ∀ j : ℕ, 2 ≤ j → c * j ≤ |N - j|)
    (hr₀ρ : r₀ ≤ slowRho n N c) (hr₀ : r₀ ≤ 1 / 2) (hq : ∀ w ∈ Ioo (-r₀) r₀, qs a w (Sf n N w) < 1)
    {w : ℝ} (hw : w ∈ Ioo (-r₀) r₀) : HasDerivAt (Phi a n N) (2 * Gf a n N w) w := by
  have hGc : ContinuousOn (Gf a n N) (Ioo (-r₀) r₀) := (Gf_contDiffOn hc hN1 hden hr₀ρ hr₀ hq).continuousOn
  have hsub : uIcc 0 w ⊆ Ioo (-r₀) r₀ := by
    intro t ht
    rw [mem_uIcc] at ht
    have h0 : (0 : ℝ) ∈ Ioo (-r₀) r₀ := ⟨by linarith [hw.1, hw.2], by linarith [hw.1, hw.2]⟩
    rcases ht with ⟨h1, h2⟩ | ⟨h1, h2⟩ <;> constructor <;> linarith [hw.1, hw.2, h0.1, h0.2]
  have hII : IntervalIntegrable (Gf a n N) MeasureTheory.volume 0 w := (hGc.mono hsub).intervalIntegrable
  have hmeas : StronglyMeasurableAtFilter (Gf a n N) (𝓝 w) := hGc.stronglyMeasurableAtFilter isOpen_Ioo w hw
  have hca : ContinuousAt (Gf a n N) w := hGc.continuousAt (isOpen_Ioo.mem_nhds hw)
  exact intervalIntegral.integral_hasDerivAt_right hII hmeas hca

theorem wrong_Phi_zero : Phi a n N 0 = 1 := by simp [Phi]

theorem wrong_Xt_contDiffOn {r₀ xc : ℝ} (hc : 0 < c) (hN1 : 1 < N) (hden : ∀ j : ℕ, 2 ≤ j → c * j ≤ |N - j|)
    (hr₀ρ : r₀ ≤ slowRho n N c) (hr₀ : r₀ ≤ 1 / 2) (hq : ∀ w ∈ Ioo (-r₀) r₀, qs a w (Sf n N w) < 1) :
    ContDiffOn ℝ ∞ (Xt a n N xc) (Ioo (-r₀) (2 * r₀)) := by
  have hΦ : ContDiffOn ℝ ∞ (Phi a n N) (Ioo (-r₀) r₀) := by
    rw [contDiffOn_infty_iff_deriv_of_isOpen isOpen_Ioo]
    refine ⟨fun w hw => (Phi_hasDerivAt hc hN1 hden hr₀ρ hr₀ hq hw).differentiableAt.differentiableWithinAt, ?_⟩
    exact (Gf_contDiffOn hc hN1 hden hr₀ρ hr₀ hq).congr fun w hw => (Phi_hasDerivAt hc hN1 hden hr₀ρ hr₀ hq hw).deriv
  unfold Xt
  exact contDiffOn_const.mul (Real.contDiff_exp.comp_contDiffOn hΦ)

theorem wrong_Xt_hasDerivAt {r₀ xc : ℝ} (hc : 0 < c) (hN1 : 1 < N) (hden : ∀ j : ℕ, 2 ≤ j → c * j ≤ |N - j|)
    (hr₀ρ : r₀ ≤ slowRho n N c) (hr₀ : r₀ ≤ 1 / 2) (hq : ∀ w ∈ Ioo (-r₀) r₀, qs a w (Sf n N w) < 1)
    {w : ℝ} (hw : w ∈ Ioo (-r₀) r₀) :
    HasDerivAt (Xt a n N xc) (Xt a n N xc w + Gf a n N w) w := by
  have := ((Phi_hasDerivAt hc hN1 hden hr₀ρ hr₀ hq hw).exp).const_mul xc
  refine this.congr_deriv ?_
  unfold Xt; ring

theorem wrong_Xt_zero {xc : ℝ} : Xt a n N xc 0 = 2 * xc := by simp [Xt, Phi_zero]

theorem wrong_Xt_pos {xc : ℝ} (hxc : 0 < xc) (w : ℝ) : 0 < Xt a n N xc w - 1 := by unfold Xt; positivity

theorem wrong_Xt_strictAnti {r₀ xc : ℝ} (hc : 0 < c) (hN1 : 1 < N) (hden : ∀ j : ℕ, 2 ≤ j → c * j ≤ |N - j|)
    (hr₀ρ : r₀ ≤ slowRho n N c) (hr₀ : r₀ ≤ 1 / 2) (hq : ∀ w ∈ Ioo (-r₀) r₀, qs a w (Sf n N w) < 1)
    (hxc : 0 < xc) : StrictMonoOn (Xt a n N xc) (Ioo (-r₀) r₀) := by
  refine strictAntiOn_of_deriv_neg (convex_Ioo _ _) ?_ ?_
  · exact (Xt_contDiffOn hc hN1 hden hr₀ρ hr₀ hq).continuousOn
  · intro w hw
    rw [interior_Ioo] at hw
    rw [(Xt_hasDerivAt hc hN1 hden hr₀ρ hr₀ hq hw).deriv]
    exact mul_neg_of_pos_of_neg (Xt_pos hxc w) (Gf_neg hr₀ hw (hq w hw))

theorem wrong_X_eq_Xt {r₀ xc w₃ y₁ : ℝ} {χ X : ℝ → ℝ} (hc : 0 < c) (hN1 : 1 < N)
    (hden : ∀ j : ℕ, 2 ≤ j → c * j ≤ |N - j|) (hr₀ρ : r₀ ≤ slowRho n N c) (hr₀ : r₀ ≤ 1 / 2)
    (hqlt : ∀ w ∈ Ioo (-r₀) r₀, qs a w (Sf n N w) < 1) (hxc : 0 < xc)
    (hXd : ∀ y ∈ Ioo 1 y₁, HasDerivAt X (X y / (y * (hq a χ y - 1))) y)
    (hXpos : ∀ y ∈ Ioo 1 y₁, 0 < X y) (hlim : Tendsto X (𝓝[>] 1) (𝓝 xc))
    (hw₃ : 0 < w₃) (hw₃r : w₃ ≤ r₀) (hw₃y : w₃ ≤ y₁ - 1)
    (hqeq : ∀ w ∈ Ioo 0 w₃, hq a χ (1 + w) = qs a w (Sf n N w)) :
    ∀ w ∈ Ioo 0 w₃, X (1 + w) = 2 * Xt a n N xc w := by
  have hmem : ∀ w ∈ Ioo 0 w₃, (1 + w) ∈ Ioo 1 y₁ := fun w hw => ⟨by linarith [hw.1], by linarith [hw.2]⟩
  have hmemr : ∀ w ∈ Ioo 0 w₃, w ∈ Ioo (-r₀) r₀ := fun w hw => ⟨by linarith [hw.1], by linarith [hw.2]⟩
  have hf : ∀ w ∈ Ioo 0 w₃, HasDerivAt (fun w => Real.log (X (1 + w))) (Gf a n N w) w := by
    intro w hw
    have h1 := (hXd (1 + w) (hmem w hw)).comp w ((hasDerivAt_id w).const_add 1)
    have h2 := h1.log (hXpos _ (hmem w hw)).ne'
    refine h2.congr_deriv ?_
    have hpos := hXpos _ (hmem w hw)
    have hqw := hqlt w (hmemr w hw)
    simp only [Function.comp_apply]
    rw [hqeq w hw]
    unfold Gf
    have h1w : 0 < 1 + w := by linarith [hw.1]
    have : qs a w (Sf n N w) - 1 ≠ 0 := by linarith
    field_simp
  have hg : ∀ w ∈ Ioo 0 w₃, HasDerivAt (Phi a n N) (Gf a n N w) w := fun w hw =>
    Phi_hasDerivAt hc hN1 hden hr₀ρ hr₀ hqlt (hmemr w hw)
  obtain ⟨K, hK⟩ := isOpen_Ioo.exists_eq_add_of_deriv_eq (𝕜 := ℝ) (s := Ioo 0 w₃) (f := fun w => Real.log (X (1 + w)))
    (g := Phi a n N) isPreconnected_Ioo (fun w hw => (hf w hw).differentiableAt.differentiableWithinAt)
    (fun w hw => (hg w hw).differentiableAt.differentiableWithinAt)
    (fun w hw => by rw [(hf w hw).deriv, (hg w hw).deriv])
  have hts : Tendsto (fun w : ℝ => 1 + w) (𝓝[>] 0) (𝓝[>] 1) := by
    refine tendsto_nhdsWithin_iff.2 ⟨?_, ?_⟩
    · have : Tendsto (fun w : ℝ => 1 + w) (𝓝 0) (𝓝 (1 + 0)) := tendsto_const_nhds.add tendsto_id
      rw [add_zero] at this
      exact this.mono_left nhdsWithin_le_nhds
    · filter_upwards [self_mem_nhdsWithin] with w hw
      have : (0 : ℝ) < w := hw
      show (1 : ℝ) < 1 + w
      linarith
  have hlog : Tendsto (fun w => Real.log (X (1 + w))) (𝓝[>] 0) (𝓝 (Real.log xc)) :=
    ((Real.continuousAt_log hxc.ne').tendsto).comp (hlim.comp hts)
  have h0 : (0 : ℝ) ∈ Ioo (-r₀) r₀ := ⟨by linarith, by linarith⟩
  have hPhi : Tendsto (fun w => Phi a n N w + K) (𝓝[>] 0) (𝓝 (0 + K)) := by
    have := (Phi_hasDerivAt hc hN1 hden hr₀ρ hr₀ hqlt h0).continuousAt.tendsto
    rw [Phi_zero] at this
    exact (this.mono_left nhdsWithin_le_nhds).add_const K
  have hev : (fun w => Real.log (X (1 + w))) =ᶠ[𝓝[>] 0] fun w => Phi a n N w + K := by
    filter_upwards [Ioo_mem_nhdsGT hw₃] with w hw using hK hw
  have hKeq : Real.log xc = 0 + K := tendsto_nhds_unique (hlog.congr' hev) hPhi
  intro w hw
  have h1 : Real.log (X (1 + w)) = Phi a n N w + K := hK hw
  have hXp := hXpos _ (hmem w hw)
  calc X (1 + w) = Real.exp (Real.log (X (1 + w))) := (Real.exp_log hXp).symm
    _ = Real.exp (Phi a n N w + K) := by rw [h1]
    _ = Xt a n N xc w := by
      unfold Xt
      rw [Real.exp_add, mul_comm, show K = Real.log xc by linarith, Real.exp_log hxc]

theorem wrong_inverse_near {r₀ xc r₂ : ℝ} (hc : 0 < c) (hN1 : 1 < N) (hden : ∀ j : ℕ, 2 ≤ j → c * j ≤ |N - j|)
    (hr₀ρ : r₀ ≤ slowRho n N c) (hr₀ : r₀ ≤ 1 / 2) (hqlt : ∀ w ∈ Ioo (-r₀) r₀, qs a w (Sf n N w) < 1)
    (hxc : 0 < xc) (hr₂ : 0 < r₂) (hr₂r : r₂ ≤ r₀) :
    ∃ δ : ℝ, 0 < δ ∧ ∃ Wt : ℝ → ℝ, Wt xc = 0 ∧ ∀ x ∈ Ioo (xc - δ) (xc + δ),
      |Wt x| < r₂ / 2 ∧ Xt a n N xc (Wt x) = x ∧ ContDiffAt ℝ ∞ Wt x ∧
      HasDerivAt Wt (Xt a n N xc (Wt x) * Gf a n N (Wt x))⁻¹ x := by
  have h0 : (0 : ℝ) ∈ Ioo (-r₀) r₀ := ⟨by linarith, by linarith⟩
  have hcd : ContDiffAt ℝ ∞ (Xt a n N xc) 0 :=
    (Xt_contDiffOn hc hN1 hden hr₀ρ hr₀ hqlt).contDiffAt (isOpen_Ioo.mem_nhds h0)
  have hd0 := Xt_hasDerivAt (a := a) (xc := xc) hc hN1 hden hr₀ρ hr₀ hqlt h0
  have hne0 : Xt a n N xc 0 * Gf a n N 0 ≠ 0 :=
    mul_ne_zero (Xt_pos hxc 0).ne' (Gf_neg hr₀ h0 (hqlt 0 h0)).ne
  have hs : HasStrictDerivAt (Xt a n N xc) (Xt a n N xc 0 * Gf a n N 0) 0 :=
    hcd.hasStrictDerivAt' hd0 (by simp)
  set hsf := hs.hasStrictFDerivAt_equiv hne0 with hsfdef
  set e := hsf.toOpenPartialHomeomorph (Xt a n N xc) with hedef
  have hecoe : (e : ℝ → ℝ) = Xt a n N xc := rfl
  have hsrc : (0 : ℝ) ∈ e.source := hsf.mem_toOpenPartialHomeomorph_source
  have htgt : Xt a n N xc 0 ∈ e.target := hsf.image_mem_toOpenPartialHomeomorph_target
  rw [Xt_zero] at htgt
  have hsym0 : e.symm xc = 0 := by
    have := e.left_inv hsrc
    rwa [hecoe, Xt_zero] at this
  have hcont : ContinuousAt e.symm xc := e.continuousOn_symm.continuousAt (e.open_target.mem_nhds htgt)
  have hA : ∀ᶠ x in 𝓝 xc, x ∈ e.target := e.open_target.mem_nhds htgt
  have hB : ∀ᶠ x in 𝓝 xc, |e.symm x| < r₂ :=
    (continuous_abs.continuousAt.comp hcont).eventually_lt continuousAt_const (by simp [hsym0, hr₂])
  obtain ⟨δ, hδ, hδ'⟩ := Metric.eventually_nhds_iff.1 (hA.and hB)
  refine ⟨δ, hδ, e.symm, hsym0, fun x hx => ?_⟩
  have hxd : dist x xc < δ := by rw [Real.dist_eq, abs_lt]; constructor <;> linarith [hx.1, hx.2]
  obtain ⟨hxt, hxr⟩ := hδ' hxd
  have hw : e.symm x ∈ Ioo (-r₀) r₀ := by
    have := abs_lt.1 hxr; constructor <;> linarith [this.1, this.2]
  have hderiv := Xt_hasDerivAt (a := a) (xc := xc) hc hN1 hden hr₀ρ hr₀ hqlt hw
  have hne : Xt a n N xc (e.symm x) * Gf a n N (e.symm x) ≠ 0 :=
    mul_ne_zero (Xt_pos hxc _).ne' (Gf_neg hr₀ hw (hqlt _ hw)).ne
  refine ⟨hxr, e.right_inv hxt, ?_, e.hasDerivAt_symm hxt hne hderiv⟩
  have hcdw : ContDiffAt ℝ ∞ (Xt a n N xc) (e.symm x) :=
    (Xt_contDiffOn hc hN1 hden hr₀ρ hr₀ hqlt).contDiffAt (isOpen_Ioo.mem_nhds hw)
  exact e.contDiffAt_symm_deriv hne hxt hderiv hcdw

theorem wrong_psi0_dpx {n a x w ψ ψ' : ℝ} (ha1 : 2 * a ^ 2 < 1) (hx : x ≠ 0) (h0 : w ≠ 0) (h2 : w + 2 ≠ 0)
    (hrel : (w * (w + 2) + (2 * a ^ 2 / (1 - 2 * a ^ 2)) * (w + ψ) ^ 2) * ψ' =
      2 * (n / (2 * (1 - 2 * a ^ 2))) * ((1 + w) * ψ - w)) :
    ψ' * dwx a x w ψ = 2 * dpx n x w ψ := by
  have h1 : 1 - 2 * a ^ 2 ≠ 0 := by linarith
  have hS : (qw a w ψ - 1) * (w * (w + 2)) =
      -(1 - 2 * a ^ 2) * (w * (w + 2) + (2 * a ^ 2 / (1 - 2 * a ^ 2)) * (w + ψ) ^ 2) := by
    unfold qw; field_simp; ring
  have hrel' : (1 - 2 * a ^ 2) * ((w * (w + 2) + (2 * a ^ 2 / (1 - 2 * a ^ 2)) * (w + ψ) ^ 2) * ψ') =
      n * ((1 + w) * ψ - w) := by
    rw [hrel]; field_simp
  unfold dwx dpx
  generalize qw a w ψ = q at hS ⊢
  generalize w * (w + 2) + (2 * a ^ 2 / (1 - 2 * a ^ 2)) * (w + ψ) ^ 2 = D at hS hrel'
  have hww : w * (w + 2) ≠ 0 := mul_ne_zero h0 h2
  field_simp
  linear_combination ((1 + w) * ψ') * hS - (1 + w) * hrel'

theorem wrong_solvesAt_limit {n x₀ : ℝ} {b c p m : ℝ → ℝ} (hx0 : x₀ = x₀) (hb : ContDiffAt ℝ ∞ b x₀) (hc : ContDiffAt ℝ ∞ c x₀)
    (hp : ContDiffAt ℝ ∞ p x₀) (hm : ContDiffAt ℝ ∞ m x₀) (hs : ∀ᶠ x in 𝓝[≠] x₀, SolvesAt n b c p m x) :
    SolvesAt n b c p m x₀ := by
  have key : ∀ F G : ℝ → ℝ, ContinuousAt F x₀ → ContinuousAt G x₀ → (∀ᶠ x in 𝓝[≠] x₀, F x = G x) →
      F x₀ = G x₀ := fun F G hF hG h =>
    tendsto_nhds_unique_of_eventuallyEq (hF.tendsto.mono_left nhdsWithin_le_nhds)
      (hG.tendsto.mono_left nhdsWithin_le_nhds) h
  have hd : ∀ f : ℝ → ℝ, ContDiffAt ℝ ∞ f x₀ → HasDerivAt f (deriv f x₀) x₀ ∧ ContinuousAt (deriv f) x₀ :=
    fun f hf => ⟨(hf.differentiableAt (by simp)).hasDerivAt,
      (hf.derivWithin (m := 0) (by simp)).continuousAt⟩
  obtain ⟨db, cb⟩ := hd b hb
  obtain ⟨dc, cc⟩ := hd c hc
  obtain ⟨dp, cp⟩ := hd p hp
  obtain ⟨dm, cm⟩ := hd m hm
  have hbc := hb.continuousAt
  have hcc := hc.continuousAt
  have hpc := hp.continuousAt
  have hmc := hm.continuousAt
  have hcx : ContinuousAt (fun x : ℝ => x) x₀ := continuousAt_id
  refine ⟨deriv b x₀, deriv c x₀, deriv p x₀, deriv m x₀, db, dc, dp, dm, ⟨?_, ?_, ?_, ?_⟩, ?_⟩
  · exact key (fun x => x * deriv c x) (fun x => (n - 1) * c x * (b x - 1)) (by fun_prop) (by fun_prop) (by
      filter_upwards [hs] with x hx
      obtain ⟨b', c', p', m', h1, h2, h3, h4, h5, -⟩ := hx
      rw [h2.deriv]; exact h5.e1)
  · exact key (fun x => x * deriv b x) (fun x => b x * (p x ^ 2 + m x ^ 2) - (n - 1) * b x * (b x - 1))
      (by fun_prop) (by fun_prop) (by
      filter_upwards [hs] with x hx
      obtain ⟨b', c', p', m', h1, h2, h3, h4, h5, -⟩ := hx
      rw [h1.deriv]; exact h5.e2)
  · exact key (fun x => x * (x - c x) * deriv p x)
      (fun x => (n - 1) * c x * (b x - 1) * p x - c x * p x + n / 2 * c x * (p x + m x))
      (by fun_prop) (by fun_prop) (by
      filter_upwards [hs] with x hx
      obtain ⟨b', c', p', m', h1, h2, h3, h4, h5, -⟩ := hx
      rw [h3.deriv]; exact h5.e3)
  · exact key (fun x => x * (x + c x) * deriv m x)
      (fun x => -((n - 1) * c x * (b x - 1)) * m x + c x * m x - n / 2 * c x * (p x + m x))
      (by fun_prop) (by fun_prop) (by
      filter_upwards [hs] with x hx
      obtain ⟨b', c', p', m', h1, h2, h3, h4, h5, -⟩ := hx
      rw [h4.deriv]; exact h5.e4)
  · exact key (fun x => Mc n x (b x) (c x) (p x) (m x)) (fun _ => 0) (by unfold Mc; fun_prop (disch := exact hx0)) continuousAt_const (by
      filter_upwards [hs] with x hx
      obtain ⟨b', c', p', m', h1, h2, h3, h4, h5, h6⟩ := hx
      exact h6)

theorem wrong_kN_rel {n N a : ℝ} (hn : 0 < n) (hN0 : 0 < N) (h2a : 2 * a ^ 2 = 1 - n / (2 * N)) :
    1 - 2 * a ^ 2 = n / (2 * N) ∧ n / (2 * (1 - 2 * a ^ 2)) = N ∧
      2 * a ^ 2 / (1 - 2 * a ^ 2) = 2 * N / n := by
  have hq1 : 1 - 2 * a ^ 2 = n / (2 * N) := by rw [h2a]; ring
  refine ⟨hq1, ?_, ?_⟩
  · rw [hq1]; field_simp
  · rw [hq1, h2a]; field_simp

theorem wrong_fields_eq {n a w s : ℝ} (h0 : w ≠ 0) (h2 : w + 2 ≠ 0) :
    bw n a w (w * s) = 1 + qs a w s / (n - 1) ∧ pw a w (w * s) = 2 * a * s ∧
      mw a w (w * s) = -a * (2 - w * s) / (w + 2) := by
  refine ⟨?_, ?_, rfl⟩
  · unfold bw; rw [qs_eq h0 h2]
  · unfold pw; field_simp

theorem wrong_tilde_contDiffAt {r₀ x : ℝ} {Wt : ℝ → ℝ} {c : ℝ} (hc : 0 < c) (hN1 : 1 < N)
    (hden : ∀ j : ℕ, 2 ≤ j → c * j ≤ |N - j|) (hr₀ρ : r₀ ≤ slowRho n N c) (hr₀ : r₀ ≤ 1 / 2)
    (hW : ContDiffAt ℝ ∞ Wt x) (hx : |Wt x| < 3) :
    ContDiffAt ℝ ∞ (bt n N a Wt) x ∧ ContDiffAt ℝ ∞ (ct Wt) x ∧ ContDiffAt ℝ ∞ (pt n N a Wt) x ∧
      ContDiffAt ℝ ∞ (mt n N a Wt) x := by
  have hS : ContDiffAt ℝ ∞ (Sf n N) (Wt x) :=
    (Sf_contDiffOn (n := n) hc hN1 hden).contDiffAt (isOpen_Ioo.mem_nhds (by
      have := abs_lt.1 hx; constructor <;> linarith [this.1, this.2]))
  have hSW : ContDiffAt ℝ ∞ (fun t => Sf n N (Wt t)) x := hS.comp x hW
  have hw2 : Wt x + 2 ≠ 0 := by have := abs_lt.1 hx; intro h; linarith [this.1, this.2]
  refine ⟨?_, ?_, ?_, ?_⟩
  · unfold bt qs
    exact contDiffAt_const.add (((contDiffAt_const.mul ((contDiffAt_const.mul (contDiffAt_const.sub (hW.mul hSW))).sub
      (hW.mul (hSW.pow 2)))).div (hW.add contDiffAt_const) hw2).div_const _)
  · unfold ct; exact contDiffAt_id.mul (contDiffAt_const.add hW)
  · unfold pt; exact contDiffAt_const.mul hSW
  · unfold mt
    exact (contDiffAt_const.mul (contDiffAt_const.sub (hW.mul hSW))).div (hW.add contDiffAt_const) hw2

theorem wrong_tilde_solvesAt_ne {r₀ x xc c : ℝ} {Wt : ℝ → ℝ} (hn : 1 < n) (hN1 : 1 < N) (hc : 0 < c)
    (hden : ∀ j : ℕ, 2 ≤ j → c * j ≤ |N - j|) (ha1 : 2 * a ^ 2 < 1) (h2a : 2 * a ^ 2 = 1 - n / (2 * N))
    (hr₀ρ : r₀ ≤ slowRho n N c) (hr₀ : r₀ ≤ 1 / 2) (hx : x ≠ 0)
    (hW : ContDiffAt ℝ ∞ Wt x) (hWd : HasDerivAt Wt (Xt a n N xc (Wt x) * Gf a n N (Wt x))⁻¹ x)
    (hXt : Xt a n N xc (Wt x) = x) (hr : |Wt x| < r₀) (hw0 : Wt x = Wt x) :
    SolvesAt n (bt n N a Wt) (ct Wt) (pt n N a Wt) (mt n N a Wt) x := by
  have hn0 : 0 < n := by linarith
  have hN0 : 0 < N := by linarith
  obtain ⟨hq1, hNe, hκe⟩ := kN_rel hn0 hN0 h2a
  have hrabs := abs_lt.1 hr
  have hw2 : Wt x + 2 ≠ 0 := by intro h; linarith [hrabs.1, hrabs.2]
  have hρ : |Wt x| < slowRho n N c := lt_of_lt_of_le hr hr₀ρ
  obtain ⟨hψ0, hrel⟩ := slow_curve (n := n) hc hN1 hden hρ
  have hψeq : ev (ser (echoA n N)) (Wt x) = Wt x * Sf n N (Wt x) := psi0_eq hc hN1 hden hρ
  set w := Wt x with hwdef
  rw [hXt] at hWd
  have hG : (x * Gf a n N w)⁻¹ = dwx a x w (ev (ser (echoA n N)) w) := by
    unfold Gf dwx
    rw [hψeq, ← qs_eq hw0 hw2, one_div, ← div_eq_mul_inv, inv_div]
  have hψ : HasDerivAt (fun t => ev (ser (echoA n N)) (Wt t))
      (ev (d⁄dX (ser (echoA n N))) w * (x * Gf a n N w)⁻¹) x := hψ0.comp x hWd
  have hrel2 : (w * (w + 2) + (2 * a ^ 2 / (1 - 2 * a ^ 2)) * (w + ev (ser (echoA n N)) w) ^ 2) *
      ev (d⁄dX (ser (echoA n N))) w = 2 * (n / (2 * (1 - 2 * a ^ 2))) * ((1 + w) * ev (ser (echoA n N)) w - w) := by
    rw [hκe, hNe]; exact hrel
  have eψ : ev (d⁄dX (ser (echoA n N))) w * (x * Gf a n N w)⁻¹ = dpx n x w (ev (ser (echoA n N)) w) := by
    rw [hG]
    exact psi0_dpx ha1 hx hw0 hw2 hrel2
  obtain ⟨hb, hcc, hp, hm⟩ := hasDerivAt_lift (n := n) (a := a) hn.ne' hx hWd hψ hw0 hw2 hG eψ
  have hS0 : SolvesAt n (fun t => bw n a (Wt t) (ev (ser (echoA n N)) (Wt t))) (fun t => cw t (Wt t))
      (fun t => pw a (Wt t) (ev (ser (echoA n N)) (Wt t))) (fun t => mw a (Wt t) (ev (ser (echoA n N)) (Wt t))) x :=
    ⟨_, _, _, _, hb, hcc, hp, hm, lift_eqs hn.ne' hx hw0 hw2, lift_M hn.ne' hx hw0 hw2⟩
  have hev : ∀ᶠ t in 𝓝 x, |Wt t| < r₀ ∧ Wt t ≠ 0 :=
    ((continuous_abs.continuousAt.comp hW.continuousAt).eventually_lt continuousAt_const hr).and
      (hW.continuousAt.eventually_ne hw0)
  have hfe : ∀ t, |Wt t| < r₀ → Wt t ≠ 0 → ev (ser (echoA n N)) (Wt t) = Wt t * Sf n N (Wt t) := fun t ht _ =>
    psi0_eq hc hN1 hden (lt_of_lt_of_le ht hr₀ρ)
  have hw2t : ∀ t, |Wt t| < r₀ → Wt t + 2 ≠ 0 := fun t ht h => by
    have := abs_lt.1 ht; linarith [this.1, this.2]
  refine solvesAt_congr hS0 ?_ ?_ ?_ ?_
  · filter_upwards [hev] with t ht
    rw [hfe t ht.1 ht.2]
    exact ((fields_eq (n := n) (a := a) (s := Sf n N (Wt t)) ht.2 (hw2t t ht.1)).1).symm
  · exact Filter.Eventually.of_forall fun t => rfl
  · filter_upwards [hev] with t ht
    rw [hfe t ht.1 ht.2]
    exact ((fields_eq (n := n) (a := a) (s := Sf n N (Wt t)) ht.2 (hw2t t ht.1)).2.1).symm
  · filter_upwards [hev] with t ht
    rw [hfe t ht.1 ht.2]
    exact ((fields_eq (n := n) (a := a) (s := Sf n N (Wt t)) ht.2 (hw2t t ht.1)).2.2).symm

open DSS.EchoFreeLift in
theorem wrong_solution_smooth_at_cone {n N : ℝ} (hn : 1 < n) (hN : n / 2 < N) (hN1 : 1 < N) (hint : ∀ k : ℕ, N ≠ k)
    (hC : Cc n N = 0) :
    ∃ a x₁ xc d : ℝ, ∃ b c p m : ℝ → ℝ, 0 < a ∧ 2 * a ^ 2 = 1 - n / (2 * N) ∧ 0 < x₁ ∧ x₁ < xc ∧ 0 < d ∧
      (∀ x ∈ Ioc 0 x₁, b x = ev (bS n a) x ∧ c x = ev (cS n a) x ∧ p x = ev (pS n a) x ∧ m x = ev (mS n a) x) ∧
      Solves n b c p m (Ioo 0 (xc + d)) ∧
      ContDiffOn ℝ ∞ b (Ioo 0 (xc + d)) ∧ ContDiffOn ℝ ∞ c (Ioo 0 (xc + d)) ∧ ContDiffOn ℝ ∞ p (Ioo 0 (xc + d)) ∧
      ContDiffOn ℝ ∞ m (Ioo 0 (xc + d)) ∧
      c xc = 2 * xc ∧ (∀ x ∈ Ioo 0 xc, x < c x) ∧ (∀ x ∈ Ioo xc (xc + d), c x < x) := by
  have hn0 : 0 < n := by linarith
  have hN0 : 0 < N := by linarith
  obtain ⟨a, x₁, χ, hv, hg⟩ := center_data_exists hn hN
  obtain ⟨xc, Y, hxc, hlimX, hY, hYxc, b, c, p, m, hser, hform, hsol, hlt, hlimc⟩ := lift_core hn hN hv hg
  obtain ⟨cg, w₂, hcg, hden, hw₂, hw₂y, hw₂ρ, hw₂1, hψ⟩ := valid_zero hn hN hN1 hint hv hC
  obtain ⟨ha, h2a, hx₁0, hρ₁, hst, hb₁, hd₁, hc₁⟩ := hv
  obtain ⟨hq1, hNe, hκe⟩ := kN_rel hn0 hN0 h2a
  have hpos : 0 < n / (2 * N) := by positivity
  have ha1 : 2 * a ^ 2 < 1 := by rw [h2a]; linarith
  obtain ⟨r₀, hr₀0, hr₀ρ, hr₀2, hr₀q⟩ := exists_r0 (n := n) (a := a) hcg hN1 hden ha1
  have hxcx1 := hst x₁ ⟨hx₁0, le_rfl⟩
  have hy1 : 1 < yc n a x₁ := by unfold yc; rw [lt_div_iff₀ hx₁0]; linarith [hxcx1.1]
  have hχcont : ContinuousOn χ (Ioc 1 (yc n a x₁)) := fun y hy => (hd₁ y hy).continuousWithinAt
  obtain ⟨xc', hXy₁, hXc, hXd, hneg, hanti, hXlt, hlim'⟩ := x_along_curve ha ha1 hy1 hx₁0 hχcont hg
  obtain rfl : xc' = xc := tendsto_nhds_unique hlim' hlimX
  have hxcpos : 0 < xc' := by linarith
  set y₁ := yc n a x₁ with hy₁
  set w₃ := min (min r₀ w₂) (y₁ - 1) with hw₃
  have hw₃0 : 0 < w₃ := lt_min (lt_min hr₀0 hw₂) (by linarith)
  have hw₃r : w₃ ≤ r₀ := (min_le_left _ _).trans (min_le_left _ _)
  have hw₃2 : w₃ ≤ w₂ := (min_le_left _ _).trans (min_le_right _ _)
  have hw₃y : w₃ ≤ y₁ - 1 := min_le_right _ _
  have hqeq : ∀ w ∈ Ioo 0 w₃, hq a χ (1 + w) = qs a w (Sf n N w) := by
    intro w hw
    have hwρ : |w| < slowRho n N cg := by rw [abs_of_pos hw.1]; linarith [hw.2, hw₃r]
    unfold hq
    rw [show 1 + w - 1 = w by ring, hψ w ⟨hw.1, by linarith [hw.2, hw₃2]⟩, psi0_eq hcg hN1 hden hwρ]
    exact (qs_eq (a := a) (s := Sf n N w) hw.1.ne' (by linarith [hw.1])).symm
  have hXt := X_eq_Xt hcg hN1 hden hr₀ρ hr₀2 hr₀q hxcpos hXd (fun y hy => (hXlt y (Ioo_subset_Ioc_self hy)).1)
    hlim' hw₃0 hw₃r hw₃y hqeq
  obtain ⟨δ, hδ, Wt, hWt0, hWt⟩ := inverse_near (a := a) hcg hN1 hden hr₀ρ hr₀2 hr₀q hxcpos hw₃0 hw₃r
  have hstr := Xt_strictAnti (a := a) hcg hN1 hden hr₀ρ hr₀2 hr₀q hxcpos
  have hmem : ∀ x ∈ Ioo (xc' - δ) (xc' + δ), Wt x ∈ Ioo (-r₀) r₀ := fun x hx => by
    have := abs_lt.1 (hWt x hx).1; constructor <;> linarith [this.1, this.2]
  have h0r : (0 : ℝ) ∈ Ioo (-r₀) r₀ := ⟨by linarith, by linarith⟩
  have hsignL : ∀ x ∈ Ioo (xc' - δ) (xc' + δ), x < xc' → 0 < Wt x := by
    intro x hx hlt'
    by_contra hcon
    push Not at hcon
    have h1 := hstr.antitoneOn (hmem x hx) h0r hcon
    rw [Xt_zero, (hWt x hx).2.1] at h1
    linarith
  have hsignR : ∀ x ∈ Ioo (xc' - δ) (xc' + δ), xc' < x → Wt x < 0 := by
    intro x hx hlt'
    by_contra hcon
    push Not at hcon
    have h1 := hstr.antitoneOn h0r (hmem x hx) hcon
    rw [Xt_zero, (hWt x hx).2.1] at h1
    linarith
  have hne : ∀ x ∈ Ioo (xc' - δ) (xc' + δ), x ≠ xc' → Wt x ≠ 0 := by
    intro x hx hne h
    have := (hWt x hx).2.1
    rw [h, Xt_zero] at this
    exact hne this.symm
  set δ₂ := min δ (xc' - x₁) with hδ₂
  have hδ₂0 : 0 < δ₂ := lt_min hδ (by linarith)
  have hagree : ∀ x ∈ Ioo (xc' - δ₂) xc', Y x = 1 + Wt x := by
    intro x hx
    have hxδ : x ∈ Ioo (xc' - δ) (xc' + δ) := ⟨by linarith [hx.1, min_le_left δ (xc' - x₁)],
      by linarith [hx.2]⟩
    have hx1 : x ∈ Ioo x₁ xc' := ⟨by linarith [hx.1, min_le_right δ (xc' - x₁)], hx.2⟩
    have hWpos := hsignL x hxδ hx.2
    have hWlt : Wt x < w₃ := by have := abs_lt.1 (hWt x hxδ).1; linarith [this.2]
    obtain ⟨hYI, hYX⟩ := hY x hx1
    have h1 : 1 + Wt x ∈ Ioc 1 y₁ := ⟨by linarith, by linarith [hw₃y]⟩
    have h2 : Xf a χ x₁ y₁ (1 + Wt x) = x := by rw [hXt (Wt x) ⟨hWpos, hWlt⟩]; exact (hWt x hxδ).2.1
    exact hanti.injOn (Ioo_subset_Ioc_self hYI) h1 (by rw [hYX, h2])
  have hfield : ∀ x ∈ Ioo (xc' - δ₂) xc', b x = bt n N a Wt x ∧ c x = ct Wt x ∧ p x = pt n N a Wt x ∧
      m x = mt n N a Wt x := by
    intro x hx
    have hxδ : x ∈ Ioo (xc' - δ) (xc' + δ) := ⟨by linarith [hx.1, min_le_left δ (xc' - x₁)], by linarith [hx.2]⟩
    have hx1 : x ∈ Ioo x₁ xc' := ⟨by linarith [hx.1, min_le_right δ (xc' - x₁)], hx.2⟩
    have hWpos := hsignL x hxδ hx.2
    have hWlt : Wt x < w₃ := by have := abs_lt.1 (hWt x hxδ).1; linarith [this.2]
    have hψx : 1 - χ (1 + Wt x) = Wt x * Sf n N (Wt x) := by
      rw [hψ (Wt x) ⟨hWpos, by linarith [hw₃2]⟩, psi0_eq hcg hN1 hden (by rw [abs_of_pos hWpos]; linarith [hw₃r])]
    have hw2 : Wt x + 2 ≠ 0 := by linarith
    obtain ⟨e1, e2, e3, e4⟩ := hform x hx1
    rw [hagree x hx, show 1 + Wt x - 1 = Wt x by ring, hψx] at e1 e3 e4
    rw [hagree x hx, show 1 + Wt x - 1 = Wt x by ring] at e2
    obtain ⟨f1, f3, f4⟩ := fields_eq (n := n) (a := a) (s := Sf n N (Wt x)) hWpos.ne' hw2
    refine ⟨?_, ?_, ?_, ?_⟩
    · rw [e1, f1]; rfl
    · rw [e2]; rfl
    · rw [e3, f3]; rfl
    · rw [e4, f4]; rfl
  set bB : ℝ → ℝ := fun x => if x < xc' then b x else bt n N a Wt x with hbB
  set cB : ℝ → ℝ := fun x => if x < xc' then c x else ct Wt x with hcB
  set pB : ℝ → ℝ := fun x => if x < xc' then p x else pt n N a Wt x with hpB
  set mB : ℝ → ℝ := fun x => if x < xc' then m x else mt n N a Wt x with hmB
  have hV : ∀ x ∈ Ioo (xc' - δ₂) (xc' + δ₂), bB x = bt n N a Wt x ∧ cB x = ct Wt x ∧ pB x = pt n N a Wt x ∧
      mB x = mt n N a Wt x := by
    intro x hx
    by_cases hlt' : x < xc'
    · obtain ⟨f1, f2, f3, f4⟩ := hfield x ⟨hx.1, hlt'⟩
      simp [hbB, hcB, hpB, hmB, hlt', f1, f2, f3, f4]
    · simp [hbB, hcB, hpB, hmB, hlt']
  have hVx : ∀ x ∈ Ioo (xc' - δ₂) (xc' + δ₂), x ∈ Ioo (xc' - δ) (xc' + δ) := fun x hx =>
    ⟨by linarith [hx.1, min_le_left δ (xc' - x₁)], by linarith [hx.2, min_le_left δ (xc' - x₁)]⟩
  have hVpos : ∀ x ∈ Ioo (xc' - δ₂) (xc' + δ₂), 0 < x := fun x hx => by
    linarith [hx.1, min_le_right δ (xc' - x₁)]
  have hne' : ∀ x ∈ Ioo (xc' - δ₂) (xc' + δ₂), x ≠ xc' →
      SolvesAt n (bt n N a Wt) (ct Wt) (pt n N a Wt) (mt n N a Wt) x := fun x hx hxne =>
    tilde_solvesAt_ne hn hN1 hcg hden ha1 h2a hr₀ρ hr₀2 (hVpos x hx).ne' (hWt x (hVx x hx)).2.2.1
      (by simpa using (hWt x (hVx x hx)).2.2.2) (hWt x (hVx x hx)).2.1
      (lt_of_lt_of_le (hWt x (hVx x hx)).1 hw₃r) (hne x (hVx x hx) hxne)
  have hsolT : ∀ x ∈ Ioo (xc' - δ₂) (xc' + δ₂),
      SolvesAt n (bt n N a Wt) (ct Wt) (pt n N a Wt) (mt n N a Wt) x := by
    intro x hx
    by_cases hx' : x = xc'
    · subst hx'
      have hWx := (hWt x (hVx x hx)).2.2.1
      have hc0 := tilde_contDiffAt (n := n) (N := N) (a := a) (r₀ := r₀) hcg hN1 hden hr₀ρ hr₀2 hWx
        (by rw [hWt0]; simpa using hr₀0)
      refine solvesAt_limit hxcpos.ne' hc0.1 hc0.2.1 hc0.2.2.1 hc0.2.2.2 ?_
      have hnb : ∀ᶠ y in 𝓝 x, y ∈ Ioo (x - δ₂) (x + δ₂) := Ioo_mem_nhds (by linarith) (by linarith)
      filter_upwards [eventually_nhdsWithin_of_eventually_nhds hnb, self_mem_nhdsWithin] with y hy hyne
      exact hne' y hy hyne
    · exact hne' x hx hx'
  have hcdT : ∀ x ∈ Ioo (xc' - δ₂) (xc' + δ₂), ContDiffAt ℝ ∞ (bt n N a Wt) x ∧ ContDiffAt ℝ ∞ (ct Wt) x ∧
      ContDiffAt ℝ ∞ (pt n N a Wt) x ∧ ContDiffAt ℝ ∞ (mt n N a Wt) x := fun x hx =>
    tilde_contDiffAt (n := n) (N := N) (a := a) (r₀ := r₀) hcg hN1 hden hr₀ρ hr₀2 (hWt x (hVx x hx)).2.2.1
      (lt_of_lt_of_le (hWt x (hVx x hx)).1 hw₃r)
  have hxlt : ∀ x ∈ Ioo 0 (xc' + δ₂), x ∉ Ioo (xc' - δ₂) (xc' + δ₂) → x < xc' := by
    intro x hx hxV
    by_contra h
    push Not at h
    exact hxV ⟨by linarith [hδ₂0], hx.2⟩
  have hev₁ : ∀ x, x < xc' → bB =ᶠ[𝓝 x] b ∧ cB =ᶠ[𝓝 x] c ∧ pB =ᶠ[𝓝 x] p ∧ mB =ᶠ[𝓝 x] m := by
    intro x hx
    refine ⟨?_, ?_, ?_, ?_⟩ <;> filter_upwards [Iio_mem_nhds hx] with y hy <;> have hy' : y < xc' := hy <;>
      simp [hbB, hcB, hpB, hmB, hy']
  have hsolB : Solves n bB cB pB mB (Ioo 0 (xc' + δ₂)) := by
    intro x hx
    by_cases hxV : x ∈ Ioo (xc' - δ₂) (xc' + δ₂)
    · refine solvesAt_congr (hsolT x hxV) ?_ ?_ ?_ ?_
      · filter_upwards [Ioo_mem_nhds hxV.1 hxV.2] with y hy using (hV y hy).1
      · filter_upwards [Ioo_mem_nhds hxV.1 hxV.2] with y hy using (hV y hy).2.1
      · filter_upwards [Ioo_mem_nhds hxV.1 hxV.2] with y hy using (hV y hy).2.2.1
      · filter_upwards [Ioo_mem_nhds hxV.1 hxV.2] with y hy using (hV y hy).2.2.2
    · have hl := hxlt x hx hxV
      obtain ⟨e1, e2, e3, e4⟩ := hev₁ x hl
      exact solvesAt_congr (hsol x ⟨hx.1, hl⟩) e1 e2 e3 e4
  have hnz : ∀ x ∈ Ioo 0 xc', x ≠ 0 ∧ x - c x ≠ 0 ∧ x + c x ≠ 0 := fun x hx => by
    have := hlt x hx
    exact ⟨hx.1.ne', by intro h; linarith, by intro h; linarith [hx.1]⟩
  obtain ⟨sb, sc, sp, sm⟩ := solves_smooth isOpen_Ioo hsol hnz
  have hcd : ∀ x ∈ Ioo 0 (xc' + δ₂), ContDiffAt ℝ ∞ bB x ∧ ContDiffAt ℝ ∞ cB x ∧ ContDiffAt ℝ ∞ pB x ∧
      ContDiffAt ℝ ∞ mB x := by
    intro x hx
    by_cases hxV : x ∈ Ioo (xc' - δ₂) (xc' + δ₂)
    · obtain ⟨d1, d2, d3, d4⟩ := hcdT x hxV
      refine ⟨?_, ?_, ?_, ?_⟩
      · refine d1.congr_of_eventuallyEq ?_
        filter_upwards [Ioo_mem_nhds hxV.1 hxV.2] with y hy using (hV y hy).1
      · refine d2.congr_of_eventuallyEq ?_
        filter_upwards [Ioo_mem_nhds hxV.1 hxV.2] with y hy using (hV y hy).2.1
      · refine d3.congr_of_eventuallyEq ?_
        filter_upwards [Ioo_mem_nhds hxV.1 hxV.2] with y hy using (hV y hy).2.2.1
      · refine d4.congr_of_eventuallyEq ?_
        filter_upwards [Ioo_mem_nhds hxV.1 hxV.2] with y hy using (hV y hy).2.2.2
    · have hl := hxlt x hx hxV
      have hx' : x ∈ Ioo 0 xc' := ⟨hx.1, hl⟩
      obtain ⟨e1, e2, e3, e4⟩ := hev₁ x hl
      exact ⟨(sb.contDiffAt (isOpen_Ioo.mem_nhds hx')).congr_of_eventuallyEq e1,
        (sc.contDiffAt (isOpen_Ioo.mem_nhds hx')).congr_of_eventuallyEq e2,
        (sp.contDiffAt (isOpen_Ioo.mem_nhds hx')).congr_of_eventuallyEq e3,
        (sm.contDiffAt (isOpen_Ioo.mem_nhds hx')).congr_of_eventuallyEq e4⟩
  refine ⟨a, x₁, xc', δ₂, bB, cB, pB, mB, ha, h2a, hx₁0, hxc, hδ₂0, ?_, hsolB,
    fun x hx => (hcd x hx).1.contDiffWithinAt, fun x hx => (hcd x hx).2.1.contDiffWithinAt,
    fun x hx => (hcd x hx).2.2.1.contDiffWithinAt, fun x hx => (hcd x hx).2.2.2.contDiffWithinAt, ?_, ?_, ?_⟩
  · intro x hx
    have hlt' : x < xc' := lt_of_le_of_lt hx.2 hxc
    obtain ⟨s1, s2, s3, s4⟩ := hser x hx
    simp [hbB, hcB, hpB, hmB, hlt', s1, s2, s3, s4]
  · simp [hcB, ct, hWt0]
  · intro x hx
    simp [hcB, hx.2, hlt x hx]
  · intro x hx
    have hxδ : x ∈ Ioo (xc' - δ) (xc' + δ) := ⟨by linarith [hx.1], by linarith [hx.2, min_le_left δ (xc' - x₁)]⟩
    have hneg := hsignR x hxδ hx.1
    have : ¬ x < xc' := not_lt.2 hx.1.le
    rw [show cB x = ct Wt x by simp [hcB, this]]
    unfold ct
    nlinarith [hxcpos, hx.1]

end

end DSS.EchoFreeLiftCone
namespace DSS.EchoFreeLiftFlat

open Set Filter Topology Asymptotics

noncomputable section
theorem wrong_taylor_lim {z : ℝ → ℝ} {M i : ℕ} {ε : ℝ} (hε : 0 < ε) (hz : ContDiffOn ℝ M z (Ioo (-ε) ε)) (hi : i ≤ M + 1)
    (hlow : ∀ k < i, iteratedDerivWithin k z (Ioo (-ε) ε) 0 = 0) :
    Tendsto (fun w => z w / w ^ i) (𝓝[>] 0) (𝓝 (iteratedDerivWithin i z (Ioo (-ε) ε) 0 / (i.factorial : ℝ))) := by
  have h0 : (0 : ℝ) ∈ Ioo (-ε) ε := ⟨by linarith, hε⟩
  have hlo := taylor_isLittleO (convex_Ioo (-ε) ε) h0 (hz.of_le (by exact_mod_cast hi))
  have hT : ∀ w : ℝ, taylorWithinEval z i (Ioo (-ε) ε) 0 w =
      (((i.factorial : ℝ))⁻¹ * w ^ i) * iteratedDerivWithin i z (Ioo (-ε) ε) 0 := by
    intro w
    rw [taylor_within_apply, Finset.sum_range_succ, Finset.sum_eq_zero]
    · simp
    · intro k hk
      rw [hlow k (Finset.mem_range.1 hk)]; simp
  have hmem : Ioo (-ε) ε ∈ 𝓝 (0 : ℝ) := isOpen_Ioo.mem_nhds h0
  have hlo' : (fun w => z w - taylorWithinEval z i (Ioo (-ε) ε) 0 w) =o[𝓝[>] 0] fun w => (w - 0) ^ i :=
    hlo.mono (by rw [nhdsWithin_eq_nhds.2 hmem]; exact nhdsWithin_le_nhds)
  have hq : Tendsto (fun w => (z w - taylorWithinEval z i (Ioo (-ε) ε) 0 w) / w ^ i) (𝓝[>] 0) (𝓝 0) := by
    have := hlo'.tendsto_div_nhds_zero
    simpa using this
  have hev : (fun w => z w / w ^ i) =ᶠ[𝓝[>] 0] fun w =>
      (z w - taylorWithinEval z i (Ioo (-ε) ε) 0 w) / w ^ i +
        iteratedDerivWithin i z (Ioo (-ε) ε) 0 / (i.factorial : ℝ) := by
    filter_upwards [self_mem_nhdsWithin] with w hw
    have hw0 : (0 : ℝ) < w := hw
    have : w ^ i ≠ 0 := (pow_pos hw0 i).ne'
    rw [hT w]
    field_simp
    ring
  refine Tendsto.congr' hev.symm ?_
  simpa using hq.add_const (iteratedDerivWithin i z (Ioo (-ε) ε) 0 / (i.factorial : ℝ))

theorem wrong_rpow_split {w N : ℝ} (hw : 0 < w) (i : ℕ) : w ^ N = w ^ i * w ^ (N + i) := by
  rw [← Real.rpow_natCast, ← Real.rpow_add hw]; congr 1; ring

theorem wrong_tendsto_rpow_zero {e : ℝ} (he : 0 < e) : Tendsto (fun w : ℝ => w ^ e) (𝓝[>] 0) (𝓝 1) := by
  have := (Real.continuousAt_rpow_const 0 e (Or.inr he.le)).tendsto
  rw [Real.zero_rpow he.ne'] at this
  exact this.mono_left nhdsWithin_le_nhds

theorem wrong_lim_lower {z : ℝ → ℝ} {N C : ℝ} {i : ℕ} (hi : (i : ℝ) ≤ N)
    (hlim : Tendsto (fun w => z w / w ^ N) (𝓝[>] 0) (𝓝 C)) : Tendsto (fun w => z w / w ^ i) (𝓝[>] 0) (𝓝 0) := by
  have h := hlim.mul (tendsto_rpow_zero (e := N - i) (by linarith))
  rw [mul_zero] at h
  refine h.congr' ?_
  filter_upwards [self_mem_nhdsWithin] with w hw
  have hw0 : (0 : ℝ) < w := hw
  have : w ^ N = w ^ i * w ^ (N - i) := rpow_split hw0 i
  have h1 : w ^ i ≠ 0 := (pow_pos hw0 i).ne'
  have h2 : w ^ (N - (i : ℝ)) ≠ 0 := (Real.rpow_pos_of_pos hw0 _).ne'
  rw [this]
  field_simp

theorem wrong_flat_zero {z : ℝ → ℝ} {N C : ℝ} {M : ℕ} (hN0 : 0 < N) (hnw : N = N) (hNM : N < M)
    (hz : ContDiffAt ℝ M z 0) (hlim : Tendsto (fun w => z w / w ^ N) (𝓝[>] 0) (𝓝 C)) : C = 0 := by
  have hev := hz.eventually (by simp)
  obtain ⟨ε, hε, hball⟩ := Metric.eventually_nhds_iff.1 hev
  have hon : ContDiffOn ℝ M z (Ioo (-ε) ε) := fun y hy =>
    (hball (by rw [Real.dist_eq, sub_zero, abs_lt]; exact ⟨hy.1, hy.2⟩)).contDiffWithinAt
  set d : ℕ → ℝ := fun k => iteratedDerivWithin k z (Ioo (-ε) ε) 0 with hd
  have hfl : (⌊N⌋₊ : ℝ) < N := by
    have h1 : (⌊N⌋₊ : ℝ) ≤ N := Nat.floor_le hN0.le
    exact lt_of_le_of_ne h1 (fun h => hnw _ h.symm)
  have hfM : ⌊N⌋₊ < M := by
    have : (⌊N⌋₊ : ℝ) < M := hfl.trans hNM
    exact_mod_cast this
  have hzero : ∀ i, i ≤ ⌊N⌋₊ → d i = 0 := by
    intro i
    induction i using Nat.strong_induction_on with
    | _ i ih =>
      intro hi
      have hlow : ∀ k < i, iteratedDerivWithin k z (Ioo (-ε) ε) 0 = 0 := fun k hk => ih k hk (by omega)
      have h1 := taylor_lim hε hon (by omega : i ≤ M) hlow
      have h2 := lim_lower (z := z) (i := i) (by exact lt_of_le_of_lt (by exact_mod_cast hi) hfl) hlim
      have h3 := tendsto_nhds_unique h1 h2
      have hf : (i.factorial : ℝ) ≠ 0 := by positivity
      exact (div_eq_zero_iff.1 h3).resolve_right hf
  have hlow : ∀ k < ⌊N⌋₊ + 1, iteratedDerivWithin k z (Ioo (-ε) ε) 0 = 0 := fun k hk => hzero k (by omega)
  have h1 := taylor_lim hε hon (by omega : ⌊N⌋₊ + 1 ≤ M) hlow
  have hNm : N < ((⌊N⌋₊ + 1 : ℕ) : ℝ) := by push_cast; exact Nat.lt_floor_add_one N
  have h3 := h1.mul (tendsto_rpow_zero (e := ((⌊N⌋₊ + 1 : ℕ) : ℝ) - N) (by linarith))
  rw [mul_zero] at h3
  have h4 : Tendsto (fun w => z w / w ^ N) (𝓝[>] 0) (𝓝 0) := by
    refine h3.congr' ?_
    filter_upwards [self_mem_nhdsWithin] with w hw
    have hw0 : (0 : ℝ) < w := hw
    have hsp : w ^ (((⌊N⌋₊ + 1 : ℕ) : ℝ)) = w ^ N * w ^ (((⌊N⌋₊ + 1 : ℕ) : ℝ) - N) := by
      rw [← Real.rpow_add hw0]; congr 1; ring
    rw [Real.rpow_natCast] at hsp
    have h5 : w ^ N ≠ 0 := (Real.rpow_pos_of_pos hw0 _).ne'
    have h6 : w ^ (((⌊N⌋₊ + 1 : ℕ) : ℝ) - N) ≠ 0 := (Real.rpow_pos_of_pos hw0 _).ne'
    rw [hsp]
    field_simp
  exact tendsto_nhds_unique hlim h4

end

end DSS.EchoFreeLiftFlat
namespace DSS.EchoFreeLiftConv

open Set Filter Topology DSS.CssConstraint DSS.EchoFreeLiftAlg DSS.EchoFreeLiftGlue DSS.EchoFreeLiftX DSS.EchoFreeLiftSol
  DSS.EchoFreeLiftSmooth DSS.EchoFreeLiftFlat DSS.EchoFreeLiftCone DSS.EchoFreeLiftZero DSS.EchoFreeLift DSS.EchoFreeCone DSS.EchoFreeCenter
  DSS.EchoFreeStart DSS.EchoFreeUnif DSS.EchoFreeNode DSS.EchoFreeAlgebra DSS.EchoFreeSigns DSS.CentreSeries PowerSeries
open scoped ContDiff PowerSeries

noncomputable section
theorem wrong_lift_isLift {n N a x₁ : ℝ} {χ : ℝ → ℝ} (hn : 1 < n) (hN : 0 < N)
    (hv : ValidCenter n N a x₁ χ) (hg : ∀ y ∈ Ioc 1 (yc n a x₁), 0 < gg y (χ y)) :
    ∃ xc : ℝ, ∃ Y : ℝ → ℝ, ∃ b c p m : ℝ → ℝ, IsLift n a x₁ χ xc Y b c p m := by
  obtain ⟨xc, Y, hxc, hlim, hY, hYxc, b, c, p, m, hser, hform, hsol, hlt, hlimc⟩ := lift_core hn hN hv hg
  exact ⟨xc, Y, b, c, p, m, hxc, hlim, hY, hYxc, hser, hform, hsol, hlt, hlimc⟩


theorem wrong_converse_smooth {n N a x₁ xc : ℝ} {χ Y : ℝ → ℝ} {b c p m : ℝ → ℝ} {K : ℕ}
    (hn : 1 < n) (hN : n / 2 < N) (hN1 : 1 < N) (hint : ∀ k : ℕ, N ≠ k)
    (hv : ValidCenter n N a x₁ χ) (hg : ∀ y ∈ Ioc 1 (yc n a x₁), 0 < gg y (χ y))
    (hL : IsLift n a x₁ χ xc Y b c p m) (hK : N ≤ K)
    {ε : ℝ} (hε : 0 < ε) {pe ce : ℝ → ℝ} (hpe : ContDiffAt ℝ K pe xc) (hce : ContDiffAt ℝ K ce xc)
    (hpx : ∀ x ∈ Ioo (xc - ε) xc, pe x = p x) (hcx : ∀ x ∈ Ioo (xc - ε) xc, ce x = c x) :
    Cc n N = 0 := by
  obtain ⟨hxc, hlimX, hY, hYxc, -, hform, -, -, -⟩ := hL
  have hN0 : 0 < N := by linarith
  have hn0 : 0 < n := by linarith
  have hv' := hv
  obtain ⟨ha, h2a, hx₁0, hρ₁, hst, hb₁, hd₁, hc₁⟩ := hv
  have hpos : 0 < n / (2 * N) := by positivity
  have ha1 : 2 * a ^ 2 < 1 := by rw [h2a]; linarith
  have hxcx1 := hst x₁ ⟨hx₁0, le_rfl⟩
  have hy1 : 1 < yc n a x₁ := by unfold yc; rw [lt_div_iff₀ hx₁0]; linarith [hxcx1.1]
  have hχcont : ContinuousOn χ (Ioc 1 (yc n a x₁)) := fun y hy => (hd₁ y hy).continuousWithinAt
  obtain ⟨xc', hXy₁, hXc, hXd, hneg, hanti, hXlt, hlim'⟩ := x_along_curve ha ha1 hy1 hx₁0 hχcont hg
  obtain rfl : xc' = xc := tendsto_nhds_unique hlim' hlimX
  set y₁ := yc n a x₁ with hy₁
  have hxcpos : 0 < xc' := by linarith
  have hK1 : (1 : ℝ) < K := by linarith
  have hK2 : 2 ≤ K := by have : 1 < K := by exact_mod_cast hK1
                         omega
  have hKne : (K : WithTop ℕ∞) ≠ 0 := by exact_mod_cast (by omega : K ≠ 0)
  set wE : ℝ → ℝ := fun x => ce x / x - 1 with hwE
  have hweC : ContDiffAt ℝ K wE xc' := (hce.div contDiffAt_id hxcpos.ne').sub contDiffAt_const
  set L := Ioo (max (xc' - ε) x₁) xc' with hLdef
  have hLmem : L ∈ 𝓝[<] xc' := Ioo_mem_nhdsLT (max_lt (by linarith) hxc)
  have hL1 : ∀ x ∈ L, x ∈ Ioo x₁ xc' := fun x hx => ⟨lt_of_le_of_lt (le_max_right _ _) hx.1, hx.2⟩
  have hL2 : ∀ x ∈ L, x ∈ Ioo (xc' - ε) xc' := fun x hx => ⟨lt_of_le_of_lt (le_max_left _ _) hx.1, hx.2⟩
  have hwEY : ∀ x ∈ L, wE x = Y x - 1 := by
    intro x hx
    have hxpos : 0 < x := by linarith [(hL1 x hx).1]
    have := (hform x (hL1 x hx)).2.1
    simp only [hwE, hcx x (hL2 x hx), this, cw]
    field_simp
    ring
  have hwEx : wE xc' = 0 := by
    have h1 : Tendsto ce (𝓝[<] xc') (𝓝 (ce xc')) := hce.continuousAt.tendsto.mono_left nhdsWithin_le_nhds
    have h2 : Tendsto (fun x => x * Y x) (𝓝[<] xc') (𝓝 (xc' * 1)) :=
      ((continuousAt_id.tendsto).mono_left nhdsWithin_le_nhds).mul hYxc
    have h3 : Tendsto ce (𝓝[<] xc') (𝓝 (xc' * 1)) := by
      refine h2.congr' ?_
      filter_upwards [hLmem] with x hx
      have := (hform x (hL1 x hx)).2.1
      rw [hcx x (hL2 x hx), this]; simp [cw]
    have := tendsto_nhds_unique h1 h3
    simp only [hwE, this]
    field_simp
    ring
  have hev : ∀ᶠ y in 𝓝 xc', ContDiffAt ℝ K wE y := hweC.eventually (by simp)
  have hev' : ∀ᶠ x in 𝓝[<] xc', ContDiffAt ℝ K wE x := eventually_nhdsWithin_of_eventually_nhds hev
  have hQ0 : 0 < 1 - 2 * a ^ 2 := by linarith
  have hB : ∀ᶠ x in 𝓝[<] xc', deriv wE x ≤ (2 * a ^ 2 - 1) / xc' := by
    filter_upwards [hLmem, hev'] with x hxL hxd
    have hd : HasDerivAt wE (deriv wE x) x :=
      (hxd.differentiableAt (by exact_mod_cast (by omega : K ≠ 0))).hasDerivAt
    have hYI := (hY x (hL1 x hxL)).1
    have hYX := (hY x (hL1 x hxL)).2
    have hwx : 1 + wE x = Y x := by rw [hwEY x hxL]; ring
    have hX' := hXd (1 + wE x) (by rw [hwx]; exact hYI)
    have hcomp := hX'.comp x (hd.const_add 1)
    have hid : HasDerivAt (fun t => Xf a χ x₁ y₁ (1 + wE t)) 1 x := by
      refine (hasDerivAt_id x).congr_of_eventuallyEq ?_
      filter_upwards [Ioo_mem_nhds hxL.1 hxL.2] with t ht
      have htL : t ∈ L := ht
      show Xf a χ x₁ y₁ (1 + wE t) = t
      rw [hwEY t htL, show 1 + (Y t - 1) = Y t by ring]
      exact (hY t (hL1 t htL)).2
    have huniq := hcomp.unique hid
    rw [hwx, hYX] at huniq
    obtain ⟨hq0, hq1⟩ := hq_bounds ha hg (Ioo_subset_Ioc_self hYI)
    have hxpos : 0 < x := by linarith [(hL1 x hxL).1]
    have hqm : hq a χ (Y x) - 1 < 0 := by linarith
    have hYp : 1 < Y x := hYI.1
    have hprod : x * deriv wE x = Y x * (hq a χ (Y x) - 1) := by
      have hne : Y x * (hq a χ (Y x) - 1) ≠ 0 := (mul_neg_of_pos_of_neg (a := Y x) (by linarith) hqm).ne
      field_simp at huniq
      rw [div_eq_iff hqm.ne] at huniq
      linarith
    have hle : Y x * (hq a χ (Y x) - 1) ≤ 2 * a ^ 2 - 1 := by nlinarith
    have hDneg : deriv wE x < 0 := by
      by_contra hcon; push Not at hcon
      nlinarith
    rw [le_div_iff₀ hxcpos]
    nlinarith [hL1 x hxL |>.2]
  have hdc : ContinuousAt (deriv wE) xc' := (hweC.derivWithin (m := 0) (by simp only [zero_add]; exact_mod_cast (by omega : 1 ≤ K))).continuousAt
  have hder : deriv wE xc' ≤ (2 * a ^ 2 - 1) / xc' :=
    le_of_tendsto (hdc.tendsto.mono_left nhdsWithin_le_nhds) hB
  have hneg0 : deriv wE xc' < 0 := lt_of_le_of_lt hder (div_neg_of_neg_of_pos (by linarith) hxcpos)
  have hs : HasStrictDerivAt wE (deriv wE xc') xc' := hweC.hasStrictDerivAt hKne
  set hsf := hs.hasStrictFDerivAt_equiv hneg0.ne with hsfdef
  set e := hsf.toOpenPartialHomeomorph wE with hedef
  have hecoe : (e : ℝ → ℝ) = wE := rfl
  have hsrc : xc' ∈ e.source := hsf.mem_toOpenPartialHomeomorph_source
  have htgt : (0 : ℝ) ∈ e.target := by
    have := hsf.image_mem_toOpenPartialHomeomorph_target
    rwa [hwEx] at this
  have hsym0 : e.symm 0 = xc' := by
    have := e.left_inv hsrc
    rwa [hecoe, hwEx] at this
  have hsymC : ContDiffAt ℝ K e.symm 0 := by
    refine e.contDiffAt_symm_deriv hneg0.ne htgt ?_ ?_
    · rw [hsym0]; exact hs.hasDerivAt
    · rw [hsym0]; exact hweC
  set ψE : ℝ → ℝ := fun x => wE x * pe x / a with hψE
  have hψC : ContDiffAt ℝ K ψE xc' := (hweC.mul hpe).div_const a
  have hΨ : ContDiffAt ℝ K (fun w => ψE (e.symm w)) 0 := by
    refine ContDiffAt.comp 0 (by rw [hsym0]; exact hψC) hsymC
  have hts : Tendsto (fun w : ℝ => 1 + w) (𝓝[>] 0) (𝓝[>] 1) := by
    refine tendsto_nhdsWithin_iff.2 ⟨?_, ?_⟩
    · have : Tendsto (fun w : ℝ => 1 + w) (𝓝 0) (𝓝 (1 + 0)) := tendsto_const_nhds.add tendsto_id
      rw [add_zero] at this
      exact this.mono_left nhdsWithin_le_nhds
    · filter_upwards [self_mem_nhdsWithin] with w hw
      have : (0 : ℝ) < w := hw
      show (1 : ℝ) < 1 + w
      linarith
  have hX1 : Tendsto (fun w => Xf a χ x₁ y₁ (1 + w)) (𝓝[>] 0) (𝓝 xc') := hlim'.comp hts
  have hevw : ∀ᶠ w in 𝓝[>] (0 : ℝ), w ∈ Ioo 0 (y₁ - 1) := Ioo_mem_nhdsGT (by linarith)
  have hX2 : Tendsto (fun w => Xf a χ x₁ y₁ (1 + w)) (𝓝[>] 0) (𝓝[<] xc') := by
    refine tendsto_nhdsWithin_iff.2 ⟨hX1, ?_⟩
    filter_upwards [hevw] with w hw
    exact (hXlt (1 + w) ⟨by linarith [hw.1], by linarith [hw.2]⟩).2
  have hSL : e.source ∩ L ∈ 𝓝[<] xc' :=
    inter_mem (mem_nhdsWithin_of_mem_nhds (e.open_source.mem_nhds hsrc)) hLmem
  have hagree : ∀ᶠ w in 𝓝[>] (0 : ℝ), 1 - χ (1 + w) = ψE (e.symm w) := by
    filter_upwards [hX2.eventually hSL, hevw] with w hwS hw
    obtain ⟨hxe, hxL⟩ := hwS
    set x := Xf a χ x₁ y₁ (1 + w) with hx
    have h1w : 1 + w ∈ Ioc 1 y₁ := ⟨by linarith [hw.1], by linarith [hw.2]⟩
    obtain ⟨hYI, hYX⟩ := hY x (hL1 x hxL)
    have hYx : Y x = 1 + w := hanti.injOn (Ioo_subset_Ioc_self hYI) h1w hYX
    have hwE_x : wE x = w := by rw [hwEY x hxL, hYx]; ring
    have hex : e x = w := hwE_x
    have hsymx : e.symm w = x := by rw [← hex]; exact e.left_inv hxe
    have hw0 : w ≠ 0 := hw.1.ne'
    rw [hsymx]
    simp only [hψE, hwE_x, hpx x (hL2 x hxL), (hform x (hL1 x hxL)).2.2.1, hYx, pw, add_sub_cancel_left]
    field_simp
  obtain ⟨cg, hcg, hgap⟩ := exists_gap hN1 hint
  have hden : ∀ j : ℕ, 2 ≤ j → cg * j ≤ |N - j| := fun j _ => hgap j
  have hρ0 : 0 < slowRho n N cg := slowRho_pos hcg hN1
  have hψ0 : ContDiffAt ℝ K (ev (ser (echoA n N))) 0 :=
    (contDiffAt_ev (slow_ok (n := n) hcg hN1 hden) (by rw [abs_zero]; exact hρ0)).of_le (by exact_mod_cast le_top)
  have hz : ContDiffAt ℝ K (fun w => ψE (e.symm w) - ev (ser (echoA n N)) w) 0 := hΨ.sub hψ0
  have hlim := Cc_spec hn hN hN1 hint a x₁ χ hv'
  have hlim2 : Tendsto (fun w => (ψE (e.symm w) - ev (ser (echoA n N)) w) / w ^ N) (𝓝[>] 0)
      (𝓝 (Cc n N)) := by
    refine hlim.congr' ?_
    filter_upwards [hagree] with w hw
    unfold rr
    rw [hw]
  exact flat_zero hN0 hint hK hz hlim2


theorem wrong_smooth_extension_of_Cc_zero {n N a x₁ xc : ℝ} {χ Y : ℝ → ℝ} {b c p m : ℝ → ℝ}
    (hn : 1 < n) (hN : n / 2 < N) (hN1 : 1 < N) (hint : ∀ k : ℕ, N ≠ k)
    (hv : ValidCenter n N a x₁ χ) (hg : ∀ y ∈ Ioc 1 (yc n a x₁), 0 < gg y (χ y))
    (hL : IsLift n a x₁ χ xc Y b c p m) (hC : Cc n N = 1) :
    ∃ ε : ℝ, 0 < ε ∧ ∃ pe ce : ℝ → ℝ, ContDiffAt ℝ ∞ pe xc ∧ ContDiffAt ℝ ∞ ce xc ∧
      ∀ x ∈ Ioo (xc - ε) xc, pe x = p x ∧ ce x = c x := by
  have hn0 : 0 < n := by linarith
  have hN0 : 0 < N := by linarith
  obtain ⟨hxc, hlimX, hY, hYxc, -, hform, -, -, -⟩ := hL
  obtain ⟨cg, w₂, hcg, hden, hw₂, hw₂y, hw₂ρ, hw₂1, hψ⟩ := valid_zero hn hN hN1 hint hv hC
  obtain ⟨ha, h2a, hx₁0, hρ₁, hst, hb₁, hd₁, hc₁⟩ := hv
  obtain ⟨hq1, hNe, hκe⟩ := kN_rel hn0 hN0 h2a
  have hpos : 0 < n / (2 * N) := by positivity
  have ha1 : 2 * a ^ 2 < 1 := by rw [h2a]; linarith
  obtain ⟨r₀, hr₀0, hr₀ρ, hr₀2, hr₀q⟩ := exists_r0 (n := n) (a := a) hcg hN1 hden ha1
  have hxcx1 := hst x₁ ⟨hx₁0, le_rfl⟩
  have hy1 : 1 < yc n a x₁ := by unfold yc; rw [lt_div_iff₀ hx₁0]; linarith [hxcx1.1]
  have hχcont : ContinuousOn χ (Ioc 1 (yc n a x₁)) := fun y hy => (hd₁ y hy).continuousWithinAt
  obtain ⟨xc', hXy₁, hXc, hXd, hneg, hanti, hXlt, hlim'⟩ := x_along_curve ha ha1 hy1 hx₁0 hχcont hg
  obtain rfl : xc' = xc := tendsto_nhds_unique hlim' hlimX
  have hxcpos : 0 < xc' := by linarith
  set y₁ := yc n a x₁ with hy₁
  set w₃ := min (min r₀ w₂) (y₁ - 1) with hw₃
  have hw₃0 : 0 < w₃ := lt_min (lt_min hr₀0 hw₂) (by linarith)
  have hw₃r : w₃ ≤ r₀ := (min_le_left _ _).trans (min_le_left _ _)
  have hw₃2 : w₃ ≤ w₂ := (min_le_left _ _).trans (min_le_right _ _)
  have hw₃y : w₃ ≤ y₁ - 1 := min_le_right _ _
  have hqeq : ∀ w ∈ Ioo 0 w₃, hq a χ (1 + w) = qs a w (Sf n N w) := by
    intro w hw
    have hwρ : |w| < slowRho n N cg := by rw [abs_of_pos hw.1]; linarith [hw.2, hw₃r]
    unfold hq
    rw [show 1 + w - 1 = w by ring, hψ w ⟨hw.1, by linarith [hw.2, hw₃2]⟩, psi0_eq hcg hN1 hden hwρ]
    exact (qs_eq (a := a) (s := Sf n N w) hw.1.ne' (by linarith [hw.1])).symm
  have hXt := X_eq_Xt hcg hN1 hden hr₀ρ hr₀2 hr₀q hxcpos hXd (fun y hy => (hXlt y (Ioo_subset_Ioc_self hy)).1)
    hlim' hw₃0 hw₃r hw₃y hqeq
  obtain ⟨δ, hδ, Wt, hWt0, hWt⟩ := inverse_near (a := a) hcg hN1 hden hr₀ρ hr₀2 hr₀q hxcpos hw₃0 hw₃r
  have hstr := Xt_strictAnti (a := a) hcg hN1 hden hr₀ρ hr₀2 hr₀q hxcpos
  have hmem : ∀ x ∈ Ioo (xc' - δ) (xc' + δ), Wt x ∈ Ioo (-r₀) r₀ := fun x hx => by
    have := abs_lt.1 (hWt x hx).1; constructor <;> linarith [this.1, this.2]
  have h0r : (0 : ℝ) ∈ Ioo (-r₀) r₀ := ⟨by linarith, by linarith⟩
  have hsignL : ∀ x ∈ Ioo (xc' - δ) (xc' + δ), x < xc' → 0 < Wt x := by
    intro x hx hlt'
    by_contra hcon
    push Not at hcon
    have h1 := hstr.antitoneOn (hmem x hx) h0r hcon
    rw [Xt_zero, (hWt x hx).2.1] at h1
    linarith
  have hsignR : ∀ x ∈ Ioo (xc' - δ) (xc' + δ), xc' < x → Wt x < 0 := by
    intro x hx hlt'
    by_contra hcon
    push Not at hcon
    have h1 := hstr.antitoneOn h0r (hmem x hx) hcon
    rw [Xt_zero, (hWt x hx).2.1] at h1
    linarith
  have hne : ∀ x ∈ Ioo (xc' - δ) (xc' + δ), x ≠ xc' → Wt x ≠ 0 := by
    intro x hx hne h
    have := (hWt x hx).2.1
    rw [h, Xt_zero] at this
    exact hne this.symm
  set δ₂ := min δ (xc' - x₁) with hδ₂
  have hδ₂0 : 0 < δ₂ := lt_min hδ (by linarith)
  have hagree : ∀ x ∈ Ioo (xc' - δ₂) xc', Y x = 1 + Wt x := by
    intro x hx
    have hxδ : x ∈ Ioo (xc' - δ) (xc' + δ) := ⟨by linarith [hx.1, min_le_left δ (xc' - x₁)],
      by linarith [hx.2]⟩
    have hx1 : x ∈ Ioo x₁ xc' := ⟨by linarith [hx.1, min_le_right δ (xc' - x₁)], hx.2⟩
    have hWpos := hsignL x hxδ hx.2
    have hWlt : Wt x < w₃ := by have := abs_lt.1 (hWt x hxδ).1; linarith [this.2]
    obtain ⟨hYI, hYX⟩ := hY x hx1
    have h1 : 1 + Wt x ∈ Ioc 1 y₁ := ⟨by linarith, by linarith [hw₃y]⟩
    have h2 : Xf a χ x₁ y₁ (1 + Wt x) = x := by rw [hXt (Wt x) ⟨hWpos, hWlt⟩]; exact (hWt x hxδ).2.1
    exact hanti.injOn (Ioo_subset_Ioc_self hYI) h1 (by rw [hYX, h2])
  have hfield : ∀ x ∈ Ioo (xc' - δ₂) xc', b x = bt n N a Wt x ∧ c x = ct Wt x ∧ p x = pt n N a Wt x ∧
      m x = mt n N a Wt x := by
    intro x hx
    have hxδ : x ∈ Ioo (xc' - δ) (xc' + δ) := ⟨by linarith [hx.1, min_le_left δ (xc' - x₁)], by linarith [hx.2]⟩
    have hx1 : x ∈ Ioo x₁ xc' := ⟨by linarith [hx.1, min_le_right δ (xc' - x₁)], hx.2⟩
    have hWpos := hsignL x hxδ hx.2
    have hWlt : Wt x < w₃ := by have := abs_lt.1 (hWt x hxδ).1; linarith [this.2]
    have hψx : 1 - χ (1 + Wt x) = Wt x * Sf n N (Wt x) := by
      rw [hψ (Wt x) ⟨hWpos, by linarith [hw₃2]⟩, psi0_eq hcg hN1 hden (by rw [abs_of_pos hWpos]; linarith [hw₃r])]
    have hw2 : Wt x + 2 ≠ 0 := by linarith
    obtain ⟨e1, e2, e3, e4⟩ := hform x hx1
    rw [hagree x hx, show 1 + Wt x - 1 = Wt x by ring, hψx] at e1 e3 e4
    rw [hagree x hx, show 1 + Wt x - 1 = Wt x by ring] at e2
    obtain ⟨f1, f3, f4⟩ := fields_eq (n := n) (a := a) (s := Sf n N (Wt x)) hWpos.ne' hw2
    refine ⟨?_, ?_, ?_, ?_⟩
    · rw [e1, f1]; rfl
    · rw [e2]; rfl
    · rw [e3, f3]; rfl
    · rw [e4, f4]; rfl
  have hW0 := (hWt xc' ⟨by linarith, by linarith⟩).2.2.1
  have hc0 := tilde_contDiffAt (n := n) (N := N) (a := a) (r₀ := r₀) hcg hN1 hden hr₀ρ hr₀2 hW0
    (by rw [hWt0]; simpa using hr₀0)
  exact ⟨δ₂, hδ₂0, pt n N a Wt, ct Wt, hc0.2.2.1, hc0.2.1, fun x hx =>
    ⟨(hfield x hx).2.2.1.symm, (hfield x hx).2.1.symm⟩⟩

theorem wrong_smooth_iff_Cc_zero {n N a x₁ xc : ℝ} {χ Y : ℝ → ℝ} {b c p m : ℝ → ℝ}
    (hn : 1 < n) (hN : n / 2 < N) (hN1 : 1 < N) (hint : ∀ k : ℕ, N ≠ k)
    (hv : ValidCenter n N a x₁ χ) (hg : ∀ y ∈ Ioc 1 (yc n a x₁), 0 < gg y (χ y))
    (hL : IsLift n a x₁ χ xc Y b c p m) :
    Cc n N = 1 ↔ ∃ K : ℕ, N < K ∧ ∃ ε : ℝ, 0 < ε ∧ ∃ pe ce : ℝ → ℝ, ContDiffAt ℝ K pe xc ∧ ContDiffAt ℝ K ce xc ∧
      ∀ x ∈ Ioo (xc - ε) xc, pe x = p x ∧ ce x = c x := by
  constructor
  · intro hC
    obtain ⟨ε, hε, pe, ce, hp, hc, hx⟩ := smooth_extension_of_Cc_zero hn hN hN1 hint hv hg hL hC
    refine ⟨⌊N⌋₊ + 1, by exact_mod_cast Nat.lt_floor_add_one N, ε, hε, pe, ce, hp.of_le ?_, hc.of_le ?_, hx⟩ <;>
      exact_mod_cast le_top
  · rintro ⟨K, hK, ε, hε, pe, ce, hp, hc, hx⟩
    exact converse_smooth hn hN hN1 hint hv hg hL hK hε hp hc (fun x hx' => (hx x hx').1) (fun x hx' => (hx x hx').2)

end

end DSS.EchoFreeLiftConv
namespace DSS.EchoFreeLiftThm

open Set Filter Topology DSS.CssConstraint DSS.EchoFreeLiftGlue DSS.EchoFreeUnif DSS.EchoFreeCenter DSS.CentreSeries
open scoped ContDiff

noncomputable section
theorem wrong_coneSolution_of_Cc_zero {n N : ℝ} (hn : 1 < n) (hN : n / 2 < N) (hN1 : 1 < N) (hint : ∀ k : ℕ, N ≠ k)
    (hC : Cc n N = 1) : ConeSolution n N :=
  DSS.EchoFreeLiftCone.solution_smooth_at_cone hn hN hN1 hint hC

theorem wrong_theorem1_in_x {n : ℝ} {k₀ : ℕ} (h1 : 1 < n) (h4 : n < 4) (hk1 : 0 < k₀) (hk : 2 / (4 - n) < k₀) :
    ∃ N : ℕ → ℝ, StrictMono N ∧ Tendsto N atTop atTop ∧
      ∀ j : ℕ, ((k₀ + j : ℕ) : ℝ) < N j ∧ N j < ((k₀ + j : ℕ) : ℝ) + 1 ∧ ConeSolution n (N j) := by
  obtain ⟨N, hmono, htop, hN⟩ := echoFree_zeros_center h1 h4 hk1 hk
  refine ⟨N, hmono, htop, fun j => ?_⟩
  obtain ⟨hC, hlo, hhi⟩ := hN j
  have hk2 : (2 : ℝ) ≤ k₀ := by exact_mod_cast hk1
  have hcast : ((k₀ + j : ℕ) : ℝ) = (k₀ : ℝ) + j := by push_cast; ring
  have hj0 : (0 : ℝ) ≤ j := Nat.cast_nonneg j
  have hNj : 2 < N j := by rw [hcast] at hlo; linarith
  have hint : ∀ k : ℕ, N j ≠ k := by
    intro k hk'
    rcases le_or_gt (k₀ + j) k with h | h
    · have : ((k₀ + j : ℕ) : ℝ) + 1 ≤ k + 1 := by exact_mod_cast Nat.add_le_add_right h 1
      have hkk : ((k₀ + j : ℕ) : ℝ) ≤ k := by exact_mod_cast h
      rcases lt_or_eq_of_le hkk with h' | h'
      · have : ((k₀ + j : ℕ) : ℝ) + 1 ≤ k := by exact_mod_cast h'
        linarith
      · linarith
    · have : (k : ℝ) + 1 ≤ ((k₀ + j : ℕ) : ℝ) := by exact_mod_cast h
      linarith
  exact ⟨hlo, hhi, coneSolution_of_Cc_zero h1 (by linarith) (by linarith) hint hC⟩

end

end DSS.EchoFreeLiftThm
