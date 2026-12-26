import DSS.EchoFreeLiftSmooth
import DSS.EchoFreeLiftSol
import DSS.EchoFreeLiftZero

/-!
# Theorem 1, the lift to x, item 4c: the analytic curve through the cone (proof/FORMAL.md row 98; #1329)

With ψ₀ = `ev (ser (echoA n N))` = w S (w) (S = `Sf`, the series shifted down by one order), q (w) = `qs a w (S w)` is smooth at w = 0
with q (0) = 2a² < 1, so G (w) = 1/((1 + w)(q (w) − 1)) is smooth near 0, Φ (w) = ∫₀^w G, X̃ (w) = x_c exp (Φ w) is smooth with X̃′ (0) ≠ 0
and an inverse W̃ near x_c, smooth (the inverse function theorem). The fields of `DSS.EchoFreeLiftAlg` at (W̃ (x), ψ₀ (W̃ x)) are
smooth near x_c and solve E1–E4 at x ≠ x_c, hence at x_c by continuity.

Not in Lean: that E1–E4 are the Einstein–scalar equations.
-/

namespace DSS.EchoFreeLiftCone

open Set Filter Topology DSS.CssConstraint DSS.EchoFreeLiftAlg DSS.EchoFreeLiftGlue DSS.EchoFreeLiftX DSS.EchoFreeLiftSol
  DSS.EchoFreeLiftSmooth DSS.EchoFreeLiftZero DSS.EchoFreeCone DSS.EchoFreeCenter DSS.EchoFreeStart DSS.EchoFreeUnif
  DSS.EchoFreeNode DSS.EchoFreeAlgebra DSS.EchoFreeSigns PowerSeries
open scoped ContDiff PowerSeries

noncomputable section

/-- S (w) = (ψ₀ (w))/w: the slow curve's series shifted down by one order. -/
def Sf (n N w : ℝ) : ℝ := ev (sh (ser (echoA n N))) w

/-- q = 2a² (2 (1 − w s) − w s²)/(w + 2): the q of `qw` at ψ = w s, with no division by w. -/
def qs (a w s : ℝ) : ℝ := 2 * a ^ 2 * (2 * (1 - w * s) - w * s ^ 2) / (w + 2)

theorem qs_eq {a w s : ℝ} (h0 : w ≠ 0) (h2 : w + 2 ≠ 0) : qs a w s = qw a w (w * s) := by
  unfold qs qw; field_simp

theorem psi0_eq {n N c w : ℝ} (hc : 0 < c) (hN1 : 1 < N) (hden : ∀ j : ℕ, 2 ≤ j → c * j ≤ |N - j|)
    (hw : |w| < slowRho n N c) : ev (ser (echoA n N)) w = w * Sf n N w := by
  have := ev_sh (slow_ok (n := n) hc hN1 hden) hw
  rw [this, coeff_ser_eq, echoA_zero, zero_add]
  rfl

theorem Sf_contDiffOn {n N c : ℝ} (hc : 0 < c) (hN1 : 1 < N) (hden : ∀ j : ℕ, 2 ≤ j → c * j ≤ |N - j|) :
    ContDiffOn ℝ ∞ (Sf n N) (Ioo (-slowRho n N c) (slowRho n N c)) :=
  contDiffOn_ev (ok_sh_of (slow_ok (n := n) hc hN1 hden))

/-- G (w) = 1/((1 + w)(q (w) − 1)): d ln x/d w along the curve. -/
def Gf (a n N w : ℝ) : ℝ := 1 / ((1 + w) * (qs a w (Sf n N w) - 1))

/-- Φ (w) = ∫₀^w G. -/
def Phi (a n N w : ℝ) : ℝ := ∫ t in (0 : ℝ)..w, Gf a n N t

/-- X̃ (w) = x_c exp (Φ w). -/
def Xt (a n N xc w : ℝ) : ℝ := xc * Real.exp (Phi a n N w)

/-- A radius r₀ on which q < 1, |w| < 1/2, and the series converge. -/
theorem exists_r0 {n N c a : ℝ} (hc : 0 < c) (hN1 : 1 < N) (hden : ∀ j : ℕ, 2 ≤ j → c * j ≤ |N - j|)
    (ha1 : 2 * a ^ 2 < 1) :
    ∃ r₀ : ℝ, 0 < r₀ ∧ r₀ ≤ slowRho n N c ∧ r₀ ≤ 1 / 2 ∧ ∀ w ∈ Ioo (-r₀) r₀, qs a w (Sf n N w) < 1 := by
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

section PartB

variable {n N c a : ℝ}

theorem Q_contDiffOn {r₀ : ℝ} (hc : 0 < c) (hN1 : 1 < N) (hden : ∀ j : ℕ, 2 ≤ j → c * j ≤ |N - j|)
    (hr₀ρ : r₀ ≤ slowRho n N c) (hr₀ : r₀ ≤ 1 / 2) :
    ContDiffOn ℝ ∞ (fun w => qs a w (Sf n N w)) (Ioo (-r₀) r₀) := by
  have hS : ContDiffOn ℝ ∞ (Sf n N) (Ioo (-r₀) r₀) :=
    (Sf_contDiffOn (n := n) hc hN1 hden).mono (Ioo_subset_Ioo (by linarith) hr₀ρ)
  unfold qs
  refine ContDiffOn.div ?_ (contDiffOn_id.add contDiffOn_const) ?_
  · exact contDiffOn_const.mul ((contDiffOn_const.mul (contDiffOn_const.sub (contDiffOn_id.mul hS))).sub
      (contDiffOn_id.mul (hS.pow 2)))
  · intro w hw; have := hw.1; linarith

theorem Gf_contDiffOn {r₀ : ℝ} (hc : 0 < c) (hN1 : 1 < N) (hden : ∀ j : ℕ, 2 ≤ j → c * j ≤ |N - j|)
    (hr₀ρ : r₀ ≤ slowRho n N c) (hr₀ : r₀ ≤ 1 / 2) (hq : ∀ w ∈ Ioo (-r₀) r₀, qs a w (Sf n N w) < 1) :
    ContDiffOn ℝ ∞ (Gf a n N) (Ioo (-r₀) r₀) := by
  unfold Gf
  refine contDiffOn_const.div ((contDiffOn_const.add contDiffOn_id).mul
    ((Q_contDiffOn hc hN1 hden hr₀ρ hr₀).sub contDiffOn_const)) ?_
  intro w hw
  have h1 : 0 < 1 + w := by linarith [hw.1]
  have := hq w hw
  exact (mul_neg_of_pos_of_neg h1 (by linarith)).ne

theorem Gf_neg {r₀ w : ℝ} (hr₀ : r₀ ≤ 1 / 2) (hw : w ∈ Ioo (-r₀) r₀) (hq : qs a w (Sf n N w) < 1) :
    Gf a n N w < 0 := by
  have h1 : 0 < 1 + w := by linarith [hw.1]
  unfold Gf
  exact div_neg_of_pos_of_neg one_pos (mul_neg_of_pos_of_neg h1 (by linarith))

theorem Phi_hasDerivAt {r₀ : ℝ} (hc : 0 < c) (hN1 : 1 < N) (hden : ∀ j : ℕ, 2 ≤ j → c * j ≤ |N - j|)
    (hr₀ρ : r₀ ≤ slowRho n N c) (hr₀ : r₀ ≤ 1 / 2) (hq : ∀ w ∈ Ioo (-r₀) r₀, qs a w (Sf n N w) < 1)
    {w : ℝ} (hw : w ∈ Ioo (-r₀) r₀) : HasDerivAt (Phi a n N) (Gf a n N w) w := by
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

theorem Phi_zero : Phi a n N 0 = 0 := by simp [Phi]

theorem Xt_contDiffOn {r₀ xc : ℝ} (hc : 0 < c) (hN1 : 1 < N) (hden : ∀ j : ℕ, 2 ≤ j → c * j ≤ |N - j|)
    (hr₀ρ : r₀ ≤ slowRho n N c) (hr₀ : r₀ ≤ 1 / 2) (hq : ∀ w ∈ Ioo (-r₀) r₀, qs a w (Sf n N w) < 1) :
    ContDiffOn ℝ ∞ (Xt a n N xc) (Ioo (-r₀) r₀) := by
  have hΦ : ContDiffOn ℝ ∞ (Phi a n N) (Ioo (-r₀) r₀) := by
    rw [contDiffOn_infty_iff_deriv_of_isOpen isOpen_Ioo]
    refine ⟨fun w hw => (Phi_hasDerivAt hc hN1 hden hr₀ρ hr₀ hq hw).differentiableAt.differentiableWithinAt, ?_⟩
    exact (Gf_contDiffOn hc hN1 hden hr₀ρ hr₀ hq).congr fun w hw => (Phi_hasDerivAt hc hN1 hden hr₀ρ hr₀ hq hw).deriv
  unfold Xt
  exact contDiffOn_const.mul (Real.contDiff_exp.comp_contDiffOn hΦ)

theorem Xt_hasDerivAt {r₀ xc : ℝ} (hc : 0 < c) (hN1 : 1 < N) (hden : ∀ j : ℕ, 2 ≤ j → c * j ≤ |N - j|)
    (hr₀ρ : r₀ ≤ slowRho n N c) (hr₀ : r₀ ≤ 1 / 2) (hq : ∀ w ∈ Ioo (-r₀) r₀, qs a w (Sf n N w) < 1)
    {w : ℝ} (hw : w ∈ Ioo (-r₀) r₀) :
    HasDerivAt (Xt a n N xc) (Xt a n N xc w * Gf a n N w) w := by
  have := ((Phi_hasDerivAt hc hN1 hden hr₀ρ hr₀ hq hw).exp).const_mul xc
  refine this.congr_deriv ?_
  unfold Xt; ring

theorem Xt_zero {xc : ℝ} : Xt a n N xc 0 = xc := by simp [Xt, Phi_zero]

theorem Xt_pos {xc : ℝ} (hxc : 0 < xc) (w : ℝ) : 0 < Xt a n N xc w := by unfold Xt; positivity

theorem Xt_strictAnti {r₀ xc : ℝ} (hc : 0 < c) (hN1 : 1 < N) (hden : ∀ j : ℕ, 2 ≤ j → c * j ≤ |N - j|)
    (hr₀ρ : r₀ ≤ slowRho n N c) (hr₀ : r₀ ≤ 1 / 2) (hq : ∀ w ∈ Ioo (-r₀) r₀, qs a w (Sf n N w) < 1)
    (hxc : 0 < xc) : StrictAntiOn (Xt a n N xc) (Ioo (-r₀) r₀) := by
  refine strictAntiOn_of_deriv_neg (convex_Ioo _ _) ?_ ?_
  · exact (Xt_contDiffOn hc hN1 hden hr₀ρ hr₀ hq).continuousOn
  · intro w hw
    rw [interior_Ioo] at hw
    rw [(Xt_hasDerivAt hc hN1 hden hr₀ρ hr₀ hq hw).deriv]
    exact mul_neg_of_pos_of_neg (Xt_pos hxc w) (Gf_neg hr₀ hw (hq w hw))

end PartB

section PartC

variable {n N c a : ℝ}

/-- **The plane solution's x is X̃ near the cone.** If ψ_c = ψ₀ on (0, w₃) and X has d ln X/d y = 1/(y (q − 1)) with limit x_c at 1⁺,
then X (1 + w) = x_c exp (Φ w) on (0, w₃). -/
theorem X_eq_Xt {r₀ xc w₃ y₁ : ℝ} {χ X : ℝ → ℝ} (hc : 0 < c) (hN1 : 1 < N)
    (hden : ∀ j : ℕ, 2 ≤ j → c * j ≤ |N - j|) (hr₀ρ : r₀ ≤ slowRho n N c) (hr₀ : r₀ ≤ 1 / 2)
    (hqlt : ∀ w ∈ Ioo (-r₀) r₀, qs a w (Sf n N w) < 1) (hxc : 0 < xc)
    (hXd : ∀ y ∈ Ioo 1 y₁, HasDerivAt X (X y / (y * (hq a χ y - 1))) y)
    (hXpos : ∀ y ∈ Ioo 1 y₁, 0 < X y) (hlim : Tendsto X (𝓝[>] 1) (𝓝 xc))
    (hw₃ : 0 < w₃) (hw₃r : w₃ ≤ r₀) (hw₃y : w₃ ≤ y₁ - 1)
    (hqeq : ∀ w ∈ Ioo 0 w₃, hq a χ (1 + w) = qs a w (Sf n N w)) :
    ∀ w ∈ Ioo 0 w₃, X (1 + w) = Xt a n N xc w := by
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

end PartC

section PartD

variable {n N c a : ℝ}

/-- **The inverse of X̃ near x_c** (the inverse function theorem): W̃ with X̃ (W̃ x) = x, W̃ x_c = 0, |W̃| < r₂, smooth at every
point of an interval around x_c, with derivative 1/X̃′ (W̃ x). -/
theorem inverse_near {r₀ xc r₂ : ℝ} (hc : 0 < c) (hN1 : 1 < N) (hden : ∀ j : ℕ, 2 ≤ j → c * j ≤ |N - j|)
    (hr₀ρ : r₀ ≤ slowRho n N c) (hr₀ : r₀ ≤ 1 / 2) (hqlt : ∀ w ∈ Ioo (-r₀) r₀, qs a w (Sf n N w) < 1)
    (hxc : 0 < xc) (hr₂ : 0 < r₂) (hr₂r : r₂ ≤ r₀) :
    ∃ δ : ℝ, 0 < δ ∧ ∃ Wt : ℝ → ℝ, Wt xc = 0 ∧ ∀ x ∈ Ioo (xc - δ) (xc + δ),
      |Wt x| < r₂ ∧ Xt a n N xc (Wt x) = x ∧ ContDiffAt ℝ ∞ Wt x ∧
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

end PartD

section PartE

/-- The plane system gives dψ/dx: ψ′ · dw/dx = dψ/dx, from (w (w + 2) + κ (w + ψ)²) ψ′ = 2N ((1 + w) ψ − w), with
κ = 2a²/(1 − 2a²) and N = n/(2 (1 − 2a²)); no division by the bracket is needed. -/
theorem psi0_dpx {n a x w ψ ψ' : ℝ} (ha1 : 2 * a ^ 2 < 1) (hx : x ≠ 0) (h0 : w ≠ 0) (h2 : w + 2 ≠ 0)
    (hrel : (w * (w + 2) + (2 * a ^ 2 / (1 - 2 * a ^ 2)) * (w + ψ) ^ 2) * ψ' =
      2 * (n / (2 * (1 - 2 * a ^ 2))) * ((1 + w) * ψ - w)) :
    ψ' * dwx a x w ψ = dpx n x w ψ := by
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

end PartE

end

end DSS.EchoFreeLiftCone
