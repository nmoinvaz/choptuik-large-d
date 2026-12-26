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

end

end DSS.EchoFreeLiftCone
