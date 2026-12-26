import DSS.EchoFreeLiftFlat
import DSS.EchoFreeLiftCone
import DSS.EchoFreeLiftSmooth

/-!
# Theorem 1, the converse: smooth at the cone forces C = 0 (proof/FORMAL.md row 98; #1329)

Smoothness class: p and c, as functions of x on (x₁, x_c), are the restrictions to the left of x_c of functions that are
`ContDiffAt ℝ K` at x_c in the two-sided sense (C^K on a neighborhood of x_c), for a whole number K > N. Then
w̃ = c̃/x − 1 is C^K at x_c with w̃′ (x_c) < 0, so it has a C^K inverse; Ψ (w) = w̃ p̃/a at x = w̃⁻¹ (w) is C^K at w = 0 and equals
ψ_c (w) for w > 0, so z = ψ_c − ψ₀ is C^K at 0 and z/w^N → C(N); `flat_zero` gives C(N) = 0.

Not in Lean: that E1–E4 are the Einstein–scalar equations. A hypothesis of one-sided smoothness (C^K from the left only) is not
treated: the two-sided class is the one that a solution smooth at the cone has.
-/

namespace DSS.EchoFreeLiftConv

open Set Filter Topology DSS.CssConstraint DSS.EchoFreeLiftAlg DSS.EchoFreeLiftGlue DSS.EchoFreeLiftX DSS.EchoFreeLiftSol
  DSS.EchoFreeLiftSmooth DSS.EchoFreeLiftFlat DSS.EchoFreeLiftCone DSS.EchoFreeLiftZero DSS.EchoFreeLift DSS.EchoFreeCone DSS.EchoFreeCenter
  DSS.EchoFreeStart DSS.EchoFreeUnif DSS.EchoFreeNode DSS.EchoFreeAlgebra DSS.EchoFreeSigns DSS.CentreSeries PowerSeries
open scoped ContDiff PowerSeries

noncomputable section

/-- The conclusion of `lift_core`, for the fields b, c, p, m of the center's datum (a, x₁, χ). -/
def IsLift (n a x₁ : ℝ) (χ : ℝ → ℝ) (xc : ℝ) (Y : ℝ → ℝ) (b c p m : ℝ → ℝ) : Prop :=
  x₁ < xc ∧ Tendsto (Xf a χ x₁ (yc n a x₁)) (𝓝[>] 1) (𝓝 xc) ∧
    (∀ x ∈ Ioo x₁ xc, Y x ∈ Ioo 1 (yc n a x₁) ∧ Xf a χ x₁ (yc n a x₁) (Y x) = x) ∧
    Tendsto Y (𝓝[<] xc) (𝓝 1) ∧
    (∀ x ∈ Ioc 0 x₁, b x = ev (bS n a) x ∧ c x = ev (cS n a) x ∧ p x = ev (pS n a) x ∧ m x = ev (mS n a) x) ∧
    (∀ x ∈ Ioo x₁ xc, b x = bw n a (Y x - 1) (1 - χ (Y x)) ∧ c x = cw x (Y x - 1) ∧
      p x = pw a (Y x - 1) (1 - χ (Y x)) ∧ m x = mw a (Y x - 1) (1 - χ (Y x))) ∧
    Solves n b c p m (Ioo 0 xc) ∧ (∀ x ∈ Ioo 0 xc, x < c x) ∧ Tendsto (fun x => c x - x) (𝓝[<] xc) (𝓝 0)

theorem lift_isLift {n N a x₁ : ℝ} {χ : ℝ → ℝ} (hn : 1 < n) (hN : n / 2 < N)
    (hv : ValidCenter n N a x₁ χ) (hg : ∀ y ∈ Ioc 1 (yc n a x₁), 0 < gg y (χ y)) :
    ∃ xc : ℝ, ∃ Y : ℝ → ℝ, ∃ b c p m : ℝ → ℝ, IsLift n a x₁ χ xc Y b c p m := by
  obtain ⟨xc, Y, hxc, hlim, hY, hYxc, b, c, p, m, hser, hform, hsol, hlt, hlimc⟩ := lift_core hn hN hv hg
  exact ⟨xc, Y, b, c, p, m, hxc, hlim, hY, hYxc, hser, hform, hsol, hlt, hlimc⟩


/-- **The converse.** For a `ValidCenter` datum with N > 1 not whole, if p and c are, on the left of x_c, restrictions of functions
that are C^K at x_c (two-sided) for a whole number K > N, then `Cc n N = 0`. -/
theorem converse_smooth {n N a x₁ xc : ℝ} {χ Y : ℝ → ℝ} {b c p m : ℝ → ℝ} {K : ℕ}
    (hn : 1 < n) (hN : n / 2 < N) (hN1 : 1 < N) (hint : ∀ k : ℕ, N ≠ k)
    (hv : ValidCenter n N a x₁ χ) (hg : ∀ y ∈ Ioc 1 (yc n a x₁), 0 < gg y (χ y))
    (hL : IsLift n a x₁ χ xc Y b c p m) (hK : N < K)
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


/-- **C = 0 gives the smooth extension.** For the fields of `IsLift` and `Cc n N = 0`, p and c are, on the left of x_c, restrictions of
functions that are C^∞ at x_c (the fields p̃ = a S (W̃ x), c̃ = x (1 + W̃ x) of `DSS/EchoFreeLiftCone.lean`). -/
theorem smooth_extension_of_Cc_zero {n N a x₁ xc : ℝ} {χ Y : ℝ → ℝ} {b c p m : ℝ → ℝ}
    (hn : 1 < n) (hN : n / 2 < N) (hN1 : 1 < N) (hint : ∀ k : ℕ, N ≠ k)
    (hv : ValidCenter n N a x₁ χ) (hg : ∀ y ∈ Ioc 1 (yc n a x₁), 0 < gg y (χ y))
    (hL : IsLift n a x₁ χ xc Y b c p m) (hC : Cc n N = 0) :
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

/-- **Smooth at the cone exactly when C = 0.** For the fields of `IsLift` (N > 1 not whole, N > n/2): `Cc n N = 0` if and only if p and c are,
on the left of x_c, restrictions of functions that are C^K at x_c for some whole K > N. -/
theorem smooth_iff_Cc_zero {n N a x₁ xc : ℝ} {χ Y : ℝ → ℝ} {b c p m : ℝ → ℝ}
    (hn : 1 < n) (hN : n / 2 < N) (hN1 : 1 < N) (hint : ∀ k : ℕ, N ≠ k)
    (hv : ValidCenter n N a x₁ χ) (hg : ∀ y ∈ Ioc 1 (yc n a x₁), 0 < gg y (χ y))
    (hL : IsLift n a x₁ χ xc Y b c p m) :
    Cc n N = 0 ↔ ∃ K : ℕ, N < K ∧ ∃ ε : ℝ, 0 < ε ∧ ∃ pe ce : ℝ → ℝ, ContDiffAt ℝ K pe xc ∧ ContDiffAt ℝ K ce xc ∧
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
