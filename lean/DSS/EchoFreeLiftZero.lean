import DSS.EchoFreeUnif

/-!
# Theorem 1, the lift to x, item 4a: C = 0 means ψ_c = ψ₀ near the cone (proof/FORMAL.md row 98; #1329)

For a `ValidCenter` datum with N > 1 not whole and `Cc n N = 0`, the center's curve ψ_c = 1 − χ (1 + w) equals the analytic
slow curve ψ₀ = `ev (ser (echoA n N))` on an interval (0, w₂). The two-sided bound of `deviation_pow` gives
r (v)² e^(−2 (L/ε) v^ε) ≤ r (w)² for w < v, and r (w) → 0, so r (v) = 0.

Not in Lean: that E1–E4 are the Einstein–scalar equations.
-/

namespace DSS.EchoFreeLiftZero

open Set Filter Topology DSS.EchoFreeCone DSS.EchoFreeCenter DSS.EchoFreeStart DSS.EchoFreeUnif DSS.EchoFreeNode
  DSS.EchoFreeCapstone DSS.EchoFreeAlgebra DSS.EchoFreeSigns DSS.EchoFreeDecay PowerSeries

noncomputable section

theorem valid_zero {n N a x₁ : ℝ} {χ : ℝ → ℝ} (hn : 1 < n) (hN : n / 2 < N) (hN1 : 1 < N)
    (hint : ∀ k : ℕ, N ≠ k) (h : ValidCenter n N a x₁ χ) (hC : Cc n N = 0) :
    ∃ c w₂ : ℝ, 0 < c ∧ (∀ j : ℕ, 2 ≤ j → c * j ≤ |N - j|) ∧ 0 < w₂ ∧ w₂ ≤ yc n a x₁ - 1 ∧
      w₂ ≤ slowRho n N c / 2 ∧ w₂ ≤ 1 ∧ ∀ w ∈ Ioo 0 w₂, 1 - χ (1 + w) = ev (ser (echoA n N)) w := by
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
