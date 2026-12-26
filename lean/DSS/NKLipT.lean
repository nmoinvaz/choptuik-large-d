import DSS.NKComplexCol

/-!
# The Lipschitz constant of the complex `Φ̃` from norms of the fields (proof/A_all.md §6, §7 "The bound `B` on the ellipse"; row 78; #1329)

`lip_PhiT` is `NKFieldWF.lip_Phi` for a complex `e` and `H̃`: on a ball `closedBall E₁ ε₁` of the field, if `‖W‖ ≤ Wb`,
`‖Z‖ ≤ Zb`, `‖P‖ ≤ Pb`, `‖E‖ ≤ Eb` there, `‖B(ω)‖ ≤ K/ρ`, `‖e‖ ≤ ae`, `‖e/(1−e)‖ ≤ a1` and `‖H̃_e‖ ≤ gH` (the note's `g`, the bound
of `|H̃|`), then `Φ̃(·; Y, ω, e)` is `qbT`-Lipschitz, `qbT = gH ((1 + a1 ρ Eb) ½ ae ρ K ν Zb Wb + a1 ρ (Pb + 2 Eb))`, `ν = exp(ρ ε₁)`.
`cnums_of_numbers` turns these numbers, on the ellipse, into `CNums`.
-/

set_option linter.unusedSectionVars false

namespace DSS.NKLipT

open Metric Set DSS.NKAlgebra DSS.NKComplexE DSS.NKComplexCol

variable {ρ : ℝ} [Fact (0 < ρ)]

/-- The Lipschitz constant of `Φ̃`. -/
noncomputable def qbT (ρ gH ae a1 K Wb Zb Pb Eb ε : ℝ) : ℝ :=
  gH * ((1 + a1 * ρ * Eb) * (1 / 2 * ae * ρ * K * Real.exp (ρ * ε) * Zb * Wb) + a1 * ρ * (Pb + 2 * Eb))

theorem PofC_sub (e ω : ℂ) (Y E E' : S ρ) :
    PofC ρ e ω Y E - PofC ρ e ω Y E' = (1 / 2 : ℂ) • (e • (uEl ρ * ((Zof ρ ω Y E + Zof ρ ω Y E') *
      (Zof ρ ω Y E - Zof ρ ω Y E')))) := by
  unfold PofC
  rw [← smul_sub, add_sub_add_left_eq_sub, ← smul_sub, ← mul_sub]
  congr 3
  ring

theorem PhiT_inner_sub (e ω : ℂ) (Y E E' : S ρ) :
    (PofC ρ e ω Y E + (e / (1 - e)) • (uEl ρ * (E * (PofC ρ e ω Y E - E)))) -
      (PofC ρ e ω Y E' + (e / (1 - e)) • (uEl ρ * (E' * (PofC ρ e ω Y E' - E')))) =
    (PofC ρ e ω Y E - PofC ρ e ω Y E') + (e / (1 - e)) • (uEl ρ * ((E - E') * (PofC ρ e ω Y E - E) +
      E' * ((PofC ρ e ω Y E - PofC ρ e ω Y E') - (E - E')))) := by
  rw [add_sub_add_comm, ← smul_sub, ← mul_sub]
  congr 3
  ring

theorem lip_PhiT {N₀ : ℕ} {e ω : ℂ} {Y E₁ : S ρ} {ε₁ K Wb Zb Pb Eb gH ae a1 : ℝ} (hε : 0 ≤ ε₁)
    (hB : ‖Bop ρ 0 ω‖ ≤ K / ρ) (hW : ∀ E ∈ closedBall E₁ ε₁, ‖Wof ρ Y E‖ ≤ Wb)
    (hZ : ∀ E ∈ closedBall E₁ ε₁, ‖Zof ρ ω Y E‖ ≤ Zb) (hP : ∀ E ∈ closedBall E₁ ε₁, ‖PofC ρ e ω Y E‖ ≤ Pb)
    (hE : ∀ E ∈ closedBall E₁ ε₁, ‖E‖ ≤ Eb) (hae : ‖e‖ ≤ ae) (ha1 : ‖e / (1 - e)‖ ≤ a1) (hgH : ‖HopT ρ N₀ e‖ ≤ gH) :
    ∀ E ∈ closedBall E₁ ε₁, ∀ E' ∈ closedBall E₁ ε₁,
      ‖PhiT ρ N₀ e ω Y E - PhiT ρ N₀ e ω Y E'‖ ≤ qbT ρ gH ae a1 K Wb Zb Pb Eb ε₁ * ‖E - E'‖ := by
  have hρ := Fact.out (p := 0 < ρ)
  intro E hE₀ E' hE'₀
  have hc := mem_closedBall_self (x := E₁) hε
  have hWb : 0 ≤ Wb := (norm_nonneg _).trans (hW _ hc)
  have hZb : 0 ≤ Zb := (norm_nonneg _).trans (hZ _ hc)
  have hPb : 0 ≤ Pb := (norm_nonneg _).trans (hP _ hc)
  have hEb : 0 ≤ Eb := (norm_nonneg _).trans (hE _ hc)
  have hKr : 0 ≤ K / ρ := (norm_nonneg _).trans hB
  have hK : 0 ≤ K := by
    have := mul_nonneg hKr hρ.le
    rwa [div_mul_cancel₀ _ hρ.ne'] at this
  have hae0 : 0 ≤ ae := (norm_nonneg _).trans hae
  have ha10 : 0 ≤ a1 := (norm_nonneg _).trans ha1
  have hgH0 : 0 ≤ gH := (norm_nonneg _).trans hgH
  set d := ‖E - E'‖ with hd
  have hd0 : 0 ≤ d := norm_nonneg _
  have hd2 : d ≤ 2 * ε₁ := by
    rw [hd, ← dist_eq_norm]
    calc dist E E' ≤ dist E E₁ + dist E' E₁ := dist_triangle_right _ _ _
      _ ≤ ε₁ + ε₁ := add_le_add (mem_closedBall.1 hE₀) (mem_closedBall.1 hE'₀)
      _ = 2 * ε₁ := by ring
  set ν := Real.exp (ρ * ε₁) with hν
  have hν1 : 0 ≤ ν := (Real.exp_pos _).le
  have hΔW : ‖Wof ρ Y E - Wof ρ Y E'‖ ≤ Wb * (ρ / 2 * d * ν) := by
    refine (norm_Wof_sub_le Y E E' (le_refl d)).trans ?_
    refine mul_le_mul (hW _ hE'₀) ?_ (by positivity) hWb
    refine mul_le_mul_of_nonneg_left (Real.exp_le_exp.2 (by nlinarith)) (by positivity)
  have hΔZ : ‖Zof ρ ω Y E - Zof ρ ω Y E'‖ ≤ 1 / 2 * K * ν * Wb * d := by
    unfold Zof
    rw [← map_sub]
    calc ‖Bop ρ 0 ω (Wof ρ Y E - Wof ρ Y E')‖ ≤ ‖Bop ρ 0 ω‖ * ‖Wof ρ Y E - Wof ρ Y E'‖ := ContinuousLinearMap.le_opNorm _ _
      _ ≤ K / ρ * (Wb * (ρ / 2 * d * ν)) := mul_le_mul hB hΔW (norm_nonneg _) hKr
      _ = 1 / 2 * K * ν * Wb * d := by field_simp
  have hΔP : ‖PofC ρ e ω Y E - PofC ρ e ω Y E'‖ ≤ 1 / 2 * ae * ρ * K * ν * Zb * Wb * d := by
    rw [PofC_sub, norm_smul, norm_smul]
    simp only [norm_div, norm_one, Complex.norm_ofNat]
    have h1 : ‖Zof ρ ω Y E + Zof ρ ω Y E'‖ ≤ 2 * Zb :=
      (norm_add_le _ _).trans (by linarith [hZ _ hE₀, hZ _ hE'₀])
    have h2 : ‖uEl ρ * ((Zof ρ ω Y E + Zof ρ ω Y E') * (Zof ρ ω Y E - Zof ρ ω Y E'))‖ ≤
        ρ * (2 * Zb * (1 / 2 * K * ν * Wb * d)) :=
      (norm_uEl_mul_le _).trans (mul_le_mul_of_nonneg_left
        ((norm_mul_le _ _).trans (mul_le_mul h1 hΔZ (norm_nonneg _) (by positivity))) hρ.le)
    calc 1 / 2 * (‖e‖ * ‖uEl ρ * ((Zof ρ ω Y E + Zof ρ ω Y E') * (Zof ρ ω Y E - Zof ρ ω Y E'))‖)
        ≤ 1 / 2 * (ae * (ρ * (2 * Zb * (1 / 2 * K * ν * Wb * d)))) :=
          mul_le_mul_of_nonneg_left (mul_le_mul hae h2 (norm_nonneg _) hae0) (by norm_num)
      _ = 1 / 2 * ae * ρ * K * ν * Zb * Wb * d := by ring
  have hΨ : ‖(PofC ρ e ω Y E + (e / (1 - e)) • (uEl ρ * (E * (PofC ρ e ω Y E - E)))) -
      (PofC ρ e ω Y E' + (e / (1 - e)) • (uEl ρ * (E' * (PofC ρ e ω Y E' - E'))))‖ ≤
      ((1 + a1 * ρ * Eb) * (1 / 2 * ae * ρ * K * ν * Zb * Wb) + a1 * ρ * (Pb + 2 * Eb)) * d := by
    rw [PhiT_inner_sub]
    set ΔP := PofC ρ e ω Y E - PofC ρ e ω Y E' with hΔPdef
    have h3 : ‖(E - E') * (PofC ρ e ω Y E - E) + E' * (ΔP - (E - E'))‖ ≤ d * (Pb + Eb) + Eb * (‖ΔP‖ + d) := by
      refine (norm_add_le _ _).trans (add_le_add ?_ ?_)
      · refine (norm_mul_le _ _).trans (mul_le_mul_of_nonneg_left ((norm_sub_le _ _).trans
          (add_le_add (hP _ hE₀) (hE _ hE₀))) hd0)
      · refine (norm_mul_le _ _).trans (mul_le_mul (hE _ hE'₀) ((norm_sub_le _ _).trans (le_refl _)) (norm_nonneg _) hEb)
    refine (norm_add_le _ _).trans ?_
    rw [norm_smul]
    have h4 : ‖uEl ρ * ((E - E') * (PofC ρ e ω Y E - E) + E' * (ΔP - (E - E')))‖ ≤
        ρ * (d * (Pb + Eb) + Eb * (‖ΔP‖ + d)) := (norm_uEl_mul_le _).trans (mul_le_mul_of_nonneg_left h3 hρ.le)
    have h5 : ‖e / (1 - e)‖ * ‖uEl ρ * ((E - E') * (PofC ρ e ω Y E - E) + E' * (ΔP - (E - E')))‖ ≤
        a1 * (ρ * (d * (Pb + Eb) + Eb * (‖ΔP‖ + d))) := mul_le_mul ha1 h4 (norm_nonneg _) ha10
    have h6 : ‖ΔP‖ ≤ 1 / 2 * ae * ρ * K * ν * Zb * Wb * d := hΔP
    nlinarith [mul_nonneg ha10 hρ.le, mul_nonneg (mul_nonneg ha10 hρ.le) hEb, mul_nonneg hEb hd0,
      mul_nonneg (mul_nonneg ha10 hρ.le) (mul_nonneg hEb (norm_nonneg ΔP))]
  unfold PhiT
  rw [← map_sub]
  unfold qbT
  calc ‖HopT ρ N₀ e (_ - _)‖ ≤ ‖HopT ρ N₀ e‖ * ‖(_ : S ρ) - _‖ := ContinuousLinearMap.le_opNorm _ _
    _ ≤ gH * (((1 + a1 * ρ * Eb) * (1 / 2 * ae * ρ * K * ν * Zb * Wb) + a1 * ρ * (Pb + 2 * Eb)) * d) :=
      mul_le_mul hgH hΨ (norm_nonneg _) hgH0
    _ = _ := by rw [hν]; ring

/-- **`CNums` from the numbers of the note's `grow` on the ellipse**: on the open set `U` (the ellipse in `e`), for every `e ∈ U` and
`y` within `R'` of the center `x₀(e)`: `‖B(ω_y)‖ ≤ K/ρ` (here from `|ω_y − ω_c| ≤ s|ω_c|`, `ω_c` real, `K ≥ 1/(1 − s)`),
norms `Wb, Zb, Pb, Eb` of `W, Z, P, E` on the ball, `‖e‖ ≤ ae`, `‖e/(1−e)‖ ≤ a1`, `‖H̃_e‖ ≤ gH`, `qbT ≤ q < 1`, and
`‖Φ̃(E₁) − E₁‖ < (1 − q) ε₁`. -/
theorem cnums_of_numbers {N₀ : ℕ} {U : Set ℂ} {x₀ : ℂ → S ρ × ℂ} {E₁ : S ρ} {ε₁ q R' K Wb Zb Pb Eb gH ae a1 s : ℝ}
    {ωc : ℝ} (hU : IsOpen U) (hx : DifferentiableOn ℂ x₀ U) (hgood : ∀ e ∈ U, Good N₀ e (x₀ e).2) (hε : 0 < ε₁)
    (hq0 : 0 ≤ q) (hq1 : q < 1) (hR : 0 < R') (hωc : ωc ≠ 0) (hs : s < 1) (hK : 1 / (1 - s) ≤ K)
    (hω : ∀ e ∈ U, ‖(x₀ e).2 - (ωc : ℂ)‖ + R' ≤ s * |ωc|)
    (hqb : qbT ρ gH ae a1 K Wb Zb Pb Eb ε₁ ≤ q) (hae : ∀ e ∈ U, ‖e‖ ≤ ae) (ha1 : ∀ e ∈ U, ‖e / (1 - e)‖ ≤ a1)
    (hgH : ∀ e ∈ U, ‖HopT ρ N₀ e‖ ≤ gH)
    (hbd : ∀ e ∈ U, ∀ y : S ρ × ℂ, dist y (x₀ e) < R' →
      (∀ E ∈ closedBall E₁ ε₁, ‖Wof ρ y.1 E‖ ≤ Wb) ∧ (∀ E ∈ closedBall E₁ ε₁, ‖Zof ρ y.2 y.1 E‖ ≤ Zb) ∧
        (∀ E ∈ closedBall E₁ ε₁, ‖PofC ρ e y.2 y.1 E‖ ≤ Pb) ∧ (∀ E ∈ closedBall E₁ ε₁, ‖E‖ ≤ Eb))
    (hres : ∀ e ∈ U, ∀ y : S ρ × ℂ, dist y (x₀ e) < R' → ‖PhiT ρ N₀ e y.2 y.1 E₁ - E₁‖ < (1 - q) * ε₁) :
    CNums N₀ U x₀ E₁ ε₁ q R' := by
  have hρ : 0 < ρ := Fact.out
  refine ⟨hU, hx, hgood, hε, hq0, hq1, hR, fun e he y hy => ?_, hres⟩
  have hB : ‖Bop ρ 0 y.2‖ ≤ K / ρ := by
    have h1 : ‖y.2 - (ωc : ℂ)‖ ≤ s * |ωc| := by
      have : ‖y.2 - (x₀ e).2‖ < R' := by
        have h := hy
        rw [dist_eq_norm, Prod.norm_def, max_lt_iff] at h
        simpa using h.2
      calc ‖y.2 - (ωc : ℂ)‖ ≤ ‖y.2 - (x₀ e).2‖ + ‖(x₀ e).2 - (ωc : ℂ)‖ := norm_sub_le_norm_sub_add_norm_sub _ _ _
        _ ≤ s * |ωc| := by linarith [hω e he]
    have := norm_Bop_near (ρ := ρ) hωc hs h1
    refine this.trans ?_
    calc 1 / ρ * (1 / (1 - s)) ≤ 1 / ρ * K := mul_le_mul_of_nonneg_left hK (by positivity)
      _ = K / ρ := by ring
  obtain ⟨hW, hZ, hP, hE⟩ := hbd e he y hy
  refine LipschitzOnWith.of_dist_le_mul fun E hE₀ E' hE'₀ => ?_
  rw [Real.coe_toNNReal q hq0, dist_eq_norm, dist_eq_norm]
  exact (lip_PhiT hε.le hB hW hZ hP hE (hae e he) (ha1 e he) (hgH e he) E hE₀ E' hE'₀).trans
    (mul_le_mul_of_nonneg_right hqb (norm_nonneg _))

/-- **`Good` on the ellipse from the program's checks**: `|ω(e) − ω_c| < |ω_c|` with `ω_c` real, `|e| < 1` and `Re e > −1/(2N₀+1)`. -/
theorem good_of_numbers {N₀ : ℕ} {U : Set ℂ} {x₀ : ℂ → S ρ × ℂ} {ωc s R' : ℝ} (hs : s < 1) (hR : 0 < R')
    (hω : ∀ e ∈ U, ‖(x₀ e).2 - (ωc : ℂ)‖ + R' ≤ s * |ωc|)
    (hlow : ∀ e ∈ U, ‖e‖ < 1 ∧ -(1 / (2 * (N₀ : ℝ) + 1)) < e.re) : ∀ e ∈ U, Good N₀ e (x₀ e).2 := by
  intro e he
  have h1 := hω e he
  have hωc : 0 < |ωc| := by
    by_contra hc
    have : |ωc| = 0 := le_antisymm (not_lt.1 hc) (abs_nonneg _)
    nlinarith [norm_nonneg ((x₀ e).2 - (ωc : ℂ))]
  have hre : ((x₀ e).2).re ≠ 0 := by
    intro h0
    have h2 : |ωc| ≤ ‖(x₀ e).2 - (ωc : ℂ)‖ := by
      have := Complex.abs_re_le_norm ((x₀ e).2 - (ωc : ℂ))
      simpa [h0, abs_sub_comm] using this
    nlinarith
  exact good_of_re hre (hlow e he).1 (hlow e he).2

end DSS.NKLipT
