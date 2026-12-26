import DSS.NKFinalReal
import DSS.NKEfixIFT

/-!
# The certificate with smooth solutions (proof/FORMAL.md rows 73 to 75; #1329)

`certificate_real_smooth` is `NKReal.certificate_real` with `BoxHypN` (the numbers of `FieldNumsAt`) in place of `BoxHyp`, and the
solution at every `e ∈ [0, 1/198]` is also `C^∞` in `(u, θ)` for `|u| < s < ρ`: `y, E, c, z, cz` (`SmoothSol`). The `q < 1` of
`NKEfixIFT.efixReg_of_contraction` at the zero is derived from the numbers of `FieldNumsAt` (`zero_q_of_numbers`; the zero lies in the
ball of the numbers, `‖B(ω)‖ ≤ K/ρ` gives `K ≥ 1`: `one_div_le_norm_Bop`).
-/

set_option linter.unusedSectionVars false

namespace DSS.NKFinalSmooth

open Metric Set DSS.NKAlgebra DSS.NKConcrete DSS.NKCert DSS.NKBox DSS.NKStored DSS.NKNumbers DSS.NKCertificate DSS.NKReal
  DSS.NKFieldWF DSS.NKFinalReal DSS.NKCenters DSS.NKCenterData

local notation "C∞" => ((⊤ : ℕ∞) : WithTop ℕ∞)

variable {ρ : ℝ} [Fact (0 < ρ)]

/-- `‖B(ω)‖ ≥ 1/ρ`: it sends `u` to `1`. -/
theorem one_div_le_norm_Bop {ω : ℂ} (hω : ω.re ≠ 0) : 1 / ρ ≤ ‖Bop ρ 0 ω‖ := by
  have hρ : 0 < ρ := Fact.out
  have hu : ‖uEl ρ‖ = ρ := by
    unfold uEl
    rw [Alg.norm_ofFin, Fin1.norm_single]
    simp [wt_apply]
  have h1 : Alg.coef (0, 0) (Bop ρ 0 ω (uEl ρ)) = 1 := by
    rw [coef_Bop ρ 0 ω hω]
    unfold uEl
    simp [Alg.coef_coe, Fin1.cf_single]
  have h2 := Alg.sum_le_norm (Bop ρ 0 ω (uEl ρ)) {((0 : ℕ), (0 : ℤ))}
  rw [Finset.sum_singleton, h1] at h2
  simp only [norm_one, wt_apply, pow_zero, mul_one] at h2
  have h3 := ContinuousLinearMap.le_opNorm (Bop ρ 0 ω) (uEl ρ)
  rw [hu] at h3
  rw [div_le_iff₀ hρ]
  nlinarith

/-- **The conclusion for one real zero**: `(Y, ω)` with `ω ≠ 0` such that `y, E, c, z, cz` have `Σ |f_{jμ}| s^j (1+|μ|)^k < ∞` for every `k` and are `C^∞`
in `(u, θ)` for `|u| < s < ρ`, for every `s < ρ`. -/
def SmoothSol (ρ : ℝ) [Fact (0 < ρ)] (e : ℝ) (x : EOdd ρ) : Prop :=
  ∃ (ω : ℝ) (Y : S ρ), ω ≠ 0 ∧ thetaX ρ (x : XP ρ) = (Y, (ω : ℂ)) ∧ ∀ s : ℝ, 0 < s → s < ρ →
    ∀ f ∈ ({Y, Efix ρ e (ω : ℂ) Y, cOf ρ (Efix ρ e (ω : ℂ) Y), Zof ρ (ω : ℂ) Y (Efix ρ e (ω : ℂ) Y),
      Gof ρ (ω : ℂ) Y (Efix ρ e (ω : ℂ) Y)} : Set (S ρ)),
      (∀ k : ℕ, WFin s k f) ∧ ContDiffOn ℝ C∞ (fun q : ℝ × ℝ => (evT (q.1 : ℂ) q.2 f).re) {q : ℝ × ℝ | |q.1| < s}

/-- **Every zero of a box branch is a smooth real solution.** -/
theorem boxHypN_smooth {P : Set ℝ} {x₀ : ℝ → EOdd ρ} {X : ℝ → EOdd ρ →L[ℂ] EOdd ρ} {R Z C r : ℝ}
    (h : BoxHypN P x₀ X R Z C r) {z : ℝ → EOdd ρ}
    (hz : IsBranch (fun e => Fodd ρ e (parityPres e)) P x₀ r z) (hreal : ∀ e ∈ P, reflOdd (x₀ e) = x₀ e)
    (hgap : ∀ e ∈ P, r < |(thetaX ρ (x₀ e : XP ρ)).2.re|) : ∀ e ∈ P, RealSolution ρ e (z e) ∧ SmoothSol ρ e (z e) := by
  intro e he
  have hRS := boxHyp_realSolution (h.toBoxHyp hgap) hz hreal hgap e he
  refine ⟨hRS, ?_⟩
  have hmem := (hz e he).1
  have hzero := (hz e he).2.1
  have hsub := h.sub he
  have he' : 0 ≤ e ∧ e < 1 := ⟨hsub.1, hsub.2⟩
  obtain ⟨R', E₁, ε₁, K, Wb, Zb, Pb, Eb, q, hR, hε, hq0, hq1, hqb, hbd, hres⟩ := h.nums e he
  have hdist : dist (z e) (x₀ e) ≤ r := mem_closedBall.1 hmem
  have hcoord : ‖(thetaX ρ (z e : XP ρ)).1 - (thetaX ρ (x₀ e : XP ρ)).1‖ + ‖(thetaX ρ (z e : XP ρ)).2 -
      (thetaX ρ (x₀ e : XP ρ)).2‖ ≤ r := by
    have h3 := norm_XP ρ ((z e : XP ρ) - (x₀ e : XP ρ))
    have h4 : thetaX ρ ((z e : XP ρ) - (x₀ e : XP ρ)) = thetaX ρ (z e : XP ρ) - thetaX ρ (x₀ e : XP ρ) := map_sub _ _ _
    rw [h4, Prod.fst_sub, Prod.snd_sub] at h3
    rw [← h3]
    simpa [dist_eq_norm] using hdist
  refine smooth_realSolution_q he' hRS hzero (fun ω Y hω hx => ?_)
  have hωre : (ω : ℂ).re ≠ 0 := by simpa using hω
  have hc2 := hcoord
  rw [hx] at hc2
  simp only at hc2
  have hy1 : ‖Y - (thetaX ρ (x₀ e : XP ρ)).1‖ < R' := by linarith [norm_nonneg ((ω : ℂ) - (thetaX ρ (x₀ e : XP ρ)).2)]
  have hy2 : ‖(ω : ℂ) - (thetaX ρ (x₀ e : XP ρ)).2‖ < R' := by linarith [norm_nonneg (Y - (thetaX ρ (x₀ e : XP ρ)).1)]
  obtain ⟨hB, hW, hZ, hP, hE⟩ := hbd e he (Y, (ω : ℂ)) hy1 hy2
  simp only at hB hW hZ hP hE
  have hK : 1 ≤ K := by
    have h1 := (one_div_le_norm_Bop (ρ := ρ) hωre).trans hB
    have hρ : 0 < ρ := Fact.out
    exact (div_le_div_iff_of_pos_right hρ).1 h1
  refine zero_q_of_numbers he' hε hK hq0 hq1 (hqb e he) hB hW hZ hP hE ?_
  have := hres (z e) hmem
  rwa [hx] at this

/-- **The certificate with smooth solutions**: `NKReal.certificate_real` for `BoxHypN`, and every solution `C^∞` in `(u, θ)`. -/
theorem certificate_real_smooth
    (x₁ x₂ x₃ x₄ : ℝ → EOdd ρ) (X₁ X₂ X₃ X₄ : ℝ → EOdd ρ →L[ℂ] EOdd ρ)
    (h₁ : BoxHypN (Icc 0 (1 / 2000)) x₁ X₁ (box1.R : ℝ) box1.Z box1.C box1.r)
    (h₂ : BoxHypN (Icc (1 / 2000) (13 / 10000)) x₂ X₂ (box2.R : ℝ) box2.Z box2.C box2.r)
    (h₃ : BoxHypN (Icc (13 / 10000) (21 / 6250)) x₃ X₃ (box3.R : ℝ) box3.Z box3.C box3.r)
    (h₄ : BoxHypN (Icc (21 / 6250) (1 / 198)) x₄ X₄ (box4.R : ℝ) box4.Z box4.C box4.r)
    (c₁ : ContinuousOn x₁ (Icc 0 (1 / 2000)) ∧ ContinuousOn X₁ (Icc 0 (1 / 2000)))
    (c₂ : ContinuousOn x₂ (Icc (1 / 2000) (13 / 10000)) ∧ ContinuousOn X₂ (Icc (1 / 2000) (13 / 10000)))
    (c₃ : ContinuousOn x₃ (Icc (13 / 10000) (21 / 6250)) ∧ ContinuousOn X₃ (Icc (13 / 10000) (21 / 6250)))
    (c₄ : ContinuousOn x₄ (Icc (21 / 6250) (1 / 198)) ∧ ContinuousOn X₄ (Icc (21 / 6250) (1 / 198)))
    (j₁₂ : dist (x₁ (1 / 2000)) (x₂ (1 / 2000)) ≤ delta12)
    (j₂₃ : dist (x₂ (13 / 10000)) (x₃ (13 / 10000)) ≤ delta23)
    (j₃₄ : dist (x₃ (21 / 6250)) (x₄ (21 / 6250)) ≤ delta34)
    (r₁ : ∀ e ∈ Icc (0 : ℝ) (1 / 2000), reflOdd (x₁ e) = x₁ e)
    (r₂ : ∀ e ∈ Icc (1 / 2000 : ℝ) (13 / 10000), reflOdd (x₂ e) = x₂ e)
    (r₃ : ∀ e ∈ Icc (13 / 10000 : ℝ) (21 / 6250), reflOdd (x₃ e) = x₃ e)
    (r₄ : ∀ e ∈ Icc (21 / 6250 : ℝ) (1 / 198), reflOdd (x₄ e) = x₄ e)
    (g₁ : ∀ e ∈ Icc (0 : ℝ) (1 / 2000), (box1.r : ℝ) < |(thetaX ρ (x₁ e : XP ρ)).2.re|)
    (g₂ : ∀ e ∈ Icc (1 / 2000 : ℝ) (13 / 10000), (box2.r : ℝ) < |(thetaX ρ (x₂ e : XP ρ)).2.re|)
    (g₃ : ∀ e ∈ Icc (13 / 10000 : ℝ) (21 / 6250), (box3.r : ℝ) < |(thetaX ρ (x₃ e : XP ρ)).2.re|)
    (g₄ : ∀ e ∈ Icc (21 / 6250 : ℝ) (1 / 198), (box4.r : ℝ) < |(thetaX ρ (x₄ e : XP ρ)).2.re|) :
    ∃ z : ℝ → EOdd ρ, ContinuousOn z (Icc 0 (1 / 198)) ∧ IsPreconnected (z '' Icc 0 (1 / 198)) ∧
      UniqueZero (Fodd ρ 0 (parityPres 0)) (x₁ 0) (box1.r : ℝ) (z 0) ∧
      ∀ e ∈ Icc (0 : ℝ) (1 / 198), RealSolution ρ e (z e) ∧ SmoothSol ρ e (z e) := by
  obtain ⟨z, hc, hpc, b₁, b₂, b₃, b₄, -, -⟩ := certificate_concrete (fun e => parityPres e) x₁ x₂ x₃ x₄ X₁ X₂ X₃ X₄
    (h₁.toBoxHyp g₁) (h₂.toBoxHyp g₂) (h₃.toBoxHyp g₃) (h₄.toBoxHyp g₄) c₁ c₂ c₃ c₄ j₁₂ j₂₃ j₃₄
  refine ⟨z, hc, hpc, b₁ 0 ⟨le_rfl, by norm_num⟩, fun e he => ?_⟩
  rcases le_or_gt e (1 / 2000) with h | h
  · exact boxHypN_smooth h₁ b₁ r₁ g₁ e ⟨he.1, h⟩
  rcases le_or_gt e (13 / 10000) with h' | h'
  · exact boxHypN_smooth h₂ b₂ r₂ g₂ e ⟨h.le, h'⟩
  rcases le_or_gt e (21 / 6250) with h'' | h''
  · exact boxHypN_smooth h₃ b₃ r₃ g₃ e ⟨h'.le, h''⟩
  · exact boxHypN_smooth h₄ b₄ r₄ g₄ e ⟨h''.le, he.2⟩

/-- **The certificate for every real `D ≥ 200` and `D = ∞` with polynomial centers, real zeros, `FieldWF` from numbers, and every solution
`C^∞` in `(u, θ)`**: `NKFinalReal.certificate_poly_numbers` with `SmoothSol` added to its conclusion. -/
theorem certificate_poly_numbers_smooth
    (cx₁ cx₂ cx₃ cx₄ : ℕ → EOdd ρ) (K₁ K₂ K₃ K₄ : ℕ) (cX₁ cX₂ cX₃ cX₄ : ℕ → EOdd ρ →L[ℂ] EOdd ρ)
    (hω₁ : ∀ k < omega1.length, omegaR (cx₁ k) = ((omega1.getD k 0 : ℚ) : ℂ))
    (hω₂ : ∀ k < omega2.length, omegaR (cx₂ k) = ((omega2.getD k 0 : ℚ) : ℂ))
    (hω₃ : ∀ k < omega3.length, omegaR (cx₃ k) = ((omega3.getD k 0 : ℚ) : ℂ))
    (hω₄ : ∀ k < omega4.length, omegaR (cx₄ k) = ((omega4.getD k 0 : ℚ) : ℂ))
    (hr₁ : ∀ k, reflOdd (cx₁ k) = cx₁ k) (hr₂ : ∀ k, reflOdd (cx₂ k) = cx₂ k)
    (hr₃ : ∀ k, reflOdd (cx₃ k) = cx₃ k) (hr₄ : ∀ k, reflOdd (cx₄ k) = cx₄ k)
    (h₁ : BoxHypN (Icc 0 (1 / 2000)) (chebPoly omega1.length cx₁ 0 (1 / 2000))
      (chebPoly K₁ cX₁ 0 (1 / 2000)) (box1.R : ℝ) box1.Z box1.C box1.r)
    (h₂ : BoxHypN (Icc (1 / 2000) (13 / 10000)) (chebPoly omega2.length cx₂ (1 / 2000) (13 / 10000))
      (chebPoly K₂ cX₂ (1 / 2000) (13 / 10000)) (box2.R : ℝ) box2.Z box2.C box2.r)
    (h₃ : BoxHypN (Icc (13 / 10000) (21 / 6250)) (chebPoly omega3.length cx₃ (13 / 10000) (21 / 6250))
      (chebPoly K₃ cX₃ (13 / 10000) (21 / 6250)) (box3.R : ℝ) box3.Z box3.C box3.r)
    (h₄ : BoxHypN (Icc (21 / 6250) (1 / 198)) (chebPoly omega4.length cx₄ (21 / 6250) (1 / 198))
      (chebPoly K₄ cX₄ (21 / 6250) (1 / 198)) (box4.R : ℝ) box4.Z box4.C box4.r)
    (yGap12 : ‖(thetaX ρ ((chebPoly omega1.length cx₁ 0 (1 / 2000) (1 / 2000) : EOdd ρ) : XP ρ)).1 -
      (thetaX ρ ((chebPoly omega2.length cx₂ (1 / 2000) (13 / 10000) (1 / 2000) : EOdd ρ) : XP ρ)).1‖ ≤ yBudget12)
    (yGap23 : ‖(thetaX ρ ((chebPoly omega2.length cx₂ (1 / 2000) (13 / 10000) (13 / 10000) : EOdd ρ) : XP ρ)).1 -
      (thetaX ρ ((chebPoly omega3.length cx₃ (13 / 10000) (21 / 6250) (13 / 10000) : EOdd ρ) : XP ρ)).1‖ ≤ yBudget23)
    (yGap34 : ‖(thetaX ρ ((chebPoly omega3.length cx₃ (13 / 10000) (21 / 6250) (21 / 6250) : EOdd ρ) : XP ρ)).1 -
      (thetaX ρ ((chebPoly omega4.length cx₄ (21 / 6250) (1 / 198) (21 / 6250) : EOdd ρ) : XP ρ)).1‖ ≤ yBudget34) :
    ∃ z : ℝ → EOdd ρ, ContinuousOn z (Icc 0 (1 / 198)) ∧ IsPreconnected (z '' Icc 0 (1 / 198)) ∧
      UniqueZero (Fodd ρ 0 (parityPres 0)) (chebPoly omega1.length cx₁ 0 (1 / 2000) 0) (box1.r : ℝ) (z 0) ∧
      ∀ e ∈ Icc (0 : ℝ) (1 / 198), RealSolution ρ e (z e) ∧ SmoothSol ρ e (z e) := by
  obtain ⟨hb1, hb2, hb3, hb4⟩ := box_r_lt_one
  refine certificate_real_smooth _ _ _ _ _ _ _ _ h₁ h₂ h₃ h₄
    ⟨(continuous_chebPoly _ _ _ _).continuousOn, (continuous_chebPoly _ _ _ _).continuousOn⟩
    ⟨(continuous_chebPoly _ _ _ _).continuousOn, (continuous_chebPoly _ _ _ _).continuousOn⟩
    ⟨(continuous_chebPoly _ _ _ _).continuousOn, (continuous_chebPoly _ _ _ _).continuousOn⟩
    ⟨(continuous_chebPoly _ _ _ _).continuousOn, (continuous_chebPoly _ _ _ _).continuousOn⟩
    ?_ ?_ ?_ (fun e _ => reflOdd_chebPoly _ _ hr₁ _ _ _) (fun e _ => reflOdd_chebPoly _ _ hr₂ _ _ _)
    (fun e _ => reflOdd_chebPoly _ _ hr₃ _ _ _) (fun e _ => reflOdd_chebPoly _ _ hr₄ _ _ _)
    (gap_of_floor omega1 cx₁ hω₁ (by norm_num) hb1 floor1) (gap_of_floor omega2 cx₂ hω₂ (by norm_num) hb2 floor2)
    (gap_of_floor omega3 cx₃ hω₃ (by norm_num) hb3 floor3) (gap_of_floor omega4 cx₄ hω₄ (by norm_num) hb4 floor4)
  · have := join_le _ _ yGap12 (omega_join omega1 omega2 cx₁ cx₂ hω₁ hω₂ (by norm_num : (0 : ℝ) < 1 / 2000)
      (by norm_num : (1 / 2000 : ℝ) < 13 / 10000) (omega_gap12))
    simpa [yBudget12] using this
  · have := join_le _ _ yGap23 (omega_join omega2 omega3 cx₂ cx₃ hω₂ hω₃ (by norm_num : (1 / 2000 : ℝ) < 13 / 10000)
      (by norm_num : (13 / 10000 : ℝ) < 21 / 6250) (omega_gap23))
    simpa [yBudget23] using this
  · have := join_le _ _ yGap34 (omega_join omega3 omega4 cx₃ cx₄ hω₃ hω₄ (by norm_num : (13 / 10000 : ℝ) < 21 / 6250)
      (by norm_num : (21 / 6250 : ℝ) < 1 / 198) (omega_gap34))
    simpa [yBudget34] using this

end DSS.NKFinalSmooth
