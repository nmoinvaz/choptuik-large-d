import DSS.NKConcrete
import DSS.NKParity

/-!
# The concrete certificates, with no parity hypothesis (proof/FORMAL.md row 62; #1329)

* `certificate_final`: `NKConcrete.certificate_concrete` with `ParityPres` proved (`NKParity.parityPres`).
* `hasFDerivAt_Fodd_zero`: at `e = 0` (D = ∞) `F` is differentiable at every `x` with `Re ω ≠ 0`, **with no contraction
  hypothesis** (the field is `E = Y²/2`), and the derivative is the note's (`NKMap.hasFDerivAt_Fmap_zero`).
* `certificate_inf_final`: the D = ∞ certificate of `nk_cert.py` for the concrete `F 0`: exactly one zero in the ball of
  radius `inf.r`, given the stored numbers `R, Z, C` of §5 (`‖X F‖ ≤ R`, `‖1 − X F′‖ ≤ Z`, the third bound) and
  `X = 1 + finite rank`, and `r < |Re ω̄|` (the ball stays where `A(ω)` is bounded: `ω̄ = 3.82`, `r = 1.4 × 10⁻¹⁸`).
-/

namespace DSS.NKFinal

open Metric Set Filter Topology DSS.NKCert DSS.NKBox DSS.NKNumbers DSS.NKStored DSS.NKCertificate DSS.NKAlgebra
  DSS.NKConcrete

variable {ρ : ℝ} [Fact (0 < ρ)]

/-- **The certificate for every real D ≥ 200 and D = ∞**, for the map `F` of §2, §3 and §6 on `𝒜₁ × ℂ`. -/
theorem certificate_final
    (x₁ x₂ x₃ x₄ : ℝ → EOdd ρ) (X₁ X₂ X₃ X₄ : ℝ → EOdd ρ →L[ℂ] EOdd ρ)
    (h₁ : BoxHyp (fun e => parityPres e) (Icc 0 (1 / 2000)) x₁ X₁ (box1.R : ℝ) box1.Z box1.C box1.r)
    (h₂ : BoxHyp (fun e => parityPres e) (Icc (1 / 2000) (13 / 10000)) x₂ X₂ (box2.R : ℝ) box2.Z box2.C box2.r)
    (h₃ : BoxHyp (fun e => parityPres e) (Icc (13 / 10000) (21 / 6250)) x₃ X₃ (box3.R : ℝ) box3.Z box3.C box3.r)
    (h₄ : BoxHyp (fun e => parityPres e) (Icc (21 / 6250) (1 / 198)) x₄ X₄ (box4.R : ℝ) box4.Z box4.C box4.r)
    (c₁ : ContinuousOn x₁ (Icc 0 (1 / 2000)) ∧ ContinuousOn X₁ (Icc 0 (1 / 2000)))
    (c₂ : ContinuousOn x₂ (Icc (1 / 2000) (13 / 10000)) ∧ ContinuousOn X₂ (Icc (1 / 2000) (13 / 10000)))
    (c₃ : ContinuousOn x₃ (Icc (13 / 10000) (21 / 6250)) ∧ ContinuousOn X₃ (Icc (13 / 10000) (21 / 6250)))
    (c₄ : ContinuousOn x₄ (Icc (21 / 6250) (1 / 198)) ∧ ContinuousOn X₄ (Icc (21 / 6250) (1 / 198)))
    (j₁₂ : dist (x₁ (1 / 2000)) (x₂ (1 / 2000)) ≤ delta12)
    (j₂₃ : dist (x₂ (13 / 10000)) (x₃ (13 / 10000)) ≤ delta23)
    (j₃₄ : dist (x₃ (21 / 6250)) (x₄ (21 / 6250)) ≤ delta34) :
    ∃ z : ℝ → EOdd ρ, ContinuousOn z (Icc 0 (1 / 198)) ∧ IsPreconnected (z '' Icc 0 (1 / 198)) ∧
      Fodd ρ 0 (parityPres 0) (z 0) = 0 ∧
        ∀ D : ℝ, 200 ≤ D → Fodd ρ (1 / (D - 2)) (parityPres _) (z (1 / (D - 2))) = 0 := by
  obtain ⟨z, h1, h2, -, -, -, -, h3, h4⟩ := certificate_concrete (fun e => parityPres e) x₁ x₂ x₃ x₄ X₁ X₂ X₃ X₄
    h₁ h₂ h₃ h₄ c₁ c₂ c₃ c₄ j₁₂ j₂₃ j₃₄
  exact ⟨z, h1, h2, h3, h4⟩

/-- At `e = 0` no contraction hypothesis is needed: `F` is differentiable wherever `Re ω ≠ 0`. -/
theorem hasFDerivAt_Fodd_zero {x : EOdd ρ} (hω : (thetaX ρ (x : XP ρ)).2.re ≠ 0) :
    HasFDerivAt (Fodd ρ 0 (parityPres 0)) (dFodd (fun e => parityPres e) 0 x) x := by
  obtain ⟨L, hL, -⟩ := hasFDerivAt_Fmap_zero ρ (thetaX ρ (x : XP ρ)) hω
  have h1 := hasFDerivAt_Fx ρ hL
  obtain ⟨LV, hLV, -⟩ := hasFDerivAt_subtype (V := Xodd ρ) (isClosed_Xodd ρ) x.2 h1 (parityPres 0)
  exact hLV.differentiableAt.hasFDerivAt

/-- **The D = ∞ certificate for the concrete `F 0`.** -/
theorem certificate_inf_final (x₀ : EOdd ρ) (X : EOdd ρ →L[ℂ] EOdd ρ)
    (hr : (inf.r : ℝ) < |(thetaX ρ (x₀ : XP ρ)).2.re|)
    (hid : IdPlusFinRank X)
    (hres : ‖X (Fodd ρ 0 (parityPres 0) x₀)‖ ≤ (inf.R : ℝ))
    (hcon : ‖ContinuousLinearMap.id ℂ (EOdd ρ) - X ∘L dFodd (fun e => parityPres e) 0 x₀‖ ≤ inf.Z)
    (hcur : ∀ x ∈ closedBall x₀ (inf.r : ℝ),
      ‖X ∘L (dFodd (fun e => parityPres e) 0 x - dFodd (fun e => parityPres e) 0 x₀)‖ ≤ inf.C * ‖x - x₀‖) :
    ∃! x, x ∈ closedBall x₀ (inf.r : ℝ) ∧ Fodd ρ 0 (parityPres 0) x = 0 := by
  refine certificate_inf (𝕜 := ℂ) (E := EOdd ρ) (F := Fodd ρ 0 (parityPres 0))
    (F' := dFodd (fun e => parityPres e) 0) (X := X) (x₀ := x₀) ?_
  refine ⟨hid, fun x hx => ?_, hres, hcon, hcur⟩
  have hd : dist x x₀ ≤ inf.r := hx
  have h1 : ‖(thetaX ρ (x : XP ρ)).2 - (thetaX ρ (x₀ : XP ρ)).2‖ ≤ inf.r := by
    have h2 : ‖(x : XP ρ) - (x₀ : XP ρ)‖ ≤ inf.r := by simpa [dist_eq_norm] using hd
    have h3 := norm_XP ρ ((x : XP ρ) - (x₀ : XP ρ))
    have h4 : thetaX ρ ((x : XP ρ) - (x₀ : XP ρ)) = thetaX ρ (x : XP ρ) - thetaX ρ (x₀ : XP ρ) := map_sub _ _ _
    rw [h4, Prod.fst_sub, Prod.snd_sub] at h3
    nlinarith [norm_nonneg ((thetaX ρ (x : XP ρ)).1 - (thetaX ρ (x₀ : XP ρ)).1), norm_nonneg ((thetaX ρ (x : XP ρ)).2 -
      (thetaX ρ (x₀ : XP ρ)).2)]
  have h5 : |(thetaX ρ (x₀ : XP ρ)).2.re| - |(thetaX ρ (x : XP ρ)).2.re| ≤ ‖(thetaX ρ (x : XP ρ)).2 -
      (thetaX ρ (x₀ : XP ρ)).2‖ := by
    have := Complex.abs_re_le_norm ((thetaX ρ (x : XP ρ)).2 - (thetaX ρ (x₀ : XP ρ)).2)
    rw [Complex.sub_re] at this
    calc _ ≤ |(thetaX ρ (x₀ : XP ρ)).2.re - (thetaX ρ (x : XP ρ)).2.re| := abs_sub_abs_le_abs_sub _ _
      _ = |(thetaX ρ (x : XP ρ)).2.re - (thetaX ρ (x₀ : XP ρ)).2.re| := abs_sub_comm _ _
      _ ≤ _ := this
  have hω : (thetaX ρ (x : XP ρ)).2.re ≠ 0 := by
    intro h0; rw [h0] at h5; simp at h5; linarith
  exact (hasFDerivAt_Fodd_zero hω).hasFDerivWithinAt

end DSS.NKFinal
