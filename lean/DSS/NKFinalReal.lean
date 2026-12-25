import DSS.NKCenters
import DSS.NKFieldWF

/-!
# The certificate for every real D ≥ 200 with real zeros, `FieldWF` replaced by numbers (proof/FORMAL.md rows 64 to 66; #1329)

`BoxHypN` is `NKConcrete.BoxHyp` with the contraction hypothesis `FieldWF` replaced by the numbers of `NKFieldWF.FieldNumsAt`
(norms of the fields on a ball, which `fieldWF_of_numbers` turns into `FieldWF`). `certificate_poly_numbers` is
`NKCenters.certificate_poly` for it: the hypotheses left are the numbers of the note (`R, Z, C, X = 1 + finite rank` for
the polynomial centers and inverses, the norms of the fields on the ball), the stored ω lists of the centers, the `Y`
parts of the three center distances (`yGap12/23/34`, not stored) and that the coefficients of the centers are real.
-/

namespace DSS.NKFinalReal

open Metric Set DSS.NKAlgebra DSS.NKConcrete DSS.NKCert DSS.NKBox DSS.NKStored DSS.NKCenterData DSS.NKNumbers
  DSS.NKCertificate DSS.NKReal DSS.NKCenters DSS.NKFieldWF

variable {ρ : ℝ} [Fact (0 < ρ)]

/-- `BoxHyp` with `FieldWF` replaced by `FieldNumsAt` at every `e`. -/
structure BoxHypN (P : Set ℝ) (x₀ : ℝ → EOdd ρ) (X : ℝ → EOdd ρ →L[ℂ] EOdd ρ) (R Z C r : ℝ) : Prop where
  sub : P ⊆ Set.Ico 0 1
  nums : ∀ e ∈ P, FieldNumsAt P e (x₀ e) r
  idfin : ∀ e ∈ P, IdPlusFinRank (X e)
  res : ∀ e ∈ P, ‖X e (Fodd ρ e (parityPres e) (x₀ e))‖ ≤ R
  contr : ∀ e ∈ P, ‖ContinuousLinearMap.id ℂ (EOdd ρ) - X e ∘L dFodd (fun e => parityPres e) e (x₀ e)‖ ≤ Z
  curv : ∀ e ∈ P, ∀ x ∈ closedBall (x₀ e) r,
    ‖X e ∘L (dFodd (fun e => parityPres e) e x - dFodd (fun e => parityPres e) e (x₀ e))‖ ≤ C * ‖x - x₀ e‖

theorem BoxHypN.toBoxHyp {P : Set ℝ} {x₀ : ℝ → EOdd ρ} {X : ℝ → EOdd ρ →L[ℂ] EOdd ρ} {R Z C r : ℝ}
    (h : BoxHypN P x₀ X R Z C r) (hgap : ∀ e ∈ P, r < |(thetaX ρ (x₀ e : XP ρ)).2.re|) :
    BoxHyp (fun e => parityPres e) P x₀ X R Z C r :=
  { sub := h.sub
    wf := fieldWF_of_numbers h.sub hgap h.nums
    idfin := h.idfin
    res := h.res
    contr := h.contr
    curv := h.curv }

/-- **The certificate for every real `D ≥ 200` and `D = ∞`, polynomial centers, real zeros, `FieldWF` from numbers.** -/
theorem certificate_poly_numbers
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
      ∀ e ∈ Icc (0 : ℝ) (1 / 198), RealSolution ρ e (z e) := by
  obtain ⟨hb1, hb2, hb3, hb4⟩ := box_r_lt_one
  exact certificate_poly cx₁ cx₂ cx₃ cx₄ K₁ K₂ K₃ K₄ cX₁ cX₂ cX₃ cX₄ hω₁ hω₂ hω₃ hω₄ hr₁ hr₂ hr₃ hr₄
    (h₁.toBoxHyp (gap_of_floor omega1 cx₁ hω₁ (by norm_num) hb1 floor1))
    (h₂.toBoxHyp (gap_of_floor omega2 cx₂ hω₂ (by norm_num) hb2 floor2))
    (h₃.toBoxHyp (gap_of_floor omega3 cx₃ hω₃ (by norm_num) hb3 floor3))
    (h₄.toBoxHyp (gap_of_floor omega4 cx₄ hω₄ (by norm_num) hb4 floor4)) yGap12 yGap23 yGap34

end DSS.NKFinalReal
