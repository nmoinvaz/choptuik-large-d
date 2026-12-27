import DSS.NKFiveCert
import DSS.NKFiveNums

/-!
# The certificate for every real D ≥ 175: five boxes (proof/A_all.md §7, "The fifth box"; proof/FORMAL.md rows 106 to 108; #1329)

With `e = 1/(D − 2)`, the real `D ≥ 175` and `D = ∞` are `e ∈ [0, 1/173]`. The four boxes of `NKFinalSmooth` cover `[0, 1/198]`;
the fifth box is `e ∈ [1/198, 1/173]`, `D` from 200 down to 175 (`nk_box5.json`, `box5` of `NKStored`), joined to box 4 at
`e = 1/198` by the stored distance `delta45` of the centers (4.12×10⁻²⁵, `proof/A_all_box5_review.md`; `delta45_joined`).

`certificate5_poly_numbers_smooth` is `NKFinalSmooth.certificate_poly_numbers_smooth` with the fifth box added, proved by
`NKFiveCert.certificate_poly_numbers_smooth_chain` for the five stored boxes. `certificate5_poly_numbers_smooth_D` is the same
in `D`. The hypotheses are those of the four-box theorem, one more box of each kind: `BoxHypN` (the numbers `R, Z, C`, the
enclosures of the program), the ω lists of the centers (stored, `omega5`), the real coefficients, and the `Y` part of the
distance of the centers at `e = 1/198` (`yGap45`), a hypothesis as for the other joins. `box5.R` is the printed `R` plus one unit;
Lean's larger `τ` does not raise it (`NKBoxNumbers.b5_R_val_le`, from the per-node numbers `nk_box_numbers5.json`), and the `Y` part of
the distance, `yDist45` of `NKBoxNumbers`, is below `yBudget45` (`yDist45_le`), the budget that `yGap45` is stated with.
-/

set_option linter.unusedSectionVars false

namespace DSS.NKFive

open Metric Set DSS.NKAlgebra DSS.NKConcrete DSS.NKCert DSS.NKBox DSS.NKStored DSS.NKNumbers DSS.NKCertificate DSS.NKReal
  DSS.NKFieldWF DSS.NKFinalReal DSS.NKFinalSmooth DSS.NKCenters DSS.NKCenterData

variable {ρ : ℝ} [Fact (0 < ρ)]

theorem box_r_lt_one5 : box1.r < 1 ∧ box2.r < 1 ∧ box3.r < 1 ∧ box4.r < 1 ∧ box5.r < 1 := by decide +kernel

/-- **The certificate for every real `D ≥ 175` and `D = ∞` with polynomial centers, real zeros, `FieldWF` from numbers, and every solution
`C^∞` in `(u, θ)`**: `NKFinalReal.certificate_poly_numbers` with `SmoothSol` added to its conclusion, with five boxes. -/
theorem certificate5_poly_numbers_smooth
    (cx₁ cx₂ cx₃ cx₄ cx₅ : ℕ → EOdd ρ) (K₁ K₂ K₃ K₄ K₅ : ℕ) (cX₁ cX₂ cX₃ cX₄ cX₅ : ℕ → EOdd ρ →L[ℂ] EOdd ρ)
    (hω₁ : ∀ k < omega1.length, omegaR (cx₁ k) = ((omega1.getD k 0 : ℚ) : ℂ))
    (hω₂ : ∀ k < omega2.length, omegaR (cx₂ k) = ((omega2.getD k 0 : ℚ) : ℂ))
    (hω₃ : ∀ k < omega3.length, omegaR (cx₃ k) = ((omega3.getD k 0 : ℚ) : ℂ))
    (hω₄ : ∀ k < omega4.length, omegaR (cx₄ k) = ((omega4.getD k 0 : ℚ) : ℂ))
    (hω₅ : ∀ k < omega5.length, omegaR (cx₅ k) = ((omega5.getD k 0 : ℚ) : ℂ))
    (hr₁ : ∀ k, reflOdd (cx₁ k) = cx₁ k) (hr₂ : ∀ k, reflOdd (cx₂ k) = cx₂ k)
    (hr₃ : ∀ k, reflOdd (cx₃ k) = cx₃ k) (hr₄ : ∀ k, reflOdd (cx₄ k) = cx₄ k)
    (hr₅ : ∀ k, reflOdd (cx₅ k) = cx₅ k)
    (h₁ : BoxHypN (Icc 0 (1 / 2000)) (chebPoly omega1.length cx₁ 0 (1 / 2000))
      (chebPoly K₁ cX₁ 0 (1 / 2000)) (box1.R : ℝ) box1.Z box1.C box1.r)
    (h₂ : BoxHypN (Icc (1 / 2000) (13 / 10000)) (chebPoly omega2.length cx₂ (1 / 2000) (13 / 10000))
      (chebPoly K₂ cX₂ (1 / 2000) (13 / 10000)) (box2.R : ℝ) box2.Z box2.C box2.r)
    (h₃ : BoxHypN (Icc (13 / 10000) (21 / 6250)) (chebPoly omega3.length cx₃ (13 / 10000) (21 / 6250))
      (chebPoly K₃ cX₃ (13 / 10000) (21 / 6250)) (box3.R : ℝ) box3.Z box3.C box3.r)
    (h₄ : BoxHypN (Icc (21 / 6250) (1 / 198)) (chebPoly omega4.length cx₄ (21 / 6250) (1 / 198))
      (chebPoly K₄ cX₄ (21 / 6250) (1 / 198)) (box4.R : ℝ) box4.Z box4.C box4.r)
    (h₅ : BoxHypN (Icc (1 / 198) (1 / 173)) (chebPoly omega5.length cx₅ (1 / 198) (1 / 173))
      (chebPoly K₅ cX₅ (1 / 198) (1 / 173)) (box5.R : ℝ) box5.Z box5.C box5.r)
    (yGap12 : ‖(thetaX ρ ((chebPoly omega1.length cx₁ 0 (1 / 2000) (1 / 2000) : EOdd ρ) : XP ρ)).1 -
      (thetaX ρ ((chebPoly omega2.length cx₂ (1 / 2000) (13 / 10000) (1 / 2000) : EOdd ρ) : XP ρ)).1‖ ≤ yBudget12)
    (yGap23 : ‖(thetaX ρ ((chebPoly omega2.length cx₂ (1 / 2000) (13 / 10000) (13 / 10000) : EOdd ρ) : XP ρ)).1 -
      (thetaX ρ ((chebPoly omega3.length cx₃ (13 / 10000) (21 / 6250) (13 / 10000) : EOdd ρ) : XP ρ)).1‖ ≤ yBudget23)
    (yGap34 : ‖(thetaX ρ ((chebPoly omega3.length cx₃ (13 / 10000) (21 / 6250) (21 / 6250) : EOdd ρ) : XP ρ)).1 -
      (thetaX ρ ((chebPoly omega4.length cx₄ (21 / 6250) (1 / 198) (21 / 6250) : EOdd ρ) : XP ρ)).1‖ ≤ yBudget34)
    (yGap45 : ‖(thetaX ρ ((chebPoly omega4.length cx₄ (21 / 6250) (1 / 198) (1 / 198) : EOdd ρ) : XP ρ)).1 -
      (thetaX ρ ((chebPoly omega5.length cx₅ (1 / 198) (1 / 173) (1 / 198) : EOdd ρ) : XP ρ)).1‖ ≤ yBudget45) :
    ∃ z : ℝ → EOdd ρ, ContinuousOn z (Icc 0 (1 / 173)) ∧ IsPreconnected (z '' Icc 0 (1 / 173)) ∧
      UniqueZero (Fodd ρ 0 (parityPres 0)) (chebPoly omega1.length cx₁ 0 (1 / 2000) 0) (box1.r : ℝ) (z 0) ∧
      ∀ e ∈ Icc (0 : ℝ) (1 / 173), RealSolution ρ e (z e) ∧ SmoothSol ρ e (z e) := by
  obtain ⟨hb1, hb2, hb3, hb4, hb5⟩ := box_r_lt_one5
  exact certificate_poly_numbers_smooth_chain 5
    (fun i => ([0, 1 / 2000, 13 / 10000, 21 / 6250, 1 / 198, 1 / 173] : List ℝ).getD i 0)
    (fun i => [box1, box2, box3, box4, box5].getD i box1)
    (fun i => [delta12, delta23, delta34, delta45].getD i 0) (fun i => [gap12, gap23, gap34, gap45].getD i 0)
    (fun i => [omega1, omega2, omega3, omega4, omega5].getD i [])
    (fun i => [cx₁, cx₂, cx₃, cx₄, cx₅].getD i cx₁) (fun i => [K₁, K₂, K₃, K₄, K₅].getD i 0)
    (fun i => [cX₁, cX₂, cX₃, cX₄, cX₅].getD i cX₁)
    (fun i hi => by interval_cases i <;> norm_num)
    (fun i hi => by interval_cases i; exacts [box1_check, box2_check, box3_check, box4_check, box5_check])
    (fun i hi => by
      have : i < 4 := by omega
      interval_cases i; exacts [delta12_joined, delta23_joined, delta34_joined, delta45_joined])
    (fun i hi => by interval_cases i; exacts [hb1, hb2, hb3, hb4, hb5])
    (fun i hi => by interval_cases i; exacts [floor1, floor2, floor3, floor4, floor5])
    (fun i hi => by
      have : i < 4 := by omega
      interval_cases i; exacts [omega_gap12, omega_gap23, omega_gap34, omega_gap45])
    (fun i hi => by interval_cases i; exacts [hω₁, hω₂, hω₃, hω₄, hω₅])
    (fun i hi => by interval_cases i; exacts [hr₁, hr₂, hr₃, hr₄, hr₅])
    (fun i hi => by interval_cases i; exacts [h₁, h₂, h₃, h₄, h₅])
    (fun i hi => by
      have : i < 4 := by omega
      interval_cases i; exacts [yGap12, yGap23, yGap34, yGap45])
    (by norm_num)

/-- **The same for every real `D ≥ 175` and `D = ∞`, in `D`**: the zero at `e = 1/(D − 2)` is a real solution and `C^∞`
for every `D ≥ 175`, and the zero at `e = 0` (`D = ∞`) is the unique zero in the ball of box 1. -/
theorem certificate5_poly_numbers_smooth_D
    (cx₁ cx₂ cx₃ cx₄ cx₅ : ℕ → EOdd ρ) (K₁ K₂ K₃ K₄ K₅ : ℕ) (cX₁ cX₂ cX₃ cX₄ cX₅ : ℕ → EOdd ρ →L[ℂ] EOdd ρ)
    (hω₁ : ∀ k < omega1.length, omegaR (cx₁ k) = ((omega1.getD k 0 : ℚ) : ℂ))
    (hω₂ : ∀ k < omega2.length, omegaR (cx₂ k) = ((omega2.getD k 0 : ℚ) : ℂ))
    (hω₃ : ∀ k < omega3.length, omegaR (cx₃ k) = ((omega3.getD k 0 : ℚ) : ℂ))
    (hω₄ : ∀ k < omega4.length, omegaR (cx₄ k) = ((omega4.getD k 0 : ℚ) : ℂ))
    (hω₅ : ∀ k < omega5.length, omegaR (cx₅ k) = ((omega5.getD k 0 : ℚ) : ℂ))
    (hr₁ : ∀ k, reflOdd (cx₁ k) = cx₁ k) (hr₂ : ∀ k, reflOdd (cx₂ k) = cx₂ k)
    (hr₃ : ∀ k, reflOdd (cx₃ k) = cx₃ k) (hr₄ : ∀ k, reflOdd (cx₄ k) = cx₄ k)
    (hr₅ : ∀ k, reflOdd (cx₅ k) = cx₅ k)
    (h₁ : BoxHypN (Icc 0 (1 / 2000)) (chebPoly omega1.length cx₁ 0 (1 / 2000))
      (chebPoly K₁ cX₁ 0 (1 / 2000)) (box1.R : ℝ) box1.Z box1.C box1.r)
    (h₂ : BoxHypN (Icc (1 / 2000) (13 / 10000)) (chebPoly omega2.length cx₂ (1 / 2000) (13 / 10000))
      (chebPoly K₂ cX₂ (1 / 2000) (13 / 10000)) (box2.R : ℝ) box2.Z box2.C box2.r)
    (h₃ : BoxHypN (Icc (13 / 10000) (21 / 6250)) (chebPoly omega3.length cx₃ (13 / 10000) (21 / 6250))
      (chebPoly K₃ cX₃ (13 / 10000) (21 / 6250)) (box3.R : ℝ) box3.Z box3.C box3.r)
    (h₄ : BoxHypN (Icc (21 / 6250) (1 / 198)) (chebPoly omega4.length cx₄ (21 / 6250) (1 / 198))
      (chebPoly K₄ cX₄ (21 / 6250) (1 / 198)) (box4.R : ℝ) box4.Z box4.C box4.r)
    (h₅ : BoxHypN (Icc (1 / 198) (1 / 173)) (chebPoly omega5.length cx₅ (1 / 198) (1 / 173))
      (chebPoly K₅ cX₅ (1 / 198) (1 / 173)) (box5.R : ℝ) box5.Z box5.C box5.r)
    (yGap12 : ‖(thetaX ρ ((chebPoly omega1.length cx₁ 0 (1 / 2000) (1 / 2000) : EOdd ρ) : XP ρ)).1 -
      (thetaX ρ ((chebPoly omega2.length cx₂ (1 / 2000) (13 / 10000) (1 / 2000) : EOdd ρ) : XP ρ)).1‖ ≤ yBudget12)
    (yGap23 : ‖(thetaX ρ ((chebPoly omega2.length cx₂ (1 / 2000) (13 / 10000) (13 / 10000) : EOdd ρ) : XP ρ)).1 -
      (thetaX ρ ((chebPoly omega3.length cx₃ (13 / 10000) (21 / 6250) (13 / 10000) : EOdd ρ) : XP ρ)).1‖ ≤ yBudget23)
    (yGap34 : ‖(thetaX ρ ((chebPoly omega3.length cx₃ (13 / 10000) (21 / 6250) (21 / 6250) : EOdd ρ) : XP ρ)).1 -
      (thetaX ρ ((chebPoly omega4.length cx₄ (21 / 6250) (1 / 198) (21 / 6250) : EOdd ρ) : XP ρ)).1‖ ≤ yBudget34)
    (yGap45 : ‖(thetaX ρ ((chebPoly omega4.length cx₄ (21 / 6250) (1 / 198) (1 / 198) : EOdd ρ) : XP ρ)).1 -
      (thetaX ρ ((chebPoly omega5.length cx₅ (1 / 198) (1 / 173) (1 / 198) : EOdd ρ) : XP ρ)).1‖ ≤ yBudget45) :
    ∃ z : ℝ → EOdd ρ,
      UniqueZero (Fodd ρ 0 (parityPres 0)) (chebPoly omega1.length cx₁ 0 (1 / 2000) 0) (box1.r : ℝ) (z 0) ∧
      (RealSolution ρ 0 (z 0) ∧ SmoothSol ρ 0 (z 0)) ∧
      ∀ D : ℝ, 175 ≤ D → RealSolution ρ (1 / (D - 2)) (z (1 / (D - 2))) ∧ SmoothSol ρ (1 / (D - 2)) (z (1 / (D - 2))) := by
  obtain ⟨z, -, -, hz0, hz⟩ := certificate5_poly_numbers_smooth cx₁ cx₂ cx₃ cx₄ cx₅ K₁ K₂ K₃ K₄ K₅ cX₁ cX₂ cX₃ cX₄ cX₅
    hω₁ hω₂ hω₃ hω₄ hω₅ hr₁ hr₂ hr₃ hr₄ hr₅ h₁ h₂ h₃ h₄ h₅ yGap12 yGap23 yGap34 yGap45
  exact ⟨z, hz0, hz 0 ⟨le_rfl, by norm_num⟩, fun D hD => hz _ (DSS.NKFiveNums.cover5 hD)⟩

end DSS.NKFive
