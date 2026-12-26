import DSS.NKBoxLocal
import DSS.NKCertLocal

/-!
# One box: a branch of unique smooth real zeros from `BoxHypL` (#1329, leanbind)

`boxHypL_branch_smooth`: `BoxHypL` (the hypotheses of one box in the form the numbers give) with the two inequalities of Lemma 2
(`Closes`), a center and an inverse continuous in `e`, a real center (`reflOdd`) and `r` below `|Re ω|` give one continuous `z` on `P` that
is the unique zero of `F e` in the ball of radius `r` about `x₀ e` for every `e ∈ P`, with every `z e` a real, smooth solution.
The single-box counterpart of `NKFinalSmooth.certificate_real_smooth` for any box, not the four of the stored numbers.
-/

set_option linter.unusedSectionVars false

namespace DSS.NKBindOne

open Metric Set DSS.NKAlgebra DSS.NKConcrete DSS.NKCert DSS.NKBox DSS.NKReal DSS.NKFieldWF DSS.NKFinalReal
  DSS.NKFinalSmooth DSS.NKBoxLocal DSS.NKCertificate

variable {ρ : ℝ} [Fact (0 < ρ)]

theorem boxHypL_branch_smooth {P : Set ℝ} {x₀ : ℝ → EOdd ρ} {X : ℝ → EOdd ρ →L[ℂ] EOdd ρ} {R Z C r : ℝ}
    (h : BoxHypL P x₀ X R Z C r) (hc : Closes R Z C r) (hx : ContinuousOn x₀ P) (hX : ContinuousOn X P)
    (hreal : ∀ e ∈ P, reflOdd (x₀ e) = x₀ e) (hgap : ∀ e ∈ P, r < |(thetaX ρ (x₀ e : XP ρ)).2.re|) :
    ∃ z : ℝ → EOdd ρ, ContinuousOn z P ∧ IsBranch (fun e => Fodd ρ e (parityPres e)) P x₀ r z ∧
      ∀ e ∈ P, RealSolution ρ e (z e) ∧ SmoothSol ρ e (z e) := by
  have hB := h.toBoxHyp hgap
  obtain ⟨z, hz, hzc⟩ := box_branch' (𝕜 := ℂ) hB.boxEncl hc hx hX hB.local_cont
  exact ⟨z, hzc, hz, boxHypL_smooth h hz hreal hgap⟩

end DSS.NKBindOne
