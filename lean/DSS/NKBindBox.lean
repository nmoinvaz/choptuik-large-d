import DSS.NKBindOne
import DSS.NKBindForm


/-!
# The certificate of one box as one theorem about a finite list of numbers (proof/A_all.md §7; #1329, leanbind)

`BoxNumbers` is the list of numbers of a box (rationals and lists of rationals); `BoxNumbers.Check` its inequalities.
`BoxMeaning n cx S Mat` says what the numbers bound (the trusted part: the program's ball arithmetic). `box_certificate`: from both,
for every real `e ∈ [a, b]` the center `Σ cx_k T_k(s)` has exactly one zero of `F e` in the ball of radius `r`, it is continuous in `e`,
and it is a real, smooth solution (`RealSolution`, `SmoothSol`).
-/

set_option linter.unusedSectionVars false
set_option maxHeartbeats 400000

namespace DSS.NKBindBox

open Metric Set DSS.NKAlgebra DSS.NKConcrete DSS.NKCert DSS.NKBox DSS.NKStored DSS.NKNumbers DSS.NKCertificate DSS.NKReal
  DSS.NKFieldWF DSS.NKFinalReal DSS.NKFinalSmooth DSS.NKCenters DSS.NKCenterData DSS.NKBoxLocal DSS.NKBoxCover DSS.NKBindForm
  DSS.NKBindOne DSS.NKNumbers

/-- The finite list of numbers of one box. -/
structure BoxNumbers where
  a : ℚ
  b : ℚ
  N : ℕ
  K : ℕ
  K' : ℕ
  J : ℕ
  M : ℕ
  R : ℚ
  Z : ℚ
  C : ℚ
  r : ℚ
  R' : ℚ
  η : ℚ
  y1 : List ℚ
  w1 : List ℚ
  yk : List ℚ
  wk : List ℚ
  om : List ℚ

/-- The inequalities between the numbers. -/
def BoxNumbers.Check (n : BoxNumbers) : Prop :=
  0 ≤ n.a ∧ n.a < n.b ∧ n.b < 1 ∧ 2 ≤ n.N ∧ n.N ≤ 1000 ∧ 0 < n.K' ∧ 0 < n.η ∧ n.r < n.R' ∧
  (⟨n.R, n.Z, n.C, n.r⟩ : Nums).check ∧ n.r < 1 ∧ 1 ≤ floor n.om ∧ n.om.length = n.K

variable {ρ : ℝ} [Fact (0 < ρ)]

/-- What the numbers bound. -/
structure BoxMeaning (n : BoxNumbers) (cx : ℕ → EOdd ρ) (S : Finset Co) (Mat : ℕ → Co → Co → ℂ) : Prop where
  omegas : ∀ k < n.om.length, omegaR (cx k) = ((n.om.getD k 0 : ℚ) : ℂ)
  real : ∀ k, reflOdd (cx k) = cx k
  ynorm : ∀ k < n.K, ‖yR (cx k)‖ ≤ (n.yk.getD k 0 : ℚ)
  wnorm : ∀ k < n.K, ‖omegaR (cx k)‖ ≤ (n.wk.getD k 0 : ℚ)
  Sodd : ∀ i ∈ S, OddCo i
  Srefl : ∀ i ∈ S, reflCo i ∈ S
  Mrefl : ∀ k, ∀ i ∈ S, ∀ q ∈ S, Mat k (reflCo i) (reflCo q) = starRingEnd ℂ (Mat k i q)
  nodes : ∀ i < n.N, NodeNums (Icc (n.a : ℝ) n.b) (chebPoly n.K cx n.a n.b)
    (((n.a : ℝ) + n.b) / 2 + ((n.b : ℝ) - n.a) / 2 * rnode n.N i)
    (((n.b : ℝ) - n.a) / 2 * (gapAt n.N (rnode n.N) i * (1 + n.η))) (n.y1.getD i 0) (n.w1.getD i 0)
  hy : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.yk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.η))) + n.R' ≤ n.y1.getD i 0
  hw : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.wk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.η))) + n.R' ≤ n.w1.getD i 0
  res : ∀ e ∈ Icc (n.a : ℝ) n.b, ‖XPoly n.K' S Mat n.a n.b e (Fodd ρ e (parityPres e) (chebPoly n.K cx n.a n.b e))‖ ≤ (n.R : ℝ)
  contr : ∀ e ∈ Icc (n.a : ℝ) n.b, ‖ContinuousLinearMap.id ℂ (EOdd ρ) - XPoly n.K' S Mat n.a n.b e ∘L
      dFodd (fun e => parityPres e) e (chebPoly n.K cx n.a n.b e)‖ ≤ (n.Z : ℝ)
  curv : ∀ e ∈ Icc (n.a : ℝ) n.b, ∀ x ∈ closedBall (chebPoly n.K cx n.a n.b e) (n.r : ℝ),
    ‖XPoly n.K' S Mat n.a n.b e ∘L (dFodd (fun e => parityPres e) e x - dFodd (fun e => parityPres e) e (chebPoly n.K cx n.a n.b e))‖ ≤
      (n.C : ℝ) * ‖x - chebPoly n.K cx n.a n.b e‖

theorem box_certificate (n : BoxNumbers) (hn : n.Check) (cx : ℕ → EOdd ρ) (S : Finset Co) (Mat : ℕ → Co → Co → ℂ)
    (hm : BoxMeaning n cx S Mat) :
    ∃ z : ℝ → EOdd ρ, ContinuousOn z (Icc (n.a : ℝ) n.b) ∧
      (∀ e ∈ Icc (n.a : ℝ) n.b, UniqueZero (Fodd ρ e (parityPres e)) (chebPoly n.K cx n.a n.b e) (n.r : ℝ) (z e)) ∧
      ∀ e ∈ Icc (n.a : ℝ) n.b, RealSolution ρ e (z e) ∧ SmoothSol ρ e (z e) := by
  obtain ⟨ha, hab, hb, hN2, hN, hK', hη, hR, hnums, hr1, hfl, hlen⟩ := hn
  have hab' : (n.a : ℝ) < n.b := by exact_mod_cast hab
  have hmin : ∀ i < n.N, ∀ k : ℕ, 0 ≤ min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.η))) := fun i hi k =>
    le_min (by norm_num) (mul_nonneg (by positivity) (mul_nonneg (gapAt_pos hN2 (fun j hj => rnode_strictAnti hN2 hN hj) hi).le
      (by have : (0 : ℝ) < n.η := by exact_mod_cast hη
          linarith)))
  have hbox : BoxHypL (Icc (n.a : ℝ) n.b) (chebPoly n.K cx n.a n.b) (XPoly n.K' S Mat n.a n.b) (n.R : ℝ) n.Z n.C n.r := by
    exact boxHypL_of_nodes (R' := (n.R' : ℝ)) hab' (by exact_mod_cast ha) (by exact_mod_cast hb) hN2 hN
      (by exact_mod_cast hη) cx (fun k => blockOp (dl k) S (Mat k)) (by exact_mod_cast hR) (fun i => (n.y1.getD i 0 : ℝ))
      (fun i => (n.w1.getD i 0 : ℝ)) hm.nodes (fun i hi => (add_le_add (Finset.sum_le_sum fun k hk =>
        mul_le_mul_of_nonneg_right (hm.ynorm k (Finset.mem_range.1 hk)) (hmin i hi k)) le_rfl).trans (hm.hy i hi))
      (fun i hi => (add_le_add (Finset.sum_le_sum fun k hk =>
        mul_le_mul_of_nonneg_right (hm.wnorm k (Finset.mem_range.1 hk)) (hmin i hi k)) le_rfl).trans (hm.hw i hi)) (fun e _ => idfin_XPoly hK' S Mat _ _ e)
      hm.res hm.contr hm.curv
  have hc : Closes (n.R : ℝ) n.Z n.C n.r := (Nums.check_iff ⟨n.R, n.Z, n.C, n.r⟩).1 hnums
  have hcx : ∀ k, reflOdd (cx k) = cx k := hm.real
  have hgap := gap_of_floor n.om cx hm.omegas hab' hr1 hfl
  have hlenK : n.om.length = n.K := hlen
  rw [hlenK] at hgap
  obtain ⟨z, hzc, hz, hs⟩ := boxHypL_branch_smooth hbox hc (continuous_chebPoly _ _ _ _).continuousOn
    (continuous_chebPoly _ _ _ _).continuousOn (fun e _ => reflOdd_chebPoly _ _ hcx _ _ _) hgap
  exact ⟨z, hzc, hz, hs⟩

end DSS.NKBindBox
