import DSS.NKHypCurv3
import DSS.NKMajorantCalc
import DSS.NKMajorantSlope

/-!
# `hcurv` from the numbers of `grow`, with the form of the field's equation proved (#1329, leancurv3, proof/FORMAL.md row 135)

`NKHypCurv3.hcurv_of_nodes3` has `FMaj (fieldF …) (stepPhi g) t` among the data of each node. `NKMajorantCalc.fmaj_field` proves it from the numbers of `grow`: `hcurv_of_nodes4` is `hcurv_of_nodes3` with that hypothesis replaced by
`1 ≤ gH`, `g.r = ρ`, `e ≤ g.e` for the `e` of every node, and the existence of the fixed point at the center, which `BallContr` gives (`E₀ = Φ(E₀)`), and the norm bound `‖E₀‖ ≤ n["E"]`.
`s1` is the program's `slope` (`NKMajorantSlope.slope_le`: `XA · slopeG ≤ curvSer … 1`, for `gH = 1`).
What stays a hypothesis: `BallContr` (the contraction of `Φ` on the ball), the norms of the center's fields, `XA`, `grow`'s test, `Sup`, `s0`, `s1 ≤ XA · slopeG`, `harith`.
-/

set_option linter.unusedSectionVars false
set_option maxHeartbeats 1600000

namespace DSS.NKHypCurv4

section Final

open DSS.NKMajorant DSS.NKMajorantFix DSS.NKMajorantGrow DSS.NKHypCurv3 DSS.NKMajorantCalc DSS.NKMajorantSlope
open Metric Set DSS.NKHypCurv DSS.NKHypCurv2
open DSS.NKWideBound DSS.NKBindBox DSS.NKWideContr DSS.NKColumnProg DSS.NKContrNumbers DSS.NKBindForm DSS.NKWideOm DSS.NKLipT DSS.NKComplexCol DSS.NKCenterData DSS.NKConcrete DSS.NKColumnBound DSS.NKBoxLocal DSS.NKBoxCover DSS.NKCenters DSS.NKCheb DSS.NKReal DSS.NKBoxArith DSS.NKBindCol DSS.NKBindNums DSS.NKAlgebra DSS.NKWide DSS.NKWideColumn DSS.NKWideTau DSS.NKWideB DSS.NKWideDelta DSS.NKComplexE DSS.NKFieldWF DSS.NKBindNorm DSS.NKHypGrow DSS.NKHypParity DSS.NKCert DSS.NKBox DSS.NKNumbers DSS.NKCertificate DSS.NKFinalReal DSS.NKFinalSmooth DSS.NKBindOne DSS.NKNodes DSS.NKWideTau5 DSS.NKBindContr DSS.NKBindRes DSS.NKHigh Filter Topology
open scoped NNReal

variable {ρ : ℝ} [Fact (0 < ρ)]

/-- The fixed point at the center from the contraction on the ball. -/
theorem fix_of_ballContr {e : ℝ} {ω : ℂ} {Y₀ E₀ : S ρ} {t : ℝ} (ht : 0 < t) {δ : XP ρ →L[ℂ] ℂ} {L : XP ρ →L[ℂ] S ρ} (hE₀ : E₀ = Efix ρ e ω Y₀)
    (hb : BallContr e ω Y₀ E₀ δ L t) : E₀ = Phi ρ e ω Y₀ E₀ := by
  obtain ⟨-, -, -, -, -, -, hfix⟩ := fieldD_fix hb (h := (0 : XP ρ)) (by simpa using ht)
  simp only [fieldD, fieldF, map_zero, add_zero, ← hE₀, sub_self] at hfix
  have : Phi ρ e ω Y₀ (E₀ + 0) - E₀ = 0 := by simpa using hfix.symm
  rw [add_zero] at this
  exact (sub_eq_zero.1 this).symm

/-- **`hcurv` without `hmaj` and without `FMaj`** (item 3). -/
theorem hcurv_of_nodes4 (n : BoxNumbers) (hn : n.CheckP ρ) (hr0 : 0 ≤ (n.r : ℝ)) (cx : ℕ → EOdd ρ) (Mat : ℕ → Co → Co → ℂ) (nd : ℕ → NodeD)
    (homegas : ∀ k < n.om.length, omegaR (cx k) = ((n.om.getD k 0 : ℚ) : ℂ))
    (hynorm : ∀ k < n.K, ‖yR (cx k)‖ ≤ (n.yk.getD k 0 : ℚ)) (hwnorm : ∀ k < n.K, ‖omegaR (cx k)‖ ≤ (n.wk.getD k 0 : ℚ))
    (hy : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.yk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) + n.R' ≤ n.y1.getD i 0)
    (hw : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.wk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) + n.R' ≤ n.w1.getD i 0)
    (hok : ∀ i < n.N, NodeOK n cx (nd i) i)
    {r₂ : ℝ} (hr₂ : (n.r : ℝ) < r₂) (hr₂R : r₂ < n.R') (hr₂w : r₂ < n.fld.wlow)
    (g : GrowNums) (Gn : ℝ≥0) {t D : ℝ≥0} (htr : (t : ℝ) = r₂) (ht : t < g.w) (hgw : (g.w : ℝ) = n.fld.wlow) (htest : growStep g t D ≤ D)
    (hgH : (g.gH : ℝ) = 1) (hgr : (g.r : ℝ) = ρ) (hemax : ∀ s : ℝ, |s| ≤ 1 → n.c + n.h * s ≤ (g.e : ℝ))
    {XA : ℝ} (hXA0 : 0 ≤ XA)
    (hnode : ∀ s : ℝ, |s| ≤ 1 → ∀ ω : ℝ, ω ≠ 0 → (thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * s) : EOdd ρ) : XP ρ)).2 = (ω : ℂ) →
      (g.w : ℝ) ≤ |ω| → ∃ Y₀ E₀ : S ρ, (thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * s) : EOdd ρ) : XP ρ)).1 = Y₀ ∧ E₀ = Efix ρ (n.c + n.h * s) (ω : ℂ) Y₀ ∧
        ‖(kInj ρ (XhP n.K' (blockCo n.J n.M) Mat (s : ℂ))).comp (Aop ρ 0 (n.c + n.h * s) (ω : ℂ))‖ ≤ XA ∧
        BallContr (n.c + n.h * s) (ω : ℂ) Y₀ E₀ (omegaL ρ) (yL ρ) t ∧
        ‖Y₀‖ ≤ g.Y ∧ ‖cOf ρ E₀‖ ≤ g.c ∧ ‖Zof ρ (ω : ℂ) Y₀ E₀‖ ≤ g.Z ∧ ‖Gof ρ (ω : ℂ) Y₀ E₀‖ ≤ Gn ∧ ‖E₀‖ ≤ g.E)
    {Sup s0 s1 : ℝ} (hSup : XA * ((1 - 1 / g.w * (t : ℝ))⁻¹ * growG g.c g.Y g.Z Gn ρ (1 / g.w) t D) ≤ Sup) (hs0 : s0 ≤ XA * Gn)
    (hs1 : s1 ≤ XA * slopeG g.Y g.c g.Z g.E ρ g.e g.τ g.w Gn)
    (harith : 2 * (Sup - s0 - r₂ * s1) / (r₂ - n.r) ^ 2 ≤ n.C) :
    ∀ e ∈ Icc (n.a : ℝ) n.b, ∀ x ∈ closedBall (chebPoly n.K cx n.a n.b e) (n.r : ℝ),
      ‖XPoly n.K' (blockCo n.J n.M) Mat n.a n.b e ∘L (dFodd (fun e => parityPres e) e x -
        dFodd (fun e => parityPres e) e (chebPoly n.K cx n.a n.b e))‖ ≤ (n.C : ℝ) * ‖x - chebPoly n.K cx n.a n.b e‖ := by
  have hab' : (n.a : ℝ) < n.b := by exact_mod_cast hn.hab
  have ha0 : (0 : ℝ) ≤ n.a := by exact_mod_cast hn.ha
  have ht0 : (0 : ℝ) < t := by rw [htr]; exact lt_of_le_of_lt hr0 hr₂
  have hρ : 0 < ρ := Fact.out
  have ht0' : 0 < t := by exact_mod_cast ht0
  have htw : (t : ℝ) < g.w := by exact_mod_cast ht
  refine hcurv_of_nodes3 n hn hr0 cx Mat nd homegas hynorm hwnorm hy hw hok hr₂ hr₂R hr₂w g Gn htr ht hgw htest hXA0 (fun s hs ω hω hωc hwω => ?_) hSup hs0 (hs1.trans (slope_le g Gn ht0' ht htest hρ hgr hgH hXA0)) harith
  obtain ⟨Y₀, E₀, hY₀, hE₀, hXA, hb, hY, hc, hZ, hG, hE⟩ := hnode s hs ω hω hωc hwω
  have hmem := hmemBox n hab' hs
  have hfix := fix_of_ballContr ht0 hE₀ hb
  refine ⟨Y₀, E₀, hY₀, hE₀, hXA, ?_, hb, hY, hc, hZ, hG⟩
  exact fmaj_field g ht0 htw hgr (ha0.trans hmem.1) (hemax s hs) hω hwω (omegaL ρ) norm_omegaL_le (yL ρ) norm_yL_le Y₀ E₀ (by rw [hgH]) hY hc hZ hE hfix

end Final

end DSS.NKHypCurv4
