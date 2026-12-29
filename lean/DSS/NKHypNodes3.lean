import DSS.NKHypNodes2
import DSS.NKHypCurv6

/-!
# `box_certificate_nodes3`: the capstone with the program's own curvature bound (#1329, leancap, row 146)

`NKHypNodes2.box_certificate_nodes2` took `hcurv` from `hcurv_of_nodes`, whose arithmetic `harith` uses the cruder `C = 1/(1 − r₂/wlow) · XA · Gn/((r₂ − r)/2)²`.
`box_certificate_nodes3` takes it from `NKHypCurv6.hcurv_of_nodes6`, the bound that `nk_point.py` `curvature` computes and `grow`'s test backs:
`C ≥ 2 (Sup − s0 − t s1)/(t − r)²` with `Sup ≥ XA k(t) G(t)`, `s0 ≤ XA Gn`, `s1 ≤ XA · slopeG`. So one theorem says: if the program's tests pass, the solution exists. The `C` it needs is `curvature` at the box-wide numbers (`hgY … hgE`, `hemax`, `hgw`, `n.ell.XA`), and `join` takes the maximum of the nodes' own `C`, which is lower
(+2.18% on box 5): finding 1 of `lean/review/leancap_table.md`, with the one-call change of `join`.

How the two sets of hypotheses overlap (one of each pair is kept):

* `NodeOK2` gives `NodeOK` (`nodeOK_of_ok2`), the form `hcurv_of_nodes6` takes: `hok` stays `NodeOK2` and the proof passes `(nd i).toD n i`.
* `xa0 : ℕ → ℝ` with `hnodeXA`, `hnumXA` (nodes2, one number per node) is the case `xa0 i p = xa0 i` of the column version of `hcurv_of_nodes6` (`xa : ℕ → Idx → ℝ`, one number per
  node and column). `hnodeXAW`, `xaW` is the same statement as that `hnodeXA` with `xaW` in place of `xa`. So one `xa`, one `hnodeXA` stay. `hnum` (`… ≤ XA`, `XA = n.ell.XA`) and
  `hnumAW` (`… ≤ aw |ν|`, the wide columns' weights) are different arithmetic on the same `xa`; both stay. Nothing is lost: both are monotone in `xa`, so the exact column value serves both if any `xa0`, `xaW` did.
* `XA` of `hcurv_of_nodes6` is `n.ell.XA`; `hAf` is one hypothesis for `box_certificate2` and for `hcurv_of_nodes6`.
* `hnM`, `hy`, `hw` (with the `R′` margin), `hynorm`, `hwnorm`, `homegas`, `hr0`, `hn` are shared. `hw'` (without `R′`) is derived.
* The radius is `t` (a `ℝ≥0`): `r₂ = t`, so `htr` and `hr₂w : r₂ < wlow` (`t < g.w = wlow`) are derived and not hypotheses. nodes2's `r₂`, `hr₂w`, `harith` go.

Every hypothesis left, in three groups. Program lines are in `proof/FORMAL.md` row 146 and `lean/review/leancap_table.md`.

**Data of the certificate** (the stored center, the matrices and the values of the fields at one point; nothing here is tested by the program as such):
`cx`, `Mat`, `E₁`, `nd`, `nodeσ`, `xa`, `aw`, `ykx`, `ykσ`, `σ`, `L`, `mv`, `kk` (the objects); `homegas`, `hreal`, `hynorm`, `hwnorm`, `hMrefl`, `hgaugek`, `hnM` (the stored polynomial
and matrices and their norms); `hykx`, `hykσ` (norms of the center's `Y` in the weights `ρx′`, `(ρ, σ)`); `hnodeXA` (the column sums of `X̂ A` at each node, values at one point);
`hnode`, `hnodeW`, `hnodeR` (the values of `‖(1 − X′F′) e_p‖`, of the column of `ω` and of `‖X′F‖` at each node); the fields, enclosures and norms inside `hok : NodeOK2`,
`hokσ : NodeSigOK2`, `hell : EllData2` (`E`, `ω₀`, `FieldNorms`, `DEHyp`).

**Tests the program runs** (in the program they are asserts or branches that end the run):
`hok`, `hokσ`, `hell` also hold `step(0) < (1 − q) ε₁`, `step(d) ≤ d` (`grow`'s test), `qmov ≤ 2 eps` and `η_j ≤ η_max`; `hqn` (`q ≤ qq`); `hq`, `hqx` (`q < 1` of `far`);
`hwide` (the number `wide` of `bounds`) and `hmv` (the moved weights); `hn` (`CheckP`: `join`'s closing test `R + (Z − 1) r + C r²/2 < 0`, `Z + C r < 1` and the ranges); `htest`
(`grow`'s `step(D) ≤ D` at `y1 = t`, the new one here).

**Arithmetic between numbers** (no field appears): `hy`, `hw`, `hy1x`, `hy1σ`, `hw1nn`, `hσ0`, `haw0`, `hkk` (reach and weights); `hnum`, `hnumAW`, `hAf` (`XA`, `Af`); `hr₂ : r < t`, `hr₂R : t < R′`,
`ht : t < g.w`, `hgw : g.w = wlow`, `hgH : g.gH = 1`, `hgr : g.r = ρ`, `hemax : e ≤ g.e`, `hgY`, `hgc`, `hgZ`, `hGn`, `hgE` (the numbers of `grow` against the box's `n.fld`),
`hSup`, `hs0`, `hs1`, `harith` (the program's `curvature`).

**The point version, D = ∞** (section `Point`, rows 147, 148): `hcur_inf_of_majorant` is `hcurv_of_majorant` at one center (`e = 0`, no contraction hypothesis for the differentiability of `F`);
`ballContrC_zero` is `BallContrC` at `e = 0` (`Φ₀(E) = Y²/2` is constant); `hcur_inf_of_tests` takes `hcur` from `grow`'s numbers and tests at the center (`hasMaj_gK_c`, `fmaj_field`, `slope_le`);
`certificate_point_tests` (any `m : Nums` that closes) and `certificate_inf_tests` (`m = inf`) are `certificate_inf_final` with `hcur` replaced by them. The hypotheses left are the tests above that concern one point:
`htest`, `hY … hE` (the norms of the center's fields), `hXA` (`‖X′A‖ ≤ XA`), `hSup`, `hs0`, `hs1`, `harith`, and `hres`, `hcon`, `hid` of the certificate. A finite D is not done: the contraction of `Φ` on the ball
about the node's fixed point for every `(Y, ω)` of the reach (`nodeBd_fixed`, with `de = 0`) would have to be assembled for one point, as `node_at_center` does for a cell; the node theorems are stated for
a `BoxNumbers` (`a < b`, `N ≥ 2`), so they do not specialize to a point as they stand.

**Row 123** (section `Row123`, row 149): `fixed_point_majorant_of_c` is the statement of `NKMajorantFix.fixed_point_majorant`, proved from `fixed_point_majorant_c` with `c = 0`.
-/

set_option linter.unusedSectionVars false
set_option maxHeartbeats 1600000

namespace DSS.NKHypNodes3

open Metric Set DSS.NKWideBound DSS.NKBindBox DSS.NKWideContr DSS.NKColumnProg DSS.NKContrNumbers DSS.NKBindForm DSS.NKWideOm DSS.NKLipT DSS.NKComplexCol DSS.NKCenterData DSS.NKConcrete DSS.NKColumnBound DSS.NKBoxLocal DSS.NKBoxCover DSS.NKCenters DSS.NKCheb DSS.NKReal DSS.NKBoxArith DSS.NKBindCol DSS.NKBindNums DSS.NKAlgebra DSS.NKWide DSS.NKWideColumn DSS.NKWideTau DSS.NKWideB DSS.NKWideDelta DSS.NKComplexE DSS.NKFieldWF DSS.NKBindNorm DSS.NKHypGrow DSS.NKHypDE DSS.NKHypParity DSS.NKHypCurv DSS.NKHypCurv3 DSS.NKMajorantGrow DSS.NKMajorantSlope DSS.NKCert DSS.NKBox DSS.NKNumbers DSS.NKCertificate DSS.NKFinalReal DSS.NKFinalSmooth DSS.NKBindOne DSS.NKNodes DSS.NKWideTau5 DSS.NKBindContr DSS.NKBindRes Filter Topology
open scoped ENNReal NNReal

variable {ρ : ℝ} [Fact (0 < ρ)]

/-- **`box_certificate_nodes3`**: `box_certificate_nodes2` with `hcurv` from `hcurv_of_nodes6` (the program's `curvature`, `grow`'s test and `slope`) in place of `hcurv_of_nodes`.
The hypotheses and the groups they fall in are in the header of this file. `r₂ = t`: the ball on which `grow` is run, with `r < t < R′` and `t < wlow`. -/
theorem box_certificate_nodes3 (n : BoxNumbers) (hn : n.CheckP ρ) (hr0 : 0 ≤ (n.r : ℝ)) (cx : ℕ → EOdd ρ) (Mat : ℕ → Co → Co → ℂ) (E₁ : S ρ)
    (nd : ℕ → NodeD2)
    (homegas : ∀ k < n.om.length, omegaR (cx k) = ((n.om.getD k 0 : ℚ) : ℂ))
    (hreal : ∀ k, reflOdd (cx k) = cx k)
    (hynorm : ∀ k < n.K, ‖yR (cx k)‖ ≤ (n.yk.getD k 0 : ℚ)) (hwnorm : ∀ k < n.K, ‖omegaR (cx k)‖ ≤ (n.wk.getD k 0 : ℚ))
    (hMrefl : ∀ k, ∀ i ∈ blockCo n.J n.M, ∀ q ∈ blockCo n.J n.M, Mat k (reflCo i) (reflCo q) = starRingEnd ℂ (Mat k i q))
    (hy : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.yk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) + n.R' ≤ n.y1.getD i 0)
    (hw : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.wk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) + n.R' ≤ n.w1.getD i 0)
    (hgaugek : ∀ k, Alg.coef ((0 : ℕ), (1 : ℤ)) (yR (cx k)) + Alg.coef ((0 : ℕ), (-1 : ℤ)) (yR (cx k)) = 0) (hell : EllData2 ρ n cx E₁)
    (hnM : ∀ k < n.K', ∀ c ∈ blockCo n.J n.M, ∑ i ∈ blockCo n.J n.M, ‖Mat k i c‖ ≤ (n.nX.getD k 0 : ℚ))
    (xa : ℕ → Idx → ℝ)
    (hnodeXA : ∀ i < n.N, ∀ ω₀ : ℝ, (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).2 = (ω₀ : ℂ) →
      ∀ p : Idx, some p ∈ blockCo n.J n.M →
        ‖(1 + ((ekB n i : ℝ) : ℂ) * (2 * p.1 + 1)) / ((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * (ω₀ : ℂ))‖ *
          ∑ i' ∈ blockCo n.J n.M, ‖∑ k ∈ Finset.range n.K', (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval ((rnode n.N i : ℝ) : ℂ) * Mat k i' (some p)‖ ≤ xa i p)
    (hnum : ∀ i < n.N, ∀ p : Idx, some p ∈ blockCo n.J n.M → xa i p * (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) +
      (∑ k ∈ Finset.range n.K', (n.nX.getD k 0 : ℝ)) * (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) * deB n i +
      (∑ k ∈ Finset.range n.K', (n.nX.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta)))) *
        (1 / Real.sqrt (1 + (n.fld.wlow : ℝ) ^ 2) + n.ef) ≤ n.ell.XA)
    (ykx : ℕ → ℝ) (hykx : ∀ k < n.K, Bd (uW (ρ * n.fld.x') 0) (ykx k) (yR (cx k)))
    (hy1x : ∀ i < n.N, ∑ k ∈ Finset.range n.K, ykx k * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) ≤ (nd i).y1x)
    (hok : ∀ i < n.N, NodeOK2 n cx (nd i) i) (hqn : ∀ i < n.N, NodeQ n i)
    (hq : qB n.fld.Wn n.fld.z1 n.fld.r1 < 1) (hqx : qB n.fld.Wx n.fld.z1x n.fld.r1x < 1)
    (hnode : ∀ (p : Idx) (hp : ¬ Even p.2), p.1 ≤ n.J + 1 → 0 < p.2 → p.2.natAbs ≤ n.M₂ → ∀ j < n.N,
      ‖colV (XPoly n.K' (blockCo n.J n.M) Mat n.a n.b) (chebPoly n.K cx n.a n.b) (n.c + n.h * rnode n.N j) (colY p hp)‖ ≤ n.near.m * ρ ^ p.1)
    (hnodeW : ∀ j < n.N,
      ‖colV (XPoly n.K' (blockCo n.J n.M) Mat n.a n.b) (chebPoly n.K cx n.a n.b) (n.c + n.h * rnode n.N j) colW‖ ≤ n.omc.m)
    (hnodeR : ∀ j < n.N, ‖XPoly n.K' (blockCo n.J n.M) Mat n.a n.b (n.c + n.h * rnode n.N j)
      (Fodd ρ (n.c + n.h * rnode n.N j) (parityPres (n.c + n.h * rnode n.N j)) (chebPoly n.K cx n.a n.b (n.c + n.h * rnode n.N j)))‖ ≤ n.resc.m)
    (aw : ℕ → ℝ)
    (hnumAW : ∀ i < n.N, ∀ p : Idx, some p ∈ blockCo n.J n.M → xa i p * (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) +
      (∑ k ∈ Finset.range n.K', (n.nX.getD k 0 : ℝ)) * (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) * deB n i +
      (∑ k ∈ Finset.range n.K', (n.nX.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta)))) *
        (1 / Real.sqrt (1 + (n.fld.wlow : ℝ) ^ 2) + n.ef) ≤ aw p.2.natAbs)
    (L : ℕ) (σ : ℕ → ℝ) (hσ0 : ∀ l < L, 0 ≤ σ l) (ykσ : ℕ → ℕ → ℝ)
    (hykσ : ∀ l < L, ∀ k < n.K, Bd (uW ρ (σ l)) (ykσ l k) (yR (cx k))) (nodeσ : ℕ → ℕ → NodeS2)
    (hy1σ : ∀ i < n.N, ∀ l < L, ∑ k ∈ Finset.range n.K, ykσ l k * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) ≤ (nodeσ i l).y1σ)
    (hokσ : ∀ i < n.N, ∀ l < L, NodeSigOK2 n cx (σ l) (nodeσ i l) i) (mv : ℕ → ℝ)
    (hmv : ∀ i < n.N, ∀ m : ℕ, ∃ l < L,
      qB (growOut ρ (ekB n i) (deB n i) (nodeσ i l).y1σ (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (nodeσ i l).g (nodeσ i l).dσ).W
        (growOut ρ (ekB n i) (deB n i) (nodeσ i l).y1σ (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (nodeσ i l).g (nodeσ i l).dσ).Z1
        (growOut ρ (ekB n i) (deB n i) (nodeσ i l).y1σ (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (nodeσ i l).g (nodeσ i l).dσ).R1 < 1 ∧
      opB ρ (growOut ρ (ekB n i) (deB n i) (nodeσ i l).y1σ (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (nodeσ i l).g (nodeσ i l).dσ).c
        (growOut ρ (ekB n i) (deB n i) (nodeσ i l).y1σ (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (nodeσ i l).g (nodeσ i l).dσ).W
        (growOut ρ (ekB n i) (deB n i) (nodeσ i l).y1σ (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (nodeσ i l).g (nodeσ i l).dσ).G
        (growOut ρ (ekB n i) (deB n i) (nodeσ i l).y1σ (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (nodeσ i l).g (nodeσ i l).dσ).Y1
        (growOut ρ (ekB n i) (deB n i) (nodeσ i l).y1σ (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (nodeσ i l).g (nodeσ i l).dσ).Z1
        (growOut ρ (ekB n i) (deB n i) (nodeσ i l).y1σ (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (nodeσ i l).g (nodeσ i l).dσ).R1 *
        Real.exp (-(σ l * m)) ≤ mv m)
    (kk : ℕ) (hkk : kk + n.M ≤ n.M₂ + 1) (haw0 : ∀ m, 0 ≤ aw m)
    (hwide : wideNum ρ n.J n.M n.M₂ kk (n.fld.wlow : ℝ) n.ef n.fld.x' n.fld.cn n.fld.Wn n.fld.Gn n.fld.y1 n.fld.z1 n.fld.r1 n.fld.cx n.fld.Wx n.fld.Gx
      n.fld.y1x n.fld.z1x n.fld.r1x mv aw ≤ n.Zwide)
    (hAf : 1 / Real.sqrt (1 + (n.fld.wlow : ℝ) ^ 2) + (n.ef : ℝ) ≤ n.ell.XA)
    (g : GrowNums) (Gn : ℝ≥0) {t D : ℝ≥0} (hr₂ : (n.r : ℝ) < t) (hr₂R : (t : ℝ) < n.R') (ht : t < g.w) (hgw : (g.w : ℝ) = n.fld.wlow)
    (htest : growStep g t D ≤ D)
    (hgH : (g.gH : ℝ) = 1) (hgr : (g.r : ℝ) = ρ) (hemax : ∀ s : ℝ, |s| ≤ 1 → n.c + n.h * s ≤ (g.e : ℝ))
    (hgY : (n.fld.nY : ℝ) ≤ g.Y) (hgc : (n.fld.cn : ℝ) ≤ g.c) (hgZ : (n.fld.Zn : ℝ) ≤ g.Z) (hGn : (n.fld.Gn : ℝ) ≤ Gn) (hgE : (n.fld.nE : ℝ) ≤ g.E)
    {Sup s0 s1 : ℝ} (hSup : (n.ell.XA : ℝ) * ((1 - 1 / g.w * (t : ℝ))⁻¹ * growG g.c g.Y g.Z Gn ρ (1 / g.w) t D) ≤ Sup) (hs0 : s0 ≤ (n.ell.XA : ℝ) * Gn)
    (hs1 : s1 ≤ (n.ell.XA : ℝ) * slopeG g.Y g.c g.Z g.E ρ g.e g.τ g.w Gn)
    (harith : 2 * (Sup - s0 - t * s1) / (t - n.r) ^ 2 ≤ n.C)
    (hw1nn : ∀ i < n.N, (0 : ℝ) ≤ n.w1.getD i 0) :
    BoxConcl ρ n cx := by
  have hw' : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.wk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) ≤ n.w1.getD i 0 := by
    intro i hi
    have hRpos : (0 : ℝ) ≤ n.R' := (lt_of_le_of_lt hr0 (by exact_mod_cast hn.hRR : (n.r : ℝ) < n.R')).le
    linarith [hw i hi]
  have hnd : ∀ i < n.N, NodeOK n cx ((nd i).toD n i) i := fun i hi => nodeOK_of_ok2 n hn cx (nd i) hi (hok i hi)
  have hell0 : EllData ρ n cx E₁ := ellData_of_data2 n hn cx E₁ hell
  have hEball := hEball_of_data2 n hn hr0 cx E₁ hynorm hwnorm hell
  have hflds := flds_of_nodesP n hn hr0 cx E₁ (fun i => (nd i).toD n i) homegas hynorm hwnorm hy hw ykx hykx hy1x hnd hqn hEball hq hqx
  have hXAcol := hXAcol_of_nodesP n hn cx Mat homegas hwnorm hw' hnM xa (fun _ => n.ell.XA) hnodeXA hnum
  have hcurv := DSS.NKHypCurv6.hcurv_of_nodes6 n hn hr0 cx Mat (fun i => (nd i).toD n i) homegas hynorm hwnorm hy hw hnd hr₂ hr₂R (by rw [← hgw]; exact_mod_cast ht) g Gn rfl ht hgw htest hgH hgr hemax hgY hgc hgZ hGn hgE hnM xa hnodeXA hnum hAf hSup hs0 hs1 harith
  have hokσ' : ∀ i < n.N, ∀ l < L, NodeSigOK n cx (σ l) ((nodeσ i l).toS n i) i := fun i hi l hl =>
    nodeSigOK_of_ok2 n hn cx (hσ0 l hl) (nodeσ i l) hi (hokσ i hi l hl)
  exact box_certificate2 n hn cx Mat E₁ homegas hreal hynorm hwnorm hMrefl (nodeBd_of_okP n hn cx (fun i => (nd i).toD n i) homegas hnd hw1nn) hy hw
    (hC_hnum_of_dataP n hn hr0 cx E₁ hynorm hwnorm hgaugek hell0).1 (hC_hnum_of_dataP n hn hr0 cx E₁ hynorm hwnorm hgaugek hell0).2 hnM hXAcol
    hflds.1 hflds.2 hnode hnodeW hnodeR (hF_of_nodesP n hn hr0 cx (fun i => (nd i).toD n i) homegas hynorm hwnorm hy hw ykx hykx hy1x hnd hqn)
    (hW_of_nodesP n hn hr0 cx Mat (fun i => (nd i).toD n i) homegas hynorm hwnorm hy hw ykx hykx hy1x hnd hqn hnM xa aw hnodeXA hnumAW L σ hσ0 ykσ hykσ
      (fun i l => (nodeσ i l).toS n i) hy1σ hokσ' mv hmv kk hkk haw0 hq hqx hwide) hcurv hAf

section Point

open DSS.NKHigh DSS.NKMajorant DSS.NKStored

/-- **`hcurv_of_majorant` at one point, D = ∞** (`e = 0`): `hcur` of `certificate_inf_final` from the majorant of `gKe ρ 0 Xs` about the center `x₀` on the ball of radius `t > r`. `Xs` is the extension of the
certificate's `X` to `XP ρ` (`hXe`), `ω` the real `ω`-component of `x₀`, `t ≤ |ω|` keeps `Re ω ≠ 0` on the ball. `F` is differentiable at every point of the ball with no contraction hypothesis (`hasFDerivAt_Fmap_zero`). -/
theorem hcur_inf_of_majorant {X : EOdd ρ →L[ℂ] EOdd ρ} (Xs : XP ρ →L[ℂ] XP ρ) (hXe : ∀ w : EOdd ρ, Xs (w : XP ρ) = ((X w : EOdd ρ) : XP ρ))
    {x₀ : EOdd ρ} {ω : ℝ} (hωc : (thetaX ρ (x₀ : XP ρ)).2 = (ω : ℂ)) {r t : ℝ} (hr0 : 0 ≤ r) (hrt : r < t) (hωt : t ≤ |ω|) {C : ℝ} (hC0 : 0 ≤ C)
    (sq : ℕ → ℝ) (hsum : Summable (fun k => sq k * t ^ k)) {Sup s0 s1 : ℝ} (hS : ∑' k, sq k * t ^ k ≤ Sup) (h0 : s0 ≤ sq 0) (h1 : s1 ≤ sq 1)
    (hmaj : ∃ p : FormalMultilinearSeries ℂ (XP ρ) (XP ρ), (∀ k, ‖p k‖ ≤ sq k) ∧
      ∀ h : XP ρ, ‖h‖ < t → HasSum (fun k => p k fun _ => h) (gKe ρ 0 Xs ((x₀ : XP ρ) + h)))
    (harith : 2 * (Sup - s0 - t * s1) / (t - r) ^ 2 ≤ C) :
    ∀ x ∈ closedBall x₀ r, ‖X ∘L (dFodd (fun e => parityPres e) 0 x - dFodd (fun e => parityPres e) 0 x₀)‖ ≤ C * ‖x - x₀‖ := by
  intro x hx
  set Fm : S ρ × ℂ → S ρ × ℂ := Fmap ρ 0 with hFm
  set linC : XP ρ →L[ℂ] XP ρ := ((thetaX ρ).symm : S ρ × ℂ →L[ℂ] XP ρ).comp ((linF ρ).comp (thetaX ρ : XP ρ →L[ℂ] S ρ × ℂ)) with hlinC
  let g : XP ρ → XP ρ := fun y => Xs ((thetaX ρ).symm (Kt ρ 0 (thetaX ρ y), 0))
  have hxn : ‖(x : XP ρ) - (x₀ : XP ρ)‖ ≤ r := mem_closedBall_iff_norm.1 hx
  have hnorm_y : ∀ y : XP ρ, ‖y - (x₀ : XP ρ)‖ = ‖(thetaX ρ y).1 - (thetaX ρ (x₀ : XP ρ)).1‖ + ‖(thetaX ρ y).2 - (ω : ℂ)‖ := by
    intro y
    rw [norm_XP]
    simp [hωc]
  have hre : ∀ y : XP ρ, ‖y - (x₀ : XP ρ)‖ ≤ r → (thetaX ρ y).2.re ≠ 0 := by
    intro y hy h0'
    have h1' : ‖(thetaX ρ y).2 - (ω : ℂ)‖ ≤ r := by
      have := hnorm_y y
      have h2 := norm_nonneg ((thetaX ρ y).1 - (thetaX ρ (x₀ : XP ρ)).1)
      linarith
    have h3 : |ω| ≤ ‖(thetaX ρ y).2 - (ω : ℂ)‖ := by
      have := Complex.abs_re_le_norm ((thetaX ρ y).2 - (ω : ℂ))
      rw [Complex.sub_re, h0', Complex.ofReal_re, zero_sub, abs_neg] at this
      exact this
    linarith
  have hderiv : ∀ y : XP ρ, ‖y - (x₀ : XP ρ)‖ ≤ r → ∃ L : S ρ × ℂ →L[ℂ] S ρ × ℂ, HasFDerivAt (Fmap ρ 0) L (thetaX ρ y) := fun y hy => by
    obtain ⟨L, hL, -⟩ := hasFDerivAt_Fmap_zero (ρ := ρ) (thetaX ρ y) (hre y hy)
    exact ⟨L, hL⟩
  have hgeq : ∀ y : XP ρ, g y = Xs (linC y) - Xs (Fx ρ 0 y) := by
    intro y
    have h1 : (thetaX ρ).symm (Fmap ρ 0 (thetaX ρ y)) = (thetaX ρ).symm (linF ρ (thetaX ρ y)) - (thetaX ρ).symm (Kt ρ 0 (thetaX ρ y), 0) := by
      rw [Fmap_eq, map_sub]
    simp only [g, Fx, hlinC, ContinuousLinearMap.comp_apply, ContinuousLinearEquiv.coe_coe, h1]
    rw [← map_sub]; congr 1; abel
  have hg_hasD : ∀ (y : XP ρ) (L : S ρ × ℂ →L[ℂ] S ρ × ℂ), HasFDerivAt (Fmap ρ 0) L (thetaX ρ y) →
      HasFDerivAt g (Xs.comp linC - Xs.comp (((thetaX ρ).symm : S ρ × ℂ →L[ℂ] XP ρ).comp (L.comp (thetaX ρ : XP ρ →L[ℂ] S ρ × ℂ)))) y := by
    intro y L hL
    have h1 : HasFDerivAt (fun y => Xs (linC y)) (Xs.comp linC) y := (Xs.comp linC).hasFDerivAt
    have h2 : HasFDerivAt (fun y => Xs (Fx ρ 0 y)) (Xs.comp (((thetaX ρ).symm : S ρ × ℂ →L[ℂ] XP ρ).comp (L.comp (thetaX ρ : XP ρ →L[ℂ] S ρ × ℂ)))) y :=
      Xs.hasFDerivAt.comp y (hasFDerivAt_Fx ρ hL)
    have h3 : g = fun y => Xs (linC y) - Xs (Fx ρ 0 y) := funext hgeq
    rw [h3]; exact h1.sub h2
  have hx0r : ‖(x₀ : XP ρ) - (x₀ : XP ρ)‖ ≤ r := by rw [sub_self, norm_zero]; exact hr0
  obtain ⟨Lx, hLx⟩ := hderiv (x : XP ρ) hxn
  obtain ⟨L0, hL0⟩ := hderiv (x₀ : XP ρ) hx0r
  refine ContinuousLinearMap.opNorm_le_bound _ (mul_nonneg hC0 (norm_nonneg _)) fun v => ?_
  obtain ⟨pS, hpS, hfS⟩ := hmaj
  have hcau := DSS.NKMajorant.second_diff_C (f := g) (x₀ := (x₀ : XP ρ)) hpS hsum hfS hrt hxn (v : XP ρ) hS h0 h1 harith
  have e1 := coe_dFodd (fun e => parityPres e) hLx v
  have e2 := coe_dFodd (fun e => parityPres e) hL0 v
  have hfx : fderiv ℂ g (x : XP ρ) (v : XP ρ) = Xs (linC (v : XP ρ)) - Xs ((thetaX ρ).symm (Lx (thetaX ρ (v : XP ρ)))) := by
    rw [(hg_hasD _ Lx hLx).fderiv]; rfl
  have hf0 : fderiv ℂ g (x₀ : XP ρ) (v : XP ρ) = Xs (linC (v : XP ρ)) - Xs ((thetaX ρ).symm (L0 (thetaX ρ (v : XP ρ)))) := by
    rw [(hg_hasD _ L0 hL0).fderiv]; rfl
  have hnormE : ‖(X ∘L (dFodd (fun e => parityPres e) 0 x - dFodd (fun e => parityPres e) 0 x₀)) v‖ =
      ‖fderiv ℂ g (x : XP ρ) (v : XP ρ) - fderiv ℂ g (x₀ : XP ρ) (v : XP ρ)‖ := by
    rw [hfx, hf0]
    have h1 : ‖(X ∘L (dFodd (fun e => parityPres e) 0 x - dFodd (fun e => parityPres e) 0 x₀)) v‖ =
        ‖((X (dFodd (fun e => parityPres e) 0 x v - dFodd (fun e => parityPres e) 0 x₀ v) : EOdd ρ) : XP ρ)‖ := rfl
    rw [h1, ← hXe, Submodule.coe_sub, e1, e2, map_sub, ← norm_neg]
    congr 1; abel
  rw [hnormE]
  refine hcau.trans ?_
  have hvn : ‖(v : XP ρ)‖ = ‖v‖ := rfl
  have hxx : ‖(x : XP ρ) - (x₀ : XP ρ)‖ = ‖x - x₀‖ := rfl
  rw [hvn, hxx]

variable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V]

/-- **`BallContrC` at `e = 0` (D = ∞)**: `Φ_0(E; ω, Y) = Y²/2` does not depend on `E`, so the ball of radius `‖Y′²/2 − E₀‖ + 1` about `E₀` is mapped into itself by a constant map (`q = 0`). -/
theorem ballContrC_zero (ω₀ : ℂ) (Y₀ E₀ : S ρ) (δ : V →L[ℂ] ℂ) (L : V →L[ℂ] S ρ) (t : ℝ) : DSS.NKHypCurv6.BallContrC (ρ := ρ) 0 ω₀ Y₀ E₀ δ L t := by
  intro h _
  refine ⟨E₀, ‖(1 / 2 : ℂ) • ((Y₀ + L h) * (Y₀ + L h)) - E₀‖ + 1, 0, by positivity, by simp, Metric.mem_closedBall_self (by positivity), ?_, ?_⟩
  · intro a _
    rw [Phi_zero, mem_closedBall_iff_norm]
    linarith
  · exact LipschitzOnWith.of_dist_le_mul fun a _ b _ => by simp [Phi_zero]

/-- **`hcur` of `certificate_inf_final` from the program's tests** (D = ∞, `e = 0`). The majorant of `X′K` at the center `x₀` is built by `hasMaj_gK_c` from `grow`'s numbers, with `BallContrC` proved
(`ballContrC_zero`) and `FMaj` of the field proved (`fmaj_field`); `hcur_inf_of_majorant` turns it into the bound on `X(F′(x) − F′(x₀))`.
Hypotheses left, each the number or the test of `nk_point.py` at the D = ∞ center: `Xs` and `hXe` (the operator `X̂ ∘ P` of the certificate: `X` on the odd part), `hXA` (`‖X′A‖ ≤ XA`: `bounds` line 340
`XA = top(Amax, (wt * mt.ar).max())`), `g`, `Gn`, `t`, `D`, `htest` (`grow`'s `step(D) ≤ D` at `y1 = t`, `k = 1/(1 − t/w₀)`), `hgH`, `hgr`, `ht : t < g.w`, `hwω : g.w ≤ |ω|`, the norms of the
center's fields `hY`, `hc`, `hZ`, `hG`, `hE` (`n["Y"], n["c"], n["Z"], n["G"], n["E"]` of `Norms(mt, extra=True)` at the center), `hSup`, `hs0`, `hs1`, `harith` (`curvature`'s `C`). `g.e` and `g.τ` are not required to be `0`. -/
theorem hcur_inf_of_tests {X : EOdd ρ →L[ℂ] EOdd ρ} (Xs : XP ρ →L[ℂ] XP ρ) (hXe : ∀ w : EOdd ρ, Xs (w : XP ρ) = ((X w : EOdd ρ) : XP ρ))
    {x₀ : EOdd ρ} {ω : ℝ} (hω : ω ≠ 0) (hωc : (thetaX ρ (x₀ : XP ρ)).2 = (ω : ℂ)) {r : ℝ} (hr0 : 0 ≤ r) {C : ℝ} (hC0 : 0 ≤ C)
    (g : GrowNums) (Gn : ℝ≥0) {t D : ℝ≥0} (hrt : r < t) (ht : t < g.w) (hwω : (g.w : ℝ) ≤ |ω|) (htest : growStep g t D ≤ D)
    (hgH : (g.gH : ℝ) = 1) (hgr : (g.r : ℝ) = ρ) {XA : ℝ} (hXA0 : 0 ≤ XA) (hXA : ‖(kInj ρ Xs).comp (Aop ρ 0 0 (ω : ℂ))‖ ≤ XA)
    (hY : ‖(thetaX ρ (x₀ : XP ρ)).1‖ ≤ g.Y) (hc : ‖cOf ρ (Efix ρ 0 (ω : ℂ) (thetaX ρ (x₀ : XP ρ)).1)‖ ≤ g.c)
    (hZ : ‖Zof ρ (ω : ℂ) (thetaX ρ (x₀ : XP ρ)).1 (Efix ρ 0 (ω : ℂ) (thetaX ρ (x₀ : XP ρ)).1)‖ ≤ g.Z)
    (hG : ‖Gof ρ (ω : ℂ) (thetaX ρ (x₀ : XP ρ)).1 (Efix ρ 0 (ω : ℂ) (thetaX ρ (x₀ : XP ρ)).1)‖ ≤ Gn)
    (hE : ‖Efix ρ 0 (ω : ℂ) (thetaX ρ (x₀ : XP ρ)).1‖ ≤ g.E)
    {Sup s0 s1 : ℝ} (hSup : XA * ((1 - 1 / g.w * (t : ℝ))⁻¹ * growG g.c g.Y g.Z Gn ρ (1 / g.w) t D) ≤ Sup) (hs0 : s0 ≤ XA * Gn)
    (hs1 : s1 ≤ XA * slopeG g.Y g.c g.Z g.E ρ g.e g.τ g.w Gn)
    (harith : 2 * (Sup - s0 - (t : ℝ) * s1) / ((t : ℝ) - r) ^ 2 ≤ C) :
    ∀ x ∈ closedBall x₀ r, ‖X ∘L (dFodd (fun e => parityPres e) 0 x - dFodd (fun e => parityPres e) 0 x₀)‖ ≤ C * ‖x - x₀‖ := by
  have ht0 : 0 < t := by
    have : (0 : ℝ) < t := lt_of_le_of_lt hr0 hrt
    exact_mod_cast this
  have ht0' : (0 : ℝ) < t := by exact_mod_cast ht0
  have hρ : 0 < ρ := Fact.out
  have htw : (t : ℝ) < g.w := by exact_mod_cast ht
  have hw0 : (0 : ℝ) < g.w := by exact_mod_cast g.hw
  have hb := ballContrC_zero (ρ := ρ) (V := XP ρ) (ω : ℂ) (thetaX ρ (x₀ : XP ρ)).1 (Efix ρ 0 (ω : ℂ) (thetaX ρ (x₀ : XP ρ)).1) (omegaL ρ) (yL ρ) (t : ℝ)
  have hfix : Efix ρ 0 (ω : ℂ) (thetaX ρ (x₀ : XP ρ)).1 = Phi ρ 0 (ω : ℂ) (thetaX ρ (x₀ : XP ρ)).1 (Efix ρ 0 (ω : ℂ) (thetaX ρ (x₀ : XP ρ)).1) := by
    rw [Phi_zero, Efix_zero]
  have hF := DSS.NKMajorantCalc.fmaj_field g ht0' htw hgr (le_refl (0 : ℝ)) (by simp) hω hwω (omegaL ρ) norm_omegaL_le (yL ρ) norm_yL_le (thetaX ρ (x₀ : XP ρ)).1
    (Efix ρ 0 (ω : ℂ) (thetaX ρ (x₀ : XP ρ)).1) (by rw [hgH]) hY hc hZ hE hfix
  obtain ⟨⟨p, hp, hpf⟩, hsum, hS, h0⟩ := DSS.NKHypCurv6.hasMaj_gK_c g Gn ht0 ht htest 0 Xs (x₀ : XP ρ) hω hωc hwω rfl rfl hXA0 hXA hF hb hY hc hZ hG
  refine hcur_inf_of_majorant Xs hXe hωc hr0 hrt (htw.trans_le hwω).le hC0 (curvSer g.c g.Y g.Z Gn ρ (1 / g.w) XA (eStar g)) hsum (hS.trans hSup) ?_ (hs1.trans (slope_le g Gn ht0 ht htest hρ hgr hgH hXA0)) ⟨p, hp, hpf⟩ harith
  rw [h0]; exact hs0

/-- **The D = ∞ certificate from the program's tests, for any numbers `m` that close** (`m = inf` is `certificate_inf_final`): `certificate_inf_final` with `hcur` replaced by `hcur_inf_of_tests`
at the center. `m.r < t` is the program's `x > 2 r` of `curvature`; `m.C` the program's `C`. -/
theorem certificate_point_tests (m : Nums) (hm : m.check) {X : EOdd ρ →L[ℂ] EOdd ρ} (Xs : XP ρ →L[ℂ] XP ρ) (hXe : ∀ w : EOdd ρ, Xs (w : XP ρ) = ((X w : EOdd ρ) : XP ρ))
    {x₀ : EOdd ρ} (hid : IdPlusFinRank X) (hres : ‖X (Fodd ρ 0 (parityPres 0) x₀)‖ ≤ (m.R : ℝ))
    (hcon : ‖ContinuousLinearMap.id ℂ (EOdd ρ) - X ∘L dFodd (fun e => parityPres e) 0 x₀‖ ≤ m.Z)
    {ω : ℝ} (hω : ω ≠ 0) (hωc : (thetaX ρ (x₀ : XP ρ)).2 = (ω : ℂ))
    (g : GrowNums) (Gn : ℝ≥0) {t D : ℝ≥0} (hrt : (m.r : ℝ) < t) (ht : t < g.w) (hwω : (g.w : ℝ) ≤ |ω|) (htest : growStep g t D ≤ D)
    (hgH : (g.gH : ℝ) = 1) (hgr : (g.r : ℝ) = ρ) {XA : ℝ} (hXA0 : 0 ≤ XA) (hXA : ‖(kInj ρ Xs).comp (Aop ρ 0 0 (ω : ℂ))‖ ≤ XA)
    (hY : ‖(thetaX ρ (x₀ : XP ρ)).1‖ ≤ g.Y) (hc : ‖cOf ρ (Efix ρ 0 (ω : ℂ) (thetaX ρ (x₀ : XP ρ)).1)‖ ≤ g.c)
    (hZ : ‖Zof ρ (ω : ℂ) (thetaX ρ (x₀ : XP ρ)).1 (Efix ρ 0 (ω : ℂ) (thetaX ρ (x₀ : XP ρ)).1)‖ ≤ g.Z)
    (hG : ‖Gof ρ (ω : ℂ) (thetaX ρ (x₀ : XP ρ)).1 (Efix ρ 0 (ω : ℂ) (thetaX ρ (x₀ : XP ρ)).1)‖ ≤ Gn)
    (hE : ‖Efix ρ 0 (ω : ℂ) (thetaX ρ (x₀ : XP ρ)).1‖ ≤ g.E)
    {Sup s0 s1 : ℝ} (hSup : XA * ((1 - 1 / g.w * (t : ℝ))⁻¹ * growG g.c g.Y g.Z Gn ρ (1 / g.w) t D) ≤ Sup) (hs0 : s0 ≤ XA * Gn)
    (hs1 : s1 ≤ XA * slopeG g.Y g.c g.Z g.E ρ g.e g.τ g.w Gn)
    (harith : 2 * (Sup - s0 - (t : ℝ) * s1) / ((t : ℝ) - m.r) ^ 2 ≤ m.C) :
    ∃! x, x ∈ closedBall x₀ (m.r : ℝ) ∧ Fodd ρ 0 (parityPres 0) x = 0 := by
  have hc' := (Nums.check_iff m).1 hm
  have htw : (t : ℝ) < g.w := by exact_mod_cast ht
  have hr : (m.r : ℝ) < |(thetaX ρ (x₀ : XP ρ)).2.re| := by
    rw [hωc, Complex.ofReal_re]
    exact lt_of_lt_of_le (hrt.trans htw) hwω
  have hcur := hcur_inf_of_tests Xs hXe hω hωc hc'.1.le hc'.2.1 g Gn hrt ht hwω htest hgH hgr hXA0 hXA hY hc hZ hG hE hSup hs0 hs1 harith
  refine lemma2 (F := Fodd ρ 0 (parityPres 0)) (F' := dFodd (fun e => parityPres e) 0) hid hc'.1 hc'.2.1 (fun x hx => ?_) hres hcon hcur hc'.2.2.1 hc'.2.2.2
  have hd : dist x x₀ ≤ m.r := hx
  have h1 : ‖(thetaX ρ (x : XP ρ)).2 - (thetaX ρ (x₀ : XP ρ)).2‖ ≤ m.r := by
    have h2 : ‖(x : XP ρ) - (x₀ : XP ρ)‖ ≤ m.r := by simpa [dist_eq_norm] using hd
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
  have hω' : (thetaX ρ (x : XP ρ)).2.re ≠ 0 := by
    intro h0; rw [h0] at h5; simp at h5; linarith
  exact (DSS.NKFinal.hasFDerivAt_Fodd_zero hω').hasFDerivWithinAt

/-- **`certificate_inf_final` with `hcur` replaced by the program's tests**: the D = ∞ certificate of solution 1 (`m = inf`). -/
theorem certificate_inf_tests {X : EOdd ρ →L[ℂ] EOdd ρ} (Xs : XP ρ →L[ℂ] XP ρ) (hXe : ∀ w : EOdd ρ, Xs (w : XP ρ) = ((X w : EOdd ρ) : XP ρ))
    {x₀ : EOdd ρ} (hid : IdPlusFinRank X) (hres : ‖X (Fodd ρ 0 (parityPres 0) x₀)‖ ≤ (inf.R : ℝ))
    (hcon : ‖ContinuousLinearMap.id ℂ (EOdd ρ) - X ∘L dFodd (fun e => parityPres e) 0 x₀‖ ≤ inf.Z)
    {ω : ℝ} (hω : ω ≠ 0) (hωc : (thetaX ρ (x₀ : XP ρ)).2 = (ω : ℂ))
    (g : GrowNums) (Gn : ℝ≥0) {t D : ℝ≥0} (hrt : (inf.r : ℝ) < t) (ht : t < g.w) (hwω : (g.w : ℝ) ≤ |ω|) (htest : growStep g t D ≤ D)
    (hgH : (g.gH : ℝ) = 1) (hgr : (g.r : ℝ) = ρ) {XA : ℝ} (hXA0 : 0 ≤ XA) (hXA : ‖(kInj ρ Xs).comp (Aop ρ 0 0 (ω : ℂ))‖ ≤ XA)
    (hY : ‖(thetaX ρ (x₀ : XP ρ)).1‖ ≤ g.Y) (hc : ‖cOf ρ (Efix ρ 0 (ω : ℂ) (thetaX ρ (x₀ : XP ρ)).1)‖ ≤ g.c)
    (hZ : ‖Zof ρ (ω : ℂ) (thetaX ρ (x₀ : XP ρ)).1 (Efix ρ 0 (ω : ℂ) (thetaX ρ (x₀ : XP ρ)).1)‖ ≤ g.Z)
    (hG : ‖Gof ρ (ω : ℂ) (thetaX ρ (x₀ : XP ρ)).1 (Efix ρ 0 (ω : ℂ) (thetaX ρ (x₀ : XP ρ)).1)‖ ≤ Gn)
    (hE : ‖Efix ρ 0 (ω : ℂ) (thetaX ρ (x₀ : XP ρ)).1‖ ≤ g.E)
    {Sup s0 s1 : ℝ} (hSup : XA * ((1 - 1 / g.w * (t : ℝ))⁻¹ * growG g.c g.Y g.Z Gn ρ (1 / g.w) t D) ≤ Sup) (hs0 : s0 ≤ XA * Gn)
    (hs1 : s1 ≤ XA * slopeG g.Y g.c g.Z g.E ρ g.e g.τ g.w Gn)
    (harith : 2 * (Sup - s0 - (t : ℝ) * s1) / ((t : ℝ) - inf.r) ^ 2 ≤ inf.C) :
    ∃! x, x ∈ closedBall x₀ (inf.r : ℝ) ∧ Fodd ρ 0 (parityPres 0) x = 0 :=
  certificate_point_tests inf inf_check Xs hXe hid hres hcon hω hωc g Gn hrt ht hwω htest hgH hgr hXA0 hXA hY hc hZ hG hE hSup hs0 hs1 harith

end Point

section Row123

open DSS.NKMajorant DSS.NKMajorantFix

variable {V A : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [NormedCommRing A] [NormedAlgebra ℂ A] [CompleteSpace A]

/-- **Row 123 from the ball about any point** (`fixed_point_majorant_c` with `c = 0`): the statement of `NKMajorantFix.fixed_point_majorant`, proved from `NKHypCurv6.fixed_point_majorant_c`, whose `hcon` asks for a ball
about any `c` with `‖c‖ ≤ ε` and `‖d h − c‖ ≤ ε`. -/
theorem fixed_point_majorant_of_c {F : V → A → A} {φ : ℕ × ℕ → ℝ≥0∞} {t D : ℝ} (ht : 0 < t) (hD : 0 ≤ D) (hF : FMaj F φ t)
    (hstep : ∑' ij : ℕ × ℕ, φ ij * (ENNReal.ofReal t ^ ij.1 * ENNReal.ofReal D ^ ij.2) ≤ ENNReal.ofReal D)
    {d : V → A}
    (hcon : ∀ h : V, ‖h‖ < t → ∃ (ε : ℝ) (q : NNReal), q < 1 ∧ Set.MapsTo (F h) (Metric.closedBall 0 ε) (Metric.closedBall 0 ε) ∧
      LipschitzOnWith q (F h) (Metric.closedBall 0 ε) ∧ ‖d h‖ ≤ ε)
    (hfix : ∀ h : V, ‖h‖ < t → d h = F h (d h)) :
    HasMaj d 0 t (re (supS (iterE φ))) ∧ Summable (fun k => re (supS (iterE φ)) k * t ^ k) ∧ ∑' k, re (supS (iterE φ)) k * t ^ k ≤ D :=
  DSS.NKHypCurv6.fixed_point_majorant_c ht hD hF hstep (fun h hh => by
    obtain ⟨ε, q, hq, hmap, hlip, hd⟩ := hcon h hh
    exact ⟨0, ε, q, hq, hmap, hlip, (norm_zero (E := A)).le.trans ((norm_nonneg _).trans hd), by simpa using hd⟩) hfix

end Row123

end DSS.NKHypNodes3
