import DSS.NKHypNodes2
import DSS.NKHypCurv6

/-!
# `box_certificate_nodes3`: the capstone with the program's own curvature bound (#1329, leancap, row 146)

`NKHypNodes2.box_certificate_nodes2` took `hcurv` from `hcurv_of_nodes`, whose arithmetic `harith` uses the cruder `C = 1/(1 − r₂/wlow) · XA · Gn/((r₂ − r)/2)²`.
`box_certificate_nodes3` takes it from `NKHypCurv6.hcurv_of_nodes6`, the bound that `nk_point.py` `curvature` computes and `grow`'s test backs:
`C ≥ 2 (Sup − s0 − t s1)/(t − r)²` with `Sup ≥ XA k(t) G(t)`, `s0 ≤ XA Gn`, `s1 ≤ XA · slopeG`. So one theorem says: if the program's tests pass, the solution exists.

How the two sets of hypotheses overlap (one of each pair is kept):

* `NodeOK2` gives `NodeOK` (`nodeOK_of_ok2`), the form `hcurv_of_nodes6` takes: `hok` stays `NodeOK2` and the proof passes `(nd i).toD n i`.
* `xa0 : ℕ → ℝ` with `hnodeXA`, `hnumXA` (nodes2, one number per node) is the case `xa0 i p = xa0 i` of the column version of `hcurv_of_nodes6` (`xa : ℕ → Idx → ℝ`, one number per
  node and column). `hnodeXAW`, `xaW` is the same statement as that `hnodeXA` with `xaW` in place of `xa`. So one `xa`, one `hnodeXA` stay. `hnum` (`… ≤ XA`, `XA = n.ell.XA`) and
  `hnumAW` (`… ≤ aw |ν|`, the wide columns' weights) are different arithmetic on the same `xa`; both stay.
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

end DSS.NKHypNodes3
