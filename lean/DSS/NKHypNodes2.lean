import DSS.NKHypCurv

/-!
# `box_certificate_nodes2`: the capstone without `hdE`, `hEball`, `hcurv` and `Check.hXA1` (#1329, leancurv, row 103)

`NKHypGrow.box_certificate_nodes` with every hypothesis that `NKHypDE`, `NKHypParity` and `NKHypCurv` remove replaced by numbers:

* `dE1`, `dEx`, `dEσ`, `EllData.dE` and their `∀ e′` statements are gone: `NodeOK2`, `NodeSigOK2`, `EllData2` ask for the numbers of `change` (`E_mid`, `row`, `out`, `eps`, `ηm`) and
  `qmov ≤ 2 eps` (`nodeOK_of_ok2`, `nodeSigOK_of_ok2`, `ellData_of_data2`);
* `hEball` is derived (`hEball_of_data2`) from the numbers of the ellipse;
* `hcurv` is derived (`hcurv_of_nodes`) from a free radius `r₂` with `r < r₂ < R′`, `r₂ < wlow` and the arithmetic `harith` (the program's `C`);
* `Check.hXA1 : 1 + ef ≤ XA` is gone (`CheckP`): `box_certificate2` runs the chain with `X̂ ∘ P` and asks `hAf : 1/√(1 + wlow²) + ef ≤ XA`.
-/

set_option linter.unusedSectionVars false
set_option maxHeartbeats 1600000

namespace DSS.NKHypNodes2

open Metric Set DSS.NKWideBound DSS.NKBindBox DSS.NKWideContr DSS.NKColumnProg DSS.NKContrNumbers DSS.NKBindForm DSS.NKWideOm DSS.NKLipT DSS.NKComplexCol DSS.NKCenterData DSS.NKConcrete DSS.NKColumnBound DSS.NKBoxLocal DSS.NKBoxCover DSS.NKCenters DSS.NKCheb DSS.NKReal DSS.NKBoxArith DSS.NKBindCol DSS.NKBindNums DSS.NKAlgebra DSS.NKWide DSS.NKWideColumn DSS.NKWideTau DSS.NKWideB DSS.NKWideDelta DSS.NKComplexE DSS.NKFieldWF DSS.NKBindNorm DSS.NKHypGrow DSS.NKHypDE DSS.NKHypParity DSS.NKHypCurv DSS.NKCert DSS.NKBox DSS.NKNumbers DSS.NKCertificate DSS.NKFinalReal DSS.NKFinalSmooth DSS.NKBindOne DSS.NKNodes DSS.NKWideTau5 DSS.NKBindContr DSS.NKBindRes Filter Topology

variable {ρ : ℝ} [Fact (0 < ρ)]

/-- **`box_certificate_nodes2`**: `box_certificate_nodes` without `hdE`, `hEball`, `hcurv` and the parity condition. What it trusts is the table in `rows.md` of #1329 (leancurv). -/
theorem box_certificate_nodes2 (n : BoxNumbers) (hn : n.CheckP ρ) (hr0 : 0 ≤ (n.r : ℝ)) (cx : ℕ → EOdd ρ) (Mat : ℕ → Co → Co → ℂ) (E₁ : S ρ)
    (nd : ℕ → NodeD2)
    (homegas : ∀ k < n.om.length, omegaR (cx k) = ((n.om.getD k 0 : ℚ) : ℂ))
    (hreal : ∀ k, reflOdd (cx k) = cx k)
    (hynorm : ∀ k < n.K, ‖yR (cx k)‖ ≤ (n.yk.getD k 0 : ℚ)) (hwnorm : ∀ k < n.K, ‖omegaR (cx k)‖ ≤ (n.wk.getD k 0 : ℚ))
    (hMrefl : ∀ k, ∀ i ∈ blockCo n.J n.M, ∀ q ∈ blockCo n.J n.M, Mat k (reflCo i) (reflCo q) = starRingEnd ℂ (Mat k i q))
    (hy : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.yk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) + n.R' ≤ n.y1.getD i 0)
    (hw : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.wk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) + n.R' ≤ n.w1.getD i 0)
    (hgaugek : ∀ k, Alg.coef ((0 : ℕ), (1 : ℤ)) (yR (cx k)) + Alg.coef ((0 : ℕ), (-1 : ℤ)) (yR (cx k)) = 0) (hell : EllData2 ρ n cx E₁)
    (hnM : ∀ k < n.K', ∀ c ∈ blockCo n.J n.M, ∑ i ∈ blockCo n.J n.M, ‖Mat k i c‖ ≤ (n.nX.getD k 0 : ℚ))
    (xa0 : ℕ → ℝ)
    (hnodeXA : ∀ i < n.N, ∀ ω₀ : ℝ, (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).2 = (ω₀ : ℂ) →
      ∀ p : Idx, some p ∈ blockCo n.J n.M →
        ‖(1 + ((ekB n i : ℝ) : ℂ) * (2 * p.1 + 1)) / ((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * (ω₀ : ℂ))‖ *
          ∑ i' ∈ blockCo n.J n.M, ‖∑ k ∈ Finset.range n.K', (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval ((rnode n.N i : ℝ) : ℂ) * Mat k i' (some p)‖ ≤ xa0 i)
    (hnumXA : ∀ i < n.N, xa0 i * (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) +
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
    (xaW : ℕ → Idx → ℝ) (aw : ℕ → ℝ)
    (hnodeXAW : ∀ i < n.N, ∀ ω₀ : ℝ, (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).2 = (ω₀ : ℂ) →
      ∀ p : Idx, some p ∈ blockCo n.J n.M →
        ‖(1 + ((ekB n i : ℝ) : ℂ) * (2 * p.1 + 1)) / ((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * (ω₀ : ℂ))‖ *
          ∑ i' ∈ blockCo n.J n.M, ‖∑ k ∈ Finset.range n.K', (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval ((rnode n.N i : ℝ) : ℂ) * Mat k i' (some p)‖ ≤ xaW i p)
    (hnumAW : ∀ i < n.N, ∀ p : Idx, some p ∈ blockCo n.J n.M → xaW i p * (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) +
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
    {r₂ : ℝ} (hr₂ : (n.r : ℝ) < r₂) (hr₂R : r₂ < n.R') (hr₂w : r₂ < n.fld.wlow)
    (harith : 1 / (1 - r₂ / n.fld.wlow) * n.ell.XA * n.fld.Gn / ((r₂ - n.r) / 2) ^ 2 ≤ n.C)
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
  have hXAcol := hXAcol_of_nodesP n hn cx Mat homegas hwnorm hw' hnM (fun i _ => xa0 i) (fun _ => n.ell.XA) hnodeXA (fun i hi _ _ => hnumXA i hi)
  have hcurv := hcurv_of_nodes n hn hr0 cx Mat (fun i => (nd i).toD n i) homegas hynorm hwnorm hy hw hnd hXAcol hAf hr₂ hr₂R hr₂w harith
  have hokσ' : ∀ i < n.N, ∀ l < L, NodeSigOK n cx (σ l) ((nodeσ i l).toS n i) i := fun i hi l hl =>
    nodeSigOK_of_ok2 n hn cx (hσ0 l hl) (nodeσ i l) hi (hokσ i hi l hl)
  exact box_certificate2 n hn cx Mat E₁ homegas hreal hynorm hwnorm hMrefl (nodeBd_of_okP n hn cx (fun i => (nd i).toD n i) homegas hnd hw1nn) hy hw
    (hC_hnum_of_dataP n hn hr0 cx E₁ hynorm hwnorm hgaugek hell0).1 (hC_hnum_of_dataP n hn hr0 cx E₁ hynorm hwnorm hgaugek hell0).2 hnM hXAcol
    hflds.1 hflds.2 hnode hnodeW hnodeR (hF_of_nodesP n hn hr0 cx (fun i => (nd i).toD n i) homegas hynorm hwnorm hy hw ykx hykx hy1x hnd hqn)
    (hW_of_nodesP n hn hr0 cx Mat (fun i => (nd i).toD n i) homegas hynorm hwnorm hy hw ykx hykx hy1x hnd hqn hnM xaW aw hnodeXAW hnumAW L σ hσ0 ykσ hykσ
      (fun i l => (nodeσ i l).toS n i) hy1σ hokσ' mv hmv kk hkk haw0 hq hqx hwide) hcurv hAf

end DSS.NKHypNodes2
