import DSS.NKBindOne
import DSS.NKBindNums
import DSS.NKBindContr
import DSS.NKBindRes
import DSS.NKBindNorm


/-!
# The certificate of one box as one theorem about a finite list of numbers (proof/A_all.md §7; #1329, leanbind)

`box_certificate`: from `BoxNumbers.Check` (every inequality between the finitely many numbers of a box, `NKBindNums`) and the statements the numbers
bound, for every real `e ∈ [a, b]` the center `Σ_k cx_k T_k(s)` has exactly one zero of `F e` in the ball of radius `r` about it
(`UniqueZero`), the zero is continuous in `e`, and it is a real, smooth solution (`RealSolution`, `SmoothSol`).

What is proved here from the numbers: `X′` is `1 +` finite rank, the identity outside the block and commutes with the reflection (`NKBindForm`);
the near columns and the column of `ω` on the whole box (`near_col`, `omega_col`: `B` on the ellipse, `τ`, the Ehlich–Zeller step), `X′F`
(`res_col`), `Z` (`contr_box`), the neighborhoods of the nodes (`boxHypL_of_nodes`), the zero and its smoothness (`boxHypL_branch_smooth`).

What is a hypothesis (each is a named argument; the table is `lean/review/leanbind_table.md`): `homegas`, `hreal`, `hynorm`, `hwnorm`, `hMrefl` (the
stored center and matrices); `hnodes`, `hy`, `hw` (the numbers of `grow` at the nodes); `hC`, `hnum` (the numbers on the ellipse and the
contraction of the field there); `hnM` (the column sums of the stored matrices, whence `XO`), `hXAcol` (the weighted column sums of the block at each real `e`: `|a_p| Σ_i |Σ_k T_k M_k(i, p)| ≤ XA`, whence `hXA`, `hXAd` for every `f`); `hflds`, `hfldsW` (the norms
of the real field at each `e`); `hnode`, `hnodeW`, `hnodeR` (the values of the columns and of `X′F` at the nodes: ball arithmetic); `hF`, `hW` (the
columns far from the block); `hcurv` (the second derivative, `C`).
-/

set_option linter.unusedSectionVars false
set_option maxHeartbeats 1600000

namespace DSS.NKBindBox

open Metric Set DSS.NKAlgebra DSS.NKConcrete DSS.NKCert DSS.NKBox DSS.NKNumbers DSS.NKCertificate DSS.NKReal
  DSS.NKFieldWF DSS.NKFinalReal DSS.NKFinalSmooth DSS.NKCenters DSS.NKCenterData DSS.NKBoxLocal DSS.NKBoxCover DSS.NKBindForm
  DSS.NKBindOne DSS.NKNodes DSS.NKCheb DSS.NKComplexE DSS.NKComplexCol DSS.NKColumnBound DSS.NKWideB DSS.NKWideColumn DSS.NKWideOm
  DSS.NKWideContr DSS.NKContrNumbers DSS.NKBindCol DSS.NKBindRes DSS.NKBindNums DSS.NKWideTau5 DSS.NKBindContr DSS.NKBindNorm

variable {ρ : ℝ} [Fact (0 < ρ)]

/-- **The conclusion for one box**: one continuous branch of unique zeros in the balls, each a real, smooth solution. -/
def BoxConcl (ρ : ℝ) [Fact (0 < ρ)] (n : BoxNumbers) (cx : ℕ → EOdd ρ) : Prop :=
  ∃ z : ℝ → EOdd ρ, ContinuousOn z (Icc (n.a : ℝ) n.b) ∧
      (∀ e ∈ Icc (n.a : ℝ) n.b, UniqueZero (Fodd ρ e (parityPres e)) (chebPoly n.K cx n.a n.b e) (n.r : ℝ) (z e)) ∧
      ∀ e ∈ Icc (n.a : ℝ) n.b, RealSolution ρ e (z e) ∧ SmoothSol ρ e (z e)

/-- **The certificate of one box**: from the numbers (`BoxNumbers.Check`) and what they bound, for every real `e ∈ [a, b]` the center
`Σ_k cx_k T_k(s)` has exactly one zero of `F e` in the ball of radius `r` (`UniqueZero`), it depends continuously on `e`, and it is a real,
smooth solution (`RealSolution`, `SmoothSol`). The hypotheses after `hn` are what the numbers bound (the program's ball arithmetic is
trusted for them); each is named in the table of `lean/review/leanbind_table.md`. -/
theorem box_certificate (n : BoxNumbers) (hn : n.Check ρ) (cx : ℕ → EOdd ρ) (Mat : ℕ → Co → Co → ℂ) (E₁ : S ρ)
    -- the center and the stored matrices
    (homegas : ∀ k < n.om.length, omegaR (cx k) = ((n.om.getD k 0 : ℚ) : ℂ))
    (hreal : ∀ k, reflOdd (cx k) = cx k)
    (hynorm : ∀ k < n.K, ‖yR (cx k)‖ ≤ (n.yk.getD k 0 : ℚ)) (hwnorm : ∀ k < n.K, ‖omegaR (cx k)‖ ≤ (n.wk.getD k 0 : ℚ))
    (hMrefl : ∀ k, ∀ i ∈ blockCo n.J n.M, ∀ q ∈ blockCo n.J n.M, Mat k (reflCo i) (reflCo q) = starRingEnd ℂ (Mat k i q))
    -- the nodes' neighborhoods (row 76)
    (hnodesB : ∀ i < n.N, ∃ E₁ : S ρ, NodeBd (Icc (n.a : ℝ) n.b) (chebPoly n.K cx n.a n.b)
      (((n.a : ℝ) + n.b) / 2 + ((n.b : ℝ) - n.a) / 2 * rnode n.N i)
      (((n.b : ℝ) - n.a) / 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) (n.y1.getD i 0) (n.w1.getD i 0)
      (n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩) E₁)
    (hy : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.yk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) +
      n.R' ≤ n.y1.getD i 0)
    (hw : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.wk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) +
      n.R' ≤ n.w1.getD i 0)
    -- the ellipse
    (hC : CNums n.N₀ (Ue (n.vr : ℝ) n.c n.h) (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b) E₁ n.eps1 n.fld.qt n.R')
    (hnum : ∀ e ∈ Ue (n.vr : ℝ) n.c n.h, ∃ (Y : S ρ) (ω : ℂ),
      chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e = (Y, ω) ∧
      ‖cOf ρ (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.cb ∧
      ‖Wof ρ Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.Wb ∧
      ‖Gof ρ ω Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.Gb ∧
      ‖Y1c e Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.y1b ∧
      ‖Z1c e ω Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.z1b ∧
      ‖R1c e ω Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.r1b ∧
      ‖Bop ρ 0 ω‖ ≤ n.ell.kB / ρ ∧ ‖HopT ρ n.N₀ e‖ ≤ n.ell.gH ∧ ‖AopC ρ e ω‖ ≤ n.ell.A ∧ ‖AderC ρ e ω‖ ≤ n.ell.Ad ∧
      ‖Bder ρ ω (Wof ρ Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e)))‖ ≤ n.ell.bW ∧
      ‖Y‖ ≤ n.ell.Yb ∧ Alg.coef ((0 : ℕ), (1 : ℤ)) Y + Alg.coef ((0 : ℕ), (-1 : ℤ)) Y = 0)
    (hnM : ∀ k < n.K', ∀ c ∈ blockCo n.J n.M, ∑ i ∈ blockCo n.J n.M, ‖Mat k i c‖ ≤ (n.nX.getD k 0 : ℚ))
    (hXAcol : ∀ x : ℝ, |x| ≤ 1 → ∀ (Y : S ρ) (ω : ℝ), thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ) = (Y, (ω : ℂ)) →
      ∀ p : Idx, some p ∈ blockCo n.J n.M →
        ‖(1 + ((n.c + n.h * x : ℝ) : ℂ) * (2 * p.1 + 1)) / ((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * (ω : ℂ))‖ *
          ∑ i ∈ blockCo n.J n.M, ‖∑ k ∈ Finset.range n.K', (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval (x : ℂ) * Mat k i (some p)‖ ≤ n.ell.XA)
    -- the real field at each real e
    (hflds : ∀ x : ℝ, |x| ≤ 1 → (0 ≤ n.c + n.h * x ∧ n.c + n.h * x < 1) ∧
      TauFields (Icc (n.a : ℝ) n.b) (chebPoly n.K cx n.a n.b) (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b) E₁ n.eps1
        (n.c + n.h * x) n.fld.x' n.fld.Px n.fld.Ex n.fld.nY n.fld.nZ n.fld.nE n.fld.cn n.fld.Wn n.fld.Gn n.fld.y1 n.fld.z1 n.fld.r1
        n.fld.cx n.fld.Wx n.fld.Gx n.fld.y1x n.fld.z1x n.fld.r1x)
    (hfldsW : ∀ x : ℝ, |x| ≤ 1 → (0 ≤ n.c + n.h * x ∧ n.c + n.h * x < 1) ∧
      TauFieldsW (Icc (n.a : ℝ) n.b) (chebPoly n.K cx n.a n.b) (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b) E₁ n.eps1
        (n.c + n.h * x) n.fld.x' n.fld.Px n.fld.Ex n.fld.nY n.fld.nE n.fld.cn n.fld.Wn n.fld.Gn n.fld.y1 n.fld.z1 n.fld.r1
        n.fld.cx n.fld.Wx n.fld.Gx n.fld.y1x n.fld.z1x n.fld.r1x n.fld.Zn n.fld.Zx)
    -- the values at the nodes (the program's ball arithmetic)
    (hnode : ∀ (p : Idx) (hp : ¬ Even p.2), p.1 ≤ n.J + 1 → 0 < p.2 → p.2.natAbs ≤ n.M₂ → ∀ j < n.N,
      ‖colV (XPoly n.K' (blockCo n.J n.M) Mat n.a n.b) (chebPoly n.K cx n.a n.b) (n.c + n.h * rnode n.N j) (colY p hp)‖ ≤ n.near.m * ρ ^ p.1)
    (hnodeW : ∀ j < n.N,
      ‖colV (XPoly n.K' (blockCo n.J n.M) Mat n.a n.b) (chebPoly n.K cx n.a n.b) (n.c + n.h * rnode n.N j) colW‖ ≤ n.omc.m)
    (hnodeR : ∀ j < n.N, ‖XPoly n.K' (blockCo n.J n.M) Mat n.a n.b (n.c + n.h * rnode n.N j)
      (Fodd ρ (n.c + n.h * rnode n.N j) (parityPres (n.c + n.h * rnode n.N j)) (chebPoly n.K cx n.a n.b (n.c + n.h * rnode n.N j)))‖ ≤ n.resc.m)
    -- the columns far from the block
    (hF : ∀ e ∈ Icc (n.a : ℝ) n.b, ∃ (E₀ : S ρ) (ε : ℝ) (q : NNReal) (ω : ℝ), ω ≠ 0 ∧
      (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).2 = (ω : ℂ) ∧
      FieldContrE (Icc (n.a : ℝ) n.b) e (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)) E₀ ε q ∧ (q : ℝ) ≤ n.qq ∧ ‖cOf ρ E₀‖ ≤ n.fld.cn ∧
      ‖Wof ρ (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).1 E₀‖ ≤ n.fld.Wn ∧
      ‖Gof ρ (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).2 (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).1 E₀‖ ≤ n.fld.Gn ∧
      ‖(1 + (e1 e : ℂ) • (uEl ρ * E₀)) * (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).1‖ ≤ n.fld.y1 ∧
      ‖(1 + (e1 e : ℂ) • (uEl ρ * E₀)) * ((e : ℂ) • (uEl ρ * Zof ρ (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).2
        (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).1 E₀))‖ ≤ n.fld.z1)
    (hW : ∀ e ∈ Icc (n.a : ℝ) n.b, WideAt (XPoly n.K' (blockCo n.J n.M) Mat n.a n.b) (chebPoly n.K cx n.a n.b) (Icc (n.a : ℝ) n.b)
      n.J n.M n.M₂ n.Zwide e)
    -- the second derivative (the program's `C`, nk_box.py:134 `curvature`)
    (hcurv : ∀ e ∈ Icc (n.a : ℝ) n.b, ∀ x ∈ closedBall (chebPoly n.K cx n.a n.b e) (n.r : ℝ),
      ‖XPoly n.K' (blockCo n.J n.M) Mat n.a n.b e ∘L (dFodd (fun e => parityPres e) e x -
        dFodd (fun e => parityPres e) e (chebPoly n.K cx n.a n.b e))‖ ≤ (n.C : ℝ) * ‖x - chebPoly n.K cx n.a n.b e‖) :
    BoxConcl ρ n cx := by
  have hab' : (n.a : ℝ) < n.b := by exact_mod_cast hn.hab
  have hρn : (n.rho : ℝ) = ρ := hn.hρ
  have hvr : (1 : ℝ) < n.vr := by exact_mod_cast hn.hvr
  have hc0 : (0 : ℝ) < n.c₀ := by exact_mod_cast hn.hc0
  have hcos := cos_of_check hn.hcos
  have hcosR := cos_of_check hn.hcosR
  have hc0R : (0 : ℝ) < n.c₀R := by exact_mod_cast hn.hc0R
  have hrefX : ∀ e ∈ Icc (n.a : ℝ) n.b, ∀ v : EOdd ρ, XPoly n.K' (blockCo n.J n.M) Mat n.a n.b e (reflOdd v) =
      reflOdd (XPoly n.K' (blockCo n.J n.M) Mat n.a n.b e v) := fun e _ v =>
    XPoly_refl (blockCo_refl _ _) (blockCo_odd _ _) hMrefl _ _ e v
  have hrefx : ∀ e ∈ Icc (n.a : ℝ) n.b, reflOdd (chebPoly n.K cx n.a n.b e) = chebPoly n.K cx n.a n.b e :=
    fun e _ => reflOdd_chebPoly _ _ hreal _ _ _
  have hXO : ∀ w ∈ Ell (n.vr : ℝ), ‖XhPoly (ρ := ρ) n.K' (blockCo n.J n.M) Mat w‖ ≤ n.ell.XO := fun w hw =>
    (XhPoly_norm_le hvr hn.hK' (blockCo_odd n.J n.M) hnM hw).trans hn.hXO
  have hXd : DifferentiableOn ℂ (XhPoly (ρ := ρ) n.K' (blockCo n.J n.M) Mat) (Ell (n.vr : ℝ)) :=
    (XhPoly_differentiable _ _ _).differentiableOn
  have hXhX : ∀ x : ℝ, |x| ≤ 1 → ∀ w : EOdd ρ, XhPoly n.K' (blockCo n.J n.M) Mat (x : ℂ) (w : XP ρ) =
      ((XPoly n.K' (blockCo n.J n.M) Mat n.a n.b (n.c + n.h * x) w : EOdd ρ) : XP ρ) := fun x _ w =>
    XhPoly_real hab' n.K' (blockCo n.J n.M) Mat x w
  have hnum1 : ∀ e ∈ Ue (n.vr : ℝ) n.c n.h, ∃ (Y : S ρ) (ω : ℂ),
      chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e = (Y, ω) ∧
      ‖cOf ρ (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.cb ∧
      ‖Wof ρ Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.Wb ∧
      ‖Gof ρ ω Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.Gb ∧
      ‖Y1c e Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.y1b ∧
      ‖Z1c e ω Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.z1b ∧
      ‖R1c e ω Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.r1b ∧
      ‖Bop ρ 0 ω‖ ≤ n.ell.kB / ρ ∧ ‖HopT ρ n.N₀ e‖ ≤ n.ell.gH ∧ ‖AopC ρ e ω‖ ≤ n.ell.A := by
    intro e he
    obtain ⟨Y, ω, h1, h2, h3, h4, h5, h6, h7, h8, h9, h10, -, -, -, -⟩ := hnum e he
    exact ⟨Y, ω, h1, h2, h3, h4, h5, h6, h7, h8, h9, h10⟩
  have hnumW1 : ∀ e ∈ Ue (n.vr : ℝ) n.c n.h, ∃ (Y : S ρ) (ω : ℂ),
      chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e = (Y, ω) ∧
      ‖cOf ρ (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.cb ∧
      ‖Wof ρ Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.Wb ∧
      ‖Gof ρ ω Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.Gb ∧
      ‖Z1c e ω Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.z1b ∧
      ‖R1c e ω Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.r1b ∧
      ‖Bop ρ 0 ω‖ ≤ n.ell.kB / ρ ∧ ‖HopT ρ n.N₀ e‖ ≤ n.ell.gH ∧ ‖AopC ρ e ω‖ ≤ n.ell.A ∧ ‖AderC ρ e ω‖ ≤ n.ell.Ad ∧
      ‖Bder ρ ω (Wof ρ Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e)))‖ ≤ n.ell.bW := by
    intro e he
    obtain ⟨Y, ω, h1, h2, h3, h4, h5, h6, h7, h8, h9, h10, h11, h12, -, -⟩ := hnum e he
    exact ⟨Y, ω, h1, h2, h3, h4, h6, h7, h8, h9, h10, h11, h12⟩
  have hnumF1 : ∀ e ∈ Ue (n.vr : ℝ) n.c n.h, ∃ (Y : S ρ) (ω : ℂ),
      chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e = (Y, ω) ∧ ‖Y‖ ≤ n.ell.Yb ∧
      ‖Gof ρ ω Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.Gb ∧
      ‖AopC ρ e ω‖ ≤ n.ell.A ∧ Alg.coef ((0 : ℕ), (1 : ℤ)) Y + Alg.coef ((0 : ℕ), (-1 : ℤ)) Y = 0 := by
    intro e he
    obtain ⟨Y, ω, h1, h2, h3, h4, h5, h6, h7, h8, h9, h10, h11, h12, h13, h14⟩ := hnum e he
    exact ⟨Y, ω, h1, h13, h4, h10, h14⟩
  have hZn' : ((n.near.m : ℝ) + n.near.τ + n.near.ε) / n.c₀ + n.near.ε + n.near.τ ≤ n.near.Z := by exact_mod_cast hn.hZn
  have hZw' : ((n.omc.m : ℝ) + n.omc.τ + n.omc.ε) / n.c₀ + n.omc.ε + n.omc.τ ≤ n.omc.Z := by exact_mod_cast hn.hZw
  have hRr' : ((n.resc.m : ℝ) + n.resc.τ + n.resc.ε) / n.c₀R + n.resc.ε + n.resc.τ ≤ n.R := by exact_mod_cast hn.hRr
  have hh0 : 0 < n.h := by unfold BoxNumbers.h; linarith
  have hwlow : ∀ x : ℝ, |x| ≤ 1 → ∀ (Y : S ρ) (ω : ℝ), thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ) = (Y, (ω : ℂ)) →
      (n.fld.wlow : ℝ) ≤ |ω| := by
    intro x hx Y ω hY
    have hmem : n.c + n.h * x ∈ Icc (n.a : ℝ) n.b := by
      have := abs_le.1 hx
      unfold BoxNumbers.c BoxNumbers.h
      constructor <;> nlinarith [this.1, this.2]
    have h1 := floor_le n.om cx homegas hab' hmem
    rw [hn.hlen] at h1
    rw [omegaR_apply, hY] at h1
    simp only [Complex.ofReal_re] at h1
    have hw0 : (n.fld.wlow : ℝ) ≤ (floor n.om : ℝ) := by exact_mod_cast hn.hwlow
    exact hw0.trans h1
  have hmem : ∀ x : ℝ, |x| ≤ 1 → n.c + n.h * x ∈ Icc (n.a : ℝ) n.b := fun x hx => by
    have := abs_le.1 hx
    unfold BoxNumbers.c BoxNumbers.h
    constructor <;> nlinarith [this.1, this.2]
  have hXA : ∀ x : ℝ, |x| ≤ 1 → ∀ (Y : S ρ) (ω : ℝ), thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ) = (Y, (ω : ℂ)) →
      ∀ f : S ρ, ‖XhPoly n.K' (blockCo n.J n.M) Mat (x : ℂ) ((thetaX ρ).symm (Aop ρ 0 (n.c + n.h * x) (ω : ℂ) f, 0))‖ ≤ n.ell.XA * ‖f‖ := by
    intro x hx Y ω hY f
    have hw := hwlow x hx Y ω hY
    have hw0 : (0 : ℝ) < n.fld.wlow := by exact_mod_cast hn.hwlow0
    have hωne : ω ≠ 0 := fun h => by rw [h, abs_zero] at hw; linarith
    have hex := hmem x hx
    have h1e : 1 + (n.c + n.h * x) ≤ (n.ell.XA : ℝ) := by
      have := hn.hXA1; have := hex.2.trans hn.hef; linarith
    exact hXA_of_cols hn.hK' (blockCo_odd n.J n.M) Mat (x : ℂ) (le_trans (by exact_mod_cast hn.ha) hex.1) hωne h1e (hXAcol x hx Y ω hY) f
  have hXAd : ∀ x : ℝ, |x| ≤ 1 → ∀ (Y : S ρ) (ω : ℝ), thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ) = (Y, (ω : ℂ)) →
      ∀ f : S ρ, ‖XhPoly n.K' (blockCo n.J n.M) Mat (x : ℂ) ((thetaX ρ).symm (Ader ρ (n.c + n.h * x) (ω : ℂ) f, 0))‖ ≤ n.ell.XAd * ‖f‖ := by
    intro x hx Y ω hY f
    have hw := hwlow x hx Y ω hY
    have hw0 : (0 : ℝ) < n.fld.wlow := by exact_mod_cast hn.hwlow0
    have hωne : ω ≠ 0 := fun h => by rw [h, abs_zero] at hw; linarith
    have hex := hmem x hx
    have h1e : 1 + (n.c + n.h * x) ≤ (n.ell.XA : ℝ) := by
      have := hn.hXA1; have := hex.2.trans hn.hef; linarith
    have hXAd' : (n.ell.XA : ℝ) / |ω| ≤ n.ell.XAd := by
      have h0 : (0 : ℝ) ≤ n.ell.XA := by exact_mod_cast hn.hXA0
      exact (div_le_div_of_nonneg_left h0 hw0 hw).trans (by exact_mod_cast hn.hXAdw)
    exact hXAd_of_cols hn.hK' (blockCo_odd n.J n.M) Mat (x : ℂ) (le_trans (by exact_mod_cast hn.ha) hex.1) hωne h1e hXAd'
      (hXAcol x hx Y ω hY) f
  have hZc := contr_box (ρ := ρ) (a := n.a) (b := n.b) (c := n.c) (h := n.h) (J := n.J) (M := n.M) (M₂ := n.M₂) hn.hM₂ hab' rfl rfl
    (N₀ := n.N₀) (x₀C := chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b) (E₁ := E₁) (ε₁ := n.eps1)
    (q := n.fld.qt) (R' := n.R') hvr hC hXd hXO (by exact_mod_cast hn.hXO0) hnum1 hnumW1 hn.hq (XPoly n.K' (blockCo n.J n.M) Mat n.a n.b)
    (chebPoly n.K cx n.a n.b) (Icc (n.a : ℝ) n.b) rfl hXhX (by exact_mod_cast hn.hXA0) (by exact_mod_cast hn.hXAd0) hXA hXAd (by exact_mod_cast hn.hqt) rfl (by exact_mod_cast hn.hx') hflds hfldsW
    (N := n.N) (d := n.d) (by have := hn.hN2; omega) hn.hN1000 hn.hcos.2.1 hn.hd1 hwlow
    (fun p hp hpJ x hx => hn.hτn x hx p.1 hpJ) (fun x hx ω hω => hn.hτw x hx ω hω) hnode hnodeW hc0 hcos hn.hεn hn.hεw hZn' hZw' (by exact_mod_cast hn.hqq)
    hF (fun e he => ⟨le_trans (by exact_mod_cast hn.ha) he.1, he.2.trans hn.hef⟩) hW hrefX hrefx hn.hZ
  have hres : ∀ e ∈ Icc (n.a : ℝ) n.b, ‖XPoly n.K' (blockCo n.J n.M) Mat n.a n.b e
      (Fodd ρ e (parityPres e) (chebPoly n.K cx n.a n.b e))‖ ≤ (n.R : ℝ) := by
    intro e he
    have hs := abs_sOf_le hab' he
    have h1 := res_col (ρ := ρ) (N₀ := n.N₀) (x₀ := chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b) (E₁ := E₁)
      (ε₁ := n.eps1) (q := n.fld.qt) (R' := n.R') (ϱ := n.vr) (c := n.c) (h := n.h) hvr hh0 hC hXd hXO (by exact_mod_cast hn.hXO0)
      hnumF1 (XPoly n.K' (blockCo n.J n.M) Mat n.a n.b) (chebPoly n.K cx n.a n.b) (Icc (n.a : ℝ) n.b) hXhX
      (by exact_mod_cast hn.hXA0) hXA (by exact_mod_cast hn.hqt) rfl (by exact_mod_cast hn.hx') hflds
      (τbar := n.resc.τ) (mbar := n.resc.m) (c₀ := n.c₀R) (εb := n.resc.ε) (N := n.N) (d := n.dR) (by have := hn.hN2; omega) hn.hN1000
      hn.hcosR.2.1 hn.hd1R (fun x hx => hn.hτr x hx) hnodeR hc0R hcosR hn.hεr hs
    have hce : n.c + n.h * sOf (n.a : ℝ) n.b e = e := e_of_s hab' e
    rw [hce] at h1
    exact h1.trans hRr'
  have hnodes : ∀ i < n.N, NodeNums (Icc (n.a : ℝ) n.b) (chebPoly n.K cx n.a n.b)
      (((n.a : ℝ) + n.b) / 2 + ((n.b : ℝ) - n.a) / 2 * rnode n.N i)
      (((n.b : ℝ) - n.a) / 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) (n.y1.getD i 0) (n.w1.getD i 0) := by
    intro i hi
    obtain ⟨E₁', hE⟩ := hnodesB i hi
    obtain ⟨h1, h2, h3, h4, h5, h6, h7, h8, h9, h10, h11, h12, h13, h14, h15, h16, h17⟩ := hn.hrows i hi
    refine nodeNums_of_bd (ρq := n.rho) hn.ha h15 h16 h17 hρn.symm ?_ h1 h2 h3 h4 h5 h6 h7 h8 h9 h10 h11 h12 h13 h14 hE
    have hek := omegaR_chebPoly (ρ := ρ) n.K cx n.a n.b (((n.a : ℝ) + n.b) / 2 + ((n.b : ℝ) - n.a) / 2 * rnode n.N i)
    rw [DSS.NKBoxCover.sOf_node hab'] at hek
    rw [← omegaR_apply, hek]
    rw [show (∑ k ∈ Finset.range n.K, ((Polynomial.Chebyshev.T ℝ (k : ℤ)).eval (rnode n.N i)) * (n.om.getD k 0 : ℚ) : ℝ) =
      ∑ k ∈ Finset.range n.K, ((Polynomial.Chebyshev.T ℝ (k : ℤ)).eval (rnode n.N i)) * (n.om.getD k 0 : ℚ) from rfl]
    push_cast
    refine Finset.sum_congr rfl fun k hk => ?_
    rw [← Complex.coe_smul, homegas k (by rw [hn.hlen]; exact Finset.mem_range.1 hk)]
    simp
  have hmin : ∀ i < n.N, ∀ k : ℕ, 0 ≤ min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) := fun i hi k =>
    le_min (by norm_num) (mul_nonneg (by positivity) (mul_nonneg (gapAt_pos hn.hN2 (fun j hj => rnode_strictAnti hn.hN2 hn.hN1000 hj) hi).le
      (by have : (0 : ℝ) < n.eta := by exact_mod_cast hn.hη
          linarith)))
  have hbox : BoxHypL (Icc (n.a : ℝ) n.b) (chebPoly n.K cx n.a n.b) (XPoly n.K' (blockCo n.J n.M) Mat n.a n.b) (n.R : ℝ) n.Z n.C n.r := by
    exact boxHypL_of_nodes (R' := (n.R' : ℝ)) hab' (by exact_mod_cast hn.ha) (by exact_mod_cast hn.hb) hn.hN2 hn.hN1000
      (by exact_mod_cast hn.hη) cx (fun k => blockOp (dl k) (blockCo n.J n.M) (Mat k)) (by exact_mod_cast hn.hRR)
      (fun i => (n.y1.getD i 0 : ℝ)) (fun i => (n.w1.getD i 0 : ℝ)) hnodes
      (fun i hi => (add_le_add (Finset.sum_le_sum fun k hk =>
        mul_le_mul_of_nonneg_right (hynorm k (Finset.mem_range.1 hk)) (hmin i hi k)) le_rfl).trans (hy i hi))
      (fun i hi => (add_le_add (Finset.sum_le_sum fun k hk =>
        mul_le_mul_of_nonneg_right (hwnorm k (Finset.mem_range.1 hk)) (hmin i hi k)) le_rfl).trans (hw i hi))
      (fun e _ => idfin_XPoly hn.hK' (blockCo n.J n.M) Mat _ _ e) hres hZc hcurv
  have hc : Closes (n.R : ℝ) n.Z n.C n.r := (Nums.check_iff ⟨n.R, n.Z, n.C, n.r⟩).1 hn.hclose
  have hgap := gap_of_floor n.om cx homegas hab' hn.hr1 hn.hfloor
  rw [hn.hlen] at hgap
  obtain ⟨z, hzc, hz, hs⟩ := boxHypL_branch_smooth hbox hc (continuous_chebPoly _ _ _ _).continuousOn
    (continuous_chebPoly _ _ _ _).continuousOn (fun e _ => reflOdd_chebPoly _ _ hreal _ _ _) hgap
  exact ⟨z, hzc, hz, hs⟩

end DSS.NKBindBox