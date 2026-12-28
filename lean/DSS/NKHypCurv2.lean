import DSS.NKHypCurv
import DSS.NKMajorant

/-!
# `hcurv` with the majorant of `X′K` (`nk_point.py` `curvature`, `grow`, `slope`; #1329, leancurv2, proof/FORMAL.md row 122)

`hcurv_of_majorant` is `NKHypCurv.hcurv_of_nodes` with `C = 2 (S(t) − S(0) − t S′(0))/(t − r)²` in place of Cauchy's `4M/(r₂ − r)²`. What replaces the bound `M` of `X′K` on the ball of radius `r₂` is the majorant of
`gK` (`= X′K` of the node's field, as a function of `y` near the center): at each node, `gK(x₀ + h) = Σₖ pₖ(h, …, h)` for `‖h‖ < r₂` with `pₖ` continuous `k`-linear and `‖pₖ‖ ≤ sₖ`, `sₖ ≥ 0`. That is the hypothesis `hmaj`
(a named hypothesis: `NKMajorant` gives the rules for the `sₖ`, but the node's field is not rebuilt from them here), with `Σ sₖ r₂ᵏ` summable and bounded by `Sup`, `s0 ≤ s₀`, `s1 ≤ s₁` (the program's `grow` and `slope`),
and the arithmetic `harith`. The old theorem stays.
-/

set_option linter.unusedSectionVars false
set_option maxHeartbeats 1600000

namespace DSS.NKHypCurv2

open Metric Set DSS.NKHypCurv

section Reach

open DSS.NKWideBound DSS.NKBindBox DSS.NKWideContr DSS.NKColumnProg DSS.NKContrNumbers DSS.NKBindForm DSS.NKWideOm DSS.NKLipT DSS.NKComplexCol DSS.NKCenterData DSS.NKConcrete DSS.NKColumnBound DSS.NKBoxLocal DSS.NKBoxCover DSS.NKCenters DSS.NKCheb DSS.NKReal DSS.NKBoxArith DSS.NKBindCol DSS.NKBindNums DSS.NKAlgebra DSS.NKWide DSS.NKWideColumn DSS.NKWideTau DSS.NKWideB DSS.NKWideDelta DSS.NKComplexE DSS.NKFieldWF DSS.NKBindNorm DSS.NKHypGrow DSS.NKHypParity DSS.NKCert DSS.NKBox DSS.NKNumbers DSS.NKCertificate DSS.NKFinalReal DSS.NKFinalSmooth DSS.NKBindOne DSS.NKNodes DSS.NKWideTau5 DSS.NKBindContr DSS.NKBindRes DSS.NKHigh Filter Topology

variable {ρ : ℝ} [Fact (0 < ρ)]

/-- `X′K` of the field at the Chebyshev parameter `s` (`e = c + h s`): the map `g` of `hcurv_of_nodes`. -/
noncomputable def gK (n : BoxNumbers) (Mat : ℕ → Co → Co → ℂ) (s : ℝ) (y : XP ρ) : XP ρ :=
  XhP n.K' (blockCo n.J n.M) Mat (s : ℂ) ((thetaX ρ).symm (DSS.NKHypCurv.Kt ρ (n.c + n.h * s) (thetaX ρ y), 0))

/-- **`hcurv` from the majorant** (item 5 of leancurv2). `hmaj` is the majorant of `gK` at each node's center; `harith` is the program's `curvature`
(`2 (S(t) − S(0) − t S′(0))/(t − r)²` with `t = r₂`). -/
theorem hcurv_of_majorant (n : BoxNumbers) (hn : n.CheckP ρ) (hr0 : 0 ≤ (n.r : ℝ)) (cx : ℕ → EOdd ρ) (Mat : ℕ → Co → Co → ℂ) (nd : ℕ → NodeD)
    (homegas : ∀ k < n.om.length, omegaR (cx k) = ((n.om.getD k 0 : ℚ) : ℂ))
    (hynorm : ∀ k < n.K, ‖yR (cx k)‖ ≤ (n.yk.getD k 0 : ℚ)) (hwnorm : ∀ k < n.K, ‖omegaR (cx k)‖ ≤ (n.wk.getD k 0 : ℚ))
    (hy : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.yk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) + n.R' ≤ n.y1.getD i 0)
    (hw : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.wk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) + n.R' ≤ n.w1.getD i 0)
    (hok : ∀ i < n.N, NodeOK n cx (nd i) i)
    {r₂ : ℝ} (hr₂ : (n.r : ℝ) < r₂) (hr₂R : r₂ < n.R') (hr₂w : r₂ < n.fld.wlow)
    (sq : ℕ → ℝ) (hsum : Summable (fun k => sq k * r₂ ^ k)) {Sup s0 s1 : ℝ} (hS : ∑' k, sq k * r₂ ^ k ≤ Sup) (h0 : s0 ≤ sq 0) (h1 : s1 ≤ sq 1)
    (hmaj : ∀ s : ℝ, |s| ≤ 1 → ∃ p : FormalMultilinearSeries ℂ (XP ρ) (XP ρ), (∀ k, ‖p k‖ ≤ sq k) ∧
      ∀ h : XP ρ, ‖h‖ < r₂ → HasSum (fun k => p k fun _ => h) (gK n Mat s ((chebPoly n.K cx n.a n.b (n.c + n.h * s) : EOdd ρ) + h)))
    (harith : 2 * (Sup - s0 - r₂ * s1) / (r₂ - n.r) ^ 2 ≤ n.C) :
    ∀ e ∈ Icc (n.a : ℝ) n.b, ∀ x ∈ closedBall (chebPoly n.K cx n.a n.b e) (n.r : ℝ),
      ‖XPoly n.K' (blockCo n.J n.M) Mat n.a n.b e ∘L (dFodd (fun e => parityPres e) e x -
        dFodd (fun e => parityPres e) e (chebPoly n.K cx n.a n.b e))‖ ≤ (n.C : ℝ) * ‖x - chebPoly n.K cx n.a n.b e‖ := by
  have hρ : 0 < ρ := Fact.out
  have hab' : (n.a : ℝ) < n.b := by exact_mod_cast hn.hab
  have hwl0 : (0 : ℝ) < n.fld.wlow := by exact_mod_cast hn.hwlow0
  intro e he
  obtain ⟨s, hs, hse⟩ : ∃ s : ℝ, |s| ≤ 1 ∧ e = n.c + n.h * s := ⟨sOf (n.a : ℝ) n.b e, abs_sOf_le hab' he, (e_of_s hab' e).symm⟩
  subst hse
  obtain ⟨ω, hω0, hωw, hωc, hreach⟩ := reach_at n hn hr0 cx nd homegas hynorm hwnorm hy hw hok hr₂R hr₂w s hs
  intro x hx
  set e := n.c + n.h * s with he_def
  have hemem : e ∈ Icc (n.a : ℝ) n.b := hmemBox n hab' hs
  have ha0 : (0 : ℝ) ≤ n.a := by exact_mod_cast hn.ha
  have he0 : 0 ≤ e := ha0.trans hemem.1
  have heef : e ≤ n.ef := hemem.2.trans (by exact_mod_cast hn.hef)
  set x0 : EOdd ρ := chebPoly n.K cx n.a n.b e with hx0
  set Xs : XP ρ →L[ℂ] XP ρ := XhP n.K' (blockCo n.J n.M) Mat (s : ℂ) with hXs
  have hXe : ∀ w : EOdd ρ, Xs (w : XP ρ) = ((XPoly n.K' (blockCo n.J n.M) Mat n.a n.b e w : EOdd ρ) : XP ρ) := fun w => XhP_real hab' _ _ _ s w
  set linC : XP ρ →L[ℂ] XP ρ := ((thetaX ρ).symm : S ρ × ℂ →L[ℂ] XP ρ).comp ((linF ρ).comp (thetaX ρ : XP ρ →L[ℂ] S ρ × ℂ)) with hlinC
  let g : XP ρ → XP ρ := fun y => Xs ((thetaX ρ).symm (Kt ρ e (thetaX ρ y), 0))
  -- the field at the points of the ball
  have hnorm_y : ∀ y : XP ρ, ‖y - (x0 : XP ρ)‖ = ‖(thetaX ρ y).1 - (thetaX ρ (x0 : XP ρ)).1‖ + ‖(thetaX ρ y).2 - (ω : ℂ)‖ := by
    intro y
    rw [norm_XP]
    simp [hωc]
  have hA : ∀ y : XP ρ, ‖y - (x0 : XP ρ)‖ ≤ r₂ → ∃ (E' : S ρ) (ε : ℝ) (q : NNReal), FieldContr e (thetaX ρ y) E' ε q ∧
      ‖Gof ρ (thetaX ρ y).2 (thetaX ρ y).1 E'‖ ≤ n.fld.Gn := by
    intro y hy
    exact hreach (thetaX ρ y).1 (thetaX ρ y).2 (by rw [← hnorm_y y]; exact hy)
  -- differentiability
  have hderiv : ∀ y : XP ρ, ‖y - (x0 : XP ρ)‖ ≤ r₂ → ∃ L : S ρ × ℂ →L[ℂ] S ρ × ℂ, HasFDerivAt (Fmap ρ e) L (thetaX ρ y) := fun y hy => by
    obtain ⟨E', ε, q, hF, -⟩ := hA y hy
    obtain ⟨L, dE, hL, -⟩ := hasFDerivAt_Fmap hF
    exact ⟨L, hL⟩
  have hgeq : ∀ y : XP ρ, g y = Xs (linC y) - Xs (Fx ρ e y) := by
    intro y
    have h1 : (thetaX ρ).symm (Fmap ρ e (thetaX ρ y)) = (thetaX ρ).symm (linF ρ (thetaX ρ y)) - (thetaX ρ).symm (Kt ρ e (thetaX ρ y), 0) := by
      rw [Fmap_eq, map_sub]
    simp only [g, Fx, hlinC, ContinuousLinearMap.comp_apply, ContinuousLinearEquiv.coe_coe, h1]
    rw [← map_sub]; congr 1; abel
  have hg_hasD : ∀ (y : XP ρ) (L : S ρ × ℂ →L[ℂ] S ρ × ℂ), HasFDerivAt (Fmap ρ e) L (thetaX ρ y) →
      HasFDerivAt g (Xs.comp linC - Xs.comp (((thetaX ρ).symm : S ρ × ℂ →L[ℂ] XP ρ).comp (L.comp (thetaX ρ : XP ρ →L[ℂ] S ρ × ℂ)))) y := by
    intro y L hL
    have h1 : HasFDerivAt (fun y => Xs (linC y)) (Xs.comp linC) y := (Xs.comp linC).hasFDerivAt
    have h2 : HasFDerivAt (fun y => Xs (Fx ρ e y)) (Xs.comp (((thetaX ρ).symm : S ρ × ℂ →L[ℂ] XP ρ).comp (L.comp (thetaX ρ : XP ρ →L[ℂ] S ρ × ℂ)))) y :=
      Xs.hasFDerivAt.comp y (hasFDerivAt_Fx ρ hL)
    have h3 : g = fun y => Xs (linC y) - Xs (Fx ρ e y) := funext hgeq
    rw [h3]; exact h1.sub h2
  -- the operator bound
  have hxn : ‖(x : XP ρ) - (x0 : XP ρ)‖ ≤ n.r := by
    have := mem_closedBall_iff_norm.1 hx
    exact this
  have hxr : ‖(x : XP ρ) - (x0 : XP ρ)‖ ≤ r₂ := hxn.trans hr₂.le
  have hx0r : ‖(x0 : XP ρ) - (x0 : XP ρ)‖ ≤ r₂ := by rw [sub_self, norm_zero]; linarith [hr0]
  obtain ⟨Lx, hLx⟩ := hderiv (x : XP ρ) hxr
  obtain ⟨L0, hL0⟩ := hderiv (x0 : XP ρ) hx0r
  have hC0 : (0 : ℝ) ≤ n.C := ((Nums.check_iff ⟨n.R, n.Z, n.C, n.r⟩).1 hn.hclose).2.1
  have hC0 : (0 : ℝ) ≤ n.C := ((Nums.check_iff ⟨n.R, n.Z, n.C, n.r⟩).1 hn.hclose).2.1
  refine ContinuousLinearMap.opNorm_le_bound _ (mul_nonneg hC0 (norm_nonneg _)) fun v => ?_
  obtain ⟨pS, hpS, hfS⟩ := hmaj s hs
  have hcau := DSS.NKMajorant.second_diff_C (f := g) (x₀ := (x0 : XP ρ)) hpS hsum hfS hr₂ hxn (v : XP ρ) hS h0 h1 harith
  have e1 := coe_dFodd (fun e => parityPres e) hLx v
  have e2 := coe_dFodd (fun e => parityPres e) hL0 v
  have hfx : fderiv ℂ g (x : XP ρ) (v : XP ρ) = Xs (linC (v : XP ρ)) - Xs ((thetaX ρ).symm (Lx (thetaX ρ (v : XP ρ)))) := by
    rw [(hg_hasD _ Lx hLx).fderiv]; rfl
  have hf0 : fderiv ℂ g (x0 : XP ρ) (v : XP ρ) = Xs (linC (v : XP ρ)) - Xs ((thetaX ρ).symm (L0 (thetaX ρ (v : XP ρ)))) := by
    rw [(hg_hasD _ L0 hL0).fderiv]; rfl
  have hval : ((XPoly n.K' (blockCo n.J n.M) Mat n.a n.b e ∘L (dFodd (fun e => parityPres e) e x - dFodd (fun e => parityPres e) e x0)) v : EOdd ρ) =
      ((XPoly n.K' (blockCo n.J n.M) Mat n.a n.b e (dFodd (fun e => parityPres e) e x v - dFodd (fun e => parityPres e) e x0 v) : EOdd ρ)) := rfl
  have hnormE : ‖(XPoly n.K' (blockCo n.J n.M) Mat n.a n.b e ∘L (dFodd (fun e => parityPres e) e x - dFodd (fun e => parityPres e) e x0)) v‖ =
      ‖fderiv ℂ g (x : XP ρ) (v : XP ρ) - fderiv ℂ g (x0 : XP ρ) (v : XP ρ)‖ := by
    rw [hfx, hf0]
    have h1 : ‖(XPoly n.K' (blockCo n.J n.M) Mat n.a n.b e ∘L (dFodd (fun e => parityPres e) e x - dFodd (fun e => parityPres e) e x0)) v‖ =
        ‖((XPoly n.K' (blockCo n.J n.M) Mat n.a n.b e (dFodd (fun e => parityPres e) e x v - dFodd (fun e => parityPres e) e x0 v) : EOdd ρ) : XP ρ)‖ := rfl
    rw [h1, ← hXe, Submodule.coe_sub, e1, e2, map_sub, ← norm_neg]
    congr 1; abel
  rw [hnormE]
  refine hcau.trans ?_
  have hvn : ‖(v : XP ρ)‖ = ‖v‖ := rfl
  have hxx : ‖(x : XP ρ) - (x0 : XP ρ)‖ = ‖x - x0‖ := rfl
  rw [hvn, hxx]



end Reach

end DSS.NKHypCurv2
