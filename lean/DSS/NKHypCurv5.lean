import DSS.NKHypCurv4

/-!
# The contraction about the center at a node, and the norms at the center (#1329, leancurv4, proof/FORMAL.md rows 137 ff.)

`NKHypGrow.nodeBd_fixed` gives, for every `(e′, Y, ω)` in the node's reach, a `q`-Lipschitz self-map `Φ_{e′}(·; Y, ω)` of the ball `B(E₁, ε₁)` about the node's fixed point `E₁`.
`BallContr` (NKHypCurv3) asks for a ball about the center's fixed point `E₀` of `Φ(·; ω + δ h, Y + L h)` for every `‖h‖ < t`.
The two balls differ, and `reach_at` (about each point's own fixed point) does not serve. A ball `B(E₀, ε₁ − d₀)` about `E₀`, with `d₀ ≥ ‖E₀ − E₁‖`, lies in `B(E₁, ε₁)` and is mapped into itself
by every `Φ_h` exactly when `2 d₀ + step(0) ≤ (1 − q) ε₁` (`recenter`), with `d₀ = step(0) / (1 − q)` (`fix_dist_le`). The program's test is `step(0) < (1 − q) ε₁` only.
So the node's data prove `BallContr` under the named inequality `hrad`: `2 · step(0)/(1 − q) + step(0) ≤ (1 − q) ε₁` at every node.
-/

set_option linter.unusedSectionVars false
set_option maxHeartbeats 1600000

namespace DSS.NKHypCurv5

section Abstract

open Metric Set

variable {A : Type*} [NormedAddCommGroup A]

/-- A fixed point in the ball of a `q`-Lipschitz self-map is within `r / (1 − q)` of a point whose residual is at most `r`. -/
theorem fix_dist_le {Φ : A → A} {E₁ E₀ : A} {ε₁ q r : ℝ} (hq1 : q < 1)
    (hlip : ∀ E ∈ closedBall E₁ ε₁, ∀ E' ∈ closedBall E₁ ε₁, ‖Φ E - Φ E'‖ ≤ q * ‖E - E'‖)
    (hE₀ : E₀ ∈ closedBall E₁ ε₁) (hE₁ : E₁ ∈ closedBall E₁ ε₁) (hfix : Φ E₀ = E₀) (hres : ‖Φ E₁ - E₁‖ ≤ r) :
    ‖E₀ - E₁‖ ≤ r / (1 - q) := by
  rw [le_div_iff₀ (by linarith)]
  have h1 := hlip E₀ hE₀ E₁ hE₁
  rw [hfix] at h1
  have h2 : ‖E₀ - E₁‖ ≤ ‖E₀ - Φ E₁‖ + ‖Φ E₁ - E₁‖ := by
    calc ‖E₀ - E₁‖ = ‖(E₀ - Φ E₁) + (Φ E₁ - E₁)‖ := by congr 1; abel
      _ ≤ _ := norm_add_le _ _
  nlinarith [norm_nonneg (E₀ - E₁)]

/-- **The ball about a point near the node's fixed point.** If `Φ` is `q`-Lipschitz on `B(E₁, ε₁)`, `‖Φ E₁ − E₁‖ ≤ r`, `‖E₀ − E₁‖ ≤ d₀` and `2 d₀ + r ≤ (1 − q) ε₁`,
then `B(E₀, ε₁ − d₀)` is nonempty (`d₀ < ε₁`), is mapped into itself by `Φ` and `Φ` is `q`-Lipschitz on it. -/
theorem recenter {Φ : A → A} {E₁ E₀ : A} {ε₁ q r d₀ : ℝ} (hε : 0 < ε₁) (hq0 : 0 ≤ q)
    (hlip : ∀ E ∈ closedBall E₁ ε₁, ∀ E' ∈ closedBall E₁ ε₁, ‖Φ E - Φ E'‖ ≤ q * ‖E - E'‖)
    (hres : ‖Φ E₁ - E₁‖ ≤ r) (hd : ‖E₀ - E₁‖ ≤ d₀) (hc : 2 * d₀ + r ≤ (1 - q) * ε₁) :
    0 < ε₁ - d₀ ∧ MapsTo Φ (closedBall E₀ (ε₁ - d₀)) (closedBall E₀ (ε₁ - d₀)) ∧
      ∀ E ∈ closedBall E₀ (ε₁ - d₀), ∀ E' ∈ closedBall E₀ (ε₁ - d₀), ‖Φ E - Φ E'‖ ≤ q * ‖E - E'‖ := by
  have hr0 : 0 ≤ r := (norm_nonneg _).trans hres
  have hd0 : 0 ≤ d₀ := (norm_nonneg _).trans hd
  have hpos : 0 < ε₁ - d₀ := by nlinarith
  have hsub : closedBall E₀ (ε₁ - d₀) ⊆ closedBall E₁ ε₁ := fun E hE => by
    rw [mem_closedBall_iff_norm] at hE ⊢
    calc ‖E - E₁‖ = ‖(E - E₀) + (E₀ - E₁)‖ := by congr 1; abel
      _ ≤ ‖E - E₀‖ + ‖E₀ - E₁‖ := norm_add_le _ _
      _ ≤ ε₁ := by linarith
  have hE₀ : E₀ ∈ closedBall E₁ ε₁ := by
    rw [mem_closedBall_iff_norm]; linarith
  have hE₁ : E₁ ∈ closedBall E₁ ε₁ := mem_closedBall_self hε.le
  refine ⟨hpos, fun E hE => ?_, fun E hE E' hE' => hlip E (hsub hE) E' (hsub hE')⟩
  have hEb := hsub hE
  have h1 := hlip E hEb E₀ hE₀
  have h2 := hlip E₀ hE₀ E₁ hE₁
  rw [mem_closedBall_iff_norm] at hE ⊢
  have h3 : ‖Φ E - E₀‖ ≤ ‖Φ E - Φ E₀‖ + (‖Φ E₀ - Φ E₁‖ + ‖Φ E₁ - E₁‖ + ‖E₁ - E₀‖) := by
    calc ‖Φ E - E₀‖ = ‖(Φ E - Φ E₀) + ((Φ E₀ - Φ E₁) + (Φ E₁ - E₁) + (E₁ - E₀))‖ := by congr 1; abel
      _ ≤ ‖Φ E - Φ E₀‖ + ‖(Φ E₀ - Φ E₁) + (Φ E₁ - E₁) + (E₁ - E₀)‖ := norm_add_le _ _
      _ ≤ _ := by
        gcongr
        calc ‖(Φ E₀ - Φ E₁) + (Φ E₁ - E₁) + (E₁ - E₀)‖ ≤ ‖(Φ E₀ - Φ E₁) + (Φ E₁ - E₁)‖ + ‖E₁ - E₀‖ := norm_add_le _ _
          _ ≤ ‖Φ E₀ - Φ E₁‖ + ‖Φ E₁ - E₁‖ + ‖E₁ - E₀‖ := by gcongr; exact norm_add_le _ _
  rw [norm_sub_rev E₁ E₀] at h3
  nlinarith [norm_nonneg (E - E₀)]

/-- `recenter` in the form of `BallContr`: for `Φ_h` with the hypotheses of `recenter` there are `ε > 0` and `q < 1` with `Φ_h` mapping `B(E₀, ε)` into itself and `q`-Lipschitz there. -/
theorem recenter_ball {Φ : A → A} {E₁ E₀ : A} {ε₁ q r d₀ : ℝ} (hε : 0 < ε₁) (hq0 : 0 ≤ q) (hq1 : q < 1)
    (hlip : ∀ E ∈ closedBall E₁ ε₁, ∀ E' ∈ closedBall E₁ ε₁, ‖Φ E - Φ E'‖ ≤ q * ‖E - E'‖)
    (hres : ‖Φ E₁ - E₁‖ ≤ r) (hd : ‖E₀ - E₁‖ ≤ d₀) (hc : 2 * d₀ + r ≤ (1 - q) * ε₁) :
    ∃ (ε : ℝ) (q' : NNReal), 0 < ε ∧ q' < 1 ∧ MapsTo Φ (closedBall E₀ ε) (closedBall E₀ ε) ∧ LipschitzOnWith q' Φ (closedBall E₀ ε) := by
  obtain ⟨hpos, hm, hl⟩ := recenter hε hq0 hlip hres hd hc
  refine ⟨ε₁ - d₀, q.toNNReal, hpos, ?_, hm, LipschitzOnWith.of_dist_le_mul fun E hE E' hE' => ?_⟩
  · rw [← NNReal.coe_lt_coe, Real.coe_toNNReal _ hq0]; simpa using hq1
  · rw [dist_eq_norm, dist_eq_norm, Real.coe_toNNReal _ hq0]
    exact hl E hE E' hE'

end Abstract


section Node

open Metric Set DSS.NKHypCurv3
open DSS.NKHypCurv DSS.NKHypCurv2
open DSS.NKWideBound DSS.NKBindBox DSS.NKWideContr DSS.NKColumnProg DSS.NKContrNumbers DSS.NKBindForm DSS.NKWideOm DSS.NKLipT DSS.NKComplexCol DSS.NKCenterData DSS.NKConcrete DSS.NKColumnBound DSS.NKBoxLocal DSS.NKBoxCover DSS.NKCenters DSS.NKCheb DSS.NKReal DSS.NKBoxArith DSS.NKBindCol DSS.NKBindNums DSS.NKAlgebra DSS.NKWide DSS.NKWideColumn DSS.NKWideTau DSS.NKWideB DSS.NKWideDelta DSS.NKComplexE DSS.NKFieldWF DSS.NKBindNorm DSS.NKHypGrow DSS.NKHypParity DSS.NKCert DSS.NKBox DSS.NKNumbers DSS.NKCertificate DSS.NKFinalReal DSS.NKFinalSmooth DSS.NKBindOne DSS.NKNodes DSS.NKWideTau5 DSS.NKBindContr DSS.NKBindRes DSS.NKHigh Filter Topology

variable {ρ : ℝ} [Fact (0 < ρ)]

/-- **The residual of the node's fixed point at every point of its reach**: `‖Φ_{e′}(E₁; Y, ω) − E₁‖ ≤ step(0)` (the program's `stepG` at `d = 0`). The second half of `nodeBd_of_numbers`, with the bound `step(0)` kept. -/
theorem res_at_node {P : Set ℝ} {x₀ : ℝ → EOdd ρ} {ek de y1 w1 s dE : ℝ} (hek : 0 ≤ ek) (hde : 0 ≤ de) (hb : ek + de < 1)
    {n : GN} {ω₀ : ℝ} (hω₀ : ω₀ ≠ 0) (hθ : (thetaX ρ (x₀ ek : XP ρ)).2 = (ω₀ : ℂ)) {E : S ρ}
    (hn : FieldNorms ρ 0 (ek : ℂ) (tp ek : ℂ) (ω₀ : ℂ) (thetaX ρ (x₀ ek : XP ρ)).1 E n)
    (hfix : E = Phi ρ ek (ω₀ : ℂ) (thetaX ρ (x₀ ek : XP ρ)).1 E) (hs0 : 0 ≤ s) (hs : s < 1) (hw1 : w1 ≤ s * |ω₀|)
    (hdE : ∀ e' ∈ P, |e' - ek| ≤ de → ‖Hop ρ 0 e' (Qof ek (ω₀ : ℂ) (thetaX ρ (x₀ ek : XP ρ)).1 E) -
      Hop ρ 0 ek (Qof ek (ω₀ : ℂ) (thetaX ρ (x₀ ek : XP ρ)).1 E)‖ ≤ dE) :
    ∀ e' ∈ P, |e' - ek| ≤ de → ∀ y : S ρ × ℂ, ‖y.1 - (thetaX ρ (x₀ ek : XP ρ)).1‖ ≤ y1 → ‖y.2 - (thetaX ρ (x₀ ek : XP ρ)).2‖ ≤ w1 →
      ‖Phi ρ e' y.2 y.1 E - E‖ ≤ stepG ρ ek de y1 (1 / (1 - s)) dE 1 n 0 := by
  have hs1 : 0 < 1 - s := by linarith
  have hk1 : 1 ≤ 1 / (1 - s) := by rw [le_div_iff₀ hs1]; linarith
  have hnorm : ∀ e' : ℝ, |e' - ek| ≤ de → ‖(e' : ℂ) - (ek : ℂ)‖ ≤ de ∧ ‖(e1 e' : ℂ) - (tp ek : ℂ)‖ ≤ tp (ek + de) - tp ek := by
    intro e' he'
    have hee : ‖(e' : ℂ) - (ek : ℂ)‖ ≤ de := by
      rw [← Complex.ofReal_sub, Complex.norm_real, Real.norm_eq_abs]; exact he'
    refine ⟨hee, ?_⟩
    have h1 := norm_tt_sub hde hb hee
    have : ((e1 e' : ℝ) : ℂ) = (e' : ℂ) / (1 - (e' : ℂ)) := by unfold e1; push_cast; ring
    rwa [this]
  have hmult : ∀ y : S ρ × ℂ, ‖y.2 - (thetaX ρ (x₀ ek : XP ρ)).2‖ ≤ w1 → ∀ (g : S ρ) (p : Idx),
      ‖Alg.coef p (Bop ρ 0 y.2 g) - Alg.coef p (Bop ρ 0 (ω₀ : ℂ) g)‖ ≤ (1 / (1 - s) - 1) * ‖Alg.coef p (Bop ρ 0 (ω₀ : ℂ) g)‖ := by
    intro y hy g p
    rw [hθ] at hy
    exact bop_mult_near hω₀ hs (hy.trans hw1) g p
  have hfixg : E = Hop ρ 0 ek (Qg (tp ek : ℂ) (ek : ℂ) (ω₀ : ℂ) (thetaX ρ (x₀ ek : XP ρ)).1 E) := hfix
  have hgH' : ∀ (e' : ℝ) (f : S ρ), ‖Hop ρ 0 e' f‖ ≤ 1 * ‖f‖ := fun e' f => by
    rw [one_mul]; exact ((Hop ρ 0 e').le_opNorm f).trans (mul_le_of_le_one_left (norm_nonneg _) (norm_Hop_le ρ 0 e'))
  intro e' he' hd y hy1 hy2
  obtain ⟨hee, htt⟩ := hnorm e' hd
  exact res_bound (d₁ := 0) (dE := dE) (gH := 1) hek hde hb hk1 hω₀ (ω' := y.2) (ee' := (e' : ℂ)) (tt' := (e1 e' : ℂ))
    (Y' := y.1) (E₁ := E) hn hy1 (by simp) hee htt (hmult y hy2) (H := Hop ρ 0 ek) (H' := Hop ρ 0 e') hfixg (hdE e' he' hd)
    (hgH' e') zero_le_one

/-- **The center's field in the node's ball** (the data of items 1 and 2, before any choice of ball). At every real `e = c + h x` of the box, `ω ≠ 0` the real `ω`-component of the center `(Y₀, ω)`, and
every `t ≤ R′`: the node `i` whose cell holds `e` has the ball `B(E₁, ε₁)` of its row (`E₁` its fixed point). For every `‖h‖ < t`, `Φ(·; ω + δ h, Y₀ + L h)` maps it into itself and is `q`-Lipschitz there
(`nodeBd_fixed`; the point is within `y1`, `w1` of the node's center because `y1`, `w1` hold the `R′`-neighborhood of the center, `hy`, `hw`), with residual `‖Φ(E₁) − E₁‖ ≤ step(0)` (`res_at_node`).
`E₀ = Efix` lies in the ball, `‖E₀ − E₁‖ ≤ step(0)/(1 − q)` (`fix_dist_le`), and its fields have the box's norms `n.fld` (`FldCover` of `NodeOK`, `cell_norms1`). -/
theorem node_at_center (n : BoxNumbers) (hn : n.CheckP ρ) (hr0 : 0 ≤ (n.r : ℝ)) (cx : ℕ → EOdd ρ) (nd : ℕ → NodeD)
    (homegas : ∀ k < n.om.length, omegaR (cx k) = ((n.om.getD k 0 : ℚ) : ℂ))
    (hynorm : ∀ k < n.K, ‖yR (cx k)‖ ≤ (n.yk.getD k 0 : ℚ)) (hwnorm : ∀ k < n.K, ‖omegaR (cx k)‖ ≤ (n.wk.getD k 0 : ℚ))
    (hy : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.yk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) + n.R' ≤ n.y1.getD i 0)
    (hw : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.wk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) + n.R' ≤ n.w1.getD i 0)
    (hok : ∀ i < n.N, NodeOK n cx (nd i) i)
    {t : ℝ} (ht : t ≤ n.R') :
    ∀ x : ℝ, |x| ≤ 1 → ∀ ω : ℝ, ω ≠ 0 → (thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).2 = (ω : ℂ) →
      ∃ (i : ℕ) (E₁ Y₀ E₀ : S ρ), i < n.N ∧ (thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).1 = Y₀ ∧
        E₀ = Efix ρ (n.c + n.h * x) (ω : ℂ) Y₀ ∧ 0 < ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).eps1 : ℝ) ∧ 0 ≤ ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).q : ℝ) ∧ ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).q : ℝ) < 1 ∧
        E₀ ∈ closedBall E₁ ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).eps1 : ℝ) ∧ ‖E₀ - E₁‖ ≤ stepG ρ (ekB n i) (deB n i) (n.y1.getD i 0 : ℚ) (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (nd i).dE1 1 (nd i).g1 0 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).q : ℝ)) ∧
        (∀ h : XP ρ, ‖h‖ < t →
          Set.MapsTo (Phi ρ (n.c + n.h * x) ((ω : ℂ) + omegaL ρ h) (Y₀ + yL ρ h)) (closedBall E₁ ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).eps1 : ℝ)) (closedBall E₁ ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).eps1 : ℝ)) ∧
          (∀ E ∈ closedBall E₁ ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).eps1 : ℝ), ∀ E' ∈ closedBall E₁ ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).eps1 : ℝ),
            ‖Phi ρ (n.c + n.h * x) ((ω : ℂ) + omegaL ρ h) (Y₀ + yL ρ h) E - Phi ρ (n.c + n.h * x) ((ω : ℂ) + omegaL ρ h) (Y₀ + yL ρ h) E'‖ ≤ ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).q : ℝ) * ‖E - E'‖) ∧
          ‖Phi ρ (n.c + n.h * x) ((ω : ℂ) + omegaL ρ h) (Y₀ + yL ρ h) E₁ - E₁‖ ≤ stepG ρ (ekB n i) (deB n i) (n.y1.getD i 0 : ℚ) (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (nd i).dE1 1 (nd i).g1 0) ∧
        ‖Y₀‖ ≤ n.fld.nY ∧ ‖cOf ρ E₀‖ ≤ n.fld.cn ∧ ‖Zof ρ (ω : ℂ) Y₀ E₀‖ ≤ n.fld.Zn ∧ ‖Gof ρ (ω : ℂ) Y₀ E₀‖ ≤ n.fld.Gn ∧ ‖E₀‖ ≤ n.fld.nE := by
  have hab' : (n.a : ℝ) < n.b := by exact_mod_cast hn.hab
  have hρn : (n.rho : ℝ) = ρ := hn.hρ
  have hρ : 0 < ρ := Fact.out
  have hη : (0 : ℝ) < n.eta := by exact_mod_cast hn.hη
  have hsx : ∀ x : ℝ, sOf (n.a : ℝ) n.b (n.c + n.h * x) = x := fun x => sOf_node hab' x
  have hRR : (0 : ℝ) < n.R' := lt_of_le_of_lt hr0 (by exact_mod_cast hn.hRR)
  intro x hx ω hωne hωc
  have he := hmemBox n hab' hx
  obtain ⟨i, hi, hlt⟩ := cover_lt hn.hN2 (fun j hj => rnode_strictAnti hn.hN2 hn.hN1000 hj) hη hx
  have hh : 0 < ((n.b : ℝ) - n.a) / 2 := by linarith
  have hgap := gapAt_pos hn.hN2 (fun j hj => rnode_strictAnti hn.hN2 hn.hN1000 hj) hi
  have hekmem : ekB n i ∈ Icc (n.a : ℝ) n.b := by
    have h1 := abs_le.1 (abs_rnode_le n.N i)
    unfold ekB
    constructor <;> nlinarith [h1.1, h1.2]
  have hsk : sOf (n.a : ℝ) n.b (ekB n i) = rnode n.N i := sOf_node hab' _
  have hlt' : |sOf (n.a : ℝ) n.b (n.c + n.h * x) - sOf (n.a : ℝ) n.b (ekB n i)| ≤ gapAt n.N (rnode n.N) i * (1 + n.eta) := by
    rw [hsx x, hsk]; exact hlt.le
  have hdiff : (n.c + n.h * x) - ekB n i = ((n.b : ℝ) - n.a) / 2 * (x - rnode n.N i) := by
    unfold ekB BoxNumbers.c BoxNumbers.h; ring
  have hde : |(n.c + n.h * x) - ekB n i| ≤ deB n i := by
    rw [hdiff, abs_mul, abs_of_pos hh]
    exact mul_le_mul_of_nonneg_left hlt.le hh.le
  have hde0 : 0 ≤ deB n i := by
    unfold deB; exact mul_nonneg hh.le (mul_nonneg hgap.le (by linarith))
  have hok' := hok i hi
  dsimp only [NodeOK] at hok'
  obtain ⟨E, ω₀, hω₀, hθ, hfix, hn1, hnx, hdE, hdEx, hWb, hZb, hPb, hEb, hres, hd1, hstep, hdx, hstepx, hcov⟩ := hok'
  have har := hn.hrows i hi
  dsimp only [NodeArith] at har
  have hωsum : ω₀ = ∑ k ∈ Finset.range n.K, ((Polynomial.Chebyshev.T ℝ (k : ℤ)).eval (rnode n.N i)) * (n.om.getD k 0 : ℚ) := by
    have h1 := omegaR_chebPoly (ρ := ρ) n.K cx n.a n.b (ekB n i)
    rw [hsk, omegaR_apply, hθ] at h1
    have h2 : ((∑ k ∈ Finset.range n.K, ((Polynomial.Chebyshev.T ℝ (k : ℤ)).eval (rnode n.N i)) * (n.om.getD k 0 : ℚ) : ℝ) : ℂ) =
        ∑ k ∈ Finset.range n.K, ((Polynomial.Chebyshev.T ℝ (k : ℤ)).eval (rnode n.N i) : ℝ) • omegaR (cx k) := by
      push_cast
      refine Finset.sum_congr rfl fun k hk => ?_
      rw [← Complex.coe_smul, homegas k (by rw [hn.hlen]; exact Finset.mem_range.1 hk)]
      simp
    exact_mod_cast h1.trans h2.symm
  obtain ⟨hω0', hs1, hw1, hK, hε, hq0, hq1, hK0, hW0, hZ0, hP0, hE0, hρε, hqb, hbk0, hbk1, hbk⟩ := har
  rw [← hωsum] at hw1
  have hyb : ∀ (r' σ : ℝ), 0 < r' → ∀ (yw : ℕ → ℝ), (∀ k < n.K, Bd (uW r' σ) (yw k) (yR (cx k))) →
      Bd (uW r' σ) (∑ k ∈ Finset.range n.K, yw k * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))))
        ((thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).1 -
          (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).1) := fun r' σ hr' yw hc =>
    center_move_Y hr' hab' he hekmem cx hc hlt'
  have hy1' : ‖(thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).1 -
      (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).1‖ + n.R' ≤ (n.y1.getD i 0 : ℚ) := by
    have := (bd_iff_norm.1 (hyb ρ 0 hρ (fun k => (n.yk.getD k 0 : ℚ)) (fun k hk => bd_iff_norm.2 (hynorm k hk))))
    linarith [hy i hi]
  have hw1' : ‖(thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).2 -
      (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).2‖ + n.R' ≤ (n.w1.getD i 0 : ℚ) := by
    have := center_move_ω hab' he hekmem (K := n.K) cx hlt'
    have h2 : ‖(thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).2 -
        (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).2‖ ≤ ∑ k ∈ Finset.range n.K, (n.wk.getD k 0 : ℝ) *
          min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) :=
      this.trans (Finset.sum_le_sum fun k hk =>
        mul_le_mul_of_nonneg_right (hwnorm k (Finset.mem_range.1 hk)) (le_min (by norm_num) (by positivity)))
    linarith [hw i hi]
  rw [hωc] at hw1'
  have hw1nn : (0 : ℝ) ≤ (n.w1.getD i 0 : ℚ) := by linarith [norm_nonneg ((ω : ℂ) - (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).2)]
  have hωpos : 0 < |ω₀| := abs_pos.2 hω₀
  have hs0 : (0 : ℝ) ≤ (n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s := by
    by_contra hneg
    push Not at hneg
    exact absurd (mul_neg_of_neg_of_pos hneg hωpos) (not_lt.2 (hw1nn.trans hw1))
  have hbkl : ekB n i + deB n i < 1 := lt_of_le_of_lt hbk (by exact_mod_cast hbk1)
  have hek0 : 0 ≤ ekB n i := le_trans (by exact_mod_cast hn.ha) hekmem.1
  have hnode := nodeBd_of_numbers (P := Icc (n.a : ℝ) n.b) (x₀ := chebPoly n.K cx n.a n.b) hek0 hde0
    hbkl hω₀ hθ hn1 hfix hs0 hs1 hw1 hdE (n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩) hWb hZb hPb hEb hres
  have hfx := nodeBd_fixed (P := Icc (n.a : ℝ) n.b) (x₀ := chebPoly n.K cx n.a n.b) hρn.symm hω₀ hθ hs1 hw1 hK hε hq0 hq1 hK0 hW0 hZ0 hP0 hE0 hρε hqb
    hbk0 hbk1 hbk (fun e' he' => le_trans (by exact_mod_cast hn.ha) he'.1) hnode
  have hresn := res_at_node (P := Icc (n.a : ℝ) n.b) (x₀ := chebPoly n.K cx n.a n.b) (y1 := (n.y1.getD i 0 : ℚ)) (w1 := (n.w1.getD i 0 : ℚ))
    hek0 hde0 hbkl hω₀ hθ hn1 hfix hs0 hs1 hw1 hdE
  have hq0' : (0 : ℝ) ≤ (n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).q := by exact_mod_cast hq0
  have hq1' : ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).q : ℝ) < 1 := by exact_mod_cast hq1
  have hε' : (0 : ℝ) < (n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).eps1 := by exact_mod_cast hε
  have hy1b : ‖(thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).1 -
      (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).1‖ ≤ (n.y1.getD i 0 : ℚ) := by linarith
  have hw1b : ‖(ω : ℂ) - (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).2‖ ≤ (n.w1.getD i 0 : ℚ) := by linarith
  have hlipR : ∀ (y : S ρ × ℂ), ‖y.1 - (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).1‖ ≤ (n.y1.getD i 0 : ℚ) →
      ‖y.2 - (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).2‖ ≤ (n.w1.getD i 0 : ℚ) →
      ∀ E₂ ∈ closedBall E ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).eps1 : ℝ), ∀ E₃ ∈ closedBall E ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).eps1 : ℝ),
        ‖Phi ρ (n.c + n.h * x) y.2 y.1 E₂ - Phi ρ (n.c + n.h * x) y.2 y.1 E₃‖ ≤ ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).q : ℝ) * ‖E₂ - E₃‖ := by
    intro y hy1 hy2 E₂ hE₂ E₃ hE₃
    obtain ⟨-, hL, -⟩ := hfx _ he hde y hy1 hy2
    have := hL.dist_le_mul E₂ hE₂ E₃ hE₃
    rw [Real.coe_toNNReal _ hq0', dist_eq_norm, dist_eq_norm] at this
    exact this
  -- the fixed point at the center
  obtain ⟨-, -, E₀, hE₀B, hfixE⟩ := hfx _ he hde ((thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).1, (ω : ℂ)) hy1b hw1b
  have hEfix : E₀ = Efix ρ (n.c + n.h * x) (ω : ℂ) (thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).1 :=
    (Efix_eq ρ _ _ _ E₀ (existsUnique_of_exists _ _ _ ⟨E₀, hfixE⟩) hfixE).symm
  have hd0 : ‖E₀ - E‖ ≤ stepG ρ (ekB n i) (deB n i) (n.y1.getD i 0 : ℚ) (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (nd i).dE1 1 (nd i).g1 0 /
      (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).q : ℝ)) := by
    refine fix_dist_le (Φ := Phi ρ (n.c + n.h * x) (ω : ℂ) (thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).1) hq1'
      (hlipR ((thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).1, (ω : ℂ)) hy1b hw1b) hE₀B (mem_closedBall_self hε'.le) hfixE.symm ?_
    exact hresn _ he hde ((thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).1, (ω : ℂ)) hy1b hw1b
  refine ⟨i, E, _, E₀, hi, rfl, hEfix, hε', hq0', hq1', hE₀B, hd0, ?_, ?_⟩
  · intro h hh
    have hLh : ‖yL ρ h‖ ≤ ‖h‖ := by simpa using ((yL ρ).le_opNorm h).trans (mul_le_mul_of_nonneg_right (norm_yL_le (ρ := ρ)) (norm_nonneg h))
    have hOh : ‖omegaL ρ h‖ ≤ ‖h‖ := by simpa using ((omegaL ρ).le_opNorm h).trans (mul_le_mul_of_nonneg_right (norm_omegaL_le (ρ := ρ)) (norm_nonneg h))
    have hy1h : ‖((thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).1 + yL ρ h) -
        (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).1‖ ≤ (n.y1.getD i 0 : ℚ) := by
      have e1' : (thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).1 + yL ρ h -
          (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).1 =
          ((thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).1 -
            (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).1) + yL ρ h := by abel
      rw [e1']
      exact (norm_add_le _ _).trans (by linarith)
    have hw2h : ‖((ω : ℂ) + omegaL ρ h) - (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).2‖ ≤ (n.w1.getD i 0 : ℚ) := by
      have e2' : (ω : ℂ) + omegaL ρ h - (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).2 =
          ((ω : ℂ) - (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).2) + omegaL ρ h := by abel
      rw [e2']
      exact (norm_add_le _ _).trans (by linarith)
    obtain ⟨hmapB, -, -⟩ := hfx _ he hde (_, _) hy1h hw2h
    exact ⟨hmapB, hlipR (_, _) hy1h hw2h, hresn _ he hde (_, _) hy1h hw2h⟩
  · have hFN := cell_norms1 (P := Icc (n.a : ℝ) n.b) (x₀ := chebPoly n.K cx n.a n.b) (ek := ekB n i) (de := deB n i)
      (r := n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩) hρn.symm hω₀ hθ hek0 hde0 hs0 hs1 hw1 hK hε hq0 hq1 hK0
      hW0 hZ0 hP0 hE0 hρε hqb hbk0 hbk1 hbk (fun e' he' => le_trans (by exact_mod_cast hn.ha) he'.1) hn1 hfix hdE hWb hZb hPb hEb hres
      hd1 hstep he hde hy1b hw1b hfixE
    exact ⟨(bd_iff_norm.1 hFN.hY).trans hcov.nY, (bd_iff_norm.1 hFN.hc).trans hcov.cn, (bd_iff_norm.1 hFN.hZ).trans hcov.Zn,
      (bd_iff_norm.1 hFN.hG).trans hcov.Gn, (bd_iff_norm.1 hFN.hE).trans hcov.nE⟩


/-- **Item 1 and item 2: the contraction about the center and the norms at the center, from the node's data.** At every real `e = c + h x` of the box, with `ω ≠ 0` the real `ω`-component of the center
`(Y₀, ω)`, the center has the fixed point `E₀ = Efix` and:

* `BallContr e ω Y₀ E₀ (omegaL ρ) (yL ρ) t` for every `t ≤ R′`. `node_at_center` gives the node's ball `B(E₁, ε₁)`, mapped into itself by every `Φ_h`, `‖h‖ < t`, but `BallContr` asks for a ball about `E₀`.
  `B(E₀, ε₁ − d₀)` lies in the node's ball and is mapped into itself (`recenter`) when `hrad` holds: `2 d₀ + step(0) ≤ (1 − q) ε₁` with `d₀ = step(0)/(1 − q)`, at the node.
  The program's test, `hres` of `NodeOK`, is `step(0) < (1 − q) ε₁`; `hrad` is the extra inequality, in the numbers of the row and of `NodeD`.
* `‖Y₀‖ ≤ nY`, `‖c₀‖ ≤ cn`, `‖Z₀‖ ≤ Zn`, `‖G₀‖ ≤ Gn`, `‖E₀‖ ≤ nE`, the box's numbers `n.fld` (item 2). -/
theorem fields_at_center (n : BoxNumbers) (hn : n.CheckP ρ) (hr0 : 0 ≤ (n.r : ℝ)) (cx : ℕ → EOdd ρ) (nd : ℕ → NodeD)
    (homegas : ∀ k < n.om.length, omegaR (cx k) = ((n.om.getD k 0 : ℚ) : ℂ))
    (hynorm : ∀ k < n.K, ‖yR (cx k)‖ ≤ (n.yk.getD k 0 : ℚ)) (hwnorm : ∀ k < n.K, ‖omegaR (cx k)‖ ≤ (n.wk.getD k 0 : ℚ))
    (hy : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.yk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) + n.R' ≤ n.y1.getD i 0)
    (hw : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.wk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) + n.R' ≤ n.w1.getD i 0)
    (hok : ∀ i < n.N, NodeOK n cx (nd i) i)
    (hrad : ∀ i < n.N, 2 * (stepG ρ (ekB n i) (deB n i) (n.y1.getD i 0 : ℚ) (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (nd i).dE1 1 (nd i).g1 0 /
        (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).q : ℝ))) +
      stepG ρ (ekB n i) (deB n i) (n.y1.getD i 0 : ℚ) (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (nd i).dE1 1 (nd i).g1 0 ≤
      (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).q : ℝ)) * (n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).eps1)
    {t : ℝ} (ht : t ≤ n.R') :
    ∀ x : ℝ, |x| ≤ 1 → ∀ ω : ℝ, ω ≠ 0 → (thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).2 = (ω : ℂ) →
      ∃ Y₀ E₀ : S ρ, (thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).1 = Y₀ ∧ E₀ = Efix ρ (n.c + n.h * x) (ω : ℂ) Y₀ ∧
        BallContr (n.c + n.h * x) (ω : ℂ) Y₀ E₀ (omegaL ρ) (yL ρ) t ∧
        ‖Y₀‖ ≤ n.fld.nY ∧ ‖cOf ρ E₀‖ ≤ n.fld.cn ∧ ‖Zof ρ (ω : ℂ) Y₀ E₀‖ ≤ n.fld.Zn ∧ ‖Gof ρ (ω : ℂ) Y₀ E₀‖ ≤ n.fld.Gn ∧ ‖E₀‖ ≤ n.fld.nE := by
  intro x hx ω hω hωc
  obtain ⟨i, E₁, Y₀, E₀, hi, hY₀, hE₀, hε, hq0, hq1, hE₀B, hd0, hall, hnorms⟩ :=
    node_at_center n hn hr0 cx nd homegas hynorm hwnorm hy hw hok ht x hx ω hω hωc
  refine ⟨Y₀, E₀, hY₀, hE₀, fun h hh => ?_, hnorms⟩
  obtain ⟨-, hl, hr⟩ := hall h hh
  exact recenter_ball hε hq0 hq1 hl hr hd0 (hrad i hi)

/-- **Item 3: `‖L ∘ A_e(ω)‖ ≤ XA` from the program's column sums.** `hXAcol_of_nodesP` turns the column sums at the nodes (`hnodeXA`: `|a_p(e_i, ω_i)| · Σ_i |Σ_k T_k(x_i) M_k(i, p)| ≤ xa0 i p`, a value
at one point; `hnum`: the arithmetic of `nk_box.py:97`, `XA` the program's `XA`; `hnM`: the row sums of `M` against `nX`) into the column sums at every real `e` of the box, and `hXA_odd_c` (`s = 0`) into the
operator norm of `A_e(ω)` followed by `X̂` on the block, at every `ω` with `wlow ≤ |ω|`. `hAf` is the program's `Af = 1/√(1 + wlow²) + e_f ≤ XA`. -/
theorem hXA_of_nodes (n : BoxNumbers) (hn : n.CheckP ρ) (hr0 : 0 ≤ (n.r : ℝ)) (cx : ℕ → EOdd ρ) (Mat : ℕ → Co → Co → ℂ)
    (homegas : ∀ k < n.om.length, omegaR (cx k) = ((n.om.getD k 0 : ℚ) : ℂ)) (hwnorm : ∀ k < n.K, ‖omegaR (cx k)‖ ≤ (n.wk.getD k 0 : ℚ))
    (hw : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.wk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) + n.R' ≤ n.w1.getD i 0)
    (hnM : ∀ k < n.K', ∀ c ∈ blockCo n.J n.M, ∑ i ∈ blockCo n.J n.M, ‖Mat k i c‖ ≤ (n.nX.getD k 0 : ℚ))
    (xa0 : ℕ → Idx → ℝ) {XA : ℝ}
    (hnodeXA : ∀ i < n.N, ∀ ω₀ : ℝ, (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).2 = (ω₀ : ℂ) →
      ∀ p : Idx, some p ∈ blockCo n.J n.M →
        ‖(1 + ((ekB n i : ℝ) : ℂ) * (2 * p.1 + 1)) / ((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * (ω₀ : ℂ))‖ *
          ∑ i' ∈ blockCo n.J n.M, ‖∑ k ∈ Finset.range n.K', (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval ((rnode n.N i : ℝ) : ℂ) * Mat k i' (some p)‖ ≤ xa0 i p)
    (hnum : ∀ i < n.N, ∀ p : Idx, some p ∈ blockCo n.J n.M → xa0 i p * (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) +
      (∑ k ∈ Finset.range n.K', (n.nX.getD k 0 : ℝ)) * (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) * deB n i +
      (∑ k ∈ Finset.range n.K', (n.nX.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta)))) *
        (1 / Real.sqrt (1 + (n.fld.wlow : ℝ) ^ 2) + n.ef) ≤ XA)
    (hAf : 1 / Real.sqrt (1 + (n.fld.wlow : ℝ) ^ 2) + (n.ef : ℝ) ≤ XA) :
    ∀ x : ℝ, |x| ≤ 1 → ∀ ω : ℝ, ω ≠ 0 → (thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).2 = (ω : ℂ) →
      (n.fld.wlow : ℝ) ≤ |ω| →
      ‖(kInj ρ (XhP n.K' (blockCo n.J n.M) Mat (x : ℂ))).comp (Aop ρ 0 (n.c + n.h * x) (ω : ℂ))‖ ≤ XA := by
  have hab' : (n.a : ℝ) < n.b := by exact_mod_cast hn.hab
  have hRR : (0 : ℝ) < n.R' := lt_of_le_of_lt hr0 (by exact_mod_cast hn.hRR)
  have hcol := hXAcol_of_nodesP n hn cx Mat homegas hwnorm (fun i hi => by linarith [hw i hi]) hnM xa0 (fun _ => XA) hnodeXA hnum
  intro x hx ω hω hωc hωw
  have hmem := hmemBox n hab' hx
  have ha0 : (0 : ℝ) ≤ n.a := by exact_mod_cast hn.ha
  have he0 : 0 ≤ n.c + n.h * x := ha0.trans hmem.1
  have hwl0 : (0 : ℝ) < n.fld.wlow := by exact_mod_cast hn.hwlow0
  have hAf' : 1 / Real.sqrt (1 + (n.fld.wlow : ℝ) ^ 2) + (n.c + n.h * x) ≤ XA := by
    have : (n.c + n.h * x) ≤ n.ef := hmem.2.trans (by exact_mod_cast hn.hef)
    linarith
  have hθ : thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ) =
      ((thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).1, (ω : ℂ)) := Prod.ext rfl hωc
  refine ContinuousLinearMap.opNorm_le_bound _ (le_trans (by positivity) hAf') fun f => ?_
  have hb := hXA_odd_c hn.hK' (blockCo_odd n.J n.M) Mat (x : ℂ) he0 hω (ω' := (ω : ℂ)) (s := 0) le_rfl zero_lt_one (by simp) hwl0 hωw hAf'
    (fun p hp => hcol x hx _ ω hθ p hp) f
  simpa [kInj] using hb

end Node


section Final

open Metric Set DSS.NKMajorant DSS.NKMajorantFix DSS.NKMajorantGrow DSS.NKHypCurv3 DSS.NKMajorantCalc DSS.NKMajorantSlope DSS.NKHypCurv4
open DSS.NKHypCurv DSS.NKHypCurv2
open DSS.NKWideBound DSS.NKBindBox DSS.NKWideContr DSS.NKColumnProg DSS.NKContrNumbers DSS.NKBindForm DSS.NKWideOm DSS.NKLipT DSS.NKComplexCol DSS.NKCenterData DSS.NKConcrete DSS.NKColumnBound DSS.NKBoxLocal DSS.NKBoxCover DSS.NKCenters DSS.NKCheb DSS.NKReal DSS.NKBoxArith DSS.NKBindCol DSS.NKBindNums DSS.NKAlgebra DSS.NKWide DSS.NKWideColumn DSS.NKWideTau DSS.NKWideB DSS.NKWideDelta DSS.NKComplexE DSS.NKFieldWF DSS.NKBindNorm DSS.NKHypGrow DSS.NKHypParity DSS.NKCert DSS.NKBox DSS.NKNumbers DSS.NKCertificate DSS.NKFinalReal DSS.NKFinalSmooth DSS.NKBindOne DSS.NKNodes DSS.NKWideTau5 DSS.NKBindContr DSS.NKBindRes DSS.NKHigh Filter Topology
open scoped NNReal

variable {ρ : ℝ} [Fact (0 < ρ)]

/-- **`hcurv` from the numbers of the nodes and of the program** (item 4). `hcurv_of_nodes4` with `hnode` replaced by `fields_at_center` (`BallContr` and the norms at the center) and `hXA_of_nodes` (`XA`).
Every hypothesis left, and the number of the program it is:

* The certificate's data, as in `reach_at`: `NodeOK` at each node (the values at the node's center, `step(d) ≤ d`, the row's `Wb, Zb, Pb, Eb, q`), `hy`, `hw` (the reach `y1`, `w1` of a node, with the margin `R′`),
  `hynorm`, `hwnorm`, `homegas` (the norms and values of the coefficients of the center).
* **`hrad`, not in the program as it stands**: at each node, `2 · step(0)/(1 − q) + step(0) ≤ (1 − q) ε₁` with the node's `step(0) = stepG … 0` (`NodeOK` has `step(0) < (1 − q) ε₁` only). It makes the ball about
  the center's fixed point lie in the node's ball, mapped into itself by `Φ_h` for `‖h‖ < r₂`.
* The program's numbers for `grow` at the center: `g` (`GrowNums`) with `g.gH = 1`, `g.r = ρ`, `g.w = wlow`, `n.c + n.h s ≤ g.e` (`hemax`), `r₂ = t < g.w`; `hgY, hgc, hgZ, hGn, hgE`: `n["Y"], n["c"], n["Z"], n["G"], n["E"]`
  of `grow` are at least the box's `nY, cn, Zn, Gn, nE`; `htest`: `grow`'s test `step(D) ≤ D`.
* `XA`: the column sums at the nodes `hnodeXA` (values at one point), `hnum` (the arithmetic of `nk_box.py:97`), `hnM` (the row sums of `M`), `hAf`.
* The program's arithmetic as numbers: `hSup` (`Sup ≥ XA k(r₂) G(r₂)`), `hs0`, `hs1` (`s1 ≤ XA · slopeG`), `harith`. -/
theorem hcurv_of_nodes5 (n : BoxNumbers) (hn : n.CheckP ρ) (hr0 : 0 ≤ (n.r : ℝ)) (cx : ℕ → EOdd ρ) (Mat : ℕ → Co → Co → ℂ) (nd : ℕ → NodeD)
    (homegas : ∀ k < n.om.length, omegaR (cx k) = ((n.om.getD k 0 : ℚ) : ℂ))
    (hynorm : ∀ k < n.K, ‖yR (cx k)‖ ≤ (n.yk.getD k 0 : ℚ)) (hwnorm : ∀ k < n.K, ‖omegaR (cx k)‖ ≤ (n.wk.getD k 0 : ℚ))
    (hy : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.yk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) + n.R' ≤ n.y1.getD i 0)
    (hw : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.wk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) + n.R' ≤ n.w1.getD i 0)
    (hok : ∀ i < n.N, NodeOK n cx (nd i) i)
    (hrad : ∀ i < n.N, 2 * (stepG ρ (ekB n i) (deB n i) (n.y1.getD i 0 : ℚ) (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (nd i).dE1 1 (nd i).g1 0 /
        (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).q : ℝ))) +
      stepG ρ (ekB n i) (deB n i) (n.y1.getD i 0 : ℚ) (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (nd i).dE1 1 (nd i).g1 0 ≤
      (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).q : ℝ)) * (n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).eps1)
    {r₂ : ℝ} (hr₂ : (n.r : ℝ) < r₂) (hr₂R : r₂ < n.R') (hr₂w : r₂ < n.fld.wlow)
    (g : GrowNums) (Gn : ℝ≥0) {t D : ℝ≥0} (htr : (t : ℝ) = r₂) (ht : t < g.w) (hgw : (g.w : ℝ) = n.fld.wlow) (htest : growStep g t D ≤ D)
    (hgH : (g.gH : ℝ) = 1) (hgr : (g.r : ℝ) = ρ) (hemax : ∀ s : ℝ, |s| ≤ 1 → n.c + n.h * s ≤ (g.e : ℝ))
    (hgY : (n.fld.nY : ℝ) ≤ g.Y) (hgc : (n.fld.cn : ℝ) ≤ g.c) (hgZ : (n.fld.Zn : ℝ) ≤ g.Z) (hGn : (n.fld.Gn : ℝ) ≤ Gn) (hgE : (n.fld.nE : ℝ) ≤ g.E)
    (hnM : ∀ k < n.K', ∀ c ∈ blockCo n.J n.M, ∑ i ∈ blockCo n.J n.M, ‖Mat k i c‖ ≤ (n.nX.getD k 0 : ℚ))
    (xa0 : ℕ → Idx → ℝ) {XA : ℝ}
    (hnodeXA : ∀ i < n.N, ∀ ω₀ : ℝ, (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).2 = (ω₀ : ℂ) →
      ∀ p : Idx, some p ∈ blockCo n.J n.M →
        ‖(1 + ((ekB n i : ℝ) : ℂ) * (2 * p.1 + 1)) / ((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * (ω₀ : ℂ))‖ *
          ∑ i' ∈ blockCo n.J n.M, ‖∑ k ∈ Finset.range n.K', (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval ((rnode n.N i : ℝ) : ℂ) * Mat k i' (some p)‖ ≤ xa0 i p)
    (hnum : ∀ i < n.N, ∀ p : Idx, some p ∈ blockCo n.J n.M → xa0 i p * (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) +
      (∑ k ∈ Finset.range n.K', (n.nX.getD k 0 : ℝ)) * (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) * deB n i +
      (∑ k ∈ Finset.range n.K', (n.nX.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta)))) *
        (1 / Real.sqrt (1 + (n.fld.wlow : ℝ) ^ 2) + n.ef) ≤ XA)
    (hAf : 1 / Real.sqrt (1 + (n.fld.wlow : ℝ) ^ 2) + (n.ef : ℝ) ≤ XA)
    {Sup s0 s1 : ℝ} (hSup : XA * ((1 - 1 / g.w * (t : ℝ))⁻¹ * growG g.c g.Y g.Z Gn ρ (1 / g.w) t D) ≤ Sup) (hs0 : s0 ≤ XA * Gn)
    (hs1 : s1 ≤ XA * slopeG g.Y g.c g.Z g.E ρ g.e g.τ g.w Gn)
    (harith : 2 * (Sup - s0 - r₂ * s1) / (r₂ - n.r) ^ 2 ≤ n.C) :
    ∀ e ∈ Icc (n.a : ℝ) n.b, ∀ x ∈ closedBall (chebPoly n.K cx n.a n.b e) (n.r : ℝ),
      ‖XPoly n.K' (blockCo n.J n.M) Mat n.a n.b e ∘L (dFodd (fun e => parityPres e) e x -
        dFodd (fun e => parityPres e) e (chebPoly n.K cx n.a n.b e))‖ ≤ (n.C : ℝ) * ‖x - chebPoly n.K cx n.a n.b e‖ := by
  have hab' : (n.a : ℝ) < n.b := by exact_mod_cast hn.hab
  have ha0 : (0 : ℝ) ≤ n.a := by exact_mod_cast hn.ha
  have hef0 : (0 : ℝ) ≤ n.ef := ha0.trans (hab'.le.trans (by exact_mod_cast hn.hef))
  have hXA0 : 0 ≤ XA := le_trans (add_nonneg (by positivity) hef0) hAf
  have htR : (t : ℝ) ≤ n.R' := by rw [htr]; exact hr₂R.le
  have hXA := hXA_of_nodes n hn hr0 cx Mat homegas hwnorm hw hnM xa0 hnodeXA hnum hAf
  refine hcurv_of_nodes4 n hn hr0 cx Mat nd homegas hynorm hwnorm hy hw hok hr₂ hr₂R hr₂w g Gn htr ht hgw htest hgH hgr hemax hXA0
    (fun s hs ω hω hωc hwω => ?_) hSup hs0 hs1 harith
  obtain ⟨Y₀, E₀, hY₀, hE₀, hb, hY, hc, hZ, hG, hE⟩ := fields_at_center n hn hr0 cx nd homegas hynorm hwnorm hy hw hok hrad htR s hs ω hω hωc
  exact ⟨Y₀, E₀, hY₀, hE₀, hXA s hs ω hω hωc (hgw ▸ hwω), hb, hY.trans hgY, hc.trans hgc, hZ.trans hgZ, hG.trans hGn, hE.trans hgE⟩

end Final

end DSS.NKHypCurv5
