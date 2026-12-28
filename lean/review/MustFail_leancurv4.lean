import DSS.NKHypCurv5
import DSS.NKHypCurv6

/-!
#1329 (leancurv4, proof/FORMAL.md rows 137 to 145): for every theorem of `DSS/NKHypCurv5.lean`, `DSS/NKHypCurv6.lean`, a copy `wrong_<name>` whose
conclusion `P` is replaced by `¬ P`, under the proof script of the true theorem. This file must NOT compile.
From `lean/`:

    lake env lean review/MustFail_leancurv4.lean     -- exit 1, with 22 errors

Made by `review/make_mustfail_leancurv4.py` from the sources.
-/

-- NKHypCurv5
set_option linter.unusedSectionVars false
set_option maxHeartbeats 1600000
namespace DSS.NKHypCurv5
section Abstract
open Metric Set
variable {A : Type*} [NormedAddCommGroup A]
theorem wrong_fix_dist_le {Φ : A → A} {E₁ E₀ : A} {ε₁ q r : ℝ} (hq1 : q < 1)
    (hlip : ∀ E ∈ closedBall E₁ ε₁, ∀ E' ∈ closedBall E₁ ε₁, ‖Φ E - Φ E'‖ ≤ q * ‖E - E'‖)
    (hE₀ : E₀ ∈ closedBall E₁ ε₁) (hE₁ : E₁ ∈ closedBall E₁ ε₁) (hfix : Φ E₀ = E₀) (hres : ‖Φ E₁ - E₁‖ ≤ r) : ¬ (‖E₀ - E₁‖ ≤ r / (1 - q)) := by
  rw [le_div_iff₀ (by linarith)]
  have h1 := hlip E₀ hE₀ E₁ hE₁
  rw [hfix] at h1
  have h2 : ‖E₀ - E₁‖ ≤ ‖E₀ - Φ E₁‖ + ‖Φ E₁ - E₁‖ := by
    calc ‖E₀ - E₁‖ = ‖(E₀ - Φ E₁) + (Φ E₁ - E₁)‖ := by congr 1; abel
      _ ≤ _ := norm_add_le _ _
  nlinarith [norm_nonneg (E₀ - E₁)]
theorem wrong_recenter {Φ : A → A} {E₁ E₀ : A} {ε₁ q r d₀ : ℝ} (hε : 0 < ε₁) (hq0 : 0 ≤ q)
    (hlip : ∀ E ∈ closedBall E₁ ε₁, ∀ E' ∈ closedBall E₁ ε₁, ‖Φ E - Φ E'‖ ≤ q * ‖E - E'‖)
    (hres : ‖Φ E₁ - E₁‖ ≤ r) (hd : ‖E₀ - E₁‖ ≤ d₀) (hc : 2 * d₀ + r ≤ (1 - q) * ε₁) : ¬ (0 < ε₁ - d₀ ∧ MapsTo Φ (closedBall E₀ (ε₁ - d₀)) (closedBall E₀ (ε₁ - d₀)) ∧
      ∀ E ∈ closedBall E₀ (ε₁ - d₀), ∀ E' ∈ closedBall E₀ (ε₁ - d₀), ‖Φ E - Φ E'‖ ≤ q * ‖E - E'‖) := by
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
theorem wrong_recenter_ball {Φ : A → A} {E₁ E₀ : A} {ε₁ q r d₀ : ℝ} (hε : 0 < ε₁) (hq0 : 0 ≤ q) (hq1 : q < 1)
    (hlip : ∀ E ∈ closedBall E₁ ε₁, ∀ E' ∈ closedBall E₁ ε₁, ‖Φ E - Φ E'‖ ≤ q * ‖E - E'‖)
    (hres : ‖Φ E₁ - E₁‖ ≤ r) (hd : ‖E₀ - E₁‖ ≤ d₀) (hc : 2 * d₀ + r ≤ (1 - q) * ε₁) : ¬ (∃ (ε : ℝ) (q' : NNReal), 0 < ε ∧ q' < 1 ∧ MapsTo Φ (closedBall E₀ ε) (closedBall E₀ ε) ∧ LipschitzOnWith q' Φ (closedBall E₀ ε)) := by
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
theorem wrong_res_at_node {P : Set ℝ} {x₀ : ℝ → EOdd ρ} {ek de y1 w1 s dE : ℝ} (hek : 0 ≤ ek) (hde : 0 ≤ de) (hb : ek + de < 1)
    {n : GN} {ω₀ : ℝ} (hω₀ : ω₀ ≠ 0) (hθ : (thetaX ρ (x₀ ek : XP ρ)).2 = (ω₀ : ℂ)) {E : S ρ}
    (hn : FieldNorms ρ 0 (ek : ℂ) (tp ek : ℂ) (ω₀ : ℂ) (thetaX ρ (x₀ ek : XP ρ)).1 E n)
    (hfix : E = Phi ρ ek (ω₀ : ℂ) (thetaX ρ (x₀ ek : XP ρ)).1 E) (hs0 : 0 ≤ s) (hs : s < 1) (hw1 : w1 ≤ s * |ω₀|)
    (hdE : ∀ e' ∈ P, |e' - ek| ≤ de → ‖Hop ρ 0 e' (Qof ek (ω₀ : ℂ) (thetaX ρ (x₀ ek : XP ρ)).1 E) -
      Hop ρ 0 ek (Qof ek (ω₀ : ℂ) (thetaX ρ (x₀ ek : XP ρ)).1 E)‖ ≤ dE) : ¬ (∀ e' ∈ P, |e' - ek| ≤ de → ∀ y : S ρ × ℂ, ‖y.1 - (thetaX ρ (x₀ ek : XP ρ)).1‖ ≤ y1 → ‖y.2 - (thetaX ρ (x₀ ek : XP ρ)).2‖ ≤ w1 →
      ‖Phi ρ e' y.2 y.1 E - E‖ ≤ stepG ρ ek de y1 (1 / (1 - s)) dE 1 n 0) := by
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
theorem wrong_node_at_center (n : BoxNumbers) (hn : n.CheckP ρ) (hr0 : 0 ≤ (n.r : ℝ)) (cx : ℕ → EOdd ρ) (nd : ℕ → NodeD)
    (homegas : ∀ k < n.om.length, omegaR (cx k) = ((n.om.getD k 0 : ℚ) : ℂ))
    (hynorm : ∀ k < n.K, ‖yR (cx k)‖ ≤ (n.yk.getD k 0 : ℚ)) (hwnorm : ∀ k < n.K, ‖omegaR (cx k)‖ ≤ (n.wk.getD k 0 : ℚ))
    (hy : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.yk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) + n.R' ≤ n.y1.getD i 0)
    (hw : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.wk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) + n.R' ≤ n.w1.getD i 0)
    (hok : ∀ i < n.N, NodeOK n cx (nd i) i)
    {t : ℝ} (ht : t ≤ n.R') : ¬ (∀ x : ℝ, |x| ≤ 1 → ∀ ω : ℝ, ω ≠ 0 → (thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).2 = (ω : ℂ) →
      ∃ (i : ℕ) (E₁ Y₀ E₀ : S ρ), i < n.N ∧ (thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).1 = Y₀ ∧
        E₀ = Efix ρ (n.c + n.h * x) (ω : ℂ) Y₀ ∧ 0 < ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).eps1 : ℝ) ∧ 0 ≤ ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).q : ℝ) ∧ ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).q : ℝ) < 1 ∧
        E₀ ∈ closedBall E₁ ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).eps1 : ℝ) ∧ ‖E₀ - E₁‖ ≤ stepG ρ (ekB n i) (deB n i) (n.y1.getD i 0 : ℚ) (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (nd i).dE1 1 (nd i).g1 0 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).q : ℝ)) ∧
        (∀ h : XP ρ, ‖h‖ < t →
          Set.MapsTo (Phi ρ (n.c + n.h * x) ((ω : ℂ) + omegaL ρ h) (Y₀ + yL ρ h)) (closedBall E₁ ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).eps1 : ℝ)) (closedBall E₁ ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).eps1 : ℝ)) ∧
          (∀ E ∈ closedBall E₁ ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).eps1 : ℝ), ∀ E' ∈ closedBall E₁ ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).eps1 : ℝ),
            ‖Phi ρ (n.c + n.h * x) ((ω : ℂ) + omegaL ρ h) (Y₀ + yL ρ h) E - Phi ρ (n.c + n.h * x) ((ω : ℂ) + omegaL ρ h) (Y₀ + yL ρ h) E'‖ ≤ ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).q : ℝ) * ‖E - E'‖) ∧
          ‖Phi ρ (n.c + n.h * x) ((ω : ℂ) + omegaL ρ h) (Y₀ + yL ρ h) E₁ - E₁‖ ≤ stepG ρ (ekB n i) (deB n i) (n.y1.getD i 0 : ℚ) (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (nd i).dE1 1 (nd i).g1 0) ∧
        ‖Y₀‖ ≤ n.fld.nY ∧ ‖cOf ρ E₀‖ ≤ n.fld.cn ∧ ‖Zof ρ (ω : ℂ) Y₀ E₀‖ ≤ n.fld.Zn ∧ ‖Gof ρ (ω : ℂ) Y₀ E₀‖ ≤ n.fld.Gn ∧ ‖E₀‖ ≤ n.fld.nE) := by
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
theorem wrong_fields_at_center (n : BoxNumbers) (hn : n.CheckP ρ) (hr0 : 0 ≤ (n.r : ℝ)) (cx : ℕ → EOdd ρ) (nd : ℕ → NodeD)
    (homegas : ∀ k < n.om.length, omegaR (cx k) = ((n.om.getD k 0 : ℚ) : ℂ))
    (hynorm : ∀ k < n.K, ‖yR (cx k)‖ ≤ (n.yk.getD k 0 : ℚ)) (hwnorm : ∀ k < n.K, ‖omegaR (cx k)‖ ≤ (n.wk.getD k 0 : ℚ))
    (hy : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.yk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) + n.R' ≤ n.y1.getD i 0)
    (hw : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.wk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) + n.R' ≤ n.w1.getD i 0)
    (hok : ∀ i < n.N, NodeOK n cx (nd i) i)
    (hrad : ∀ i < n.N, 2 * (stepG ρ (ekB n i) (deB n i) (n.y1.getD i 0 : ℚ) (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (nd i).dE1 1 (nd i).g1 0 /
        (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).q : ℝ))) +
      stepG ρ (ekB n i) (deB n i) (n.y1.getD i 0 : ℚ) (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (nd i).dE1 1 (nd i).g1 0 ≤
      (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).q : ℝ)) * (n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).eps1)
    {t : ℝ} (ht : t ≤ n.R') : ¬ (∀ x : ℝ, |x| ≤ 1 → ∀ ω : ℝ, ω ≠ 0 → (thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).2 = (ω : ℂ) →
      ∃ Y₀ E₀ : S ρ, (thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).1 = Y₀ ∧ E₀ = Efix ρ (n.c + n.h * x) (ω : ℂ) Y₀ ∧
        BallContr (n.c + n.h * x) (ω : ℂ) Y₀ E₀ (omegaL ρ) (yL ρ) t ∧
        ‖Y₀‖ ≤ n.fld.nY ∧ ‖cOf ρ E₀‖ ≤ n.fld.cn ∧ ‖Zof ρ (ω : ℂ) Y₀ E₀‖ ≤ n.fld.Zn ∧ ‖Gof ρ (ω : ℂ) Y₀ E₀‖ ≤ n.fld.Gn ∧ ‖E₀‖ ≤ n.fld.nE) := by
  intro x hx ω hω hωc
  obtain ⟨i, E₁, Y₀, E₀, hi, hY₀, hE₀, hε, hq0, hq1, hE₀B, hd0, hall, hnorms⟩ :=
    node_at_center n hn hr0 cx nd homegas hynorm hwnorm hy hw hok ht x hx ω hω hωc
  refine ⟨Y₀, E₀, hY₀, hE₀, fun h hh => ?_, hnorms⟩
  obtain ⟨-, hl, hr⟩ := hall h hh
  exact recenter_ball hε hq0 hq1 hl hr hd0 (hrad i hi)
theorem wrong_hXA_of_nodes (n : BoxNumbers) (hn : n.CheckP ρ) (hr0 : 0 ≤ (n.r : ℝ)) (cx : ℕ → EOdd ρ) (Mat : ℕ → Co → Co → ℂ)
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
    (hAf : 1 / Real.sqrt (1 + (n.fld.wlow : ℝ) ^ 2) + (n.ef : ℝ) ≤ XA) : ¬ (∀ x : ℝ, |x| ≤ 1 → ∀ ω : ℝ, ω ≠ 0 → (thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).2 = (ω : ℂ) →
      (n.fld.wlow : ℝ) ≤ |ω| →
      ‖(kInj ρ (XhP n.K' (blockCo n.J n.M) Mat (x : ℂ))).comp (Aop ρ 0 (n.c + n.h * x) (ω : ℂ))‖ ≤ XA) := by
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
theorem wrong_hcurv_of_nodes5 (n : BoxNumbers) (hn : n.CheckP ρ) (hr0 : 0 ≤ (n.r : ℝ)) (cx : ℕ → EOdd ρ) (Mat : ℕ → Co → Co → ℂ) (nd : ℕ → NodeD)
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
    (harith : 2 * (Sup - s0 - r₂ * s1) / (r₂ - n.r) ^ 2 ≤ n.C) : ¬ (∀ e ∈ Icc (n.a : ℝ) n.b, ∀ x ∈ closedBall (chebPoly n.K cx n.a n.b e) (n.r : ℝ),
      ‖XPoly n.K' (blockCo n.J n.M) Mat n.a n.b e ∘L (dFodd (fun e => parityPres e) e x -
        dFodd (fun e => parityPres e) e (chebPoly n.K cx n.a n.b e))‖ ≤ (n.C : ℝ) * ‖x - chebPoly n.K cx n.a n.b e‖) := by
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

-- NKHypCurv6
set_option linter.unusedSectionVars false
set_option maxHeartbeats 1600000
namespace DSS.NKHypCurv6
open Finset DSS.NKMajorant DSS.NKMajorantFix DSS.NKMajorantGrow DSS.NKAlgebra DSS.NKHypCurv3 DSS.NKMajorantCalc DSS.NKMajorantSlope DSS.NKHypCurv4
open scoped ENNReal NNReal
section Fix
variable {V A : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [NormedCommRing A] [NormedAlgebra ℂ A] [CompleteSpace A]
theorem wrong_fixed_point_majorant_c {F : V → A → A} {φ : ℕ × ℕ → ℝ≥0∞} {t D : ℝ} (ht : 0 < t) (hD : 0 ≤ D) (hF : FMaj F φ t)
    (hstep : ∑' ij : ℕ × ℕ, φ ij * (ENNReal.ofReal t ^ ij.1 * ENNReal.ofReal D ^ ij.2) ≤ ENNReal.ofReal D)
    {d : V → A}
    (hcon : ∀ h : V, ‖h‖ < t → ∃ (c : A) (ε : ℝ) (q : NNReal), q < 1 ∧ Set.MapsTo (F h) (Metric.closedBall c ε) (Metric.closedBall c ε) ∧
      LipschitzOnWith q (F h) (Metric.closedBall c ε) ∧ ‖c‖ ≤ ε ∧ ‖d h - c‖ ≤ ε)
    (hfix : ∀ h : V, ‖h‖ < t → d h = F h (d h)) : ¬ (HasMaj d 0 t (re (supS (iterE φ))) ∧ Summable (fun k => re (supS (iterE φ)) k * t ^ k) ∧ ∑' k, re (supS (iterE φ)) k * t ^ k ≤ D) := by
  have ht' : (0 : ℝ≥0∞) < ENNReal.ofReal t := ENNReal.ofReal_pos.2 ht
  have hbound : ∀ n, wE (ENNReal.ofReal t) (iterE φ n) ≤ ENNReal.ofReal D := by
    intro n
    induction n with
    | zero => simp [iterE, wE_zero]
    | succ n ih =>
      rw [iterE, wE_TE]
      exact le_trans (ENNReal.tsum_le_tsum fun ij => mul_le_mul' le_rfl (mul_le_mul' le_rfl (pow_le_pow_left' ih _))) hstep
  have hfinN : ∀ n, wE (ENNReal.ofReal t) (iterE φ n) ≠ ⊤ := fun n => ne_top_of_le_ne_top ENNReal.ofReal_ne_top (hbound n)
  have hsupB : wE (ENNReal.ofReal t) (supS (iterE φ)) ≤ ENNReal.ofReal D := wE_supS_le _ _ (iterE_mono φ) hbound
  have hsupF : wE (ENNReal.ofReal t) (supS (iterE φ)) ≠ ⊤ := ne_top_of_le_ne_top ENNReal.ofReal_ne_top hsupB
  obtain ⟨hsupfin, hsupsum, hsuptsum⟩ := re_summable ht hsupF
  have hDt : (ENNReal.ofReal D).toReal = D := ENNReal.toReal_ofReal hD
  have hsupD : ∑' k, re (supS (iterE φ)) k * t ^ k ≤ D := by
    rw [hsuptsum, ← hDt]; exact ENNReal.toReal_mono ENNReal.ofReal_ne_top hsupB
  refine ⟨?_, hsupsum, hsupD⟩
  -- the real parts of the iterates
  obtain ⟨eR, heR⟩ : ∃ eR : ℕ → ℕ → ℝ, ∀ m, eR m = re (iterE φ m) := ⟨fun m => re (iterE φ m), fun m => rfl⟩
  have hfin : ∀ m k, iterE φ m k ≠ ⊤ := fun m k => (re_summable ht (hfinN m)).1 k
  have hmono : ∀ m k, eR m k ≤ eR (m + 1) k := fun m k => by
    rw [heR, heR]; exact ENNReal.toReal_mono (hfin (m + 1) k) (iterE_mono φ (Nat.le_succ m) k)
  have hsup : ∀ m k, eR m k ≤ re (supS (iterE φ)) k := fun m k => by
    rw [heR]; exact ENNReal.toReal_mono (hsupfin k) (le_iSup (fun n => iterE φ n k) m)
  have he0 : ∀ k, eR 0 k = 0 := fun k => by simp [heR, re, iterE]
  obtain ⟨δ, hδ⟩ : ∃ δ : ℕ → ℕ → ℝ, ∀ m k, δ m k = eR (m + 1) k - eR m k := ⟨fun m k => eR (m + 1) k - eR m k, fun m k => rfl⟩
  have hδnn : ∀ m k, 0 ≤ δ m k := fun m k => by rw [hδ]; exact sub_nonneg.2 (hmono m k)
  have hδsum : ∀ n k, ∑ i ∈ range n, δ i k = eR n k := fun n k => by
    simp only [hδ]
    rw [Finset.sum_range_sub (fun i => eR i k), he0, sub_zero]
  -- the majorants of the iterates and of their differences
  have hP : ∀ m, HasMaj (dIt F m) 0 t (re (iterE φ m)) ∧ HasMaj (fun h => dIt F (m + 1) h - dIt F m h) 0 t (δ m) := by
    intro m
    induction m with
    | zero =>
      have h0 : HasMaj (dIt F 0) 0 t (re (iterE φ 0)) := by
        refine hasMaj_mono (hasMaj_const (0 : A) 0 t) fun k => ?_
        have := he0 k
        rw [heR] at this
        simp only [norm_zero, ite_self]
        exact this.ge
      refine ⟨h0, ?_⟩
      have := hF.val (dIt F 0) (iterE φ 0) (hfinN 0) h0
      have e2 : (fun h => dIt F (0 + 1) h - dIt F 0 h) = fun h => F h (dIt F 0 h) := by
        funext h; simp [dIt]
      have h1 : HasMaj (fun h => dIt F (0 + 1) h - dIt F 0 h) 0 t (re (iterE φ 1)) := by
        have e1 : iterE φ 1 = TE φ (iterE φ 0) := rfl
        rw [e1, e2]
        exact this
      refine hasMaj_mono h1 fun k => ?_
      rw [hδ, heR, heR]
      have := he0 k
      rw [heR] at this
      rw [this, sub_zero]
    | succ m ih =>
      obtain ⟨h1, h2⟩ := ih
      have hnext : HasMaj (dIt F (m + 1)) 0 t (re (iterE φ (m + 1))) := hF.val (dIt F m) (iterE φ m) (hfinN m) h1
      refine ⟨hnext, ?_⟩
      have := hF.diff (dIt F (m + 1)) (dIt F m) (iterE φ (m + 1)) (iterE φ m) (iterE_mono φ (Nat.le_succ m)) (hfinN (m + 1)) hnext h1
        (hasMaj_mono h2 fun k => by rw [hδ, heR, heR])
      refine hasMaj_mono this fun k => ?_
      rw [hδ, heR, heR]
      exact le_rfl
  have hsumδk : ∀ k, Summable (fun m => δ m k) := fun k =>
    summable_of_sum_range_le (fun m => hδnn m k) (c := re (supS (iterE φ)) k) (fun n => by rw [hδsum]; exact hsup n k)
  have htsumδ : ∀ k, ∑' m, δ m k ≤ re (supS (iterE φ)) k := fun k =>
    Real.tsum_le_of_sum_range_le (fun m => hδnn m k) (fun n => by rw [hδsum]; exact hsup n k)
  have hsum2 : Summable (fun mk : ℕ × ℕ => δ mk.1 mk.2 * t ^ mk.2) := by
    have hswap : Summable (fun km : ℕ × ℕ => δ km.2 km.1 * t ^ km.1) := by
      have hnn2 : 0 ≤ (fun km : ℕ × ℕ => δ km.2 km.1 * t ^ km.1) := fun km => mul_nonneg (hδnn _ _) (pow_nonneg ht.le _)
      have h1' : ∀ k : ℕ, Summable (fun m : ℕ => δ m k * t ^ k) := fun k => (hsumδk k).mul_right (t ^ k)
      have h2' : Summable (fun k : ℕ => ∑' m : ℕ, δ m k * t ^ k) := by
        refine Summable.of_nonneg_of_le (fun k => tsum_nonneg fun m => mul_nonneg (hδnn _ _) (pow_nonneg ht.le _)) (fun k => ?_) hsupsum
        rw [tsum_mul_right]
        exact mul_le_mul_of_nonneg_right (htsumδ k) (pow_nonneg ht.le _)
      exact (summable_prod_of_nonneg hnn2).2 ⟨h1', h2'⟩
    exact (Equiv.prodComm ℕ ℕ).summable_iff.1 hswap
  have hrowsum : ∀ m, Summable (fun k => δ m k * t ^ k) := fun m => hsum2.prod_factor m
  have hrows : Summable (fun m => ∑' k, δ m k * t ^ k) := hsum2.prod
  -- pointwise: the sum of the differences is `d h`
  have hlim : ∀ h : V, ‖h‖ < t → ∑' m, (dIt F (m + 1) h - dIt F m h) = d h ∧ Summable (fun m => dIt F (m + 1) h - dIt F m h) := by
    intro h hh
    have hbd : ∀ m, ‖dIt F (m + 1) h - dIt F m h‖ ≤ ∑' k, δ m k * t ^ k := fun m => norm_le_of_hasMaj (hP m).2 (hrowsum m) hh
    have hsm : Summable (fun m => dIt F (m + 1) h - dIt F m h) := Summable.of_norm_bounded hrows hbd
    refine ⟨?_, hsm⟩
    have h1 : Filter.Tendsto (fun M => ∑ i ∈ range M, (dIt F (i + 1) h - dIt F i h)) Filter.atTop (nhds (∑' m, (dIt F (m + 1) h - dIt F m h))) :=
      hsm.hasSum.tendsto_sum_nat
    have h2 : (fun M => ∑ i ∈ range M, (dIt F (i + 1) h - dIt F i h)) = fun M => dIt F M h := by
      funext M
      rw [Finset.sum_range_sub (fun i => dIt F i h)]
      simp [dIt]
    rw [h2] at h1
    obtain ⟨c, ε, q, hq, hmap, hlip, hc0, hdε⟩ := hcon h hh
    have hmem : ∀ M, dIt F M h ∈ Metric.closedBall c ε := by
      intro M
      induction M with
      | zero => simp only [dIt]; rw [mem_closedBall_iff_norm]; simpa using hc0
      | succ M ih => exact hmap ih
    have hc : ∀ M, ‖dIt F M h - d h‖ ≤ (q : ℝ) ^ M * ‖d h‖ := by
      intro M
      induction M with
      | zero => simp [dIt]
      | succ M ih =>
        have hm1 := hmem M
        have hm2 : d h ∈ Metric.closedBall c ε := by
          rw [mem_closedBall_iff_norm]; exact hdε
        have := hlip.dist_le_mul _ hm1 _ hm2
        rw [dist_eq_norm, dist_eq_norm] at this
        rw [← hfix h hh] at this
        calc ‖dIt F (M + 1) h - d h‖ ≤ q * ‖dIt F M h - d h‖ := this
          _ ≤ q * ((q : ℝ) ^ M * ‖d h‖) := mul_le_mul_of_nonneg_left ih q.coe_nonneg
          _ = (q : ℝ) ^ (M + 1) * ‖d h‖ := by ring
    have h3 : Filter.Tendsto (fun M => dIt F M h) Filter.atTop (nhds (d h)) := by
      rw [tendsto_iff_norm_sub_tendsto_zero]
      refine squeeze_zero (fun _ => norm_nonneg _) hc ?_
      have := (tendsto_pow_atTop_nhds_zero_of_lt_one q.coe_nonneg (by exact_mod_cast hq : (q : ℝ) < 1)).mul_const ‖d h‖
      simpa using this
    exact tendsto_nhds_unique h1 h3
  have hT := hasMaj_tsum ht (f := fun m h => dIt F (m + 1) h - dIt F m h) (x₀ := (0 : V)) (s := δ) (fun m => (hP m).2) hsum2
  obtain ⟨p, hp, hpf⟩ := hT
  refine hasMaj_mono (s := fun k => ∑' m, δ m k) ⟨p, hp, fun h hh => ?_⟩ fun k => htsumδ k
  have := hpf h hh
  rw [zero_add] at this ⊢
  have e := (hlim h hh).1
  simp only at this
  rwa [e] at this
end Fix
section Field
variable {ρ : ℝ} [Fact (0 < ρ)] {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V]
theorem wrong_fieldD_fix_c {e : ℝ} {ω₀ : ℂ} {Y₀ E₀ : S ρ} {δ : V →L[ℂ] ℂ} {L : V →L[ℂ] S ρ} {t : ℝ} (hb : BallContrC e ω₀ Y₀ E₀ δ L t) {h : V} (hh : ‖h‖ < t) : ¬ (∃ (c : S ρ) (ε : ℝ) (q : NNReal), q < 1 ∧ Set.MapsTo (fieldF e ω₀ Y₀ E₀ δ L h) (Metric.closedBall c ε) (Metric.closedBall c ε) ∧
      LipschitzOnWith q (fieldF e ω₀ Y₀ E₀ δ L h) (Metric.closedBall c ε) ∧ ‖c‖ ≤ ε ∧ ‖fieldD e ω₀ Y₀ E₀ δ L h - c‖ ≤ ε ∧
      fieldD e ω₀ Y₀ E₀ δ L h = fieldF e ω₀ Y₀ E₀ δ L h (fieldD e ω₀ Y₀ E₀ δ L h)) := by
  obtain ⟨E₁, ε, q, hε, hq, hE₀, hmap, hlip⟩ := hb h hh
  obtain ⟨E, hE, hfix⟩ := exists_fix_of_contr (by exact_mod_cast hq) hε (ω₀ + δ h) (Y₀ + L h) hmap hlip
  have hu := existsUnique_of_exists (ρ := ρ) e (ω₀ + δ h) (Y₀ + L h) ⟨E, hfix⟩
  have hEf : Efix ρ e (ω₀ + δ h) (Y₀ + L h) = E := Efix_eq ρ e _ _ E hu hfix
  have hd : fieldD e ω₀ Y₀ E₀ δ L h = E - E₀ := by simp only [fieldD, hEf]
  have hball : ∀ a : S ρ, a ∈ Metric.closedBall (E₁ - E₀) ε ↔ E₀ + a ∈ Metric.closedBall E₁ ε := fun a => by
    rw [mem_closedBall_iff_norm, mem_closedBall_iff_norm]
    have : E₀ + a - E₁ = a - (E₁ - E₀) := by abel
    rw [this]
  refine ⟨E₁ - E₀, ε, q, hq, ?_, ?_, ?_, ?_, ?_⟩
  · intro a ha
    have h2 := hmap ((hball a).1 ha)
    rw [hball]
    simpa [fieldF] using h2
  · refine LipschitzOnWith.of_dist_le_mul fun a ha b hb => ?_
    have := hlip.dist_le_mul _ ((hball a).1 ha) _ ((hball b).1 hb)
    simpa [fieldF, dist_eq_norm] using this
  · rw [← norm_neg, neg_sub]; have := mem_closedBall_iff_norm.1 hE₀; exact this
  · rw [hd]
    have := mem_closedBall_iff_norm.1 hE
    have e1 : E - E₀ - (E₁ - E₀) = E - E₁ := by abel
    rw [e1]; exact this
  · rw [hd]
    simp only [fieldF, add_sub_cancel]
    rw [← hfix]
theorem wrong_field_majorant_c (n : GrowNums) {t D : ℝ≥0} (ht0 : 0 < t) (ht : t < n.w) (htest : growStep n t D ≤ D) {e : ℝ} {ω₀ : ℂ} {Y₀ E₀ : S ρ} {δ : V →L[ℂ] ℂ}
    {L : V →L[ℂ] S ρ} (hF : FMaj (fieldF e ω₀ Y₀ E₀ δ L) (stepPhi n) t) (hb : BallContrC e ω₀ Y₀ E₀ δ L t) : ¬ (HasMaj (fieldD e ω₀ Y₀ E₀ δ L) 0 t (eStar n) ∧ Summable (fun k => eStar n k * (t : ℝ) ^ k) ∧ ∑' k, eStar n k * (t : ℝ) ^ k ≤ (D : ℝ)) := by
  have hstep := grow_test_hyp n ht htest
  simp only [← ENNReal.ofReal_coe_nnreal (p := t), ← ENNReal.ofReal_coe_nnreal (p := D)] at hstep
  have key := fixed_point_majorant_c (F := fieldF e ω₀ Y₀ E₀ δ L) (d := fieldD e ω₀ Y₀ E₀ δ L) (t := (t : ℝ)) (D := (D : ℝ)) (by exact_mod_cast ht0) D.coe_nonneg hF hstep
    (fun h hh => by
      obtain ⟨c, ε, q, hq, hmap, hlip, hc0, hdε, -⟩ := fieldD_fix_c hb hh
      exact ⟨c, ε, q, hq, hmap, hlip, hc0, hdε⟩)
    (fun h hh => by
      obtain ⟨-, -, -, -, -, -, -, -, hfix⟩ := fieldD_fix_c hb hh
      exact hfix)
  exact key
theorem wrong_fix_of_ballContrC {e : ℝ} {ω : ℂ} {Y₀ E₀ : S ρ} {t : ℝ} (ht : 0 < t) {δ : V →L[ℂ] ℂ} {L : V →L[ℂ] S ρ} (hE₀ : E₀ = Efix ρ e ω Y₀)
    (hb : BallContrC e ω Y₀ E₀ δ L t) : ¬ (E₀ = Phi ρ e ω Y₀ E₀) := by
  obtain ⟨-, -, -, -, -, -, -, -, hfix⟩ := fieldD_fix_c hb (h := (0 : V)) (by simpa using ht)
  simp only [fieldD, fieldF, map_zero, add_zero, ← hE₀, sub_self] at hfix
  have : Phi ρ e ω Y₀ (E₀ + 0) - E₀ = 0 := by simpa using hfix.symm
  rw [add_zero] at this
  exact (sub_eq_zero.1 this).symm
end Field
section Main
variable {ρ : ℝ} [Fact (0 < ρ)]
open DSS.NKHypCurv
theorem wrong_hasMaj_gK_c (n : GrowNums) (Gn : ℝ≥0) {t D : ℝ≥0} (ht0 : 0 < t) (ht : t < n.w) (htest : growStep n t D ≤ D) (e : ℝ) (Xs : XP ρ →L[ℂ] XP ρ) (x₀ : XP ρ) {ω : ℝ}
    (hω : ω ≠ 0) (hωc : (thetaX ρ x₀).2 = (ω : ℂ)) (hwω : (n.w : ℝ) ≤ |ω|) {Y₀ E₀ : S ρ} (hY₀ : (thetaX ρ x₀).1 = Y₀) (hE₀ : E₀ = Efix ρ e (ω : ℂ) Y₀)
    {XA : ℝ} (hXA0 : 0 ≤ XA) (hXA : ‖(kInj ρ Xs).comp (Aop ρ 0 e (ω : ℂ))‖ ≤ XA)
    (hF : FMaj (fieldF e (ω : ℂ) Y₀ E₀ (omegaL ρ) (yL ρ)) (stepPhi n) t) (hb : BallContrC e (ω : ℂ) Y₀ E₀ (omegaL ρ) (yL ρ) t)
    (hY : ‖Y₀‖ ≤ n.Y) (hc : ‖cOf ρ E₀‖ ≤ n.c) (hZ : ‖Zof ρ (ω : ℂ) Y₀ E₀‖ ≤ n.Z) (hG : ‖Gof ρ (ω : ℂ) Y₀ E₀‖ ≤ (Gn : ℝ)) : ¬ ((∃ p : FormalMultilinearSeries ℂ (XP ρ) (XP ρ), (∀ k, ‖p k‖ ≤ curvSer n.c n.Y n.Z (Gn : ℝ) ρ (1 / n.w) XA (eStar n) k) ∧
      ∀ h : XP ρ, ‖h‖ < t → HasSum (fun k => p k fun _ => h) (gKe ρ e Xs (x₀ + h))) ∧
    Summable (fun k => curvSer n.c n.Y n.Z (Gn : ℝ) ρ (1 / n.w) XA (eStar n) k * (t : ℝ) ^ k) ∧
    ∑' k, curvSer n.c n.Y n.Z (Gn : ℝ) ρ (1 / n.w) XA (eStar n) k * (t : ℝ) ^ k ≤
      XA * ((1 - 1 / n.w * (t : ℝ))⁻¹ * growG n.c n.Y n.Z (Gn : ℝ) ρ (1 / n.w) t D) ∧
    curvSer n.c n.Y n.Z (Gn : ℝ) ρ (1 / n.w) XA (eStar n) 0 = XA * (Gn : ℝ)) := by
  have hρ : 0 < ρ := Fact.out
  have hw0 : (0 : ℝ) < n.w := by exact_mod_cast n.hw
  have htw : (t : ℝ) < n.w := by exact_mod_cast ht
  have ht0' : (0 : ℝ) < t := by exact_mod_cast ht0
  have hϑ0 : (0 : ℝ) ≤ 1 / n.w := by positivity
  have hϑt : 1 / (n.w : ℝ) * t < 1 := by
    rw [one_div, inv_mul_lt_iff₀ hw0]; simpa using htw
  have hϑω : 1 / |ω| ≤ 1 / (n.w : ℝ) := one_div_le_one_div_of_le hw0 hwω
  have hcn0 : (0 : ℝ) ≤ n.c := n.c.coe_nonneg
  have hYn0 : (0 : ℝ) ≤ n.Y := n.Y.coe_nonneg
  have hZn0 : (0 : ℝ) ≤ n.Z := n.Z.coe_nonneg
  -- the field
  obtain ⟨hdm, hes, hesum⟩ := field_majorant_c n ht0 ht htest hF hb
  have he0 : ∀ k, 0 ≤ eStar n k := by
    obtain ⟨p, hp, -⟩ := hdm
    exact fun k => (norm_nonneg _).trans (hp k)
  have hd0 : fieldD e (ω : ℂ) Y₀ E₀ (omegaL ρ) (yL ρ) 0 = 0 := by
    simp [fieldD, hE₀]
  -- the pieces
  have hcM := hasMaj_cfun hc hdm ht0' hes
  have hYM := hasMaj_yfun hY (yL ρ) norm_yL_le (t : ℝ)
  have hCsum := cSer_sum (c0 := (n.c : ℝ)) (ρ := ρ) he0 hρ.le ht0' hes
  have hYsum := ySer_sum (t := (t : ℝ)) (n.Y : ℝ)
  have hWM := hasMaj_mul hcM hYM hCsum.summable hYsum.summable
  have hWsum := hasSum_cauchy hCsum.summable hYsum.summable
  have hZ0 : ‖Bop ρ 0 (ω : ℂ) (cOf ρ (E₀ + fieldD e (ω : ℂ) Y₀ E₀ (omegaL ρ) (yL ρ) 0) * (Y₀ + yL ρ 0))‖ ≤ n.Z := by
    simpa [hd0, Zof, Wof] using hZ
  have hZM := hasMaj_zfun hω hϑω ht0' hϑt (omegaL ρ) norm_omegaL_le hWM hWsum.summable hZ0
  have hZsum := zSer_sum (Z0 := (n.Z : ℝ)) (ρ := ρ) hϑ0 ht0' hϑt hWsum.summable
  have hG0 : ‖cOf ρ (E₀ + fieldD e (ω : ℂ) Y₀ E₀ (omegaL ρ) (yL ρ) 0) *
      Bop ρ 0 ((ω : ℂ) + omegaL ρ 0) (cOf ρ (E₀ + fieldD e (ω : ℂ) Y₀ E₀ (omegaL ρ) (yL ρ) 0) * (Y₀ + yL ρ 0))‖ ≤ (Gn : ℝ) := by
    simpa [hd0, Gof, Zof, Wof] using hG
  have hGM := hasMaj_gfun ht0' hcM hZM hCsum.summable hZsum.summable hG0
  have hGsum := gSer_sum (G0 := ((Gn : ℝ) : ℝ)) hCsum.summable hZsum.summable
  obtain ⟨p, hp, hpf⟩ := hasMaj_kfun e hω hϑω ht0' hϑt (omegaL ρ) norm_omegaL_le hGM hGsum.summable (kInj ρ Xs) hXA
  have hsum := curvSer_sum_le (c0 := (n.c : ℝ)) (Y0 := (n.Y : ℝ)) (Z0 := (n.Z : ℝ)) (G0 := ((Gn : ℝ) : ℝ)) (ρ := ρ) (ϑ := 1 / (n.w : ℝ)) (XA := XA) (t := (t : ℝ)) (D := (D : ℝ))
    hcn0 hYn0 hZn0 hρ hϑ0 hXA0 ht0' hϑt he0 hes hesum
  refine ⟨⟨p, hp, fun h hh => ?_⟩, hsum.1, hsum.2, curvSer_zero _ _ _ _ _ _ _ _⟩
  have := hpf h hh
  have hθ : thetaX ρ (x₀ + h) = (Y₀ + yL ρ h, (ω : ℂ) + omegaL ρ h) := by
    rw [map_add, ← hY₀, ← hωc]; rfl
  have hE : Efix ρ e ((ω : ℂ) + omegaL ρ h) (Y₀ + yL ρ h) = E₀ + fieldD e (ω : ℂ) Y₀ E₀ (omegaL ρ) (yL ρ) h := by
    simp [fieldD]
  convert this using 2
  simp only [gKe, hθ, Kt, Gof, Zof, Wof, hE, kInj, ContinuousLinearMap.comp_apply, ContinuousLinearMap.inl_apply, ContinuousLinearEquiv.coe_coe]
end Main
section Final
open Metric Set DSS.NKHypCurv DSS.NKHypCurv2
open DSS.NKWideBound DSS.NKBindBox DSS.NKWideContr DSS.NKColumnProg DSS.NKContrNumbers DSS.NKBindForm DSS.NKWideOm DSS.NKLipT DSS.NKComplexCol DSS.NKCenterData DSS.NKConcrete DSS.NKColumnBound DSS.NKBoxLocal DSS.NKBoxCover DSS.NKCenters DSS.NKCheb DSS.NKReal DSS.NKBoxArith DSS.NKBindCol DSS.NKBindNums DSS.NKAlgebra DSS.NKWide DSS.NKWideColumn DSS.NKWideTau DSS.NKWideB DSS.NKWideDelta DSS.NKComplexE DSS.NKFieldWF DSS.NKBindNorm DSS.NKHypGrow DSS.NKHypParity DSS.NKCert DSS.NKBox DSS.NKNumbers DSS.NKCertificate DSS.NKFinalReal DSS.NKFinalSmooth DSS.NKBindOne DSS.NKNodes DSS.NKWideTau5 DSS.NKBindContr DSS.NKBindRes DSS.NKHigh Filter Topology
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_hcurv_of_nodes3_c (n : BoxNumbers) (hn : n.CheckP ρ) (hr0 : 0 ≤ (n.r : ℝ)) (cx : ℕ → EOdd ρ) (Mat : ℕ → Co → Co → ℂ) (nd : ℕ → NodeD)
    (homegas : ∀ k < n.om.length, omegaR (cx k) = ((n.om.getD k 0 : ℚ) : ℂ))
    (hynorm : ∀ k < n.K, ‖yR (cx k)‖ ≤ (n.yk.getD k 0 : ℚ)) (hwnorm : ∀ k < n.K, ‖omegaR (cx k)‖ ≤ (n.wk.getD k 0 : ℚ))
    (hy : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.yk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) + n.R' ≤ n.y1.getD i 0)
    (hw : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.wk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) + n.R' ≤ n.w1.getD i 0)
    (hok : ∀ i < n.N, NodeOK n cx (nd i) i)
    {r₂ : ℝ} (hr₂ : (n.r : ℝ) < r₂) (hr₂R : r₂ < n.R') (hr₂w : r₂ < n.fld.wlow)
    (g : GrowNums) (Gn : ℝ≥0) {t D : ℝ≥0} (htr : (t : ℝ) = r₂) (ht : t < g.w) (hgw : (g.w : ℝ) = n.fld.wlow) (htest : growStep g t D ≤ D)
    {XA : ℝ} (hXA0 : 0 ≤ XA)
    (hnode : ∀ s : ℝ, |s| ≤ 1 → ∀ ω : ℝ, ω ≠ 0 → (thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * s) : EOdd ρ) : XP ρ)).2 = (ω : ℂ) →
      (g.w : ℝ) ≤ |ω| → ∃ Y₀ E₀ : S ρ, (thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * s) : EOdd ρ) : XP ρ)).1 = Y₀ ∧ E₀ = Efix ρ (n.c + n.h * s) (ω : ℂ) Y₀ ∧
        ‖(kInj ρ (XhP n.K' (blockCo n.J n.M) Mat (s : ℂ))).comp (Aop ρ 0 (n.c + n.h * s) (ω : ℂ))‖ ≤ XA ∧
        FMaj (fieldF (n.c + n.h * s) (ω : ℂ) Y₀ E₀ (omegaL ρ) (yL ρ)) (stepPhi g) t ∧ BallContrC (n.c + n.h * s) (ω : ℂ) Y₀ E₀ (omegaL ρ) (yL ρ) t ∧
        ‖Y₀‖ ≤ g.Y ∧ ‖cOf ρ E₀‖ ≤ g.c ∧ ‖Zof ρ (ω : ℂ) Y₀ E₀‖ ≤ g.Z ∧ ‖Gof ρ (ω : ℂ) Y₀ E₀‖ ≤ Gn)
    {Sup s0 s1 : ℝ} (hSup : XA * ((1 - 1 / g.w * (t : ℝ))⁻¹ * growG g.c g.Y g.Z Gn ρ (1 / g.w) t D) ≤ Sup) (hs0 : s0 ≤ XA * Gn)
    (hs1 : s1 ≤ curvSer g.c g.Y g.Z Gn ρ (1 / g.w) XA (eStar g) 1)
    (harith : 2 * (Sup - s0 - r₂ * s1) / (r₂ - n.r) ^ 2 ≤ n.C) : ¬ (∀ e ∈ Icc (n.a : ℝ) n.b, ∀ x ∈ closedBall (chebPoly n.K cx n.a n.b e) (n.r : ℝ),
      ‖XPoly n.K' (blockCo n.J n.M) Mat n.a n.b e ∘L (dFodd (fun e => parityPres e) e x -
        dFodd (fun e => parityPres e) e (chebPoly n.K cx n.a n.b e))‖ ≤ (n.C : ℝ) * ‖x - chebPoly n.K cx n.a n.b e‖) := by
  have hρ : 0 < ρ := Fact.out
  have ht0 : 0 < t := by
    have : (0 : ℝ) < t := by rw [htr]; exact lt_of_le_of_lt hr0 hr₂
    exact_mod_cast this
  have hdata : ∀ s : ℝ, |s| ≤ 1 → ∃ ω : ℝ, ω ≠ 0 ∧ (thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * s) : EOdd ρ) : XP ρ)).2 = (ω : ℂ) ∧ (g.w : ℝ) ≤ |ω| ∧
      (∃ p : FormalMultilinearSeries ℂ (XP ρ) (XP ρ), (∀ k, ‖p k‖ ≤ curvSer g.c g.Y g.Z Gn ρ (1 / g.w) XA (eStar g) k) ∧
        ∀ h : XP ρ, ‖h‖ < t → HasSum (fun k => p k fun _ => h) (gK n Mat s ((chebPoly n.K cx n.a n.b (n.c + n.h * s) : EOdd ρ) + h))) ∧
      Summable (fun k => curvSer g.c g.Y g.Z Gn ρ (1 / g.w) XA (eStar g) k * (t : ℝ) ^ k) ∧
      ∑' k, curvSer g.c g.Y g.Z Gn ρ (1 / g.w) XA (eStar g) k * (t : ℝ) ^ k ≤ XA * ((1 - 1 / g.w * (t : ℝ))⁻¹ * growG g.c g.Y g.Z Gn ρ (1 / g.w) t D) := by
    intro s hs
    obtain ⟨ω, hω0, hωw, hωc, -⟩ := reach_at n hn hr0 cx nd homegas hynorm hwnorm hy hw hok hr₂R hr₂w s hs
    have hwω : (g.w : ℝ) ≤ |ω| := by rw [hgw]; exact hωw
    obtain ⟨Y₀, E₀, hY₀, hE₀, hXA, hF, hb, hY, hc, hZ, hG⟩ := hnode s hs ω hω0 hωc hwω
    have := hasMaj_gK_c g Gn ht0 ht htest (n.c + n.h * s) (XhP n.K' (blockCo n.J n.M) Mat (s : ℂ)) ((chebPoly n.K cx n.a n.b (n.c + n.h * s) : EOdd ρ) : XP ρ)
      hω0 hωc hwω hY₀ hE₀ hXA0 hXA hF hb hY hc hZ hG
    exact ⟨ω, hω0, hωc, hwω, this.1, this.2.1, this.2.2.1⟩
  obtain ⟨ω0, -, -, -, -, hsum0, hS0⟩ := hdata 0 (by simp)
  have hS1 := hS0.trans hSup
  rw [htr] at hsum0 hS1
  refine hcurv_of_majorant n hn hr0 cx Mat nd homegas hynorm hwnorm hy hw hok hr₂ hr₂R hr₂w (curvSer g.c g.Y g.Z Gn ρ (1 / g.w) XA (eStar g)) hsum0
    hS1 (by rw [curvSer_zero]; exact hs0) hs1 (fun s hs => ?_) harith
  obtain ⟨ω, -, -, -, ⟨p, hp, hpf⟩, -, -⟩ := hdata s hs
  exact ⟨p, hp, fun h hh => hpf h (by rw [htr]; exact hh)⟩
theorem wrong_hcurv_of_nodes4_c (n : BoxNumbers) (hn : n.CheckP ρ) (hr0 : 0 ≤ (n.r : ℝ)) (cx : ℕ → EOdd ρ) (Mat : ℕ → Co → Co → ℂ) (nd : ℕ → NodeD)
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
        BallContrC (n.c + n.h * s) (ω : ℂ) Y₀ E₀ (omegaL ρ) (yL ρ) t ∧
        ‖Y₀‖ ≤ g.Y ∧ ‖cOf ρ E₀‖ ≤ g.c ∧ ‖Zof ρ (ω : ℂ) Y₀ E₀‖ ≤ g.Z ∧ ‖Gof ρ (ω : ℂ) Y₀ E₀‖ ≤ Gn ∧ ‖E₀‖ ≤ g.E)
    {Sup s0 s1 : ℝ} (hSup : XA * ((1 - 1 / g.w * (t : ℝ))⁻¹ * growG g.c g.Y g.Z Gn ρ (1 / g.w) t D) ≤ Sup) (hs0 : s0 ≤ XA * Gn)
    (hs1 : s1 ≤ XA * slopeG g.Y g.c g.Z g.E ρ g.e g.τ g.w Gn)
    (harith : 2 * (Sup - s0 - r₂ * s1) / (r₂ - n.r) ^ 2 ≤ n.C) : ¬ (∀ e ∈ Icc (n.a : ℝ) n.b, ∀ x ∈ closedBall (chebPoly n.K cx n.a n.b e) (n.r : ℝ),
      ‖XPoly n.K' (blockCo n.J n.M) Mat n.a n.b e ∘L (dFodd (fun e => parityPres e) e x -
        dFodd (fun e => parityPres e) e (chebPoly n.K cx n.a n.b e))‖ ≤ (n.C : ℝ) * ‖x - chebPoly n.K cx n.a n.b e‖) := by
  have hab' : (n.a : ℝ) < n.b := by exact_mod_cast hn.hab
  have ha0 : (0 : ℝ) ≤ n.a := by exact_mod_cast hn.ha
  have ht0 : (0 : ℝ) < t := by rw [htr]; exact lt_of_le_of_lt hr0 hr₂
  have hρ : 0 < ρ := Fact.out
  have ht0' : 0 < t := by exact_mod_cast ht0
  have htw : (t : ℝ) < g.w := by exact_mod_cast ht
  refine hcurv_of_nodes3_c n hn hr0 cx Mat nd homegas hynorm hwnorm hy hw hok hr₂ hr₂R hr₂w g Gn htr ht hgw htest hXA0 (fun s hs ω hω hωc hwω => ?_) hSup hs0 (hs1.trans (slope_le g Gn ht0' ht htest hρ hgr hgH hXA0)) harith
  obtain ⟨Y₀, E₀, hY₀, hE₀, hXA, hb, hY, hc, hZ, hG, hE⟩ := hnode s hs ω hω hωc hwω
  have hmem := hmemBox n hab' hs
  have hfix := fix_of_ballContrC ht0 hE₀ hb
  refine ⟨Y₀, E₀, hY₀, hE₀, hXA, ?_, hb, hY, hc, hZ, hG⟩
  exact fmaj_field g ht0 htw hgr (ha0.trans hmem.1) (hemax s hs) hω hwω (omegaL ρ) norm_omegaL_le (yL ρ) norm_yL_le Y₀ E₀ (by rw [hgH]) hY hc hZ hE hfix
theorem wrong_ballContrC_of_nodes (n : BoxNumbers) (hn : n.CheckP ρ) (hr0 : 0 ≤ (n.r : ℝ)) (cx : ℕ → EOdd ρ) (nd : ℕ → NodeD)
    (homegas : ∀ k < n.om.length, omegaR (cx k) = ((n.om.getD k 0 : ℚ) : ℂ))
    (hynorm : ∀ k < n.K, ‖yR (cx k)‖ ≤ (n.yk.getD k 0 : ℚ)) (hwnorm : ∀ k < n.K, ‖omegaR (cx k)‖ ≤ (n.wk.getD k 0 : ℚ))
    (hy : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.yk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) + n.R' ≤ n.y1.getD i 0)
    (hw : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.wk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) + n.R' ≤ n.w1.getD i 0)
    (hok : ∀ i < n.N, NodeOK n cx (nd i) i)
    {t : ℝ} (ht : t ≤ n.R') : ¬ (∀ x : ℝ, |x| ≤ 1 → ∀ ω : ℝ, ω ≠ 0 → (thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).2 = (ω : ℂ) →
      ∃ Y₀ E₀ : S ρ, (thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).1 = Y₀ ∧ E₀ = Efix ρ (n.c + n.h * x) (ω : ℂ) Y₀ ∧
        BallContrC (n.c + n.h * x) (ω : ℂ) Y₀ E₀ (omegaL ρ) (yL ρ) t ∧
        ‖Y₀‖ ≤ n.fld.nY ∧ ‖cOf ρ E₀‖ ≤ n.fld.cn ∧ ‖Zof ρ (ω : ℂ) Y₀ E₀‖ ≤ n.fld.Zn ∧ ‖Gof ρ (ω : ℂ) Y₀ E₀‖ ≤ n.fld.Gn ∧ ‖E₀‖ ≤ n.fld.nE) := by
  intro x hx ω hω hωc
  obtain ⟨i, E₁, Y₀, E₀, hi, hY₀, hE₀, hε, hq0, hq1, hE₀B, -, hall, hnorms⟩ :=
    DSS.NKHypCurv5.node_at_center n hn hr0 cx nd homegas hynorm hwnorm hy hw hok ht x hx ω hω hωc
  refine ⟨Y₀, E₀, hY₀, hE₀, fun h hh => ?_, hnorms⟩
  obtain ⟨hm, hl, -⟩ := hall h hh
  refine ⟨E₁, _, ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).q : ℝ).toNNReal, hε, ?_, hE₀B, hm, LipschitzOnWith.of_dist_le_mul fun E hE E' hE' => ?_⟩
  · rw [← NNReal.coe_lt_coe, Real.coe_toNNReal _ hq0]; simpa using hq1
  · rw [dist_eq_norm, dist_eq_norm, Real.coe_toNNReal _ hq0]
    exact hl E hE E' hE'
theorem wrong_hcurv_of_nodes6 (n : BoxNumbers) (hn : n.CheckP ρ) (hr0 : 0 ≤ (n.r : ℝ)) (cx : ℕ → EOdd ρ) (Mat : ℕ → Co → Co → ℂ) (nd : ℕ → NodeD)
    (homegas : ∀ k < n.om.length, omegaR (cx k) = ((n.om.getD k 0 : ℚ) : ℂ))
    (hynorm : ∀ k < n.K, ‖yR (cx k)‖ ≤ (n.yk.getD k 0 : ℚ)) (hwnorm : ∀ k < n.K, ‖omegaR (cx k)‖ ≤ (n.wk.getD k 0 : ℚ))
    (hy : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.yk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) + n.R' ≤ n.y1.getD i 0)
    (hw : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.wk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) + n.R' ≤ n.w1.getD i 0)
    (hok : ∀ i < n.N, NodeOK n cx (nd i) i)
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
    (harith : 2 * (Sup - s0 - r₂ * s1) / (r₂ - n.r) ^ 2 ≤ n.C) : ¬ (∀ e ∈ Icc (n.a : ℝ) n.b, ∀ x ∈ closedBall (chebPoly n.K cx n.a n.b e) (n.r : ℝ),
      ‖XPoly n.K' (blockCo n.J n.M) Mat n.a n.b e ∘L (dFodd (fun e => parityPres e) e x -
        dFodd (fun e => parityPres e) e (chebPoly n.K cx n.a n.b e))‖ ≤ (n.C : ℝ) * ‖x - chebPoly n.K cx n.a n.b e‖) := by
  have hab' : (n.a : ℝ) < n.b := by exact_mod_cast hn.hab
  have ha0 : (0 : ℝ) ≤ n.a := by exact_mod_cast hn.ha
  have hef0 : (0 : ℝ) ≤ n.ef := ha0.trans (hab'.le.trans (by exact_mod_cast hn.hef))
  have hXA0 : 0 ≤ XA := le_trans (add_nonneg (by positivity) hef0) hAf
  have htR : (t : ℝ) ≤ n.R' := by rw [htr]; exact hr₂R.le
  have hXA := DSS.NKHypCurv5.hXA_of_nodes n hn hr0 cx Mat homegas hwnorm hw hnM xa0 hnodeXA hnum hAf
  refine hcurv_of_nodes4_c n hn hr0 cx Mat nd homegas hynorm hwnorm hy hw hok hr₂ hr₂R hr₂w g Gn htr ht hgw htest hgH hgr hemax hXA0
    (fun s hs ω hω hωc hwω => ?_) hSup hs0 hs1 harith
  obtain ⟨Y₀, E₀, hY₀, hE₀, hb, hY, hc, hZ, hG, hE⟩ := ballContrC_of_nodes n hn hr0 cx nd homegas hynorm hwnorm hy hw hok htR s hs ω hω hωc
  exact ⟨Y₀, E₀, hY₀, hE₀, hXA s hs ω hω hωc (hgw ▸ hwω), hb, hY.trans hgY, hc.trans hgc, hZ.trans hgZ, hG.trans hGn, hE.trans hgE⟩
end Final
end DSS.NKHypCurv6

