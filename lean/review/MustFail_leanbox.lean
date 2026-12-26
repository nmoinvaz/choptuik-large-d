import DSS.NKBoxLocal
import DSS.NKBoxCover
import DSS.NKBoxShift
import DSS.NKBoxAllow
import DSS.NKHoloFix
import DSS.NKComplexE
import DSS.NKComplexCol
import DSS.NKColumnBound
import DSS.NKColumnProg
import DSS.NKContrNumbers
import DSS.NKHigh
import DSS.NKLipT

/-!
#1329 (leanbox, proof/FORMAL.md rows 76 to 78): for every theorem of `DSS/NKBoxLocal.lean`, `DSS/NKBoxCover.lean`, a copy `wrong_<name>` whose
conclusion `P` is replaced by `¬ P`, under the proof script of the true theorem. This file must NOT compile.
From `lean/`:

    lake env lean review/MustFail_leanbox.lean     -- exit 1, with 40 errors

Made by `review/make_mustfail_leanbox.py` from the sources.
-/

-- NKBoxLocal
set_option linter.unusedSectionVars false
namespace DSS.NKBoxLocal
open Metric Set Filter Topology DSS.NKAlgebra DSS.NKConcrete DSS.NKCert DSS.NKBox DSS.NKStored DSS.NKNumbers
  DSS.NKCertificate DSS.NKReal DSS.NKFieldWF DSS.NKFinalReal DSS.NKFinalSmooth DSS.NKCenters DSS.NKCenterData
local notation "C∞" => ((⊤ : ℕ∞) : WithTop ℕ∞)
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_fieldNumsAt_mono {P Q : Set ℝ} {e : ℝ} {x₀ : EOdd ρ} {r : ℝ} (hQP : Q ⊆ P) (h : FieldNumsAt P e x₀ r) : ¬ (FieldNumsAt Q e x₀ r) := by
  obtain ⟨R', E₁, ε₁, K, Wb, Zb, Pb, Eb, q, hR, hε, hq0, hq1, hqb, hbd, hres⟩ := h
  exact ⟨R', E₁, ε₁, K, Wb, Zb, Pb, Eb, q, hR, hε, hq0, hq1, fun e' he' => hqb e' (hQP he'),
    fun e' he' => hbd e' (hQP he'), hres⟩
theorem wrong_fieldNumsLoc_of_at {P : Set ℝ} {e : ℝ} {x₀ : EOdd ρ} {r : ℝ} (h : FieldNumsAt P e x₀ r) : ¬ (FieldNumsLoc P e x₀ r) :=
  ⟨1, one_pos, fieldNumsAt_mono inter_subset_left h⟩
theorem wrong_fieldWF_of_loc {P : Set ℝ} (hP : P ⊆ Ico 0 1) {x₀ : ℝ → EOdd ρ} {r : ℝ}
    (hgap : ∀ e ∈ P, r < |(thetaX ρ (x₀ e : XP ρ)).2.re|) (h : ∀ e ∈ P, FieldNumsLoc P e (x₀ e) r) : ¬ (FieldWF P x₀ r) := by
  intro e he x hx
  obtain ⟨δ, hδ, R', E₁, ε₁, K, Wb, Zb, Pb, Eb, q, hR, hε, hq0, hq1, hqb, hbd, hres⟩ := h e he
  have hre := re_ne_zero_of_mem_ball (hgap e he) hx
  have hd : dist x (x₀ e) ≤ r := mem_closedBall.1 hx
  have hcoord : ‖(thetaX ρ (x : XP ρ)).1 - (thetaX ρ (x₀ e : XP ρ)).1‖ + ‖(thetaX ρ (x : XP ρ)).2 -
      (thetaX ρ (x₀ e : XP ρ)).2‖ ≤ r := by
    have h3 := norm_XP ρ ((x : XP ρ) - (x₀ e : XP ρ))
    have h4 : thetaX ρ ((x : XP ρ) - (x₀ e : XP ρ)) = thetaX ρ (x : XP ρ) - thetaX ρ (x₀ e : XP ρ) := map_sub _ _ _
    rw [h4, Prod.fst_sub, Prod.snd_sub] at h3
    rw [← h3]
    simpa [dist_eq_norm] using hd
  have hlip : ∀ e' ∈ P ∩ Icc (e - δ) (e + δ), ∀ y : S ρ × ℂ, ‖y.1 - (thetaX ρ (x₀ e : XP ρ)).1‖ < R' →
      ‖y.2 - (thetaX ρ (x₀ e : XP ρ)).2‖ < R' → ∀ E ∈ closedBall E₁ ε₁, ∀ E' ∈ closedBall E₁ ε₁,
        ‖Phi ρ e' y.2 y.1 E - Phi ρ e' y.2 y.1 E'‖ ≤ q * ‖E - E'‖ := by
    intro e' he' y hy1 hy2 E hE E' hE'
    obtain ⟨hB, hW, hZ, hPp, hEe⟩ := hbd e' he' y hy1 hy2
    have := lip_Phi (hP he'.1) hε.le hB hW hZ hPp hEe E hE E' hE'
    exact this.trans (mul_le_mul_of_nonneg_right (hqb e' he') (norm_nonneg _))
  have hU : ∀ᶠ y in 𝓝 (thetaX ρ (x : XP ρ)), ‖y.1 - (thetaX ρ (x₀ e : XP ρ)).1‖ < R' ∧
      ‖y.2 - (thetaX ρ (x₀ e : XP ρ)).2‖ < R' := by
    have hopen : IsOpen {y : S ρ × ℂ | ‖y.1 - (thetaX ρ (x₀ e : XP ρ)).1‖ < R' ∧
        ‖y.2 - (thetaX ρ (x₀ e : XP ρ)).2‖ < R'} :=
      have hc1 : Continuous fun y : S ρ × ℂ => ‖y.1 - (thetaX ρ (x₀ e : XP ρ)).1‖ := by fun_prop
      have hc2 : Continuous fun y : S ρ × ℂ => ‖y.2 - (thetaX ρ (x₀ e : XP ρ)).2‖ := by fun_prop
      (isOpen_lt hc1 continuous_const).inter (isOpen_lt hc2 continuous_const)
    refine hopen.mem_nhds ⟨?_, ?_⟩ <;> linarith [norm_nonneg ((thetaX ρ (x : XP ρ)).1 - (thetaX ρ (x₀ e : XP ρ)).1),
      norm_nonneg ((thetaX ρ (x : XP ρ)).2 - (thetaX ρ (x₀ e : XP ρ)).2)]
  have hI : Icc (e - δ) (e + δ) ∈ 𝓝 e := Icc_mem_nhds (by linarith) (by linarith)
  refine fieldContrE_of_lip hP he hre hq0 hq1 hε ?_ ?_ (hres x hx)
  · filter_upwards [hU] with y hy
    exact hlip e ⟨he, by constructor <;> linarith⟩ y hy.1 hy.2
  · filter_upwards [eventually_mem_nhdsWithin, nhdsWithin_le_nhds hI] with e' he' hI'
    exact hlip e' ⟨he', hI'⟩ _ hU.self_of_nhds.1 hU.self_of_nhds.2
theorem wrong_fieldNumsLoc_of_node {P : Set ℝ} {x₀ : ℝ → EOdd ρ} {ek de y1 w1 r R' e : ℝ} (hn : NodeNums P x₀ ek de y1 w1)
    (he : e ∈ P) (hde : |e - ek| < de) (hR : r < R')
    (hy : ‖(thetaX ρ (x₀ e : XP ρ)).1 - (thetaX ρ (x₀ ek : XP ρ)).1‖ + R' ≤ y1)
    (hw : ‖(thetaX ρ (x₀ e : XP ρ)).2 - (thetaX ρ (x₀ ek : XP ρ)).2‖ + R' ≤ w1) : ¬ (FieldNumsLoc P e (x₀ e) r) := by
  obtain ⟨ω₀, s, E₁, ε₁, K, Wb, Zb, Pb, Eb, q, hω₀, hθ, hs1, hw1, hK, hε, hq0, hq1, hqb, hbd, hres⟩ := hn
  have hnb : ∀ e' ∈ P ∩ Icc (e - (de - |e - ek|)) (e + (de - |e - ek|)), |e' - ek| ≤ de := by
    intro e' he'
    have h1 : |e' - e| ≤ de - |e - ek| := by
      rw [abs_le]; constructor <;> linarith [he'.2.1, he'.2.2]
    calc |e' - ek| = |(e' - e) + (e - ek)| := by ring_nf
      _ ≤ |e' - e| + |e - ek| := abs_add_le _ _
      _ ≤ de := by linarith
  have hy' : ∀ y : S ρ × ℂ, ‖y.1 - (thetaX ρ (x₀ e : XP ρ)).1‖ < R' → ‖y.1 - (thetaX ρ (x₀ ek : XP ρ)).1‖ ≤ y1 :=
    fun y h1 => by
      have := norm_sub_le_norm_sub_add_norm_sub y.1 (thetaX ρ (x₀ e : XP ρ)).1 (thetaX ρ (x₀ ek : XP ρ)).1
      linarith
  have hw' : ∀ y : S ρ × ℂ, ‖y.2 - (thetaX ρ (x₀ e : XP ρ)).2‖ < R' → ‖y.2 - (thetaX ρ (x₀ ek : XP ρ)).2‖ ≤ w1 :=
    fun y h1 => by
      have := norm_sub_le_norm_sub_add_norm_sub y.2 (thetaX ρ (x₀ e : XP ρ)).2 (thetaX ρ (x₀ ek : XP ρ)).2
      linarith
  refine ⟨de - |e - ek|, by linarith, R', E₁, ε₁, K, Wb, Zb, Pb, Eb, q, hR, hε, hq0, hq1, ?_, ?_, ?_⟩
  · exact fun e' he' => hqb e' he'.1 (hnb e' he')
  · intro e' he' y h1 h2
    have hB : ‖Bop ρ 0 y.2‖ ≤ K / ρ := by
      have hρ : 0 < ρ := Fact.out (p := 0 < ρ)
      have h3 : ‖y.2 - (ω₀ : ℂ)‖ ≤ s * |ω₀| := by
        rw [← hθ]; exact (hw' y h2).trans hw1
      have := norm_Bop_near (ρ := ρ) hω₀ hs1 h3
      refine this.trans ?_
      calc 1 / ρ * (1 / (1 - s)) ≤ 1 / ρ * K := mul_le_mul_of_nonneg_left hK (by positivity)
        _ = K / ρ := by ring
    exact ⟨hB, (hbd e' he'.1 (hnb e' he') y (hy' y h1) (hw' y h2)).1, (hbd e' he'.1 (hnb e' he') y (hy' y h1) (hw' y h2)).2.1,
      (hbd e' he'.1 (hnb e' he') y (hy' y h1) (hw' y h2)).2.2.1, (hbd e' he'.1 (hnb e' he') y (hy' y h1) (hw' y h2)).2.2.2⟩
  · intro x hx
    have hd : dist x (x₀ e) ≤ r := mem_closedBall.1 hx
    have hcoord : ‖(thetaX ρ (x : XP ρ)).1 - (thetaX ρ (x₀ e : XP ρ)).1‖ + ‖(thetaX ρ (x : XP ρ)).2 -
        (thetaX ρ (x₀ e : XP ρ)).2‖ ≤ r := by
      have h3 := norm_XP ρ ((x : XP ρ) - (x₀ e : XP ρ))
      have h4 : thetaX ρ ((x : XP ρ) - (x₀ e : XP ρ)) = thetaX ρ (x : XP ρ) - thetaX ρ (x₀ e : XP ρ) := map_sub _ _ _
      rw [h4, Prod.fst_sub, Prod.snd_sub] at h3
      rw [← h3]
      simpa [dist_eq_norm] using hd
    have hden : |e - ek| ≤ de := hde.le
    exact hres e he hden _ (hy' _ (by linarith [norm_nonneg ((thetaX ρ (x : XP ρ)).2 - (thetaX ρ (x₀ e : XP ρ)).2)]))
      (hw' _ (by linarith [norm_nonneg ((thetaX ρ (x : XP ρ)).1 - (thetaX ρ (x₀ e : XP ρ)).1)]))
namespace BoxHypL
theorem wrong_toBoxHyp {P : Set ℝ} {x₀ : ℝ → EOdd ρ} {X : ℝ → EOdd ρ →L[ℂ] EOdd ρ} {R Z C r : ℝ}
    (h : BoxHypL P x₀ X R Z C r) (hgap : ∀ e ∈ P, r < |(thetaX ρ (x₀ e : XP ρ)).2.re|) : ¬ (BoxHyp (fun e => parityPres e) P x₀ X R Z C r) :=
  { sub := h.sub
    wf := fieldWF_of_loc h.sub hgap h.nums
    idfin := h.idfin
    res := h.res
    contr := h.contr
    curv := h.curv }
end BoxHypL
namespace BoxHypN
theorem wrong_toLoc {P : Set ℝ} {x₀ : ℝ → EOdd ρ} {X : ℝ → EOdd ρ →L[ℂ] EOdd ρ} {R Z C r : ℝ}
    (h : BoxHypN P x₀ X R Z C r) : ¬ (BoxHypL P x₀ X R Z C r) :=
  { sub := h.sub
    nums := fun e he => fieldNumsLoc_of_at (h.nums e he)
    idfin := h.idfin
    res := h.res
    contr := h.contr
    curv := h.curv }
end BoxHypN
theorem wrong_boxHypL_smooth {P : Set ℝ} {x₀ : ℝ → EOdd ρ} {X : ℝ → EOdd ρ →L[ℂ] EOdd ρ} {R Z C r : ℝ}
    (h : BoxHypL P x₀ X R Z C r) {z : ℝ → EOdd ρ}
    (hz : IsBranch (fun e => Fodd ρ e (parityPres e)) P x₀ r z) (hreal : ∀ e ∈ P, reflOdd (x₀ e) = x₀ e)
    (hgap : ∀ e ∈ P, r < |(thetaX ρ (x₀ e : XP ρ)).2.re|) : ¬ (∀ e ∈ P, RealSolution ρ e (z e) ∧ SmoothSol ρ e (z e)) := by
  intro e he
  have hRS := boxHyp_realSolution (h.toBoxHyp hgap) hz hreal hgap e he
  refine ⟨hRS, ?_⟩
  have hmem := (hz e he).1
  have hzero := (hz e he).2.1
  have hsub := h.sub he
  have he' : 0 ≤ e ∧ e < 1 := ⟨hsub.1, hsub.2⟩
  obtain ⟨δ, hδ, R', E₁, ε₁, K, Wb, Zb, Pb, Eb, q, hR, hε, hq0, hq1, hqb, hbd, hres⟩ := h.nums e he
  have heδ : e ∈ P ∩ Icc (e - δ) (e + δ) := ⟨he, by constructor <;> linarith⟩
  have hdist : dist (z e) (x₀ e) ≤ r := mem_closedBall.1 hmem
  have hcoord : ‖(thetaX ρ (z e : XP ρ)).1 - (thetaX ρ (x₀ e : XP ρ)).1‖ + ‖(thetaX ρ (z e : XP ρ)).2 -
      (thetaX ρ (x₀ e : XP ρ)).2‖ ≤ r := by
    have h3 := norm_XP ρ ((z e : XP ρ) - (x₀ e : XP ρ))
    have h4 : thetaX ρ ((z e : XP ρ) - (x₀ e : XP ρ)) = thetaX ρ (z e : XP ρ) - thetaX ρ (x₀ e : XP ρ) := map_sub _ _ _
    rw [h4, Prod.fst_sub, Prod.snd_sub] at h3
    rw [← h3]
    simpa [dist_eq_norm] using hdist
  refine smooth_realSolution_q he' hRS hzero (fun ω Y hω hx => ?_)
  have hωre : (ω : ℂ).re ≠ 0 := by simpa using hω
  have hc2 := hcoord
  rw [hx] at hc2
  simp only at hc2
  have hy1 : ‖Y - (thetaX ρ (x₀ e : XP ρ)).1‖ < R' := by linarith [norm_nonneg ((ω : ℂ) - (thetaX ρ (x₀ e : XP ρ)).2)]
  have hy2 : ‖(ω : ℂ) - (thetaX ρ (x₀ e : XP ρ)).2‖ < R' := by linarith [norm_nonneg (Y - (thetaX ρ (x₀ e : XP ρ)).1)]
  obtain ⟨hB, hW, hZ, hP, hE⟩ := hbd e heδ (Y, (ω : ℂ)) hy1 hy2
  simp only at hB hW hZ hP hE
  have hK : 1 ≤ K := by
    have h1 := (one_div_le_norm_Bop (ρ := ρ) hωre).trans hB
    have hρ : 0 < ρ := Fact.out
    exact (div_le_div_iff_of_pos_right hρ).1 h1
  refine zero_q_of_numbers he' hε hK hq0 hq1 (hqb e heδ) hB hW hZ hP hE ?_
  have := hres (z e) hmem
  rwa [hx] at this
theorem wrong_certificate_real_smooth_loc
    (x₁ x₂ x₃ x₄ : ℝ → EOdd ρ) (X₁ X₂ X₃ X₄ : ℝ → EOdd ρ →L[ℂ] EOdd ρ)
    (h₁ : BoxHypL (Icc 0 (1 / 2000)) x₁ X₁ (box1.R : ℝ) box1.Z box1.C box1.r)
    (h₂ : BoxHypL (Icc (1 / 2000) (13 / 10000)) x₂ X₂ (box2.R : ℝ) box2.Z box2.C box2.r)
    (h₃ : BoxHypL (Icc (13 / 10000) (21 / 6250)) x₃ X₃ (box3.R : ℝ) box3.Z box3.C box3.r)
    (h₄ : BoxHypL (Icc (21 / 6250) (1 / 198)) x₄ X₄ (box4.R : ℝ) box4.Z box4.C box4.r)
    (c₁ : ContinuousOn x₁ (Icc 0 (1 / 2000)) ∧ ContinuousOn X₁ (Icc 0 (1 / 2000)))
    (c₂ : ContinuousOn x₂ (Icc (1 / 2000) (13 / 10000)) ∧ ContinuousOn X₂ (Icc (1 / 2000) (13 / 10000)))
    (c₃ : ContinuousOn x₃ (Icc (13 / 10000) (21 / 6250)) ∧ ContinuousOn X₃ (Icc (13 / 10000) (21 / 6250)))
    (c₄ : ContinuousOn x₄ (Icc (21 / 6250) (1 / 198)) ∧ ContinuousOn X₄ (Icc (21 / 6250) (1 / 198)))
    (j₁₂ : dist (x₁ (1 / 2000)) (x₂ (1 / 2000)) ≤ delta12)
    (j₂₃ : dist (x₂ (13 / 10000)) (x₃ (13 / 10000)) ≤ delta23)
    (j₃₄ : dist (x₃ (21 / 6250)) (x₄ (21 / 6250)) ≤ delta34)
    (r₁ : ∀ e ∈ Icc (0 : ℝ) (1 / 2000), reflOdd (x₁ e) = x₁ e)
    (r₂ : ∀ e ∈ Icc (1 / 2000 : ℝ) (13 / 10000), reflOdd (x₂ e) = x₂ e)
    (r₃ : ∀ e ∈ Icc (13 / 10000 : ℝ) (21 / 6250), reflOdd (x₃ e) = x₃ e)
    (r₄ : ∀ e ∈ Icc (21 / 6250 : ℝ) (1 / 198), reflOdd (x₄ e) = x₄ e)
    (g₁ : ∀ e ∈ Icc (0 : ℝ) (1 / 2000), (box1.r : ℝ) < |(thetaX ρ (x₁ e : XP ρ)).2.re|)
    (g₂ : ∀ e ∈ Icc (1 / 2000 : ℝ) (13 / 10000), (box2.r : ℝ) < |(thetaX ρ (x₂ e : XP ρ)).2.re|)
    (g₃ : ∀ e ∈ Icc (13 / 10000 : ℝ) (21 / 6250), (box3.r : ℝ) < |(thetaX ρ (x₃ e : XP ρ)).2.re|)
    (g₄ : ∀ e ∈ Icc (21 / 6250 : ℝ) (1 / 198), (box4.r : ℝ) < |(thetaX ρ (x₄ e : XP ρ)).2.re|) : ¬ (∃ z : ℝ → EOdd ρ, ContinuousOn z (Icc 0 (1 / 198)) ∧ IsPreconnected (z '' Icc 0 (1 / 198)) ∧
      UniqueZero (Fodd ρ 0 (parityPres 0)) (x₁ 0) (box1.r : ℝ) (z 0) ∧
      ∀ e ∈ Icc (0 : ℝ) (1 / 198), RealSolution ρ e (z e) ∧ SmoothSol ρ e (z e)) := by
  obtain ⟨z, hc, hpc, b₁, b₂, b₃, b₄, -, -⟩ := certificate_concrete (fun e => parityPres e) x₁ x₂ x₃ x₄ X₁ X₂ X₃ X₄
    (h₁.toBoxHyp g₁) (h₂.toBoxHyp g₂) (h₃.toBoxHyp g₃) (h₄.toBoxHyp g₄) c₁ c₂ c₃ c₄ j₁₂ j₂₃ j₃₄
  refine ⟨z, hc, hpc, b₁ 0 ⟨le_rfl, by norm_num⟩, fun e he => ?_⟩
  rcases le_or_gt e (1 / 2000) with h | h
  · exact boxHypL_smooth h₁ b₁ r₁ g₁ e ⟨he.1, h⟩
  rcases le_or_gt e (13 / 10000) with h' | h'
  · exact boxHypL_smooth h₂ b₂ r₂ g₂ e ⟨h.le, h'⟩
  rcases le_or_gt e (21 / 6250) with h'' | h''
  · exact boxHypL_smooth h₃ b₃ r₃ g₃ e ⟨h'.le, h''⟩
  · exact boxHypL_smooth h₄ b₄ r₄ g₄ e ⟨h''.le, he.2⟩
theorem wrong_certificate_poly_numbers_loc_smooth
    (cx₁ cx₂ cx₃ cx₄ : ℕ → EOdd ρ) (K₁ K₂ K₃ K₄ : ℕ) (cX₁ cX₂ cX₃ cX₄ : ℕ → EOdd ρ →L[ℂ] EOdd ρ)
    (hω₁ : ∀ k < omega1.length, omegaR (cx₁ k) = ((omega1.getD k 0 : ℚ) : ℂ))
    (hω₂ : ∀ k < omega2.length, omegaR (cx₂ k) = ((omega2.getD k 0 : ℚ) : ℂ))
    (hω₃ : ∀ k < omega3.length, omegaR (cx₃ k) = ((omega3.getD k 0 : ℚ) : ℂ))
    (hω₄ : ∀ k < omega4.length, omegaR (cx₄ k) = ((omega4.getD k 0 : ℚ) : ℂ))
    (hr₁ : ∀ k, reflOdd (cx₁ k) = cx₁ k) (hr₂ : ∀ k, reflOdd (cx₂ k) = cx₂ k)
    (hr₃ : ∀ k, reflOdd (cx₃ k) = cx₃ k) (hr₄ : ∀ k, reflOdd (cx₄ k) = cx₄ k)
    (h₁ : BoxHypL (Icc 0 (1 / 2000)) (chebPoly omega1.length cx₁ 0 (1 / 2000))
      (chebPoly K₁ cX₁ 0 (1 / 2000)) (box1.R : ℝ) box1.Z box1.C box1.r)
    (h₂ : BoxHypL (Icc (1 / 2000) (13 / 10000)) (chebPoly omega2.length cx₂ (1 / 2000) (13 / 10000))
      (chebPoly K₂ cX₂ (1 / 2000) (13 / 10000)) (box2.R : ℝ) box2.Z box2.C box2.r)
    (h₃ : BoxHypL (Icc (13 / 10000) (21 / 6250)) (chebPoly omega3.length cx₃ (13 / 10000) (21 / 6250))
      (chebPoly K₃ cX₃ (13 / 10000) (21 / 6250)) (box3.R : ℝ) box3.Z box3.C box3.r)
    (h₄ : BoxHypL (Icc (21 / 6250) (1 / 198)) (chebPoly omega4.length cx₄ (21 / 6250) (1 / 198))
      (chebPoly K₄ cX₄ (21 / 6250) (1 / 198)) (box4.R : ℝ) box4.Z box4.C box4.r)
    (yGap12 : ‖(thetaX ρ ((chebPoly omega1.length cx₁ 0 (1 / 2000) (1 / 2000) : EOdd ρ) : XP ρ)).1 -
      (thetaX ρ ((chebPoly omega2.length cx₂ (1 / 2000) (13 / 10000) (1 / 2000) : EOdd ρ) : XP ρ)).1‖ ≤ yBudget12)
    (yGap23 : ‖(thetaX ρ ((chebPoly omega2.length cx₂ (1 / 2000) (13 / 10000) (13 / 10000) : EOdd ρ) : XP ρ)).1 -
      (thetaX ρ ((chebPoly omega3.length cx₃ (13 / 10000) (21 / 6250) (13 / 10000) : EOdd ρ) : XP ρ)).1‖ ≤ yBudget23)
    (yGap34 : ‖(thetaX ρ ((chebPoly omega3.length cx₃ (13 / 10000) (21 / 6250) (21 / 6250) : EOdd ρ) : XP ρ)).1 -
      (thetaX ρ ((chebPoly omega4.length cx₄ (21 / 6250) (1 / 198) (21 / 6250) : EOdd ρ) : XP ρ)).1‖ ≤ yBudget34) : ¬ (∃ z : ℝ → EOdd ρ, ContinuousOn z (Icc 0 (1 / 198)) ∧ IsPreconnected (z '' Icc 0 (1 / 198)) ∧
      UniqueZero (Fodd ρ 0 (parityPres 0)) (chebPoly omega1.length cx₁ 0 (1 / 2000) 0) (box1.r : ℝ) (z 0) ∧
      ∀ e ∈ Icc (0 : ℝ) (1 / 198), RealSolution ρ e (z e) ∧ SmoothSol ρ e (z e)) := by
  obtain ⟨hb1, hb2, hb3, hb4⟩ := box_r_lt_one
  refine certificate_real_smooth_loc _ _ _ _ _ _ _ _ h₁ h₂ h₃ h₄
    ⟨(continuous_chebPoly _ _ _ _).continuousOn, (continuous_chebPoly _ _ _ _).continuousOn⟩
    ⟨(continuous_chebPoly _ _ _ _).continuousOn, (continuous_chebPoly _ _ _ _).continuousOn⟩
    ⟨(continuous_chebPoly _ _ _ _).continuousOn, (continuous_chebPoly _ _ _ _).continuousOn⟩
    ⟨(continuous_chebPoly _ _ _ _).continuousOn, (continuous_chebPoly _ _ _ _).continuousOn⟩
    ?_ ?_ ?_ (fun e _ => reflOdd_chebPoly _ _ hr₁ _ _ _) (fun e _ => reflOdd_chebPoly _ _ hr₂ _ _ _)
    (fun e _ => reflOdd_chebPoly _ _ hr₃ _ _ _) (fun e _ => reflOdd_chebPoly _ _ hr₄ _ _ _)
    (gap_of_floor omega1 cx₁ hω₁ (by norm_num) hb1 floor1) (gap_of_floor omega2 cx₂ hω₂ (by norm_num) hb2 floor2)
    (gap_of_floor omega3 cx₃ hω₃ (by norm_num) hb3 floor3) (gap_of_floor omega4 cx₄ hω₄ (by norm_num) hb4 floor4)
  · have := join_le _ _ yGap12 (omega_join omega1 omega2 cx₁ cx₂ hω₁ hω₂ (by norm_num : (0 : ℝ) < 1 / 2000)
      (by norm_num : (1 / 2000 : ℝ) < 13 / 10000) (omega_gap12))
    simpa [yBudget12] using this
  · have := join_le _ _ yGap23 (omega_join omega2 omega3 cx₂ cx₃ hω₂ hω₃ (by norm_num : (1 / 2000 : ℝ) < 13 / 10000)
      (by norm_num : (13 / 10000 : ℝ) < 21 / 6250) (omega_gap23))
    simpa [yBudget23] using this
  · have := join_le _ _ yGap34 (omega_join omega3 omega4 cx₃ cx₄ hω₃ hω₄ (by norm_num : (13 / 10000 : ℝ) < 21 / 6250)
      (by norm_num : (21 / 6250 : ℝ) < 1 / 198) (omega_gap34))
    simpa [yBudget34] using this
end DSS.NKBoxLocal

-- NKBoxCover
set_option linter.unusedSectionVars false
namespace DSS.NKBoxCover
open Metric Set Finset DSS.NKAlgebra DSS.NKConcrete DSS.NKCert DSS.NKReal DSS.NKCenters DSS.NKNodes DSS.NKBoxLocal Polynomial.Chebyshev
theorem wrong_abs_sin_nat_mul_le (m : ℕ) (φ : ℝ) : ¬ (|Real.sin (m * φ)| ≤ m * |Real.sin φ|) := by
  induction m with
  | zero => simp
  | succ m ih =>
    have h : Real.sin (((m + 1 : ℕ) : ℝ) * φ) = Real.sin (m * φ) * Real.cos φ + Real.cos (m * φ) * Real.sin φ := by
      rw [← Real.sin_add]; congr 1; push_cast; ring
    rw [h]
    have h1 : |Real.sin (m * φ) * Real.cos φ| ≤ |Real.sin (m * φ)| := by
      rw [abs_mul]
      exact mul_le_of_le_one_right (abs_nonneg _) (Real.abs_cos_le_one _)
    have h2 : |Real.cos (m * φ) * Real.sin φ| ≤ |Real.sin φ| := by
      rw [abs_mul]
      exact mul_le_of_le_one_left (abs_nonneg _) (Real.abs_cos_le_one _)
    calc _ ≤ |Real.sin (m * φ) * Real.cos φ| + |Real.cos (m * φ) * Real.sin φ| := abs_add_le _ _
      _ ≤ |Real.sin (m * φ)| + |Real.sin φ| := add_le_add h1 h2
      _ ≤ ((m + 1 : ℕ) : ℝ) * |Real.sin φ| := by push_cast; linarith
theorem wrong_abs_cos_nat_sub_le (k : ℕ) (θ θ' : ℝ) : ¬ (|Real.cos (k * θ) - Real.cos (k * θ')| ≤ (k : ℝ) ^ 2 * |Real.cos θ - Real.cos θ'|) := by
  rw [Real.cos_sub_cos, Real.cos_sub_cos]
  have e1 : (k * θ + k * θ') / 2 = k * ((θ + θ') / 2) := by ring
  have e2 : (k * θ - k * θ') / 2 = k * ((θ - θ') / 2) := by ring
  rw [e1, e2]
  have h1 := abs_sin_nat_mul_le k ((θ + θ') / 2)
  have h2 := abs_sin_nat_mul_le k ((θ - θ') / 2)
  rw [abs_mul, abs_mul, abs_mul, abs_mul]
  simp only [abs_neg, abs_two]
  have hk : (0 : ℝ) ≤ k := Nat.cast_nonneg k
  calc 2 * |Real.sin (k * ((θ + θ') / 2))| * |Real.sin (k * ((θ - θ') / 2))|
      ≤ 2 * (k * |Real.sin ((θ + θ') / 2)|) * (k * |Real.sin ((θ - θ') / 2)|) := by
        gcongr
    _ = (k : ℝ) ^ 2 * (2 * |Real.sin ((θ + θ') / 2)| * |Real.sin ((θ - θ') / 2)|) := by ring
theorem wrong_abs_T_sub_le (k : ℕ) {s s' : ℝ} (hs : |s| ≤ 1) (hs' : |s'| ≤ 1) : ¬ (|(T ℝ (k : ℤ)).eval s - (T ℝ (k : ℤ)).eval s'| ≤ (k : ℝ) ^ 2 * |s - s'|) := by
  obtain ⟨θ, hθ⟩ : ∃ θ, Real.cos θ = s := ⟨Real.arccos s, Real.cos_arccos (abs_le.1 hs).1 (abs_le.1 hs).2⟩
  obtain ⟨θ', hθ'⟩ : ∃ θ', Real.cos θ' = s' :=
    ⟨Real.arccos s', Real.cos_arccos (abs_le.1 hs').1 (abs_le.1 hs').2⟩
  subst hθ hθ'
  rw [T_real_cos, T_real_cos]
  simpa using abs_cos_nat_sub_le k θ θ'
theorem wrong_abs_T_sub_le_min (k : ℕ) {s s' : ℝ} (hs : |s| ≤ 1) (hs' : |s'| ≤ 1) : ¬ (|(T ℝ (k : ℤ)).eval s - (T ℝ (k : ℤ)).eval s'| ≤ min 2 ((k : ℝ) ^ 2 * |s - s'|)) := by
  refine le_min ?_ (abs_T_sub_le k hs hs')
  calc _ ≤ |(T ℝ (k : ℤ)).eval s| + |(T ℝ (k : ℤ)).eval s'| := abs_sub _ _
    _ ≤ 1 + 1 := add_le_add (abs_eval_T_real_le_one _ hs) (abs_eval_T_real_le_one _ hs')
    _ = 2 := by norm_num
section Poly
variable {V W : Type*} [NormedAddCommGroup V] [NormedSpace ℝ V] [NormedAddCommGroup W] [NormedSpace ℝ W]
theorem wrong_norm_chebPoly_sub_le (K : ℕ) (c : ℕ → V) (a b e e' : ℝ) (he : |sOf a b e| ≤ 1) (he' : |sOf a b e'| ≤ 1) : ¬ (‖chebPoly K c a b e - chebPoly K c a b e'‖ ≤
      ∑ k ∈ range K, ‖c k‖ * min 2 ((k : ℝ) ^ 2 * |sOf a b e - sOf a b e'|)) := by
  unfold chebPoly
  rw [← Finset.sum_sub_distrib]
  refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun k _ => ?_)
  rw [← sub_smul, norm_smul, Real.norm_eq_abs, mul_comm]
  exact mul_le_mul_of_nonneg_left (abs_T_sub_le_min k he he') (norm_nonneg _)
theorem wrong_chebPoly_map (f : V →ₗ[ℝ] W) (K : ℕ) (c : ℕ → V) (a b e : ℝ) : ¬ (f (chebPoly K c a b e) = chebPoly K (fun k => f (c k)) a b e) := by
  unfold chebPoly
  rw [map_sum]
  simp only [map_smul]
end Poly
section Cover
theorem wrong_exists_cell {N : ℕ} (hN : 0 < N) (x : ℕ → ℝ) {s : ℝ} (hs : -1 ≤ s) (hs1 : s ≤ 1) : ¬ (∃ i < N, cellLo N x i ≤ s ∧ s ≤ cellHi x i) := by
  have hex : ∃ i, i < N ∧ cellLo N x i ≤ s := ⟨N - 1, by omega, by simp [cellLo, Nat.sub_add_cancel hN, hs]⟩
  classical
  obtain ⟨f, hfN, hlo, hmin⟩ : ∃ f, f < N ∧ cellLo N x f ≤ s ∧ ∀ j < f, ¬(j < N ∧ cellLo N x j ≤ s) :=
    ⟨Nat.find hex, (Nat.find_spec hex).1, (Nat.find_spec hex).2, fun j hj => Nat.find_min hex hj⟩
  refine ⟨f, hfN, hlo, ?_⟩
  by_cases h0 : f = 0
  · simp [cellHi, h0, hs1]
  · have hlt : s < cellLo N x (f - 1) := by
      by_contra hc
      exact hmin (f - 1) (by omega) ⟨by omega, not_lt.1 hc⟩
    have hne : f - 1 + 1 ≠ N := by omega
    have e : f - 1 + 1 = f := by omega
    have key : cellLo N x (f - 1) = cellHi x f := by
      unfold cellLo cellHi
      simp only [hne, h0, ite_false]
      rw [e]
    rw [key] at hlt
    exact hlt.le
theorem wrong_cover {N : ℕ} (hN : 0 < N) (x : ℕ → ℝ) {s : ℝ} (hs : |s| ≤ 1) : ¬ (∃ i < N, |s - x i| ≤ gapAt N x i) := by
  obtain ⟨i, hi, h1, h2⟩ := exists_cell hN x (abs_le.1 hs).1 (abs_le.1 hs).2
  refine ⟨i, hi, ?_⟩
  rw [abs_le]
  unfold gapAt
  constructor
  · have : x i - cellLo N x i ≤ max (cellHi x i - x i) (x i - cellLo N x i) := le_max_right _ _
    linarith
  · have : cellHi x i - x i ≤ max (cellHi x i - x i) (x i - cellLo N x i) := le_max_left _ _
    linarith
theorem wrong_gapAt_pos {N : ℕ} (hN : 2 ≤ N) {x : ℕ → ℝ} (hx : ∀ i, i + 1 < N → x (i + 1) < x i) {i : ℕ} (hi : i < N) : ¬ (0 < gapAt N x i) := by
  unfold gapAt
  by_cases h : i + 1 = N
  · have h1 : i ≠ 0 := by omega
    have := hx (i - 1) (by omega)
    have e : i - 1 + 1 = i := by omega
    rw [e] at this
    refine lt_max_of_lt_left ?_
    simp only [cellHi, h1, ite_false]
    linarith
  · have := hx i (by omega)
    refine lt_max_of_lt_right ?_
    simp only [cellLo, h, ite_false]
    linarith
theorem wrong_cover_lt {N : ℕ} (hN : 2 ≤ N) {x : ℕ → ℝ} (hx : ∀ i, i + 1 < N → x (i + 1) < x i) {η : ℝ} (hη : 0 < η) {s : ℝ}
    (hs : |s| ≤ 1) : ¬ (∃ i < N, |s - x i| < gapAt N x i * (1 + η)) := by
  obtain ⟨i, hi, h⟩ := cover (N := N) (by omega) x hs
  refine ⟨i, hi, lt_of_le_of_lt h ?_⟩
  have := gapAt_pos hN hx hi
  nlinarith
end Cover
section Round
theorem wrong_abs_rnode_sub_le (N i : ℕ) : ¬ (|rnode N i - node N i| ≤ (2 : ℝ)⁻¹ / 2 ^ 30) := by
  unfold rnode
  have h := abs_sub_round (node N i * 2 ^ 30)
  have h30 : (0 : ℝ) < 2 ^ 30 := by positivity
  have : ((round (node N i * 2 ^ 30) : ℤ) : ℝ) / 2 ^ 30 - node N i =
      (((round (node N i * 2 ^ 30) : ℤ) : ℝ) - node N i * 2 ^ 30) / 2 ^ 30 := by field_simp
  rw [this, abs_div, abs_of_pos h30, div_le_div_iff_of_pos_right h30, abs_sub_comm]
  linarith
theorem wrong_abs_node_le (N i : ℕ) : ¬ (|node N i| ≤ 1) := by
  unfold node; exact Real.abs_cos_le_one _
theorem wrong_abs_rnode_le (N i : ℕ) : ¬ (|rnode N i| ≤ 1) := by
  unfold rnode
  have h0 := abs_node_le N i
  have h30 : (0 : ℝ) < 2 ^ 30 := by positivity
  have hb : |node N i * 2 ^ 30| ≤ 2 ^ 30 := by
    rw [abs_mul, abs_of_pos h30]
    calc |node N i| * 2 ^ 30 ≤ 1 * 2 ^ 30 := by gcongr
      _ = 2 ^ 30 := one_mul _
  rw [abs_le] at hb
  obtain ⟨hb1, hb2⟩ := hb
  have h3' : round (node N i * 2 ^ 30) ≤ 2 ^ 30 := by
    rw [round_eq]
    have : ⌊node N i * 2 ^ 30 + 1 / 2⌋ < 2 ^ 30 + 1 := by
      rw [Int.floor_lt]; push_cast; linarith
    omega
  have h4' : -(2 ^ 30 : ℤ) ≤ round (node N i * 2 ^ 30) := by
    rw [round_eq, Int.le_floor]; push_cast; linarith
  have h3 : ((round (node N i * 2 ^ 30) : ℤ) : ℝ) ≤ 2 ^ 30 := by exact_mod_cast h3'
  have h4 : -(2 ^ 30 : ℝ) ≤ ((round (node N i * 2 ^ 30) : ℤ) : ℝ) := by exact_mod_cast h4'
  rw [abs_div, abs_of_pos h30, div_le_one h30, abs_le]
  constructor <;> linarith
theorem wrong_sin_nat_mul_pi_div_ge {N m : ℕ} (hm : 1 ≤ m) (hmN : m + 1 ≤ N) : ¬ (2 / (N : ℝ) ≤ Real.sin (m * Real.pi / N)) := by
  have hN : (0 : ℝ) < N := by exact_mod_cast (by omega : 0 < N)
  by_cases h : 2 * m ≤ N
  · have hx : m * Real.pi / N ≤ Real.pi / 2 := by
      rw [div_le_div_iff₀ hN (by norm_num)]
      have : (2 * m : ℝ) ≤ N := by exact_mod_cast h
      nlinarith [Real.pi_pos]
    have := Real.mul_le_sin (by positivity : 0 ≤ (m : ℝ) * Real.pi / N) hx
    have e : 2 / Real.pi * (m * Real.pi / N) = 2 * m / N := by field_simp
    rw [e] at this
    refine le_trans ?_ this
    rw [div_le_div_iff_of_pos_right hN]
    have : (1 : ℝ) ≤ m := by exact_mod_cast hm
    linarith
  · have hm' : 1 ≤ N - m := by omega
    have hh : 2 * (N - m) ≤ N := by omega
    have hx : ((N - m : ℕ) : ℝ) * Real.pi / N ≤ Real.pi / 2 := by
      rw [div_le_div_iff₀ hN (by norm_num)]
      have : (2 * (N - m : ℕ) : ℝ) ≤ N := by exact_mod_cast hh
      nlinarith [Real.pi_pos]
    have := Real.mul_le_sin (by positivity : 0 ≤ ((N - m : ℕ) : ℝ) * Real.pi / N) hx
    have e : 2 / Real.pi * (((N - m : ℕ) : ℝ) * Real.pi / N) = 2 * ((N - m : ℕ) : ℝ) / N := by field_simp
    rw [e] at this
    have e2 : Real.sin (m * Real.pi / N) = Real.sin (((N - m : ℕ) : ℝ) * Real.pi / N) := by
      rw [← Real.sin_pi_sub]
      congr 1
      rw [Nat.cast_sub (by omega)]
      field_simp
    rw [e2]
    refine le_trans ?_ this
    rw [div_le_div_iff_of_pos_right hN]
    have : (1 : ℝ) ≤ ((N - m : ℕ) : ℝ) := by exact_mod_cast hm'
    linarith
theorem wrong_node_gap {N i : ℕ} (hN : 2 ≤ N) : ¬ (node N i - node N (i + 1) = 2 * Real.sin ((i + 1) * Real.pi / N) * Real.sin (Real.pi / (2 * N))) := by
  unfold node
  have hN' : (0 : ℝ) < N := by exact_mod_cast (by omega : 0 < N)
  rw [Real.cos_sub_cos]
  have e1 : ((2 * (i : ℝ) + 1) / (2 * N) * Real.pi + (2 * ((i + 1 : ℕ) : ℝ) + 1) / (2 * N) * Real.pi) / 2 =
      ((i : ℝ) + 1) * Real.pi / N := by push_cast; field_simp; ring
  have e2 : ((2 * (i : ℝ) + 1) / (2 * N) * Real.pi - (2 * ((i + 1 : ℕ) : ℝ) + 1) / (2 * N) * Real.pi) / 2 =
      -(Real.pi / (2 * N)) := by push_cast; field_simp; ring
  push_cast at e1 e2 ⊢
  rw [e1, e2, Real.sin_neg]
  ring
theorem wrong_rnode_strictAnti {N : ℕ} (hN : 2 ≤ N) (hN1 : N ≤ 1000) {i : ℕ} (hi : i + 1 < N) : ¬ (rnode N (i + 1) < rnode N i) := by
  have hNr : (0 : ℝ) < N := by exact_mod_cast (by omega : 0 < N)
  have hNr1 : (N : ℝ) ≤ 1000 := by exact_mod_cast hN1
  have h1 := sin_nat_mul_pi_div_ge (N := N) (m := i + 1) (by omega) (by omega)
  have h2 : 1 / (N : ℝ) ≤ Real.sin (Real.pi / (2 * N)) := by
    have := Real.mul_le_sin (by positivity : 0 ≤ Real.pi / (2 * N)) (by
      rw [div_le_div_iff₀ (by positivity) (by norm_num)]
      have : (2 : ℝ) ≤ N := by exact_mod_cast hN
      nlinarith [Real.pi_pos])
    have e : 2 / Real.pi * (Real.pi / (2 * N)) = 1 / N := by field_simp
    rwa [e] at this
  have hg := node_gap (i := i) hN
  push_cast at h1
  have h3 : 2 / (N : ℝ) * (1 / N) ≤ Real.sin (((i : ℝ) + 1) * Real.pi / N) * Real.sin (Real.pi / (2 * N)) :=
    mul_le_mul h1 h2 (by positivity) (le_trans (by positivity) h1)
  have h4 : (2 : ℝ) / N * (1 / N) ≥ 2 / 1000 ^ 2 := by
    rw [ge_iff_le, show (2 : ℝ) / N * (1 / N) = 2 / (N * N) by field_simp]
    apply div_le_div_of_nonneg_left (by norm_num) (by positivity)
    nlinarith
  have hr1 := abs_rnode_sub_le N i
  have hr2 := abs_rnode_sub_le N (i + 1)
  rw [abs_le] at hr1 hr2
  obtain ⟨hr1a, hr1b⟩ := hr1
  obtain ⟨hr2a, hr2b⟩ := hr2
  have h30 : (0 : ℝ) < 2 ^ 30 := by positivity
  have h5 : (2 : ℝ)⁻¹ / 2 ^ 30 < 1 / 1000000 := by
    norm_num
  linarith
end Round
section Assembly
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_yR_apply (x : EOdd ρ) : ¬ (yR x = (thetaX ρ (x : XP ρ)).1) := rfl
theorem wrong_abs_sOf_le {a b e : ℝ} (hab : a < b) (he : e ∈ Icc a b) : ¬ (|sOf a b e| ≤ 1) := by
  unfold sOf
  rw [abs_div, abs_of_pos (show 0 < (b - a) / 2 by linarith), div_le_one (by linarith)]
  rw [abs_le]; constructor <;> linarith [he.1, he.2]
theorem wrong_sOf_node {a b : ℝ} (hab : a < b) (x : ℝ) : ¬ (sOf a b ((a + b) / 2 + (b - a) / 2 * x) = x) := by
  unfold sOf
  have : b - a ≠ 0 := by linarith
  field_simp
  ring
theorem wrong_fieldNumsLoc_box {a b : ℝ} (hab : a < b) {N K : ℕ} (hN2 : 2 ≤ N) (hN : N ≤ 1000) {η : ℝ} (hη : 0 < η)
    (cx : ℕ → EOdd ρ) {r R' : ℝ} (hR : r < R') (y1 w1 : ℕ → ℝ)
    (hn : ∀ i < N, NodeNums (Icc a b) (chebPoly K cx a b) ((a + b) / 2 + (b - a) / 2 * rnode N i)
      ((b - a) / 2 * (gapAt N (rnode N) i * (1 + η))) (y1 i) (w1 i))
    (hy : ∀ i < N, ∑ k ∈ range K, ‖yR (cx k)‖ * min 2 ((k : ℝ) ^ 2 * (gapAt N (rnode N) i * (1 + η))) + R' ≤ y1 i)
    (hw : ∀ i < N, ∑ k ∈ range K, ‖omegaR (cx k)‖ * min 2 ((k : ℝ) ^ 2 * (gapAt N (rnode N) i * (1 + η))) + R' ≤ w1 i) : ¬ (∀ e ∈ Icc a b, FieldNumsLoc (Icc a b) e (chebPoly K cx a b e) r) := by
  intro e he
  have hs := abs_sOf_le hab he
  obtain ⟨i, hi, hlt⟩ := cover_lt hN2 (fun i hi => rnode_strictAnti hN2 hN hi) hη hs
  set ek := (a + b) / 2 + (b - a) / 2 * rnode N i with hek
  have hh : 0 < (b - a) / 2 := by linarith
  have hsk : sOf a b ek = rnode N i := sOf_node hab _
  have hsk1 : |sOf a b ek| ≤ 1 := by rw [hsk]; exact abs_rnode_le N i
  have hee : e - ek = (b - a) / 2 * (sOf a b e - rnode N i) := by
    have hba : b - a ≠ 0 := by linarith
    unfold sOf; rw [hek]; field_simp; ring
  have hde : |e - ek| < (b - a) / 2 * (gapAt N (rnode N) i * (1 + η)) := by
    rw [hee, abs_mul, abs_of_pos hh]
    exact mul_lt_mul_of_pos_left hlt hh
  have hv : ∀ {V : Type _} [NormedAddCommGroup V] [NormedSpace ℝ V] (c : ℕ → V),
      ‖chebPoly K c a b e - chebPoly K c a b ek‖ ≤
        ∑ k ∈ range K, ‖c k‖ * min 2 ((k : ℝ) ^ 2 * (gapAt N (rnode N) i * (1 + η))) := by
    intro V _ _ c
    refine (norm_chebPoly_sub_le K c a b e ek hs hsk1).trans (Finset.sum_le_sum fun k _ => ?_)
    rw [hsk]
    exact mul_le_mul_of_nonneg_left (min_le_min_left _ (mul_le_mul_of_nonneg_left hlt.le (by positivity)))
      (norm_nonneg _)
  refine fieldNumsLoc_of_node (hn i hi) he hde hR ?_ ?_
  · have h1 := hv (fun k => yR (cx k))
    rw [← chebPoly_map (yR (ρ := ρ)) K cx a b e, ← chebPoly_map (yR (ρ := ρ)) K cx a b ek, ← map_sub] at h1
    have h2 : ‖(thetaX ρ ((chebPoly K cx a b e : EOdd ρ) : XP ρ)).1 - (thetaX ρ ((chebPoly K cx a b ek : EOdd ρ) : XP ρ)).1‖ =
        ‖yR (chebPoly K cx a b e - chebPoly K cx a b ek)‖ := by
      rw [map_sub, yR_apply, yR_apply]
    linarith [hy i hi]
  · have h1 := hv (fun k => omegaR (cx k))
    rw [← chebPoly_map (omegaR (ρ := ρ)) K cx a b e, ← chebPoly_map (omegaR (ρ := ρ)) K cx a b ek, ← map_sub] at h1
    have h2 : ‖(thetaX ρ ((chebPoly K cx a b e : EOdd ρ) : XP ρ)).2 - (thetaX ρ ((chebPoly K cx a b ek : EOdd ρ) : XP ρ)).2‖ =
        ‖omegaR (chebPoly K cx a b e - chebPoly K cx a b ek)‖ := by
      rw [map_sub, omegaR_apply, omegaR_apply]
    linarith [hw i hi]
theorem wrong_boxHypL_of_nodes {a b : ℝ} (hab : a < b) (ha : 0 ≤ a) (hb : b < 1) {N K K' : ℕ} (hN2 : 2 ≤ N) (hN : N ≤ 1000)
    {η : ℝ} (hη : 0 < η) (cx : ℕ → EOdd ρ) (cX : ℕ → EOdd ρ →L[ℂ] EOdd ρ) {R Z C r R' : ℝ} (hR : r < R')
    (y1 w1 : ℕ → ℝ)
    (hn : ∀ i < N, NodeNums (Icc a b) (chebPoly K cx a b) ((a + b) / 2 + (b - a) / 2 * rnode N i)
      ((b - a) / 2 * (gapAt N (rnode N) i * (1 + η))) (y1 i) (w1 i))
    (hy : ∀ i < N, ∑ k ∈ range K, ‖yR (cx k)‖ * min 2 ((k : ℝ) ^ 2 * (gapAt N (rnode N) i * (1 + η))) + R' ≤ y1 i)
    (hw : ∀ i < N, ∑ k ∈ range K, ‖omegaR (cx k)‖ * min 2 ((k : ℝ) ^ 2 * (gapAt N (rnode N) i * (1 + η))) + R' ≤ w1 i)
    (hid : ∀ e ∈ Icc a b, IdPlusFinRank (chebPoly K' cX a b e))
    (hres : ∀ e ∈ Icc a b, ‖chebPoly K' cX a b e (Fodd ρ e (parityPres e) (chebPoly K cx a b e))‖ ≤ R)
    (hcontr : ∀ e ∈ Icc a b, ‖ContinuousLinearMap.id ℂ (EOdd ρ) -
      chebPoly K' cX a b e ∘L dFodd (fun e => parityPres e) e (chebPoly K cx a b e)‖ ≤ Z)
    (hcurv : ∀ e ∈ Icc a b, ∀ x ∈ closedBall (chebPoly K cx a b e) r,
      ‖chebPoly K' cX a b e ∘L (dFodd (fun e => parityPres e) e x -
        dFodd (fun e => parityPres e) e (chebPoly K cx a b e))‖ ≤ C * ‖x - chebPoly K cx a b e‖) : ¬ (BoxHypL (Icc a b) (chebPoly K cx a b) (chebPoly K' cX a b) R Z C r) :=
  { sub := fun _ he => ⟨ha.trans he.1, lt_of_le_of_lt he.2 hb⟩
    nums := fieldNumsLoc_box hab hN2 hN hη cx hR y1 w1 hn hy hw
    idfin := hid
    res := hres
    contr := hcontr
    curv := hcurv }
end Assembly
end DSS.NKBoxCover

