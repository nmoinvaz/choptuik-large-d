import DSS.NKFinalSmooth

/-!
# Numbers that hold near a node (proof/A_all.md §7; proof/FORMAL.md row 76; #1329)

`NKFieldWF.FieldNumsAt P e x₀ r` asks its norms for every `e' ∈ P` of the whole box. The program computes them at a node `e_k`
for `|e' − e_k| ≤ de` and `Y` within `y1` of the node's center (`nk_box.py` `sample`, `grow`). Here:

* `FieldNumsLoc P e x₀ r`: `FieldNumsAt` for the `e'` of `P` within some `δ > 0` of `e`; all that `FieldWF` needs
  (`fieldWF_of_loc`), since `FieldContrE` looks at `e'` near `e` only.
* `NodeNums`: the numbers of one node, with `e'` within `de` of the node and `(Y, ω)` within `y1`, `w1` of the node's center;
  `‖B(ω)‖ ≤ K/ρ` is not a hypothesis: it follows from `w1 ≤ s |ω₀|` and `1/(1 − s) ≤ K` (`norm_Bop_near`).
* `fieldNumsLoc_of_node`: a node, an `e` strictly inside its neighborhood and a center that moves by at most `y1 − R'`, `w1 − R'`
  between `e` and the node give `FieldNumsLoc` at `e`.
* `BoxHypL`: `BoxHypN` with `FieldNumsLoc`; `boxHypL_smooth` and `certificate_poly_numbers_loc_smooth` restate the certificate.

What stays a hypothesis: the numbers of `NodeNums` at each node (the program's `grow`).
-/

set_option linter.unusedSectionVars false

namespace DSS.NKBoxLocal

open Metric Set Filter Topology DSS.NKAlgebra DSS.NKConcrete DSS.NKCert DSS.NKBox DSS.NKStored DSS.NKNumbers
  DSS.NKCertificate DSS.NKReal DSS.NKFieldWF DSS.NKFinalReal DSS.NKFinalSmooth DSS.NKCenters DSS.NKCenterData

local notation "C∞" => ((⊤ : ℕ∞) : WithTop ℕ∞)

variable {ρ : ℝ} [Fact (0 < ρ)]

/-- `FieldNumsAt` with the `e'` restricted to a neighborhood of `e`. -/
def FieldNumsLoc (P : Set ℝ) (e : ℝ) (x₀ : EOdd ρ) (r : ℝ) : Prop :=
  ∃ δ > 0, FieldNumsAt (P ∩ Icc (e - δ) (e + δ)) e x₀ r

theorem fieldNumsAt_mono {P Q : Set ℝ} {e : ℝ} {x₀ : EOdd ρ} {r : ℝ} (hQP : Q ⊆ P) (h : FieldNumsAt P e x₀ r) :
    FieldNumsAt Q e x₀ r := by
  obtain ⟨R', E₁, ε₁, K, Wb, Zb, Pb, Eb, q, hR, hε, hq0, hq1, hqb, hbd, hres⟩ := h
  exact ⟨R', E₁, ε₁, K, Wb, Zb, Pb, Eb, q, hR, hε, hq0, hq1, fun e' he' => hqb e' (hQP he'),
    fun e' he' => hbd e' (hQP he'), hres⟩

theorem fieldNumsLoc_of_at {P : Set ℝ} {e : ℝ} {x₀ : EOdd ρ} {r : ℝ} (h : FieldNumsAt P e x₀ r) :
    FieldNumsLoc P e x₀ r :=
  ⟨1, one_pos, fieldNumsAt_mono inter_subset_left h⟩

/-- **`FieldWF` from numbers near each `e`** (`fieldWF_of_numbers` with `FieldNumsLoc`). -/
theorem fieldWF_of_loc {P : Set ℝ} (hP : P ⊆ Ico 0 1) {x₀ : ℝ → EOdd ρ} {r : ℝ}
    (hgap : ∀ e ∈ P, r < |(thetaX ρ (x₀ e : XP ρ)).2.re|) (h : ∀ e ∈ P, FieldNumsLoc P e (x₀ e) r) :
    FieldWF P x₀ r := by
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

/-- **The numbers of one node** `ek` of a box `P` with center `x₀`: for every `e' ∈ P` with `|e' − ek| ≤ de` and every
`(Y, ω)` with `‖Y − Y_k‖ ≤ y1`, `|ω − ω_k| ≤ w1` (`(Y_k, ω_k)` the center at the node, `ω_k` real), bounds `Wb, Zb, Pb, Eb` of
`‖W‖, ‖Z‖, ‖P‖, ‖E‖` on the ball `closedBall E₁ ε₁`, `qb ≤ q < 1`, and the residual of `E₁` below `(1 − q) ε₁`. The program's
`grow` (nk_point.py:167) computes them with `y1 = Σ‖Y_m‖ min(2, m² gap)`, `de = h · gap`. `K` bounds `‖B(ω)‖ ρ` through
`w1 ≤ s |ω_k|`, `1/(1 − s) ≤ K`. -/
def NodeNums (P : Set ℝ) (x₀ : ℝ → EOdd ρ) (ek de y1 w1 : ℝ) : Prop :=
  ∃ (ω₀ : ℝ) (s : ℝ) (E₁ : S ρ) (ε₁ K Wb Zb Pb Eb q : ℝ), ω₀ ≠ 0 ∧ (thetaX ρ (x₀ ek : XP ρ)).2 = (ω₀ : ℂ) ∧
    s < 1 ∧ w1 ≤ s * |ω₀| ∧ 1 / (1 - s) ≤ K ∧ 0 < ε₁ ∧ 0 ≤ q ∧ q < 1 ∧
    (∀ e' ∈ P, |e' - ek| ≤ de → qb ρ e' K Wb Zb Pb Eb ε₁ ≤ q) ∧
    (∀ e' ∈ P, |e' - ek| ≤ de → ∀ y : S ρ × ℂ, ‖y.1 - (thetaX ρ (x₀ ek : XP ρ)).1‖ ≤ y1 →
      ‖y.2 - (thetaX ρ (x₀ ek : XP ρ)).2‖ ≤ w1 →
        (∀ E ∈ closedBall E₁ ε₁, ‖Wof ρ y.1 E‖ ≤ Wb) ∧ (∀ E ∈ closedBall E₁ ε₁, ‖Zof ρ y.2 y.1 E‖ ≤ Zb) ∧
          (∀ E ∈ closedBall E₁ ε₁, ‖Pof ρ e' y.2 y.1 E‖ ≤ Pb) ∧ (∀ E ∈ closedBall E₁ ε₁, ‖E‖ ≤ Eb)) ∧
    (∀ e' ∈ P, |e' - ek| ≤ de → ∀ y : S ρ × ℂ, ‖y.1 - (thetaX ρ (x₀ ek : XP ρ)).1‖ ≤ y1 →
      ‖y.2 - (thetaX ρ (x₀ ek : XP ρ)).2‖ ≤ w1 → ‖Phi ρ e' y.2 y.1 E₁ - E₁‖ < (1 - q) * ε₁)

/-- **One node gives `FieldNumsLoc` at every `e` strictly inside its neighborhood**: `|e − ek| < de`, the center at `e` is within
`y1 − R'`, `w1 − R'` of the center at the node (`R' > r`). -/
theorem fieldNumsLoc_of_node {P : Set ℝ} {x₀ : ℝ → EOdd ρ} {ek de y1 w1 r R' e : ℝ} (hn : NodeNums P x₀ ek de y1 w1)
    (he : e ∈ P) (hde : |e - ek| < de) (hR : r < R')
    (hy : ‖(thetaX ρ (x₀ e : XP ρ)).1 - (thetaX ρ (x₀ ek : XP ρ)).1‖ + R' ≤ y1)
    (hw : ‖(thetaX ρ (x₀ e : XP ρ)).2 - (thetaX ρ (x₀ ek : XP ρ)).2‖ + R' ≤ w1) :
    FieldNumsLoc P e (x₀ e) r := by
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

/-- `BoxHypN` with `FieldNumsLoc`: the numbers are asked near each `e` only. -/
structure BoxHypL (P : Set ℝ) (x₀ : ℝ → EOdd ρ) (X : ℝ → EOdd ρ →L[ℂ] EOdd ρ) (R Z C r : ℝ) : Prop where
  sub : P ⊆ Set.Ico 0 1
  nums : ∀ e ∈ P, FieldNumsLoc P e (x₀ e) r
  idfin : ∀ e ∈ P, IdPlusFinRank (X e)
  res : ∀ e ∈ P, ‖X e (Fodd ρ e (parityPres e) (x₀ e))‖ ≤ R
  contr : ∀ e ∈ P, ‖ContinuousLinearMap.id ℂ (EOdd ρ) - X e ∘L dFodd (fun e => parityPres e) e (x₀ e)‖ ≤ Z
  curv : ∀ e ∈ P, ∀ x ∈ closedBall (x₀ e) r,
    ‖X e ∘L (dFodd (fun e => parityPres e) e x - dFodd (fun e => parityPres e) e (x₀ e))‖ ≤ C * ‖x - x₀ e‖

theorem BoxHypL.toBoxHyp {P : Set ℝ} {x₀ : ℝ → EOdd ρ} {X : ℝ → EOdd ρ →L[ℂ] EOdd ρ} {R Z C r : ℝ}
    (h : BoxHypL P x₀ X R Z C r) (hgap : ∀ e ∈ P, r < |(thetaX ρ (x₀ e : XP ρ)).2.re|) :
    BoxHyp (fun e => parityPres e) P x₀ X R Z C r :=
  { sub := h.sub
    wf := fieldWF_of_loc h.sub hgap h.nums
    idfin := h.idfin
    res := h.res
    contr := h.contr
    curv := h.curv }

theorem BoxHypN.toLoc {P : Set ℝ} {x₀ : ℝ → EOdd ρ} {X : ℝ → EOdd ρ →L[ℂ] EOdd ρ} {R Z C r : ℝ}
    (h : BoxHypN P x₀ X R Z C r) : BoxHypL P x₀ X R Z C r :=
  { sub := h.sub
    nums := fun e he => fieldNumsLoc_of_at (h.nums e he)
    idfin := h.idfin
    res := h.res
    contr := h.contr
    curv := h.curv }

/-- **Every zero of a box branch is a smooth real solution.** -/
theorem boxHypL_smooth {P : Set ℝ} {x₀ : ℝ → EOdd ρ} {X : ℝ → EOdd ρ →L[ℂ] EOdd ρ} {R Z C r : ℝ}
    (h : BoxHypL P x₀ X R Z C r) {z : ℝ → EOdd ρ}
    (hz : IsBranch (fun e => Fodd ρ e (parityPres e)) P x₀ r z) (hreal : ∀ e ∈ P, reflOdd (x₀ e) = x₀ e)
    (hgap : ∀ e ∈ P, r < |(thetaX ρ (x₀ e : XP ρ)).2.re|) : ∀ e ∈ P, RealSolution ρ e (z e) ∧ SmoothSol ρ e (z e) := by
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

/-- **The certificate with smooth solutions**: `NKReal.certificate_real` for `BoxHypL`, and every solution `C^∞` in `(u, θ)`. -/
theorem certificate_real_smooth_loc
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
    (g₄ : ∀ e ∈ Icc (21 / 6250 : ℝ) (1 / 198), (box4.r : ℝ) < |(thetaX ρ (x₄ e : XP ρ)).2.re|) :
    ∃ z : ℝ → EOdd ρ, ContinuousOn z (Icc 0 (1 / 198)) ∧ IsPreconnected (z '' Icc 0 (1 / 198)) ∧
      UniqueZero (Fodd ρ 0 (parityPres 0)) (x₁ 0) (box1.r : ℝ) (z 0) ∧
      ∀ e ∈ Icc (0 : ℝ) (1 / 198), RealSolution ρ e (z e) ∧ SmoothSol ρ e (z e) := by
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

/-- **The certificate for every real `D ≥ 200` and `D = ∞` with polynomial centers, real zeros, `FieldWF` from numbers, and every solution
`C^∞` in `(u, θ)`**: `NKFinalReal.certificate_poly_numbers` with `SmoothSol` added to its conclusion. -/
theorem certificate_poly_numbers_loc_smooth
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
      (thetaX ρ ((chebPoly omega4.length cx₄ (21 / 6250) (1 / 198) (21 / 6250) : EOdd ρ) : XP ρ)).1‖ ≤ yBudget34) :
    ∃ z : ℝ → EOdd ρ, ContinuousOn z (Icc 0 (1 / 198)) ∧ IsPreconnected (z '' Icc 0 (1 / 198)) ∧
      UniqueZero (Fodd ρ 0 (parityPres 0)) (chebPoly omega1.length cx₁ 0 (1 / 2000) 0) (box1.r : ℝ) (z 0) ∧
      ∀ e ∈ Icc (0 : ℝ) (1 / 198), RealSolution ρ e (z e) ∧ SmoothSol ρ e (z e) := by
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
