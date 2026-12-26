import DSS.StripDiagDecay
import DSS.StripDiagUniq
import DSS.StripDiagInst

/-!
# The coefficients `a_i` on Ω₁ and the solution `f_1` on all of it (#1329, leandiag)

The same as `StripDiagInst.lean` for Ω₁ itself, with no conjugation: Ω₁ in the closed slit strip `−Mπ ≤ Im ω ≤ Lπ` is
`OmD R (Mπ) (Lπ)`.  The inverse of `ω` there is `Z1R`: `Zst` for `Re ω ≤ −R` and `Zup` for `Re ω > −R`, where `Im ω ≥ 0`.

* `Z1R_continuousOn`, `Z1R_ai_bound`: continuity and `|a_i| ≤ 1/32`, with `Wup_ai_bound` for `Re ω > −R` and Lemma 1 in the
  strip, extended to the two boundary lines by approach from inside, for `Re ω ≤ −R`.
* `f1_solution`: the solution `f_1` of the note's step 2 on all of Ω₁, with the same properties as `cone_solution` for `f_c`.
-/

set_option autoImplicit false

namespace DSS.Strip

open Set Filter Topology Metric
open scoped ComplexConjugate

/-- The inverse of `ω` on Ω₁. -/
noncomputable def Z1R (M L R : ℝ) (ω : ℂ) : ℂ := if ω.re ≤ -R then Zst M L ω else Zup M L ω

theorem OmD_isClosed (R m l : ℝ) : IsClosed (OmD R m l) := by
  unfold OmD
  simp only [setOf_and, setOf_or]
  refine (isClosed_le continuous_const Complex.continuous_im).inter
    ((isClosed_le Complex.continuous_im continuous_const).inter
      ((isClosed_le continuous_const Complex.continuous_im).union
        ((isClosed_le (Complex.continuous_re.sub Complex.continuous_im) continuous_const).union
          ((isClosed_le continuous_const Complex.continuous_im).inter
            (isClosed_le continuous_const Complex.continuous_re)))))

theorem Zup_eq_Zst (M L : ℝ) (hM : 0 < M) (hL : 0 < L) {w : ℂ} (h1 : w ∈ Yup L) (h2 : w ∈ Yst M L) :
    Zup M L w = Zst M L w := by
  have hinj := omegaML_injOn_Dset M L hM hL (Ici 1) (fun x hx => by have := hx.out; linarith)
    (Fre_strictMonoOn_Ici M L hM hL).injOn
  have e1 := (Zup_package M L hM hL).2.1 w h1
  have e2 := (Zst_package M L hM hL).2.1 w h2
  have hmem2 : Zst M L w ∈ Dset M L (Ici 1) := Dset_mono M L (empty_subset _) e2.2.2.2.2
  exact hinj e1.2.2.2.2 hmem2 (by rw [e1.2.1, e2.2.1])

theorem Om_re_le (R M L : ℝ) (hR : 0 < R) {ω : ℂ} (hω : ω ∈ OmD R (M * π) (L * π)) (hre : ω.re ≤ -R) :
    ω ∈ Yst M L := by
  obtain ⟨h1, h2, -⟩ := hω
  exact ⟨by linarith, h2, fun h => by linarith [h.2]⟩

theorem Om_re_ge (R M L : ℝ) (hR : 0 < R) {ω : ℂ} (hω : ω ∈ OmD R (M * π) (L * π)) (hre : -R ≤ ω.re) :
    ω ∈ Yup L := by
  obtain ⟨h1, h2, h3⟩ := hω
  have hy : 0 ≤ ω.im := by
    rcases h3 with h | h | h
    · linarith
    · linarith
    · exact h.1
  refine ⟨hy, h2, fun h => ?_⟩
  rcases h3 with h' | h' | h'
  · rw [h] at h'; simp at h'; linarith
  · rw [h] at h'; simp at h'; linarith
  · rw [h] at h'; simp at h'; linarith [h'.2]

theorem Z1R_continuousOn (M L R : ℝ) (hM : 0 < M) (hL : 0 < L) (hR : 0 < R) :
    ContinuousOn (Z1R M L R) (OmD R (M * π) (L * π)) := by
  have hcl := OmD_isClosed R (M * π) (L * π)
  have hs : IsClosed (OmD R (M * π) (L * π) ∩ {ω : ℂ | ω.re ≤ -R}) :=
    hcl.inter (isClosed_le Complex.continuous_re continuous_const)
  have ht : IsClosed (OmD R (M * π) (L * π) ∩ {ω : ℂ | -R ≤ ω.re}) :=
    hcl.inter (isClosed_le continuous_const Complex.continuous_re)
  have hU : OmD R (M * π) (L * π) =
      (OmD R (M * π) (L * π) ∩ {ω : ℂ | ω.re ≤ -R}) ∪ (OmD R (M * π) (L * π) ∩ {ω : ℂ | -R ≤ ω.re}) := by
    ext ω
    simp only [mem_union, mem_inter_iff, mem_setOf_eq]
    constructor
    · intro h; rcases le_total ω.re (-R) with h' | h'
      · exact Or.inl ⟨h, h'⟩
      · exact Or.inr ⟨h, h'⟩
    · rintro (h | h) <;> exact h.1
  rw [hU]
  refine ContinuousOn.union_of_isClosed ?_ ?_ hs ht
  · refine ((Zst_package M L hM hL).1.mono (fun ω hω => Om_re_le R M L hR hω.1 hω.2)).congr (fun ω hω => ?_)
    simp [Z1R, hω.2]
  · refine ((Zup_package M L hM hL).1.mono (fun ω hω => Om_re_ge R M L hR hω.1 hω.2)).congr (fun ω hω => ?_)
    by_cases h : ω.re ≤ -R
    · simp only [Z1R, if_pos h]
      exact (Zup_eq_Zst M L hM hL (Om_re_ge R M L hR hω.1 hω.2) (Om_re_le R M L hR hω.1 h)).symm
    · simp [Z1R, h]

theorem Z1R_ne_one (M L R : ℝ) (hM : 0 < M) (hL : 0 < L) (hR : 0 < R) {ω : ℂ}
    (hω : ω ∈ OmD R (M * π) (L * π)) : Z1R M L R ω - 1 ≠ 0 := by
  by_cases h : ω.re ≤ -R
  · simp only [Z1R, if_pos h]
    exact Zst_ne_one M L hM hL (Om_re_le R M L hR hω h)
  · simp only [Z1R, if_neg h]
    exact Zup_ne_one M L hM hL (Om_re_ge R M L hR hω (not_le.1 h).le)

theorem st_ai_bound_om (M L R : ℝ) (hM : 0 < M) (hL : 0 < L) (hR : 128 ≤ R) (hRL : R ≤ L) (hRM : R ≤ M) :
    ∀ ω ∈ OmD R (M * π) (L * π), ω.re ≤ -R → ‖aOne M L (Zst M L ω)‖ ≤ 4 / min (-ω.re) ((M + L) * π / 2) ∧
      ‖aTwo M L (Zst M L ω)‖ ≤ 4 / min (-ω.re) ((M + L) * π / 2) ∧
      ‖aThree L (Zst M L ω)‖ ≤ 4 / min (-ω.re) ((M + L) * π / 2) := by
  have hR0 : 0 < R := by linarith
  have hπ := Real.pi_gt_three
  have hMπ : 2 * R ≤ M * π := by nlinarith
  have hLπ : 2 * R ≤ L * π := by nlinarith
  intro ω hω h
  have hS := st_ai_bound_d M L R hM hL hR0 (by linarith) (by linarith)
    (OmD R (M * π) (L * π) ∩ {ω : ℂ | ω.re ≤ -R}) (fun ω hω => Om_re_le R M L hR0 hω.1 hω.2)
    (fun ω hω => by linarith [hω.2])
    (fun ω hω hb k => by
      have hi := approach_im ω 1 R k
      have hr := approach_re ω 1 R k
      have h1' := approach_pos R hR0 k
      have h2' := approach_le R hR0 k
      obtain ⟨⟨a1, a2, a3⟩, a4⟩ := hω
      have hd2 : ω.re - ω.im ≤ -2 * R := by
        rcases a3 with h' | h' | h'
        · exfalso; linarith [hb]
        · exact h'
        · exfalso; linarith [h'.1, hb]
      refine ⟨⟨?_, ?_, Or.inr (Or.inl ?_)⟩, ?_⟩
      · rw [hi]; linarith
      · rw [hi]; linarith
      · rw [hr, hi]; linarith
      · show (approach ω 1 R k).re ≤ -R
        rw [hr]; exact a4)
    (fun ω hω ht k => by
      have hi := approach_im ω (-1) R k
      have hr := approach_re ω (-1) R k
      have h1' := approach_pos R hR0 k
      have h2' := approach_le R hR0 k
      refine ⟨⟨?_, ?_, Or.inl ?_⟩, ?_⟩
      · rw [hi]; linarith [ht]
      · rw [hi]; linarith [ht]
      · rw [hi]; linarith [ht]
      · show (approach ω (-1) R k).re ≤ -R
        rw [hr]; exact hω.2)
    ω ⟨hω, h⟩
  exact hS

theorem Z1R_ai_bound (M L R : ℝ) (hM : 0 < M) (hL : 0 < L) (hR : 128 ≤ R) (hRL : R ≤ L) (hRM : R ≤ M) :
    ∀ ω ∈ OmD R (M * π) (L * π), ‖aOne M L (Z1R M L R ω)‖ ≤ 1 / 32 ∧ ‖aTwo M L (Z1R M L R ω)‖ ≤ 1 / 32 ∧
      ‖aThree L (Z1R M L R ω)‖ ≤ 1 / 32 := by
  have hR0 : 0 < R := by linarith
  have hπ := Real.pi_gt_three
  have hMπ : 2 * R ≤ M * π := by nlinarith
  have hLπ : 2 * R ≤ L * π := by nlinarith
  intro ω hω
  by_cases h : ω.re ≤ -R
  · simp only [Z1R, if_pos h]
    have hS := st_ai_bound_om M L R hM hL hR hRL hRM ω hω h
    have hmin : (128 : ℝ) ≤ min (-ω.re) ((M + L) * π / 2) := le_min (by linarith) (by nlinarith)
    have h4 : 4 / min (-ω.re) ((M + L) * π / 2) ≤ 1 / 32 := by
      rw [div_le_div_iff₀ (by linarith) (by norm_num)]; linarith
    exact ⟨hS.1.trans h4, hS.2.1.trans h4, hS.2.2.trans h4⟩
  · simp only [Z1R, if_neg h]
    have hWup : ω ∈ Wup R L := by
      obtain ⟨h1, h2, h3⟩ := hω
      push Not at h
      rcases h3 with h' | h' | h'
      · exact Or.inl ⟨h', h2⟩
      · exact Or.inl ⟨by linarith, h2⟩
      · by_cases hy : R < ω.im
        · exact Or.inl ⟨hy.le, h2⟩
        · exact Or.inr ⟨h'.1, not_lt.1 hy, h'.2⟩
    exact Wup_ai_bound M L R hM hL hR hRL hRM ω hWup

theorem OiD_strip (R M L : ℝ) (hR : 0 < R) {ω : ℂ} (hω : ω ∈ OiD R (M * π) (L * π)) : ω ∈ stripSet M L := by
  obtain ⟨h1, h2, h3⟩ := hω
  refine ⟨⟨by linarith, h2⟩, fun h => ?_⟩
  rcases h3 with h' | h' | h'
  · linarith [h.1]
  · linarith [h.1, h.2]
  · linarith [h.1, h'.1]

theorem Z1R_eq_Zst (M L R : ℝ) (hM : 0 < M) (hL : 0 < L) (hR : 0 < R) {ω : ℂ}
    (hω : ω ∈ OiD R (M * π) (L * π)) : Z1R M L R ω = Zst M L ω := by
  by_cases h : ω.re ≤ -R
  · simp [Z1R, h]
  · simp only [Z1R, if_neg h]
    have hS := OiD_strip R M L hR hω
    exact Zup_eq_Zst M L hM hL (Om_re_ge R M L hR (OiD_subset R _ _ hω) (not_le.1 h).le)
      ⟨hS.1.1.le, hS.1.2.le, hS.2⟩

theorem a1_continuousOn (M L R : ℝ) (hM : 0 < M) (hL : 0 < L) (hR : 0 < R) :
    ContinuousOn (fun ω => aOne M L (Z1R M L R ω)) (OmD R (M * π) (L * π)) ∧
      ContinuousOn (fun ω => aTwo M L (Z1R M L R ω)) (OmD R (M * π) (L * π)) ∧
      ContinuousOn (fun ω => aThree L (Z1R M L R ω)) (OmD R (M * π) (L * π)) :=
  ai_continuousOn M L hL (Z1R M L R) _ (Z1R_continuousOn M L R hM hL hR)
    (fun ω hω => Z1R_ne_one M L R hM hL hR hω)

theorem a1_differentiableOn (M L R : ℝ) (hM : 0 < M) (hL : 0 < L) (hR : 0 < R) :
    DifferentiableOn ℂ (fun ω => aOne M L (Z1R M L R ω)) (OiD R (M * π) (L * π)) ∧
      DifferentiableOn ℂ (fun ω => aTwo M L (Z1R M L R ω)) (OiD R (M * π) (L * π)) ∧
      DifferentiableOn ℂ (fun ω => aThree L (Z1R M L R ω)) (OiD R (M * π) (L * π)) := by
  have hY : ∀ ω ∈ OiD R (M * π) (L * π), ω ∈ Yst M L := fun ω hω =>
    ⟨(OiD_strip R M L hR hω).1.1.le, (OiD_strip R M L hR hω).1.2.le, (OiD_strip R M L hR hω).2⟩
  have hZ : DifferentiableOn ℂ (Zst M L) (OiD R (M * π) (L * π)) :=
    ((Zst_package M L hM hL).2.2).mono (fun ω hω => ⟨OiD_strip R M L hR hω, hY ω hω⟩)
  have hd := ai_differentiableOn M L hL (Zst M L) _ hZ (fun ω hω => Zst_ne_one M L hM hL (hY ω hω))
  refine ⟨hd.1.congr (fun ω hω => ?_), hd.2.1.congr (fun ω hω => ?_), hd.2.2.congr (fun ω hω => ?_)⟩ <;>
    simp only [Z1R_eq_Zst M L R hM hL hR hω]

theorem a1_real (M L R : ℝ) (hM : 0 < M) (hL : 0 < L) (hR : 0 < R) {ω : ℂ}
    (hω : ω ∈ OmD R (M * π) (L * π)) (him : ω.im = L * π) :
    (aOne M L (Z1R M L R ω)).im = 0 ∧ (aTwo M L (Z1R M L R ω)).im = 0 ∧ (aThree L (Z1R M L R ω)).im = 0 := by
  have hreal : (Z1R M L R ω).im = 0 := by
    by_cases h : ω.re ≤ -R
    · simp only [Z1R, if_pos h]
      obtain ⟨x, -, hx⟩ := (boundary_values M L hM hL).1 ω (Om_re_le R M L hR hω h) him
      rw [hx]; simp
    · simp only [Z1R, if_neg h]
      have hY := Om_re_ge R M L hR hω (not_le.1 h).le
      refine ((Zup_package M L hM hL).2.1 _ hY).2.2.2.1 ?_
      intro hS
      have := hS.1.2
      rw [him] at this
      exact lt_irrefl _ this
  exact ai_real M L hreal

/-- The fixed point on Ω₁ for the coefficients `a_i(ζ(ω))`. -/
theorem f1_solution_data (M L R : ℝ) (hM : 0 < M) (hL : 0 < L) (hR : 128 ≤ R) (hRL : R ≤ L) (hRM : R ≤ M) :
    ∃ (hW : DiagInv R (OmD R (M * π) (L * π))) (e : OmD R (M * π) (L * π) →ᵇ ℂ), ‖e‖ ≤ 1 / 2 ∧
      (∀ ω, e ω = TopD R (OmD R (M * π) (L * π)) hW (fun z => aOne M L (Z1R M L R z))
        (fun z => aTwo M L (Z1R M L R z)) (fun z => aThree L (Z1R M L R z)) e ω) ∧
      (∀ e' : OmD R (M * π) (L * π) →ᵇ ℂ, ‖e'‖ ≤ 1 / 2 →
        (∀ ω, e' ω = TopD R (OmD R (M * π) (L * π)) hW (fun z => aOne M L (Z1R M L R z))
          (fun z => aTwo M L (Z1R M L R z)) (fun z => aThree L (Z1R M L R z)) e' ω) → e' = e) ∧
      DifferentiableOn ℂ (extW (OmD R (M * π) (L * π)) e) (OiD R (M * π) (L * π)) ∧
      (∀ ω ∈ OiD R (M * π) (L * π), HasDerivAt (extW (OmD R (M * π) (L * π)) e)
        (extW (OmD R (M * π) (L * π)) e ω + bfun (aOne M L (Z1R M L R ω)) (aTwo M L (Z1R M L R ω))
          (aThree L (Z1R M L R ω)) (extW (OmD R (M * π) (L * π)) e ω)) ω) ∧
      (∀ ω : OmD R (M * π) (L * π), ω.1.im = L * π → (e ω).im = 0) ∧
      (∀ ω : OmD R (M * π) (L * π), ω.1.re ≤ -2 * R → |ω.1.im| ≤ |ω.1.re| →
        ‖e ω‖ ≤ 200 / min ‖ω.1‖ ((M + L) * π / 2)) ∧
      (∀ e' : ℂ → ℂ, ContinuousOn e' (OmD R (M * π) (L * π)) → (∀ ω ∈ OmD R (M * π) (L * π), ‖e' ω‖ ≤ 1 / 2) →
        (∀ ω ∈ OiD R (M * π) (L * π), HasDerivAt e' (e' ω + bfun (aOne M L (Z1R M L R ω))
          (aTwo M L (Z1R M L R ω)) (aThree L (Z1R M L R ω)) (e' ω)) ω) →
        ∀ ω ∈ OmD R (M * π) (L * π), e' ω = extW (OmD R (M * π) (L * π)) e ω) := by
  have hR0 : 0 < R := by linarith
  have hπ := Real.pi_gt_three
  have hMπ : 2 * R ≤ M * π := by nlinarith
  have hLπ : 2 * R ≤ L * π := by nlinarith
  have hW : DiagInv R (OmD R (M * π) (L * π)) :=
    diagInv_OmD R (M * π) (L * π) hR0 (by linarith) (by positivity)
  obtain ⟨hc1, hc2, hc3⟩ := a1_continuousOn M L R hM hL hR0
  obtain ⟨hd1, hd2, hd3⟩ := a1_differentiableOn M L R hM hL hR0
  have hb := Z1R_ai_bound M L R hM hL hR hRL hRM
  obtain ⟨e, hn, hf, hu, hdiff, hode⟩ := diag_main R (M * π) (L * π) hR0 (by linarith) (by positivity) hW
    _ _ _ hc1 hc2 hc3 hd1 hd2 hd3 (fun ω hω => (hb ω hω).1) (fun ω hω => (hb ω hω).2.1)
    (fun ω hω => (hb ω hω).2.2)
  refine ⟨hW, e, hn, hf, hu, hdiff, hode, ?_, ?_, ?_⟩
  · exact diag_real R (OmD R (M * π) (L * π)) hW _ _ _ hc1 hc2 hc3
      (fun ω hω => (hb ω hω).1) (fun ω hω => (hb ω hω).2.1) (fun ω hω => (hb ω hω).2.2) (L * π)
      (fun ω hω him => by
        unfold tauR
        refine max_eq_left ((min_le_left _ _).trans ?_)
        rw [him]; linarith)
      (fun ω hω him => (a1_real M L R hM hL hR0 hω him).1)
      (fun ω hω him => (a1_real M L R hM hL hR0 hω him).2.1)
      (fun ω hω him => (a1_real M L R hM hL hR0 hω him).2.2) e hn hf
  · have hD0 : (128 : ℝ) ≤ (M + L) * π / 2 := by nlinarith
    intro ω hx hy
    exact diag_decay R (M * π) (L * π) hR hW _ _ _ hc1 hc2 hc3
      (fun ω hω => (hb ω hω).1) (fun ω hω => (hb ω hω).2.1) (fun ω hω => (hb ω hω).2.2) ((M + L) * π / 2) hD0
      (fun s hs hre => by
        have := st_ai_bound_om M L R hM hL hR hRL hRM s hs hre
        simp only [Z1R, if_pos hre]
        exact this) e hn hf ω hx hy
  · intro e' hc hbd hd
    exact diag_unique R (M * π) (L * π) hR0 (by linarith) (by positivity) hW _ _ _ hc1 hc2 hc3
      (fun ω hω => (hb ω hω).1) (fun ω hω => (hb ω hω).2.1) (fun ω hω => (hb ω hω).2.2) e hn hf e' hc hbd hd

end DSS.Strip
