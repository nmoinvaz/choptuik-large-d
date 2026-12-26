import DSS.StripDiagStep3

/-!
#1329 leandiag: mutated statements of `DSS/StripDiagDecay.lean`, `DSS/StripDiagUniq.lean`, `DSS/StripDiagInst.lean`, `DSS/StripDiagInst1.lean`, `DSS/StripDiagStep3.lean` (proof/FORMAL.md rows 91 to 93).
This file must NOT compile. From `lean/`:

    lake env lean review/MustFail_leandiag_3.lean     -- exit 1, with 53 errors

Each `wrong_x`, declared in the namespace of the library's `x`, is its statement changed so that it is false or
unprovable (a changed constant, a dropped hypothesis), or, for a helper lemma, its conclusion with a false conjunct
`0 = 1` added. The proof is `apply x <;> assumption`, which cannot close it, so every break fails for that reason and
not because a name is unknown. Made by `review/gen_leandiag.py`.
-/

set_option autoImplicit false

namespace DSS.Strip
open Real Set Filter Topology Metric MeasureTheory BoundedContinuousFunction
open DSS.EchoFreeContract (bfun)
open scoped ComplexConjugate Interval

theorem wrong_pathPt_re (R : ℝ) (ω : ℂ) (t : ℝ) :
    ((pathPt R ω t).re = ω.re + max t 0) ∧ (0 : ℕ) = 1 := by
  apply pathPt_re <;> assumption

theorem wrong_integral_exp_neg_le_one (u : ℝ) (hu : 0 ≤ u) :
    (∫ t in (0 : ℝ)..u, Real.exp (-t) ≤ 1) ∧ (0 : ℕ) = 1 := by
  apply integral_exp_neg_le_one <;> assumption

theorem wrong_diag_decay (R m l : ℝ) (hR : 128 ≤ R) (hW : DiagInv R (OmD R m l)) (a1 a2 a3 : ℂ → ℂ)
    (h1 : ContinuousOn a1 (OmD R m l)) (h2 : ContinuousOn a2 (OmD R m l)) (h3 : ContinuousOn a3 (OmD R m l))
    (hb1 : ∀ ω ∈ OmD R m l, ‖a1 ω‖ ≤ 1 / 32) (hb2 : ∀ ω ∈ OmD R m l, ‖a2 ω‖ ≤ 1 / 32)
    (hb3 : ∀ ω ∈ OmD R m l, ‖a3 ω‖ ≤ 1 / 32) (D₀ : ℝ) (hD₀ : 128 ≤ D₀)
    (hA : ∀ s ∈ OmD R m l, s.re ≤ -R → ‖a1 s‖ ≤ 4 / min (-s.re) D₀ ∧ ‖a2 s‖ ≤ 4 / min (-s.re) D₀ ∧
      ‖a3 s‖ ≤ 4 / min (-s.re) D₀)
    (e : OmD R m l →ᵇ ℂ) (hn : ‖e‖ ≤ 1 / 2) (hf : ∀ ω, e ω = TopD R (OmD R m l) hW a1 a2 a3 e ω) :
    ∀ ω : OmD R m l, ω.1.re ≤ -2 * R → |ω.1.im| ≤ |ω.1.re| → ‖e ω‖ ≤ 100 / min ‖ω.1‖ D₀ := by
  apply diag_decay <;> assumption

theorem wrong_OmD_subset_closure (R m l : ℝ) (hR : 0 < R) (hRl : R < l) (hm : 0 < m) :
    (OmD R m l ⊆ closure (OiD R m l)) ∧ (0 : ℕ) = 1 := by
  apply OmD_subset_closure <;> assumption

theorem wrong_tauR_line (R : ℝ) {ω : ℂ} (h : ω.im = R) :
    (tauR R ω = 0) ∧ (0 : ℕ) = 1 := by
  apply tauR_line <;> assumption

theorem wrong_UhorD_inv (R l : ℝ) :
    (∀ z ∈ UhorD R l, ∀ t : ℝ, 0 ≤ t → z + (t : ℂ) ∈ UhorD R l) ∧ (0 : ℕ) = 1 := by
  apply UhorD_inv <;> assumption

theorem wrong_ray_path (ω : ℂ) (t : ℝ) :
    (ray (ω.re - ω.im) (ω.im + t) = ω + (t : ℂ) * cdir) ∧ (0 : ℕ) = 1 := by
  apply ray_path <;> assumption

theorem wrong_diag_unique (R m l : ℝ) (hR : 0 < R) (hRl : R < l) (hm : 0 < m) (hW : DiagInv R (OmD R m l))
    (a1 a2 a3 : ℂ → ℂ) (h1 : ContinuousOn a1 (OmD R m l)) (h2 : ContinuousOn a2 (OmD R m l))
    (h3 : ContinuousOn a3 (OmD R m l)) (hb1 : ∀ ω ∈ OmD R m l, ‖a1 ω‖ ≤ 1 / 32)
    (hb2 : ∀ ω ∈ OmD R m l, ‖a2 ω‖ ≤ 1 / 32) (hb3 : ∀ ω ∈ OmD R m l, ‖a3 ω‖ ≤ 1 / 32)
    (e : OmD R m l →ᵇ ℂ) (hn : ‖e‖ ≤ 1 / 2) (hf : ∀ ω, e ω = TopD R (OmD R m l) hW a1 a2 a3 e ω)
    (e' : ℂ → ℂ) (hc' : ContinuousOn e' (OmD R m l)) (hb' : ∀ ω ∈ OmD R m l, ‖e' ω‖ ≤ 1 / 2)
    (hd' : ∀ ω ∈ OiD R m l, HasDerivAt e' (e' ω + bfun (a1 ω) (a2 ω) (a3 ω) (e' ω)) ω) :
    (∀ ω ∈ OmD R m l, e' ω = extW (OmD R m l) e ω) ∧ (0 : ℕ) = 1 := by
  apply diag_unique <;> assumption

theorem wrong_OmD_conj (R M L : ℝ) (ω : ℂ) :
    ω ∈ OmD R (L * π) (M * π) ↔ ω ∈ OcD R M L := by
  apply OmD_conj <;> assumption

theorem wrong_OiD_conj (R M L : ℝ) (ω : ℂ) :
    (ω ∈ OiD R (L * π) (M * π) ↔ conj ω ∈ OiC R M L) ∧ (0 : ℕ) = 1 := by
  apply OiD_conj <;> assumption

theorem wrong_OcD_isClosed (R M L : ℝ) :
    (IsClosed (OcD R M L)) ∧ (0 : ℕ) = 1 := by
  apply OcD_isClosed <;> assumption

theorem wrong_Dset_mono (M L : ℝ) {Q Q' : Set ℝ} (h : Q ⊆ Q') :
    (Dset M L Q ⊆ Dset M L Q') ∧ (0 : ℕ) = 1 := by
  apply Dset_mono <;> assumption

theorem wrong_Zlo_eq_Zst (M L : ℝ) (hM : 0 < M) (hL : 0 < L) {w : ℂ} (h1 : w ∈ Ylo M) (h2 : w ∈ Yst M L) :
    (Zlo M L w = Zst M L w) ∧ (0 : ℕ) = 1 := by
  apply Zlo_eq_Zst <;> assumption

theorem wrong_OcD_re_le (R M L : ℝ) (hR : 0 < R) {ω : ℂ} (hω : ω ∈ OcD R M L) (hre : ω.re ≤ -R) :
    (ω ∈ Yst M L) ∧ (0 : ℕ) = 1 := by
  apply OcD_re_le <;> assumption

theorem wrong_OcD_re_ge (R M L : ℝ) (hR : 0 < R) {ω : ℂ} (hω : ω ∈ OcD R M L) (hre : -R ≤ ω.re) :
    (ω ∈ Ylo M) ∧ (0 : ℕ) = 1 := by
  apply OcD_re_ge <;> assumption

theorem wrong_ZcR_continuousOn (M L R : ℝ) (hM : 0 < M) (hL : 0 < L) (hR : 0 < R) :
    (ContinuousOn (ZcR M L R) (OcD R M L)) ∧ (0 : ℕ) = 1 := by
  apply ZcR_continuousOn <;> assumption

theorem wrong_Zst_ne_one (M L : ℝ) (hM : 0 < M) (hL : 0 < L) {ω : ℂ} (hω : ω ∈ Yst M L) :
    (Zst M L ω - 1 ≠ 0) ∧ (0 : ℕ) = 1 := by
  apply Zst_ne_one <;> assumption

theorem wrong_ZcR_ne_one (M L R : ℝ) (hM : 0 < M) (hL : 0 < L) (hR : 0 < R) {ω : ℂ} (hω : ω ∈ OcD R M L) :
    (ZcR M L R ω - 1 ≠ 0) ∧ (0 : ℕ) = 1 := by
  apply ZcR_ne_one <;> assumption

theorem wrong_approach_re (w : ℂ) (σ C : ℝ) (k : ℕ) :
    ((approach w σ C k).re = w.re) ∧ (0 : ℕ) = 1 := by
  apply approach_re <;> assumption

theorem wrong_st_ai_bound_d (M L R : ℝ) (hM : 0 < M) (hL : 0 < L) (hR : 0 < R)
    (hRM : R < M * π) (hRL : R < L * π) (S : Set ℂ) (hSY : ∀ ω ∈ S, ω ∈ Yst M L)
    (hSre : ∀ ω ∈ S, ω.re < 0)
    (hbot : ∀ ω ∈ S, ω.im = -(M * π) → ∀ k, approach ω 1 R k ∈ S)
    (htop : ∀ ω ∈ S, ω.im = L * π → ∀ k, approach ω (-1) R k ∈ S) :
    (∀ ω ∈ S, ‖aOne M L (Zst M L ω)‖ ≤ 4 / min (-ω.re) ((M + L) * π / 2) ∧
      ‖aTwo M L (Zst M L ω)‖ ≤ 4 / min (-ω.re) ((M + L) * π / 2) ∧
      ‖aThree L (Zst M L ω)‖ ≤ 4 / min (-ω.re) ((M + L) * π / 2)) ∧ (0 : ℕ) = 1 := by
  apply st_ai_bound_d <;> assumption

theorem wrong_st_ai_bound_cone (M L R : ℝ) (hM : 0 < M) (hL : 0 < L) (hR : 128 ≤ R) (hRL : R ≤ L) (hRM : R ≤ M) :
    (∀ ω ∈ OcD R M L, ω.re ≤ -R → ‖aOne M L (Zst M L ω)‖ ≤ 4 / min (-ω.re) ((M + L) * π / 2) ∧
      ‖aTwo M L (Zst M L ω)‖ ≤ 4 / min (-ω.re) ((M + L) * π / 2) ∧
      ‖aThree L (Zst M L ω)‖ ≤ 4 / min (-ω.re) ((M + L) * π / 2)) ∧ (0 : ℕ) = 1 := by
  apply st_ai_bound_cone <;> assumption

theorem wrong_ZcR_ai_bound (M L R : ℝ) (hM : 0 < M) (hL : 0 < L) (hR : 128 ≤ R) (hRL : R ≤ L) (hRM : R ≤ M) :
    ∀ ω ∈ OcD R M L, ‖aOne M L (ZcR M L R ω)‖ ≤ 1 / 64 ∧ ‖aTwo M L (ZcR M L R ω)‖ ≤ 1 / 64 ∧
      ‖aThree L (ZcR M L R ω)‖ ≤ 1 / 64 := by
  apply ZcR_ai_bound <;> assumption

theorem wrong_OiC_isOpen (R M L : ℝ) :
    (IsOpen (OiC R M L)) ∧ (0 : ℕ) = 1 := by
  apply OiC_isOpen <;> assumption

theorem wrong_OiC_subset (R M L : ℝ) :
    (OiC R M L ⊆ OcD R M L) ∧ (0 : ℕ) = 1 := by
  apply OiC_subset <;> assumption

theorem wrong_OiC_strip (R M L : ℝ) (hR : 0 < R) {ω : ℂ} (hω : ω ∈ OiC R M L) :
    (ω ∈ stripSet M L) ∧ (0 : ℕ) = 1 := by
  apply OiC_strip <;> assumption

theorem wrong_OiC_Yst (R M L : ℝ) (hR : 0 < R) {ω : ℂ} (hω : ω ∈ OiC R M L) :
    (ω ∈ Yst M L) ∧ (0 : ℕ) = 1 := by
  apply OiC_Yst <;> assumption

theorem wrong_aC_continuousOn (M L R : ℝ) (hM : 0 < M) (hL : 0 < L) (hR : 0 < R) :
    (ContinuousOn (aC1 M L R) (OmD R (L * π) (M * π)) ∧ ContinuousOn (aC2 M L R) (OmD R (L * π) (M * π)) ∧
      ContinuousOn (aC3 M L R) (OmD R (L * π) (M * π))) ∧ (0 : ℕ) = 1 := by
  apply aC_continuousOn <;> assumption

theorem wrong_aC_bound (M L R : ℝ) (hM : 0 < M) (hL : 0 < L) (hR : 128 ≤ R) (hRL : R ≤ L) (hRM : R ≤ M) :
    ∀ ω ∈ OmD R (L * π) (M * π), ‖aC1 M L R ω‖ ≤ 1 / 64 ∧ ‖aC2 M L R ω‖ ≤ 1 / 64 ∧ ‖aC3 M L R ω‖ ≤ 1 / 64 := by
  apply aC_bound <;> assumption

theorem wrong_ZcR_eq_Zst (M L R : ℝ) (hM : 0 < M) (hL : 0 < L) (hR : 0 < R) {ω : ℂ} (hω : ω ∈ OiC R M L) :
    (ZcR M L R ω = Zst M L ω) ∧ (0 : ℕ) = 1 := by
  apply ZcR_eq_Zst <;> assumption

theorem wrong_aC_differentiableOn (M L R : ℝ) (hM : 0 < M) (hL : 0 < L) (hR : 0 < R) :
    (DifferentiableOn ℂ (aC1 M L R) (OiD R (L * π) (M * π)) ∧
      DifferentiableOn ℂ (aC2 M L R) (OiD R (L * π) (M * π)) ∧
      DifferentiableOn ℂ (aC3 M L R) (OiD R (L * π) (M * π))) ∧ (0 : ℕ) = 1 := by
  apply aC_differentiableOn <;> assumption

theorem wrong_aC_real (M L R : ℝ) (hM : 0 < M) (hL : 0 < L) (hR : 0 < R) {ω : ℂ} (hω : ω ∈ OmD R (L * π) (M * π))
    (him : ω.im = M * π) :
    ((aC1 M L R ω).im = 0 ∧ (aC2 M L R ω).im = 0 ∧ (aC3 M L R ω).im = 0) ∧ (0 : ℕ) = 1 := by
  apply aC_real <;> assumption

theorem wrong_cone_solution_data (M L R : ℝ) (hM : 0 < M) (hL : 0 < L) (hR : 128 ≤ R) (hRL : R ≤ L) (hRM : R ≤ M) :
    ∃ (hW : DiagInv R (OmD R (L * π) (M * π))) (e : OmD R (L * π) (M * π) →ᵇ ℂ), ‖e‖ ≤ 1 / 4 ∧
      (∀ ω, e ω = TopD R (OmD R (L * π) (M * π)) hW (aC1 M L R) (aC2 M L R) (aC3 M L R) e ω) ∧
      (∀ e' : OmD R (L * π) (M * π) →ᵇ ℂ, ‖e'‖ ≤ 1 / 2 →
        (∀ ω, e' ω = TopD R (OmD R (L * π) (M * π)) hW (aC1 M L R) (aC2 M L R) (aC3 M L R) e' ω) → e' = e) ∧
      DifferentiableOn ℂ (extW (OmD R (L * π) (M * π)) e) (OiD R (L * π) (M * π)) ∧
      (∀ ω ∈ OiD R (L * π) (M * π), HasDerivAt (extW (OmD R (L * π) (M * π)) e)
        (extW (OmD R (L * π) (M * π)) e ω + bfun (aC1 M L R ω) (aC2 M L R ω) (aC3 M L R ω)
          (extW (OmD R (L * π) (M * π)) e ω)) ω) ∧
      (∀ ω : OmD R (L * π) (M * π), ω.1.im = M * π → (e ω).im = 0) := by
  apply cone_solution_data <;> assumption

theorem wrong_OmD_isClosed (R m l : ℝ) :
    (IsClosed (OmD R m l)) ∧ (0 : ℕ) = 1 := by
  apply OmD_isClosed <;> assumption

theorem wrong_Zup_eq_Zst (M L : ℝ) (hM : 0 < M) (hL : 0 < L) {w : ℂ} (h1 : w ∈ Yup L) (h2 : w ∈ Yst M L) :
    (Zup M L w = Zst M L w) ∧ (0 : ℕ) = 1 := by
  apply Zup_eq_Zst <;> assumption

theorem wrong_Om_re_le (R M L : ℝ) (hR : 0 < R) {ω : ℂ} (hω : ω ∈ OmD R (M * π) (L * π)) (hre : ω.re ≤ -R) :
    (ω ∈ Yst M L) ∧ (0 : ℕ) = 1 := by
  apply Om_re_le <;> assumption

theorem wrong_Om_re_ge (R M L : ℝ) (hR : 0 < R) {ω : ℂ} (hω : ω ∈ OmD R (M * π) (L * π)) (hre : -R ≤ ω.re) :
    (ω ∈ Yup L) ∧ (0 : ℕ) = 1 := by
  apply Om_re_ge <;> assumption

theorem wrong_Z1R_continuousOn (M L R : ℝ) (hM : 0 < M) (hL : 0 < L) (hR : 0 < R) :
    (ContinuousOn (Z1R M L R) (OmD R (M * π) (L * π))) ∧ (0 : ℕ) = 1 := by
  apply Z1R_continuousOn <;> assumption

theorem wrong_Z1R_ne_one (M L R : ℝ) (hM : 0 < M) (hL : 0 < L) (hR : 0 < R) {ω : ℂ}
    (hω : ω ∈ OmD R (M * π) (L * π)) :
    (Z1R M L R ω - 1 ≠ 0) ∧ (0 : ℕ) = 1 := by
  apply Z1R_ne_one <;> assumption

theorem wrong_st_ai_bound_om (M L R : ℝ) (hM : 0 < M) (hL : 0 < L) (hR : 128 ≤ R) (hRL : R ≤ L) (hRM : R ≤ M) :
    (∀ ω ∈ OmD R (M * π) (L * π), ω.re ≤ -R → ‖aOne M L (Zst M L ω)‖ ≤ 4 / min (-ω.re) ((M + L) * π / 2) ∧
      ‖aTwo M L (Zst M L ω)‖ ≤ 4 / min (-ω.re) ((M + L) * π / 2) ∧
      ‖aThree L (Zst M L ω)‖ ≤ 4 / min (-ω.re) ((M + L) * π / 2)) ∧ (0 : ℕ) = 1 := by
  apply st_ai_bound_om <;> assumption

theorem wrong_Z1R_ai_bound (M L R : ℝ) (hM : 0 < M) (hL : 0 < L) (hR : 128 ≤ R) (hRL : R ≤ L) (hRM : R ≤ M) :
    (∀ ω ∈ OmD R (M * π) (L * π), ‖aOne M L (Z1R M L R ω)‖ ≤ 1 / 32 ∧ ‖aTwo M L (Z1R M L R ω)‖ ≤ 1 / 32 ∧
      ‖aThree L (Z1R M L R ω)‖ ≤ 1 / 32) ∧ (0 : ℕ) = 1 := by
  apply Z1R_ai_bound <;> assumption

theorem wrong_OiD_strip (R M L : ℝ) (hR : 0 < R) {ω : ℂ} (hω : ω ∈ OiD R (M * π) (L * π)) :
    (ω ∈ stripSet M L) ∧ (0 : ℕ) = 1 := by
  apply OiD_strip <;> assumption

theorem wrong_Z1R_eq_Zst (M L R : ℝ) (hM : 0 < M) (hL : 0 < L) (hR : 0 < R) {ω : ℂ}
    (hω : ω ∈ OiD R (M * π) (L * π)) :
    (Z1R M L R ω = Zst M L ω) ∧ (0 : ℕ) = 1 := by
  apply Z1R_eq_Zst <;> assumption

theorem wrong_a1_continuousOn (M L R : ℝ) (hM : 0 < M) (hL : 0 < L) (hR : 0 < R) :
    (ContinuousOn (fun ω => aOne M L (Z1R M L R ω)) (OmD R (M * π) (L * π)) ∧
      ContinuousOn (fun ω => aTwo M L (Z1R M L R ω)) (OmD R (M * π) (L * π)) ∧
      ContinuousOn (fun ω => aThree L (Z1R M L R ω)) (OmD R (M * π) (L * π))) ∧ (0 : ℕ) = 1 := by
  apply a1_continuousOn <;> assumption

theorem wrong_a1_differentiableOn (M L R : ℝ) (hM : 0 < M) (hL : 0 < L) (hR : 0 < R) :
    (DifferentiableOn ℂ (fun ω => aOne M L (Z1R M L R ω)) (OiD R (M * π) (L * π)) ∧
      DifferentiableOn ℂ (fun ω => aTwo M L (Z1R M L R ω)) (OiD R (M * π) (L * π)) ∧
      DifferentiableOn ℂ (fun ω => aThree L (Z1R M L R ω)) (OiD R (M * π) (L * π))) ∧ (0 : ℕ) = 1 := by
  apply a1_differentiableOn <;> assumption

theorem wrong_a1_real (M L R : ℝ) (hM : 0 < M) (hL : 0 < L) (hR : 0 < R) {ω : ℂ}
    (hω : ω ∈ OmD R (M * π) (L * π)) (him : ω.im = L * π) :
    ((aOne M L (Z1R M L R ω)).im = 0 ∧ (aTwo M L (Z1R M L R ω)).im = 0 ∧ (aThree L (Z1R M L R ω)).im = 0) ∧ (0 : ℕ) = 1 := by
  apply a1_real <;> assumption

theorem wrong_f1_solution_data (M L R : ℝ) (hM : 0 < M) (hL : 0 < L) (hR : 128 ≤ R) (hRL : R ≤ L) (hRM : R ≤ M) :
    (∃ (hW : DiagInv R (OmD R (M * π) (L * π))) (e : OmD R (M * π) (L * π) →ᵇ ℂ), ‖e‖ ≤ 1 / 2 ∧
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
        ∀ ω ∈ OmD R (M * π) (L * π), e' ω = extW (OmD R (M * π) (L * π)) e ω)) ∧ (0 : ℕ) = 1 := by
  apply f1_solution_data <;> assumption

theorem wrong_cone_solution (M L R : ℝ) (hM : 0 < M) (hL : 0 < L) (hR : 128 ≤ R) (hRL : R ≤ L) (hRM : R ≤ M) :
    ∃ E : ℂ → ℂ, ContinuousOn E (OcD R M L) ∧ (∀ ω ∈ OcD R M L, ‖E ω‖ ≤ 1 / 4) ∧
      DifferentiableOn ℂ E (OiC R M L) ∧
      (∀ ω ∈ OiC R M L, HasDerivAt E (E ω + DSS.EchoFreeContract.bfun (aOne M L (ZcR M L R ω))
        (aTwo M L (ZcR M L R ω)) (aThree L (ZcR M L R ω)) (E ω)) ω) ∧
      (∀ ω ∈ OcD R M L, ω.im = -(M * π) → (E ω).im = 0) ∧
      (∀ x : ℝ, x < -(L * π) - 2 * R →
        HasDerivAt (fun t : ℝ => E ((t : ℂ) + ((L * π : ℝ) : ℂ) * Complex.I))
          (E ((x : ℂ) + ((L * π : ℝ) : ℂ) * Complex.I) + DSS.EchoFreeContract.bfun
            (aOne M L (ZcR M L R ((x : ℂ) + ((L * π : ℝ) : ℂ) * Complex.I)))
            (aTwo M L (ZcR M L R ((x : ℂ) + ((L * π : ℝ) : ℂ) * Complex.I)))
            (aThree L (ZcR M L R ((x : ℂ) + ((L * π : ℝ) : ℂ) * Complex.I)))
            (E ((x : ℂ) + ((L * π : ℝ) : ℂ) * Complex.I))) x) ∧
      (∀ ω ∈ OcD R M L, ω.re ≤ -2 * R → |ω.im| ≤ |ω.re| → ‖E ω‖ ≤ 200 / min ‖ω‖ ((M + L) * π / 2)) ∧
      (∀ E' : ℂ → ℂ, ContinuousOn E' (OcD R M L) → (∀ ω ∈ OcD R M L, ‖E' ω‖ ≤ 1 / 2) →
        (∀ ω ∈ OiC R M L, HasDerivAt E' (E' ω + DSS.EchoFreeContract.bfun (aOne M L (ZcR M L R ω))
          (aTwo M L (ZcR M L R ω)) (aThree L (ZcR M L R ω)) (E' ω)) ω) → ∀ ω ∈ OcD R M L, E' ω = E ω) := by
  apply cone_solution <;> assumption

theorem wrong_top_real_spread (M L R : ℝ) (hM : 0 < M) (hL : 0 < L) (hR : 128 ≤ R) (hRL : R ≤ L) (hRM : R ≤ M)
    (E : ℂ → ℂ) (hEb : ∀ ω ∈ OcD R M L, ‖E ω‖ ≤ 1 / 2)
    (hode : ∀ x : ℝ, x < -(L * π) - 2 * R →
        HasDerivAt (fun t : ℝ => E ((t : ℂ) + ((L * π : ℝ) : ℂ) * Complex.I))
          (E ((x : ℂ) + ((L * π : ℝ) : ℂ) * Complex.I) + DSS.EchoFreeContract.bfun
            (aOne M L (ZcR M L R ((x : ℂ) + ((L * π : ℝ) : ℂ) * Complex.I)))
            (aTwo M L (ZcR M L R ((x : ℂ) + ((L * π : ℝ) : ℂ) * Complex.I)))
            (aThree L (ZcR M L R ((x : ℂ) + ((L * π : ℝ) : ℂ) * Complex.I)))
            (E ((x : ℂ) + ((L * π : ℝ) : ℂ) * Complex.I))) x)
    {α β x₁ : ℝ} (hβ : β ≤ -(L * π) - 2 * R) (hx₁ : x₁ ∈ Ioo α β)
    (h0 : (E ((x₁ : ℂ) + ((L * π : ℝ) : ℂ) * Complex.I)).im = 0) :
    (∀ x ∈ Ioo α β, (E ((x : ℂ) + ((L * π : ℝ) : ℂ) * Complex.I)).im = 0) ∧ (0 : ℕ) = 1 := by
  apply top_real_spread <;> assumption

theorem wrong_step3_closed (M L R : ℝ) (hM : 0 < M) (hL : 0 < L) (hR : 128 ≤ R) (hRL : R ≤ L) (hRM : R ≤ M) :
    ∃ E : ℂ → ℂ, ContinuousOn E (OcD R M L) ∧ (∀ ω ∈ OcD R M L, ‖E ω‖ ≤ 1 / 2) ∧
      DifferentiableOn ℂ E (OiC R M L) ∧
      (∀ ω ∈ OiC R M L, HasDerivAt E (E ω + DSS.EchoFreeContract.bfun (aOne M L (ZcR M L R ω))
        (aTwo M L (ZcR M L R ω)) (aThree L (ZcR M L R ω)) (E ω)) ω) ∧
      (∀ ω ∈ OcD R M L, ω.im = -(M * π) → (E ω).im = 0) ∧
      ∀ {ρ : ℝ}, 0 < ρ → ρ ≤ coneRadius M L (L * π + 4 * R + 1) →
        ((∃ h : ℂ → ℂ, DifferentiableOn ℂ h (ball (((-(L / M) : ℝ)) : ℂ) ρ) ∧
            ∀ w ∈ ball (((-(L / M) : ℝ)) : ℂ) ρ, 0 < w.im → h w = E (omegaML M L w)) ↔
          (E (((-(L * π + 4 * R) : ℝ) : ℂ) + ((L * π : ℝ) : ℂ) * Complex.I)).re = 0) := by
  apply step3_closed <;> assumption

theorem wrong_step3_difference (L R : ℝ) (hR : 128 ≤ R) (hRL : R ≤ L) (E : ℂ → ℂ) (e₁ : Wup R L →ᵇ ℂ)
    (he₁ : ∀ ω : Wup R L, ω.1.im = L * π → (e₁ ω).im = 0) :
    ((E (((-(L * π + 4 * R) : ℝ) : ℂ) + ((L * π : ℝ) : ℂ) * Complex.I)).im = 0 ↔
      (E (((-(L * π + 4 * R) : ℝ) : ℂ) + ((L * π : ℝ) : ℂ) * Complex.I) -
        extW (Wup R L) e₁ (((-(L * π + 4 * R) : ℝ) : ℂ) + ((L * π : ℝ) : ℂ) * Complex.I)).im = 0) ∧ (0 : ℕ) = 1 := by
  apply step3_difference <;> assumption

theorem wrong_Wlo_subset_OcD (R M L : ℝ) (hR : 0 < R) (hRM : R ≤ M * π) (hLπ : 2 * R ≤ L * π) :
    (Wlo R M ⊆ OcD R M L) ∧ (0 : ℕ) = 1 := by
  apply Wlo_subset_OcD <;> assumption

theorem wrong_Wlo_interior_subset (R M L : ℝ) (hR : 0 < R) (hRM : R ≤ M * π) (hL : 0 < L) {ω : ℂ}
    (hω : ω ∈ interior (Wlo R M)) :
    (ω ∈ OiC R M L) ∧ (0 : ℕ) = 1 := by
  apply Wlo_interior_subset <;> assumption

theorem wrong_cone_agrees_lower (M L R : ℝ) (hM : 0 < M) (hL : 0 < L) (hR : 128 ≤ R) (hRL : R ≤ L) (hRM : R ≤ M)
    (E : ℂ → ℂ) (hc : ContinuousOn E (OcD R M L)) (hb : ∀ ω ∈ OcD R M L, ‖E ω‖ ≤ 1 / 2)
    (hd : ∀ ω ∈ OiC R M L, HasDerivAt E (E ω + DSS.EchoFreeContract.bfun (aOne M L (ZcR M L R ω))
      (aTwo M L (ZcR M L R ω)) (aThree L (ZcR M L R ω)) (E ω)) ω) :
    (∃ e : Wlo R M →ᵇ ℂ, ‖e‖ ≤ 1 / 2 ∧
      (∀ ω, e ω = Top (Wlo R M) (Wlo_invariant R M) (fun z => aOne M L (Zlo M L z))
        (fun z => aTwo M L (Zlo M L z)) (fun z => aThree L (Zlo M L z)) e ω) ∧
      ∀ ω ∈ Wlo R M, E ω = extW (Wlo R M) e ω) ∧ (0 : ℕ) = 1 := by
  apply cone_agrees_lower <;> assumption

end DSS.Strip
