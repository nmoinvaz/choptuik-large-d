import DSS.StripDiagStep3

/-!
#1329 leandiag: mutated statements of `DSS/StripDiagOp.lean`, `DSS/StripDiagHolo.lean` (proof/FORMAL.md rows 91 to 93).
This file must NOT compile. From `lean/`:

    lake env lean review/MustFail_leandiag_2.lean     -- exit 1, with 46 errors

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

theorem wrong_tauR_continuous (R : ℝ) :
    (Continuous (tauR R)) ∧ (0 : ℕ) = 1 := by
  apply tauR_continuous <;> assumption

theorem wrong_tauR_nonneg (R : ℝ) (ω : ℂ) :
    (0 ≤ tauR R ω) ∧ (0 : ℕ) = 1 := by
  apply tauR_nonneg <;> assumption

theorem wrong_pathPt_continuous_ω (R t : ℝ) :
    (Continuous fun ω : ℂ => pathPt R ω t) ∧ (0 : ℕ) = 1 := by
  apply pathPt_continuous_ω <;> assumption

theorem wrong_pathPt_continuous_t (R : ℝ) (ω : ℂ) :
    (Continuous fun t : ℝ => pathPt R ω t) ∧ (0 : ℕ) = 1 := by
  apply pathPt_continuous_t <;> assumption

theorem wrong_pathPt_zero (R : ℝ) (ω : ℂ) (h : tauR R ω = 0) (t : ℝ) (ht : 0 ≤ t) :
    (pathPt R ω t = ω + (t : ℂ)) ∧ (0 : ℕ) = 1 := by
  apply pathPt_zero <;> assumption

theorem wrong_pathPt_mem (R : ℝ) (W : Set ℂ) (hW : DiagInv R W) (ω : W) (t : ℝ) :
    (pathPt R ω.1 t ∈ W) ∧ (0 : ℕ) = 1 := by
  apply pathPt_mem <;> assumption

theorem wrong_pathW_continuous_ω (R : ℝ) (W : Set ℂ) (hW : DiagInv R W) (t : ℝ) :
    (Continuous fun ω : W => pathW R W hW ω t) ∧ (0 : ℕ) = 1 := by
  apply pathW_continuous_ω <;> assumption

theorem wrong_pathW_continuous_t (R : ℝ) (W : Set ℂ) (hW : DiagInv R W) (ω : W) :
    (Continuous fun t : ℝ => pathW R W hW ω t) ∧ (0 : ℕ) = 1 := by
  apply pathW_continuous_t <;> assumption

theorem wrong_gph_norm (τ t : ℝ) :
    (‖gph τ t‖ ≤ Real.sqrt 2) ∧ (0 : ℕ) = 1 := by
  apply gph_norm <;> assumption

theorem wrong_gph_measurable (τ : ℝ) :
    (Measurable fun t : ℝ => gph τ t) ∧ (0 : ℕ) = 1 := by
  apply gph_measurable <;> assumption

theorem wrong_gph_continuousAt {X : Type*} [TopologicalSpace X] (τ : X → ℝ) (x₀ : X) (hτ : ContinuousAt τ x₀) (t : ℝ)
    (ht : t ≠ τ x₀) :
    (ContinuousAt (fun x => gph (τ x) t) x₀) ∧ (0 : ℕ) = 1 := by
  apply gph_continuousAt <;> assumption

theorem wrong_TopD_integrand_measurable (R : ℝ) (W : Set ℂ) (hW : DiagInv R W) (a1 a2 a3 : ℂ → ℂ) (u : W → ℂ)
    (h1 : ContinuousOn a1 W) (h2 : ContinuousOn a2 W) (h3 : ContinuousOn a3 W) (hu : Continuous u)
    (hb1 : ∀ ω ∈ W, ‖a1 ω‖ ≤ 1 / 32) (hb3 : ∀ ω ∈ W, ‖a3 ω‖ ≤ 1 / 32) (hbu : ∀ x, ‖u x‖ ≤ 1 / 2) (ω : W) :
    (AEStronglyMeasurable (fun t : ℝ => ((Real.exp (-t) : ℝ) : ℂ) *
      (bfun (a1 (pathPt R ω.1 t)) (a2 (pathPt R ω.1 t)) (a3 (pathPt R ω.1 t)) (u (pathW R W hW ω t)) *
        gph (tauR R ω.1) t)) volume) ∧ (0 : ℕ) = 1 := by
  apply TopD_integrand_measurable <;> assumption

theorem wrong_TopD_integrable (R : ℝ) (W : Set ℂ) (hW : DiagInv R W) (a1 a2 a3 : ℂ → ℂ) (u : W → ℂ)
    (h1 : ContinuousOn a1 W) (h2 : ContinuousOn a2 W) (h3 : ContinuousOn a3 W) (hu : Continuous u)
    (hb1 : ∀ ω ∈ W, ‖a1 ω‖ ≤ 1 / 32) (hb2 : ∀ ω ∈ W, ‖a2 ω‖ ≤ 1 / 32) (hb3 : ∀ ω ∈ W, ‖a3 ω‖ ≤ 1 / 32)
    (hbu : ∀ x, ‖u x‖ ≤ 1 / 2) (ω : W) :
    (IntegrableOn (fun t : ℝ => ((Real.exp (-t) : ℝ) : ℂ) *
      (bfun (a1 (pathPt R ω.1 t)) (a2 (pathPt R ω.1 t)) (a3 (pathPt R ω.1 t)) (u (pathW R W hW ω t)) *
        gph (tauR R ω.1) t)) (Ioi 0)) ∧ (0 : ℕ) = 1 := by
  apply TopD_integrable <;> assumption

theorem wrong_TopD_bound (R : ℝ) (W : Set ℂ) (hW : DiagInv R W) (a1 a2 a3 : ℂ → ℂ) (u : W → ℂ)
    (hb1 : ∀ ω ∈ W, ‖a1 ω‖ ≤ 1 / 32) (hb2 : ∀ ω ∈ W, ‖a2 ω‖ ≤ 1 / 32) (hb3 : ∀ ω ∈ W, ‖a3 ω‖ ≤ 1 / 32)
    (hbu : ∀ x, ‖u x‖ ≤ 1 / 2) (ω : W) :
    ‖TopD R W hW a1 a2 a3 u ω‖ ≤ 16 / 64 * Real.sqrt 2 := by
  apply TopD_bound <;> assumption

theorem wrong_TopD_lip (R : ℝ) (W : Set ℂ) (hW : DiagInv R W) (a1 a2 a3 : ℂ → ℂ) (u v : W → ℂ)
    (h1 : ContinuousOn a1 W) (h2 : ContinuousOn a2 W) (h3 : ContinuousOn a3 W) (hu : Continuous u)
    (hv : Continuous v) (hb1 : ∀ ω ∈ W, ‖a1 ω‖ ≤ 1 / 32) (hb2 : ∀ ω ∈ W, ‖a2 ω‖ ≤ 1 / 32)
    (hb3 : ∀ ω ∈ W, ‖a3 ω‖ ≤ 1 / 32) (hbu : ∀ x, ‖u x‖ ≤ 1 / 2) (hbv : ∀ x, ‖v x‖ ≤ 1 / 2) (ε : ℝ)
    (hε : 0 ≤ ε) (huv : ∀ x, ‖u x - v x‖ ≤ ε) (ω : W) :
    ‖TopD R W hW a1 a2 a3 u ω - TopD R W hW a1 a2 a3 v ω‖ ≤ 14 / 64 * Real.sqrt 2 * ε := by
  apply TopD_lip <;> assumption

theorem wrong_TopD_continuous (R : ℝ) (W : Set ℂ) (hW : DiagInv R W) (a1 a2 a3 : ℂ → ℂ) (u : W → ℂ)
    (h1 : ContinuousOn a1 W) (h2 : ContinuousOn a2 W) (h3 : ContinuousOn a3 W) (hu : Continuous u)
    (hb1 : ∀ ω ∈ W, ‖a1 ω‖ ≤ 1 / 32) (hb2 : ∀ ω ∈ W, ‖a2 ω‖ ≤ 1 / 32) (hb3 : ∀ ω ∈ W, ‖a3 ω‖ ≤ 1 / 32)
    (hbu : ∀ x, ‖u x‖ ≤ 1 / 2) :
    (Continuous (TopD R W hW a1 a2 a3 u)) ∧ (0 : ℕ) = 1 := by
  apply TopD_continuous <;> assumption

theorem wrong_diag_fixed (R : ℝ) (W : Set ℂ) (hW : DiagInv R W) (a1 a2 a3 : ℂ → ℂ)
    (h1 : ContinuousOn a1 W) (h2 : ContinuousOn a2 W) (h3 : ContinuousOn a3 W)
    (hb1 : ∀ ω ∈ W, ‖a1 ω‖ ≤ 1 / 32) (hb2 : ∀ ω ∈ W, ‖a2 ω‖ ≤ 1 / 32) (hb3 : ∀ ω ∈ W, ‖a3 ω‖ ≤ 1 / 32) :
    ∃ e : W →ᵇ ℂ, ‖e‖ ≤ 1 / 4 ∧ (∀ ω, e ω = TopD R W hW a1 a2 a3 e ω) ∧
      (∀ e' : W →ᵇ ℂ, ‖e'‖ ≤ 1 / 2 → (∀ ω, e' ω = TopD R W hW a1 a2 a3 e' ω) → e' = e) ∧
      ∃ s : ℕ → (W →ᵇ ℂ), s 0 = 0 ∧ (∀ k, ‖s k‖ ≤ 1 / 2) ∧
        (∀ k ω, s (k + 1) ω = TopD R W hW a1 a2 a3 (s k) ω) ∧ Tendsto s atTop (𝓝 e) := by
  apply diag_fixed <;> assumption

theorem wrong_diag_real (R : ℝ) (W : Set ℂ) (hW : DiagInv R W) (a1 a2 a3 : ℂ → ℂ)
    (h1 : ContinuousOn a1 W) (h2 : ContinuousOn a2 W) (h3 : ContinuousOn a3 W)
    (hb1 : ∀ ω ∈ W, ‖a1 ω‖ ≤ 1 / 32) (hb2 : ∀ ω ∈ W, ‖a2 ω‖ ≤ 1 / 32) (hb3 : ∀ ω ∈ W, ‖a3 ω‖ ≤ 1 / 32)
    (c : ℝ) (hτ : ∀ ω ∈ W, ω.im = c → tauR R ω = 0) (hr1 : ∀ ω ∈ W, ω.im = c → (a1 ω).im = 0)
    (hr2 : ∀ ω ∈ W, ω.im = c → (a2 ω).im = 0) (hr3 : ∀ ω ∈ W, ω.im = c → (a3 ω).im = 0)
    (e : W →ᵇ ℂ) (hn : ‖e‖ ≤ 1 / 2) (hfix : ∀ ω, e ω = TopD R W hW a1 a2 a3 e ω) :
    ∀ ω : W, ω.1.im = c → (e ω).re = 0 := by
  apply diag_real <;> assumption

theorem wrong_OiD_isOpen (R m l : ℝ) :
    (IsOpen (OiD R m l)) ∧ (0 : ℕ) = 1 := by
  apply OiD_isOpen <;> assumption

theorem wrong_UhorD_isOpen (R l : ℝ) :
    (IsOpen (UhorD R l)) ∧ (0 : ℕ) = 1 := by
  apply UhorD_isOpen <;> assumption

theorem wrong_OcdD_isOpen (R m : ℝ) :
    (IsOpen (OcdD R m)) ∧ (0 : ℕ) = 1 := by
  apply OcdD_isOpen <;> assumption

theorem wrong_OiD_subset (R m l : ℝ) :
    (OiD R m l ⊆ OmD R m l) ∧ (0 : ℕ) = 1 := by
  apply OiD_subset <;> assumption

theorem wrong_UhorD_subset (R m l : ℝ) (hm : 0 ≤ m) :
    (UhorD R l ⊆ OiD R m l) ∧ (0 : ℕ) = 1 := by
  apply UhorD_subset <;> assumption

theorem wrong_OcdD_subset (R m l : ℝ) (hRl : R ≤ l) :
    (OcdD R m ⊆ OiD R m l) ∧ (0 : ℕ) = 1 := by
  apply OcdD_subset <;> assumption

theorem wrong_OiD_cases (R m l : ℝ) (hR : 0 < R) (_hRl : R < l) {ω : ℂ} (hω : ω ∈ OiD R m l) :
    (ω ∈ UhorD R l ∨ ω ∈ OcdD R m ∨ (ω.im = R ∧ ω.re - ω.im < -2 * R)) ∧ (0 : ℕ) = 1 := by
  apply OiD_cases <;> assumption

theorem wrong_tauR_cases (R : ℝ) (hR : 0 < R) (m l : ℝ) {ω : ℂ} (hω : ω ∈ OmD R m l) :
    ((tauR R ω = 0 ∧ (R ≤ ω.im ∨ (0 ≤ ω.im ∧ R ≤ ω.re))) ∨
      (ω.im < R ∧ ω.re - ω.im ≤ -2 * R ∧ tauR R ω = R - ω.im)) ∧ (0 : ℕ) = 1 := by
  apply tauR_cases <;> assumption

theorem wrong_diagInv_OmD (R m l : ℝ) (hR : 0 < R) (hRl : R ≤ l + 1) (hm : 0 ≤ m) :
    DiagInv R (OmD R m l) := by
  apply diagInv_OmD <;> assumption

theorem wrong_integral_Ioi_shift (f : ℝ → ℂ) (a d : ℝ) :
    (∫ x in Ioi a, f (x + d) = ∫ x in Ioi (a + d), f x) ∧ (0 : ℕ) = 1 := by
  apply integral_Ioi_shift <;> assumption

theorem wrong_TopD_eq_horizontal (R : ℝ) (W : Set ℂ) (hW : DiagInv R W) (a1 a2 a3 : ℂ → ℂ) (u : W → ℂ) (ω : ℂ)
    (hω : ω ∈ W) (hτ : tauR R ω = 0) :
    (TopD R W hW a1 a2 a3 u ⟨ω, hω⟩ = -∫ t in Ioi (0 : ℝ), ((Real.exp (-t) : ℝ) : ℂ) *
      bfun (a1 (ω + t)) (a2 (ω + t)) (a3 (ω + t)) (extW W u (ω + t))) ∧ (0 : ℕ) = 1 := by
  apply TopD_eq_horizontal <;> assumption

theorem wrong_exp_neg_cdir (t : ℝ) :
    (Complex.exp (-((t : ℂ) * cdir)) = ((Real.exp (-t) : ℝ) : ℂ) * Complex.exp (((-t : ℝ) : ℂ) * Complex.I)) ∧ (0 : ℕ) = 1 := by
  apply exp_neg_cdir <;> assumption

theorem wrong_TopD_eq_Hd (R : ℝ) (W : Set ℂ) (hW : DiagInv R W) (a1 a2 a3 : ℂ → ℂ) (u : W → ℂ)
    (h1 : ContinuousOn a1 W) (h2 : ContinuousOn a2 W) (h3 : ContinuousOn a3 W) (hu : Continuous u)
    (hb1 : ∀ ω ∈ W, ‖a1 ω‖ ≤ 1 / 32) (hb2 : ∀ ω ∈ W, ‖a2 ω‖ ≤ 1 / 32) (hb3 : ∀ ω ∈ W, ‖a3 ω‖ ≤ 1 / 32)
    (hbu : ∀ x, ‖u x‖ ≤ 1 / 2) (ω : ℂ) (hω : ω ∈ W) (hy : ω.im ≤ R) (hτ : tauR R ω = R - ω.im) :
    (TopD R W hW a1 a2 a3 u ⟨ω, hω⟩ = -(Complex.exp ω * Hd (fun z => Complex.exp (-z) *
      bfun (a1 z) (a2 z) (a3 z) (extW W u z)) R ω)) ∧ (0 : ℕ) = 1 := by
  apply TopD_eq_Hd <;> assumption

theorem wrong_tauR_zero_of_hor (R l : ℝ) (hR : 0 < R) {ω : ℂ} (hω : ω ∈ UhorD R l) :
    (tauR R ω = 0) ∧ (0 : ℕ) = 1 := by
  apply tauR_zero_of_hor <;> assumption

theorem wrong_extW_of_mem (W : Set ℂ) (u : W → ℂ) (z : ℂ) (hz : z ∈ W) :
    (extW W u z = u ⟨z, hz⟩) ∧ (0 : ℕ) = 1 := by
  apply extW_of_mem <;> assumption

theorem wrong_extW_continuousOn (W : Set ℂ) (u : W → ℂ) (hu : Continuous u) :
    (ContinuousOn (extW W u) W) ∧ (0 : ℕ) = 1 := by
  apply extW_continuousOn <;> assumption

theorem wrong_extW_norm (W : Set ℂ) (u : W → ℂ) (c : ℝ) (hbu : ∀ x, ‖u x‖ ≤ c) (hc : 0 ≤ c) (z : ℂ) :
    (‖extW W u z‖ ≤ c) ∧ (0 : ℕ) = 1 := by
  apply extW_norm <;> assumption

theorem wrong_G_differentiableOn (R m l : ℝ) (a1 a2 a3 : ℂ → ℂ)
    (d1 : DifferentiableOn ℂ a1 (OiD R m l)) (d2 : DifferentiableOn ℂ a2 (OiD R m l))
    (d3 : DifferentiableOn ℂ a3 (OiD R m l)) (hb1 : ∀ ω ∈ OmD R m l, ‖a1 ω‖ ≤ 1 / 32)
    (hb3 : ∀ ω ∈ OmD R m l, ‖a3 ω‖ ≤ 1 / 32) (f : ℂ → ℂ) (df : DifferentiableOn ℂ f (OiD R m l))
    (hbf : ∀ z ∈ OiD R m l, ‖f z‖ ≤ 1 / 2) :
    (DifferentiableOn ℂ (fun z => Complex.exp (-z) * bfun (a1 z) (a2 z) (a3 z) (f z)) (OiD R m l)) ∧ (0 : ℕ) = 1 := by
  apply G_differentiableOn <;> assumption

theorem wrong_tauR_Ocd (R m : ℝ) (_hR : 0 < R) {ω : ℂ} (hω : ω ∈ OcdD R m) :
    (tauR R ω = R - ω.im) ∧ (0 : ℕ) = 1 := by
  apply tauR_Ocd <;> assumption

theorem wrong_bfun_bound_17 (a1 a2 a3 e : ℂ) (h1 : ‖a1‖ ≤ 1 / 32) (h2 : ‖a2‖ ≤ 1 / 32) (h3 : ‖a3‖ ≤ 1 / 32)
    (he : ‖e‖ ≤ 1 / 2) :
    (‖bfun a1 a2 a3 e‖ ≤ 17 / 64) ∧ (0 : ℕ) = 1 := by
  apply bfun_bound_17 <;> assumption

theorem wrong_Bf_continuousOn (R m l : ℝ) (a1 a2 a3 : ℂ → ℂ) (h1 : ContinuousOn a1 (OmD R m l))
    (h2 : ContinuousOn a2 (OmD R m l)) (h3 : ContinuousOn a3 (OmD R m l))
    (hb1 : ∀ ω ∈ OmD R m l, ‖a1 ω‖ ≤ 1 / 32) (hb3 : ∀ ω ∈ OmD R m l, ‖a3 ω‖ ≤ 1 / 32)
    (u : OmD R m l → ℂ) (hu : Continuous u) (hbu : ∀ x, ‖u x‖ ≤ 1 / 2) :
    (ContinuousOn (fun z => bfun (a1 z) (a2 z) (a3 z) (extW (OmD R m l) u z)) (OmD R m l)) ∧ (0 : ℕ) = 1 := by
  apply Bf_continuousOn <;> assumption

theorem wrong_G_line (R m l : ℝ) (hR : 0 < R) (hRl : R < l) (hm : 0 ≤ m) (_hW : DiagInv R (OmD R m l))
    (a1 a2 a3 : ℂ → ℂ) (h1 : ContinuousOn a1 (OmD R m l)) (h2 : ContinuousOn a2 (OmD R m l))
    (h3 : ContinuousOn a3 (OmD R m l)) (hb1 : ∀ ω ∈ OmD R m l, ‖a1 ω‖ ≤ 1 / 32)
    (hb2 : ∀ ω ∈ OmD R m l, ‖a2 ω‖ ≤ 1 / 32) (hb3 : ∀ ω ∈ OmD R m l, ‖a3 ω‖ ≤ 1 / 32)
    (u : OmD R m l → ℂ) (hu : Continuous u) (hbu : ∀ x, ‖u x‖ ≤ 1 / 2) :
    ((Continuous fun σ : ℝ => (fun z : ℂ => Complex.exp (-z) *
      bfun (a1 z) (a2 z) (a3 z) (extW (OmD R m l) u z)) ((σ : ℂ) + (R : ℂ) * Complex.I)) ∧
    ∀ ξ : ℝ, IntegrableOn (fun σ : ℝ => (fun z : ℂ => Complex.exp (-z) *
      bfun (a1 z) (a2 z) (a3 z) (extW (OmD R m l) u z)) ((σ : ℂ) + (R : ℂ) * Complex.I)) (Ioi ξ)) ∧ (0 : ℕ) = 1 := by
  apply G_line <;> assumption

theorem wrong_extW_TopD_eq (R : ℝ) (W : Set ℂ) (hW : DiagInv R W) (a1 a2 a3 : ℂ → ℂ) (u : W → ℂ) {ω : ℂ} (hω : ω ∈ W) :
    (extW W (TopD R W hW a1 a2 a3 u) ω = TopD R W hW a1 a2 a3 u ⟨ω, hω⟩) ∧ (0 : ℕ) = 1 := by
  apply extW_TopD_eq <;> assumption

theorem wrong_TopD_holo (R m l : ℝ) (hR : 0 < R) (hRl : R < l) (hm : 0 ≤ m) (hW : DiagInv R (OmD R m l))
    (a1 a2 a3 : ℂ → ℂ) (h1 : ContinuousOn a1 (OmD R m l)) (h2 : ContinuousOn a2 (OmD R m l))
    (h3 : ContinuousOn a3 (OmD R m l)) (d1 : DifferentiableOn ℂ a1 (OiD R m l))
    (d2 : DifferentiableOn ℂ a2 (OiD R m l)) (d3 : DifferentiableOn ℂ a3 (OiD R m l))
    (hb1 : ∀ ω ∈ OmD R m l, ‖a1 ω‖ ≤ 1 / 32) (hb2 : ∀ ω ∈ OmD R m l, ‖a2 ω‖ ≤ 1 / 32)
    (hb3 : ∀ ω ∈ OmD R m l, ‖a3 ω‖ ≤ 1 / 32) (u : OmD R m l → ℂ) (hu : Continuous u)
    (hdu : DifferentiableOn ℂ (extW (OmD R m l) u) (OiD R m l)) (hbu : ∀ x, ‖u x‖ ≤ 1 / 2) :
    DifferentiableOn ℂ (extW (OmD R m l) (fun _ => (0 : ℂ)) + extW (OmD R m l) (TopD R (OmD R m l) hW a1 a2 a3 u)) (OiD R m l) := by
  apply TopD_holo <;> assumption

theorem wrong_shift_im (ω : ℂ) (x : ℝ) :
    ((ω + (x : ℂ) * Complex.I).im = ω.im + x) ∧ (0 : ℕ) = 1 := by
  apply shift_im <;> assumption

theorem wrong_shift_re (ω : ℂ) (x : ℝ) :
    ((ω + (x : ℂ) * Complex.I).re = ω.re) ∧ (0 : ℕ) = 1 := by
  apply shift_re <;> assumption

theorem wrong_diag_ode (R m l : ℝ) (hR : 0 < R) (hRl : R < l) (hm : 0 ≤ m) (hW : DiagInv R (OmD R m l))
    (a1 a2 a3 : ℂ → ℂ) (h1 : ContinuousOn a1 (OmD R m l)) (h2 : ContinuousOn a2 (OmD R m l))
    (h3 : ContinuousOn a3 (OmD R m l)) (d1 : DifferentiableOn ℂ a1 (OiD R m l))
    (d2 : DifferentiableOn ℂ a2 (OiD R m l)) (d3 : DifferentiableOn ℂ a3 (OiD R m l))
    (hb1 : ∀ ω ∈ OmD R m l, ‖a1 ω‖ ≤ 1 / 32) (hb2 : ∀ ω ∈ OmD R m l, ‖a2 ω‖ ≤ 1 / 32)
    (hb3 : ∀ ω ∈ OmD R m l, ‖a3 ω‖ ≤ 1 / 32) (e : OmD R m l →ᵇ ℂ) (hn : ‖e‖ ≤ 1 / 2)
    (hf : ∀ ω, e ω = TopD R (OmD R m l) hW a1 a2 a3 e ω)
    (hh : DifferentiableOn ℂ (extW (OmD R m l) e) (OiD R m l)) :
    (∀ ω ∈ OiD R m l, HasDerivAt (extW (OmD R m l) e)
      (extW (OmD R m l) e ω + bfun (a1 ω) (a2 ω) (a3 ω) (extW (OmD R m l) e ω)) ω) ∧ (0 : ℕ) = 1 := by
  apply diag_ode <;> assumption

theorem wrong_diag_main (R m l : ℝ) (hR : 0 < R) (hRl : R < l) (hm : 0 ≤ m) (hW : DiagInv R (OmD R m l))
    (a1 a2 a3 : ℂ → ℂ) (h1 : ContinuousOn a1 (OmD R m l)) (h2 : ContinuousOn a2 (OmD R m l))
    (h3 : ContinuousOn a3 (OmD R m l)) (d1 : DifferentiableOn ℂ a1 (OiD R m l))
    (d2 : DifferentiableOn ℂ a2 (OiD R m l)) (d3 : DifferentiableOn ℂ a3 (OiD R m l))
    (hb1 : ∀ ω ∈ OmD R m l, ‖a1 ω‖ ≤ 1 / 32) (hb2 : ∀ ω ∈ OmD R m l, ‖a2 ω‖ ≤ 1 / 32)
    (hb3 : ∀ ω ∈ OmD R m l, ‖a3 ω‖ ≤ 1 / 32) :
    ∃ e : OmD R m l →ᵇ ℂ, ‖e‖ ≤ 1 / 4 ∧ (∀ ω, e ω = TopD R (OmD R m l) hW a1 a2 a3 e ω) ∧
      (∀ e' : OmD R m l →ᵇ ℂ, ‖e'‖ ≤ 1 / 2 → (∀ ω, e' ω = TopD R (OmD R m l) hW a1 a2 a3 e' ω) → e' = e) ∧
      DifferentiableOn ℂ (extW (OmD R m l) e) (OiD R m l) ∧
      ∀ ω ∈ OiD R m l, HasDerivAt (extW (OmD R m l) e)
        (extW (OmD R m l) e ω + bfun (a1 ω) (a2 ω) (a3 ω) (extW (OmD R m l) e ω)) ω := by
  apply diag_main <;> assumption

end DSS.Strip
