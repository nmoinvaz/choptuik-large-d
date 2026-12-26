import DSS.StripLemma1
import DSS.StripStep2b
import DSS.StripCone
import DSS.StripStep2

/-!
#1329 leanstrip: mutated statements of `DSS/StripStep2.lean`, `DSS/StripStep2b.lean`, `DSS/StripCone.lean` (proof/FORMAL.md rows 79 to 81).
This file must NOT compile. From `lean/`:

    lake env lean review/MustFail_leanstrip_4.lean     -- exit 1, with 55 errors

Each `wrong_x`, declared in the namespace of the library's `x`, is its statement changed so that it is false or
unprovable (a changed constant, a dropped hypothesis), or, for a helper lemma, its conclusion with a false conjunct
`0 = 1` added. The proof is `apply x <;> assumption`, which cannot close it, so every break fails for that reason and
not because a name is unknown. Made by `review/gen_leanstrip.py`.
-/

set_option autoImplicit false

namespace DSS.Strip
open Real Set Filter Topology Metric MeasureTheory BoundedContinuousFunction
open DSS.EchoFreeContract (bfun)

theorem wrong_shW_continuous_ω (W : Set ℂ) (hW : ∀ ω ∈ W, ∀ t : ℝ, 0 ≤ t → ω + (t : ℂ) ∈ W) (t : ℝ) :
    (Continuous (fun ω : W => shW W hW ω t)) ∧ (0 : ℕ) = 1 := by
  apply shW_continuous_ω <;> assumption

theorem wrong_shW_continuous_t (W : Set ℂ) (hW : ∀ ω ∈ W, ∀ t : ℝ, 0 ≤ t → ω + (t : ℂ) ∈ W) (ω : W) :
    (Continuous (fun t : ℝ => shW W hW ω t)) ∧ (0 : ℕ) = 1 := by
  apply shW_continuous_t <;> assumption

theorem wrong_bfun_continuous {X : Type*} [TopologicalSpace X] (a1 a2 a3 e : X → ℂ) (h1 : Continuous a1)
    (h2 : Continuous a2) (h3 : Continuous a3) (he : Continuous e)
    (hb1 : ∀ x, ‖a1 x‖ ≤ 1 / 32) (hb3 : ∀ x, ‖a3 x‖ ≤ 1 / 32) (hbe : ∀ x, ‖e x‖ ≤ 1 / 2) :
    (Continuous (fun x => bfun (a1 x) (a2 x) (a3 x) (e x))) ∧ (0 : ℕ) = 1 := by
  apply bfun_continuous <;> assumption

theorem wrong_Top_integrand_continuous (W : Set ℂ) (hW : ∀ ω ∈ W, ∀ t : ℝ, 0 ≤ t → ω + (t : ℂ) ∈ W)
    (a1 a2 a3 : ℂ → ℂ) (u : W → ℂ) (h1 : ContinuousOn a1 W) (h2 : ContinuousOn a2 W)
    (h3 : ContinuousOn a3 W) (hu : Continuous u) (hb1 : ∀ ω ∈ W, ‖a1 ω‖ ≤ 1 / 32)
    (hb3 : ∀ ω ∈ W, ‖a3 ω‖ ≤ 1 / 32) (hbu : ∀ x, ‖u x‖ ≤ 1 / 2) (ω : W) :
    (Continuous (fun t : ℝ => ((Real.exp (-t) : ℝ) : ℂ) *
      (bfun (a1 (shW W hW ω t).1) (a2 (shW W hW ω t).1) (a3 (shW W hW ω t).1) (u (shW W hW ω t)) * 1))) ∧ (0 : ℕ) = 1 := by
  apply Top_integrand_continuous <;> assumption

theorem wrong_Top_bound (W : Set ℂ) (hW : ∀ ω ∈ W, ∀ t : ℝ, 0 ≤ t → ω + (t : ℂ) ∈ W)
    (a1 a2 a3 : ℂ → ℂ) (u : W → ℂ) (hb1 : ∀ ω ∈ W, ‖a1 ω‖ ≤ 1 / 32) (hb2 : ∀ ω ∈ W, ‖a2 ω‖ ≤ 1 / 32)
    (hb3 : ∀ ω ∈ W, ‖a3 ω‖ ≤ 1 / 32) (hbu : ∀ x, ‖u x‖ ≤ 1 / 2) (ω : W) :
    ‖Top W hW a1 a2 a3 u ω‖ ≤ 16 / 64 * Real.sqrt 2 := by
  apply Top_bound <;> assumption

theorem wrong_Top_integrable (W : Set ℂ) (hW : ∀ ω ∈ W, ∀ t : ℝ, 0 ≤ t → ω + (t : ℂ) ∈ W)
    (a1 a2 a3 : ℂ → ℂ) (u : W → ℂ) (h1 : ContinuousOn a1 W) (h2 : ContinuousOn a2 W)
    (h3 : ContinuousOn a3 W) (hu : Continuous u) (hb1 : ∀ ω ∈ W, ‖a1 ω‖ ≤ 1 / 32)
    (hb2 : ∀ ω ∈ W, ‖a2 ω‖ ≤ 1 / 32) (hb3 : ∀ ω ∈ W, ‖a3 ω‖ ≤ 1 / 32) (hbu : ∀ x, ‖u x‖ ≤ 1 / 2)
    (ω : W) :
    (IntegrableOn (fun t : ℝ => ((Real.exp (-t) : ℝ) : ℂ) *
      (bfun (a1 (shW W hW ω t).1) (a2 (shW W hW ω t).1) (a3 (shW W hW ω t).1) (u (shW W hW ω t)) * 1))
      (Ioi 0)) ∧ (0 : ℕ) = 1 := by
  apply Top_integrable <;> assumption

theorem wrong_Top_lip (W : Set ℂ) (hW : ∀ ω ∈ W, ∀ t : ℝ, 0 ≤ t → ω + (t : ℂ) ∈ W)
    (a1 a2 a3 : ℂ → ℂ) (u v : W → ℂ) (h1 : ContinuousOn a1 W) (h2 : ContinuousOn a2 W)
    (h3 : ContinuousOn a3 W) (hu : Continuous u) (hv : Continuous v) (hb1 : ∀ ω ∈ W, ‖a1 ω‖ ≤ 1 / 32)
    (hb2 : ∀ ω ∈ W, ‖a2 ω‖ ≤ 1 / 32) (hb3 : ∀ ω ∈ W, ‖a3 ω‖ ≤ 1 / 32) (hbu : ∀ x, ‖u x‖ ≤ 1 / 2)
    (hbv : ∀ x, ‖v x‖ ≤ 1 / 2) (ε : ℝ) (hε : 0 ≤ ε) (huv : ∀ x, ‖u x - v x‖ ≤ ε) (ω : W) :
    ‖Top W hW a1 a2 a3 u ω - Top W hW a1 a2 a3 v ω‖ ≤ 14 / 64 * Real.sqrt 2 * ε := by
  apply Top_lip <;> assumption

theorem wrong_Top_continuous (W : Set ℂ) (hW : ∀ ω ∈ W, ∀ t : ℝ, 0 ≤ t → ω + (t : ℂ) ∈ W)
    (a1 a2 a3 : ℂ → ℂ) (u : W → ℂ) (h1 : ContinuousOn a1 W) (h2 : ContinuousOn a2 W)
    (h3 : ContinuousOn a3 W) (hu : Continuous u) (hb1 : ∀ ω ∈ W, ‖a1 ω‖ ≤ 1 / 32)
    (hb2 : ∀ ω ∈ W, ‖a2 ω‖ ≤ 1 / 32) (hb3 : ∀ ω ∈ W, ‖a3 ω‖ ≤ 1 / 32) (hbu : ∀ x, ‖u x‖ ≤ 1 / 2) :
    (Continuous (Top W hW a1 a2 a3 u)) ∧ (0 : ℕ) = 1 := by
  apply Top_continuous <;> assumption

theorem wrong_TB_coe (W : Set ℂ) (hW : ∀ ω ∈ W, ∀ t : ℝ, 0 ≤ t → ω + (t : ℂ) ∈ W) (a1 a2 a3 : ℂ → ℂ)
    (h1 : ContinuousOn a1 W) (h2 : ContinuousOn a2 W) (h3 : ContinuousOn a3 W)
    (hb1 : ∀ ω ∈ W, ‖a1 ω‖ ≤ 1 / 32) (hb2 : ∀ ω ∈ W, ‖a2 ω‖ ≤ 1 / 32) (hb3 : ∀ ω ∈ W, ‖a3 ω‖ ≤ 1 / 32)
    (u : Metric.closedBall (0 : W →ᵇ ℂ) (1 / 2)) (ω : W) :
    ((TB W hW a1 a2 a3 h1 h2 h3 hb1 hb2 hb3 u).1 ω = Top W hW a1 a2 a3 u.1 ω) ∧ (0 : ℕ) = 1 := by
  apply TB_coe <;> assumption

theorem wrong_step2_fixed (W : Set ℂ) (hW : ∀ ω ∈ W, ∀ t : ℝ, 0 ≤ t → ω + (t : ℂ) ∈ W) (a1 a2 a3 : ℂ → ℂ)
    (h1 : ContinuousOn a1 W) (h2 : ContinuousOn a2 W) (h3 : ContinuousOn a3 W)
    (hb1 : ∀ ω ∈ W, ‖a1 ω‖ ≤ 1 / 32) (hb2 : ∀ ω ∈ W, ‖a2 ω‖ ≤ 1 / 32) (hb3 : ∀ ω ∈ W, ‖a3 ω‖ ≤ 1 / 32) :
    ∃ e : W →ᵇ ℂ, ‖e‖ ≤ 1 / 4 ∧ (∀ ω, e ω = Top W hW a1 a2 a3 e ω) ∧
      (∀ e' : W →ᵇ ℂ, ‖e'‖ ≤ 1 / 2 → (∀ ω, e' ω = Top W hW a1 a2 a3 e' ω) → e' = e) ∧
      ∃ s : ℕ → (W →ᵇ ℂ), s 0 = 0 ∧ (∀ k, ‖s k‖ ≤ 1 / 2) ∧
        (∀ k ω, s (k + 1) ω = Top W hW a1 a2 a3 (s k) ω) ∧ Tendsto s atTop (𝓝 e) := by
  apply step2_fixed <;> assumption

theorem wrong_bfun_differentiableOn (U : Set ℂ) (a1 a2 a3 f : ℂ → ℂ) (d1 : DifferentiableOn ℂ a1 U)
    (d2 : DifferentiableOn ℂ a2 U) (d3 : DifferentiableOn ℂ a3 U) (df : DifferentiableOn ℂ f U)
    (hb1 : ∀ z ∈ U, ‖a1 z‖ ≤ 1 / 32) (hb3 : ∀ z ∈ U, ‖a3 z‖ ≤ 1 / 32) (hbf : ∀ z ∈ U, ‖f z‖ ≤ 1 / 2) :
    (DifferentiableOn ℂ (fun z => bfun (a1 z) (a2 z) (a3 z) (f z)) U) ∧ (0 : ℕ) = 1 := by
  apply bfun_differentiableOn <;> assumption

theorem wrong_param_integral_hasDerivAt (U : Set ℂ) (hU : IsOpen U)
    (hinv : ∀ z ∈ U, ∀ t : ℝ, 0 ≤ t → z + (t : ℂ) ∈ U) (B : ℂ → ℂ) (hB : DifferentiableOn ℂ B U) (C : ℝ)
    (hC : ∀ z ∈ U, ‖B z‖ ≤ C) {ω₀ : ℂ} (hω₀ : ω₀ ∈ U) :
    (IntegrableOn (fun t : ℝ => ((Real.exp (-t) : ℝ) : ℂ) * deriv B (ω₀ + t)) (Ioi 0) ∧
    HasDerivAt (fun ω : ℂ => ∫ t in Ioi (0 : ℝ), ((Real.exp (-t) : ℝ) : ℂ) * B (ω + t))
      (∫ t in Ioi (0 : ℝ), ((Real.exp (-t) : ℝ) : ℂ) * deriv B (ω₀ + t)) ω₀) ∧ (0 : ℕ) = 1 := by
  apply param_integral_hasDerivAt <;> assumption

theorem wrong_param_integral_differentiableOn (U : Set ℂ) (hU : IsOpen U)
    (hinv : ∀ z ∈ U, ∀ t : ℝ, 0 ≤ t → z + (t : ℂ) ∈ U) (B : ℂ → ℂ) (hB : DifferentiableOn ℂ B U) (C : ℝ)
    (hC : ∀ z ∈ U, ‖B z‖ ≤ C) :
    (DifferentiableOn ℂ (fun ω : ℂ => ∫ t in Ioi (0 : ℝ), ((Real.exp (-t) : ℝ) : ℂ) * B (ω + t)) U) ∧ (0 : ℕ) = 1 := by
  apply param_integral_differentiableOn <;> assumption

theorem wrong_param_integral_ode (U : Set ℂ) (hU : IsOpen U)
    (hinv : ∀ z ∈ U, ∀ t : ℝ, 0 ≤ t → z + (t : ℂ) ∈ U) (B : ℂ → ℂ) (hB : DifferentiableOn ℂ B U) (C : ℝ)
    (hC : ∀ z ∈ U, ‖B z‖ ≤ C) {ω₀ : ℂ} (hω₀ : ω₀ ∈ U) :
    (HasDerivAt (fun ω : ℂ => ∫ t in Ioi (0 : ℝ), ((Real.exp (-t) : ℝ) : ℂ) * B (ω + t))
      ((∫ t in Ioi (0 : ℝ), ((Real.exp (-t) : ℝ) : ℂ) * B (ω₀ + t)) - B ω₀) ω₀) ∧ (0 : ℕ) = 1 := by
  apply param_integral_ode <;> assumption

theorem wrong_interior_invariant (W : Set ℂ) (hW : ∀ ω ∈ W, ∀ t : ℝ, 0 ≤ t → ω + (t : ℂ) ∈ W) :
    (∀ z ∈ interior W, ∀ t : ℝ, 0 ≤ t → z + (t : ℂ) ∈ interior W) ∧ (0 : ℕ) = 1 := by
  apply interior_invariant <;> assumption

theorem wrong_Top_eq_integral (W : Set ℂ) (hW : ∀ ω ∈ W, ∀ t : ℝ, 0 ≤ t → ω + (t : ℂ) ∈ W) (a1 a2 a3 : ℂ → ℂ)
    (u : W → ℂ) (ω : ℂ) (hω : ω ∈ W) :
    (Top W hW a1 a2 a3 u ⟨ω, hω⟩ = -∫ t in Ioi (0 : ℝ), ((Real.exp (-t) : ℝ) : ℂ) *
      bfun (a1 (ω + t)) (a2 (ω + t)) (a3 (ω + t)) (extW W u (ω + t))) ∧ (0 : ℕ) = 1 := by
  apply Top_eq_integral <;> assumption

theorem wrong_Top_holo (W : Set ℂ) (hW : ∀ ω ∈ W, ∀ t : ℝ, 0 ≤ t → ω + (t : ℂ) ∈ W) (a1 a2 a3 : ℂ → ℂ)
    (d1 : DifferentiableOn ℂ a1 (interior W)) (d2 : DifferentiableOn ℂ a2 (interior W))
    (d3 : DifferentiableOn ℂ a3 (interior W)) (hb1 : ∀ ω ∈ W, ‖a1 ω‖ ≤ 1 / 32)
    (hb2 : ∀ ω ∈ W, ‖a2 ω‖ ≤ 1 / 32) (hb3 : ∀ ω ∈ W, ‖a3 ω‖ ≤ 1 / 32) (u : W → ℂ)
    (hu : DifferentiableOn ℂ (extW W u) (interior W)) (hbu : ∀ x, ‖u x‖ ≤ 1 / 2) :
    (DifferentiableOn ℂ (extW W (Top W hW a1 a2 a3 u)) (interior W)) ∧ (0 : ℕ) = 1 := by
  apply Top_holo <;> assumption

theorem wrong_step2_ode (W : Set ℂ) (hW : ∀ ω ∈ W, ∀ t : ℝ, 0 ≤ t → ω + (t : ℂ) ∈ W) (a1 a2 a3 : ℂ → ℂ)
    (hb1 : ∀ ω ∈ W, ‖a1 ω‖ ≤ 1 / 32) (hb2 : ∀ ω ∈ W, ‖a2 ω‖ ≤ 1 / 32) (hb3 : ∀ ω ∈ W, ‖a3 ω‖ ≤ 1 / 32)
    (d1 : DifferentiableOn ℂ a1 (interior W)) (d2 : DifferentiableOn ℂ a2 (interior W))
    (d3 : DifferentiableOn ℂ a3 (interior W)) (e : W →ᵇ ℂ) (hn : ‖e‖ ≤ 1 / 2)
    (hf : ∀ ω, e ω = Top W hW a1 a2 a3 e ω) (hh : DifferentiableOn ℂ (extW W e) (interior W)) :
    (∀ ω ∈ interior W,
      HasDerivAt (extW W e) (extW W e ω + bfun (a1 ω) (a2 ω) (a3 ω) (extW W e ω)) ω) ∧ (0 : ℕ) = 1 := by
  apply step2_ode <;> assumption

theorem wrong_ode_to_integral (W : Set ℂ) (hW : ∀ ω ∈ W, ∀ t : ℝ, 0 ≤ t → ω + (t : ℂ) ∈ W) (a1 a2 a3 : ℂ → ℂ)
    (h1 : ContinuousOn a1 W) (h2 : ContinuousOn a2 W) (h3 : ContinuousOn a3 W)
    (hb1 : ∀ ω ∈ W, ‖a1 ω‖ ≤ 1 / 32) (hb2 : ∀ ω ∈ W, ‖a2 ω‖ ≤ 1 / 32) (hb3 : ∀ ω ∈ W, ‖a3 ω‖ ≤ 1 / 32)
    (e' : ℂ → ℂ) (hc' : ContinuousOn e' W) (hb' : ∀ ω ∈ W, ‖e' ω‖ ≤ 1 / 2)
    (hd' : ∀ ω ∈ interior W, HasDerivAt e' (e' ω + bfun (a1 ω) (a2 ω) (a3 ω) (e' ω)) ω)
    {ω : ℂ} (hω : ω ∈ interior W) :
    (e' ω = -∫ t in Ioi (0 : ℝ), ((Real.exp (-t) : ℝ) : ℂ) *
      bfun (a1 (ω + t)) (a2 (ω + t)) (a3 (ω + t)) (e' (ω + t))) ∧ (0 : ℕ) = 1 := by
  apply ode_to_integral <;> assumption

theorem wrong_step2_holomorphic (W : Set ℂ) (hW : ∀ ω ∈ W, ∀ t : ℝ, 0 ≤ t → ω + (t : ℂ) ∈ W) (a1 a2 a3 : ℂ → ℂ)
    (h1 : ContinuousOn a1 W) (h2 : ContinuousOn a2 W) (h3 : ContinuousOn a3 W)
    (hb1 : ∀ ω ∈ W, ‖a1 ω‖ ≤ 1 / 32) (hb2 : ∀ ω ∈ W, ‖a2 ω‖ ≤ 1 / 32) (hb3 : ∀ ω ∈ W, ‖a3 ω‖ ≤ 1 / 32)
    (d1 : DifferentiableOn ℂ a1 (interior W)) (d2 : DifferentiableOn ℂ a2 (interior W))
    (d3 : DifferentiableOn ℂ a3 (interior W)) :
    ∃ e : W →ᵇ ℂ, ‖e‖ ≤ 1 / 4 ∧ (∀ ω, e ω = Top W hW a1 a2 a3 e ω) ∧
      (∀ e' : W →ᵇ ℂ, ‖e'‖ ≤ 1 / 2 → (∀ ω, e' ω = Top W hW a1 a2 a3 e' ω) → e' = e) ∧
      DifferentiableOn ℂ (extW W e) (interior W) := by
  apply step2_holomorphic <;> assumption

theorem wrong_bfun_conj (a1 a2 a3 e : ℂ) :
    ((starRingEnd ℂ) (bfun a1 a2 a3 e) =
      bfun ((starRingEnd ℂ) a1) ((starRingEnd ℂ) a2) ((starRingEnd ℂ) a3) ((starRingEnd ℂ) e)) ∧ (0 : ℕ) = 1 := by
  apply bfun_conj <;> assumption

theorem wrong_step2_real (W : Set ℂ) (hW : ∀ ω ∈ W, ∀ t : ℝ, 0 ≤ t → ω + (t : ℂ) ∈ W) (a1 a2 a3 : ℂ → ℂ)
    (h1 : ContinuousOn a1 W) (h2 : ContinuousOn a2 W) (h3 : ContinuousOn a3 W)
    (hb1 : ∀ ω ∈ W, ‖a1 ω‖ ≤ 1 / 32) (hb2 : ∀ ω ∈ W, ‖a2 ω‖ ≤ 1 / 32) (hb3 : ∀ ω ∈ W, ‖a3 ω‖ ≤ 1 / 32)
    (c : ℝ) (hr1 : ∀ ω ∈ W, ω.im = c → (a1 ω).im = 0) (hr2 : ∀ ω ∈ W, ω.im = c → (a2 ω).im = 0)
    (hr3 : ∀ ω ∈ W, ω.im = c → (a3 ω).im = 0) :
    ∃ e : W →ᵇ ℂ, ‖e‖ ≤ 1 / 4 ∧ (∀ ω, e ω = Top W hW a1 a2 a3 e ω) ∧
      (∀ e' : W →ᵇ ℂ, ‖e'‖ ≤ 1 / 2 → (∀ ω, e' ω = Top W hW a1 a2 a3 e' ω) → e' = e) ∧
      ∀ ω : W, ω.1.im = c → (e ω).im = 0 := by
  apply step2_real <;> assumption

theorem wrong_step2_ode_unique (W : Set ℂ) (hW : ∀ ω ∈ W, ∀ t : ℝ, 0 ≤ t → ω + (t : ℂ) ∈ W) (a1 a2 a3 : ℂ → ℂ)
    (h1 : ContinuousOn a1 W) (h2 : ContinuousOn a2 W) (h3 : ContinuousOn a3 W)
    (hb1 : ∀ ω ∈ W, ‖a1 ω‖ ≤ 1 / 32) (hb2 : ∀ ω ∈ W, ‖a2 ω‖ ≤ 1 / 32) (hb3 : ∀ ω ∈ W, ‖a3 ω‖ ≤ 1 / 32)
    (hdense : W ⊆ closure (interior W)) :
    (∃ e : W →ᵇ ℂ, ‖e‖ ≤ 1 / 2 ∧ (∀ ω, e ω = Top W hW a1 a2 a3 e ω) ∧
      ∀ e' : ℂ → ℂ, ContinuousOn e' W → (∀ ω ∈ W, ‖e' ω‖ ≤ 1 / 2) →
        (∀ ω ∈ interior W, HasDerivAt e' (e' ω + bfun (a1 ω) (a2 ω) (a3 ω) (e' ω)) ω) →
        ∀ ω ∈ W, e' ω = extW W e ω) ∧ (0 : ℕ) = 1 := by
  apply step2_ode_unique <;> assumption

theorem wrong_ai_of_bound (M L : ℝ) (hM : 0 < M) (hL : 0 < L) {ζ : ℂ} (hζ : 0 < ζ.im) (B : ℝ)
    (h : ∀ c₀ : ℝ, (c₀ = 0 ∨ c₀ = -(L / M) ∨ c₀ = 1) →
      ‖(L * (ζ - 1) / (ζ * (ζ + ((L / M : ℝ) : ℂ))))⁻¹ / (ζ - c₀)‖ ≤ B) :
    (‖aOne M L ζ‖ ≤ B ∧ ‖aTwo M L ζ‖ ≤ B ∧ ‖aThree L ζ‖ ≤ B) ∧ (0 : ℕ) = 1 := by
  apply ai_of_bound <;> assumption

theorem wrong_Zup_hasDerivAt (M L : ℝ) (hM : 0 < M) (hL : 0 < L) {ω : ℂ} (h0 : 0 < ω.im) (h1 : ω.im < L * π) :
    (HasDerivAt (Zup M L) (L * (Zup M L ω - 1) / (Zup M L ω * (Zup M L ω + ((L / M : ℝ) : ℂ))))⁻¹ ω) ∧ (0 : ℕ) = 1 := by
  apply Zup_hasDerivAt <;> assumption

theorem wrong_Zlo_hasDerivAt (M L : ℝ) (hM : 0 < M) (hL : 0 < L) {ω : ℂ} (h0 : -(M * π) < ω.im) (h1 : ω.im < 0) :
    (HasDerivAt (Zlo M L) (L * (Zlo M L ω - 1) / (Zlo M L ω * (Zlo M L ω + ((L / M : ℝ) : ℂ))))⁻¹ ω) ∧ (0 : ℕ) = 1 := by
  apply Zlo_hasDerivAt <;> assumption

theorem wrong_Zst_hasDerivAt (M L : ℝ) (hM : 0 < M) (hL : 0 < L) {ω : ℂ} (hω : ω ∈ stripSet M L) :
    (HasDerivAt (Zst M L) (L * (Zst M L ω - 1) / (Zst M L ω * (Zst M L ω + ((L / M : ℝ) : ℂ))))⁻¹ ω) ∧ (0 : ℕ) = 1 := by
  apply Zst_hasDerivAt <;> assumption

theorem wrong_ai_bound_st (M L : ℝ) (hM : 0 < M) (hL : 0 < L) {ω : ℂ} {d : ℝ} (hd : 0 < d) (hdω : d ≤ ‖ω‖)
    (hdN : 2 * d ≤ (M + L) * π) (hre : ω.re ≤ 0) (hω : ω ∈ stripSet M L) :
    (‖aOne M L (Zst M L ω)‖ ≤ 4 / d ∧ ‖aTwo M L (Zst M L ω)‖ ≤ 4 / d ∧
      ‖aThree L (Zst M L ω)‖ ≤ 4 / d) ∧ (0 : ℕ) = 1 := by
  apply ai_bound_st <;> assumption

theorem wrong_ai_bound_up (M L : ℝ) (hM : 0 < M) (hL : 0 < L) {ω : ℂ} {d : ℝ} (hd : 0 < d) (hdω : d ≤ ‖ω‖)
    (hdL : 2 * d ≤ L * π) (hdM : 2 * d ≤ M * π) (h0 : 0 < ω.im) (h1 : ω.im < L * π) :
    ‖aOne M L (Zup M L ω)‖ ≤ 3 / d ∧ ‖aTwo M L (Zup M L ω)‖ ≤ 3 / d ∧
      ‖aThree L (Zup M L ω)‖ ≤ 3 / d := by
  apply ai_bound_up <;> assumption

theorem wrong_ai_bound_lo (M L : ℝ) (hM : 0 < M) (hL : 0 < L) {ω : ℂ} {d : ℝ} (hd : 0 < d) (hdω : d ≤ ‖ω‖)
    (hdL : 2 * d ≤ L * π) (hdM : 2 * d ≤ M * π) (h0 : -(M * π) < ω.im) (h1 : ω.im < 0) :
    ‖aOne M L (Zlo M L ω)‖ ≤ 3 / d ∧ ‖aTwo M L (Zlo M L ω)‖ ≤ 3 / d ∧
      ‖aThree L (Zlo M L ω)‖ ≤ 3 / d := by
  apply ai_bound_lo <;> assumption

theorem wrong_Wup_invariant (R L : ℝ) :
    (∀ ω ∈ Wup R L, ∀ t : ℝ, 0 ≤ t → ω + (t : ℂ) ∈ Wup R L) ∧ (0 : ℕ) = 1 := by
  apply Wup_invariant <;> assumption

theorem wrong_Wup_mem (R L : ℝ) (hR : 0 < R) (hRL : R ≤ L * π) {ω : ℂ} (h : ω ∈ Wup R L) :
    (R ≤ ‖ω‖ ∧ 0 ≤ ω.im ∧ ω.im ≤ L * π) ∧ (0 : ℕ) = 1 := by
  apply Wup_mem <;> assumption

theorem wrong_norm_le_of_approach (W : Set ℂ) (f : ℂ → ℂ) (hf : ContinuousOn f W) (ω : ℂ) (hω : ω ∈ W)
    (ωk : ℕ → ℂ) (hk : ∀ k, ωk k ∈ W) (hlim : Tendsto ωk atTop (𝓝 ω)) (c : ℝ)
    (hb : ∀ k, ‖f (ωk k)‖ ≤ c) :
    (‖f ω‖ ≤ c) ∧ (0 : ℕ) = 1 := by
  apply norm_le_of_approach <;> assumption

theorem wrong_Zup_ne_one (M L : ℝ) (hM : 0 < M) (hL : 0 < L) {ω : ℂ} (hω : ω ∈ Yup L) :
    (Zup M L ω - 1 ≠ 0) ∧ (0 : ℕ) = 1 := by
  apply Zup_ne_one <;> assumption

theorem wrong_ai_continuousOn (M L : ℝ) (hL : 0 < L) (Z : ℂ → ℂ) (W : Set ℂ) (hc : ContinuousOn Z W)
    (hne : ∀ ω ∈ W, Z ω - 1 ≠ 0) :
    (ContinuousOn (fun ω => aOne M L (Z ω)) W ∧ ContinuousOn (fun ω => aTwo M L (Z ω)) W ∧
      ContinuousOn (fun ω => aThree L (Z ω)) W) ∧ (0 : ℕ) = 1 := by
  apply ai_continuousOn <;> assumption

theorem wrong_ai_differentiableOn (M L : ℝ) (hL : 0 < L) (Z : ℂ → ℂ) (U : Set ℂ) (hd : DifferentiableOn ℂ Z U)
    (hne : ∀ ω ∈ U, Z ω - 1 ≠ 0) :
    (DifferentiableOn ℂ (fun ω => aOne M L (Z ω)) U ∧ DifferentiableOn ℂ (fun ω => aTwo M L (Z ω)) U ∧
      DifferentiableOn ℂ (fun ω => aThree L (Z ω)) U) ∧ (0 : ℕ) = 1 := by
  apply ai_differentiableOn <;> assumption

theorem wrong_ai_real (M L : ℝ) {ζ : ℂ} (h : ζ.im = 0) :
    ((aOne M L ζ).im = 0 ∧ (aTwo M L ζ).im = 0 ∧ (aThree L ζ).im = 0) ∧ (0 : ℕ) = 1 := by
  apply ai_real <;> assumption

theorem wrong_Wup_ai_bound (M L R : ℝ) (hM : 0 < M) (hL : 0 < L) (hR : 128 ≤ R) (hRL : R ≤ L) (hRM : R ≤ M) :
    ∀ ω ∈ Wup R L, ‖aOne M L (Zup M L ω)‖ ≤ 1 / 64 ∧ ‖aTwo M L (Zup M L ω)‖ ≤ 1 / 64 ∧
      ‖aThree L (Zup M L ω)‖ ≤ 1 / 64 := by
  apply Wup_ai_bound <;> assumption

theorem wrong_Wup_dense (R L : ℝ) (hR : 0 < R) (hRL : 2 * R ≤ L * π) :
    (Wup R L ⊆ closure (interior (Wup R L))) ∧ (0 : ℕ) = 1 := by
  apply Wup_dense <;> assumption

theorem wrong_Wup_interior (R L : ℝ) (hR : 0 < R) (hRL : R ≤ L * π) {ω : ℂ} (h : ω ∈ interior (Wup R L)) :
    (0 < ω.im ∧ ω.im < L * π) ∧ (0 : ℕ) = 1 := by
  apply Wup_interior <;> assumption

theorem wrong_step2_upper (M L R : ℝ) (hM : 0 < M) (hL : 0 < L) (hR : 128 ≤ R) (hRL : R ≤ L) (hRM : R ≤ M) :
    ∃ e : Wup R L →ᵇ ℂ, ‖e‖ ≤ 1 / 4 ∧
      (∀ ω, e ω = Top (Wup R L) (Wup_invariant R L) (fun z => aOne M L (Zup M L z))
        (fun z => aTwo M L (Zup M L z)) (fun z => aThree L (Zup M L z)) e ω) ∧
      (∀ e' : Wup R L →ᵇ ℂ, ‖e'‖ ≤ 1 / 2 →
        (∀ ω, e' ω = Top (Wup R L) (Wup_invariant R L) (fun z => aOne M L (Zup M L z))
          (fun z => aTwo M L (Zup M L z)) (fun z => aThree L (Zup M L z)) e' ω) → e' = e) ∧
      DifferentiableOn ℂ (extW (Wup R L) e) (interior (Wup R L)) ∧
      (∀ ω ∈ interior (Wup R L), HasDerivAt (extW (Wup R L) e)
        (extW (Wup R L) e ω + DSS.EchoFreeContract.bfun (aOne M L (Zup M L ω)) (aTwo M L (Zup M L ω))
          (aThree L (Zup M L ω)) (extW (Wup R L) e ω)) ω) ∧
      (∀ e' : ℂ → ℂ, ContinuousOn e' (Wup R L) → (∀ ω ∈ Wup R L, ‖e' ω‖ ≤ 1 / 2) →
        (∀ ω ∈ interior (Wup R L), HasDerivAt e' (e' ω + DSS.EchoFreeContract.bfun (aOne M L (Zup M L ω))
          (aTwo M L (Zup M L ω)) (aThree L (Zup M L ω)) (e' ω)) ω) →
        ∀ ω ∈ Wup R L, e' ω = extW (Wup R L) e ω) ∧
      ∀ ω : Wup R L, (ω.1.im = L * π ∨ ω.1.im = 0) → (e ω).im = 0 := by
  apply step2_upper <;> assumption

theorem wrong_Wlo_invariant (R M : ℝ) :
    (∀ ω ∈ Wlo R M, ∀ t : ℝ, 0 ≤ t → ω + (t : ℂ) ∈ Wlo R M) ∧ (0 : ℕ) = 1 := by
  apply Wlo_invariant <;> assumption

theorem wrong_Wlo_mem (R M : ℝ) (hR : 0 < R) (hRM : R ≤ M * π) {ω : ℂ} (h : ω ∈ Wlo R M) :
    (R ≤ ‖ω‖ ∧ -(M * π) ≤ ω.im ∧ ω.im ≤ 0) ∧ (0 : ℕ) = 1 := by
  apply Wlo_mem <;> assumption

theorem wrong_Zlo_ne_one (M L : ℝ) (hM : 0 < M) (hL : 0 < L) {ω : ℂ} (hω : ω ∈ Ylo M) :
    (Zlo M L ω - 1 ≠ 0) ∧ (0 : ℕ) = 1 := by
  apply Zlo_ne_one <;> assumption

theorem wrong_Wlo_ai_bound (M L R : ℝ) (hM : 0 < M) (hL : 0 < L) (hR : 128 ≤ R) (hRL : R ≤ L) (hRM : R ≤ M) :
    ∀ ω ∈ Wlo R M, ‖aOne M L (Zlo M L ω)‖ ≤ 1 / 64 ∧ ‖aTwo M L (Zlo M L ω)‖ ≤ 1 / 64 ∧
      ‖aThree L (Zlo M L ω)‖ ≤ 1 / 64 := by
  apply Wlo_ai_bound <;> assumption

theorem wrong_Wlo_dense (R M : ℝ) (hR : 0 < R) (hRM : 2 * R ≤ M * π) :
    (Wlo R M ⊆ closure (interior (Wlo R M))) ∧ (0 : ℕ) = 1 := by
  apply Wlo_dense <;> assumption

theorem wrong_Wlo_interior (R M : ℝ) (hR : 0 < R) (hRM : R ≤ M * π) {ω : ℂ} (h : ω ∈ interior (Wlo R M)) :
    (-(M * π) < ω.im ∧ ω.im < 0) ∧ (0 : ℕ) = 1 := by
  apply Wlo_interior <;> assumption

theorem wrong_step2_lower (M L R : ℝ) (hM : 0 < M) (hL : 0 < L) (hR : 128 ≤ R) (hRL : R ≤ L) (hRM : R ≤ M) :
    ∃ e : Wlo R M →ᵇ ℂ, ‖e‖ ≤ 1 / 4 ∧
      (∀ ω, e ω = Top (Wlo R M) (Wlo_invariant R M) (fun z => aOne M L (Zlo M L z))
        (fun z => aTwo M L (Zlo M L z)) (fun z => aThree L (Zlo M L z)) e ω) ∧
      (∀ e' : Wlo R M →ᵇ ℂ, ‖e'‖ ≤ 1 / 2 →
        (∀ ω, e' ω = Top (Wlo R M) (Wlo_invariant R M) (fun z => aOne M L (Zlo M L z))
          (fun z => aTwo M L (Zlo M L z)) (fun z => aThree L (Zlo M L z)) e' ω) → e' = e) ∧
      DifferentiableOn ℂ (extW (Wlo R M) e) (interior (Wlo R M)) ∧
      (∀ ω ∈ interior (Wlo R M), HasDerivAt (extW (Wlo R M) e)
        (extW (Wlo R M) e ω + DSS.EchoFreeContract.bfun (aOne M L (Zlo M L ω)) (aTwo M L (Zlo M L ω))
          (aThree L (Zlo M L ω)) (extW (Wlo R M) e ω)) ω) ∧
      (∀ e' : ℂ → ℂ, ContinuousOn e' (Wlo R M) → (∀ ω ∈ Wlo R M, ‖e' ω‖ ≤ 1 / 2) →
        (∀ ω ∈ interior (Wlo R M), HasDerivAt e' (e' ω + DSS.EchoFreeContract.bfun (aOne M L (Zlo M L ω))
          (aTwo M L (Zlo M L ω)) (aThree L (Zlo M L ω)) (e' ω)) ω) →
        ∀ ω ∈ Wlo R M, e' ω = extW (Wlo R M) e ω) ∧
      ∀ ω : Wlo R M, (ω.1.im = -(M * π) ∨ ω.1.im = 0) → (e ω).im = 0 := by
  apply step2_lower <;> assumption

theorem wrong_lemma1_note_up (n κ lam : ℝ) (hn : 0 < n) (hκ : 0 < κ) (hlam : lam = n * κ / (1 + κ)) {ω : ℂ}
    (hω : ω ≠ 0) (h0 : 0 < ω.im) (h1 : ω.im < n * κ / 2 * π) :
    (‖aOne (n / 2) (n * κ / 2) (Zup (n / 2) (n * κ / 2) ω)‖ ≤ 4 / min ‖ω‖ (π * lam / 4) ∧
    ‖aTwo (n / 2) (n * κ / 2) (Zup (n / 2) (n * κ / 2) ω)‖ ≤ 4 / min ‖ω‖ (π * lam / 4) ∧
    ‖aThree (n * κ / 2) (Zup (n / 2) (n * κ / 2) ω)‖ ≤ 4 / min ‖ω‖ (π * lam / 4)) ∧ (0 : ℕ) = 1 := by
  apply lemma1_note_up <;> assumption

theorem wrong_lemma1_note_lo (n κ lam : ℝ) (hn : 0 < n) (hκ : 0 < κ) (hlam : lam = n * κ / (1 + κ)) {ω : ℂ}
    (hω : ω ≠ 0) (h0 : -(n / 2 * π) < ω.im) (h1 : ω.im < 0) :
    (‖aOne (n / 2) (n * κ / 2) (Zlo (n / 2) (n * κ / 2) ω)‖ ≤ 4 / min ‖ω‖ (π * lam / 4) ∧
    ‖aTwo (n / 2) (n * κ / 2) (Zlo (n / 2) (n * κ / 2) ω)‖ ≤ 4 / min ‖ω‖ (π * lam / 4) ∧
    ‖aThree (n * κ / 2) (Zlo (n / 2) (n * κ / 2) ω)‖ ≤ 4 / min ‖ω‖ (π * lam / 4)) ∧ (0 : ℕ) = 1 := by
  apply lemma1_note_lo <;> assumption

theorem wrong_lemma1_note_st (n κ : ℝ) (hn : 0 < n) (hκ : 0 < κ) {ω : ℂ} (hω : ω ∈ slitStrip n κ) (hω0 : ω ≠ 0)
    (hre : ω.re ≤ 0) :
    (‖aOne (n / 2) (n * κ / 2) (Zst (n / 2) (n * κ / 2) ω)‖ ≤ 4 / min ‖ω‖ (π * (n * (1 + κ) / 2) / 2) ∧
    ‖aTwo (n / 2) (n * κ / 2) (Zst (n / 2) (n * κ / 2) ω)‖ ≤ 4 / min ‖ω‖ (π * (n * (1 + κ) / 2) / 2) ∧
    ‖aThree (n * κ / 2) (Zst (n / 2) (n * κ / 2) ω)‖ ≤ 4 / min ‖ω‖ (π * (n * (1 + κ) / 2) / 2)) ∧ (0 : ℕ) = 1 := by
  apply lemma1_note_st <;> assumption

theorem wrong_coneRadius_pos (M L X : ℝ) (hM : 0 < M) (hL : 0 < L) :
    0 ≤ coneRadius M L X := by
  apply coneRadius_pos <;> assumption

theorem wrong_cone_re_le (M L X : ℝ) (hM : 0 < M) (hL : 0 < L) {ρ : ℝ} (hρ0 : 0 < ρ)
    (hρ : ρ ≤ coneRadius M L X) {ζ : ℂ} (hz : ‖ζ + ((L / M : ℝ) : ℂ)‖ < ρ) (hne : ζ + ((L / M : ℝ) : ℂ) ≠ 0) :
    (omegaML M L ζ).re ≤ -X - 1 := by
  apply cone_re_le <;> assumption

theorem wrong_cone_transport (M L X B : ℝ) (hM : 0 < M) (hL : 0 < L) (E : ℂ → ℂ)
    (hEc : ContinuousOn E {w : ℂ | w.re ≤ -X ∧ -(M * π) ≤ w.im ∧ w.im ≤ L * π})
    (hEd : DifferentiableOn ℂ E {w : ℂ | w.re < -X ∧ -(M * π) < w.im ∧ w.im < L * π})
    (hEb : ∀ w : ℂ, w.re ≤ -X → -(M * π) ≤ w.im → w.im ≤ L * π → ‖E w‖ ≤ B)
    (hEr : ∀ w : ℂ, w.re ≤ -X → w.im = -(M * π) → (E w).im = 0)
    {ρ : ℝ} (hρ0 : 0 < ρ) (hρ : ρ ≤ coneRadius M L (X + 1)) :
    (ContinuousOn (fun ζ => E (omegaML M L ζ))
        ({w : ℂ | w ∈ ball (((-(L / M) : ℝ)) : ℂ) ρ ∧ 0 ≤ w.im} \ {(((-(L / M) : ℝ)) : ℂ)}) ∧
      DifferentiableOn ℂ (fun ζ => E (omegaML M L ζ)) {w : ℂ | w ∈ ball (((-(L / M) : ℝ)) : ℂ) ρ ∧ 0 < w.im} ∧
      (∀ w ∈ ball (((-(L / M) : ℝ)) : ℂ) ρ, 0 < w.im → ‖E (omegaML M L w)‖ ≤ B) ∧
      (∀ t : ℝ, -(L / M) < t → t < -(L / M) + ρ → (E (omegaML M L t)).im = 0)) ∧ (0 : ℕ) = 1 := by
  apply cone_transport <;> assumption

theorem wrong_step3_link (M L X B : ℝ) (hM : 0 < M) (hL : 0 < L) (E : ℂ → ℂ)
    (hEc : ContinuousOn E {w : ℂ | w.re ≤ -X ∧ -(M * π) ≤ w.im ∧ w.im ≤ L * π})
    (hEd : DifferentiableOn ℂ E {w : ℂ | w.re < -X ∧ -(M * π) < w.im ∧ w.im < L * π})
    (hEb : ∀ w : ℂ, w.re ≤ -X → -(M * π) ≤ w.im → w.im ≤ L * π → ‖E w‖ ≤ B)
    (hEr : ∀ w : ℂ, w.re ≤ -X → w.im = -(M * π) → (E w).im = 0)
    {ρ : ℝ} (hρ0 : 0 < ρ) (hρ : ρ ≤ coneRadius M L (X + 1))
    {t₀ : ℝ} (ht₀ : -(L / M) - ρ < t₀ ∧ t₀ < -(L / M)) {Φ : ℝ → ℂ → ℂ} {s : ℝ → Set ℂ} {K : NNReal}
    (hsymm : ∀ x ∈ Ioo (-(L / M) - ρ) (-(L / M)), ∀ z : ℂ, Φ x ((starRingEnd ℂ) z) = (starRingEnd ℂ) (Φ x z))
    (hlip : ∀ x ∈ Ioo (-(L / M) - ρ) (-(L / M)), LipschitzOnWith K (Φ x) (s x))
    (hu : ∀ x ∈ Ioo (-(L / M) - ρ) (-(L / M)),
      HasDerivAt (fun y : ℝ => E (omegaML M L y)) (Φ x (E (omegaML M L x))) x)
    (hus : ∀ x ∈ Ioo (-(L / M) - ρ) (-(L / M)),
      E (omegaML M L x) ∈ s x ∧ (starRingEnd ℂ) (E (omegaML M L x)) ∈ s x) :
    (∃ h : ℂ → ℂ, DifferentiableOn ℂ h (ball (((-(L / M) : ℝ)) : ℂ) ρ) ∧
      ∀ w ∈ ball (((-(L / M) : ℝ)) : ℂ) ρ, 0 < w.im → h w = E (omegaML M L w)) ↔
      (E (omegaML M L t₀)).re = 0 := by
  apply step3_link <;> assumption

end DSS.Strip
