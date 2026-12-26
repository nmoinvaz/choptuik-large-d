import DSS.EchoFreeContractInt
import Mathlib.Topology.ContinuousMap.Bounded.Normed
import Mathlib.Topology.MetricSpace.Contracting
import Mathlib.Analysis.Complex.LocallyUniformLimit
import Mathlib.Analysis.Calculus.ParametricIntegral
import Mathlib.Analysis.Complex.Liouville
import Mathlib.Analysis.Complex.Basic

/-!
# Step 2 of Theorem A on a region invariant under translation to the right (#1329, leanstrip)

notes/NO_ECHO_LARGE_D.md, step 2.  With `b = bfun` (`DSS/EchoFreeContract.lean`) and `a₁, a₂, a₃` bounded by `1/32`
(the note's `4/d ≤ 4/128`), the solution `e` of (3) on the horizontal rays is the fixed point of

`T e (ω) = −∫₀^∞ e^(−t) b(a₁(ω + t), a₂(ω + t), a₃(ω + t), e(ω + t)) dt`

on the closed ball of radius `1/2` of the bounded continuous functions on a set `W` with `ω ∈ W, t ≥ 0 ⟹ ω + t ∈ W`.

* `Top_bound`, `Top_lip`: the constants `(17/64)√2 < 1/2` and `(15/64)√2 < 1/2` of leanwhole (`T_ball`, `T_lip`, with
  `g = 1`); `Top_continuous`: `T e` is continuous.
* `step2_fixed`: there is one `e`, continuous on `W`, `‖e‖ ≤ 1/2`, with `e = T e`; it is the only one.
* `step2_holomorphic`: if the `a_i` are holomorphic on the interior of `W`, so is `e` (the iterates `Tᵏ 0` are, by the
  Cauchy estimate and differentiation under the integral; they converge uniformly; Weierstrass).
* `step2_real`: `a_i` real on a horizontal line gives `e` real there.
* `step2_ode`: `e` solves `e' = e + b(a₁, a₂, a₃, e)` in the interior (integration by parts, `param_integral_ode`).
* `step2_ode_unique`: it is the only continuous `e'`, `|e'| ≤ 1/2`, that solves the ODE in the interior (`ode_to_integral`).

What is not in Lean: the part of the region of the note that the horizontal rays do not reach (`x − y ≤ −2R`, reached
by the diagonal path of the note): there the integral depends on the path, and its independence (Cauchy on a region
that is not convex) is not proved.  The `a_i` are `StripLemma1`'s.
-/

set_option autoImplicit false

namespace DSS.Strip

open MeasureTheory Set Filter Topology BoundedContinuousFunction
open DSS.EchoFreeContract

/-- Shift to the right by `t ≥ 0` (by `0` for `t < 0`). -/
def shW (W : Set ℂ) (hW : ∀ ω ∈ W, ∀ t : ℝ, 0 ≤ t → ω + (t : ℂ) ∈ W) (ω : W) (t : ℝ) : W :=
  ⟨ω.1 + ((max t 0 : ℝ) : ℂ), hW ω.1 ω.2 _ (le_max_right t 0)⟩

theorem shW_continuous_ω (W : Set ℂ) (hW : ∀ ω ∈ W, ∀ t : ℝ, 0 ≤ t → ω + (t : ℂ) ∈ W) (t : ℝ) :
    Continuous (fun ω : W => shW W hW ω t) := by
  unfold shW
  exact Continuous.subtype_mk (continuous_subtype_val.add continuous_const) _

theorem shW_continuous_t (W : Set ℂ) (hW : ∀ ω ∈ W, ∀ t : ℝ, 0 ≤ t → ω + (t : ℂ) ∈ W) (ω : W) :
    Continuous (fun t : ℝ => shW W hW ω t) := by
  unfold shW
  exact Continuous.subtype_mk (continuous_const.add (Complex.continuous_ofReal.comp
    (continuous_id.max continuous_const))) _

/-- The operator `T` on functions on `W`, for `a₁, a₂, a₃ : ℂ → ℂ`. -/
noncomputable def Top (W : Set ℂ) (hW : ∀ ω ∈ W, ∀ t : ℝ, 0 ≤ t → ω + (t : ℂ) ∈ W)
    (a1 a2 a3 : ℂ → ℂ) (u : W → ℂ) (ω : W) : ℂ :=
  Tint (fun t => a1 (shW W hW ω t).1) (fun t => a2 (shW W hW ω t).1) (fun t => a3 (shW W hW ω t).1)
    (fun _ => 1) (fun t => u (shW W hW ω t))

theorem bfun_continuous {X : Type*} [TopologicalSpace X] (a1 a2 a3 e : X → ℂ) (h1 : Continuous a1)
    (h2 : Continuous a2) (h3 : Continuous a3) (he : Continuous e)
    (hb1 : ∀ x, ‖a1 x‖ ≤ 1 / 32) (hb3 : ∀ x, ‖a3 x‖ ≤ 1 / 32) (hbe : ∀ x, ‖e x‖ ≤ 1 / 2) :
    Continuous (fun x => bfun (a1 x) (a2 x) (a3 x) (e x)) := by
  have hne : ∀ x, 1 + (a1 x * (e x - 1) + a1 x * (a1 x - a3 x) / 4 * (e x - 1) ^ 2) ≠ 0 := by
    intro x h
    obtain ⟨-, -, -, hD⟩ := D_facts (1 / 32) (by norm_num) le_rfl (a1 x) (a3 x) (e x) (hb1 x) (hb3 x) (hbe x)
    rw [h, norm_zero] at hD
    norm_num at hD
  unfold bfun
  refine Continuous.mul (he.sub continuous_const) (Continuous.add (Continuous.sub
    (Continuous.div continuous_const (continuous_const.add (Continuous.add (h1.mul (he.sub continuous_const))
      (Continuous.mul (Continuous.div_const (h1.mul (h1.sub h3)) 4) ((he.sub continuous_const).pow 2)))) hne)
    continuous_const) (Continuous.sub (Continuous.div_const ((continuous_const.mul h1).sub h2) 2) h3))

theorem Top_integrand_continuous (W : Set ℂ) (hW : ∀ ω ∈ W, ∀ t : ℝ, 0 ≤ t → ω + (t : ℂ) ∈ W)
    (a1 a2 a3 : ℂ → ℂ) (u : W → ℂ) (h1 : ContinuousOn a1 W) (h2 : ContinuousOn a2 W)
    (h3 : ContinuousOn a3 W) (hu : Continuous u) (hb1 : ∀ ω ∈ W, ‖a1 ω‖ ≤ 1 / 32)
    (hb3 : ∀ ω ∈ W, ‖a3 ω‖ ≤ 1 / 32) (hbu : ∀ x, ‖u x‖ ≤ 1 / 2) (ω : W) :
    Continuous (fun t : ℝ => ((Real.exp (-t) : ℝ) : ℂ) *
      (bfun (a1 (shW W hW ω t).1) (a2 (shW W hW ω t).1) (a3 (shW W hW ω t).1) (u (shW W hW ω t)) * 1)) := by
  have hc : ∀ {f : ℂ → ℂ}, ContinuousOn f W → Continuous (fun t : ℝ => f (shW W hW ω t).1) := by
    intro f hf
    exact (continuousOn_iff_continuous_domRestrict.1 hf).comp (shW_continuous_t W hW ω)
  refine (Complex.continuous_ofReal.comp (Real.continuous_exp.comp continuous_neg)).mul
    ((bfun_continuous _ _ _ _ (hc h1) (hc h2) (hc h3) (hu.comp (shW_continuous_t W hW ω))
      (fun t => hb1 _ (shW W hW ω t).2) (fun t => hb3 _ (shW W hW ω t).2)
      (fun t => hbu _)).mul continuous_const)

theorem Top_bound (W : Set ℂ) (hW : ∀ ω ∈ W, ∀ t : ℝ, 0 ≤ t → ω + (t : ℂ) ∈ W)
    (a1 a2 a3 : ℂ → ℂ) (u : W → ℂ) (hb1 : ∀ ω ∈ W, ‖a1 ω‖ ≤ 1 / 32) (hb2 : ∀ ω ∈ W, ‖a2 ω‖ ≤ 1 / 32)
    (hb3 : ∀ ω ∈ W, ‖a3 ω‖ ≤ 1 / 32) (hbu : ∀ x, ‖u x‖ ≤ 1 / 2) (ω : W) :
    ‖Top W hW a1 a2 a3 u ω‖ ≤ 17 / 64 * Real.sqrt 2 := by
  refine T_ball _ _ _ _ _ (fun t _ => hb1 _ (shW W hW ω t).2) (fun t _ => hb2 _ (shW W hW ω t).2)
    (fun t _ => hb3 _ (shW W hW ω t).2) (fun t _ => ?_) (fun t _ => hbu _)
  simp only [norm_one]
  have : (1 : ℝ) ≤ Real.sqrt 2 := by
    rw [show (1 : ℝ) = Real.sqrt 1 by simp]
    exact Real.sqrt_le_sqrt (by norm_num)
  exact this

theorem Top_integrable (W : Set ℂ) (hW : ∀ ω ∈ W, ∀ t : ℝ, 0 ≤ t → ω + (t : ℂ) ∈ W)
    (a1 a2 a3 : ℂ → ℂ) (u : W → ℂ) (h1 : ContinuousOn a1 W) (h2 : ContinuousOn a2 W)
    (h3 : ContinuousOn a3 W) (hu : Continuous u) (hb1 : ∀ ω ∈ W, ‖a1 ω‖ ≤ 1 / 32)
    (hb2 : ∀ ω ∈ W, ‖a2 ω‖ ≤ 1 / 32) (hb3 : ∀ ω ∈ W, ‖a3 ω‖ ≤ 1 / 32) (hbu : ∀ x, ‖u x‖ ≤ 1 / 2)
    (ω : W) :
    IntegrableOn (fun t : ℝ => ((Real.exp (-t) : ℝ) : ℂ) *
      (bfun (a1 (shW W hW ω t).1) (a2 (shW W hW ω t).1) (a3 (shW W hW ω t).1) (u (shW W hW ω t)) * 1))
      (Ioi 0) := by
  refine Integrable.mono' ((integrableOn_exp_neg_Ioi 0).mul_const (17 / 64 : ℝ))
    (Top_integrand_continuous W hW a1 a2 a3 u h1 h2 h3 hu hb1 hb3 hbu ω).aestronglyMeasurable ?_
  refine (ae_restrict_iff' measurableSet_Ioi).2 (Filter.Eventually.of_forall fun t ht => ?_)
  have hb := bfun_bound (1 / 32) (by norm_num) le_rfl (a1 (shW W hW ω t).1) (a2 (shW W hW ω t).1)
    (a3 (shW W hW ω t).1) (u (shW W hW ω t)) (hb1 _ (shW W hW ω t).2) (hb2 _ (shW W hW ω t).2)
    (hb3 _ (shW W hW ω t).2) (hbu _)
  rw [norm_mul, norm_mul, Complex.norm_real, Real.norm_of_nonneg (Real.exp_pos _).le, norm_one, mul_one]
  have := Real.exp_pos (-t)
  nlinarith

theorem Top_lip (W : Set ℂ) (hW : ∀ ω ∈ W, ∀ t : ℝ, 0 ≤ t → ω + (t : ℂ) ∈ W)
    (a1 a2 a3 : ℂ → ℂ) (u v : W → ℂ) (h1 : ContinuousOn a1 W) (h2 : ContinuousOn a2 W)
    (h3 : ContinuousOn a3 W) (hu : Continuous u) (hv : Continuous v) (hb1 : ∀ ω ∈ W, ‖a1 ω‖ ≤ 1 / 32)
    (hb2 : ∀ ω ∈ W, ‖a2 ω‖ ≤ 1 / 32) (hb3 : ∀ ω ∈ W, ‖a3 ω‖ ≤ 1 / 32) (hbu : ∀ x, ‖u x‖ ≤ 1 / 2)
    (hbv : ∀ x, ‖v x‖ ≤ 1 / 2) (ε : ℝ) (hε : 0 ≤ ε) (huv : ∀ x, ‖u x - v x‖ ≤ ε) (ω : W) :
    ‖Top W hW a1 a2 a3 u ω - Top W hW a1 a2 a3 v ω‖ ≤ 15 / 64 * Real.sqrt 2 * ε := by
  refine T_lip _ _ _ _ _ _ ε hε (fun t _ => hb1 _ (shW W hW ω t).2) (fun t _ => hb2 _ (shW W hW ω t).2)
    (fun t _ => hb3 _ (shW W hW ω t).2) (fun t _ => ?_) (fun t _ => hbu _) (fun t _ => hbv _)
    (fun t _ => huv _) (Top_integrable W hW a1 a2 a3 u h1 h2 h3 hu hb1 hb2 hb3 hbu ω)
    (Top_integrable W hW a1 a2 a3 v h1 h2 h3 hv hb1 hb2 hb3 hbv ω)
  simp only [norm_one]
  have : (1 : ℝ) ≤ Real.sqrt 2 := by
    rw [show (1 : ℝ) = Real.sqrt 1 by simp]
    exact Real.sqrt_le_sqrt (by norm_num)
  exact this

theorem Top_continuous (W : Set ℂ) (hW : ∀ ω ∈ W, ∀ t : ℝ, 0 ≤ t → ω + (t : ℂ) ∈ W)
    (a1 a2 a3 : ℂ → ℂ) (u : W → ℂ) (h1 : ContinuousOn a1 W) (h2 : ContinuousOn a2 W)
    (h3 : ContinuousOn a3 W) (hu : Continuous u) (hb1 : ∀ ω ∈ W, ‖a1 ω‖ ≤ 1 / 32)
    (hb2 : ∀ ω ∈ W, ‖a2 ω‖ ≤ 1 / 32) (hb3 : ∀ ω ∈ W, ‖a3 ω‖ ≤ 1 / 32) (hbu : ∀ x, ‖u x‖ ≤ 1 / 2) :
    Continuous (Top W hW a1 a2 a3 u) := by
  unfold Top Tint
  refine Continuous.neg ?_
  refine continuous_of_dominated (μ := volume.restrict (Ioi (0 : ℝ)))
    (F := fun (ω : W) (t : ℝ) => ((Real.exp (-t) : ℝ) : ℂ) *
      (bfun (a1 (shW W hW ω t).1) (a2 (shW W hW ω t).1) (a3 (shW W hW ω t).1) (u (shW W hW ω t)) * 1))
    (bound := fun t => Real.exp (-t) * (17 / 64)) (fun ω => ?_) (fun ω => ?_) ?_ ?_
  · exact (Top_integrand_continuous W hW a1 a2 a3 u h1 h2 h3 hu hb1 hb3 hbu ω).aestronglyMeasurable
  · refine (ae_restrict_iff' measurableSet_Ioi).2 (Filter.Eventually.of_forall fun t ht => ?_)
    have hb := bfun_bound (1 / 32) (by norm_num) le_rfl (a1 (shW W hW ω t).1) (a2 (shW W hW ω t).1)
      (a3 (shW W hW ω t).1) (u (shW W hW ω t)) (hb1 _ (shW W hW ω t).2) (hb2 _ (shW W hW ω t).2)
      (hb3 _ (shW W hW ω t).2) (hbu _)
    rw [norm_mul, norm_mul, Complex.norm_real, Real.norm_of_nonneg (Real.exp_pos _).le, norm_one, mul_one]
    have := Real.exp_pos (-t)
    nlinarith
  · exact (integrableOn_exp_neg_Ioi 0).mul_const (17 / 64 : ℝ)
  · refine Filter.Eventually.of_forall fun t => ?_
    have hc : ∀ {f : ℂ → ℂ}, ContinuousOn f W → Continuous (fun ω : W => f (shW W hW ω t).1) := by
      intro f hf
      exact (continuousOn_iff_continuous_domRestrict.1 hf).comp (shW_continuous_ω W hW t)
    exact continuous_const.mul ((bfun_continuous _ _ _ _ (hc h1) (hc h2) (hc h3)
      (hu.comp (shW_continuous_ω W hW t)) (fun ω => hb1 _ (shW W hW ω t).2)
      (fun ω => hb3 _ (shW W hW ω t).2) (fun ω => hbu _)).mul continuous_const)

open Metric in
/-- The operator `T` on the closed ball of radius `1/2` of the bounded continuous functions on `W`. -/
noncomputable def TB (W : Set ℂ) (hW : ∀ ω ∈ W, ∀ t : ℝ, 0 ≤ t → ω + (t : ℂ) ∈ W) (a1 a2 a3 : ℂ → ℂ)
    (h1 : ContinuousOn a1 W) (h2 : ContinuousOn a2 W) (h3 : ContinuousOn a3 W)
    (hb1 : ∀ ω ∈ W, ‖a1 ω‖ ≤ 1 / 32) (hb2 : ∀ ω ∈ W, ‖a2 ω‖ ≤ 1 / 32) (hb3 : ∀ ω ∈ W, ‖a3 ω‖ ≤ 1 / 32)
    (u : closedBall (0 : W →ᵇ ℂ) (1 / 2)) : closedBall (0 : W →ᵇ ℂ) (1 / 2) :=
  have hu : ∀ x, ‖u.1 x‖ ≤ 1 / 2 := fun x => (norm_coe_le_norm u.1 x).trans (mem_closedBall_zero_iff.1 u.2)
  have hbd : ∀ x, ‖Top W hW a1 a2 a3 u.1 x‖ ≤ 17 / 64 * Real.sqrt 2 := fun x =>
    Top_bound W hW a1 a2 a3 u.1 hb1 hb2 hb3 hu x
  ⟨BoundedContinuousFunction.mkOfBound
    ⟨Top W hW a1 a2 a3 u.1, Top_continuous W hW a1 a2 a3 u.1 h1 h2 h3 u.1.continuous hb1 hb2 hb3 hu⟩
    (2 * (17 / 64 * Real.sqrt 2)) (fun x y => by
      calc dist (Top W hW a1 a2 a3 u.1 x) (Top W hW a1 a2 a3 u.1 y)
          ≤ ‖Top W hW a1 a2 a3 u.1 x‖ + ‖Top W hW a1 a2 a3 u.1 y‖ := dist_le_norm_add_norm _ _
        _ ≤ 2 * (17 / 64 * Real.sqrt 2) := by linarith [hbd x, hbd y]),
    mem_closedBall_zero_iff.2 ((BoundedContinuousFunction.norm_le (by norm_num)).2 fun x => by
      have := hbd x
      have h17 := sqrt2_17
      exact (le_of_lt (lt_of_le_of_lt this h17)))⟩

theorem TB_coe (W : Set ℂ) (hW : ∀ ω ∈ W, ∀ t : ℝ, 0 ≤ t → ω + (t : ℂ) ∈ W) (a1 a2 a3 : ℂ → ℂ)
    (h1 : ContinuousOn a1 W) (h2 : ContinuousOn a2 W) (h3 : ContinuousOn a3 W)
    (hb1 : ∀ ω ∈ W, ‖a1 ω‖ ≤ 1 / 32) (hb2 : ∀ ω ∈ W, ‖a2 ω‖ ≤ 1 / 32) (hb3 : ∀ ω ∈ W, ‖a3 ω‖ ≤ 1 / 32)
    (u : Metric.closedBall (0 : W →ᵇ ℂ) (1 / 2)) (ω : W) :
    (TB W hW a1 a2 a3 h1 h2 h3 hb1 hb2 hb3 u).1 ω = Top W hW a1 a2 a3 u.1 ω := rfl

theorem step2_fixed (W : Set ℂ) (hW : ∀ ω ∈ W, ∀ t : ℝ, 0 ≤ t → ω + (t : ℂ) ∈ W) (a1 a2 a3 : ℂ → ℂ)
    (h1 : ContinuousOn a1 W) (h2 : ContinuousOn a2 W) (h3 : ContinuousOn a3 W)
    (hb1 : ∀ ω ∈ W, ‖a1 ω‖ ≤ 1 / 32) (hb2 : ∀ ω ∈ W, ‖a2 ω‖ ≤ 1 / 32) (hb3 : ∀ ω ∈ W, ‖a3 ω‖ ≤ 1 / 32) :
    ∃ e : W →ᵇ ℂ, ‖e‖ ≤ 1 / 2 ∧ (∀ ω, e ω = Top W hW a1 a2 a3 e ω) ∧
      (∀ e' : W →ᵇ ℂ, ‖e'‖ ≤ 1 / 2 → (∀ ω, e' ω = Top W hW a1 a2 a3 e' ω) → e' = e) ∧
      ∃ s : ℕ → (W →ᵇ ℂ), s 0 = 0 ∧ (∀ k, ‖s k‖ ≤ 1 / 2) ∧
        (∀ k ω, s (k + 1) ω = Top W hW a1 a2 a3 (s k) ω) ∧ Tendsto s atTop (𝓝 e) := by
  set T := TB W hW a1 a2 a3 h1 h2 h3 hb1 hb2 hb3 with hT
  set K : NNReal := ⟨15 / 64 * Real.sqrt 2, by positivity⟩ with hK
  have hKlt : K < 1 := by
    rw [← NNReal.coe_lt_coe, NNReal.coe_one]
    show 15 / 64 * Real.sqrt 2 < 1
    linarith [sqrt2_15]
  have hcon : ContractingWith K T := by
    refine ⟨hKlt, LipschitzWith.of_dist_le_mul fun u v => ?_⟩
    rw [Subtype.dist_eq, Subtype.dist_eq]
    refine (BoundedContinuousFunction.dist_le (by positivity)).2 fun ω => ?_
    have hu : ∀ x, ‖u.1 x‖ ≤ 1 / 2 := fun x => (norm_coe_le_norm u.1 x).trans (mem_closedBall_zero_iff.1 u.2)
    have hv : ∀ x, ‖v.1 x‖ ≤ 1 / 2 := fun x => (norm_coe_le_norm v.1 x).trans (mem_closedBall_zero_iff.1 v.2)
    have := Top_lip W hW a1 a2 a3 u.1 v.1 h1 h2 h3 u.1.continuous v.1.continuous hb1 hb2 hb3 hu hv
      (dist u.1 v.1) dist_nonneg (fun x => by
        rw [← dist_eq_norm]; exact BoundedContinuousFunction.dist_coe_le_dist x) ω
    rw [dist_eq_norm]
    exact this
  have : Nonempty (Metric.closedBall (0 : W →ᵇ ℂ) (1 / 2)) := ⟨⟨0, by simp⟩⟩
  have : IsClosed (Metric.closedBall (0 : W →ᵇ ℂ) (1 / 2)) := Metric.isClosed_closedBall
  have : CompleteSpace (Metric.closedBall (0 : W →ᵇ ℂ) (1 / 2)) := IsClosed.completeSpace_coe
  set x := ContractingWith.fixedPoint T hcon with hx
  have hfix : T x = x := ContractingWith.fixedPoint_isFixedPt hcon
  have hfix' : ∀ ω, x.1 ω = Top W hW a1 a2 a3 x.1 ω := fun ω => by
    have := congrArg (fun y : Metric.closedBall (0 : W →ᵇ ℂ) (1 / 2) => y.1 ω) hfix
    exact this.symm
  refine ⟨x.1, mem_closedBall_zero_iff.1 x.2, hfix', ?_, ?_⟩
  · intro e' he' hfe'
    have : T ⟨e', mem_closedBall_zero_iff.2 he'⟩ = ⟨e', mem_closedBall_zero_iff.2 he'⟩ := by
      apply Subtype.ext
      apply BoundedContinuousFunction.ext
      intro ω
      exact (hfe' ω).symm
    have := ContractingWith.fixedPoint_unique hcon this
    exact congrArg Subtype.val this
  · refine ⟨fun k => (T^[k] ⟨0, by simp⟩).1, rfl, fun k => mem_closedBall_zero_iff.1 (T^[k] ⟨0, by simp⟩).2,
      fun k ω => ?_, ?_⟩
    · show (T^[k + 1] ⟨0, by simp⟩).1 ω = _
      rw [Function.iterate_succ_apply']
      rfl
    · exact (continuous_subtype_val.tendsto x).comp (hcon.tendsto_iterate_fixedPoint ⟨0, by simp⟩)

theorem bfun_differentiableOn (U : Set ℂ) (a1 a2 a3 f : ℂ → ℂ) (d1 : DifferentiableOn ℂ a1 U)
    (d2 : DifferentiableOn ℂ a2 U) (d3 : DifferentiableOn ℂ a3 U) (df : DifferentiableOn ℂ f U)
    (hb1 : ∀ z ∈ U, ‖a1 z‖ ≤ 1 / 32) (hb3 : ∀ z ∈ U, ‖a3 z‖ ≤ 1 / 32) (hbf : ∀ z ∈ U, ‖f z‖ ≤ 1 / 2) :
    DifferentiableOn ℂ (fun z => bfun (a1 z) (a2 z) (a3 z) (f z)) U := by
  intro z hz
  have hne : 1 + (a1 z * (f z - 1) + a1 z * (a1 z - a3 z) / 4 * (f z - 1) ^ 2) ≠ 0 := by
    intro h
    obtain ⟨-, -, -, hD⟩ := D_facts (1 / 32) (by norm_num) le_rfl (a1 z) (a3 z) (f z) (hb1 z hz) (hb3 z hz)
      (hbf z hz)
    rw [h, norm_zero] at hD
    norm_num at hD
  have e1 := d1 z hz
  have e2 := d2 z hz
  have e3 := d3 z hz
  have ef := df z hz
  unfold bfun
  exact (ef.sub_const 1).mul (((differentiableWithinAt_const (1 : ℂ)).div
    ((differentiableWithinAt_const (1 : ℂ)).add ((e1.mul (ef.sub_const 1)).add
      (((e1.mul (e1.sub e3)).div_const 4).mul ((ef.sub_const 1).pow 2)))) hne).sub_const 1 |>.add
    (((differentiableWithinAt_const (5 : ℂ)).mul e1 |>.sub e2).div_const 2 |>.sub e3))

/-- Differentiation under the integral: `∫_0^∞ e^(−t) B(ω + t) dt` is holomorphic on an open set that is
invariant under translation to the right, for `B` holomorphic and bounded there. -/
theorem param_integral_hasDerivAt (U : Set ℂ) (hU : IsOpen U)
    (hinv : ∀ z ∈ U, ∀ t : ℝ, 0 ≤ t → z + (t : ℂ) ∈ U) (B : ℂ → ℂ) (hB : DifferentiableOn ℂ B U) (C : ℝ)
    (hC : ∀ z ∈ U, ‖B z‖ ≤ C) {ω₀ : ℂ} (hω₀ : ω₀ ∈ U) :
    IntegrableOn (fun t : ℝ => ((Real.exp (-t) : ℝ) : ℂ) * deriv B (ω₀ + t)) (Ioi 0) ∧
    HasDerivAt (fun ω : ℂ => ∫ t in Ioi (0 : ℝ), ((Real.exp (-t) : ℝ) : ℂ) * B (ω + t))
      (∫ t in Ioi (0 : ℝ), ((Real.exp (-t) : ℝ) : ℂ) * deriv B (ω₀ + t)) ω₀ := by
  obtain ⟨ρ, hρ, hball⟩ := Metric.isOpen_iff.1 hU ω₀ hω₀
  set r : ℝ := ρ / 4 with hr
  have hr0 : 0 < r := by positivity
  have hsub : ∀ ω ∈ Metric.ball ω₀ r, ∀ t : ℝ, 0 ≤ t → Metric.closedBall (ω + t) r ⊆ U := by
    intro ω hω t ht z hz
    rw [Metric.mem_closedBall, dist_eq_norm] at hz
    have hz1 : ‖z - t - ω‖ ≤ r := by
      have : z - t - ω = z - (ω + t) := by ring
      rw [this]; exact hz
    have hz2 : z - t ∈ Metric.ball ω₀ ρ := by
      rw [Metric.mem_ball, dist_eq_norm]
      rw [Metric.mem_ball, dist_eq_norm] at hω
      calc ‖z - t - ω₀‖ = ‖(z - t - ω) + (ω - ω₀)‖ := by ring_nf
        _ ≤ ‖z - t - ω‖ + ‖ω - ω₀‖ := norm_add_le _ _
        _ < ρ := by linarith
    have h2 := hinv _ (hball hz2) t ht
    simpa using h2
  have hmem : ∀ ω ∈ Metric.ball ω₀ r, ∀ t : ℝ, 0 ≤ t → ω + t ∈ U := by
    intro ω hω t ht
    exact hsub ω hω t ht (Metric.mem_closedBall_self hr0.le)
  have hcont : ∀ ω ∈ Metric.ball ω₀ r, ContinuousOn (fun t : ℝ => B (ω + t)) (Ici 0) := by
    intro ω hω
    refine ContinuousOn.comp (hB.continuousOn) (by fun_prop) (fun t ht => hmem ω hω t ht)
  refine hasDerivAt_integral_of_dominated_loc_of_deriv_le (μ := volume.restrict (Ioi (0 : ℝ)))
      (F := fun (ω : ℂ) (t : ℝ) => ((Real.exp (-t) : ℝ) : ℂ) * B (ω + t))
      (F' := fun (ω : ℂ) (t : ℝ) => ((Real.exp (-t) : ℝ) : ℂ) * deriv B (ω + t))
      (bound := fun t => Real.exp (-t) * (C / r)) (Metric.ball_mem_nhds ω₀ hr0) ?_ ?_ ?_ ?_ ?_ ?_
  · filter_upwards [Metric.ball_mem_nhds ω₀ hr0] with ω hω
    refine ContinuousOn.aestronglyMeasurable ?_ measurableSet_Ioi
    exact (Complex.continuous_ofReal.comp (Real.continuous_exp.comp continuous_neg)).continuousOn.mul
      ((hcont ω hω).mono Ioi_subset_Ici_self)
  · have hω := Metric.mem_ball_self hr0 (x := ω₀)
    refine Integrable.mono' ((integrableOn_exp_neg_Ioi 0).mul_const C) ?_ ?_
    · refine ContinuousOn.aestronglyMeasurable ?_ measurableSet_Ioi
      exact (Complex.continuous_ofReal.comp (Real.continuous_exp.comp continuous_neg)).continuousOn.mul
        ((hcont ω₀ hω).mono Ioi_subset_Ici_self)
    · refine (ae_restrict_iff' measurableSet_Ioi).2 (Filter.Eventually.of_forall fun t ht => ?_)
      rw [norm_mul, Complex.norm_real, Real.norm_of_nonneg (Real.exp_pos _).le]
      have := Real.exp_pos (-t)
      have h2 := hC _ (hmem ω₀ hω t (le_of_lt ht))
      nlinarith
  · refine Measurable.aestronglyMeasurable ?_
    refine (Complex.measurable_ofReal.comp (Real.measurable_exp.comp measurable_neg)).mul ?_
    exact (measurable_deriv B).comp (measurable_const.add Complex.measurable_ofReal)
  · refine (ae_restrict_iff' measurableSet_Ioi).2 (Filter.Eventually.of_forall fun t ht ω hω => ?_)
    have ht0 : 0 ≤ t := le_of_lt ht
    have hc : ∀ z ∈ Metric.sphere (ω + t) r, ‖B z‖ ≤ C := fun z hz =>
      hC z (hsub ω hω t ht0 (Metric.sphere_subset_closedBall hz))
    have hdc : DiffContOnCl ℂ B (Metric.ball (ω + t) r) :=
      hB.diffContOnCl_ball (hsub ω hω t ht0)
    have := Complex.norm_deriv_le_of_forall_mem_sphere_norm_le hr0 hdc hc
    rw [norm_mul, Complex.norm_real, Real.norm_of_nonneg (Real.exp_pos _).le]
    have he := Real.exp_pos (-t)
    exact mul_le_mul_of_nonneg_left this he.le
  · exact (integrableOn_exp_neg_Ioi 0).mul_const (C / r)
  · refine (ae_restrict_iff' measurableSet_Ioi).2 (Filter.Eventually.of_forall fun t ht ω hω => ?_)
    have hBd : DifferentiableAt ℂ B (ω + t) :=
      hB.differentiableAt (hU.mem_nhds (hmem ω hω t (le_of_lt ht)))
    exact (hBd.hasDerivAt.comp_add_const ω (t : ℂ)).const_mul _

theorem param_integral_differentiableOn (U : Set ℂ) (hU : IsOpen U)
    (hinv : ∀ z ∈ U, ∀ t : ℝ, 0 ≤ t → z + (t : ℂ) ∈ U) (B : ℂ → ℂ) (hB : DifferentiableOn ℂ B U) (C : ℝ)
    (hC : ∀ z ∈ U, ‖B z‖ ≤ C) :
    DifferentiableOn ℂ (fun ω : ℂ => ∫ t in Ioi (0 : ℝ), ((Real.exp (-t) : ℝ) : ℂ) * B (ω + t)) U :=
  fun _ hω₀ => (param_integral_hasDerivAt U hU hinv B hB C hC hω₀).2.differentiableAt.differentiableWithinAt

/-- `G(ω) = ∫_0^∞ e^(−t) B(ω + t) dt` satisfies `G' = G − B`. -/
theorem param_integral_ode (U : Set ℂ) (hU : IsOpen U)
    (hinv : ∀ z ∈ U, ∀ t : ℝ, 0 ≤ t → z + (t : ℂ) ∈ U) (B : ℂ → ℂ) (hB : DifferentiableOn ℂ B U) (C : ℝ)
    (hC : ∀ z ∈ U, ‖B z‖ ≤ C) {ω₀ : ℂ} (hω₀ : ω₀ ∈ U) :
    HasDerivAt (fun ω : ℂ => ∫ t in Ioi (0 : ℝ), ((Real.exp (-t) : ℝ) : ℂ) * B (ω + t))
      ((∫ t in Ioi (0 : ℝ), ((Real.exp (-t) : ℝ) : ℂ) * B (ω₀ + t)) - B ω₀) ω₀ := by
  obtain ⟨hint, hd⟩ := param_integral_hasDerivAt U hU hinv B hB C hC hω₀
  have hmem : ∀ t : ℝ, 0 ≤ t → ω₀ + (t : ℂ) ∈ U := fun t ht => hinv ω₀ hω₀ t ht
  have hu : ∀ x ∈ Ioi (0 : ℝ), HasDerivAt (fun t : ℝ => B (ω₀ + t)) (deriv B (ω₀ + x)) x := by
    intro x hx
    have hBd : DifferentiableAt ℂ B (ω₀ + x) := hB.differentiableAt (hU.mem_nhds (hmem x (le_of_lt hx)))
    have h1 : HasDerivAt (fun w : ℂ => B (ω₀ + w)) (deriv B (ω₀ + x)) (x : ℂ) :=
      hBd.hasDerivAt.comp_const_add ω₀ (x : ℂ)
    exact h1.comp_ofReal
  have hv : ∀ x ∈ Ioi (0 : ℝ), HasDerivAt (fun t : ℝ => ((Real.exp (-t) : ℝ) : ℂ))
      (-((Real.exp (-x) : ℝ) : ℂ)) x := by
    intro x _
    have h1 := (hasDerivAt_neg x).exp
    exact h1.ofReal_comp.congr_deriv (by push_cast; ring)
  have hBcont : ContinuousOn (fun t : ℝ => B (ω₀ + t)) (Ici 0) :=
    ContinuousOn.comp hB.continuousOn (by fun_prop) (fun t ht => hmem t ht)
  have hexp : Continuous (fun t : ℝ => ((Real.exp (-t) : ℝ) : ℂ)) :=
    Complex.continuous_ofReal.comp (Real.continuous_exp.comp continuous_neg)
  have hbd : ∀ t : ℝ, 0 ≤ t → ‖B (ω₀ + t) * ((Real.exp (-t) : ℝ) : ℂ)‖ ≤ C * Real.exp (-t) := by
    intro t ht
    rw [norm_mul, Complex.norm_real, Real.norm_of_nonneg (Real.exp_pos _).le]
    exact mul_le_mul_of_nonneg_right (hC _ (hmem t ht)) (Real.exp_pos _).le
  have huv' : IntegrableOn ((fun t : ℝ => B (ω₀ + t)) * fun t : ℝ => -((Real.exp (-t) : ℝ) : ℂ)) (Ioi 0) := by
    refine Integrable.mono' ((integrableOn_exp_neg_Ioi 0).const_mul C) ?_ ?_
    · refine ContinuousOn.aestronglyMeasurable ?_ measurableSet_Ioi
      exact (hBcont.mono Ioi_subset_Ici_self).mul hexp.neg.continuousOn
    · refine (ae_restrict_iff' measurableSet_Ioi).2 (Filter.Eventually.of_forall fun t ht => ?_)
      have := hbd t (le_of_lt ht)
      simpa [Pi.mul_apply, norm_neg] using this
  have hu'v : IntegrableOn ((fun t : ℝ => deriv B (ω₀ + t)) * fun t : ℝ => ((Real.exp (-t) : ℝ) : ℂ)) (Ioi 0) :=
    hint.congr_fun (fun t _ => mul_comm _ _) measurableSet_Ioi
  have hBc : ContinuousAt B ω₀ := (hB.differentiableAt (hU.mem_nhds hω₀)).continuousAt
  have hzero : Tendsto ((fun t : ℝ => B (ω₀ + t)) * fun t : ℝ => ((Real.exp (-t) : ℝ) : ℂ)) (𝓝[>] 0)
      (𝓝 (B ω₀)) := by
    have h1 : ContinuousAt (fun t : ℝ => B (ω₀ + t)) 0 := by
      have : ContinuousAt (fun t : ℝ => ω₀ + (t : ℂ)) 0 := by fun_prop
      exact ContinuousAt.comp_of_eq hBc this (by simp)
    have h2 : Tendsto (fun t : ℝ => B (ω₀ + t) * ((Real.exp (-t) : ℝ) : ℂ)) (𝓝 0)
        (𝓝 (B (ω₀ + ((0 : ℝ) : ℂ)) * ((Real.exp (-(0 : ℝ)) : ℝ) : ℂ))) :=
      (h1.mul hexp.continuousAt).tendsto
    have e0 : B (ω₀ + ((0 : ℝ) : ℂ)) * ((Real.exp (-(0 : ℝ)) : ℝ) : ℂ) = B ω₀ := by simp
    rw [e0] at h2
    exact h2.mono_left nhdsWithin_le_nhds
  have hinfty : Tendsto ((fun t : ℝ => B (ω₀ + t)) * fun t : ℝ => ((Real.exp (-t) : ℝ) : ℂ)) atTop (𝓝 0) := by
    refine squeeze_zero_norm' ?_ (by simpa using Real.tendsto_exp_neg_atTop_nhds_zero.const_mul C)
    filter_upwards [eventually_ge_atTop (0 : ℝ)] with t ht
    exact hbd t ht
  have hibp := integral_Ioi_mul_deriv_eq_deriv_mul hu hv huv' hu'v hzero hinfty
  have e1 : ∫ t in Ioi (0 : ℝ), ((fun t : ℝ => B (ω₀ + t)) t) * (-((Real.exp (-t) : ℝ) : ℂ))
      = -∫ t in Ioi (0 : ℝ), ((Real.exp (-t) : ℝ) : ℂ) * B (ω₀ + t) := by
    rw [← integral_neg]
    refine setIntegral_congr_fun measurableSet_Ioi (fun t _ => ?_)
    ring
  have e2 : ∫ t in Ioi (0 : ℝ), deriv B (ω₀ + t) * ((Real.exp (-t) : ℝ) : ℂ)
      = ∫ t in Ioi (0 : ℝ), ((Real.exp (-t) : ℝ) : ℂ) * deriv B (ω₀ + t) := by
    refine setIntegral_congr_fun measurableSet_Ioi (fun t _ => ?_)
    ring
  rw [e1, e2] at hibp
  refine hd.congr_deriv ?_
  linear_combination hibp

open scoped Classical in
/-- A function on `W` extended by `0` to the plane. -/
noncomputable def extW (W : Set ℂ) (u : W → ℂ) : ℂ → ℂ := fun z => if h : z ∈ W then u ⟨z, h⟩ else 0

theorem interior_invariant (W : Set ℂ) (hW : ∀ ω ∈ W, ∀ t : ℝ, 0 ≤ t → ω + (t : ℂ) ∈ W) :
    ∀ z ∈ interior W, ∀ t : ℝ, 0 ≤ t → z + (t : ℂ) ∈ interior W := by
  intro z hz t ht
  have hsub : (fun w : ℂ => w + (t : ℂ)) '' interior W ⊆ W := by
    rintro _ ⟨w, hw, rfl⟩
    exact hW w (interior_subset hw) t ht
  have hopen : IsOpen ((fun w : ℂ => w + (t : ℂ)) '' interior W) :=
    (Homeomorph.addRight (t : ℂ)).isOpenMap _ isOpen_interior
  exact interior_maximal hsub hopen ⟨z, hz, rfl⟩

theorem Top_eq_integral (W : Set ℂ) (hW : ∀ ω ∈ W, ∀ t : ℝ, 0 ≤ t → ω + (t : ℂ) ∈ W) (a1 a2 a3 : ℂ → ℂ)
    (u : W → ℂ) (ω : ℂ) (hω : ω ∈ W) :
    Top W hW a1 a2 a3 u ⟨ω, hω⟩ = -∫ t in Ioi (0 : ℝ), ((Real.exp (-t) : ℝ) : ℂ) *
      bfun (a1 (ω + t)) (a2 (ω + t)) (a3 (ω + t)) (extW W u (ω + t)) := by
  unfold Top Tint
  congr 1
  refine setIntegral_congr_fun measurableSet_Ioi (fun t ht => ?_)
  have hmax : max t 0 = t := max_eq_left (le_of_lt ht)
  have hW' : ω + (t : ℂ) ∈ W := hW ω hω t (le_of_lt ht)
  simp [shW, hmax, extW, hW']

theorem Top_holo (W : Set ℂ) (hW : ∀ ω ∈ W, ∀ t : ℝ, 0 ≤ t → ω + (t : ℂ) ∈ W) (a1 a2 a3 : ℂ → ℂ)
    (d1 : DifferentiableOn ℂ a1 (interior W)) (d2 : DifferentiableOn ℂ a2 (interior W))
    (d3 : DifferentiableOn ℂ a3 (interior W)) (hb1 : ∀ ω ∈ W, ‖a1 ω‖ ≤ 1 / 32)
    (hb2 : ∀ ω ∈ W, ‖a2 ω‖ ≤ 1 / 32) (hb3 : ∀ ω ∈ W, ‖a3 ω‖ ≤ 1 / 32) (u : W → ℂ)
    (hu : DifferentiableOn ℂ (extW W u) (interior W)) (hbu : ∀ x, ‖u x‖ ≤ 1 / 2) :
    DifferentiableOn ℂ (extW W (Top W hW a1 a2 a3 u)) (interior W) := by
  set U := interior W with hUdef
  have hbf : ∀ z ∈ U, ‖extW W u z‖ ≤ 1 / 2 := by
    intro z hz
    have hzW := interior_subset hz
    have : extW W u z = u ⟨z, hzW⟩ := by simp [extW, hzW]
    rw [this]; exact hbu _
  have hB := bfun_differentiableOn U a1 a2 a3 (extW W u) d1 d2 d3 hu (fun z hz => hb1 z (interior_subset hz))
    (fun z hz => hb3 z (interior_subset hz)) hbf
  have hpi := param_integral_differentiableOn U isOpen_interior (interior_invariant W hW)
    (fun z => bfun (a1 z) (a2 z) (a3 z) (extW W u z)) hB (17 / 64) (fun z hz => by
      have := bfun_bound (1 / 32) (by norm_num) le_rfl (a1 z) (a2 z) (a3 z) (extW W u z)
        (hb1 z (interior_subset hz)) (hb2 z (interior_subset hz)) (hb3 z (interior_subset hz)) (hbf z hz)
      linarith)
  refine (hpi.neg).congr (fun ω hω => ?_)
  have hωW := interior_subset hω
  have h := Top_eq_integral W hW a1 a2 a3 u ω hωW
  have hext : extW W (Top W hW a1 a2 a3 u) ω = Top W hW a1 a2 a3 u ⟨ω, hωW⟩ := by simp [extW, hωW]
  rw [hext, h]
  rfl

theorem step2_ode (W : Set ℂ) (hW : ∀ ω ∈ W, ∀ t : ℝ, 0 ≤ t → ω + (t : ℂ) ∈ W) (a1 a2 a3 : ℂ → ℂ)
    (hb1 : ∀ ω ∈ W, ‖a1 ω‖ ≤ 1 / 32) (hb2 : ∀ ω ∈ W, ‖a2 ω‖ ≤ 1 / 32) (hb3 : ∀ ω ∈ W, ‖a3 ω‖ ≤ 1 / 32)
    (d1 : DifferentiableOn ℂ a1 (interior W)) (d2 : DifferentiableOn ℂ a2 (interior W))
    (d3 : DifferentiableOn ℂ a3 (interior W)) (e : W →ᵇ ℂ) (hn : ‖e‖ ≤ 1 / 2)
    (hf : ∀ ω, e ω = Top W hW a1 a2 a3 e ω) (hh : DifferentiableOn ℂ (extW W e) (interior W)) :
    ∀ ω ∈ interior W,
      HasDerivAt (extW W e) (extW W e ω + bfun (a1 ω) (a2 ω) (a3 ω) (extW W e ω)) ω := by
  intro ω₀ hω₀
  set U := interior W with hUdef
  have hbE : ∀ z ∈ U, ‖extW W e z‖ ≤ 1 / 2 := by
    intro z hz
    have hzW := interior_subset hz
    have : extW W e z = e ⟨z, hzW⟩ := by simp [extW, hzW]
    rw [this]
    exact (norm_coe_le_norm e _).trans hn
  have hB := bfun_differentiableOn U a1 a2 a3 (extW W e) d1 d2 d3 hh
    (fun z hz => hb1 z (interior_subset hz)) (fun z hz => hb3 z (interior_subset hz)) hbE
  have hbB : ∀ z ∈ U, ‖bfun (a1 z) (a2 z) (a3 z) (extW W e z)‖ ≤ 17 / 64 := by
    intro z hz
    have := bfun_bound (1 / 32) (by norm_num) le_rfl (a1 z) (a2 z) (a3 z) (extW W e z)
      (hb1 z (interior_subset hz)) (hb2 z (interior_subset hz)) (hb3 z (interior_subset hz)) (hbE z hz)
    linarith
  have hG := param_integral_ode U isOpen_interior (interior_invariant W hW)
    (fun z => bfun (a1 z) (a2 z) (a3 z) (extW W e z)) hB (17 / 64) hbB hω₀
  have hEq : ∀ ω ∈ U, extW W e ω = -∫ t in Ioi (0 : ℝ), ((Real.exp (-t) : ℝ) : ℂ) *
      bfun (a1 (ω + t)) (a2 (ω + t)) (a3 (ω + t)) (extW W e (ω + t)) := by
    intro ω hω
    have hωW := interior_subset hω
    have h := hf ⟨ω, hωW⟩
    rw [Top_eq_integral W hW a1 a2 a3 e ω hωW] at h
    have hext : extW W e ω = e ⟨ω, hωW⟩ := by simp [extW, hωW]
    rw [hext]
    exact h
  have hev : extW W e =ᶠ[𝓝 ω₀] fun ω => -∫ t in Ioi (0 : ℝ), ((Real.exp (-t) : ℝ) : ℂ) *
      bfun (a1 (ω + t)) (a2 (ω + t)) (a3 (ω + t)) (extW W e (ω + t)) := by
    filter_upwards [(isOpen_interior (s := W)).mem_nhds hω₀] with ω hω
    exact hEq ω hω
  refine (hG.neg.congr_of_eventuallyEq hev).congr_deriv ?_
  rw [hEq ω₀ hω₀]
  ring

/-- `e'` bounded by `1/2`, continuous on `W` and solving (2) in the interior, is the solution of (3). -/
theorem ode_to_integral (W : Set ℂ) (hW : ∀ ω ∈ W, ∀ t : ℝ, 0 ≤ t → ω + (t : ℂ) ∈ W) (a1 a2 a3 : ℂ → ℂ)
    (h1 : ContinuousOn a1 W) (h2 : ContinuousOn a2 W) (h3 : ContinuousOn a3 W)
    (hb1 : ∀ ω ∈ W, ‖a1 ω‖ ≤ 1 / 32) (hb2 : ∀ ω ∈ W, ‖a2 ω‖ ≤ 1 / 32) (hb3 : ∀ ω ∈ W, ‖a3 ω‖ ≤ 1 / 32)
    (e' : ℂ → ℂ) (hc' : ContinuousOn e' W) (hb' : ∀ ω ∈ W, ‖e' ω‖ ≤ 1 / 2)
    (hd' : ∀ ω ∈ interior W, HasDerivAt e' (e' ω + bfun (a1 ω) (a2 ω) (a3 ω) (e' ω)) ω)
    {ω : ℂ} (hω : ω ∈ interior W) :
    e' ω = -∫ t in Ioi (0 : ℝ), ((Real.exp (-t) : ℝ) : ℂ) *
      bfun (a1 (ω + t)) (a2 (ω + t)) (a3 (ω + t)) (e' (ω + t)) := by
  have hmem : ∀ t : ℝ, 0 ≤ t → ω + (t : ℂ) ∈ interior W := fun t ht =>
    interior_invariant W hW ω hω t ht
  have hmemW : ∀ t : ℝ, 0 ≤ t → ω + (t : ℂ) ∈ W := fun t ht => interior_subset (hmem t ht)
  set B : ℝ → ℂ := fun t => bfun (a1 (ω + t)) (a2 (ω + t)) (a3 (ω + t)) (e' (ω + t)) with hB
  have hexp : Continuous (fun t : ℝ => ((Real.exp (-t) : ℝ) : ℂ)) :=
    Complex.continuous_ofReal.comp (Real.continuous_exp.comp continuous_neg)
  have hBcont : ContinuousOn B (Ici 0) := by
    have hX : ∀ {f : ℂ → ℂ}, ContinuousOn f W → Continuous (fun x : Ici (0 : ℝ) => f (ω + (x.1 : ℝ))) := by
      intro f hf
      have : ContinuousOn (fun t : ℝ => f (ω + (t : ℂ))) (Ici 0) :=
        ContinuousOn.comp hf (by fun_prop) (fun t ht => hmemW t ht)
      exact continuousOn_iff_continuous_domRestrict.1 this
    have hb : Continuous (fun x : Ici (0 : ℝ) => bfun (a1 (ω + (x.1 : ℝ))) (a2 (ω + (x.1 : ℝ)))
        (a3 (ω + (x.1 : ℝ))) (e' (ω + (x.1 : ℝ)))) :=
      bfun_continuous _ _ _ _ (hX h1) (hX h2) (hX h3) (hX hc') (fun x => hb1 _ (hmemW x.1 x.2))
        (fun x => hb3 _ (hmemW x.1 x.2)) (fun x => hb' _ (hmemW x.1 x.2))
    exact continuousOn_iff_continuous_domRestrict.2 hb
  have hBb : ∀ t : ℝ, 0 ≤ t → ‖B t‖ ≤ 17 / 64 := by
    intro t ht
    have := bfun_bound (1 / 32) (by norm_num) le_rfl (a1 (ω + t)) (a2 (ω + t)) (a3 (ω + t)) (e' (ω + t))
      (hb1 _ (hmemW t ht)) (hb2 _ (hmemW t ht)) (hb3 _ (hmemW t ht)) (hb' _ (hmemW t ht))
    show ‖bfun _ _ _ _‖ ≤ _
    linarith
  set φ : ℝ → ℂ := fun x => ((Real.exp (-x) : ℝ) : ℂ) * e' (ω + x) with hφ
  have hderiv : ∀ x ∈ Ici (0 : ℝ), HasDerivAt φ (((Real.exp (-x) : ℝ) : ℂ) * B x) x := by
    intro x hx
    have hx0 : 0 ≤ x := hx
    have h1' : HasDerivAt (fun y : ℝ => e' (ω + y)) (e' (ω + x) + B x) x :=
      ((hd' _ (hmem x hx0)).comp_const_add ω (x : ℂ)).comp_ofReal
    have h2' : HasDerivAt (fun t : ℝ => ((Real.exp (-t) : ℝ) : ℂ)) (-((Real.exp (-x) : ℝ) : ℂ)) x := by
      have := (hasDerivAt_neg x).exp
      exact this.ofReal_comp.congr_deriv (by push_cast; ring)
    refine (h2'.mul h1').congr_deriv ?_
    ring
  have hint : IntegrableOn (fun x : ℝ => ((Real.exp (-x) : ℝ) : ℂ) * B x) (Ioi 0) := by
    refine Integrable.mono' ((integrableOn_exp_neg_Ioi 0).mul_const (17 / 64 : ℝ)) ?_ ?_
    · exact ContinuousOn.aestronglyMeasurable (hexp.continuousOn.mul (hBcont.mono Ioi_subset_Ici_self))
        measurableSet_Ioi
    · refine (ae_restrict_iff' measurableSet_Ioi).2 (Filter.Eventually.of_forall fun t ht => ?_)
      rw [norm_mul, Complex.norm_real, Real.norm_of_nonneg (Real.exp_pos _).le]
      have := Real.exp_pos (-t)
      have h2 := hBb t (le_of_lt ht)
      nlinarith
  have hlim : Tendsto φ atTop (𝓝 0) := by
    refine squeeze_zero_norm' ?_ (by simpa using Real.tendsto_exp_neg_atTop_nhds_zero.const_mul (1 / 2 : ℝ))
    filter_upwards [eventually_ge_atTop (0 : ℝ)] with x hx
    rw [hφ]
    simp only
    rw [norm_mul, Complex.norm_real, Real.norm_of_nonneg (Real.exp_pos _).le]
    have := Real.exp_pos (-x)
    nlinarith [hb' _ (hmemW x hx)]
  have hmain := integral_Ioi_of_hasDerivAt_of_tendsto' hderiv hint hlim
  have h0 : φ 0 = e' ω := by simp [hφ]
  rw [h0] at hmain
  have : e' ω = -∫ x in Ioi (0 : ℝ), ((Real.exp (-x) : ℝ) : ℂ) * B x := by
    linear_combination hmain
  exact this

theorem step2_holomorphic (W : Set ℂ) (hW : ∀ ω ∈ W, ∀ t : ℝ, 0 ≤ t → ω + (t : ℂ) ∈ W) (a1 a2 a3 : ℂ → ℂ)
    (h1 : ContinuousOn a1 W) (h2 : ContinuousOn a2 W) (h3 : ContinuousOn a3 W)
    (hb1 : ∀ ω ∈ W, ‖a1 ω‖ ≤ 1 / 32) (hb2 : ∀ ω ∈ W, ‖a2 ω‖ ≤ 1 / 32) (hb3 : ∀ ω ∈ W, ‖a3 ω‖ ≤ 1 / 32)
    (d1 : DifferentiableOn ℂ a1 (interior W)) (d2 : DifferentiableOn ℂ a2 (interior W))
    (d3 : DifferentiableOn ℂ a3 (interior W)) :
    ∃ e : W →ᵇ ℂ, ‖e‖ ≤ 1 / 2 ∧ (∀ ω, e ω = Top W hW a1 a2 a3 e ω) ∧
      (∀ e' : W →ᵇ ℂ, ‖e'‖ ≤ 1 / 2 → (∀ ω, e' ω = Top W hW a1 a2 a3 e' ω) → e' = e) ∧
      DifferentiableOn ℂ (extW W e) (interior W) := by
  obtain ⟨e, hnorm, hfix, huniq, s, hs0, hsb, hs, hlim⟩ := step2_fixed W hW a1 a2 a3 h1 h2 h3 hb1 hb2 hb3
  refine ⟨e, hnorm, hfix, huniq, ?_⟩
  have hind : ∀ k, DifferentiableOn ℂ (extW W (s k)) (interior W) := by
    intro k
    induction k with
    | zero =>
      rw [hs0]
      have : extW W ((0 : W →ᵇ ℂ) : W → ℂ) = fun _ => 0 := by
        funext z; simp [extW]
      rw [this]; exact differentiableOn_const 0
    | succ k ih =>
      have := Top_holo W hW a1 a2 a3 d1 d2 d3 hb1 hb2 hb3 (s k) ih
        (fun x => (norm_coe_le_norm (s k) x).trans (hsb k))
      refine this.congr (fun z hz => ?_)
      have hzW := interior_subset hz
      simp only [extW, hzW, dite_true]
      exact hs k ⟨z, hzW⟩
  have hu : TendstoUniformly (fun k => ⇑(s k)) ⇑e atTop :=
    BoundedContinuousFunction.tendsto_iff_tendstoUniformly.1 hlim
  have hUW : TendstoUniformlyOn (fun k => extW W (s k)) (extW W e) atTop (interior W) := by
    rw [Metric.tendstoUniformlyOn_iff]
    intro ε hε
    filter_upwards [Metric.tendstoUniformly_iff.1 hu ε hε] with k hk z hz
    have hzW := interior_subset hz
    simp only [extW, hzW, dite_true]
    exact hk ⟨z, hzW⟩
  exact hUW.tendstoLocallyUniformlyOn.differentiableOn (Filter.Eventually.of_forall hind) isOpen_interior

theorem bfun_conj (a1 a2 a3 e : ℂ) :
    (starRingEnd ℂ) (bfun a1 a2 a3 e) =
      bfun ((starRingEnd ℂ) a1) ((starRingEnd ℂ) a2) ((starRingEnd ℂ) a3) ((starRingEnd ℂ) e) := by
  unfold bfun
  simp [map_sub, map_mul, map_add, map_div₀, map_pow, map_ofNat]

theorem step2_real (W : Set ℂ) (hW : ∀ ω ∈ W, ∀ t : ℝ, 0 ≤ t → ω + (t : ℂ) ∈ W) (a1 a2 a3 : ℂ → ℂ)
    (h1 : ContinuousOn a1 W) (h2 : ContinuousOn a2 W) (h3 : ContinuousOn a3 W)
    (hb1 : ∀ ω ∈ W, ‖a1 ω‖ ≤ 1 / 32) (hb2 : ∀ ω ∈ W, ‖a2 ω‖ ≤ 1 / 32) (hb3 : ∀ ω ∈ W, ‖a3 ω‖ ≤ 1 / 32)
    (c : ℝ) (hr1 : ∀ ω ∈ W, ω.im = c → (a1 ω).im = 0) (hr2 : ∀ ω ∈ W, ω.im = c → (a2 ω).im = 0)
    (hr3 : ∀ ω ∈ W, ω.im = c → (a3 ω).im = 0) :
    ∃ e : W →ᵇ ℂ, ‖e‖ ≤ 1 / 2 ∧ (∀ ω, e ω = Top W hW a1 a2 a3 e ω) ∧
      (∀ e' : W →ᵇ ℂ, ‖e'‖ ≤ 1 / 2 → (∀ ω, e' ω = Top W hW a1 a2 a3 e' ω) → e' = e) ∧
      ∀ ω : W, ω.1.im = c → (e ω).im = 0 := by
  obtain ⟨e, hnorm, hfix, huniq, s, hs0, hsb, hs, hlim⟩ := step2_fixed W hW a1 a2 a3 h1 h2 h3 hb1 hb2 hb3
  refine ⟨e, hnorm, hfix, huniq, ?_⟩
  have hreal : ∀ k, ∀ ω : W, ω.1.im = c → (s k ω).im = 0 := by
    intro k
    induction k with
    | zero => intro ω _; rw [hs0]; simp
    | succ k ih =>
      intro ω hω
      rw [hs k ω]
      have hline : ∀ t : ℝ, (shW W hW ω t).1.im = c := by
        intro t; simp [shW, hω]
      have hconj : (starRingEnd ℂ) (Top W hW a1 a2 a3 (s k) ω) = Top W hW a1 a2 a3 (s k) ω := by
        unfold Top Tint
        rw [map_neg, ← integral_conj]
        congr 2
        funext t
        have e1 : (starRingEnd ℂ) (a1 (shW W hW ω t).1) = a1 (shW W hW ω t).1 :=
          Complex.conj_eq_iff_im.2 (hr1 _ (shW W hW ω t).2 (hline t))
        have e2 : (starRingEnd ℂ) (a2 (shW W hW ω t).1) = a2 (shW W hW ω t).1 :=
          Complex.conj_eq_iff_im.2 (hr2 _ (shW W hW ω t).2 (hline t))
        have e3 : (starRingEnd ℂ) (a3 (shW W hW ω t).1) = a3 (shW W hW ω t).1 :=
          Complex.conj_eq_iff_im.2 (hr3 _ (shW W hW ω t).2 (hline t))
        have e4 : (starRingEnd ℂ) (s k (shW W hW ω t)) = s k (shW W hW ω t) :=
          Complex.conj_eq_iff_im.2 (ih _ (hline t))
        simp only [map_mul, bfun_conj, e1, e2, e3, e4, map_one, Complex.conj_ofReal]
      exact Complex.conj_eq_iff_im.1 hconj
  intro ω hω
  have hu : TendstoUniformly (fun k => ⇑(s k)) ⇑e atTop :=
    BoundedContinuousFunction.tendsto_iff_tendstoUniformly.1 hlim
  have hpt : Tendsto (fun k => (s k ω).im) atTop (𝓝 (e ω).im) :=
    (Complex.continuous_im.tendsto _).comp (hu.tendsto_at ω)
  exact tendsto_nhds_unique hpt (tendsto_const_nhds.congr (fun k => (hreal k ω hω).symm))

/-- The solution of (3) is the only continuous `e'` on `W`, `|e'| ≤ 1/2`, that solves (2) in the interior of `W`
(if `W` lies in the closure of its interior): the note's "the only one that is bounded as Re ω → +∞". -/
theorem step2_ode_unique (W : Set ℂ) (hW : ∀ ω ∈ W, ∀ t : ℝ, 0 ≤ t → ω + (t : ℂ) ∈ W) (a1 a2 a3 : ℂ → ℂ)
    (h1 : ContinuousOn a1 W) (h2 : ContinuousOn a2 W) (h3 : ContinuousOn a3 W)
    (hb1 : ∀ ω ∈ W, ‖a1 ω‖ ≤ 1 / 32) (hb2 : ∀ ω ∈ W, ‖a2 ω‖ ≤ 1 / 32) (hb3 : ∀ ω ∈ W, ‖a3 ω‖ ≤ 1 / 32)
    (hdense : W ⊆ closure (interior W)) :
    ∃ e : W →ᵇ ℂ, ‖e‖ ≤ 1 / 2 ∧ (∀ ω, e ω = Top W hW a1 a2 a3 e ω) ∧
      ∀ e' : ℂ → ℂ, ContinuousOn e' W → (∀ ω ∈ W, ‖e' ω‖ ≤ 1 / 2) →
        (∀ ω ∈ interior W, HasDerivAt e' (e' ω + bfun (a1 ω) (a2 ω) (a3 ω) (e' ω)) ω) →
        ∀ ω ∈ W, e' ω = extW W e ω := by
  obtain ⟨e, hn, hf, hu, -⟩ := step2_fixed W hW a1 a2 a3 h1 h2 h3 hb1 hb2 hb3
  refine ⟨e, hn, hf, fun e' hc' hb' hd' => ?_⟩
  set g : C(W, ℂ) := ⟨fun ω => e' ω.1, continuousOn_iff_continuous_domRestrict.1 hc'⟩ with hg
  set e'' : W →ᵇ ℂ := BoundedContinuousFunction.mkOfBound g 1 (fun x y => by
    calc dist (g x) (g y) ≤ ‖g x‖ + ‖g y‖ := dist_le_norm_add_norm _ _
      _ ≤ 1 := by
        have hx := hb' x.1 x.2
        have hy := hb' y.1 y.2
        show ‖e' x.1‖ + ‖e' y.1‖ ≤ 1
        linarith) with he''
  have hn'' : ‖e''‖ ≤ 1 / 2 := (BoundedContinuousFunction.norm_le (by norm_num)).2 fun x => hb' x.1 x.2
  have hF2c : Continuous (Top W hW a1 a2 a3 e'') :=
    Top_continuous W hW a1 a2 a3 e'' h1 h2 h3 e''.continuous hb1 hb2 hb3
      (fun x => (norm_coe_le_norm e'' x).trans hn'')
  have hTop : ∀ z (hz : z ∈ W), Top W hW a1 a2 a3 e'' ⟨z, hz⟩ = -∫ t in Ioi (0 : ℝ),
      ((Real.exp (-t) : ℝ) : ℂ) * bfun (a1 (z + t)) (a2 (z + t)) (a3 (z + t)) (e' (z + t)) := by
    intro z hz
    rw [Top_eq_integral W hW a1 a2 a3 e'' z hz]
    congr 1
    refine setIntegral_congr_fun measurableSet_Ioi (fun t ht => ?_)
    have hzt : z + (t : ℂ) ∈ W := hW z hz t (le_of_lt ht)
    have : extW W e'' (z + t) = e' (z + t) := by
      simp only [extW, hzt, dite_true]
      rfl
    rw [this]
  set F2 : ℂ → ℂ := fun z => -∫ t in Ioi (0 : ℝ), ((Real.exp (-t) : ℝ) : ℂ) *
    bfun (a1 (z + t)) (a2 (z + t)) (a3 (z + t)) (e' (z + t)) with hF2
  have hF2cont : ContinuousOn F2 W := by
    rw [continuousOn_iff_continuous_domRestrict]
    have : W.domRestrict F2 = Top W hW a1 a2 a3 e'' := by
      funext ⟨z, hz⟩
      exact (hTop z hz).symm
    rw [this]; exact hF2c
  have heq : EqOn e' F2 (interior W) := fun ω hω =>
    ode_to_integral W hW a1 a2 a3 h1 h2 h3 hb1 hb2 hb3 e' hc' hb' hd' hω
  have heqW : EqOn e' F2 W := heq.of_subset_closure hc' hF2cont interior_subset hdense
  have hfix : ∀ ω : W, e'' ω = Top W hW a1 a2 a3 e'' ω := by
    rintro ⟨z, hz⟩
    rw [hTop z hz]
    exact heqW hz
  have hee : e'' = e := hu e'' hn'' hfix
  intro ω hω
  have : extW W e ω = e ⟨ω, hω⟩ := by simp [extW, hω]
  rw [this, ← hee]
  rfl

end DSS.Strip
