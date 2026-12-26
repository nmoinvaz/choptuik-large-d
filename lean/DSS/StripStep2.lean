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

end DSS.Strip
