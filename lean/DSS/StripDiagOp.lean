import DSS.StripStep2
import DSS.StripDiagCR

/-!
# The operator of step 2 on the whole of Ω₁ (#1329, leandiag)

notes/NO_ECHO_LARGE_D.md, step 2.  From `ω` with `Im ω < R` and `Re ω − Im ω ≤ −2R` the note's path goes along `ω + tc`,
`c = 1 + i`, for the length `τ(ω) = R − Im ω` and then to the right; from every other point it goes to the right.  With
`t = Re s − Re ω` as the parameter the weight is `|e^(ω − s)| = e^(−t)` and `ds/dt` has modulus `1` or `√2`, so the
operator is leanwhole's `Tint` with the phase `g(t) = c e^(−it)` for `t < τ`, `e^(−iτ)` after.

`tauR R ω = max 0 (min (R − Im ω) (−R − Re ω))` is that length: it is continuous on the whole plane and is `R − Im ω`
exactly on the diagonal part, and `0` on `Im ω ≥ R` and on `Re ω ≥ −R`.

* `TopD_bound`, `TopD_lip`, `TopD_continuous`: the constants `(17/64)√2 < 1/2` and `(15/64)√2 < 1/2`, and continuity
  (the phase jumps at `t = τ(ω)`, which is a single `t` for each `ω`).
* `diag_fixed`: on a set `W` that is invariant under `+t` (`t ≥ 0`) and under the diagonal leg, there is one bounded
  continuous `e`, `|e| ≤ 1/2`, with `e = TopD e`; it is the limit of the Picard iterates and the only one.
-/

set_option autoImplicit false
set_option linter.unnecessarySeqFocus false

namespace DSS.Strip

open MeasureTheory Set Filter Topology BoundedContinuousFunction
open DSS.EchoFreeContract

/-- The length of the diagonal leg of the path from `ω`. -/
noncomputable def tauR (R : ℝ) (ω : ℂ) : ℝ := max 0 (min (R - ω.im) (-R - ω.re))

theorem tauR_continuous (R : ℝ) : Continuous (tauR R) := by
  unfold tauR; fun_prop

theorem tauR_nonneg (R : ℝ) (ω : ℂ) : 0 ≤ tauR R ω := le_max_left _ _

/-- The point of the path from `ω` with the parameter `t` (`t < 0` counts as `0`). -/
noncomputable def pathPt (R : ℝ) (ω : ℂ) (t : ℝ) : ℂ :=
  ω + ((min (max t 0) (tauR R ω) : ℝ) : ℂ) * cdir + ((max (max t 0 - tauR R ω) 0 : ℝ) : ℂ)

theorem pathPt_continuous_ω (R t : ℝ) : Continuous fun ω : ℂ => pathPt R ω t := by
  unfold pathPt
  have := tauR_continuous R
  fun_prop

theorem pathPt_continuous_t (R : ℝ) (ω : ℂ) : Continuous fun t : ℝ => pathPt R ω t := by
  unfold pathPt
  fun_prop

theorem pathPt_zero (R : ℝ) (ω : ℂ) (h : tauR R ω = 0) (t : ℝ) (ht : 0 ≤ t) : pathPt R ω t = ω + (t : ℂ) := by
  unfold pathPt
  rw [h, max_eq_left ht, min_eq_right ht, sub_zero, max_eq_left ht]
  simp

/-- `W` is closed under the path: along the diagonal leg, and to the right from its end. -/
def DiagInv (R : ℝ) (W : Set ℂ) : Prop :=
  (∀ ω ∈ W, ∀ t : ℝ, 0 ≤ t → ω + (tauR R ω : ℂ) * cdir + (t : ℂ) ∈ W) ∧
    ∀ ω ∈ W, ∀ t : ℝ, 0 ≤ t → t ≤ tauR R ω → ω + (t : ℂ) * cdir ∈ W

theorem pathPt_mem (R : ℝ) (W : Set ℂ) (hW : DiagInv R W) (ω : W) (t : ℝ) : pathPt R ω.1 t ∈ W := by
  unfold pathPt
  have hτ := tauR_nonneg R ω.1
  by_cases h : max t 0 ≤ tauR R ω.1
  · rw [min_eq_left h, max_eq_right (by linarith : max t 0 - tauR R ω.1 ≤ 0)]
    simpa using hW.2 ω.1 ω.2 _ (le_max_right _ _) h
  · push Not at h
    rw [min_eq_right h.le, max_eq_left (by linarith : 0 ≤ max t 0 - tauR R ω.1)]
    exact hW.1 ω.1 ω.2 _ (by linarith)

/-- The path as a map into `W`. -/
noncomputable def pathW (R : ℝ) (W : Set ℂ) (hW : DiagInv R W) (ω : W) (t : ℝ) : W := ⟨pathPt R ω.1 t, pathPt_mem R W hW ω t⟩

theorem pathW_continuous_ω (R : ℝ) (W : Set ℂ) (hW : DiagInv R W) (t : ℝ) :
    Continuous fun ω : W => pathW R W hW ω t :=
  Continuous.subtype_mk ((pathPt_continuous_ω R t).comp continuous_subtype_val) _

theorem pathW_continuous_t (R : ℝ) (W : Set ℂ) (hW : DiagInv R W) (ω : W) :
    Continuous fun t : ℝ => pathW R W hW ω t :=
  Continuous.subtype_mk (pathPt_continuous_t R ω.1) _

/-- The phase `e^(ω − s) ds / e^(−t) dt` along the path. -/
noncomputable def gph (τ t : ℝ) : ℂ :=
  if t ≤ τ then cdir * Complex.exp (((-t : ℝ) : ℂ) * Complex.I) else Complex.exp (((-τ : ℝ) : ℂ) * Complex.I)

theorem gph_norm (τ t : ℝ) : ‖gph τ t‖ ≤ Real.sqrt 2 := by
  have h1 : (1 : ℝ) ≤ Real.sqrt 2 := by
    rw [show (1 : ℝ) = Real.sqrt 1 by simp]
    exact Real.sqrt_le_sqrt (by norm_num)
  unfold gph
  split_ifs
  · rw [norm_mul, norm_cdir, Complex.norm_exp_ofReal_mul_I, mul_one]
  · rw [Complex.norm_exp_ofReal_mul_I]; exact h1

theorem gph_measurable (τ : ℝ) : Measurable fun t : ℝ => gph τ t := by
  unfold gph
  refine Measurable.ite measurableSet_Iic ?_ measurable_const
  fun_prop

theorem gph_continuousAt {X : Type*} [TopologicalSpace X] (τ : X → ℝ) (x₀ : X) (hτ : ContinuousAt τ x₀) (t : ℝ)
    (ht : t ≠ τ x₀) : ContinuousAt (fun x => gph (τ x) t) x₀ := by
  rcases lt_or_gt_of_ne ht with h | h
  · have hev : ∀ᶠ x in 𝓝 x₀, t < τ x := hτ.eventually (lt_mem_nhds h)
    refine (continuousAt_const (y := cdir * Complex.exp (((-t : ℝ) : ℂ) * Complex.I))).congr ?_
    filter_upwards [hev] with x hx
    unfold gph
    simp only [hx.le, ↓reduceIte]
  · have hev : ∀ᶠ x in 𝓝 x₀, τ x < t := hτ.eventually (gt_mem_nhds h)
    have hc : ContinuousAt (fun x => Complex.exp (((-τ x : ℝ) : ℂ) * Complex.I)) x₀ := by
      have : ContinuousAt (fun x => ((-τ x : ℝ) : ℂ)) x₀ := Complex.continuous_ofReal.continuousAt.comp hτ.neg
      exact (Complex.continuous_exp.continuousAt).comp (this.mul continuousAt_const)
    refine hc.congr ?_
    filter_upwards [hev] with x hx
    unfold gph
    simp only [not_le.2 hx, ↓reduceIte]

/-- The operator `T` of step 2 along the note's path. -/
noncomputable def TopD (R : ℝ) (W : Set ℂ) (hW : DiagInv R W) (a1 a2 a3 : ℂ → ℂ) (u : W → ℂ) (ω : W) : ℂ :=
  Tint (fun t => a1 (pathPt R ω.1 t)) (fun t => a2 (pathPt R ω.1 t)) (fun t => a3 (pathPt R ω.1 t))
    (fun t => gph (tauR R ω.1) t) (fun t => u (pathW R W hW ω t))

theorem TopD_integrand_measurable (R : ℝ) (W : Set ℂ) (hW : DiagInv R W) (a1 a2 a3 : ℂ → ℂ) (u : W → ℂ)
    (h1 : ContinuousOn a1 W) (h2 : ContinuousOn a2 W) (h3 : ContinuousOn a3 W) (hu : Continuous u)
    (hb1 : ∀ ω ∈ W, ‖a1 ω‖ ≤ 1 / 32) (hb3 : ∀ ω ∈ W, ‖a3 ω‖ ≤ 1 / 32) (hbu : ∀ x, ‖u x‖ ≤ 1 / 2) (ω : W) :
    AEStronglyMeasurable (fun t : ℝ => ((Real.exp (-t) : ℝ) : ℂ) *
      (bfun (a1 (pathPt R ω.1 t)) (a2 (pathPt R ω.1 t)) (a3 (pathPt R ω.1 t)) (u (pathW R W hW ω t)) *
        gph (tauR R ω.1) t)) volume := by
  have hc : ∀ {f : ℂ → ℂ}, ContinuousOn f W → Continuous (fun t : ℝ => f (pathPt R ω.1 t)) := by
    intro f hf
    exact (continuousOn_iff_continuous_domRestrict.1 hf).comp (pathW_continuous_t R W hW ω)
  have hb : Continuous (fun t : ℝ => bfun (a1 (pathPt R ω.1 t)) (a2 (pathPt R ω.1 t)) (a3 (pathPt R ω.1 t))
      (u (pathW R W hW ω t))) :=
    bfun_continuous _ _ _ _ (hc h1) (hc h2) (hc h3) (hu.comp (pathW_continuous_t R W hW ω))
      (fun t => hb1 _ (pathW R W hW ω t).2) (fun t => hb3 _ (pathW R W hW ω t).2) (fun t => hbu _)
  refine Measurable.aestronglyMeasurable ?_
  exact (Complex.measurable_ofReal.comp (Real.measurable_exp.comp measurable_neg)).mul
    (hb.measurable.mul (gph_measurable _))

theorem TopD_integrable (R : ℝ) (W : Set ℂ) (hW : DiagInv R W) (a1 a2 a3 : ℂ → ℂ) (u : W → ℂ)
    (h1 : ContinuousOn a1 W) (h2 : ContinuousOn a2 W) (h3 : ContinuousOn a3 W) (hu : Continuous u)
    (hb1 : ∀ ω ∈ W, ‖a1 ω‖ ≤ 1 / 32) (hb2 : ∀ ω ∈ W, ‖a2 ω‖ ≤ 1 / 32) (hb3 : ∀ ω ∈ W, ‖a3 ω‖ ≤ 1 / 32)
    (hbu : ∀ x, ‖u x‖ ≤ 1 / 2) (ω : W) :
    IntegrableOn (fun t : ℝ => ((Real.exp (-t) : ℝ) : ℂ) *
      (bfun (a1 (pathPt R ω.1 t)) (a2 (pathPt R ω.1 t)) (a3 (pathPt R ω.1 t)) (u (pathW R W hW ω t)) *
        gph (tauR R ω.1) t)) (Ioi 0) := by
  refine Integrable.mono' ((integrableOn_exp_neg_Ioi 0).mul_const (17 / 64 * Real.sqrt 2))
    (TopD_integrand_measurable R W hW a1 a2 a3 u h1 h2 h3 hu hb1 hb3 hbu ω).restrict ?_
  refine (ae_restrict_iff' measurableSet_Ioi).2 (Filter.Eventually.of_forall fun t ht => ?_)
  have hb := bfun_bound (1 / 32) (by norm_num) le_rfl (a1 (pathPt R ω.1 t)) (a2 (pathPt R ω.1 t))
    (a3 (pathPt R ω.1 t)) (u (pathW R W hW ω t)) (hb1 _ (pathW R W hW ω t).2) (hb2 _ (pathW R W hW ω t).2)
    (hb3 _ (pathW R W hW ω t).2) (hbu _)
  rw [norm_mul, norm_mul, Complex.norm_real, Real.norm_of_nonneg (Real.exp_pos _).le]
  have hg := gph_norm (tauR R ω.1) t
  have := mul_le_mul hb hg (norm_nonneg _) (by norm_num)
  have he := Real.exp_pos (-t)
  nlinarith

theorem TopD_bound (R : ℝ) (W : Set ℂ) (hW : DiagInv R W) (a1 a2 a3 : ℂ → ℂ) (u : W → ℂ)
    (hb1 : ∀ ω ∈ W, ‖a1 ω‖ ≤ 1 / 32) (hb2 : ∀ ω ∈ W, ‖a2 ω‖ ≤ 1 / 32) (hb3 : ∀ ω ∈ W, ‖a3 ω‖ ≤ 1 / 32)
    (hbu : ∀ x, ‖u x‖ ≤ 1 / 2) (ω : W) : ‖TopD R W hW a1 a2 a3 u ω‖ ≤ 17 / 64 * Real.sqrt 2 :=
  T_ball _ _ _ _ _ (fun t _ => hb1 _ (pathW R W hW ω t).2) (fun t _ => hb2 _ (pathW R W hW ω t).2)
    (fun t _ => hb3 _ (pathW R W hW ω t).2) (fun t _ => gph_norm _ t) (fun _ _ => hbu _)

theorem TopD_lip (R : ℝ) (W : Set ℂ) (hW : DiagInv R W) (a1 a2 a3 : ℂ → ℂ) (u v : W → ℂ)
    (h1 : ContinuousOn a1 W) (h2 : ContinuousOn a2 W) (h3 : ContinuousOn a3 W) (hu : Continuous u)
    (hv : Continuous v) (hb1 : ∀ ω ∈ W, ‖a1 ω‖ ≤ 1 / 32) (hb2 : ∀ ω ∈ W, ‖a2 ω‖ ≤ 1 / 32)
    (hb3 : ∀ ω ∈ W, ‖a3 ω‖ ≤ 1 / 32) (hbu : ∀ x, ‖u x‖ ≤ 1 / 2) (hbv : ∀ x, ‖v x‖ ≤ 1 / 2) (ε : ℝ)
    (hε : 0 ≤ ε) (huv : ∀ x, ‖u x - v x‖ ≤ ε) (ω : W) :
    ‖TopD R W hW a1 a2 a3 u ω - TopD R W hW a1 a2 a3 v ω‖ ≤ 15 / 64 * Real.sqrt 2 * ε :=
  T_lip _ _ _ _ _ _ ε hε (fun t _ => hb1 _ (pathW R W hW ω t).2) (fun t _ => hb2 _ (pathW R W hW ω t).2)
    (fun t _ => hb3 _ (pathW R W hW ω t).2) (fun t _ => gph_norm _ t) (fun _ _ => hbu _) (fun _ _ => hbv _)
    (fun _ _ => huv _) (TopD_integrable R W hW a1 a2 a3 u h1 h2 h3 hu hb1 hb2 hb3 hbu ω)
    (TopD_integrable R W hW a1 a2 a3 v h1 h2 h3 hv hb1 hb2 hb3 hbv ω)

theorem TopD_continuous (R : ℝ) (W : Set ℂ) (hW : DiagInv R W) (a1 a2 a3 : ℂ → ℂ) (u : W → ℂ)
    (h1 : ContinuousOn a1 W) (h2 : ContinuousOn a2 W) (h3 : ContinuousOn a3 W) (hu : Continuous u)
    (hb1 : ∀ ω ∈ W, ‖a1 ω‖ ≤ 1 / 32) (hb2 : ∀ ω ∈ W, ‖a2 ω‖ ≤ 1 / 32) (hb3 : ∀ ω ∈ W, ‖a3 ω‖ ≤ 1 / 32)
    (hbu : ∀ x, ‖u x‖ ≤ 1 / 2) : Continuous (TopD R W hW a1 a2 a3 u) := by
  rw [continuous_iff_continuousAt]
  intro ω₀
  unfold TopD Tint
  refine ContinuousAt.neg ?_
  refine continuousAt_of_dominated (μ := volume.restrict (Ioi (0 : ℝ)))
    (F := fun (ω : W) (t : ℝ) => ((Real.exp (-t) : ℝ) : ℂ) *
      (bfun (a1 (pathPt R ω.1 t)) (a2 (pathPt R ω.1 t)) (a3 (pathPt R ω.1 t)) (u (pathW R W hW ω t)) *
        gph (tauR R ω.1) t))
    (bound := fun t => Real.exp (-t) * (17 / 64 * Real.sqrt 2)) ?_ ?_ ?_ ?_
  · exact Filter.Eventually.of_forall fun ω =>
      (TopD_integrand_measurable R W hW a1 a2 a3 u h1 h2 h3 hu hb1 hb3 hbu ω).restrict
  · refine Filter.Eventually.of_forall fun ω => ?_
    refine (ae_restrict_iff' measurableSet_Ioi).2 (Filter.Eventually.of_forall fun t ht => ?_)
    have hb := bfun_bound (1 / 32) (by norm_num) le_rfl (a1 (pathPt R ω.1 t)) (a2 (pathPt R ω.1 t))
      (a3 (pathPt R ω.1 t)) (u (pathW R W hW ω t)) (hb1 _ (pathW R W hW ω t).2) (hb2 _ (pathW R W hW ω t).2)
      (hb3 _ (pathW R W hW ω t).2) (hbu _)
    rw [norm_mul, norm_mul, Complex.norm_real, Real.norm_of_nonneg (Real.exp_pos _).le]
    have hg := gph_norm (tauR R ω.1) t
    have := mul_le_mul hb hg (norm_nonneg _) (by norm_num)
    have he := Real.exp_pos (-t)
    nlinarith
  · exact (integrableOn_exp_neg_Ioi 0).mul_const _
  · have hne : ∀ᵐ t ∂(volume.restrict (Ioi (0 : ℝ))), t ≠ tauR R ω₀.1 := by
      have h0 : (volume : Measure ℝ) {tauR R ω₀.1} = 0 := measure_singleton _
      have := measure_eq_zero_iff_ae_notMem.1 h0
      exact ae_restrict_of_ae (by filter_upwards [this] with t ht; exact ht)
    filter_upwards [hne] with t ht
    have hτc : ContinuousAt (fun ω : W => tauR R ω.1) ω₀ :=
      ((tauR_continuous R).comp continuous_subtype_val).continuousAt
    have hc : ∀ {f : ℂ → ℂ}, ContinuousOn f W → Continuous (fun ω : W => f (pathPt R ω.1 t)) := by
      intro f hf
      exact (continuousOn_iff_continuous_domRestrict.1 hf).comp (pathW_continuous_ω R W hW t)
    have hb : ContinuousAt (fun ω : W => bfun (a1 (pathPt R ω.1 t)) (a2 (pathPt R ω.1 t))
        (a3 (pathPt R ω.1 t)) (u (pathW R W hW ω t))) ω₀ :=
      (bfun_continuous _ _ _ _ (hc h1) (hc h2) (hc h3) (hu.comp (pathW_continuous_ω R W hW t))
        (fun ω => hb1 _ (pathW R W hW ω t).2) (fun ω => hb3 _ (pathW R W hW ω t).2) (fun ω => hbu _)).continuousAt
    exact continuousAt_const.mul (hb.mul (gph_continuousAt (fun ω : W => tauR R ω.1) ω₀ hτc t ht))

open Metric in
/-- The operator on the closed ball of radius `1/2` of the bounded continuous functions on `W`. -/
noncomputable def TBD (R : ℝ) (W : Set ℂ) (hW : DiagInv R W) (a1 a2 a3 : ℂ → ℂ)
    (h1 : ContinuousOn a1 W) (h2 : ContinuousOn a2 W) (h3 : ContinuousOn a3 W)
    (hb1 : ∀ ω ∈ W, ‖a1 ω‖ ≤ 1 / 32) (hb2 : ∀ ω ∈ W, ‖a2 ω‖ ≤ 1 / 32) (hb3 : ∀ ω ∈ W, ‖a3 ω‖ ≤ 1 / 32)
    (u : closedBall (0 : W →ᵇ ℂ) (1 / 2)) : closedBall (0 : W →ᵇ ℂ) (1 / 2) :=
  have hu : ∀ x, ‖u.1 x‖ ≤ 1 / 2 := fun x => (norm_coe_le_norm u.1 x).trans (mem_closedBall_zero_iff.1 u.2)
  have hbd : ∀ x, ‖TopD R W hW a1 a2 a3 u.1 x‖ ≤ 17 / 64 * Real.sqrt 2 := fun x =>
    TopD_bound R W hW a1 a2 a3 u.1 hb1 hb2 hb3 hu x
  ⟨BoundedContinuousFunction.mkOfBound
    ⟨TopD R W hW a1 a2 a3 u.1, TopD_continuous R W hW a1 a2 a3 u.1 h1 h2 h3 u.1.continuous hb1 hb2 hb3 hu⟩
    (2 * (17 / 64 * Real.sqrt 2)) (fun x y => by
      calc dist (TopD R W hW a1 a2 a3 u.1 x) (TopD R W hW a1 a2 a3 u.1 y)
          ≤ ‖TopD R W hW a1 a2 a3 u.1 x‖ + ‖TopD R W hW a1 a2 a3 u.1 y‖ := dist_le_norm_add_norm _ _
        _ ≤ 2 * (17 / 64 * Real.sqrt 2) := by linarith [hbd x, hbd y]),
    mem_closedBall_zero_iff.2 ((BoundedContinuousFunction.norm_le (by norm_num)).2 fun x => by
      have := hbd x
      have h17 := sqrt2_17
      exact (le_of_lt (lt_of_le_of_lt this h17)))⟩

theorem diag_fixed (R : ℝ) (W : Set ℂ) (hW : DiagInv R W) (a1 a2 a3 : ℂ → ℂ)
    (h1 : ContinuousOn a1 W) (h2 : ContinuousOn a2 W) (h3 : ContinuousOn a3 W)
    (hb1 : ∀ ω ∈ W, ‖a1 ω‖ ≤ 1 / 32) (hb2 : ∀ ω ∈ W, ‖a2 ω‖ ≤ 1 / 32) (hb3 : ∀ ω ∈ W, ‖a3 ω‖ ≤ 1 / 32) :
    ∃ e : W →ᵇ ℂ, ‖e‖ ≤ 1 / 2 ∧ (∀ ω, e ω = TopD R W hW a1 a2 a3 e ω) ∧
      (∀ e' : W →ᵇ ℂ, ‖e'‖ ≤ 1 / 2 → (∀ ω, e' ω = TopD R W hW a1 a2 a3 e' ω) → e' = e) ∧
      ∃ s : ℕ → (W →ᵇ ℂ), s 0 = 0 ∧ (∀ k, ‖s k‖ ≤ 1 / 2) ∧
        (∀ k ω, s (k + 1) ω = TopD R W hW a1 a2 a3 (s k) ω) ∧ Tendsto s atTop (𝓝 e) := by
  set T := TBD R W hW a1 a2 a3 h1 h2 h3 hb1 hb2 hb3 with hT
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
    have := TopD_lip R W hW a1 a2 a3 u.1 v.1 h1 h2 h3 u.1.continuous v.1.continuous hb1 hb2 hb3 hu hv
      (dist u.1 v.1) dist_nonneg (fun x => by
        rw [← dist_eq_norm]; exact BoundedContinuousFunction.dist_coe_le_dist x) ω
    rw [dist_eq_norm]
    exact this
  have : Nonempty (Metric.closedBall (0 : W →ᵇ ℂ) (1 / 2)) := ⟨⟨0, by simp⟩⟩
  have : IsClosed (Metric.closedBall (0 : W →ᵇ ℂ) (1 / 2)) := Metric.isClosed_closedBall
  have : CompleteSpace (Metric.closedBall (0 : W →ᵇ ℂ) (1 / 2)) := IsClosed.completeSpace_coe
  set x := ContractingWith.fixedPoint T hcon with hx
  have hfix : T x = x := ContractingWith.fixedPoint_isFixedPt hcon
  have hfix' : ∀ ω, x.1 ω = TopD R W hW a1 a2 a3 x.1 ω := fun ω => by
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

theorem diag_real (R : ℝ) (W : Set ℂ) (hW : DiagInv R W) (a1 a2 a3 : ℂ → ℂ)
    (h1 : ContinuousOn a1 W) (h2 : ContinuousOn a2 W) (h3 : ContinuousOn a3 W)
    (hb1 : ∀ ω ∈ W, ‖a1 ω‖ ≤ 1 / 32) (hb2 : ∀ ω ∈ W, ‖a2 ω‖ ≤ 1 / 32) (hb3 : ∀ ω ∈ W, ‖a3 ω‖ ≤ 1 / 32)
    (c : ℝ) (hτ : ∀ ω ∈ W, ω.im = c → tauR R ω = 0) (hr1 : ∀ ω ∈ W, ω.im = c → (a1 ω).im = 0)
    (hr2 : ∀ ω ∈ W, ω.im = c → (a2 ω).im = 0) (hr3 : ∀ ω ∈ W, ω.im = c → (a3 ω).im = 0)
    (e : W →ᵇ ℂ) (hn : ‖e‖ ≤ 1 / 2) (hfix : ∀ ω, e ω = TopD R W hW a1 a2 a3 e ω) :
    ∀ ω : W, ω.1.im = c → (e ω).im = 0 := by
  obtain ⟨e0, hn0, hf0, huniq, s, hs0, hsb, hs, hlim⟩ := diag_fixed R W hW a1 a2 a3 h1 h2 h3 hb1 hb2 hb3
  have he : e = e0 := huniq e hn hfix
  subst he
  have hreal : ∀ k, ∀ ω : W, ω.1.im = c → (s k ω).im = 0 := by
    intro k
    induction k with
    | zero => intro ω _; rw [hs0]; simp
    | succ k ih =>
      intro ω hω
      rw [hs k ω]
      have hτω := hτ ω.1 ω.2 hω
      have hline : ∀ t : ℝ, 0 ≤ t → (pathW R W hW ω t).1.im = c := by
        intro t ht
        show (pathPt R ω.1 t).im = c
        rw [pathPt_zero R ω.1 hτω t ht]
        simp [hω]
      have hconj : (starRingEnd ℂ) (TopD R W hW a1 a2 a3 (s k) ω) = TopD R W hW a1 a2 a3 (s k) ω := by
        unfold TopD Tint
        rw [map_neg, ← integral_conj (𝕜 := ℂ) (μ := volume.restrict (Ioi (0 : ℝ)))]
        congr 1
        refine setIntegral_congr_fun (measurableSet_Ioi (a := (0 : ℝ))) (fun t ht => ?_)
        have ht0 : 0 ≤ t := le_of_lt ht
        have hg : gph (tauR R ω.1) t = 1 := by
          unfold gph
          rw [hτω]; simp only [not_le.2 (show (0 : ℝ) < t from ht), ↓reduceIte]
          simp
        have hpm := (pathW R W hW ω t).2
        have e1 : (starRingEnd ℂ) (a1 (pathPt R ω.1 t)) = a1 (pathPt R ω.1 t) :=
          Complex.conj_eq_iff_im.2 (hr1 _ hpm (hline t ht0))
        have e2 : (starRingEnd ℂ) (a2 (pathPt R ω.1 t)) = a2 (pathPt R ω.1 t) :=
          Complex.conj_eq_iff_im.2 (hr2 _ hpm (hline t ht0))
        have e3 : (starRingEnd ℂ) (a3 (pathPt R ω.1 t)) = a3 (pathPt R ω.1 t) :=
          Complex.conj_eq_iff_im.2 (hr3 _ hpm (hline t ht0))
        have e4 : (starRingEnd ℂ) (s k (pathW R W hW ω t)) = s k (pathW R W hW ω t) :=
          Complex.conj_eq_iff_im.2 (ih _ (hline t ht0))
        simp only [map_mul, bfun_conj, e1, e2, e3, e4, hg, map_one, Complex.conj_ofReal]
      exact Complex.conj_eq_iff_im.1 hconj
  intro ω hω
  have hu : TendstoUniformly (fun k => ⇑(s k)) ⇑e atTop :=
    BoundedContinuousFunction.tendsto_iff_tendstoUniformly.1 hlim
  have hpt : Tendsto (fun k => (s k ω).im) atTop (𝓝 (e ω).im) :=
    (Complex.continuous_im.tendsto _).comp (hu.tendsto_at ω)
  exact tendsto_nhds_unique hpt (tendsto_const_nhds.congr (fun k => (hreal k ω hω).symm))

end DSS.Strip
