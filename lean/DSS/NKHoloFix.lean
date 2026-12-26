import Mathlib.Analysis.Complex.LocallyUniformLimit
import Mathlib.Analysis.Calculus.FDeriv.Analytic
import Mathlib.Analysis.Normed.Ring.Units
import Mathlib.Analysis.Analytic.Constructions

/-!
# Fixed points that depend holomorphically on `e` (proof/A_all.md §7; proof/FORMAL.md row 78; #1329)

`holo_fixedPoint`: a family `T e : V → V` of `q`-contractions of one closed ball into itself, `q < 1` the same for every
`e` of an open set `U ⊆ ℂ`, such that `e ↦ T e (g e)` is holomorphic for every holomorphic `g` with values in the ball: the
fixed point `f e` in the ball is holomorphic on `U`. (The iterates `T e ^[n] E₁` are holomorphic and converge uniformly on `U`
at the rate `q^n`; a locally uniform limit of holomorphic functions is holomorphic.)

`holo_inverse_apply`: `e ↦ (1 − A e)⁻¹ (b e)` is holomorphic when `A`, `b` are and `‖A e‖ < 1`.
-/

namespace DSS.NKHoloFix

open Metric Set Filter Topology

set_option linter.unusedSectionVars false

variable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [CompleteSpace V]

theorem iterate_dist_le {T : V → V} {E₁ : V} {ε q : ℝ} (hq0 : 0 ≤ q)
    (hmap : MapsTo T (closedBall E₁ ε) (closedBall E₁ ε)) (hlip : LipschitzOnWith q.toNNReal T (closedBall E₁ ε))
    {x y : V} (hx : x ∈ closedBall E₁ ε) (hy : y ∈ closedBall E₁ ε) (n : ℕ) :
    x ∈ closedBall E₁ ε → dist (T^[n] x) (T^[n] y) ≤ q ^ n * dist x y ∧ T^[n] x ∈ closedBall E₁ ε ∧
      T^[n] y ∈ closedBall E₁ ε := by
  intro _
  induction n with
  | zero => simp [hx, hy]
  | succ n ih =>
    obtain ⟨h1, h2, h3⟩ := ih
    rw [Function.iterate_succ_apply', Function.iterate_succ_apply']
    refine ⟨?_, hmap h2, hmap h3⟩
    have := hlip.dist_le_mul _ h2 _ h3
    rw [Real.coe_toNNReal q hq0] at this
    calc dist (T (T^[n] x)) (T (T^[n] y)) ≤ q * dist (T^[n] x) (T^[n] y) := this
      _ ≤ q * (q ^ n * dist x y) := mul_le_mul_of_nonneg_left h1 hq0
      _ = q ^ (n + 1) * dist x y := by ring

theorem holo_fixedPoint {U : Set ℂ} (hU : IsOpen U) {T : ℂ → V → V} {E₁ : V} {ε q : ℝ} (hε : 0 < ε) (hq0 : 0 ≤ q)
    (hq : q < 1) (hmap : ∀ e ∈ U, MapsTo (T e) (closedBall E₁ ε) (closedBall E₁ ε))
    (hlip : ∀ e ∈ U, LipschitzOnWith q.toNNReal (T e) (closedBall E₁ ε))
    (hdiff : ∀ g : ℂ → V, DifferentiableOn ℂ g U → (∀ e ∈ U, g e ∈ closedBall E₁ ε) →
      DifferentiableOn ℂ (fun e => T e (g e)) U)
    (f : ℂ → V) (hf : ∀ e ∈ U, f e ∈ closedBall E₁ ε ∧ f e = T e (f e)) : DifferentiableOn ℂ f U := by
  set g : ℕ → ℂ → V := fun n e => (T e)^[n] E₁ with hg
  have hgm : ∀ n, ∀ e ∈ U, g n e ∈ closedBall E₁ ε := fun n e he => by
    have := iterate_dist_le hq0 (hmap e he) (hlip e he) (mem_closedBall_self hε.le) (mem_closedBall_self hε.le) n
      (mem_closedBall_self hε.le)
    exact this.2.1
  have hgd : ∀ n, DifferentiableOn ℂ (g n) U := by
    intro n
    induction n with
    | zero => exact differentiableOn_const _
    | succ n ih =>
      have := hdiff (g n) ih (hgm n)
      refine this.congr fun e he => ?_
      simp only [hg, Function.iterate_succ_apply']
  have hconv : TendstoUniformlyOn g f atTop U := by
    rw [Metric.tendstoUniformlyOn_iff]
    intro δ hδ
    have hqn : Tendsto (fun n : ℕ => q ^ n * ε) atTop (𝓝 0) := by
      simpa using (tendsto_pow_atTop_nhds_zero_of_lt_one hq0 hq).mul_const ε
    filter_upwards [hqn.eventually (gt_mem_nhds hδ)] with n hn e he
    obtain ⟨hfm, hfix⟩ := hf e he
    have hfn : (T e)^[n] (f e) = f e := Function.iterate_fixed hfix.symm n
    have := (iterate_dist_le hq0 (hmap e he) (hlip e he) (mem_closedBall_self hε.le) hfm n (mem_closedBall_self hε.le)).1
    rw [hfn] at this
    have hd : dist E₁ (f e) ≤ ε := by rw [dist_comm]; exact mem_closedBall.1 hfm
    rw [dist_comm]
    exact lt_of_le_of_lt (this.trans (mul_le_mul_of_nonneg_left hd (by positivity))) hn
  exact (hconv.tendstoLocallyUniformlyOn).differentiableOn (Eventually.of_forall hgd) hU

theorem holo_inverse_apply {U : Set ℂ} (hU : IsOpen U) {A : ℂ → V →L[ℂ] V} {b : ℂ → V} (hA : DifferentiableOn ℂ A U)
    (hb : DifferentiableOn ℂ b U) (hn : ∀ e ∈ U, ‖A e‖ < 1) :
    DifferentiableOn ℂ (fun e => (Ring.inverse (1 - A e)) (b e)) U := by
  intro e he
  have h1 : DifferentiableAt ℂ A e := hA.differentiableAt (hU.mem_nhds he)
  have h2 : DifferentiableAt ℂ b e := hb.differentiableAt (hU.mem_nhds he)
  have hu : IsUnit (1 - A e) := (Units.oneSub (A e) (hn e he)).isUnit
  have h3 : DifferentiableAt ℂ (fun e => Ring.inverse (1 - A e)) e :=
    DifferentiableAt.comp (g := Ring.inverse) (f := fun e => 1 - A e) e (differentiableAt_inverse (𝕜 := ℂ) hu)
      ((differentiableAt_const (1 : V →L[ℂ] V)).sub h1)
  exact (h3.clm_apply h2).differentiableWithinAt

end DSS.NKHoloFix
