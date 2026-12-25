import Mathlib.Analysis.Complex.HasPrimitives
import Mathlib.Analysis.Complex.RemovableSingularity
import Mathlib.Analysis.Calculus.DSlope
import Mathlib.Analysis.SpecialFunctions.Complex.Analytic

/-!
# An analytic square root on the unit disc, and a second order Taylor form (#1329, leankoebe)

Two helpers for the quarter theorem (`DSS/Koebe.lean`). Mathlib's `Complex.exists_continuousOn_pow_eq` gives a
continuous root on a simply connected set; here an analytic one with its derivative at 0, from a primitive of
`Ψ'/Ψ` on the disc (`DifferentiableOn.isExactOn_ball`).

* `exists_sqrt`: `Ψ` holomorphic and without zeros on the unit disc, `Ψ 0 = 1`: there is `s` holomorphic on the disc
  with `s 0 = 1`, `s² = Ψ`, `s'(0) = Ψ'(0)/2`.
* `taylor2`: `f v = f 0 + f'(0) v + v² κ v` with `κ` holomorphic on the disc.
-/

namespace DSS.Koebe

open Complex Set Metric

theorem exists_sqrt {Ψ : ℂ → ℂ} (hΨ : DifferentiableOn ℂ Ψ (ball 0 1))
    (hne : ∀ v ∈ ball (0 : ℂ) 1, Ψ v ≠ 0) (h0 : Ψ 0 = 1) :
    ∃ s : ℂ → ℂ, DifferentiableOn ℂ s (ball 0 1) ∧ s 0 = 1 ∧ (∀ v ∈ ball (0 : ℂ) 1, s v ^ 2 = Ψ v) ∧
      deriv s 0 = deriv Ψ 0 / 2 := by
  have hq : DifferentiableOn ℂ (fun v => deriv Ψ v / Ψ v) (ball 0 1) :=
    (hΨ.deriv isOpen_ball).div hΨ hne
  obtain ⟨g, hg⟩ := hq.isExactOn_ball
  have hgd : DifferentiableOn ℂ g (ball 0 1) :=
    fun v hv => (hg v hv).differentiableAt.differentiableWithinAt
  have hh : DifferentiableOn ℂ (fun v => Ψ v * Complex.exp (-(g v))) (ball 0 1) :=
    hΨ.mul hgd.neg.cexp
  have hder : (ball (0 : ℂ) 1).EqOn (deriv (fun v => Ψ v * Complex.exp (-(g v)))) 0 := by
    intro v hv
    have hΨv : DifferentiableAt ℂ Ψ v := hΨ.differentiableAt (isOpen_ball.mem_nhds hv)
    have := hΨv.hasDerivAt.mul (HasDerivAt.cexp (hg v hv).neg)
    have hv0 := hne v hv
    have h2 : HasDerivAt (fun v => Ψ v * Complex.exp (-(g v))) 0 v := by
      convert this using 1
      simp only [Pi.neg_apply]
      field_simp
      ring
    simpa using h2.deriv
  have hconst : ∀ v ∈ ball (0 : ℂ) 1, Ψ v = Complex.exp (g v - g 0) := by
    intro v hv
    have := isOpen_ball.is_const_of_deriv_eq_zero (convex_ball (0 : ℂ) 1).isPreconnected hh hder hv
      (mem_ball_self one_pos)
    simp only [h0, one_mul] at this
    have h2 : Ψ v = Complex.exp (-(g 0)) * Complex.exp (g v) := by
      have := congrArg (fun x => x * Complex.exp (g v)) this
      simp only [mul_assoc, ← Complex.exp_add, neg_add_cancel, Complex.exp_zero, mul_one] at this
      rw [this, Complex.exp_add]
    rw [h2, ← Complex.exp_add]; ring_nf
  refine ⟨fun v => Complex.exp ((g v - g 0) / 2), ?_, by simp, ?_, ?_⟩
  · exact ((hgd.sub_const _).div_const 2).cexp
  · intro v hv
    rw [hconst v hv, ← Complex.exp_nat_mul]; ring_nf
  · have hd := ((hg 0 (mem_ball_self one_pos)).sub_const (g 0)).div_const 2 |>.cexp
    rw [hd.deriv]
    simp [h0]

theorem taylor2 {f : ℂ → ℂ} (hf : DifferentiableOn ℂ f (ball 0 1)) :
    ∃ κ : ℂ → ℂ, DifferentiableOn ℂ κ (ball 0 1) ∧
      ∀ v ∈ ball (0 : ℂ) 1, f v = f 0 + deriv f 0 * v + v ^ 2 * κ v := by
  have h0 : ball (0 : ℂ) 1 ∈ nhds (0 : ℂ) := isOpen_ball.mem_nhds (mem_ball_self one_pos)
  have hq : DifferentiableOn ℂ (dslope f 0) (ball 0 1) := (differentiableOn_dslope h0).2 hf
  have hk : DifferentiableOn ℂ (dslope (dslope f 0) 0) (ball 0 1) := (differentiableOn_dslope h0).2 hq
  refine ⟨dslope (dslope f 0) 0, hk, fun v _ => ?_⟩
  have e1 := sub_smul_dslope f 0 v
  have e2 := sub_smul_dslope (dslope f 0) 0 v
  rw [dslope_same] at e2
  simp only [smul_eq_mul, sub_zero] at e1 e2
  have : f v = f 0 + v * dslope f 0 v := by linear_combination -e1
  rw [this]
  have h3 : dslope f 0 v = deriv f 0 + v * dslope (dslope f 0) 0 v := by linear_combination -e2
  rw [h3]; ring

end DSS.Koebe
