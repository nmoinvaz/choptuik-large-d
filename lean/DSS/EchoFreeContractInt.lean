import DSS.EchoFreeContract
import Mathlib.Analysis.SpecialFunctions.ImproperIntegrals

/-!
# Step 2 of Theorem A: the integral operator is a contraction of the ball |e| ≤ 1/2 (row 60; #1329 part 3)

Along the path of step 2, parametrized by t ≥ 0 with |e^(ω−s)| = e^(−t) and |ds| ≤ √2 dt, let a₁, a₂, a₃, g (= ds/dt)
be functions of t with |a_i(t)| ≤ δ = 4/128 = 1/32 (that is |a_i| ≤ 4/d with d ≥ 128 ≥ R) and |g(t)| ≤ √2. The operator is
T e = −∫₀^∞ e^(−t) b(a₁, a₂, a₃, e(t)) g(t) dt.

* `T_ball`: |e(t)| ≤ 1/2 for all t gives |T e| ≤ (17/64) √2 < 1/2: T maps the ball into itself.
* `T_lip`: |e − e′| ≤ ε pointwise gives |T e − T e′| ≤ (15/64) √2 ε, and (15/64) √2 < 1/2: a contraction.

Integrability of the integrands is a hypothesis (the paths and the a_i are analytic in the note). The existence of
the fixed point in the space of analytic functions on Ω₁ and its independence of the path are not in Lean.
-/

set_option autoImplicit false

namespace DSS.EchoFreeContract

open MeasureTheory Set

/-- The operator T of step 2 (integral over t ∈ (0, ∞)). -/
noncomputable def Tint (a1 a2 a3 g u : ℝ → ℂ) : ℂ :=
  -∫ t in Ioi (0 : ℝ), ((Real.exp (-t) : ℝ) : ℂ) * (bfun (a1 t) (a2 t) (a3 t) (u t) * g t)

theorem sqrt2_17 : 17 / 64 * Real.sqrt 2 < 1 / 2 := by
  have := sqrt2_mul_34
  nlinarith

theorem sqrt2_15 : 15 / 64 * Real.sqrt 2 < 1 / 2 := by
  have := sqrt2_mul_30
  nlinarith

theorem T_ball (a1 a2 a3 g u : ℝ → ℂ)
    (ha1 : ∀ t, 0 ≤ t → ‖a1 t‖ ≤ 1 / 32) (ha2 : ∀ t, 0 ≤ t → ‖a2 t‖ ≤ 1 / 32)
    (ha3 : ∀ t, 0 ≤ t → ‖a3 t‖ ≤ 1 / 32) (hg : ∀ t, 0 ≤ t → ‖g t‖ ≤ Real.sqrt 2)
    (hu : ∀ t, 0 ≤ t → ‖u t‖ ≤ 1 / 2) :
    ‖Tint a1 a2 a3 g u‖ ≤ 17 / 64 * Real.sqrt 2 := by
  unfold Tint
  rw [norm_neg]
  have hE : IntegrableOn (fun t : ℝ => Real.exp (-t) * (17 / 64 * Real.sqrt 2)) (Ioi 0) :=
    (integrableOn_exp_neg_Ioi 0).mul_const _
  refine (norm_integral_le_of_norm_le hE ?_).trans ?_
  · refine (ae_restrict_iff' measurableSet_Ioi).2 (Filter.Eventually.of_forall fun t ht => ?_)
    have ht0 : 0 ≤ t := le_of_lt ht
    rw [norm_mul, norm_mul, Complex.norm_real, Real.norm_of_nonneg (Real.exp_pos _).le]
    have hb := bfun_bound (1 / 32) (by norm_num) le_rfl (a1 t) (a2 t) (a3 t) (u t) (ha1 t ht0) (ha2 t ht0)
      (ha3 t ht0) (hu t ht0)
    have := mul_le_mul hb (hg t ht0) (norm_nonneg _) (by norm_num)
    have he := Real.exp_pos (-t)
    nlinarith
  · rw [integral_mul_const, integral_exp_neg_Ioi_zero]
    simp

theorem T_lip (a1 a2 a3 g u v : ℝ → ℂ) (ε : ℝ) (hε : 0 ≤ ε)
    (ha1 : ∀ t, 0 ≤ t → ‖a1 t‖ ≤ 1 / 32) (ha2 : ∀ t, 0 ≤ t → ‖a2 t‖ ≤ 1 / 32)
    (ha3 : ∀ t, 0 ≤ t → ‖a3 t‖ ≤ 1 / 32) (hg : ∀ t, 0 ≤ t → ‖g t‖ ≤ Real.sqrt 2)
    (hu : ∀ t, 0 ≤ t → ‖u t‖ ≤ 1 / 2) (hv : ∀ t, 0 ≤ t → ‖v t‖ ≤ 1 / 2)
    (huv : ∀ t, 0 ≤ t → ‖u t - v t‖ ≤ ε)
    (hIu : IntegrableOn (fun t : ℝ => ((Real.exp (-t) : ℝ) : ℂ) *
      (bfun (a1 t) (a2 t) (a3 t) (u t) * g t)) (Ioi 0))
    (hIv : IntegrableOn (fun t : ℝ => ((Real.exp (-t) : ℝ) : ℂ) *
      (bfun (a1 t) (a2 t) (a3 t) (v t) * g t)) (Ioi 0)) :
    ‖Tint a1 a2 a3 g u - Tint a1 a2 a3 g v‖ ≤ 15 / 64 * Real.sqrt 2 * ε := by
  unfold Tint
  have e : -(∫ t in Ioi (0 : ℝ), ((Real.exp (-t) : ℝ) : ℂ) * (bfun (a1 t) (a2 t) (a3 t) (u t) * g t)) -
      -(∫ t in Ioi (0 : ℝ), ((Real.exp (-t) : ℝ) : ℂ) * (bfun (a1 t) (a2 t) (a3 t) (v t) * g t)) =
      ∫ t in Ioi (0 : ℝ), (((Real.exp (-t) : ℝ) : ℂ) * (bfun (a1 t) (a2 t) (a3 t) (v t) * g t) -
        ((Real.exp (-t) : ℝ) : ℂ) * (bfun (a1 t) (a2 t) (a3 t) (u t) * g t)) := by
    rw [integral_sub hIv hIu]; ring
  rw [e]
  have hE : IntegrableOn (fun t : ℝ => Real.exp (-t) * (15 / 64 * Real.sqrt 2 * ε)) (Ioi 0) :=
    (integrableOn_exp_neg_Ioi 0).mul_const _
  refine (norm_integral_le_of_norm_le hE ?_).trans ?_
  · refine (ae_restrict_iff' measurableSet_Ioi).2 (Filter.Eventually.of_forall fun t ht => ?_)
    have ht0 : 0 ≤ t := le_of_lt ht
    have hl := bfun_lip (1 / 32) (by norm_num) le_rfl (a1 t) (a2 t) (a3 t) (v t) (u t) (ha1 t ht0)
      (ha2 t ht0) (ha3 t ht0) (hv t ht0) (hu t ht0)
    have hvu : ‖v t - u t‖ ≤ ε := by rw [norm_sub_rev]; exact huv t ht0
    have e2 : ((Real.exp (-t) : ℝ) : ℂ) * (bfun (a1 t) (a2 t) (a3 t) (v t) * g t) -
        ((Real.exp (-t) : ℝ) : ℂ) * (bfun (a1 t) (a2 t) (a3 t) (u t) * g t) =
        ((Real.exp (-t) : ℝ) : ℂ) * ((bfun (a1 t) (a2 t) (a3 t) (v t) - bfun (a1 t) (a2 t) (a3 t) (u t)) * g t) := by
      ring
    rw [e2, norm_mul, norm_mul, Complex.norm_real, Real.norm_of_nonneg (Real.exp_pos _).le]
    have h1 : ‖bfun (a1 t) (a2 t) (a3 t) (v t) - bfun (a1 t) (a2 t) (a3 t) (u t)‖ ≤ 15 / 64 * ε := by
      calc _ ≤ 15 / 2 * (1 / 32) * ‖v t - u t‖ := hl
        _ ≤ 15 / 64 * ε := by nlinarith
    have h2 := mul_le_mul h1 (hg t ht0) (norm_nonneg _) (by positivity)
    have he := Real.exp_pos (-t)
    nlinarith
  · rw [integral_mul_const, integral_exp_neg_Ioi_zero]
    simp

end DSS.EchoFreeContract
