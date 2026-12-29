import DSS.ModeShiftSmooth
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus

/-!
# First-order linear equations in τ on smooth functions (#1329 item 1 of the second piece)

`smoothD` is ∂_τ on the smooth functions ℝ → ℂ (`DSS/ModeShiftSmooth.lean`). Here: every smooth function has a smooth
antiderivative, `exp ∘ g` is smooth with derivative `g′ exp ∘ g`, and the variation of constants formula solves
`y′ = c y + r` for smooth `c`, `r`. These are the pieces of `ODE0` for smooth coefficients.
-/

namespace DSS.ModeShift.Series

noncomputable section

open Derivation
open scoped ContDiff

set_option linter.unusedSimpArgs false
set_option linter.unusedSectionVars false

theorem smoothD_apply (f : smoothFns) (τ : ℝ) : (smoothD f).1 τ = deriv f.1 τ := rfl

/-- Every smooth function has a smooth antiderivative. -/
theorem antideriv (g : smoothFns) : ∃ x : smoothFns, smoothD x = g := by
  have hc : Continuous g.1 := (sm g).continuous
  have hd : ∀ τ, HasDerivAt (fun u : ℝ => ∫ v in (0 : ℝ)..u, g.1 v) (g.1 τ) τ := fun τ =>
    (hc.integral_hasStrictDerivAt 0 τ).hasDerivAt
  have hsm : ContDiff ℝ ∞ fun u : ℝ => ∫ v in (0 : ℝ)..u, g.1 v := by
    rw [contDiff_infty_iff_deriv]
    refine ⟨fun τ => (hd τ).differentiableAt, ?_⟩
    have : deriv (fun u : ℝ => ∫ v in (0 : ℝ)..u, g.1 v) = g.1 := funext fun τ => (hd τ).deriv
    rw [this]; exact sm g
  exact ⟨⟨_, hsm⟩, Subtype.ext (funext fun τ => (hd τ).deriv)⟩

/-- exp ∘ g, smooth. -/
def sexp (g : smoothFns) : smoothFns :=
  ⟨fun τ => Complex.exp (g.1 τ), show ContDiff ℝ ∞ fun τ : ℝ => Complex.exp (g.1 τ) from
    Complex.contDiff_exp.comp (sm g)⟩

theorem smoothD_sexp (g : smoothFns) : smoothD (sexp g) = smoothD g * sexp g :=
  Subtype.ext (funext fun τ => by
    show deriv (fun τ => Complex.exp (g.1 τ)) τ = deriv g.1 τ * Complex.exp (g.1 τ)
    rw [((sm_dat g τ).hasDerivAt.cexp).deriv]; ring)

theorem sexp_mul_neg (g : smoothFns) : sexp g * sexp (-g) = 1 :=
  Subtype.ext (funext fun τ => by
    show Complex.exp (g.1 τ) * Complex.exp (-g.1 τ) = 1
    rw [← Complex.exp_add]; simp)

/-- **Variation of constants**: y′ = c y + r has a smooth solution for smooth c and r. -/
theorem ode1 (c r : smoothFns) : ∃ y : smoothFns, smoothD y = c * y + r := by
  obtain ⟨C, hC⟩ := antideriv c
  obtain ⟨z, hz⟩ := antideriv (sexp (-C) * r)
  refine ⟨sexp C * z, ?_⟩
  have h1 : smoothD (sexp (-C)) = -c * sexp (-C) := by
    rw [smoothD_sexp, map_neg, hC]
  rw [Derivation.leibniz, smoothD_sexp, hC, hz]
  simp only [smul_eq_mul]
  linear_combination (r) * sexp_mul_neg C

theorem sexp_neg_mul (g : smoothFns) : sexp (-g) * sexp g = 1 := by rw [mul_comm]; exact sexp_mul_neg g

theorem const_of_smoothD (z : smoothFns) (h : smoothD z = 0) : ∃ A : ℂ, z = algebraMap ℂ smoothFns A :=
  ⟨z.1 0, Subtype.ext (funext fun τ =>
    is_const_of_deriv_eq_zero (fun x => sm_dat z x) (fun x => congrFun (congrArg Subtype.val h) x) τ 0)⟩

/-- **The homogeneous equation**: y′ = c y with c = ∂_τ g has the solutions A exp g and no others. -/
theorem ode_hom (g y : smoothFns) (h : smoothD y = smoothD g * y) : ∃ A : ℂ, y = A • sexp g := by
  have hz : smoothD (y * sexp (-g)) = 0 := by
    rw [Derivation.leibniz, h, smoothD_sexp, map_neg]
    simp only [smul_eq_mul]; ring
  obtain ⟨A, hA⟩ := const_of_smoothD _ hz
  refine ⟨A, ?_⟩
  have : y = (y * sexp (-g)) * sexp g := by rw [mul_assoc, sexp_neg_mul, mul_one]
  rw [this, hA, Algebra.smul_def]

end

end DSS.ModeShift.Series
