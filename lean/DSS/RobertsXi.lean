import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.Calculus.Deriv.Comp
import Mathlib.Tactic.FieldSimp

/-!
# The definitional half of row 26(b): ξ = t∂_t + r∂_r kills every function of t/r (notes/SUPERCRITICAL.md §4.2;
proof/FORMAL.md row 26(b); #1317)

For φ(t, r) = h(t/r) with h differentiable at t/r and r ≠ 0, `t ∂_tφ + r ∂_rφ = 0` (`xi_ratio`). The same holds
for a field φ with φ(t, r) = g(t/r) for every r ≠ 0, g differentiable at t/r (`xi_eq_zero_of_ratio`). So a field with
ξφ ≠ 0 at a point (t, r), r ≠ 0, is not of that form (`not_ratio_of_xi_ne`). That ξψ = −√n fβ ≠ 0 on the
supercritical branch is the note's computation (*checked symbolically* in `lo_check.py`), not part of this file.
-/

namespace DSS.RobertsXi

/-- t ∂_t φ + r ∂_r φ = 0 for φ(t, r) = h(t/r). -/
theorem xi_ratio (h : ℝ → ℝ) (t r : ℝ) (hr : r ≠ 0) (hh : DifferentiableAt ℝ h (t / r)) :
    t * deriv (fun t' => h (t' / r)) t + r * deriv (fun r' => h (t / r')) r = 0 := by
  have h1 : HasDerivAt (fun t' : ℝ => t' / r) (1 / r) t := (hasDerivAt_id t).div_const r
  have h2 : HasDerivAt (fun r' : ℝ => t / r') (-(t / r ^ 2)) r := by
    have := (hasDerivAt_inv hr).const_mul t
    simp only [div_eq_mul_inv]
    convert this using 1
    field_simp
  have e1 : deriv (fun t' => h (t' / r)) t = deriv h (t / r) * (1 / r) := (hh.hasDerivAt.comp t h1).deriv
  have e2 : deriv (fun r' => h (t / r')) r = deriv h (t / r) * (-(t / r ^ 2)) := (hh.hasDerivAt.comp r h2).deriv
  rw [e1, e2]
  field_simp
  ring

/-- A field that equals h(t/r) for every r ≠ 0, with h differentiable at t/r, has ξφ = 0 at (t, r). -/
theorem xi_eq_zero_of_ratio (φ : ℝ → ℝ → ℝ) (g : ℝ → ℝ) (hφ : ∀ t r, r ≠ 0 → φ t r = g (t / r)) (t r : ℝ)
    (hr : r ≠ 0) (hg : DifferentiableAt ℝ g (t / r)) :
    t * deriv (fun t' => φ t' r) t + r * deriv (fun r' => φ t r') r = 0 := by
  have e1 : (fun t' => φ t' r) = fun t' => g (t' / r) := funext fun t' => hφ t' r hr
  have e2 : (fun r' => φ t r') =ᶠ[nhds r] fun r' => g (t / r') := by
    filter_upwards [isOpen_ne.mem_nhds hr] with r' hr' using hφ t r' hr'
  rw [e1, e2.deriv_eq]
  exact xi_ratio g t r hr hg

/-- So ξφ ≠ 0 at a point rules out φ(t, r) = g(t/r) for r ≠ 0 with g differentiable there. -/
theorem not_ratio_of_xi_ne (φ : ℝ → ℝ → ℝ) (t r : ℝ) (hr : r ≠ 0)
    (hne : t * deriv (fun t' => φ t' r) t + r * deriv (fun r' => φ t r') r ≠ 0) :
    ¬ ∃ g : ℝ → ℝ, (∀ t r, r ≠ 0 → φ t r = g (t / r)) ∧ DifferentiableAt ℝ g (t / r) :=
  fun ⟨g, hφ, hg⟩ => hne (xi_eq_zero_of_ratio φ g hφ t r hr hg)

end DSS.RobertsXi
