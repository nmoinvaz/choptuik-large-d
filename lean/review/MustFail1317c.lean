import DSS

/-!
#1317: 3 mutated statements under the proof scripts of the true ones in `DSS/RobertsXi.lean` (the definitional
half of row 26(b): ξ = t∂_t + r∂_r kills every function of t/r). This file must NOT compile. From `lean/`:

    lake env lean review/MustFail1317c.lean     -- exit 1, with 3 errors

It shows that those proof scripts do not close a false goal. Each mutation changes only the statement, as the
`wrong_*` name says: `wrong_x` in namespace N breaks `N.x` (`Pt.wrong_add` breaks `Pt.add`). Made by copying each
true theorem and changing one thing in its statement (a sign, a dropped term, an order shifted by one, a hypothesis
or a constant changed). The list of changes is the one in the `wrong_*` statements themselves.
-/

set_option autoImplicit false

namespace DSS.RobertsXi

theorem wrong_xi_ratio (h : ℝ → ℝ) (t r : ℝ) (hr : r ≠ 0) (hh : DifferentiableAt ℝ h (t / r)) :
    t * deriv (fun t' => h (t' / r)) t - r * deriv (fun r' => h (t / r')) r = 0 := by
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

theorem wrong_xi_eq_zero_of_ratio (φ : ℝ → ℝ → ℝ) (g : ℝ → ℝ) (hφ : ∀ t r, r ≠ 0 → φ t r = g (t / r)) (t r : ℝ)
    (hr : r ≠ 0) (hg : DifferentiableAt ℝ g (t / r)) :
    t * deriv (fun t' => φ t' r) t - r * deriv (fun r' => φ t r') r = 0 := by
  have e1 : (fun t' => φ t' r) = fun t' => g (t' / r) := funext fun t' => hφ t' r hr
  have e2 : (fun r' => φ t r') =ᶠ[nhds r] fun r' => g (t / r') := by
    filter_upwards [isOpen_ne.mem_nhds hr] with r' hr' using hφ t r' hr'
  rw [e1, e2.deriv_eq]
  exact xi_ratio g t r hr hg

theorem wrong_not_ratio_of_xi_ne (φ : ℝ → ℝ → ℝ) (t r : ℝ) (hr : r ≠ 0)
    (hne : t * deriv (fun t' => φ t' r) t + r * deriv (fun r' => φ t r') r ≠ 1) :
    ¬ ∃ g : ℝ → ℝ, (∀ t r, r ≠ 0 → φ t r = g (t / r)) ∧ DifferentiableAt ℝ g (t / r) :=
  fun ⟨g, hφ, hg⟩ => hne (xi_eq_zero_of_ratio φ g hφ t r hr hg)

end DSS.RobertsXi
