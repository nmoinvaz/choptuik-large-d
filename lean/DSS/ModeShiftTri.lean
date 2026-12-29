import Mathlib.RingTheory.PowerSeries.Basic
import Mathlib.LinearAlgebra.Span.Defs
import Mathlib.Tactic.LinearCombination

/-!
# Triangular linear maps on formal series (#1329, piece 5)

A K-linear map Φ on `R⟦X⟧` that acts on the lowest nonzero coefficient n of its argument as a map `Δ n` of the
coefficient ring, and keeps coefficient submodules `U` into `W`, is a bijection of the series with coefficients in
`U` onto those with coefficients in `W` as soon as every `Δ n` is a bijection of `U` onto `W`. The inverse is the
recursion u_n = (Δ n)⁻¹(p_n − (Φ of the earlier part of u)_n). Nothing here is about convergence.
-/

-- `if h : j < n` carries h only for the termination proof of `sol`
set_option linter.unusedVariables false

namespace DSS.ModeShift.Tri

noncomputable section

open PowerSeries

variable {K R : Type*} [Field K] [CommRing R] [Algebra K R]

section Sol

variable (Φ : R⟦X⟧ →ₗ[K] R⟦X⟧) (Δ : ℕ → R →ₗ[K] R) (U W : Submodule K R)
  (hsurj : ∀ n y, y ∈ W → ∃ x ∈ U, Δ n x = y) (p : R⟦X⟧)

open Classical in
/-- The coefficients of the solution. -/
def sol : ℕ → R
  | n =>
    if hm : coeff n p - coeff n (Φ (PowerSeries.mk fun j => if h : j < n then sol j else 0)) ∈ W then
      Classical.choose (hsurj n _ hm)
    else 0
termination_by n => n
decreasing_by exact h

open Classical in
theorem sol_eq (n : ℕ) :
    sol Φ Δ U W hsurj p n =
      if hm : coeff n p - coeff n (Φ (PowerSeries.mk fun j => if h : j < n then sol Φ Δ U W hsurj p j else 0)) ∈ W then
        Classical.choose (hsurj n _ hm)
      else 0 := by
  rw [sol]

end Sol

variable {Φ : R⟦X⟧ →ₗ[K] R⟦X⟧} {Δ : ℕ → R →ₗ[K] R} {U W : Submodule K R}

/-- **Triangular solve, uniqueness.** A series with coefficients in `U` is determined by its image. -/
theorem tri_unique
    (hΦ : ∀ n u, (∀ j < n, coeff j u = 0) → coeff n (Φ u) = Δ n (coeff n u))
    (hinj : ∀ n x, x ∈ U → Δ n x = 0 → x = 0) {u u' : R⟦X⟧} (hu : ∀ n, coeff n u ∈ U)
    (hu' : ∀ n, coeff n u' ∈ U) (h : Φ u = Φ u') : u = u' := by
  have hv : ∀ n, coeff n (u - u') = 0 := by
    intro n
    induction n using Nat.strong_induction_on with
    | _ n ih =>
      have h1 : coeff n (Φ (u - u')) = Δ n (coeff n (u - u')) := hΦ n _ ih
      rw [map_sub, h, sub_self, map_zero] at h1
      exact hinj n _ (by rw [map_sub]; exact U.sub_mem (hu n) (hu' n)) h1.symm
  ext n
  exact sub_eq_zero.1 (by simpa using hv n)

/-- **Triangular solve, order.** A solution with coefficients in `U` vanishes below n if the image does. -/
theorem tri_order
    (hΦ : ∀ n u, (∀ j < n, coeff j u = 0) → coeff n (Φ u) = Δ n (coeff n u))
    (hinj : ∀ n x, x ∈ U → Δ n x = 0 → x = 0) {u : R⟦X⟧} (hu : ∀ n, coeff n u ∈ U) {m : ℕ}
    (h : ∀ j < m, coeff j (Φ u) = 0) : ∀ j < m, coeff j u = 0 := by
  intro j
  induction j using Nat.strong_induction_on with
  | _ j ih =>
    intro hj
    have h1 := hΦ j u fun i hi => ih i hi (hi.trans hj)
    rw [h j hj] at h1
    exact hinj j _ (hu j) h1.symm

/-- **Triangular solve, existence.** -/
theorem tri_exists
    (hΦ : ∀ n u, (∀ j < n, coeff j u = 0) → coeff n (Φ u) = Δ n (coeff n u))
    (hmap : ∀ u, (∀ n, coeff n u ∈ U) → ∀ n, coeff n (Φ u) ∈ W)
    (hsurj : ∀ n y, y ∈ W → ∃ x ∈ U, Δ n x = y) {p : R⟦X⟧} (hp : ∀ n, coeff n p ∈ W) :
    ∃ u : R⟦X⟧, (∀ n, coeff n u ∈ U) ∧ Φ u = p := by
  set s := sol Φ Δ U W hsurj p with hs
  have hU : ∀ n, s n ∈ U := by
    intro n
    rw [hs, sol_eq]
    split_ifs with hm
    · exact (Classical.choose_spec (hsurj n _ hm)).1
    · exact U.zero_mem
  have htr : ∀ n, ∀ k, coeff k (PowerSeries.mk fun j => if h : j < n then s j else 0) ∈ U := by
    intro n k
    rw [coeff_mk]
    split_ifs
    · exact hU k
    · exact U.zero_mem
  have hm : ∀ n, coeff n p - coeff n (Φ (PowerSeries.mk fun j => if h : j < n then s j else 0)) ∈ W :=
    fun n => W.sub_mem (hp n) (hmap _ (htr n) n)
  have hsn : ∀ n, Δ n (s n) = coeff n p - coeff n (Φ (PowerSeries.mk fun j => if h : j < n then s j else 0)) := by
    intro n
    have e : s n = _ := sol_eq Φ Δ U W hsurj p n
    rw [e]
    split_ifs with hm'
    · exact (Classical.choose_spec (hsurj n _ hm')).2
    · exact absurd (hm n) hm'
  refine ⟨PowerSeries.mk s, fun n => by rw [coeff_mk]; exact hU n, ?_⟩
  ext n
  set t : R⟦X⟧ := PowerSeries.mk fun j => if h : j < n then s j else 0 with ht
  have hd : ∀ j < n, coeff j (PowerSeries.mk s - t) = 0 := by
    intro j hj
    simp [ht, coeff_mk, hj]
  have h1 := hΦ n _ hd
  have hc : coeff n (PowerSeries.mk s - t) = s n := by simp [ht, coeff_mk]
  rw [map_sub, map_sub, hc, hsn n] at h1
  linear_combination h1

end

end DSS.ModeShift.Tri
