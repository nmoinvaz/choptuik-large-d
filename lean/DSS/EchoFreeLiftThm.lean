import DSS.EchoFreeLiftCone
import DSS.EchoFreePole

/-!
# Theorem 1 of notes/NEW_MATH.md in x (proof/FORMAL.md row 99; #1329)

`ConeSolution n N`: there are fields b, c, p, m on (0, x_c + d) that equal the center's series on (0, x₁], solve E1–E4
(`DSS.CssConstraint.Eqs`) and the constraint M = 0 (`Mc`) at every point, are C^∞ on all of (0, x_c + d), the cone c = x at x_c
included, with c > x before x_c and c < x after.

* `coneSolution_of_Cc_zero`: for n > 1, N > n/2, N > 1 not whole and `Cc n N = 0`, `ConeSolution n N` (row 98).
* `theorem1_in_x`: for 1 < n < 4, k₀ > 1, k₀ > 2/(4 − n) there are N_j in (k₀ + j, k₀ + j + 1), strictly increasing and unbounded,
  with `ConeSolution n (N j)` for every j (with `echoFree_zeros_center`: the plane curve has a zero C(N) = 0 in every
  (k, k + 1)).

What is still not in Lean: that E1–E4 and M = 0 are the Einstein–scalar equations for the ansatz (the note's transcription),
and, for the "analytic" of the theorem, the step from C^∞ to analytic at every point (the fields are C^∞; the curve ψ₀ is a
convergent power series).
-/

namespace DSS.EchoFreeLiftThm

open Set Filter Topology DSS.CssConstraint DSS.EchoFreeLiftGlue DSS.EchoFreeUnif DSS.EchoFreeCenter DSS.CentreSeries
open scoped ContDiff

noncomputable section

/-- The fields b, c, p, m of x of Theorem 1: the center's series near 0, a C^∞ solution of E1–E4 and M = 0 on (0, x_c + d). -/
def ConeSolution (n N : ℝ) : Prop :=
  ∃ a x₁ xc d : ℝ, ∃ b c p m : ℝ → ℝ, 0 < a ∧ 2 * a ^ 2 = 1 - n / (2 * N) ∧ 0 < x₁ ∧ x₁ < xc ∧ 0 < d ∧
    (∀ x ∈ Ioc 0 x₁, b x = ev (bS n a) x ∧ c x = ev (cS n a) x ∧ p x = ev (pS n a) x ∧ m x = ev (mS n a) x) ∧
    Solves n b c p m (Ioo 0 (xc + d)) ∧
    ContDiffOn ℝ ∞ b (Ioo 0 (xc + d)) ∧ ContDiffOn ℝ ∞ c (Ioo 0 (xc + d)) ∧ ContDiffOn ℝ ∞ p (Ioo 0 (xc + d)) ∧
    ContDiffOn ℝ ∞ m (Ioo 0 (xc + d)) ∧
    c xc = xc ∧ (∀ x ∈ Ioo 0 xc, x < c x) ∧ (∀ x ∈ Ioo xc (xc + d), c x < x)

theorem coneSolution_of_Cc_zero {n N : ℝ} (hn : 1 < n) (hN : n / 2 < N) (hN1 : 1 < N) (hint : ∀ k : ℕ, N ≠ k)
    (hC : Cc n N = 0) : ConeSolution n N :=
  DSS.EchoFreeLiftCone.solution_smooth_at_cone hn hN hN1 hint hC

/-- **Theorem 1 in x.** For 1 < n < 4, k₀ > 1, k₀ > 2/(4 − n): N_j in (k₀ + j, k₀ + j + 1), strictly increasing, unbounded, each with
a C^∞ solution of E1–E4 and M = 0 on (0, x_c + d), the center's series near 0, the cone included. -/
theorem theorem1_in_x {n : ℝ} {k₀ : ℕ} (h1 : 1 < n) (h4 : n < 4) (hk1 : 1 < k₀) (hk : 2 / (4 - n) < k₀) :
    ∃ N : ℕ → ℝ, StrictMono N ∧ Tendsto N atTop atTop ∧
      ∀ j : ℕ, ((k₀ + j : ℕ) : ℝ) < N j ∧ N j < ((k₀ + j : ℕ) : ℝ) + 1 ∧ ConeSolution n (N j) := by
  obtain ⟨N, hmono, htop, hN⟩ := echoFree_zeros_center h1 h4 hk1 hk
  refine ⟨N, hmono, htop, fun j => ?_⟩
  obtain ⟨hC, hlo, hhi⟩ := hN j
  have hk2 : (2 : ℝ) ≤ k₀ := by exact_mod_cast hk1
  have hcast : ((k₀ + j : ℕ) : ℝ) = (k₀ : ℝ) + j := by push_cast; ring
  have hj0 : (0 : ℝ) ≤ j := Nat.cast_nonneg j
  have hNj : 2 < N j := by rw [hcast] at hlo; linarith
  have hint : ∀ k : ℕ, N j ≠ k := by
    intro k hk'
    rcases le_or_gt (k₀ + j) k with h | h
    · have : ((k₀ + j : ℕ) : ℝ) + 1 ≤ k + 1 := by exact_mod_cast Nat.add_le_add_right h 1
      have hkk : ((k₀ + j : ℕ) : ℝ) ≤ k := by exact_mod_cast h
      rcases lt_or_eq_of_le hkk with h' | h'
      · have : ((k₀ + j : ℕ) : ℝ) + 1 ≤ k := by exact_mod_cast h'
        linarith
      · linarith
    · have : (k : ℝ) + 1 ≤ ((k₀ + j : ℕ) : ℝ) := by exact_mod_cast h
      linarith
  exact ⟨hlo, hhi, coneSolution_of_Cc_zero h1 (by linarith) (by linarith) hint hC⟩

end

end DSS.EchoFreeLiftThm
