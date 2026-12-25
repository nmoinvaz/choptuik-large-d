import DSS.EchoFreeS
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Order.Interval.Set.Infinite

/-!
# The second route's conclusion (notes/NO_ECHO_LARGE_D.md, "A second route for whole D"; row 58; #1329, part 3)

The note's chain at a whole n = D − 2: S(n) ≠ 0 gives one sign of R_k for all large k (its step 3, the band
argument at ε = 1/N > 0 close to the limit ε = 0); one sign of R_k and R_(k+1) gives a member with k < N < k + 1
(Theorem 1, step 3: the zero lemma of leanecho's file). Two links are named hypotheses here, because they are not
proved in Lean:

* `BandTransfer n R`: if a_j(n) has a late sign (`LateSign n`), then R has one sign for all large k. This is the
  note's step 3 (continuity in ε up to J, then the band for j > J at small ε), whose recursion at ε > 0 is not
  formalized here.
* `ZeroLemma R member`: if R_k R_(k+1) > 0 there is a member N with k < N < k + 1.

`infinitely_many_members`: with both, and `LateSign n` (which `lateSign_of_check` proves for n = 5, …), the set of
members is infinite.
-/

set_option autoImplicit false

namespace DSS.EchoFreeS

/-- The step 3 of the second route, as a hypothesis. -/
def BandTransfer (n : ℕ) (R : ℕ → ℝ) : Prop :=
  LateSign n → ∃ σ : ℝ, (σ = 1 ∨ σ = -1) ∧ ∃ K : ℕ, ∀ k, K ≤ k → 0 < σ * R k

/-- The zero between two whole values of N, as a hypothesis (Theorem 1, step 3). -/
def ZeroLemma (R : ℕ → ℝ) (member : ℝ → Prop) : Prop :=
  ∀ k : ℕ, 0 < R k * R (k + 1) → ∃ N : ℝ, (k : ℝ) < N ∧ N < k + 1 ∧ member N

theorem prod_pos_of_sign (R : ℕ → ℝ) (σ : ℝ) (hσ : σ = 1 ∨ σ = -1) (K : ℕ)
    (h : ∀ k, K ≤ k → 0 < σ * R k) (k : ℕ) (hk : K ≤ k) : 0 < R k * R (k + 1) := by
  have h1 := h k hk
  have h2 := h (k + 1) (by omega)
  have : σ * R k * (σ * R (k + 1)) = R k * R (k + 1) := by
    rcases hσ with rfl | rfl <;> ring
  rw [← this]
  exact mul_pos h1 h2

theorem infinitely_many_members (n : ℕ) (R : ℕ → ℝ) (member : ℝ → Prop) (hL : LateSign n)
    (hB : BandTransfer n R) (hZ : ZeroLemma R member) : {N : ℝ | member N}.Infinite := by
  obtain ⟨σ, hσ, K, hK⟩ := hB hL
  refine Set.infinite_of_forall_exists_gt fun x => ?_
  obtain ⟨k, hk⟩ : ∃ k : ℕ, max x K < k := exists_nat_gt _
  have hKk : K ≤ k := by
    have := le_max_right x (K : ℝ)
    exact_mod_cast (by linarith : (K : ℝ) ≤ k)
  obtain ⟨N, hN1, -, hN⟩ := hZ k (prod_pos_of_sign R σ hσ K hK k hKk)
  exact ⟨N, hN, by have := le_max_left x (K : ℝ); linarith⟩

end DSS.EchoFreeS
