import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Topology.Order.IntermediateValue
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp

/-!
# Steps 6 and 7 of Theorem A: the count (notes/NO_ECHO_LARGE_D.md; proof/FORMAL.md row 60; #1329, part 3)

The note's count: an argument Φ(L) = arg δ(ω_t), continuous in L, that grows like πL + c within a bound β takes
each value mπ (m whole, large) at least once, and exactly once if its derivative in L is positive. The note has
c = 3π/4 ± π/2 and β = π times a small θ; the case c = 3π/4, β = π/2 is `count_three_quarters`.

* `count_exists_unique` (general c, β): if Φ is differentiable on [L₀, ∞) with Φ′ > 0 and |Φ(L) − (πL + c)| ≤ β
  there, then for every whole m with L₀ ≤ m − (c + β)/π there is exactly one L ≥ L₀ with Φ(L) = mπ, and it lies in
  [m − (c + β)/π, m − (c − β)/π].
* `count_three_quarters`: c = 3π/4, β = π/2: exactly one L, in [m − 5/4, m − 1/4], for every whole m ≥ L₀ + 5/4.
* `count_infinite`: so the set of such L is infinite (one for each large m, and they are distinct).

What stays a hypothesis: that arg δ(ω_t) is such a Φ (the note's steps 4 to 6 and the derivative bound of step 7).
`nonvacuous`: Φ(L) = πL + 3π/4 meets the hypotheses and takes mπ only at L = m − 3/4.
-/

namespace DSS.EchoFreeCount

open Set

theorem count_exists_unique (Φ Φ' : ℝ → ℝ) (L₀ c β : ℝ) (hβ : 0 ≤ β)
    (hd : ∀ L, L₀ ≤ L → HasDerivAt Φ (Φ' L) L) (hpos : ∀ L, L₀ ≤ L → 0 < Φ' L)
    (hbd : ∀ L, L₀ ≤ L → |Φ L - (Real.pi * L + c)| ≤ β) (m : ℤ)
    (hm : L₀ ≤ m - (c + β) / Real.pi) :
    ∃! L, L₀ ≤ L ∧ Φ L = m * Real.pi := by
  have hpi := Real.pi_pos
  set a : ℝ := m - (c + β) / Real.pi with ha
  set b : ℝ := m - (c - β) / Real.pi with hb
  have hab : a ≤ b := by
    rw [ha, hb]
    have : (c - β) / Real.pi ≤ (c + β) / Real.pi := by gcongr; linarith
    linarith
  have hcont : ContinuousOn Φ (Ici L₀) := fun L hL => (hd L hL).continuousAt.continuousWithinAt
  have hmono : StrictMonoOn Φ (Ici L₀) := by
    refine strictMonoOn_of_deriv_pos (convex_Ici L₀) hcont fun L hL => ?_
    rw [interior_Ici] at hL
    rw [(hd L (le_of_lt hL)).deriv]
    exact hpos L (le_of_lt hL)
  have hΦa : Φ a ≤ m * Real.pi := by
    have := (abs_le.1 (hbd a hm)).2
    have e : Real.pi * a + c + β = m * Real.pi := by
      rw [ha]; field_simp; ring
    linarith
  have hΦb : m * Real.pi ≤ Φ b := by
    have := (abs_le.1 (hbd b (hm.trans hab))).1
    have e : Real.pi * b + c - β = m * Real.pi := by
      rw [hb]; field_simp; ring
    linarith
  have hsub : Icc a b ⊆ Ici L₀ := fun x hx => le_trans hm hx.1
  obtain ⟨L, hL, hLeq⟩ := intermediate_value_Icc hab (hcont.mono hsub) ⟨hΦa, hΦb⟩
  refine ⟨L, ⟨le_trans hm hL.1, hLeq⟩, ?_⟩
  rintro L' ⟨hL'0, hL'eq⟩
  exact hmono.injOn hL'0 (le_trans hm hL.1) (hL'eq.trans hLeq.symm)

theorem count_location (Φ : ℝ → ℝ) (L₀ c β : ℝ)
    (hbd : ∀ L, L₀ ≤ L → |Φ L - (Real.pi * L + c)| ≤ β) (m : ℤ) {L : ℝ} (hL : L₀ ≤ L)
    (hΦ : Φ L = m * Real.pi) :
    m - (c + β) / Real.pi ≤ L ∧ L ≤ m - (c - β) / Real.pi := by
  have hpi := Real.pi_pos
  have h := abs_le.1 (hbd L hL)
  rw [hΦ] at h
  constructor
  · have : (m : ℝ) - L ≤ (c + β) / Real.pi := by
      rw [le_div_iff₀ hpi]; nlinarith [h.1, h.2]
    linarith
  · have : (c - β) / Real.pi ≤ (m : ℝ) - L := by
      rw [div_le_iff₀ hpi]; nlinarith [h.1, h.2]
    linarith

theorem count_three_quarters (Φ Φ' : ℝ → ℝ) (L₀ : ℝ)
    (hd : ∀ L, L₀ ≤ L → HasDerivAt Φ (Φ' L) L) (hpos : ∀ L, L₀ ≤ L → 0 < Φ' L)
    (hbd : ∀ L, L₀ ≤ L → |Φ L - (Real.pi * L + 3 * Real.pi / 4)| ≤ Real.pi / 2) (m : ℤ)
    (hm : L₀ + 5 / 4 ≤ m) :
    ∃! L, L₀ ≤ L ∧ Φ L = m * Real.pi ∧ (m : ℝ) - 5 / 4 ≤ L ∧ L ≤ m - 1 / 4 := by
  have hpi := Real.pi_pos
  have h1 : (3 * Real.pi / 4 + Real.pi / 2) / Real.pi = 5 / 4 := by field_simp; ring
  have h2 : (3 * Real.pi / 4 - Real.pi / 2) / Real.pi = 1 / 4 := by field_simp; ring
  have hm' : L₀ ≤ m - (3 * Real.pi / 4 + Real.pi / 2) / Real.pi := by rw [h1]; linarith
  obtain ⟨L, ⟨hL0, hLeq⟩, huniq⟩ := count_exists_unique Φ Φ' L₀ (3 * Real.pi / 4) (Real.pi / 2) (by positivity) hd
    hpos hbd m hm'
  have hloc := count_location Φ L₀ (3 * Real.pi / 4) (Real.pi / 2) hbd m hL0 hLeq
  rw [h1, h2] at hloc
  refine ⟨L, ⟨hL0, hLeq, hloc.1, hloc.2⟩, ?_⟩
  rintro L' ⟨hL'0, hL'eq, -, -⟩
  exact huniq L' ⟨hL'0, hL'eq⟩

theorem count_infinite (Φ Φ' : ℝ → ℝ) (L₀ : ℝ)
    (hd : ∀ L, L₀ ≤ L → HasDerivAt Φ (Φ' L) L) (hpos : ∀ L, L₀ ≤ L → 0 < Φ' L)
    (hbd : ∀ L, L₀ ≤ L → |Φ L - (Real.pi * L + 3 * Real.pi / 4)| ≤ Real.pi / 2) :
    {L : ℝ | L₀ ≤ L ∧ ∃ m : ℤ, Φ L = m * Real.pi}.Infinite := by
  have hpi := Real.pi_pos
  -- the map m ↦ the unique L is injective on m ≥ ⌈L₀ + 5/4⌉, and L ∈ [m - 5/4, m - 1/4] ⊂ (m-2, m)
  refine Set.infinite_of_forall_exists_gt fun x => ?_
  obtain ⟨m, hm⟩ : ∃ m : ℤ, max x L₀ + 5 / 4 + 1 ≤ m := ⟨⌈max x L₀ + 5 / 4 + 1⌉, Int.le_ceil _⟩
  have hm0 : L₀ + 5 / 4 ≤ m := by
    have := le_max_right x L₀; linarith
  obtain ⟨L, ⟨hL0, hLeq, hl1, hl2⟩, -⟩ := count_three_quarters Φ Φ' L₀ hd hpos hbd m hm0
  refine ⟨L, ⟨hL0, m, hLeq⟩, ?_⟩
  have := le_max_left x L₀
  linarith

/-- Non-vacuity: Φ(L) = πL + 3π/4 meets the hypotheses of `count_three_quarters` (Φ′ = π > 0, error 0). -/
theorem nonvacuous (m : ℤ) :
    ∃! L : ℝ, (m : ℝ) - 2 ≤ L ∧ Real.pi * L + 3 * Real.pi / 4 = m * Real.pi ∧ (m : ℝ) - 5 / 4 ≤ L ∧
      L ≤ m - 1 / 4 := by
  have hpi := Real.pi_pos
  refine count_three_quarters (fun L => Real.pi * L + 3 * Real.pi / 4) (fun _ => Real.pi) ((m : ℝ) - 2)
    (fun L _ => ?_) (fun _ _ => hpi) (fun L _ => by rw [sub_self, abs_zero]; positivity) m (by linarith)
  simpa using ((hasDerivAt_id L).const_mul Real.pi).add_const (3 * Real.pi / 4)

/-- and its value is L = m − 3/4. -/
theorem nonvacuous_value (m : ℤ) (L : ℝ) (h : Real.pi * L + 3 * Real.pi / 4 = m * Real.pi) :
    L = m - 3 / 4 := by
  have hpi := Real.pi_pos
  have : Real.pi * (L - (m - 3 / 4)) = 0 := by linarith
  rcases mul_eq_zero.1 this with h0 | h0
  · exact absurd h0 hpi.ne'
  · linarith

end DSS.EchoFreeCount
