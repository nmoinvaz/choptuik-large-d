import DSS.Proposition3Cons

/-!
# ⟨F²⟩ for a trigonometric polynomial (paper/math Proposition 3 (i); FORMAL.md row 7; #1135)

Consequence (i) of Proposition 3 shifts the light-cone exponent by ⟨F²⟩ = (1/2π)∫₀^{2π} F² (`avgF2`, `consequence_i`
of `Proposition3Cons.lean`) and quotes ⟨F²⟩ ≈ 3.7 for the profile F = 2.72 sin θ + 0.22 sin 3θ. What is proved:

1. `integral_cos_int`, `integral_sin_int`: ∫₀^{2π} cos mθ dθ = 2π [m = 0] and ∫₀^{2π} sin mθ dθ = 0 for m ∈ ℤ.
2. `integral_trm`, `integral_trm_mul`: the terms t_k = a cos kθ + b sin kθ, k ≥ 1, have ∫₀^{2π} t_k = 0, and
   ∫₀^{2π} t_j t'_k = π(a a' + b b') [j = k] for t'_k = a' cos kθ + b' sin kθ.
3. `avgF2_trig`: for F = c₀ + Σ_{k∈S} (a_k cos kθ + b_k sin kθ) with 0 ∉ S, ⟨F²⟩ = c₀² + ½ Σ_{k∈S} (a_k² + b_k²).
4. `avgF2_two_sines`: ⟨(a sin θ + b sin 3θ)²⟩ = (a² + b²)/2.
5. `avgF2_profile`: for F = 2.72 sin θ + 0.22 sin 3θ, ⟨F²⟩ = 3.7234; `light_cone_profile`, `consequence_i_profile`:
   for this F and ω ≠ 0 the gravity factor is (1 − x²)^3.7234 e^ψ, and the fast mode
   2A₀ x^(2−n) (1 − x²)^(n/2 − 1 + 3.7234) e^ψ, with |ψ| ≤ C uniformly.

Controls, mutated statements proved false: `control_same_freq` (two terms of one frequency are not orthogonal:
⟨(sin θ + sin θ)²⟩ = 2, not 1), `control_zero_freq` (the formula of `avgF2_trig` needs 0 ∉ S: cos 0θ = 1 has
⟨F²⟩ = 1, not ½) and `control_no_half` (⟨(a sin θ + b sin 3θ)²⟩ is not a² + b²: a = 1, b = 0).

The other number of consequence (i), the factor of about 40 between x = 0.9 and x = 0.72, is a numerical integration
along the characteristics and is not a statement of this file.
-/

namespace DSS.Proposition3Cons

open Real DSS.Proposition3

noncomputable section

/-- ∫₀^{2π} cos mθ dθ = 2π [m = 0] for m ∈ ℤ. -/
theorem integral_cos_int (m : ℤ) :
    ∫ θ in (0 : ℝ)..2 * π, cos (m * θ) = if m = 0 then 2 * π else 0 := by
  split_ifs with h
  · simp [h]
  · have hm : (m : ℝ) ≠ 0 := Int.cast_ne_zero.2 h
    rw [intervalIntegral.integral_comp_mul_left (f := cos) hm, integral_cos, mul_zero, sin_zero,
      show (m : ℝ) * (2 * π) = ((2 * m : ℤ) : ℝ) * π by push_cast; ring, sin_int_mul_pi]
    simp

/-- ∫₀^{2π} sin mθ dθ = 0 for m ∈ ℤ. -/
theorem integral_sin_int (m : ℤ) : ∫ θ in (0 : ℝ)..2 * π, sin (m * θ) = 0 := by
  rcases eq_or_ne m 0 with h | h
  · simp [h]
  · have hm : (m : ℝ) ≠ 0 := Int.cast_ne_zero.2 h
    rw [intervalIntegral.integral_comp_mul_left (f := sin) hm, integral_sin, mul_zero, cos_zero,
      cos_int_mul_two_pi]
    simp

/-- The term a cos kθ + b sin kθ. -/
def trm (a b : ℝ) (k : ℕ) (θ : ℝ) : ℝ := a * cos (k * θ) + b * sin (k * θ)

theorem continuous_trm (a b : ℝ) (k : ℕ) : Continuous (trm a b k) := by
  unfold trm
  fun_prop

theorem integral_trm (a b : ℝ) {k : ℕ} (hk : k ≠ 0) : ∫ θ in (0 : ℝ)..2 * π, trm a b k θ = 0 := by
  have h1 := integral_cos_int k
  have h2 := integral_sin_int k
  rw [ite_eq_right (by exact_mod_cast hk)] at h1
  push_cast at h1 h2
  unfold trm
  rw [intervalIntegral.integral_add, intervalIntegral.integral_const_mul, intervalIntegral.integral_const_mul, h1, h2]
  · ring
  all_goals exact Continuous.intervalIntegrable (by fun_prop) _ _

/-- The product of two terms as a sum of single frequencies j − k and j + k. -/
theorem trm_mul (a b a' b' : ℝ) (j k : ℕ) (θ : ℝ) :
    trm a b j θ * trm a' b' k θ =
      (a * a' + b * b') / 2 * cos (((j - k : ℤ) : ℝ) * θ) + (a * a' - b * b') / 2 * cos (((j + k : ℤ) : ℝ) * θ) +
        (a * b' + b * a') / 2 * sin (((j + k : ℤ) : ℝ) * θ) +
        (b * a' - a * b') / 2 * sin (((j - k : ℤ) : ℝ) * θ) := by
  unfold trm
  push_cast
  simp only [sub_mul, add_mul, cos_sub, cos_add, sin_add, sin_sub]
  ring

/-- **Orthogonality.** For j, k ≥ 1, ∫₀^{2π} t_j t'_k = π(a a' + b b') [j = k]. -/
theorem integral_trm_mul (a b a' b' : ℝ) {j k : ℕ} (hj : j ≠ 0) :
    ∫ θ in (0 : ℝ)..2 * π, trm a b j θ * trm a' b' k θ = if j = k then π * (a * a' + b * b') else 0 := by
  simp_rw [trm_mul]
  rw [intervalIntegral.integral_add, intervalIntegral.integral_add, intervalIntegral.integral_add,
    intervalIntegral.integral_const_mul, intervalIntegral.integral_const_mul, intervalIntegral.integral_const_mul,
    intervalIntegral.integral_const_mul, integral_cos_int, integral_cos_int, integral_sin_int, integral_sin_int,
    ite_eq_right (show (j : ℤ) + k ≠ 0 by omega)]
  · split_ifs <;> first | omega | ring
  all_goals exact Continuous.intervalIntegrable (by fun_prop) _ _

/-- **⟨F²⟩ of a trigonometric polynomial.** For F = c₀ + Σ_{k∈S} (a_k cos kθ + b_k sin kθ) with 0 ∉ S,
⟨F²⟩ = c₀² + ½ Σ_{k∈S} (a_k² + b_k²). -/
theorem avgF2_trig (S : Finset ℕ) (hS : 0 ∉ S) (c0 : ℝ) (a b : ℕ → ℝ) :
    avgF2 (fun θ => c0 + ∑ k ∈ S, trm (a k) (b k) k θ) = c0 ^ 2 + (∑ k ∈ S, (a k ^ 2 + b k ^ 2)) / 2 := by
  have hk : ∀ k ∈ S, k ≠ 0 := fun k hkS h => hS (h ▸ hkS)
  have hct : ∀ j k : ℕ, Continuous fun θ => trm (a j) (b j) j θ * trm (a k) (b k) k θ :=
    fun j k => (continuous_trm _ _ _).mul (continuous_trm _ _ _)
  have hcs : Continuous fun θ => ∑ k ∈ S, trm (a k) (b k) k θ :=
    continuous_finsetSum _ fun k _ => continuous_trm _ _ _
  have hcq : Continuous fun θ => ∑ j ∈ S, ∑ k ∈ S, trm (a j) (b j) j θ * trm (a k) (b k) k θ :=
    continuous_finsetSum _ fun j _ => continuous_finsetSum _ fun k _ => hct j k
  have hsq : ∀ θ, (c0 + ∑ k ∈ S, trm (a k) (b k) k θ) ^ 2 =
      c0 ^ 2 + 2 * c0 * ∑ k ∈ S, trm (a k) (b k) k θ +
        ∑ j ∈ S, ∑ k ∈ S, trm (a j) (b j) j θ * trm (a k) (b k) k θ := by
    intro θ
    rw [← Finset.sum_mul_sum]
    ring
  have hT : ∫ θ in (0 : ℝ)..2 * π, ∑ k ∈ S, trm (a k) (b k) k θ = 0 := by
    rw [intervalIntegral.integral_finsetSum fun k _ => (continuous_trm _ _ _).intervalIntegrable _ _]
    exact Finset.sum_eq_zero fun k hkS => integral_trm _ _ (hk k hkS)
  have hQ : ∫ θ in (0 : ℝ)..2 * π, ∑ j ∈ S, ∑ k ∈ S, trm (a j) (b j) j θ * trm (a k) (b k) k θ =
      π * ∑ k ∈ S, (a k ^ 2 + b k ^ 2) := by
    rw [intervalIntegral.integral_finsetSum fun j _ =>
      (continuous_finsetSum _ fun k _ => hct j k).intervalIntegrable _ _, Finset.mul_sum]
    refine Finset.sum_congr rfl fun j hj => ?_
    rw [intervalIntegral.integral_finsetSum fun k _ => (hct j k).intervalIntegrable _ _,
      Finset.sum_congr rfl fun k _ => integral_trm_mul _ _ _ _ (hk j hj), Finset.sum_ite_eq, ite_eq_left hj]
    ring
  have hi1 : IntervalIntegrable (fun θ => c0 ^ 2 + 2 * c0 * ∑ k ∈ S, trm (a k) (b k) k θ) MeasureTheory.volume 0
      (2 * π) := (continuous_const.add (continuous_const.mul hcs)).intervalIntegrable _ _
  have hi2 : IntervalIntegrable (fun θ => 2 * c0 * ∑ k ∈ S, trm (a k) (b k) k θ) MeasureTheory.volume 0 (2 * π) :=
    (continuous_const.mul hcs).intervalIntegrable _ _
  have := Real.pi_pos
  rw [avgF2]
  simp_rw [hsq]
  rw [intervalIntegral.integral_add hi1 (hcq.intervalIntegrable _ _),
    intervalIntegral.integral_add intervalIntegrable_const hi2,
    intervalIntegral.integral_const, intervalIntegral.integral_const_mul, hT, hQ, smul_eq_mul]
  field_simp
  ring

/-- **⟨F²⟩ = (a² + b²)/2** for F = a sin θ + b sin 3θ. -/
theorem avgF2_two_sines (a b : ℝ) : avgF2 (fun θ => a * sin θ + b * sin (3 * θ)) = (a ^ 2 + b ^ 2) / 2 := by
  have h := avgF2_trig {1, 3} (by decide) 0 (fun _ => 0) (fun k => if k = 1 then a else b)
  beta_reduce at h
  have e : (fun θ => a * sin θ + b * sin (3 * θ)) =
      fun θ => 0 + ∑ k ∈ ({1, 3} : Finset ℕ), trm 0 (if k = 1 then a else b) k θ := by
    funext θ
    simp [trm, Finset.sum_pair (show (1 : ℕ) ≠ 3 by norm_num)]
  rw [e, h, Finset.sum_pair (show (1 : ℕ) ≠ 3 by norm_num)]
  simp

/-- **The profile of Proposition 3**, F = 2.72 sin θ + 0.22 sin 3θ: ⟨F²⟩ = 3.7234. -/
theorem avgF2_profile : avgF2 (fun θ => 2.72 * sin θ + 0.22 * sin (3 * θ)) = 3.7234 := by
  rw [avgF2_two_sines]
  norm_num

theorem profile_continuous : Continuous fun θ : ℝ => 2.72 * sin θ + 0.22 * sin (3 * θ) := by
  fun_prop

theorem profile_periodic : Function.Periodic (fun θ : ℝ => 2.72 * sin θ + 0.22 * sin (3 * θ)) (2 * π) := by
  intro θ
  show 2.72 * sin (θ + 2 * π) + 0.22 * sin (3 * (θ + 2 * π)) = 2.72 * sin θ + 0.22 * sin (3 * θ)
  rw [sin_add_two_pi, show 3 * (θ + 2 * π) = 3 * θ + ((3 : ℕ) : ℝ) * (2 * π) by push_cast; ring,
    sin_add_nat_mul_two_pi]

/-- For the profile and ω ≠ 0 the gravity factor is (1 − x²)^3.7234 e^ψ with |ψ| ≤ C uniformly. -/
theorem light_cone_profile {w : ℝ} (hw : w ≠ 0) :
    ∃ C, ∀ θ0, ∀ x ∈ Set.Ioo (-1 : ℝ) 1, ∃ ψ, |ψ| ≤ C ∧
      Real.exp (-∫ t in (0 : ℝ)..x, kern (fun θ => 2.72 * sin θ + 0.22 * sin (3 * θ)) w θ0 t) =
        (1 - x ^ 2) ^ (3.7234 : ℝ) * Real.exp ψ := by
  have h := gravity_light_cone profile_continuous profile_periodic hw
  rwa [avgF2_profile] at h

/-- **Consequence (i) for the profile.** The fast mode of a solution of eq:transport is
2A₀ x^(2−n) (1 − x²)^(n/2 − 1 + 3.7234) e^ψ with |ψ| ≤ C, C independent of x, θ and n. -/
theorem consequence_i_profile {w : ℝ} (hw : w ≠ 0) {A : ℝ × ℝ → ℝ} {A0 : ℝ → ℝ}
    (hA0 : ∀ θ0, ∀ x ∈ Set.Ioo (0 : ℝ) 1,
      A (x, chr w θ0 x) = A0 θ0 * g (fun θ => 2.72 * sin θ + 0.22 * sin (3 * θ)) w θ0 x) :
    ∃ C, ∀ n : ℝ, ∀ x ∈ Set.Ioo (0 : ℝ) 1, ∀ θ, ∃ ψ, |ψ| ≤ C ∧
      fastDiff n A x θ = 2 * A0 (θ - w * Real.log (1 - x ^ 2)) * x ^ (2 - n) *
        (1 - x ^ 2) ^ (n / 2 - 1 + 3.7234) * Real.exp ψ := by
  have h := consequence_i profile_continuous profile_periodic hw hA0
  rwa [avgF2_profile] at h

/-! ## Controls -/

/-- **Control.** Two terms of one frequency are not orthogonal: ⟨(sin θ + sin θ)²⟩ = 2, not (1 + 1)/2. -/
theorem control_same_freq : ¬ ∀ a b : ℝ, avgF2 (fun θ => a * sin θ + b * sin (1 * θ)) = (a ^ 2 + b ^ 2) / 2 := by
  intro h
  have h1 := h 1 1
  have h2 := avgF2_trig {1} (by decide) 0 (fun _ => 0) (fun _ => 2)
  beta_reduce at h2
  have e : (fun θ : ℝ => 1 * sin θ + 1 * sin (1 * θ)) = fun θ => 0 + ∑ k ∈ ({1} : Finset ℕ), trm 0 2 k θ := by
    funext θ
    simp [trm]
    ring
  rw [e, h2] at h1
  norm_num at h1

/-- **Control.** `avgF2_trig` needs 0 ∉ S: for S = {0}, a₀ = 1, F = cos 0θ = 1 has ⟨F²⟩ = 1, not ½. -/
theorem control_zero_freq : ¬ ∀ (S : Finset ℕ) (c0 : ℝ) (a b : ℕ → ℝ),
    avgF2 (fun θ => c0 + ∑ k ∈ S, trm (a k) (b k) k θ) = c0 ^ 2 + (∑ k ∈ S, (a k ^ 2 + b k ^ 2)) / 2 := by
  intro h
  have h1 := h {0} 0 (fun _ => 1) (fun _ => 0)
  have e : (fun θ : ℝ => (0 : ℝ) + ∑ k ∈ ({0} : Finset ℕ), trm ((fun _ => (1 : ℝ)) k) ((fun _ => (0 : ℝ)) k) k θ) =
      fun _ => 1 := by
    funext θ
    simp [trm]
  rw [e, avgF2_one] at h1
  norm_num at h1

/-- **Control.** ⟨(a sin θ + b sin 3θ)²⟩ is not a² + b² (a = 1, b = 0). -/
theorem control_no_half : ¬ ∀ a b : ℝ, avgF2 (fun θ => a * sin θ + b * sin (3 * θ)) = a ^ 2 + b ^ 2 := by
  intro h
  have h1 := h 1 0
  rw [avgF2_two_sines] at h1
  norm_num at h1

end

end DSS.Proposition3Cons
