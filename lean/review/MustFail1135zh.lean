import DSS

/-!
#1135: 13 mutated statements under the proof scripts of the true ones in `DSS/Proposition3Mean.lean` (⟨F²⟩ of a
trigonometric polynomial and Proposition 3 (i)'s profile, FORMAL.md row 7; the controls are not copied). This file must
NOT compile. From `lean/`:

    lake env lean review/MustFail1135zh.lean      -- exit 1, with 14 errors (a script can fail at several steps)

It shows that those proof scripts do not close a false goal. Each mutated statement is false at the point its
docstring names. Made by the scratch script `mkmustfail1135zh.py`, which copies each true theorem and changes only its
statement.
-/

namespace DSS.Proposition3Cons

open Real DSS.Proposition3

noncomputable section

/-- π in place of 2π: false at m = 0, where the integral is 2π (check_f2mean.py, part 5). -/
theorem wrong_integral_cos_int (m : ℤ) :
    ∫ θ in (0 : ℝ)..2 * π, cos (m * θ) = if m = 0 then π else 0 := by
  split_ifs with h
  · simp [h]
  · have hm : (m : ℝ) ≠ 0 := Int.cast_ne_zero.2 h
    rw [intervalIntegral.integral_comp_mul_left (f := cos) hm, integral_cos, mul_zero, sin_zero,
      show (m : ℝ) * (2 * π) = ((2 * m : ℤ) : ℝ) * π by push_cast; ring, sin_int_mul_pi]
    simp

/-- cos in place of sin: false at m = 0, where ∫₀^{2π} cos 0θ = 2π (check_f2mean.py, part 5). -/
theorem wrong_integral_sin_int (m : ℤ) : ∫ θ in (0 : ℝ)..2 * π, cos (m * θ) = 0 := by
  rcases eq_or_ne m 0 with h | h
  · simp [h]
  · have hm : (m : ℝ) ≠ 0 := Int.cast_ne_zero.2 h
    rw [intervalIntegral.integral_comp_mul_left (f := sin) hm, integral_sin, mul_zero, cos_zero,
      cos_int_mul_two_pi]
    simp

/-- trm a b k θ / θ in place of trm a b k θ: discontinuous at θ = 0 for a = 1, b = 0, k = 0 (value 0 at 0, 1/θ near it)
(check_f2mean.py, part 5). -/
theorem wrong_continuous_trm (a b : ℝ) (k : ℕ) : Continuous fun θ => trm a b k θ / θ := by
  unfold trm
  fun_prop

/-- k ≠ 1 in place of k ≠ 0: false at k = 0, a = 1, where the integral is 2π (check_f2mean.py, part 5). -/
theorem wrong_integral_trm (a b : ℝ) {k : ℕ} (hk : k ≠ 1) : ∫ θ in (0 : ℝ)..2 * π, trm a b k θ = 0 := by
  have h1 := integral_cos_int k
  have h2 := integral_sin_int k
  rw [ite_eq_right (by exact_mod_cast hk)] at h1
  push_cast at h1 h2
  unfold trm
  rw [intervalIntegral.integral_add, intervalIntegral.integral_const_mul, intervalIntegral.integral_const_mul, h1, h2]
  · ring
  all_goals exact Continuous.intervalIntegrable (by fun_prop) _ _

/-- a a′ − b b′ in place of a a′ + b b′ in the j − k cosine: false at j = k = 1, a = a′ = 0, b = b′ = 1, θ = π/2, 1
against 0 (check_f2mean.py, part 5). -/
theorem wrong_trm_mul (a b a' b' : ℝ) (j k : ℕ) (θ : ℝ) :
    trm a b j θ * trm a' b' k θ =
      (a * a' - b * b') / 2 * cos (((j - k : ℤ) : ℝ) * θ) + (a * a' - b * b') / 2 * cos (((j + k : ℤ) : ℝ) * θ) +
        (a * b' + b * a') / 2 * sin (((j + k : ℤ) : ℝ) * θ) +
        (b * a' - a * b') / 2 * sin (((j - k : ℤ) : ℝ) * θ) := by
  unfold trm
  push_cast
  simp only [sub_mul, add_mul, cos_sub, cos_add, sin_add, sin_sub]
  ring

/-- 2π in place of π: false at j = k = 1, a = a′ = 1, b = b′ = 0, where ∫₀^{2π} cos² θ = π (check_f2mean.py, part 5). -/
theorem wrong_integral_trm_mul (a b a' b' : ℝ) {j k : ℕ} (hj : j ≠ 0) :
    ∫ θ in (0 : ℝ)..2 * π, trm a b j θ * trm a' b' k θ = if j = k then 2 * π * (a * a' + b * b') else 0 := by
  simp_rw [trm_mul]
  rw [intervalIntegral.integral_add, intervalIntegral.integral_add, intervalIntegral.integral_add,
    intervalIntegral.integral_const_mul, intervalIntegral.integral_const_mul, intervalIntegral.integral_const_mul,
    intervalIntegral.integral_const_mul, integral_cos_int, integral_cos_int, integral_sin_int, integral_sin_int,
    ite_eq_right (show (j : ℤ) + k ≠ 0 by omega)]
  · split_ifs <;> first | omega | ring
  all_goals exact Continuous.intervalIntegrable (by fun_prop) _ _

/-- no ½: false at S = {1}, c₀ = 0, a₁ = 1, b₁ = 0, where ⟨cos² θ⟩ = ½ (check_f2mean.py, part 5). -/
theorem wrong_avgF2_trig (S : Finset ℕ) (hS : 0 ∉ S) (c0 : ℝ) (a b : ℕ → ℝ) :
    avgF2 (fun θ => c0 + ∑ k ∈ S, trm (a k) (b k) k θ) = c0 ^ 2 + (∑ k ∈ S, (a k ^ 2 + b k ^ 2)) := by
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

/-- 9b² in place of b²: false at a = 0, b = 1, where ⟨sin² 3θ⟩ = ½ (check_f2mean.py, part 5). -/
theorem wrong_avgF2_two_sines (a b : ℝ) : avgF2 (fun θ => a * sin θ + b * sin (3 * θ)) = (a ^ 2 + 9 * b ^ 2) / 2 := by
  have h := avgF2_trig {1, 3} (by decide) 0 (fun _ => 0) (fun k => if k = 1 then a else b)
  beta_reduce at h
  have e : (fun θ => a * sin θ + b * sin (3 * θ)) =
      fun θ => 0 + ∑ k ∈ ({1, 3} : Finset ℕ), trm 0 (if k = 1 then a else b) k θ := by
    funext θ
    simp [trm, Finset.sum_pair (show (1 : ℕ) ≠ 3 by norm_num)]
  rw [e, h, Finset.sum_pair (show (1 : ℕ) ≠ 3 by norm_num)]
  simp

/-- 3.7, the paper's rounding, in place of 3.7234: false, ⟨F²⟩ = (2.72² + 0.22²)/2 = 3.7234 (check_f2mean.py, part 5).
-/
theorem wrong_avgF2_profile : avgF2 (fun θ => 2.72 * sin θ + 0.22 * sin (3 * θ)) = 3.7 := by
  rw [avgF2_two_sines]
  norm_num

/-- sin(3/θ) in place of sin 3θ: discontinuous at θ = 0 (value 0 there, ±0.22 at θ = 3/(π/2 + 2πm) and 3/(3π/2 + 2πm)
for every m) (check_f2mean.py, part 5). -/
theorem wrong_profile_continuous : Continuous fun θ : ℝ => 2.72 * sin θ + 0.22 * sin (3 / θ) := by
  fun_prop

/-- period π in place of 2π: false at θ = π/2, where F(θ) = 2.5 and F(θ + π) = −2.5 (check_f2mean.py, part 5). -/
theorem wrong_profile_periodic : Function.Periodic (fun θ : ℝ => 2.72 * sin θ + 0.22 * sin (3 * θ)) π := by
  intro θ
  show 2.72 * sin (θ + 2 * π) + 0.22 * sin (3 * (θ + 2 * π)) = 2.72 * sin θ + 0.22 * sin (3 * θ)
  rw [sin_add_two_pi, show 3 * (θ + 2 * π) = 3 * θ + ((3 : ℕ) : ℝ) * (2 * π) by push_cast; ring,
    sin_add_nat_mul_two_pi]

/-- exponent 3.7 in place of 3.7234: with the true statement, |0.0234 log(1 − x²)| would be bounded on (−1, 1), false as
x → 1; at ω = 1, θ₀ = 0 the log of the factor minus 3.7 log(1 − x²) grows like 0.0234 log(1 − x²) (check_f2mean.py, part
5). -/
theorem wrong_light_cone_profile {w : ℝ} (hw : w ≠ 0) :
    ∃ C, ∀ θ0, ∀ x ∈ Set.Ioo (-1 : ℝ) 1, ∃ ψ, |ψ| ≤ C ∧
      Real.exp (-∫ t in (0 : ℝ)..x, kern (fun θ => 2.72 * sin θ + 0.22 * sin (3 * θ)) w θ0 t) =
        (1 - x ^ 2) ^ (3.7 : ℝ) * Real.exp ψ := by
  have h := gravity_light_cone profile_continuous profile_periodic hw
  rwa [avgF2_profile] at h

/-- the exponent without gravity, n/2 − 1, in place of n/2 − 1 + 3.7234: with the true statement, |3.7234 log(1 − x²)|
would be bounded on (0, 1) wherever A₀ ≠ 0, false as x → 1 (A₀ = 1) (check_f2mean.py, part 5). -/
theorem wrong_consequence_i_profile {w : ℝ} (hw : w ≠ 0) {A : ℝ × ℝ → ℝ} {A0 : ℝ → ℝ}
    (hA0 : ∀ θ0, ∀ x ∈ Set.Ioo (0 : ℝ) 1,
      A (x, chr w θ0 x) = A0 θ0 * g (fun θ => 2.72 * sin θ + 0.22 * sin (3 * θ)) w θ0 x) :
    ∃ C, ∀ n : ℝ, ∀ x ∈ Set.Ioo (0 : ℝ) 1, ∀ θ, ∃ ψ, |ψ| ≤ C ∧
      fastDiff n A x θ = 2 * A0 (θ - w * Real.log (1 - x ^ 2)) * x ^ (2 - n) *
        (1 - x ^ 2) ^ (n / 2 - 1) * Real.exp ψ := by
  have h := consequence_i profile_continuous profile_periodic hw hA0
  rwa [avgF2_profile] at h

end

end DSS.Proposition3Cons
