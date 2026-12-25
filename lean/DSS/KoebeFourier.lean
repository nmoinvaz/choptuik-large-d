import Mathlib.Analysis.Complex.CauchyIntegral
import Mathlib.MeasureTheory.Integral.IntervalIntegral.Periodic
import Mathlib.Analysis.SpecialFunctions.Integrals.Basic

/-!
# Circle integrals for the area theorem (#1329, leankoebe)

* `exp_int_integral`: `∫_{-π}^{π} e^{i m θ} dθ = 0` for a nonzero integer `m`.
* `circle_vanish_pos`, `circle_vanish_neg`: for `κ` holomorphic on the unit disc, `0 < r < 1`, `k ≥ 1`:
  `∫_{-π}^{π} e^{±i k θ} κ(r e^{±i θ}) dθ = 0` (Cauchy–Goursat on the circle of radius `r`).
-/

namespace DSS.Koebe

open Complex Set Metric MeasureTheory
open scoped Real

theorem exp_int_integral (m : ℤ) (hm : m ≠ 0) :
    ∫ θ : ℝ in (-π)..π, Complex.exp ((m : ℂ) * I * θ) = 0 := by
  have hc : (m : ℂ) * I ≠ 0 := mul_ne_zero (by exact_mod_cast hm) I_ne_zero
  rw [integral_exp_mul_complex hc]
  have h := Complex.exp_int_mul_two_pi_mul_I m
  have h2 : Complex.exp ((m : ℂ) * I * π) = Complex.exp ((m : ℂ) * I * ((-π : ℝ) : ℂ)) := by
    have : (m : ℂ) * I * π = (m : ℂ) * I * ((-π : ℝ) : ℂ) + m * (2 * π * I) := by
      push_cast; ring
    rw [this, Complex.exp_add, h, mul_one]
  rw [h2]; simp

theorem circle_vanish_pos {κ : ℂ → ℂ} (hκ : DifferentiableOn ℂ κ (ball 0 1)) {r : ℝ} (hr : 0 < r)
    (hr1 : r < 1) (k : ℕ) :
    ∫ θ : ℝ in (-π)..π, Complex.exp (((k : ℂ) + 1) * I * θ) * κ (r * Complex.exp (θ * I)) = 0 := by
  set f : ℝ → ℂ := fun θ => Complex.exp (((k : ℂ) + 1) * I * θ) * κ (r * Complex.exp (θ * I)) with hf
  have hper : Function.Periodic f (2 * π) := by
    intro θ
    simp only [hf]
    have h1 : Complex.exp (((k : ℂ) + 1) * I * ((θ + 2 * π : ℝ) : ℂ)) =
        Complex.exp (((k : ℂ) + 1) * I * θ) := by
      have := Complex.exp_nat_mul_two_pi_mul_I (k + 1)
      push_cast at this ⊢
      rw [show ((k : ℂ) + 1) * I * (θ + 2 * π) = ((k : ℂ) + 1) * I * θ + ((k : ℂ) + 1) * (2 * π * I)
        by ring, Complex.exp_add, this, mul_one]
    have h2 : Complex.exp (((θ + 2 * π : ℝ) : ℂ) * I) = Complex.exp (θ * I) := by
      push_cast
      rw [show ((θ : ℂ) + 2 * π) * I = θ * I + 2 * π * I by ring, Complex.exp_add,
        Complex.exp_two_pi_mul_I, mul_one]
    rw [h1, h2]
  have hcirc : ∫ θ : ℝ in (0 : ℝ)..2 * π, f θ = 0 := by
    set h : ℂ → ℂ := fun w => w ^ k * κ w with hh
    have hcl : closedBall (0 : ℂ) r ⊆ ball 0 1 := closedBall_subset_ball hr1
    have hc : ContinuousOn h (closedBall 0 r) := by
      refine (continuousOn_id.pow _).mul ?_
      exact (hκ.continuousOn).mono hcl
    have hd : ∀ z ∈ ball (0 : ℂ) r \ (∅ : Set ℂ), DifferentiableAt ℂ h z := by
      intro z hz
      have hz1 : z ∈ ball (0 : ℂ) 1 := ball_subset_ball hr1.le hz.1
      exact (differentiableAt_id.pow _).mul (hκ.differentiableAt (isOpen_ball.mem_nhds hz1))
    have h0 := circleIntegral_eq_zero_of_differentiable_on_off_countable hr.le countable_empty hc hd
    simp only [circleIntegral, deriv_circleMap, circleMap, zero_add, smul_eq_mul, hh] at h0
    have h1 : ∀ θ : ℝ, (r * Complex.exp (θ * I) * I) * ((r * Complex.exp (θ * I)) ^ k *
        κ (r * Complex.exp (θ * I))) = (I * (r : ℂ) ^ (k + 1)) * f θ := by
      intro θ
      simp only [hf]
      rw [show Complex.exp (((k : ℂ) + 1) * I * θ) = Complex.exp (θ * I) ^ (k + 1) by
        rw [← Complex.exp_nat_mul]; push_cast; ring_nf]
      rw [pow_succ, pow_succ, mul_pow]
      ring
    simp only [h1] at h0
    rw [intervalIntegral.integral_const_mul] at h0
    have hne : (I * (r : ℂ) ^ (k + 1)) ≠ 0 :=
      mul_ne_zero I_ne_zero (pow_ne_zero _ (by exact_mod_cast hr.ne'))
    exact (mul_eq_zero.1 h0).resolve_left hne
  have := hper.intervalIntegral_add_eq (-π) 0
  rw [show -π + 2 * π = π by ring, zero_add] at this
  rw [this]; exact hcirc

theorem circle_vanish_neg {κ : ℂ → ℂ} (hκ : DifferentiableOn ℂ κ (ball 0 1)) {r : ℝ} (hr : 0 < r)
    (hr1 : r < 1) (k : ℕ) :
    ∫ θ : ℝ in (-π)..π, Complex.exp (-(((k : ℂ) + 1) * I * θ)) * κ (r * Complex.exp (-(θ * I))) = 0 := by
  have h := circle_vanish_pos hκ hr hr1 k
  have h2 := intervalIntegral.integral_comp_neg (a := -π) (b := π)
    (fun θ : ℝ => Complex.exp (((k : ℂ) + 1) * I * θ) * κ (r * Complex.exp (θ * I)))
  simp only [neg_neg] at h2
  rw [h] at h2
  rw [← h2]
  refine intervalIntegral.integral_congr (fun θ _ => ?_)
  simp only [Complex.ofReal_neg]
  ring_nf

/-- The two analytic pieces of `G'`: `G'(z) = A z - B z`. -/
noncomputable def Acf (s : ℂ) (z : ℂ) : ℂ := 1 - s * (z⁻¹) ^ 2

noncomputable def Bcf (κ : ℂ → ℂ) (z : ℂ) : ℂ := (z⁻¹) ^ 3 * κ z⁻¹

/-- `conj A (A - 2 B)`: its real part is a lower bound for `|A - B|²` (it is `|A - B|² - |B|²`). -/
noncomputable def Qc (s : ℂ) (κ : ℂ → ℂ) (z : ℂ) : ℂ :=
  (starRingEnd ℂ) (Acf s z) * (Acf s z - 2 * Bcf κ z)

theorem Qc_eq {κ : ℂ → ℂ} (s : ℂ) {r : ℝ} (hr : 0 < r) (θ : ℝ) :
    Qc s κ ((r⁻¹ : ℝ) * Complex.exp (θ * I)) =
      (1 + (starRingEnd ℂ) s * s * (r : ℂ) ^ 4) - s * (r : ℂ) ^ 2 * Complex.exp (-(2 * I * θ))
      - (starRingEnd ℂ) s * (r : ℂ) ^ 2 * Complex.exp (2 * I * θ)
      - 2 * (r : ℂ) ^ 3 * (Complex.exp (-((((2 : ℕ) : ℂ) + 1) * I * θ))) *  κ (r * Complex.exp (-(θ * I)))
      + 2 * (starRingEnd ℂ) s * (r : ℂ) ^ 5 * Complex.exp (-((((0 : ℕ) : ℂ) + 1) * I * θ)) *
        κ (r * Complex.exp (-(θ * I))) := by
  have hr0 : (r : ℂ) ≠ 0 := by exact_mod_cast hr.ne'
  set e := Complex.exp (-(θ * I)) with he
  set e' := Complex.exp (θ * I) with he'
  have hee : e * e' = 1 := by rw [he, he', ← Complex.exp_add]; simp
  have hee' : e'⁻¹ = e := by rw [he, Complex.exp_neg]
  have hz : (((r⁻¹ : ℝ) : ℂ) * e')⁻¹ = r * e := by
    rw [mul_inv, hee']; push_cast; rw [inv_inv]
  have hce : (starRingEnd ℂ) e = e' := by
    rw [he, ← Complex.exp_conj]; simp [he']
  have h2 : Complex.exp (-(2 * I * θ)) = e ^ 2 := by
    rw [he, ← Complex.exp_nat_mul]; congr 1; push_cast; ring
  have h2' : Complex.exp (2 * I * θ) = e' ^ 2 := by
    rw [he', ← Complex.exp_nat_mul]; congr 1; push_cast; ring
  have h3 : Complex.exp (-((((2 : ℕ) : ℂ) + 1) * I * θ)) = e ^ 3 := by
    rw [he, ← Complex.exp_nat_mul]; congr 1; push_cast; ring
  have h1 : Complex.exp (-((((0 : ℕ) : ℂ) + 1) * I * θ)) = e := by
    rw [he]; congr 1; push_cast; ring
  rw [h2, h2', h3, h1]
  simp only [Qc, Acf, Bcf, hz, map_sub, map_one, map_mul, map_pow, Complex.conj_ofReal, hce]
  linear_combination ((starRingEnd ℂ) s * s * (r : ℂ) ^ 4 * (e * e' + 1) +
    2 * (starRingEnd ℂ) s * (r : ℂ) ^ 5 * κ (r * e) * e * (e * e' + 1)) * hee

theorem Qc_integral {κ : ℂ → ℂ} (hκ : DifferentiableOn ℂ κ (ball 0 1)) (s : ℂ) {r : ℝ} (hr : 0 < r)
    (hr1 : r < 1) :
    ∫ θ : ℝ in (-π)..π, Qc s κ ((r⁻¹ : ℝ) * Complex.exp (θ * I)) =
      2 * π * (1 + (starRingEnd ℂ) s * s * (r : ℂ) ^ 4) := by
  have hκc : Continuous (fun θ : ℝ => κ (r * Complex.exp (-(θ * I)))) := by
    refine hκ.continuousOn.comp_continuous (by fun_prop) (fun θ => ?_)
    simp only [mem_ball, dist_zero_right, norm_mul, Complex.norm_real, Real.norm_eq_abs,
      abs_of_pos hr]
    have : ‖Complex.exp (-(θ * I))‖ = 1 := by simp [Complex.norm_exp]
    rw [this]; linarith
  have hk3 : Continuous (fun θ : ℝ => Complex.exp (-((((2 : ℕ) : ℂ) + 1) * I * θ)) *
      κ (r * Complex.exp (-(θ * I)))) := by
    have : Continuous (fun θ : ℝ => Complex.exp (-((((2 : ℕ) : ℂ) + 1) * I * θ))) := by fun_prop
    exact this.mul hκc
  have hk1 : Continuous (fun θ : ℝ => Complex.exp (-((((0 : ℕ) : ℂ) + 1) * I * θ)) *
      κ (r * Complex.exp (-(θ * I)))) := by
    have : Continuous (fun θ : ℝ => Complex.exp (-((((0 : ℕ) : ℂ) + 1) * I * θ))) := by fun_prop
    exact this.mul hκc
  have hI3 := circle_vanish_neg hκ hr hr1 2
  have hI1 := circle_vanish_neg hκ hr hr1 0
  have hE2 : ∫ θ : ℝ in (-π)..π, Complex.exp (-(2 * I * θ)) = 0 := by
    have := exp_int_integral (-2) (by norm_num)
    simpa [neg_mul] using this
  have hE2' : ∫ θ : ℝ in (-π)..π, Complex.exp (2 * I * θ) = 0 := by
    have := exp_int_integral 2 (by norm_num)
    simpa using this
  have hc2 : Continuous (fun θ : ℝ => Complex.exp (-(2 * I * θ))) := by fun_prop
  have hc2' : Continuous (fun θ : ℝ => Complex.exp (2 * I * θ)) := by fun_prop
  simp_rw [Qc_eq s hr]
  have i0 : IntervalIntegrable (fun _ : ℝ => (1 + (starRingEnd ℂ) s * s * (r : ℂ) ^ 4)) MeasureTheory.volume
      (-π) π := intervalIntegrable_const
  have i1 : IntervalIntegrable (fun θ : ℝ => s * (r : ℂ) ^ 2 * Complex.exp (-(2 * I * θ)))
      MeasureTheory.volume (-π) π := (continuous_const.mul hc2).intervalIntegrable _ _
  have i2 : IntervalIntegrable (fun θ : ℝ => (starRingEnd ℂ) s * (r : ℂ) ^ 2 * Complex.exp (2 * I * θ))
      MeasureTheory.volume (-π) π := (continuous_const.mul hc2').intervalIntegrable _ _
  have i3 : IntervalIntegrable (fun θ : ℝ => 2 * (r : ℂ) ^ 3 *
      Complex.exp (-((((2 : ℕ) : ℂ) + 1) * I * θ)) * κ (r * Complex.exp (-(θ * I))))
      MeasureTheory.volume (-π) π := by
    refine Continuous.intervalIntegrable ?_ _ _
    exact (hk3.const_mul (2 * (r : ℂ) ^ 3)).congr (fun θ => by ring)
  have i4 : IntervalIntegrable (fun θ : ℝ => 2 * (starRingEnd ℂ) s * (r : ℂ) ^ 5 *
      Complex.exp (-((((0 : ℕ) : ℂ) + 1) * I * θ)) * κ (r * Complex.exp (-(θ * I))))
      MeasureTheory.volume (-π) π := by
    refine Continuous.intervalIntegrable ?_ _ _
    exact (hk1.const_mul (2 * (starRingEnd ℂ) s * (r : ℂ) ^ 5)).congr
      (fun θ => by ring)
  rw [intervalIntegral.integral_add (((i0.sub i1).sub i2).sub i3) i4,
    intervalIntegral.integral_sub ((i0.sub i1).sub i2) i3, intervalIntegral.integral_sub (i0.sub i1) i2,
    intervalIntegral.integral_sub i0 i1]
  have e1 : ∫ θ : ℝ in (-π)..π, s * (r : ℂ) ^ 2 * Complex.exp (-(2 * I * θ)) = 0 := by
    rw [intervalIntegral.integral_const_mul, hE2, mul_zero]
  have e2 : ∫ θ : ℝ in (-π)..π, (starRingEnd ℂ) s * (r : ℂ) ^ 2 * Complex.exp (2 * I * θ) = 0 := by
    rw [intervalIntegral.integral_const_mul, hE2', mul_zero]
  have e3 : ∫ θ : ℝ in (-π)..π, 2 * (r : ℂ) ^ 3 * Complex.exp (-((((2 : ℕ) : ℂ) + 1) * I * θ)) *
      κ (r * Complex.exp (-(θ * I))) = 0 := by
    have : ∀ θ : ℝ, 2 * (r : ℂ) ^ 3 * Complex.exp (-((((2 : ℕ) : ℂ) + 1) * I * θ)) *
        κ (r * Complex.exp (-(θ * I))) = (2 * (r : ℂ) ^ 3) * (Complex.exp (-((((2 : ℕ) : ℂ) + 1) * I * θ)) *
        κ (r * Complex.exp (-(θ * I)))) := fun θ => by ring
    simp_rw [this]
    rw [intervalIntegral.integral_const_mul, hI3, mul_zero]
  have e4 : ∫ θ : ℝ in (-π)..π, 2 * (starRingEnd ℂ) s * (r : ℂ) ^ 5 *
      Complex.exp (-((((0 : ℕ) : ℂ) + 1) * I * θ)) * κ (r * Complex.exp (-(θ * I))) = 0 := by
    have : ∀ θ : ℝ, 2 * (starRingEnd ℂ) s * (r : ℂ) ^ 5 *
        Complex.exp (-((((0 : ℕ) : ℂ) + 1) * I * θ)) * κ (r * Complex.exp (-(θ * I))) =
        (2 * (starRingEnd ℂ) s * (r : ℂ) ^ 5) * (Complex.exp (-((((0 : ℕ) : ℂ) + 1) * I * θ)) *
        κ (r * Complex.exp (-(θ * I)))) := fun θ => by ring
    simp_rw [this]
    rw [intervalIntegral.integral_const_mul, hI1, mul_zero]
  rw [e1, e2, e3, e4, intervalIntegral.integral_const]
  simp only [sub_zero, add_zero]
  rw [Complex.real_smul]
  push_cast
  ring

end DSS.Koebe
