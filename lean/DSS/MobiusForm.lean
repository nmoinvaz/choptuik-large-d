import DSS.FactoredGundlach

/-!
# The phase S0 at c = 1 and its Möbius form (notes/FACTORED_FORM_S.md; #1130)

S0 = −ln x + ln(1 − x²)/2 on 0 < x < 1 is the fast root's phase at c = 1 (S0' = 1/(x (x² − 1)), the `S0d` of
`DSS.FactoredGundlach`), and the fast factor is E = e^{n S0} = x^{−n} (1 − x²)^{n/2}. In the Möbius variable t,
x² = z = (1 − t)/(1 + a t), the factor is E = ((1 + a) t/(1 − t))^{n/2}. Powers with a real exponent are `Real.rpow`,
and n is any real number.

Each identity has a control: a mutated statement shown false at one rational point.
-/

namespace DSS.MobiusForm

open DSS.FactoredGundlach

noncomputable section

/-- The phase S0 = −ln x + ln(1 − x²)/2. -/
def S0 (x : ℝ) : ℝ := -Real.log x + Real.log (1 - x ^ 2) / 2

/-- S0 has derivative S0' = 1/(x (x² − 1)) on 0 < x < 1. Replaces `derive_s.py` check 4's S0'. -/
theorem hasDerivAt_S0 {x : ℝ} (hx0 : 0 < x) (hx1 : x < 1) : HasDerivAt S0 (S0d x) x := by
  have h1x : 1 - x ^ 2 ≠ 0 := by nlinarith
  have h1 := (Real.hasDerivAt_log hx0.ne').neg
  have h2 := (((hasDerivAt_id' x).fun_pow 2).const_sub 1).log h1x |>.div_const 2
  have hd : x ^ 2 - 1 ≠ 0 := by nlinarith
  convert h1.fun_add h2 using 1
  · rfl
  rw [S0d]
  field_simp
  ring

/-- The fast factor E = e^{n S0} has x-derivative E λ, λ = n S0' = n/(x (x² − 1)), on 0 < x < 1: the E_x that
`DSS.FactoredGundlach.hasDerivAt_rowGp` assumes. -/
theorem hasDerivAt_E {x : ℝ} (hx0 : 0 < x) (hx1 : x < 1) (n : ℝ) :
    HasDerivAt (fun y => Real.exp (n * S0 y)) (Real.exp (n * S0 x) * (n * S0d x)) x :=
  ((hasDerivAt_S0 hx0 hx1).const_mul n).exp

/-- e^{n S0} = x^{−n} (1 − x²)^{n/2} on 0 < x < 1. -/
theorem exp_nS0 {x : ℝ} (hx0 : 0 < x) (hx1 : x < 1) (n : ℝ) :
    Real.exp (n * S0 x) = x ^ (-n) * (1 - x ^ 2) ^ (n / 2) := by
  have h1x : 0 < 1 - x ^ 2 := by nlinarith
  rw [Real.rpow_def_of_pos hx0, Real.rpow_def_of_pos h1x, ← Real.exp_add, S0]
  ring_nf

/-- **Möbius form.** For a > −1, 0 < t < 1 and x > 0 with x² = (1 − t)/(1 + a t),
x^{−n} (1 − x²)^{n/2} = ((1 + a) t/(1 − t))^{n/2} for every real n. Replaces `derive_s.py` check 4's Möbius map
((1 − z)/z = (1 + a) t/(1 − t)). -/
theorem mobius_form (a t x n : ℝ) (ha : -1 < a) (ht0 : 0 < t) (ht1 : t < 1) (hx : 0 < x)
    (hz : x ^ 2 = (1 - t) / (1 + a * t)) :
    x ^ (-n) * (1 - x ^ 2) ^ (n / 2) = ((1 + a) * t / (1 - t)) ^ (n / 2) := by
  have hat : 0 < 1 + a * t := by nlinarith
  have h1t : (1 - t) ≠ 0 := by linarith
  have h1 : 0 < 1 - x ^ 2 := by
    rw [hz, sub_pos, div_lt_one hat]
    nlinarith
  have hx2 : x ^ 2 ≠ 0 := pow_ne_zero 2 hx.ne'
  have key : (1 - x ^ 2) / x ^ 2 = (1 + a) * t / (1 - t) := by
    have hz' : x ^ 2 * (1 + a * t) = 1 - t := by rw [hz, div_mul_cancel₀ _ hat.ne']
    rw [div_eq_div_iff hx2 h1t]
    linear_combination (-1 : ℝ) * hz'
  have e1 : x ^ (-n) = ((x ^ 2) ^ (n / 2))⁻¹ := by
    rw [← Real.rpow_neg (sq_nonneg x), ← Real.rpow_natCast, ← Real.rpow_mul hx.le]
    congr 1
    push_cast
    ring
  rw [e1, inv_mul_eq_div, ← Real.div_rpow h1.le (sq_nonneg x), key]

/-- With the Möbius map, the fast factor is E = e^{n S0} = ((1 + a) t/(1 − t))^{n/2}. Replaces `derive_s.py` check
4's E. -/
theorem exp_nS0_mobius (a t x n : ℝ) (ha : -1 < a) (ht0 : 0 < t) (ht1 : t < 1) (hx : 0 < x)
    (hz : x ^ 2 = (1 - t) / (1 + a * t)) :
    Real.exp (n * S0 x) = ((1 + a) * t / (1 - t)) ^ (n / 2) := by
  have hat : 0 < 1 + a * t := by nlinarith
  have hx1 : x < 1 := by
    have : x ^ 2 < 1 := by
      rw [hz, div_lt_one hat]
      nlinarith
    nlinarith
  rw [exp_nS0 hx hx1, mobius_form a t x n ha ht0 ht1 hx hz]

/-! ## Controls: each mutated statement is false at one rational point -/

/-- Control of `mobius_form` (`derive_s.py --mutate=4`): with z = (1 − t)/(1 − a t) the identity fails at a = 1/2,
t = 6/7, x = 1/2, n = 2 (x² = 1/4 = z; left side 3, right side 9). -/
theorem mobius_form_control :
    ¬ ∀ a t x n : ℝ, -1 < a → 0 < t → t < 1 → 0 < x → x ^ 2 = (1 - t) / (1 - a * t) →
      x ^ (-n) * (1 - x ^ 2) ^ (n / 2) = ((1 + a) * t / (1 - t)) ^ (n / 2) := by
  intro h
  have := h (1 / 2) (6 / 7) (1 / 2) 2 (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
  rw [Real.rpow_neg (by norm_num), Real.rpow_two] at this
  norm_num at this

/-- Control of `hasDerivAt_S0`: S0' is not 1/(x (x² + 1)) (at x = 1/2 the two differ: −8/3 against 8/5). -/
theorem hasDerivAt_S0_control : ¬ ∀ x : ℝ, 0 < x → x < 1 → HasDerivAt S0 (1 / (x * (x ^ 2 + 1))) x := by
  intro h
  have h1 := h (1 / 2) (by norm_num) (by norm_num)
  have h2 := hasDerivAt_S0 (x := 1 / 2) (by norm_num) (by norm_num)
  have := h1.unique h2
  norm_num [S0d] at this

/-- Control of `hasDerivAt_E`: without the factor n the derivative is wrong at n = 2, x = 1/2 (E S0' against
2 E S0', S0'(1/2) = −8/3). -/
theorem hasDerivAt_E_control :
    ¬ ∀ x n : ℝ, 0 < x → x < 1 → HasDerivAt (fun y => Real.exp (n * S0 y)) (Real.exp (n * S0 x) * S0d x) x := by
  intro h
  have := (h (1 / 2) 2 (by norm_num) (by norm_num)).unique (hasDerivAt_E (x := 1 / 2) (by norm_num) (by norm_num) 2)
  norm_num [S0d] at this

end

end DSS.MobiusForm
