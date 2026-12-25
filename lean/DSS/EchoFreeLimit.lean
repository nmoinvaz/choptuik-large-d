import Mathlib.RingTheory.PowerSeries.Derivative
import Mathlib.Analysis.Analytic.OfScalars
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import DSS.EchoFreeSRec

/-!
# The limit equation's coefficients in Theorem A (notes/NO_ECHO_LARGE_D.md, Step 5, Lemma 2, item 2)

proof/FORMAL.md row 59; #1329, part 3.

With x = −1/(4ω) and F = 1 + f the limit equation (T) of Step 5 reads F = 1 + x F² (F + 4 x F_x). Its formal
solution F = Σ c_k x^k has c₀ = 1 and, for k ≥ 1, c_k = Σ_{i+j+l = k−1} c_i c_j (4l + 1) c_l (the note's
recursion). Here `c` is that recursion, over ℕ.

* `c_series_eq`: `F = mk c` satisfies F = 1 + X F² (F + 4 X F') as formal power series over ℚ (the note's equation;
  the substitution x = −1/(4ω) that turns (T) into this form is the note's algebra and is not in Lean).
* `c_ge`: c_k ≥ (4k − 3) c_(k−1) for k ≥ 1 (written `(4 * k + 1) * c k ≤ c (k + 1)`).
* `c_pos`: every c_k is positive. `factorial_le_c`: k! ≤ c_k.
* `radius_eq_zero`: the power series Σ c_k x^k over ℝ has radius of convergence 0, so it converges for no x ≠ 0.

`c` is defined with the generic prefix recursion `seqG` of `EchoFreeSRec.lean`, shifted by one index.
-/

namespace DSS.EchoFreeLimit

open Finset DSS.EchoFreeS

/-- The recursion over shifted indices (index j stands for c_(j−1)). -/
def Fc (f : ℕ → ℕ) (j : ℕ) : ℕ :=
  if j = 0 then 0 else if j = 1 then 1 else
    ∑ p ∈ antidiagonal (j - 2), (∑ q ∈ antidiagonal p.1, f (q.1 + 1) * f (q.2 + 1)) *
      ((4 * p.2 + 1) * f (p.2 + 1))

theorem Fc_congr (f g : ℕ → ℕ) (j : ℕ) (h : ∀ i < j, f i = g i) : Fc f j = Fc g j := by
  unfold Fc
  split_ifs with h0 h1
  · rfl
  · rfl
  · refine Finset.sum_congr rfl fun p hp => ?_
    rw [mem_antidiagonal] at hp
    have e1 : ∀ q ∈ antidiagonal p.1, f (q.1 + 1) * f (q.2 + 1) = g (q.1 + 1) * g (q.2 + 1) := by
      intro q hq
      rw [mem_antidiagonal] at hq
      rw [h _ (by omega), h _ (by omega)]
    rw [Finset.sum_congr rfl e1, h (p.2 + 1) (by omega)]

/-- The note's recursion: c₀ = 1, c_(k+1) = Σ_{i+j+l = k} c_i c_j (4l + 1) c_l, summed as (i + j, l) over the
antidiagonal of k and (i, j) over the antidiagonal of i + j. -/
def c (k : ℕ) : ℕ := seqG Fc (k + 1)

theorem c_zero : c 0 = 1 := by
  have := seqG_succ Fc Fc_congr 0
  simpa [c, Fc] using this

theorem c_succ (k : ℕ) :
    c (k + 1) = ∑ p ∈ antidiagonal k, (∑ q ∈ antidiagonal p.1, c q.1 * c q.2) * ((4 * p.2 + 1) * c p.2) := by
  have := seqG_succ Fc Fc_congr (k + 1)
  unfold c
  rw [this]
  unfold Fc
  rw [ite_eq_right (by omega), ite_eq_right (by omega)]
  have e : k + 1 + 1 - 2 = k := by omega
  rw [e]

theorem c_one : c 1 = 1 := by
  rw [c_succ]; simp [c_zero]

theorem c_pos (k : ℕ) : 0 < c k := by
  induction k using Nat.strong_induction_on with
  | _ k ih =>
    cases k with
    | zero => simp [c_zero]
    | succ k =>
      rw [c_succ]
      refine Finset.sum_pos' (fun _ _ => Nat.zero_le _) ⟨(0, k), by simp, ?_⟩
      have hk : 0 < c k := ih k (by omega)
      simp [c_zero]
      positivity

/-- c_k ≥ (4k − 3) c_(k−1), for k ≥ 1 written with k + 1 in place of k. -/
theorem c_ge (k : ℕ) : (4 * k + 1) * c k ≤ c (k + 1) := by
  rw [c_succ]
  have hmem : ((0, k) : ℕ × ℕ) ∈ antidiagonal k := by simp
  calc (4 * k + 1) * c k
      = (∑ q ∈ antidiagonal (0 : ℕ), c q.1 * c q.2) * ((4 * (0, k).2 + 1) * c (0, k).2) := by
        simp [c_zero]
    _ ≤ ∑ p ∈ antidiagonal k, (∑ q ∈ antidiagonal p.1, c q.1 * c q.2) * ((4 * p.2 + 1) * c p.2) :=
        Finset.single_le_sum (f := fun p : ℕ × ℕ =>
          (∑ q ∈ antidiagonal p.1, c q.1 * c q.2) * ((4 * p.2 + 1) * c p.2))
          (fun _ _ => Nat.zero_le _) hmem

theorem factorial_le_c (k : ℕ) : k.factorial ≤ c k := by
  induction k with
  | zero => simp [c_zero]
  | succ k ih =>
    calc (k + 1).factorial = (k + 1) * k.factorial := Nat.factorial_succ k
      _ ≤ (4 * k + 1) * c k := Nat.mul_le_mul (by omega) ih
      _ ≤ c (k + 1) := c_ge k

/-- The formal series F = Σ c_k x^k over ℚ. -/
noncomputable def F : PowerSeries ℚ := PowerSeries.mk fun k => (c k : ℚ)

open PowerSeries in
theorem coeff_X_mul_derivative (l : ℕ) : coeff l (X * derivative F) = (l : ℚ) * c l := by
  cases l with
  | zero => simp
  | succ l =>
    rw [coeff_succ_X_mul, coeff_derivative]
    simp [F]
    ring

open PowerSeries in
/-- F = 1 + X F² (F + 4 X F'), the note's equation (T) in x = −1/(4ω) and F = 1 + f. -/
theorem c_series_eq :
    F = 1 + PowerSeries.X * F ^ 2 * (F + 4 * PowerSeries.X * derivative F) := by
  ext k
  cases k with
  | zero => simp [F, c_zero, coeff_zero_eq_constantCoeff]
  | succ k =>
    have h1 : coeff (k + 1) (1 : PowerSeries ℚ) = 0 := by simp
    rw [map_add, h1, zero_add, mul_assoc, coeff_succ_X_mul]
    have hG : ∀ l, coeff l (F + 4 * X * derivative F) = (4 * (l : ℚ) + 1) * c l := by
      intro l
      rw [mul_assoc, map_add]
      have : coeff l (4 * (X * derivative F)) = 4 * ((l : ℚ) * c l) := by
        rw [← map_ofNat (PowerSeries.C (R := ℚ)) 4, coeff_C_mul, coeff_X_mul_derivative]
      rw [this]
      simp only [F, coeff_mk]
      ring
    have hF : ∀ m, coeff m F = (c m : ℚ) := fun m => by simp [F]
    rw [hF, coeff_mul, c_succ]
    push_cast
    refine Finset.sum_congr rfl fun p _ => ?_
    rw [pow_two, coeff_mul, hG]
    simp only [hF]

/-- Every coefficient is positive and the series diverges at every x ≠ 0 (zero radius of convergence). -/
theorem radius_eq_zero : (FormalMultilinearSeries.ofScalars ℝ (fun k => (c k : ℝ))).radius = 0 := by
  apply FormalMultilinearSeries.ofScalars_radius_eq_zero_of_tendsto
  refine Filter.tendsto_atTop_mono (fun n => ?_) tendsto_natCast_atTop_atTop
  have h1 : (0 : ℝ) < c n := by exact_mod_cast c_pos n
  have h2 : ((4 * n + 1 : ℕ) : ℝ) * c n ≤ c (n + 1) := by exact_mod_cast c_ge n
  rw [Real.norm_of_nonneg (by positivity), Real.norm_of_nonneg (by positivity), le_div_iff₀ h1]
  push_cast at h2
  nlinarith [Nat.cast_nonneg (α := ℝ) n]

end DSS.EchoFreeLimit
