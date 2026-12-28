import Mathlib.Analysis.Calculus.SmoothSeries
import Mathlib.Analysis.Normed.Module.Multilinear.Basic
import Mathlib.Analysis.SpecificLimits.Normed

/-!
# The sharper bound of the second derivative (`nk_point.py` `curvature`, `grow`, `slope`; #1329, leancurv2, rows 118 and on)

`NKHypCurv.lean` (row 102) bounds the second derivative by Cauchy's estimate, `C = 4M/(r₂ − r)²`. The program takes instead a majorant `S(t) = Σ sₖ tᵏ`, `sₖ ≥ 0`, of the map
`X′K(x₀ + h)` and `C = 2 (S(t) − S(0) − t S′(0))/(t − r)²` (proof/A_all.md section 6, "Second derivative").

* `curv_scalar` (item 1): for `sₖ ≥ 0`, `0 ≤ r < t` and `Σ sₖ tᵏ` summable, `Σ k(k−1) sₖ r^(k−2) ≤ 2 (S(t) − s₀ − t s₁)/(t − r)²`; `curv_scalar_bound` with an upper bound for `S(t)`,
  lower bounds for `s₀`, `s₁`, and any `C` at least the right side (the program's arithmetic).
-/

namespace DSS.NKMajorant

open Finset

theorem two_mul_choose_two (m : ℕ) : (2 : ℝ) * ((m + 2).choose 2 : ℕ) = (m + 2) * (m + 1) := by
  have h : ((m + 2).choose 2) * 2 = (m + 2) * (m + 1) := by
    rw [Nat.choose_two_right]
    exact Nat.div_mul_cancel (by simpa [Nat.add_assoc] using (Nat.even_mul_succ_self (m + 1)).two_dvd.trans (by simp [Nat.mul_comm]))
  exact_mod_cast (by omega : 2 * ((m + 2).choose 2) = (m + 2) * (m + 1)) |>.trans (by simp)

theorem term_le {r t : ℝ} (hr : 0 ≤ r) (hrt : r < t) (k : ℕ) :
    (k : ℝ) * ((k : ℝ) - 1) * r ^ (k - 2) * (t - r) ^ 2 ≤ 2 * t ^ k := by
  have ht : 0 ≤ t := hr.trans hrt.le
  rcases k with _ | _ | m
  · simp
  · simp; positivity
  · have hb := add_pow (t - r) r (m + 2)
    have hsub : t - r + r = t := by ring
    rw [hsub] at hb
    have h2 : (t - r) ^ 2 * r ^ (m + 2 - 2) * ((m + 2).choose 2 : ℕ) ≤ t ^ (m + 2) := by
      rw [hb]
      refine Finset.single_le_sum (f := fun j => (t - r) ^ j * r ^ (m + 2 - j) * (((m + 2).choose j : ℕ) : ℝ)) (fun j _ => ?_) (Finset.mem_range.2 (by omega))
      have : 0 ≤ t - r := by linarith
      positivity
    have h3 := two_mul_choose_two m
    have e : m + 2 - 2 = m := by omega
    rw [e] at h2
    show ((m + 2 : ℕ) : ℝ) * (((m + 2 : ℕ) : ℝ) - 1) * r ^ (m + 2 - 2) * (t - r) ^ 2 ≤ 2 * t ^ (m + 2)
    rw [e]
    push_cast
    have h4 : (↑m + 2) * (↑m + 2 - 1) * r ^ m * (t - r) ^ 2 = 2 * (((t - r) ^ 2 * r ^ m * ((m + 2).choose 2 : ℕ))) := by
      have : ((m : ℝ) + 2 - 1) = m + 1 := by ring
      rw [this]; linear_combination (-(r ^ m * (t - r) ^ 2)) * h3
    rw [h4]; linarith


theorem sec_summable {s : ℕ → ℝ} (hs : ∀ k, 0 ≤ s k) {r t : ℝ} (hr : 0 ≤ r) (hrt : r < t)
    (hsum : Summable (fun k => s k * t ^ k)) :
    Summable (fun k : ℕ => (k : ℝ) * ((k : ℝ) - 1) * s k * r ^ (k - 2)) := by
  have hd : 0 < (t - r) ^ 2 := by have : 0 < t - r := by linarith
                                  positivity
  refine Summable.of_nonneg_of_le (fun k => ?_) (fun k => ?_) ((hsum.mul_left (2 / (t - r) ^ 2)))
  · rcases k with _ | _ | m
    · simp
    · simp
    · have : (0 : ℝ) ≤ (m + 1 + 1 : ℕ) * (((m + 1 + 1 : ℕ) : ℝ) - 1) := by push_cast; nlinarith
      exact mul_nonneg (mul_nonneg this (hs _)) (pow_nonneg hr _)
  · have h1 := term_le hr hrt k
    have h2 := hs k
    rw [show 2 / (t - r) ^ 2 * (s k * t ^ k) = (2 * t ^ k) * s k / (t - r) ^ 2 by ring, le_div_iff₀ hd]
    nlinarith [mul_le_mul_of_nonneg_left h1 h2]

theorem curv_scalar {s : ℕ → ℝ} (hs : ∀ k, 0 ≤ s k) {r t : ℝ} (hr : 0 ≤ r) (hrt : r < t)
    (hsum : Summable (fun k => s k * t ^ k)) :
    ∑' k : ℕ, (k : ℝ) * ((k : ℝ) - 1) * s k * r ^ (k - 2) ≤
      2 * ((∑' k : ℕ, s k * t ^ k) - s 0 - t * s 1) / (t - r) ^ 2 := by
  have hd : 0 < (t - r) ^ 2 := by have : 0 < t - r := by linarith
                                  positivity
  have hsa := sec_summable hs hr hrt hsum
  set a : ℕ → ℝ := fun k => (k : ℝ) * ((k : ℝ) - 1) * s k * r ^ (k - 2) with ha
  have h1 : ∑' k, a k = ∑' k, a (k + 2) := by
    have := hsa.sum_add_tsum_nat_add 2
    rw [← this]; simp [ha, Finset.sum_range_succ]
  have h2 : ∑' k, s k * t ^ k = s 0 + t * s 1 + ∑' k, s (k + 2) * t ^ (k + 2) := by
    have := hsum.sum_add_tsum_nat_add 2
    rw [← this]; simp [Finset.sum_range_succ]; ring
  have hsh : Summable (fun k => s (k + 2) * t ^ (k + 2)) := (summable_nat_add_iff 2).2 hsum
  have h3 : ∑' k, a (k + 2) ≤ ∑' k, (2 / (t - r) ^ 2) * (s (k + 2) * t ^ (k + 2)) := by
    refine Summable.tsum_le_tsum (fun k => ?_) ((summable_nat_add_iff 2).2 hsa) (hsh.mul_left _)
    have h1 := term_le hr hrt (k + 2)
    have h2 := hs (k + 2)
    simp only [ha]
    rw [show 2 / (t - r) ^ 2 * (s (k + 2) * t ^ (k + 2)) = (2 * t ^ (k + 2)) * s (k + 2) / (t - r) ^ 2 by ring, le_div_iff₀ hd]
    nlinarith [mul_le_mul_of_nonneg_left h1 h2]
  rw [h1, tsum_mul_left] at *
  rw [h2]
  calc ∑' k, a (k + 2) ≤ 2 / (t - r) ^ 2 * ∑' k, s (k + 2) * t ^ (k + 2) := h3
    _ = _ := by ring


theorem curv_scalar_bound {s : ℕ → ℝ} (hs : ∀ k, 0 ≤ s k) {r t : ℝ} (hr : 0 ≤ r) (hrt : r < t)
    (hsum : Summable (fun k => s k * t ^ k)) {Sup s0 s1 C : ℝ} (hS : ∑' k : ℕ, s k * t ^ k ≤ Sup) (h0 : s0 ≤ s 0)
    (h1 : s1 ≤ s 1) (hC : 2 * (Sup - s0 - t * s1) / (t - r) ^ 2 ≤ C) :
    ∑' k : ℕ, (k : ℝ) * ((k : ℝ) - 1) * s k * r ^ (k - 2) ≤ C := by
  have ht : 0 ≤ t := hr.trans hrt.le
  have hd : 0 < (t - r) ^ 2 := by have : 0 < t - r := by linarith
                                  positivity
  refine (curv_scalar hs hr hrt hsum).trans (le_trans ?_ hC)
  refine div_le_div_of_nonneg_right ?_ hd.le
  nlinarith [mul_le_mul_of_nonneg_left h1 ht]

end DSS.NKMajorant
