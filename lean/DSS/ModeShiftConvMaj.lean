import Mathlib

/-!
# The convolution lemma and a quadratic majorant (#1329)

The majorant recursions of proof/A_series_convergence.md section 4 are closed by one scalar inequality. With a, b ∈ {2, 3},

    ∑_{i + k = n} (i + 1)⁻ᵃ (k + 1)⁻ᵇ ≤ 32 (n + 1)⁻ᵐⁱⁿ⁽ᵃ'ᵇ⁾.

`conv_bound` proves it for any a, b ≥ 2 with the bound 2·2ᵇ (n+1)⁻ᵇ + 2·2ᵃ (n+1)⁻ᵃ, and `conv_class` is the case 32.
`quad_class` uses it on the simplest majorant, a nonnegative sequence with u₁ ≤ x/4 and uₙ ≤ ∑_{j=1}^{n−1} uⱼ uₙ₋ⱼ,
and shows uₙ ≤ x Kⁿ⁻¹ (n+1)⁻² for every K ≥ 32 x. The five coupled sequences of the note are not formalized.
-/

namespace DSS.ModeShiftConvMaj

open Finset

/-- Partial sums of 1/(i+1)². -/
theorem sum_inv_sq (m : ℕ) :
    ∑ i ∈ range m, (1 : ℝ) / ((i : ℝ) + 1) ^ 2 ≤ 2 - 2 / ((m : ℝ) + 1) := by
  induction m with
  | zero => norm_num
  | succ m ih =>
    rw [sum_range_succ]
    have hm : (0 : ℝ) < (m : ℝ) + 1 := by positivity
    have key : (1 : ℝ) / ((m : ℝ) + 1) ^ 2 ≤ 2 / ((m : ℝ) + 1) - 2 / (((m + 1 : ℕ) : ℝ) + 1) := by
      push_cast
      have h2 : (0 : ℝ) < (m : ℝ) + 1 + 1 := by positivity
      rw [div_sub_div _ _ hm.ne' h2.ne', div_le_div_iff₀ (by positivity) (by positivity)]
      nlinarith [sq_nonneg ((m : ℝ) + 1)]
    linarith

theorem sum_inv_pow (a : ℕ) (ha : 2 ≤ a) (m : ℕ) :
    ∑ i ∈ range m, (1 : ℝ) / ((i : ℝ) + 1) ^ a ≤ 2 := by
  have h1 : ∑ i ∈ range m, (1 : ℝ) / ((i : ℝ) + 1) ^ a ≤ ∑ i ∈ range m, (1 : ℝ) / ((i : ℝ) + 1) ^ 2 := by
    apply sum_le_sum
    intro i _
    have hi : (1 : ℝ) ≤ (i : ℝ) + 1 := by linarith [(Nat.cast_nonneg i : (0 : ℝ) ≤ i)]
    exact one_div_le_one_div_of_le (by positivity) (pow_le_pow_right₀ hi ha)
  have h2 := sum_inv_sq m
  have h3 : (0 : ℝ) ≤ 2 / ((m : ℝ) + 1) := by positivity
  linarith

/-- The pointwise split: one of the two factors sits at least half way up. -/
theorem split_term (a b : ℕ) (x y N : ℝ) (hx : 1 ≤ x) (hy : 1 ≤ y) (hN : 0 < N) (hxy : x + y = N + 1) :
    1 / (x ^ a * y ^ b) ≤ 2 ^ b / N ^ b * (1 / x ^ a) + 2 ^ a / N ^ a * (1 / y ^ b) := by
  have hxa : 0 < x ^ a := by positivity
  have hyb : 0 < y ^ b := by positivity
  have hNa : 0 < N ^ a := by positivity
  have hNb : 0 < N ^ b := by positivity
  have e1 : 1 / (x ^ a * y ^ b) = (1 / x ^ a) * (1 / y ^ b) := by rw [one_div_mul_one_div]
  have p1 : 0 ≤ 2 ^ b / N ^ b * (1 / x ^ a) := by positivity
  have p2 : 0 ≤ 2 ^ a / N ^ a * (1 / y ^ b) := by positivity
  have inv_le : ∀ (c z : ℝ) (k : ℕ), 0 < c → N ≤ 2 * z → 1 / z ^ k ≤ 2 ^ k / N ^ k := by
    intro c z k _ h
    have hz : N / 2 ≤ z := by linarith
    have hNk : 0 < (N / 2) ^ k := by positivity
    calc 1 / z ^ k ≤ 1 / (N / 2) ^ k :=
          one_div_le_one_div_of_le hNk (pow_le_pow_left₀ (by positivity) hz k)
      _ = 2 ^ k / N ^ k := by rw [div_pow, one_div_div]
  rw [e1]
  by_cases h : N ≤ 2 * y
  · have := inv_le 1 y b one_pos h
    have h0 : 0 ≤ 1 / x ^ a := by positivity
    calc (1 / x ^ a) * (1 / y ^ b) ≤ (1 / x ^ a) * (2 ^ b / N ^ b) := mul_le_mul_of_nonneg_left this h0
      _ = 2 ^ b / N ^ b * (1 / x ^ a) := by ring
      _ ≤ _ := by linarith
  · have h' : N ≤ 2 * x := by linarith
    have := inv_le 1 x a one_pos h'
    have h0 : 0 ≤ 1 / y ^ b := by positivity
    calc (1 / x ^ a) * (1 / y ^ b) ≤ (2 ^ a / N ^ a) * (1 / y ^ b) := mul_le_mul_of_nonneg_right this h0
      _ ≤ _ := by linarith

theorem conv_bound (a b : ℕ) (ha : 2 ≤ a) (hb : 2 ≤ b) (n : ℕ) :
    ∑ p ∈ antidiagonal n, (1 : ℝ) / ((((p.1 : ℝ) + 1) ^ a) * (((p.2 : ℝ) + 1) ^ b))
      ≤ 2 * 2 ^ b / ((n : ℝ) + 1) ^ b + 2 * 2 ^ a / ((n : ℝ) + 1) ^ a := by
  have hN : (0 : ℝ) < (n : ℝ) + 1 := by positivity
  have step : ∀ p ∈ antidiagonal n, (1 : ℝ) / ((((p.1 : ℝ) + 1) ^ a) * (((p.2 : ℝ) + 1) ^ b))
      ≤ 2 ^ b / ((n : ℝ) + 1) ^ b * (1 / ((p.1 : ℝ) + 1) ^ a)
        + 2 ^ a / ((n : ℝ) + 1) ^ a * (1 / ((p.2 : ℝ) + 1) ^ b) := by
    intro p hp
    have hp' : p.1 + p.2 = n := mem_antidiagonal.mp hp
    apply split_term a b _ _ _ _ _ hN
    · have : p.1 + p.2 = n := hp'
      have hc : ((p.1 : ℝ) + p.2) = n := by exact_mod_cast this
      linarith
    · linarith [(Nat.cast_nonneg p.1 : (0 : ℝ) ≤ p.1)]
    · linarith [(Nat.cast_nonneg p.2 : (0 : ℝ) ≤ p.2)]
  refine (sum_le_sum step).trans ?_
  rw [sum_add_distrib, ← mul_sum, ← mul_sum]
  have s1 : ∑ p ∈ antidiagonal n, (1 : ℝ) / ((p.1 : ℝ) + 1) ^ a ≤ 2 := by
    rw [Finset.Nat.sum_antidiagonal_eq_sum_range_succ_mk]
    exact sum_inv_pow a ha (n + 1)
  have s2 : ∑ p ∈ antidiagonal n, (1 : ℝ) / ((p.2 : ℝ) + 1) ^ b ≤ 2 := by
    rw [← Finset.Nat.sum_antidiagonal_swap]
    simp only [Prod.snd_swap]
    rw [Finset.Nat.sum_antidiagonal_eq_sum_range_succ_mk]
    exact sum_inv_pow b hb (n + 1)
  have c1 : 0 ≤ 2 ^ b / ((n : ℝ) + 1) ^ b := by positivity
  have c2 : 0 ≤ 2 ^ a / ((n : ℝ) + 1) ^ a := by positivity
  have t1 := mul_le_mul_of_nonneg_left s1 c1
  have t2 := mul_le_mul_of_nonneg_left s2 c2
  have e1 : 2 ^ b / ((n : ℝ) + 1) ^ b * 2 = 2 * 2 ^ b / ((n : ℝ) + 1) ^ b := by ring
  have e2 : 2 ^ a / ((n : ℝ) + 1) ^ a * 2 = 2 * 2 ^ a / ((n : ℝ) + 1) ^ a := by ring
  linarith

/-- The constant of the note: a, b ∈ {2, 3} give 32 (n + 1)⁻ᵐⁱⁿ. -/
theorem conv_class (a b : ℕ) (ha : 2 ≤ a) (ha' : a ≤ 3) (hb : 2 ≤ b) (hb' : b ≤ 3) (n : ℕ) :
    ∑ p ∈ antidiagonal n, (1 : ℝ) / ((((p.1 : ℝ) + 1) ^ a) * (((p.2 : ℝ) + 1) ^ b))
      ≤ 32 / ((n : ℝ) + 1) ^ (min a b) := by
  refine (conv_bound a b ha hb n).trans ?_
  have hN : (1 : ℝ) ≤ (n : ℝ) + 1 := by linarith [(Nat.cast_nonneg n : (0 : ℝ) ≤ n)]
  have pb : (2 : ℝ) ^ b ≤ 8 := by
    calc (2 : ℝ) ^ b ≤ 2 ^ 3 := pow_le_pow_right₀ (by norm_num) hb'
      _ = 8 := by norm_num
  have pa : (2 : ℝ) ^ a ≤ 8 := by
    calc (2 : ℝ) ^ a ≤ 2 ^ 3 := pow_le_pow_right₀ (by norm_num) ha'
      _ = 8 := by norm_num
  have qb : 1 / ((n : ℝ) + 1) ^ b ≤ 1 / ((n : ℝ) + 1) ^ (min a b) :=
    one_div_le_one_div_of_le (by positivity) (pow_le_pow_right₀ hN (min_le_right a b))
  have qa : 1 / ((n : ℝ) + 1) ^ a ≤ 1 / ((n : ℝ) + 1) ^ (min a b) :=
    one_div_le_one_div_of_le (by positivity) (pow_le_pow_right₀ hN (min_le_left a b))
  have u1 : 2 * 2 ^ b / ((n : ℝ) + 1) ^ b ≤ 16 / ((n : ℝ) + 1) ^ (min a b) := by
    calc 2 * 2 ^ b / ((n : ℝ) + 1) ^ b = (2 * 2 ^ b) * (1 / ((n : ℝ) + 1) ^ b) := by ring
      _ ≤ 16 * (1 / ((n : ℝ) + 1) ^ (min a b)) := by
          apply mul_le_mul (by linarith) qb (by positivity) (by norm_num)
      _ = 16 / ((n : ℝ) + 1) ^ (min a b) := by ring
  have u2 : 2 * 2 ^ a / ((n : ℝ) + 1) ^ a ≤ 16 / ((n : ℝ) + 1) ^ (min a b) := by
    calc 2 * 2 ^ a / ((n : ℝ) + 1) ^ a = (2 * 2 ^ a) * (1 / ((n : ℝ) + 1) ^ a) := by ring
      _ ≤ 16 * (1 / ((n : ℝ) + 1) ^ (min a b)) := by
          apply mul_le_mul (by linarith) qa (by positivity) (by norm_num)
      _ = 16 / ((n : ℝ) + 1) ^ (min a b) := by ring
  have : (16 : ℝ) / ((n : ℝ) + 1) ^ (min a b) + 16 / ((n : ℝ) + 1) ^ (min a b)
      = 32 / ((n : ℝ) + 1) ^ (min a b) := by ring
  linarith

/-- A nonnegative sequence with u₀ = 0, u₁ ≤ x/4 and uₙ ≤ ∑_{i+k=n} uᵢ uₖ stays under x Kⁿ⁻¹ (n+1)⁻² when 32 x ≤ K. -/
theorem quad_class (x K : ℝ) (hx : 0 ≤ x) (hK : 32 * x ≤ K) (u : ℕ → ℝ) (hu : ∀ n, 0 ≤ u n) (h0 : u 0 = 0)
    (h1 : u 1 ≤ x / 4) (hrec : ∀ n, 2 ≤ n → u n ≤ ∑ p ∈ antidiagonal n, u p.1 * u p.2) :
    ∀ n, u n ≤ x * K ^ (n - 1) / ((n : ℝ) + 1) ^ 2 := by
  have hK0 : 0 ≤ K := by linarith
  intro n
  induction n using Nat.strong_induction_on with
  | _ n ih =>
    rcases Nat.lt_or_ge n 2 with hn | hn
    · interval_cases n
      · simp [h0]; positivity
      · norm_num; linarith
    · obtain ⟨m, rfl⟩ : ∃ m, n = m + 2 := ⟨n - 2, by omega⟩
      have hN : (0 : ℝ) < ((m + 2 : ℕ) : ℝ) + 1 := by positivity
      have pt : ∀ p ∈ antidiagonal (m + 2), u p.1 * u p.2
          ≤ x ^ 2 * K ^ m * (1 / ((((p.1 : ℝ) + 1) ^ 2) * (((p.2 : ℝ) + 1) ^ 2))) := by
        intro p hp
        have hp' : p.1 + p.2 = m + 2 := mem_antidiagonal.mp hp
        have hpos : 0 ≤ x ^ 2 * K ^ m * (1 / ((((p.1 : ℝ) + 1) ^ 2) * (((p.2 : ℝ) + 1) ^ 2))) := by positivity
        rcases Nat.eq_zero_or_pos p.1 with h | h
        · have hz : u p.1 = 0 := by rw [h, h0]
          rw [hz, zero_mul]; exact hpos
        rcases Nat.eq_zero_or_pos p.2 with h' | h'
        · have hz : u p.2 = 0 := by rw [h', h0]
          rw [hz, mul_zero]; exact hpos
        have i1 := ih p.1 (by omega)
        have i2 := ih p.2 (by omega)
        obtain ⟨i, hi⟩ : ∃ i, p.1 = i + 1 := ⟨p.1 - 1, by omega⟩
        obtain ⟨k, hk⟩ : ∃ k, p.2 = k + 1 := ⟨p.2 - 1, by omega⟩
        have hik : i + k = m := by omega
        rw [hi] at i1 ⊢
        rw [hk] at i2 ⊢
        simp only [Nat.add_sub_cancel] at i1 i2
        have a1 : 0 < ((i + 1 : ℕ) : ℝ) + 1 := by positivity
        have a2 : 0 < ((k + 1 : ℕ) : ℝ) + 1 := by positivity
        calc u (i + 1) * u (k + 1) ≤ (x * K ^ i / (((i + 1 : ℕ) : ℝ) + 1) ^ 2) * (x * K ^ k / (((k + 1 : ℕ) : ℝ) + 1) ^ 2) :=
              mul_le_mul i1 i2 (hu _) (by positivity)
          _ = x ^ 2 * K ^ (i + k) * (1 / ((((i + 1 : ℕ) : ℝ) + 1) ^ 2 * (((k + 1 : ℕ) : ℝ) + 1) ^ 2)) := by
              rw [pow_add]; field_simp
          _ = _ := by rw [hik]
      have hs : ∑ p ∈ antidiagonal (m + 2), u p.1 * u p.2
          ≤ x ^ 2 * K ^ m * (32 / (((m + 2 : ℕ) : ℝ) + 1) ^ 2) := by
        calc ∑ p ∈ antidiagonal (m + 2), u p.1 * u p.2
            ≤ ∑ p ∈ antidiagonal (m + 2), x ^ 2 * K ^ m * (1 / ((((p.1 : ℝ) + 1) ^ 2) * (((p.2 : ℝ) + 1) ^ 2))) :=
              sum_le_sum pt
          _ = x ^ 2 * K ^ m * ∑ p ∈ antidiagonal (m + 2), (1 / ((((p.1 : ℝ) + 1) ^ 2) * (((p.2 : ℝ) + 1) ^ 2))) := by
              rw [← mul_sum]
          _ ≤ x ^ 2 * K ^ m * (32 / (((m + 2 : ℕ) : ℝ) + 1) ^ 2) := by
              apply mul_le_mul_of_nonneg_left _ (by positivity)
              have := conv_class 2 2 le_rfl (by norm_num) le_rfl (by norm_num) (m + 2)
              simpa using this
      refine (hrec (m + 2) (by omega)).trans (hs.trans ?_)
      have e : m + 2 - 1 = m + 1 := by omega
      rw [e, pow_succ]
      have hxK : x ^ 2 * K ^ m * 32 ≤ x * (K ^ m * K) := by
        have h32 : x * 32 ≤ K := by linarith
        have hKm : 0 ≤ K ^ m := by positivity
        nlinarith [mul_le_mul_of_nonneg_left h32 (mul_nonneg hx hKm)]
      calc x ^ 2 * K ^ m * (32 / (((m + 2 : ℕ) : ℝ) + 1) ^ 2) = (x ^ 2 * K ^ m * 32) / (((m + 2 : ℕ) : ℝ) + 1) ^ 2 := by ring
        _ ≤ x * (K ^ m * K) / (((m + 2 : ℕ) : ℝ) + 1) ^ 2 := by
            apply div_le_div_of_nonneg_right hxK (by positivity)

end DSS.ModeShiftConvMaj
