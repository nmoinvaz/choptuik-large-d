import Mathlib

/-!
# Theorem 1 of notes/NEW_MATH.md, step 4: the signs of R_k at n < 4 (proof/FORMAL.md row 55; #1329)

Smooth solutions without an echo, n = D − 2 real, 1 < n < 4, N the real parameter of the note (N = n / (2 (1 − Q))),
κ = 2N/n − 1. The slow curve ψ = Σ a_j w^j at the light cone has (S7)

* a_1 = N/(N − 1),
* 2 (N − j) a_j = R_j for j ≥ 2, where R_j = (j − 1 − 2N) a_(j−1) + κ [w^j] (w + ψ)² ψ′.

`tt a i` is the coefficient of w^i in w + ψ, `sq2 a m` that of (w + ψ)², `cub a j` that of (w + ψ)² ψ′ (sums over the
indices that occur, so that only a_i with i < j enter), `Rj` is R_j, and `echoA n N` is the sequence a_j (a_0 = 0) that
the recursion defines, built one index at a time (`P`).

* `echoR_pos`: for every real n with 1 < n < 4 and every whole k with k > 1 and k > 2/(4 − n), R_k > 0 at N = k.
* `echoA_pos`: for 1 < N and κ t² > 2N − 1 (t = (2N − 1)/(N − 1), S6) all a_j with 1 ≤ j < N are positive; this is the
  induction of step 4, with the inequality R_j ≥ 2N (j − 2) a_(j−1) (`Rj_pos`).
* `S6`: κ t² − (2N − 1) = N (2N − 1) ((4 − n) N − 2) / (n (N − 1)²) as an identity.
* `echoA_spec`: `echoA` satisfies (S7): a_0 = 0, a_1 = N/(N − 1), and 2 (N − j) a_j = R_j for N ≠ j, j ≥ 2.

(S7) as the recursion of the formal slow curve of the plane system is `coeff_ser` in `DSS/EchoFreeAlgebra.lean`; that
this curve is the one the node's analytic coordinates see is part of the hypothesis of `DSS/EchoFreeZero.lean`. Controls:
R_2 = −6 at n = 4, R_2 = 0 at n = 3, k = 2 = 2/(4 − n) (the strict inequality is needed), (S7) false at j = N, and
(S6) with the wrong sign (`echoR_control_n4`, `echoR_control_edge`, `echoA_spec_control`, `S6_control`).
-/

namespace DSS.EchoFreeSigns

open Finset

noncomputable section

/-- Coefficient of w^i in w + ψ, for ψ = Σ a_i w^i. -/
def tt (a : ℕ → ℝ) (i : ℕ) : ℝ := a i + if i = 1 then 1 else 0

/-- Coefficient of w^m in (w + ψ)². -/
def sq2 (a : ℕ → ℝ) (m : ℕ) : ℝ := ∑ i ∈ Ioo 0 m, tt a i * tt a (m - i)

/-- Coefficient of w^j in (w + ψ)² ψ′, over m = 2, …, j (the lowest power of (w + ψ)² is w²). -/
def cub (a : ℕ → ℝ) (j : ℕ) : ℝ := ∑ m ∈ Icc 2 j, sq2 a m * (((j - m + 1 : ℕ) : ℝ) * a (j - m + 1))

/-- κ = 2N/n − 1. -/
def kap (n N : ℝ) : ℝ := 2 * N / n - 1

/-- R_j of (S7). -/
def Rj (n N : ℝ) (a : ℕ → ℝ) (j : ℕ) : ℝ := ((j : ℝ) - 1 - 2 * N) * a (j - 1) + kap n N * cub a j

/-- One step of the recursion: a_0 = 0, a_1 = N/(N − 1), a_j = R_j / (2 (N − j)). -/
def stepA (n N : ℝ) (a : ℕ → ℝ) : ℕ → ℝ
  | 0 => 0
  | 1 => N / (N - 1)
  | (j + 2) => Rj n N a (j + 2) / (2 * (N - ((j + 2 : ℕ) : ℝ)))

/-- The sequences built one index at a time: `P j` holds a_1, …, a_j and zeros after. -/
def P (n N : ℝ) : ℕ → ℕ → ℝ
  | 0 => fun _ => 0
  | (j + 1) => Function.update (P n N j) (j + 1) (stepA n N (P n N j) (j + 1))

/-- The coefficients a_j of the slow curve ψ = Σ a_j w^j. -/
def echoA (n N : ℝ) (j : ℕ) : ℝ := P n N j j

/-! ### The recursion is well defined: the step reads only indices below j. -/

theorem tt_congr {a b : ℕ → ℝ} {i : ℕ} (h : a i = b i) : tt a i = tt b i := by simp [tt, h]

theorem sq2_congr {a b : ℕ → ℝ} {m : ℕ} (h : ∀ i, i < m → a i = b i) : sq2 a m = sq2 b m := by
  unfold sq2
  refine sum_congr rfl fun i hi => ?_
  rw [mem_Ioo] at hi
  rw [tt_congr (h i hi.2), tt_congr (h (m - i) (by omega))]

theorem cub_congr {a b : ℕ → ℝ} {j : ℕ} (h : ∀ i, i < j → a i = b i) : cub a j = cub b j := by
  unfold cub
  refine sum_congr rfl fun m hm => ?_
  rw [mem_Icc] at hm
  rw [sq2_congr (fun i hi => h i (by omega)), h (j - m + 1) (by omega)]

theorem Rj_congr {n N : ℝ} {a b : ℕ → ℝ} {j : ℕ} (hj : 1 ≤ j) (h : ∀ i, i < j → a i = b i) :
    Rj n N a j = Rj n N b j := by
  unfold Rj
  rw [h (j - 1) (by omega), cub_congr h]

theorem stepA_congr {n N : ℝ} {a b : ℕ → ℝ} {j : ℕ} (h : ∀ i, i < j → a i = b i) :
    stepA n N a j = stepA n N b j := by
  match j with
  | 0 => rfl
  | 1 => rfl
  | j + 2 => simp only [stepA]; rw [Rj_congr (by omega) h]

theorem P_of_lt (n N : ℝ) {j i : ℕ} (h : j < i) : P n N j i = 0 := by
  induction j with
  | zero => rfl
  | succ j ih => simp [P, Function.update_of_ne (by omega : i ≠ j + 1), ih (by omega)]

theorem P_of_le (n N : ℝ) : ∀ {j i : ℕ}, i ≤ j → P n N j i = echoA n N i := by
  intro j
  induction j with
  | zero => intro i hi; obtain rfl : i = 0 := by omega
            rfl
  | succ j ih =>
    intro i hi
    by_cases h : i = j + 1
    · subst h; simp [echoA, P]
    · simp only [P, Function.update_of_ne h]; exact ih (by omega)

theorem echoA_zero (n N : ℝ) : echoA n N 0 = 0 := rfl

theorem echoA_eq_step (n N : ℝ) (j : ℕ) : echoA n N (j + 1) = stepA n N (echoA n N) (j + 1) := by
  simp only [echoA, P, Function.update_self]
  exact stepA_congr fun i hi => P_of_le n N (by omega)

theorem echoA_one (n N : ℝ) : echoA n N 1 = N / (N - 1) := by
  rw [echoA_eq_step]; rfl

theorem echoA_spec (n N : ℝ) {j : ℕ} (hj : 2 ≤ j) (hN : N ≠ j) :
    2 * (N - j) * echoA n N j = Rj n N (echoA n N) j := by
  obtain ⟨i, rfl⟩ : ∃ i, j = i + 2 := ⟨j - 2, by omega⟩
  rw [show i + 2 = (i + 1) + 1 from rfl, echoA_eq_step]
  simp only [stepA]
  have : (2 * (N - ((i + 2 : ℕ) : ℝ))) ≠ 0 := mul_ne_zero two_ne_zero (sub_ne_zero.2 hN)
  rw [mul_div_cancel₀ _ this]

/-! ### S6 -/

/-- (S6): κ t² − (2N − 1) in closed form, t = (2N − 1)/(N − 1). -/
theorem S6 {n N : ℝ} (hn : n ≠ 0) (hN : N ≠ 1) :
    kap n N * ((2 * N - 1) / (N - 1)) ^ 2 - (2 * N - 1) =
      N * (2 * N - 1) * ((4 - n) * N - 2) / (n * (N - 1) ^ 2) := by
  have : N - 1 ≠ 0 := sub_ne_zero.2 hN
  unfold kap
  field_simp
  ring

/-! ### The induction -/

/-- The lower bound of step 4: with a_0 = 0, a_1 = N/(N − 1) > 0, κ ≥ 0, all a_i > 0 for 1 ≤ i < j and
κ t² > 2N − 1, R_j > 2N (j − 2) a_(j−1) ≥ 0. -/
theorem Rj_pos {n N : ℝ} {a : ℕ → ℝ} {j : ℕ} (hj : 2 ≤ j) (hN : 1 < N)
    (hκ : 0 ≤ kap n N) (h1 : a 1 = N / (N - 1))
    (hpos : ∀ i, 1 ≤ i → i < j → 0 < a i)
    (hS : 2 * N - 1 < kap n N * ((2 * N - 1) / (N - 1)) ^ 2) :
    0 < Rj n N a j := by
  have hN1 : 0 < N - 1 := by linarith
  have ht : tt a 1 = (2 * N - 1) / (N - 1) := by
    simp [tt, h1]; field_simp; ring
  have htnn : ∀ i, 1 ≤ i → i < j → 0 ≤ tt a i := by
    intro i hi1 hij
    simp only [tt]
    have := hpos i hi1 hij
    split_ifs <;> linarith
  have hsq : ∀ m, 2 ≤ m → m ≤ j → 0 ≤ sq2 a m := by
    intro m hm2 hmj
    refine sum_nonneg fun i hi => ?_
    rw [mem_Ioo] at hi
    exact mul_nonneg (htnn i (by omega) (by omega)) (htnn (m - i) (by omega) (by omega))
  have hsq2 : sq2 a 2 = ((2 * N - 1) / (N - 1)) ^ 2 := by
    have h2 : Ioo 0 2 = {1} := by decide
    simp [sq2, h2, ht, pow_two]
  have hterm : ∀ m ∈ Icc 2 j, 0 ≤ sq2 a m * (((j - m + 1 : ℕ) : ℝ) * a (j - m + 1)) := by
    intro m hm
    rw [mem_Icc] at hm
    exact mul_nonneg (hsq m hm.1 hm.2) (mul_nonneg (Nat.cast_nonneg _) (hpos _ (by omega) (by omega)).le)
  have hcub : sq2 a 2 * (((j - 1 : ℕ) : ℝ) * a (j - 1)) ≤ cub a j := by
    have hle := single_le_sum (f := fun m => sq2 a m * (((j - m + 1 : ℕ) : ℝ) * a (j - m + 1))) hterm
      (show 2 ∈ Icc 2 j from mem_Icc.2 ⟨le_rfl, hj⟩)
    have e : j - 2 + 1 = j - 1 := by omega
    simp only [e] at hle
    exact hle
  have hpj : 0 < a (j - 1) := hpos (j - 1) (by omega) (by omega)
  have hj1 : (1 : ℝ) ≤ ((j - 1 : ℕ) : ℝ) := by exact_mod_cast (by omega : 1 ≤ j - 1)
  have hcast : ((j - 1 : ℕ) : ℝ) = (j : ℝ) - 1 := by
    rw [Nat.cast_sub (by omega)]; simp
  rw [hcast] at hcub hj1
  unfold Rj
  have h2 : (j : ℝ) - 1 - 2 * N + kap n N * ((2 * N - 1) / (N - 1)) ^ 2 * ((j : ℝ) - 1) > 0 := by
    nlinarith
  calc 0 < (((j : ℝ) - 1 - 2 * N) + kap n N * ((2 * N - 1) / (N - 1)) ^ 2 * ((j : ℝ) - 1)) * a (j - 1) :=
        mul_pos h2 hpj
    _ = ((j : ℝ) - 1 - 2 * N) * a (j - 1) + kap n N * (sq2 a 2 * (((j : ℝ) - 1) * a (j - 1))) := by
        rw [hsq2]; ring
    _ ≤ _ := by
        have := mul_le_mul_of_nonneg_left hcub hκ
        linarith

/-- Step 4's induction: all a_j with 1 ≤ j < N are positive. -/
theorem echoA_pos {n N : ℝ} (hN : 1 < N) (hκ : 0 ≤ kap n N)
    (hS : 2 * N - 1 < kap n N * ((2 * N - 1) / (N - 1)) ^ 2) :
    ∀ j : ℕ, 1 ≤ j → (j : ℝ) < N → 0 < echoA n N j := by
  intro j
  induction j using Nat.strong_induction_on with
  | _ j ih =>
    intro hj1 hjN
    by_cases hj : j = 1
    · subst hj; rw [echoA_one]; exact div_pos (by linarith) (by linarith)
    · have hj2 : 2 ≤ j := by omega
      have hR := Rj_pos (a := echoA n N) hj2 hN hκ (echoA_one n N)
        (fun i hi hij => ih i hij hi (by have : (i : ℝ) < j := by exact_mod_cast hij
                                         linarith)) hS
      have hne : N ≠ j := ne_of_gt hjN
      have hsp := echoA_spec n N hj2 hne
      have hNj : 0 < N - j := by linarith
      by_contra hneg
      push Not at hneg
      have : 2 * (N - j) * echoA n N j ≤ 0 :=
        mul_nonpos_of_nonneg_of_nonpos (by linarith) hneg
      linarith

/-! ### The theorem -/

/-- **Step 4 of Theorem 1.** For every real n with 1 < n < 4 and every whole k with k > 1 and k > 2/(4 − n), the
obstruction R_k of the slow curve at N = k is positive. -/
theorem echoR_pos {n : ℝ} (h1 : 1 < n) (h4 : n < 4) {k : ℕ} (hk1 : 1 < k) (hk : 2 / (4 - n) < k) :
    0 < Rj n k (echoA n k) k := by
  have hn : 0 < n := by linarith
  have hk' : (1 : ℝ) < k := by exact_mod_cast hk1
  have h4n : 0 < 4 - n := by linarith
  have hkk : 2 < (4 - n) * k := by
    rw [div_lt_iff₀ h4n] at hk; linarith
  have hS6 := S6 (n := n) (N := k) hn.ne' (by linarith)
  have hpos : 0 < (k : ℝ) * (2 * k - 1) * ((4 - n) * k - 2) / (n * (k - 1) ^ 2) := by
    have h1 : 0 < (k : ℝ) - 1 := by linarith
    have h2 : 0 < 2 * (k : ℝ) - 1 := by linarith
    have h3 : 0 < (4 - n) * (k : ℝ) - 2 := by linarith
    have h4 : 0 < (k : ℝ) := by linarith
    exact div_pos (mul_pos (mul_pos h4 h2) h3) (mul_pos hn (pow_pos h1 2))
  have hS : 2 * (k : ℝ) - 1 < kap n k * ((2 * k - 1) / (k - 1)) ^ 2 := by linarith
  have hκ : 0 ≤ kap n k := by
    unfold kap
    have : n / 2 < k := by
      by_contra hc
      push Not at hc
      -- 2/(4 − n) ≥ n/2 since (n − 2)² ≥ 0
      have : n / 2 ≤ 2 / (4 - n) := by
        rw [le_div_iff₀ h4n]; nlinarith [sq_nonneg (n - 2)]
      linarith
    rw [sub_nonneg, le_div_iff₀ hn]; linarith
  have hR := Rj_pos (a := echoA n k) (j := k) (N := k) (by omega) hk' hκ (echoA_one n k)
    (fun i hi hik => echoA_pos hk' hκ hS i hi (by exact_mod_cast hik)) hS
  exact hR

/-! ### Controls -/

/-- Control: at n = 4 the obstruction R_2 at N = 2 is −6 (κ = 0, a_1 = 2), so the bound n < 4 cannot be dropped. -/
theorem echoR_control_n4 : Rj 4 2 (echoA 4 2) 2 = -6 := by
  have h1 := echoA_one (4 : ℝ) 2
  norm_num [Rj, kap, h1]

/-- Control: at n = 3, k = 2 = 2/(4 − n) the obstruction is 0, so the strict inequality k > 2/(4 − n) cannot be
weakened. -/
theorem echoR_control_edge : Rj 3 2 (echoA 3 2) 2 = 0 := by
  have h1 := echoA_one (3 : ℝ) 2
  have h2 : Ioo 0 2 = {1} := by decide
  have h3 : Icc 2 2 = {2} := Icc_self 2
  have h4 : echoA 3 2 1 = 2 := by rw [h1]; norm_num
  norm_num [Rj, kap, cub, sq2, tt, h2, h3, h4]

/-- Control: (S7) fails at j = N: 2 (N − j) a_j = 0 but R_2 = 12 at n = 2, N = 2. -/
theorem echoA_spec_control : ¬ (2 * ((2 : ℝ) - (2 : ℕ)) * echoA 2 2 2 = Rj 2 2 (echoA 2 2) 2) := by
  have h1 := echoA_one (2 : ℝ) 2
  have h2 : Ioo 0 2 = {1} := by decide
  have h3 : Icc 2 2 = {2} := Icc_self 2
  have h4 : echoA 2 2 1 = 2 := by rw [h1]; norm_num
  intro h
  norm_num [Rj, kap, cub, sq2, tt, h2, h3, h4] at h

/-- Control: (S6) with (2 − 4) in place of (4 − n)-factor sign is false at n = 2, N = 4. -/
theorem S6_control : ¬ (kap 2 4 * ((2 * 4 - 1) / (4 - 1)) ^ 2 - (2 * 4 - 1) =
    4 * (2 * 4 - 1) * ((2 - 4) * 4 - 2) / (2 * (4 - 1) ^ 2) : Prop) := by
  norm_num [kap]

end

end DSS.EchoFreeSigns
