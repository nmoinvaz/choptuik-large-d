import DSS.EchoFreeSRec

/-!
# The recursion in exact rationals (proof/FORMAL.md row 58; #1329, part 3)

`aQ n` is the sequence a_j of the note at ε = 0, for a rational n ≠ 0 (the note's recursion
(1 − jε) a_j = (ε(j − 1)/2 − 1) a_(j−1) + (q − ε/2) [T²ψ′]_j at ε = 0, q = 1/n): a₁ = 1,
a_j = −a_(j−1) + (1/n) Σ_{i=1}^{j−1} i a_i [T²]_(j+1−i), with t₁ = 2, t_i = a_i, [T²]_k = Σ_p t_p t_(k−p).
`aQ_mul_pow`: a_j n^(j−1) = b_j, for a whole number n ≥ 1 and j ≥ 1.
-/

set_option autoImplicit false

namespace DSS.EchoFreeS

open Finset

def tauQ (f : ℕ → ℚ) (k : ℕ) : ℚ := if k = 1 then 2 else f k

def sqQ (f : ℕ → ℚ) (k : ℕ) : ℚ := ∑ p ∈ Ico 1 k, tauQ f p * tauQ f (k - p)

def Fa (n : ℚ) (f : ℕ → ℚ) (j : ℕ) : ℚ :=
  if j = 0 then 0 else if j = 1 then 1 else
    -f (j - 1) + n⁻¹ * ∑ i ∈ Ico 1 j, (i : ℚ) * f i * sqQ f (j + 1 - i)

theorem Fa_congr (n : ℚ) (f g : ℕ → ℚ) (j : ℕ) (h : ∀ i < j, f i = g i) : Fa n f j = Fa n g j := by
  unfold Fa
  split_ifs with h0 h1
  · rfl
  · rfl
  · have e1 : f (j - 1) = g (j - 1) := h _ (by omega)
    have e2 : ∀ i ∈ Ico 1 j, (i : ℚ) * f i * sqQ f (j + 1 - i) = (i : ℚ) * g i * sqQ g (j + 1 - i) := by
      intro i hi
      rw [mem_Ico] at hi
      have hsq : sqQ f (j + 1 - i) = sqQ g (j + 1 - i) := by
        unfold sqQ
        refine Finset.sum_congr rfl fun p hp => ?_
        rw [mem_Ico] at hp
        have t1 : tauQ f p = tauQ g p := by
          unfold tauQ; split_ifs with hp1
          · rfl
          · exact h p (by omega)
        have t2 : tauQ f (j + 1 - i - p) = tauQ g (j + 1 - i - p) := by
          unfold tauQ; split_ifs with hp1
          · rfl
          · exact h _ (by omega)
        rw [t1, t2]
      rw [h i hi.2, hsq]
    rw [e1, Finset.sum_congr rfl e2]

/-- The note's a_j at ε = 0, for the rational n. -/
def aQ (n : ℚ) : ℕ → ℚ := seqG (Fa n)

theorem aQ_one (n : ℚ) : aQ n 1 = 1 := by
  have := seqG_succ (Fa n) (Fa_congr n) 0
  simpa [aQ, Fa] using this

theorem aQ_succ (n : ℚ) (m : ℕ) (hm : 1 ≤ m) :
    aQ n (m + 1) = -aQ n m + n⁻¹ * ∑ i ∈ Ico 1 (m + 1), (i : ℚ) * aQ n i * sqQ (aQ n) (m + 1 + 1 - i) := by
  have := seqG_succ (Fa n) (Fa_congr n) m
  have h0 : m + 1 ≠ 0 := by omega
  have h1 : m + 1 ≠ 1 := by omega
  simp only [aQ, Fa, h0, h1, ite_false] at this ⊢
  simpa using this

theorem aQ_mul_pow (n : ℕ) (hn : 1 ≤ n) (j : ℕ) (hj : 1 ≤ j) :
    aQ (n : ℚ) j * (n : ℚ) ^ (j - 1) = (b (n : ℤ) j : ℚ) := by
  have hn0 : (n : ℚ) ≠ 0 := by positivity
  induction j using Nat.strong_induction_on with
  | _ j ih =>
    obtain ⟨m, rfl⟩ : ∃ m, j = m + 1 := ⟨j - 1, by omega⟩
    by_cases hm : m = 0
    · subst hm; simp [aQ_one, b_one]
    have hm1 : 1 ≤ m := by omega
    -- the scaled values of τ
    have ht : ∀ p, 1 ≤ p → p ≤ m → tauQ (aQ (n : ℚ)) p * (n : ℚ) ^ (p - 1) = (tau (b (n : ℤ)) p : ℚ) := by
      intro p hp1 hp2
      by_cases hp : p = 1
      · subst hp; simp [tauQ, tau]
      · rw [tauQ, tau, ite_eq_right hp, ite_eq_right hp]; exact ih p (by omega) hp1
    have hs : ∀ k, 2 ≤ k → k ≤ m + 1 → sqQ (aQ (n : ℚ)) k * (n : ℚ) ^ (k - 2) = (sq (b (n : ℤ)) k : ℚ) := by
      intro k hk1 hk2
      unfold sqQ sq
      rw [Finset.sum_mul]
      push_cast
      refine Finset.sum_congr rfl fun p hp => ?_
      rw [mem_Ico] at hp
      have e : (n : ℚ) ^ (k - 2) = (n : ℚ) ^ (p - 1) * (n : ℚ) ^ (k - p - 1) := by
        rw [← pow_add]; congr 1; omega
      rw [e, ← ht p (by omega) (by omega), ← ht (k - p) (by omega) (by omega)]
      ring
    rw [aQ_succ (n : ℚ) m hm1, b_succ (n : ℤ) m (by omega)]
    have hpow : (n : ℚ) ^ (m + 1 - 1) = (n : ℚ) * (n : ℚ) ^ (m - 1) := by
      rw [← pow_succ']; congr 1; omega
    have hpow2 : (n : ℚ) ^ (m + 1 - 1) = (n : ℚ) ^ m := by simp
    rw [add_mul, hpow2]
    push_cast
    have h1 : -aQ (n : ℚ) m * (n : ℚ) ^ m = -(n : ℚ) * (b (n : ℤ) m : ℚ) := by
      have := ih m (by omega) hm1
      have e : (n : ℚ) ^ m = (n : ℚ) * (n : ℚ) ^ (m - 1) := by rw [← pow_succ']; congr 1; omega
      rw [e, ← this]; ring
    rw [h1]
    congr 1
    rw [mul_assoc, Finset.sum_mul, Finset.mul_sum]
    refine Finset.sum_congr rfl fun i hi => ?_
    rw [mem_Ico] at hi
    have hi1 := ih i (by omega) hi.1
    have hs' := hs (m + 1 + 1 - i) (by omega) (by omega)
    have e : (n : ℚ)⁻¹ * (n : ℚ) ^ m = (n : ℚ) ^ (i - 1) * (n : ℚ) ^ (m + 1 + 1 - i - 2) := by
      have : (n : ℚ) ^ m = (n : ℚ) * ((n : ℚ) ^ (i - 1) * (n : ℚ) ^ (m + 1 + 1 - i - 2)) := by
        rw [← pow_add, ← pow_succ']; congr 1; omega
      rw [this]; field_simp
    calc (n : ℚ)⁻¹ * ((i : ℚ) * aQ (n : ℚ) i * sqQ (aQ (n : ℚ)) (m + 1 + 1 - i) * (n : ℚ) ^ m)
        = (i : ℚ) * (aQ (n : ℚ) i * (n : ℚ) ^ (i - 1)) *
          (sqQ (aQ (n : ℚ)) (m + 1 + 1 - i) * (n : ℚ) ^ (m + 1 + 1 - i - 2)) := by
          have : (n : ℚ)⁻¹ * ((i : ℚ) * aQ (n : ℚ) i * sqQ (aQ (n : ℚ)) (m + 1 + 1 - i) * (n : ℚ) ^ m)
              = (i : ℚ) * aQ (n : ℚ) i * sqQ (aQ (n : ℚ)) (m + 1 + 1 - i) * ((n : ℚ)⁻¹ * (n : ℚ) ^ m) := by ring
          rw [this, e]; ring
      _ = _ := by rw [hi1, hs']

end DSS.EchoFreeS
