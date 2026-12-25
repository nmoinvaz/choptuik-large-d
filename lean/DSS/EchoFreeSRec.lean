import Mathlib.Algebra.BigOperators.Intervals
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Rat.Defs
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.FieldSimp

/-!
# The recursion behind S(n) at whole n (notes/NO_ECHO_LARGE_D.md, "A second route for whole D", and
`solver/newmath/no_echo_whole_D.py`; proof/FORMAL.md row 58; #1329, part 3)

With T = w + ψ, ψ = Σ a_j w^j, the recursion of Theorem 2 at ε = 0 is
a₁ = 1, a_j = −a_(j−1) + q [T²ψ′]_j for j ≥ 2, q = 1/n, with t₁ = 1 + a₁ = 2 and t_i = a_i for i ≥ 2.
In terms of the coefficients, [T²ψ′]_j = Σ_{i=1}^{j−1} i a_i [T²]_(j+1−i) and [T²]_k = Σ_{p=1}^{k−1} t_p t_(k−p).
(The script writes the same thing as (j+1)/3 [T³]_(j+1) − [T²]_j; the two agree because T² T′ = (T³)′/3 and
T′ = 1 + ψ′. The identity is checked numerically by `review/check_leanwhole.py` and not proved here.)

* `aQ n`: the rational sequence a_j of the note, for a rational n ≠ 0.
* `b n`: the integer sequence b_j = n^(j−1) a_j (the recursion of the script scaled to integers):
  b₁ = 1, b_j = −n b_(j−1) + Σ_{i=1}^{j−1} i b_i [τ²]_(j+1−i), τ₁ = 2, τ_i = b_i, [τ²]_k = Σ_p τ_p τ_(k−p).
* `aQ_eq_b`: a_j = b_j / n^(j−1) for n ≠ 0 and j ≥ 1.
* `b_four`: at n = 4 (the zero of S) b_j = 0 for every j ≥ 2: the control S(4) = 0.
* `b_decomp`: b_j = (4j − n) b_(j−1) + Σ over the triples (i, p, s), i + p + s = j + 1, all at most j − 2, of
  i b_i τ_p τ_s (for j ≥ 3): the note's "a_j = (4qj − 1) a_(j−1) + q rest_j", all indices of rest_j at most j − 2.
-/

set_option autoImplicit false

namespace DSS.EchoFreeS

open Finset

/-! ### A recursion over the earlier terms -/

section Generic

variable {R : Type*} [Zero R]

/-- The first `k` terms of the sequence defined by `F`, as a function (zero beyond k). -/
def preG (F : (ℕ → R) → ℕ → R) : ℕ → ℕ → R
  | 0 => fun _ => 0
  | k + 1 => Function.update (preG F k) (k + 1) (F (preG F k) (k + 1))

/-- The sequence whose j-th term is `F` of the earlier terms. -/
def seqG (F : (ℕ → R) → ℕ → R) (j : ℕ) : R := preG F j j

theorem preG_le (F : (ℕ → R) → ℕ → R) {i k : ℕ} (h : i ≤ k) : preG F k i = seqG F i := by
  induction k with
  | zero =>
    have : i = 0 := by omega
    subst this; rfl
  | succ k ih =>
    rcases Nat.lt_or_ge i (k + 1) with hlt | hge
    · have := ih (by omega)
      simp only [preG, Function.update_of_ne (by omega : i ≠ k + 1)]
      exact this
    · have : i = k + 1 := by omega
      subst this; rfl

theorem seqG_zero (F : (ℕ → R) → ℕ → R) : seqG F 0 = 0 := rfl

theorem seqG_succ (F : (ℕ → R) → ℕ → R)
    (hF : ∀ f g : ℕ → R, ∀ j, (∀ i < j, f i = g i) → F f j = F g j) (j : ℕ) :
    seqG F (j + 1) = F (seqG F) (j + 1) := by
  unfold seqG
  simp only [preG, Function.update_self]
  refine hF _ _ _ fun i hi => ?_
  exact preG_le F (by omega)

end Generic

/-! ### The integer sequence -/

/-- τ₁ = 2 = 1 + a₁, τ_k = b_k otherwise. -/
def tau (f : ℕ → ℤ) (k : ℕ) : ℤ := if k = 1 then 2 else f k

theorem tau_of_ne_one (f : ℕ → ℤ) (k : ℕ) (h : k ≠ 1) : tau f k = f k := by
  unfold tau; simp [h]

theorem tau_one (f : ℕ → ℤ) : tau f 1 = 2 := by simp [tau]

/-- [τ²]_k = Σ_{p=1}^{k−1} τ_p τ_(k−p). -/
def sq (f : ℕ → ℤ) (k : ℕ) : ℤ := ∑ p ∈ Ico 1 k, tau f p * tau f (k - p)

/-- The recursion of b: b₁ = 1, b_j = −n b_(j−1) + Σ_{i=1}^{j−1} i b_i [τ²]_(j+1−i). -/
def Fb (n : ℤ) (f : ℕ → ℤ) (j : ℕ) : ℤ :=
  if j = 0 then 0 else if j = 1 then 1 else
    -n * f (j - 1) + ∑ i ∈ Ico 1 j, (i : ℤ) * f i * sq f (j + 1 - i)

theorem Fb_congr (n : ℤ) (f g : ℕ → ℤ) (j : ℕ) (h : ∀ i < j, f i = g i) : Fb n f j = Fb n g j := by
  unfold Fb
  split_ifs with h0 h1
  · rfl
  · rfl
  · have hj : 2 ≤ j := by omega
    have e1 : f (j - 1) = g (j - 1) := h _ (by omega)
    have e2 : ∀ i ∈ Ico 1 j, (i : ℤ) * f i * sq f (j + 1 - i) = (i : ℤ) * g i * sq g (j + 1 - i) := by
      intro i hi
      rw [mem_Ico] at hi
      have hfi : f i = g i := h i hi.2
      have hsq : sq f (j + 1 - i) = sq g (j + 1 - i) := by
        unfold sq
        refine Finset.sum_congr rfl fun p hp => ?_
        rw [mem_Ico] at hp
        have t1 : tau f p = tau g p := by
          unfold tau
          split_ifs with hp1
          · rfl
          · exact h p (by omega)
        have t2 : tau f (j + 1 - i - p) = tau g (j + 1 - i - p) := by
          unfold tau
          split_ifs with hp1
          · rfl
          · exact h _ (by omega)
        rw [t1, t2]
      rw [hfi, hsq]
    rw [e1, Finset.sum_congr rfl e2]

/-- The integer sequence b_j = n^(j−1) a_j. -/
def b (n : ℤ) : ℕ → ℤ := seqG (Fb n)

theorem b_zero (n : ℤ) : b n 0 = 0 := rfl

theorem b_one (n : ℤ) : b n 1 = 1 := by
  have := seqG_succ (Fb n) (Fb_congr n) 0
  simpa [Fb, b] using this

theorem b_succ (n : ℤ) (j : ℕ) (hj : 2 ≤ j + 1) :
    b n (j + 1) = -n * b n j + ∑ i ∈ Ico 1 (j + 1), (i : ℤ) * b n i * sq (b n) (j + 1 + 1 - i) := by
  have := seqG_succ (Fb n) (Fb_congr n) j
  have h0 : j + 1 ≠ 0 := by omega
  have h1 : j + 1 ≠ 1 := by omega
  simp only [b, Fb, h0, h1, ite_false] at this ⊢
  simpa using this

/-! ### The control S(4) = 0 -/

theorem sq_eq_zero_of (f : ℕ → ℤ) (k : ℕ) (hk : 3 ≤ k) (h : ∀ i, 2 ≤ i → i < k → f i = 0) :
    sq f k = 0 := by
  unfold sq
  refine Finset.sum_eq_zero fun p hp => ?_
  rw [mem_Ico] at hp
  by_cases h1 : p = 1
  · subst h1
    have : tau f (k - 1) = 0 := by
      rw [tau_of_ne_one f _ (by omega)]
      exact h _ (by omega) (by omega)
    simp [this]
  · have : tau f p = 0 := by
      rw [tau_of_ne_one f _ h1]
      exact h p (by omega) (by omega)
    simp [this]

/-- At n = 4 every b_j with j ≥ 2 is 0 (ψ = w exactly, notes/NEW_MATH.md Theorem 2, step 4): S(4) = 0. -/
theorem b_four (j : ℕ) (hj : 2 ≤ j) : b 4 j = 0 := by
  induction j using Nat.strong_induction_on with
  | _ j ih =>
    obtain ⟨m, rfl⟩ : ∃ m, j = m + 1 := ⟨j - 1, by omega⟩
    rw [b_succ 4 m hj]
    by_cases hm : m = 1
    · subst hm
      simp [b_one, sq, tau]
    · have hm2 : 2 ≤ m := by omega
      have h1 : b 4 m = 0 := ih m (by omega) hm2
      have h2 : sq (b 4) (m + 1) = 0 := by
        refine sq_eq_zero_of _ _ (by omega) fun i hi hlt => ih i (by omega) hi
      rw [h1, mul_zero, zero_add]
      refine Finset.sum_eq_zero fun i hi => ?_
      rw [mem_Ico] at hi
      by_cases hi1 : i = 1
      · subst hi1
        have : m + 1 + 1 - 1 = m + 1 := by omega
        rw [this, h2]; simp
      · have : b 4 i = 0 := ih i (by omega) (by omega)
        rw [this]; simp

/-! ### Splitting off the terms with an index j − 1 -/

/-- (i, p) with i, p ≥ 1 and i + p ≤ j; the third index is s = j + 1 − i − p ≥ 1. -/
def Pairs (j : ℕ) : Finset (ℕ × ℕ) := ((Ico 1 j) ×ˢ (Ico 1 j)).filter fun q => q.1 + q.2 ≤ j

theorem mem_Pairs {j : ℕ} {q : ℕ × ℕ} : q ∈ Pairs j ↔ 1 ≤ q.1 ∧ 1 ≤ q.2 ∧ q.1 + q.2 ≤ j := by
  unfold Pairs
  simp only [mem_filter, mem_product, mem_Ico]
  omega

/-- The term i b_i τ_p τ_s of the recursion, with s = j + 1 − i − p. -/
def term (n : ℤ) (j : ℕ) (q : ℕ × ℕ) : ℤ :=
  (q.1 : ℤ) * b n q.1 * (tau (b n) q.2 * tau (b n) (j + 1 - q.1 - q.2))

theorem b_eq_pairs (n : ℤ) (m : ℕ) (hm : 1 ≤ m) :
    b n (m + 1) = -n * b n m + ∑ q ∈ Pairs (m + 1), term n (m + 1) q := by
  rw [b_succ n m (by omega)]
  congr 1
  unfold sq term
  have h1 : ∀ i ∈ Ico 1 (m + 1), (i : ℤ) * b n i * ∑ p ∈ Ico 1 (m + 1 + 1 - i), tau (b n) p * tau (b n) (m + 1 + 1 - i - p)
      = ∑ p ∈ Ico 1 (m + 1 + 1 - i), (i : ℤ) * b n i * (tau (b n) p * tau (b n) (m + 1 + 1 - i - p)) := by
    intro i _
    rw [Finset.mul_sum]
  rw [Finset.sum_congr rfl h1]
  have key := Finset.sum_finset_product' (Pairs (m + 1)) (Ico 1 (m + 1))
    (fun i => Ico 1 (m + 1 + 1 - i))
    (by intro q; rw [mem_Pairs]; simp only [mem_Ico]; omega)
    (f := fun i p => (i : ℤ) * b n i * (tau (b n) p * tau (b n) (m + 1 + 1 - i - p)))
  rw [← key]

/-- The pairs (i, p) whose triple (i, p, s) has all three indices at most j − 2. -/
def Good (j : ℕ) : Finset (ℕ × ℕ) :=
  (Pairs j).filter fun q => q.1 ≤ j - 2 ∧ q.2 ≤ j - 2 ∧ j + 1 - q.1 - q.2 ≤ j - 2

/-- rest_j of the note: the terms of the recursion whose three indices are all at most j − 2. -/
def Rest (n : ℤ) (j : ℕ) : ℤ := ∑ q ∈ Good j, term n j q

theorem mem_Good {j : ℕ} {q : ℕ × ℕ} :
    q ∈ Good j ↔ 1 ≤ q.1 ∧ 1 ≤ q.2 ∧ q.1 + q.2 ≤ j ∧ q.1 ≤ j - 2 ∧ q.2 ≤ j - 2 ∧
      j + 1 - q.1 - q.2 ≤ j - 2 := by
  unfold Good
  rw [mem_filter, mem_Pairs]
  tauto

/-- b_j = (4j − n) b_(j−1) + rest_j for j ≥ 3: the note's a_j = (4qj − 1) a_(j−1) + q rest_j. -/
theorem b_decomp (n : ℤ) (j : ℕ) (hj : 3 ≤ j) :
    b n j = (4 * (j : ℤ) - n) * b n (j - 1) + Rest n j := by
  obtain ⟨m, rfl⟩ : ∃ m, j = m + 1 := ⟨j - 1, by omega⟩
  have hm : 2 ≤ m := by omega
  rw [b_eq_pairs n m (by omega)]
  rw [← Finset.sum_filter_add_sum_filter_not (Pairs (m + 1))
    (fun q : ℕ × ℕ => q.1 ≤ m + 1 - 2 ∧ q.2 ≤ m + 1 - 2 ∧ m + 1 + 1 - q.1 - q.2 ≤ m + 1 - 2)]
  have hbad : (Pairs (m + 1)).filter
      (fun q : ℕ × ℕ => ¬ (q.1 ≤ m + 1 - 2 ∧ q.2 ≤ m + 1 - 2 ∧ m + 1 + 1 - q.1 - q.2 ≤ m + 1 - 2))
      = {(m, 1), (1, m), (1, 1)} := by
    ext q
    simp only [mem_filter, mem_Pairs, mem_insert, mem_singleton, Prod.ext_iff]
    omega
  rw [hbad]
  have hnm1 : ((m, 1) : ℕ × ℕ) ∉ ({(1, m), (1, 1)} : Finset (ℕ × ℕ)) := by
    simp only [mem_insert, mem_singleton, Prod.ext_iff]; omega
  have hnm2 : ((1, m) : ℕ × ℕ) ∉ ({(1, 1)} : Finset (ℕ × ℕ)) := by
    simp only [mem_singleton, Prod.ext_iff]; omega
  rw [Finset.sum_insert hnm1, Finset.sum_insert hnm2, Finset.sum_singleton]
  have e1 : term n (m + 1) (m, 1) = 4 * m * b n m := by
    unfold term
    have : m + 1 + 1 - m - 1 = 1 := by omega
    simp only [this, tau_one]
    ring
  have e2 : term n (m + 1) (1, m) = 2 * b n m := by
    unfold term
    have : m + 1 + 1 - 1 - m = 1 := by omega
    simp only [this, tau_one, b_one, tau_of_ne_one (b n) m (by omega)]
    push_cast; ring
  have e3 : term n (m + 1) (1, 1) = 2 * b n m := by
    unfold term
    have : m + 1 + 1 - 1 - 1 = m := by omega
    simp only [this, tau_one, b_one, tau_of_ne_one (b n) m (by omega)]
    push_cast; ring
  have hgood : Rest n (m + 1) = ∑ q ∈ (Pairs (m + 1)).filter
      (fun q : ℕ × ℕ => q.1 ≤ m + 1 - 2 ∧ q.2 ≤ m + 1 - 2 ∧ m + 1 + 1 - q.1 - q.2 ≤ m + 1 - 2),
      term n (m + 1) q := rfl
  rw [e1, e2, e3, hgood]
  have : m + 1 - 1 = m := by omega
  rw [this]
  push_cast
  ring

end DSS.EchoFreeS
