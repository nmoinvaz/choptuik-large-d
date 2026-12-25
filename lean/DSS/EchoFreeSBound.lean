import DSS.EchoFreeSRec
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.NormNum

/-!
# The bound on rest_j by sums over pairs (proof/FORMAL.md row 58; #1329, part 3)

`restBound`: for j ≥ 5 and any e with |τ_k| ≤ e_k for 1 ≤ k ≤ j − 2,
|rest_j| ≤ Σ_{(y,z) ∈ Rj j} (j + 1 + y − z) e_y e_z |b_m|, m = j + 1 − y − z,
where `Rj j` is the set of pairs y, z ≥ 1, y + z ≥ 3 with m ≥ y and m ≥ z. It is the note's "in a product a_p a_s a_u
of rest_j let m be the largest index", with the three places of the largest index counted once each (an index that
is largest in two places is counted twice, which only enlarges the bound).
-/

set_option autoImplicit false

namespace DSS.EchoFreeS

open Finset

/-- The pairs (y, z), y, z ≥ 1, y + z ≥ 3, whose third index m = j + 1 − y − z is at least y and at least z. -/
def Rj (j : ℕ) : Finset (ℕ × ℕ) :=
  ((Icc 1 j) ×ˢ (Icc 1 j)).filter fun q => 3 ≤ q.1 + q.2 ∧ 2 * q.1 + q.2 ≤ j + 1 ∧ q.1 + 2 * q.2 ≤ j + 1

theorem mem_Rj {j : ℕ} {q : ℕ × ℕ} :
    q ∈ Rj j ↔ 1 ≤ q.1 ∧ 1 ≤ q.2 ∧ 3 ≤ q.1 + q.2 ∧ 2 * q.1 + q.2 ≤ j + 1 ∧ q.1 + 2 * q.2 ≤ j + 1 := by
  unfold Rj
  simp only [mem_filter, mem_product, mem_Icc]
  omega

theorem tau_abs_of_ne_one (n : ℤ) (k : ℕ) (hk : k ≠ 1) : |tau (b n) k| = |b n k| := by
  simp [tau, hk]

theorem abs_b_le_of_tau (n : ℤ) (e : ℕ → ℤ) (k : ℕ) (hk : 1 ≤ k) (h : |tau (b n) k| ≤ e k) :
    |b n k| ≤ e k := by
  by_cases h1 : k = 1
  · subst h1
    have : |b n 1| = 1 := by simp [b_one]
    have h2 : |tau (b n) 1| = 2 := by simp [tau]
    rw [this]; linarith
  · rwa [tau_abs_of_ne_one n k h1] at h

theorem ite_nonneg' {P : Prop} [Decidable P] {a : ℤ} (h : P → 0 ≤ a) : 0 ≤ (if P then a else 0) := by
  by_cases hP : P
  · simp only [hP, ite_true]; exact h hP
  · simp [hP]

/-- The three places of the largest index. -/
theorem abs_term_le (n : ℤ) (j : ℕ) (e : ℕ → ℤ)
    (he : ∀ k, 1 ≤ k → k ≤ j - 2 → |tau (b n) k| ≤ e k) (q : ℕ × ℕ) (hq : q ∈ Good j) :
    |term n j q| ≤
      (if q.2 ≤ q.1 ∧ j + 1 - q.1 - q.2 ≤ q.1 then
        (q.1 : ℤ) * (|b n q.1| * (e q.2 * e (j + 1 - q.1 - q.2))) else 0) +
      (if q.1 ≤ q.2 ∧ j + 1 - q.1 - q.2 ≤ q.2 then
        (q.1 : ℤ) * (e q.1 * (|b n q.2| * e (j + 1 - q.1 - q.2))) else 0) +
      (if q.1 ≤ j + 1 - q.1 - q.2 ∧ q.2 ≤ j + 1 - q.1 - q.2 then
        (q.1 : ℤ) * (e q.1 * (e q.2 * |b n (j + 1 - q.1 - q.2)|)) else 0) := by
  rw [mem_Good] at hq
  obtain ⟨h1, h2, h3, h4, h5, h6⟩ := hq
  set s := j + 1 - q.1 - q.2 with hs
  have hs1 : 1 ≤ s := by omega
  have e1 := he q.1 h1 h4
  have e2 := he q.2 h2 h5
  have e3 := he s hs1 h6
  have bi := abs_b_le_of_tau n e q.1 h1 e1
  have n1 : 0 ≤ e q.1 := le_trans (abs_nonneg _) e1
  have n2 : 0 ≤ e q.2 := le_trans (abs_nonneg _) e2
  have n3 : 0 ≤ e s := le_trans (abs_nonneg _) e3
  have hi0 : (0 : ℤ) ≤ q.1 := by positivity
  have ht : |term n j q| = (q.1 : ℤ) * (|b n q.1| * (|tau (b n) q.2| * |tau (b n) s|)) := by
    unfold term
    simp only [abs_mul, Nat.abs_cast]
    ring
  rw [ht]
  have a1 : 0 ≤ |b n q.1| := abs_nonneg _
  have a2 : 0 ≤ |b n q.2| := abs_nonneg _
  have a3 : 0 ≤ |b n s| := abs_nonneg _
  by_cases c1 : q.2 ≤ q.1 ∧ s ≤ q.1
  · rw [ite_eq_left c1]
    have f2 : 0 ≤ (if q.1 ≤ q.2 ∧ s ≤ q.2 then
        (q.1 : ℤ) * (e q.1 * (|b n q.2| * e s)) else 0) := by
      exact ite_nonneg' fun _ => by positivity
    have f3 : 0 ≤ (if q.1 ≤ s ∧ q.2 ≤ s then
        (q.1 : ℤ) * (e q.1 * (e q.2 * |b n s|)) else 0) := by
      exact ite_nonneg' fun _ => by positivity
    have : (q.1 : ℤ) * (|b n q.1| * (|tau (b n) q.2| * |tau (b n) s|)) ≤
        (q.1 : ℤ) * (|b n q.1| * (e q.2 * e s)) := by
      gcongr
    linarith
  · by_cases c2 : q.1 ≤ q.2 ∧ s ≤ q.2
    · rw [ite_eq_left c2]
      have hp2 : q.2 ≠ 1 := by omega
      have f1 : 0 ≤ (if q.2 ≤ q.1 ∧ s ≤ q.1 then
          (q.1 : ℤ) * (|b n q.1| * (e q.2 * e s)) else 0) := by
        exact ite_nonneg' fun _ => by positivity
      have f3 : 0 ≤ (if q.1 ≤ s ∧ q.2 ≤ s then
          (q.1 : ℤ) * (e q.1 * (e q.2 * |b n s|)) else 0) := by
        exact ite_nonneg' fun _ => by positivity
      have : (q.1 : ℤ) * (|b n q.1| * (|tau (b n) q.2| * |tau (b n) s|)) ≤
          (q.1 : ℤ) * (e q.1 * (|b n q.2| * e s)) := by
        rw [tau_abs_of_ne_one n q.2 hp2]
        gcongr
      linarith
    · have c3 : q.1 ≤ s ∧ q.2 ≤ s := by omega
      rw [ite_eq_left c3]
      have hs2 : s ≠ 1 := by omega
      have f1 : 0 ≤ (if q.2 ≤ q.1 ∧ s ≤ q.1 then
          (q.1 : ℤ) * (|b n q.1| * (e q.2 * e s)) else 0) := by
        exact ite_nonneg' fun _ => by positivity
      have f2 : 0 ≤ (if q.1 ≤ q.2 ∧ s ≤ q.2 then
          (q.1 : ℤ) * (e q.1 * (|b n q.2| * e s)) else 0) := by
        exact ite_nonneg' fun _ => by positivity
      have : (q.1 : ℤ) * (|b n q.1| * (|tau (b n) q.2| * |tau (b n) s|)) ≤
          (q.1 : ℤ) * (e q.1 * (e q.2 * |b n s|)) := by
        rw [tau_abs_of_ne_one n s hs2]
        gcongr
      linarith

theorem sum_le_via_map {S T : Finset (ℕ × ℕ)} (φ : ℕ × ℕ → ℕ × ℕ)
    (hinj : ∀ x ∈ S, ∀ y ∈ S, φ x = φ y → x = y) (hmap : ∀ x ∈ S, φ x ∈ T)
    (G F : ℕ × ℕ → ℤ) (hGF : ∀ x ∈ S, G x = F (φ x)) (hF : ∀ y ∈ T, 0 ≤ F y) :
    ∑ x ∈ S, G x ≤ ∑ y ∈ T, F y := by
  rw [Finset.sum_congr rfl hGF, ← Finset.sum_image hinj]
  refine Finset.sum_le_sum_of_subset_of_nonneg ?_ fun y hy _ => hF y hy
  intro y hy
  obtain ⟨x, hx, rfl⟩ := Finset.mem_image.1 hy
  exact hmap x hx

/-- |rest_j| ≤ Σ over pairs (y, z) with the third index m = j + 1 − y − z the largest, weight (j + 1 + y − z). -/
theorem restBound (n : ℤ) (j : ℕ) (hj : 5 ≤ j) (e : ℕ → ℤ)
    (he : ∀ k, 1 ≤ k → k ≤ j - 2 → |tau (b n) k| ≤ e k) :
    |Rest n j| ≤ ∑ y ∈ Rj j, ((j : ℤ) + 1 + y.1 - y.2) * (e y.1 * e y.2 * |b n (j + 1 - y.1 - y.2)|) := by
  have hnn : ∀ k, 1 ≤ k → k ≤ j - 2 → 0 ≤ e k := fun k h1 h2 => le_trans (abs_nonneg _) (he k h1 h2)
  set F1 : ℕ × ℕ → ℤ := fun y =>
    ((j + 1 - y.1 - y.2 : ℕ) : ℤ) * (|b n (j + 1 - y.1 - y.2)| * (e y.1 * e y.2)) with hF1
  set F2 : ℕ × ℕ → ℤ := fun y =>
    (y.1 : ℤ) * (e y.1 * (|b n (j + 1 - y.1 - y.2)| * e y.2)) with hF2
  set F3 : ℕ × ℕ → ℤ := fun y =>
    (y.1 : ℤ) * (e y.1 * (e y.2 * |b n (j + 1 - y.1 - y.2)|)) with hF3
  have hnnR : ∀ y ∈ Rj j, 0 ≤ F1 y ∧ 0 ≤ F2 y ∧ 0 ≤ F3 y := by
    intro y hy
    rw [mem_Rj] at hy
    have e1 := hnn y.1 hy.1 (by omega)
    have e2 := hnn y.2 hy.2.1 (by omega)
    have a := abs_nonneg (b n (j + 1 - y.1 - y.2))
    refine ⟨?_, ?_, ?_⟩ <;> simp only [hF1, hF2, hF3] <;> positivity
  have hS1 : ∑ q ∈ Good j, (if q.2 ≤ q.1 ∧ j + 1 - q.1 - q.2 ≤ q.1 then
        (q.1 : ℤ) * (|b n q.1| * (e q.2 * e (j + 1 - q.1 - q.2))) else 0) ≤ ∑ y ∈ Rj j, F1 y := by
    rw [← Finset.sum_filter]
    refine sum_le_via_map (fun x => (x.2, j + 1 - x.1 - x.2)) ?_ ?_ _ F1 ?_ fun y hy => (hnnR y hy).1
    · intro x hx y hy hxy
      simp only [mem_filter, mem_Good] at hx hy
      simp only [Prod.ext_iff] at hxy ⊢
      omega
    · intro x hx
      simp only [mem_filter, mem_Good] at hx
      rw [mem_Rj]
      simp only
      omega
    · intro x hx
      simp only [mem_filter, mem_Good] at hx
      have h1 : j + 1 - x.2 - (j + 1 - x.1 - x.2) = x.1 := by omega
      simp only [hF1, h1]
  have hS2 : ∑ q ∈ Good j, (if q.1 ≤ q.2 ∧ j + 1 - q.1 - q.2 ≤ q.2 then
        (q.1 : ℤ) * (e q.1 * (|b n q.2| * e (j + 1 - q.1 - q.2))) else 0) ≤ ∑ y ∈ Rj j, F2 y := by
    rw [← Finset.sum_filter]
    refine sum_le_via_map (fun x => (x.1, j + 1 - x.1 - x.2)) ?_ ?_ _ F2 ?_ fun y hy => (hnnR y hy).2.1
    · intro x hx y hy hxy
      simp only [mem_filter, mem_Good] at hx hy
      simp only [Prod.ext_iff] at hxy ⊢
      omega
    · intro x hx
      simp only [mem_filter, mem_Good] at hx
      rw [mem_Rj]
      simp only
      omega
    · intro x hx
      simp only [mem_filter, mem_Good] at hx
      have h1 : j + 1 - x.1 - (j + 1 - x.1 - x.2) = x.2 := by omega
      simp only [hF2, h1]
  have hS3 : ∑ q ∈ Good j, (if q.1 ≤ j + 1 - q.1 - q.2 ∧ q.2 ≤ j + 1 - q.1 - q.2 then
        (q.1 : ℤ) * (e q.1 * (e q.2 * |b n (j + 1 - q.1 - q.2)|)) else 0) ≤ ∑ y ∈ Rj j, F3 y := by
    rw [← Finset.sum_filter]
    refine sum_le_via_map (fun x => x) ?_ ?_ _ F3 ?_ fun y hy => (hnnR y hy).2.2
    · intro x hx y hy hxy
      exact hxy
    · intro x hx
      simp only [mem_filter, mem_Good] at hx
      rw [mem_Rj]
      omega
    · intro x hx
      rfl
  calc |Rest n j| ≤ ∑ q ∈ Good j, |term n j q| := Finset.abs_sum_le_sum_abs _ _
    _ ≤ ∑ q ∈ Good j, ((if q.2 ≤ q.1 ∧ j + 1 - q.1 - q.2 ≤ q.1 then
        (q.1 : ℤ) * (|b n q.1| * (e q.2 * e (j + 1 - q.1 - q.2))) else 0) +
      (if q.1 ≤ q.2 ∧ j + 1 - q.1 - q.2 ≤ q.2 then
        (q.1 : ℤ) * (e q.1 * (|b n q.2| * e (j + 1 - q.1 - q.2))) else 0) +
      (if q.1 ≤ j + 1 - q.1 - q.2 ∧ q.2 ≤ j + 1 - q.1 - q.2 then
        (q.1 : ℤ) * (e q.1 * (e q.2 * |b n (j + 1 - q.1 - q.2)|)) else 0)) :=
        Finset.sum_le_sum fun q hq => abs_term_le n j e he q hq
    _ = ∑ q ∈ Good j, (if q.2 ≤ q.1 ∧ j + 1 - q.1 - q.2 ≤ q.1 then
        (q.1 : ℤ) * (|b n q.1| * (e q.2 * e (j + 1 - q.1 - q.2))) else 0) +
      ∑ q ∈ Good j, (if q.1 ≤ q.2 ∧ j + 1 - q.1 - q.2 ≤ q.2 then
        (q.1 : ℤ) * (e q.1 * (|b n q.2| * e (j + 1 - q.1 - q.2))) else 0) +
      ∑ q ∈ Good j, (if q.1 ≤ j + 1 - q.1 - q.2 ∧ q.2 ≤ j + 1 - q.1 - q.2 then
        (q.1 : ℤ) * (e q.1 * (e q.2 * |b n (j + 1 - q.1 - q.2)|)) else 0) := by
        rw [Finset.sum_add_distrib, Finset.sum_add_distrib]
    _ ≤ ∑ y ∈ Rj j, F1 y + ∑ y ∈ Rj j, F2 y + ∑ y ∈ Rj j, F3 y := add_le_add (add_le_add hS1 hS2) hS3
    _ = ∑ y ∈ Rj j, ((j : ℤ) + 1 + y.1 - y.2) * (e y.1 * e y.2 * |b n (j + 1 - y.1 - y.2)|) := by
        rw [← Finset.sum_add_distrib, ← Finset.sum_add_distrib]
        refine Finset.sum_congr rfl fun y hy => ?_
        rw [mem_Rj] at hy
        have hm : ((j + 1 - y.1 - y.2 : ℕ) : ℤ) = (j : ℤ) + 1 - y.1 - y.2 := by omega
        simp only [hF1, hF2, hF3, hm]
        ring

end DSS.EchoFreeS
