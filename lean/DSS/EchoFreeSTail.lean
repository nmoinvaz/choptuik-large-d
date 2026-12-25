import DSS.EchoFreeSBound
import Mathlib.Algebra.Order.Field.Basic

/-!
# The tail lemma (proof/FORMAL.md row 58; #1329, part 3), first half

The window ℓ_k σ b_(k−1) ≤ σ b_k ≤ u_k σ b_(k−1), ℓ_k = 4k − 4n and u_k = 4k + 2n, is the note's
"|r_j − (4qj − 1)| ≤ 3 with r_j = a_j/a_(j−1)" in the scaled sequence b (r_j = b_j/(n b_(j−1)), so the window
says |b_j/b_(j−1) − (4j − n)| ≤ 3n).

* `chain`: from the window at every k in (J, t] and σ b_J > 0: Π_{k=m+1}^{t} ℓ_k · σ b_m ≤ σ b_t for J ≤ m ≤ t.
* `W_succ_le`: the weights W_j(y, z) = (j + 1 + y − z) e_y e_z / Π_{k = m+1}^{j−1} ℓ_k, m = j + 1 − y − z, do not
  grow with j.
-/

set_option autoImplicit false

namespace DSS.EchoFreeS

open Finset

/-- ℓ_k = 4k − 4n. -/
def ell (n k : ℕ) : ℚ := 4 * (k : ℚ) - 4 * (n : ℚ)

/-- u_k = 4k + 2n. -/
def uu (n k : ℕ) : ℚ := 4 * (k : ℚ) + 2 * (n : ℚ)

/-- Π_{k=a}^{c−1} ℓ_k. -/
def PI (n a c : ℕ) : ℚ := ∏ k ∈ Ico a c, ell n k

theorem ell_pos (n k : ℕ) (h : n < k) : 0 < ell n k := by
  unfold ell
  have : (n : ℚ) < k := by exact_mod_cast h
  linarith

theorem PI_pos (n a c : ℕ) (h : n < a) : 0 < PI n a c :=
  Finset.prod_pos fun k hk => ell_pos n k (by rw [mem_Ico] at hk; omega)

theorem PI_self (n a : ℕ) : PI n a a = 1 := by simp [PI]

theorem PI_succ (n a c : ℕ) (h : a ≤ c) : PI n a (c + 1) = PI n a c * ell n c := by
  unfold PI
  rw [Finset.prod_Ico_succ_top h]

theorem PI_bot (n a c : ℕ) (h : a < c) : PI n a c = ell n a * PI n (a + 1) c := by
  unfold PI
  rw [Finset.prod_eq_prod_Ico_succ_bot h]

theorem PI_split (n a m c : ℕ) (h1 : a ≤ m) (h2 : m ≤ c) : PI n a c = PI n a m * PI n m c := by
  unfold PI
  rw [Finset.prod_Ico_consecutive _ h1 h2]

/-- The window at k. -/
def Win (n : ℕ) (σ : ℤ) (k : ℕ) : Prop :=
  0 < σ * b (n : ℤ) (k - 1) ∧
    (4 * (k : ℤ) - 4 * n) * (σ * b (n : ℤ) (k - 1)) ≤ σ * b (n : ℤ) k ∧
    σ * b (n : ℤ) k ≤ (4 * (k : ℤ) + 2 * n) * (σ * b (n : ℤ) (k - 1))

theorem pos_of_win (n J : ℕ) (σ : ℤ) (hJ : n < J) (h0 : 0 < σ * b (n : ℤ) J) (t : ℕ)
    (hw : ∀ k, J < k → k ≤ t → Win n σ k) : ∀ k, J ≤ k → k ≤ t → 0 < σ * b (n : ℤ) k := by
  intro k hk hkt
  induction k, hk using Nat.le_induction with
  | base => exact h0
  | succ k hk ih =>
    have := hw (k + 1) (by omega) hkt
    obtain ⟨h1, h2, -⟩ := this
    have h3 : 0 < 4 * ((k + 1 : ℕ) : ℤ) - 4 * n := by
      have : (n : ℤ) < ((k + 1 : ℕ) : ℤ) := by exact_mod_cast (by omega : n < k + 1)
      linarith
    have : 0 < σ * b (n : ℤ) k := ih (by omega)
    have h4 : (0 : ℤ) < (4 * ((k + 1 : ℕ) : ℤ) - 4 * n) * (σ * b (n : ℤ) (k + 1 - 1)) := by
      simpa using mul_pos h3 h1
    linarith

/-- Π_{k=m+1}^{t} ℓ_k · σ b_m ≤ σ b_t. -/
theorem chain (n J : ℕ) (σ : ℤ) (hJ : n < J) (h0 : 0 < σ * b (n : ℤ) J) (T : ℕ)
    (hw : ∀ k, J < k → k ≤ T → Win n σ k) (m t : ℕ) (hm : J ≤ m) (hmt : m ≤ t) (htT : t ≤ T) :
    PI n (m + 1) (t + 1) * ((σ * b (n : ℤ) m : ℤ) : ℚ) ≤ ((σ * b (n : ℤ) t : ℤ) : ℚ) := by
  have hpos := pos_of_win n J σ hJ h0 T hw
  induction t, hmt using Nat.le_induction with
  | base => simp [PI_self]
  | succ t ht ih =>
    have ih := ih (by omega)
    obtain ⟨h1, h2, -⟩ := hw (t + 1) (by omega) htT
    have h2' : ell n (t + 1) * ((σ * b (n : ℤ) t : ℤ) : ℚ) ≤ ((σ * b (n : ℤ) (t + 1) : ℤ) : ℚ) := by
      have : ((4 * ((t + 1 : ℕ) : ℤ) - 4 * n) * (σ * b (n : ℤ) (t + 1 - 1)) : ℤ) ≤ σ * b (n : ℤ) (t + 1) := h2
      have h3 := (Int.cast_le (R := ℚ)).2 this
      simp only [Nat.add_sub_cancel] at h3
      push_cast at h3
      unfold ell
      push_cast
      linarith
    have hell : 0 < ell n (t + 1) := ell_pos n (t + 1) (by omega)
    have hpm : 0 < PI n (m + 1) (t + 1) := PI_pos n _ _ (by omega)
    rw [PI_succ n (m + 1) (t + 1) (by omega)]
    calc PI n (m + 1) (t + 1) * ell n (t + 1) * ((σ * b (n : ℤ) m : ℤ) : ℚ)
        = ell n (t + 1) * (PI n (m + 1) (t + 1) * ((σ * b (n : ℤ) m : ℤ) : ℚ)) := by ring
      _ ≤ ell n (t + 1) * ((σ * b (n : ℤ) t : ℤ) : ℚ) := by gcongr
      _ ≤ _ := h2'

/-- The weights W_j(y, z). -/
def W (n : ℕ) (e : ℕ → ℤ) (j y z : ℕ) : ℚ :=
  ((j : ℚ) + 1 + y - z) * ((e y : ℚ) * e z) / PI n (j + 2 - y - z) j

theorem W_succ_le (n : ℕ) (e : ℕ → ℤ) (j y z : ℕ) (hy1 : 1 ≤ y) (hyz : 3 ≤ y + z)
    (hz : 2 * z + y ≤ j + 1)
    (hy : 2 * y + z ≤ j + 1) (hn : n < j + 2 - y - z) (he : 0 ≤ e y * e z) :
    W n e (j + 1) y z ≤ W n e j y z := by
  unfold W
  set a := j + 2 - y - z with ha
  have ha1 : j + 1 + 2 - y - z = a + 1 := by omega
  rw [ha1]
  have haj : a ≤ j := by omega
  have hP1 : PI n a (j + 1) = PI n a j * ell n j := PI_succ n a j haj
  have hP2 : PI n a (j + 1) = ell n a * PI n (a + 1) (j + 1) := PI_bot n a (j + 1) (by omega)
  have hlj : 0 < ell n j := ell_pos n j (by omega)
  have hla : 0 < ell n a := ell_pos n a hn
  have hPa : 0 < PI n a j := PI_pos n a j hn
  have hPa1 : 0 < PI n (a + 1) (j + 1) := PI_pos n _ _ (by omega)
  have key : PI n (a + 1) (j + 1) * ell n a = PI n a j * ell n j := by
    rw [mul_comm, ← hP2, hP1, mul_comm]
  have hE : (0 : ℚ) ≤ (e y : ℚ) * e z := by exact_mod_cast he
  have hsum : (a : ℚ) + y + z = j + 2 := by exact_mod_cast (by omega : a + y + z = j + 2)
  have hz' : 2 * (z : ℚ) + y ≤ j + 1 := by exact_mod_cast hz
  have hyz' : (3 : ℚ) ≤ y + z := by exact_mod_cast hyz
  have hn' : (n : ℚ) < a := by exact_mod_cast hn
  have h1 : 0 ≤ (j : ℚ) + 2 + y - z := by linarith
  have hmain : ((j : ℚ) + 1 + 1 + y - z) * ell n a ≤ ((j : ℚ) + 1 + y - z) * ell n j := by
    unfold ell
    have hd1 : 1 ≤ (y : ℚ) + z - 2 := by linarith
    have ha' : (a : ℚ) = j + 2 - y - z := by linarith
    rw [ha']
    by_cases hc : (z : ℚ) ≤ y + n + 2
    · nlinarith [mul_nonneg (sub_nonneg.2 hd1) h1]
    · have hc := not_le.1 hc
      have hn0 : (0 : ℚ) ≤ n := by positivity
      have hy1' : (1 : ℚ) ≤ y := by exact_mod_cast hy1
      have hd2 : 2 ≤ (y : ℚ) + z - 2 := by linarith
      nlinarith [mul_nonneg (sub_nonneg.2 hd2) h1]
  rw [div_le_div_iff₀ hPa1 hPa]
  push_cast
  have h5 : ((((j : ℚ) + 1 + 1 + y - z) * ((e y : ℚ) * e z)) * PI n a j) * ell n a ≤
      ((((j : ℚ) + 1 + y - z) * ((e y : ℚ) * e z)) * PI n (a + 1) (j + 1)) * ell n a := by
    calc ((((j : ℚ) + 1 + 1 + y - z) * ((e y : ℚ) * e z)) * PI n a j) * ell n a
        = ((e y : ℚ) * e z) * PI n a j * (((j : ℚ) + 1 + 1 + y - z) * ell n a) := by ring
      _ ≤ ((e y : ℚ) * e z) * PI n a j * (((j : ℚ) + 1 + y - z) * ell n j) := by
          gcongr
      _ = (((j : ℚ) + 1 + y - z) * ((e y : ℚ) * e z)) * (PI n (a + 1) (j + 1) * ell n a) := by
          rw [key]; ring
      _ = _ := by ring
  exact le_of_mul_le_mul_right h5 hla

end DSS.EchoFreeS
