import DSS.EchoFreeSWsum

/-!
# The tail lemma by induction (proof/FORMAL.md row 58; #1329, part 3)

`tail`: let n ≥ 0 (here the whole number n = D − 2), 3n + 8 ≤ 2J and 3J + 1 ≤ J₁. Suppose σ = ±1, σ b_J > 0 and the
window ℓ_k σ b_(k−1) ≤ σ b_k ≤ u_k σ b_(k−1) holds for J < k ≤ J₁ (`Win`; ℓ_k = 4k − 4n, u_k = 4k + 2n: the note's
"the ratio of successive terms stays within 3 of 4j/n − 1"). If the finite certificate `Cert` holds, then the
window holds for every k > J.

The certificate is a finite sum of rationals built from b_1, …, b_(J₁): `Sold` (the weights at j₁ = J₁ + 1) plus
12 A(y₀) H with y₀ = ⌊(j₁ + 2)/3⌋ (`Cert`). It is decided by the kernel for each n in `EchoFreeS.lean`.
-/

set_option autoImplicit false

namespace DSS.EchoFreeS

open Finset

/-- The upper envelope of |τ_k|: exact up to J₁, then times u_k at each step. -/
def env (n J1 : ℕ) (k : ℕ) : ℤ :=
  if h : k ≤ J1 then |tau (b (n : ℤ)) k| else env n J1 (k - 1) * (4 * (k : ℤ) + 2 * n)
termination_by k
decreasing_by omega

theorem env_of_le (n J1 k : ℕ) (h : k ≤ J1) : env n J1 k = |tau (b (n : ℤ)) k| := by
  rw [env]; simp [h]

theorem env_succ (n J1 k : ℕ) (h : J1 ≤ k) :
    env n J1 (k + 1) = env n J1 k * (4 * ((k + 1 : ℕ) : ℤ) + 2 * n) := by
  have hn : ¬ (k + 1 ≤ J1) := by omega
  rw [env]
  simp [hn]

theorem env_nonneg (n J1 : ℕ) (k : ℕ) : 0 ≤ env n J1 k := by
  induction k using Nat.strong_induction_on with
  | _ k ih =>
    rw [env]
    split_ifs with h
    · exact abs_nonneg _
    · have := ih (k - 1) (by omega)
      positivity

/-- The certificate. -/
def Cert (n J j1 y0 : ℕ) (e : ℕ → ℤ) : Prop :=
  ∑ y ∈ Rj j1, W n e j1 y.1 y.2 + 12 * Aq n e y0 * Hq n J y0 e ≤ 3 * (n : ℚ)

theorem abs_eq_of_pos (σ x : ℤ) (hσ : σ = 1 ∨ σ = -1) (h : 0 < σ * x) : |x| = σ * x := by
  rcases hσ with rfl | rfl
  · simp only [one_mul] at h ⊢; exact abs_of_pos h
  · simp only [neg_mul, one_mul] at h ⊢
    rw [abs_of_neg (by linarith)]

theorem abs_mul_sigma (σ x : ℤ) (hσ : σ = 1 ∨ σ = -1) : |σ * x| = |x| := by
  rcases hσ with rfl | rfl <;> simp

theorem env_ratio (n J J1 : ℕ) (σ : ℤ) (hσ : σ = 1 ∨ σ = -1) (hJ : 2 ≤ J)
    (T : ℕ) (hw : ∀ k, J < k → k ≤ T → Win n σ k) (hpos : ∀ k, J ≤ k → k ≤ T → 0 < σ * b (n : ℤ) k)
    (hT : J1 ≤ T) (k : ℕ) (hk : J ≤ k) :
    (env n J1 (k + 1) : ℚ) ≤ uu n (k + 1) * (env n J1 k : ℚ) := by
  by_cases h1 : k + 1 ≤ J1
  · rw [env_of_le n J1 (k + 1) h1, env_of_le n J1 k (by omega)]
    rw [tau_abs_of_ne_one (n : ℤ) (k + 1) (by omega), tau_abs_of_ne_one (n : ℤ) k (by omega)]
    obtain ⟨_, _, h3⟩ := hw (k + 1) (by omega) (by omega)
    have hp1 := hpos (k + 1) (by omega) (by omega)
    have hp0 := hpos k hk (by omega)
    rw [abs_eq_of_pos σ _ hσ hp1, abs_eq_of_pos σ _ hσ hp0]
    simp only [Nat.add_sub_cancel] at h3
    have := (Int.cast_le (R := ℚ)).2 h3
    unfold uu
    push_cast at this ⊢
    linarith
  · have h2 : J1 ≤ k := by omega
    rw [env_succ n J1 k h2]
    unfold uu
    push_cast
    linarith

theorem env_dom (n J J1 : ℕ) (σ : ℤ) (hσ : σ = 1 ∨ σ = -1) (hJ : 2 ≤ J) (hJJ1 : J ≤ J1) (T : ℕ)
    (hw : ∀ k, J < k → k ≤ T → Win n σ k) (hpos : ∀ k, J ≤ k → k ≤ T → 0 < σ * b (n : ℤ) k)
    (k : ℕ) (hkT : k ≤ T) : |tau (b (n : ℤ)) k| ≤ env n J1 k := by
  by_cases hkJ : k ≤ J1
  · rw [env_of_le n J1 k hkJ]
  · have key : ∀ k, J1 ≤ k → k ≤ T → |tau (b (n : ℤ)) k| ≤ env n J1 k := by
      intro k hk
      induction k, hk using Nat.le_induction with
      | base => intro _; rw [env_of_le n J1 J1 le_rfl]
      | succ k hk ih =>
        intro hkT
        have ih := ih (by omega)
        rw [env_succ n J1 k hk]
        rw [tau_abs_of_ne_one (n : ℤ) (k + 1) (by omega)]
        obtain ⟨_, _, h3⟩ := hw (k + 1) (by omega) hkT
        have hp1 := hpos (k + 1) (by omega) hkT
        have hp0 := hpos k (by omega) (by omega)
        rw [abs_eq_of_pos σ _ hσ hp1]
        rw [tau_abs_of_ne_one (n : ℤ) k (by omega)] at ih
        simp only [Nat.add_sub_cancel] at h3
        rw [← abs_eq_of_pos σ _ hσ hp0] at h3
        have : (0 : ℤ) ≤ 4 * ((k + 1 : ℕ) : ℤ) + 2 * n := by positivity
        calc σ * b (n : ℤ) (k + 1) ≤ (4 * ((k + 1 : ℕ) : ℤ) + 2 * n) * |b (n : ℤ) k| := h3
          _ ≤ (4 * ((k + 1 : ℕ) : ℤ) + 2 * n) * env n J1 k := by
              exact mul_le_mul_of_nonneg_left ih this
          _ = _ := by ring
    exact key k (by omega) hkT

theorem win_step (n J J1 y0 : ℕ) (σ : ℤ) (hσ : σ = 1 ∨ σ = -1) (hJ : 3 * n + 8 ≤ 2 * J)
    (hJ1 : 3 * J + 1 ≤ J1) (hy0 : 3 * y0 ≤ J1 + 3) (hJy : J ≤ y0)
    (h0 : 0 < σ * b (n : ℤ) J) (hcert : Cert n J (J1 + 1) y0 (env n J1))
    (j : ℕ) (hj : J1 + 1 ≤ j) (ih : ∀ k, J < k → k < j → Win n σ k) : Win n σ j := by
  have hnJ : n < J := by omega
  have hw : ∀ k, J < k → k ≤ j - 1 → Win n σ k := fun k hk hkt => ih k hk (by omega)
  have hpos : ∀ k, J ≤ k → k ≤ j - 1 → 0 < σ * b (n : ℤ) k := pos_of_win n J σ hnJ h0 (j - 1) hw
  set e := env n J1 with he
  have he0 : ∀ k, 0 ≤ e k := env_nonneg n J1
  have hu : ∀ k, J ≤ k → (e (k + 1) : ℚ) ≤ uu n (k + 1) * (e k : ℚ) :=
    fun k hk => env_ratio n J J1 σ hσ (by omega) (j - 1) hw hpos (by omega) k hk
  have hdom : ∀ k, 1 ≤ k → k ≤ j - 2 → |tau (b (n : ℤ)) k| ≤ e k :=
    fun k _ hk2 => env_dom n J J1 σ hσ (by omega) (by omega) (j - 1) hw hpos k (by omega)
  have hrest := restBound (n : ℤ) j (by omega) e hdom
  have hWs := Wsum_le n J (J1 + 1) y0 e hJ (by omega) hy0 hJy he0 hu j hj
  have hWs3 : ∑ y ∈ Rj j, W n e j y.1 y.2 ≤ 3 * (n : ℚ) := le_trans hWs hcert
  set β : ℚ := ((σ * b (n : ℤ) (j - 1) : ℤ) : ℚ) with hβ
  have hβpos : 0 < β := by
    have := hpos (j - 1) (by omega) le_rfl
    rw [hβ]
    exact_mod_cast this
  have hterm : ∀ y ∈ Rj j, (((j : ℤ) + 1 + y.1 - y.2 : ℤ) : ℚ) *
      (((e y.1 : ℚ) * e y.2) * ((|b (n : ℤ) (j + 1 - y.1 - y.2)| : ℤ) : ℚ)) ≤ β * W n e j y.1 y.2 := by
    intro y hy
    rw [mem_Rj] at hy
    obtain ⟨hy1, hz1, hyz, h2, h3⟩ := hy
    set m := j + 1 - y.1 - y.2 with hm
    have hmJ : J ≤ m := by omega
    have hmj : m ≤ j - 1 := by omega
    have hch := chain n J σ hnJ h0 (j - 1) hw m (j - 1) hmJ hmj le_rfl
    have hj1 : j - 1 + 1 = j := by omega
    rw [hj1] at hch
    have hbm : ((|b (n : ℤ) m| : ℤ) : ℚ) = ((σ * b (n : ℤ) m : ℤ) : ℚ) := by
      rw [abs_eq_of_pos σ _ hσ (hpos m hmJ (by omega))]
    have hmm : m + 1 = j + 2 - y.1 - y.2 := by omega
    have hPI : 0 < PI n (m + 1) j := PI_pos n _ _ (by omega)
    have hw0 : (0 : ℚ) ≤ ((j : ℤ) + 1 + y.1 - y.2 : ℤ) := by
      have : (0 : ℤ) ≤ (j : ℤ) + 1 + y.1 - y.2 := by omega
      exact_mod_cast this
    have hE : (0 : ℚ) ≤ (e y.1 : ℚ) * e y.2 := mul_nonneg (by exact_mod_cast he0 _) (by exact_mod_cast he0 _)
    unfold W
    rw [← hmm]
    have hb' : ((|b (n : ℤ) m| : ℤ) : ℚ) ≤ β / PI n (m + 1) j := by
      rw [le_div_iff₀ hPI, hbm]
      linarith
    have : ((j : ℚ) + 1 + y.1 - y.2) = (((j : ℤ) + 1 + y.1 - y.2 : ℤ) : ℚ) := by push_cast; ring
    rw [this]
    calc (((j : ℤ) + 1 + y.1 - y.2 : ℤ) : ℚ) * (((e y.1 : ℚ) * e y.2) * ((|b (n : ℤ) m| : ℤ) : ℚ))
        ≤ (((j : ℤ) + 1 + y.1 - y.2 : ℤ) : ℚ) * (((e y.1 : ℚ) * e y.2) * (β / PI n (m + 1) j)) := by gcongr
      _ = _ := by field_simp
  have hR : ((|Rest (n : ℤ) j| : ℤ) : ℚ) ≤ 3 * (n : ℚ) * β := by
    have h1 := (Int.cast_le (R := ℚ)).2 hrest
    rw [Int.cast_sum] at h1
    simp only [Int.cast_mul] at h1
    refine le_trans h1 ?_
    refine le_trans (Finset.sum_le_sum hterm) ?_
    rw [← Finset.mul_sum]
    nlinarith
  have hRint : |Rest (n : ℤ) j| ≤ 3 * (n : ℤ) * (σ * b (n : ℤ) (j - 1)) := by
    have : (((|Rest (n : ℤ) j| : ℤ)) : ℚ) ≤ ((3 * (n : ℤ) * (σ * b (n : ℤ) (j - 1)) : ℤ) : ℚ) := by
      push_cast at hR ⊢
      rw [hβ] at hR
      push_cast at hR
      exact hR
    exact_mod_cast this
  have hdec := b_decomp (n : ℤ) j (by omega)
  have hsr : |σ * Rest (n : ℤ) j| ≤ 3 * (n : ℤ) * (σ * b (n : ℤ) (j - 1)) := by
    rw [abs_mul_sigma σ _ hσ]; exact hRint
  obtain ⟨hl, hu'⟩ := abs_le.1 hsr
  have e1 : σ * b (n : ℤ) j = (4 * (j : ℤ) - n) * (σ * b (n : ℤ) (j - 1)) + σ * Rest (n : ℤ) j := by
    rw [hdec]; ring
  have hp := hpos (j - 1) (by omega) le_rfl
  refine ⟨hp, ?_, ?_⟩
  · nlinarith
  · nlinarith

/-- The tail lemma: the window of the finite range, and the certificate, give the window at every k > J. -/
theorem tail (n J J1 y0 : ℕ) (σ : ℤ) (hσ : σ = 1 ∨ σ = -1) (hJ : 3 * n + 8 ≤ 2 * J)
    (hJ1 : 3 * J + 1 ≤ J1) (hy0 : 3 * y0 ≤ J1 + 3) (hJy : J ≤ y0) (h0 : 0 < σ * b (n : ℤ) J)
    (hwin : ∀ k, J < k → k ≤ J1 → Win n σ k) (hcert : Cert n J (J1 + 1) y0 (env n J1)) :
    ∀ j, J < j → Win n σ j := by
  intro j
  induction j using Nat.strong_induction_on with
  | _ j ih =>
    intro hj
    by_cases hle : j ≤ J1
    · exact hwin j hj hle
    · exact win_step n J J1 y0 σ hσ hJ hJ1 hy0 hJy h0 hcert j (by omega) fun k hk hkj => ih k hkj hk

end DSS.EchoFreeS
