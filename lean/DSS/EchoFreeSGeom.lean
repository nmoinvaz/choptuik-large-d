import DSS.EchoFreeSTail
import Mathlib.Algebra.BigOperators.Intervals

/-!
# The tail lemma, second half: the pairs that enter after j₁ (proof/FORMAL.md row 58; #1329, part 3)

Geometric sums for the pairs (M, μ), μ ≤ M, M ≥ y₀ (the pairs whose third index m = j + 1 − y − z first becomes the
largest at some j > j₁). With A(M) = M e_M / Π_{k=M+1}^{2M−1} ℓ_k and G_M(μ) = e_μ / Π_{k=2M}^{2M+μ−2} ℓ_k:

* `Aq_step`: A(M+1) ≤ A(M)/2 for 2M ≥ 3n + 8 and e_(M+1) ≤ u_(M+1) e_M.
* `Gq_step`: G_M(μ+1) ≤ (3/4) G_M(μ) for μ < M, n + 2 ≤ M and e_(μ+1) ≤ u_(μ+1) e_μ.
* `tgt_sum_le`: Σ_{M=y₀}^{T} Σ_{μ=1}^{M} 3 A(M) G_M(μ) ≤ 6 A(y₀) H, H = Σ_{μ=1}^{J−1} G_(y₀)(μ) + 4 G_(y₀)(J).
-/

set_option autoImplicit false

namespace DSS.EchoFreeS

open Finset

theorem geom_sum (A : ℕ → ℚ) (y0 T : ℕ) (r : ℚ) (hr0 : 0 ≤ r) (hr1 : r < 1)
    (hA0 : 0 ≤ A y0) (hnn : ∀ M, y0 ≤ M → M ≤ T → 0 ≤ A M)
    (hstep : ∀ M, y0 ≤ M → M < T → A (M + 1) ≤ r * A M) :
    ∑ M ∈ Ico y0 (T + 1), A M ≤ A y0 / (1 - r) := by
  have h1r : 0 < 1 - r := by linarith
  have key : ∀ t, y0 + t ≤ T → ∑ k ∈ range (t + 1), A (y0 + k) ≤ (A y0 - r * A (y0 + t)) / (1 - r) := by
    intro t
    induction t with
    | zero =>
      intro _
      simp only [zero_add, range_one, sum_singleton, add_zero]
      rw [le_div_iff₀ h1r]; nlinarith
    | succ t ih =>
      intro ht
      have ih := ih (by omega)
      rw [Finset.sum_range_succ]
      have hs := hstep (y0 + t) (by omega) (by omega)
      rw [← add_assoc]
      have : (A y0 - r * A (y0 + t)) / (1 - r) + A (y0 + t + 1) ≤ (A y0 - r * A (y0 + t + 1)) / (1 - r) := by
        rw [← sub_nonneg]
        have : (A y0 - r * A (y0 + t + 1)) / (1 - r) - ((A y0 - r * A (y0 + t)) / (1 - r) + A (y0 + t + 1))
            = (r * A (y0 + t) - A (y0 + t + 1)) / (1 - r) := by
          field_simp
          ring
        rw [this]
        exact div_nonneg (by linarith) h1r.le
      linarith
  rw [Finset.sum_Ico_eq_sum_range]
  rcases Nat.lt_or_ge T y0 with hlt | hge
  · have : T + 1 - y0 = 0 := by omega
    rw [this]
    simp only [range_zero, sum_empty]
    exact div_nonneg hA0 h1r.le
  · obtain ⟨t, ht⟩ : ∃ t, T + 1 - y0 = t + 1 := ⟨T - y0, by omega⟩
    rw [ht]
    refine le_trans (key t (by omega)) ?_
    have h0 := hnn (y0 + t) (by omega) (by omega)
    apply div_le_div_of_nonneg_right _ h1r.le
    nlinarith

/-- A(M) = M e_M / Π_{k=M+1}^{2M−1} ℓ_k. -/
def Aq (n : ℕ) (e : ℕ → ℤ) (M : ℕ) : ℚ := (M : ℚ) * (e M : ℚ) / PI n (M + 1) (2 * M)

/-- G_M(μ) = e_μ / Π_{k=2M}^{2M+μ−2} ℓ_k. -/
def Gq (n : ℕ) (e : ℕ → ℤ) (M μ : ℕ) : ℚ := (e μ : ℚ) / PI n (2 * M) (2 * M + μ - 1)

/-- The polynomial inequality behind `Aq_step`. -/
theorem poly_A (n M : ℕ) (hM : 3 * n + 8 ≤ 2 * M) :
    2 * ((M : ℚ) + 1) * uu n (M + 1) * ell n (M + 1) ≤ (M : ℚ) * ell n (2 * M) * ell n (2 * M + 1) := by
  obtain ⟨s, hs⟩ : ∃ s : ℕ, 2 * M = 3 * n + 8 + s := ⟨2 * M - (3 * n + 8), by omega⟩
  have hM' : (M : ℚ) = (3 * n + 8 + s) / 2 := by
    have : (2 * M : ℚ) = 3 * n + 8 + s := by exact_mod_cast hs
    linarith
  have hs0 : (0 : ℚ) ≤ s := by positivity
  have hn0 : (0 : ℚ) ≤ n := by positivity
  unfold uu ell
  push_cast
  rw [hM']
  nlinarith [mul_nonneg (mul_nonneg hs0 hs0) hs0, mul_nonneg (mul_nonneg hs0 hs0) hn0,
    mul_nonneg (mul_nonneg hs0 hn0) hn0, mul_nonneg (mul_nonneg hn0 hn0) hn0,
    mul_nonneg hs0 hs0, mul_nonneg hs0 hn0, mul_nonneg hn0 hn0]

theorem Aq_step (n : ℕ) (e : ℕ → ℤ) (M : ℕ) (hM : 3 * n + 8 ≤ 2 * M) (h0 : 0 ≤ e M)
    (hu : (e (M + 1) : ℚ) ≤ uu n (M + 1) * (e M : ℚ)) : Aq n e (M + 1) ≤ 1 / 2 * Aq n e M := by
  unfold Aq
  have h2 : 2 * (M + 1) = 2 * M + 2 := by ring
  rw [h2]
  have hM1 : n < M + 1 := by omega
  have hP : 0 < PI n (M + 1) (2 * M) := PI_pos n _ _ hM1
  have hP' : 0 < PI n (M + 1 + 1) (2 * M + 2) := PI_pos n _ _ (by omega)
  have hl1 : 0 < ell n (M + 1) := ell_pos n _ hM1
  have key : PI n (M + 1 + 1) (2 * M + 2) * ell n (M + 1) =
      PI n (M + 1) (2 * M) * ell n (2 * M) * ell n (2 * M + 1) := by
    have a1 : PI n (M + 1) (2 * M + 2) = ell n (M + 1) * PI n (M + 1 + 1) (2 * M + 2) :=
      PI_bot n _ _ (by omega)
    have a2 : PI n (M + 1) (2 * M + 2) =
        PI n (M + 1) (2 * M) * ell n (2 * M) * ell n (2 * M + 1) := by
      rw [show 2 * M + 2 = (2 * M + 1) + 1 by ring, PI_succ n _ _ (by omega), PI_succ n _ _ (by omega)]
    rw [mul_comm, ← a1, a2]
  have he0 : (0 : ℚ) ≤ e M := by exact_mod_cast h0
  have hpoly := poly_A n M hM
  have step : 2 * (((M + 1 : ℕ) : ℚ) * (e (M + 1) : ℚ)) * ell n (M + 1) ≤
      (M : ℚ) * (e M : ℚ) * ell n (2 * M) * ell n (2 * M + 1) := by
    push_cast
    calc 2 * (((M : ℚ) + 1) * (e (M + 1) : ℚ)) * ell n (M + 1)
        ≤ 2 * (((M : ℚ) + 1) * (uu n (M + 1) * (e M : ℚ))) * ell n (M + 1) := by gcongr
      _ = (e M : ℚ) * (2 * ((M : ℚ) + 1) * uu n (M + 1) * ell n (M + 1)) := by ring
      _ ≤ (e M : ℚ) * ((M : ℚ) * ell n (2 * M) * ell n (2 * M + 1)) := by gcongr
      _ = _ := by ring
  rw [div_le_iff₀ hP']
  have h3 : 1 / 2 * ((M : ℚ) * (e M : ℚ) / PI n (M + 1) (2 * M)) * PI n (M + 1 + 1) (2 * M + 2) =
      ((M : ℚ) * (e M : ℚ) * PI n (M + 1 + 1) (2 * M + 2)) / (2 * PI n (M + 1) (2 * M)) := by
    field_simp
  rw [h3, le_div_iff₀ (by positivity)]
  refine le_of_mul_le_mul_right ?_ hl1
  calc ((M + 1 : ℕ) : ℚ) * (e (M + 1) : ℚ) * (2 * PI n (M + 1) (2 * M)) * ell n (M + 1)
      = PI n (M + 1) (2 * M) * (2 * (((M + 1 : ℕ) : ℚ) * (e (M + 1) : ℚ)) * ell n (M + 1)) := by ring
    _ ≤ PI n (M + 1) (2 * M) * ((M : ℚ) * (e M : ℚ) * ell n (2 * M) * ell n (2 * M + 1)) := by gcongr
    _ = (M : ℚ) * (e M : ℚ) * (PI n (M + 1 + 1) (2 * M + 2) * ell n (M + 1)) := by rw [key]; ring
    _ = _ := by ring

theorem Gq_step (n : ℕ) (e : ℕ → ℤ) (M μ : ℕ) (hMn : n + 2 ≤ M) (hμ1 : 1 ≤ μ) (hμM : μ < M) (h0 : 0 ≤ e μ)
    (hu : (e (μ + 1) : ℚ) ≤ uu n (μ + 1) * (e μ : ℚ)) : Gq n e M (μ + 1) ≤ 3 / 4 * Gq n e M μ := by
  unfold Gq
  have hc : 2 * M + (μ + 1) - 1 = (2 * M + μ - 1) + 1 := by omega
  rw [hc, PI_succ n _ _ (by omega)]
  have hP : 0 < PI n (2 * M) (2 * M + μ - 1) := PI_pos n _ _ (by omega)
  have hl : 0 < ell n (2 * M + μ - 1) := ell_pos n _ (by omega)
  have he0 : (0 : ℚ) ≤ e μ := by exact_mod_cast h0
  have hq : uu n (μ + 1) ≤ 3 / 4 * ell n (2 * M + μ - 1) := by
    have h1 : ((2 * M + μ - 1 : ℕ) : ℚ) = 2 * M + μ - 1 := by
      have : (2 * M + μ - 1 : ℕ) + 1 = 2 * M + μ := by omega
      have h2 : (((2 * M + μ - 1 : ℕ) + 1 : ℕ) : ℚ) = ((2 * M + μ : ℕ) : ℚ) := by rw [this]
      push_cast at h2
      linarith
    have hM' : (n : ℚ) + 2 ≤ M := by exact_mod_cast hMn
    have hμ' : (μ : ℚ) + 1 ≤ M := by exact_mod_cast hμM
    unfold uu ell
    push_cast
    rw [h1]
    nlinarith
  rw [div_le_iff₀ (by positivity)]
  have : 3 / 4 * ((e μ : ℚ) / PI n (2 * M) (2 * M + μ - 1)) * (PI n (2 * M) (2 * M + μ - 1) * ell n (2 * M + μ - 1))
      = 3 / 4 * (e μ : ℚ) * ell n (2 * M + μ - 1) := by
    field_simp
  rw [this]
  calc (e (μ + 1) : ℚ) ≤ uu n (μ + 1) * (e μ : ℚ) := hu
    _ ≤ 3 / 4 * ell n (2 * M + μ - 1) * (e μ : ℚ) := by gcongr
    _ = _ := by ring

theorem PI_mono (n a a' k : ℕ) (hn : n < a) (h : a ≤ a') : PI n a (a + k) ≤ PI n a' (a' + k) := by
  unfold PI
  rw [Finset.prod_Ico_eq_prod_range, Finset.prod_Ico_eq_prod_range]
  simp only [Nat.add_sub_cancel_left]
  apply Finset.prod_le_prod₀
  · intro i _
    exact (ell_pos n _ (by omega)).le
  · intro i _
    unfold ell
    have : ((a + i : ℕ) : ℚ) ≤ ((a' + i : ℕ) : ℚ) := by exact_mod_cast (by omega)
    push_cast at this ⊢
    linarith

theorem Gq_mono (n : ℕ) (e : ℕ → ℤ) (y0 M μ : ℕ) (hn : n < 2 * y0) (hy : y0 ≤ M) (hμ : 1 ≤ μ)
    (h0 : 0 ≤ e μ) : Gq n e M μ ≤ Gq n e y0 μ := by
  unfold Gq
  have h1 : 2 * M + μ - 1 = 2 * M + (μ - 1) := by omega
  have h2 : 2 * y0 + μ - 1 = 2 * y0 + (μ - 1) := by omega
  rw [h1, h2]
  have hP := PI_pos n (2 * y0) (2 * y0 + (μ - 1)) hn
  have hle := PI_mono n (2 * y0) (2 * M) (μ - 1) hn (by omega)
  exact div_le_div_of_nonneg_left (by exact_mod_cast h0) hP hle

theorem inner_le (n J y0 M : ℕ) (e : ℕ → ℤ) (hJ : 3 * n + 8 ≤ 2 * J) (hJy : J ≤ y0) (hyM : y0 ≤ M)
    (he0 : ∀ k, 0 ≤ e k) (hu : ∀ k, J ≤ k → (e (k + 1) : ℚ) ≤ uu n (k + 1) * (e k : ℚ)) :
    ∑ μ ∈ Ico 1 (M + 1), Gq n e M μ ≤ ∑ μ ∈ Ico 1 J, Gq n e y0 μ + 4 * Gq n e y0 J := by
  rw [← Finset.sum_Ico_consecutive _ (show 1 ≤ J by omega) (show J ≤ M + 1 by omega)]
  have hn2 : n < 2 * y0 := by omega
  have p1 : ∑ μ ∈ Ico 1 J, Gq n e M μ ≤ ∑ μ ∈ Ico 1 J, Gq n e y0 μ :=
    Finset.sum_le_sum fun μ hμ => by
      rw [mem_Ico] at hμ
      exact Gq_mono n e y0 M μ hn2 hyM hμ.1 (he0 μ)
  have p2 : ∑ μ ∈ Ico J (M + 1), Gq n e M μ ≤ 4 * Gq n e y0 J := by
    have hgeo := geom_sum (Gq n e M) J M (3 / 4) (by norm_num) (by norm_num)
      (by unfold Gq; exact div_nonneg (by exact_mod_cast he0 J) (PI_pos n _ _ (by omega)).le)
      (fun μ _ _ => by unfold Gq; exact div_nonneg (by exact_mod_cast he0 μ) (PI_pos n _ _ (by omega)).le)
      (fun μ hμ hμM => Gq_step n e M μ (by omega) (by omega) hμM (he0 μ) (hu μ hμ))
    have : Gq n e M J / (1 - 3 / 4) = 4 * Gq n e M J := by ring
    rw [this] at hgeo
    have := Gq_mono n e y0 M J hn2 hyM (by omega) (he0 J)
    linarith
  linarith

theorem tgt_sum_le (n J y0 T : ℕ) (e : ℕ → ℤ) (hJ : 3 * n + 8 ≤ 2 * J) (hJy : J ≤ y0)
    (he0 : ∀ k, 0 ≤ e k) (hu : ∀ k, J ≤ k → (e (k + 1) : ℚ) ≤ uu n (k + 1) * (e k : ℚ)) :
    ∑ M ∈ Ico y0 (T + 1), ∑ μ ∈ Ico 1 (M + 1), 3 * Aq n e M * Gq n e M μ ≤
      6 * Aq n e y0 * (∑ μ ∈ Ico 1 J, Gq n e y0 μ + 4 * Gq n e y0 J) := by
  set H := ∑ μ ∈ Ico 1 J, Gq n e y0 μ + 4 * Gq n e y0 J with hH
  have hAnn : ∀ M, y0 ≤ M → 0 ≤ Aq n e M := fun M hM => by
    unfold Aq
    exact div_nonneg (mul_nonneg (by positivity) (by exact_mod_cast he0 M)) (PI_pos n _ _ (by omega)).le
  have hgeo := geom_sum (Aq n e) y0 T (1 / 2) (by norm_num) (by norm_num) (hAnn y0 le_rfl)
    (fun M hM _ => hAnn M hM)
    (fun M hM _ => Aq_step n e M (by omega) (he0 M) (hu M (by omega)))
  have step1 : ∀ M ∈ Ico y0 (T + 1),
      ∑ μ ∈ Ico 1 (M + 1), 3 * Aq n e M * Gq n e M μ ≤ 3 * Aq n e M * H := by
    intro M hM
    rw [mem_Ico] at hM
    rw [← Finset.mul_sum]
    gcongr
    · have := hAnn M hM.1; linarith
    · exact inner_le n J y0 M e hJ hJy hM.1 he0 hu
  refine le_trans (Finset.sum_le_sum step1) ?_
  rw [← Finset.sum_mul, ← Finset.mul_sum]
  have hH0 : 0 ≤ H := by
    rw [hH]
    refine add_nonneg (Finset.sum_nonneg fun μ _ => ?_) (mul_nonneg (by norm_num) ?_)
    · unfold Gq; exact div_nonneg (by exact_mod_cast he0 μ) (PI_pos n _ _ (by omega)).le
    · unfold Gq; exact div_nonneg (by exact_mod_cast he0 J) (PI_pos n _ _ (by omega)).le
  have : Aq n e y0 / (1 - 1 / 2) = 2 * Aq n e y0 := by ring
  rw [this] at hgeo
  nlinarith

end DSS.EchoFreeS
