import DSS.EchoFreeSRoute
import DSS.EchoFreeSInst
import DSS.EchoFreeLimit
import DSS.EchoFreeCount
import DSS.EchoFreeContractPath
import DSS.EchoFreeContractInt

/-!
#1329 part 3: mutated statements of `DSS/EchoFreeS*.lean`, `EchoFreeLimit.lean`, `EchoFreeCount.lean`,
`EchoFreeContract*.lean` (proof/FORMAL.md rows 58 to 60), part 1. This file must NOT compile. From `lean/`:

    lake env lean review/MustFail_leanwhole.lean     -- exit 1, with NERR errors

Each `wrong_x`, declared in the namespace of the library's `x`, is its statement changed so that it is false or
unprovable, with the proof `apply x` (the helper lemmas have a false conjunct `0 = 1` added to their conclusion). Every
break fails because `apply x` cannot close it, not because a name is unknown.
-/

set_option autoImplicit false

namespace DSS.EchoFreeS
open Finset

theorem wrong_preG_le {R : Type*} [Zero R] (F : (ℕ → R) → ℕ → R) {i k : ℕ} (h : i ≤ k) : (preG F k i = seqG F i) ∧ (0 : ℕ) = 1 := by
  apply preG_le <;> assumption

theorem wrong_seqG_zero {R : Type*} [Zero R] (F : (ℕ → R) → ℕ → R) : (seqG F 0 = 0) ∧ (0 : ℕ) = 1 := by
  apply seqG_zero <;> assumption

theorem wrong_seqG_succ {R : Type*} [Zero R] (F : (ℕ → R) → ℕ → R)
    (hF : ∀ f g : ℕ → R, ∀ j, (∀ i < j, f i = g i) → F f j = F g j) (j : ℕ) : (seqG F (j + 1) = F (seqG F) (j + 1)) ∧ (0 : ℕ) = 1 := by
  apply seqG_succ <;> assumption

theorem wrong_tau_of_ne_one (f : ℕ → ℤ) (k : ℕ) (h : k ≠ 1) : (tau f k = f k) ∧ (0 : ℕ) = 1 := by
  apply tau_of_ne_one <;> assumption

theorem wrong_tau_one (f : ℕ → ℤ) : (tau f 1 = 2) ∧ (0 : ℕ) = 1 := by
  apply tau_one <;> assumption

theorem wrong_Fb_congr (n : ℤ) (f g : ℕ → ℤ) (j : ℕ) (h : ∀ i < j, f i = g i) : (Fb n f j = Fb n g j) ∧ (0 : ℕ) = 1 := by
  apply Fb_congr <;> assumption

theorem wrong_b_zero (n : ℤ) : (b n 0 = 0) ∧ (0 : ℕ) = 1 := by
  apply b_zero <;> assumption

theorem wrong_b_one (n : ℤ) : (b n 1 = 1) ∧ (0 : ℕ) = 1 := by
  apply b_one <;> assumption

theorem wrong_b_succ (n : ℤ) (j : ℕ) (hj : 2 ≤ j + 1) : (b n (j + 1) = -n * b n j + ∑ i ∈ Ico 1 (j + 1), (i : ℤ) * b n i * sq (b n) (j + 1 + 1 - i)) ∧ (0 : ℕ) = 1 := by
  apply b_succ <;> assumption

theorem wrong_sq_eq_zero_of (f : ℕ → ℤ) (k : ℕ) (hk : 3 ≤ k) (h : ∀ i, 2 ≤ i → i < k → f i = 0) : (sq f k = 0) ∧ (0 : ℕ) = 1 := by
  apply sq_eq_zero_of <;> assumption

theorem wrong_mem_Pairs {j : ℕ} {q : ℕ × ℕ} : (q ∈ Pairs j ↔ 1 ≤ q.1 ∧ 1 ≤ q.2 ∧ q.1 + q.2 ≤ j) ∧ (0 : ℕ) = 1 := by
  apply mem_Pairs <;> assumption

theorem wrong_b_eq_pairs (n : ℤ) (m : ℕ) (hm : 1 ≤ m) : (b n (m + 1) = -n * b n m + ∑ q ∈ Pairs (m + 1), term n (m + 1) q) ∧ (0 : ℕ) = 1 := by
  apply b_eq_pairs <;> assumption

theorem wrong_mem_Good {j : ℕ} {q : ℕ × ℕ} : (q ∈ Good j ↔ 1 ≤ q.1 ∧ 1 ≤ q.2 ∧ q.1 + q.2 ≤ j ∧ q.1 ≤ j - 2 ∧ q.2 ≤ j - 2 ∧
      j + 1 - q.1 - q.2 ≤ j - 2) ∧ (0 : ℕ) = 1 := by
  apply mem_Good <;> assumption

-- b_decomp: the coefficient is 4j − n
theorem wrong_b_decomp (n : ℤ) (j : ℕ) (hj : 3 ≤ j) :
    b n j = (4 * (j : ℤ) + 1 - n) * b n (j - 1) + Rest n j := by apply b_decomp <;> assumption

theorem wrong_mem_Rj {j : ℕ} {q : ℕ × ℕ} : (q ∈ Rj j ↔ 1 ≤ q.1 ∧ 1 ≤ q.2 ∧ 3 ≤ q.1 + q.2 ∧ 2 * q.1 + q.2 ≤ j + 1 ∧ q.1 + 2 * q.2 ≤ j + 1) ∧ (0 : ℕ) = 1 := by
  apply mem_Rj <;> assumption

theorem wrong_tau_abs_of_ne_one (n : ℤ) (k : ℕ) (hk : k ≠ 1) : (|tau (b n) k| = |b n k|) ∧ (0 : ℕ) = 1 := by
  apply tau_abs_of_ne_one <;> assumption

theorem wrong_abs_b_le_of_tau (n : ℤ) (e : ℕ → ℤ) (k : ℕ) (hk : 1 ≤ k) (h : |tau (b n) k| ≤ e k) : (|b n k| ≤ e k) ∧ (0 : ℕ) = 1 := by
  apply abs_b_le_of_tau <;> assumption

theorem wrong_ite_nonneg' {P : Prop} [Decidable P] {a : ℤ} (h : P → 0 ≤ a) : (0 ≤ (if P then a else 0)) ∧ (0 : ℕ) = 1 := by
  apply ite_nonneg' <;> assumption

theorem wrong_abs_term_le (n : ℤ) (j : ℕ) (e : ℕ → ℤ)
    (he : ∀ k, 1 ≤ k → k ≤ j - 2 → |tau (b n) k| ≤ e k) (q : ℕ × ℕ) (hq : q ∈ Good j) : (|term n j q| ≤
      (if q.2 ≤ q.1 ∧ j + 1 - q.1 - q.2 ≤ q.1 then
        (q.1 : ℤ) * (|b n q.1| * (e q.2 * e (j + 1 - q.1 - q.2))) else 0) +
      (if q.1 ≤ q.2 ∧ j + 1 - q.1 - q.2 ≤ q.2 then
        (q.1 : ℤ) * (e q.1 * (|b n q.2| * e (j + 1 - q.1 - q.2))) else 0) +
      (if q.1 ≤ j + 1 - q.1 - q.2 ∧ q.2 ≤ j + 1 - q.1 - q.2 then
        (q.1 : ℤ) * (e q.1 * (e q.2 * |b n (j + 1 - q.1 - q.2)|)) else 0)) ∧ (0 : ℕ) = 1 := by
  apply abs_term_le <;> assumption

theorem wrong_sum_le_via_map {S T : Finset (ℕ × ℕ)} (φ : ℕ × ℕ → ℕ × ℕ)
    (hinj : ∀ x ∈ S, ∀ y ∈ S, φ x = φ y → x = y) (hmap : ∀ x ∈ S, φ x ∈ T)
    (G F : ℕ × ℕ → ℤ) (hGF : ∀ x ∈ S, G x = F (φ x)) (hF : ∀ y ∈ T, 0 ≤ F y) : (∑ x ∈ S, G x ≤ ∑ y ∈ T, F y) ∧ (0 : ℕ) = 1 := by
  apply sum_le_via_map <;> assumption

-- restBound: the weight is j + 1 + y − z
theorem wrong_restBound (n : ℤ) (j : ℕ) (hj : 5 ≤ j) (e : ℕ → ℤ)
    (he : ∀ k, 1 ≤ k → k ≤ j - 2 → |tau (b n) k| ≤ e k) :
    |Rest n j| ≤ ∑ y ∈ Rj j, ((j : ℤ) + y.1 - y.2) * (e y.1 * e y.2 * |b n (j + 1 - y.1 - y.2)|) := by
  apply restBound <;> assumption

theorem wrong_ell_pos (n k : ℕ) (h : n < k) : (0 < ell n k) ∧ (0 : ℕ) = 1 := by
  apply ell_pos <;> assumption

theorem wrong_PI_pos (n a c : ℕ) (h : n < a) : (0 < PI n a c) ∧ (0 : ℕ) = 1 := by
  apply PI_pos <;> assumption

theorem wrong_PI_self (n a : ℕ) : (PI n a a = 1) ∧ (0 : ℕ) = 1 := by
  apply PI_self <;> assumption

theorem wrong_PI_succ (n a c : ℕ) (h : a ≤ c) : (PI n a (c + 1) = PI n a c * ell n c) ∧ (0 : ℕ) = 1 := by
  apply PI_succ <;> assumption

theorem wrong_PI_bot (n a c : ℕ) (h : a < c) : (PI n a c = ell n a * PI n (a + 1) c) ∧ (0 : ℕ) = 1 := by
  apply PI_bot <;> assumption

theorem wrong_PI_split (n a m c : ℕ) (h1 : a ≤ m) (h2 : m ≤ c) : (PI n a c = PI n a m * PI n m c) ∧ (0 : ℕ) = 1 := by
  apply PI_split <;> assumption

theorem wrong_pos_of_win (n J : ℕ) (σ : ℤ) (hJ : n < J) (h0 : 0 < σ * b (n : ℤ) J) (t : ℕ)
    (hw : ∀ k, J < k → k ≤ t → Win n σ k) : (∀ k, J ≤ k → k ≤ t → 0 < σ * b (n : ℤ) k) ∧ (0 : ℕ) = 1 := by
  apply pos_of_win <;> assumption

-- chain: the product of the lower bounds is a lower bound, not an upper one
theorem wrong_chain (n J : ℕ) (σ : ℤ) (hJ : n < J) (h0 : 0 < σ * b (n : ℤ) J) (T : ℕ)
    (hw : ∀ k, J < k → k ≤ T → Win n σ k) (m t : ℕ) (hm : J ≤ m) (hmt : m ≤ t) (htT : t ≤ T) :
    ((σ * b (n : ℤ) t : ℤ) : ℚ) ≤ PI n (m + 1) (t + 1) * ((σ * b (n : ℤ) m : ℤ) : ℚ) := by
  apply chain <;> assumption

-- W_succ_le: the positivity of the product of the lower bounds (n < j + 2 − y − z) is needed
theorem wrong_W_succ_le (n : ℕ) (e : ℕ → ℤ) (j y z : ℕ) (hy1 : 1 ≤ y) (hyz : 3 ≤ y + z)
    (hz : 2 * z + y ≤ j + 1) (hy : 2 * y + z ≤ j + 1) (he : 0 ≤ e y * e z) :
    W n e (j + 1) y z ≤ W n e j y z := by
  apply W_succ_le <;> assumption

-- geom_sum: the sum is at most A y0/(1 − r), not A y0
theorem wrong_geom_sum (A : ℕ → ℚ) (y0 T : ℕ) (r : ℚ) (hr0 : 0 ≤ r) (hr1 : r < 1)
    (hA0 : 0 ≤ A y0) (hnn : ∀ M, y0 ≤ M → M ≤ T → 0 ≤ A M)
    (hstep : ∀ M, y0 ≤ M → M < T → A (M + 1) ≤ r * A M) :
    ∑ M ∈ Finset.Ico y0 (T + 1), A M ≤ A y0 := by
  apply geom_sum <;> assumption

theorem wrong_poly_A (n M : ℕ) (hM : 3 * n + 8 ≤ 2 * M) : (2 * ((M : ℚ) + 1) * uu n (M + 1) * ell n (M + 1) ≤ (M : ℚ) * ell n (2 * M) * ell n (2 * M + 1)) ∧ (0 : ℕ) = 1 := by
  apply poly_A <;> assumption

-- Aq_step: the ratio is 1/2, not 1/4
theorem wrong_Aq_step (n : ℕ) (e : ℕ → ℤ) (M : ℕ) (hM : 3 * n + 8 ≤ 2 * M) (h0 : 0 ≤ e M)
    (hu : (e (M + 1) : ℚ) ≤ uu n (M + 1) * (e M : ℚ)) : Aq n e (M + 1) ≤ 1 / 4 * Aq n e M := by
  apply Aq_step <;> assumption

-- Gq_step: the ratio is 3/4, not 1/2
theorem wrong_Gq_step (n : ℕ) (e : ℕ → ℤ) (M μ : ℕ) (hMn : n + 2 ≤ M) (hμ1 : 1 ≤ μ) (hμM : μ < M)
    (h0 : 0 ≤ e μ) (hu : (e (μ + 1) : ℚ) ≤ uu n (μ + 1) * (e μ : ℚ)) :
    Gq n e M (μ + 1) ≤ 1 / 2 * Gq n e M μ := by
  apply Gq_step <;> assumption

theorem wrong_PI_mono (n a a' k : ℕ) (hn : n < a) (h : a ≤ a') : (PI n a (a + k) ≤ PI n a' (a' + k)) ∧ (0 : ℕ) = 1 := by
  apply PI_mono <;> assumption

theorem wrong_Gq_mono (n : ℕ) (e : ℕ → ℤ) (y0 M μ : ℕ) (hn : n < 2 * y0) (hy : y0 ≤ M) (hμ : 1 ≤ μ)
    (h0 : 0 ≤ e μ) : (Gq n e M μ ≤ Gq n e y0 μ) ∧ (0 : ℕ) = 1 := by
  apply Gq_mono <;> assumption

-- inner_le: the geometric tail is 4 G(J), not 2 G(J)
theorem wrong_inner_le (n J y0 M : ℕ) (e : ℕ → ℤ) (hJ : 3 * n + 8 ≤ 2 * J) (hJy : J ≤ y0) (hyM : y0 ≤ M)
    (he0 : ∀ k, 0 ≤ e k) (hu : ∀ k, J ≤ k → (e (k + 1) : ℚ) ≤ uu n (k + 1) * (e k : ℚ)) :
    ∑ μ ∈ Finset.Ico 1 (M + 1), Gq n e M μ ≤ ∑ μ ∈ Finset.Ico 1 J, Gq n e y0 μ + 2 * Gq n e y0 J := by
  apply inner_le <;> assumption

-- tgt_sum_le: the constant is 6, not 3
theorem wrong_tgt_sum_le (n J y0 T : ℕ) (e : ℕ → ℤ) (hJ : 3 * n + 8 ≤ 2 * J) (hJy : J ≤ y0)
    (he0 : ∀ k, 0 ≤ e k) (hu : ∀ k, J ≤ k → (e (k + 1) : ℚ) ≤ uu n (k + 1) * (e k : ℚ)) :
    ∑ M ∈ Finset.Ico y0 (T + 1), ∑ μ ∈ Finset.Ico 1 (M + 1), 3 * Aq n e M * Gq n e M μ ≤
      3 * Aq n e y0 * (∑ μ ∈ Finset.Ico 1 J, Gq n e y0 μ + 4 * Gq n e y0 J) := by
  apply tgt_sum_le <;> assumption

theorem wrong_Rj_mono {j j' : ℕ} (h : j ≤ j') : (Rj j ⊆ Rj j') ∧ (0 : ℕ) = 1 := by
  apply Rj_mono <;> assumption

theorem wrong_W_anti (n : ℕ) (e : ℕ → ℤ) (y z j0 : ℕ) (hy1 : 1 ≤ y) (hyz : 3 ≤ y + z) (he : 0 ≤ e y * e z)
    (h0 : (y, z) ∈ Rj j0) (hn : n < j0 + 2 - y - z) (j : ℕ) (hj : j0 ≤ j) : (W n e j y z ≤ W n e j0 y z) ∧ (0 : ℕ) = 1 := by
  apply W_anti <;> assumption

-- W_two_le: the bound is 3 A G
theorem wrong_W_two_le (n : ℕ) (e : ℕ → ℤ) (j y z : ℕ) (hz1 : 1 ≤ z) (hzy : z ≤ y) (he0 : ∀ k, 0 ≤ e k)
    (hyn : n < y) (hj : 2 * y + z - 1 ≤ j) (hy1 : 1 ≤ y) (hyz : 3 ≤ y + z) :
    W n e j y z ≤ 2 * Aq n e y * Gq n e y z := by
  apply W_two_le <;> assumption

theorem wrong_W_two_le' (n : ℕ) (e : ℕ → ℤ) (j : ℕ) (y z : ℕ) (hy1 : 1 ≤ y) (hyz : y < z) (he0 : ∀ k, 0 ≤ e k)
    (hzn : n < z) (hj : y + 2 * z - 1 ≤ j) : (W n e j y z ≤ 3 * Aq n e z * Gq n e z y) ∧ (0 : ℕ) = 1 := by
  apply W_two_le' <;> assumption

theorem wrong_sum_le_via_mapQ {S T : Finset (ℕ × ℕ)} (φ : ℕ × ℕ → ℕ × ℕ)
    (hinj : ∀ x ∈ S, ∀ y ∈ S, φ x = φ y → x = y) (hmap : ∀ x ∈ S, φ x ∈ T)
    (G F : ℕ × ℕ → ℚ) (hGF : ∀ x ∈ S, G x ≤ F (φ x)) (hF : ∀ y ∈ T, 0 ≤ F y) : (∑ x ∈ S, G x ≤ ∑ y ∈ T, F y) ∧ (0 : ℕ) = 1 := by
  apply sum_le_via_mapQ <;> assumption

-- Wsum_le: the constant is 12, not 6
theorem wrong_Wsum_le (n J j1 y0 : ℕ) (e : ℕ → ℤ) (hJ : 3 * n + 8 ≤ 2 * J) (hj1 : 3 * J + 2 ≤ j1)
    (hy0 : 3 * y0 ≤ j1 + 2) (hJy : J ≤ y0) (he0 : ∀ k, 0 ≤ e k)
    (hu : ∀ k, J ≤ k → (e (k + 1) : ℚ) ≤ uu n (k + 1) * (e k : ℚ)) (j : ℕ) (hj : j1 ≤ j) :
    ∑ y ∈ Rj j, W n e j y.1 y.2 ≤ ∑ y ∈ Rj j1, W n e j1 y.1 y.2 + 6 * Aq n e y0 * Hq n J y0 e := by
  apply Wsum_le <;> assumption

theorem wrong_env_of_le (n J1 k : ℕ) (h : k ≤ J1) : (env n J1 k = |tau (b (n : ℤ)) k|) ∧ (0 : ℕ) = 1 := by
  apply env_of_le <;> assumption

end DSS.EchoFreeS
