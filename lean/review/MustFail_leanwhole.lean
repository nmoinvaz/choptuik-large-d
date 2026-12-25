import DSS.EchoFreeSRoute
import DSS.EchoFreeSInst
import DSS.EchoFreeLimit
import DSS.EchoFreeCount
import DSS.EchoFreeContractInt
import DSS.EchoFreeContractPath

/-!
#1329 part 3: mutated statements of `DSS/EchoFreeS*.lean`, `EchoFreeLimit.lean`, `EchoFreeCount.lean`,
`EchoFreeContract*.lean` (proof/FORMAL.md rows 58 to 60). This file must NOT compile. From `lean/`:

    lake env lean review/MustFail_leanwhole.lean     -- exit 1, with 41 errors

Each `wrong_x` is the statement of the theorem `x` with one number, one inequality or one hypothesis changed, so that
it is false or unprovable; the proof is `by apply x <;> assumption`, which must fail to unify. The helper lemmas
`seqG_*`, `Fb_congr`, `W_anti`, `Gq_mono`, `PI_*`, `sum_le_via_map*`, `env_*`, `getD_run` are broken through their users.
-/

set_option autoImplicit false

open DSS.EchoFreeS

-- b_four: the zero of S is n = 4, not 5
theorem wrong_b_four (j : ℕ) (hj : 2 ≤ j) : b 5 j = 0 := by apply b_four <;> assumption

-- b_decomp: the coefficient is 4j − n
theorem wrong_b_decomp (n : ℤ) (j : ℕ) (hj : 3 ≤ j) :
    b n j = (4 * (j : ℤ) + 1 - n) * b n (j - 1) + Rest n j := by apply b_decomp <;> assumption

-- restBound: the weight is j + 1 + y − z
theorem wrong_restBound (n : ℤ) (j : ℕ) (hj : 5 ≤ j) (e : ℕ → ℤ)
    (he : ∀ k, 1 ≤ k → k ≤ j - 2 → |tau (b n) k| ≤ e k) :
    |Rest n j| ≤ ∑ y ∈ Rj j, ((j : ℤ) + y.1 - y.2) * (e y.1 * e y.2 * |b n (j + 1 - y.1 - y.2)|) := by
  apply restBound <;> assumption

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

-- Aq_step: the ratio is 1/2, not 1/4
theorem wrong_Aq_step (n : ℕ) (e : ℕ → ℤ) (M : ℕ) (hM : 3 * n + 8 ≤ 2 * M) (h0 : 0 ≤ e M)
    (hu : (e (M + 1) : ℚ) ≤ uu n (M + 1) * (e M : ℚ)) : Aq n e (M + 1) ≤ 1 / 4 * Aq n e M := by
  apply Aq_step <;> assumption

-- Gq_step: the ratio is 3/4, not 1/2
theorem wrong_Gq_step (n : ℕ) (e : ℕ → ℤ) (M μ : ℕ) (hMn : n + 2 ≤ M) (hμ1 : 1 ≤ μ) (hμM : μ < M)
    (h0 : 0 ≤ e μ) (hu : (e (μ + 1) : ℚ) ≤ uu n (μ + 1) * (e μ : ℚ)) :
    Gq n e M (μ + 1) ≤ 1 / 2 * Gq n e M μ := by
  apply Gq_step <;> assumption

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

-- Wsum_le: the constant is 12, not 6
theorem wrong_Wsum_le (n J j1 y0 : ℕ) (e : ℕ → ℤ) (hJ : 3 * n + 8 ≤ 2 * J) (hj1 : 3 * J + 2 ≤ j1)
    (hy0 : 3 * y0 ≤ j1 + 2) (hJy : J ≤ y0) (he0 : ∀ k, 0 ≤ e k)
    (hu : ∀ k, J ≤ k → (e (k + 1) : ℚ) ≤ uu n (k + 1) * (e k : ℚ)) (j : ℕ) (hj : j1 ≤ j) :
    ∑ y ∈ Rj j, W n e j y.1 y.2 ≤ ∑ y ∈ Rj j1, W n e j1 y.1 y.2 + 6 * Aq n e y0 * Hq n J y0 e := by
  apply Wsum_le <;> assumption

-- W_two_le: the bound is 3 A G
theorem wrong_W_two_le (n : ℕ) (e : ℕ → ℤ) (j y z : ℕ) (hz1 : 1 ≤ z) (hzy : z ≤ y) (he0 : ∀ k, 0 ≤ e k)
    (hyn : n < y) (hj : 2 * y + z - 1 ≤ j) (hy1 : 1 ≤ y) (hyz : 3 ≤ y + z) :
    W n e j y z ≤ 2 * Aq n e y * Gq n e y z := by
  apply W_two_le <;> assumption

-- tail: the window starts after J, not at J
theorem wrong_tail (n J J1 y0 : ℕ) (σ : ℤ) (hσ : σ = 1 ∨ σ = -1) (hJ : 3 * n + 8 ≤ 2 * J)
    (hJ1 : 3 * J + 1 ≤ J1) (hy0 : 3 * y0 ≤ J1 + 3) (hJy : J ≤ y0) (h0 : 0 < σ * b (n : ℤ) J)
    (hwin : ∀ k, J < k → k ≤ J1 → Win n σ k) (hcert : Cert n J (J1 + 1) y0 (env n J1)) :
    ∀ j, J ≤ j → Win n σ j := by
  apply tail <;> assumption

-- run_inv: the reversed list starts at τ_(m+1), so the index is m + 1 − i, not m − i
theorem wrong_run_inv (n : ℤ) (m : ℕ) :
    (run n m).tD = (List.range (m + 1)).map (fun i => tau (b n) (m - i)) := by
  apply And.left; apply And.right; apply And.right; apply And.left
  exact run_inv n m

-- check_sound: the window holds after J, and J is Jn n
theorem wrong_check_sound (n : ℕ) (h : check n = true) :
    ∃ σ : ℤ, (σ = 1 ∨ σ = -1) ∧ ∀ j, Jn n ≤ j → Win n σ j := by
  apply check_sound <;> assumption

-- aQ_mul_pow: the power is n^(j−1)
theorem wrong_aQ_mul_pow (n : ℕ) (hn : 1 ≤ n) (j : ℕ) (hj : 1 ≤ j) :
    aQ (n : ℚ) j * (n : ℚ) ^ j = (b (n : ℤ) j : ℚ) := by
  apply aQ_mul_pow <;> assumption

-- lateSign_of_check: needs 5 ≤ n (n = 4 is the zero)
theorem wrong_lateSign_four : LateSign 4 := by
  apply lateSign_of_check <;> decide

-- not_lateSign_four: n = 5 has a late sign
theorem wrong_not_lateSign_five : ¬ LateSign 5 := by apply not_lateSign_four

-- check_range: up to 20, not 21
theorem wrong_check_range (n : ℕ) (h1 : 5 ≤ n) (h2 : n ≤ 21) : check n = true := by
  apply check_range <;> assumption

-- infinitely_many_members: the zero lemma is needed
theorem wrong_infinitely_many (n : ℕ) (R : ℕ → ℝ) (member : ℝ → Prop) (hL : LateSign n)
    (hB : BandTransfer n R) : {N : ℝ | member N}.Infinite := by
  apply infinitely_many_members <;> assumption

-- prod_pos_of_sign: sign 2 is not a sign
theorem wrong_prod_pos (R : ℕ → ℝ) (σ : ℝ) (K : ℕ) (h : ∀ k, K ≤ k → 0 < σ * R k) (k : ℕ) (hk : K ≤ k) :
    0 < R k * R (k + 1) := by
  apply prod_pos_of_sign <;> assumption

open DSS.EchoFreeLimit in
-- c_ge: (4k + 1) is the coefficient, not (4k + 2)
theorem wrong_c_ge (k : ℕ) : (4 * k + 2) * c k ≤ c (k + 1) := by apply c_ge

open DSS.EchoFreeLimit in
theorem wrong_factorial_le_c (k : ℕ) : (k + 1).factorial ≤ c k := by apply factorial_le_c

open DSS.EchoFreeLimit PowerSeries in
theorem wrong_c_series_eq :
    F = 1 + PowerSeries.X * F * (F + 4 * PowerSeries.X * derivative F) := by apply c_series_eq

open DSS.EchoFreeLimit in
theorem wrong_c_pos : ∀ k, 1 < c k := by apply c_pos

open DSS.EchoFreeLimit in
theorem wrong_radius : (FormalMultilinearSeries.ofScalars ℝ (fun k => (c k : ℝ))).radius = ⊤ := by
  apply radius_eq_zero

open DSS.EchoFreeCount in
-- count_exists_unique: the derivative must be positive, not only nonnegative
theorem wrong_count_exists_unique (Φ Φ' : ℝ → ℝ) (L₀ c β : ℝ) (hβ : 0 ≤ β)
    (hd : ∀ L, L₀ ≤ L → HasDerivAt Φ (Φ' L) L) (hpos : ∀ L, L₀ ≤ L → 0 ≤ Φ' L)
    (hbd : ∀ L, L₀ ≤ L → |Φ L - (Real.pi * L + c)| ≤ β) (m : ℤ)
    (hm : L₀ ≤ m - (c + β) / Real.pi) : ∃! L, L₀ ≤ L ∧ Φ L = m * Real.pi := by
  apply count_exists_unique <;> assumption

open DSS.EchoFreeCount in
-- count_three_quarters: L lies in [m − 5/4, m − 1/4], not [m − 1, m]
theorem wrong_count_three_quarters (Φ Φ' : ℝ → ℝ) (L₀ : ℝ)
    (hd : ∀ L, L₀ ≤ L → HasDerivAt Φ (Φ' L) L) (hpos : ∀ L, L₀ ≤ L → 0 < Φ' L)
    (hbd : ∀ L, L₀ ≤ L → |Φ L - (Real.pi * L + 3 * Real.pi / 4)| ≤ Real.pi / 2) (m : ℤ)
    (hm : L₀ + 5 / 4 ≤ m) :
    ∃! L, L₀ ≤ L ∧ Φ L = m * Real.pi ∧ (m : ℝ) - 1 ≤ L ∧ L ≤ m := by
  apply count_three_quarters <;> assumption

open DSS.EchoFreeCount in
theorem wrong_nonvacuous (m : ℤ) : ∃! L : ℝ, L = m - 1 / 2 ∧ Real.pi * L + 3 * Real.pi / 4 = m * Real.pi := by
  apply nonvacuous

open DSS.EchoFreeContract in
-- bfun_bound: 17/2 δ, not 8 δ
theorem wrong_bfun_bound (δ : ℝ) (hδ0 : 0 < δ) (hδ : δ ≤ 1 / 32) (a1 a2 a3 e : ℂ) (h1 : ‖a1‖ ≤ δ)
    (h2 : ‖a2‖ ≤ δ) (h3 : ‖a3‖ ≤ δ) (he : ‖e‖ ≤ 1 / 2) : ‖bfun a1 a2 a3 e‖ ≤ 8 * δ := by
  apply bfun_bound <;> assumption

open DSS.EchoFreeContract in
-- bfun_lip: 15/2 δ, not 7 δ
theorem wrong_bfun_lip (δ : ℝ) (hδ0 : 0 < δ) (hδ : δ ≤ 1 / 32) (a1 a2 a3 e e' : ℂ) (h1 : ‖a1‖ ≤ δ)
    (h2 : ‖a2‖ ≤ δ) (h3 : ‖a3‖ ≤ δ) (he : ‖e‖ ≤ 1 / 2) (he' : ‖e'‖ ≤ 1 / 2) :
    ‖bfun a1 a2 a3 e - bfun a1 a2 a3 e'‖ ≤ 7 * δ * ‖e - e'‖ := by
  apply bfun_lip <;> assumption

open DSS.EchoFreeContract in
theorem wrong_sqrt2_34 : 34 * Real.sqrt 2 < 48 := by apply sqrt2_mul_34

open DSS.EchoFreeContract in
theorem wrong_sqrt2_30 : 30 * Real.sqrt 2 < 42 := by apply sqrt2_mul_30

open DSS.EchoFreeContract Complex in
-- path_norm_ge: |path| ≥ R, not R + 1
theorem wrong_path_norm_ge (R : ℝ) (hR : 0 ≤ R) (w : ℂ) (hw : OmegaOne R w) (t : ℝ) (ht : 0 ≤ t) :
    R + 1 ≤ ‖pathPt R w t‖ := by
  apply path_norm_ge <;> assumption

open DSS.EchoFreeContract Complex in
theorem wrong_path_re (R : ℝ) (w : ℂ) (t : ℝ) : (pathPt R w t).re = w.re + 2 * t := by apply path_re

open DSS.EchoFreeContract Complex in
-- path_lip: the speed bound is √2, not 1
theorem wrong_path_lip (R : ℝ) (w : ℂ) (t s : ℝ) : ‖pathPt R w t - pathPt R w s‖ ≤ |t - s| := by
  apply path_lip

open DSS.EchoFreeContract in
theorem wrong_d_ge (R lam : ℝ) (hR : 0 ≤ R) (hl : R ≤ lam) (z : ℂ) (hz : R ≤ ‖z‖) :
    R ≤ min ‖z‖ (Real.pi * lam / 4) := by
  apply d_ge <;> assumption

open DSS.EchoFreeContract in
-- T_ball: the bound is 17/64 √2
theorem wrong_T_ball (a1 a2 a3 g u : ℝ → ℂ)
    (ha1 : ∀ t, 0 ≤ t → ‖a1 t‖ ≤ 1 / 32) (ha2 : ∀ t, 0 ≤ t → ‖a2 t‖ ≤ 1 / 32)
    (ha3 : ∀ t, 0 ≤ t → ‖a3 t‖ ≤ 1 / 32) (hg : ∀ t, 0 ≤ t → ‖g t‖ ≤ Real.sqrt 2)
    (hu : ∀ t, 0 ≤ t → ‖u t‖ ≤ 1 / 2) : ‖Tint a1 a2 a3 g u‖ ≤ 1 / 4 * Real.sqrt 2 := by
  apply T_ball <;> assumption

open DSS.EchoFreeContract in
theorem wrong_sqrt2_17 : 17 / 64 * Real.sqrt 2 < 1 / 4 := by apply sqrt2_17

-- the table of values: b_1(5) is 1, not 0
open DSS.EchoFreeS in
example : (run (5 : ℤ) 0).last = 0 := by decide +kernel
