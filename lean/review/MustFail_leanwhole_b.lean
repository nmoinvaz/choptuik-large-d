import DSS.EchoFreeSRoute
import DSS.EchoFreeSInst
import DSS.EchoFreeLimit
import DSS.EchoFreeCount
import DSS.EchoFreeContractPath
import DSS.EchoFreeContractInt

/-!
#1329 part 3: mutated statements of `DSS/EchoFreeS*.lean`, `EchoFreeLimit.lean`, `EchoFreeCount.lean`,
`EchoFreeContract*.lean` (proof/FORMAL.md rows 58 to 60), part 2. This file must NOT compile. From `lean/`:

    lake env lean review/MustFail_leanwhole_b.lean     -- exit 1, with NERR errors

Each `wrong_x`, declared in the namespace of the library's `x`, is its statement changed so that it is false or
unprovable, with the proof `apply x` (the helper lemmas have a false conjunct `0 = 1` added to their conclusion). Every
break fails because `apply x` cannot close it, not because a name is unknown.
-/

set_option autoImplicit false

namespace DSS.EchoFreeS
open Finset

theorem wrong_env_succ (n J1 k : ℕ) (h : J1 ≤ k) : (env n J1 (k + 1) = env n J1 k * (4 * ((k + 1 : ℕ) : ℤ) + 2 * n)) ∧ (0 : ℕ) = 1 := by
  apply env_succ <;> assumption

theorem wrong_env_nonneg (n J1 : ℕ) (k : ℕ) : (0 ≤ env n J1 k) ∧ (0 : ℕ) = 1 := by
  apply env_nonneg <;> assumption

theorem wrong_abs_eq_of_pos (σ x : ℤ) (hσ : σ = 1 ∨ σ = -1) (h : 0 < σ * x) : (|x| = σ * x) ∧ (0 : ℕ) = 1 := by
  apply abs_eq_of_pos <;> assumption

theorem wrong_abs_mul_sigma (σ x : ℤ) (hσ : σ = 1 ∨ σ = -1) : (|σ * x| = |x|) ∧ (0 : ℕ) = 1 := by
  apply abs_mul_sigma <;> assumption

theorem wrong_env_ratio (n J J1 : ℕ) (σ : ℤ) (hσ : σ = 1 ∨ σ = -1) (hJ : 2 ≤ J)
    (T : ℕ) (hw : ∀ k, J < k → k ≤ T → Win n σ k) (hpos : ∀ k, J ≤ k → k ≤ T → 0 < σ * b (n : ℤ) k)
    (hT : J1 ≤ T) (k : ℕ) (hk : J ≤ k) : ((env n J1 (k + 1) : ℚ) ≤ uu n (k + 1) * (env n J1 k : ℚ)) ∧ (0 : ℕ) = 1 := by
  apply env_ratio <;> assumption

theorem wrong_env_dom (n J J1 : ℕ) (σ : ℤ) (hσ : σ = 1 ∨ σ = -1) (hJ : 2 ≤ J) (hJJ1 : J ≤ J1) (T : ℕ)
    (hw : ∀ k, J < k → k ≤ T → Win n σ k) (hpos : ∀ k, J ≤ k → k ≤ T → 0 < σ * b (n : ℤ) k)
    (k : ℕ) (hkT : k ≤ T) : (|tau (b (n : ℤ)) k| ≤ env n J1 k) ∧ (0 : ℕ) = 1 := by
  apply env_dom <;> assumption

theorem wrong_win_step (n J J1 y0 : ℕ) (σ : ℤ) (hσ : σ = 1 ∨ σ = -1) (hJ : 3 * n + 8 ≤ 2 * J)
    (hJ1 : 3 * J + 1 ≤ J1) (hy0 : 3 * y0 ≤ J1 + 3) (hJy : J ≤ y0)
    (h0 : 0 < σ * b (n : ℤ) J) (hcert : Cert n J (J1 + 1) y0 (env n J1))
    (j : ℕ) (hj : J1 + 1 ≤ j) (ih : ∀ k, J < k → k < j → Win n σ k) : (Win n σ j) ∧ (0 : ℕ) = 1 := by
  apply win_step <;> assumption

-- tail: the window starts after J, not at J
theorem wrong_tail (n J J1 y0 : ℕ) (σ : ℤ) (hσ : σ = 1 ∨ σ = -1) (hJ : 3 * n + 8 ≤ 2 * J)
    (hJ1 : 3 * J + 1 ≤ J1) (hy0 : 3 * y0 ≤ J1 + 3) (hJy : J ≤ y0) (h0 : 0 < σ * b (n : ℤ) J)
    (hwin : ∀ k, J < k → k ≤ J1 → Win n σ k) (hcert : Cert n J (J1 + 1) y0 (env n J1)) :
    ∀ j, J ≤ j → Win n σ j := by
  apply tail <;> assumption

theorem wrong_dot_append_single (xs ys : List ℤ) (x y : ℤ) (h : xs.length = ys.length) : (dot (xs ++ [x]) (ys ++ [y]) = dot xs ys + x * y) ∧ (0 : ℕ) = 1 := by
  apply dot_append_single <;> assumption

theorem wrong_dot_map_range (f g : ℕ → ℤ) (k : ℕ) : (dot ((List.range k).map f) ((List.range k).map g) = ∑ i ∈ range k, f i * g i) ∧ (0 : ℕ) = 1 := by
  apply dot_map_range <;> assumption

-- run_inv: the reversed list starts at τ_(m+1), so the index is m + 1 − i, not m − i
theorem wrong_run_inv (n : ℤ) (m : ℕ) :
    (run n m).tD = (List.range (m + 1)).map (fun i => tau (b n) (m - i)) := by
  apply And.left; apply And.right; apply And.right; apply And.left
  exact run_inv n m

theorem wrong_PIr_eq (n j d : ℕ) (hd : d ≤ j) : (PIr n j d = PI n (j - d) j) ∧ (0 : ℕ) = 1 := by
  apply PIr_eq <;> assumption

theorem wrong_PIf_eq (n a m : ℕ) : (PIf n a m = PI n a (a + m)) ∧ (0 : ℕ) = 1 := by
  apply PIf_eq <;> assumption

theorem wrong_CertT_imp (n J j1 y0 : ℕ) (e : ℕ → ℤ) (hy0 : 1 ≤ y0) (hJ : 1 ≤ J) (h : CertT n J j1 y0 e) : (Cert n J j1 y0 e) ∧ (0 : ℕ) = 1 := by
  apply CertT_imp <;> assumption

theorem wrong_getD_run (n : ℤ) (m k : ℕ) (hk1 : 1 ≤ k) (hk : k ≤ m + 1) : ((run n m).tA.getD (k - 1) 0 = tau (b n) k) ∧ (0 : ℕ) = 1 := by
  apply getD_run <;> assumption

theorem wrong_Cert_congr (n J J1 y0 : ℕ) (e e' : ℕ → ℤ) (hy0 : 1 ≤ y0) (hy0' : y0 ≤ J1) (hJ0 : 1 ≤ J) (hJ : J ≤ J1)
    (h : ∀ k, 1 ≤ k → k ≤ J1 → e k = e' k) (hc : Cert n J (J1 + 1) y0 e) : (Cert n J (J1 + 1) y0 e') ∧ (0 : ℕ) = 1 := by
  apply Cert_congr <;> assumption

theorem wrong_sgn_cases (x : ℤ) : (sgn x = 1 ∨ sgn x = -1) ∧ (0 : ℕ) = 1 := by
  apply sgn_cases <;> assumption

-- check_sound: the window holds after J, and J is Jn n
theorem wrong_check_sound (n : ℕ) (h : check n = true) :
    ∃ σ : ℤ, (σ = 1 ∨ σ = -1) ∧ ∀ j, Jn n ≤ j → Win n σ j := by
  apply check_sound <;> assumption

theorem wrong_Fa_congr (n : ℚ) (f g : ℕ → ℚ) (j : ℕ) (h : ∀ i < j, f i = g i) : (Fa n f j = Fa n g j) ∧ (0 : ℕ) = 1 := by
  apply Fa_congr <;> assumption

theorem wrong_aQ_one (n : ℚ) : (aQ n 1 = 1) ∧ (0 : ℕ) = 1 := by
  apply aQ_one <;> assumption

theorem wrong_aQ_succ (n : ℚ) (m : ℕ) (hm : 1 ≤ m) : (aQ n (m + 1) = -aQ n m + n⁻¹ * ∑ i ∈ Ico 1 (m + 1), (i : ℚ) * aQ n i * sqQ (aQ n) (m + 1 + 1 - i)) ∧ (0 : ℕ) = 1 := by
  apply aQ_succ <;> assumption

-- aQ_mul_pow: the power is n^(j−1)
theorem wrong_aQ_mul_pow (n : ℕ) (hn : 1 ≤ n) (j : ℕ) (hj : 1 ≤ j) :
    aQ (n : ℚ) j * (n : ℚ) ^ j = (b (n : ℤ) j : ℚ) := by
  apply aQ_mul_pow <;> assumption

theorem wrong_lateSign_of_win (n : ℕ) (hn : 1 ≤ n) (σ : ℤ) (hσ : σ = 1 ∨ σ = -1) (J : ℕ) (hJ : n < J)
    (hw : ∀ j, J < j → Win n σ j) : (LateSign n) ∧ (0 : ℕ) = 1 := by
  apply lateSign_of_win <;> assumption

-- lateSign_of_check: needs 5 ≤ n (n = 4 is the zero)
theorem wrong_lateSign_of_check : LateSign 4 := by
  apply lateSign_of_check <;> decide

theorem wrong_check_5_8  : (∀ n ∈ ([5, 6, 7, 8] : List ℕ), check n = true) ∧ (0 : ℕ) = 1 := by
  apply check_5_8 <;> assumption

theorem wrong_check_9_12  : (∀ n ∈ ([9, 10, 11, 12] : List ℕ), check n = true) ∧ (0 : ℕ) = 1 := by
  apply check_9_12 <;> assumption

theorem wrong_check_13_16  : (∀ n ∈ ([13, 14, 15, 16] : List ℕ), check n = true) ∧ (0 : ℕ) = 1 := by
  apply check_13_16 <;> assumption

theorem wrong_check_17_18  : (∀ n ∈ ([17, 18] : List ℕ), check n = true) ∧ (0 : ℕ) = 1 := by
  apply check_17_18 <;> assumption

theorem wrong_check_19  : (∀ n ∈ ([19] : List ℕ), check n = true) ∧ (0 : ℕ) = 1 := by
  apply check_19 <;> assumption

theorem wrong_check_20  : (∀ n ∈ ([20] : List ℕ), check n = true) ∧ (0 : ℕ) = 1 := by
  apply check_20 <;> assumption

-- check_range: up to 20, not 21
theorem wrong_check_range (n : ℕ) (h1 : 5 ≤ n) (h2 : n ≤ 21) : check n = true := by
  apply check_range <;> assumption

theorem wrong_lateSign_range (n : ℕ) (h1 : 5 ≤ n) (h2 : n ≤ 20) : (LateSign n) ∧ (0 : ℕ) = 1 := by
  apply lateSign_range <;> assumption

-- prod_pos_of_sign: sign 2 is not a sign
theorem wrong_prod_pos_of_sign (R : ℕ → ℝ) (σ : ℝ) (K : ℕ) (h : ∀ k, K ≤ k → 0 < σ * R k) (k : ℕ) (hk : K ≤ k) :
    0 < R k * R (k + 1) := by
  apply prod_pos_of_sign <;> assumption

-- infinitely_many_members: the zero lemma is needed
theorem wrong_infinitely_many_members (n : ℕ) (R : ℕ → ℝ) (member : ℝ → Prop) (hL : LateSign n)
    (hB : BandTransfer n R) : {N : ℝ | member N}.Infinite := by
  apply infinitely_many_members <;> assumption

end DSS.EchoFreeS

namespace DSS.EchoFreeLimit
open Finset DSS.EchoFreeS PowerSeries

theorem wrong_Fc_congr (f g : ℕ → ℕ) (j : ℕ) (h : ∀ i < j, f i = g i) : (Fc f j = Fc g j) ∧ (0 : ℕ) = 1 := by
  apply Fc_congr <;> assumption

theorem wrong_c_zero  : (c 0 = 1) ∧ (0 : ℕ) = 1 := by
  apply c_zero <;> assumption

theorem wrong_c_succ (k : ℕ) : (c (k + 1) = ∑ p ∈ antidiagonal k, (∑ q ∈ antidiagonal p.1, c q.1 * c q.2) * ((4 * p.2 + 1) * c p.2)) ∧ (0 : ℕ) = 1 := by
  apply c_succ <;> assumption

theorem wrong_c_one  : (c 1 = 1) ∧ (0 : ℕ) = 1 := by
  apply c_one <;> assumption

theorem wrong_c_pos : ∀ k, 1 < c k := by apply c_pos

-- c_ge: (4k + 1) is the coefficient, not (4k + 2)
theorem wrong_c_ge (k : ℕ) : (4 * k + 2) * c k ≤ c (k + 1) := by apply c_ge

theorem wrong_factorial_le_c (k : ℕ) : (k + 1).factorial ≤ c k := by apply factorial_le_c

theorem wrong_coeff_X_mul_derivative (l : ℕ) : (coeff l (X * derivative F) = (l : ℚ) * c l) ∧ (0 : ℕ) = 1 := by
  apply coeff_X_mul_derivative <;> assumption

theorem wrong_c_series_eq :
    F = 1 + PowerSeries.X * F * (F + 4 * PowerSeries.X * derivative F) := by apply c_series_eq

theorem wrong_radius_eq_zero : (FormalMultilinearSeries.ofScalars ℝ (fun k => (c k : ℝ))).radius = ⊤ := by
  apply radius_eq_zero

end DSS.EchoFreeLimit

namespace DSS.EchoFreeCount
open Set

-- count_exists_unique: the derivative must be positive, not only nonnegative
theorem wrong_count_exists_unique (Φ Φ' : ℝ → ℝ) (L₀ c β : ℝ) (hβ : 0 ≤ β)
    (hd : ∀ L, L₀ ≤ L → HasDerivAt Φ (Φ' L) L) (hpos : ∀ L, L₀ ≤ L → 0 ≤ Φ' L)
    (hbd : ∀ L, L₀ ≤ L → |Φ L - (Real.pi * L + c)| ≤ β) (m : ℤ)
    (hm : L₀ ≤ m - (c + β) / Real.pi) : ∃! L, L₀ ≤ L ∧ Φ L = m * Real.pi := by
  apply count_exists_unique <;> assumption

end DSS.EchoFreeCount
