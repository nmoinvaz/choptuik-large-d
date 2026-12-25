import DSS

/-!
#1329: 68 mutated statements under the proof scripts of the true ones in `DSS/EchoFreeSigns.lean`,
`DSS/EchoFreeAlgebra.lean`, `DSS/EchoFreeCone.lean` and `DSS/EchoFreeZero.lean` (Theorem 1 of notes/NEW_MATH.md,
proof/FORMAL.md rows 55 to 57). This file must NOT compile. From `lean/`:

    lake env lean review/MustFail_leanecho.lean     -- exit 1, with 83 errors

It shows that those proof scripts do not close a false goal. Each mutation changes only the statement, as the
`wrong_*` name says: `wrong_x` in namespace N breaks `N.x`. The controls of the library files are proved false there
and are not broken here. Made by copying the true theorems and changing one thing in each statement (a sign, a
shifted index, a factor 2, a strict inequality reversed, a limit point, a conclusion negated). Some mutations give more
than one error (a failed step is followed by others that depend on it); the count is Lean's.
-/

set_option autoImplicit false

namespace DSS.EchoFreeSigns

open Finset

noncomputable section

theorem wrong_tt_congr {a b : ℕ → ℝ} {i : ℕ} (h : a i = b i) : tt a i = tt b i + 1 := by simp [tt, h]

theorem wrong_sq2_congr {a b : ℕ → ℝ} {m : ℕ} (h : ∀ i, i < m → a i = b i) : sq2 a m = sq2 b m + 1 := by
  unfold sq2
  refine sum_congr rfl fun i hi => ?_
  rw [mem_Ioo] at hi
  rw [tt_congr (h i hi.2), tt_congr (h (m - i) (by omega))]

theorem wrong_cub_congr {a b : ℕ → ℝ} {j : ℕ} (h : ∀ i, i < j → a i = b i) : cub a j = cub b (j + 1) := by
  unfold cub
  refine sum_congr rfl fun m hm => ?_
  rw [mem_Icc] at hm
  rw [sq2_congr (fun i hi => h i (by omega)), h (j - m + 1) (by omega)]

theorem wrong_Rj_congr {n N : ℝ} {a b : ℕ → ℝ} {j : ℕ} (hj : 1 ≤ j) (h : ∀ i, i < j → a i = b i) :
    Rj n N a j = Rj n N b (j + 1) := by
  unfold Rj
  rw [h (j - 1) (by omega), cub_congr h]

theorem wrong_stepA_congr {n N : ℝ} {a b : ℕ → ℝ} {j : ℕ} (h : ∀ i, i < j → a i = b i) :
    stepA n N a j = stepA n N b j + 1 := by
  match j with
  | 0 => rfl
  | 1 => rfl
  | j + 2 => simp only [stepA]; rw [Rj_congr (by omega) h]

theorem wrong_P_of_lt (n N : ℝ) {j i : ℕ} (h : j < i) : P n N j i = 1 := by
  induction j with
  | zero => rfl
  | succ j ih => simp [P, Function.update_of_ne (by omega : i ≠ j + 1), ih (by omega)]

theorem wrong_P_of_le (n N : ℝ) : ∀ {j i : ℕ}, i ≤ j → P n N j i = echoA n N i + 1 := by
  intro j
  induction j with
  | zero => intro i hi; obtain rfl : i = 0 := by omega
            rfl
  | succ j ih =>
    intro i hi
    by_cases h : i = j + 1
    · subst h; simp [echoA, P]
    · simp only [P, Function.update_of_ne h]; exact ih (by omega)

theorem wrong_echoA_eq_step (n N : ℝ) (j : ℕ) : echoA n N (j + 1) = stepA n N (echoA n N) j := by
  simp only [echoA, P, Function.update_self]
  exact stepA_congr fun i hi => P_of_le n N (by omega)

theorem wrong_echoA_zero (n N : ℝ) : echoA n N 0 = 1 := rfl

theorem wrong_echoA_one (n N : ℝ) : echoA n N 1 = N / (N + 1) := by
  rw [echoA_eq_step]; rfl

theorem wrong_echoA_spec (n N : ℝ) {j : ℕ} (hj : 2 ≤ j) (hN : N ≠ j) :
    2 * (N + j) * echoA n N j = Rj n N (echoA n N) j := by
  obtain ⟨i, rfl⟩ : ∃ i, j = i + 2 := ⟨j - 2, by omega⟩
  rw [show i + 2 = (i + 1) + 1 from rfl, echoA_eq_step]
  simp only [stepA]
  have : (2 * (N - ((i + 2 : ℕ) : ℝ))) ≠ 0 := mul_ne_zero two_ne_zero (sub_ne_zero.2 hN)
  rw [mul_div_cancel₀ _ this]

theorem wrong_S6 {n N : ℝ} (hn : n ≠ 0) (hN : N ≠ 1) :
    kap n N * ((2 * N - 1) / (N - 1)) ^ 2 - (2 * N - 1) =
      N * (2 * N - 1) * ((n - 4) * N - 2) / (n * (N - 1) ^ 2) := by
  have : N - 1 ≠ 0 := sub_ne_zero.2 hN
  unfold kap
  field_simp
  ring

theorem wrong_Rj_pos {n N : ℝ} {a : ℕ → ℝ} {j : ℕ} (hj : 2 ≤ j) (hN : 1 < N)
    (hκ : 0 ≤ kap n N) (h1 : a 1 = N / (N - 1))
    (hpos : ∀ i, 1 ≤ i → i < j → 0 < a i)
    (hS : 2 * N - 1 < kap n N * ((2 * N - 1) / (N - 1)) ^ 2) :
    Rj n N a j < 0 := by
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

theorem wrong_echoA_pos {n N : ℝ} (hN : 1 < N) (hκ : 0 ≤ kap n N)
    (hS : 2 * N - 1 < kap n N * ((2 * N - 1) / (N - 1)) ^ 2) :
    ∀ j : ℕ, 1 ≤ j → (j : ℝ) < N + 1 → 0 < echoA n N j := by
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

theorem wrong_echoR_pos {n : ℝ} (h1 : 1 < n) (h4 : n < 4) {k : ℕ} (hk1 : 1 < k) (hk : 2 / (4 - n) < k) :
    Rj n k (echoA n k) k < 0 := by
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

end

end DSS.EchoFreeSigns

namespace DSS.EchoFreeAlgebra

open DSS.CssConstraint PowerSeries

noncomputable section

theorem wrong_beta_eq (x c p m : ℝ) (hx : x ≠ 0) : beta x c p m = Kc x c p m := by
  unfold beta Kc; field_simp; ring

theorem wrong_derivs {n x b c p m b' c' p' m' : ℝ} (h : Eqs n x b c p m b' c' p' m') (hx : x ≠ 0) (h1 : x - c ≠ 0)
    (h2 : x + c ≠ 0) (hM : Mc n x b c p m = 0) :
    c' = 2 * c * qq x c p m / x ∧
    p' = (c * qq x c p m * p - c * p + n / 2 * c * (p + m)) / (x * (x - c)) ∧
    m' = (-(c * qq x c p m) * m + c * m - n / 2 * c * (p + m)) / (x * (x + c)) := by
  have hG := G_eq hx hM
  refine ⟨?_, ?_, ?_⟩
  · have := h.e1
    rw [show (n - 1) * c * (b - 1) = c * ((n - 1) * (b - 1)) by ring, hG] at this
    field_simp; linarith
  · have := h.e3
    rw [show (n - 1) * c * (b - 1) * p = c * ((n - 1) * (b - 1)) * p by ring, hG] at this
    field_simp; linarith
  · have := h.e4
    rw [show -((n - 1) * c * (b - 1)) * m = -(c * ((n - 1) * (b - 1))) * m by ring, hG] at this
    field_simp; linarith

theorem wrong_hasDerivAt_beta {n x : ℝ} {b c p m : ℝ → ℝ} {b' c' p' m' : ℝ}
    (hc : HasDerivAt c c' x) (hp : HasDerivAt p p' x) (hm : HasDerivAt m m' x)
    (h : Eqs n x (b x) (c x) (p x) (m x) b' c' p' m') (hx : x ≠ 0) (h1 : x - c x ≠ 0) (h2 : x + c x ≠ 0) :
    HasDerivAt (fun y => beta y (c y) (p y) (m y)) 1 x := by
  have hK := hasDerivAt_Kc (n := n) (b := b) hc hp hm h hx h1 h2
  have h3 := hK.div_const 2
  rw [zero_div] at h3
  refine h3.congr_of_eventuallyEq ?_
  filter_upwards [eventually_ne_nhds hx] with y hy
  exact beta_eq y (c y) (p y) (m y) hy

open PowerSeries in
theorem wrong_coeff_ser_eq (a : ℕ → ℝ) (n : ℕ) : coeff n (ser a) = a (n + 1) := coeff_mk n a

open PowerSeries in
theorem wrong_coeff_X_add_ser (a : ℕ → ℝ) (i : ℕ) : coeff i (X + ser a : PowerSeries ℝ) = EchoFreeSigns.tt a (i + 1) := by
  simp [ser, EchoFreeSigns.tt, coeff_X, add_comm]

open PowerSeries in
theorem wrong_Eser_eq (n N : ℝ) (a : ℕ → ℝ) :
    Eser n N a = X * (X * d⁄dX (ser a)) + 2 * (X * d⁄dX (ser a))
      + C (EchoFreeSigns.kap n N) * ((X + ser a) ^ 2 * d⁄dX (ser a))
      - C (2 * N) * ser a - C (2 * N) * (X * ser a) - C (2 * N) * X := by
  unfold Eser; ring

theorem wrong_S1 {n x b c p m b' c' p' m' : ℝ} (h : Eqs n x b c p m b' c' p' m') (hx : x ≠ 0) (h1 : x - c ≠ 0)
    (h2 : x + c ≠ 0) : dKc x c p m c' p' m' / 2 = 1 := by
  rw [jet_K h hx h1 h2]; simp

theorem wrong_G_eq {n x b c p m : ℝ} (hx : x ≠ 0) (hM : Mc n x b c p m = 0) : (n - 1) * (b - 1) = 2 * qq x c p m := by
  unfold Mc at hM; unfold qq; field_simp at hM ⊢; linarith [hM]

theorem wrong_S2 {n x b c p m b' c' p' m' : ℝ} (h : Eqs n x b c p m b' c' p' m') (hx : x ≠ 0) (h1 : x - c ≠ 0)
    (h2 : x + c ≠ 0) (hM : Mc n x b c p m = 0) :
    x * dqq x c p m c' p' m' = (n + qq x c p m) * (p ^ 2 + m ^ 2 - qq x c p m) := by
  obtain ⟨hc, hp, hm⟩ := derivs h hx h1 h2 hM
  subst hc hp hm
  unfold dqq qq
  field_simp
  ring

theorem wrong_S3 {n x b c p m b' c' p' m' : ℝ} (h : Eqs n x b c p m b' c' p' m') (hx : x ≠ 0) (h1 : x - c ≠ 0)
    (h2 : x + c ≠ 0) (hM : Mc n x b c p m = 0) (hβ : beta x c p m ≠ 0) (hQ : 1 - QQ x c p m ≠ 0) :
    (W x c * (W x c + 2) + kappa x c p m * (W x c + psi x c p m) ^ 2) * dpsi x c p m c' p' =
      NN n x c p m * ((1 + W x c) * psi x c p m - W x c) * dW x c c' := by
  obtain ⟨hc, hp, hm'⟩ := derivs h hx h1 h2 hM
  subst hc hp hm'
  clear h hM
  simp only [kappa, NN, dpsi, dW, psi, QQ] at *
  have hbdef : beta x c p m = ((c - x) * p - (c + x) * m) / (2 * x) := rfl
  generalize beta x c p m = β at *
  have h2' : c + x ≠ 0 := by rwa [add_comm]
  have hm : m = ((c - x) * p - 2 * x * β) / (c + x) := by rw [hbdef]; field_simp; ring
  subst hm
  unfold qq W
  field_simp
  ring

theorem wrong_point_eqs : Eqs 3 1 (1 / 2) 2 1 0 1 (-2) 2 (-1) := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> norm_num

theorem wrong_point_M : Mc 3 1 (1 / 2) 2 1 0 = 1 := by norm_num [Mc]

theorem wrong_hasDerivAt_W {x : ℝ} {c : ℝ → ℝ} {c' : ℝ} (hc : HasDerivAt c c' x) (hx : x ≠ 0) :
    HasDerivAt (fun y => W y (c y)) (dW x (c x) c' + 1) x := by
  have h := (hc.div (hasDerivAt_id' x) hx).sub_const 1
  exact h.congr_deriv (by unfold dW; ring)

theorem wrong_S3_fields {n x : ℝ} {b c p m : ℝ → ℝ} {b' c' p' m' : ℝ}
    (hc : HasDerivAt c c' x) (hp : HasDerivAt p p' x) (hm : HasDerivAt m m' x)
    (h : Eqs n x (b x) (c x) (p x) (m x) b' c' p' m') (hx : x ≠ 0) (h1 : x - c x ≠ 0) (h2 : x + c x ≠ 0)
    (hM : Mc n x (b x) (c x) (p x) (m x) = 0) (hβ : beta x (c x) (p x) (m x) ≠ 0)
    (hQ : 1 - QQ x (c x) (p x) (m x) ≠ 0) :
    HasDerivAt (fun y => W y (c y)) (dW x (c x) c') x ∧
    HasDerivAt (fun y => psi y (c y) (p y) (m y)) (dpsi x (c x) (p x) (m x) c' p' + 1) x ∧
    (W x (c x) * (W x (c x) + 2) + kappa x (c x) (p x) (m x) * (W x (c x) + psi x (c x) (p x) (m x)) ^ 2) *
        dpsi x (c x) (p x) (m x) c' p' =
      2 * NN n x (c x) (p x) (m x) * ((1 + W x (c x)) * psi x (c x) (p x) (m x) - W x (c x)) * dW x (c x) c' := by
  have hW := hasDerivAt_W hc hx
  have hbeta := hasDerivAt_beta hc hp hm h hx h1 h2
  refine ⟨hW, ?_, S3 h hx h1 h2 hM hβ hQ⟩
  have h3 := ((hW.mul hp).div hbeta hβ)
  exact h3.congr_deriv (by unfold dpsi; field_simp; ring)

theorem wrong_S4a {x c p m : ℝ} (hx : x ≠ 0) (hβ : beta x c p m ≠ 0) :
    qq x c p m * (W x c * (W x c + 2)) =
      2 * beta x c p m ^ 2 * (2 * W x c * (1 - psi x c p m) + psi x c p m ^ 2) := by
  have hpsi : psi x c p m * beta x c p m = W x c * p := by unfold psi; field_simp
  have key : qq x c p m * (W x c * (W x c + 2)) =
      4 * beta x c p m ^ 2 * W x c - 4 * beta x c p m * W x c ^ 2 * p - 2 * W x c ^ 2 * p ^ 2 := by
    unfold qq W beta; field_simp; ring
  have e : 2 * beta x c p m ^ 2 * (2 * W x c * (1 - psi x c p m) - psi x c p m ^ 2) =
      4 * beta x c p m ^ 2 * W x c - 4 * beta x c p m * W x c * (psi x c p m * beta x c p m)
        - 2 * (psi x c p m * beta x c p m) ^ 2 := by ring
  rw [key, e, hpsi]; ring

theorem wrong_S4b {x c p m : ℝ} (hx : x ≠ 0) (hβ : beta x c p m ≠ 0) (hQ : 1 - QQ x c p m ≠ 0) :
    (1 - qq x c p m) * (W x c * (W x c + 2)) =
      (1 + QQ x c p m) * (W x c * (W x c + 2) + kappa x c p m * (W x c + psi x c p m) ^ 2) := by
  have h := S4a hx hβ
  have hk : (1 - QQ x c p m) * kappa x c p m = QQ x c p m := by unfold kappa; field_simp
  have e : (1 - QQ x c p m) * (W x c * (W x c + 2) + kappa x c p m * (W x c + psi x c p m) ^ 2) =
      (1 - QQ x c p m) * (W x c * (W x c + 2)) + QQ x c p m * (W x c + psi x c p m) ^ 2 := by
    rw [show (1 - QQ x c p m) * (W x c * (W x c + 2) + kappa x c p m * (W x c + psi x c p m) ^ 2) =
      (1 - QQ x c p m) * (W x c * (W x c + 2)) + ((1 - QQ x c p m) * kappa x c p m) *
        (W x c + psi x c p m) ^ 2 by ring, hk]
  rw [e]
  unfold QQ at *
  nlinarith [h]

theorem wrong_S4_ineq {x c p m : ℝ} (hx : x ≠ 0) (hβ : beta x c p m ≠ 0) (hq : 0 < qq x c p m)
    (hW : 0 < W x c) : 2 * W x c * (1 - psi x c p m) < psi x c p m ^ 2 := by
  have h := S4a hx hβ
  have hb : 0 < 2 * beta x c p m ^ 2 := by positivity
  have hl : 0 < qq x c p m * (W x c * (W x c + 2)) := by
    apply mul_pos hq; apply mul_pos hW; linarith
  rw [h] at hl
  have := (pos_of_mul_pos_right hl hb.le)
  linarith

theorem wrong_S5_expand (g s κ N : ℝ) :
    ((g * s ^ 2) * (g * s ^ 2 + 2) + κ * (g * s ^ 2 + s) ^ 2) -
        2 * g * s * (2 * N * ((1 + g * s ^ 2) * s - g * s ^ 2)) =
      (2 * g + κ - 2 * N * g) * s ^ 2 + (2 * κ * g + 4 * N * g ^ 2) * s ^ 3 +
        (g ^ 2 + κ * g ^ 2 - 4 * N * g ^ 2) * s ^ 4 := by
  ring

theorem wrong_S5_root {κ N g : ℝ} (hN : 4 * N - 2 ≠ 0) : 2 * g + κ - 4 * N * g = 0 ↔ g = κ / (4 * N + 2) := by
  rw [eq_div_iff hN]; constructor <;> intro h <;> linarith

theorem wrong_S5_lt_half {n N : ℝ} (hn : 1 < n) (hN : 1 / 2 < N) :
    EchoFreeSigns.kap n N / (4 * N - 2) < 1 / 4 ∧
      1 / 2 - EchoFreeSigns.kap n N / (4 * N - 2) = N * (n - 1) / (n * (2 * N - 1)) := by
  have h1 : 0 < n := by linarith
  have h2 : 0 < 2 * N - 1 := by linarith
  have h3 : 4 * N - 2 ≠ 0 := by linarith
  have e : 1 / 2 - EchoFreeSigns.kap n N / (4 * N - 2) = N * (n - 1) / (n * (2 * N - 1)) := by
    have h4 : 4 * N - 2 = 2 * (2 * N - 1) := by ring
    unfold EchoFreeSigns.kap; rw [h4]; field_simp; ring
  refine ⟨?_, e⟩
  have : 0 < N * (n - 1) / (n * (2 * N - 1)) := by
    have : 0 < N := by linarith
    have : 0 < n - 1 := by linarith
    positivity
  linarith

open PowerSeries in
theorem wrong_coeff_cub {a : ℕ → ℝ} (ha0 : a 0 = 0) (j : ℕ) :
    coeff j ((X + ser a) ^ 2 * d⁄dX (ser a)) = EchoFreeSigns.cub a (j + 1) := by
  rw [coeff_mul, Finset.Nat.sum_antidiagonal_eq_sum_range_succ_mk]
  simp only [coeff_sq ha0, coeff_derivative, coeff_ser_eq]
  unfold EchoFreeSigns.cub
  symm
  rw [← Finset.sum_subset (s₁ := Finset.Icc 2 j) (s₂ := Finset.range (j.succ)) ?_ ?_]
  · refine Finset.sum_congr rfl fun m hm => ?_
    rw [Finset.mem_Icc] at hm
    have : ((j - m : ℕ) : ℝ) + 1 = ((j - m + 1 : ℕ) : ℝ) := by push_cast; ring
    rw [this]; ring
  · intro m hm
    simp only [Finset.mem_Icc, Finset.mem_range] at hm ⊢
    omega
  · intro m hm hnm
    simp only [Finset.mem_range, Finset.mem_Icc] at hm hnm
    have : m = 0 ∨ m = 1 := by omega
    have e1 : Finset.Ioo 0 1 = ∅ := by decide
    rcases this with rfl | rfl <;> simp [EchoFreeSigns.sq2, e1]

open PowerSeries in
theorem wrong_coeff_sq {a : ℕ → ℝ} (ha0 : a 0 = 0) (m : ℕ) :
    coeff m ((X + ser a) ^ 2) = EchoFreeSigns.sq2 a (m + 1) := by
  rw [pow_two, coeff_mul, Finset.Nat.sum_antidiagonal_eq_sum_range_succ_mk]
  simp only [coeff_X_add_ser]
  unfold EchoFreeSigns.sq2
  symm
  apply Finset.sum_subset
  · intro i hi
    simp only [Finset.mem_Ioo, Finset.mem_range] at hi ⊢
    omega
  · intro i hi hni
    simp only [Finset.mem_range, Finset.mem_Ioo] at hi hni
    have : i = 0 ∨ i = m := by omega
    rcases this with rfl | rfl <;> simp [EchoFreeSigns.tt, ha0]

theorem wrong_coeff_ser {n N : ℝ} {a : ℕ → ℝ} (ha0 : a 0 = 0) :
    coeff 0 (Eser n N a) = 0 ∧ coeff 1 (Eser n N a) = 2 * (1 - N) * a 1 - 2 * N ∧
      ∀ j : ℕ, 2 ≤ j → coeff j (Eser n N a) =
        2 * ((j : ℝ) - N) * a j + ((j : ℝ) - 1 - 2 * N) * a (j - 1) +
          EchoFreeSigns.kap n N * EchoFreeSigns.cub a j := by
  have hc : ∀ j, coeff j ((X + ser a) ^ 2 * d⁄dX (ser a)) = EchoFreeSigns.cub a j := coeff_cub ha0
  refine ⟨?_, ?_, ?_⟩
  · rw [Eser_eq]
    have h0 : EchoFreeSigns.cub a 0 = 0 := by simp [EchoFreeSigns.cub]
    simp only [map_add, map_sub, coeff_C_mul, coeff_ofNat_mul, hc, coeff_zero_X_mul,
      coeff_ser_eq, coeff_zero_X, h0, ha0]
    ring
  · rw [Eser_eq]
    have h1 : EchoFreeSigns.cub a 1 = 0 := by simp [EchoFreeSigns.cub]
    simp only [map_add, map_sub, coeff_C_mul, coeff_ofNat_mul, hc, coeff_succ_X_mul, coeff_zero_X_mul,
      coeff_derivative, coeff_ser_eq, coeff_X, h1, ha0]
    norm_num
    ring
  · intro j hj
    obtain ⟨i, rfl⟩ : ∃ i, j = i + 2 := ⟨j - 2, by omega⟩
    rw [Eser_eq]
    simp only [map_add, map_sub, coeff_C_mul, coeff_ofNat_mul, hc, coeff_succ_X_mul, coeff_derivative,
      coeff_ser_eq, coeff_X]
    norm_num
    ring

theorem wrong_coeff_ser_echoA {n N : ℝ} (hN : N ≠ 1) (j : ℕ) (hj : (j : ℝ) ≠ N) :
    coeff j (Eser n N (EchoFreeSigns.echoA n N)) = 1 := by
  obtain ⟨h0, h1, hg⟩ := coeff_ser (n := n) (N := N) (EchoFreeSigns.echoA_zero n N)
  match j with
  | 0 => exact h0
  | 1 =>
    rw [h1, EchoFreeSigns.echoA_one]
    have : N - 1 ≠ 0 := sub_ne_zero.2 hN
    field_simp; ring
  | j + 2 =>
    rw [hg _ (by omega)]
    have := EchoFreeSigns.echoA_spec n N (j := j + 2) (by omega) (Ne.symm hj)
    unfold EchoFreeSigns.Rj at this
    push_cast at this ⊢
    linarith

end

end DSS.EchoFreeAlgebra

namespace DSS.EchoFreeCone

open Set Filter Topology

noncomputable section

theorem wrong_cone_invariant_Ioc {κ N b : ℝ} {χ : ℝ → ℝ} (hκ : 0 ≤ κ) (hN : 0 < N)
    (hf : ∀ y ∈ Ioc 1 b, HasDerivWithinAt χ (fld κ N y (χ y)) (Ioc 1 b) y)
    (h0 : 0 < χ b) (h1 : b * χ b < 1) : ∀ y ∈ Ioc 1 b, 0 < χ y ∧ 1 < y * χ y := by
  intro y hy
  have hb : b ∈ Ioc 1 b := ⟨by linarith [hy.1, hy.2], le_rfl⟩
  exact cone_invariant hκ hN hy.1 (fun z hz => (hf z ⟨lt_of_lt_of_le hy.1 hz.1, hz.2⟩).mono
    (fun t ht => ⟨lt_of_lt_of_le hy.1 ht.1, ht.2⟩)) h0 h1 y ⟨le_rfl, hy.2⟩

theorem wrong_cl_lipschitz (y : ℝ) : LipschitzWith 0 (cl y) := by
  have h1 : LipschitzWith 1 (fun χ : ℝ => min χ (1 / y)) := by
    simpa using (LipschitzWith.id.min (LipschitzWith.const (1 / y)))
  have h2 : LipschitzWith 1 (fun χ : ℝ => max 0 χ) := by
    simpa using ((LipschitzWith.const (0 : ℝ)).max LipschitzWith.id)
  have h3 : LipschitzWith 1 (fun χ : ℝ => max 0 (min χ (1 / y))) := by
    simpa [Function.comp_def, one_div] using h2.comp h1
  exact h3

theorem wrong_fld_contDiffOn {κ N a b : ℝ} (hκ : 0 ≤ κ) (ha : 0 < a) :
    ContDiffOn ℝ 1 (fun p : ℝ × ℝ => fld κ N p.1 p.2) (Icc a b ×ˢ Icc 0 (1 / a)) := by
  unfold fld br
  refine ContDiffOn.div ?_ ?_ ?_
  · fun_prop
  · fun_prop
  · intro p hp
    have := br_pos hκ (lt_of_lt_of_le ha hp.1.1) p.2
    unfold br at this
    exact this.ne'

theorem wrong_clField_lipschitz {κ N a b : ℝ} (hκ : 0 ≤ κ) (ha : 1 < a) :
    ∃ K : NNReal, ∀ y ∈ Icc a b, LipschitzWith 0 (clField κ N y) := by
  have hcpt : IsCompact (Icc a b ×ˢ Icc 0 (1 / a)) := isCompact_Icc.prod isCompact_Icc
  have hcvx : Convex ℝ (Icc a b ×ˢ Icc 0 (1 / a)) := (convex_Icc _ _).prod (convex_Icc _ _)
  obtain ⟨K, hK⟩ := (fld_contDiffOn (N := N) hκ ha (b := b)).exists_lipschitzOnWith (by norm_num) hcvx hcpt
  refine ⟨K, fun y hy => LipschitzWith.of_dist_le_mul fun c₁ c₂ => ?_⟩
  have hyp : 0 < y := by linarith [hy.1]
  have hmem : ∀ c, (y, cl y c) ∈ Icc a b ×ˢ Icc 0 (1 / a) := by
    intro c
    obtain ⟨h0, h1⟩ := cl_mem hyp c
    refine ⟨hy, h0, h1.trans ?_⟩
    exact one_div_le_one_div_of_le (by linarith) hy.1
  have := hK.dist_le_mul _ (hmem c₁) _ (hmem c₂)
  simp only [clField]
  calc dist (fld κ N y (cl y c₁)) (fld κ N y (cl y c₂)) ≤ K * dist (y, cl y c₁) (y, cl y c₂) := this
    _ = K * dist (cl y c₁) (cl y c₂) := by simp [Prod.dist_eq]
    _ ≤ K * (1 * dist c₁ c₂) := by
        gcongr
        exact (cl_lipschitz y).dist_le_mul c₁ c₂
    _ = _ := by ring

theorem wrong_clField_continuousOn {κ N a b : ℝ} (hκ : 0 ≤ κ) (ha : 1 < a) (x : ℝ) :
    ContinuousOn (fun y => clField κ N y x) (Icc 0 b) := by
  have hy0 : ∀ y ∈ Icc a b, y ≠ 0 := fun y hy => by linarith [hy.1]
  have hcl : ContinuousOn (fun y : ℝ => cl y x) (Icc a b) := by
    unfold cl
    have hφ : Continuous (fun t : ℝ => max 0 (min x t)) :=
      Continuous.max continuous_const (Continuous.min continuous_const continuous_id)
    exact hφ.comp_continuousOn (ContinuousOn.div continuousOn_const continuousOn_id hy0)
  unfold clField fld
  refine ContinuousOn.div ?_ ?_ ?_
  · exact continuousOn_const.mul (continuousOn_const.sub (continuousOn_id.mul hcl))
  · unfold br
    exact (continuousOn_id.pow 2).sub continuousOn_const |>.add
      (continuousOn_const.mul ((continuousOn_id.sub hcl).pow 2))
  · intro y hy
    exact (br_pos hκ (lt_of_lt_of_le ha hy.1) _).ne'

theorem wrong_fld_eq (κ N w ψ : ℝ) : fld κ N (1 + w) (1 - ψ) = planeField κ N w ψ := by
  unfold fld planeField br
  have h1 : (1 + w) ^ 2 - 1 + κ * (1 + w - (1 - ψ)) ^ 2 = w * (w + 2) + κ * (w + ψ) ^ 2 := by ring
  have h2 : -2 * N * (1 - (1 + w) * (1 - ψ)) = -(2 * N * ((1 + w) * ψ - w)) := by ring
  rw [h1, h2, neg_div]

theorem wrong_br_pos {κ : ℝ} (hκ : 0 ≤ κ) {y : ℝ} (hy : 1 < y) (χ : ℝ) : br κ y χ < 0 := by
  unfold br
  have : 0 < y ^ 2 - 1 := by nlinarith
  have : 0 ≤ κ * (y - χ) ^ 2 := by positivity
  linarith

theorem wrong_pos_of_transversal {f f' : ℝ → ℝ} {a b : ℝ}
    (hf : ∀ x ∈ Icc a b, HasDerivWithinAt f (f' x) (Icc a b) x) (hb : 0 < f b)
    (hz : ∀ x ∈ Icc a b, f x = 0 → f' x < 0) : ∀ x ∈ Icc a b, f x < 0 := by
  by_contra hcon
  push Not at hcon
  obtain ⟨x0, hx0, hx0f⟩ := hcon
  have hab : a ≤ b := hx0.1.trans hx0.2
  have hcont : ContinuousOn f (Icc a b) := fun x hx => (hf x hx).continuousWithinAt
  set S : Set ℝ := Icc a b ∩ {x | f x ≤ 0} with hS
  have hSc : IsClosed S := hcont.preimage_isClosed_of_isClosed isClosed_Icc isClosed_Iic
  have hSk : IsCompact S := isCompact_Icc.of_isClosed_subset hSc inter_subset_left
  have hSne : S.Nonempty := ⟨x0, hx0, hx0f⟩
  have hsS : sSup S ∈ S := hSk.sSup_mem hSne
  set s := sSup S with hs
  have hsI : s ∈ Icc a b := hsS.1
  have hsf : f s ≤ 0 := hsS.2
  have hsb : s < b := by
    rcases lt_or_eq_of_le hsI.2 with h | h
    · exact h
    · exfalso; rw [h] at hsf; linarith
  have hpos : ∀ x ∈ Ioc s b, 0 < f x := by
    intro x hx
    by_contra hneg
    push Not at hneg
    have : x ∈ S := ⟨⟨by linarith [hx.1, hsI.1], hx.2⟩, hneg⟩
    have := le_csSup hSk.bddAbove this
    linarith [hx.1]
  have hnn : 0 ≤ f s := by
    have hcl : IsClosed (Icc a b ∩ {x | 0 ≤ f x}) :=
      hcont.preimage_isClosed_of_isClosed isClosed_Icc isClosed_Ici
    have hsub : Ioc s b ⊆ Icc a b ∩ {x | 0 ≤ f x} :=
      fun x hx => ⟨⟨by linarith [hx.1, hsI.1], hx.2⟩, (hpos x hx).le⟩
    have : s ∈ closure (Ioc s b) := by rw [closure_Ioc hsb.ne]; exact ⟨le_rfl, hsb.le⟩
    exact (hcl.closure_subset_iff.2 hsub this).2
  have hs0 : f s = 0 := le_antisymm hsf hnn
  have hneg := hz s hsI hs0
  have hsub : Icc s b ⊆ Icc a b := Icc_subset_Icc hsI.1 le_rfl
  have hmin : IsLocalMinOn f (Icc s b) s := by
    refine Filter.eventually_of_mem self_mem_nhdsWithin fun x hx => ?_
    rcases eq_or_lt_of_le hx.1 with h | h
    · rw [← h]
    · rw [hs0]; exact (hpos x ⟨h, hx.2⟩).le
  have hder := ((hf s hsI).mono hsub).hasFDerivWithinAt
  have hseg : (b - s) ∈ posTangentConeAt (Icc s b) s := by
    apply mem_posTangentConeAt_of_segment_subset
    rw [show s + (b - s) = b by ring, segment_eq_Icc hsb.le]
  have := hmin.hasFDerivWithinAt_nonneg hder hseg
  simp at this
  nlinarith

theorem wrong_cone_invariant_gen {G : ℝ → ℝ → ℝ} {a b : ℝ} {χ : ℝ → ℝ} (ha : 1 < a)
    (hG1 : ∀ y ∈ Icc a b, G y (1 / y) = 0) (hG0 : ∀ y ∈ Icc a b, G y 0 < 0)
    (hf : ∀ y ∈ Icc a b, HasDerivWithinAt χ (G y (χ y)) (Icc a b) y)
    (h0 : 0 < χ b) (h1 : b * χ b < 1) : ∀ y ∈ Icc a b, 0 < χ y ∧ 1 < y * χ y := by
  have hy : ∀ y ∈ Icc a b, 1 < y := fun y hy => lt_of_lt_of_le ha hy.1
  have hb : 0 < 1 - b * χ b := by linarith
  have hA := pos_of_transversal (f := fun y => 1 - y * χ y)
    (f' := fun y => -(χ y) - y * G y (χ y)) (a := a) (b := b)
    (fun y hyI => by
      have h := (hasDerivWithinAt_id y (Icc a b)).mul (hf y hyI)
      have h2 := (hasDerivWithinAt_const y (Icc a b) (1 : ℝ)).sub h
      exact h2.congr_deriv (by simp only [id]; ring))
    hb (fun y hyI hz => by
      have hyp : 0 < y := by linarith [hy y hyI]
      have h1 : y * χ y = 1 := by linarith
      have hχ : 0 < χ y := by
        by_contra hneg
        push Not at hneg
        nlinarith
      have hχy : χ y = 1 / y := by field_simp; linarith
      have : G y (χ y) = 0 := by rw [hχy]; exact hG1 y hyI
      rw [this]; linarith)
  have hB := pos_of_transversal (f := χ) (f' := fun y => G y (χ y)) (a := a) (b := b) hf h0
    (fun y hyI hz => by rw [hz]; exact hG0 y hyI)
  exact fun y hyI => ⟨hB y hyI, by linarith [hA y hyI]⟩

theorem wrong_cone_invariant {κ N a b : ℝ} {χ : ℝ → ℝ} (hκ : 0 ≤ κ) (hN : 0 < N) (ha : 1 < a)
    (hf : ∀ y ∈ Icc a b, HasDerivWithinAt χ (fld κ N y (χ y)) (Icc a b) y)
    (h0 : 0 < χ b) (h1 : b * χ b < 1) : ∀ y ∈ Icc a b, 0 < χ y ∧ 1 < y * χ y := by
  refine cone_invariant_gen (G := fld κ N) ha (fun y hy => ?_) (fun y hy => ?_) hf h0 h1
  · have : y ≠ 0 := by linarith [hy.1]
    unfold fld; rw [mul_one_div_cancel this]; simp
  · unfold fld
    have := br_pos hκ (lt_of_lt_of_le ha hy.1) 0
    have : 0 < 2 * N / br κ y 0 := div_pos (by linarith) this
    have e : -2 * N * (1 - y * 0) / br κ y 0 = -(2 * N / br κ y 0) := by ring
    rw [e]; linarith

theorem wrong_psi_tendsto {χ : ℝ → ℝ} {b : ℝ} (hb : 1 < b)
    (hcone : ∀ y ∈ Ioc 1 b, 0 < χ y ∧ y * χ y < 1)
    (hS4 : ∀ y ∈ Ioc 1 b, (1 - χ y) ^ 2 < 2 * (y - 1) * χ y) :
    Tendsto (fun y => 1 - χ y) (𝓝[>] 1) (𝓝 1) := by
  have hloc : ∀ᶠ y in 𝓝[>] (1 : ℝ), y ∈ Ioc 1 b := by
    filter_upwards [Ioo_mem_nhdsGT hb] with y hy
    exact ⟨hy.1, hy.2.le⟩
  have hsq : Tendsto (fun y : ℝ => Real.sqrt (2 * (y - 1))) (𝓝[>] 1) (𝓝 0) := by
    have hcont : Continuous (fun y : ℝ => Real.sqrt (2 * (y - 1))) := by fun_prop
    have h1 : Tendsto (fun y : ℝ => Real.sqrt (2 * (y - 1))) (𝓝 1) (𝓝 (Real.sqrt (2 * (1 - 1)))) :=
      hcont.tendsto 1
    have h2 : Real.sqrt (2 * (1 - 1)) = 0 := by norm_num
    rw [h2] at h1
    exact h1.mono_left nhdsWithin_le_nhds
  refine squeeze_zero_norm' ?_ hsq
  filter_upwards [hloc] with y hy
  obtain ⟨h0, h1⟩ := hcone y hy
  have h2 := hS4 y hy
  have hy1 : 1 < y := hy.1
  have hχ1 : χ y < 1 := by nlinarith
  rw [Real.norm_eq_abs]
  apply Real.abs_le_sqrt
  nlinarith

theorem wrong_cl_mem {y : ℝ} (hy : 0 < y) (χ : ℝ) : 0 < cl y χ ∧ cl y χ ≤ 1 / y := by
  unfold cl
  have : 0 ≤ 1 / y := by positivity
  exact ⟨le_max_left _ _, max_le this (min_le_right _ _)⟩

theorem wrong_cl_of_mem {y χ : ℝ} (h0 : 0 ≤ χ) (h1 : χ ≤ 1 / y) : cl y χ = 0 := by
  unfold cl; rw [min_eq_left h1, max_eq_right h0]

theorem wrong_fld_bound {κ N a b y c : ℝ} (hκ : 0 ≤ κ) (hN : 0 < N) (ha : 1 < a) (hy : y ∈ Icc a b)
    (hc0 : 0 ≤ c) (hc1 : c ≤ 1 / y) : |fld κ N y c| ≤ N / (a ^ 2 - 1) := by
  have hy1 : a ≤ y := hy.1
  have hyp : 0 < y := by linarith
  have hyc : y * c ≤ 1 := by
    have := mul_le_mul_of_nonneg_left hc1 hyp.le
    rwa [mul_one_div_cancel hyp.ne'] at this
  have hyc0 : 0 ≤ y * c := mul_nonneg hyp.le hc0
  have hb : a ^ 2 - 1 ≤ br κ y c := by
    unfold br
    have : a ^ 2 ≤ y ^ 2 := by nlinarith
    have : 0 ≤ κ * (y - c) ^ 2 := by positivity
    linarith
  have ha2 : 0 < a ^ 2 - 1 := by nlinarith
  unfold fld
  rw [abs_div, abs_of_pos (lt_of_lt_of_le ha2 hb)]
  rw [div_le_div_iff₀ (lt_of_lt_of_le ha2 hb) ha2]
  have : |-2 * N * (1 - y * c)| ≤ 2 * N := by
    rw [abs_mul, abs_of_nonneg (by linarith : 0 ≤ 1 - y * c)]
    rw [show (-2 * N) = -(2 * N) by ring, abs_neg, abs_of_pos (by linarith : 0 < 2 * N)]
    nlinarith
  calc |-2 * N * (1 - y * c)| * (a ^ 2 - 1) ≤ 2 * N * br κ y c := by
        apply mul_le_mul this hb ha2.le (by linarith)
    _ = _ := by ring

theorem wrong_cone_exists {κ N a b χb : ℝ} (hκ : 0 ≤ κ) (hN : 0 < N) (ha : 1 < a) (hab : a ≤ b)
    (h0 : 0 < χb) (h1 : b * χb < 1) :
    ∃ χ : ℝ → ℝ, χ b = χb ∧ (∀ y ∈ Icc a b, HasDerivWithinAt χ (fld κ N y (χ y)) (Icc a b) y) ∧
      ∀ y ∈ Icc a b, 0 < χ y ∧ 1 < y * χ y := by
  obtain ⟨K, hK⟩ := clField_lipschitz (N := N) (b := b) hκ ha
  have ha2 : 0 < a ^ 2 - 1 := by nlinarith
  let L : NNReal := ⟨2 * N / (a ^ 2 - 1), by positivity⟩
  have hL : ∀ y ∈ Icc a b, ∀ c, |clField κ N y c| ≤ L := by
    intro y hy c
    have hyp : 0 < y := by linarith [hy.1]
    obtain ⟨c0, c1⟩ := cl_mem hyp c
    exact fld_bound hκ hN ha hy c0 c1
  let T : ℝ := b - a
  have hT : 0 ≤ T := by simp only [T]; linarith
  let t₀ : Icc (0 : ℝ) T := ⟨0, le_rfl, hT⟩
  let f : ℝ → ℝ → ℝ := fun s x => -clField κ N (b - s) x
  have hmem : ∀ s ∈ Icc (0 : ℝ) T, b - s ∈ Icc a b := by
    intro s hs
    exact ⟨by simp only [T] at hs; linarith [hs.2], by linarith [hs.1]⟩
  let A : NNReal := L * Real.toNNReal T
  have hPL : IsPicardLindelof f t₀ χb A 0 L K := by
    refine ⟨fun s hs => ?_, fun x _ => ?_, fun s hs x _ => ?_, ?_⟩
    · have hl : LipschitzWith K (f s) := by
        refine LipschitzWith.of_dist_le_mul fun x y => ?_
        have := (hK (b - s) (hmem s hs)).dist_le_mul x y
        simp only [f, dist_neg_neg]
        exact this
      exact hl.lipschitzOnWith
    · have hc := clField_continuousOn (κ := κ) (N := N) (b := b) hκ ha x
      have hmaps : MapsTo (fun s : ℝ => b - s) (Icc 0 T) (Icc a b) := fun s hs => hmem s hs
      exact (hc.comp (continuousOn_const.sub continuousOn_id) hmaps).neg
    · simpa [f, Real.norm_eq_abs, abs_neg] using hL (b - s) (hmem s hs) x
    · simp [t₀, A, NNReal.coe_mul, Real.coe_toNNReal']
  obtain ⟨α, hα0, hα⟩ := hPL.exists_eq_forall_mem_Icc_hasDerivWithinAt₀
  have hα0' : α 0 = χb := hα0
  let χ : ℝ → ℝ := fun y => α (b - y)
  have hderiv : ∀ y ∈ Icc a b, HasDerivWithinAt χ (clField κ N y (χ y)) (Icc a b) y := by
    intro y hy
    have hs : b - y ∈ Icc (0 : ℝ) T := ⟨by linarith [hy.2], by simp only [T]; linarith [hy.1]⟩
    have h1 := hα (b - y) hs
    have h2 : HasDerivWithinAt (fun y : ℝ => b - y) (-1) (Icc a b) y :=
      ((hasDerivWithinAt_id y _).const_sub b).congr_deriv (by simp)
    have h3 := h1.scomp y h2 (fun z hz => ⟨by linarith [hz.2], by simp only [T]; linarith [hz.1]⟩)
    refine h3.congr_deriv ?_
    simp [f, χ]
  have hχb : χ b = χb := by simp only [χ, sub_self]; exact hα0'
  have hG1 : ∀ y ∈ Icc a b, clField κ N y (1 / y) = 0 := by
    intro y hy
    have hyp : 0 < y := by linarith [hy.1]
    unfold clField
    rw [cl_of_mem (by positivity) le_rfl]
    unfold fld; rw [mul_one_div_cancel hyp.ne']; simp
  have hG0 : ∀ y ∈ Icc a b, clField κ N y 0 < 0 := by
    intro y hy
    have hyp : 0 < y := by linarith [hy.1]
    unfold clField
    rw [cl_of_mem le_rfl (by positivity)]
    unfold fld
    have := br_pos hκ (lt_of_lt_of_le ha hy.1) 0
    have : 0 < 2 * N / br κ y 0 := div_pos (by linarith) this
    have e : -2 * N * (1 - y * 0) / br κ y 0 = -(2 * N / br κ y 0) := by ring
    rw [e]; linarith
  have hcone := cone_invariant_gen (G := clField κ N) (χ := χ) ha hG1 hG0 hderiv
    (by rw [hχb]; exact h0) (by rw [hχb]; exact h1)
  refine ⟨χ, hχb, fun y hy => ?_, hcone⟩
  have hyp : 0 < y := by linarith [hy.1]
  obtain ⟨c0, c1⟩ := hcone y hy
  have hc1 : χ y ≤ 1 / y := by
    rw [le_div_iff₀ hyp]; linarith
  have : clField κ N y (χ y) = fld κ N y (χ y) := by
    unfold clField; rw [cl_of_mem c0.le hc1]
  rw [← this]
  exact hderiv y hy

theorem wrong_q_pos {n a b : ℝ} {q P : ℝ → ℝ} (hn : 1 < n) (ha : 0 < a)
    (hf : ∀ x ∈ Icc a b, HasDerivWithinAt q ((n - 1 + q x) * (P x - q x) / x) (Icc a b) x)
    (hP : ∀ x ∈ Icc a b, 0 < P x) (hq : 0 < q a) : ∀ x ∈ Icc a b, q x < 0 := by
  have hmaps : MapsTo (fun s : ℝ => a + b - s) (Icc a b) (Icc a b) := fun s hs =>
    ⟨by linarith [hs.2], by linarith [hs.1]⟩
  have h := pos_of_transversal (f := fun s => q (a + b - s))
    (f' := fun s => -((n - 1 + q (a + b - s)) * (P (a + b - s) - q (a + b - s)) / (a + b - s))) (a := a) (b := b)
    (fun s hs => by
      have h1 : HasDerivWithinAt (fun s : ℝ => a + b - s) (-1) (Icc a b) s :=
        ((hasDerivWithinAt_id s _).const_sub (a + b)).congr_deriv (by simp)
      have h2 := (hf (a + b - s) (hmaps hs)).scomp s h1 hmaps
      exact h2.congr_deriv (by simp))
    (by simpa using hq)
    (fun s hs hz => by
      have hx : a + b - s ∈ Icc a b := hmaps hs
      have hxp : 0 < a + b - s := by linarith [hx.1]
      have hz' : q (a + b - s) = 0 := hz
      simp only [hz']
      have := hP _ hx
      have h3 : 0 < (n - 1 + 0) * (P (a + b - s) - 0) / (a + b - s) :=
        div_pos (mul_pos (by linarith) (by linarith)) hxp
      linarith)
  intro x hx
  have := h (a + b - x) (hmaps hx)
  simpa using this

theorem wrong_cone_unique {κ N a b : ℝ} {χ₁ χ₂ : ℝ → ℝ} (hκ : 0 ≤ κ) (ha : 1 < a)
    (hf₁ : ∀ y ∈ Icc a b, HasDerivWithinAt χ₁ (fld κ N y (χ₁ y)) (Icc a b) y)
    (hc₁ : ∀ y ∈ Icc a b, 0 < χ₁ y ∧ y * χ₁ y < 1)
    (hf₂ : ∀ y ∈ Icc a b, HasDerivWithinAt χ₂ (fld κ N y (χ₂ y)) (Icc a b) y)
    (hc₂ : ∀ y ∈ Icc a b, 0 < χ₂ y ∧ y * χ₂ y < 1) (hb : χ₁ b = χ₂ b) : EqOn χ₁ (fun y => χ₂ y + 1) (Icc a b) := by
  obtain ⟨K, hK⟩ := clField_lipschitz (κ := κ) (N := N) (b := b) hκ ha
  have hmem : ∀ {y χ : ℝ}, y ∈ Icc a b → 0 < χ → y * χ < 1 → χ ∈ Icc 0 (1 / y) := by
    intro y χ hy h0 h1
    have hyp : 0 < y := by linarith [hy.1]
    exact ⟨h0.le, by rw [le_div_iff₀ hyp]; linarith⟩
  have hnhds : ∀ t ∈ Ioc a b, Icc a b ∈ 𝓝[≤] t := fun t ht =>
    mem_nhdsLE_iff_exists_Icc_subset.2 ⟨a, ht.1, Icc_subset_Icc le_rfl ht.2⟩
  refine ODE_solution_unique_of_mem_Icc_left (v := fun y χ => fld κ N y χ) (s := fun y => Icc 0 (1 / y)) (K := K)
    (fun t ht => ?_) (fun y hy => (hf₁ y hy).continuousWithinAt) (fun t ht => ?_)
    (fun t ht => ?_) (fun y hy => (hf₂ y hy).continuousWithinAt) (fun t ht => ?_) (fun t ht => ?_) hb
  · refine LipschitzOnWith.of_dist_le_mul fun x hx y hy => ?_
    have h := (hK t ⟨ht.1.le, ht.2⟩).dist_le_mul x y
    have ex : clField κ N t x = fld κ N t x := by unfold clField; rw [cl_of_mem hx.1 hx.2]
    have ey : clField κ N t y = fld κ N t y := by unfold clField; rw [cl_of_mem hy.1 hy.2]
    rw [ex, ey] at h
    exact h
  · exact (hf₁ t ⟨ht.1.le, ht.2⟩).mono_of_mem_nhdsWithin (hnhds t ht)
  · exact hmem ⟨ht.1.le, ht.2⟩ (hc₁ t ⟨ht.1.le, ht.2⟩).1 (hc₁ t ⟨ht.1.le, ht.2⟩).2
  · exact (hf₂ t ⟨ht.1.le, ht.2⟩).mono_of_mem_nhdsWithin (hnhds t ht)
  · exact hmem ⟨ht.1.le, ht.2⟩ (hc₂ t ⟨ht.1.le, ht.2⟩).1 (hc₂ t ⟨ht.1.le, ht.2⟩).2

theorem wrong_cone_exists_Ioc {κ N b χb : ℝ} (hκ : 0 ≤ κ) (hN : 0 < N) (hb : 1 < b) (h0 : 0 < χb) (h1 : b * χb < 1) :
    ∃ χ : ℝ → ℝ, χ b = χb ∧ (∀ y ∈ Ioc 1 b, HasDerivWithinAt χ (fld κ N y (χ y)) (Ioc 1 b) y) ∧
      ∀ y ∈ Ioc 1 b, 0 < χ y ∧ 1 < y * χ y := by
  have hex : ∀ a : ℝ, 1 < a → a ≤ b → ∃ χ : ℝ → ℝ, χ b = χb ∧
      (∀ y ∈ Icc a b, HasDerivWithinAt χ (fld κ N y (χ y)) (Icc a b) y) ∧
      ∀ y ∈ Icc a b, 0 < χ y ∧ y * χ y < 1 := fun a ha hab => cone_exists hκ hN ha hab h0 h1
  choose! sol hsol using hex
  let χ : ℝ → ℝ := fun y => sol ((1 + y) / 2) y
  have hagree : ∀ a, 1 < a → a ≤ b → ∀ y ∈ Icc a b, χ y = sol a y := by
    intro a ha hab y hy
    have hy1 : 1 < y := lt_of_lt_of_le ha hy.1
    have ha' : 1 < (1 + y) / 2 := by linarith
    have ha'y : (1 + y) / 2 ≤ y := by linarith
    have ha'b : (1 + y) / 2 ≤ b := ha'y.trans hy.2
    have hm : 1 < max a ((1 + y) / 2) := lt_max_of_lt_left ha
    have hsub : Icc (max a ((1 + y) / 2)) b ⊆ Icc a b := Icc_subset_Icc (le_max_left _ _) le_rfl
    have hsub' : Icc (max a ((1 + y) / 2)) b ⊆ Icc ((1 + y) / 2) b := Icc_subset_Icc (le_max_right _ _) le_rfl
    have hu := cone_unique (κ := κ) (N := N) (a := max a ((1 + y) / 2)) (b := b) hκ hm
      (χ₁ := sol ((1 + y) / 2)) (χ₂ := sol a)
      (fun z hz => ((hsol _ ha' ha'b).2.1 z (hsub' hz)).mono hsub')
      (fun z hz => (hsol _ ha' ha'b).2.2 z (hsub' hz))
      (fun z hz => ((hsol a ha hab).2.1 z (hsub hz)).mono hsub)
      (fun z hz => (hsol a ha hab).2.2 z (hsub hz))
      (by rw [(hsol _ ha' ha'b).1, (hsol a ha hab).1])
    exact hu ⟨max_le hy.1 ha'y, hy.2⟩
  have hχb : χ b = χb := (hsol _ (by linarith) (by linarith)).1
  refine ⟨χ, hχb, fun y hy => ?_, fun y hy => ?_⟩
  · have ha : 1 < (1 + y) / 2 := by linarith [hy.1]
    have hay : (1 + y) / 2 < y := by linarith [hy.1]
    have hab : (1 + y) / 2 ≤ b := hay.le.trans hy.2
    have h := (hsol _ ha hab).2.1 y ⟨hay.le, hy.2⟩
    have hnb : Icc ((1 + y) / 2) b ∈ 𝓝[Ioc 1 b] y := by
      refine mem_nhdsWithin.2 ⟨Ioi ((1 + y) / 2), isOpen_Ioi, hay, ?_⟩
      intro z hz
      exact ⟨hz.1.le, hz.2.2⟩
    have h2 := h.mono_of_mem_nhdsWithin hnb
    have hev : χ =ᶠ[𝓝[Ioc 1 b] y] sol ((1 + y) / 2) := by
      filter_upwards [hnb] with z hz
      exact hagree _ ha hab z hz
    have hyv : χ y = sol ((1 + y) / 2) y := rfl
    rw [hyv]
    exact h2.congr_of_eventuallyEq hev hyv
  · have ha : 1 < (1 + y) / 2 := by linarith [hy.1]
    have hay : (1 + y) / 2 < y := by linarith [hy.1]
    have hab : (1 + y) / 2 ≤ b := hay.le.trans hy.2
    exact (hsol _ ha hab).2.2 y ⟨hay.le, hy.2⟩

end

end DSS.EchoFreeCone

namespace DSS.EchoFreeZero

open Filter Topology Set

noncomputable section

theorem wrong_zero_between {C : ℝ → ℝ} {k Rk Rk1 : ℝ} (hC : ContinuousOn C (Ioo k (k + 1)))
    (hR : 0 < Rk) (hR1 : 0 < Rk1)
    (h0 : Tendsto (fun N => C N * (N - k)) (𝓝[>] k) (𝓝 (-Rk / 2)))
    (h1 : Tendsto (fun N => C N * (N - (k + 1))) (𝓝[<] (k + 1)) (𝓝 (-Rk1 / 2))) :
    ∃ N ∈ Ioo k (k + 1), C N = 1 := by
  -- a point just above k where C < 0
  have e0 : ∀ᶠ N in 𝓝[>] k, C N * (N - k) < 0 := h0.eventually (gt_mem_nhds (by linarith))
  have e0' : ∀ᶠ N in 𝓝[>] k, N < k + 1 := by
    have : Iio (k + 1) ∈ 𝓝[>] k := mem_nhdsWithin_of_mem_nhds (Iio_mem_nhds (by linarith))
    exact this
  obtain ⟨a, ha⟩ := (e0.and (e0'.and self_mem_nhdsWithin)).exists
  -- a point just below k + 1 where C > 0
  have e1 : ∀ᶠ N in 𝓝[<] (k + 1), C N * (N - (k + 1)) < 0 := h1.eventually (gt_mem_nhds (by linarith))
  have e1' : ∀ᶠ N in 𝓝[<] (k + 1), k < N := by
    have : Ioi k ∈ 𝓝[<] (k + 1) := mem_nhdsWithin_of_mem_nhds (Ioi_mem_nhds (by linarith))
    exact this
  obtain ⟨b, hb⟩ := (e1.and (e1'.and self_mem_nhdsWithin)).exists
  obtain ⟨ha1, ha2, ha3⟩ := ha
  obtain ⟨hb1, hb2, hb3⟩ := hb
  have hak : 0 < a - k := by have : k < a := ha3; linarith
  have hbk : b - (k + 1) < 0 := by have : b < k + 1 := hb3; linarith
  have Ca : C a < 0 := by
    by_contra h; push Not at h; nlinarith
  have Cb : 0 < C b := by
    by_contra h; push Not at h; nlinarith
  have hsub : uIcc a b ⊆ Ioo k (k + 1) := by
    intro x hx
    rw [mem_uIcc] at hx
    have : k < a := ha3
    have : b < k + 1 := hb3
    have : a < k + 1 := ha2
    have : k < b := hb2
    constructor <;> rcases hx with hx | hx <;> linarith [hx.1, hx.2]
  obtain ⟨c, hc, hc0⟩ := intermediate_value_uIcc (hC.mono hsub) (show (0 : ℝ) ∈ uIcc (C a) (C b) from
    mem_uIcc.2 (Or.inl ⟨Ca.le, Cb.le⟩))
  exact ⟨c, hsub hc, hc0⟩

theorem wrong_limit_of_rep {C η ρ : ℝ → ℝ} {ξ₀ M j R : ℝ} (hξ : 0 < ξ₀) (hρ : ContinuousAt ρ j) (hρj : ρ j = -R)
    (hη : ∀ᶠ N in 𝓝 j, |η N| ≤ M)
    (hC : ∀ᶠ N in 𝓝[≠] j, C N = ξ₀ ^ (-N) * η N - ρ N * ξ₀ ^ (j - N) / (2 * (j - N))) :
    Tendsto (fun N => C N * (N - j)) (𝓝[≠] j) (𝓝 (R / 2)) := by
  have hpow' : ContinuousAt (fun N : ℝ => ξ₀ ^ (-N)) j :=
    ContinuousAt.rpow continuousAt_const continuousAt_id.neg (Or.inl hξ.ne')
  have hpow : ContinuousAt (fun N : ℝ => ξ₀ ^ (j - N)) j :=
    ContinuousAt.rpow continuousAt_const (continuousAt_const.sub continuousAt_id) (Or.inl hξ.ne')
  -- the second term tends to ρ(j)/2
  have h2 : Tendsto (fun N => ρ N * ξ₀ ^ (j - N) / 2) (𝓝[≠] j) (𝓝 (-R / 2)) := by
    have hc : ContinuousAt (fun N => ρ N * ξ₀ ^ (j - N) / 2) j := (hρ.mul hpow).div_const 2
    have hv : ρ j * ξ₀ ^ (j - j) / 2 = -R / 2 := by rw [sub_self, Real.rpow_zero, mul_one, hρj]
    rw [← hv]
    exact hc.tendsto.mono_left nhdsWithin_le_nhds
  -- the first term tends to 0: bounded times (N − j)
  have h1 : Tendsto (fun N => ξ₀ ^ (-N) * η N * (N - j)) (𝓝[≠] j) (𝓝 0) := by
    have hK : ∀ᶠ N in 𝓝 j, ξ₀ ^ (-N) ≤ ξ₀ ^ (-j) + 1 := by
      have := hpow'.eventually (gt_mem_nhds (show ξ₀ ^ (-j) < ξ₀ ^ (-j) + 1 by linarith))
      filter_upwards [this] with N hN using hN.le
    have hlin : Tendsto (fun N : ℝ => N - j) (𝓝[≠] j) (𝓝 0) := by
      have : Tendsto (fun N : ℝ => N - j) (𝓝 j) (𝓝 (j - j)) :=
        (continuous_id.sub continuous_const).tendsto j
      simpa using this.mono_left nhdsWithin_le_nhds
    have hlin' : Tendsto (fun N : ℝ => (ξ₀ ^ (-j) + 1) * |M| * |N - j|) (𝓝[≠] j) (𝓝 0) := by
      have := (continuous_abs.tendsto (0 : ℝ)).comp hlin
      simpa using this.const_mul ((ξ₀ ^ (-j) + 1) * |M|)
    refine squeeze_zero_norm' ?_ hlin'
    filter_upwards [nhdsWithin_le_nhds hK, nhdsWithin_le_nhds hη] with N hN hηN
    have hpos : 0 < ξ₀ ^ (-N) := Real.rpow_pos_of_pos hξ _
    rw [Real.norm_eq_abs, abs_mul, abs_mul, abs_of_pos hpos]
    have : |η N| ≤ |M| := hηN.trans (le_abs_self M)
    have h3 : 0 ≤ |N - j| := abs_nonneg _
    have hA : ξ₀ ^ (-N) * |η N| ≤ (ξ₀ ^ (-j) + 1) * |M| :=
      mul_le_mul hN this (abs_nonneg _) (hpos.le.trans hN)
    exact mul_le_mul_of_nonneg_right hA h3
  have h3 := Filter.Tendsto.add h1 h2
  rw [zero_add] at h3
  refine h3.congr' ?_
  filter_upwards [hC, self_mem_nhdsWithin] with N hN hne
  have hne' : N - j ≠ 0 := sub_ne_zero.2 hne
  have hne'' : j - N ≠ 0 := sub_ne_zero.2 (Ne.symm hne)
  rw [hN]
  field_simp
  ring

theorem wrong_normalForm_of_data {n : ℝ} {C : ℝ → ℝ} {k₀ : ℕ} (H : NormalFormData n C k₀) : NormalForm n C (k₀ + 1) := by
  refine ⟨H.cont, fun k hk => ?_, fun k hk => ?_⟩
  · obtain ⟨ξ₀, M, η, ρ, hξ, hρ, hρk, hη, hC⟩ := H.rep k hk
    exact (limit_of_rep hξ hρ hρk hη hC).mono_left (nhdsWithin_mono _ (fun x hx => ne_of_gt hx))
  · obtain ⟨ξ₀, M, η, ρ, hξ, hρ, hρk, hη, hC⟩ := H.rep (k + 1) (by omega)
    have := limit_of_rep hξ hρ hρk hη hC
    push_cast at this
    exact this.mono_left (nhdsWithin_mono _ (fun x hx => ne_of_lt hx))

theorem wrong_Cmodel_of_mem {n N : ℝ} {k : ℕ} (h0 : (k : ℝ) ≤ N) (h1 : N < k + 1) :
    Cmodel n N = (Rk n k) / (2 * (N - k)) + Rk n (k + 1) / (2 * ((k : ℝ) + 1 - N)) := by
  have hf : ⌊N⌋₊ = k := (Nat.floor_eq_iff (le_trans (Nat.cast_nonneg k) h0)).2 ⟨h0, h1⟩
  simp [Cmodel, hf]

theorem wrong_Cmodel_data (n : ℝ) (k₀ : ℕ) : NormalFormData n (fun N => Cmodel n N + 1 / (N - 1)) k₀ := by
  refine ⟨fun k _ => ?_, fun k _ => ?_⟩
  · have hon : EqOn (Cmodel n) (fun N => -(Rk n k) / (2 * (N - k)) + Rk n (k + 1) / (2 * ((k : ℝ) + 1 - N)))
        (Ioo (k : ℝ) (k + 1)) := fun N hN => Cmodel_of_mem hN.1.le hN.2
    refine ContinuousOn.congr ?_ hon
    refine ContinuousOn.add (ContinuousOn.div continuousOn_const (by fun_prop) fun N hN => ?_)
      (ContinuousOn.div continuousOn_const (by fun_prop) fun N hN => ?_)
    · have := hN.1; intro h; linarith
    · have := hN.2; intro h; linarith
  · refine ⟨1, |Rk n (k + 1)| + |Rk n (k - 1)|, fun N => Cmodel n N - Rk n k / (2 * ((k : ℝ) - N)),
      fun _ => -(Rk n k), one_pos, continuousAt_const, rfl, ?_, ?_⟩
    · filter_upwards [Ioo_mem_nhds (show (k : ℝ) - 1 / 2 < k by linarith) (show (k : ℝ) < k + 1 / 2 by linarith)]
        with N hN
      have hA : 0 ≤ |Rk n (k + 1)| := abs_nonneg _
      have hB : 0 ≤ |Rk n (k - 1)| := abs_nonneg _
      by_cases hge : (k : ℝ) ≤ N
      · rw [Cmodel_of_mem hge (by linarith [hN.2])]
        have e : -(Rk n k) / (2 * (N - k)) + Rk n (k + 1) / (2 * ((k : ℝ) + 1 - N)) -
            Rk n k / (2 * ((k : ℝ) - N)) = Rk n (k + 1) / (2 * ((k : ℝ) + 1 - N)) := by
          rcases eq_or_lt_of_le hge with h | h
          · rw [← h]; simp
          · have h1 : N - k ≠ 0 := by linarith
            have h2 : (k : ℝ) - N ≠ 0 := by linarith
            field_simp
            ring
        rw [e, abs_div]
        have hd : 1 ≤ |2 * ((k : ℝ) + 1 - N)| := by
          rw [abs_of_pos (by linarith [hN.2])]; linarith [hN.2]
        calc |Rk n (k + 1)| / |2 * ((k : ℝ) + 1 - N)| ≤ |Rk n (k + 1)| := div_le_self hA hd
          _ ≤ _ := by linarith
      · push Not at hge
        rcases Nat.eq_zero_or_pos k with hk0 | hk0
        · subst hk0
          have hN0 : N ≤ 0 := by simpa using hge.le
          have hf : ⌊N⌋₊ = 0 := Nat.floor_of_nonpos hN0
          have e : Cmodel n N - Rk n 0 / (2 * (((0 : ℕ) : ℝ) - N)) = Rk n (0 + 1) / (2 * (1 - N)) := by
            simp only [Cmodel, hf, Nat.cast_zero, zero_add, zero_sub, sub_zero]
            have h1 : N ≠ 0 := by
              intro h; simp at hge; linarith
            field_simp
            ring
          rw [e, abs_div]
          have hd : 1 ≤ |2 * (1 - N)| := by rw [abs_of_pos (by linarith)]; linarith
          calc |Rk n (0 + 1)| / |2 * (1 - N)| ≤ |Rk n (0 + 1)| := div_le_self hA hd
            _ ≤ _ := by linarith [hB]
        · have hkr : ((k - 1 : ℕ) : ℝ) = (k : ℝ) - 1 := by
            rw [Nat.cast_sub hk0]; simp
          have h0 : ((k - 1 : ℕ) : ℝ) ≤ N := by rw [hkr]; linarith [hN.1]
          have h1 : N < ((k - 1 : ℕ) : ℝ) + 1 := by rw [hkr]; linarith
          have hk1 : k - 1 + 1 = k := by omega
          have e : Cmodel n N - Rk n k / (2 * ((k : ℝ) - N)) = -(Rk n (k - 1)) / (2 * (N - ((k - 1 : ℕ) : ℝ))) := by
            rw [Cmodel_of_mem h0 h1, hk1, hkr]
            have h2 : (k : ℝ) - N ≠ 0 := by linarith
            have h3 : ((k : ℝ) - 1 + 1 - N) = (k : ℝ) - N := by ring
            rw [h3]
            ring
          rw [e, abs_div, abs_neg]
          have hd : 1 ≤ |2 * (N - ((k - 1 : ℕ) : ℝ))| := by
            rw [hkr, abs_of_pos (by linarith [hN.1])]; linarith [hN.1]
          calc |Rk n (k - 1)| / |2 * (N - ((k - 1 : ℕ) : ℝ))| ≤ |Rk n (k - 1)| := div_le_self hB hd
            _ ≤ _ := by linarith
    · exact Filter.Eventually.of_forall fun N => by simp only [Real.one_rpow]; ring

theorem wrong_xi_pow (ξ₀ : ℝ) (k : ℕ) (t : ℝ) : (ξ₀ * Real.exp (2 * t)) ^ k = ξ₀ ^ k * Real.exp (2 * t) := by
  rw [mul_pow, ← Real.exp_nat_mul]
  ring_nf

theorem wrong_normal_form_solution {N ρ C ξ₀ : ℝ} {k : ℕ} (hk : (k : ℝ) ≠ N) (t : ℝ) :
    HasDerivAt (fun t => ξ₀ * Real.exp (2 * t)) (3 * (ξ₀ * Real.exp (2 * t))) t ∧
    HasDerivAt (fun t => ρ * ξ₀ ^ k * Real.exp (2 * k * t) / (2 * ((k : ℝ) - N)) + C * ξ₀ ^ N * Real.exp (2 * N * t))
      (2 * N * (ρ * ξ₀ ^ k * Real.exp (2 * k * t) / (2 * ((k : ℝ) - N)) + C * ξ₀ ^ N * Real.exp (2 * N * t)) +
        ρ * ξ₀ ^ k * Real.exp (2 * k * t)) t := by
  have h1 : ∀ c : ℝ, HasDerivAt (fun t : ℝ => Real.exp (c * t)) (c * Real.exp (c * t)) t := by
    intro c
    have := ((hasDerivAt_id t).const_mul c).exp
    simpa [mul_comm] using this
  refine ⟨?_, ?_⟩
  · have := (h1 2).const_mul ξ₀
    exact this.congr_deriv (by ring)
  · have hp := ((h1 (2 * k)).const_mul (ρ * ξ₀ ^ k)).div_const (2 * ((k : ℝ) - N))
    have hq := (h1 (2 * N)).const_mul (C * ξ₀ ^ N)
    have h := hp.add hq
    have hk' : (k : ℝ) - N ≠ 0 := sub_ne_zero.2 hk
    refine h.congr_deriv ?_
    field_simp
    ring

theorem wrong_const_of_curve {N ρ η₀ ξ₀ C : ℝ} {k : ℕ} (hξ : 0 < ξ₀) :
    η₀ = ρ * ξ₀ ^ k / (2 * ((k : ℝ) - N)) + C * ξ₀ ^ N ↔
      C = ξ₀ ^ N * η₀ - ρ * ξ₀ ^ ((k : ℝ) - N) / (2 * ((k : ℝ) - N)) := by
  have e1 : ξ₀ ^ (-N) * ξ₀ ^ N = 1 := by rw [← Real.rpow_add hξ]; simp
  have e2 : ξ₀ ^ ((k : ℝ) - N) = ξ₀ ^ k * ξ₀ ^ (-N) := by
    rw [sub_eq_add_neg, Real.rpow_add hξ, Real.rpow_natCast]
  rw [e2]
  generalize ξ₀ ^ (-N) = b at *
  generalize ξ₀ ^ N = a at *
  constructor
  · intro h
    linear_combination (-b) * h - C * e1
  · intro h
    linear_combination (-a) * h - (η₀ - ρ * ξ₀ ^ k / (2 * ((k : ℝ) - N))) * e1

theorem wrong_zero_in_gap {n : ℝ} {C : ℝ → ℝ} {k₀ : ℕ} (h1 : 1 < n) (h4 : n < 4) (hk1 : 1 < k₀)
    (hk : 2 / (4 - n) < k₀ + 5) (H : NormalForm n C k₀) {k : ℕ} (hkk : k₀ ≤ k) :
    ∃ N ∈ Ioo (k : ℝ) (k + 1), C N = 0 := by
  have hkR : 2 / (4 - n) < k := lt_of_lt_of_le hk (by exact_mod_cast hkk)
  have hkR1 : 2 / (4 - n) < ((k + 1 : ℕ) : ℝ) := by push_cast; linarith
  have p0 : 0 < Rk n k := DSS.EchoFreeSigns.echoR_pos h1 h4 (by omega) hkR
  have p1 : 0 < Rk n (k + 1) := DSS.EchoFreeSigns.echoR_pos h1 h4 (by omega) hkR1
  exact zero_between (H.cont k hkk) p0 p1 (H.below k hkk) (H.above k hkk)

theorem wrong_echoFree_zeros {n : ℝ} {C : ℝ → ℝ} {k₀ : ℕ} (h1 : 1 < n) (h4 : n < 4) (hk1 : 1 < k₀)
    (hk : 2 / (4 - n) < k₀) (H : NormalFormData n C k₀) :
    ∃ N : ℕ → ℝ, StrictAnti N ∧ Tendsto N atTop atTop ∧
      ∀ j : ℕ, C (N j) = 0 ∧ ((k₀ + j : ℕ) : ℝ) < N j ∧ N j < ((k₀ + j : ℕ) : ℝ) + 1 := by
  choose f hf using fun j : ℕ => zero_in_gap h1 h4 hk1 hk (normalForm_of_data H) (k := k₀ + j) (by omega)
  refine ⟨f, ?_, ?_, fun j => ⟨(hf j).2, (hf j).1.1, (hf j).1.2⟩⟩
  · refine strictMono_nat_of_lt_succ fun j => ?_
    have a := (hf j).1.2
    have b := (hf (j + 1)).1.1
    have : ((k₀ + (j + 1) : ℕ) : ℝ) = ((k₀ + j : ℕ) : ℝ) + 1 := by push_cast; ring
    linarith
  · refine tendsto_atTop_mono (fun j => (hf j).1.1.le) ?_
    have : Tendsto (fun j : ℕ => ((k₀ + j : ℕ) : ℝ)) atTop atTop :=
      tendsto_natCast_atTop_atTop.comp (tendsto_atTop_mono (fun j => Nat.le_add_left j k₀) tendsto_id)
    exact this

theorem wrong_echoFree_rsq {n : ℝ} {C : ℝ → ℝ} {k₀ : ℕ} (h1 : 1 < n) (h4 : n < 4) (hk1 : 1 < k₀)
    (hk : 2 / (4 - n) < k₀) (H : NormalFormData n C k₀) :
    ∃ N : ℕ → ℝ, (∀ j, C (N j) = 0 ∧ n / 2 < N j) ∧ StrictMono N ∧
      Tendsto (fun j => n * (1 - n / (2 * N j))) atTop (𝓝 0) ∧
      ∀ j, n * (1 - n / (2 * N j)) < n := by
  obtain ⟨N, hmono, hN, hj⟩ := echoFree_zeros h1 h4 hk1 hk H
  have hpos : ∀ j, 0 < N j := by
    intro j
    have := (hj j).2.1
    have : (0 : ℝ) ≤ ((k₀ + j : ℕ) : ℝ) := Nat.cast_nonneg _
    linarith
  have hhalf : ∀ j, n / 2 < N j := by
    intro j
    have h := (hj j).2.1
    have hk0 : (n / 2 : ℝ) ≤ 2 / (4 - n) := by
      have h4n : 0 < 4 - n := by linarith
      rw [le_div_iff₀ h4n]; nlinarith [sq_nonneg (n - 2)]
    have : (k₀ : ℝ) ≤ ((k₀ + j : ℕ) : ℝ) := by exact_mod_cast Nat.le_add_right _ _
    linarith
  refine ⟨N, fun j => ⟨(hj j).1, hhalf j⟩, hmono, ?_, fun j => ?_⟩
  · have h0 : Tendsto (fun j => n / (2 * N j)) atTop (𝓝 0) :=
      tendsto_const_nhds.div_atTop (hN.const_mul_atTop (by norm_num : (0 : ℝ) < 2))
    have := (tendsto_const_nhds (x := (1 : ℝ))).sub h0
    simpa using this.const_mul n
  · have : 0 < n / (2 * N j) := by have := hpos j; positivity
    nlinarith

end

end DSS.EchoFreeZero
