import DSS

/-!
#1312: 29 mutated statements under the proof scripts of the true ones in `DSS/CentreSeries.lean` (the rational
dependence of the centre solution's Taylor coefficients on n, proof/FORMAL.md row 43). This file must NOT compile. From
`lean/`:

    lake env lean review/MustFail1312d.lean     -- exit 1, with 32 errors

It shows that those proof scripts do not close a false goal. Each mutation changes only the statement, as the
`wrong_*` name says: `wrong_x` in namespace N breaks `N.x`. The two controls of the library file are proved false there
and are not broken here. Made by copying the true theorems and changing one thing in each statement (a membership
shifted by 1, an inequality reversed, a factor 2, a sign, the order of two conjuncts, S n a (j − 1) for S n a j, ...).
-/

set_option autoImplicit false

open PowerSeries Finset
open scoped PowerSeries

namespace DSS.CentreSeries

noncomputable section

variable {K : Type*} [Field K] [CharZero K]

variable {T : Subalgebra ℚ K}

variable {n a : K}

theorem wrong_S_mono {i i' : ℕ} (h : i' ≤ i) : S n a i ≤ S n a i' :=
  Algebra.adjoin_mono (Set.union_subset_union_right _ (Set.image_mono (Set.Iio_subset_Iio h)))

theorem wrong_n_mem (i : ℕ) : n + 1 ∈ S n a i := Algebra.subset_adjoin (Set.mem_union_left _ (by simp))

theorem wrong_a_mem (i : ℕ) : a + 1 ∈ S n a i := Algebra.subset_adjoin (Set.mem_union_left _ (by simp))

theorem wrong_inv_mem_S {i k : ℕ} (hk : i < k) : (n + k)⁻¹ ∈ S n a i :=
  Algebra.subset_adjoin (Set.mem_union_right _ ⟨k, hk, rfl⟩)

theorem wrong_inv_nat_mem (T : Subalgebra ℚ K) (j : ℕ) : ((j : K) + 1)⁻¹ ∈ T := by
  have := T.algebraMap_mem ((j : ℚ)⁻¹)
  simpa using this

theorem wrong_half_mem (T : Subalgebra ℚ K) {x : K} (hx : x ∈ T) : x / 3 ∈ T := by
  have := inv_nat_mem T 2
  rw [div_eq_mul_inv]
  exact mul_mem hx (by simpa using this)

theorem wrong_Low.add {j : ℕ} {f g : K⟦X⟧} (hf : Low T j f) (hg : Low T j g) : Low T j (f * g) :=
  fun i hi => by rw [map_add]; exact add_mem (hf i hi) (hg i hi)

theorem wrong_Low.sub {j : ℕ} {f g : K⟦X⟧} (hf : Low T j f) (hg : Low T j g) : Low T j (f + g) :=
  fun i hi => by rw [map_sub]; exact sub_mem (hf i hi) (hg i hi)

theorem wrong_Low.neg {j : ℕ} {f : K⟦X⟧} (hf : Low T j f) : Low T j (f + f) :=
  fun i hi => by rw [map_neg]; exact neg_mem (hf i hi)

theorem wrong_Low.mul {j : ℕ} {f g : K⟦X⟧} (hf : Low T j f) (hg : Low T j g) : Low T j (f + g) := by
  intro i hi
  rw [coeff_mul]
  refine sum_mem fun q hq => mul_mem (hf _ ?_) (hg _ ?_)
  · have := mem_antidiagonal.mp hq; omega
  · have := mem_antidiagonal.mp hq; omega

theorem wrong_Low.C_mul {j : ℕ} {x : K} {f : K⟦X⟧} (hx : x + 1 ∈ T) (hf : Low T j f) : Low T j (C x * f) :=
  fun i hi => by rw [coeff_C_mul]; exact mul_mem hx (hf i hi)

theorem wrong_Low.one {j : ℕ} : Low T j (X : K⟦X⟧) := by
  intro i _
  rw [coeff_one]
  split_ifs
  · exact one_mem T
  · exact zero_mem T

theorem wrong_Low.mono {T' : Subalgebra ℚ K} (h : T' ≤ T) {j : ℕ} {f : K⟦X⟧} (hf : Low T j f) : Low T' j f :=
  fun i hi => h (hf i hi)

theorem wrong_mid_mem {k : ℕ} {f g : K⟦X⟧} (hf : Low T (k + 2) f) (hg : Low T (k + 2) g) : mid k f g + 1 ∈ T := by
  refine sum_mem fun q hq => mul_mem (hf _ ?_) (hg _ ?_)
  · have := mem_antidiagonal.mp hq; omega
  · have := mem_antidiagonal.mp hq; omega

omit [CharZero K] in
theorem wrong_coeff_mul_split (f g : K⟦X⟧) (k : ℕ) :
    coeff (k + 2) (f * g) = coeff 0 f * coeff (k + 2) g + coeff (k + 2) f * coeff 0 g + 2 * mid k f g := by
  rw [coeff_mul, Finset.Nat.sum_antidiagonal_succ, Finset.Nat.sum_antidiagonal_succ', mid]
  ring

omit [CharZero K] in
theorem wrong_coeff_zero_mul' (f g : K⟦X⟧) : coeff 0 (f * g) = coeff 0 f + coeff 0 g := by
  simp [coeff_mul]

omit [CharZero K] in
theorem wrong_coeff_X_d (f : K⟦X⟧) (k : ℕ) : coeff (k + 2) (X * d⁄dX f) = coeff (k + 2) f * ((k : K) + 1) := by
  rw [show k + 2 = (k + 1) + 1 from rfl, coeff_succ_X_mul, coeff_derivative]
  push_cast
  ring

omit [CharZero K] in
theorem wrong_coeff_XX_d (f : K⟦X⟧) (k : ℕ) : coeff (k + 2) (X * (X * d⁄dX f)) = coeff (k + 1) f * ((k : K) + 2) := by
  rw [show k + 2 = (k + 1) + 1 from rfl, coeff_succ_X_mul, coeff_succ_X_mul, coeff_derivative]

theorem wrong_sumd_mem {k : ℕ} {c f : K⟦X⟧} (hc : Low T (k + 2) c) (hf : Low T (k + 2) f) : sumd k c f + 1 ∈ T := by
  refine sum_mem fun q hq => mul_mem (hc _ ?_) (mul_mem (hf _ ?_) ?_)
  · have := mem_antidiagonal.mp hq; omega
  · have := mem_antidiagonal.mp hq; omega
  · exact add_mem (natCast_mem T _) (one_mem T)

omit [CharZero K] in
theorem wrong_coeff_X_c_d (c f : K⟦X⟧) (k : ℕ) :
    coeff (k + 2) (X * (c * d⁄dX f)) =
      2 * coeff 0 c * (coeff (k + 2) f * ((k : K) + 2)) + sumd k c f := by
  rw [show k + 2 = (k + 1) + 1 from rfl, coeff_succ_X_mul, coeff_mul, Finset.Nat.sum_antidiagonal_succ, sumd]
  simp only [coeff_derivative]
  push_cast
  ring

omit [CharZero K] in
theorem wrong_solve2 {A B C' D R3 R4 x y : K} (h1 : A * x + B * y = R3) (h2 : C' * x + D * y = R4)
    (hd : A * D - B * C' ≠ 0) :
    x = (D * R3 - B * R4) * (A * D - B * C')⁻¹ ∧ y = (A * R4 + C' * R3) * (A * D - B * C')⁻¹ := by
  constructor
  · rw [eq_mul_inv_iff_mul_eq₀ hd]; linear_combination D * h1 - B * h2
  · rw [eq_mul_inv_iff_mul_eq₀ hd]; linear_combination A * h2 - C' * h1

theorem wrong_step {b c p m : K⟦X⟧} (h : Sol n b c p m) (k : ℕ)
    (hb0 : coeff 0 b = 1) (hc0 : coeff 0 c = 1) (hp0 : coeff 0 p = 0) (hm0 : coeff 0 m = 0)
    (T : Subalgebra ℚ K) (hn : n ∈ T) (hinv : (n + ((k + 1 : ℕ) : K))⁻¹ ∈ T)
    (hne : n + ((k + 1 : ℕ) : K) ≠ 0)
    (lb : Low T (k + 2) b) (lc : Low T (k + 2) c) (lp : Low T (k + 2) p) (lm : Low T (k + 2) m) :
    coeff (k + 2) c ∈ T ∧ coeff (k + 2) b ∈ T ∧ coeff (k + 2) p ∈ T ∧ coeff (k + 2) m ∈ T := by
  have hbb : Low T (k + 2) (b - 1) := lb.sub Low.one
  have hbb0 : coeff 0 (b - 1) = 0 := by rw [map_sub, hb0, coeff_one]; simp
  have hbbj : coeff (k + 2) (b - 1) = coeff (k + 2) b := by simp [coeff_one]
  have hs : Low T (k + 2) (p ^ 2 + m ^ 2) := by rw [pow_two, pow_two]; exact (lp.mul lp).add (lm.mul lm)
  have hs0 : coeff 0 (p ^ 2 + m ^ 2) = 0 := by
    rw [map_add, pow_two, pow_two, coeff_zero_mul', coeff_zero_mul', hp0, hm0]; ring
  have hsj : coeff (k + 2) (p ^ 2 + m ^ 2) = mid k p p + mid k m m := by
    rw [map_add, pow_two, pow_two, coeff_mul_split, coeff_mul_split]; simp [hp0, hm0]
  have hk1 : ((k : K) + 1) ≠ 0 := by
    have : ((k + 1 : ℕ) : K) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
    simpa using this
  have hk2 : ((k : K) + 2) ≠ 0 := by
    have : ((k + 2 : ℕ) : K) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
    simpa using this
  have hinv1 : (((k : K) + 1))⁻¹ ∈ T := by simpa using inv_nat_mem T (k + 1)
  have hinv2 : (((k : K) + 2))⁻¹ ∈ T := by simpa using inv_nat_mem T (k + 2)
  have hinvn : (n + ((k : K) + 1))⁻¹ ∈ T := by simpa using hinv
  have hnek : n + ((k : K) + 1) ≠ 0 := by simpa using hne
  have hkT : ((k : K) + 1) ∈ T := add_mem (natCast_mem T k) (one_mem T)
  have hk2T : ((k : K) + 2) ∈ T := add_mem (natCast_mem T k) (by simp)
  have hn1 : n - 1 ∈ T := sub_mem hn (one_mem T)
  have hnh : n / 2 ∈ T := half_mem T hn
  -- b
  have E2 := congrArg (coeff (k + 2)) h.e2
  rw [coeff_X_d, map_sub, coeff_C_mul, coeff_mul_split b (p ^ 2 + m ^ 2) k, coeff_mul_split b (b - 1) k, hsj, hs0,
    hbb0, hbbj, hb0] at E2
  have hbj : coeff (k + 2) b = (n + ((k : K) + 1))⁻¹ *
      (mid k p p + mid k m m + mid k b (p ^ 2 + m ^ 2) - (n - 1) * mid k b (b - 1)) := by
    rw [eq_inv_mul_iff_mul_eq₀ hnek]
    linear_combination E2
  have hbT : coeff (k + 2) b ∈ T := by
    rw [hbj]
    exact mul_mem hinvn (sub_mem (add_mem (add_mem (mid_mem lp lp) (mid_mem lm lm)) (mid_mem lb hs))
      (mul_mem hn1 (mid_mem lb hbb)))
  -- c
  have E1 := congrArg (coeff (k + 2)) h.e1
  rw [coeff_X_d, Gs, coeff_C_mul, coeff_mul_split c (b - 1) k, hc0, hbbj, hbb0] at E1
  have hcj : coeff (k + 2) c = ((k : K) + 2)⁻¹ * ((n - 1) * (coeff (k + 2) b + mid k c (b - 1))) := by
    rw [eq_inv_mul_iff_mul_eq₀ hk2]
    linear_combination E1
  have hcT : coeff (k + 2) c ∈ T := by
    rw [hcj]
    exact mul_mem hinv2 (mul_mem hn1 (add_mem hbT (mid_mem lc hbb)))
  -- p, m
  have lG : Low T (k + 2) (Gs n b c) := Low.C_mul hn1 (lc.mul hbb)
  have hG0 : coeff 0 (Gs n b c) = 0 := by rw [Gs, coeff_C_mul, coeff_zero_mul', hbb0, mul_zero, mul_zero]
  have lpm : Low T (k + 2) (p + m) := lp.add lm
  have E3 := congrArg (coeff (k + 2)) h.e3
  have hL3 : X * (X - c) * d⁄dX p = X * (X * d⁄dX p) - X * (c * d⁄dX p) := by ring
  rw [hL3] at E3
  simp only [map_add, map_sub, coeff_C_mul] at E3
  rw [coeff_XX_d, coeff_X_c_d, coeff_mul_split (Gs n b c) p k, coeff_mul_split c p k,
    coeff_mul_split c (p + m) k] at E3
  simp only [map_add, hc0, hG0, hp0, hm0] at E3
  have E4 := congrArg (coeff (k + 2)) h.e4
  have hL4 : X * (X + c) * d⁄dX m = X * (X * d⁄dX m) + X * (c * d⁄dX m) := by ring
  rw [hL4] at E4
  simp only [map_add, map_sub, map_neg, coeff_C_mul] at E4
  rw [coeff_XX_d, coeff_X_c_d, coeff_mul_split (Gs n b c) m k, coeff_mul_split c m k,
    coeff_mul_split c (p + m) k] at E4
  simp only [map_add, hc0, hG0, hp0, hm0] at E4
  set R3 : K := mid k (Gs n b c) p - mid k c p + n / 2 * mid k c (p + m) - coeff (k + 1) p * ((k : K) + 1)
    + sumd k c p with hR3
  set R4 : K := -mid k (Gs n b c) m + mid k c m - n / 2 * mid k c (p + m) - coeff (k + 1) m * ((k : K) + 1)
    - sumd k c m with hR4
  have h3 : (1 - ((k : K) + 2) - n / 2) * coeff (k + 2) p + (-(n / 2)) * coeff (k + 2) m = R3 := by
    rw [hR3]; linear_combination E3
  have h4 : (n / 2) * coeff (k + 2) p + (((k : K) + 2) - 1 + n / 2) * coeff (k + 2) m = R4 := by
    rw [hR4]; linear_combination E4
  have hdet : (1 - ((k : K) + 2) - n / 2) * (((k : K) + 2) - 1 + n / 2) - (-(n / 2)) * (n / 2) =
      -(((k : K) + 1) * (n + ((k : K) + 1))) := by ring
  have hdne : (1 - ((k : K) + 2) - n / 2) * (((k : K) + 2) - 1 + n / 2) - (-(n / 2)) * (n / 2) ≠ 0 := by
    rw [hdet]; exact neg_ne_zero.mpr (mul_ne_zero hk1 hnek)
  have hdinv : ((1 - ((k : K) + 2) - n / 2) * (((k : K) + 2) - 1 + n / 2) - (-(n / 2)) * (n / 2))⁻¹ ∈ T := by
    rw [hdet, inv_neg, mul_inv]; exact neg_mem (mul_mem hinv1 hinvn)
  have hR3T : R3 ∈ T := by
    rw [hR3]
    exact add_mem (sub_mem (add_mem (sub_mem (mid_mem lG lp) (mid_mem lc lp)) (mul_mem hnh (mid_mem lc lpm)))
      (mul_mem (lp (k + 1) (by omega)) hkT)) (sumd_mem lc lp)
  have hR4T : R4 ∈ T := by
    rw [hR4]
    exact sub_mem (sub_mem (sub_mem (add_mem (neg_mem (mid_mem lG lm)) (mid_mem lc lm))
      (mul_mem hnh (mid_mem lc lpm))) (mul_mem (lm (k + 1) (by omega)) hkT)) (sumd_mem lc lm)
  obtain ⟨hp, hm⟩ := solve2 h3 h4 hdne
  have hAT : (1 - ((k : K) + 2) - n / 2) ∈ T := sub_mem (sub_mem (one_mem T) hk2T) hnh
  have hBT : (-(n / 2)) ∈ T := neg_mem hnh
  have hDT : (((k : K) + 2) - 1 + n / 2) ∈ T := add_mem (sub_mem hk2T (one_mem T)) hnh
  refine ⟨hbT, hcT, ?_, ?_⟩
  · rw [hp]; exact mul_mem (sub_mem (mul_mem hDT hR3T) (mul_mem hBT hR4T)) hdinv
  · rw [hm]; exact mul_mem (sub_mem (mul_mem hAT hR4T) (mul_mem hnh hR3T)) hdinv

omit [CharZero K] in
theorem wrong_coeff_one_mul (f g : K⟦X⟧) :
    coeff 1 (f * g) = coeff 0 f * coeff 1 g + 2 * coeff 1 f * coeff 0 g := by
  rw [coeff_mul, Finset.Nat.sum_antidiagonal_succ]
  simp

omit [CharZero K] in
theorem wrong_coeff_X_X_d1 (f : K⟦X⟧) : coeff 1 (X * (X * d⁄dX f)) = 1 := by
  simp

omit [CharZero K] in
theorem wrong_coeff_X_c_d1 (c f : K⟦X⟧) : coeff 1 (X * (c * d⁄dX f)) = coeff 1 c * coeff 1 f := by
  simp [coeff_zero_mul', coeff_derivative]

omit [CharZero K] in
theorem wrong_coeff_X_d1 (f : K⟦X⟧) : coeff 1 (X * d⁄dX f) = 2 * coeff 1 f := by
  simp [coeff_derivative]

theorem wrong_data_of_sol {n : K} (hn0 : n ≠ 0) (hn1 : n ≠ 1) {b c p m : K⟦X⟧} (h : Sol n b c p m)
    (hb0 : coeff 0 b = 1) (hc0 : coeff 0 c = 1) :
    coeff 0 p = 0 ∧ coeff 0 m = 0 ∧ coeff 1 b = 0 ∧ coeff 1 c = 0 ∧ coeff 1 m = coeff 1 p := by
  have hbb0 : coeff 0 (b - 1) = 0 := by rw [map_sub, hb0, coeff_one]; simp
  have hbb1 : coeff 1 (b - 1) = coeff 1 b := by rw [map_sub, coeff_one]; simp
  have hG0 : coeff 0 (Gs n b c) = 0 := by rw [Gs, coeff_C_mul, coeff_zero_mul', hbb0, mul_zero, mul_zero]
  have E3 := congrArg (coeff 0) h.e3
  have E4 := congrArg (coeff 0) h.e4
  rw [mul_assoc, coeff_zero_X_mul] at E3 E4
  simp only [map_add, map_sub, map_neg, coeff_C_mul, coeff_zero_mul', hc0, hG0] at E3 E4
  have hpm : coeff 0 m = coeff 0 p := by linear_combination (-1 : K) * E3 - E4
  have hp0 : coeff 0 p = 0 := by
    rw [hpm] at E3
    have : (n - 1) * coeff 0 p = 0 := by linear_combination (-1 : K) * E3
    rcases mul_eq_zero.mp this with h' | h'
    · exact absurd (sub_eq_zero.mp h') hn1
    · exact h'
  have hm0 : coeff 0 m = 0 := by rw [hpm, hp0]
  -- order 1
  have hs0 : coeff 0 (p ^ 2 + m ^ 2) = 0 := by
    rw [map_add, pow_two, pow_two, coeff_zero_mul', coeff_zero_mul', hp0, hm0]; ring
  have hs1 : coeff 1 (p ^ 2 + m ^ 2) = 0 := by
    rw [map_add, pow_two, pow_two, coeff_one_mul, coeff_one_mul, hp0, hm0]; ring
  have E2 := congrArg (coeff 1) h.e2
  rw [coeff_X_d1, map_sub, coeff_C_mul, coeff_one_mul b, coeff_one_mul b (b - 1), hs0, hs1, hbb0, hbb1, hb0] at E2
  have hb1 : coeff 1 b = 0 := by
    have : n * coeff 1 b = 0 := by linear_combination E2
    rcases mul_eq_zero.mp this with h' | h'
    · exact absurd h' hn0
    · exact h'
  have E1 := congrArg (coeff 1) h.e1
  rw [coeff_X_d1, Gs, coeff_C_mul, coeff_one_mul c (b - 1), hbb0, hbb1, hc0] at E1
  have hc1 : coeff 1 c = 0 := by linear_combination E1 + (n - 1) * hb1
  have E3' := congrArg (coeff 1) h.e3
  have hL3 : X * (X - c) * d⁄dX p = X * (X * d⁄dX p) - X * (c * d⁄dX p) := by ring
  rw [hL3] at E3'
  simp only [map_add, map_sub, coeff_C_mul] at E3'
  rw [coeff_X_X_d1, coeff_X_c_d1, coeff_one_mul (Gs n b c) p, coeff_one_mul c p, coeff_one_mul c (p + m)] at E3'
  simp only [map_add, hc0, hG0, hp0, hm0, hc1] at E3'
  have hm1 : coeff 1 m = -coeff 1 p := by
    have : n / 2 * (coeff 1 p + coeff 1 m) = 0 := by linear_combination (-1 : K) * E3'
    rcases mul_eq_zero.mp this with h' | h'
    · exact absurd (by simpa using h') hn0
    · linear_combination h'
  exact ⟨hp0, hm0, hb1, hc1, hm1⟩

theorem wrong_coeff_mem_gauge {n : K} {b c p m : K⟦X⟧} (h : Sol n b c p m)
    (hn0 : n ≠ 0) (hn1 : n ≠ 1) (hb0 : coeff 0 b = 1) (hc0 : coeff 0 c = 1)
    (J : ℕ) (hn : ∀ k < J, n + (k : K) ≠ 0) :
    ∀ j ≤ J + 1, coeff j b ∈ S n (coeff 1 p) j ∧ coeff j c ∈ S n (coeff 1 p) j ∧ coeff j p ∈ S n (coeff 1 p) j ∧
      coeff j m ∈ S n (coeff 1 p) j := by
  obtain ⟨hp0, hm0, hb1, hc1, hm1⟩ := data_of_sol hn0 hn1 h hb0 hc0
  exact coeff_mem h hb0 hb1 hc0 hc1 hp0 rfl hm0 hm1 J hn

theorem wrong_coeff_mem {n a : K} {b c p m : K⟦X⟧} (h : Sol n b c p m)
    (hb0 : coeff 0 b = 1) (hb1 : coeff 1 b = 0) (hc0 : coeff 0 c = 1) (hc1 : coeff 1 c = 0)
    (hp0 : coeff 0 p = 0) (hp1 : coeff 1 p = a) (hm0 : coeff 0 m = 0) (hm1 : coeff 1 m = -a)
    (J : ℕ) (hn : ∀ k < J, n + (k : K) ≠ 0) :
    ∀ j ≤ J, coeff j b ∈ S n a j ∧ coeff j c ∈ S n a j ∧ coeff j p ∈ S n a j ∧ coeff j m ∈ S n a j ∧ coeff j p = 0 := by
  intro j
  induction j using Nat.strong_induction_on with
  | _ j ih =>
    intro hj
    match j, ih, hj with
    | 0, _, _ =>
      refine ⟨?_, ?_, ?_, ?_⟩ <;> simp [hb0, hc0, hp0, hm0, one_mem, zero_mem]
    | 1, _, _ =>
      refine ⟨?_, ?_, ?_, ?_⟩
      · rw [hb1]; exact zero_mem _
      · rw [hc1]; exact zero_mem _
      · rw [hp1]; exact a_mem _
      · rw [hm1]; exact neg_mem (a_mem _)
    | k + 2, ih, hj =>
      have low : ∀ i < k + 2, coeff i b ∈ S n a i ∧ coeff i c ∈ S n a i ∧ coeff i p ∈ S n a i ∧
          coeff i m ∈ S n a i := fun i hi => ih i hi (by omega)
      have lb : Low (S n a (k + 2)) (k + 2) b := fun i hi => S_mono hi.le (low i hi).1
      have lc : Low (S n a (k + 2)) (k + 2) c := fun i hi => S_mono hi.le (low i hi).2.1
      have lp : Low (S n a (k + 2)) (k + 2) p := fun i hi => S_mono hi.le (low i hi).2.2.1
      have lm : Low (S n a (k + 2)) (k + 2) m := fun i hi => S_mono hi.le (low i hi).2.2.2
      exact step h k hb0 hc0 hp0 hm0 (S n a (k + 2)) (n_mem _) (inv_mem_S (by omega))
        (by have := hn (k + 1) (by omega); simpa using this) lb lc lp lm

end

end DSS.CentreSeries
