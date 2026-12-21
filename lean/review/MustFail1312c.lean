import DSS

/-!
#1312: 11 mutated statements under the proof scripts of the true ones in `DSS/ConstantsMonotone.lean` (the
n-monotonicity steps of B8's constants: Lemmas D, W and D′, proof/FORMAL.md row 46). This file must NOT compile. From
`lean/`:

    lake env lean review/MustFail1312c.lean     -- exit 1, with 11 errors

It shows that those proof scripts do not close a false goal. Each mutation changes only the statement, as the
`wrong_*` name says: `wrong_x` in namespace N breaks `N.x`. The three controls of the library file are proved false
there and are not broken here. Made by copying the true theorems and changing one thing in each statement (a square
root dropped, antitone for monotone, the exponent's sign, the weight X^w with w − 1, ...).
-/

set_option autoImplicit false

namespace DSS.ConstantsMonotone

noncomputable section

theorem wrong_rhoZ_eq {Z n : ℝ} (hZ : 0 ≤ Z) (hn : 0 < n) : rhoZ Z n = (1 / Real.sqrt n + Z) ^ 2 := by
  have hs : 0 < Real.sqrt n := Real.sqrt_pos.mpr hn
  have h2 : n = Real.sqrt n ^ 2 := (Real.sq_sqrt hn.le).symm
  rw [rhoZ, Real.sqrt_mul hZ, div_eq_iff hn.ne']
  have key : (1 / Real.sqrt n + Real.sqrt Z) ^ 2 * Real.sqrt n ^ 2 = (1 + Real.sqrt Z * Real.sqrt n) ^ 2 := by
    have := hs.ne'
    field_simp
  rw [key.symm.trans (by rw [← h2])]

theorem wrong_rhoMax_eq_rhoZ (a n : ℝ) : rhoMax a n = rhoZ (a * Real.log n) n := by
  have : a * n / Real.log n = a / Real.log n * n := by ring
  rw [rhoMax, rhoZ, Rp, this]

theorem wrong_rhoMax_eq {a n : ℝ} (ha : 0 < a) (hn : 1 < n) :
    rhoMax a n = (1 / Real.sqrt n + Real.sqrt (a * Real.log n)) ^ 2 := by
  have hl : 0 < Real.log n := Real.log_pos hn
  rw [rhoMax_eq_rhoZ, rhoZ_eq (by positivity) (by linarith)]

theorem wrong_rhoMax_antitone {a : ℝ} (ha : 0 < a) : MonotoneOn (rhoMax a) (Set.Ioi 1) := by
  intro n hn n' hn' hnn
  have hn1 : 1 < n := hn
  have hn1' : 1 < n' := hn'
  rw [rhoMax_eq ha hn1, rhoMax_eq ha hn1']
  have h0 : 0 < n := by linarith
  have hl : 0 < Real.log n := Real.log_pos hn1
  have e1 : 1 / Real.sqrt n' ≤ 1 / Real.sqrt n :=
    one_div_le_one_div_of_le (Real.sqrt_pos.mpr h0) (Real.sqrt_le_sqrt hnn)
  have e2 : Real.sqrt (a / Real.log n') ≤ Real.sqrt (a / Real.log n) :=
    Real.sqrt_le_sqrt (div_le_div_of_nonneg_left ha.le hl (Real.log_le_log h0 hnn))
  have p1 : 0 ≤ 1 / Real.sqrt n' := by positivity
  have p2 : 0 ≤ Real.sqrt (a / Real.log n') := Real.sqrt_nonneg _
  exact pow_le_pow_left₀ (add_nonneg p1 p2) (add_le_add e1 e2) 2

theorem wrong_Rp_sq_le {a n₀ n : ℝ} (ha : 0 < a) (h1 : 1 < n₀) (hn : n₀ ≤ n) :
    Rp a n ^ 2 ≤ (a / Real.log n₀) * n₀ := by
  have h0 : 0 < n := by linarith
  have hl : 0 < Real.log n := Real.log_pos (by linarith)
  have hl0 : 0 < Real.log n₀ := Real.log_pos h1
  rw [Rp, Real.sq_sqrt (by positivity)]
  have : a / Real.log n ≤ a / Real.log n₀ := div_le_div_of_nonneg_left ha.le hl0 (Real.log_le_log (by linarith) hn)
  calc a * n / Real.log n = (a / Real.log n) * n := by ring
    _ ≤ (a / Real.log n₀) * n := mul_le_mul_of_nonneg_right this h0.le

theorem wrong_rhoZ_antitone {Z : ℝ} (hZ : 0 ≤ Z) : MonotoneOn (rhoZ Z) (Set.Ioi 0) := by
  intro n hn n' hn' hnn
  have h0 : 0 < n := hn
  have h0' : 0 < n' := hn'
  rw [rhoZ_eq hZ h0, rhoZ_eq hZ h0']
  have e1 : 1 / Real.sqrt n' ≤ 1 / Real.sqrt n :=
    one_div_le_one_div_of_le (Real.sqrt_pos.mpr h0) (Real.sqrt_le_sqrt hnn)
  have p1 : 0 ≤ 1 / Real.sqrt n' := by positivity
  exact pow_le_pow_left₀ (add_nonneg p1 (Real.sqrt_nonneg _)) (add_le_add_left e1 _) 2

theorem wrong_rho_le_rhoZ {Z n r : ℝ} (hn : 0 < n) (hr : 0 ≤ r) (h : r ≤ Z * n) : (1 + r) ^ 2 / n ≤ rhoZ Z n := by
  rw [rhoZ]
  apply div_le_div_of_nonneg_right _ hn.le
  have : r ≤ Real.sqrt (Z * n) := Real.le_sqrt_of_sq_le h
  exact pow_le_pow_left₀ (by linarith) (by linarith) 2

theorem wrong_rho_le_rhoMax_n0 {a n₀ n r : ℝ} (ha : 0 < a) (h1 : 1 < n₀) (hn : n₀ ≤ n) (hr : 0 ≤ r) (hrn : r ≤ Rp a n) :
    (1 + r) ^ 2 / n ≤ rhoMax a n₀ / 2 := by
  have hl0 : 0 < Real.log n₀ := Real.log_pos h1
  have h0 : 0 < n₀ := by linarith
  have hZ : 0 ≤ a / Real.log n₀ := by positivity
  have hr2 : r ^ 2 ≤ (a / Real.log n₀) * n :=
    (pow_le_pow_left₀ hr hrn 2).trans (Rp_sq_le ha h1 hn)
  refine (rho_le_rhoZ (by linarith) hr hr2).trans ?_
  have := rhoZ_antitone hZ (show n₀ ∈ Set.Ioi (0 : ℝ) from h0) (show n ∈ Set.Ioi (0 : ℝ) from by
    show (0 : ℝ) < n; linarith) hn
  refine this.trans (le_of_eq ?_)
  have : Rp a n₀ = Real.sqrt ((a / Real.log n₀) * n₀) := by rw [Rp]; congr 1; ring
  rw [rhoMax, this, rhoZ]

theorem wrong_sum_le_at_n0 {ι : Type*} (s : Finset ι) (c e : ι → ℝ) (hc : ∀ i ∈ s, 0 ≤ c i) (he : ∀ i ∈ s, 0 ≤ e i)
    {n₀ n : ℝ} (h0 : 0 < n₀) (hn : n₀ ≤ n) :
    ∑ i ∈ s, c i * n ^ e i ≤ ∑ i ∈ s, c i * n₀ ^ e i :=
  Finset.sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (Real.rpow_le_rpow_of_nonpos h0 hn (he i hi)) (hc i hi)

theorem wrong_bound_transfer {α ι : Type*} (R : Set α) (s : Finset ι) (c : α → ι → ℝ) (e : ι → ℝ) (B : α → ℝ)
    (hc : ∀ x ∈ R, ∀ i ∈ s, 0 ≤ c x i) (he : ∀ i ∈ s, 0 ≤ e i) {n₀ n : ℝ} (h0 : 0 < n₀) (hn : n₀ ≤ n)
    (hB : ∀ x ∈ R, ∑ i ∈ s, c x i * n₀ ^ e i ≤ B x) :
    ∀ x ∈ R, ∑ i ∈ s, c x i * n ^ e i ≤ B x :=
  fun x hx => (sum_le_at_n0 s (c x) e (hc x hx) he h0 hn).trans (hB x hx)

theorem wrong_lemmaW {E : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E] (J M : ℕ) (p : ℕ → ℕ → E) (m₀ : ℕ) (w : ℤ)
    (hp : ∀ j < J, ∀ m < M, p j m ≠ 0 → m₀ ≤ m ∧ (m : ℤ) - 2 * j ≤ w) (x : ℂ) {n : ℝ} (hn : 0 < n) :
    ‖∑ j ∈ Finset.range J, ∑ m ∈ Finset.range M, (((1 / n : ℝ) : ℂ) ^ j * x ^ m) • p j m‖ ≤
      (‖x‖ / (1 + ‖x‖)) ^ m₀ * (1 + ‖x‖) ^ (w - 1) *
        ∑ j ∈ Finset.range J, (∑ m ∈ Finset.range M, ‖p j m‖) * ((1 + ‖x‖) ^ 2 / n) ^ j := by
  set X : ℝ := 1 + ‖x‖ with hXdef
  have hX1 : 1 ≤ X := by have := norm_nonneg x; linarith
  have hX0 : 0 < X := by linarith
  set θ : ℝ := ‖x‖ / X with hθ
  have hθ0 : 0 ≤ θ := div_nonneg (norm_nonneg _) hX0.le
  have hθ1 : θ ≤ 1 := by rw [hθ, div_le_one hX0]; linarith
  have hxθ : ‖x‖ = θ * X := by rw [hθ]; field_simp
  rw [Finset.mul_sum]
  refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun j hj => ?_)
  rw [Finset.sum_mul, Finset.mul_sum]
  refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun m hm => ?_)
  rw [Finset.mem_range] at hj hm
  rw [norm_smul, norm_mul, norm_pow, norm_pow, Complex.norm_real, Real.norm_eq_abs, abs_of_pos (by positivity)]
  by_cases hz : p j m = 0
  · simp [hz]
  obtain ⟨hm0, hmw⟩ := hp j hj m hm hz
  have hXm : X ^ ((m : ℤ) - 2 * j) = X ^ m / (X ^ 2) ^ j := by
    have : (2 : ℤ) * j = ((2 * j : ℕ) : ℤ) := by push_cast; ring
    rw [zpow_sub₀ hX0.ne', zpow_natCast, this, zpow_natCast, pow_mul]
  have e1 : (1 / n) ^ j * ‖x‖ ^ m = θ ^ m * X ^ ((m : ℤ) - 2 * j) * ((X ^ 2 / n) ^ j) := by
    rw [hXm, hxθ, mul_pow, div_pow (X ^ 2) n j, one_div, inv_pow]
    have h1 : (X ^ 2) ^ j ≠ 0 := pow_ne_zero _ (pow_ne_zero _ hX0.ne')
    have h2 : n ^ j ≠ 0 := pow_ne_zero _ hn.ne'
    field_simp
  have e2 : θ ^ m ≤ θ ^ m₀ := pow_le_pow_of_le_one hθ0 hθ1 hm0
  have e3 : X ^ ((m : ℤ) - 2 * j) ≤ X ^ w := zpow_le_zpow_right₀ hX1 hmw
  have hr : 0 ≤ (X ^ 2 / n) ^ j := by positivity
  calc (1 / n) ^ j * ‖x‖ ^ m * ‖p j m‖ = (θ ^ m * X ^ ((m : ℤ) - 2 * j) * (X ^ 2 / n) ^ j) * ‖p j m‖ := by rw [e1]
    _ ≤ (θ ^ m₀ * X ^ w * (X ^ 2 / n) ^ j) * ‖p j m‖ :=
        mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_right
          (mul_le_mul e2 e3 (zpow_pos hX0 _).le (pow_nonneg hθ0 _)) hr) (norm_nonneg _)
    _ = θ ^ m₀ * X ^ w * (‖p j m‖ * (X ^ 2 / n) ^ j) := by ring

end

end DSS.ConstantsMonotone
