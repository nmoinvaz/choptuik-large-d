import DSS.NKReal
import DSS.NKFieldWF
import DSS.NKCenterData
import DSS.NKCenters
import DSS.NKNodes
import DSS.NKSmooth
import DSS.NKCheb
import DSS.NKBern
import DSS.NKSzego
import DSS.NKBoxStep
import DSS.NKFinalReal

/-!
#1329 (leanreal, proof/FORMAL.md rows 64 to 66): for every theorem of `DSS/NKBern.lean`, `DSS/NKBoxStep.lean`, `DSS/NKFinalReal.lean`, a copy `wrong_<name>` whose
conclusion `P` is replaced by `¬ P`, under the proof script of the true theorem. This file must NOT compile.
From `lean/`:

    lake env lean review/MustFail_leanreal_5.lean     -- exit 1, with 40 errors

Made by `review/make_mustfail_leanreal.py` from the sources.
-/

-- NKBern
set_option linter.unusedSectionVars false
namespace DSS.NKBern
open Complex Finset
open scoped Real
section Roots
variable (N : ℕ) [NeZero N]
theorem wrong_zeta_pow_N : ¬ (zeta N ^ N = -1) := by
  unfold zeta
  rw [← Complex.exp_nat_mul]
  have hN : (N : ℂ) ≠ 0 := by exact_mod_cast NeZero.ne N
  rw [show (N : ℂ) * (π * I / N) = π * I by field_simp]
  exact Complex.exp_pi_mul_I
theorem wrong_zeta_ne_zero : ¬ (zeta N ≠ 0) := Complex.exp_ne_zero _
theorem wrong_omega_pow_N (k : ℕ) : ¬ (omega N k ^ N = -1) := by
  unfold omega
  have h : (zeta N ^ (2 * k + 1)) ^ N = (zeta N ^ N) ^ (2 * k + 1) := by rw [← pow_mul, ← pow_mul, mul_comm]
  rw [h, zeta_pow_N, Odd.neg_one_pow ⟨k, rfl⟩]
theorem wrong_sum_omega_pow_of_not_dvd {u : ℕ} (hu : ¬ N ∣ u) : ¬ (∑ k ∈ range N, omega N k ^ u = 0) := by
  have hN : (N : ℂ) ≠ 0 := by exact_mod_cast NeZero.ne N
  have hπ : (π : ℂ) ≠ 0 := by exact_mod_cast Real.pi_ne_zero
  set r : ℂ := zeta N ^ (2 * u) with hr
  have hr1 : r ≠ 1 := by
    intro h
    have h1 : Complex.exp (((2 * u : ℕ) : ℂ) * (π * I / N)) = 1 := by
      rw [Complex.exp_nat_mul]; exact h
    obtain ⟨n, hn⟩ := Complex.exp_eq_one_iff.1 h1
    apply hu
    have h3 : (u : ℂ) * (2 * π * I) = (n * N : ℤ) * (2 * π * I) := by
      have := congrArg (fun z => z * (N : ℂ)) hn
      push_cast at this ⊢
      field_simp at this
      linear_combination (2 * (π : ℂ) * I) * this
    have h4 : (u : ℂ) = ((n * N : ℤ) : ℂ) := mul_right_cancel₀ (by simp [hπ, Complex.I_ne_zero]) h3
    have h5 : (u : ℤ) = n * N := by exact_mod_cast h4
    have h6 : (N : ℤ) ∣ (u : ℤ) := ⟨n, by rw [h5]; ring⟩
    exact_mod_cast h6
  have hrN : r ^ N = 1 := by
    rw [hr, ← pow_mul, mul_comm, pow_mul, zeta_pow_N]
    exact Even.neg_one_pow ⟨u, by ring⟩
  have hk : ∀ k : ℕ, omega N k ^ u = zeta N ^ u * r ^ k := fun k => by
    unfold omega
    rw [← pow_mul, hr, ← pow_mul, ← pow_add]
    congr 1
    ring
  simp_rw [hk]
  rw [← mul_sum, geom_sum_eq hr1, hrN]
  simp
theorem wrong_sum_omega_pow_N : ¬ (∑ k ∈ range N, omega N k ^ N = -(N : ℂ)) := by
  simp [omega_pow_N]
theorem wrong_sum_omega_pow_two_N : ¬ (∑ k ∈ range N, omega N k ^ (2 * N) = (N : ℂ)) := by
  simp [pow_mul', omega_pow_N]
theorem wrong_sum_omega_pow {u : ℕ} (h1 : 1 ≤ u) (h2 : u ≤ 2 * N) : ¬ (∑ k ∈ range N, omega N k ^ u = if u = N then -(N : ℂ) else if u = 2 * N then (N : ℂ) else 0) := by
  have hNpos : 0 < N := Nat.pos_of_ne_zero (NeZero.ne N)
  by_cases hN : u = N
  · subst hN; simp [sum_omega_pow_N]
  by_cases hN2 : u = 2 * N
  · subst hN2
    have : ¬ (2 * N = N) := by omega
    simp [sum_omega_pow_two_N, this]
  · simp only [hN, hN2, ↓reduceIte]
    apply sum_omega_pow_of_not_dvd
    rintro ⟨q, rfl⟩
    have hq : q = 1 ∨ q = 2 := by
      rcases Nat.eq_zero_or_pos q with rfl | h
      · omega
      · have : q ≤ 2 := by nlinarith
        omega
    rcases hq with rfl | rfl
    · exact hN (by simp)
    · exact hN2 (by ring)
end Roots
section Poly
theorem wrong_sum_mul_geom (ω : ℂ) (N : ℕ) : ¬ ((1 - ω) * ∑ s ∈ range N, ((s : ℂ) + 1) * ω ^ s = ∑ s ∈ range N, ω ^ s - N * ω ^ N) := by
  induction N with
  | zero => simp
  | succ N ih =>
    rw [sum_range_succ, sum_range_succ, mul_add, ih]
    push_cast
    ring
theorem wrong_inv_sq_poly {N : ℕ} {ω : ℂ} (hω : ω ^ N = -1) : ¬ ((1 - ω) ^ 2 * ∑ s ∈ range N, (2 * (s : ℂ) + 2 - N) * ω ^ s = 4) := by
  have hA : ∑ s ∈ range N, (2 * (s : ℂ) + 2 - N) * ω ^ s =
      2 * ∑ s ∈ range N, ((s : ℂ) + 1) * ω ^ s - N * ∑ s ∈ range N, ω ^ s := by
    rw [mul_sum, mul_sum, ← sum_sub_distrib]
    refine sum_congr rfl fun s _ => by ring
  have hB := sum_mul_geom ω N
  have hP := mul_neg_geom_sum ω N
  rw [hA]
  have h1 : (1 - ω) * (2 * ∑ s ∈ range N, ((s : ℂ) + 1) * ω ^ s - N * ∑ s ∈ range N, ω ^ s) =
      2 * ∑ s ∈ range N, ω ^ s := by
    linear_combination 2 * hB - (N : ℂ) * hP - (N : ℂ) * hω
  calc (1 - ω) ^ 2 * (2 * ∑ s ∈ range N, ((s : ℂ) + 1) * ω ^ s - N * ∑ s ∈ range N, ω ^ s)
      = (1 - ω) * ((1 - ω) * (2 * ∑ s ∈ range N, ((s : ℂ) + 1) * ω ^ s - N * ∑ s ∈ range N, ω ^ s)) := by ring
    _ = (1 - ω) * (2 * ∑ s ∈ range N, ω ^ s) := by rw [h1]
    _ = 2 * ((1 - ω) * ∑ s ∈ range N, ω ^ s) := by ring
    _ = 4 := by rw [hP, hω]; norm_num
end Poly
section Tj
variable (N : ℕ) [NeZero N]
theorem wrong_omega_inv_sq (k : ℕ) : ¬ (1 / (1 - omega N k) ^ 2 = (1 / 4) * ∑ s ∈ range N, (2 * (s : ℂ) + 2 - N) * omega N k ^ s) := by
  have h := inv_sq_poly (omega_pow_N N k)
  rw [one_div]
  refine inv_eq_of_mul_eq_one_right ?_
  linear_combination (1 / 4 : ℂ) * h
theorem wrong_sum_T {j : ℕ} (h1 : 1 ≤ j) (h2 : j ≤ N + 1) : ¬ (∑ k ∈ range N, omega N k ^ j / (1 - omega N k) ^ 2 = ((N : ℂ) / 4) * (2 * j - N - 2)) := by
  have hNpos : 0 < N := Nat.pos_of_ne_zero (NeZero.ne N)
  have e1 : ∀ k : ℕ, omega N k ^ j / (1 - omega N k) ^ 2 =
      (1 / 4) * ∑ s ∈ range N, (2 * (s : ℂ) + 2 - N) * omega N k ^ (j + s) := fun k => by
    rw [← mul_one_div, omega_inv_sq, mul_left_comm, mul_sum]
    congr 1
    refine sum_congr rfl fun s _ => ?_
    rw [pow_add]; ring
  simp_rw [e1]
  rw [← mul_sum, sum_comm]
  have e2 : ∀ s ∈ range N, ∑ k ∈ range N, (2 * (s : ℂ) + 2 - N) * omega N k ^ (j + s) =
      (2 * (s : ℂ) + 2 - N) * (if j + s = N then -(N : ℂ) else if j + s = 2 * N then (N : ℂ) else 0) := fun s hs => by
    rw [← mul_sum, sum_omega_pow N (by omega) (by have := mem_range.1 hs; omega)]
  rw [sum_congr rfl e2]
  rcases Nat.lt_or_ge N j with hj | hj
  · -- j = N + 1
    have hj' : j = N + 1 := by omega
    subst hj'
    rw [sum_eq_single (N - 1)]
    · have h5 : N + 1 + (N - 1) = 2 * N := by omega
      have h3 : ¬ (2 * N = N) := by omega
      simp only [h5, h3, ↓reduceIte]
      have : ((N - 1 : ℕ) : ℂ) = (N : ℂ) - 1 := by rw [Nat.cast_sub (by omega)]; simp
      rw [this]; push_cast; ring
    · intro s hs hne
      have hs' := mem_range.1 hs
      have h3 : ¬ (N + 1 + s = N) := by omega
      have h4 : ¬ (N + 1 + s = 2 * N) := by omega
      simp [h3, h4]
    · intro h; exact absurd (mem_range.2 (by omega)) h
  · -- j ≤ N
    rw [sum_eq_single (N - j)]
    · have h5 : j + (N - j) = N := by omega
      simp only [h5, ↓reduceIte]
      have : ((N - j : ℕ) : ℂ) = (N : ℂ) - j := by rw [Nat.cast_sub hj]
      rw [this]; ring
    · intro s hs hne
      have hs' := mem_range.1 hs
      have h3 : ¬ (j + s = N) := by omega
      have h4 : ¬ (j + s = 2 * N) := by omega
      simp [h3, h4]
    · intro h; exact absurd (mem_range.2 (by omega)) h
end Tj
section Riesz
variable (d : ℕ) [NeZero d]
theorem wrong_neZero_two_mul : ¬ (NeZero (2 * d)) := ⟨by have := NeZero.ne d; omega⟩
theorem wrong_omega_eq_exp (k : ℕ) : ¬ (omega (2 * d) k = Complex.exp (psi d k * I)) := by
  unfold omega zeta psi
  rw [← Complex.exp_nat_mul]
  congr 1
  push_cast
  have hd : (d : ℂ) ≠ 0 := by exact_mod_cast NeZero.ne d
  field_simp
theorem wrong_sin_psi_pos {k : ℕ} (hk : k < 2 * d) : ¬ (0 < Real.sin (psi d k / 2)) := by
  have hd : (0 : ℝ) < d := by exact_mod_cast Nat.pos_of_ne_zero (NeZero.ne d)
  apply Real.sin_pos_of_pos_of_lt_pi
  · unfold psi; positivity
  · unfold psi
    have : ((2 * k + 1 : ℝ)) < 2 * (2 * d) := by
      have : (k : ℝ) + 1 ≤ 2 * d := by exact_mod_cast hk
      linarith
    have h2 : (2 * k + 1) * π / (2 * d) / 2 < π := by
      rw [div_div, div_lt_iff₀ (by positivity)]
      nlinarith [Real.pi_pos]
    exact h2
theorem wrong_one_sub_exp_sq (a : ℝ) : ¬ ((1 - Complex.exp (a * I)) ^ 2 = -4 * Complex.exp (a * I) * (Real.sin (a / 2) : ℂ) ^ 2) := by
  have hs : (Real.sin (a / 2)) ^ 2 = (1 - Real.cos a) / 2 := by
    have h1 := Real.cos_two_mul (a / 2)
    rw [show 2 * (a / 2) = a by ring] at h1
    nlinarith [Real.sin_sq_add_cos_sq (a / 2)]
  have hc : (Real.cos a : ℂ) = (Complex.exp (a * I) + (Complex.exp (a * I))⁻¹) / 2 := by
    rw [Complex.ofReal_cos, Complex.cos, show -(a : ℂ) * I = -(a * I) by ring, Complex.exp_neg]
  have hs' : (Real.sin (a / 2) : ℂ) ^ 2 = (1 - (Real.cos a : ℂ)) / 2 := by exact_mod_cast hs
  rw [hs', hc]
  have hne : Complex.exp (a * I) ≠ 0 := Complex.exp_ne_zero _
  field_simp
  ring
theorem wrong_wgt_eq {k : ℕ} (hk : k < 2 * d) : ¬ ((wgt d k : ℂ) = -4 * omega (2 * d) k / (1 - omega (2 * d) k) ^ 2) := by
  have hs := sin_psi_pos d hk
  have hS : ((Real.sin (psi d k / 2) : ℝ) : ℂ) ≠ 0 := by exact_mod_cast hs.ne'
  rw [omega_eq_exp, one_sub_exp_sq]
  unfold wgt
  rw [Complex.ofReal_div, Complex.ofReal_one, Complex.ofReal_pow]
  have hne : Complex.exp (psi d k * I) ≠ 0 := Complex.exp_ne_zero _
  field_simp
theorem wrong_zeta_pow_d : ¬ (zeta (2 * d) ^ d = I) := by
  unfold zeta
  rw [← Complex.exp_nat_mul]
  have hd : (d : ℂ) ≠ 0 := by exact_mod_cast NeZero.ne d
  rw [show (d : ℂ) * (π * I / ((2 * d : ℕ) : ℂ)) = π / 2 * I by push_cast; field_simp]
  exact Complex.exp_pi_div_two_mul_I
theorem wrong_omega_pow_d (k : ℕ) : ¬ (omega (2 * d) k ^ d = I * (-1) ^ k) := by
  unfold omega
  rw [← pow_mul, mul_comm (2 * k + 1) d, pow_mul, zeta_pow_d, pow_succ, pow_mul, Complex.I_sq]
  ring
theorem wrong_riesz_mono (m : ℤ) (hm1 : -(d : ℤ) ≤ m) (hm2 : m ≤ d) : ¬ (∑ k ∈ range (2 * d), (-1 : ℂ) ^ k * (wgt d k : ℂ) * Complex.exp (m * (psi d k * I)) = 4 * d * I * m) := by
  obtain ⟨j, hj⟩ : ∃ j : ℕ, (j : ℤ) = d + 1 + m := ⟨(d + 1 + m).toNat, by omega⟩
  have hj1 : 1 ≤ j := by omega
  have hj2 : j ≤ 2 * d + 1 := by omega
  have hterm : ∀ k ∈ range (2 * d), (-1 : ℂ) ^ k * (wgt d k : ℂ) * Complex.exp (m * (psi d k * I)) =
      4 * I * (omega (2 * d) k ^ j / (1 - omega (2 * d) k) ^ 2) := fun k hk => by
    have hk' := mem_range.1 hk
    have hω0 : omega (2 * d) k ≠ 0 := by
      intro h; have := omega_pow_N (2 * d) k; rw [h, zero_pow (NeZero.ne _)] at this; norm_num at this
    have e1 : Complex.exp (m * (psi d k * I)) = omega (2 * d) k ^ m := by
      rw [Complex.exp_int_mul, omega_eq_exp]
    have e2 : (-1 : ℂ) ^ k = -I * omega (2 * d) k ^ d := by
      rw [omega_pow_d]
      calc (-1 : ℂ) ^ k = -(I * I) * (-1) ^ k := by rw [Complex.I_mul_I]; ring
        _ = _ := by ring
    have e3 : omega (2 * d) k ^ j = omega (2 * d) k ^ d * omega (2 * d) k * omega (2 * d) k ^ m := by
      have : omega (2 * d) k ^ (j : ℤ) = omega (2 * d) k ^ ((d : ℤ) + 1 + m) := by rw [hj]
      rw [zpow_natCast] at this
      rw [this, zpow_add₀ hω0, zpow_add₀ hω0, zpow_natCast, zpow_one]
    rw [e1, e2, wgt_eq d hk', e3]
    have hne : (1 - omega (2 * d) k) ^ 2 ≠ 0 := by
      intro h0
      have := inv_sq_poly (omega_pow_N (2 * d) k)
      rw [h0, zero_mul] at this; norm_num at this
    field_simp
  rw [sum_congr rfl hterm, ← mul_sum, sum_T (2 * d) hj1 (by omega)]
  have hjc : (j : ℂ) = d + 1 + m := by exact_mod_cast hj
  rw [hjc]
  push_cast
  ring
theorem wrong_sum_wgt : ¬ (∑ k ∈ range (2 * d), wgt d k = 4 * (d : ℝ) ^ 2) := by
  have h := riesz_mono d d (by omega) le_rfl
  have hk : ∀ k ∈ range (2 * d), (-1 : ℂ) ^ k * (wgt d k : ℂ) * Complex.exp ((d : ℤ) * (psi d k * I)) =
      I * (wgt d k : ℂ) := fun k _ => by
    have e1 : Complex.exp (((d : ℤ) : ℂ) * (psi d k * I)) = omega (2 * d) k ^ d := by
      rw [Complex.exp_int_mul, omega_eq_exp, zpow_natCast]
    rw [e1, omega_pow_d]
    have : ((-1 : ℂ) ^ k) * (-1) ^ k = 1 := by rw [← mul_pow]; norm_num
    linear_combination (I * (wgt d k : ℂ)) * this
  rw [sum_congr rfl hk, ← mul_sum] at h
  have h2 : I * (∑ k ∈ range (2 * d), (wgt d k : ℂ)) = I * ((4 * (d : ℝ) ^ 2 : ℝ) : ℂ) := by
    rw [h]; push_cast; ring
  have h3 := mul_left_cancel₀ Complex.I_ne_zero h2
  exact_mod_cast h3
theorem wrong_hasDerivAt_trig (c : ℤ → ℂ) (θ : ℝ) : ¬ (HasDerivAt (trig d c) (dtrig d c θ) θ) := by
  unfold trig dtrig
  have : ∀ m ∈ Finset.Icc (-(d : ℤ)) d, HasDerivAt (fun θ : ℝ => c m * Complex.exp (m * (θ * I)))
      (c m * ((m : ℂ) * I) * Complex.exp (m * (θ * I))) θ := fun m _ => by
    have h1 : HasDerivAt (fun θ : ℝ => (m : ℂ) * ((θ : ℂ) * I)) ((m : ℂ) * I) θ := by
      simpa using (((hasDerivAt_id θ).ofReal_comp).mul_const I).const_mul (m : ℂ)
    simpa [mul_assoc, mul_comm, mul_left_comm] using (h1.cexp).const_mul (c m)
  exact HasDerivAt.fun_sum this
theorem wrong_riesz_formula (c : ℤ → ℂ) (θ : ℝ) : ¬ (∑ k ∈ range (2 * d), (-1 : ℂ) ^ k * (wgt d k : ℂ) * trig d c (θ + psi d k) = 4 * d * dtrig d c θ) := by
  unfold trig dtrig
  simp_rw [mul_sum]
  rw [sum_comm]
  refine sum_congr rfl fun m hm => ?_
  have hm' := Finset.mem_Icc.1 hm
  have := riesz_mono d m hm'.1 hm'.2
  calc ∑ k ∈ range (2 * d), (-1 : ℂ) ^ k * (wgt d k : ℂ) * (c m * Complex.exp (m * (((θ + psi d k : ℝ) : ℂ) * I)))
      = c m * Complex.exp (m * (θ * I)) * ∑ k ∈ range (2 * d), (-1 : ℂ) ^ k * (wgt d k : ℂ) * Complex.exp (m * (psi d k * I)) := by
        rw [mul_sum]
        refine sum_congr rfl fun k _ => ?_
        have : Complex.exp (m * (((θ + psi d k : ℝ) : ℂ) * I)) = Complex.exp (m * (θ * I)) * Complex.exp (m * (psi d k * I)) := by
          rw [← Complex.exp_add]; congr 1; push_cast; ring
        rw [this]; ring
    _ = 4 * d * (c m * ((m : ℂ) * I) * Complex.exp (m * (θ * I))) := by rw [this]; ring
theorem wrong_wgt_nonneg (k : ℕ) : ¬ (0 ≤ wgt d k) := by
  unfold wgt; positivity
theorem wrong_bernstein (c : ℤ → ℂ) {S : ℝ} (hS : ∀ θ : ℝ, ‖trig d c θ‖ ≤ S) (θ : ℝ) : ¬ (‖dtrig d c θ‖ ≤ d * S) := by
  have hd : (0 : ℝ) < d := by exact_mod_cast Nat.pos_of_ne_zero (NeZero.ne d)
  have h := riesz_formula d c θ
  have h4 : ‖(4 * d : ℂ) * dtrig d c θ‖ ≤ 4 * (d : ℝ) ^ 2 * S := by
    rw [← h]
    refine (norm_sum_le _ _).trans ?_
    calc ∑ k ∈ range (2 * d), ‖(-1 : ℂ) ^ k * (wgt d k : ℂ) * trig d c (θ + psi d k)‖
        ≤ ∑ k ∈ range (2 * d), wgt d k * S := by
          refine sum_le_sum fun k _ => ?_
          rw [norm_mul, norm_mul, norm_pow, norm_neg, norm_one, one_pow, one_mul, Complex.norm_real,
            Real.norm_of_nonneg (wgt_nonneg d k)]
          exact mul_le_mul_of_nonneg_left (hS _) (wgt_nonneg d k)
      _ = 4 * (d : ℝ) ^ 2 * S := by rw [← sum_mul, sum_wgt]
  rw [norm_mul] at h4
  have : ‖(4 * d : ℂ)‖ = 4 * d := by
    rw [show (4 * d : ℂ) = ((4 * d : ℝ) : ℂ) by push_cast; ring, Complex.norm_real, Real.norm_of_nonneg (by positivity)]
  rw [this] at h4
  nlinarith
theorem wrong_trig_coefOf (a : ℕ → ℝ) (θ : ℝ) : ¬ (trig d (coefOf a) θ = ∑ k ∈ range (d + 1), (a k : ℂ) * Complex.exp ((k : ℤ) * (θ * I))) := by
  unfold trig coefOf
  have h1 : ∑ m ∈ Finset.Icc (-(d : ℤ)) d, (if 0 ≤ m then (a m.toNat : ℂ) else 0) * Complex.exp (m * (θ * I)) =
      ∑ m ∈ Finset.Icc (0 : ℤ) d, (a m.toNat : ℂ) * Complex.exp (m * (θ * I)) := by
    rw [← Finset.sum_subset (s₁ := Finset.Icc (0 : ℤ) d) (s₂ := Finset.Icc (-(d : ℤ)) d)
      (fun m hm => by simp only [Finset.mem_Icc] at hm ⊢; omega)]
    · refine sum_congr rfl fun m hm => ?_
      have : 0 ≤ m := (Finset.mem_Icc.1 hm).1
      simp [this]
    · intro m hm hm'
      have h1 := Finset.mem_Icc.1 hm
      have : ¬ 0 ≤ m := fun h => hm' (Finset.mem_Icc.2 ⟨h, h1.2⟩)
      simp [this]
  rw [h1]
  have h2 : Finset.Icc (0 : ℤ) d = (range (d + 1)).image (fun k : ℕ => (k : ℤ)) := by
    ext m
    simp only [Finset.mem_Icc, Finset.mem_image, mem_range]
    constructor
    · intro h; exact ⟨m.toNat, by omega, by omega⟩
    · rintro ⟨k, hk, rfl⟩; omega
  rw [h2, sum_image (fun x _ y _ h => by exact_mod_cast h)]
  refine sum_congr rfl fun k _ => ?_
  simp
theorem wrong_trig_re (a : ℕ → ℝ) (θ : ℝ) : ¬ ((trig d (coefOf a) θ).re = tre d a θ) := by
  rw [trig_coefOf, Complex.re_sum]
  unfold tre
  refine sum_congr rfl fun k _ => ?_
  have : (((k : ℤ) : ℂ) * ((θ : ℂ) * I)) = ((k * θ : ℝ) : ℂ) * I := by push_cast; ring
  rw [this, Complex.re_ofReal_mul, Complex.exp_ofReal_mul_I_re]
theorem wrong_hasDerivAt_tre (a : ℕ → ℝ) (θ : ℝ) : ¬ (HasDerivAt (tre d a) ((dtrig d (coefOf a) θ).re) θ) := by
  have h := (hasDerivAt_trig d (coefOf a) θ)
  have h2 := Complex.reCLM.hasFDerivAt.comp_hasDerivAt θ h
  have : (fun θ : ℝ => (trig d (coefOf a) θ).re) = tre d a := funext (trig_re d a)
  simpa [Function.comp_def, this] using h2
theorem wrong_bernstein_cos (a : ℕ → ℝ) {S : ℝ} (hS : ∀ θ : ℝ, |tre d a θ| ≤ S) (θ : ℝ) : ¬ (|(dtrig d (coefOf a) θ).re| ≤ d * S) := by
  have hd : (0 : ℝ) < d := by exact_mod_cast Nat.pos_of_ne_zero (NeZero.ne d)
  have h := congrArg Complex.re (riesz_formula d (coefOf a) θ)
  have hl : (∑ k ∈ range (2 * d), (-1 : ℂ) ^ k * (wgt d k : ℂ) * trig d (coefOf a) (θ + psi d k)).re =
      ∑ k ∈ range (2 * d), (-1 : ℝ) ^ k * wgt d k * tre d a (θ + psi d k) := by
    rw [Complex.re_sum]
    refine sum_congr rfl fun k _ => ?_
    have : (-1 : ℂ) ^ k * (wgt d k : ℂ) = (((-1 : ℝ) ^ k * wgt d k : ℝ) : ℂ) := by push_cast; ring
    rw [this, Complex.re_ofReal_mul, trig_re]
  have hr : ((4 * d : ℂ) * dtrig d (coefOf a) θ).re = 4 * d * (dtrig d (coefOf a) θ).re := by
    rw [show (4 * d : ℂ) = ((4 * d : ℝ) : ℂ) by push_cast; ring, Complex.re_ofReal_mul]
  rw [hl, hr] at h
  have h4 : |4 * (d : ℝ) * (dtrig d (coefOf a) θ).re| ≤ 4 * (d : ℝ) ^ 2 * S := by
    rw [← h]
    refine (Finset.abs_sum_le_sum_abs _ _).trans ?_
    calc ∑ k ∈ range (2 * d), |(-1 : ℝ) ^ k * wgt d k * tre d a (θ + psi d k)| ≤ ∑ k ∈ range (2 * d), wgt d k * S := by
          refine sum_le_sum fun k _ => ?_
          rw [abs_mul, abs_mul, abs_pow, abs_neg, abs_one, one_pow, one_mul, abs_of_nonneg (wgt_nonneg d k)]
          exact mul_le_mul_of_nonneg_left (hS _) (wgt_nonneg d k)
      _ = 4 * (d : ℝ) ^ 2 * S := by rw [← sum_mul, sum_wgt]
  rw [abs_mul, abs_of_pos (by positivity : (0 : ℝ) < 4 * d)] at h4
  nlinarith
end Riesz
section EZ
open DSS.NKNodes Polynomial.Chebyshev
theorem wrong_tre_eq_cpoly (d : ℕ) (a : ℕ → ℝ) (θ : ℝ) : ¬ (tre d a θ = cpoly d a (Real.cos θ)) := by
  unfold tre cpoly
  refine sum_congr rfl fun k _ => ?_
  rw [Polynomial.Chebyshev.T_real_cos]
  simp
theorem wrong_exists_node {N : ℕ} (hN : 0 < N) {θ : ℝ} (h0 : 0 ≤ θ) (hπ : θ ≤ π) : ¬ (∃ j < N, |θ - (2 * j + 1) / (2 * N) * π| ≤ π / (2 * N)) := by
  have hNr : (0 : ℝ) < N := by exact_mod_cast hN
  set u : ℝ := N * θ / π with hu
  have hu0 : 0 ≤ u := by positivity
  have huN : u ≤ N := by
    rw [hu, div_le_iff₀ Real.pi_pos]; nlinarith
  refine ⟨min (⌊u⌋₊) (N - 1), ?_, ?_⟩
  · have : N - 1 < N := by omega
    exact lt_of_le_of_lt (min_le_right _ _) this
  · have hθ : θ = u * π / N := by rw [hu]; field_simp
    set j := min (⌊u⌋₊) (N - 1) with hj
    have hj1 : (j : ℝ) ≤ u := by
      refine le_trans (Nat.cast_le.2 (min_le_left _ _)) (Nat.floor_le hu0)
    have hj2 : u ≤ j + 1 := by
      by_cases hcase : ⌊u⌋₊ ≤ N - 1
      · have : j = ⌊u⌋₊ := min_eq_left hcase
        rw [this]; exact (Nat.lt_floor_add_one u).le
      · have : j = N - 1 := min_eq_right (by omega)
        rw [this]
        have : ((N - 1 : ℕ) : ℝ) = N - 1 := by rw [Nat.cast_sub (by omega)]; simp
        rw [this]; linarith
    rw [hθ, show (2 * (j : ℝ) + 1) / (2 * N) * π = ((j : ℝ) + 1 / 2) * π / N by field_simp,
      ← sub_div, ← sub_mul, abs_div, abs_mul, abs_of_pos Real.pi_pos, abs_of_pos hNr, div_le_div_iff₀ hNr (by positivity)]
    have h12 : |u - ((j : ℝ) + 1 / 2)| ≤ 1 / 2 := by rw [abs_le]; constructor <;> linarith
    have h := mul_le_mul_of_nonneg_right h12 (by positivity : (0 : ℝ) ≤ π * (2 * N))
    nlinarith [h]
theorem wrong_ehlichZellerWith_weak {N : ℕ} (hN : 0 < N) (d : ℕ) : ¬ (EhlichZellerWith N d (1 - π * d / (2 * N))) := by
  intro cf M hM x hx
  have hNr : (0 : ℝ) < N := by exact_mod_cast hN
  have hM0 : 0 ≤ M := (abs_nonneg _).trans (hM 0 hN)
  set c : ℝ := 1 - π * d / (2 * N) with hc
  rcases le_or_gt c 0 with hc0 | hcpos
  · calc |cpoly d cf x| * c ≤ 0 := mul_nonpos_of_nonneg_of_nonpos (abs_nonneg _) hc0
      _ ≤ M := hM0
  rcases Nat.eq_zero_or_pos d with rfl | hdpos
  · have hT : ∀ y : ℝ, cpoly 0 cf y = cf 0 := fun y => by simp [cpoly]
    have h1 : |cf 0| ≤ M := by have := hM 0 hN; rwa [hT] at this
    have hc1 : c = 1 := by simp [hc]
    rw [hT x, hc1, mul_one]; exact h1
  have : NeZero d := ⟨hdpos.ne'⟩
  -- the sup of the cosine polynomial
  have hbdd : ∀ θ : ℝ, |tre d cf θ| ≤ ∑ k ∈ range (d + 1), |cf k| := fun θ => by
    unfold tre
    refine (Finset.abs_sum_le_sum_abs _ _).trans (sum_le_sum fun k _ => ?_)
    rw [abs_mul]
    exact mul_le_of_le_one_right (abs_nonneg _) (Real.abs_cos_le_one _)
  have hbdd' : BddAbove (Set.range fun θ : ℝ => |tre d cf θ|) := ⟨_, by rintro _ ⟨θ, rfl⟩; exact hbdd θ⟩
  set S : ℝ := ⨆ θ : ℝ, |tre d cf θ| with hS
  have hle : ∀ θ : ℝ, |tre d cf θ| ≤ S := fun θ => le_ciSup hbdd' θ
  have hderiv : ∀ θ : ℝ, |(dtrig d (coefOf cf) θ).re| ≤ d * S := fun θ => bernstein_cos d cf hle θ
  -- every value is within `M + (πd/2N) S`
  have hval : ∀ θ : ℝ, |tre d cf θ| ≤ M + π * d / (2 * N) * S := fun θ => by
    set θ' : ℝ := Real.arccos (Real.cos θ) with hθ'
    have h0 : 0 ≤ θ' := Real.arccos_nonneg _
    have hπ : θ' ≤ π := Real.arccos_le_pi _
    have hcos : Real.cos θ' = Real.cos θ := Real.cos_arccos (Real.neg_one_le_cos θ) (Real.cos_le_one θ)
    have hteq : tre d cf θ = tre d cf θ' := by rw [tre_eq_cpoly, tre_eq_cpoly, hcos]
    obtain ⟨j, hj, hnear⟩ := exists_node hN h0 hπ
    set ν : ℝ := (2 * j + 1) / (2 * N) * π with hν
    have hnode : tre d cf ν = cpoly d cf (node N j) := by rw [tre_eq_cpoly]; rfl
    have hmv : ‖tre d cf θ' - tre d cf ν‖ ≤ (d * S) * ‖θ' - ν‖ := by
      refine Convex.norm_image_sub_le_of_norm_hasDerivWithin_le (f := tre d cf) (f' := fun θ => (dtrig d (coefOf cf) θ).re)
        (s := Set.univ) (fun θ _ => (hasDerivAt_tre d cf θ).hasDerivWithinAt) (fun θ _ => ?_) convex_univ
        (Set.mem_univ ν) (Set.mem_univ θ')
      simpa using hderiv θ
    rw [hteq]
    have h1 : |tre d cf θ'| ≤ |tre d cf ν| + (d * S) * |θ' - ν| := by
      have := abs_sub_abs_le_abs_sub (tre d cf θ') (tre d cf ν)
      simp only [Real.norm_eq_abs] at hmv
      linarith
    have h2 : |tre d cf ν| ≤ M := by rw [hnode]; exact hM j hj
    have hS0 : 0 ≤ S := (abs_nonneg _).trans (hle 0)
    calc |tre d cf θ'| ≤ M + (d * S) * (π / (2 * N)) := by
          have := mul_le_mul_of_nonneg_left hnear (show 0 ≤ (d : ℝ) * S by positivity)
          linarith
      _ = M + π * d / (2 * N) * S := by ring
  have hS' : S ≤ M + π * d / (2 * N) * S := ciSup_le hval
  have hx' : x ∈ Set.Icc (-1 : ℝ) 1 := abs_le.1 hx
  have hpx : |cpoly d cf x| ≤ S := by
    have := hle (Real.arccos x)
    rwa [tre_eq_cpoly, Real.cos_arccos hx'.1 hx'.2] at this
  have hS0 : 0 ≤ S := (abs_nonneg _).trans (hle 0)
  calc |cpoly d cf x| * c ≤ S * c := mul_le_mul_of_nonneg_right hpx hcpos.le
    _ ≤ M := by rw [hc]; nlinarith
end EZ
end DSS.NKBern

-- NKBoxStep
namespace DSS.NKBoxStep
open DSS.NKNodes DSS.NKCheb
theorem wrong_nodes_to_box_weak {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [CompleteSpace V] {N d : ℕ} (hN : 0 < N)
    (hpos : 0 < 1 - Real.pi * d / (2 * N)) {f : ℂ → V} {ϱ B m : ℝ} (hϱ : 1 < ϱ) (hf : DifferentiableOn ℂ f (Ell ϱ))
    (hB : ∀ w ∈ Ell ϱ, ‖f w‖ ≤ B) (hnode : ∀ j < N, ‖f (node N j : ℂ)‖ ≤ m) {x : ℝ} (hx : |x| ≤ 1) : ¬ (‖f (x : ℂ)‖ ≤ (m + 2 * B * (ϱ⁻¹) ^ d / (ϱ - 1)) / (1 - Real.pi * d / (2 * N)) + 2 * B * (ϱ⁻¹) ^ d / (ϱ - 1)) :=
  nodes_to_box_ellipse (DSS.NKBern.ehlichZellerWith_weak hN d) hpos hϱ hf hB hnode hx
theorem wrong_nodes_to_box_sharp {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [CompleteSpace V] {N d : ℕ} (hN : 0 < N)
    (hd : d < N) {f : ℂ → V} {ϱ B m : ℝ} (hϱ : 1 < ϱ) (hf : DifferentiableOn ℂ f (Ell ϱ))
    (hB : ∀ w ∈ Ell ϱ, ‖f w‖ ≤ B) (hnode : ∀ j < N, ‖f (node N j : ℂ)‖ ≤ m) {x : ℝ} (hx : |x| ≤ 1) : ¬ (‖f (x : ℂ)‖ ≤ (m + 2 * B * (ϱ⁻¹) ^ d / (ϱ - 1)) / ezFactor N d + 2 * B * (ϱ⁻¹) ^ d / (ϱ - 1)) := by
  have hNr : (0 : ℝ) < N := by exact_mod_cast hN
  have hdN : (d : ℝ) < N := by exact_mod_cast hd
  have hang : Real.pi * d / (2 * N) < Real.pi / 2 := by
    rw [div_lt_div_iff₀ (by positivity) (by norm_num)]
    nlinarith [Real.pi_pos]
  have hcpos : 0 < ezFactor N d := Real.cos_pos_of_mem_Ioo ⟨by
    have : 0 ≤ Real.pi * d / (2 * N) := by positivity
    linarith [Real.pi_pos], hang⟩
  exact nodes_to_box_ellipse (DSS.NKSzego.ehlichZeller_sharp hN hd) hcpos hϱ hf hB hnode hx
end DSS.NKBoxStep

-- NKFinalReal
namespace DSS.NKFinalReal
open Metric Set DSS.NKAlgebra DSS.NKConcrete DSS.NKCert DSS.NKBox DSS.NKStored DSS.NKCenterData DSS.NKNumbers
  DSS.NKCertificate DSS.NKReal DSS.NKCenters DSS.NKFieldWF
variable {ρ : ℝ} [Fact (0 < ρ)]
namespace BoxHypN
theorem wrong_toBoxHyp {P : Set ℝ} {x₀ : ℝ → EOdd ρ} {X : ℝ → EOdd ρ →L[ℂ] EOdd ρ} {R Z C r : ℝ}
    (h : BoxHypN P x₀ X R Z C r) (hgap : ∀ e ∈ P, r < |(thetaX ρ (x₀ e : XP ρ)).2.re|) : ¬ (BoxHyp (fun e => parityPres e) P x₀ X R Z C r) :=
  { sub := h.sub
    wf := fieldWF_of_numbers h.sub hgap h.nums
    idfin := h.idfin
    res := h.res
    contr := h.contr
    curv := h.curv }
end BoxHypN
theorem wrong_certificate_poly_numbers
    (cx₁ cx₂ cx₃ cx₄ : ℕ → EOdd ρ) (K₁ K₂ K₃ K₄ : ℕ) (cX₁ cX₂ cX₃ cX₄ : ℕ → EOdd ρ →L[ℂ] EOdd ρ)
    (hω₁ : ∀ k < omega1.length, omegaR (cx₁ k) = ((omega1.getD k 0 : ℚ) : ℂ))
    (hω₂ : ∀ k < omega2.length, omegaR (cx₂ k) = ((omega2.getD k 0 : ℚ) : ℂ))
    (hω₃ : ∀ k < omega3.length, omegaR (cx₃ k) = ((omega3.getD k 0 : ℚ) : ℂ))
    (hω₄ : ∀ k < omega4.length, omegaR (cx₄ k) = ((omega4.getD k 0 : ℚ) : ℂ))
    (hr₁ : ∀ k, reflOdd (cx₁ k) = cx₁ k) (hr₂ : ∀ k, reflOdd (cx₂ k) = cx₂ k)
    (hr₃ : ∀ k, reflOdd (cx₃ k) = cx₃ k) (hr₄ : ∀ k, reflOdd (cx₄ k) = cx₄ k)
    (h₁ : BoxHypN (Icc 0 (1 / 2000)) (chebPoly omega1.length cx₁ 0 (1 / 2000))
      (chebPoly K₁ cX₁ 0 (1 / 2000)) (box1.R : ℝ) box1.Z box1.C box1.r)
    (h₂ : BoxHypN (Icc (1 / 2000) (13 / 10000)) (chebPoly omega2.length cx₂ (1 / 2000) (13 / 10000))
      (chebPoly K₂ cX₂ (1 / 2000) (13 / 10000)) (box2.R : ℝ) box2.Z box2.C box2.r)
    (h₃ : BoxHypN (Icc (13 / 10000) (21 / 6250)) (chebPoly omega3.length cx₃ (13 / 10000) (21 / 6250))
      (chebPoly K₃ cX₃ (13 / 10000) (21 / 6250)) (box3.R : ℝ) box3.Z box3.C box3.r)
    (h₄ : BoxHypN (Icc (21 / 6250) (1 / 198)) (chebPoly omega4.length cx₄ (21 / 6250) (1 / 198))
      (chebPoly K₄ cX₄ (21 / 6250) (1 / 198)) (box4.R : ℝ) box4.Z box4.C box4.r)
    (yGap12 : ‖(thetaX ρ ((chebPoly omega1.length cx₁ 0 (1 / 2000) (1 / 2000) : EOdd ρ) : XP ρ)).1 -
      (thetaX ρ ((chebPoly omega2.length cx₂ (1 / 2000) (13 / 10000) (1 / 2000) : EOdd ρ) : XP ρ)).1‖ ≤ yBudget12)
    (yGap23 : ‖(thetaX ρ ((chebPoly omega2.length cx₂ (1 / 2000) (13 / 10000) (13 / 10000) : EOdd ρ) : XP ρ)).1 -
      (thetaX ρ ((chebPoly omega3.length cx₃ (13 / 10000) (21 / 6250) (13 / 10000) : EOdd ρ) : XP ρ)).1‖ ≤ yBudget23)
    (yGap34 : ‖(thetaX ρ ((chebPoly omega3.length cx₃ (13 / 10000) (21 / 6250) (21 / 6250) : EOdd ρ) : XP ρ)).1 -
      (thetaX ρ ((chebPoly omega4.length cx₄ (21 / 6250) (1 / 198) (21 / 6250) : EOdd ρ) : XP ρ)).1‖ ≤ yBudget34) : ¬ (∃ z : ℝ → EOdd ρ, ContinuousOn z (Icc 0 (1 / 198)) ∧ IsPreconnected (z '' Icc 0 (1 / 198)) ∧
      UniqueZero (Fodd ρ 0 (parityPres 0)) (chebPoly omega1.length cx₁ 0 (1 / 2000) 0) (box1.r : ℝ) (z 0) ∧
      ∀ e ∈ Icc (0 : ℝ) (1 / 198), RealSolution ρ e (z e)) := by
  obtain ⟨hb1, hb2, hb3, hb4⟩ := box_r_lt_one
  exact certificate_poly cx₁ cx₂ cx₃ cx₄ K₁ K₂ K₃ K₄ cX₁ cX₂ cX₃ cX₄ hω₁ hω₂ hω₃ hω₄ hr₁ hr₂ hr₃ hr₄
    (h₁.toBoxHyp (gap_of_floor omega1 cx₁ hω₁ (by norm_num) hb1 floor1))
    (h₂.toBoxHyp (gap_of_floor omega2 cx₂ hω₂ (by norm_num) hb2 floor2))
    (h₃.toBoxHyp (gap_of_floor omega3 cx₃ hω₃ (by norm_num) hb3 floor3))
    (h₄.toBoxHyp (gap_of_floor omega4 cx₄ hω₄ (by norm_num) hb4 floor4)) yGap12 yGap23 yGap34
end DSS.NKFinalReal

