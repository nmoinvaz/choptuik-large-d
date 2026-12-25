import Mathlib.Analysis.SpecialFunctions.Complex.Circle
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Algebra.Field.GeomSum
import Mathlib.Algebra.Ring.GeomSum

/-!
# Bernstein's inequality for trigonometric polynomials, by Riesz's interpolation formula (#1329, leanreal)

Notes for the file: `N = 2d`, `ζ = e^{iπ/N}`, the nodes `ω_k = ζ^{2k+1}` (`k < N`) are the roots of `z^N = -1`.
Riesz (1914): for `t(θ) = Σ_{|m| ≤ d} c_m e^{imθ}`, `t′(θ) = (1/4d) Σ_{k<2d} (−1)^k w_k t(θ + ψ_k)` with
`ψ_k = (2k+1)π/(2d)`, `w_k = 1/sin²(ψ_k/2)`; `Σ w_k = 4d²`, hence `‖t′‖ ≤ d ‖t‖`.
-/

set_option linter.unusedSectionVars false

namespace DSS.NKBern

open Complex Finset
open scoped Real

section Roots

variable (N : ℕ) [NeZero N]

/-- `ζ = e^{iπ/N}`. -/
noncomputable def zeta : ℂ := Complex.exp (π * I / N)

theorem zeta_pow_N : zeta N ^ N = -1 := by
  unfold zeta
  rw [← Complex.exp_nat_mul]
  have hN : (N : ℂ) ≠ 0 := by exact_mod_cast NeZero.ne N
  rw [show (N : ℂ) * (π * I / N) = π * I by field_simp]
  exact Complex.exp_pi_mul_I

theorem zeta_ne_zero : zeta N ≠ 0 := Complex.exp_ne_zero _

/-- The root `ω_k = ζ^{2k+1}`. -/
noncomputable def omega (k : ℕ) : ℂ := zeta N ^ (2 * k + 1)

theorem omega_pow_N (k : ℕ) : omega N k ^ N = -1 := by
  unfold omega
  have h : (zeta N ^ (2 * k + 1)) ^ N = (zeta N ^ N) ^ (2 * k + 1) := by rw [← pow_mul, ← pow_mul, mul_comm]
  rw [h, zeta_pow_N, Odd.neg_one_pow ⟨k, rfl⟩]

/-- `Σ_k ω_k^u = 0` unless `N ∣ u`. -/
theorem sum_omega_pow_of_not_dvd {u : ℕ} (hu : ¬ N ∣ u) : ∑ k ∈ range N, omega N k ^ u = 0 := by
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

theorem sum_omega_pow_N : ∑ k ∈ range N, omega N k ^ N = -(N : ℂ) := by
  simp [omega_pow_N]

theorem sum_omega_pow_two_N : ∑ k ∈ range N, omega N k ^ (2 * N) = (N : ℂ) := by
  simp [pow_mul', omega_pow_N]

/-- `Σ_k ω_k^u` for `1 ≤ u ≤ 2N`: `−N` at `u = N`, `N` at `u = 2N`, else `0`. -/
theorem sum_omega_pow {u : ℕ} (h1 : 1 ≤ u) (h2 : u ≤ 2 * N) :
    ∑ k ∈ range N, omega N k ^ u = if u = N then -(N : ℂ) else if u = 2 * N then (N : ℂ) else 0 := by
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

theorem sum_mul_geom (ω : ℂ) (N : ℕ) :
    (1 - ω) * ∑ s ∈ range N, ((s : ℂ) + 1) * ω ^ s = ∑ s ∈ range N, ω ^ s - N * ω ^ N := by
  induction N with
  | zero => simp
  | succ N ih =>
    rw [sum_range_succ, sum_range_succ, mul_add, ih]
    push_cast
    ring

/-- **`1/(1−ω)² = Σ_{s<N} ((2s+2−N)/4) ω^s` for `ω^N = −1`.** -/
theorem inv_sq_poly {N : ℕ} {ω : ℂ} (hω : ω ^ N = -1) :
    (1 - ω) ^ 2 * ∑ s ∈ range N, (2 * (s : ℂ) + 2 - N) * ω ^ s = 4 := by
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

theorem omega_inv_sq (k : ℕ) :
    1 / (1 - omega N k) ^ 2 = (1 / 4) * ∑ s ∈ range N, (2 * (s : ℂ) + 2 - N) * omega N k ^ s := by
  have h := inv_sq_poly (omega_pow_N N k)
  rw [one_div]
  refine inv_eq_of_mul_eq_one_right ?_
  linear_combination (1 / 4 : ℂ) * h

/-- **The key sum**: `Σ_k ω_k^j/(1−ω_k)² = (N/4)(2j − N − 2)` for `1 ≤ j ≤ N + 1`. -/
theorem sum_T {j : ℕ} (h1 : 1 ≤ j) (h2 : j ≤ N + 1) :
    ∑ k ∈ range N, omega N k ^ j / (1 - omega N k) ^ 2 = ((N : ℂ) / 4) * (2 * j - N - 2) := by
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

/-- `N = 2d`. -/
instance : NeZero (2 * d) := ⟨by have := NeZero.ne d; omega⟩

/-- The nodes `ψ_k = (2k+1)π/(2d)`. -/
noncomputable def psi (k : ℕ) : ℝ := (2 * k + 1) * π / (2 * d)

/-- The weights `w_k = 1/sin²(ψ_k/2)`. -/
noncomputable def wgt (k : ℕ) : ℝ := 1 / Real.sin (psi d k / 2) ^ 2

theorem omega_eq_exp (k : ℕ) : omega (2 * d) k = Complex.exp (psi d k * I) := by
  unfold omega zeta psi
  rw [← Complex.exp_nat_mul]
  congr 1
  push_cast
  have hd : (d : ℂ) ≠ 0 := by exact_mod_cast NeZero.ne d
  field_simp

theorem sin_psi_pos {k : ℕ} (hk : k < 2 * d) : 0 < Real.sin (psi d k / 2) := by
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

/-- `(1−ω)² = −4 ω sin²(ψ/2)` for `ω = e^{iψ}`. -/
theorem one_sub_exp_sq (a : ℝ) :
    (1 - Complex.exp (a * I)) ^ 2 = -4 * Complex.exp (a * I) * (Real.sin (a / 2) : ℂ) ^ 2 := by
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

/-- `w_k = −4ω_k/(1−ω_k)²`. -/
theorem wgt_eq {k : ℕ} (hk : k < 2 * d) :
    (wgt d k : ℂ) = -4 * omega (2 * d) k / (1 - omega (2 * d) k) ^ 2 := by
  have hs := sin_psi_pos d hk
  have hS : ((Real.sin (psi d k / 2) : ℝ) : ℂ) ≠ 0 := by exact_mod_cast hs.ne'
  rw [omega_eq_exp, one_sub_exp_sq]
  unfold wgt
  rw [Complex.ofReal_div, Complex.ofReal_one, Complex.ofReal_pow]
  have hne : Complex.exp (psi d k * I) ≠ 0 := Complex.exp_ne_zero _
  field_simp

theorem zeta_pow_d : zeta (2 * d) ^ d = I := by
  unfold zeta
  rw [← Complex.exp_nat_mul]
  have hd : (d : ℂ) ≠ 0 := by exact_mod_cast NeZero.ne d
  rw [show (d : ℂ) * (π * I / ((2 * d : ℕ) : ℂ)) = π / 2 * I by push_cast; field_simp]
  exact Complex.exp_pi_div_two_mul_I

theorem omega_pow_d (k : ℕ) : omega (2 * d) k ^ d = I * (-1) ^ k := by
  unfold omega
  rw [← pow_mul, mul_comm (2 * k + 1) d, pow_mul, zeta_pow_d, pow_succ, pow_mul, Complex.I_sq]
  ring

/-- **Riesz's identity for the monomials**: `Σ_k (−1)^k w_k e^{imψ_k} = 4 d i m` for `|m| ≤ d`. -/
theorem riesz_mono (m : ℤ) (hm1 : -(d : ℤ) ≤ m) (hm2 : m ≤ d) :
    ∑ k ∈ range (2 * d), (-1 : ℂ) ^ k * (wgt d k : ℂ) * Complex.exp (m * (psi d k * I)) = 4 * d * I * m := by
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

theorem sum_wgt : ∑ k ∈ range (2 * d), wgt d k = 4 * (d : ℝ) ^ 2 := by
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

/-- The trigonometric polynomial `Σ_{|m|≤d} c_m e^{imθ}`. -/
noncomputable def trig (c : ℤ → ℂ) (θ : ℝ) : ℂ := ∑ m ∈ Finset.Icc (-(d : ℤ)) d, c m * Complex.exp (m * (θ * I))

/-- Its derivative. -/
noncomputable def dtrig (c : ℤ → ℂ) (θ : ℝ) : ℂ := ∑ m ∈ Finset.Icc (-(d : ℤ)) d, c m * ((m : ℂ) * I) * Complex.exp (m * (θ * I))

theorem hasDerivAt_trig (c : ℤ → ℂ) (θ : ℝ) : HasDerivAt (trig d c) (dtrig d c θ) θ := by
  unfold trig dtrig
  have : ∀ m ∈ Finset.Icc (-(d : ℤ)) d, HasDerivAt (fun θ : ℝ => c m * Complex.exp (m * (θ * I)))
      (c m * ((m : ℂ) * I) * Complex.exp (m * (θ * I))) θ := fun m _ => by
    have h1 : HasDerivAt (fun θ : ℝ => (m : ℂ) * ((θ : ℂ) * I)) ((m : ℂ) * I) θ := by
      simpa using (((hasDerivAt_id θ).ofReal_comp).mul_const I).const_mul (m : ℂ)
    simpa [mul_assoc, mul_comm, mul_left_comm] using (h1.cexp).const_mul (c m)
  exact HasDerivAt.fun_sum this

/-- **Riesz's interpolation formula**: `4d · t′(θ) = Σ_k (−1)^k w_k t(θ + ψ_k)`. -/
theorem riesz_formula (c : ℤ → ℂ) (θ : ℝ) :
    ∑ k ∈ range (2 * d), (-1 : ℂ) ^ k * (wgt d k : ℂ) * trig d c (θ + psi d k) = 4 * d * dtrig d c θ := by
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

theorem wgt_nonneg (k : ℕ) : 0 ≤ wgt d k := by
  unfold wgt; positivity

/-- **Bernstein's inequality**: `‖t′‖ ≤ d ‖t‖` for a trigonometric polynomial of degree `≤ d`. -/
theorem bernstein (c : ℤ → ℂ) {S : ℝ} (hS : ∀ θ : ℝ, ‖trig d c θ‖ ≤ S) (θ : ℝ) : ‖dtrig d c θ‖ ≤ d * S := by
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

end Riesz

end DSS.NKBern
