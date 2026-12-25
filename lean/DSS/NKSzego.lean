import DSS.NKBern
import DSS.NKNodes
import Mathlib.Topology.Algebra.Polynomial
import Mathlib.Analysis.SpecialFunctions.Trigonometric.InverseDeriv

/-!
# The Riesz–Szegő formula and the sharp Ehlich–Zeller constant (proof/A_all.md §7; row 66; #1329)

For a trigonometric polynomial `t` of degree `d` and `0 < c < π`, with the `2d` nodes `ψ_k = (c + kπ)/d`,

    cos c · t(θ) + (sin c / d) · t′(θ) = Σ_{k<2d} (−1)^k g_k t(θ + ψ_k),     g_k = sin²c / (4d² sin²((c + kπ)/(2d))) > 0,   Σ g_k = 1.

At `c = π/2` this is Riesz's formula of `NKBern.lean`. It gives the van der Corput–Schaake inequality
`t² + (t′/d)² ≤ ‖t‖²`, hence `arccos(t/(‖t‖(1+ε)))` is `d`-Lipschitz, and then Ehlich–Zeller's
`‖p‖ cos(πd/(2N)) ≤ max_j |p(x_j)|` for a polynomial of degree `d` and the zeros of `T_N`.
-/

set_option linter.unusedSectionVars false

namespace DSS.NKSzego

open Complex Finset DSS.NKBern
open scoped Real

section Gen

variable (d : ℕ) [NeZero d]

/-- The nodes `ψ_k = (c + kπ)/d`. -/
noncomputable def psiC (c : ℝ) (k : ℕ) : ℝ := (c + k * π) / d

/-- `η_k = e^{iψ_k}`. -/
noncomputable def eta (c : ℝ) (k : ℕ) : ℂ := Complex.exp (psiC d c k * I)

/-- `λ = e^{2ic}`. -/
noncomputable def lam (c : ℝ) : ℂ := Complex.exp (((2 * c : ℝ) : ℂ) * I)

theorem eta_pow_N (c : ℝ) (k : ℕ) : eta d c k ^ (2 * d) = lam c := by
  unfold eta lam
  rw [← Complex.exp_nat_mul]
  have hd : (d : ℂ) ≠ 0 := by exact_mod_cast NeZero.ne d
  have : ((2 * d : ℕ) : ℂ) * ((psiC d c k : ℂ) * I) = ((2 * c : ℝ) : ℂ) * I + (k : ℤ) * (2 * π * I) := by
    unfold psiC
    push_cast
    field_simp
  rw [this, Complex.exp_add, Complex.exp_int_mul_two_pi_mul_I, mul_one]

/-- `η_k = ρ₀ ζ′^k` with `ρ₀ = e^{ic/d}` and `ζ′ = e^{iπ/d}`. -/
theorem eta_eq (c : ℝ) (k : ℕ) : eta d c k = Complex.exp ((c / d : ℝ) * I) * Complex.exp ((π / d : ℝ) * I) ^ k := by
  unfold eta psiC
  rw [← Complex.exp_nat_mul, ← Complex.exp_add]
  congr 1
  push_cast
  ring

theorem sum_eta_pow_of_not_dvd (c : ℝ) {u : ℕ} (hu : ¬ 2 * d ∣ u) : ∑ k ∈ range (2 * d), eta d c k ^ u = 0 := by
  have hd : (d : ℂ) ≠ 0 := by exact_mod_cast NeZero.ne d
  have hπ : (π : ℂ) ≠ 0 := by exact_mod_cast Real.pi_ne_zero
  set z : ℂ := Complex.exp ((π / d : ℝ) * I) with hz
  set r : ℂ := z ^ u with hr
  have hr1 : r ≠ 1 := by
    intro h
    have h1 : Complex.exp (((u : ℕ) : ℂ) * ((π / d : ℝ) * I)) = 1 := by
      rw [Complex.exp_nat_mul]; exact h
    obtain ⟨n, hn⟩ := Complex.exp_eq_one_iff.1 h1
    apply hu
    have h2 : (u : ℂ) * ((π : ℂ) / d) = n * (2 * π) := by
      have hn' := hn
      push_cast at hn'
      exact mul_right_cancel₀ Complex.I_ne_zero (by linear_combination hn')
    have h3 : (u : ℂ) = n * (2 * d) := by
      field_simp at h2
      linear_combination h2
    have h4 : (u : ℤ) = n * (2 * d) := by exact_mod_cast h3
    have h5 : ((2 * d : ℕ) : ℤ) ∣ (u : ℤ) := ⟨n, by rw [h4]; push_cast; ring⟩
    exact_mod_cast h5
  have hzN : z ^ (2 * d) = 1 := by
    rw [hz, ← Complex.exp_nat_mul]
    have : ((2 * d : ℕ) : ℂ) * (((π / d : ℝ) : ℂ) * I) = 2 * π * I := by push_cast; field_simp
    rw [this]; exact Complex.exp_two_pi_mul_I
  have hrN : r ^ (2 * d) = 1 := by
    rw [hr, ← pow_mul, mul_comm, pow_mul, hzN, one_pow]
  have hk : ∀ k : ℕ, eta d c k ^ u = Complex.exp ((c / d : ℝ) * I) ^ u * r ^ k := fun k => by
    rw [eta_eq, mul_pow, ← pow_mul, hr, ← pow_mul, mul_comm k u]
  simp_rw [hk]
  rw [← mul_sum, geom_sum_eq hr1, hrN]
  simp

theorem sum_eta_pow_N (c : ℝ) : ∑ k ∈ range (2 * d), eta d c k ^ (2 * d) = (2 * d : ℕ) * lam c := by
  simp [eta_pow_N]

theorem sum_eta_pow_two_N (c : ℝ) : ∑ k ∈ range (2 * d), eta d c k ^ (2 * (2 * d)) = (2 * d : ℕ) * lam c ^ 2 := by
  have : ∀ k : ℕ, eta d c k ^ (2 * (2 * d)) = lam c ^ 2 := fun k => by
    rw [mul_comm 2 (2 * d), pow_mul, eta_pow_N]
  simp [this]

theorem sum_eta_pow (c : ℝ) {u : ℕ} (h1 : 1 ≤ u) (h2 : u ≤ 2 * (2 * d)) :
    ∑ k ∈ range (2 * d), eta d c k ^ u =
      if u = 2 * d then ((2 * d : ℕ) : ℂ) * lam c else if u = 2 * (2 * d) then ((2 * d : ℕ) : ℂ) * lam c ^ 2 else 0 := by
  have hdpos : 0 < d := Nat.pos_of_ne_zero (NeZero.ne d)
  by_cases hN : u = 2 * d
  · subst hN; simp [sum_eta_pow_N]
  by_cases hN2 : u = 2 * (2 * d)
  · subst hN2
    have : ¬ (2 * (2 * d) = 2 * d) := by omega
    simp [sum_eta_pow_two_N, this]
  · simp only [hN, hN2, ↓reduceIte]
    apply sum_eta_pow_of_not_dvd
    rintro ⟨q, rfl⟩
    have hq : q = 1 ∨ q = 2 := by
      rcases Nat.eq_zero_or_pos q with rfl | h
      · omega
      · have : q ≤ 2 := by nlinarith
        omega
    rcases hq with rfl | rfl
    · exact hN (by simp)
    · exact hN2 (by ring)

end Gen

section Poly

/-- **`(1−ω)² Σ_{s<N} ((s+1) + λ(N−1−s)) ω^s = (1−λ)²`** for `ω^N = λ`. -/
theorem inv_sq_poly_gen {N : ℕ} {ω lam : ℂ} (hω : ω ^ N = lam) :
    (1 - ω) ^ 2 * ∑ s ∈ range N, (((s : ℂ) + 1) + lam * ((N : ℂ) - 1 - s)) * ω ^ s = (1 - lam) ^ 2 := by
  have hC : ∑ s ∈ range N, (((s : ℂ) + 1) + lam * ((N : ℂ) - 1 - s)) * ω ^ s =
      (1 - lam) * ∑ s ∈ range N, ((s : ℂ) + 1) * ω ^ s + lam * N * ∑ s ∈ range N, ω ^ s := by
    rw [mul_sum, mul_sum, ← sum_add_distrib]
    refine sum_congr rfl fun s _ => by ring
  have hB := sum_mul_geom ω N
  have hP := mul_neg_geom_sum ω N
  rw [hC]
  have h1 : (1 - ω) * ((1 - lam) * ∑ s ∈ range N, ((s : ℂ) + 1) * ω ^ s + lam * N * ∑ s ∈ range N, ω ^ s) =
      (1 - lam) * ∑ s ∈ range N, ω ^ s := by
    linear_combination (1 - lam) * hB + (lam * N) * hP - (N : ℂ) * hω
  calc (1 - ω) ^ 2 * ((1 - lam) * ∑ s ∈ range N, ((s : ℂ) + 1) * ω ^ s + lam * N * ∑ s ∈ range N, ω ^ s)
      = (1 - ω) * ((1 - ω) * ((1 - lam) * ∑ s ∈ range N, ((s : ℂ) + 1) * ω ^ s + lam * N * ∑ s ∈ range N, ω ^ s)) := by ring
    _ = (1 - ω) * ((1 - lam) * ∑ s ∈ range N, ω ^ s) := by rw [h1]
    _ = (1 - lam) * ((1 - ω) * ∑ s ∈ range N, ω ^ s) := by ring
    _ = (1 - lam) ^ 2 := by rw [hP, hω]; ring

end Poly

section Tj

variable (d : ℕ) [NeZero d]

theorem eta_inv_sq (c : ℝ) (hc : lam c ≠ 1) (k : ℕ) :
    1 / (1 - eta d c k) ^ 2 = (1 / (1 - lam c) ^ 2) *
      ∑ s ∈ range (2 * d), (((s : ℂ) + 1) + lam c * (((2 * d : ℕ) : ℂ) - 1 - s)) * eta d c k ^ s := by
  have h := inv_sq_poly_gen (eta_pow_N d c k)
  have h1 : (1 - lam c) ^ 2 ≠ 0 := pow_ne_zero 2 (sub_ne_zero.2 (Ne.symm hc))
  have h2 : (1 - eta d c k) ^ 2 ≠ 0 := by
    intro h0; rw [h0, zero_mul] at h; exact h1 h.symm
  have hC : ∑ s ∈ range (2 * d), (((s : ℂ) + 1) + lam c * (((2 * d : ℕ) : ℂ) - 1 - s)) * eta d c k ^ s =
      (1 - lam c) ^ 2 / (1 - eta d c k) ^ 2 := by
    rw [eq_div_iff h2, mul_comm]; exact h
  rw [hC]
  field_simp

/-- **The key sum**: `Σ_k η_k^j/(1−η_k)² = (Nλ/(1−λ)²)((N−j+1) + λ(j−1))` for `1 ≤ j ≤ N + 1`. -/
theorem sum_T_gen (c : ℝ) (hc : lam c ≠ 1) {j : ℕ} (h1 : 1 ≤ j) (h2 : j ≤ 2 * d + 1) :
    ∑ k ∈ range (2 * d), eta d c k ^ j / (1 - eta d c k) ^ 2 =
      (((2 * d : ℕ) : ℂ) * lam c / (1 - lam c) ^ 2) * ((((2 * d : ℕ) : ℂ) - j + 1) + lam c * ((j : ℂ) - 1)) := by
  have hdpos : 0 < d := Nat.pos_of_ne_zero (NeZero.ne d)
  have e1 : ∀ k : ℕ, eta d c k ^ j / (1 - eta d c k) ^ 2 = (1 / (1 - lam c) ^ 2) *
      ∑ s ∈ range (2 * d), (((s : ℂ) + 1) + lam c * (((2 * d : ℕ) : ℂ) - 1 - s)) * eta d c k ^ (j + s) := fun k => by
    rw [div_eq_mul_one_div, eta_inv_sq d c hc k, mul_left_comm, mul_sum]
    congr 1
    refine sum_congr rfl fun s _ => ?_
    rw [pow_add]; ring
  simp_rw [e1]
  rw [← mul_sum, sum_comm]
  have e2 : ∀ s ∈ range (2 * d), ∑ k ∈ range (2 * d), (((s : ℂ) + 1) + lam c * (((2 * d : ℕ) : ℂ) - 1 - s)) * eta d c k ^ (j + s) =
      (((s : ℂ) + 1) + lam c * (((2 * d : ℕ) : ℂ) - 1 - s)) *
        (if j + s = 2 * d then ((2 * d : ℕ) : ℂ) * lam c else if j + s = 2 * (2 * d) then ((2 * d : ℕ) : ℂ) * lam c ^ 2 else 0) :=
    fun s hs => by
    rw [← mul_sum, sum_eta_pow d c (by omega) (by have := mem_range.1 hs; omega)]
  rw [sum_congr rfl e2]
  rcases Nat.lt_or_ge (2 * d) j with hj | hj
  · have hj' : j = 2 * d + 1 := by omega
    subst hj'
    rw [sum_eq_single (2 * d - 1)]
    · have h5 : 2 * d + 1 + (2 * d - 1) = 2 * (2 * d) := by omega
      have h3 : ¬ (2 * (2 * d) = 2 * d) := by omega
      simp only [h5, h3, ↓reduceIte]
      have : ((2 * d - 1 : ℕ) : ℂ) = ((2 * d : ℕ) : ℂ) - 1 := by rw [Nat.cast_sub (by omega)]; simp
      rw [this]; push_cast; ring
    · intro s hs hne
      have hs' := mem_range.1 hs
      have h3 : ¬ (2 * d + 1 + s = 2 * d) := by omega
      have h4 : ¬ (2 * d + 1 + s = 2 * (2 * d)) := by omega
      simp [h3, h4]
    · intro h; exact absurd (mem_range.2 (by omega)) h
  · rw [sum_eq_single (2 * d - j)]
    · have h5 : j + (2 * d - j) = 2 * d := by omega
      simp only [h5, ↓reduceIte]
      have : ((2 * d - j : ℕ) : ℂ) = ((2 * d : ℕ) : ℂ) - j := by rw [Nat.cast_sub hj]
      rw [this]; ring
    · intro s hs hne
      have hs' := mem_range.1 hs
      have h3 : ¬ (j + s = 2 * d) := by omega
      have h4 : ¬ (j + s = 2 * (2 * d)) := by omega
      simp [h3, h4]
    · intro h; exact absurd (mem_range.2 (by omega)) h

end Tj

section Weights

variable (d : ℕ) [NeZero d]

/-- The weights `g_k = sin²c / (4d² sin²((c + kπ)/(2d)))`. -/
noncomputable def gwt (c : ℝ) (k : ℕ) : ℝ := Real.sin c ^ 2 / (4 * (d : ℝ) ^ 2 * Real.sin ((c + k * π) / (2 * d)) ^ 2)

theorem sin_half_pos {c : ℝ} (h0 : 0 < c) (hπ : c < π) {k : ℕ} (hk : k < 2 * d) :
    0 < Real.sin ((c + k * π) / (2 * d)) := by
  have hd : (0 : ℝ) < d := by exact_mod_cast Nat.pos_of_ne_zero (NeZero.ne d)
  apply Real.sin_pos_of_pos_of_lt_pi
  · positivity
  · rw [div_lt_iff₀ (by positivity)]
    have : (k : ℝ) + 1 ≤ 2 * d := by exact_mod_cast hk
    nlinarith [Real.pi_pos]

theorem gwt_nonneg (c : ℝ) (k : ℕ) : 0 ≤ gwt d c k := by
  unfold gwt; positivity

theorem lam_ne_one {c : ℝ} (h0 : 0 < c) (hπ : c < π) : lam c ≠ 1 := by
  intro h
  unfold lam at h
  obtain ⟨n, hn⟩ := Complex.exp_eq_one_iff.1 h
  have h1 : ((2 * c : ℝ) : ℂ) = n * (2 * π) := mul_right_cancel₀ Complex.I_ne_zero (by linear_combination hn)
  have h2 : 2 * c = n * (2 * π) := by exact_mod_cast h1
  have h3 : (0 : ℝ) < n := by nlinarith [Real.pi_pos]
  have h4 : (n : ℝ) < 1 := by nlinarith [Real.pi_pos]
  have h5 : 0 < n := by exact_mod_cast h3
  have h6 : n < 1 := by exact_mod_cast h4
  omega

theorem gwt_eq {c : ℝ} (h0 : 0 < c) (hπ : c < π) {k : ℕ} (hk : k < 2 * d) :
    (gwt d c k : ℂ) = -(((Real.sin c : ℝ) : ℂ) ^ 2 / (d : ℂ) ^ 2) * eta d c k / (1 - eta d c k) ^ 2 := by
  have hs := sin_half_pos d h0 hπ hk
  have hS : ((Real.sin ((c + k * π) / (2 * d)) : ℝ) : ℂ) ≠ 0 := by exact_mod_cast hs.ne'
  have hd : (d : ℂ) ≠ 0 := by exact_mod_cast NeZero.ne d
  unfold eta
  rw [one_sub_exp_sq]
  have hh : psiC d c k / 2 = (c + k * π) / (2 * d) := by unfold psiC; field_simp
  rw [hh]
  unfold gwt
  push_cast
  have hne : Complex.exp (psiC d c k * I) ≠ 0 := Complex.exp_ne_zero _
  field_simp

theorem eta_pow_d (c : ℝ) (k : ℕ) : eta d c k ^ d = Complex.exp (c * I) * (-1) ^ k := by
  unfold eta
  rw [← Complex.exp_nat_mul]
  have hd : (d : ℂ) ≠ 0 := by exact_mod_cast NeZero.ne d
  have : (d : ℂ) * ((psiC d c k : ℂ) * I) = c * I + k * (π * I) := by unfold psiC; push_cast; field_simp
  rw [this, Complex.exp_add, Complex.exp_nat_mul, Complex.exp_pi_mul_I]

/-- **The Riesz–Szegő identity for the monomials**: `Σ_k (−1)^k g_k e^{imψ_k} = cos c + i (m/d) sin c` for `|m| ≤ d`. -/
theorem riesz_szego_mono {c : ℝ} (h0 : 0 < c) (hπ : c < π) (m : ℤ) (hm1 : -(d : ℤ) ≤ m) (hm2 : m ≤ d) :
    ∑ k ∈ range (2 * d), (-1 : ℂ) ^ k * (gwt d c k : ℂ) * Complex.exp (m * (psiC d c k * I)) =
      (Real.cos c : ℂ) + ((m : ℂ) / d) * (Real.sin c : ℂ) * I := by
  obtain ⟨j, hj⟩ : ∃ j : ℕ, (j : ℤ) = d + 1 + m := ⟨(d + 1 + m).toNat, by omega⟩
  have hj1 : 1 ≤ j := by omega
  have hj2 : j ≤ 2 * d + 1 := by omega
  have hlam := lam_ne_one h0 hπ
  have hd : (d : ℂ) ≠ 0 := by exact_mod_cast NeZero.ne d
  have hs0 : (Real.sin c : ℂ) ≠ 0 := by exact_mod_cast (Real.sin_pos_of_pos_of_lt_pi h0 hπ).ne'
  set u : ℂ := Complex.exp (c * I) with hu
  have hu0 : u ≠ 0 := Complex.exp_ne_zero _
  have hterm : ∀ k ∈ range (2 * d), (-1 : ℂ) ^ k * (gwt d c k : ℂ) * Complex.exp (m * (psiC d c k * I)) =
      -(((Real.sin c : ℂ) ^ 2 / (d : ℂ) ^ 2) * u⁻¹) * (eta d c k ^ j / (1 - eta d c k) ^ 2) := fun k hk => by
    have hk' := mem_range.1 hk
    have hη0 : eta d c k ≠ 0 := Complex.exp_ne_zero _
    have e1 : Complex.exp (m * (psiC d c k * I)) = eta d c k ^ m := by unfold eta; rw [Complex.exp_int_mul]
    have e2 : (-1 : ℂ) ^ k = u⁻¹ * eta d c k ^ d := by
      rw [eta_pow_d, ← hu]; field_simp
    have e3 : eta d c k ^ j = eta d c k ^ d * eta d c k * eta d c k ^ m := by
      have : eta d c k ^ (j : ℤ) = eta d c k ^ ((d : ℤ) + 1 + m) := by rw [hj]
      rw [zpow_natCast] at this
      rw [this, zpow_add₀ hη0, zpow_add₀ hη0, zpow_natCast, zpow_one]
    rw [e1, e2, gwt_eq d h0 hπ hk', e3]
    field_simp
  rw [sum_congr rfl hterm, ← mul_sum, sum_T_gen d c hlam hj1 hj2]
  have hlam2 : lam c = u ^ 2 := by
    unfold lam; rw [hu, ← Complex.exp_nat_mul]; congr 1; push_cast; ring
  have hden : (1 - lam c) ^ 2 = -4 * (Real.sin c : ℂ) ^ 2 * lam c := by
    unfold lam
    rw [one_sub_exp_sq]
    have : (2 * c) / 2 = c := by ring
    rw [this]; ring
  have hcos : (Real.cos c : ℂ) = (u + u⁻¹) / 2 := by
    rw [Complex.ofReal_cos, Complex.cos, hu, ← Complex.exp_neg, show -(c : ℂ) * I = -(c * I) by ring]
  have hsin : (Real.sin c : ℂ) * I = (u - u⁻¹) / 2 := by
    rw [Complex.ofReal_sin, Complex.sin, hu, ← Complex.exp_neg, show -(c : ℂ) * I = -(c * I) by ring]
    have : Complex.I * Complex.I = -1 := Complex.I_mul_I
    field_simp
    simp only [Complex.I_sq]
    ring
  have hjc : (j : ℂ) = d + 1 + m := by exact_mod_cast hj
  rw [hjc, hden, hcos, mul_assoc ((m : ℂ) / d), hsin, hlam2]
  simp only [Nat.cast_mul, Nat.cast_ofNat]
  have hu2 : u ^ 2 ≠ 0 := pow_ne_zero 2 hu0
  field_simp
  ring

theorem sum_gwt {c : ℝ} (h0 : 0 < c) (hπ : c < π) : ∑ k ∈ range (2 * d), gwt d c k = 1 := by
  have h := riesz_szego_mono d h0 hπ d (by omega) le_rfl
  have hu0 : Complex.exp (c * I) ≠ 0 := Complex.exp_ne_zero _
  have hk : ∀ k ∈ range (2 * d), (-1 : ℂ) ^ k * (gwt d c k : ℂ) * Complex.exp (((d : ℤ) : ℂ) * (psiC d c k * I)) =
      Complex.exp (c * I) * (gwt d c k : ℂ) := fun k _ => by
    have e1 : Complex.exp (((d : ℤ) : ℂ) * (psiC d c k * I)) = eta d c k ^ d := by
      unfold eta; rw [Complex.exp_int_mul, zpow_natCast]
    rw [e1, eta_pow_d]
    have : ((-1 : ℂ) ^ k) * (-1) ^ k = 1 := by rw [← mul_pow]; norm_num
    linear_combination (Complex.exp (c * I) * (gwt d c k : ℂ)) * this
  rw [sum_congr rfl hk, ← mul_sum] at h
  have hcos : Complex.exp (c * I) = (Real.cos c : ℂ) + (Real.sin c : ℂ) * I := by
    rw [Complex.exp_mul_I, Complex.ofReal_cos, Complex.ofReal_sin]
  have h2 : Complex.exp (c * I) * (∑ k ∈ range (2 * d), (gwt d c k : ℂ)) = Complex.exp (c * I) * 1 := by
    rw [h, hcos]
    have hd : (d : ℂ) ≠ 0 := by exact_mod_cast NeZero.ne d
    push_cast
    field_simp
  have h3 := mul_left_cancel₀ hu0 h2
  exact_mod_cast (by simpa using h3 : ((∑ k ∈ range (2 * d), gwt d c k : ℝ) : ℂ) = 1)

/-- **The Riesz–Szegő formula for trigonometric polynomials.** -/
theorem riesz_szego_formula {c : ℝ} (h0 : 0 < c) (hπ : c < π) (cf : ℤ → ℂ) (θ : ℝ) :
    ∑ k ∈ range (2 * d), (-1 : ℂ) ^ k * (gwt d c k : ℂ) * trig d cf (θ + psiC d c k) =
      (Real.cos c : ℂ) * trig d cf θ + ((Real.sin c : ℂ) / d) * dtrig d cf θ := by
  unfold trig dtrig
  simp_rw [mul_sum]
  rw [sum_comm, ← sum_add_distrib]
  refine sum_congr rfl fun m hm => ?_
  have hm' := Finset.mem_Icc.1 hm
  have := riesz_szego_mono d h0 hπ m hm'.1 hm'.2
  have hd : (d : ℂ) ≠ 0 := by exact_mod_cast NeZero.ne d
  calc ∑ k ∈ range (2 * d), (-1 : ℂ) ^ k * (gwt d c k : ℂ) * (cf m * Complex.exp (m * (((θ + psiC d c k : ℝ) : ℂ) * I)))
      = cf m * Complex.exp (m * (θ * I)) * ∑ k ∈ range (2 * d), (-1 : ℂ) ^ k * (gwt d c k : ℂ) * Complex.exp (m * (psiC d c k * I)) := by
        rw [mul_sum]
        refine sum_congr rfl fun k _ => ?_
        have : Complex.exp (m * (((θ + psiC d c k : ℝ) : ℂ) * I)) = Complex.exp (m * (θ * I)) * Complex.exp (m * (psiC d c k * I)) := by
          rw [← Complex.exp_add]; congr 1; push_cast; ring
        rw [this]; ring
    _ = _ := by rw [this]; ring

theorem szego_real {c : ℝ} (h0 : 0 < c) (hπ : c < π) (a : ℕ → ℝ) (θ : ℝ) :
    ∑ k ∈ range (2 * d), (-1 : ℝ) ^ k * gwt d c k * tre d a (θ + psiC d c k) =
      Real.cos c * tre d a θ + (Real.sin c / d) * (dtrig d (coefOf a) θ).re := by
  have h := congrArg Complex.re (riesz_szego_formula d h0 hπ (coefOf a) θ)
  have hl : (∑ k ∈ range (2 * d), (-1 : ℂ) ^ k * (gwt d c k : ℂ) * trig d (coefOf a) (θ + psiC d c k)).re =
      ∑ k ∈ range (2 * d), (-1 : ℝ) ^ k * gwt d c k * tre d a (θ + psiC d c k) := by
    rw [Complex.re_sum]
    refine sum_congr rfl fun k _ => ?_
    have : (-1 : ℂ) ^ k * (gwt d c k : ℂ) = (((-1 : ℝ) ^ k * gwt d c k : ℝ) : ℂ) := by push_cast; ring
    rw [this, Complex.re_ofReal_mul, trig_re]
  have hr : ((Real.cos c : ℂ) * trig d (coefOf a) θ + ((Real.sin c : ℂ) / d) * dtrig d (coefOf a) θ).re =
      Real.cos c * tre d a θ + (Real.sin c / d) * (dtrig d (coefOf a) θ).re := by
    rw [Complex.add_re, Complex.re_ofReal_mul, trig_re,
      show ((Real.sin c : ℂ) / d) = ((Real.sin c / d : ℝ) : ℂ) by push_cast; ring, Complex.re_ofReal_mul]
  rw [hl, hr] at h
  exact h

/-- **The van der Corput–Schaake inequality**: `t² + (t′/d)² ≤ S²` if `|t| ≤ S`. -/
theorem szego_ineq (a : ℕ → ℝ) {S : ℝ} (hS : ∀ θ : ℝ, |tre d a θ| ≤ S) (θ : ℝ) :
    tre d a θ ^ 2 + ((dtrig d (coefOf a) θ).re / d) ^ 2 ≤ S ^ 2 := by
  have hd : (0 : ℝ) < d := by exact_mod_cast Nat.pos_of_ne_zero (NeZero.ne d)
  set A := tre d a θ with hA
  set B := (dtrig d (coefOf a) θ).re / d with hB
  have hS0 : 0 ≤ S := (abs_nonneg _).trans (hS 0)
  have key : ∀ c : ℝ, 0 < c → c < π → |Real.cos c * A + Real.sin c * B| ≤ S := fun c h0 hπ => by
    have h := szego_real d h0 hπ a θ
    have e : Real.cos c * A + Real.sin c * B = ∑ k ∈ range (2 * d), (-1 : ℝ) ^ k * gwt d c k * tre d a (θ + psiC d c k) := by
      rw [h, hA, hB]; field_simp
    rw [e]
    refine (Finset.abs_sum_le_sum_abs _ _).trans ?_
    calc ∑ k ∈ range (2 * d), |(-1 : ℝ) ^ k * gwt d c k * tre d a (θ + psiC d c k)| ≤ ∑ k ∈ range (2 * d), gwt d c k * S := by
          refine sum_le_sum fun k _ => ?_
          rw [abs_mul, abs_mul, abs_pow, abs_neg, abs_one, one_pow, one_mul, abs_of_nonneg (gwt_nonneg d c k)]
          exact mul_le_mul_of_nonneg_left (hS _) (gwt_nonneg d c k)
      _ = S := by rw [← sum_mul, sum_gwt d h0 hπ, one_mul]
  by_cases hB0 : B = 0
  · rw [hB0]; simpa using sq_le_sq' (abs_le.1 (hS θ)).1 (abs_le.1 (hS θ)).2
  have hr : 0 < Real.sqrt (A ^ 2 + B ^ 2) := Real.sqrt_pos.2 (by positivity)
  set r := Real.sqrt (A ^ 2 + B ^ 2) with hr_def
  have hr2 : r ^ 2 = A ^ 2 + B ^ 2 := Real.sq_sqrt (by positivity)
  have hAr : A ^ 2 / r ^ 2 < 1 := by
    rw [div_lt_one (by positivity), hr2]; have := sq_pos_of_ne_zero hB0; linarith
  have hlt : |A / r| < 1 := by
    rw [abs_lt]
    have : (A / r) ^ 2 < 1 := by rw [div_pow]; exact hAr
    constructor <;> nlinarith [sq_nonneg (A / r)]
  have hs1 : Real.sqrt (1 - (A / r) ^ 2) = |B| / r := by
    rw [show 1 - (A / r) ^ 2 = (|B| / r) ^ 2 by rw [div_pow, div_pow, sq_abs]; field_simp; nlinarith [hr2]]
    exact Real.sqrt_sq (by positivity)
  have hfin : r ≤ S := by
    rcases lt_or_gt_of_ne hB0 with hBn | hBp
    · set c := Real.arccos (-(A / r)) with hc
      have hc0 : 0 < c := by rw [hc, Real.arccos_pos]; linarith [(abs_lt.1 hlt).1, (abs_lt.1 hlt).2]
      have hcπ : c < π := by rw [hc, Real.arccos_lt_pi]; linarith [(abs_lt.1 hlt).1, (abs_lt.1 hlt).2]
      have hcos : Real.cos c = -(A / r) := Real.cos_arccos (by linarith [(abs_lt.1 hlt).1, (abs_lt.1 hlt).2]) (by linarith [(abs_lt.1 hlt).1, (abs_lt.1 hlt).2])
      have hsin : Real.sin c = -B / r := by
        rw [hc, Real.sin_arccos, neg_sq, hs1, abs_of_neg hBn]
      have := key c hc0 hcπ
      rw [hcos, hsin] at this
      have e : -(A / r) * A + -B / r * B = -r := by field_simp; nlinarith [hr2]
      rw [e, abs_neg, abs_of_pos hr] at this
      exact this
    · set c := Real.arccos (A / r) with hc
      have hc0 : 0 < c := by rw [hc, Real.arccos_pos]; linarith [(abs_lt.1 hlt).1, (abs_lt.1 hlt).2]
      have hcπ : c < π := by rw [hc, Real.arccos_lt_pi]; linarith [(abs_lt.1 hlt).1, (abs_lt.1 hlt).2]
      have hcos : Real.cos c = A / r := Real.cos_arccos (by linarith [(abs_lt.1 hlt).1, (abs_lt.1 hlt).2]) (by linarith [(abs_lt.1 hlt).1, (abs_lt.1 hlt).2])
      have hsin : Real.sin c = B / r := by
        rw [hc, Real.sin_arccos, hs1, abs_of_pos hBp]
      have := key c hc0 hcπ
      rw [hcos, hsin] at this
      have e : A / r * A + B / r * B = r := by field_simp; nlinarith [hr2]
      rw [e, abs_of_pos hr] at this
      exact this
  nlinarith [hr2]

/-- **`arccos(t/(S(1+ε)))` is `d`-Lipschitz**, from the van der Corput–Schaake inequality. -/
theorem arccos_lip (a : ℕ → ℝ) {S ε : ℝ} (hS0 : 0 < S) (hε : 0 < ε) (hS : ∀ θ : ℝ, |tre d a θ| ≤ S) (θ₁ θ₂ : ℝ) :
    |Real.arccos (tre d a θ₂ / (S * (1 + ε))) - Real.arccos (tre d a θ₁ / (S * (1 + ε)))| ≤ d * |θ₂ - θ₁| := by
  have hd : (0 : ℝ) < d := by exact_mod_cast Nat.pos_of_ne_zero (NeZero.ne d)
  set Q : ℝ := S * (1 + ε) with hQ
  have hQ0 : 0 < Q := by positivity
  have hSQ : S < Q := by rw [hQ]; nlinarith
  have hf : ∀ θ : ℝ, HasDerivAt (fun θ => tre d a θ / Q) ((dtrig d (coefOf a) θ).re / Q) θ :=
    fun θ => (hasDerivAt_tre d a θ).div_const Q
  have hlt : ∀ θ : ℝ, |tre d a θ / Q| < 1 := fun θ => by
    rw [abs_div, abs_of_pos hQ0, div_lt_one hQ0]
    exact (hS θ).trans_lt hSQ
  have hbd : ∀ θ : ℝ, ‖-(1 / √(1 - (tre d a θ / Q) ^ 2)) * ((dtrig d (coefOf a) θ).re / Q)‖ ≤ d := fun θ => by
    have h1 : (tre d a θ / Q) ^ 2 < 1 := by have := hlt θ; rw [← sq_abs]; nlinarith [abs_nonneg (tre d a θ / Q)]
    have hpos : 0 < 1 - (tre d a θ / Q) ^ 2 := by linarith
    have hsq : 0 < √(1 - (tre d a θ / Q) ^ 2) := Real.sqrt_pos.2 hpos
    have hsz := szego_ineq d a hS θ
    set t := tre d a θ
    set t' := (dtrig d (coefOf a) θ).re
    have h2 : (t' / Q) ^ 2 ≤ (d : ℝ) ^ 2 * (1 - (t / Q) ^ 2) := by
      rw [div_pow, div_pow, show (1 : ℝ) - t ^ 2 / Q ^ 2 = (Q ^ 2 - t ^ 2) / Q ^ 2 by field_simp, ← mul_div_assoc,
        div_le_div_iff_of_pos_right (by positivity)]
      have h3 : (t' / d) ^ 2 ≤ S ^ 2 - t ^ 2 := by linarith
      have h4 : t' ^ 2 ≤ (d : ℝ) ^ 2 * (S ^ 2 - t ^ 2) := by
        have := mul_le_mul_of_nonneg_left h3 (sq_nonneg (d : ℝ))
        rw [div_pow, mul_div_cancel₀ _ (by positivity)] at this
        exact this
      have hSQ2 : S ^ 2 ≤ Q ^ 2 := by nlinarith
      nlinarith [mul_le_mul_of_nonneg_left (sub_le_sub_right hSQ2 (t ^ 2)) (sq_nonneg (d : ℝ))]
    have h5 : |t' / Q| ≤ d * √(1 - (t / Q) ^ 2) := by
      have := Real.abs_le_sqrt h2
      rwa [Real.sqrt_mul (sq_nonneg _), Real.sqrt_sq hd.le] at this
    rw [norm_mul, norm_neg, norm_div, norm_one, Real.norm_of_nonneg hsq.le, Real.norm_eq_abs, one_div, inv_mul_eq_div,
      div_le_iff₀ hsq]
    exact h5.trans_eq (by ring)
  have hder : ∀ θ ∈ (Set.univ : Set ℝ), HasDerivWithinAt (fun θ => Real.arccos (tre d a θ / Q))
      (-(1 / √(1 - (tre d a θ / Q) ^ 2)) * ((dtrig d (coefOf a) θ).re / Q)) Set.univ θ := fun θ _ => by
    have h1 : tre d a θ / Q ≠ -1 := fun h => by have := hlt θ; rw [h] at this; norm_num at this
    have h2 : tre d a θ / Q ≠ 1 := fun h => by have := hlt θ; rw [h] at this; norm_num at this
    exact ((Real.hasDerivAt_arccos h1 h2).comp θ (hf θ)).hasDerivWithinAt
  have := Convex.norm_image_sub_le_of_norm_hasDerivWithin_le hder (fun θ _ => hbd θ) convex_univ
    (Set.mem_univ θ₁) (Set.mem_univ θ₂)
  simpa [Real.norm_eq_abs] using this

/-- **The core of Ehlich–Zeller**: if `t(θ*) = S = sup |t|` and `d |θ* − ν| ≤ π/2`, then `t(ν) ≥ S cos(d |θ* − ν|)`. -/
theorem ez_core (a : ℕ → ℝ) {S : ℝ} (hS0 : 0 < S) (hS : ∀ θ : ℝ, |tre d a θ| ≤ S) {θs ν : ℝ} (hθs : tre d a θs = S)
    (hδ : d * |θs - ν| ≤ π / 2) : S * Real.cos (d * |θs - ν|) ≤ tre d a ν := by
  have hd : (0 : ℝ) < d := by exact_mod_cast Nat.pos_of_ne_zero (NeZero.ne d)
  set a₀ : ℝ := d * |θs - ν| with ha₀
  have ha0 : 0 ≤ a₀ := by positivity
  have hmain : ∀ ε : ℝ, 0 < ε → S * Real.cos a₀ - S * √((1 + ε) ^ 2 - 1) ≤ tre d a ν := fun ε hε => by
    set Q : ℝ := S * (1 + ε) with hQ
    have hQ0 : 0 < Q := by positivity
    set β : ℝ := Real.arccos (1 / (1 + ε)) with hβ
    have h1ε : 0 < 1 + ε := by linarith
    have hβ1 : 1 / (1 + ε) ≤ 1 := by rw [div_le_one h1ε]; linarith
    have hβ0 : 0 < 1 / (1 + ε) := by positivity
    have hcosβ : Real.cos β = 1 / (1 + ε) := Real.cos_arccos (by linarith) hβ1
    have hβle : β ≤ π / 2 := by rw [hβ]; exact Real.arccos_le_pi_div_two.2 hβ0.le
    have hβ0' : 0 ≤ β := Real.arccos_nonneg _
    have hsinβ : Real.sin β = √(1 - (1 / (1 + ε)) ^ 2) := by rw [hβ, Real.sin_arccos]
    have hqs : tre d a θs / Q = 1 / (1 + ε) := by rw [hθs, hQ]; field_simp
    have hlip := arccos_lip d a hS0 hε hS θs ν
    rw [hqs, ← hβ] at hlip
    set φν := Real.arccos (tre d a ν / Q) with hφ
    have hφ0 : 0 ≤ φν := Real.arccos_nonneg _
    have hφle : φν ≤ β + a₀ := by
      have := (abs_le.1 hlip).2
      rw [abs_sub_comm ν θs] at this
      rw [ha₀]; linarith
    have hlt : |tre d a ν / Q| ≤ 1 := by
      rw [abs_div, abs_of_pos hQ0, div_le_one hQ0]; exact (hS ν).trans (by rw [hQ]; nlinarith)
    have hcosφ : Real.cos φν = tre d a ν / Q := Real.cos_arccos (abs_le.1 hlt).1 (abs_le.1 hlt).2
    have hcmp : Real.cos (β + a₀) ≤ Real.cos φν :=
      Real.cos_le_cos_of_nonneg_of_le_pi hφ0 (by linarith [Real.pi_pos]) hφle
    rw [hcosφ] at hcmp
    have hcosadd : Real.cos (β + a₀) = Real.cos β * Real.cos a₀ - Real.sin β * Real.sin a₀ := Real.cos_add _ _
    have hsin_le : Real.sin β * Real.sin a₀ ≤ Real.sin β := by
      have := Real.sin_nonneg_of_nonneg_of_le_pi hβ0' (by linarith [Real.pi_pos])
      exact mul_le_of_le_one_right this (Real.sin_le_one _)
    have hsb0 : 0 ≤ Real.sin β := Real.sin_nonneg_of_nonneg_of_le_pi hβ0' (by linarith [Real.pi_pos])
    have hs2 : ((1 + ε) * Real.sin β) ^ 2 = (1 + ε) ^ 2 - 1 := by
      have := Real.sin_sq_add_cos_sq β
      rw [hcosβ] at this
      have h1ε' : (1 + ε) ≠ 0 := h1ε.ne'
      field_simp at this
      nlinarith [this]
    have h2 : (1 + ε) * Real.sin β = √((1 + ε) ^ 2 - 1) := by
      rw [← hs2]; exact (Real.sqrt_sq (mul_nonneg h1ε.le hsb0)).symm
    have h3 : Real.cos a₀ - (1 + ε) * Real.sin β ≤ (1 + ε) * (tre d a ν / Q) := by
      have : (1 + ε) * Real.cos (β + a₀) ≤ (1 + ε) * (tre d a ν / Q) := mul_le_mul_of_nonneg_left hcmp h1ε.le
      rw [hcosadd, hcosβ] at this
      have e1 : (1 + ε) * (1 / (1 + ε) * Real.cos a₀ - Real.sin β * Real.sin a₀) =
          Real.cos a₀ - (1 + ε) * (Real.sin β * Real.sin a₀) := by field_simp
      rw [e1] at this
      linarith [mul_le_mul_of_nonneg_left hsin_le h1ε.le]
    have h4 : S * (Real.cos a₀ - √((1 + ε) ^ 2 - 1)) ≤ tre d a ν := by
      rw [← h2]
      have : (1 + ε) * (tre d a ν / Q) = tre d a ν / S := by rw [hQ]; field_simp
      rw [this] at h3
      have := mul_le_mul_of_nonneg_left h3 hS0.le
      rwa [mul_div_cancel₀ _ hS0.ne'] at this
    linarith
  refine le_of_forall_pos_le_add fun δ' hδ' => ?_
  set ε : ℝ := min 1 (δ' ^ 2 / (3 * S ^ 2)) with hε
  have hε0 : 0 < ε := lt_min one_pos (by positivity)
  have hε1 : ε ≤ 1 := min_le_left _ _
  have hε2 : ε ≤ δ' ^ 2 / (3 * S ^ 2) := min_le_right _ _
  have hsq : S * √((1 + ε) ^ 2 - 1) ≤ δ' := by
    have h5 : (1 + ε) ^ 2 - 1 ≤ (δ' / S) ^ 2 := by
      rw [div_pow]
      have : 3 * ε ≤ δ' ^ 2 / S ^ 2 := by
        rw [le_div_iff₀ (by positivity)]; rw [le_div_iff₀ (by positivity)] at hε2; nlinarith
      nlinarith
    have h6 := Real.sqrt_le_sqrt h5
    rw [Real.sqrt_sq (by positivity)] at h6
    calc S * √((1 + ε) ^ 2 - 1) ≤ S * (δ' / S) := mul_le_mul_of_nonneg_left h6 hS0.le
      _ = δ' := by field_simp
  linarith [hmain ε hε0]

end Weights

section EZsharp

open DSS.NKNodes

theorem continuous_cpoly (d : ℕ) (cf : ℕ → ℝ) : Continuous (cpoly d cf) := by
  unfold cpoly
  exact continuous_finsetSum _ fun k _ => continuous_const.mul (Polynomial.continuous _)

theorem tre_neg (d : ℕ) (a : ℕ → ℝ) (θ : ℝ) : tre d (fun k => -a k) θ = -tre d a θ := by
  unfold tre; simp [neg_mul, sum_neg_distrib]

/-- **Ehlich–Zeller (1964)** with the sharp factor `cos(πd/(2N))`, for `d < N`: a real polynomial of degree `≤ d` bounded
by `M` at the zeros of `T_N` is at most `M / cos(πd/(2N))` on `[−1, 1]`. -/
theorem ehlichZeller_sharp {N : ℕ} (hN : 0 < N) {d : ℕ} (hd : d < N) : EhlichZeller N d := by
  intro cf M hM x hx
  have hNr : (0 : ℝ) < N := by exact_mod_cast hN
  have hM0 : 0 ≤ M := (abs_nonneg _).trans (hM 0 hN)
  have hdN : (d : ℝ) < N := by exact_mod_cast hd
  have hang : π * d / (2 * N) < π / 2 := by
    rw [div_lt_div_iff₀ (by positivity) (by norm_num)]
    nlinarith [Real.pi_pos]
  have hang0 : 0 ≤ π * d / (2 * N) := by positivity
  have hcpos : 0 < ezFactor N d := Real.cos_pos_of_mem_Ioo ⟨by linarith [Real.pi_pos], hang⟩
  rcases Nat.eq_zero_or_pos d with rfl | hdpos
  · have hT : ∀ y : ℝ, cpoly 0 cf y = cf 0 := fun y => by simp [cpoly]
    have h1 : |cf 0| ≤ M := by have := hM 0 hN; rwa [hT] at this
    have hc1 : ezFactor N 0 = 1 := by simp [ezFactor]
    rw [hT x, hc1, mul_one]; exact h1
  have : NeZero d := ⟨hdpos.ne'⟩
  have hbdd : ∀ θ : ℝ, |tre d cf θ| ≤ ∑ k ∈ range (d + 1), |cf k| := fun θ => by
    unfold tre
    refine (Finset.abs_sum_le_sum_abs _ _).trans (sum_le_sum fun k _ => ?_)
    rw [abs_mul]
    exact mul_le_of_le_one_right (abs_nonneg _) (Real.abs_cos_le_one _)
  have hbdd' : BddAbove (Set.range fun θ : ℝ => |tre d cf θ|) := ⟨_, by rintro _ ⟨θ, rfl⟩; exact hbdd θ⟩
  set S : ℝ := ⨆ θ : ℝ, |tre d cf θ| with hS
  have hle : ∀ θ : ℝ, |tre d cf θ| ≤ S := fun θ => le_ciSup hbdd' θ
  have hS0 : 0 ≤ S := (abs_nonneg _).trans (hle 0)
  have hx' : x ∈ Set.Icc (-1 : ℝ) 1 := abs_le.1 hx
  have hpx : |cpoly d cf x| ≤ S := by
    have := hle (Real.arccos x)
    rwa [tre_eq_cpoly, Real.cos_arccos hx'.1 hx'.2] at this
  suffices hSM : S * ezFactor N d ≤ M from
    (mul_le_mul_of_nonneg_right hpx hcpos.le).trans hSM
  rcases hS0.eq_or_lt with hS00 | hSpos
  · rw [← hS00, zero_mul]; exact hM0
  -- a point where `|t|` attains `S`
  obtain ⟨xs, hxs, hmax⟩ := (isCompact_Icc (a := (-1 : ℝ)) (b := 1)).exists_isMaxOn (Set.nonempty_Icc.2 (by norm_num))
    ((continuous_cpoly d cf).abs.continuousOn)
  have hSeq : |cpoly d cf xs| = S := by
    refine le_antisymm ?_ ?_
    · have := hle (Real.arccos xs)
      rwa [tre_eq_cpoly, Real.cos_arccos hxs.1 hxs.2] at this
    · refine ciSup_le fun θ => ?_
      rw [tre_eq_cpoly]
      exact hmax (show Real.cos θ ∈ Set.Icc (-1 : ℝ) 1 from ⟨Real.neg_one_le_cos θ, Real.cos_le_one θ⟩)
  set θs : ℝ := Real.arccos xs with hθs
  have hθs0 : 0 ≤ θs := Real.arccos_nonneg _
  have hθsπ : θs ≤ π := Real.arccos_le_pi _
  have htθ : tre d cf θs = cpoly d cf xs := by rw [tre_eq_cpoly, hθs, Real.cos_arccos hxs.1 hxs.2]
  obtain ⟨j, hj, hnear⟩ := exists_node hN hθs0 hθsπ
  set ν : ℝ := (2 * j + 1) / (2 * N) * π with hν
  have hnode : tre d cf ν = cpoly d cf (node N j) := by rw [tre_eq_cpoly]; rfl
  have hδ : d * |θs - ν| ≤ π / 2 := by
    have : (d : ℝ) * |θs - ν| ≤ d * (π / (2 * N)) := mul_le_mul_of_nonneg_left hnear (by positivity)
    calc (d : ℝ) * |θs - ν| ≤ d * (π / (2 * N)) := this
      _ = π * d / (2 * N) := by ring
      _ ≤ π / 2 := hang.le
  have hcos_ge : ezFactor N d ≤ Real.cos (d * |θs - ν|) := by
    unfold ezFactor
    refine Real.cos_le_cos_of_nonneg_of_le_pi (by positivity) (by linarith [Real.pi_pos]) ?_
    calc (d : ℝ) * |θs - ν| ≤ d * (π / (2 * N)) := mul_le_mul_of_nonneg_left hnear (by positivity)
      _ = π * d / (2 * N) := by ring
  have hMj : |tre d cf ν| ≤ M := by rw [hnode]; exact hM j hj
  have hfin : ∀ b : ℕ → ℝ, (∀ θ : ℝ, |tre d b θ| ≤ S) → tre d b θs = S → |tre d b ν| ≤ M → S * ezFactor N d ≤ M :=
    fun b hb hbs hbM => by
      have h1 := ez_core d b hSpos hb hbs hδ
      have h2 : S * ezFactor N d ≤ S * Real.cos (d * |θs - ν|) := mul_le_mul_of_nonneg_left hcos_ge hS0
      exact h2.trans (h1.trans ((le_abs_self _).trans hbM))
  rcases abs_choice (cpoly d cf xs) with hpos | hneg
  · have hp : cpoly d cf xs = S := by rw [← hpos]; exact hSeq
    exact hfin cf hle (by rw [htθ]; exact hp) hMj
  · have hp : cpoly d cf xs = -S := by linarith [hneg, hSeq]
    refine hfin (fun k => -cf k) (fun θ => by rw [tre_neg, abs_neg]; exact hle θ) (by rw [tre_neg, htθ, hp]; ring) ?_
    rw [tre_neg, abs_neg]; exact hMj

end EZsharp

end DSS.NKSzego
