import DSS.NKBern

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
  simp [pow_mul', eta_pow_N]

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
  field_simp
  linear_combination h

/-- **The key sum**: `Σ_k η_k^j/(1−η_k)² = (Nλ/(1−λ)²)((N−j+1) + λ(j−1))` for `1 ≤ j ≤ N + 1`. -/
theorem sum_T_gen (c : ℝ) (hc : lam c ≠ 1) {j : ℕ} (h1 : 1 ≤ j) (h2 : j ≤ 2 * d + 1) :
    ∑ k ∈ range (2 * d), eta d c k ^ j / (1 - eta d c k) ^ 2 =
      (((2 * d : ℕ) : ℂ) * lam c / (1 - lam c) ^ 2) * ((((2 * d : ℕ) : ℂ) - j + 1) + lam c * ((j : ℂ) - 1)) := by
  have hdpos : 0 < d := Nat.pos_of_ne_zero (NeZero.ne d)
  have e1 : ∀ k : ℕ, eta d c k ^ j / (1 - eta d c k) ^ 2 = (1 / (1 - lam c) ^ 2) *
      ∑ s ∈ range (2 * d), (((s : ℂ) + 1) + lam c * (((2 * d : ℕ) : ℂ) - 1 - s)) * eta d c k ^ (j + s) := fun k => by
    rw [← mul_one_div, mul_comm (eta d c k ^ j), eta_inv_sq d c hc, mul_assoc, mul_sum, mul_sum]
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

end DSS.NKSzego
