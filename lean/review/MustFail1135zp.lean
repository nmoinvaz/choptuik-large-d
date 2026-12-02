import DSS

/-!
#1135: 47 mutated statements under the proof scripts of the true ones in `DSS/DarbouxCoeff.lean` (Darboux's theorem in
general, FORMAL.md row 8). This file must NOT compile. From `lean/`:

    lake env lean review/MustFail1135zp.lean      -- exit 1, with 52 errors (a script can fail at several steps)

It shows that those proof scripts do not close a false goal. Each mutated statement is false at the point its
docstring names. Made by the scratch script `mkmustfail1135zp.py`, which copies each true theorem and changes only its
statement.
-/

open Complex Filter Topology Set
open scoped Nat

noncomputable section

namespace DSS.DarbouxCoeff

open DSS.Proposition4Euler (A choose_eq binom_hasSum summable_A)
open Finset.HasAntidiagonal (antidiagonal)


/-- c ≠ k in place of c ≠ −k: false at c = k = 2, where c − 1 + m = 1 + m ≠ 0. -/
theorem wrong_not_neg_nat {c : ℂ} (hc : ∀ m : ℕ, c - 1 + m ≠ 0) (k : ℕ) : c ≠ k := fun h =>
  hc (k + 1) (by rw [h]; push_cast; ring)

/-- n^c in place of n^{c−1}: false at c = 1/2, n = 2, A = 3/8 against 3/4 (check_darboux.py, part 5). -/
theorem wrong_A_eq_R {c : ℂ} (hc : ∀ m : ℕ, c - 1 + m ≠ 0) {n : ℕ} (hn : n ≠ 0) :
    A c n = DSS.Proposition4.R (c - 1) n * (n : ℂ) ^ c / Complex.Gamma c := by
  have hG : Complex.Gamma c ≠ 0 := Complex.Gamma_ne_zero (not_neg_nat hc)
  have hpow : (n : ℂ) ^ (c - 1) ≠ 0 := by
    rw [Ne, cpow_eq_zero_iff]; exact fun h => hn (by exact_mod_cast h.1)
  have hf : (n ! : ℂ) ≠ 0 := by exact_mod_cast n.factorial_ne_zero
  have hP := Complex.Gamma_add_nat_div_Gamma_eq (n := n) c (not_neg_nat hc)
  rw [A, DSS.Proposition4.R, show c - 1 + n + 1 = c + n by ring, ← hP]
  field_simp

/-- n^{Re c} in place of n^{Re c − 1}: false at c = 1/2, n = 2, 3/8 against 3/4 (check_darboux.py, part 5). -/
theorem wrong_norm_A_eq {c : ℂ} (hc : ∀ m : ℕ, c - 1 + m ≠ 0) {n : ℕ} (hn : n ≠ 0) :
    ‖A c n‖ = ‖DSS.Proposition4.R (c - 1) n‖ * (n : ℝ) ^ c.re / ‖Complex.Gamma c‖ := by
  rw [A_eq_R hc hn, norm_div, norm_mul, norm_natCast_cpow_of_pos (Nat.pos_of_ne_zero hn)]
  simp

/-- n^{Re c − 2} in place of n^{Re c − 1}: false at c = 1/2, where ‖A(c, n)‖n^{3/2} grows like n/√π (check_darboux.py,
part 5). -/
theorem wrong_A_upper {c : ℂ} (hc : ∀ m : ℕ, c - 1 + m ≠ 0) :
    ∃ K : ℝ, ∀ n : ℕ, 1 ≤ n → ‖A c n‖ ≤ K * (n : ℝ) ^ (c.re - 2) := by
  obtain ⟨B, hB⟩ := ((DSS.Proposition4.R_tendsto (c - 1) (by simpa using hc)).norm).bddAbove_range
  refine ⟨B / ‖Complex.Gamma c‖, fun n hn => ?_⟩
  rw [norm_A_eq hc (by omega), div_mul_eq_mul_div]
  have hG : 0 < ‖Complex.Gamma c‖ := norm_pos_iff.2 (Complex.Gamma_ne_zero (not_neg_nat hc))
  gcongr
  exact hB ⟨n, rfl⟩

/-- n^{Re c} in place of n^{Re c − 1}: false at c = 1/2, where ‖A(c, n)‖n^{−1/2} falls like 1/(n√π) (check_darboux.py,
part 5). -/
theorem wrong_A_lower {c : ℂ} (hc : ∀ m : ℕ, c - 1 + m ≠ 0) :
    ∃ k : ℝ, 0 < k ∧ ∀ᶠ n : ℕ in atTop, k * (n : ℝ) ^ c.re ≤ ‖A c n‖ := by
  have hG : 0 < ‖Complex.Gamma c‖ := norm_pos_iff.2 (Complex.Gamma_ne_zero (not_neg_nat hc))
  have h := ((DSS.Proposition4.R_tendsto (c - 1) (by simpa using hc)).norm).eventually_const_lt
    (show (1 / 2 : ℝ) < ‖(1 : ℂ)‖ by norm_num)
  refine ⟨1 / 2 / ‖Complex.Gamma c‖, by positivity, ?_⟩
  filter_upwards [h, eventually_ne_atTop 0] with n hn hn0
  rw [norm_A_eq hc hn0, div_mul_eq_mul_div]
  gcongr

/-- 2 in place of 1: false at n = 0. -/
theorem wrong_one_le_succ (n : ℕ) : (2 : ℝ) ≤ (n : ℝ) + 1 := by
  have := n.cast_nonneg (α := ℝ); linarith

namespace Dec

/-- 0 < C in place of 0 ≤ C: false at c = 0, C = 0, any R and σ. -/
theorem wrong_C_nonneg {R σ C : ℝ} {c : ℕ → ℂ} (h : ∀ n : ℕ, ‖c n‖ * R ^ n ≤ C * ((n : ℝ) + 1) ^ (-σ)) :
    0 < C := by
  have h0 : ‖c 0‖ ≤ C := by simpa using h 0
  exact (norm_nonneg _).trans h0
end Dec

namespace Dec

/-- σ ≤ σ′ in place of σ′ ≤ σ: false at R = 1, σ = 0, σ′ = 1, c = 1, where 1 ≤ C/(n + 1) fails for n ≥ C
(check_darboux.py, part 5). -/
theorem wrong_mono {R σ σ' : ℝ} {c : ℕ → ℂ} (h : Dec R σ c) (hσ : σ ≤ σ') : Dec R σ' c := by
  obtain ⟨C, hC⟩ := h
  refine ⟨C, fun n => (hC n).trans ?_⟩
  exact mul_le_mul_of_nonneg_left
    (Real.rpow_le_rpow_of_exponent_le (one_le_succ n) (by linarith)) (Dec.C_nonneg hC)
end Dec

namespace Dec

/-- the class σ + 1 in place of σ: false at R = 1, σ = 0, c = d = 1, where 2 ≤ C/(n + 1) fails for n ≥ C
(check_darboux.py, part 5). -/
theorem wrong_add {R σ : ℝ} {c d : ℕ → ℂ} (hR : 0 ≤ R) (hc : Dec R σ c) (hd : Dec R σ d) :
    Dec R (σ + 1) (fun n => c n + d n) := by
  obtain ⟨C, hC⟩ := hc
  obtain ⟨D, hD⟩ := hd
  refine ⟨C + D, fun n => ?_⟩
  have hp : 0 ≤ R ^ n := pow_nonneg hR n
  calc ‖c n + d n‖ * R ^ n ≤ (‖c n‖ + ‖d n‖) * R ^ n :=
        mul_le_mul_of_nonneg_right (norm_add_le _ _) hp
    _ = ‖c n‖ * R ^ n + ‖d n‖ * R ^ n := by ring
    _ ≤ C * ((n : ℝ) + 1) ^ (-σ) + D * ((n : ℝ) + 1) ^ (-σ) := add_le_add (hC n) (hD n)
    _ = (C + D) * ((n : ℝ) + 1) ^ (-σ) := by ring
end Dec

namespace Dec

/-- the class σ + 1 in place of σ: false at R = 1, σ = 0, c = 1, k = 1 (check_darboux.py, part 5). -/
theorem wrong_const_mul {R σ : ℝ} {c : ℕ → ℂ} (hc : Dec R σ c) (k : ℂ) : Dec R (σ + 1) (fun n => k * c n) := by
  obtain ⟨C, hC⟩ := hc
  refine ⟨‖k‖ * C, fun n => ?_⟩
  rw [norm_mul, mul_assoc, mul_assoc]
  exact mul_le_mul_of_nonneg_left (hC n) (norm_nonneg k)
end Dec

/-- 1 ≤ σ in place of 1 < σ: false at σ = 1, the harmonic series (check_darboux.py, part 5). -/
theorem wrong_summable_succ_rpow {σ : ℝ} (hσ : 1 ≤ σ) : Summable (fun k : ℕ => ((k : ℝ) + 1) ^ (-σ)) := by
  have h := (summable_nat_add_iff 1).2 (Real.summable_nat_rpow.2 (show -σ < -1 by linarith))
  simpa using h

/-- Z(σ) − 1 in place of Z(σ): false at σ = 2, n = 0, 1 against π²/6 − 1 ≈ 0.645 (check_darboux.py, part 5). -/
theorem wrong_sum_antidiag_le {σ : ℝ} (hσ : 1 < σ) (n : ℕ) :
    ∑ p ∈ antidiagonal n, ((p.1 : ℝ) + 1) ^ (-σ) ≤ Z σ - 1 := by
  rw [Finset.Nat.sum_antidiagonal_eq_sum_range_succ_mk]
  exact (summable_succ_rpow hσ).sum_le_tsum _ (fun i _ => by positivity)

/-- Z(σ) − 1 in place of Z(σ): false at σ = 2, n = 0, 1 against π²/6 − 1 ≈ 0.645 (check_darboux.py, part 5). -/
theorem wrong_sum_antidiag_le' {σ : ℝ} (hσ : 1 < σ) (n : ℕ) :
    ∑ p ∈ antidiagonal n, ((p.2 : ℝ) + 1) ^ (-σ) ≤ Z σ - 1 := by
  rw [← Finset.Nat.sum_antidiagonal_swap]
  exact sum_antidiag_le hσ n

/-- (x + y)^{−σ} in place of ((x + y)/2)^{−σ}: false at x = y = 1, σ = 2, 1 against 1/2. -/
theorem wrong_pair_bound {x y σ : ℝ} (hx : 0 < x) (hy : 0 < y) (hσ : 0 ≤ σ) :
    x ^ (-σ) * y ^ (-σ) ≤ (x + y) ^ (-σ) * (x ^ (-σ) + y ^ (-σ)) := by
  have hm : 0 < (x + y) / 2 := by positivity
  have hx' : 0 ≤ x ^ (-σ) := by positivity
  have hy' : 0 ≤ y ^ (-σ) := by positivity
  have hm' : 0 ≤ ((x + y) / 2) ^ (-σ) := by positivity
  rcases le_total x y with h | h
  · have : y ^ (-σ) ≤ ((x + y) / 2) ^ (-σ) := Real.rpow_le_rpow_of_nonpos hm (by linarith) (by linarith)
    nlinarith
  · have : x ^ (-σ) ≤ ((x + y) / 2) ^ (-σ) := Real.rpow_le_rpow_of_nonpos hm (by linarith) (by linarith)
    nlinarith

namespace Dec

open PowerSeries in
/-- 0 < σ in place of 1 < σ: false at R = 1, σ = 1/2, g = v with coefficients (n + 1)^{−1/2}, whose Cauchy product tends
to π, so (n + 1)^{1/2} times it grows (check_darboux.py, part 5). -/
theorem wrong_mul {R σ : ℝ} {g v : PowerSeries ℂ} (hR : 0 ≤ R) (hσ : 0 < σ)
    (hg : Dec R σ (fun n => coeff n g)) (hv : Dec R σ (fun n => coeff n v)) :
    Dec R σ (fun n => coeff n (g * v)) := by
  obtain ⟨C, hC⟩ := hg
  obtain ⟨D, hD⟩ := hv
  have hC0 := Dec.C_nonneg hC
  have hD0 := Dec.C_nonneg hD
  have hσ0 : (0 : ℝ) ≤ σ := by linarith
  refine ⟨C * D * (2⁻¹ : ℝ) ^ (-σ) * (2 * Z σ), fun n => ?_⟩
  have key : ∀ p ∈ antidiagonal n, ‖coeff p.1 g * coeff p.2 v‖ * R ^ n ≤
      C * D * (((n : ℝ) + 2) / 2) ^ (-σ) * (((p.1 : ℝ) + 1) ^ (-σ) + ((p.2 : ℝ) + 1) ^ (-σ)) := by
    intro p hp
    rw [Finset.HasAntidiagonal.mem_antidiagonal] at hp
    have hx : (0 : ℝ) < (p.1 : ℝ) + 1 := by positivity
    have hy : (0 : ℝ) < (p.2 : ℝ) + 1 := by positivity
    have hsum : (p.1 : ℝ) + 1 + ((p.2 : ℝ) + 1) = (n : ℝ) + 2 := by rw [← hp]; push_cast; ring
    have hpb := pair_bound hx hy hσ0
    rw [hsum] at hpb
    calc ‖coeff p.1 g * coeff p.2 v‖ * R ^ n
        = (‖coeff p.1 g‖ * R ^ p.1) * (‖coeff p.2 v‖ * R ^ p.2) := by
          rw [norm_mul, ← hp, pow_add]; ring
      _ ≤ (C * ((p.1 : ℝ) + 1) ^ (-σ)) * (D * ((p.2 : ℝ) + 1) ^ (-σ)) :=
          mul_le_mul (hC _) (hD _) (mul_nonneg (norm_nonneg _) (pow_nonneg hR _))
            (mul_nonneg hC0 (by positivity))
      _ = C * D * (((p.1 : ℝ) + 1) ^ (-σ) * ((p.2 : ℝ) + 1) ^ (-σ)) := by ring
      _ ≤ C * D * ((((n : ℝ) + 2) / 2) ^ (-σ) * (((p.1 : ℝ) + 1) ^ (-σ) + ((p.2 : ℝ) + 1) ^ (-σ))) :=
          mul_le_mul_of_nonneg_left hpb (mul_nonneg hC0 hD0)
      _ = _ := by ring
  have hmono : (((n : ℝ) + 2) / 2) ^ (-σ) ≤ (((n : ℝ) + 1) * 2⁻¹) ^ (-σ) :=
    Real.rpow_le_rpow_of_nonpos (by positivity) (by linarith) (by linarith)
  have hS := add_le_add (sum_antidiag_le hσ n) (sum_antidiag_le' hσ n)
  have hS0 : 0 ≤ ∑ p ∈ antidiagonal n, ((p.1 : ℝ) + 1) ^ (-σ)
      + ∑ p ∈ antidiagonal n, ((p.2 : ℝ) + 1) ^ (-σ) := by positivity
  show ‖coeff n (g * v)‖ * R ^ n ≤ _
  rw [coeff_mul]
  calc ‖∑ p ∈ antidiagonal n, coeff p.1 g * coeff p.2 v‖ * R ^ n
      ≤ (∑ p ∈ antidiagonal n, ‖coeff p.1 g * coeff p.2 v‖) * R ^ n :=
        mul_le_mul_of_nonneg_right (norm_sum_le _ _) (pow_nonneg hR _)
    _ = ∑ p ∈ antidiagonal n, ‖coeff p.1 g * coeff p.2 v‖ * R ^ n := Finset.sum_mul _ _ _
    _ ≤ ∑ p ∈ antidiagonal n,
          C * D * (((n : ℝ) + 2) / 2) ^ (-σ) * (((p.1 : ℝ) + 1) ^ (-σ) + ((p.2 : ℝ) + 1) ^ (-σ)) :=
        Finset.sum_le_sum key
    _ = C * D * (((n : ℝ) + 2) / 2) ^ (-σ) * (∑ p ∈ antidiagonal n, ((p.1 : ℝ) + 1) ^ (-σ)
          + ∑ p ∈ antidiagonal n, ((p.2 : ℝ) + 1) ^ (-σ)) := by
        rw [← Finset.sum_add_distrib, Finset.mul_sum]
    _ ≤ C * D * (((n : ℝ) + 1) * 2⁻¹) ^ (-σ) * (Z σ + Z σ) :=
        mul_le_mul (mul_le_mul_of_nonneg_left hmono (mul_nonneg hC0 hD0)) hS hS0
          (mul_nonneg (mul_nonneg hC0 hD0) (by positivity))
    _ = C * D * (2⁻¹ : ℝ) ^ (-σ) * (2 * Z σ) * ((n : ℝ) + 1) ^ (-σ) := by
        rw [Real.mul_rpow (by positivity) (by norm_num)]; ring
end Dec

namespace Dec

/-- 0 < σ in place of 1 < σ: false at R = b = 1, σ = 1/2, g_k = (k + 1)^{−1/2} (check_darboux.py, part 5). -/
theorem wrong_summable_norm {R σ : ℝ} {g : ℕ → ℂ} {b : ℂ} (hb : ‖b‖ = R) (hσ : 0 < σ) (h : Dec R σ g) :
    Summable (fun k => ‖g k * b ^ k‖) := by
  obtain ⟨C, hC⟩ := h
  refine Summable.of_nonneg_of_le (fun _ => norm_nonneg _) (fun k => ?_)
    ((summable_succ_rpow hσ).mul_left C)
  rw [norm_mul, norm_pow, hb]
  exact hC k
end Dec

/-- g_n bⁿ in place of g_{n+1} b^{n+1}: false at g = (1, 0, 0, …), b = 1, n = 0, 0 against 1. -/
theorem wrong_tail_succ {g : ℕ → ℂ} {b : ℂ} (hs : Summable (fun k => g k * b ^ k)) (n : ℕ) :
    tail g b n = g n * b ^ n + tail g b (n + 1) := by
  have h := ((summable_nat_add_iff (n + 1)).2 hs).tsum_eq_zero_add
  rw [tail, h, tail]
  simp only [zero_add]
  congr 1
  refine tsum_congr fun k => ?_
  rw [show k + 1 + (n + 1) = k + (n + 1 + 1) by omega]

/-- without g₀: false at g = (1, 0, 0, …), b = 1, 1 against 0. -/
theorem wrong_tsum_eq_tail {g : ℕ → ℂ} {b : ℂ} (hs : Summable (fun k => g k * b ^ k)) :
    ∑' k, g k * b ^ k = tail g b 0 := by
  rw [hs.tsum_eq_zero_add, tail]
  simp

open PowerSeries in
/-- + g(b) in place of − g(b): false at g = (1, 0, 0, …), b = 1, where the quotient is 0 and mk g + 1 = 2. -/
theorem wrong_quot_identity {g : ℕ → ℂ} {b : ℂ} (hb : b ≠ 0) (hs : Summable (fun k => g k * b ^ k)) :
    (1 - C b⁻¹ * X) * mk (quot g b) = mk g + C (∑' k, g k * b ^ k) := by
  have hsplit : (1 - C b⁻¹ * X) * mk (quot g b) = mk (quot g b) - C b⁻¹ * (X * mk (quot g b)) := by ring
  rw [hsplit]
  ext n
  cases n with
  | zero =>
    simp only [map_sub, coeff_mk, coeff_C_mul, coeff_zero_X_mul, coeff_zero_C, mul_zero, sub_zero]
    rw [tsum_eq_tail hs, quot]
    ring
  | succ n =>
    simp only [map_sub, coeff_mk, coeff_C_mul, coeff_succ_X_mul, coeff_C, Nat.succ_ne_zero, ite_false,
      sub_zero]
    rw [quot, quot, tail_succ hs n]
    have hb' : b⁻¹ ^ (n + 1) * b ^ (n + 1) = 1 := by rw [← mul_pow, inv_mul_cancel₀ hb, one_pow]
    linear_combination g (n + 1) * hb'

namespace Dec

/-- 0 < σ − s in place of 1 < σ − s: false at R = b = 1, σ = 3/2, s = 1, g_k = (k + 1)^{−3/2}, whose tails times n + 1
grow like 2√n (check_darboux.py, part 5). -/
theorem wrong_quot_dec {R σ s : ℝ} {g : ℕ → ℂ} {b : ℂ} (hb : ‖b‖ = R) (hR : 0 < R) (hs0 : 0 ≤ s)
    (hσs : 0 < σ - s) (h : Dec R σ g) : Dec R s (quot g b) := by
  have hσ : 1 < σ := by linarith
  have hsum := Dec.summable_norm hb hσ h
  obtain ⟨C, hC⟩ := h
  have hC0 := Dec.C_nonneg hC
  refine ⟨C * Z (σ - s), fun n => ?_⟩
  have hsn : Summable (fun k => ‖g (k + (n + 1)) * b ^ (k + (n + 1))‖) :=
    (summable_nat_add_iff (n + 1)).2 hsum
  have hpt : ∀ k : ℕ, ‖g (k + (n + 1)) * b ^ (k + (n + 1))‖ ≤
      C * ((n : ℝ) + 1) ^ (-s) * ((k : ℝ) + 1) ^ (-(σ - s)) := by
    intro k
    rw [norm_mul, norm_pow, hb]
    refine (hC _).trans ?_
    have hN : (0 : ℝ) < (k : ℝ) + ((n : ℝ) + 1) + 1 := by positivity
    have e : (((k + (n + 1) : ℕ) : ℝ) + 1) = (k : ℝ) + ((n : ℝ) + 1) + 1 := by push_cast; ring
    rw [e, show -σ = -s + -(σ - s) by ring, Real.rpow_add hN, mul_assoc]
    refine mul_le_mul_of_nonneg_left (mul_le_mul ?_ ?_ (by positivity) (by positivity)) hC0
    · exact Real.rpow_le_rpow_of_nonpos (by positivity) (by linarith [k.cast_nonneg (α := ℝ)])
        (by linarith)
    · exact Real.rpow_le_rpow_of_nonpos (by positivity) (by linarith [n.cast_nonneg (α := ℝ)])
        (by linarith)
  have hT : ‖tail g b n‖ ≤ C * ((n : ℝ) + 1) ^ (-s) * Z (σ - s) := by
    refine (norm_tsum_le_tsum_norm hsn).trans ?_
    rw [Z, ← tsum_mul_left]
    exact hsn.tsum_le_tsum hpt ((summable_succ_rpow hσs).mul_left _)
  have hbinv : ‖b⁻¹‖ ^ n * R ^ n = 1 := by
    rw [norm_inv, hb, ← mul_pow, inv_mul_cancel₀ hR.ne', one_pow]
  calc ‖quot g b n‖ * R ^ n = ‖tail g b n‖ * (‖b⁻¹‖ ^ n * R ^ n) := by
        rw [quot, norm_mul, norm_neg, norm_pow]; ring
    _ = ‖tail g b n‖ := by rw [hbinv, mul_one]
    _ ≤ C * ((n : ℝ) + 1) ^ (-s) * Z (σ - s) := hT
    _ = C * Z (σ - s) * ((n : ℝ) + 1) ^ (-s) := by ring
end Dec

/-- 0 in place of 1: false at every c. -/
theorem wrong_A_zero (c : ℂ) : A c 0 = 0 := by simp [A]

/-- A(c + 1, ·) in place of A(c − 1, ·): false at c = 1, n = 0, 0 against 2. -/
theorem wrong_A_pascal (c : ℂ) (n : ℕ) : A c (n + 1) - A c n = A (c + 1) (n + 1) := by
  rw [← choose_eq c (n + 1), ← choose_eq c n, ← choose_eq (c - 1) (n + 1)]
  push_cast
  rw [show c + ((n : ℂ) + 1) - 1 = (c + n - 1) + 1 by ring,
    show c - 1 + ((n : ℂ) + 1) - 1 = c + n - 1 by ring, Ring.choose_succ_succ]
  ring

open PowerSeries in
/-- c + 1 in place of c − 1: false at a = c = 1, coefficient 1: 0 against 2. -/
theorem wrong_Bin_pascal (a c : ℂ) : (1 - C a⁻¹ * X) * Bin a c = Bin a (c + 1) := by
  have hsplit : (1 - C a⁻¹ * X) * Bin a c = Bin a c - C a⁻¹ * (X * Bin a c) := by ring
  rw [hsplit]
  ext n
  cases n with
  | zero => simp [Bin, A_zero]
  | succ n =>
    simp only [Bin, map_sub, coeff_mk, coeff_C_mul, coeff_succ_X_mul]
    rw [← A_pascal c n]
    ring

namespace Dec

/-- the class 2 − Re c in place of 1 − Re c: false at a = R = 1, c = 1/2, where A(1/2, n)(n + 1)^{3/2} grows
(check_darboux.py, part 5). -/
theorem wrong_bin {a c : ℂ} {R : ℝ} (ha : ‖a‖ = R) (hR : 0 < R) (hc : ∀ m : ℕ, c - 1 + m ≠ 0)
    (hc1 : c.re ≤ 1) : Dec R (2 - c.re) (fun n => A c n * a⁻¹ ^ n) := by
  obtain ⟨K, hK⟩ := A_upper hc
  have hK0 : 0 ≤ K := by
    have := hK 1 le_rfl
    simp only [Nat.cast_one, Real.one_rpow, mul_one] at this
    exact (norm_nonneg _).trans this
  set e := c.re - 1
  have he : e ≤ 0 := by simp only [e]; linarith
  have hneg : -(1 - c.re) = e := by simp only [e]; ring
  refine ⟨max 1 (K * 2 ^ (-e)), fun n => ?_⟩
  rw [hneg, norm_mul, norm_pow, norm_inv, ha, mul_assoc, ← mul_pow, inv_mul_cancel₀ hR.ne', one_pow,
    mul_one]
  rcases Nat.eq_zero_or_pos n with h0 | hpos
  · subst h0
    simp [A_zero]
  · have hn : (1 : ℝ) ≤ n := by exact_mod_cast hpos
    have h2 : (n : ℝ) ^ e ≤ 2 ^ (-e) * ((n : ℝ) + 1) ^ e := by
      have h3 : (2 * (n : ℝ)) ^ e ≤ ((n : ℝ) + 1) ^ e :=
        Real.rpow_le_rpow_of_nonpos (by positivity) (by linarith) he
      rw [Real.mul_rpow (by norm_num) (by positivity)] at h3
      have h4 : (2 : ℝ) ^ (-e) * 2 ^ e = 1 := by
        rw [← Real.rpow_add (by norm_num), neg_add_cancel, Real.rpow_zero]
      calc (n : ℝ) ^ e = 2 ^ (-e) * (2 ^ e * (n : ℝ) ^ e) := by rw [← mul_assoc, h4, one_mul]
        _ ≤ 2 ^ (-e) * ((n : ℝ) + 1) ^ e := mul_le_mul_of_nonneg_left h3 (by positivity)
    calc ‖A c n‖ ≤ K * (n : ℝ) ^ e := hK n hpos
      _ ≤ K * (2 ^ (-e) * ((n : ℝ) + 1) ^ e) := mul_le_mul_of_nonneg_left h2 hK0
      _ = K * 2 ^ (-e) * ((n : ℝ) + 1) ^ e := by ring
      _ ≤ max 1 (K * 2 ^ (-e)) * ((n : ℝ) + 1) ^ e :=
        mul_le_mul_of_nonneg_right (le_max_right _ _) (by positivity)
end Dec

namespace Ser

/-- (1 − t/a)^c in place of (1 − t/a)^{−c}: false at a = c = 1, R = 1, t = 1/2, 2 against 1/2. -/
theorem wrong_bin {a c : ℂ} {R : ℝ} (ha : ‖a‖ = R) (hR : 0 < R) :
    Ser R (fun n => A c n * a⁻¹ ^ n) (fun t => (1 - t / a) ^ c) := by
  intro t ht
  have hu : ‖t / a‖ < 1 := by rw [norm_div, ha, div_lt_one hR]; exact ht
  have hterm : ∀ n : ℕ, A c n * (t / a) ^ n = A c n * a⁻¹ ^ n * t ^ n := fun n => by
    rw [div_eq_mul_inv, mul_pow]; ring
  refine ⟨?_, ?_⟩
  · refine (summable_A c (norm_nonneg (t / a)) hu).congr fun n => ?_
    rw [← hterm, norm_mul, norm_pow]
  · simpa only [hterm] using binom_hasSum c hu
end Ser

namespace Ser

open PowerSeries in
/-- F + G in place of FG: false at R = 1, u = v = 1, F = G = 1, t = 0, 1 against 2. -/
theorem wrong_mul {R : ℝ} {u v : PowerSeries ℂ} {F G : ℂ → ℂ} (hu : Ser R (fun n => coeff n u) F)
    (hv : Ser R (fun n => coeff n v) G) : Ser R (fun n => coeff n (u * v)) (fun t => F t + G t) := by
  intro t ht
  obtain ⟨hu1, hu2⟩ := hu t ht
  obtain ⟨hv1, hv2⟩ := hv t ht
  have hterm : ∀ n : ℕ, coeff n (u * v) * t ^ n =
      ∑ p ∈ antidiagonal n, (coeff p.1 u * t ^ p.1) * (coeff p.2 v * t ^ p.2) := fun n => by
    rw [coeff_mul, Finset.sum_mul]
    refine Finset.sum_congr rfl fun p hp => ?_
    rw [Finset.HasAntidiagonal.mem_antidiagonal] at hp
    rw [← hp, pow_add]; ring
  have hs := summable_norm_sum_mul_antidiagonal_of_summable_norm hu1 hv1
  refine ⟨hs.congr fun n => by rw [hterm], ?_⟩
  have h := tsum_mul_tsum_eq_tsum_sum_antidiagonal_of_summable_norm hu1 hv1
  rw [hu2.tsum_eq, hv2.tsum_eq] at h
  simp_rw [hterm]
  rw [h]
  exact hs.of_norm.hasSum
end Ser

namespace Ser

/-- c_{n+1} in place of c_n: false at F = 1, c = (1, 0, 0, …), R = 1, n = 0, 1 against 0. -/
theorem wrong_coeff_eq {R : ℝ} {c : ℕ → ℂ} {F : ℂ → ℂ} {p : FormalMultilinearSeries ℂ ℂ ℂ} (hR : 0 < R)
    (hF : Ser R c F) (hp : HasFPowerSeriesAt F p 0) (n : ℕ) : p.coeff n = c (n + 1) := by
  set q : NNReal := ⟨R / 2, by positivity⟩
  have hq : (q : ℝ) < R := by show R / 2 < R; linarith
  have hball : HasFPowerSeriesOnBall F (FormalMultilinearSeries.ofScalars ℂ c) 0 q := by
    refine ⟨?_, ENNReal.coe_pos.2 (by rw [← NNReal.coe_pos]; show (0 : ℝ) < R / 2; positivity), ?_⟩
    · refine FormalMultilinearSeries.le_radius_of_summable_norm _ ?_
      refine ((hF (q : ℂ) (by simpa using hq)).1).congr fun n => ?_
      rw [FormalMultilinearSeries.ofScalars_norm, norm_mul, norm_pow]
      simp
    · intro y hy
      have hy' : ‖y‖ < (q : ℝ) := by
        rw [mem_eball_zero_iff, enorm_lt_coe, ← NNReal.coe_lt_coe, coe_nnnorm] at hy; exact hy
      simpa [FormalMultilinearSeries.ofScalars_apply_eq, mul_comm] using (hF y (hy'.trans hq)).2
  rw [hp.eq_formalMultilinearSeries hball.hasFPowerSeriesAt, FormalMultilinearSeries.coeff_ofScalars]
end Ser

/-- R ≤ R′ in place of R < R′: false at R = R′ = 1, E = 1/(1 − t), whose coefficients are 1, not in the class σ = 1
(check_darboux.py, part 5). -/
theorem wrong_holo_ser_dec {E : ℂ → ℂ} {R R' : ℝ} (hR : 0 < R) (hRR : R ≤ R')
    (hE : DifferentiableOn ℂ E (Metric.ball 0 R')) :
    ∃ e : ℕ → ℂ, Ser R e E ∧ ∀ σ : ℝ, Dec R σ e := by
  set ρ : NNReal := ⟨(R + R') / 2, by linarith⟩
  have hρ : (ρ : ℝ) = (R + R') / 2 := rfl
  have hρpos : 0 < ρ := by rw [← NNReal.coe_pos, hρ]; linarith
  have hsub : Metric.closedBall (0 : ℂ) ρ ⊆ Metric.ball 0 R' := fun z hz => by
    rw [Metric.mem_closedBall, hρ] at hz; rw [Metric.mem_ball]; linarith
  have hP := (hE.mono hsub).hasFPowerSeriesOnBall hρpos
  set P := cauchyPowerSeries E 0 ρ
  refine ⟨fun n => P.coeff n, ?_, ?_⟩
  · intro t ht
    have htb : t ∈ Metric.eball (0 : ℂ) ρ := by
      rw [mem_eball_zero_iff, enorm_lt_coe, ← NNReal.coe_lt_coe, coe_nnnorm, hρ]; linarith
    have hterm : ∀ n : ℕ, (P n fun _ => t) = P.coeff n * t ^ n := fun n => by
      rw [FormalMultilinearSeries.apply_eq_pow_smul_coeff, smul_eq_mul, mul_comm]
    refine ⟨?_, ?_⟩
    · refine (P.summable_norm_apply (Metric.eball_subset_eball hP.r_le htb)).congr fun n => ?_
      rw [hterm]
    · simpa only [hterm, zero_add] using hP.hasSum htb
  · intro σ
    set r : NNReal := ⟨(R + ρ) / 2, by positivity⟩
    have hr : (r : ℝ) = (R + ρ) / 2 := rfl
    have hrρ : (r : ENNReal) < P.radius := by
      refine lt_of_lt_of_le ?_ hP.r_le
      rw [ENNReal.coe_lt_coe, ← NNReal.coe_lt_coe, hr, hρ]; linarith
    obtain ⟨C, hC0, hC⟩ := P.norm_mul_pow_le_of_lt_radius hrρ
    have hRr : R < r := by rw [hr, hρ]; linarith
    have hr0 : (0 : ℝ) < r := hR.trans hRr
    set q := R / r
    have hq0 : 0 < q := div_pos hR hr0
    have hq1 : q < 1 := (div_lt_one hr0).2 hRr
    obtain ⟨k, hk⟩ := exists_nat_ge σ
    have ht : Tendsto (fun n : ℕ => ((n : ℝ) + 1) ^ k * q ^ n) atTop (𝓝 0) := by
      have h1 := (tendsto_add_atTop_iff_nat 1).2
        (tendsto_pow_const_mul_const_pow_of_abs_lt_one k (by rw [abs_of_pos hq0]; exact hq1))
      have h2 := h1.div_const q
      rw [zero_div] at h2
      refine h2.congr fun n => ?_
      push_cast
      rw [pow_succ]; field_simp
    obtain ⟨B, hB⟩ := ht.bddAbove_range
    have hB0 : 0 ≤ B := le_trans (by positivity) (hB ⟨0, rfl⟩)
    refine ⟨C * B, fun n => ?_⟩
    have hn1 : (0 : ℝ) < (n : ℝ) + 1 := by positivity
    have hqn : q ^ n ≤ B * ((n : ℝ) + 1) ^ (-σ) := by
      have h1 : ((n : ℝ) + 1) ^ k * q ^ n ≤ B := hB ⟨n, rfl⟩
      have h2 : ((n : ℝ) + 1) ^ (-(k : ℝ)) ≤ ((n : ℝ) + 1) ^ (-σ) :=
        Real.rpow_le_rpow_of_exponent_le (one_le_succ n) (by linarith)
      have h3 : ((n : ℝ) + 1) ^ (-(k : ℝ)) = (((n : ℝ) + 1) ^ k)⁻¹ := by
        rw [Real.rpow_neg hn1.le, Real.rpow_natCast]
      rw [h3] at h2
      have hpk : 0 < ((n : ℝ) + 1) ^ k := by positivity
      calc q ^ n = (((n : ℝ) + 1) ^ k * q ^ n) * (((n : ℝ) + 1) ^ k)⁻¹ := by field_simp
        _ ≤ B * (((n : ℝ) + 1) ^ k)⁻¹ := mul_le_mul_of_nonneg_right h1 (by positivity)
        _ ≤ B * ((n : ℝ) + 1) ^ (-σ) := mul_le_mul_of_nonneg_left h2 hB0
    have hcoef : ‖P.coeff n‖ * (r : ℝ) ^ n ≤ C := by
      rw [← FormalMultilinearSeries.norm_apply_eq_norm_coef]; exact hC n
    calc ‖P.coeff n‖ * R ^ n = (‖P.coeff n‖ * (r : ℝ) ^ n) * q ^ n := by
          simp only [q]; rw [div_pow]; field_simp
      _ ≤ C * q ^ n := mul_le_mul_of_nonneg_right hcoef (by positivity)
      _ ≤ C * (B * ((n : ℝ) + 1) ^ (-σ)) := mul_le_mul_of_nonneg_left hqn hC0.le
      _ = C * B * ((n : ℝ) + 1) ^ (-σ) := by ring

namespace Ser

/-- 0 < σ in place of 1 < σ: false at R = b = 1, σ = 1/2, c_n = (−1)ⁿ(n + 1)^{−1/2}, F(t) = −Li_{1/2}(−t)/t (F(0) = 1),
which is holomorphic near 1 with F(1) = η(1/2) ≈ 0.605, while Σ‖c_n‖ diverges, so the `tsum` is 0 (check_darboux.py,
part 5). -/
theorem wrong_boundary {R σ : ℝ} {c : ℕ → ℂ} {F : ℂ → ℂ} {b : ℂ} (hR : 0 < R) (hb : ‖b‖ = R) (hσ : 0 < σ)
    (hc : Dec R σ c) (hF : Ser R c F) (hFb : ContinuousAt F b) : ∑' k, c k * b ^ k = F b := by
  obtain ⟨C, hC⟩ := hc
  set g : ℂ → ℂ := fun t => ∑' k, c k * t ^ k
  have hg : ContinuousOn g (Metric.closedBall 0 R) := by
    refine continuousOn_tsum (fun k => (continuous_const.mul (continuous_pow k)).continuousOn)
      ((summable_succ_rpow hσ).mul_left C) fun k t ht => ?_
    rw [Metric.mem_closedBall, dist_zero_right] at ht
    rw [norm_mul, norm_pow]
    exact (mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (norm_nonneg _) ht k) (norm_nonneg _)).trans (hC k)
  have hbc : b ∈ closure (Metric.ball (0 : ℂ) R) := by
    rw [closure_ball 0 hR.ne', Metric.mem_closedBall, dist_zero_right, hb]
  have := mem_closure_iff_nhdsWithin_neBot.1 hbc
  have h1 : Tendsto g (𝓝[Metric.ball 0 R] b) (𝓝 (g b)) :=
    ((hg b (closure_ball (0 : ℂ) hR.ne' ▸ hbc)).mono Metric.ball_subset_closedBall).tendsto
  have h2 : Tendsto F (𝓝[Metric.ball 0 R] b) (𝓝 (F b)) := hFb.tendsto.mono_left nhdsWithin_le_nhds
  have heq : F =ᶠ[𝓝[Metric.ball 0 R] b] g := eventually_nhdsWithin_of_forall fun t ht =>
    ((hF t (mem_ball_zero_iff.1 ht)).2.tsum_eq).symm
  exact tendsto_nhds_unique h1 (h2.congr' heq)
end Ser

/-- x ≤ 1 in place of x < 1: false at x = 1, k = 1. -/
theorem wrong_not_int {x : ℝ} (h0 : 0 < x) (h1 : x ≤ 1) (k : ℤ) : x ≠ k := by
  rintro rfl
  have h0' : (0 : ℤ) < k := by exact_mod_cast h0
  have h1' : k < 1 := by exact_mod_cast h1
  omega

/-- Re α ≤ 1 in place of Re α < 1: false at α = 1, j = m = 0. -/
theorem wrong_hc_sub {α : ℂ} (h0 : 0 < α.re) (h1 : α.re ≤ 1) (j m : ℕ) : α - j - 1 + m ≠ 0 := by
  intro h
  have hre := congrArg Complex.re h
  simp only [add_re, sub_re, one_re, natCast_re, zero_re] at hre
  exact not_int h0 h1 ((j : ℤ) + 1 - m) (by push_cast; linarith)

/-- z ≠ −1 in place of z ≠ 1: false at z = 1, where 1 − z = 0 is not in the slit plane. -/
theorem wrong_one_sub_mem_slitPlane {z : ℂ} (hz : ‖z‖ = 1) (h1 : z ≠ -1) : 1 - z ∈ slitPlane := by
  rw [mem_slitPlane_iff]
  by_cases him : z.im = 0
  · left
    have hre : |z.re| = 1 := by rw [← hz]; exact Complex.abs_re_eq_norm.2 him
    have hne : z.re ≠ 1 := fun h => h1 (Complex.ext (by simp [h]) (by simp [him]))
    rcases (abs_eq zero_le_one).1 hre with h | h
    · exact absurd h hne
    · simp only [sub_re, one_re, h]; norm_num
  · right
    simpa using him

/-- the square in place of the cube: false at a = 1, b = −1, α = 0, (1/2)²·2³ = 2 against 1. -/
theorem wrong_lam_cube {a b α : ℂ} (ha : a ≠ 0) (hab : a ≠ b) :
    (a / (a - b)) ^ 2 * (1 - b / a) ^ (-(α - 3)) = (1 - b / a) ^ (-α) := by
  have hw : 1 - b / a ≠ 0 := by
    rw [one_sub_div ha]; exact div_ne_zero (sub_ne_zero.2 hab) ha
  have hl : a / (a - b) = (1 - b / a)⁻¹ := by rw [one_sub_div ha, inv_div]
  rw [hl, show -(α - 3) = -α + ((3 : ℕ) : ℂ) by push_cast; ring, cpow_add _ _ hw, cpow_natCast,
    inv_pow, mul_left_comm, inv_mul_cancel₀ (pow_ne_zero 3 hw), mul_one]

/-- 2 in place of 3: false in ℚ at L = M = 1/2, Ua = Ub = Ba_i = Bb_i = Eps = Da = Db = 1, Sa = Sb = 0, 1 against 7/8
(check_darboux.py, part 5). -/
theorem wrong_cube_identity {S : Type*} [CommRing S] {L M Ua Ub Ba0 Ba1 Ba2 Ba3 Bb0 Bb1 Bb2 Bb3 Eps Da Db Sa Sb : S}
    (hPQ : L * Ua + M * Ub = 1)
    (ha1 : Ua * Ba0 = Ba1) (ha2 : Ua * Ba1 = Ba2) (ha3 : Ua * Ba2 = Ba3)
    (hb1 : Ub * Bb0 = Bb1) (hb2 : Ub * Bb1 = Bb2) (hb3 : Ub * Bb2 = Bb3)
    (hGa : Ub * Da = Ba3 * Eps - Sa) (hGb : Ua * Db = Bb3 * Eps - Sb) :
    Ba0 * Bb0 * Eps = L ^ 3 * Sa * Bb0 + M ^ 3 * Sb * Ba0
      + (L ^ 3 * (Da * Bb1) + 2 * L ^ 2 * M * (Ba2 * Bb1 * Eps)
        + 3 * L * M ^ 2 * (Ba1 * Bb2 * Eps) + M ^ 3 * (Db * Ba1)) := by
  linear_combination
    (-((L * Ua + M * Ub) ^ 2 + (L * Ua + M * Ub) + 1) * (Ba0 * Bb0 * Eps)) * hPQ
    + (L ^ 3 * Ua ^ 2 * Bb0 * Eps + 3 * L ^ 2 * M * Ua * Ub * Bb0 * Eps
        + 3 * L * M ^ 2 * Ub ^ 2 * Bb0 * Eps + M ^ 3 * Db) * ha1
    + (L ^ 3 * Ua * Bb0 * Eps + 3 * L ^ 2 * M * Ub * Bb0 * Eps) * ha2
    + (L ^ 3 * Bb0 * Eps) * ha3
    + (L ^ 3 * Da + 3 * L ^ 2 * M * Ba2 * Eps + 3 * L * M ^ 2 * Ub * Ba1 * Eps
        + M ^ 3 * Ub ^ 2 * Ba0 * Eps) * hb1
    + (3 * L * M ^ 2 * Ba1 * Eps + M ^ 3 * Ub * Ba0 * Eps) * hb2
    + (M ^ 3 * Ba0 * Eps) * hb3
    - (L ^ 3 * Bb0) * hGa - (M ^ 3 * Ba0) * hGb

open PowerSeries in
/-- aⁿ in place of a^{−n}: false at a = 2, c = 1, n = 1, 1/2 against 2. -/
theorem wrong_coeff_Bin (a c : ℂ) (n : ℕ) : coeff n (Bin a c) = A c n * a ^ n := coeff_mk _ _

open PowerSeries in
/-- the shifted coefficients: false at f = 1, 0 against 1. -/
theorem wrong_mk_coeff' (f : PowerSeries ℂ) : mk (fun n => coeff (n + 1) f) = f := by
  ext n; rw [coeff_mk]

namespace Dec

open PowerSeries in
/-- σ ≤ 2 − Re c in place of σ ≤ 1 − Re c: false at a = R = 1, c = 1/2, σ = 3/2 (check_darboux.py, part 5). -/
theorem wrong_binP {a c : ℂ} {R σ : ℝ} (ha : ‖a‖ = R) (hR : 0 < R) (hc : ∀ m : ℕ, c - 1 + m ≠ 0)
    (hc1 : c.re ≤ 1) (hσ : σ ≤ 2 - c.re) : Dec R σ (fun n => coeff n (Bin a c)) := by
  simpa only [coeff_Bin] using (Dec.bin ha hR hc hc1).mono hσ
end Dec

namespace Dec

open PowerSeries in
/-- uv in place of u + v: false at R = 1, σ = 0, u = 1/(1 − X) (coefficients 1, class 0 with C = 1), v = u, where uv has
coefficients n + 1 (check_darboux.py, part 5). -/
theorem wrong_addP {R σ : ℝ} {u v : PowerSeries ℂ} (hR : 0 ≤ R) (hu : Dec R σ (fun n => coeff n u))
    (hv : Dec R σ (fun n => coeff n v)) : Dec R σ (fun n => coeff n (u * v)) := by
  simpa only [map_add] using Dec.add hR hu hv
end Dec

namespace Dec

open PowerSeries in
/-- the class σ + 1 in place of σ: false at R = 1, σ = 0, u = 1/(1 − X) (coefficients 1, class 0 with C = 1), k = 1
(check_darboux.py, part 5). -/
theorem wrong_CmulP {R σ : ℝ} {u : PowerSeries ℂ} (hu : Dec R σ (fun n => coeff n u)) (k : ℂ) :
    Dec R (σ + 1) (fun n => coeff n (C k * u)) := by
  simpa only [coeff_C_mul] using hu.const_mul k
end Dec

namespace Dec

open PowerSeries in
/-- the class σ + 1 in place of σ: false at R = 1, σ = 0, g = 1 (check_darboux.py, part 5). -/
theorem wrong_mkP {R σ : ℝ} {g : ℕ → ℂ} (h : Dec R σ g) : Dec R (σ + 1) (fun n => coeff n (mk g)) := by
  simpa only [coeff_mk] using h
end Dec

namespace Ser

open PowerSeries in
/-- (1 − t/a)^c in place of (1 − t/a)^{−c}: false at a = c = 1, R = 1, t = 1/2, 2 against 1/2. -/
theorem wrong_binP {a c : ℂ} {R : ℝ} (ha : ‖a‖ = R) (hR : 0 < R) :
    Ser R (fun n => coeff n (Bin a c)) (fun t => (1 - t / a) ^ c) := by
  simpa only [coeff_Bin] using Ser.bin (c := c) ha hR
end Ser

namespace Dec

open PowerSeries in
/-- the class σ + 1 in place of σ: false at R = 1, σ = 0, u = 1/(1 − X) (coefficients 1, class 0 with C = 1), k = 1, j =
0 (check_darboux.py, part 5). -/
theorem wrong_CpowP {R σ : ℝ} {u : PowerSeries ℂ} (hu : Dec R σ (fun n => coeff n u)) (k : ℂ) (j : ℕ) :
    Dec R (σ + 1) (fun n => coeff n (C k ^ j * u)) := by
  simpa only [map_pow] using hu.CmulP (k ^ j)
end Dec

namespace Dec

open PowerSeries in
/-- the class σ + 1 in place of σ: false at R = 1, σ = 0, u = 1/(1 − X) (coefficients 1, class 0 with C = 1), k = l = 1
(check_darboux.py, part 5). -/
theorem wrong_three1P {R σ : ℝ} {u : PowerSeries ℂ} (hu : Dec R σ (fun n => coeff n u)) (k l : ℂ) :
    Dec R (σ + 1) (fun n => coeff n (3 * C k ^ 2 * C l * u)) := by
  rw [show (3 : PowerSeries ℂ) * C k ^ 2 * C l = C (3 * k ^ 2 * l) by
    rw [map_mul, map_mul, map_pow, map_ofNat]]
  exact hu.CmulP _
end Dec

namespace Dec

open PowerSeries in
/-- the class σ + 1 in place of σ: false at R = 1, σ = 0, u = 1/(1 − X) (coefficients 1, class 0 with C = 1), k = l = 1
(check_darboux.py, part 5). -/
theorem wrong_three2P {R σ : ℝ} {u : PowerSeries ℂ} (hu : Dec R σ (fun n => coeff n u)) (k l : ℂ) :
    Dec R (σ + 1) (fun n => coeff n (3 * C k * C l ^ 2 * u)) := by
  rw [show (3 : PowerSeries ℂ) * C k * C l ^ 2 = C (3 * k * l ^ 2) by
    rw [map_mul, map_mul, map_pow, map_ofNat]]
  exact hu.CmulP _
end Dec

open PowerSeries in
/-- x² in place of x³: false at T = 8, x = 2, u = 1, Bb = 1, y = 0, Rem = 0, m = 0, 8 against 4. -/
theorem wrong_coeff_of_identity {T Bb Ba Rem : PowerSeries ℂ} {x y u v : ℂ}
    (h : T = C x ^ 3 * C u * Bb + C y ^ 3 * C v * Ba + Rem) (m : ℕ) :
    coeff m T = x ^ 2 * u * coeff m Bb + y ^ 3 * v * coeff m Ba + coeff m Rem := by
  rw [h, map_add, map_add, ← map_pow, ← map_pow, ← map_mul, ← map_mul, coeff_C_mul, coeff_C_mul]

open PowerSeries in
/-- m^{−σ−1} in place of m^{−σ}: false at R = 1, σ = 0, T = Rem = 1/(1 − X), main = 0, where 1 ≤ K/m fails for m > K. -/
theorem wrong_bound_of_identity {T Rem : PowerSeries ℂ} {main : ℕ → ℂ} {R σ : ℝ} (hR : 0 < R) (hσ : 0 ≤ σ)
    (hT : ∀ m, coeff m T = main m + coeff m Rem) (hRem : Dec R σ (fun n => coeff n Rem)) :
    ∃ K : ℝ, ∀ m : ℕ, 1 ≤ m → ‖coeff m T - main m‖ ≤ K * (m : ℝ) ^ (-σ - 1) * R⁻¹ ^ m := by
  obtain ⟨K, hK⟩ := hRem
  have hK0 := Dec.C_nonneg hK
  refine ⟨K, fun m hm => ?_⟩
  have hm0 : (0 : ℝ) < m := Nat.cast_pos.2 (by omega)
  have hpow : ((m : ℝ) + 1) ^ (-σ) ≤ (m : ℝ) ^ (-σ) :=
    Real.rpow_le_rpow_of_nonpos hm0 (by linarith) (by linarith)
  have hRm : R ^ m * R⁻¹ ^ m = 1 := by rw [← mul_pow, mul_inv_cancel₀ hR.ne', one_pow]
  have hRi : 0 ≤ R⁻¹ ^ m := pow_nonneg (inv_nonneg.2 hR.le) m
  rw [hT m, add_sub_cancel_left]
  calc ‖coeff m Rem‖ = ‖coeff m Rem‖ * R ^ m * R⁻¹ ^ m := by rw [mul_assoc, hRm, mul_one]
    _ ≤ K * ((m : ℝ) + 1) ^ (-σ) * R⁻¹ ^ m := mul_le_mul_of_nonneg_right (hK m) hRi
    _ ≤ K * (m : ℝ) ^ (-σ) * R⁻¹ ^ m :=
        mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left hpow hK0) hRi

open PowerSeries in
/-- (1 − a/b)^{−α} in place of (1 − b/a)^{−α} in b's term: false at a = 1, b = i, α = 1/2, E = 1, R = 1, R′ = 2, where
the remainder times m^{3/2} grows like m (check_darboux.py, part 5). -/
theorem wrong_darboux {a b α : ℂ} {R R' : ℝ} {E : ℂ → ℂ} {p : FormalMultilinearSeries ℂ ℂ ℂ}
    (ha : ‖a‖ = R) (hb : ‖b‖ = R) (hab : a ≠ b) (hRR : R < R')
    (hα0 : 0 < α.re) (hα1 : α.re < 1) (hE : DifferentiableOn ℂ E (Metric.ball 0 R'))
    (hp : HasFPowerSeriesAt (fun t => (1 - t / a) ^ (-α) * (1 - t / b) ^ (-α) * E t) p 0) :
    ∃ K : ℝ, ∀ m : ℕ, 1 ≤ m →
      ‖p.coeff m - ((1 - a / b) ^ (-α) * E b * Ring.choose (α + m - 1) m * b⁻¹ ^ m
          + (1 - a / b) ^ (-α) * E a * Ring.choose (α + m - 1) m * a⁻¹ ^ m)‖
        ≤ K * (m : ℝ) ^ (α.re - 2) * R⁻¹ ^ m := by
  have hR : 0 < R := by
    rcases eq_or_ne a 0 with h | h
    · rw [← hb]; exact norm_pos_iff.2 fun hb0 => hab (h.trans hb0.symm)
    · rw [← ha]; exact norm_pos_iff.2 h
  have ha0 : a ≠ 0 := by rintro rfl; rw [norm_zero] at ha; linarith
  have hb0 : b ≠ 0 := by rintro rfl; rw [norm_zero] at hb; linarith
  obtain ⟨e, heS, heD⟩ := holo_ser_dec hR hRR hE
  have heS' : Ser R (fun n => coeff n (mk e)) E := by simpa only [coeff_mk] using heS
  have heD' : ∀ σ, Dec R σ (fun n => coeff n (mk e)) := fun σ => Dec.mkP (heD σ)
  have hc1 : ∀ m : ℕ, α - 1 - 1 + m ≠ 0 := fun m => by exact_mod_cast hc_sub hα0 hα1 1 m
  have hc2 : ∀ m : ℕ, α - 2 - 1 + m ≠ 0 := fun m => by exact_mod_cast hc_sub hα0 hα1 2 m
  have hc3 : ∀ m : ℕ, α - 3 - 1 + m ≠ 0 := fun m => by exact_mod_cast hc_sub hα0 hα1 3 m
  have hre1 : (α - 1).re = α.re - 1 := by simp
  have hre2 : (α - 2).re = α.re - 2 := by simp
  have hre3 : (α - 3).re = α.re - 3 := by simp
  have hσ : 1 < 2 - α.re := by linarith
  -- the Bin factors in their classes
  have hBa1 : Dec R (2 - α.re) (fun n => coeff n (Bin a (α - 1))) :=
    Dec.binP ha hR hc1 (by linarith) (by linarith)
  have hBb1 : Dec R (2 - α.re) (fun n => coeff n (Bin b (α - 1))) :=
    Dec.binP hb hR hc1 (by linarith) (by linarith)
  have hBa2 : Dec R (2 - α.re) (fun n => coeff n (Bin a (α - 2))) :=
    Dec.binP ha hR hc2 (by linarith) (by linarith)
  have hBb2 : Dec R (2 - α.re) (fun n => coeff n (Bin b (α - 2))) :=
    Dec.binP hb hR hc2 (by linarith) (by linarith)
  have hGa : Dec R (4 - α.re) (fun n => coeff n (Bin a (α - 3) * mk e)) :=
    Dec.mul hR.le (by linarith) (Dec.binP ha hR hc3 (by linarith) (by linarith)) (heD' _)
  have hGb : Dec R (4 - α.re) (fun n => coeff n (Bin b (α - 3) * mk e)) :=
    Dec.mul hR.le (by linarith) (Dec.binP hb hR hc3 (by linarith) (by linarith)) (heD' _)
  -- the quotients (G − G(c′))/(1 − τ/c′)
  have hsa := (Dec.summable_norm hb (by linarith) hGa).of_norm
  have hsb := (Dec.summable_norm ha (by linarith) hGb).of_norm
  have hqa := quot_identity hb0 hsa
  have hqb := quot_identity ha0 hsb
  rw [mk_coeff'] at hqa hqb
  have hDa : Dec R (2 - α.re) (fun n => coeff n (mk (quot (fun n => coeff n (Bin a (α - 3) * mk e)) b))) :=
    Dec.mkP (Dec.quot_dec hb hR (by linarith) (by linarith) hGa)
  have hDb : Dec R (2 - α.re) (fun n => coeff n (mk (quot (fun n => coeff n (Bin b (α - 3) * mk e)) a))) :=
    Dec.mkP (Dec.quot_dec ha hR (by linarith) (by linarith) hGb)
  -- λ(1 − τ/a) + μ(1 − τ/b) = 1
  set la : ℂ := a / (a - b) with hla
  set lb : ℂ := b / (b - a) with hlb
  have hab' : a - b ≠ 0 := sub_ne_zero.2 hab
  have hba' : b - a ≠ 0 := sub_ne_zero.2 hab.symm
  have hl1 : la + lb = 1 := by
    rw [hla, hlb, show b - a = -(a - b) by ring, div_neg, ← sub_eq_add_neg, ← sub_div, div_self hab']
  have hl2 : la * a⁻¹ + lb * b⁻¹ = 0 := by
    rw [hla, hlb]; field_simp; ring
  have hPQ : C la * (1 - C a⁻¹ * X) + C lb * (1 - C b⁻¹ * X) = 1 := by
    have h1 : C la + C lb = (1 : PowerSeries ℂ) := by rw [← map_add, hl1, map_one]
    have h2 : C la * C a⁻¹ + C lb * C b⁻¹ = (0 : PowerSeries ℂ) := by
      rw [← map_mul, ← map_mul, ← map_add, hl2, map_zero]
    linear_combination h1 - X * h2
  have hid := cube_identity hPQ (Bin_pascal a α) ((Bin_pascal a (α - 1)).trans (by ring_nf))
    ((Bin_pascal a (α - 2)).trans (by ring_nf)) (Bin_pascal b α)
    ((Bin_pascal b (α - 1)).trans (by ring_nf)) ((Bin_pascal b (α - 2)).trans (by ring_nf)) hqa hqb
  -- the remainder is in the class 2 − Re α
  have hRemD := Dec.addP hR.le (Dec.addP hR.le (Dec.addP hR.le
    (Dec.CpowP (Dec.mul hR.le hσ hDa hBb1) la 3)
    (Dec.three1P (Dec.mul hR.le hσ (Dec.mul hR.le hσ hBa2 hBb1) (heD' _)) la lb))
    (Dec.three2P (Dec.mul hR.le hσ (Dec.mul hR.le hσ hBa1 hBb2) (heD' _)) la lb))
    (Dec.CpowP (Dec.mul hR.le hσ hDb hBa1) lb 3)
  -- the boundary values G(c′) = (1 − c′/c)^{−(α − 3)} E(c′)
  have hba1 : ‖b / a‖ = 1 := by rw [norm_div, ha, hb, div_self hR.ne']
  have hab1 : ‖a / b‖ = 1 := by rw [norm_div, ha, hb, div_self hR.ne']
  have hba : b / a ≠ 1 := fun h => hab ((div_eq_one_iff_eq ha0).1 h).symm
  have hab2 : a / b ≠ 1 := fun h => hab ((div_eq_one_iff_eq hb0).1 h)
  have hEc : ∀ z : ℂ, ‖z‖ = R → ContinuousAt E z := fun z hz =>
    (hE.differentiableAt (Metric.isOpen_ball.mem_nhds (by rw [mem_ball_zero_iff, hz]; exact hRR))).continuousAt
  have hcA : ContinuousAt (fun t => (1 - t / a) ^ (-(α - 3)) * E t) b := by
    refine ContinuousAt.mul ?_ (hEc b hb)
    exact (continuousAt_const.sub (continuousAt_id.div_const a)).cpow continuousAt_const
      (one_sub_mem_slitPlane hba1 hba)
  have hcB : ContinuousAt (fun t => (1 - t / b) ^ (-(α - 3)) * E t) a := by
    refine ContinuousAt.mul ?_ (hEc a ha)
    exact (continuousAt_const.sub (continuousAt_id.div_const b)).cpow continuousAt_const
      (one_sub_mem_slitPlane hab1 hab2)
  have hbdA := Ser.boundary hR hb (show 1 < 4 - α.re by linarith) hGa
    (Ser.mul (Ser.binP (c := α - 3) ha hR) heS') hcA
  have hbdB := Ser.boundary hR ha (show 1 < 4 - α.re by linarith) hGb
    (Ser.mul (Ser.binP (c := α - 3) hb hR) heS') hcB
  have hkeyA : la ^ 3 * ∑' k, coeff k (Bin a (α - 3) * mk e) * b ^ k = (1 - b / a) ^ (-α) * E b := by
    rw [hbdA, ← mul_assoc, hla, lam_cube ha0 hab]
  have hkeyB : lb ^ 3 * ∑' k, coeff k (Bin b (α - 3) * mk e) * a ^ k = (1 - a / b) ^ (-α) * E a := by
    rw [hbdB, ← mul_assoc, hlb, lam_cube hb0 hab.symm]
  -- the Taylor coefficients of the product
  have hpc := Ser.coeff_eq hR (Ser.mul (Ser.mul (Ser.binP (c := α) ha hR) (Ser.binP (c := α) hb hR)) heS') hp
  obtain ⟨K, hK⟩ := bound_of_identity hR (by linarith) (T := Bin a α * Bin b α * mk e)
    (main := fun m => (1 - b / a) ^ (-α) * E b * Ring.choose (α + m - 1) m * b⁻¹ ^ m
      + (1 - a / b) ^ (-α) * E a * Ring.choose (α + m - 1) m * a⁻¹ ^ m)
    (fun m => by
      rw [coeff_of_identity hid m, coeff_Bin, coeff_Bin, hkeyA, hkeyB]
      simp only [choose_eq]
      ring) hRemD
  refine ⟨K, fun m hm => ?_⟩
  rw [hpc m, show α.re - 2 = -(2 - α.re) by ring]
  exact hK m hm

end DSS.DarbouxCoeff
