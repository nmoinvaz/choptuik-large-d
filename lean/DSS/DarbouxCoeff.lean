import DSS.Proposition4Euler

/-!
# Darboux's theorem for two algebraic singularities on the circle of convergence (#1135, FORMAL.md row 8)

Step (iii) of Proposition 4 reads off the large-m behaviour of the Taylor coefficients of a function with two
singularities of type (1 − τ/c)^{−α} on its circle of convergence. This file proves that step in general, by the
coefficients alone (no contour integral):

1. bounds on the binomial coefficients A(c, n) = (c)_n/n! = Ring.choose(c + n − 1, n) of (1 − u)^{−c}:
   ‖A(c, n)‖ ≤ K n^{Re c − 1} for n ≥ 1, and ≥ k n^{Re c − 1} for large n, for c ∉ {1, 0, −1, …}
   (`A_upper`, `A_lower`), from Gauss's product through `Proposition4.R_tendsto`;
2. sequences with ‖c_n‖Rⁿ ≤ C(n + 1)^{−σ} (`Dec R σ`): closed under sums and Cauchy products for σ > 1
   (`Dec.mul`), the tail quotient (g − g(b))/(1 − τ/b) loses at most two powers (`Dec.quot_dec`);
3. Darboux's theorem (`darboux`): if f = (1 − τ/a)^{−α}(1 − τ/b)^{−α}E with a ≠ b, ‖a‖ = ‖b‖ = R,
   0 < Re α < 1 and E holomorphic on a disc of radius R′ > R, then
   f_m = Σ_{c = a, b} E(c)(1 − c/c′)^{−α} Ring.choose(α + m − 1, m) c^{−m} + O(m^{Re α − 2} R^{−m}).
   The proof multiplies by 1 = (λ(1 − τ/a) + μ(1 − τ/b))³ with λ = a/(a − b), μ = b/(b − a).
-/

open Complex Filter Topology Set
open scoped Nat

noncomputable section

namespace DSS.DarbouxCoeff

open DSS.Proposition4Euler (A choose_eq binom_hasSum)
open Finset.HasAntidiagonal (antidiagonal)

/-! ## 1. The binomial coefficients -/

lemma not_neg_nat {c : ℂ} (hc : ∀ m : ℕ, c - 1 + m ≠ 0) (k : ℕ) : c ≠ -k := fun h =>
  hc (k + 1) (by rw [h]; push_cast; ring)

/-- A(c, n) = R_{c−1}(n) n^{c−1}/Γ(c) for n ≥ 1, with `Proposition4.R` the ratio that tends to 1. -/
lemma A_eq_R {c : ℂ} (hc : ∀ m : ℕ, c - 1 + m ≠ 0) {n : ℕ} (hn : n ≠ 0) :
    A c n = DSS.Proposition4.R (c - 1) n * (n : ℂ) ^ (c - 1) / Complex.Gamma c := by
  have hG : Complex.Gamma c ≠ 0 := Complex.Gamma_ne_zero (not_neg_nat hc)
  have hpow : (n : ℂ) ^ (c - 1) ≠ 0 := by
    rw [Ne, cpow_eq_zero_iff]; exact fun h => hn (by exact_mod_cast h.1)
  have hf : (n ! : ℂ) ≠ 0 := by exact_mod_cast n.factorial_ne_zero
  have hP := Complex.Gamma_add_nat_div_Gamma_eq (n := n) c (not_neg_nat hc)
  rw [A, DSS.Proposition4.R, show c - 1 + n + 1 = c + n by ring, ← hP]
  field_simp

lemma norm_A_eq {c : ℂ} (hc : ∀ m : ℕ, c - 1 + m ≠ 0) {n : ℕ} (hn : n ≠ 0) :
    ‖A c n‖ = ‖DSS.Proposition4.R (c - 1) n‖ * (n : ℝ) ^ (c.re - 1) / ‖Complex.Gamma c‖ := by
  rw [A_eq_R hc hn, norm_div, norm_mul, norm_natCast_cpow_of_pos (Nat.pos_of_ne_zero hn)]
  simp

theorem A_upper {c : ℂ} (hc : ∀ m : ℕ, c - 1 + m ≠ 0) :
    ∃ K : ℝ, ∀ n : ℕ, 1 ≤ n → ‖A c n‖ ≤ K * (n : ℝ) ^ (c.re - 1) := by
  obtain ⟨B, hB⟩ := ((DSS.Proposition4.R_tendsto (c - 1) (by simpa using hc)).norm).bddAbove_range
  refine ⟨B / ‖Complex.Gamma c‖, fun n hn => ?_⟩
  rw [norm_A_eq hc (by omega), div_mul_eq_mul_div]
  have hG : 0 < ‖Complex.Gamma c‖ := norm_pos_iff.2 (Complex.Gamma_ne_zero (not_neg_nat hc))
  gcongr
  exact hB ⟨n, rfl⟩

theorem A_lower {c : ℂ} (hc : ∀ m : ℕ, c - 1 + m ≠ 0) :
    ∃ k : ℝ, 0 < k ∧ ∀ᶠ n : ℕ in atTop, k * (n : ℝ) ^ (c.re - 1) ≤ ‖A c n‖ := by
  have hG : 0 < ‖Complex.Gamma c‖ := norm_pos_iff.2 (Complex.Gamma_ne_zero (not_neg_nat hc))
  have h := ((DSS.Proposition4.R_tendsto (c - 1) (by simpa using hc)).norm).eventually_const_lt
    (show (1 / 2 : ℝ) < ‖(1 : ℂ)‖ by norm_num)
  refine ⟨1 / 2 / ‖Complex.Gamma c‖, by positivity, ?_⟩
  filter_upwards [h, eventually_ne_atTop 0] with n hn hn0
  rw [norm_A_eq hc hn0, div_mul_eq_mul_div]
  gcongr

/-! ## 2. Decay classes -/

/-- ‖c_n‖Rⁿ ≤ C(n + 1)^{−σ} for every n. -/
def Dec (R σ : ℝ) (c : ℕ → ℂ) : Prop :=
  ∃ C : ℝ, ∀ n : ℕ, ‖c n‖ * R ^ n ≤ C * ((n : ℝ) + 1) ^ (-σ)

lemma one_le_succ (n : ℕ) : (1 : ℝ) ≤ (n : ℝ) + 1 := by
  have := n.cast_nonneg (α := ℝ); linarith

lemma Dec.C_nonneg {R σ C : ℝ} {c : ℕ → ℂ} (h : ∀ n : ℕ, ‖c n‖ * R ^ n ≤ C * ((n : ℝ) + 1) ^ (-σ)) :
    0 ≤ C := by
  have h0 : ‖c 0‖ ≤ C := by simpa using h 0
  exact (norm_nonneg _).trans h0

lemma Dec.mono {R σ σ' : ℝ} {c : ℕ → ℂ} (h : Dec R σ c) (hσ : σ' ≤ σ) : Dec R σ' c := by
  obtain ⟨C, hC⟩ := h
  refine ⟨C, fun n => (hC n).trans ?_⟩
  exact mul_le_mul_of_nonneg_left
    (Real.rpow_le_rpow_of_exponent_le (one_le_succ n) (by linarith)) (Dec.C_nonneg hC)

lemma Dec.add {R σ : ℝ} {c d : ℕ → ℂ} (hR : 0 ≤ R) (hc : Dec R σ c) (hd : Dec R σ d) :
    Dec R σ (fun n => c n + d n) := by
  obtain ⟨C, hC⟩ := hc
  obtain ⟨D, hD⟩ := hd
  refine ⟨C + D, fun n => ?_⟩
  have hp : 0 ≤ R ^ n := pow_nonneg hR n
  calc ‖c n + d n‖ * R ^ n ≤ (‖c n‖ + ‖d n‖) * R ^ n :=
        mul_le_mul_of_nonneg_right (norm_add_le _ _) hp
    _ = ‖c n‖ * R ^ n + ‖d n‖ * R ^ n := by ring
    _ ≤ C * ((n : ℝ) + 1) ^ (-σ) + D * ((n : ℝ) + 1) ^ (-σ) := add_le_add (hC n) (hD n)
    _ = (C + D) * ((n : ℝ) + 1) ^ (-σ) := by ring

lemma Dec.const_mul {R σ : ℝ} {c : ℕ → ℂ} (hc : Dec R σ c) (k : ℂ) : Dec R σ (fun n => k * c n) := by
  obtain ⟨C, hC⟩ := hc
  refine ⟨‖k‖ * C, fun n => ?_⟩
  rw [norm_mul, mul_assoc, mul_assoc]
  exact mul_le_mul_of_nonneg_left (hC n) (norm_nonneg k)

lemma summable_succ_rpow {σ : ℝ} (hσ : 1 < σ) : Summable (fun k : ℕ => ((k : ℝ) + 1) ^ (-σ)) := by
  have h := (summable_nat_add_iff 1).2 (Real.summable_nat_rpow.2 (show -σ < -1 by linarith))
  simpa using h

/-- Z(σ) = Σ_k (k + 1)^{−σ}. -/
def Z (σ : ℝ) : ℝ := ∑' k : ℕ, ((k : ℝ) + 1) ^ (-σ)

lemma sum_antidiag_le {σ : ℝ} (hσ : 1 < σ) (n : ℕ) :
    ∑ p ∈ antidiagonal n, ((p.1 : ℝ) + 1) ^ (-σ) ≤ Z σ := by
  rw [Finset.Nat.sum_antidiagonal_eq_sum_range_succ_mk]
  exact (summable_succ_rpow hσ).sum_le_tsum _ (fun i _ => by positivity)

lemma sum_antidiag_le' {σ : ℝ} (hσ : 1 < σ) (n : ℕ) :
    ∑ p ∈ antidiagonal n, ((p.2 : ℝ) + 1) ^ (-σ) ≤ Z σ := by
  rw [← Finset.Nat.sum_antidiagonal_swap]
  exact sum_antidiag_le hσ n

/-- x^{−σ}y^{−σ} ≤ ((x + y)/2)^{−σ}(x^{−σ} + y^{−σ}): the larger of x, y is at least their mean. -/
lemma pair_bound {x y σ : ℝ} (hx : 0 < x) (hy : 0 < y) (hσ : 0 ≤ σ) :
    x ^ (-σ) * y ^ (-σ) ≤ ((x + y) / 2) ^ (-σ) * (x ^ (-σ) + y ^ (-σ)) := by
  have hm : 0 < (x + y) / 2 := by positivity
  have hx' : 0 ≤ x ^ (-σ) := by positivity
  have hy' : 0 ≤ y ^ (-σ) := by positivity
  have hm' : 0 ≤ ((x + y) / 2) ^ (-σ) := by positivity
  rcases le_total x y with h | h
  · have : y ^ (-σ) ≤ ((x + y) / 2) ^ (-σ) := Real.rpow_le_rpow_of_nonpos hm (by linarith) (by linarith)
    nlinarith
  · have : x ^ (-σ) ≤ ((x + y) / 2) ^ (-σ) := Real.rpow_le_rpow_of_nonpos hm (by linarith) (by linarith)
    nlinarith

open PowerSeries in
/-- Cauchy products keep the class for σ > 1. -/
lemma Dec.mul {R σ : ℝ} {g v : PowerSeries ℂ} (hR : 0 ≤ R) (hσ : 1 < σ)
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

/-! ## 3. The quotient (g − g(b))/(1 − τ/b) -/

/-- The tails T_n = Σ_k g_{k+n+1} b^{k+n+1}. -/
def tail (g : ℕ → ℂ) (b : ℂ) (n : ℕ) : ℂ := ∑' k : ℕ, g (k + (n + 1)) * b ^ (k + (n + 1))

/-- The coefficients d_n = −T_n b^{−n} of (g − g(b))/(1 − τ/b). -/
def quot (g : ℕ → ℂ) (b : ℂ) (n : ℕ) : ℂ := -tail g b n * b⁻¹ ^ n

lemma Dec.summable_norm {R σ : ℝ} {g : ℕ → ℂ} {b : ℂ} (hb : ‖b‖ = R) (hσ : 1 < σ) (h : Dec R σ g) :
    Summable (fun k => ‖g k * b ^ k‖) := by
  obtain ⟨C, hC⟩ := h
  refine Summable.of_nonneg_of_le (fun _ => norm_nonneg _) (fun k => ?_)
    ((summable_succ_rpow hσ).mul_left C)
  rw [norm_mul, norm_pow, hb]
  exact hC k

lemma tail_succ {g : ℕ → ℂ} {b : ℂ} (hs : Summable (fun k => g k * b ^ k)) (n : ℕ) :
    tail g b n = g (n + 1) * b ^ (n + 1) + tail g b (n + 1) := by
  have h := ((summable_nat_add_iff (n + 1)).2 hs).tsum_eq_zero_add
  rw [tail, h, tail]
  simp only [zero_add]
  congr 1
  refine tsum_congr fun k => ?_
  rw [show k + 1 + (n + 1) = k + (n + 1 + 1) by omega]

lemma tsum_eq_tail {g : ℕ → ℂ} {b : ℂ} (hs : Summable (fun k => g k * b ^ k)) :
    ∑' k, g k * b ^ k = g 0 + tail g b 0 := by
  rw [hs.tsum_eq_zero_add, tail]
  simp

open PowerSeries in
/-- (1 − τ/b) · Σ d_n τⁿ = g − g(b), with g(b) the sum of g's series at b. -/
lemma quot_identity {g : ℕ → ℂ} {b : ℂ} (hb : b ≠ 0) (hs : Summable (fun k => g k * b ^ k)) :
    (1 - C b⁻¹ * X) * mk (quot g b) = mk g - C (∑' k, g k * b ^ k) := by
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

lemma Dec.quot_dec {R σ s : ℝ} {g : ℕ → ℂ} {b : ℂ} (hb : ‖b‖ = R) (hR : 0 < R) (hs0 : 0 ≤ s)
    (hσs : 1 < σ - s) (h : Dec R σ g) : Dec R s (quot g b) := by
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

end DSS.DarbouxCoeff
