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

open DSS.Proposition4Euler (A choose_eq binom_hasSum summable_A)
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

/-! ## 4. Binomial series, sums on the disc, and the coefficients of an analytic germ -/

open PowerSeries in
/-- The series of (1 − τ/a)^{−c}: coefficients A(c, n) a^{−n}. -/
def Bin (a c : ℂ) : PowerSeries ℂ := mk fun n => A c n * a⁻¹ ^ n

lemma A_zero (c : ℂ) : A c 0 = 1 := by simp [A]

/-- A(c, n + 1) − A(c, n) = A(c − 1, n + 1) (Pascal's rule for Ring.choose). -/
lemma A_pascal (c : ℂ) (n : ℕ) : A c (n + 1) - A c n = A (c - 1) (n + 1) := by
  rw [← choose_eq c (n + 1), ← choose_eq c n, ← choose_eq (c - 1) (n + 1)]
  push_cast
  rw [show c + ((n : ℂ) + 1) - 1 = (c + n - 1) + 1 by ring,
    show c - 1 + ((n : ℂ) + 1) - 1 = c + n - 1 by ring, Ring.choose_succ_succ]
  ring

open PowerSeries in
/-- (1 − τ/a)(1 − τ/a)^{−c} = (1 − τ/a)^{−(c−1)} as power series. -/
lemma Bin_pascal (a c : ℂ) : (1 - C a⁻¹ * X) * Bin a c = Bin a (c - 1) := by
  have hsplit : (1 - C a⁻¹ * X) * Bin a c = Bin a c - C a⁻¹ * (X * Bin a c) := by ring
  rw [hsplit]
  ext n
  cases n with
  | zero => simp [Bin, A_zero]
  | succ n =>
    simp only [Bin, map_sub, coeff_mk, coeff_C_mul, coeff_succ_X_mul]
    rw [← A_pascal c n]
    ring

/-- The coefficients of (1 − τ/a)^{−c}, Re c ≤ 1, are in the class 1 − Re c on the circle ‖a‖ = R. -/
lemma Dec.bin {a c : ℂ} {R : ℝ} (ha : ‖a‖ = R) (hR : 0 < R) (hc : ∀ m : ℕ, c - 1 + m ≠ 0)
    (hc1 : c.re ≤ 1) : Dec R (1 - c.re) (fun n => A c n * a⁻¹ ^ n) := by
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

/-- The series Σ cₙτⁿ converges absolutely to F(τ) on the open disc of radius R. -/
def Ser (R : ℝ) (c : ℕ → ℂ) (F : ℂ → ℂ) : Prop :=
  ∀ t : ℂ, ‖t‖ < R → Summable (fun n => ‖c n * t ^ n‖) ∧ HasSum (fun n => c n * t ^ n) (F t)

lemma Ser.bin {a c : ℂ} {R : ℝ} (ha : ‖a‖ = R) (hR : 0 < R) :
    Ser R (fun n => A c n * a⁻¹ ^ n) (fun t => (1 - t / a) ^ (-c)) := by
  intro t ht
  have hu : ‖t / a‖ < 1 := by rw [norm_div, ha, div_lt_one hR]; exact ht
  have hterm : ∀ n : ℕ, A c n * (t / a) ^ n = A c n * a⁻¹ ^ n * t ^ n := fun n => by
    rw [div_eq_mul_inv, mul_pow]; ring
  refine ⟨?_, ?_⟩
  · refine (summable_A c (norm_nonneg (t / a)) hu).congr fun n => ?_
    rw [← hterm, norm_mul, norm_pow]
  · simpa only [hterm] using binom_hasSum c hu

open PowerSeries in
lemma Ser.mul {R : ℝ} {u v : PowerSeries ℂ} {F G : ℂ → ℂ} (hu : Ser R (fun n => coeff n u) F)
    (hv : Ser R (fun n => coeff n v) G) : Ser R (fun n => coeff n (u * v)) (fun t => F t * G t) := by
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

/-- If F has the germ p at 0 and its series Σ cₙτⁿ converges absolutely to F on a disc, then pₙ = cₙ. -/
lemma Ser.coeff_eq {R : ℝ} {c : ℕ → ℂ} {F : ℂ → ℂ} {p : FormalMultilinearSeries ℂ ℂ ℂ} (hR : 0 < R)
    (hF : Ser R c F) (hp : HasFPowerSeriesAt F p 0) (n : ℕ) : p.coeff n = c n := by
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

/-- A function holomorphic on a disc of radius R′ > R has Taylor coefficients in every class on the circle R. -/
lemma holo_ser_dec {E : ℂ → ℂ} {R R' : ℝ} (hR : 0 < R) (hRR : R < R')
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

/-- The sum of the series on the circle is the boundary value: if Σ cₙτⁿ = F on the disc, the coefficients
are in a class σ > 1 and F is continuous at b, ‖b‖ = R, then Σ cₙbⁿ = F(b). -/
lemma Ser.boundary {R σ : ℝ} {c : ℕ → ℂ} {F : ℂ → ℂ} {b : ℂ} (hR : 0 < R) (hb : ‖b‖ = R) (hσ : 1 < σ)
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

end DSS.DarbouxCoeff
