import Mathlib

/-!
# Proposition 4 of paper/math, the late orders of x ₂F₁ (#1135, FORMAL.md row 8)

Here z = x² with 0 < x < 1, s ∈ ℂ (the paper's s = iμω), α = (1 + s)/2, β = (2 + s)/2, Φ = ln x − ½ ln(1 − x²),
τ_ℓ = Φ − iπ(ℓ + ½), and G = e^{(2β−1)τ}(1 − e^{−2τ})^{β−1}(1 − z + ze^{−2τ})^{−α} = τ^{β−1}H. The file proves the
closed forms and the elementary analysis of steps (ii), (iii), (v) and (vi) of the proof, Lemma product, and the
x-interval of the hypothesis. It also shows that eq:prop4 as written needs the ℓ = −1 term and μω > 0.

1. The singularities (step (ii)). `w_eq_zero_iff`: 1 − z + ze^{−2τ} = 0 exactly at the τ_ℓ. `deriv_w_tau`: each is a
   simple zero, with derivative 2(1 − z) ≠ 0. `exp_two_tau`: e^{2τ_ℓ} = z/(z − 1). `one_sub_exp_eq_zero_iff`:
   1 − e^{−2τ} = 0 exactly at τ = iπm.
2. The nearest singularities (step (iii)). `norm_tau0_lt_pi_iff`: |τ₀| < π ⟺ |Φ| < (√3/2)π. `nearest_inside`: then
   τ₀ and τ₋₁ are the only points of `Sing` (the τ_ℓ, and iπm with m ≠ 0) at the least distance, |τ₀|.
   `nearest_outside`: for |Φ| > (√3/2)π they are ±iπ, at distance π.
3. The branch along the rays (step (iii)). `Hg` = exp((1 + s)τ + (s/2) Log((1 − e^{−2τ})/τ) − α Log(1 − z + ze^{−2τ})).
   `branch`: Hg is holomorphic on an open set U that holds τ > 0, where Hg is τ^{1−β}G with real logarithms
   (`Hg_real`), and the segments [0, τ₀) and [0, τ₋₁). `Hg_ray`: on them Hg is the product of the principal branches
   of the factors. `h_limit`: h_ℓ = lim_{u→1⁻} H(uτ_ℓ)(1 − u)^α is the closed form `hcl`, for ℓ = 0 and ℓ = −1.
4. The constants (step (vi)). `K_identity`: x 2^{−s/2} h_ℓ τ_ℓ^{s+½} = K_ℓ x²(1 − x²)^{−1−s}, with
   K_ℓ = e^{−(2ℓ+1)iπ(1+s)} 2^{−s−½} (`Kc`); the paper's K is K₀/(Γ(α)Γ(β)). `term_identity`: the same with τ_ℓ^{−k}
   on the left and τ_ℓ^{−(k+s+½)} on the right.
5. The ℓ = −1 term. `weight`: for real k, |K₋₁τ₋₁^{−(k+s+½)}| = e^{−2 Im s (π − arg τ₋₁)}|K₀τ₀^{−(k+s+½)}|, the same
   factor for every k. `weight_lt_one_iff`: the factor is below 1 exactly when Im s > 0. `term_conj`: the ℓ = −1 term
   at s̄ is the conjugate of the ℓ = 0 term at s. `neg_one_term_not_small`: the ℓ = −1 term is not O(1/k) times the
   ℓ = 0 term.
6. The Gamma ratio (step (vi)). `gamma_ratio`: Γ(α + k)Γ(β + k)/(Γ(k + 1)Γ(k + s + ½)) → 1 for Im s ≠ 0, from
   Mathlib's Gauss product (`R_tendsto`).
7. Lemma product. `product_bound`: if |a_k| ≤ C gfac k with gfac k = k!(k + 1)^p/ρ_A^k, and |b_j| ≤ D j!/ρ^j
   with 0 < ρ_A < ρ, then |(ab)_k − b₀a_k| ≤ E gfac k/k for k ≥ 1. `product_lemma`: if also c gfac k ≤ |a_k|,
   then |(ab)_k − b₀a_k| ≤ E|a_k|/k for k ≥ 1.
8. The hypothesis. `abs_Phi_lt_iff'`: |Φ| < (√3/2)π ⟺ x₋ < x < x₊, with x₋ = (1 + e^{√3π})^{−1/2} and
   x₊ = (1 + e^{−√3π})^{−1/2}. `xm_xp_bounds`: 0.0656 < x₋ < 0.0658 and 0.9978 < x₊ < 0.9979, from
   230 < e^{√3π} < 231 (`exp_sqrt3_pi_bounds`).

Steps (i)–(iv) are in other files. The Euler integral (step (i)) is in `DSS/Proposition4Euler.lean`, Watson's lemma
(step (ii)) is in `DSS/Proposition4Watson.lean`, Darboux's theorem with its O(1/m) remainder (step (iii)) is in
`DSS/DarbouxCoeff.lean` and `DSS/DarbouxH.lean`, the rate O(1/k) of the Gamma ratio and step (iv) at leading order are
in `DSS/Proposition4Rate.lean`, and Binet's series of the prefactor to every order, with Gevrey bounds for every radius
below π (step (iv)), is in `DSS/Proposition4Binet.lean`.

Not proved here: step (v). So eq:prop4 itself is not proved: the file proves the closed forms that step (vi) combines
and the facts that decide which terms enter.

Controls, false statements proved false: `control_product` (the lemma fails at ρ_A = ρ, with a_k = b_k = k!),
`control_interval` (the hypothesis is not 0.066 < x < 0.998: x = 0.0659 satisfies it), `control_mu_neg` (the weight
is not below 1 for every imaginary s: s = −i), `control_K_sign` (K₀ with e^{+iπ(1+s)} breaks the ℓ = 0 identity at
s = i/2).
-/

open Complex Filter Topology Set

noncomputable section

namespace DSS.Proposition4

/-! ## 1. The singularities of G -/

/-- Φ(x) = ln x − ½ ln(1 − x²), eq:Phi. -/
def Phi (x : ℝ) : ℝ := Real.log x - Real.log (1 - x ^ 2) / 2

/-- τ_ℓ = Φ − iπ(ℓ + ½). -/
def tau (x : ℝ) (l : ℤ) : ℂ := (Phi x : ℂ) - I * Real.pi * ((l : ℂ) + 1 / 2)

/-- 1 − z + z e^{−2τ} with z = x², the factor of G raised to −α. -/
def w (x : ℝ) (t : ℂ) : ℂ := 1 - (x : ℂ) ^ 2 + (x : ℂ) ^ 2 * Complex.exp (-2 * t)

lemma tau_re (x : ℝ) (l : ℤ) : (tau x l).re = Phi x := by simp [tau]

lemma tau_im (x : ℝ) (l : ℤ) : (tau x l).im = -(Real.pi * (l + 1 / 2)) := by simp [tau]

lemma tau_zero (x : ℝ) : tau x 0 = (Phi x : ℂ) - I * Real.pi / 2 := by simp [tau]; ring

lemma tau_neg_one (x : ℝ) : tau x (-1) = (Phi x : ℂ) + I * Real.pi / 2 := by simp [tau]; ring

/-- e^{2Φ} = x²/(1 − x²). -/
lemma exp_two_Phi {x : ℝ} (h0 : 0 < x) (h1 : x < 1) :
    Real.exp (2 * Phi x) = x ^ 2 / (1 - x ^ 2) := by
  have hz : 0 < 1 - x ^ 2 := by nlinarith
  have : 2 * Phi x = Real.log (x ^ 2) - Real.log (1 - x ^ 2) := by
    rw [Phi, Real.log_pow]; push_cast; ring
  rw [this, Real.exp_sub, Real.exp_log (by positivity), Real.exp_log hz]

/-- e^{−2τ_ℓ} = −(1 − x²)/x² for every ℓ. -/
lemma exp_neg_two_tau {x : ℝ} (h0 : 0 < x) (h1 : x < 1) (l : ℤ) :
    Complex.exp (-2 * tau x l) = -((1 - (x : ℂ) ^ 2) / (x : ℂ) ^ 2) := by
  have hsplit : -2 * tau x l = ((-2 * Phi x : ℝ) : ℂ) + (l * (2 * Real.pi * I) + Real.pi * I) := by
    simp [tau]; ring
  have hz : 0 < 1 - x ^ 2 := by nlinarith
  have hE : Real.exp (-2 * Phi x) = (1 - x ^ 2) / x ^ 2 := by
    rw [show -2 * Phi x = -(2 * Phi x) by ring, Real.exp_neg, exp_two_Phi h0 h1, inv_div]
  rw [hsplit, Complex.exp_add, Complex.exp_add, ← Complex.ofReal_exp, hE,
    Complex.exp_int_mul_two_pi_mul_I, Complex.exp_pi_mul_I]
  push_cast; ring

/-- Each τ_ℓ is a zero of 1 − z + z e^{−2τ}. -/
lemma w_tau {x : ℝ} (h0 : 0 < x) (h1 : x < 1) (l : ℤ) : w x (tau x l) = 0 := by
  have hx : (x : ℂ) ≠ 0 := by exact_mod_cast h0.ne'
  rw [w, exp_neg_two_tau h0 h1]; field_simp; ring

/-- The zeros of 1 − z + z e^{−2τ} are exactly the τ_ℓ, ℓ ∈ ℤ. -/
theorem w_eq_zero_iff {x : ℝ} (h0 : 0 < x) (h1 : x < 1) (t : ℂ) :
    w x t = 0 ↔ ∃ l : ℤ, t = tau x l := by
  constructor
  · intro ht
    have hx : (x : ℂ) ≠ 0 := by exact_mod_cast h0.ne'
    have he : Complex.exp (-2 * t) = Complex.exp (-2 * tau x 0) := by
      rw [exp_neg_two_tau h0 h1]
      have : (x : ℂ) ^ 2 * Complex.exp (-2 * t) = -(1 - (x : ℂ) ^ 2) := by
        rw [w] at ht; linear_combination ht
      rw [neg_div', eq_div_iff (pow_ne_zero 2 hx)]; linear_combination this
    obtain ⟨n, hn⟩ := Complex.exp_eq_exp_iff_exists_int.mp he
    refine ⟨n, ?_⟩
    have : t = tau x 0 - n * (Real.pi * I) := by linear_combination (-1 / 2 : ℂ) * hn
    rw [this]; simp [tau]; ring
  · rintro ⟨l, rfl⟩; exact w_tau h0 h1 l

lemma hasDerivAt_w (x : ℝ) (t : ℂ) :
    HasDerivAt (w x) (-2 * (x : ℂ) ^ 2 * Complex.exp (-2 * t)) t := by
  have h : HasDerivAt (fun u : ℂ => -2 * u) (-2) t := by
    simpa using (hasDerivAt_id t).const_mul (-2 : ℂ)
  have h2 := (h.cexp.const_mul ((x : ℂ) ^ 2)).const_add (1 - (x : ℂ) ^ 2)
  unfold w
  convert h2 using 1; ring

/-- Each τ_ℓ is a simple zero: the derivative there is 2(1 − z) ≠ 0. -/
theorem deriv_w_tau {x : ℝ} (h0 : 0 < x) (h1 : x < 1) (l : ℤ) :
    HasDerivAt (w x) (2 * (1 - (x : ℂ) ^ 2)) (tau x l) ∧ 2 * (1 - (x : ℂ) ^ 2) ≠ 0 := by
  have hx : (x : ℂ) ≠ 0 := by exact_mod_cast h0.ne'
  refine ⟨?_, ?_⟩
  · convert hasDerivAt_w x (tau x l) using 1
    rw [exp_neg_two_tau h0 h1]; field_simp
  · have : (1 - (x : ℂ) ^ 2) = ((1 - x ^ 2 : ℝ) : ℂ) := by push_cast; ring
    rw [this]
    have hz : (1 - x ^ 2 : ℝ) ≠ 0 := by nlinarith
    exact mul_ne_zero two_ne_zero (by exact_mod_cast hz)

/-- e^{2τ_ℓ} = z/(z − 1), the closed form used in step (vi). -/
lemma exp_two_tau {x : ℝ} (h0 : 0 < x) (h1 : x < 1) (l : ℤ) :
    Complex.exp (2 * tau x l) = (x : ℂ) ^ 2 / ((x : ℂ) ^ 2 - 1) := by
  have hx : (x : ℂ) ≠ 0 := by exact_mod_cast h0.ne'
  have hz : (x : ℂ) ^ 2 - 1 ≠ 0 := by
    have : ((x ^ 2 - 1 : ℝ) : ℂ) ≠ 0 := by exact_mod_cast (show x ^ 2 - 1 ≠ 0 by nlinarith)
    simpa using this
  have h1z : (1 - (x : ℂ) ^ 2) ≠ 0 := by intro h; apply hz; linear_combination -h
  rw [show 2 * tau x l = -(-2 * tau x l) by ring, Complex.exp_neg, exp_neg_two_tau h0 h1]
  field_simp
  ring

/-- 1 − e^{−2τ} vanishes exactly at τ = iπm: the branch points of (1 − e^{−2τ})^{β−1}. -/
theorem one_sub_exp_eq_zero_iff (t : ℂ) :
    1 - Complex.exp (-2 * t) = 0 ↔ ∃ m : ℤ, t = I * Real.pi * m := by
  constructor
  · intro h
    have he : Complex.exp (-2 * t) = Complex.exp 0 := by rw [Complex.exp_zero]; linear_combination -h
    obtain ⟨n, hn⟩ := Complex.exp_eq_exp_iff_exists_int.mp he
    exact ⟨-n, by push_cast; linear_combination (-1 / 2 : ℂ) * hn⟩
  · rintro ⟨m, rfl⟩
    have : -2 * (I * Real.pi * m) = ((-m : ℤ) : ℂ) * (2 * Real.pi * I) := by push_cast; ring
    rw [this, Complex.exp_int_mul_two_pi_mul_I]; ring

/-! ## 2. Which singularities are nearest (step (iii)) -/

lemma norm_tau_sq (x : ℝ) (l : ℤ) :
    ‖tau x l‖ ^ 2 = Phi x ^ 2 + (Real.pi * (l + 1 / 2)) ^ 2 := by
  rw [Complex.sq_norm, Complex.normSq_apply, tau_re, tau_im]; ring

/-- τ₀ and τ₋₁ have the same modulus. -/
lemma norm_tau_neg_one (x : ℝ) : ‖tau x (-1)‖ = ‖tau x 0‖ := by
  have h1 := norm_tau_sq x (-1)
  have h0 := norm_tau_sq x 0
  have : ‖tau x (-1)‖ ^ 2 = ‖tau x 0‖ ^ 2 := by rw [h1, h0]; push_cast; ring
  exact (sq_eq_sq₀ (norm_nonneg _) (norm_nonneg _)).mp this

/-- Every other τ_ℓ has modulus at least 3π/2. -/
lemma norm_tau_ge (x : ℝ) {l : ℤ} (h0 : l ≠ 0) (h1 : l ≠ -1) : 3 * Real.pi / 2 ≤ ‖tau x l‖ := by
  have hl : (3 / 2 : ℝ) ≤ |(l : ℝ) + 1 / 2| := by
    rcases le_or_gt 1 l with h | h
    · have : (1 : ℝ) ≤ l := by exact_mod_cast h
      rw [abs_of_pos (by linarith)]; linarith
    · have : l ≤ -2 := by omega
      have : (l : ℝ) ≤ -2 := by exact_mod_cast this
      rw [abs_of_neg (by linarith)]; linarith
  have hsq : (3 * Real.pi / 2) ^ 2 ≤ ‖tau x l‖ ^ 2 := by
    rw [norm_tau_sq]
    have h2 : (3 / 2 : ℝ) ^ 2 ≤ ((l : ℝ) + 1 / 2) ^ 2 := by
      rw [← sq_abs ((l : ℝ) + 1 / 2)]; exact pow_le_pow_left₀ (by norm_num) hl 2
    have : (3 * Real.pi / 2) ^ 2 ≤ (Real.pi * (l + 1 / 2)) ^ 2 := by
      rw [show (3 * Real.pi / 2) = Real.pi * (3 / 2) by ring, mul_pow, mul_pow]
      exact mul_le_mul_of_nonneg_left h2 (by positivity)
    nlinarith [sq_nonneg (Phi x)]
  exact (pow_le_pow_iff_left₀ (by positivity) (norm_nonneg _) two_ne_zero).mp hsq

/-- |τ₀| < π exactly when |Φ| < (√3/2)π, the hypothesis of the proposition. -/
theorem norm_tau0_lt_pi_iff (x : ℝ) : ‖tau x 0‖ < Real.pi ↔ |Phi x| < Real.sqrt 3 / 2 * Real.pi := by
  have hc : 0 ≤ Real.sqrt 3 / 2 * Real.pi := by positivity
  have h3 : (Real.sqrt 3 / 2 * Real.pi) ^ 2 = 3 / 4 * Real.pi ^ 2 := by
    rw [mul_pow, div_pow, Real.sq_sqrt (by norm_num)]; ring
  rw [← pow_lt_pow_iff_left₀ (norm_nonneg _) Real.pi_pos.le two_ne_zero, norm_tau_sq,
    ← pow_lt_pow_iff_left₀ (abs_nonneg _) hc two_ne_zero, sq_abs, h3]
  push_cast
  constructor <;> intro h <;> nlinarith

theorem norm_tau0_gt_pi_iff (x : ℝ) : Real.pi < ‖tau x 0‖ ↔ Real.sqrt 3 / 2 * Real.pi < |Phi x| := by
  have hc : 0 ≤ Real.sqrt 3 / 2 * Real.pi := by positivity
  have h3 : (Real.sqrt 3 / 2 * Real.pi) ^ 2 = 3 / 4 * Real.pi ^ 2 := by
    rw [mul_pow, div_pow, Real.sq_sqrt (by norm_num)]; ring
  rw [← pow_lt_pow_iff_left₀ Real.pi_pos.le (norm_nonneg _) two_ne_zero, norm_tau_sq,
    ← pow_lt_pow_iff_left₀ hc (abs_nonneg _) two_ne_zero, sq_abs, h3]
  push_cast
  constructor <;> intro h <;> nlinarith

/-- The singularities of H = τ^{1−β}G: the zeros τ_ℓ of 1 − z + z e^{−2τ}, and the branch points iπm, m ≠ 0, of
((1 − e^{−2τ})/τ)^{β−1}. -/
def Sing (x : ℝ) : Set ℂ := {σ | (∃ l : ℤ, σ = tau x l) ∨ ∃ m : ℤ, m ≠ 0 ∧ σ = I * Real.pi * m}

lemma norm_I_pi_int (m : ℤ) : ‖I * (Real.pi : ℂ) * m‖ = Real.pi * |(m : ℝ)| := by
  rw [norm_mul, norm_mul, Complex.norm_I, Complex.norm_real, Real.norm_eq_abs,
    abs_of_pos Real.pi_pos, Complex.norm_intCast]; ring

/-- If |Φ| < (√3/2)π, the singularities nearest to 0 are τ₀ and τ₋₁, at R = |τ₀| < π. -/
theorem nearest_inside (x : ℝ) (hP : |Phi x| < Real.sqrt 3 / 2 * Real.pi) :
    (∀ σ ∈ Sing x, ‖tau x 0‖ ≤ ‖σ‖) ∧
    (∀ σ ∈ Sing x, ‖σ‖ = ‖tau x 0‖ → σ = tau x 0 ∨ σ = tau x (-1)) := by
  have hR := (norm_tau0_lt_pi_iff x).mpr hP
  have hpi := Real.pi_pos
  have key : ∀ σ ∈ Sing x, σ ≠ tau x 0 → σ ≠ tau x (-1) → ‖tau x 0‖ < ‖σ‖ := by
    rintro σ (⟨l, rfl⟩ | ⟨m, hm, rfl⟩) h0 h1
    · have hl0 : l ≠ 0 := by rintro rfl; exact h0 rfl
      have hl1 : l ≠ -1 := by rintro rfl; exact h1 rfl
      have := norm_tau_ge x hl0 hl1
      linarith
    · rw [norm_I_pi_int]
      have : (1 : ℝ) ≤ |(m : ℝ)| := by
        rw [← Int.cast_abs]; exact_mod_cast Int.one_le_abs hm
      nlinarith
  refine ⟨fun σ hσ => ?_, fun σ hσ he => ?_⟩
  · by_cases h0 : σ = tau x 0
    · rw [h0]
    by_cases h1 : σ = tau x (-1)
    · rw [h1, norm_tau_neg_one]
    exact (key σ hσ h0 h1).le
  · by_contra hc
    push Not at hc
    exact absurd he (key σ hσ hc.1 hc.2).ne'

/-- If |Φ| > (√3/2)π, the nearest singularities are ±iπ, at R = π. -/
theorem nearest_outside (x : ℝ) (hP : Real.sqrt 3 / 2 * Real.pi < |Phi x|) :
    (∀ σ ∈ Sing x, Real.pi ≤ ‖σ‖) ∧
    (∀ σ ∈ Sing x, ‖σ‖ = Real.pi → σ = I * Real.pi ∨ σ = -(I * Real.pi)) := by
  have hR := (norm_tau0_gt_pi_iff x).mpr hP
  have hpi := Real.pi_pos
  have htau : ∀ l : ℤ, Real.pi < ‖tau x l‖ := by
    intro l
    by_cases h0 : l = 0
    · rw [h0]; exact hR
    by_cases h1 : l = -1
    · rw [h1, norm_tau_neg_one]; exact hR
    have := norm_tau_ge x h0 h1; linarith
  refine ⟨?_, ?_⟩
  · rintro σ (⟨l, rfl⟩ | ⟨m, hm, rfl⟩)
    · exact (htau l).le
    · rw [norm_I_pi_int]
      have : (1 : ℝ) ≤ |(m : ℝ)| := by
        rw [← Int.cast_abs]; exact_mod_cast Int.one_le_abs hm
      nlinarith
  · rintro σ (⟨l, rfl⟩ | ⟨m, hm, rfl⟩) he
    · exact absurd he (htau l).ne'
    · rw [norm_I_pi_int] at he
      have ha : |(m : ℝ)| = 1 := mul_left_cancel₀ hpi.ne' (he.trans (mul_one Real.pi).symm)
      have hm1 : |m| = 1 := by rw [← Int.cast_abs] at ha; exact_mod_cast ha
      rcases abs_eq (zero_le_one) |>.mp hm1 with h | h
      · left; rw [h]; simp
      · right; rw [h]; simp


/-! ## 3. The branch of H along the rays to τ₀ and τ₋₁ -/

/-- q(t) = (1 − e^{−2t})/t, with q(0) = 2: the slope of 1 − e^{−2t} at 0. -/
def q : ℂ → ℂ := dslope (fun t => 1 - Complex.exp (-2 * t)) 0

lemma hasDerivAt_one_sub_exp (t : ℂ) :
    HasDerivAt (fun t : ℂ => 1 - Complex.exp (-2 * t)) (2 * Complex.exp (-2 * t)) t := by
  have h : HasDerivAt (fun u : ℂ => -2 * u) (-2) t := by
    simpa using (hasDerivAt_id t).const_mul (-2 : ℂ)
  convert h.cexp.const_sub 1 using 1; ring

lemma q_of_ne {t : ℂ} (ht : t ≠ 0) : q t = (1 - Complex.exp (-2 * t)) / t := by
  rw [q, dslope_of_ne _ ht, slope_def_module]
  simp [div_eq_inv_mul]

lemma q_zero : q 0 = 2 := by
  rw [q, dslope_same, (hasDerivAt_one_sub_exp 0).deriv]; simp

lemma differentiable_q : Differentiable ℂ q := by
  have hd : Differentiable ℂ (fun t : ℂ => 1 - Complex.exp (-2 * t)) :=
    fun t => (hasDerivAt_one_sub_exp t).differentiableAt
  rw [← differentiableOn_univ] at hd ⊢
  exact (differentiableOn_dslope Filter.univ_mem).2 hd

/-- H = τ^{1−β}G with principal logarithms, α = (1 + s)/2, β = (2 + s)/2:
H(t) = exp((1 + s)t + (s/2) Log q(t) − α Log(1 − z + z e^{−2t})). -/
def Hg (x : ℝ) (s : ℂ) (t : ℂ) : ℂ :=
  Complex.exp ((1 + s) * t + s / 2 * Complex.log (q t) - (1 + s) / 2 * Complex.log (w x t))

/-- On τ > 0, Hg is τ^{1−β}G with the real logarithms of the positive factors (β − 1 = s/2, 2β − 1 = 1 + s). -/
theorem Hg_real {x : ℝ} (h0 : 0 < x) (h1 : x < 1) (s : ℂ) {t : ℝ} (ht : 0 < t) :
    Hg x s t = Complex.exp ((1 + s) * t + s / 2 * (Real.log (1 - Real.exp (-2 * t)) - Real.log t)
      - (1 + s) / 2 * Real.log (1 - x ^ 2 + x ^ 2 * Real.exp (-2 * t))) := by
  have he : Real.exp (-2 * t) < 1 := by rw [Real.exp_lt_one_iff]; linarith
  have hz : 0 < 1 - x ^ 2 := by nlinarith
  have hq : q t = (((1 - Real.exp (-2 * t)) / t : ℝ) : ℂ) := by
    rw [q_of_ne (by exact_mod_cast ht.ne')]; push_cast; rfl
  have hw : w x t = ((1 - x ^ 2 + x ^ 2 * Real.exp (-2 * t) : ℝ) : ℂ) := by
    simp only [w]; push_cast; rfl
  have hqp : 0 < (1 - Real.exp (-2 * t)) / t := div_pos (by linarith) ht
  have hwp : 0 < 1 - x ^ 2 + x ^ 2 * Real.exp (-2 * t) := by positivity
  rw [Hg, hq, hw, ← Complex.ofReal_log hqp.le, ← Complex.ofReal_log hwp.le,
    Real.log_div (by linarith) ht.ne']
  push_cast; ring_nf

/-- The half-plane facts along the ray u τ_ℓ, 0 < u < 1, ℓ ∈ {0, −1}: Im(1 − e^{−2uτ}) and Im(uτ) have the same
sign, and Im e^{−2uτ} ≠ 0. -/
lemma ray_signs (x : ℝ) {l : ℤ} (hl : l = 0 ∨ l = -1) {u : ℝ} (hu0 : 0 < u) (hu1 : u < 1) :
    0 < (1 - Complex.exp (-2 * ((u : ℂ) * tau x l))).im * ((u : ℂ) * tau x l).im ∧
      (Complex.exp (-2 * ((u : ℂ) * tau x l))).im ≠ 0 := by
  have hs : 0 < Real.sin (u * Real.pi) :=
    Real.sin_pos_of_pos_of_lt_pi (by have := Real.pi_pos; positivity) (by nlinarith [Real.pi_pos])
  have he := Real.exp_pos (-2 * u * Phi x)
  have hu : 0 < u * Real.pi := by have := Real.pi_pos; positivity
  rcases hl with rfl | rfl
  · have hE : (Complex.exp (-2 * ((u : ℂ) * tau x 0))).im =
        Real.exp (-2 * u * Phi x) * Real.sin (u * Real.pi) := by
      rw [Complex.exp_im]; congr 2 <;> simp [tau] <;> ring
    have hT : ((u : ℂ) * tau x 0).im = -(u * Real.pi / 2) := by simp [tau]; ring
    rw [Complex.sub_im, Complex.one_im, hE, hT]
    exact ⟨by nlinarith [mul_pos he hs], (mul_pos he hs).ne'⟩
  · have hE : (Complex.exp (-2 * ((u : ℂ) * tau x (-1)))).im =
        -(Real.exp (-2 * u * Phi x) * Real.sin (u * Real.pi)) := by
      rw [Complex.exp_im, ← mul_neg, ← Real.sin_neg]; congr 2 <;> simp [tau] <;> ring
    have hT : ((u : ℂ) * tau x (-1)).im = u * Real.pi / 2 := by simp [tau]; ring
    rw [Complex.sub_im, Complex.one_im, hE, hT]
    exact ⟨by nlinarith [mul_pos he hs], neg_ne_zero.2 (mul_pos he hs).ne'⟩

/-- A quotient of two numbers whose imaginary parts have the same sign is off (−∞, 0]. -/
lemma div_mem_slitPlane {a b : ℂ} (h : 0 < a.im * b.im) : a / b ∈ slitPlane := by
  have hb : b ≠ 0 := by rintro rfl; simp at h
  rw [mem_slitPlane_iff]
  by_contra hc
  push Not at hc
  obtain ⟨hre, him⟩ := hc
  have ha : a = a / b * b := by field_simp
  have : a.im = (a / b).re * b.im := by
    conv_lhs => rw [ha]
    rw [Complex.mul_im, him]; ring
  rw [this] at h
  nlinarith [mul_nonpos_of_nonpos_of_nonneg hre (sq_nonneg b.im)]

/-- For such a quotient the principal logarithm splits: Log(a/b) = Log a − Log b. -/
lemma log_div_of_im {a b : ℂ} (h : 0 < a.im * b.im) :
    Complex.log (a / b) = Complex.log a - Complex.log b := by
  have ha : a ≠ 0 := by rintro rfl; simp at h
  have hb : b ≠ 0 := by rintro rfl; simp at h
  have hbpi : b.arg ≠ Real.pi := by
    rw [Ne, arg_eq_pi_iff]; rintro ⟨-, h2⟩; rw [h2] at h; simp at h
  have hcond : a.arg + b⁻¹.arg ∈ Set.Ioc (-Real.pi) Real.pi := by
    rw [arg_inv]; simp only [hbpi, ↓reduceIte, Set.mem_Ioc]
    have := neg_pi_lt_arg a; have := arg_le_pi a; have := neg_pi_lt_arg b; have := arg_le_pi b
    rcases lt_or_gt_of_ne (show a.im ≠ 0 by rintro h0; rw [h0] at h; simp at h) with hai | hai
    · have hbi : b.im < 0 := by nlinarith
      have := arg_neg_iff.2 hai; have := arg_neg_iff.2 hbi
      constructor <;> linarith
    · have hbi : 0 < b.im := by nlinarith
      have := arg_nonneg_iff.2 hai.le; have := arg_nonneg_iff.2 hbi.le
      have hlt : b.arg < Real.pi := lt_of_le_of_ne (arg_le_pi b) hbpi
      constructor <;> linarith
  rw [div_eq_mul_inv, (log_mul_eq_add_log_iff ha (inv_ne_zero hb)).2 hcond, log_inv b hbpi,
    ← sub_eq_add_neg]

lemma tau_im_ne_zero (x : ℝ) (l : ℤ) : (tau x l).im ≠ 0 := by
  rw [tau_im]; intro h
  have h1 : (l : ℝ) + 1 / 2 = 0 := by
    rcases mul_eq_zero.1 (neg_eq_zero.1 h) with h | h
    · exact absurd h Real.pi_ne_zero
    · exact h
  have h2 : ((2 * l + 1 : ℤ) : ℝ) = 0 := by push_cast; linarith
  have h3 : (2 * l + 1 : ℤ) = 0 := by exact_mod_cast h2
  omega

lemma tau_ne_zero (x : ℝ) (l : ℤ) : tau x l ≠ 0 := fun h => tau_im_ne_zero x l (by rw [h]; simp)

lemma tau_arg_ne_pi (x : ℝ) (l : ℤ) : (tau x l).arg ≠ Real.pi := by
  rw [Ne, arg_eq_pi_iff]; exact fun h => tau_im_ne_zero x l h.2

/-- q(τ_ℓ) = (1/z)/τ_ℓ, since 1 − e^{−2τ_ℓ} = 1/z. -/
lemma q_tau {x : ℝ} (h0 : 0 < x) (h1 : x < 1) (l : ℤ) :
    q (tau x l) = (((x ^ 2)⁻¹ : ℝ) : ℂ) * (tau x l)⁻¹ := by
  have hx : (x : ℂ) ≠ 0 := by exact_mod_cast h0.ne'
  rw [q_of_ne (tau_ne_zero x l), exp_neg_two_tau h0 h1]
  push_cast; field_simp; ring

/-- q(uτ_ℓ) is off (−∞, 0] for 0 ≤ u ≤ 1, ℓ ∈ {0, −1}. -/
lemma q_ray_slit {x : ℝ} (h0 : 0 < x) (h1 : x < 1) {l : ℤ} (hl : l = 0 ∨ l = -1) {u : ℝ}
    (hu0 : 0 ≤ u) (hu1 : u ≤ 1) : q ((u : ℂ) * tau x l) ∈ slitPlane := by
  rcases hu0.eq_or_lt with rfl | hu0
  · rw [Complex.ofReal_zero, zero_mul, q_zero, mem_slitPlane_iff]; left; norm_num
  rcases hu1.eq_or_lt with rfl | hu1
  · rw [Complex.ofReal_one, one_mul, q_tau h0 h1, mem_slitPlane_iff]; right
    rw [Complex.im_ofReal_mul, Complex.inv_im]
    exact mul_ne_zero (inv_ne_zero (pow_pos h0 2).ne')
      (div_ne_zero (neg_ne_zero.2 (tau_im_ne_zero x l)) (normSq_pos.2 (tau_ne_zero x l)).ne')
  · have hne : (u : ℂ) * tau x l ≠ 0 := mul_ne_zero (by exact_mod_cast hu0.ne') (tau_ne_zero x l)
    rw [q_of_ne hne]; exact div_mem_slitPlane (ray_signs x hl hu0 hu1).1

/-- 1 − z + z e^{−2uτ_ℓ} is off (−∞, 0] for 0 ≤ u < 1, ℓ ∈ {0, −1}. -/
lemma w_ray_slit {x : ℝ} (h0 : 0 < x) {l : ℤ} (hl : l = 0 ∨ l = -1) {u : ℝ} (hu0 : 0 ≤ u)
    (hu1 : u < 1) : w x ((u : ℂ) * tau x l) ∈ slitPlane := by
  rcases hu0.eq_or_lt with rfl | hu0
  · rw [Complex.ofReal_zero, zero_mul, mem_slitPlane_iff]; left; simp [w]
  · rw [mem_slitPlane_iff]; right
    have hx2 : (x : ℂ) ^ 2 = ((x ^ 2 : ℝ) : ℂ) := by push_cast; ring
    have him : (w x ((u : ℂ) * tau x l)).im =
        x ^ 2 * (Complex.exp (-2 * ((u : ℂ) * tau x l))).im := by
      simp only [w, hx2, Complex.add_im, Complex.sub_im, Complex.one_im, Complex.ofReal_im,
        Complex.im_ofReal_mul]; ring
    rw [him]
    exact mul_ne_zero (pow_pos h0 2).ne' (ray_signs x hl hu0 hu1).2

lemma differentiableAt_Hg (x : ℝ) (s : ℂ) {t : ℂ} (hq : q t ∈ slitPlane) (hw : w x t ∈ slitPlane) :
    DifferentiableAt ℂ (Hg x s) t := by
  have dq : DifferentiableAt ℂ q t := differentiable_q t
  have dw : DifferentiableAt ℂ (w x) t := (hasDerivAt_w x t).differentiableAt
  exact ((((differentiableAt_id.const_mul (1 + s)).add ((dq.clog hq).const_mul (s / 2))).sub
    ((dw.clog hw).const_mul ((1 + s) / 2)))).cexp

/-- The open set where both logarithms in Hg are holomorphic. -/
def U (x : ℝ) : Set ℂ := {t | q t ∈ slitPlane ∧ w x t ∈ slitPlane}

/-- The branch of step (iii): Hg is holomorphic on the open set U; U contains τ > 0, where Hg is τ^{1−β}G with
real logarithms (`Hg_real`), and the segments [0, τ₀) and [0, τ₋₁); H(0) = 2^{β−1} = 2^{s/2}. So the
continuation of H from τ > 0 along either ray is Hg. -/
theorem branch {x : ℝ} (h0 : 0 < x) (h1 : x < 1) (s : ℂ) :
    IsOpen (U x) ∧ DifferentiableOn ℂ (Hg x s) (U x) ∧ (∀ t : ℝ, 0 < t → (t : ℂ) ∈ U x) ∧
      (∀ l : ℤ, (l = 0 ∨ l = -1) → ∀ u : ℝ, 0 ≤ u → u < 1 → (u : ℂ) * tau x l ∈ U x) ∧
      Hg x s 0 = (2 : ℂ) ^ (s / 2) := by
  have dw : Differentiable ℂ (w x) := fun t => (hasDerivAt_w x t).differentiableAt
  refine ⟨?_, fun t ht => (differentiableAt_Hg x s ht.1 ht.2).differentiableWithinAt, ?_, ?_, ?_⟩
  · exact (isOpen_slitPlane.preimage differentiable_q.continuous).inter
      (isOpen_slitPlane.preimage dw.continuous)
  · intro t ht
    have he : Real.exp (-2 * t) < 1 := by rw [Real.exp_lt_one_iff]; linarith
    have hz : 0 < 1 - x ^ 2 := by nlinarith
    constructor
    · rw [q_of_ne (by exact_mod_cast ht.ne')]
      have : (1 - Complex.exp (-2 * t)) / t = (((1 - Real.exp (-2 * t)) / t : ℝ) : ℂ) := by
        push_cast; rfl
      rw [this, ofReal_mem_slitPlane]; exact div_pos (by linarith) ht
    · have : w x t = ((1 - x ^ 2 + x ^ 2 * Real.exp (-2 * t) : ℝ) : ℂ) := by
        simp only [w]; push_cast; rfl
      rw [this, ofReal_mem_slitPlane]; positivity
  · intro l hl u hu0 hu1
    exact ⟨q_ray_slit h0 h1 hl hu0 hu1.le, w_ray_slit h0 hl hu0 hu1⟩
  · have hw0 : w x 0 = 1 := by simp [w]
    rw [Hg, q_zero, hw0, Complex.log_one, cpow_def_of_ne_zero two_ne_zero]; congr 1; ring

/-- Along the ray, Hg is the product of the principal branches of the factors of τ^{1−β}G, as
`solver/largeD_prop4/euler_late.py` continues them. -/
theorem Hg_ray (x : ℝ) {l : ℤ} (hl : l = 0 ∨ l = -1) (s : ℂ) {u : ℝ} (hu0 : 0 < u) (hu1 : u < 1) :
    Hg x s ((u : ℂ) * tau x l) = Complex.exp ((1 + s) * ((u : ℂ) * tau x l)
      + s / 2 * (Complex.log (1 - Complex.exp (-2 * ((u : ℂ) * tau x l)))
        - Complex.log ((u : ℂ) * tau x l))
      - (1 + s) / 2 * Complex.log (w x ((u : ℂ) * tau x l))) := by
  have hne : (u : ℂ) * tau x l ≠ 0 := mul_ne_zero (by exact_mod_cast hu0.ne') (tau_ne_zero x l)
  rw [Hg, q_of_ne hne, log_div_of_im (ray_signs x hl hu0 hu1).1]

/-- The closed form of h_ℓ: exp((1 + s)τ_ℓ − (s/2)(2 ln x + Log τ_ℓ) − α(ln(2(1 − z)) + Log(−τ_ℓ))). -/
def hcl (x : ℝ) (s : ℂ) (l : ℤ) : ℂ :=
  Complex.exp ((1 + s) * tau x l - s / 2 * (2 * (Real.log x : ℂ) + Complex.log (tau x l))
    - (1 + s) / 2 * ((Real.log (2 * (1 - x ^ 2)) : ℂ) + Complex.log (-tau x l)))

/-- Step (iii)'s constant: h_ℓ = lim_{u → 1⁻} H(uτ_ℓ)(1 − u)^α, with H continued along the ray, is `hcl`. -/
theorem h_limit {x : ℝ} (h0 : 0 < x) (h1 : x < 1) {l : ℤ} (hl : l = 0 ∨ l = -1) (s : ℂ) :
    Tendsto (fun u : ℝ => Hg x s ((u : ℂ) * tau x l) * (((1 - u : ℝ) : ℂ) ^ ((1 + s) / 2)))
      (𝓝[<] 1) (𝓝 (hcl x s l)) := by
  have hz : 0 < 1 - x ^ 2 := by nlinarith
  have hlin : HasDerivAt (fun u : ℝ => (u : ℂ) * tau x l) (tau x l) 1 := by
    simpa using (hasDerivAt_id (1 : ℝ)).ofReal_comp.mul_const (tau x l)
  have hw' : HasDerivAt (w x) (2 * (1 - (x : ℂ) ^ 2)) (((1 : ℝ) : ℂ) * tau x l) := by
    simpa using (deriv_w_tau h0 h1 l).1
  have hcomp := hw'.comp (1 : ℝ) hlin
  have hW : Tendsto (fun u : ℝ => w x ((u : ℂ) * tau x l) * (((1 - u)⁻¹ : ℝ) : ℂ)) (𝓝[<] 1)
      (𝓝 (-(2 * (1 - (x : ℂ) ^ 2) * tau x l))) := by
    have h := ((hasDerivAt_iff_tendsto_slope.1 hcomp).neg).mono_left
      (nhdsWithin_mono _ (fun u hu => Set.mem_compl_singleton_iff.2 (ne_of_lt hu)))
    refine h.congr' (eventually_nhdsWithin_of_forall fun u (hu : u < 1) => ?_)
    have hw1 : w x (((1 : ℝ) : ℂ) * tau x l) = 0 := by simpa using w_tau h0 h1 l
    have hu1 : (u : ℂ) - 1 ≠ 0 := by
      rw [sub_ne_zero]; exact_mod_cast (ne_of_lt hu)
    have hu2 : (1 : ℂ) - u ≠ 0 := by
      rw [sub_ne_zero]; exact_mod_cast (ne_of_lt hu).symm
    rw [slope_def_module, Function.comp_apply, Function.comp_apply, hw1, sub_zero,
      Complex.real_smul]
    push_cast
    field_simp
    ring
  have hslitL : -(2 * (1 - (x : ℂ) ^ 2) * tau x l) ∈ slitPlane := by
    rw [mem_slitPlane_iff]; right
    have : -(2 * (1 - (x : ℂ) ^ 2) * tau x l) = ((-(2 * (1 - x ^ 2)) : ℝ) : ℂ) * tau x l := by
      push_cast; ring
    rw [this, Complex.im_ofReal_mul]; exact mul_ne_zero (by linarith) (tau_im_ne_zero x l)
  have hL := (continuousAt_clog hslitL).tendsto.comp hW
  have hcr : Continuous (fun u : ℝ => (u : ℂ) * tau x l) := continuous_ofReal.mul continuous_const
  have hT : Tendsto (fun u : ℝ => (u : ℂ) * tau x l) (𝓝[<] 1) (𝓝 (tau x l)) := by
    simpa using (hcr.tendsto (1 : ℝ)).mono_left nhdsWithin_le_nhds
  have hqs : q (tau x l) ∈ slitPlane := by simpa using q_ray_slit h0 h1 hl zero_le_one le_rfl
  have hQ := (continuousAt_clog hqs).tendsto.comp ((differentiable_q.continuous.tendsto _).comp hT)
  have hF := ((hT.const_mul (1 + s)).add (hQ.const_mul (s / 2))).sub (hL.const_mul ((1 + s) / 2))
  have hE := (Complex.continuous_exp.tendsto _).comp hF
  have hlim : Complex.exp ((1 + s) * tau x l + s / 2 * Complex.log (q (tau x l))
      - (1 + s) / 2 * Complex.log (-(2 * (1 - (x : ℂ) ^ 2) * tau x l))) = hcl x s l := by
    rw [hcl, q_tau h0 h1, log_ofReal_mul (inv_pos.2 (pow_pos h0 2)) (inv_ne_zero (tau_ne_zero x l)),
      log_inv _ (tau_arg_ne_pi x l)]
    have : -(2 * (1 - (x : ℂ) ^ 2) * tau x l) = ((2 * (1 - x ^ 2) : ℝ) : ℂ) * (-tau x l) := by
      push_cast; ring
    rw [this, log_ofReal_mul (by linarith) (neg_ne_zero.2 (tau_ne_zero x l)), Real.log_inv,
      Real.log_pow]
    congr 1; push_cast; ring
  rw [← hlim]
  refine hE.congr' ?_
  filter_upwards [Ioo_mem_nhdsLT (show (0 : ℝ) < 1 by norm_num)] with u hu
  have hwne : w x ((u : ℂ) * tau x l) ≠ 0 := slitPlane_ne_zero (w_ray_slit h0 hl hu.1.le hu.2)
  have h1u : 0 < 1 - u := by linarith [hu.2]
  simp only [Function.comp_apply]
  rw [Hg, cpow_def_of_ne_zero (by exact_mod_cast h1u.ne'), ← Complex.exp_add,
    log_mul_ofReal _ (inv_pos.2 h1u) _ hwne, Real.log_inv, ← Complex.ofReal_log h1u.le]
  congr 1; push_cast; ring

/-! ## 4. The constants K_ℓ (step (vi)) -/

lemma log_neg_tau_zero (x : ℝ) : Complex.log (-tau x 0) = Complex.log (tau x 0) + Real.pi * I := by
  have him : (tau x 0).im < 0 := by rw [tau_im]; push_cast; linarith [Real.pi_pos]
  apply Complex.ext <;>
    simp [Complex.log_re, Complex.log_im, Complex.arg_neg_eq_arg_add_pi_of_im_neg him]

lemma log_neg_tau_neg_one (x : ℝ) :
    Complex.log (-tau x (-1)) = Complex.log (tau x (-1)) - Real.pi * I := by
  have him : 0 < (tau x (-1)).im := by rw [tau_im]; push_cast; linarith [Real.pi_pos]
  apply Complex.ext <;>
    simp [Complex.log_re, Complex.log_im, Complex.arg_neg_eq_arg_sub_pi_of_im_pos him]

/-- K_ℓ Γ(α)Γ(β) = e^{−(2ℓ+1)iπ(1+s)} 2^{−s−½}: for ℓ = 0 the K of eq:prop4, for ℓ = −1 its partner
K′ = e^{iπ(1+s)} 2^{−s−½}/(Γ(α)Γ(β)). -/
def Kc (s : ℂ) (l : ℤ) : ℂ := Complex.exp (-(2 * (l : ℂ) + 1) * (Real.pi * I) * (1 + s)) * (2 : ℂ) ^ (-s - 1 / 2)

/-- Step (vi): x 2^{1−β} h_ℓ τ_ℓ^{s+½} = K_ℓΓ(α)Γ(β) x²(1 − x²)^{−1−s} for ℓ ∈ {0, −1}, with principal powers
and 1 − β = −s/2. -/
theorem K_identity {x : ℝ} (h0 : 0 < x) (h1 : x < 1) {l : ℤ} (hl : l = 0 ∨ l = -1) (s : ℂ) :
    (x : ℂ) * (2 : ℂ) ^ (-s / 2) * hcl x s l * tau x l ^ (s + 1 / 2) =
      Kc s l * (x : ℂ) ^ 2 * (((1 - x ^ 2 : ℝ)) : ℂ) ^ (-1 - s) := by
  have hz : 0 < 1 - x ^ 2 := by nlinarith
  have ex : (x : ℂ) = Complex.exp (Real.log x) := by rw [← Complex.ofReal_exp, Real.exp_log h0]
  have l2 : Complex.log 2 = (Real.log 2 : ℂ) := by
    rw [Complex.ofReal_log zero_le_two]; norm_num
  have lz : Complex.log ((1 - x ^ 2 : ℝ) : ℂ) = (Real.log (1 - x ^ 2) : ℂ) := (Complex.ofReal_log hz.le).symm
  have lm : Real.log (2 * (1 - x ^ 2)) = Real.log 2 + Real.log (1 - x ^ 2) :=
    Real.log_mul two_ne_zero hz.ne'
  have hz0 : ((1 - x ^ 2 : ℝ) : ℂ) ≠ 0 := by exact_mod_cast hz.ne'
  rw [Kc, hcl, cpow_def_of_ne_zero two_ne_zero, cpow_def_of_ne_zero (tau_ne_zero x l), cpow_def_of_ne_zero hz0,
    cpow_def_of_ne_zero two_ne_zero, ex, ← Complex.exp_nat_mul, ← Complex.exp_add,
    ← Complex.exp_add, ← Complex.exp_add, ← Complex.exp_add, ← Complex.exp_add, ← Complex.exp_add, l2, lz, lm]
  congr 1
  rcases hl with rfl | rfl
  · rw [log_neg_tau_zero, tau_zero, Phi]; push_cast; ring
  · rw [log_neg_tau_neg_one, tau_neg_one, Phi]; push_cast; ring

/-- The ℓ-th Darboux term of step (vi), x 2^{1−β} h_ℓ τ_ℓ^{−k}, in the form of eq:prop4:
K_ℓΓ(α)Γ(β) x²(1 − x²)^{−1−s} τ_ℓ^{−(k+s+½)}. -/
theorem term_identity {x : ℝ} (h0 : 0 < x) (h1 : x < 1) {l : ℤ} (hl : l = 0 ∨ l = -1) (s k : ℂ) :
    (x : ℂ) * (2 : ℂ) ^ (-s / 2) * hcl x s l * tau x l ^ (-k) =
      Kc s l * (x : ℂ) ^ 2 * (((1 - x ^ 2 : ℝ)) : ℂ) ^ (-1 - s) * tau x l ^ (-(k + s + 1 / 2)) := by
  rw [← K_identity h0 h1 hl s, mul_assoc _ (tau x l ^ (s + 1 / 2)), ← cpow_add _ _ (tau_ne_zero x l)]
  congr 2; ring

/-! ## 5. The weight of the ℓ = −1 term -/

lemma tau_zero_conj (x : ℝ) : tau x 0 = (starRingEnd ℂ) (tau x (-1)) := by
  apply Complex.ext
  · rw [Complex.conj_re, tau_re, tau_re]
  · rw [Complex.conj_im, tau_im, tau_im]; push_cast; ring

lemma arg_tau_neg_one_mem (x : ℝ) : 0 < (tau x (-1)).arg ∧ (tau x (-1)).arg < Real.pi := by
  have him : 0 < (tau x (-1)).im := by rw [tau_im]; push_cast; linarith [Real.pi_pos]
  refine ⟨lt_of_le_of_ne (Complex.arg_nonneg_iff.2 him.le) fun h => ?_,
    lt_of_le_of_ne (Complex.arg_le_pi _) (tau_arg_ne_pi x (-1))⟩
  exact him.ne' (Complex.arg_eq_zero_iff.1 h.symm).2

lemma arg_tau_zero (x : ℝ) : (tau x 0).arg = -(tau x (-1)).arg := by
  rw [tau_zero_conj, Complex.arg_conj]; simp only [tau_arg_ne_pi x (-1), ↓reduceIte]

/-- The ℓ = −1 term of step (vi) relative to the ℓ = 0 term: the same for every k, and equal to
e^{−2 Im s (π − θ)} with θ = arg τ₋₁ ∈ (0, π). -/
theorem weight (x : ℝ) (s k : ℂ) (hk : k.im = 0) :
    ‖Kc s (-1) * tau x (-1) ^ (-(k + s + 1 / 2))‖ =
      Real.exp (-2 * s.im * (Real.pi - (tau x (-1)).arg)) * ‖Kc s 0 * tau x 0 ^ (-(k + s + 1 / 2))‖ := by
  rw [norm_mul, norm_mul, Kc, Kc, norm_mul, norm_mul, Complex.norm_exp, Complex.norm_exp,
    norm_cpow_of_ne_zero (tau_ne_zero x (-1)), norm_cpow_of_ne_zero (tau_ne_zero x 0), norm_tau_neg_one,
    arg_tau_zero]
  set N := ‖(2 : ℂ) ^ (-s - 1 / 2)‖
  set A := ‖tau x 0‖ ^ (-(k + s + 1 / 2)).re
  rw [div_eq_mul_inv A, div_eq_mul_inv A, ← Real.exp_neg, ← Real.exp_neg]
  have he : Real.exp ((-(2 * ((-1 : ℤ) : ℂ) + 1) * (Real.pi * I) * (1 + s)).re) *
      Real.exp (-((tau x (-1)).arg * (-(k + s + 1 / 2)).im)) =
      Real.exp (-2 * s.im * (Real.pi - (tau x (-1)).arg)) *
        (Real.exp ((-(2 * ((0 : ℤ) : ℂ) + 1) * (Real.pi * I) * (1 + s)).re) *
          Real.exp (-(-(tau x (-1)).arg * (-(k + s + 1 / 2)).im))) := by
    rw [← Real.exp_add, ← Real.exp_add, ← Real.exp_add]
    congr 1
    simp [Complex.mul_re, Complex.mul_im, hk]
    ring
  linear_combination (N * A) * he

/-- The ℓ = 0 term dominates (weight < 1) exactly when Im s = μω > 0. -/
theorem weight_lt_one_iff (x : ℝ) (s : ℂ) :
    Real.exp (-2 * s.im * (Real.pi - (tau x (-1)).arg)) < 1 ↔ 0 < s.im := by
  have hθ := (arg_tau_neg_one_mem x).2
  rw [Real.exp_lt_one_iff]
  constructor
  · intro h; by_contra h'; push Not at h'; nlinarith
  · intro h; nlinarith

/-! ## 6. The Gamma ratio of step (vi) -/

lemma Gamma_add_nat_succ (a : ℂ) (ha : ∀ m : ℕ, a + m ≠ 0) (n : ℕ) :
    Complex.Gamma (a + n + 1) = Complex.Gamma a * ∏ j ∈ Finset.range (n + 1), (a + j) := by
  induction n with
  | zero =>
    simp only [Nat.cast_zero, add_zero, zero_add, Finset.prod_range_one]
    rw [Complex.Gamma_add_one a (by simpa using ha 0)]; ring
  | succ n ih =>
    rw [Finset.prod_range_succ, ← mul_assoc, ← ih]
    have h1 : a + ((n + 1 : ℕ) : ℂ) + 1 = (a + n + 1) + 1 := by push_cast; ring
    have h2 : a + n + 1 ≠ 0 := by simpa [add_assoc] using ha (n + 1)
    rw [h1, Complex.Gamma_add_one _ h2]; push_cast; ring

/-- R_a(n) = Γ(a + n + 1)/(n! n^a), the ratio that tends to 1. -/
def R (a : ℂ) (n : ℕ) : ℂ := Complex.Gamma (a + n + 1) / ((n.factorial : ℂ) * (n : ℂ) ^ a)

lemma R_tendsto (a : ℂ) (ha : ∀ m : ℕ, a + m ≠ 0) : Tendsto (R a) atTop (𝓝 1) := by
  have hG : Complex.Gamma a ≠ 0 := Complex.Gamma_ne_zero fun m h => ha m (by rw [h]; ring)
  have h := (tendsto_const_nhds (x := Complex.Gamma a)).div (Complex.GammaSeq_tendsto_Gamma a) hG
  rw [div_self hG] at h
  refine h.congr' ?_
  filter_upwards [eventually_ne_atTop 0] with n hn
  have hP : ∏ j ∈ Finset.range (n + 1), (a + j) ≠ 0 := Finset.prod_ne_zero_iff.2 fun j _ => ha j
  have hn' : (n : ℂ) ≠ 0 := by exact_mod_cast hn
  have hpow : (n : ℂ) ^ a ≠ 0 := by rw [Ne, cpow_eq_zero_iff]; exact fun h => hn' h.1
  have hf : (n.factorial : ℂ) ≠ 0 := by exact_mod_cast n.factorial_ne_zero
  rw [Pi.div_apply, R, Complex.GammaSeq, Gamma_add_nat_succ a ha]
  field_simp

lemma add_nat_ne_zero {a : ℂ} (ha : a.im ≠ 0) (m : ℕ) : a + m ≠ 0 := fun h => ha (by
  simpa using congrArg Complex.im h)

/-- Step (vi): Γ(k + α)Γ(k + β)/Γ(k + 1) = Γ(k + s + ½)(1 + o(1)) with k = n + 1, for Im s ≠ 0
(the rate O(1/k) of the paper is not proved here). -/
theorem gamma_ratio (s : ℂ) (hs : s.im ≠ 0) :
    Tendsto (fun n : ℕ => Complex.Gamma ((1 + s) / 2 + n + 1) * Complex.Gamma ((2 + s) / 2 + n + 1) /
      (Complex.Gamma ((n : ℂ) + 2) * Complex.Gamma ((s + 1 / 2) + n + 1))) atTop (𝓝 1) := by
  have hα : ((1 + s) / 2).im ≠ 0 := by simpa using hs
  have hβ : ((2 + s) / 2).im ≠ 0 := by simpa using hs
  have hγ : (s + 1 / 2).im ≠ 0 := by simpa using hs
  have h := (((R_tendsto _ (add_nat_ne_zero hα)).mul (R_tendsto _ (add_nat_ne_zero hβ))).div
    (R_tendsto _ (add_nat_ne_zero hγ)) one_ne_zero).mul (tendsto_natCast_div_add_atTop (1 : ℂ))
  simp only [mul_one, div_one] at h
  refine h.congr' ?_
  filter_upwards [eventually_ne_atTop 0] with n hn
  have hn' : (n : ℂ) ≠ 0 := by exact_mod_cast hn
  have hpow : ∀ b : ℂ, (n : ℂ) ^ b ≠ 0 := fun b => by
    rw [Ne, cpow_eq_zero_iff]; exact fun h => hn' h.1
  have hf : (n.factorial : ℂ) ≠ 0 := by exact_mod_cast n.factorial_ne_zero
  have hn1 : (n : ℂ) + 1 ≠ 0 := by exact_mod_cast n.succ_ne_zero
  have hGγ : Complex.Gamma ((s + 1 / 2) + n + 1) ≠ 0 := by
    rw [add_assoc]; exact Complex.Gamma_ne_zero fun m h => add_nat_ne_zero hγ (n + 1 + m) (by
      rw [← add_assoc] at h; push_cast; linear_combination h)
  have h2 : Complex.Gamma ((n : ℂ) + 2) = ((n : ℂ) + 1) * n.factorial := by
    have := Complex.Gamma_nat_eq_factorial (n + 1)
    rw [show ((n : ℂ) + 2) = ((n + 1 : ℕ) : ℂ) + 1 by push_cast; ring, this, Nat.factorial_succ]
    push_cast; ring
  have hc : (n : ℂ) ^ ((1 + s) / 2) * (n : ℂ) ^ ((2 + s) / 2) = (n : ℂ) ^ (s + 1 / 2) * n := by
    rw [← cpow_add _ _ hn', show (1 + s) / 2 + (2 + s) / 2 = (s + 1 / 2) + 1 by ring,
      cpow_add _ _ hn', cpow_one]
  have hpa0 := hpow ((1 + s) / 2)
  have hpc0 := hpow (s + 1 / 2)
  rw [Pi.div_apply, R, R, R, h2]
  generalize (n : ℂ) ^ ((1 + s) / 2) = pa at hc hpa0 ⊢
  generalize (n : ℂ) ^ ((2 + s) / 2) = pb at hc ⊢
  generalize (n : ℂ) ^ (s + 1 / 2) = pc at hc hpc0 ⊢
  generalize Complex.Gamma ((1 + s) / 2 + n + 1) = GA
  generalize Complex.Gamma ((2 + s) / 2 + n + 1) = GB
  generalize Complex.Gamma ((s + 1 / 2) + n + 1) = GC at hGγ ⊢
  have hpb : pb = pc * n / pa := by field_simp; linear_combination hc
  subst hpb
  field_simp

/-! ## 7. Lemma product -/

/-- g(k) = k!(k + 1)^p/ρ^k: exact factorial growth up to the power (k + 1)^p. -/
def gfac (ρ p : ℝ) (k : ℕ) : ℝ := (k.factorial : ℝ) * ((k : ℝ) + 1) ^ p / ρ ^ k

/-- k·j!(k − j)! ≤ j·k! for 1 ≤ j ≤ k, i.e. 1/C(k, j) ≤ j/k. -/
lemma fact_ratio {j k : ℕ} (hj : 1 ≤ j) (hjk : j ≤ k) :
    (k : ℝ) * ((j.factorial : ℝ) * ((k - j).factorial : ℝ)) ≤ j * k.factorial := by
  obtain ⟨k', rfl⟩ : ∃ k', k = k' + 1 := ⟨k - 1, by omega⟩
  obtain ⟨j', rfl⟩ : ∃ j', j = j' + 1 := ⟨j - 1, by omega⟩
  have h1 := Nat.add_one_mul_choose_eq k' j'
  have h2 : 1 ≤ k'.choose j' := Nat.choose_pos (by omega)
  have h3 := Nat.choose_mul_factorial_mul_factorial hjk
  have hN : (k' + 1) * ((j' + 1).factorial * (k' + 1 - (j' + 1)).factorial) ≤
      (j' + 1) * (k' + 1).factorial := by
    calc (k' + 1) * ((j' + 1).factorial * (k' + 1 - (j' + 1)).factorial)
        ≤ (k' + 1) * k'.choose j' * ((j' + 1).factorial * (k' + 1 - (j' + 1)).factorial) := by
          gcongr; exact Nat.le_mul_of_pos_right _ h2
      _ = (j' + 1) * (k' + 1).factorial := by rw [h1, ← h3]; ring
  exact_mod_cast hN

/-- ((k − j + 1)/(k + 1))^p ≤ (j + 1)^|p| for j ≤ k, in product form. -/
lemma pow_ratio (p : ℝ) {j k : ℕ} (hjk : j ≤ k) :
    (((k - j : ℕ) : ℝ) + 1) ^ p ≤ ((j : ℝ) + 1) ^ |p| * ((k : ℝ) + 1) ^ p := by
  have hc : ((k - j : ℕ) : ℝ) = k - j := Nat.cast_sub hjk
  have hjr : (j : ℝ) ≤ k := by exact_mod_cast hjk
  have hj0 : (0 : ℝ) ≤ j := Nat.cast_nonneg j
  have hu : (0 : ℝ) < ((k - j : ℕ) : ℝ) + 1 := by positivity
  have huv : ((k - j : ℕ) : ℝ) + 1 ≤ (k : ℝ) + 1 := by rw [hc]; linarith
  rcases le_or_gt 0 p with hp | hp
  · have h1 : 1 ≤ ((j : ℝ) + 1) ^ |p| := Real.one_le_rpow (by linarith) (abs_nonneg p)
    calc (((k - j : ℕ) : ℝ) + 1) ^ p ≤ ((k : ℝ) + 1) ^ p := Real.rpow_le_rpow hu.le huv hp
      _ ≤ ((j : ℝ) + 1) ^ |p| * ((k : ℝ) + 1) ^ p :=
        le_mul_of_one_le_left (Real.rpow_nonneg (by linarith) _) h1
  · have hv : (0 : ℝ) < ((k : ℝ) + 1) / ((j : ℝ) + 1) := by positivity
    have hle : ((k : ℝ) + 1) / ((j : ℝ) + 1) ≤ ((k - j : ℕ) : ℝ) + 1 := by
      rw [div_le_iff₀ (by linarith), hc]; nlinarith
    calc (((k - j : ℕ) : ℝ) + 1) ^ p ≤ (((k : ℝ) + 1) / ((j : ℝ) + 1)) ^ p :=
          Real.rpow_le_rpow_of_nonpos hv hle hp.le
      _ = ((j : ℝ) + 1) ^ |p| * ((k : ℝ) + 1) ^ p := by
        rw [Real.div_rpow (by linarith) (by linarith), abs_of_neg hp, Real.rpow_neg (by linarith),
          div_eq_mul_inv, mul_comm]

lemma pow_le_nat (p : ℝ) (j : ℕ) : ((j : ℝ) + 1) ^ |p| * j ≤ ((j : ℝ) + 1) ^ (⌈|p|⌉₊ + 1) := by
  have h1 : (1 : ℝ) ≤ (j : ℝ) + 1 := by linarith [(Nat.cast_nonneg j : (0 : ℝ) ≤ j)]
  have h2 : ((j : ℝ) + 1) ^ |p| ≤ ((j : ℝ) + 1) ^ ⌈|p|⌉₊ := by
    rw [← Real.rpow_natCast]; exact Real.rpow_le_rpow_of_exponent_le h1 (Nat.le_ceil _)
  rw [pow_succ]
  exact mul_le_mul h2 (by linarith) (Nat.cast_nonneg j) (by positivity)

/-- The bound of Lemma product, from the upper bound |a_k| ≤ C g(k) alone: with g(k) = k!(k + 1)^p/ρ_A^k and
|b_j| ≤ D j!/ρ^j, ρ_A < ρ, (AB)_k = b₀a_k + O(g(k)/k). -/
theorem product_bound {a b : ℕ → ℂ} {ρA ρ p C D : ℝ} (hρA : 0 < ρA) (hρ : ρA < ρ)
    (ha : ∀ k, ‖a k‖ ≤ C * gfac ρA p k) (hb : ∀ j, ‖b j‖ ≤ D * j.factorial / ρ ^ j) :
    ∃ E : ℝ, 0 ≤ E ∧ ∀ k : ℕ, 1 ≤ k →
      ‖(∑ j ∈ Finset.range (k + 1), b j * a (k - j)) - b 0 * a k‖ ≤ E * gfac ρA p k / k := by
  have hρ0 : 0 < ρ := hρA.trans hρ
  set q := ρA / ρ with hq_def
  have hq0 : 0 < q := div_pos hρA hρ0
  have hq1 : q < 1 := (div_lt_one hρ0).2 hρ
  set N := ⌈|p|⌉₊ + 1
  set f : ℕ → ℝ := fun j => ((j : ℝ) + 1) ^ N * q ^ j with hf_def
  have hf0 : ∀ j, 0 ≤ f j := fun j => by positivity
  have hsum : Summable f := by
    have h := (summable_nat_add_iff 1).2 (summable_pow_mul_geometric_of_norm_lt_one N (r := q)
      (by rw [Real.norm_eq_abs, abs_of_pos hq0]; exact hq1))
    refine (h.mul_left q⁻¹).congr fun j => ?_
    simp only [hf_def]; push_cast; field_simp; ring
  have hg0 : gfac ρA p 0 = 1 := by simp [gfac]
  have hC : 0 ≤ C := by have := ha 0; rw [hg0] at this; linarith [norm_nonneg (a 0)]
  have hD : 0 ≤ D := by have := hb 0; simp at this; linarith [norm_nonneg (b 0)]
  have hS0 : 0 ≤ ∑' j, f j := tsum_nonneg hf0
  refine ⟨D * C * ∑' j, f j, by positivity, fun k hk => ?_⟩
  have hk0 : (0 : ℝ) < k := by exact_mod_cast hk
  have hgk : 0 ≤ gfac ρA p k := by unfold gfac; positivity
  rw [Finset.sum_range_succ', Nat.sub_zero, add_sub_cancel_right]
  have hterm : ∀ i ∈ Finset.range k,
      ‖b (i + 1) * a (k - (i + 1))‖ ≤ D * C * f (i + 1) * gfac ρA p k / k := by
    intro i hi
    have hjk : i + 1 ≤ k := Finset.mem_range.1 hi
    set j := i + 1 with hj
    have hfr := fact_ratio (j := j) (k := k) (by omega) hjk
    have hpr := pow_ratio p hjk
    have hpn := pow_le_nat p j
    set X := (((k - j : ℕ) : ℝ) + 1) ^ p with hX
    set Y := ((k : ℝ) + 1) ^ p with hY
    have hX0 : 0 ≤ X := Real.rpow_nonneg (by positivity) _
    have hY0 : 0 ≤ Y := Real.rpow_nonneg (by positivity) _
    have hjf : (0 : ℝ) ≤ (j.factorial : ℝ) * ((k - j).factorial : ℝ) := by positivity
    have key : (k : ℝ) * ((j.factorial : ℝ) * ((k - j).factorial : ℝ) * X) ≤
        ((j : ℝ) + 1) ^ N * ((k.factorial : ℝ) * Y) := by
      calc (k : ℝ) * ((j.factorial : ℝ) * ((k - j).factorial : ℝ) * X)
          = ((k : ℝ) * ((j.factorial : ℝ) * ((k - j).factorial : ℝ))) * X := by ring
        _ ≤ ((j : ℝ) * k.factorial) * X := mul_le_mul_of_nonneg_right hfr hX0
        _ ≤ ((j : ℝ) * k.factorial) * (((j : ℝ) + 1) ^ |p| * Y) :=
          mul_le_mul_of_nonneg_left hpr (by positivity)
        _ = (((j : ℝ) + 1) ^ |p| * j) * ((k.factorial : ℝ) * Y) := by ring
        _ ≤ ((j : ℝ) + 1) ^ N * ((k.factorial : ℝ) * Y) :=
          mul_le_mul_of_nonneg_right hpn (by positivity)
    have hpow : ρA ^ k = ρA ^ j * ρA ^ (k - j) := by rw [← pow_add, Nat.add_sub_cancel' hjk]
    set T := D * C / (ρ ^ j * ρA ^ (k - j) * k) with hT
    have hT0 : 0 ≤ T := by positivity
    have e1 : (D * j.factorial / ρ ^ j) * (C * gfac ρA p (k - j)) =
        T * ((k : ℝ) * ((j.factorial : ℝ) * ((k - j).factorial : ℝ) * X)) := by
      rw [hT, gfac, ← hX]; field_simp
    have e2 : D * C * f j * gfac ρA p k / k = T * (((j : ℝ) + 1) ^ N * ((k.factorial : ℝ) * Y)) := by
      rw [hT, gfac, ← hY, hpow, hf_def, hq_def]; beta_reduce; rw [div_pow]; field_simp
    calc ‖b j * a (k - j)‖ = ‖b j‖ * ‖a (k - j)‖ := norm_mul _ _
      _ ≤ (D * j.factorial / ρ ^ j) * (C * gfac ρA p (k - j)) :=
        mul_le_mul (hb j) (ha (k - j)) (norm_nonneg _) (by positivity)
      _ = T * ((k : ℝ) * ((j.factorial : ℝ) * ((k - j).factorial : ℝ) * X)) := e1
      _ ≤ T * (((j : ℝ) + 1) ^ N * ((k.factorial : ℝ) * Y)) := mul_le_mul_of_nonneg_left key hT0
      _ = D * C * f j * gfac ρA p k / k := e2.symm
  have hS : ∑ i ∈ Finset.range k, f (i + 1) ≤ ∑' j, f j := by
    have h1 : ∑ i ∈ Finset.range k, f (i + 1) ≤ ∑ i ∈ Finset.range (k + 1), f i := by
      rw [Finset.sum_range_succ' f k]; linarith [hf0 0]
    exact h1.trans (hsum.sum_le_tsum _ fun i _ => hf0 i)
  have hA : 0 ≤ D * C * gfac ρA p k / k := by positivity
  calc ‖∑ i ∈ Finset.range k, b (i + 1) * a (k - (i + 1))‖
      ≤ ∑ i ∈ Finset.range k, ‖b (i + 1) * a (k - (i + 1))‖ := norm_sum_le _ _
    _ ≤ ∑ i ∈ Finset.range k, D * C * f (i + 1) * gfac ρA p k / k := Finset.sum_le_sum hterm
    _ = (D * C * gfac ρA p k / k) * ∑ i ∈ Finset.range k, f (i + 1) := by
      rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun i _ => by ring
    _ ≤ (D * C * gfac ρA p k / k) * ∑' j, f j := mul_le_mul_of_nonneg_left hS hA
    _ = D * C * (∑' j, f j) * gfac ρA p k / k := by ring

/-- Lemma product: if c g(k) ≤ |a_k| ≤ C g(k) with g(k) = k!(k + 1)^p/ρ_A^k and |b_j| ≤ D j!/ρ^j with ρ_A < ρ,
then (AB)_k = b₀a_k + O(|a_k|/k). -/
theorem product_lemma {a b : ℕ → ℂ} {ρA ρ p c C D : ℝ} (hρA : 0 < ρA) (hρ : ρA < ρ) (hc : 0 < c)
    (ha : ∀ k, c * gfac ρA p k ≤ ‖a k‖ ∧ ‖a k‖ ≤ C * gfac ρA p k)
    (hb : ∀ j, ‖b j‖ ≤ D * j.factorial / ρ ^ j) :
    ∃ E : ℝ, ∀ k : ℕ, 1 ≤ k →
      ‖(∑ j ∈ Finset.range (k + 1), b j * a (k - j)) - b 0 * a k‖ ≤ E * ‖a k‖ / k := by
  obtain ⟨E, hE0, hE⟩ := product_bound hρA hρ (fun k => (ha k).2) hb
  refine ⟨E / c, fun k hk => (hE k hk).trans ?_⟩
  have e : E * gfac ρA p k / k = E / c * (c * gfac ρA p k) / k := by field_simp
  rw [e]
  have hk0 : (0 : ℝ) ≤ k := Nat.cast_nonneg k
  gcongr
  exact (ha k).1

/-- Control: with equal radii (A = B = Σ k! εᵏ) the conclusion of Lemma product fails. -/
theorem control_product :
    ¬ ∃ E : ℝ, ∀ k : ℕ, 1 ≤ k →
      ‖(∑ j ∈ Finset.range (k + 1), ((j.factorial : ℂ) * ((k - j).factorial : ℂ))) -
        1 * (k.factorial : ℂ)‖ ≤ E * ‖(k.factorial : ℂ)‖ / k := by
  rintro ⟨E, hE⟩
  set k := ⌈E⌉₊ + 1
  have hk := hE k (by omega)
  have hsum : (∑ j ∈ Finset.range (k + 1), ((j.factorial : ℂ) * ((k - j).factorial : ℂ))) -
      1 * (k.factorial : ℂ) = (((∑ j ∈ Finset.range k, (j + 1).factorial * (k - (j + 1)).factorial : ℕ)) : ℂ) := by
    rw [Finset.sum_range_succ']; push_cast; simp
  rw [hsum, Complex.norm_natCast, Complex.norm_natCast] at hk
  have hlast : k.factorial ≤ ∑ j ∈ Finset.range k, (j + 1).factorial * (k - (j + 1)).factorial := by
    have hmem : k - 1 ∈ Finset.range k := Finset.mem_range.2 (by omega)
    have := Finset.single_le_sum (f := fun j => (j + 1).factorial * (k - (j + 1)).factorial)
      (fun _ _ => Nat.zero_le _) hmem
    rwa [show k - 1 + 1 = k by omega, Nat.sub_self, Nat.factorial_zero, mul_one] at this
  have hkE : E < k := by have := Nat.le_ceil E; push_cast [k]; linarith
  have hk0 : (0 : ℝ) < k := by positivity
  have hf : (0 : ℝ) < k.factorial := by exact_mod_cast k.factorial_pos
  have h1 : (k.factorial : ℝ) ≤ E * k.factorial / k := by
    calc (k.factorial : ℝ) ≤ ((∑ j ∈ Finset.range k, (j + 1).factorial * (k - (j + 1)).factorial : ℕ) : ℝ) := by
          exact_mod_cast hlast
      _ ≤ E * k.factorial / k := hk
  rw [le_div_iff₀ hk0] at h1
  nlinarith

/-! ## 8. The x-interval of the hypothesis |Φ| < (√3/2)π -/

/-- |Φ| < (√3/2)π ⟺ 1/(1 + e^{√3π}) < x² < 1/(1 + e^{−√3π}). -/
theorem abs_Phi_lt_iff {x : ℝ} (h0 : 0 < x) (h1 : x < 1) :
    |Phi x| < Real.sqrt 3 / 2 * Real.pi ↔
      1 / (1 + Real.exp (Real.sqrt 3 * Real.pi)) < x ^ 2 ∧
        x ^ 2 < 1 / (1 + Real.exp (-(Real.sqrt 3 * Real.pi))) := by
  have hz : 0 < 1 - x ^ 2 := by nlinarith
  set E := Real.exp (Real.sqrt 3 * Real.pi) with hE_def
  have hE : 0 < E := Real.exp_pos _
  have key : |Phi x| < Real.sqrt 3 / 2 * Real.pi ↔
      Real.exp (-(Real.sqrt 3 * Real.pi)) < Real.exp (2 * Phi x) ∧ Real.exp (2 * Phi x) < E := by
    rw [abs_lt, hE_def, Real.exp_lt_exp, Real.exp_lt_exp]
    constructor <;> rintro ⟨a, b⟩ <;> constructor <;> linarith
  have h2 : 1 / (1 + E⁻¹) = E / (E + 1) := by field_simp
  rw [key, exp_two_Phi h0 h1, Real.exp_neg, ← hE_def, h2, lt_div_iff₀ hz, div_lt_iff₀ hz,
    div_lt_iff₀ (by positivity), lt_div_iff₀ (by positivity), inv_mul_lt_iff₀ hE]
  constructor <;> rintro ⟨a, b⟩ <;> constructor <;> nlinarith

/-- x₋ = (1 + e^{√3π})^{−1/2} and x₊ = (1 + e^{−√3π})^{−1/2}. -/
def xm : ℝ := Real.sqrt (1 / (1 + Real.exp (Real.sqrt 3 * Real.pi)))

def xp : ℝ := Real.sqrt (1 / (1 + Real.exp (-(Real.sqrt 3 * Real.pi))))

/-- The hypothesis of Proposition 4 is x₋ < x < x₊. -/
theorem abs_Phi_lt_iff' {x : ℝ} (h0 : 0 < x) (h1 : x < 1) :
    |Phi x| < Real.sqrt 3 / 2 * Real.pi ↔ xm < x ∧ x < xp := by
  rw [abs_Phi_lt_iff h0 h1, xm, xp, Real.sqrt_lt' h0, Real.lt_sqrt h0.le]

lemma exp_sqrt3_pi_bounds : 230 < Real.exp (Real.sqrt 3 * Real.pi) ∧
    Real.exp (Real.sqrt 3 * Real.pi) < 231 := by
  have hs1 : (1.732 : ℝ) < Real.sqrt 3 := by rw [Real.lt_sqrt (by norm_num)]; norm_num
  have hs2 : Real.sqrt 3 < 1.7321 := by rw [Real.sqrt_lt' (by norm_num)]; norm_num
  have hp1 := Real.pi_gt_d6
  have hp2 := Real.pi_lt_d6
  have hL1 : (5.441 : ℝ) < Real.sqrt 3 * Real.pi := by nlinarith
  have hL2 : Real.sqrt 3 * Real.pi < 5.4416 := by nlinarith
  have he1 := Real.exp_one_gt_d9
  have he2 := Real.exp_one_lt_d9
  have h5 : Real.exp 5 = Real.exp 1 ^ 5 := by rw [← Real.exp_nat_mul]; norm_num
  have h5lo : (148.41 : ℝ) < Real.exp 5 := by
    rw [h5]; calc (148.41 : ℝ) < 2.7182818283 ^ 5 := by norm_num
      _ < Real.exp 1 ^ 5 := by gcongr
  have h5hi : Real.exp 5 < 148.42 := by
    rw [h5]; calc Real.exp 1 ^ 5 < 2.7182818286 ^ 5 := by gcongr
      _ < 148.42 := by norm_num
  have ha := Real.exp_bound (x := 0.441) (by rw [abs_of_pos (by norm_num)]; norm_num) (n := 5) (by norm_num)
  have hb := Real.exp_bound (x := 0.4416) (by rw [abs_of_pos (by norm_num)]; norm_num) (n := 5) (by norm_num)
  norm_num [Finset.sum_range_succ, Nat.factorial] at ha hb
  have ha' := (abs_sub_le_iff.1 ha).2
  have hb' := (abs_sub_le_iff.1 hb).1
  have elo : Real.exp 5.441 = Real.exp 5 * Real.exp 0.441 := by rw [← Real.exp_add]; norm_num
  have ehi : Real.exp 5.4416 = Real.exp 5 * Real.exp 0.4416 := by rw [← Real.exp_add]; norm_num
  constructor
  · calc (230 : ℝ) < Real.exp 5 * Real.exp 0.441 := by nlinarith [Real.exp_pos 0.441]
      _ = Real.exp 5.441 := elo.symm
      _ < _ := Real.exp_lt_exp.2 hL1
  · calc Real.exp (Real.sqrt 3 * Real.pi) < Real.exp 5.4416 := Real.exp_lt_exp.2 hL2
      _ = Real.exp 5 * Real.exp 0.4416 := ehi
      _ < 231 := by nlinarith [Real.exp_pos 5, Real.exp_pos 0.4416]

/-- 0.0656 < x₋ < 0.0658 and 0.9978 < x₊ < 0.9979: the hypothesis is not 0.066 < x < 0.998. -/
theorem xm_xp_bounds : 0.0656 < xm ∧ xm < 0.0658 ∧ 0.9978 < xp ∧ xp < 0.9979 := by
  obtain ⟨hE1, hE2⟩ := exp_sqrt3_pi_bounds
  have h2 : 1 / (1 + Real.exp (-(Real.sqrt 3 * Real.pi))) =
      Real.exp (Real.sqrt 3 * Real.pi) / (Real.exp (Real.sqrt 3 * Real.pi) + 1) := by
    rw [Real.exp_neg]; field_simp
  set E := Real.exp (Real.sqrt 3 * Real.pi)
  have hE : 0 < E := Real.exp_pos _
  rw [xm, xp, h2, Real.lt_sqrt (by norm_num), Real.sqrt_lt' (by norm_num), Real.lt_sqrt (by norm_num),
    Real.sqrt_lt' (by norm_num), lt_div_iff₀ (by positivity), div_lt_iff₀ (by positivity),
    lt_div_iff₀ (by positivity), div_lt_iff₀ (by positivity)]
  refine ⟨?_, ?_, ?_, ?_⟩ <;> nlinarith

/-- Control: "|Φ| < (√3/2)π, equivalently 0.066 < x < 0.998" is false at x = 0.0659. -/
theorem control_interval :
    ¬ ∀ x : ℝ, 0 < x → x < 1 → (|Phi x| < Real.sqrt 3 / 2 * Real.pi ↔ 0.066 < x ∧ x < 0.998) := by
  intro h
  have hx := (h 0.0659 (by norm_num) (by norm_num)).1
  obtain ⟨hm1, hm2, hp1, hp2⟩ := xm_xp_bounds
  have := (hx ((abs_Phi_lt_iff' (by norm_num) (by norm_num)).2 ⟨by linarith, by linarith⟩)).1
  norm_num at this

/-! ## 9. Controls and the gap in eq:prop4 -/

lemma Kc_ne_zero (s : ℂ) (l : ℤ) : Kc s l ≠ 0 :=
  mul_ne_zero (Complex.exp_ne_zero _) (by rw [Ne, cpow_eq_zero_iff]; exact fun h => two_ne_zero h.1)

lemma tau_cpow_ne_zero (x : ℝ) (l : ℤ) (w : ℂ) : tau x l ^ w ≠ 0 := by
  rw [Ne, cpow_eq_zero_iff]; exact fun h => tau_ne_zero x l h.1

/-- The ℓ = −1 term is not O(1/k) relative to the ℓ = 0 term, so eq:prop4's (1 + O(1/k)) needs both terms. -/
theorem neg_one_term_not_small (x : ℝ) (s : ℂ) :
    ¬ ∃ E : ℝ, ∀ k : ℕ, 1 ≤ k → ‖Kc s (-1) * tau x (-1) ^ (-((k : ℂ) + s + 1 / 2))‖ ≤
      E * ‖Kc s 0 * tau x 0 ^ (-((k : ℂ) + s + 1 / 2))‖ / k := by
  rintro ⟨E, hE⟩
  set W := Real.exp (-2 * s.im * (Real.pi - (tau x (-1)).arg))
  have hW : 0 < W := Real.exp_pos _
  set k := ⌈E / W⌉₊ + 1
  have hk := hE k (by omega)
  rw [weight x s (k : ℂ) (by simp)] at hk
  have hT : 0 < ‖Kc s 0 * tau x 0 ^ (-((k : ℂ) + s + 1 / 2))‖ :=
    norm_pos_iff.2 (mul_ne_zero (Kc_ne_zero s 0) (tau_cpow_ne_zero x 0 _))
  have hk0 : (0 : ℝ) < k := by positivity
  have hkE : E / W < k := by have := Nat.le_ceil (E / W); push_cast [k]; linarith
  rw [le_div_iff₀ hk0] at hk
  have h1 : W * k ≤ E := le_of_mul_le_mul_right (by linarith) hT
  rw [div_lt_iff₀ hW] at hkE
  linarith

/-- The two terms are conjugate under s ↦ s̄: the ℓ = −1 term at s̄ is the conjugate of the ℓ = 0 term at s.
So for μω < 0 the dominant term is the ℓ = −1 one, the conjugate of the μω > 0 statement. -/
theorem term_conj (x : ℝ) (s k : ℂ) (hk : k.im = 0) :
    Kc ((starRingEnd ℂ) s) (-1) * tau x (-1) ^ (-(k + (starRingEnd ℂ) s + 1 / 2)) =
      (starRingEnd ℂ) (Kc s 0 * tau x 0 ^ (-(k + s + 1 / 2))) := by
  have hk' : (starRingEnd ℂ) k = k := Complex.conj_eq_iff_im.2 hk
  have hc2 : (starRingEnd ℂ) 2 = 2 := map_ofNat _ 2
  have hw : -(k + (starRingEnd ℂ) s + 1 / 2) = (starRingEnd ℂ) (-(k + s + 1 / 2)) := by
    simp [hk', hc2]
  have h2arg : (2 : ℂ).arg ≠ Real.pi := by
    rw [show (2 : ℂ) = ((2 : ℝ) : ℂ) by norm_num, Complex.arg_ofReal_of_nonneg (by norm_num)]
    exact Real.pi_ne_zero.symm
  have h2 : (2 : ℂ) ^ (-(starRingEnd ℂ) s - 1 / 2) = (starRingEnd ℂ) ((2 : ℂ) ^ (-s - 1 / 2)) := by
    have : -(starRingEnd ℂ) s - 1 / 2 = (starRingEnd ℂ) (-s - 1 / 2) := by simp [hc2]
    rw [this, cpow_conj _ _ h2arg, hc2]
  have he : Complex.exp (-(2 * ((-1 : ℤ) : ℂ) + 1) * (Real.pi * I) * (1 + (starRingEnd ℂ) s)) =
      (starRingEnd ℂ) (Complex.exp (-(2 * ((0 : ℤ) : ℂ) + 1) * (Real.pi * I) * (1 + s))) := by
    rw [← Complex.exp_conj]; congr 1
    simp only [map_mul, map_neg, map_add, map_one, map_zero, Complex.conj_ofReal, Complex.conj_I, hc2, Int.cast_zero,
      Int.cast_neg, Int.cast_one]
    ring
  rw [Kc, Kc, he, h2, hw, cpow_conj _ _ (tau_arg_ne_pi x (-1)), ← tau_zero_conj, map_mul, map_mul]

/-- Control: the ℓ = 0 term does not dominate for every s = iμω: for Im s < 0 the weight exceeds 1. -/
theorem control_mu_neg (x : ℝ) :
    ¬ ∀ s : ℂ, s.re = 0 → s.im ≠ 0 → Real.exp (-2 * s.im * (Real.pi - (tau x (-1)).arg)) < 1 := by
  intro h
  have := (weight_lt_one_iff x (-I)).1 (h (-I) (by simp) (by simp))
  norm_num at this

/-- Control: with e^{+iπ(1+s)} in place of e^{−iπ(1+s)}, the ℓ = 0 identity fails (s = i/2). -/
theorem control_K_sign {x : ℝ} (h0 : 0 < x) (h1 : x < 1) :
    ¬ ∀ s : ℂ, (x : ℂ) * (2 : ℂ) ^ (-s / 2) * hcl x s 0 * tau x 0 ^ (s + 1 / 2) =
      Complex.exp (Real.pi * I * (1 + s)) * (2 : ℂ) ^ (-s - 1 / 2) * (x : ℂ) ^ 2 *
        (((1 - x ^ 2 : ℝ)) : ℂ) ^ (-1 - s) := by
  intro h
  have hs := h (I / 2)
  rw [K_identity h0 h1 (Or.inl rfl), Kc] at hs
  have hx : (x : ℂ) ^ 2 * (((1 - x ^ 2 : ℝ)) : ℂ) ^ (-1 - I / 2) ≠ 0 := by
    have hz : ((1 - x ^ 2 : ℝ) : ℂ) ≠ 0 := by exact_mod_cast (show (1 - x ^ 2 : ℝ) ≠ 0 by nlinarith)
    exact mul_ne_zero (pow_ne_zero 2 (by exact_mod_cast h0.ne'))
      (by rw [Ne, cpow_eq_zero_iff]; exact fun h => hz h.1)
  have h2 : (2 : ℂ) ^ (-(I / 2) - 1 / 2) ≠ 0 := by
    rw [Ne, cpow_eq_zero_iff]; exact fun h => two_ne_zero h.1
  have he : Complex.exp (-(2 * ((0 : ℤ) : ℂ) + 1) * (Real.pi * I) * (1 + I / 2)) =
      Complex.exp (Real.pi * I * (1 + I / 2)) := by
    have := hs
    rw [show ∀ a b c d : ℂ, a * b * c * d = (a * b) * (c * d) from fun a b c d => by ring,
      show ∀ a b c d : ℂ, a * b * c * d = (a * b) * (c * d) from fun a b c d => by ring] at this
    exact mul_right_cancel₀ h2 (mul_right_cancel₀ hx this)
  have hn := congrArg (fun z => ‖z‖) he
  simp only [Complex.norm_exp] at hn
  have : (Real.exp (Real.pi / 2) : ℝ) = Real.exp (-(Real.pi / 2)) := by
    convert hn using 2 <;> simp [Complex.mul_re, Complex.mul_im] <;> ring
  have := Real.exp_injective this
  linarith [Real.pi_pos]

end DSS.Proposition4
