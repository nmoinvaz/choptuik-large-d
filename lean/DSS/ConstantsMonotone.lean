import Mathlib

/-!
# The n-monotonicity steps of B8's constants (proof/B8_constants.md §1.3 Lemma D and §3 Lemma W; proof/B_chain.md §1
Lemma D′; proof/FORMAL.md row 46; #1312)

* `rhoMax_eq`, `rhoMax_antitone` (B8 Lemma D, first sentence). With R′_n = (a n / ln n)^(1/2), a = κ₁/cos κ > 0, the
  weight bound ρ_max(n) = (1 + R′_n)²/n equals (1/√n + √(a/ln n))², and is decreasing for every n > 1 (the note
  says: for n ≥ e).
* `sum_le_at_n0`, `bound_transfer` (Lemma D, second sentence). A sum of terms c_i n^(e_i) with c_i ≥ 0 and e_i ≤ 0 is
  at most its value at n₀ for n ≥ n₀ > 0, so a bound proved at n₀ for every point of a region that does not depend on n
  holds for every n ≥ n₀. The region's box (X, θ) enters only through c_i, which may depend on the point.
* `Rp_sq_le`, `rhoZ_antitone`, `rho_le_rhoZ` (B_chain Lemma D′). With Z_B = R′²_{n₀}/n₀ = a/ln n₀: for n ≥ n₀ the domain
  |x| ≤ R′_n lies in |x|² ≤ Z_B n (`Rp_sq_le`), ρ = (1 + |x|)²/n ≤ (1 + (Z_B n)^(1/2))²/n there (`rho_le_rhoZ`), which is
  decreasing in n (`rhoZ_antitone`), so ρ ≤ ρ_max(n₀) on F for every n ≥ n₀ (`rho_le_rhoMax_n0`).
* `lemmaW` (B8 Lemma W). For a finite sum p(x) = Σ_{j,m} p_{jm} ε^j x^m, ε = 1/n, with p_{jm} in a normed space (vectors or
  operators), and p_{jm} ≠ 0 only for m ≥ m₀ and m − 2j ≤ w: ‖p(x)‖ ≤ θ^{m₀} X^w Σ_j (Σ_m ‖p_{jm}‖) ρ^j, X = 1 + |x|,
  θ = |x|/X, ρ = X²/n, for every x and every n > 0. The note's proof, ε^j x^m = θ^m X^{m−2j} ρ^j, θ ≤ 1 ≤ X, is the proof.

Not in Lean: the definition of R′_n beyond the formula (a = κ₁/cos κ with κ₁ > 1/2 and 0 < κ < π/4 are not used: a > 0 is all
Lemma D needs); the constants (κ = 0.3, κ₁ = 0.6, ln n₀ = 73.89, Z_B = 0.0085: `review/numeric_1312c.py` checks the
arithmetic); that every bound of `b8m_bounds.py` is a sum of such terms (the note's claim about the code). The note's
"for n ≥ e" is sufficient but not sharp: `rhoMax_antitone` holds on n > 1. Each theorem that is not a control has a mutation
in `review/MustFail1312c.lean`; the controls are mutated statements proved false.
-/

namespace DSS.ConstantsMonotone

noncomputable section

/-- R′_n = (a n / ln n)^(1/2), a = κ₁/cos κ. -/
def Rp (a n : ℝ) : ℝ := Real.sqrt (a * n / Real.log n)

/-- ρ_max(n) = (1 + R′_n)²/n. -/
def rhoMax (a n : ℝ) : ℝ := (1 + Rp a n) ^ 2 / n

/-- (1 + (Z n)^(1/2))²/n, the bound of Lemma D′ on 𝒟′_n = {|x|² ≤ Z n}. -/
def rhoZ (Z n : ℝ) : ℝ := (1 + Real.sqrt (Z * n)) ^ 2 / n

theorem rhoZ_eq {Z n : ℝ} (hZ : 0 ≤ Z) (hn : 0 < n) : rhoZ Z n = (1 / Real.sqrt n + Real.sqrt Z) ^ 2 := by
  have hs : 0 < Real.sqrt n := Real.sqrt_pos.mpr hn
  have h2 : n = Real.sqrt n ^ 2 := (Real.sq_sqrt hn.le).symm
  rw [rhoZ, Real.sqrt_mul hZ, div_eq_iff hn.ne']
  have key : (1 / Real.sqrt n + Real.sqrt Z) ^ 2 * Real.sqrt n ^ 2 = (1 + Real.sqrt Z * Real.sqrt n) ^ 2 := by
    have := hs.ne'
    field_simp
  rw [key.symm.trans (by rw [← h2])]

theorem rhoMax_eq_rhoZ (a n : ℝ) : rhoMax a n = rhoZ (a / Real.log n) n := by
  have : a * n / Real.log n = a / Real.log n * n := by ring
  rw [rhoMax, rhoZ, Rp, this]

theorem rhoMax_eq {a n : ℝ} (ha : 0 < a) (hn : 1 < n) :
    rhoMax a n = (1 / Real.sqrt n + Real.sqrt (a / Real.log n)) ^ 2 := by
  have hl : 0 < Real.log n := Real.log_pos hn
  rw [rhoMax_eq_rhoZ, rhoZ_eq (by positivity) (by linarith)]

/-- B8 Lemma D: ρ_max is decreasing in n (here for every n > 1; the note has n ≥ e). -/
theorem rhoMax_antitone {a : ℝ} (ha : 0 < a) : AntitoneOn (rhoMax a) (Set.Ioi 1) := by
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

/-- The ball of B8's domain lies in Lemma D′'s: for n ≥ n₀ > 1, (R′_n)² ≤ Z_B n with Z_B = a / ln n₀ = R′²_{n₀}/n₀. -/
theorem Rp_sq_le {a n₀ n : ℝ} (ha : 0 < a) (h1 : 1 < n₀) (hn : n₀ ≤ n) :
    Rp a n ^ 2 ≤ (a / Real.log n₀) * n := by
  have h0 : 0 < n := by linarith
  have hl : 0 < Real.log n := Real.log_pos (by linarith)
  have hl0 : 0 < Real.log n₀ := Real.log_pos h1
  rw [Rp, Real.sq_sqrt (by positivity)]
  have : a / Real.log n ≤ a / Real.log n₀ := div_le_div_of_nonneg_left ha.le hl0 (Real.log_le_log (by linarith) hn)
  calc a * n / Real.log n = (a / Real.log n) * n := by ring
    _ ≤ (a / Real.log n₀) * n := mul_le_mul_of_nonneg_right this h0.le

theorem rhoZ_antitone {Z : ℝ} (hZ : 0 ≤ Z) : AntitoneOn (rhoZ Z) (Set.Ioi 0) := by
  intro n hn n' hn' hnn
  have h0 : 0 < n := hn
  have h0' : 0 < n' := hn'
  rw [rhoZ_eq hZ h0, rhoZ_eq hZ h0']
  have e1 : 1 / Real.sqrt n' ≤ 1 / Real.sqrt n :=
    one_div_le_one_div_of_le (Real.sqrt_pos.mpr h0) (Real.sqrt_le_sqrt hnn)
  have p1 : 0 ≤ 1 / Real.sqrt n' := by positivity
  exact pow_le_pow_left₀ (add_nonneg p1 (Real.sqrt_nonneg _)) (add_le_add_left e1 _) 2

/-- (1 + |x|)²/n ≤ (1 + (Z n)^(1/2))²/n on |x|² ≤ Z n. -/
theorem rho_le_rhoZ {Z n r : ℝ} (hn : 0 < n) (hr : 0 ≤ r) (h : r ^ 2 ≤ Z * n) : (1 + r) ^ 2 / n ≤ rhoZ Z n := by
  rw [rhoZ]
  apply div_le_div_of_nonneg_right _ hn.le
  have : r ≤ Real.sqrt (Z * n) := Real.le_sqrt_of_sq_le h
  exact pow_le_pow_left₀ (by linarith) (by linarith) 2

/-- B_chain Lemma D′: for n ≥ n₀ > 1 and |x| ≤ R′_n the weight ρ ≤ (1 + |x|)²/n is at most ρ_max at n₀ with Z_B. -/
theorem rho_le_rhoMax_n0 {a n₀ n r : ℝ} (ha : 0 < a) (h1 : 1 < n₀) (hn : n₀ ≤ n) (hr : 0 ≤ r) (hrn : r ≤ Rp a n) :
    (1 + r) ^ 2 / n ≤ rhoMax a n₀ := by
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

/-- B8 Lemma D, second sentence: a sum of terms c_i n^(e_i), c_i ≥ 0, e_i ≤ 0, does not grow with n. -/
theorem sum_le_at_n0 {ι : Type*} (s : Finset ι) (c e : ι → ℝ) (hc : ∀ i ∈ s, 0 ≤ c i) (he : ∀ i ∈ s, e i ≤ 0)
    {n₀ n : ℝ} (h0 : 0 < n₀) (hn : n₀ ≤ n) :
    ∑ i ∈ s, c i * n ^ e i ≤ ∑ i ∈ s, c i * n₀ ^ e i :=
  Finset.sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (Real.rpow_le_rpow_of_nonpos h0 hn (he i hi)) (hc i hi)

/-- A bound at n₀ that holds at every point of a region (the coefficients c_i may depend on the point, not on n) holds for
every n ≥ n₀. -/
theorem bound_transfer {α ι : Type*} (R : Set α) (s : Finset ι) (c : α → ι → ℝ) (e : ι → ℝ) (B : α → ℝ)
    (hc : ∀ x ∈ R, ∀ i ∈ s, 0 ≤ c x i) (he : ∀ i ∈ s, e i ≤ 0) {n₀ n : ℝ} (h0 : 0 < n₀) (hn : n₀ ≤ n)
    (hB : ∀ x ∈ R, ∑ i ∈ s, c x i * n₀ ^ e i ≤ B x) :
    ∀ x ∈ R, ∑ i ∈ s, c x i * n ^ e i ≤ B x :=
  fun x hx => (sum_le_at_n0 s (c x) e (hc x hx) he h0 hn).trans (hB x hx)

/-- B8 Lemma W. -/
theorem lemmaW {E : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E] (J M : ℕ) (p : ℕ → ℕ → E) (m₀ : ℕ) (w : ℤ)
    (hp : ∀ j < J, ∀ m < M, p j m ≠ 0 → m₀ ≤ m ∧ (m : ℤ) - 2 * j ≤ w) (x : ℂ) {n : ℝ} (hn : 0 < n) :
    ‖∑ j ∈ Finset.range J, ∑ m ∈ Finset.range M, (((1 / n : ℝ) : ℂ) ^ j * x ^ m) • p j m‖ ≤
      (‖x‖ / (1 + ‖x‖)) ^ m₀ * (1 + ‖x‖) ^ w *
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

/-! ### Controls -/

/-- Control: ρ_max is not increasing (the antitone statement is not vacuous): Z = 1, rhoZ 1 1 = 4 > 9/4 = rhoZ 1 4. -/
theorem control_rhoZ_monotone : ¬ MonotoneOn (rhoZ 1) (Set.Ioi 0) := by
  intro h
  have := h (show (1 : ℝ) ∈ Set.Ioi 0 by norm_num) (show (4 : ℝ) ∈ Set.Ioi 0 by norm_num) (by norm_num)
  have h4 : Real.sqrt 4 = 2 := by
    rw [show (4 : ℝ) = 2 ^ 2 by norm_num]; exact Real.sqrt_sq (by norm_num)
  simp [rhoZ, h4] at this
  norm_num at this

/-- Control: with a positive exponent the sum does grow (c = 1, e = 1, n₀ = 1, n = 2). -/
theorem control_sum_pos_exponent : ¬ ∀ (n₀ n : ℝ), 0 < n₀ → n₀ ≤ n →
    ∑ _i ∈ ({0} : Finset ℕ), (1 : ℝ) * n ^ (1 : ℝ) ≤ ∑ _i ∈ ({0} : Finset ℕ), (1 : ℝ) * n₀ ^ (1 : ℝ) := by
  intro h
  have := h 1 2 (by norm_num) (by norm_num)
  simp at this

/-- Control: Lemma W with w − 1 in place of w is false (one term p₀₁ = 1, m₀ = 1, w = 1, x = 1, n = 1: the left side is 1, the
right side θ X⁰ ρ⁰ = 1/2). -/
theorem control_W_w_minus_one : ¬ ∀ (x : ℂ) (n : ℝ), 0 < n →
    ‖∑ j ∈ Finset.range 1, ∑ m ∈ Finset.range 2, (((1 / n : ℝ) : ℂ) ^ j * x ^ m) • (if m = 1 then (1 : ℂ) else 0)‖ ≤
      (‖x‖ / (1 + ‖x‖)) ^ 1 * (1 + ‖x‖) ^ ((1 : ℤ) - 1) *
        ∑ j ∈ Finset.range 1, (∑ m ∈ Finset.range 2, ‖(if m = 1 then (1 : ℂ) else 0)‖) * ((1 + ‖x‖) ^ 2 / n) ^ j := by
  intro h
  have := h 1 1 (by norm_num)
  simp [Finset.sum_range_succ] at this
  norm_num at this

end

end DSS.ConstantsMonotone
