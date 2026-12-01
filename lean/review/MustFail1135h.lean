import DSS

/-!
#1135: 42 mutated statements under the proof scripts of the true ones in `DSS/Route3Weights.lean` (row 20 of
proof/FORMAL.md, P6 route 3's hand lemmas B2 and B3; the controls are not copied). This file must NOT compile. From
`lean/`:

    lake env lean review/MustFail1135h.lean      -- exit 1, with 44 errors (a script can fail at several steps)

It shows that those proof scripts do not close a false goal. Each mutated statement is false at the point its
docstring names. Made by the scratch script `mkmustfail1135h.py`, which copies each true theorem and changes only its
statement.
-/

namespace DSS.Route3

open Complex Finset Filter Topology

noncomputable section

/-- α_λ + m ≠ ½: false at λω = 0, m = 0, where α_λ = ½. -/
theorem wrong_alpha_add_ne (w lam : ℝ) (m : ℕ) : alpha w lam + m ≠ 1 / 2 := by
  intro h
  have := congrArg Complex.re h
  simp [alpha] at this
  linarith [(m.cast_nonneg : (0 : ℝ) ≤ m)]

/-- β_λ + m ≠ 1: false at λω = 0, m = 0, where β_λ = 1. -/
theorem wrong_beta_add_ne (w lam : ℝ) (m : ℕ) : beta w lam + m ≠ 1 := by
  intro h
  have := congrArg Complex.re h
  simp [beta] at this
  linarith [(m.cast_nonneg : (0 : ℝ) ≤ m)]

/-- a^λ_m ≠ ½: false at λω = 0, m = 0, where a = ½ · 1/1. -/
theorem wrong_a_ne (w lam : ℝ) (m : ℕ) : a w lam m ≠ 1 / 2 := by
  intro h
  have := B1_lower w lam m
  rw [h, norm_zero] at this
  linarith [(m.cast_nonneg : (0 : ℝ) ≤ m)]

/-- T^λ_n ≠ 1: false at n = 0, the empty product. -/
theorem wrong_T_ne (w lam : ℝ) (n : ℕ) : T w lam n ≠ 1 := prod_ne_zero_iff.2 fun m _ => a_ne w lam m

/-- ρ_0 = 2: false, ρ_0 = T_0/T_0 = 1. -/
theorem wrong_rho_zero (w lam nu : ℝ) : rho w lam nu 0 = 2 := by simp [rho, T]

/-- The step ratio inverted: false at ω = 1, λ = 3, ν = 1, l = 0, where |ρ_1| = |a^3_0|/|a^1_0| > 1. -/
theorem wrong_norm_rho_succ (w lam nu : ℝ) (l : ℕ) :
    ‖rho w lam nu (l + 1)‖ = ‖rho w lam nu l‖ * (‖a w nu l‖ / ‖a w lam l‖) := by
  have h1 := norm_ne_zero_iff.2 (a_ne w nu l)
  have h2 := norm_ne_zero_iff.2 (T_ne w nu l)
  simp only [rho, T, prod_range_succ, norm_div, norm_mul]
  field_simp

/-- B2(i)'s decrease for |ν| ≤ |λ|: false at ω = 1, λ = 3, ν = 1, where |ρ_1| > 1 = |ρ_0|. -/
theorem wrong_B2_anti (w lam nu : ℝ) (h : |nu| ≤ |lam|) : Antitone fun l => ‖rho w lam nu l‖ :=
  antitone_nat_of_succ_le fun l => by
    rw [norm_rho_succ]
    exact mul_le_of_le_one_right (norm_nonneg _)
      ((div_le_one (norm_pos_iff.2 (a_ne w nu l))).2 (B1_mono w lam nu l h))

/-- |ρ^λ_l| ≤ 1 for |ν| ≤ |λ|: false at ω = 1, λ = 3, ν = 1, l = 1. -/
theorem wrong_B2_le_one (w lam nu : ℝ) (h : |nu| ≤ |lam|) (l : ℕ) : ‖rho w lam nu l‖ ≤ 1 := by
  simpa [rho_zero] using B2_anti w lam nu h (Nat.zero_le l)

/-- B2(ii)'s increase for |λ| ≤ |ν|: false at ω = 1, λ = 1, ν = 3, where |ρ_1| = |a^1_0|/|a^3_0| < 1. -/
theorem wrong_B2_mono (w lam nu : ℝ) (h : |lam| ≤ |nu|) : Monotone fun l => ‖rho w lam nu l‖ :=
  monotone_nat_of_le_succ fun l => by
    rw [norm_rho_succ]
    exact le_mul_of_one_le_right (norm_nonneg _)
      ((one_le_div (norm_pos_iff.2 (a_ne w nu l))).2 (B1_mono w nu lam l h))

/-- (n + 1)! in place of n!: false at s = 1, n = 1, where Π_2(1) GammaSeq(1, 1) = 2 · ½ = 1. -/
theorem wrong_Pn_GammaSeq (s : ℂ) (hs : ∀ j : ℕ, s + j ≠ 0) (n : ℕ) :
    Pn s (n + 1) * GammaSeq s n = (n : ℂ) ^ s * ((n + 1).factorial : ℂ) := by
  have : Pn s (n + 1) ≠ 0 := prod_ne_zero_iff.2 fun j _ => hs j
  rw [GammaSeq]
  unfold Pn at *
  field_simp

/-- The GammaSeq ratio inverted: false at s = 1, s′ = 1 + i, n = 1, where the left side is √10/2. -/
theorem wrong_norm_Pn_ratio (s s' : ℂ) (hre : s.re = s'.re) (hs : ∀ j : ℕ, s + j ≠ 0) (hs' : ∀ j : ℕ, s' + j ≠ 0)
    (n : ℕ) (hn : n ≠ 0) : ‖Pn s' (n + 1)‖ / ‖Pn s (n + 1)‖ = ‖GammaSeq s' n‖ / ‖GammaSeq s n‖ := by
  have e := congrArg norm (Pn_GammaSeq s hs n)
  have e' := congrArg norm (Pn_GammaSeq s' hs' n)
  have hn' : (0 : ℝ) < n := by positivity
  have k : ‖(n : ℂ) ^ s‖ = ‖(n : ℂ) ^ s'‖ := by
    rw [show (n : ℂ) = ((n : ℝ) : ℂ) by simp, norm_cpow_eq_rpow_re_of_pos hn', norm_cpow_eq_rpow_re_of_pos hn', hre]
  have hX : ‖(n : ℂ) ^ s * (n.factorial : ℂ)‖ ≠ 0 := by
    rw [norm_mul, k]
    have : ‖(n : ℂ) ^ s'‖ ≠ 0 := by
      rw [show (n : ℂ) = ((n : ℝ) : ℂ) by simp, norm_cpow_eq_rpow_re_of_pos hn']; positivity
    have : ‖(n.factorial : ℂ)‖ ≠ 0 := by simp [Nat.factorial_ne_zero]
    positivity
  simp only [norm_mul] at e e'
  rw [norm_mul, k] at hX
  rw [k] at e
  have hP : ‖Pn s (n + 1)‖ ≠ 0 := norm_ne_zero_iff.2 (prod_ne_zero_iff.2 fun j _ => hs j)
  have hP' : ‖Pn s' (n + 1)‖ ≠ 0 := norm_ne_zero_iff.2 (prod_ne_zero_iff.2 fun j _ => hs' j)
  have hG : ‖GammaSeq s n‖ ≠ 0 := by
    intro h0; rw [h0, mul_zero] at e; exact hX (by rw [← e])
  have hG' : ‖GammaSeq s' n‖ ≠ 0 := by
    intro h0; rw [h0, mul_zero] at e'; exact hX (by rw [← e'])
  field_simp
  linear_combination e' - e

/-- The limit inverted: false at s = 1, s′ = 1 + i, where the limit is 1/|Γ(1 + i)| = 1.9173. -/
theorem wrong_tendsto_Pn_ratio (s s' : ℂ) (hre : s.re = s'.re) (hs : ∀ j : ℕ, s + j ≠ 0) (hs' : ∀ j : ℕ, s' + j ≠ 0) :
    Tendsto (fun n => ‖Pn s' n‖ / ‖Pn s n‖) atTop (𝓝 (‖Gamma s'‖ / ‖Gamma s‖)) := by
  have hG' : Gamma s' ≠ 0 := Gamma_ne_zero fun m h => hs' m (by rw [h]; ring)
  have lim : Tendsto (fun n => ‖GammaSeq s n‖ / ‖GammaSeq s' n‖) atTop (𝓝 (‖Gamma s‖ / ‖Gamma s'‖)) :=
    (GammaSeq_tendsto_Gamma s).norm.div (GammaSeq_tendsto_Gamma s').norm (norm_ne_zero_iff.2 hG')
  rw [← tendsto_add_atTop_iff_nat 1]
  refine lim.congr' ?_
  filter_upwards [eventually_ne_atTop 0] with n hn
  exact (norm_Pn_ratio s s' hre hs hs' n hn).symm

/-- The β factor inverted: false at ω = 1, λ = 3, ν = 1, n = 1, since β_3² ≠ β_1². -/
theorem wrong_rho_eq (w lam nu : ℝ) (n : ℕ) :
    rho w lam nu n = Pn (alpha w lam) n / Pn (alpha w nu) n * (Pn (beta w nu) n / Pn (beta w lam) n) := by
  simp only [rho, T, Pn, ← prod_div_distrib, ← prod_mul_distrib]
  refine prod_congr rfl fun m _ => ?_
  have h1 : (m : ℂ) + 1 ≠ 0 := by norm_cast
  have h2 := alpha_add_ne w nu m
  have h3 := beta_add_ne w nu m
  unfold a
  rw [add_comm (m : ℂ) (alpha w lam), add_comm (m : ℂ) (alpha w nu), add_comm (m : ℂ) (beta w lam),
    add_comm (m : ℂ) (beta w nu)]
  field_simp

/-- The limit with λ and ν exchanged: false at ω = 1, λ = 3, ν = 1, where the limit exceeds 1 and the claim is its
inverse. -/
theorem wrong_B2_tendsto (w lam nu : ℝ) : Tendsto (fun l => ‖rho w lam nu l‖) atTop (𝓝 (Plim w nu lam)) := by
  have hA := tendsto_Pn_ratio (alpha w nu) (alpha w lam) (by simp [alpha]) (alpha_add_ne w nu)
    (alpha_add_ne w lam)
  have hB := tendsto_Pn_ratio (beta w nu) (beta w lam) (by simp [beta]) (beta_add_ne w nu) (beta_add_ne w lam)
  have e : Plim w lam nu = ‖Gamma (alpha w nu)‖ / ‖Gamma (alpha w lam)‖ *
      (‖Gamma (beta w nu)‖ / ‖Gamma (beta w lam)‖) := by
    rw [Plim, norm_div, norm_mul, norm_mul, div_mul_div_comm]
  rw [e]
  refine (hA.mul hB).congr fun n => ?_
  simp only [rho_eq, norm_mul, norm_div]

/-- |ρ^λ_l| ≤ P for |λ| ≤ |ν|: false at ω = 1, λ = 1, ν = 3, l = 0, where ρ_0 = 1 and P < 1. -/
theorem wrong_B2_le_Plim (w lam nu : ℝ) (h : |lam| ≤ |nu|) (l : ℕ) : ‖rho w lam nu l‖ ≤ Plim w lam nu :=
  (B2_mono w lam nu h).ge_of_tendsto (B2_tendsto w lam nu) l

/-- |Γ(½ + iy)|² = π/(2 cosh πy): false at y = 0, where |Γ(½)|² = π. -/
theorem wrong_norm_Gamma_half_sq (y : ℝ) : ‖Gamma (1 / 2 + y * I)‖ ^ 2 = Real.pi / 2 / Real.cosh (Real.pi * y) := by
  apply Complex.ofReal_injective
  have hc : (starRingEnd ℂ) (1 / 2 + y * I) = 1 - (1 / 2 + y * I) := by
    apply Complex.ext <;> norm_num
  rw [← Complex.normSq_eq_norm_sq, ← Complex.mul_conj, ← Gamma_conj, hc, Gamma_mul_Gamma_one_sub]
  rw [show (Real.pi : ℂ) * (1 / 2 + y * I) = Real.pi / 2 + (Real.pi * y : ℝ) * I by push_cast; ring,
    Complex.sin_add, Complex.sin_pi_div_two, Complex.cos_pi_div_two, Complex.cos_mul_I]
  push_cast
  ring

/-- |Γ(1 + iy)|² = 2πy/sinh πy: false at y = 1, where the true value is π/sinh π ≠ 0. -/
theorem wrong_norm_Gamma_one_sq (y : ℝ) (hy : y ≠ 0) :
    ‖Gamma (1 + y * I)‖ ^ 2 = 2 * Real.pi * y / Real.sinh (Real.pi * y) := by
  apply Complex.ofReal_injective
  have hc : (starRingEnd ℂ) (1 + y * I) = 1 - y * I := by
    apply Complex.ext <;> simp
  have hyI : (y : ℂ) * I ≠ 0 := mul_ne_zero (by exact_mod_cast hy) I_ne_zero
  have hs : Real.sinh (Real.pi * y) ≠ 0 := by
    rw [Ne, Real.sinh_eq_zero]; exact mul_ne_zero Real.pi_ne_zero hy
  rw [← Complex.normSq_eq_norm_sq, ← Complex.mul_conj, ← Gamma_conj, hc, add_comm, Gamma_add_one _ hyI, mul_assoc,
    Gamma_mul_Gamma_one_sub, show (Real.pi : ℂ) * (y * I) = (Real.pi * y : ℝ) * I by push_cast; ring,
    Complex.sin_mul_I]
  have hs' : (Real.sinh (Real.pi * y) : ℂ) ≠ 0 := by exact_mod_cast hs
  push_cast at hs' ⊢
  field_simp

/-- α_ν = 1 + iνω/2: false, Re α_ν = ½. -/
theorem wrong_alpha_eq (w nu : ℝ) : alpha w nu = 1 + ((nu * w / 2 : ℝ) : ℂ) * I := by
  simp only [alpha]; push_cast; ring

/-- β_ν = 2 + iνω/2: false, Re β_ν = 1. -/
theorem wrong_beta_eq (w nu : ℝ) : beta w nu = 2 + ((nu * w / 2 : ℝ) : ℂ) * I := by
  simp only [beta]; push_cast; ring

/-- π in place of π²: false at ν = ω = 1. -/
theorem wrong_norm_Gamma_ab_sq (w nu : ℝ) (h : nu * w ≠ 0) :
    ‖Gamma (alpha w nu) * Gamma (beta w nu)‖ ^ 2 = Real.pi * (nu * w) / Real.sinh (Real.pi * (nu * w)) := by
  have hy : nu * w / 2 ≠ 0 := by positivity
  rw [norm_mul, mul_pow, alpha_eq, beta_eq, norm_Gamma_half_sq, norm_Gamma_one_sq _ hy,
    show Real.pi * (nu * w) = 2 * (Real.pi * (nu * w / 2)) by ring, Real.sinh_two_mul]
  have hc := Real.cosh_pos (Real.pi * (nu * w / 2))
  have hs : Real.sinh (Real.pi * (nu * w / 2)) ≠ 0 := by
    rw [Ne, Real.sinh_eq_zero]; exact mul_ne_zero Real.pi_ne_zero hy
  field_simp

/-- The prefactor (ν + 2)/ν in place of ν/(ν + 2): false at ν = ω = 1, where it is 9 times the true value. -/
theorem wrong_Plim_sq (w nu : ℝ) (hw : w ≠ 0) (hnu : 0 < nu) :
    Plim w (nu + 2) nu ^ 2 =
      (nu + 2) * Real.sinh (Real.pi * ((nu + 2) * w)) / (nu * Real.sinh (Real.pi * (nu * w))) := by
  have h1 : nu * w ≠ 0 := mul_ne_zero hnu.ne' hw
  have h2 : (nu + 2) * w ≠ 0 := mul_ne_zero (by linarith) hw
  rw [Plim, norm_div, div_pow, norm_Gamma_ab_sq w nu h1, norm_Gamma_ab_sq w (nu + 2) h2]
  have s1 : Real.sinh (Real.pi * (nu * w)) ≠ 0 := by
    rw [Ne, Real.sinh_eq_zero]; exact mul_ne_zero Real.pi_ne_zero h1
  have s2 : Real.sinh (Real.pi * ((nu + 2) * w)) ≠ 0 := by
    rw [Ne, Real.sinh_eq_zero]; exact mul_ne_zero Real.pi_ne_zero h2
  have := Real.pi_ne_zero
  have : nu + 2 ≠ 0 := by linarith
  field_simp

/-- 1 + e^{−2A} in the denominator: false at A = 1, B = 0, where the left side is 1 and the right 0.88. -/
theorem wrong_sinh_ratio_le (A B : ℝ) (hA : 0 < A) :
    Real.sinh (A + B) / Real.sinh A ≤ Real.exp B / (1 + Real.exp (-(2 * A))) := by
  have hs : 0 < Real.sinh A := Real.sinh_pos_iff.2 hA
  have he : Real.exp (-(2 * A)) < 1 := Real.exp_lt_one_iff.2 (by linarith)
  rw [div_le_div_iff₀ hs (by linarith), Real.sinh_eq, Real.sinh_eq]
  have hAA : Real.exp A * Real.exp (-A) = 1 := by rw [← Real.exp_add]; simp
  have k : Real.exp B * (Real.exp A - Real.exp (-A)) = Real.exp (A + B) * (1 - Real.exp (-(2 * A))) := by
    rw [Real.exp_add, show -(2 * A) = -A + -A by ring, Real.exp_add]
    linear_combination (Real.exp B * Real.exp (-A)) * hAA
  have hpos : 0 ≤ Real.exp (-(A + B)) * (1 - Real.exp (-(2 * A))) := mul_nonneg (Real.exp_pos _).le (by linarith)
  nlinarith [k, hpos]

/-- e^{πω} in place of e^{2πω}: false at ω = ν = 1, where P_3² = 178.83 and the bound is 23.18. -/
theorem wrong_Plim_sq_le (w nu : ℝ) (hw : 0 < w) (hnu : 0 < nu) :
    Plim w (nu + 2) nu ^ 2 ≤ Real.exp (Real.pi * w) / (1 - Real.exp (-(2 * Real.pi * nu * w))) := by
  rw [Plim_sq w nu hw.ne' hnu]
  have hA : 0 < Real.pi * (nu * w) := by positivity
  have key := sinh_ratio_le (Real.pi * (nu * w)) (2 * Real.pi * w) hA
  rw [show Real.pi * (nu * w) + 2 * Real.pi * w = Real.pi * ((nu + 2) * w) by ring,
    show -(2 * (Real.pi * (nu * w))) = -(2 * Real.pi * nu * w) by ring] at key
  have hs : 0 < Real.sinh (Real.pi * (nu * w)) := Real.sinh_pos_iff.2 hA
  have hs2 : 0 < Real.sinh (Real.pi * ((nu + 2) * w)) := Real.sinh_pos_iff.2 (by positivity)
  rw [mul_div_mul_comm]
  calc nu / (nu + 2) * (Real.sinh (Real.pi * ((nu + 2) * w)) / Real.sinh (Real.pi * (nu * w)))
      ≤ 1 * (Real.sinh (Real.pi * ((nu + 2) * w)) / Real.sinh (Real.pi * (nu * w))) :=
        mul_le_mul_of_nonneg_right ((div_le_one (by linarith)).2 (by linarith)) (div_nonneg hs2.le hs.le)
    _ ≤ _ := by rw [one_mul]; exact key

/-- πω = π²/T_Δ: false, πω = 2π²/T_Δ. -/
theorem wrong_pi_ω_eq : Real.pi * ω = Real.pi ^ 2 / 1.64389375 := by unfold ω; ring

/-- πω ≤ 12.00759404: false, πω = 12.0075940444. -/
theorem wrong_pi_ω_le : Real.pi * ω ≤ 12.00759404 := by
  rw [pi_ω_eq, div_le_iff₀ (by norm_num)]
  nlinarith [Real.pi_lt_d20, Real.pi_pos]

/-- πω ≥ 12.01: false, πω = 12.0075940444. -/
theorem wrong_pi_ω_ge : 12.01 ≤ Real.pi * ω := by
  rw [pi_ω_eq, le_div_iff₀ (by norm_num)]
  nlinarith [Real.pi_gt_d6, Real.pi_pos]

/-- e^{πω} ≤ 163995.4: false, e^{πω} = 163995.463. -/
theorem wrong_exp_pi_ω_le : Real.exp (Real.pi * ω) ≤ 163995.4 := by
  have hx : Real.exp (Real.pi * ω) ≤ Real.exp 12 * Real.exp 0.0075940445 := by
    rw [← Real.exp_add]; exact Real.exp_le_exp.2 (by linarith [pi_ω_le])
  have h12 : Real.exp 12 = Real.exp 1 ^ 12 := by rw [← Real.exp_nat_mul]; norm_num
  have he : Real.exp 1 ^ 12 ≤ 2.7182818286 ^ 12 :=
    pow_le_pow_left₀ (Real.exp_pos 1).le Real.exp_one_lt_d9.le 12
  have hs : Real.exp 0.0075940445 ≤ (∑ m ∈ range 3, (0.0075940445 : ℝ) ^ m / m.factorial) +
      0.0075940445 ^ 3 * (3 + 1) / (Nat.factorial 3 * 3) := Real.exp_bound' (by norm_num) (by norm_num) (by norm_num)
  norm_num [Finset.sum_range_succ, Nat.factorial] at hs
  rw [h12] at hx
  calc Real.exp (Real.pi * ω) ≤ Real.exp 1 ^ 12 * Real.exp 0.0075940445 := hx
    _ ≤ 2.7182818286 ^ 12 * Real.exp 0.0075940445 :=
        mul_le_mul_of_nonneg_right he (Real.exp_pos _).le
    _ ≤ 2.7182818286 ^ 12 * (1 + 0.0075940445 + 0.0075940445 ^ 2 / 2 + 0.0075940445 ^ 3 * 4 / 18) := by
        gcongr; linarith
    _ ≤ 163995.5 := by norm_num

/-- e^{−y} ≤ 10⁻⁸ for y ≥ 18: false at y = 18, e^{−18} = 1.52×10⁻⁸. -/
theorem wrong_exp_neg_le (y : ℝ) (hy : 18 ≤ y) : Real.exp (-y) ≤ 1 / 10 ^ 8 := by
  have h9 : (10 : ℝ) ≤ Real.exp 9 := by linarith [Real.add_one_le_exp 9]
  have h72 : (10 : ℝ) ^ 8 ≤ Real.exp 72 := by
    rw [show (72 : ℝ) = (8 : ℕ) * 9 by norm_num, Real.exp_nat_mul]
    exact pow_le_pow_left₀ (by norm_num) h9 8
  rw [Real.exp_neg, ← one_div]
  exact one_div_le_one_div_of_le (by norm_num) (h72.trans (Real.exp_le_exp.2 hy))

/-- P_{ν+2} ≤ 127000: false at ν = 3, where P_5 = 127030.34. -/
theorem wrong_P_le (nu : ℝ) (hnu : 3 ≤ nu) : Plim ω (nu + 2) nu ≤ 127000 := by
  have h := Plim_sq_le ω nu ω_pos (by linarith)
  have e1 : Real.exp (2 * Real.pi * ω) ≤ 163995.5 ^ 2 := by
    rw [show 2 * Real.pi * ω = 2 * (Real.pi * ω) by ring, show (2 : ℝ) = (2 : ℕ) by norm_num, Real.exp_nat_mul]
    exact pow_le_pow_left₀ (Real.exp_pos _).le exp_pi_ω_le 2
  have e2 : Real.exp (-(2 * Real.pi * nu * ω)) ≤ 1 / 10 ^ 8 := by
    refine exp_neg_le _ ?_
    have := pi_ω_ge
    nlinarith
  have hd : 1 - 1 / 10 ^ 8 ≤ 1 - Real.exp (-(2 * Real.pi * nu * ω)) := by linarith
  have h2 : Plim ω (nu + 2) nu ^ 2 ≤ 163996 ^ 2 := by
    refine h.trans ?_
    rw [div_le_iff₀ (by linarith)]
    calc Real.exp (2 * Real.pi * ω) ≤ 163995.5 ^ 2 := e1
      _ ≤ 163996 ^ 2 * (1 - 1 / 10 ^ 8) := by norm_num
      _ ≤ _ := mul_le_mul_of_nonneg_left hd (by norm_num)
  unfold Psup
  exact (pow_le_pow_iff_left₀ (norm_nonneg _) (by norm_num) two_ne_zero).1 h2

/-- The bound 1 for ν ≥ 0: false at ω = 1, ν = 0, l = 1, where |ρ^{−2}_1| = |a^{−2}_0|/|a^0_0| > 1. -/
theorem wrong_weight_minus (w nu : ℝ) (hnu : 0 ≤ nu) (l : ℕ) : ‖rho w (nu - 2) nu l‖ ≤ 1 :=
  B2_le_one w (nu - 2) nu (by rw [abs_of_pos (by linarith : (0 : ℝ) < nu)]; exact abs_le.2 ⟨by linarith, by linarith⟩) l

/-- The weight 127000: false at ν = 3 for large j, since |ρ_j| increases to P_5 = 127030.34. -/
theorem wrong_weight_plus (nu j : ℕ) (hnu : 3 ≤ nu) : ‖rho ω ((nu : ℝ) + 2) nu j‖ * (nu : ℝ) ^ 1 ≤ 127000 * nu := by
  have h3 : (3 : ℝ) ≤ nu := by exact_mod_cast hnu
  rw [pow_one]
  refine mul_le_mul_of_nonneg_right ((B2_le_Plim ω _ _ ?_ j).trans (P_le nu h3)) (by positivity)
  rw [abs_of_pos (by linarith), abs_of_pos (by linarith)]
  linarith

/-- a^{−λ} = a^λ: false at ω = λ = 1, m = 0, where a^1_0 = (1 + 3i)/4 is not real. -/
theorem wrong_a_neg (w lam : ℝ) (m : ℕ) : a w (-lam) m = a w lam m := by
  simp [a, alpha, beta, map_div₀, map_ofNat]

/-- T^{−λ} = T^λ: false at ω = λ = 1, n = 1, where T^1_1 = (1 + 3i)/4. -/
theorem wrong_T_neg (w lam : ℝ) (n : ℕ) : T w (-lam) n = T w lam n := by
  simp only [T, map_prod, a_neg]

/-- |T^p_n| = t_n for |p| = 3: false at ω = 1, p = 3, n = 1, since |a^3_0| > |a^1_0|. -/
theorem wrong_norm_T_pm (w p : ℝ) (hp : |p| = 3) (n : ℕ) : ‖T w p n‖ = t w n := by
  rcases (abs_eq zero_le_one).1 hp with h | h <;> subst h
  · exact (t_eq_norm_T w n).symm
  · rw [T_neg, Complex.norm_conj, t_eq_norm_T]

/-- ρ^ν over T^μ in place of ρ^μ over T^ν: false at ω = 1, μ = 3, ν = 1, k = 1, since |T^3_1| ≠ |T^1_1|. -/
theorem wrong_norm_T_rho (w mu nu : ℝ) (k : ℕ) : ‖T w mu k‖ = ‖rho w nu mu k‖ * ‖T w nu k‖ := by
  rw [rho, norm_div, div_mul_cancel₀ _ (norm_ne_zero_iff.2 (T_ne w nu k))]

/-- The ratio bound for every ν: false at ω = 1, ν = 0, k = 0, N = 1 (`B3_control`). -/
theorem wrong_B3_ratio (w nu : ℝ) (hnu : 0 ≤ |nu|) {k N : ℕ} (hkN : k ≤ N) :
    ‖T w nu k‖ / ‖T w nu N‖ ≤ t w k / t w N := by
  obtain ⟨d, rfl⟩ := Nat.exists_eq_add_of_le hkN
  have hT : ‖T w nu (k + d)‖ = ‖T w nu k‖ * ∏ m ∈ range d, ‖a w nu (k + m)‖ := by
    simp only [T, prod_range_add, norm_mul, norm_prod]
  have ht : t w (k + d) = t w k * ∏ m ∈ range d, r w (k + m) := by simp only [t, prod_range_add]
  have hQ : 0 < ∏ m ∈ range d, r w (k + m) := prod_pos fun m _ => r_pos w _
  have hX : 0 < ∏ m ∈ range d, ‖a w nu (k + m)‖ := prod_pos fun m _ => norm_pos_iff.2 (a_ne w nu _)
  have hle : ∏ m ∈ range d, r w (k + m) ≤ ∏ m ∈ range d, ‖a w nu (k + m)‖ :=
    prod_le_prod₀ (fun m _ => (r_pos w _).le) fun m _ => B1_mono w 1 nu (k + m) (by simpa using hnu)
  have hTk : 0 < ‖T w nu k‖ := norm_pos_iff.2 (T_ne w nu k)
  have htk := t_pos w k
  rw [hT, ht, div_le_div_iff₀ (by positivity) (by positivity)]
  nlinarith [mul_le_mul_of_nonneg_left hle (mul_nonneg hTk.le htk.le)]

/-- B3 for c ≥ N: false at ω = 1, ν = μ = 3, p = q = P = 1, i = k = N = 0, c = 1, where the left side is |a^3_0| > r_0.
-/
theorem wrong_B3 (w nu mu p q P : ℝ) (hnu : 1 ≤ |nu|) (hp : |p| = 1) (hq : |q| = 1) {i k c N : ℕ} (hc : N ≤ c)
    (hρ : ‖rho w mu nu c‖ ≤ P) :
    ‖T w p i * T w q k * T w mu c‖ / ‖T w nu N‖ ≤ P * (t w i * t w k * t w c / t w N) := by
  rw [norm_mul, norm_mul, norm_T_pm w p hp, norm_T_pm w q hq, norm_T_rho w mu nu c]
  have hr := B3_ratio w nu hnu hc
  have hab : 0 ≤ t w i * t w k := (mul_pos (t_pos w i) (t_pos w k)).le
  calc t w i * t w k * (‖rho w mu nu c‖ * ‖T w nu c‖) / ‖T w nu N‖
      = t w i * t w k * ‖rho w mu nu c‖ * (‖T w nu c‖ / ‖T w nu N‖) := by ring
    _ ≤ t w i * t w k * P * (t w c / t w N) :=
        mul_le_mul (mul_le_mul_of_nonneg_left hρ hab) hr (div_nonneg (norm_nonneg _) (norm_nonneg _))
          (mul_nonneg hab ((norm_nonneg _).trans hρ))
    _ = P * (t w i * t w k * t w c / t w N) := by ring

/-- P_μ = 1 for |ν| ≤ |μ|: false at ω = 1, ν = p = q = 1, μ = 3, i = k = 0, c = N = 1, where the left side is |ρ^3_1| >
1. -/
theorem wrong_B3_le (w nu mu p q : ℝ) (hnu : 1 ≤ |nu|) (hmu : |nu| ≤ |mu|) (hp : |p| = 1) (hq : |q| = 1)
    {i k c N : ℕ} (hc : c ≤ N) :
    ‖T w p i * T w q k * T w mu c‖ / ‖T w nu N‖ ≤ 1 * (t w i * t w k * t w c / t w N) :=
  B3 w nu mu p q 1 hnu hp hq hc (B2_le_one w mu nu hmu c)

/-- P_{ν+2} replaced by 1: false at ω = 1, ν = p = q = 1, i = k = 0, c = N = 1, where the left side is |ρ^3_1| > 1. -/
theorem wrong_B3_plus (w nu p q : ℝ) (hnu : 1 ≤ nu) (hp : |p| = 1) (hq : |q| = 1) {i k c N : ℕ} (hc : c ≤ N) :
    ‖T w p i * T w q k * T w (nu + 2) c‖ / ‖T w nu N‖ ≤ 1 * (t w i * t w k * t w c / t w N) :=
  B3 w nu (nu + 2) p q _ (by rw [abs_of_pos (by linarith)]; exact hnu) hp hq hc
    (B2_le_Plim w (nu + 2) nu (by rw [abs_of_pos (by linarith), abs_of_pos (by linarith)]; linarith) c)

/-- The weight 127000: false at ν = 3, p = q = 1, i = k = 0 and c = N large, where the left side tends to P_5 =
127030.34. -/
theorem wrong_B3_phys (nu p q : ℝ) (hnu : 3 ≤ nu) (hp : |p| = 1) (hq : |q| = 1) {i k c N : ℕ} (hc : c ≤ N) :
    ‖T ω p i * T ω q k * T ω (nu + 2) c‖ / ‖T ω nu N‖ ≤ 127000 * (t ω i * t ω k * t ω c / t ω N) :=
  B3 ω nu (nu + 2) p q _ (by rw [abs_of_pos (by linarith)]; linarith) hp hq hc
    ((B2_le_Plim ω (nu + 2) nu (by rw [abs_of_pos (by linarith), abs_of_pos (by linarith)]; linarith) c).trans
      (P_le nu hnu))

/-- (m + 1) in place of (m + 1)²: false at ω = 0, m = 1, where |a_1|² = 9/4. -/
theorem wrong_norm_a_sq (w lam : ℝ) (m : ℕ) :
    ‖a w lam m‖ ^ 2 =
      (((m : ℝ) + 1 / 2) ^ 2 + (lam * w / 2) ^ 2) * (((m : ℝ) + 1) ^ 2 + (lam * w / 2) ^ 2) / ((m : ℝ) + 1) := by
  rw [norm_a, div_pow, mul_pow, Real.sq_sqrt (by positivity), Real.sq_sqrt (by positivity)]

/-- |ρ^1_1| > 1 for ν = 3: false, it is at most 1 by B2(i). -/
theorem wrong_rho_one_gt : 1 < ‖rho 1 1 3 1‖ := by
  have h := norm_rho_succ 1 3 1 0
  rw [rho_zero, norm_one, one_mul] at h
  rw [h, one_lt_div (norm_pos_iff.2 (a_ne 1 1 0))]
  refine (pow_lt_pow_iff_left₀ (norm_nonneg _) (norm_nonneg _) two_ne_zero).1 ?_
  rw [norm_a_sq, norm_a_sq]
  norm_num

end

end DSS.Route3
