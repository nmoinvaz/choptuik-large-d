import DSS.Route3Tail

/-! # P6 route 3: the hand lemmas B2 and B3 (notes/P6_route3.md §10.1, #1135)

Row 20 of proof/FORMAL.md. B1 (`B1_lower`, `B1_mono`) and B4 (`B4_c`, `B4_s`) are proved in `Route3Tail.lean`
(row 21). This file proves B2 and B3 for real ω and real labels, with ρ^λ_l = T^λ_l/T^ν_l:

* B2(i): ρ_0 = 1 and |ρ_{l+1}| = |ρ_l| |a^λ_l|/|a^ν_l| (`rho_zero`, `norm_rho_succ`). For |λ| ≤ |ν|, |ρ^λ_l|
  decreases and is at most 1 (`B2_anti`, `B2_le_one`).
* B2(ii): for |ν| ≤ |λ|, |ρ^λ_l| increases (`B2_mono`). For any real λ and ν it tends to
  P = |Γ(α_ν)Γ(β_ν)/(Γ(α_λ)Γ(β_λ))| (`B2_tendsto`, by Mathlib's `GammaSeq_tendsto_Gamma` and |n^{iy}| = 1), so
  |ρ^λ_l| ≤ P (`B2_le_Plim`). From the reflection formula, |Γ(½ + iy)|² = π/cosh πy and |Γ(1 + iy)|² = πy/sinh πy
  (`norm_Gamma_half_sq`, `norm_Gamma_one_sq`; DLMF 5.4.4, 5.4.3), so |Γ(α_ν)Γ(β_ν)|² = π²νω/sinh(πνω)
  (`norm_Gamma_ab_sq`) and P_{ν+2}² = ν sinh(π(ν + 2)ω)/((ν + 2) sinh(πνω)) (`Plim_sq`), at most
  e^{2πω}/(1 − e^{−2πνω}) (`Plim_sq_le`).
* §10.2's P: at the physical ω, P_{ν+2} ≤ 1.63996×10⁵ = `Psup` for every real ν ≥ 3 (`P_le`; e^{πω} ≤ 163995.5,
  `exp_pi_ω_le`). So the weight hypotheses of `tail_plus` and `tail_minus` hold for the families ν + 2 and ν − 2
  (`weight_plus`, `weight_minus`).
* B3: |T^{±1}_n| = t_n, since T^{−λ} is the conjugate of T^λ (`norm_T_pm`), and |T^ν_k|/|T^ν_N| ≤ t_k/t_N for
  k ≤ N and |ν| ≥ 1 (`B3_ratio`). So |T^p_a T^q_b T^μ_c|/|T^ν_N| ≤ P_μ t_a t_b t_c/t_N for c ≤ N (`B3`), with
  P_μ = 1 for |μ| ≤ |ν| (`B3_le`), P_μ = P_{ν+2} for μ = ν + 2 (`B3_plus`), and `Psup` at the physical ω for ν ≥ 3
  (`B3_phys`).

Not proved here: B3's first sentence, that in every interior term exactly one of the three factors carries μ and
the other two carry ±1. It is a fact about r_j's term list, which stays outside with B5's grouping (row 21).

Controls, false statements proved false: `B2i_control` (B2(i) for |λ| > |ν|), `Plim_control` (P_{ν+2} = 1),
`Plim_sq_control` (the closed form with ν and ν + 2 exchanged) and `B3_control` (B3's ratio at ν = 0).
-/

namespace DSS.Route3

open Complex Finset Filter Topology

noncomputable section

theorem alpha_add_ne (w lam : ℝ) (m : ℕ) : alpha w lam + m ≠ 0 := by
  intro h
  have := congrArg Complex.re h
  simp [alpha] at this
  linarith [(m.cast_nonneg : (0 : ℝ) ≤ m)]

theorem beta_add_ne (w lam : ℝ) (m : ℕ) : beta w lam + m ≠ 0 := by
  intro h
  have := congrArg Complex.re h
  simp [beta] at this
  linarith [(m.cast_nonneg : (0 : ℝ) ≤ m)]

theorem a_ne (w lam : ℝ) (m : ℕ) : a w lam m ≠ 0 := by
  intro h
  have := B1_lower w lam m
  rw [h, norm_zero] at this
  linarith [(m.cast_nonneg : (0 : ℝ) ≤ m)]

theorem T_ne (w lam : ℝ) (n : ℕ) : T w lam n ≠ 0 := prod_ne_zero_iff.2 fun m _ => a_ne w lam m

/-- ρ^λ_l = T^λ_l/T^ν_l. -/
def rho (w lam nu : ℝ) (l : ℕ) : ℂ := T w lam l / T w nu l

theorem rho_zero (w lam nu : ℝ) : rho w lam nu 0 = 1 := by simp [rho, T]

theorem norm_rho_succ (w lam nu : ℝ) (l : ℕ) :
    ‖rho w lam nu (l + 1)‖ = ‖rho w lam nu l‖ * (‖a w lam l‖ / ‖a w nu l‖) := by
  have h1 := norm_ne_zero_iff.2 (a_ne w nu l)
  have h2 := norm_ne_zero_iff.2 (T_ne w nu l)
  simp only [rho, T, prod_range_succ, norm_div, norm_mul]
  field_simp

theorem B2_anti (w lam nu : ℝ) (h : |lam| ≤ |nu|) : Antitone fun l => ‖rho w lam nu l‖ :=
  antitone_nat_of_succ_le fun l => by
    rw [norm_rho_succ]
    exact mul_le_of_le_one_right (norm_nonneg _)
      ((div_le_one (norm_pos_iff.2 (a_ne w nu l))).2 (B1_mono w lam nu l h))

theorem B2_le_one (w lam nu : ℝ) (h : |lam| ≤ |nu|) (l : ℕ) : ‖rho w lam nu l‖ ≤ 1 := by
  simpa [rho_zero] using B2_anti w lam nu h (Nat.zero_le l)

theorem B2_mono (w lam nu : ℝ) (h : |nu| ≤ |lam|) : Monotone fun l => ‖rho w lam nu l‖ :=
  monotone_nat_of_le_succ fun l => by
    rw [norm_rho_succ]
    exact le_mul_of_one_le_right (norm_nonneg _)
      ((one_le_div (norm_pos_iff.2 (a_ne w nu l))).2 (B1_mono w nu lam l h))

/-- Π_n(s) = ∏_{j<n} (s + j). -/
def Pn (s : ℂ) (n : ℕ) : ℂ := ∏ j ∈ range n, (s + j)

theorem Pn_GammaSeq (s : ℂ) (hs : ∀ j : ℕ, s + j ≠ 0) (n : ℕ) :
    Pn s (n + 1) * GammaSeq s n = (n : ℂ) ^ s * (n.factorial : ℂ) := by
  have : Pn s (n + 1) ≠ 0 := prod_ne_zero_iff.2 fun j _ => hs j
  rw [GammaSeq]
  unfold Pn at *
  field_simp

theorem norm_Pn_ratio (s s' : ℂ) (hre : s.re = s'.re) (hs : ∀ j : ℕ, s + j ≠ 0) (hs' : ∀ j : ℕ, s' + j ≠ 0)
    (n : ℕ) (hn : n ≠ 0) : ‖Pn s' (n + 1)‖ / ‖Pn s (n + 1)‖ = ‖GammaSeq s n‖ / ‖GammaSeq s' n‖ := by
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

theorem tendsto_Pn_ratio (s s' : ℂ) (hre : s.re = s'.re) (hs : ∀ j : ℕ, s + j ≠ 0) (hs' : ∀ j : ℕ, s' + j ≠ 0) :
    Tendsto (fun n => ‖Pn s' n‖ / ‖Pn s n‖) atTop (𝓝 (‖Gamma s‖ / ‖Gamma s'‖)) := by
  have hG' : Gamma s' ≠ 0 := Gamma_ne_zero fun m h => hs' m (by rw [h]; ring)
  have lim : Tendsto (fun n => ‖GammaSeq s n‖ / ‖GammaSeq s' n‖) atTop (𝓝 (‖Gamma s‖ / ‖Gamma s'‖)) :=
    (GammaSeq_tendsto_Gamma s).norm.div (GammaSeq_tendsto_Gamma s').norm (norm_ne_zero_iff.2 hG')
  rw [← tendsto_add_atTop_iff_nat 1]
  refine lim.congr' ?_
  filter_upwards [eventually_ne_atTop 0] with n hn
  exact (norm_Pn_ratio s s' hre hs hs' n hn).symm

theorem rho_eq (w lam nu : ℝ) (n : ℕ) :
    rho w lam nu n = Pn (alpha w lam) n / Pn (alpha w nu) n * (Pn (beta w lam) n / Pn (beta w nu) n) := by
  simp only [rho, T, Pn, ← prod_div_distrib, ← prod_mul_distrib]
  refine prod_congr rfl fun m _ => ?_
  have h1 : (m : ℂ) + 1 ≠ 0 := by norm_cast
  have h2 := alpha_add_ne w nu m
  have h3 := beta_add_ne w nu m
  unfold a
  rw [add_comm (m : ℂ) (alpha w lam), add_comm (m : ℂ) (alpha w nu), add_comm (m : ℂ) (beta w lam),
    add_comm (m : ℂ) (beta w nu)]
  field_simp

/-- P = |Γ(α_ν)Γ(β_ν)/(Γ(α_λ)Γ(β_λ))|, the limit of |ρ^λ_l|. -/
def Plim (w lam nu : ℝ) : ℝ :=
  ‖Gamma (alpha w nu) * Gamma (beta w nu) / (Gamma (alpha w lam) * Gamma (beta w lam))‖

/-- **B2, the limit.** |ρ^λ_l| → |Γ(α_ν)Γ(β_ν)/(Γ(α_λ)Γ(β_λ))| for all real ω, λ, ν. -/
theorem B2_tendsto (w lam nu : ℝ) : Tendsto (fun l => ‖rho w lam nu l‖) atTop (𝓝 (Plim w lam nu)) := by
  have hA := tendsto_Pn_ratio (alpha w nu) (alpha w lam) (by simp [alpha]) (alpha_add_ne w nu)
    (alpha_add_ne w lam)
  have hB := tendsto_Pn_ratio (beta w nu) (beta w lam) (by simp [beta]) (beta_add_ne w nu) (beta_add_ne w lam)
  have e : Plim w lam nu = ‖Gamma (alpha w nu)‖ / ‖Gamma (alpha w lam)‖ *
      (‖Gamma (beta w nu)‖ / ‖Gamma (beta w lam)‖) := by
    rw [Plim, norm_div, norm_mul, norm_mul, div_mul_div_comm]
  rw [e]
  refine (hA.mul hB).congr fun n => ?_
  simp only [rho_eq, norm_mul, norm_div]

theorem B2_le_Plim (w lam nu : ℝ) (h : |nu| ≤ |lam|) (l : ℕ) : ‖rho w lam nu l‖ ≤ Plim w lam nu :=
  (B2_mono w lam nu h).ge_of_tendsto (B2_tendsto w lam nu) l

/-- |Γ(½ + iy)|² = π/cosh πy (DLMF 5.4.4). -/
theorem norm_Gamma_half_sq (y : ℝ) : ‖Gamma (1 / 2 + y * I)‖ ^ 2 = Real.pi / Real.cosh (Real.pi * y) := by
  apply Complex.ofReal_injective
  have hc : (starRingEnd ℂ) (1 / 2 + y * I) = 1 - (1 / 2 + y * I) := by
    apply Complex.ext <;> norm_num
  rw [← Complex.normSq_eq_norm_sq, ← Complex.mul_conj, ← Gamma_conj, hc, Gamma_mul_Gamma_one_sub]
  rw [show (Real.pi : ℂ) * (1 / 2 + y * I) = Real.pi / 2 + (Real.pi * y : ℝ) * I by push_cast; ring,
    Complex.sin_add, Complex.sin_pi_div_two, Complex.cos_pi_div_two, Complex.cos_mul_I]
  push_cast
  ring

/-- |Γ(1 + iy)|² = πy/sinh πy for y ≠ 0 (DLMF 5.4.3). -/
theorem norm_Gamma_one_sq (y : ℝ) (hy : y ≠ 0) :
    ‖Gamma (1 + y * I)‖ ^ 2 = Real.pi * y / Real.sinh (Real.pi * y) := by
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

theorem alpha_eq (w nu : ℝ) : alpha w nu = 1 / 2 + ((nu * w / 2 : ℝ) : ℂ) * I := by
  simp only [alpha]; push_cast; ring

theorem beta_eq (w nu : ℝ) : beta w nu = 1 + ((nu * w / 2 : ℝ) : ℂ) * I := by
  simp only [beta]; push_cast; ring

/-- |Γ(α_ν)Γ(β_ν)|² = π²νω/sinh(πνω) for νω ≠ 0. -/
theorem norm_Gamma_ab_sq (w nu : ℝ) (h : nu * w ≠ 0) :
    ‖Gamma (alpha w nu) * Gamma (beta w nu)‖ ^ 2 = Real.pi ^ 2 * (nu * w) / Real.sinh (Real.pi * (nu * w)) := by
  have hy : nu * w / 2 ≠ 0 := by positivity
  rw [norm_mul, mul_pow, alpha_eq, beta_eq, norm_Gamma_half_sq, norm_Gamma_one_sq _ hy,
    show Real.pi * (nu * w) = 2 * (Real.pi * (nu * w / 2)) by ring, Real.sinh_two_mul]
  have hc := Real.cosh_pos (Real.pi * (nu * w / 2))
  have hs : Real.sinh (Real.pi * (nu * w / 2)) ≠ 0 := by
    rw [Ne, Real.sinh_eq_zero]; exact mul_ne_zero Real.pi_ne_zero hy
  field_simp

/-- **B2(ii), the closed form.** P_{ν+2}² = ν sinh(π(ν + 2)ω)/((ν + 2) sinh(πνω)) for ν > 0 and ω ≠ 0. -/
theorem Plim_sq (w nu : ℝ) (hw : w ≠ 0) (hnu : 0 < nu) :
    Plim w (nu + 2) nu ^ 2 =
      nu * Real.sinh (Real.pi * ((nu + 2) * w)) / ((nu + 2) * Real.sinh (Real.pi * (nu * w))) := by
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

/-- sinh(A + B)/sinh A ≤ e^B/(1 − e^{−2A}) for A > 0. -/
theorem sinh_ratio_le (A B : ℝ) (hA : 0 < A) :
    Real.sinh (A + B) / Real.sinh A ≤ Real.exp B / (1 - Real.exp (-(2 * A))) := by
  have hs : 0 < Real.sinh A := Real.sinh_pos_iff.2 hA
  have he : Real.exp (-(2 * A)) < 1 := Real.exp_lt_one_iff.2 (by linarith)
  rw [div_le_div_iff₀ hs (by linarith), Real.sinh_eq, Real.sinh_eq]
  have hAA : Real.exp A * Real.exp (-A) = 1 := by rw [← Real.exp_add]; simp
  have k : Real.exp B * (Real.exp A - Real.exp (-A)) = Real.exp (A + B) * (1 - Real.exp (-(2 * A))) := by
    rw [Real.exp_add, show -(2 * A) = -A + -A by ring, Real.exp_add]
    linear_combination (Real.exp B * Real.exp (-A)) * hAA
  have hpos : 0 ≤ Real.exp (-(A + B)) * (1 - Real.exp (-(2 * A))) := mul_nonneg (Real.exp_pos _).le (by linarith)
  nlinarith [k, hpos]

/-- **B2(ii), the bound.** P_{ν+2}² ≤ e^{2πω}/(1 − e^{−2πνω}) for ν > 0 and ω > 0. -/
theorem Plim_sq_le (w nu : ℝ) (hw : 0 < w) (hnu : 0 < nu) :
    Plim w (nu + 2) nu ^ 2 ≤ Real.exp (2 * Real.pi * w) / (1 - Real.exp (-(2 * Real.pi * nu * w))) := by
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

theorem pi_ω_eq : Real.pi * ω = 2 * Real.pi ^ 2 / 1.64389375 := by unfold ω; ring

theorem pi_ω_le : Real.pi * ω ≤ 12.0075940445 := by
  rw [pi_ω_eq, div_le_iff₀ (by norm_num)]
  nlinarith [Real.pi_lt_d20, Real.pi_pos]

theorem pi_ω_ge : 12 ≤ Real.pi * ω := by
  rw [pi_ω_eq, le_div_iff₀ (by norm_num)]
  nlinarith [Real.pi_gt_d6, Real.pi_pos]

/-- e^{πω} ≤ 163995.5 at the physical ω (e^{πω} = 163995.46). -/
theorem exp_pi_ω_le : Real.exp (Real.pi * ω) ≤ 163995.5 := by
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

/-- e^{−y} ≤ 10⁻⁸ for y ≥ 72. -/
theorem exp_neg_le (y : ℝ) (hy : 72 ≤ y) : Real.exp (-y) ≤ 1 / 10 ^ 8 := by
  have h9 : (10 : ℝ) ≤ Real.exp 9 := by linarith [Real.add_one_le_exp 9]
  have h72 : (10 : ℝ) ^ 8 ≤ Real.exp 72 := by
    rw [show (72 : ℝ) = (8 : ℕ) * 9 by norm_num, Real.exp_nat_mul]
    exact pow_le_pow_left₀ (by norm_num) h9 8
  rw [Real.exp_neg, ← one_div]
  exact one_div_le_one_div_of_le (by norm_num) (h72.trans (Real.exp_le_exp.2 hy))

/-- **B2(ii) at the physical ω.** P_{ν+2} ≤ 1.63996×10⁵ = `Psup` for every real ν ≥ 3 (§10.2's P). -/
theorem P_le (nu : ℝ) (hnu : 3 ≤ nu) : Plim ω (nu + 2) nu ≤ Psup := by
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

/-- `tail_minus`'s weight for the family ν − 2: |ρ^{ν−2}_l| ≤ 1 for ν ≥ 1 (B2(i)). -/
theorem weight_minus (w nu : ℝ) (hnu : 1 ≤ nu) (l : ℕ) : ‖rho w (nu - 2) nu l‖ ≤ 1 :=
  B2_le_one w (nu - 2) nu (by rw [abs_of_pos (by linarith : (0 : ℝ) < nu)]; exact abs_le.2 ⟨by linarith, by linarith⟩) l

/-- `tail_plus`'s weight hypothesis for the family ν + 2, at index 0 of its ρ: |ρ^{ν+2}_j| ν ≤ `Psup` ν for
ν ≥ 3. -/
theorem weight_plus (nu j : ℕ) (hnu : 3 ≤ nu) : ‖rho ω ((nu : ℝ) + 2) nu j‖ * (nu : ℝ) ^ 1 ≤ Psup * nu := by
  have h3 : (3 : ℝ) ≤ nu := by exact_mod_cast hnu
  rw [pow_one]
  refine mul_le_mul_of_nonneg_right ((B2_le_Plim ω _ _ ?_ j).trans (P_le nu h3)) (by positivity)
  rw [abs_of_pos (by linarith), abs_of_pos (by linarith)]
  linarith

/-! ### B3, the reduction -/

theorem a_neg (w lam : ℝ) (m : ℕ) : a w (-lam) m = (starRingEnd ℂ) (a w lam m) := by
  simp [a, alpha, beta, map_div₀, map_ofNat]

theorem T_neg (w lam : ℝ) (n : ℕ) : T w (-lam) n = (starRingEnd ℂ) (T w lam n) := by
  simp only [T, map_prod, a_neg]

/-- |T^{±1}_n| = t_n, since T^{−1} is the conjugate of T^1 for real ω. -/
theorem norm_T_pm (w p : ℝ) (hp : |p| = 1) (n : ℕ) : ‖T w p n‖ = t w n := by
  rcases (abs_eq zero_le_one).1 hp with h | h <;> subst h
  · exact (t_eq_norm_T w n).symm
  · rw [T_neg, Complex.norm_conj, t_eq_norm_T]

theorem norm_T_rho (w mu nu : ℝ) (k : ℕ) : ‖T w mu k‖ = ‖rho w mu nu k‖ * ‖T w nu k‖ := by
  rw [rho, norm_div, div_mul_cancel₀ _ (norm_ne_zero_iff.2 (T_ne w nu k))]

/-- |T^ν_k|/|T^ν_N| = ∏_{m=k}^{N−1} 1/|a^ν_m| ≤ t_k/t_N for k ≤ N and |ν| ≥ 1, by B1. -/
theorem B3_ratio (w nu : ℝ) (hnu : 1 ≤ |nu|) {k N : ℕ} (hkN : k ≤ N) :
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

/-- **B3.** With background factors of labels ±1 and the perturbation's factor at index c ≤ N, where
|ρ^μ_c| ≤ P: |T^p_a T^q_b T^μ_c|/|T^ν_N| ≤ P t_a t_b t_c/t_N, for |ν| ≥ 1. -/
theorem B3 (w nu mu p q P : ℝ) (hnu : 1 ≤ |nu|) (hp : |p| = 1) (hq : |q| = 1) {i k c N : ℕ} (hc : c ≤ N)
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

/-- B3 with P_μ = 1 for |μ| ≤ |ν| (μ = ν − 2 and μ = ν), by B2(i). -/
theorem B3_le (w nu mu p q : ℝ) (hnu : 1 ≤ |nu|) (hmu : |mu| ≤ |nu|) (hp : |p| = 1) (hq : |q| = 1)
    {i k c N : ℕ} (hc : c ≤ N) :
    ‖T w p i * T w q k * T w mu c‖ / ‖T w nu N‖ ≤ 1 * (t w i * t w k * t w c / t w N) :=
  B3 w nu mu p q 1 hnu hp hq hc (B2_le_one w mu nu hmu c)

/-- B3 with P_μ = P_{ν+2} for μ = ν + 2, ν ≥ 1, by B2(ii). -/
theorem B3_plus (w nu p q : ℝ) (hnu : 1 ≤ nu) (hp : |p| = 1) (hq : |q| = 1) {i k c N : ℕ} (hc : c ≤ N) :
    ‖T w p i * T w q k * T w (nu + 2) c‖ / ‖T w nu N‖ ≤ Plim w (nu + 2) nu * (t w i * t w k * t w c / t w N) :=
  B3 w nu (nu + 2) p q _ (by rw [abs_of_pos (by linarith)]; exact hnu) hp hq hc
    (B2_le_Plim w (nu + 2) nu (by rw [abs_of_pos (by linarith), abs_of_pos (by linarith)]; linarith) c)

/-- B3 at the physical ω for μ = ν + 2 and ν ≥ 3, with §10.2's P = `Psup`. -/
theorem B3_phys (nu p q : ℝ) (hnu : 3 ≤ nu) (hp : |p| = 1) (hq : |q| = 1) {i k c N : ℕ} (hc : c ≤ N) :
    ‖T ω p i * T ω q k * T ω (nu + 2) c‖ / ‖T ω nu N‖ ≤ Psup * (t ω i * t ω k * t ω c / t ω N) :=
  B3 ω nu (nu + 2) p q _ (by rw [abs_of_pos (by linarith)]; linarith) hp hq hc
    ((B2_le_Plim ω (nu + 2) nu (by rw [abs_of_pos (by linarith), abs_of_pos (by linarith)]; linarith) c).trans
      (P_le nu hnu))

/-! ### Controls: false statements proved false -/

theorem norm_a_sq (w lam : ℝ) (m : ℕ) :
    ‖a w lam m‖ ^ 2 =
      (((m : ℝ) + 1 / 2) ^ 2 + (lam * w / 2) ^ 2) * (((m : ℝ) + 1) ^ 2 + (lam * w / 2) ^ 2) / ((m : ℝ) + 1) ^ 2 := by
  rw [norm_a, div_pow, mul_pow, Real.sq_sqrt (by positivity), Real.sq_sqrt (by positivity)]

theorem rho_one_gt : 1 < ‖rho 1 3 1 1‖ := by
  have h := norm_rho_succ 1 3 1 0
  rw [rho_zero, norm_one, one_mul] at h
  rw [h, one_lt_div (norm_pos_iff.2 (a_ne 1 1 0))]
  refine (pow_lt_pow_iff_left₀ (norm_nonneg _) (norm_nonneg _) two_ne_zero).1 ?_
  rw [norm_a_sq, norm_a_sq]
  norm_num

/-- B2(i) needs |λ| ≤ |ν|: for λ = 3, ν = 1, ω = 1 the weight exceeds 1. -/
theorem B2i_control : ¬ ∀ l, ‖rho 1 3 1 l‖ ≤ 1 := fun h => absurd (h 1) (not_le.2 rho_one_gt)

/-- B3 needs a weight for μ = ν + 2: P_{ν+2} ≠ 1 (ν = 1, ω = 1). -/
theorem Plim_control : Plim 1 3 1 ≠ 1 := by
  intro h
  have := B2_le_Plim 1 3 1 (by norm_num) 1
  rw [h] at this
  exact absurd this (not_le.2 rho_one_gt)

/-- B2(ii)'s closed form with ν and ν + 2 exchanged is false. -/
theorem Plim_sq_control : ¬ ∀ w nu : ℝ, w ≠ 0 → 0 < nu →
    Plim w (nu + 2) nu ^ 2 =
      (nu + 2) * Real.sinh (Real.pi * (nu * w)) / (nu * Real.sinh (Real.pi * ((nu + 2) * w))) := by
  intro h
  have e1 := Plim_sq 1 1 one_ne_zero one_pos
  have e2 := h 1 1 one_ne_zero one_pos
  have h3 : (1 : ℝ) + 2 = 3 := by norm_num
  simp only [h3, mul_one] at e1 e2
  have hP : 1 < Plim 1 3 1 := lt_of_lt_of_le rho_one_gt (B2_le_Plim 1 3 1 (by norm_num) 1)
  have s1 : Real.sinh Real.pi ≠ 0 := by rw [Ne, Real.sinh_eq_zero]; exact Real.pi_ne_zero
  have s2 : Real.sinh (Real.pi * 3) ≠ 0 := by
    rw [Ne, Real.sinh_eq_zero]; exact mul_ne_zero Real.pi_ne_zero (by norm_num)
  have hX : 1 < Plim 1 3 1 ^ 2 := one_lt_pow₀ hP two_ne_zero
  have hprod : Plim 1 3 1 ^ 2 * Plim 1 3 1 ^ 2 = 1 := by
    calc Plim 1 3 1 ^ 2 * Plim 1 3 1 ^ 2
        = 1 * Real.sinh (Real.pi * 3) / (3 * Real.sinh Real.pi) *
          (3 * Real.sinh Real.pi / (1 * Real.sinh (Real.pi * 3))) := by
          nth_rewrite 1 [e1]; rw [e2]
      _ = 1 := by field_simp
  nlinarith only [hX, hprod]

/-- B3's ratio needs |ν| ≥ 1: at ν = 0, ω = 1 it fails for k = 0, N = 1. -/
theorem B3_control : ¬ (‖T 1 0 0‖ / ‖T 1 0 1‖ ≤ t 1 0 / t 1 1) := by
  intro h
  simp only [T, t, range_zero, prod_empty, range_one, prod_singleton, norm_one] at h
  have hr := r_pos 1 0
  have ha := norm_pos_iff.2 (a_ne 1 0 0)
  rw [div_le_div_iff₀ ha hr, one_mul, one_mul] at h
  have h2 : r 1 0 ^ 2 ≤ ‖a 1 0 0‖ ^ 2 := pow_le_pow_left₀ hr.le h 2
  rw [r, norm_a_sq, norm_a_sq] at h2
  norm_num at h2

end

end DSS.Route3
