import DSS

/-!
#1135: 16 mutated statements under the proof scripts of the true ones in `DSS/Route3Linear.lean` (the linearity of the
model's ΔR_j in the amplitude p; FORMAL.md row 21). This file must NOT compile. From `lean/`:

    lake env lean review/MustFail1135wa.lean      -- exit 1, with 19 errors (a script can fail at several steps)

It shows that those proof scripts do not close a false goal. Each mutated statement is false at the point its docstring
names. Made by the scratch script `mkreview1135wa.py`, which copies each true theorem and changes only its statement;
the controls are not copied.
-/

namespace DSS.Route3Linear

open Complex Finset DSS.Route3 DSS.Route3Interior DSS.Route3Split

open DSS.Route3Cancel (Inputs)

noncomputable section

variable {ι : Type*} [Fintype ι]

/-- without b: false at a = 1, b = 2, u = v = 1, m = 1, where lapG 1 1 1 = 1/8, 2/8 against 1/8. -/
theorem wrong_lapG_mul (a b : ℂ) (u v : ℕ → ℂ) (m : ℕ) :
    lapG (fun l => a * u l) (fun l => b * v l) m = a * lapG u v m := by
  simp only [lapG]
  rw [← mul_div_assoc, mul_sum]
  congr 1
  exact sum_congr rfl fun _ _ => by ring

/-- c + X in place of cX: false at c = 1, d = 0, where Xf 0 = 0, 0 against 1. -/
theorem wrong_Xf_mul (c d : ℂ) (w lam : ℝ) : Xf (c * d) w lam = fun l => c + Xf d w lam l :=
  funext fun _ => mul_assoc c d _

omit [Fintype ι] in
/-- p² in place of p: false at p = 2 with degrees (1, 0, 0) and ok n = (n = 1), 2 against 4. -/
theorem wrong_pow3 (M : Inputs ι) (hok : ∀ n, M.ok n = true → n = 1) (p : ℂ) (a b c : ι)
    (h : M.ok (M.g a + M.g b + M.g c) = true) : p ^ M.g a * p ^ M.g b * p ^ M.g c = p ^ 2 := by
  rw [← pow_add, ← pow_add, hok _ h, pow_one]

/-- + 1 on the right: false at j = 0 for every M, where Ss_0 is an empty sum, 0 against 1. -/
theorem wrong_Ss_scale (M : Inputs ι) (hok : ∀ n, M.ok n = true → n = 1) (p : ℂ) (w nu : ℝ) (j : ℕ) :
    Ss (scale M p) w nu j = p * Ss M w nu j + 1 := by
  simp only [Ss, mul_sum]
  refine sum_congr rfl fun a _ => sum_congr rfl fun b _ => sum_congr rfl fun c _ => ?_
  by_cases h : M.adm nu a b c
  · rw [ite_eq_left (show (scale M p).adm nu a b c from h), ite_eq_left h, mul_sum]
    refine sum_congr rfl fun i _ => ?_
    dsimp only [scale]
    rw [Xf_mul, Xf_mul, Xf_mul, lapG_mul]
    linear_combination (lapG (Xf (M.d a) w (M.lam a)) (Xf (M.d b) w (M.lam b)) i
      * ((2 * ((j - i : ℕ) : ℂ) + 1 + M.lam c * w * I) * Xf (M.d c) w (M.lam c) (j - i))) * pow3 M hok p a b c h.1
  · rw [ite_eq_right (show ¬ (scale M p).adm nu a b c from h), ite_eq_right h, mul_zero]

/-- + 1 on the right: false on the empty input type ι = Fin 0, where both sides' sums are empty and the left side is 0,
0 against 1. -/
theorem wrong_Sd_scale (M : Inputs ι) (hok : ∀ n, M.ok n = true → n = 1) (p : ℂ) (w nu : ℝ) (j : ℕ) :
    Sd (scale M p) w nu j = p * Sd M w nu j + 1 := by
  simp only [Sd, mul_sum]
  refine sum_congr rfl fun a _ => sum_congr rfl fun b _ => sum_congr rfl fun c _ => ?_
  by_cases h : M.adm nu a b c
  · rw [ite_eq_left (show (scale M p).adm nu a b c from h), ite_eq_left h, mul_sum]
    refine sum_congr rfl fun i _ => ?_
    dsimp only [scale]
    rw [Xf_mul, Xf_mul, Xf_mul, lapG_mul]
    linear_combination (lapG (Xf (M.d a) w (M.lam a)) (Xf (M.d b) w (M.lam b)) i
      * Xf (M.d c) w (M.lam c) (j + 1 - i)) * pow3 M hok p a b c h.1
  · rw [ite_eq_right (show ¬ (scale M p).adm nu a b c from h), ite_eq_right h, mul_zero]

/-- + 1 on the right: false at j = 0 for every M, where d̃_0 = 0, 0 against 1. -/
theorem wrong_d3_scale (M : Inputs ι) (hok : ∀ n, M.ok n = true → n = 1) (p : ℂ) (w nu : ℝ) (j : ℕ) :
    d3 (scale M p) w nu j = p * d3 M w nu j + 1 := by
  induction j with
  | zero => simp [d3]
  | succ j ih =>
    simp only [d3]
    rw [ih, Ss_scale M hok, Sd_scale M hok]
    ring

/-- + 1 on the right: false at ι = Fin 1 with ok = false, where F² = 0 and the left side is 0, 0 against 1. -/
theorem wrong_F2_scale (M : Inputs ι) (hok : ∀ n, M.ok n = true → n = 1) (p : ℂ) (nu : ℝ) (r : ι) :
    (scale M p).F2 nu r * (scale M p).d r = p * (M.F2 nu r * M.d r) + 1 := by
  simp only [Inputs.F2, sum_mul, mul_sum]
  refine sum_congr rfl fun a _ => sum_congr rfl fun b _ => ?_
  by_cases h : M.ok (M.g a + M.g b + M.g r) = true ∧ M.lam a + M.lam b = nu - M.lam r
  · rw [ite_eq_left (show (scale M p).ok ((scale M p).g a + (scale M p).g b + (scale M p).g r) = true
        ∧ (scale M p).lam a + (scale M p).lam b = nu - (scale M p).lam r from h), ite_eq_left h]
    dsimp only [scale]
    linear_combination (M.d a * M.d b * M.d r / 4) * pow3 M hok p a b r h.1
  · rw [ite_eq_right (show ¬ ((scale M p).ok ((scale M p).g a + (scale M p).g b + (scale M p).g r) = true
        ∧ (scale M p).lam a + (scale M p).lam b = nu - (scale M p).lam r) from h), ite_eq_right h, zero_mul, zero_mul,
      mul_zero]

/-- + 1 on the right: false at ι = Fin 1 with ok = false, where F² = 0 and the left side is 0, so E = 0, 0 against 1. -/
theorem wrong_E_scale (M : Inputs ι) (hok : ∀ n, M.ok n = true → n = 1) (p : ℂ) (w nu : ℝ) (r : ι) (j : ℕ) :
    E (scale M p) w nu r * Xf ((scale M p).d r) w (M.lam r) j = p * (E M w nu r * Xf (M.d r) w (M.lam r) j) + 1 := by
  have hF := F2_scale M hok p nu r
  simp only [E, Xf]
  by_cases h : nu - M.lam r = 0
  · rw [ite_eq_left (show nu - (scale M p).lam r = 0 from h), ite_eq_left h, zero_mul, zero_mul, mul_zero]
  · rw [ite_eq_right (show ¬ nu - (scale M p).lam r = 0 from h), ite_eq_right h]
    dsimp only [scale] at hF ⊢
    linear_combination (-(T w (M.lam r) j) / (I * (nu - M.lam r) * w)) * hF

/-- + 1 on the right: false on the empty input type ι = Fin 0, where both sides' sums are empty and the left side is 0,
0 against 1. -/
theorem wrong_dpsi_scale (M : Inputs ι) (hok : ∀ n, M.ok n = true → n = 1) (p : ℂ) (w nu : ℝ) (j : ℕ) :
    dpsi (scale M p) w nu j = p * dpsi M w nu j + 1 := by
  simp only [dpsi, mul_sum]
  refine sum_congr rfl fun r _ => ?_
  have hF := F2_scale M hok p nu r
  by_cases h : M.lam r = nu
  · rw [ite_eq_left (show (scale M p).lam r = nu from h), ite_eq_left h]
    dsimp only [scale] at hF ⊢
    linear_combination ((((j : ℂ) + alpha w nu)⁻¹ + ((j : ℂ) + beta w nu)⁻¹) / 2) * hF
  · rw [ite_eq_right (show ¬ (scale M p).lam r = nu from h), ite_eq_right h, mul_zero]

/-- + 1 on the right: false on the empty input type ι = Fin 0, where both sides' sums are empty and the left side is 0
(d̃ = 0 there), 0 against 1. -/
theorem wrong_R_scale (M : Inputs ι) (hok : ∀ n, M.ok n = true → n = 1) (p : ℂ) (w nu : ℝ) (j : ℕ) :
    R (scale M p) w nu j = p * R M w nu j + 1 := by
  have hE := fun r => E_scale M hok p w nu r j
  simp only [R, d3_scale M hok, mul_add, mul_sum]
  congr 1
  · ring
  · refine sum_congr rfl fun r _ => ?_
    have := hE r
    simp only [scale] at this ⊢
    rw [this]
    ring

/-- + 1 on the right: false on the empty input type ι = Fin 0, where both sides' sums are empty and the left side is 0
(d̃ = 0 there), 0 against 1. -/
theorem wrong_dR_scale (M : Inputs ι) (hok : ∀ n, M.ok n = true → n = 1) (p : ℂ) (w nu : ℝ) (j : ℕ) :
    dR (scale M p) w nu j = p * dR M w nu j + 1 := by
  simp only [dR, R_scale M hok, dpsi_scale M hok]
  ring

/-- 2p in place of p: false at p = 1, where the third amplitude is 1 on the left and 2 on the right. -/
theorem wrong_M3_scale (mu : ℝ) (p : ℂ) : M3 mu p = scale (M3 mu 1) (2 * p) := by
  simp only [M3, scale, Inputs.mk.injEq, true_and, and_true]
  funext r
  fin_cases r <;> simp [amp, deg]

/-- n = 2 in place of n = 1: false at n = 1, where ok 1 = true. -/
theorem wrong_ok_M3 (mu : ℝ) (n : ℕ) (h : (M3 mu 1).ok n = true) : n = 2 := by
  simpa [M3] using h

/-- + 1 on the right: false at p = 1 for every μ, w, ν, j, x against x + 1. -/
theorem wrong_dR_M3 (mu : ℝ) (p : ℂ) (w nu : ℝ) (j : ℕ) : dR (M3 mu p) w nu j = p * dR (M3 mu 1) w nu j + 1 := by
  rw [M3_scale mu p]
  exact dR_scale (M3 mu 1) (ok_M3 mu) p w nu j

/-- + 1 on the right: false at p = 1 for every μ, w, ν, j, x against x + 1. -/
theorem wrong_norm_dR_M3 (mu : ℝ) (p : ℂ) (w nu : ℝ) (j : ℕ) :
    ‖dR (M3 mu p) w nu j‖ = ‖p‖ * ‖dR (M3 mu 1) w nu j‖ + 1 := by
  rw [dR_M3, norm_mul]

/-- c³/4 in place of c³/8: false at c = 1. -/
theorem wrong_dR_cube (c : ℂ) : dR (Mcube c) 0 0 0 = c ^ 3 / 4 := by
  simp [dR, R, d3, Ss, Sd, E, dpsi, Xf, lapG, Inputs.F2, Inputs.adm, Mcube, T, a, alpha, beta]
  ring

end

end DSS.Route3Linear
