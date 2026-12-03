import DSS.Route3Split

/-!
# P6 route 3: the one-step model is linear in the perturbation's amplitude (notes/P6_route3.md §10–11; #1135)

The model `Route3Split.dR` keeps the products of inputs whose total degree passes the filter `ok`. When every kept
degree is 1, scaling each amplitude d₀^r by p^{g_r} scales every kept product of three inputs by p, and with it the
convolutions Ss_j and Sd_j, the order-3 sequence d̃_j, the de-mixing terms E_r X^r_j and the ψ terms, so ΔR_j/K_ν
scales by p. For §10's inputs (+1, −1, μ) with amplitudes (−i, i, p) and degrees (0, 0, 1) this is
ΔR_j(p) = p ΔR_j(1), so |ΔR_j/K_ν|/|p| does not depend on p.

What is proved, for any finite inputs, real ω and ν, and every j:

1. `dR_scale`: ΔR_j/K_ν of the inputs scaled by p^{g_r} (`scale`) is p ΔR_j/K_ν, if `ok n` holds only for n = 1.
   The steps are `lapG_mul` (the lapse is bilinear), `Ss_scale`, `Sd_scale`, `d3_scale`, `F2_scale` (F²_r d₀^r),
   `E_scale`, `dpsi_scale` and `R_scale`.
2. `M3_scale`, `dR_M3`: `M3 μ p` is `M3 μ 1` scaled by p, so dR (M3 μ p) = p · dR (M3 μ 1).

Control, a false statement proved false: `control_scale_filter`, linearity without the degree filter. A single input
of label 0 and degree 1 with every degree kept has ΔR₀/K₀ = d³/8 at ω = 0 (`dR_cube`), so scaling d by 2
multiplies ΔR₀ by 8, not by 2.
-/

namespace DSS.Route3Linear

open Complex Finset DSS.Route3 DSS.Route3Interior DSS.Route3Split
open DSS.Route3Cancel (Inputs)

noncomputable section

variable {ι : Type*} [Fintype ι]

/-- The inputs with each amplitude d₀^r scaled by p^{g_r}: labels, degrees and the filter stay. -/
def scale (M : Inputs ι) (p : ℂ) : Inputs ι := ⟨M.lam, fun r => p ^ M.g r * M.d r, M.g, M.ok⟩

/-- The lapse g_m = Σ_{l<m} u_l v_{m−1−l}/(8m) is bilinear. -/
theorem lapG_mul (a b : ℂ) (u v : ℕ → ℂ) (m : ℕ) :
    lapG (fun l => a * u l) (fun l => b * v l) m = a * b * lapG u v m := by
  simp only [lapG]
  rw [← mul_div_assoc, mul_sum]
  congr 1
  exact sum_congr rfl fun _ _ => by ring

theorem Xf_mul (c d : ℂ) (w lam : ℝ) : Xf (c * d) w lam = fun l => c * Xf d w lam l :=
  funext fun _ => mul_assoc c d _

omit [Fintype ι] in
/-- A kept product of three inputs has degree 1, so its scale factor is p. -/
theorem pow3 (M : Inputs ι) (hok : ∀ n, M.ok n = true → n = 1) (p : ℂ) (a b c : ι)
    (h : M.ok (M.g a + M.g b + M.g c) = true) : p ^ M.g a * p ^ M.g b * p ^ M.g c = p := by
  rw [← pow_add, ← pow_add, hok _ h, pow_one]

theorem Ss_scale (M : Inputs ι) (hok : ∀ n, M.ok n = true → n = 1) (p : ℂ) (w nu : ℝ) (j : ℕ) :
    Ss (scale M p) w nu j = p * Ss M w nu j := by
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

theorem Sd_scale (M : Inputs ι) (hok : ∀ n, M.ok n = true → n = 1) (p : ℂ) (w nu : ℝ) (j : ℕ) :
    Sd (scale M p) w nu j = p * Sd M w nu j := by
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

/-- **The order-3 sequence is linear:** d̃_j of the scaled inputs is p d̃_j. -/
theorem d3_scale (M : Inputs ι) (hok : ∀ n, M.ok n = true → n = 1) (p : ℂ) (w nu : ℝ) (j : ℕ) :
    d3 (scale M p) w nu j = p * d3 M w nu j := by
  induction j with
  | zero => simp [d3]
  | succ j ih =>
    simp only [d3]
    rw [ih, Ss_scale M hok, Sd_scale M hok]
    ring

/-- F²_r d₀^r scales by p: each of its products d₀^p d₀^q d₀^r is kept with total degree 1. -/
theorem F2_scale (M : Inputs ι) (hok : ∀ n, M.ok n = true → n = 1) (p : ℂ) (nu : ℝ) (r : ι) :
    (scale M p).F2 nu r * (scale M p).d r = p * (M.F2 nu r * M.d r) := by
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

theorem E_scale (M : Inputs ι) (hok : ∀ n, M.ok n = true → n = 1) (p : ℂ) (w nu : ℝ) (r : ι) (j : ℕ) :
    E (scale M p) w nu r * Xf ((scale M p).d r) w (M.lam r) j = p * (E M w nu r * Xf (M.d r) w (M.lam r) j) := by
  have hF := F2_scale M hok p nu r
  simp only [E, Xf]
  by_cases h : nu - M.lam r = 0
  · rw [ite_eq_left (show nu - (scale M p).lam r = 0 from h), ite_eq_left h, zero_mul, zero_mul, mul_zero]
  · rw [ite_eq_right (show ¬ nu - (scale M p).lam r = 0 from h), ite_eq_right h]
    dsimp only [scale] at hF ⊢
    linear_combination (-(T w (M.lam r) j) / (I * (nu - M.lam r) * w)) * hF

theorem dpsi_scale (M : Inputs ι) (hok : ∀ n, M.ok n = true → n = 1) (p : ℂ) (w nu : ℝ) (j : ℕ) :
    dpsi (scale M p) w nu j = p * dpsi M w nu j := by
  simp only [dpsi, mul_sum]
  refine sum_congr rfl fun r _ => ?_
  have hF := F2_scale M hok p nu r
  by_cases h : M.lam r = nu
  · rw [ite_eq_left (show (scale M p).lam r = nu from h), ite_eq_left h]
    dsimp only [scale] at hF ⊢
    linear_combination ((((j : ℂ) + alpha w nu)⁻¹ + ((j : ℂ) + beta w nu)⁻¹) / 2) * hF
  · rw [ite_eq_right (show ¬ (scale M p).lam r = nu from h), ite_eq_right h, mul_zero]

theorem R_scale (M : Inputs ι) (hok : ∀ n, M.ok n = true → n = 1) (p : ℂ) (w nu : ℝ) (j : ℕ) :
    R (scale M p) w nu j = p * R M w nu j := by
  have hE := fun r => E_scale M hok p w nu r j
  simp only [R, d3_scale M hok, mul_add, mul_sum]
  congr 1
  · ring
  · refine sum_congr rfl fun r _ => ?_
    have := hE r
    simp only [scale] at this ⊢
    rw [this]
    ring

/-- **The increment is linear:** ΔR_j/K_ν of the inputs scaled by p^{g_r} is p ΔR_j/K_ν, when only degree 1
is kept. -/
theorem dR_scale (M : Inputs ι) (hok : ∀ n, M.ok n = true → n = 1) (p : ℂ) (w nu : ℝ) (j : ℕ) :
    dR (scale M p) w nu j = p * dR M w nu j := by
  simp only [dR, R_scale M hok, dpsi_scale M hok]
  ring

/-- §10's inputs: amp p r = p^{deg r} amp 1 r, so `M3 μ p` is `M3 μ 1` scaled by p. -/
theorem M3_scale (mu : ℝ) (p : ℂ) : M3 mu p = scale (M3 mu 1) p := by
  simp only [M3, scale, Inputs.mk.injEq, true_and, and_true]
  funext r
  fin_cases r <;> simp [amp, deg]

theorem ok_M3 (mu : ℝ) (n : ℕ) (h : (M3 mu 1).ok n = true) : n = 1 := by
  simpa [M3] using h

/-- **ΔR_j(p) = p ΔR_j(1)** for §10's model, every complex p, real ω and ν, and every j. -/
theorem dR_M3 (mu : ℝ) (p : ℂ) (w nu : ℝ) (j : ℕ) : dR (M3 mu p) w nu j = p * dR (M3 mu 1) w nu j := by
  rw [M3_scale mu p]
  exact dR_scale (M3 mu 1) (ok_M3 mu) p w nu j

theorem norm_dR_M3 (mu : ℝ) (p : ℂ) (w nu : ℝ) (j : ℕ) :
    ‖dR (M3 mu p) w nu j‖ = ‖p‖ * ‖dR (M3 mu 1) w nu j‖ := by
  rw [dR_M3, norm_mul]

/-! ## Control: false statements proved false -/

/-- One input of label 0, amplitude c and degree 1, with every degree kept. -/
def Mcube (c : ℂ) : Inputs (Fin 1) := ⟨fun _ => 0, fun _ => c, fun _ => 1, fun _ => true⟩

/-- Its increment at ν = 0, ω = 0, j = 0 is c³/8: R₁ = −c³/4 (from Sd₀ = c³/8) and Δψ₀ = 3c³/8. -/
theorem dR_cube (c : ℂ) : dR (Mcube c) 0 0 0 = c ^ 3 / 8 := by
  simp [dR, R, d3, Ss, Sd, E, dpsi, Xf, lapG, Inputs.F2, Inputs.adm, Mcube, T, a, alpha, beta]
  ring

/-- Control: without the degree filter the increment is not linear in the amplitudes. -/
theorem control_scale_filter :
    ¬ ∀ (M : Inputs (Fin 1)) (p : ℂ) (w nu : ℝ) (j : ℕ), dR (scale M p) w nu j = p * dR M w nu j := by
  intro h
  have h1 := h (Mcube 1) 2 0 0 0
  have e : scale (Mcube 1) 2 = Mcube 2 := by simp [scale, Mcube]
  rw [e, dR_cube, dR_cube] at h1
  norm_num at h1

end

end DSS.Route3Linear
