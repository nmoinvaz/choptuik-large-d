import Mathlib

/-!
# The ℓ = 2 operator as the ℓ = 0 operator conjugated by sY (notes/L2_MODE.md §8.3; #1135, row 22)

notes/L2_MODE.md §8.3 linearizes the inner equations of the O(p) × O(q) ansatz (p = q) about the n = ∞ background
(c, Φ)(s, t) and prints the leading operator 𝓛₀ (`l2_mode.py --first-order --print`). Its order-one rows W and E^t_t
act on the lapse L, the scalar P and the warps V₁, V₂ (fields of (s, t, χ)) as `rowW` and `rowE`, transcribed term by
term from the script's output, with κ the scalar coupling:

  W     = P_s − P_tt/c² + c_t P_t/c³ + Φ_t L_t/c³ + 2Φ_tt L/c³ − 3Φ_t c_t L/c⁴ + (cot χ − tan χ) P_χ/(4s)
          − Φ_t (V₁ + V₂)_t/(2c²),
  E^t_t = −L_s/c + 2κΦ_t P_t/c² − κΦ_t² L/c³ + (tan χ − cot χ) L_χ/(4sc) + (V₁ + V₂)_tt/(2c²)
          − c_t (V₁ + V₂)_t/(2c³).

Every derivative is the true partial derivative (`deriv` along one variable). `W0` and `E0` are the same rows on
χ-independent fields, which have no angular term: the ℓ = 0 operator (`rowW_sph`, `rowE_sph`). This file proves:

1. for any profile Y(χ) and (L, P, V_k) = sY (γ, ψ, v_k), with γ, ψ, v_k functions of (s, t),
   W = sY W⁰[γ, ψ, v] + ψ b_Y and E^t_t = sY E⁰[γ, ψ, v] − γ b_Y/c, where b_Y = Y + (cot χ − tan χ) Y′/4
   (`rowW_conj`, `rowE_conj`);
2. b_Y = 0 for Y = cos 2χ (`bracket_cos_two`), so on the lapse and the scalar, with V₁ + V₂ = 0, the ℓ = 2 rows are the
   ℓ = 0 rows conjugated by sY: W[sYγ, sYψ] = sY W⁰[γ, ψ] and E^t_t[sYγ, sYψ] = sY E⁰[γ, ψ] (`W_conj_l2`, `E_conj_l2`),
   as §8.3 states and `l2_mode.py --first-order` checks (its item 6); the same holds with V_k = sY v_k
   (`W_conj_l2_warps`, `E_conj_l2_warps`);
3. §8.3's control: with cos²χ in place of cos 2χ, b_Y = ½ and the differences are ψ/2 in W and −γ/(2c) in
   E^t_t (`W_conj_cos_sq`, `E_conj_cos_sq`).

Hypotheses: s ≠ 0, c ≠ 0, sin χ ≠ 0 and cos χ ≠ 0 (the interior 0 < χ < π/2 of the base), and γ(·, t), ψ(·, t)
differentiable at s, where E^t_t and W take their s-derivatives. Nothing is assumed in t or χ: the factor sY passes
through every t-derivative, and the χ-derivative of sY g is s g Y′.

Not proved here: that `rowW` and `rowE` are the rows of the linearized Einstein-scalar equations (the transcription of
`l2_mode.py`'s output is the trusted step), the other rows of 𝓛₀, and whether the constraint rows allow V₁ + V₂ = 0 for
every ℓ = 2 perturbation (§8.5).
-/

namespace DSS.L2Operator

open Real

noncomputable section

/-- A field on the base, a real function of (s, t, χ). -/
abbrev Field := ℝ → ℝ → ℝ → ℝ

/-- ∂_s at fixed (t, χ). -/
def ds (f : Field) (s t χ : ℝ) : ℝ := deriv (fun x => f x t χ) s

/-- ∂_t at fixed (s, χ). -/
def dt (f : Field) (s t χ : ℝ) : ℝ := deriv (fun x => f s x χ) t

/-- ∂_χ at fixed (s, t). -/
def dχ (f : Field) (s t χ : ℝ) : ℝ := deriv (fun x => f s t x) χ

/-- ∂_s of a function of (s, t). -/
def ps (g : ℝ → ℝ → ℝ) (s t : ℝ) : ℝ := deriv (fun x => g x t) s

/-- ∂_t of a function of (s, t). -/
def pt (g : ℝ → ℝ → ℝ) (s t : ℝ) : ℝ := deriv (fun x => g s x) t

/-- The W row of 𝓛₀ about the background (c, Φ), term by term as `l2_mode.py --first-order --print` prints it. -/
def rowW (c Φ : ℝ → ℝ → ℝ) (L P V₁ V₂ : Field) (s t χ : ℝ) : ℝ :=
  2 * L s t χ * pt (pt Φ) s t / c s t ^ 3 - 3 * L s t χ * pt Φ s t * pt c s t / c s t ^ 4 + ds P s t χ
    - dt (dt P) s t χ / c s t ^ 2 - pt Φ s t * dt V₁ s t χ / (2 * c s t ^ 2)
    - pt Φ s t * dt V₂ s t χ / (2 * c s t ^ 2) + dt L s t χ * pt Φ s t / c s t ^ 3
    + dt P s t χ * pt c s t / c s t ^ 3 - sin χ * dχ P s t χ / (4 * s * cos χ)
    + cos χ * dχ P s t χ / (4 * s * sin χ)

/-- The E^t_t row of 𝓛₀ about the background (c, Φ), term by term as `l2_mode.py --first-order --print` prints it. -/
def rowE (κ : ℝ) (c Φ : ℝ → ℝ → ℝ) (L P V₁ V₂ : Field) (s t χ : ℝ) : ℝ :=
  -κ * L s t χ * pt Φ s t ^ 2 / c s t ^ 3 + 2 * κ * dt P s t χ * pt Φ s t / c s t ^ 2 - ds L s t χ / c s t
    + dt (dt V₁) s t χ / (2 * c s t ^ 2) + dt (dt V₂) s t χ / (2 * c s t ^ 2)
    - dt V₁ s t χ * pt c s t / (2 * c s t ^ 3) - dt V₂ s t χ * pt c s t / (2 * c s t ^ 3)
    + sin χ * dχ L s t χ / (4 * s * c s t * cos χ) - cos χ * dχ L s t χ / (4 * s * c s t * sin χ)

/-- The ℓ = 0 W row: `rowW` on χ-independent fields (`rowW_sph`). -/
def W0 (c Φ γ ψ v₁ v₂ : ℝ → ℝ → ℝ) (s t : ℝ) : ℝ :=
  2 * γ s t * pt (pt Φ) s t / c s t ^ 3 - 3 * γ s t * pt Φ s t * pt c s t / c s t ^ 4 + ps ψ s t
    - pt (pt ψ) s t / c s t ^ 2 - pt Φ s t * pt v₁ s t / (2 * c s t ^ 2)
    - pt Φ s t * pt v₂ s t / (2 * c s t ^ 2) + pt γ s t * pt Φ s t / c s t ^ 3 + pt ψ s t * pt c s t / c s t ^ 3

/-- The ℓ = 0 E^t_t row: `rowE` on χ-independent fields (`rowE_sph`). -/
def E0 (κ : ℝ) (c Φ γ ψ v₁ v₂ : ℝ → ℝ → ℝ) (s t : ℝ) : ℝ :=
  -κ * γ s t * pt Φ s t ^ 2 / c s t ^ 3 + 2 * κ * pt ψ s t * pt Φ s t / c s t ^ 2 - ps γ s t / c s t
    + pt (pt v₁) s t / (2 * c s t ^ 2) + pt (pt v₂) s t / (2 * c s t ^ 2)
    - pt v₁ s t * pt c s t / (2 * c s t ^ 3) - pt v₂ s t * pt c s t / (2 * c s t ^ 3)

/-- A χ-independent field (an ℓ = 0 perturbation). -/
def sph (g : ℝ → ℝ → ℝ) : Field := fun s t _ => g s t

/-- The field s Y(χ) g(s, t). -/
def conjF (Y : ℝ → ℝ) (g : ℝ → ℝ → ℝ) : Field := fun s t χ => s * Y χ * g s t

/-- b_Y = Y + (cot χ − tan χ) Y′/4, the part of the rows that the factor sY leaves over. -/
def bracket (Y : ℝ → ℝ) (χ : ℝ) : ℝ := Y χ + (cos χ / sin χ - sin χ / cos χ) * deriv Y χ / 4

/-! ## Derivatives of the two kinds of field -/

theorem ds_sph (g : ℝ → ℝ → ℝ) (s t χ : ℝ) : ds (sph g) s t χ = ps g s t := rfl

theorem dt_sph (g : ℝ → ℝ → ℝ) : dt (sph g) = sph (pt g) := rfl

theorem dχ_sph (g : ℝ → ℝ → ℝ) (s t χ : ℝ) : dχ (sph g) s t χ = 0 := by
  simp [dχ, sph]

/-- ∂_s(sYg) = Yg + sY g_s where g(·, t) is differentiable at s. -/
theorem ds_conj (Y : ℝ → ℝ) (g : ℝ → ℝ → ℝ) {s t : ℝ} (χ : ℝ) (hg : DifferentiableAt ℝ (fun x => g x t) s) :
    ds (conjF Y g) s t χ = Y χ * g s t + s * Y χ * ps g s t := by
  have h := ((hasDerivAt_id' s).mul_const (Y χ)).fun_mul hg.hasDerivAt
  simp only [ds, conjF, ps]
  rw [h.deriv]
  ring

/-- ∂_t(sYg) = sY g_t, with no hypothesis on g. -/
theorem dt_conj (Y : ℝ → ℝ) (g : ℝ → ℝ → ℝ) : dt (conjF Y g) = conjF Y (pt g) := by
  funext s t χ
  simp only [dt, conjF, pt]
  rw [deriv_const_mul_field']

/-- ∂_χ(sYg) = s g Y′, with no hypothesis on Y. -/
theorem dχ_conj (Y : ℝ → ℝ) (g : ℝ → ℝ → ℝ) (s t χ : ℝ) : dχ (conjF Y g) s t χ = s * g s t * deriv Y χ := by
  have e : (fun x => conjF Y g s t x) = fun x => s * g s t * Y x := by
    funext x; simp only [conjF]; ring
  simp only [dχ]
  rw [e, deriv_const_mul_field']

/-! ## The ℓ = 0 rows -/

/-- On χ-independent fields the W row is `W0`. -/
theorem rowW_sph (c Φ γ ψ v₁ v₂ : ℝ → ℝ → ℝ) (s t χ : ℝ) :
    rowW c Φ (sph γ) (sph ψ) (sph v₁) (sph v₂) s t χ = W0 c Φ γ ψ v₁ v₂ s t := by
  simp only [rowW, W0, ds_sph, dt_sph, dχ_sph, sph]
  ring

/-- On χ-independent fields the E^t_t row is `E0`. -/
theorem rowE_sph (κ : ℝ) (c Φ γ ψ v₁ v₂ : ℝ → ℝ → ℝ) (s t χ : ℝ) :
    rowE κ c Φ (sph γ) (sph ψ) (sph v₁) (sph v₂) s t χ = E0 κ c Φ γ ψ v₁ v₂ s t := by
  simp only [rowE, E0, ds_sph, dt_sph, dχ_sph, sph]
  ring

/-! ## Conjugation by sY for any profile Y -/

/-- **W on sY-fields.** W[sYγ, sYψ, sYv₁, sYv₂] = sY W⁰[γ, ψ, v₁, v₂] + ψ b_Y, for any Y. -/
theorem rowW_conj (c Φ γ ψ v₁ v₂ : ℝ → ℝ → ℝ) (Y : ℝ → ℝ) {s t χ : ℝ} (hs : s ≠ 0) (hsin : sin χ ≠ 0)
    (hcos : cos χ ≠ 0) (hψ : DifferentiableAt ℝ (fun x => ψ x t) s) :
    rowW c Φ (conjF Y γ) (conjF Y ψ) (conjF Y v₁) (conjF Y v₂) s t χ
      = s * Y χ * W0 c Φ γ ψ v₁ v₂ s t + ψ s t * bracket Y χ := by
  rw [rowW, ds_conj Y ψ χ hψ, dχ_conj]
  simp only [dt_conj]
  simp only [conjF, W0, bracket]
  field_simp
  ring

/-- **E^t_t on sY-fields.** E^t_t[sYγ, sYψ, sYv₁, sYv₂] = sY E⁰[γ, ψ, v₁, v₂] − γ b_Y/c, for any Y. -/
theorem rowE_conj (κ : ℝ) (c Φ γ ψ v₁ v₂ : ℝ → ℝ → ℝ) (Y : ℝ → ℝ) {s t χ : ℝ} (hs : s ≠ 0) (hc : c s t ≠ 0)
    (hsin : sin χ ≠ 0) (hcos : cos χ ≠ 0) (hγ : DifferentiableAt ℝ (fun x => γ x t) s) :
    rowE κ c Φ (conjF Y γ) (conjF Y ψ) (conjF Y v₁) (conjF Y v₂) s t χ
      = s * Y χ * E0 κ c Φ γ ψ v₁ v₂ s t - γ s t * bracket Y χ / c s t := by
  rw [rowE, ds_conj Y γ χ hγ, dχ_conj]
  simp only [dt_conj]
  simp only [conjF, E0, bracket]
  field_simp
  ring

/-! ## The ℓ = 2 profile Y = cos 2χ -/

theorem deriv_cos_two (χ : ℝ) : deriv (fun x => cos (2 * x)) χ = -(2 * sin (2 * χ)) := by
  have h := ((hasDerivAt_id' χ).const_mul 2).cos
  rw [h.deriv]
  ring

/-- **b_Y = 0 for Y = cos 2χ.** The angular term cancels the γ and ψ that ∂_s(s ·) produces. -/
theorem bracket_cos_two {χ : ℝ} (hsin : sin χ ≠ 0) (hcos : cos χ ≠ 0) : bracket (fun x => cos (2 * x)) χ = 0 := by
  rw [bracket, deriv_cos_two, cos_two_mul, sin_two_mul]
  field_simp
  linear_combination 4 * sin_sq_add_cos_sq χ

/-- **The conjugation, W row** (§8.3, V₁ + V₂ = 0): W[sYγ, sYψ] = sY W⁰[γ, ψ] with Y = cos 2χ. -/
theorem W_conj_l2 (c Φ γ ψ : ℝ → ℝ → ℝ) {s t χ : ℝ} (hs : s ≠ 0) (hsin : sin χ ≠ 0) (hcos : cos χ ≠ 0)
    (hψ : DifferentiableAt ℝ (fun x => ψ x t) s) :
    rowW c Φ (conjF (fun x => cos (2 * x)) γ) (conjF (fun x => cos (2 * x)) ψ) (fun _ _ _ => 0) (fun _ _ _ => 0) s t χ
      = s * cos (2 * χ) * W0 c Φ γ ψ (fun _ _ => 0) (fun _ _ => 0) s t := by
  have z : (fun _ _ _ => (0 : ℝ) : Field) = conjF (fun x => cos (2 * x)) (fun _ _ => 0) := by
    funext s t χ; simp [conjF]
  rw [z, rowW_conj c Φ γ ψ _ _ _ hs hsin hcos hψ, bracket_cos_two hsin hcos, mul_zero, add_zero]

/-- **The conjugation, E^t_t row** (§8.3, V₁ + V₂ = 0): E^t_t[sYγ, sYψ] = sY E⁰[γ, ψ] with Y = cos 2χ. -/
theorem E_conj_l2 (κ : ℝ) (c Φ γ ψ : ℝ → ℝ → ℝ) {s t χ : ℝ} (hs : s ≠ 0) (hc : c s t ≠ 0) (hsin : sin χ ≠ 0)
    (hcos : cos χ ≠ 0) (hγ : DifferentiableAt ℝ (fun x => γ x t) s) :
    rowE κ c Φ (conjF (fun x => cos (2 * x)) γ) (conjF (fun x => cos (2 * x)) ψ) (fun _ _ _ => 0) (fun _ _ _ => 0)
      s t χ = s * cos (2 * χ) * E0 κ c Φ γ ψ (fun _ _ => 0) (fun _ _ => 0) s t := by
  have z : (fun _ _ _ => (0 : ℝ) : Field) = conjF (fun x => cos (2 * x)) (fun _ _ => 0) := by
    funext s t χ; simp [conjF]
  rw [z, rowE_conj κ c Φ γ ψ _ _ _ hs hc hsin hcos hγ, bracket_cos_two hsin hcos, mul_zero, zero_div, sub_zero]

/-- The conjugation of the W row also holds with warps V_k = sY v_k. -/
theorem W_conj_l2_warps (c Φ γ ψ v₁ v₂ : ℝ → ℝ → ℝ) {s t χ : ℝ} (hs : s ≠ 0) (hsin : sin χ ≠ 0)
    (hcos : cos χ ≠ 0) (hψ : DifferentiableAt ℝ (fun x => ψ x t) s) :
    rowW c Φ (conjF (fun x => cos (2 * x)) γ) (conjF (fun x => cos (2 * x)) ψ) (conjF (fun x => cos (2 * x)) v₁)
      (conjF (fun x => cos (2 * x)) v₂) s t χ = s * cos (2 * χ) * W0 c Φ γ ψ v₁ v₂ s t := by
  rw [rowW_conj c Φ γ ψ v₁ v₂ _ hs hsin hcos hψ, bracket_cos_two hsin hcos, mul_zero, add_zero]

/-- The conjugation of the E^t_t row also holds with warps V_k = sY v_k. -/
theorem E_conj_l2_warps (κ : ℝ) (c Φ γ ψ v₁ v₂ : ℝ → ℝ → ℝ) {s t χ : ℝ} (hs : s ≠ 0) (hc : c s t ≠ 0)
    (hsin : sin χ ≠ 0) (hcos : cos χ ≠ 0) (hγ : DifferentiableAt ℝ (fun x => γ x t) s) :
    rowE κ c Φ (conjF (fun x => cos (2 * x)) γ) (conjF (fun x => cos (2 * x)) ψ) (conjF (fun x => cos (2 * x)) v₁)
      (conjF (fun x => cos (2 * x)) v₂) s t χ = s * cos (2 * χ) * E0 κ c Φ γ ψ v₁ v₂ s t := by
  rw [rowE_conj κ c Φ γ ψ v₁ v₂ _ hs hc hsin hcos hγ, bracket_cos_two hsin hcos, mul_zero, zero_div, sub_zero]

/-! ## §8.3's control: cos²χ, which is not an ℓ = 2 harmonic -/

theorem deriv_cos_sq (χ : ℝ) : deriv (fun x => cos x ^ 2) χ = -(2 * sin χ * cos χ) := by
  have h := (hasDerivAt_cos χ).fun_pow 2
  rw [h.deriv]
  ring

/-- b_Y = ½ for Y = cos²χ. -/
theorem bracket_cos_sq {χ : ℝ} (hsin : sin χ ≠ 0) (hcos : cos χ ≠ 0) :
    bracket (fun x => cos x ^ 2) χ = 1 / 2 := by
  rw [bracket, deriv_cos_sq]
  field_simp
  linear_combination 4 * sin_sq_add_cos_sq χ

/-- With cos²χ in place of cos 2χ, the W row exceeds sY W⁰ by ψ/2 (§8.3's control). -/
theorem W_conj_cos_sq (c Φ γ ψ v₁ v₂ : ℝ → ℝ → ℝ) {s t χ : ℝ} (hs : s ≠ 0) (hsin : sin χ ≠ 0)
    (hcos : cos χ ≠ 0) (hψ : DifferentiableAt ℝ (fun x => ψ x t) s) :
    rowW c Φ (conjF (fun x => cos x ^ 2) γ) (conjF (fun x => cos x ^ 2) ψ) (conjF (fun x => cos x ^ 2) v₁)
      (conjF (fun x => cos x ^ 2) v₂) s t χ - s * cos χ ^ 2 * W0 c Φ γ ψ v₁ v₂ s t = ψ s t / 2 := by
  rw [rowW_conj c Φ γ ψ v₁ v₂ _ hs hsin hcos hψ, bracket_cos_sq hsin hcos]
  ring

/-- With cos²χ in place of cos 2χ, the E^t_t row exceeds sY E⁰ by −γ/(2c) (§8.3's control). -/
theorem E_conj_cos_sq (κ : ℝ) (c Φ γ ψ v₁ v₂ : ℝ → ℝ → ℝ) {s t χ : ℝ} (hs : s ≠ 0) (hc : c s t ≠ 0)
    (hsin : sin χ ≠ 0) (hcos : cos χ ≠ 0) (hγ : DifferentiableAt ℝ (fun x => γ x t) s) :
    rowE κ c Φ (conjF (fun x => cos x ^ 2) γ) (conjF (fun x => cos x ^ 2) ψ) (conjF (fun x => cos x ^ 2) v₁)
      (conjF (fun x => cos x ^ 2) v₂) s t χ - s * cos χ ^ 2 * E0 κ c Φ γ ψ v₁ v₂ s t = -(γ s t / (2 * c s t)) := by
  rw [rowE_conj κ c Φ γ ψ v₁ v₂ _ hs hc hsin hcos hγ, bracket_cos_sq hsin hcos]
  field_simp
  ring

/-! ## Controls: false statements, proved false -/

theorem sin_pi_div_four_ne : sin (π / 4) ≠ 0 := by
  rw [sin_pi_div_four]; positivity

theorem cos_pi_div_four_ne : cos (π / 4) ≠ 0 := by
  rw [cos_pi_div_four]; positivity

/-- Control: the W row's conjugation with cos²χ in place of cos 2χ is false (ψ = 1, χ = π/4). -/
theorem W_control : ¬ ∀ (c Φ γ ψ v₁ v₂ : ℝ → ℝ → ℝ) (s t χ : ℝ), s ≠ 0 → sin χ ≠ 0 → cos χ ≠ 0 →
    DifferentiableAt ℝ (fun x => ψ x t) s →
    rowW c Φ (conjF (fun x => cos x ^ 2) γ) (conjF (fun x => cos x ^ 2) ψ) (conjF (fun x => cos x ^ 2) v₁)
      (conjF (fun x => cos x ^ 2) v₂) s t χ = s * cos χ ^ 2 * W0 c Φ γ ψ v₁ v₂ s t := by
  intro h
  have d : DifferentiableAt ℝ (fun _ : ℝ => (1 : ℝ)) 1 := differentiableAt_const _
  have e := W_conj_cos_sq (fun _ _ => 1) (fun _ _ => 0) (fun _ _ => 0) (fun _ _ => 1) (fun _ _ => 0)
    (fun _ _ => 0) (s := 1) (t := 0) one_ne_zero sin_pi_div_four_ne cos_pi_div_four_ne d
  have k := h (fun _ _ => 1) (fun _ _ => 0) (fun _ _ => 0) (fun _ _ => 1) (fun _ _ => 0) (fun _ _ => 0) 1 0 (π / 4)
    one_ne_zero sin_pi_div_four_ne cos_pi_div_four_ne d
  rw [k, sub_self] at e
  norm_num at e

/-- Control: the E^t_t row's conjugation with cos²χ in place of cos 2χ is false (γ = 1, c = 1, χ = π/4). -/
theorem E_control : ¬ ∀ (c Φ γ ψ v₁ v₂ : ℝ → ℝ → ℝ) (s t χ : ℝ), s ≠ 0 → c s t ≠ 0 → sin χ ≠ 0 → cos χ ≠ 0 →
    DifferentiableAt ℝ (fun x => γ x t) s →
    rowE 1 c Φ (conjF (fun x => cos x ^ 2) γ) (conjF (fun x => cos x ^ 2) ψ) (conjF (fun x => cos x ^ 2) v₁)
      (conjF (fun x => cos x ^ 2) v₂) s t χ = s * cos χ ^ 2 * E0 1 c Φ γ ψ v₁ v₂ s t := by
  intro h
  have d : DifferentiableAt ℝ (fun _ : ℝ => (1 : ℝ)) 1 := differentiableAt_const _
  have e := E_conj_cos_sq 1 (fun _ _ => 1) (fun _ _ => 0) (fun _ _ => 1) (fun _ _ => 0) (fun _ _ => 0)
    (fun _ _ => 0) (s := 1) (t := 0) one_ne_zero one_ne_zero sin_pi_div_four_ne cos_pi_div_four_ne d
  have k := h (fun _ _ => 1) (fun _ _ => 0) (fun _ _ => 1) (fun _ _ => 0) (fun _ _ => 0) (fun _ _ => 0) 1 0 (π / 4)
    one_ne_zero one_ne_zero sin_pi_div_four_ne cos_pi_div_four_ne d
  rw [k, sub_self] at e
  norm_num at e

/-- Control: b_Y ≠ 0 for Y = cos²χ, so cos²χ does not conjugate (χ = π/4). -/
theorem bracket_control : bracket (fun x => cos x ^ 2) (π / 4) ≠ 0 := by
  rw [bracket_cos_sq sin_pi_div_four_ne cos_pi_div_four_ne]; norm_num

end

end DSS.L2Operator
