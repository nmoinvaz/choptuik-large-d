import DSS.ModeShiftSurj5
import DSS.ModeShiftSmoothBack

/-!
# The hypotheses hold in a trivial background (#1329, piece 5)

`smoothFBack` is a finite-e background (e = 1/2, e₁ = 1, so D = 4) in the series frame over the smooth functions of
τ, with φ = 0 (κ = 0, so Φ = D² and a = 0) and D = e^{−τ} (∂_τ − 2 X ∂_X). It shows that the relations of `Bg` and
`FBack` can be met, that ∂_τ is onto (`antideriv`), and that `Diag` and the condition on ν are satisfiable (ν = −1).
It is not a solution of the Einstein–scalar system: κ = 0 means there is no matter.
-/

namespace DSS.ModeShift.Series

noncomputable section

set_option linter.unusedSimpArgs false
set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

open PowerSeries Derivation DSS.ModeShiftReact
open scoped ContDiff

variable {K R : Type*} [Field K] [CharZero K] [CommRing R] [Algebra K R]

theorem einv_sq (B : Base K R) : (↑(B.e_unit.unit⁻¹ * B.e_unit.unit⁻¹) : R) * (B.e * B.e) = 1 := by
  have h1 := B.e_unit.unit.inv_mul
  have h2 : (↑B.e_unit.unit : R) = B.e := B.e_unit.unit_spec
  rw [h2] at h1
  push_cast
  linear_combination (↑B.e_unit.unit⁻¹ * B.e + 1) * h1

theorem d_einv (B : Base K R) : B.d (↑B.e_unit.unit⁻¹ : R) = ↑B.e_unit.unit⁻¹ := by
  have h1 := B.e_unit.unit.inv_mul
  have h2 : (↑B.e_unit.unit : R) = B.e := B.e_unit.unit_spec
  rw [h2] at h1
  have h3 : B.d (↑B.e_unit.unit⁻¹ * B.e) = 0 := by rw [h1, Derivation.map_one_eq_zero]
  rw [Derivation.leibniz, B.d_e] at h3
  simp only [smul_eq_mul] at h3
  linear_combination (↑B.e_unit.unit⁻¹ : R) * h3 - (B.d (↑B.e_unit.unit⁻¹ : R) - ↑B.e_unit.unit⁻¹) * h1

theorem coeff_sEl (B : Base K R) (n : ℕ) :
    coeff n (sEl B) = if n = 1 then (↑(B.e_unit.unit⁻¹ * B.e_unit.unit⁻¹) : R) else 0 := by
  rw [sEl, coeff_C_mul, coeff_X]
  split_ifs <;> simp

theorem ds_sEl (B : Base K R) : ds B (sEl B) = 1 := by
  ext n
  rw [coeff_ds, coeff_sEl]
  rcases n with _ | m
  · simp only [zero_add, ↓reduceIte, coeff_zero_one, Nat.cast_zero, mul_one]
    linear_combination einv_sq B
  · simp only [coeff_one, show m + 1 + 1 ≠ 1 by omega, show m + 1 ≠ 0 by omega, ↓reduceIte, zero_mul,
      mul_zero]

theorem Tz_sEl (B : Base K R) : Tz B (sEl B) = 0 := by
  ext n
  rw [coeff_Tz, coeff_sEl]
  by_cases h : n = 1
  · subst h
    simp only [↓reduceIte]
    rw [Units.val_mul, Derivation.leibniz, d_einv]
    simp only [smul_eq_mul, Nat.cast_one, mul_one, map_zero]
    ring
  · simp [h]


section smooth

theorem two_half : (2 : (smoothFns)⟦X⟧) * algebraMap ℂ (smoothFns)⟦X⟧ (1 / 2) = 1 := by
  have : (2 : (smoothFns)⟦X⟧) = algebraMap ℂ (smoothFns)⟦X⟧ 2 := (map_ofNat _ 2).symm
  rw [this, ← map_mul]; norm_num

/-- The trivial finite-e background over the smooth functions: e = 1/2, e₁ = 1, φ = 0, a = e^{−τ}, E = 0. -/
def smoothFBack (h : ℝ) : FBack (smoothBase h) where
  bg :=
    { ds := ds (smoothBase h)
      D := PowerSeries.C expNeg • Tz (smoothBase h)
      φ := 0
      e := algebraMap ℂ (smoothFns)⟦X⟧ (1 / 2)
      e1 := algebraMap ℂ (smoothFns)⟦X⟧ 1
      h := algebraMap ℂ (smoothFns)⟦X⟧ (1 / 2)
      s := sEl (smoothBase h)
      E := 0
      ds_e := Derivation.map_algebraMap _ _
      D_e := Derivation.map_algebraMap _ _
      ds_e1 := Derivation.map_algebraMap _ _
      D_e1 := Derivation.map_algebraMap _ _
      ds_h := Derivation.map_algebraMap _ _
      D_h := Derivation.map_algebraMap _ _
      ds_s := ds_sEl _
      D_s := by simp [Tz_sEl]
      two := two_half
      e1_def := by rw [← map_one (algebraMap ℂ (smoothFns)⟦X⟧), ← map_sub, ← map_mul]; congr 1; norm_num
      comm := fun x => by
        simp only [Derivation.smul_apply, smul_eq_mul, Derivation.leibniz, ds_C, ds_Tz, zero_mul, add_zero,
          zero_mul, sub_zero, mul_zero]
      wave := by simp
      metric := by simp
      mom := by simp }
  a := PowerSeries.C expNeg
  ε := 1
  h0 := 1 / 2
  e10 := 1
  a_unit := (isUnit_iff_exists_inv.2 ⟨expPos, Subtype.ext (funext fun τ => by
      show Complex.exp (-(τ : ℂ)) * Complex.exp (τ : ℂ) = 1
      rw [← Complex.exp_add]; simp)⟩ : IsUnit expNeg).map (PowerSeries.C)
  ε_sq := one_mul 1
  hds := rfl
  hD := rfl
  h_eq := rfl
  e1_eq := rfl
  s_eq := rfl
  S_a := by
    rw [Sr_C]
    show Complex.exp h • PowerSeries.C ((smoothBase h).T expNeg) = PowerSeries.C expNeg
    refine PowerSeries.ext fun n => ?_
    simp only [coeff_smul, coeff_C]
    split_ifs
    · exact (smoothBase h).T_e
    · simp
  S_φ := by simp

theorem smoothF_diag (h : ℝ) : (smoothFBack h).Diag := fun n => by
  show 1 + 2 * (1 : ℂ) * ((n : ℂ) + 1) ≠ 0
  have : (1 + 2 * (1 : ℂ) * ((n : ℂ) + 1)) = ((2 * n + 3 : ℕ) : ℂ) := by push_cast; ring
  rw [this]
  exact Nat.cast_ne_zero.2 (by omega)

theorem smoothF_nu (h : ℝ) (m : ℕ) : (smoothBase h).ℓ ^ m ≠ -1 := by
  have e1 : (smoothBase h).ℓ ^ m = ((Real.exp (m * h) : ℝ) : ℂ) := by
    show Complex.exp (h : ℂ) ^ m = _
    rw [← Complex.exp_nat_mul, Complex.ofReal_exp]; push_cast; rfl
  rw [e1]
  intro h1
  have h2 : Real.exp (m * h) = -1 := by exact_mod_cast h1
  linarith [Real.exp_pos (m * h)]

/-- The theorem on the trivial background: nothing is assumed beyond what that background proves, and ν = −1 is
a multiplier that is no power of ℓ. -/
theorem smooth_u_of_mode (h : ℝ) (k : ℕ) {p g : (smoothFns)⟦X⟧}
    (hp : ∀ n, coeff n p ∈ FBack.Vk (smoothBase h) ((smoothBase h).ℓ * (smoothBase h).ℓ) (-1) k)
    (hg0 : coeff 0 g = 0) (hρ2 : (smoothFBack h).bg.ρ2 p g = 0) :
    ∃! u : (smoothFns)⟦X⟧, (∀ n, coeff n u ∈ FBack.Uk (smoothBase h) (-1) k) ∧ (smoothFBack h).Phi u = p ∧
      g = (smoothFBack h).gOf (smoothF_diag h) p ∧
      ((smoothFBack h).Psi (smoothF_diag h) u = 0 ↔ (smoothFBack h).bg.ρ1 p g = 0) :=
  (smoothFBack h).u_of_mode antideriv (fun m => ⟨smoothF_nu h _, smoothF_nu h _⟩) (smoothF_diag h) k hp hg0 hρ2

end smooth

end

end DSS.ModeShift.Series
