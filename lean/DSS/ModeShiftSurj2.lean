import DSS.ModeShiftSurj
import DSS.ModeShiftModes

/-!
# The momentum map is a bijection on each level (#1329, piece 5)

The lowest coefficient of Φ(u) = D²u + κ a(u) is ξ_n (ξ_n u_n), ξ_n x = a₀ (x′ − 2 n x). Two hypotheses on the
base are named here, and `Base` has neither:

* `hd`: ∂_τ is onto the ring R (every function of τ has an antiderivative in R);
* `hν`: the multiplier ν of the mode is not a power ℓ^m, m ≥ 0, of the factor ℓ of the half echo.

`ker_T` shows why: on the kernel of x ↦ x′ − 2 n x the shift T is the scalar ℓ^{2 n}.
-/

namespace DSS.ModeShift.Series

noncomputable section

set_option linter.unusedSimpArgs false
set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

open PowerSeries Derivation

variable {K R : Type*} [Field K] [CharZero K] [CommRing R] [Algebra K R]

theorem d_e_pow (B : Base K R) (m : ℕ) : B.d (B.e ^ m) = -((m : R) * B.e ^ m) := by
  induction m with
  | zero => simp
  | succ m ih =>
    rw [pow_succ, Derivation.leibniz, ih, B.d_e]
    simp only [smul_eq_mul]
    push_cast
    ring

/-- The shift on solutions of x′ = m x. -/
theorem ker_T (B : Base K R) (m : ℕ) {w : R} (hw : B.d w = (m : R) * w) : B.T w = B.ℓ ^ m • w := by
  have hy : B.d (B.e ^ m * w) = 0 := by
    rw [Derivation.leibniz, d_e_pow, hw]
    simp only [smul_eq_mul]
    ring
  have h1 := B.const _ hy
  have hTe : B.T B.e = B.ℓ⁻¹ • B.e := by
    rw [← B.T_e, smul_smul, inv_mul_cancel₀ B.ℓ_ne, one_smul]; rw [B.T_e]
  rw [map_mul, map_pow, hTe, smul_pow] at h1
  have hu : IsUnit (B.e ^ m) := B.e_unit.pow m
  have h2 : B.e ^ m * ((B.ℓ⁻¹ ^ m) • B.T w - w) = 0 := by
    rw [mul_sub, ← h1]
    simp only [smul_mul_assoc, mul_smul_comm]
    ring_nf
  have h3 : (B.ℓ⁻¹ ^ m) • B.T w = w := sub_eq_zero.1 ((hu.mul_right_eq_zero).1 h2)
  have h4 := congrArg (fun x => B.ℓ ^ m • x) h3
  simp only [smul_smul] at h4
  rwa [← mul_pow, mul_inv_cancel₀ B.ℓ_ne, one_pow, one_smul] at h4

theorem d_pow_mul (B : Base K R) (m : ℕ) (x : R) : B.d (B.e ^ m * x) = B.e ^ m * (B.d x - (m : R) * x) := by
  rw [Derivation.leibniz, d_e_pow]
  simp only [smul_eq_mul]
  ring

namespace FBack

variable {B : Base K R} (b : FBack B)

theorem a0_unit : IsUnit (coeff 0 b.a) := by
  have := b.a_unit.map (constantCoeff (R := R))
  simpa [coeff_zero_eq_constantCoeff_apply] using this

theorem a0_S : B.ℓ • B.T (coeff 0 b.a) = coeff 0 b.a := by
  have h := congrArg (coeff 0) b.S_a
  simpa [coeff_smul, coeff_Sr] using h

/-- ξ_n carries the shift T to ℓ T. -/
theorem ξ_T (n : ℕ) (x : R) : b.ξ n (B.T x) = B.ℓ • B.T (b.ξ n x) := by
  have h := b.a0_S
  rw [ξ_apply, ξ_apply, B.d_T]
  simp only [Algebra.smul_def, map_mul, map_sub, AlgHom.commutes, _root_.map_natCast, map_ofNat] at h ⊢
  linear_combination (-(B.T (B.d x) - 2 * (n : R) * B.T x)) * h

theorem ker_ξ (n : ℕ) (x : R) : b.ξ n x = 0 ↔ B.d x = ((2 * n : ℕ) : R) * x := by
  rw [ξ_apply, b.a0_unit.mul_right_eq_zero, sub_eq_zero]
  push_cast
  rfl

/-- ξ_n is onto when ∂_τ is onto R. -/
theorem ξ_onto (hd : ∀ y : R, ∃ x, B.d x = y) (n : ℕ) (y : R) : ∃ x, b.ξ n x = y := by
  obtain ⟨z, hz⟩ := hd (B.e ^ (2 * n) * (y * ↑(b.a0_unit.unit⁻¹)))
  obtain ⟨u, hu⟩ := (B.e_unit.pow (2 * n))
  refine ⟨↑(u⁻¹) * z, ?_⟩
  have h1 : B.d (B.e ^ (2 * n) * (↑(u⁻¹) * z)) = B.e ^ (2 * n) * (B.d (↑(u⁻¹) * z) - ((2 * n : ℕ) : R) * (↑(u⁻¹) * z)) :=
    d_pow_mul B _ _
  rw [← hu, Units.mul_inv_cancel_left] at h1
  rw [← hu] at hz
  have h2 := (Units.mul_right_inj u).1 (hz.symm.trans h1)
  rw [ξ_apply]
  push_cast at h2
  rw [← h2, mul_left_comm, b.a0_unit.mul_val_inv, mul_one]

/-- On a kernel where P acts as the scalar c ≠ ν, P − ν is a bijection. -/
theorem ker_bij (L : R →ₗ[K] R) (P : Module.End K R) (c ν : K) (hc : c ≠ ν)
    (hP : ∀ x, L x = 0 → P x = c • x) (w : R) (hw : L w = 0) :
    ∃! v, L v = 0 ∧ P v - ν • v = w := by
  have hcn : c - ν ≠ 0 := sub_ne_zero.2 hc
  refine ⟨(c - ν)⁻¹ • w, ⟨by rw [_root_.map_smul, hw, smul_zero], ?_⟩, ?_⟩
  · have h0 : L ((c - ν)⁻¹ • w) = 0 := by rw [_root_.map_smul, hw, smul_zero]
    rw [hP _ h0, ← sub_smul, smul_smul, mul_inv_cancel₀ hcn, one_smul]
  · rintro v ⟨hv, hv2⟩
    rw [hP _ hv, ← sub_smul] at hv2
    rw [← hv2, smul_smul, inv_mul_cancel₀ hcn, one_smul]

/-- The shift as a linear map. -/
def Tl (B : Base K R) : Module.End K R := B.T.toLinearMap

/-- The elements with ((c T − ν)^k) x = 0. -/
def Vk (B : Base K R) (c ν : K) (k : ℕ) : Submodule K R := LinearMap.ker ((c • Tl B - ν • 1) ^ k)

/-- The elements with ((T − ν)^k) x = 0. -/
def Uk (B : Base K R) (ν : K) (k : ℕ) : Submodule K R := LinearMap.ker ((Tl B - ν • 1) ^ k)

theorem ker_T_ξ (n : ℕ) {x : R} (hx : b.ξ n x = 0) : Tl B x = B.ℓ ^ (2 * n) • x :=
  ker_T B (2 * n) (by simpa using (b.ker_ξ n x).1 hx)

theorem stage1 (hd : ∀ y : R, ∃ x, B.d x = y) (n : ℕ) {ν : K} (hν : B.ℓ ^ (2 * n) ≠ ν) (k : ℕ) (y : R)
    (hy : ((B.ℓ • Tl B - ν • 1) ^ k) y = 0) : ∃! x, ((Tl B - ν • 1) ^ k) x = 0 ∧ b.ξ n x = y :=
  gen_bij (b.ξ n) (Tl B) (B.ℓ • Tl B) ν (fun x => b.ξ_T n x) (b.ξ_onto hd n)
    (fun w hw => ker_bij (b.ξ n) (Tl B) _ ν hν (fun x hx => b.ker_T_ξ n hx) w hw) k y hy

theorem stage2 (hd : ∀ y : R, ∃ x, B.d x = y) (n : ℕ) {ν : K} (hν : B.ℓ ^ (2 * n + 1) ≠ ν) (k : ℕ) (y : R)
    (hy : (((B.ℓ * B.ℓ) • Tl B - ν • 1) ^ k) y = 0) :
    ∃! x, ((B.ℓ • Tl B - ν • 1) ^ k) x = 0 ∧ b.ξ n x = y :=
  gen_bij (b.ξ n) (B.ℓ • Tl B) ((B.ℓ * B.ℓ) • Tl B) ν
    (fun x => by
      change b.ξ n (B.ℓ • B.T x) = (B.ℓ * B.ℓ) • B.T (b.ξ n x)
      rw [_root_.map_smul, b.ξ_T, smul_smul])
    (b.ξ_onto hd n)
    (fun w hw => ker_bij (b.ξ n) (B.ℓ • Tl B) _ ν hν (fun x hx => by
      show B.ℓ • B.T x = _
      rw [show B.T x = Tl B x from rfl, b.ker_T_ξ n hx, smul_smul, pow_succ']) w hw) k y hy

end FBack

end

end DSS.ModeShift.Series
