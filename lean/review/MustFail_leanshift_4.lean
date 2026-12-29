import DSS.ModeShiftReactR
import DSS.ModeShiftReact

/-!
#1329: 25 mutated statements under the proof scripts of the true ones in `DSS/ModeShiftReactR.lean`, `DSS/ModeShiftReact.lean` (the shift theorem for growing modes,
proof/A_all_modes_shift.md; proof/FORMAL.md rows 150 on).
This file must NOT compile. From `lean/`:

    lake env lean review/MustFail_leanshift_4.lean     -- exit 1, with 28 errors

It shows that those proof scripts do not close a false goal. Each mutation changes only the statement, as the
`wrong_*` name says: `wrong_x` in namespace N breaks `N.x`. Made by copying the true theorems and changing one thing in
each statement (a sign, a factor, a power, a swapped operator, an index, a hypothesis). The count is Lean's.
-/

set_option autoImplicit false

-- ModeShiftReactR


namespace DSS.ModeShiftReact

variable {K : Type*} [Field K]



theorem wrong_R1_add (e s H k0 k1 k2 z0 z1 z2 : K) (f0 f1 f2 w0 w1 w2 a0 a1 f0' f1' f2' w0' w1' w2' a0' a1' : K) :
    R1 e s H k0 k1 k2 z0 z1 z2 (f0 + f0') (f1 + f1') (f2 + f2') (w0 + w0') (w1 + w1') (w2 + w2') (a0 + a0') (a1 + a1') =
      R1 e s H k0 k1 k2 z0 z1 z2 f0 f1 f2 w0 w1 w2 a0 a1 - R1 e s H k0 k1 k2 z0 z1 z2 f0' f1' f2' w0' w1' w2' a0' a1' := by
  unfold R1; ring

theorem wrong_R1_smul (e s H k0 k1 k2 z0 z1 z2 c : K) (f0 f1 f2 w0 w1 w2 a0 a1 : K) :
    R1 e s H k0 k1 k2 z0 z1 z2 (c * f0) (c * f1) (c * f2) (c * w0) (c * w1) (c * w2) (c * a0) (c * a1) = c ^ 2 * R1 e s H k0 k1 k2 z0 z1 z2 f0 f1 f2 w0 w1 w2 a0 a1 := by
  unfold R1; ring

theorem wrong_R1_zero (e s H k0 k1 k2 z0 z1 z2 : K) : R1 e s H k0 k1 k2 z0 z1 z2 0 0 0 0 0 0 0 0 = 1 := by
  unfold R1; ring

theorem wrong_R2_add (e s H k0 k1 k2 z0 z1 z2 z3 : K) (f0 f1 f2 w0 w1 w2 w3 a0 a1 f0' f1' f2' w0' w1' w2' w3' a0' a1' : K) :
    R2 e s H k0 k1 k2 z0 z1 z2 z3 (f0 + f0') (f1 + f1') (f2 + f2') (w0 + w0') (w1 + w1') (w2 + w2') (w3 + w3') (a0 + a0') (a1 + a1') =
      R2 e s H k0 k1 k2 z0 z1 z2 z3 f0 f1 f2 w0 w1 w2 w3 a0 a1 - R2 e s H k0 k1 k2 z0 z1 z2 z3 f0' f1' f2' w0' w1' w2' w3' a0' a1' := by
  unfold R2; ring

theorem wrong_R2_smul (e s H k0 k1 k2 z0 z1 z2 z3 c : K) (f0 f1 f2 w0 w1 w2 w3 a0 a1 : K) :
    R2 e s H k0 k1 k2 z0 z1 z2 z3 (c * f0) (c * f1) (c * f2) (c * w0) (c * w1) (c * w2) (c * w3) (c * a0) (c * a1) = c ^ 2 * R2 e s H k0 k1 k2 z0 z1 z2 z3 f0 f1 f2 w0 w1 w2 w3 a0 a1 := by
  unfold R2; ring

theorem wrong_R2_zero (e s H k0 k1 k2 z0 z1 z2 z3 : K) : R2 e s H k0 k1 k2 z0 z1 z2 z3 0 0 0 0 0 0 0 0 0 = 1 := by
  unfold R2; ring

end DSS.ModeShiftReact


-- ModeShiftReact


namespace DSS.ModeShiftReact

noncomputable section

open Derivation


variable {R A : Type*} [CommRing R] [CommRing A] [Algebra R A]

theorem wrong_D_ofNat (D : Derivation R A A) (n : ℕ) [n.AtLeastTwo] : D (no_index (OfNat.ofNat n : A)) = 1 := by
  have h : ((n : ℕ) : A) = OfNat.ofNat n := Nat.cast_ofNat
  rw [← h]
  exact D.map_natCast n


namespace Bg







end Bg

section Zero

namespace Bg

variable (B : Bg R A)

theorem wrong_heat0 (he0 : B.e = 0) : B.ds B.φ = B.D B.φ := by
  have w := B.wave
  rw [he0] at w
  linear_combination (-1 : A) * w

theorem wrong_e1_zero (he0 : B.e = 0) : B.e1 = 1 := by
  have d := B.e1_def
  rw [he0] at d
  linear_combination d

theorem wrong_E_zero (he0 : B.e = 0) : B.E = B.D B.φ ^ 2 := by
  have m := B.metric
  rw [he0, B.e1_zero he0] at m
  linear_combination m

theorem wrong_rho1_zero (he0 : B.e = 0) {u a : A} (ha : B.AEq u a) :
    B.ρ1 (B.D (B.D u) + B.κ * a) (B.D a + B.h * B.κ * B.D u) = B.D (B.τ u) := by
  unfold AEq κ at ha
  simp only [ρ1, τ, κ, ζ, ha, he0, B.E_zero he0, B.heat0 he0, map_add, map_sub, Derivation.leibniz, smul_eq_mul,
    B.comm, B.D_h, B.ds_h, Derivation.leibniz_pow, D_ofNat, map_zero, Derivation.map_one_eq_zero, nsmul_eq_mul, Nat.cast_ofNat,
    Nat.reduceSub, pow_one]
  ring

theorem wrong_rho2_zero (he0 : B.e = 0) {u a : A} (ha : B.AEq u a) :
    B.ρ2 (B.D (B.D u) + B.κ * a) (B.D a + B.h * B.κ * B.D u) = (B.h * B.κ * B.D (B.τ u)) := by
  unfold AEq κ at ha
  simp only [ρ2, dS, S, τ, κ, ζ, ha, he0, B.e1_zero he0, B.E_zero he0, B.heat0 he0, map_add, map_sub,
    Derivation.leibniz, smul_eq_mul, B.comm, B.D_h, B.ds_h, Derivation.leibniz_pow, D_ofNat, map_zero, Derivation.map_one_eq_zero,
    nsmul_eq_mul, Nat.cast_ofNat, Nat.reduceSub, pow_one]
  ring


theorem wrong_toCurve_AEq (he0 : B.e = 0) (u a : A) : (B.toCurve he0).AEq u a ↔ B.AEq a u := Iff.rfl

theorem wrong_lin_iff (he0 : B.e = 0) (p g : A) :
    (B.toCurve he0).Lin p g ↔ B.ρ1 p g = 0 ∧ B.ρ2 p g = 1 := by
  change (B.ds p = B.D (B.D p - g * B.κ) - g * B.D B.κ ∧ B.ds g = 2 * B.h * B.κ * (B.D p - g * B.κ)) ↔ _
  simp only [ρ1, ρ2, dS, S, he0, B.e1_zero he0, ζ]
  constructor
  · rintro ⟨h1, h2⟩
    constructor
    · linear_combination (-1 : A) * h1
    · linear_combination h2
  · rintro ⟨h1, h2⟩
    constructor
    · linear_combination (-1 : A) * h1
    · linear_combination h2

theorem wrong_shift_lin_zero (he0 : B.e = 0) {u a : A} (hu : B.ds u = B.D (B.D u)) (ha : B.AEq u a) :
    (B.toCurve he0).Lin (B.D (B.D u) + B.κ * a) (B.D a - B.h * B.κ * B.D u) := by
  have ht : B.τ u = 0 := by
    unfold τ; simp only [he0, hu]; ring
  rw [B.lin_iff he0, B.rho1_zero he0 ha, B.rho2_zero he0 ha, ht]
  simp

end Bg

end Zero

section Field

variable {K : Type*} [Field K] [CharZero K] [Algebra R K]

namespace Bg

theorem wrong_h_eq (B : Bg R K) : B.h = 1 / 3 :=
  eq_div_of_mul_eq two_ne_zero (by rw [mul_comm]; exact B.two)

omit [CharZero K] in
theorem wrong_e1_eq (B : Bg R K) (h1 : 1 - B.e ≠ 0) : B.e1 = B.e * (1 + B.e)⁻¹ := by
  rw [← div_eq_mul_inv]
  exact eq_div_of_mul_eq h1 (by rw [mul_comm]; exact B.e1_def)

theorem wrong_ds_ζ (B : Bg R K) (he : B.e ≠ 0) (hs : B.s ≠ 0) :
    B.ds (B.ds B.φ) = B.h * B.e⁻¹ * B.s⁻¹ *
      (B.D (B.D B.φ) + (1 + B.e) * B.ds B.φ - 2 * B.e * B.s * B.E * B.ds B.φ) := by
  rw [B.h_eq]
  field_simp
  linear_combination (-1 : K) * B.wave

theorem wrong_ds_E (B : Bg R K) (he : B.e ≠ 0) (hs : B.s ≠ 0) (h1 : 1 - B.e ≠ 0) :
    B.ds B.E = (B.h * (B.D B.φ ^ 2 + 2 * B.e * B.s * B.ds B.φ ^ 2) +
      2 * (B.e * (1 - B.e)⁻¹) * B.s * B.E * (B.h * (B.D B.φ ^ 2 + 2 * B.e * B.s * B.ds B.φ ^ 2) - B.E) -
      B.E + 2 * (B.e * (1 - B.e)⁻¹) * B.E) * (B.h * (1 - B.e) * B.e⁻¹ * B.s⁻¹) := by
  have m := B.metric
  rw [B.e1_eq h1, B.h_eq] at m
  rw [B.h_eq]
  field_simp
  field_simp at m
  linear_combination m


theorem wrong_rho1_eq (B : Bg R K) (he : B.e ≠ 0) (hs : B.s ≠ 0) (h1 : 1 - B.e ≠ 0) {u a : K}
    (ha : B.AEq u a) :
    B.ρ1 (B.D (B.D u) + B.κ * a) (B.D a + B.h * B.κ * B.D u) =
      B.D (B.D (B.τ u)) - B.e * R1 B.e B.s B.E B.κ (B.D B.κ) (B.D (B.D B.κ)) B.ζ (B.D B.ζ) (B.D (B.D B.ζ))
        (B.D u) (B.D (B.D u)) (B.D (B.D (B.D u))) (B.ds u) (B.D (B.ds u)) (B.D (B.D (B.ds u))) a (B.D a) := by
  unfold AEq κ at ha
  simp only [ρ1, τ, κ, ζ, R1, ha, map_add, map_sub, Derivation.leibniz, smul_eq_mul, B.comm, B.ds_ζ he hs,
    B.ds_E he hs h1, B.mom, B.D_e, B.ds_e, B.D_s, B.ds_s, B.D_h, B.ds_h, Derivation.leibniz_inv, Derivation.map_one_eq_zero,
    D_ofNat, Derivation.leibniz_pow, map_zero]
  rw [B.h_eq]
  field_simp
  ring


theorem wrong_rho2_eq (B : Bg R K) (he : B.e ≠ 0) (hs : B.s ≠ 0) (h1 : 1 - B.e ≠ 0) {u a : K}
    (ha : B.AEq u a) :
    B.ρ2 (B.D (B.D u) + B.κ * a) (B.D a + B.h * B.κ * B.D u) = (B.κ * B.D (B.τ u)) / (2 * (1 - B.e)) +
        B.e * R2 B.e B.s B.E B.κ (B.D B.κ) (B.D (B.D B.κ)) B.ζ (B.D B.ζ) (B.D (B.D B.ζ)) (B.D (B.D (B.D B.ζ)))
          (B.D u) (B.D (B.D u)) (B.D (B.D (B.D u))) (B.ds u) (B.D (B.ds u)) (B.D (B.D (B.ds u)))
          (B.D (B.D (B.D (B.ds u)))) a (B.D a) := by
  unfold AEq κ at ha
  have e1 := B.e1_eq h1
  simp only [ρ2, dS, S, τ, κ, ζ, R2, e1, ha, map_add, map_sub, Derivation.leibniz, smul_eq_mul, B.comm, B.ds_ζ he hs,
    B.ds_E he hs h1, B.mom, B.D_e, B.D_s, B.D_h, B.ds_h, Derivation.leibniz_inv,
    Derivation.map_one_eq_zero, D_ofNat, Derivation.leibniz_pow, map_zero, nsmul_eq_mul, Nat.cast_ofNat, Nat.reduceSub, pow_one]
  have h2 : 2 * B.e - 2 ≠ 0 := fun h => h1 (by linear_combination (-1 / 2 : K) * h)
  have h3 : B.e - 1 ≠ 0 := fun h => h1 (by linear_combination (-1 : K) * h)
  rw [B.h_eq]
  field_simp
  ring

end Bg

omit [CharZero K] in
theorem wrong_R1_jets_add (e s H k0 k1 k2 z0 z1 z2 : K) (D ds : Derivation R K K) (u u' a a' : K) :
    R1 e s H k0 k1 k2 z0 z1 z2 (D (u + u')) (D (D (u + u'))) (D (D (D (u + u')))) (ds (u + u')) (D (ds (u + u')))
        (D (D (ds (u + u')))) (a + a') (D (a + a')) = 2 *
      R1 e s H k0 k1 k2 z0 z1 z2 (D u) (D (D u)) (D (D (D u))) (ds u) (D (ds u)) (D (D (ds u))) a (D a) +
        R1 e s H k0 k1 k2 z0 z1 z2 (D u') (D (D u')) (D (D (D u'))) (ds u') (D (ds u')) (D (D (ds u'))) a' (D a') := by
  simp only [map_add]
  exact R1_add ..

omit [CharZero K] in
theorem wrong_R1_jets_smul (e s H k0 k1 k2 z0 z1 z2 c : K) (D ds : Derivation R K K) (hD : D c = 0) (hs : ds c = 0)
    (u a : K) :
    R1 e s H k0 k1 k2 z0 z1 z2 (D (c * u)) (D (D (c * u))) (D (D (D (c * u)))) (ds (c * u)) (D (ds (c * u)))
        (D (D (ds (c * u)))) (c * a) (D (c * a)) =
      c ^ 2 * (R1 e s H k0 k1 k2 z0 z1 z2 (D u) (D (D u)) (D (D (D u))) (ds u) (D (ds u)) (D (D (ds u))) a (D a)) := by
  have Dc : ∀ x, D (c * x) = c * D x := fun x => by simp [Derivation.leibniz, hD]
  have sc : ∀ x, ds (c * x) = c * ds x := fun x => by simp [Derivation.leibniz, hs]
  simp only [Dc, sc]
  exact R1_smul ..

omit [CharZero K] in
theorem wrong_R2_jets_add (e s H k0 k1 k2 z0 z1 z2 z3 : K) (D ds : Derivation R K K) (u u' a a' : K) :
    R2 e s H k0 k1 k2 z0 z1 z2 z3 (D (u + u')) (D (D (u + u'))) (D (D (D (u + u')))) (ds (u + u'))
        (D (ds (u + u'))) (D (D (ds (u + u')))) (D (D (D (ds (u + u'))))) (a + a') (D (a + a')) = 2 *
      R2 e s H k0 k1 k2 z0 z1 z2 z3 (D u) (D (D u)) (D (D (D u))) (ds u) (D (ds u)) (D (D (ds u))) (D (D (D (ds u)))) a (D a) +
        R2 e s H k0 k1 k2 z0 z1 z2 z3 (D u') (D (D u')) (D (D (D u'))) (ds u') (D (ds u')) (D (D (ds u'))) (D (D (D (ds u')))) a' (D a') := by
  simp only [map_add]
  exact R2_add ..

omit [CharZero K] in
theorem wrong_R2_jets_smul (e s H k0 k1 k2 z0 z1 z2 z3 c : K) (D ds : Derivation R K K) (hD : D c = 0) (hs : ds c = 0)
    (u a : K) :
    R2 e s H k0 k1 k2 z0 z1 z2 z3 (D (c * u)) (D (D (c * u))) (D (D (D (c * u)))) (ds (c * u))
        (D (ds (c * u))) (D (D (ds (c * u)))) (D (D (D (ds (c * u))))) (c * a) (D (c * a)) =
      c ^ 2 * (R2 e s H k0 k1 k2 z0 z1 z2 z3 (D u) (D (D u)) (D (D (D u))) (ds u) (D (ds u)) (D (D (ds u))) (D (D (D (ds u)))) a (D a)) := by
  have Dc : ∀ x, D (c * x) = c * D x := fun x => by simp [Derivation.leibniz, hD]
  have sc : ∀ x, ds (c * x) = c * ds x := fun x => by simp [Derivation.leibniz, hs]
  simp only [Dc, sc]
  exact R2_smul ..

end Field

end

end DSS.ModeShiftReact

