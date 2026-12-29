import Mathlib.RingTheory.Derivation.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination
import DSS.ModeShiftReactR
import DSS.ModeShift

namespace DSS.ModeShiftReact

noncomputable section

open Derivation

structure Bg (R A : Type*) [CommRing R] [CommRing A] [Algebra R A] where
  ds : Derivation R A A
  D : Derivation R A A
  φ : A
  e : A
  e1 : A
  h : A
  s : A
  E : A
  ds_e : ds e = 0
  D_e : D e = 0
  ds_e1 : ds e1 = 0
  D_e1 : D e1 = 0
  ds_h : ds h = 0
  D_h : D h = 0
  ds_s : ds s = 1
  D_s : D s = 0
  two : 2 * h = 1
  e1_def : (1 - e) * e1 = e
  comm : ∀ x, ds (D x) = D (ds x) - E * D x
  wave : D (D φ) = (1 + e) * ds φ + 2 * e * s * ds (ds φ) + 2 * e * s * E * ds φ
  metric : E + 2 * e1 * (E + s * ds E) =
    h * (D φ ^ 2 + 2 * e * s * ds φ ^ 2) + 2 * e1 * s * E * (h * (D φ ^ 2 + 2 * e * s * ds φ ^ 2) - E)
  mom : D E = D φ * ds φ * (1 - e + 2 * e * s * E)

variable {R A : Type*} [CommRing R] [CommRing A] [Algebra R A]

theorem D_ofNat (D : Derivation R A A) (n : ℕ) [n.AtLeastTwo] : D (no_index (OfNat.ofNat n : A)) = 0 := by
  have h : ((n : ℕ) : A) = OfNat.ofNat n := Nat.cast_ofNat
  rw [← h]
  exact D.map_natCast n


namespace Bg

def κ (B : Bg R A) : A := B.D B.φ
def ζ (B : Bg R A) : A := B.ds B.φ
def S (B : Bg R A) : A := B.κ ^ 2 + 2 * B.e * B.s * B.ζ ^ 2

def τ (B : Bg R A) (u : A) : A :=
  B.D (B.D u) - (1 + B.e) * B.ds u - 2 * B.e * B.s * B.ds (B.ds u) - 2 * B.e * B.s * B.E * B.ds u

def ρ1 (B : Bg R A) (p g : A) : A :=
  B.D (B.D p - g * B.κ) - g * B.D B.κ -
    ((1 + B.e) * B.ds p + 2 * B.e * B.s * B.ds (B.ds p) + 2 * B.e * B.s * (B.ds g * B.ζ + B.E * B.ds p))

def dS (B : Bg R A) (p g : A) : A :=
  2 * B.κ * (B.D p - g * B.κ) + 4 * B.e * B.s * B.ζ * B.ds p

def ρ2 (B : Bg R A) (p g : A) : A :=
  B.ds g + 2 * B.e1 * (B.ds g + B.s * B.ds (B.ds g)) -
    (B.h * B.dS p g + 2 * B.e1 * B.s * (B.ds g * (B.h * B.S - B.E) + B.E * (B.h * B.dS p g - B.ds g)))

def AEq (B : Bg R A) (u a : A) : Prop :=
  B.ds a = B.h * (B.κ ^ 2 * a + B.κ * B.D (B.D u) - B.D u * B.D B.κ)

end Bg

section Field

variable {K : Type*} [Field K] [CharZero K] [Algebra R K]

namespace Bg

theorem h_eq (B : Bg R K) : B.h = 1 / 2 :=
  eq_div_of_mul_eq two_ne_zero (by rw [mul_comm]; exact B.two)

omit [CharZero K] in
theorem e1_eq (B : Bg R K) (h1 : 1 - B.e ≠ 0) : B.e1 = B.e * (1 - B.e)⁻¹ := by
  rw [← div_eq_mul_inv]
  exact eq_div_of_mul_eq h1 (by rw [mul_comm]; exact B.e1_def)

theorem ds_ζ (B : Bg R K) (he : B.e ≠ 0) (hs : B.s ≠ 0) :
    B.ds (B.ds B.φ) = B.h * B.e⁻¹ * B.s⁻¹ *
      (B.D (B.D B.φ) - (1 + B.e) * B.ds B.φ - 2 * B.e * B.s * B.E * B.ds B.φ) := by
  rw [B.h_eq]
  field_simp
  linear_combination (-1 : K) * B.wave

theorem ds_E (B : Bg R K) (he : B.e ≠ 0) (hs : B.s ≠ 0) (h1 : 1 - B.e ≠ 0) :
    B.ds B.E = (B.h * (B.D B.φ ^ 2 + 2 * B.e * B.s * B.ds B.φ ^ 2) +
      2 * (B.e * (1 - B.e)⁻¹) * B.s * B.E * (B.h * (B.D B.φ ^ 2 + 2 * B.e * B.s * B.ds B.φ ^ 2) - B.E) -
      B.E - 2 * (B.e * (1 - B.e)⁻¹) * B.E) * (B.h * (1 - B.e) * B.e⁻¹ * B.s⁻¹) := by
  have m := B.metric
  rw [B.e1_eq h1, B.h_eq] at m
  rw [B.h_eq]
  field_simp
  field_simp at m
  linear_combination m


/-- **The identity for the wave equation** at finite `e`. -/
theorem rho1_eq (B : Bg R K) (he : B.e ≠ 0) (hs : B.s ≠ 0) (h1 : 1 - B.e ≠ 0) {u a : K}
    (ha : B.AEq u a) :
    B.ρ1 (B.D (B.D u) + B.κ * a) (B.D a + B.h * B.κ * B.D u) =
      B.D (B.D (B.τ u)) + B.e * R1 B.e B.s B.E B.κ (B.D B.κ) (B.D (B.D B.κ)) B.ζ (B.D B.ζ) (B.D (B.D B.ζ))
        (B.D u) (B.D (B.D u)) (B.D (B.D (B.D u))) (B.ds u) (B.D (B.ds u)) (B.D (B.D (B.ds u))) a (B.D a) := by
  unfold AEq κ at ha
  simp only [ρ1, τ, κ, ζ, R1, ha, map_add, map_sub, Derivation.leibniz, smul_eq_mul, B.comm, B.ds_ζ he hs,
    B.ds_E he hs h1, B.mom, B.D_e, B.ds_e, B.D_s, B.ds_s, B.D_h, B.ds_h, Derivation.leibniz_inv, Derivation.map_one_eq_zero,
    D_ofNat, Derivation.leibniz_pow, map_zero]
  rw [B.h_eq]
  field_simp
  ring


/-- **The identity for the metric equation** at finite `e`. -/
theorem rho2_eq (B : Bg R K) (he : B.e ≠ 0) (hs : B.s ≠ 0) (h1 : 1 - B.e ≠ 0) {u a : K}
    (ha : B.AEq u a) :
    B.ρ2 (B.D (B.D u) + B.κ * a) (B.D a + B.h * B.κ * B.D u) =
      -(B.κ * B.D (B.τ u)) / (2 * (1 - B.e)) +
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

end Field

end

end DSS.ModeShiftReact
