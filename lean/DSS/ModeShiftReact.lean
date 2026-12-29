import Mathlib.RingTheory.Derivation.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination
import DSS.ModeShiftReactR
import DSS.ModeShift

/-!
# The identity at finite D (proof/A_all_modes_shift.md §5; #1329 piece 4)

With e = 1/(D − 2), e₁ = e/(1 − e), h = 1/2 and s = r²/(2n), a *background* `Bg` is a commutative algebra with two
derivations `ds` (∂_s) and `D` ((1/c)∂_t), the field `φ`, the constants e, e₁, h, s (ds s = 1), and the field E = c_s/c.
Each background relation is a named hypothesis of the structure: `wave` (D κ = (1+e) ζ + 2 e s ζ_s + 2 e s E ζ, with
κ = D φ and ζ = ∂_s φ), `metric` (the equation for E), `mom` (the momentum constraint
D E = κ ζ (1 − e + 2 e s E)) and `comm` ([∂_s, D] = −E D). `τ u` is the test-field operator
D² u − (1+e) u_s − 2 e s u_ss − 2 e s E u_s. `ρ1` and `ρ2` are the linearized wave and metric equations at
(p, g), with δκ = D p − g κ and ε = ∂_s g.

`rho1_eq` and `rho2_eq`: for p = D² u + κ a and g = D a + h κ D u, with `AEq` (a_s = h (κ² a + κ D f − f D κ), f = D u),

  ρ1 = D² τ + e R1   and   ρ2 = −κ D τ / (2 (1 − e)) + e R2,

with R1 (54 terms) and R2 (62 terms) in `DSS/ModeShiftReactR.lean`, written by `lean/review/gen_react.py` from
solver/newmath/mode_reaction_R.txt and read back through sympy by `gen_react.py --check`. Both are linear in
(f, w, a) and their jets (`R1_add`, `R1_smul`, `R1_jets_add`, `R1_jets_smul`, and the same for R2).
At e = 0 (`rho1_zero`, `rho2_zero`, over a ring): ρ1 = D² τ and ρ2 = −h κ D τ, `toCurve` is piece 1's `Curve`
with σ = h, `lin_iff` says `Lin ↔ ρ1 = 0 ∧ ρ2 = 0`, and `shift_lin_zero` recovers `shift_lin`.

What this does not say:
* The finite-e identities are over a *field* `K` (characteristic 0) with `e ≠ 0`, `s ≠ 0` and `1 − e ≠ 0` as
  hypotheses, not over a general commutative ring. The proof divides by 2, e, s and 1 − e (it solves ζ_s and E_s from
  the background relations). The case e = 0 is the separate ring-level part above.
* That every mode comes from some u at finite e is not proved. Only the map u ↦ (p, g) is treated, not its surjectivity.
* The background relations are hypotheses. No solution is exhibited, so nothing here shows that a background exists.
* R1 and R2 are not shown small, and no smallness of e R is claimed. Nothing here says anything about the spectrum.
-/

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

section Zero

namespace Bg

variable (B : Bg R A)

theorem heat0 (he0 : B.e = 0) : B.ds B.φ = B.D (B.D B.φ) := by
  have w := B.wave
  rw [he0] at w
  linear_combination (-1 : A) * w

theorem e1_zero (he0 : B.e = 0) : B.e1 = 0 := by
  have d := B.e1_def
  rw [he0] at d
  linear_combination d

theorem E_zero (he0 : B.e = 0) : B.E = B.h * B.D B.φ ^ 2 := by
  have m := B.metric
  rw [he0, B.e1_zero he0] at m
  linear_combination m

theorem rho1_zero (he0 : B.e = 0) {u a : A} (ha : B.AEq u a) :
    B.ρ1 (B.D (B.D u) + B.κ * a) (B.D a + B.h * B.κ * B.D u) = B.D (B.D (B.τ u)) := by
  unfold AEq κ at ha
  simp only [ρ1, τ, κ, ζ, ha, he0, B.E_zero he0, B.heat0 he0, map_add, map_sub, Derivation.leibniz, smul_eq_mul,
    B.comm, B.D_h, B.ds_h, Derivation.leibniz_pow, D_ofNat, map_zero, Derivation.map_one_eq_zero, nsmul_eq_mul, Nat.cast_ofNat,
    Nat.reduceSub, pow_one]
  ring

theorem rho2_zero (he0 : B.e = 0) {u a : A} (ha : B.AEq u a) :
    B.ρ2 (B.D (B.D u) + B.κ * a) (B.D a + B.h * B.κ * B.D u) = -(B.h * B.κ * B.D (B.τ u)) := by
  unfold AEq κ at ha
  simp only [ρ2, dS, S, τ, κ, ζ, ha, he0, B.e1_zero he0, B.E_zero he0, B.heat0 he0, map_add, map_sub,
    Derivation.leibniz, smul_eq_mul, B.comm, B.D_h, B.ds_h, Derivation.leibniz_pow, D_ofNat, map_zero, Derivation.map_one_eq_zero,
    nsmul_eq_mul, Nat.cast_ofNat, Nat.reduceSub, pow_one]
  ring

/-- At `e = 0` the background is piece 1's `Curve`, with `σ = h = 1/2`. -/
def toCurve (he0 : B.e = 0) : ModeShift.Curve R A where
  ds := B.ds
  D := B.D
  φ := B.φ
  σ := B.h
  ds_σ := B.ds_h
  D_σ := B.D_h
  comm x := by rw [B.comm, B.E_zero he0]
  heat := B.heat0 he0

theorem toCurve_AEq (he0 : B.e = 0) (u a : A) : (B.toCurve he0).AEq u a ↔ B.AEq u a := Iff.rfl

theorem lin_iff (he0 : B.e = 0) (p g : A) :
    (B.toCurve he0).Lin p g ↔ B.ρ1 p g = 0 ∧ B.ρ2 p g = 0 := by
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

/-- **Piece 1's Proposition from the finite-`D` identity at `e = 0`**: `ρ1 = D² τ`, `ρ2 = -h κ D τ` and `τ u = 0`
for `u_s = D² u` give the linearized equations of `shift_lin`. -/
theorem shift_lin_zero (he0 : B.e = 0) {u a : A} (hu : B.ds u = B.D (B.D u)) (ha : B.AEq u a) :
    (B.toCurve he0).Lin (B.D (B.D u) + B.κ * a) (B.D a + B.h * B.κ * B.D u) := by
  have ht : B.τ u = 0 := by
    unfold τ; simp only [he0, hu]; ring
  rw [B.lin_iff he0, B.rho1_zero he0 ha, B.rho2_zero he0 ha, ht]
  simp

end Bg

end Zero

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

omit [CharZero K] in
theorem R1_jets_add (e s H k0 k1 k2 z0 z1 z2 : K) (D ds : Derivation R K K) (u u' a a' : K) :
    R1 e s H k0 k1 k2 z0 z1 z2 (D (u + u')) (D (D (u + u'))) (D (D (D (u + u')))) (ds (u + u')) (D (ds (u + u')))
        (D (D (ds (u + u')))) (a + a') (D (a + a')) =
      R1 e s H k0 k1 k2 z0 z1 z2 (D u) (D (D u)) (D (D (D u))) (ds u) (D (ds u)) (D (D (ds u))) a (D a) +
        R1 e s H k0 k1 k2 z0 z1 z2 (D u') (D (D u')) (D (D (D u'))) (ds u') (D (ds u')) (D (D (ds u'))) a' (D a') := by
  simp only [map_add]
  exact R1_add ..

omit [CharZero K] in
theorem R1_jets_smul (e s H k0 k1 k2 z0 z1 z2 c : K) (D ds : Derivation R K K) (hD : D c = 0) (hs : ds c = 0)
    (u a : K) :
    R1 e s H k0 k1 k2 z0 z1 z2 (D (c * u)) (D (D (c * u))) (D (D (D (c * u)))) (ds (c * u)) (D (ds (c * u)))
        (D (D (ds (c * u)))) (c * a) (D (c * a)) =
      c * (R1 e s H k0 k1 k2 z0 z1 z2 (D u) (D (D u)) (D (D (D u))) (ds u) (D (ds u)) (D (D (ds u))) a (D a)) := by
  have Dc : ∀ x, D (c * x) = c * D x := fun x => by simp [Derivation.leibniz, hD]
  have sc : ∀ x, ds (c * x) = c * ds x := fun x => by simp [Derivation.leibniz, hs]
  simp only [Dc, sc]
  exact R1_smul ..

omit [CharZero K] in
theorem R2_jets_add (e s H k0 k1 k2 z0 z1 z2 z3 : K) (D ds : Derivation R K K) (u u' a a' : K) :
    R2 e s H k0 k1 k2 z0 z1 z2 z3 (D (u + u')) (D (D (u + u'))) (D (D (D (u + u')))) (ds (u + u'))
        (D (ds (u + u'))) (D (D (ds (u + u')))) (D (D (D (ds (u + u'))))) (a + a') (D (a + a')) =
      R2 e s H k0 k1 k2 z0 z1 z2 z3 (D u) (D (D u)) (D (D (D u))) (ds u) (D (ds u)) (D (D (ds u))) (D (D (D (ds u)))) a (D a) +
        R2 e s H k0 k1 k2 z0 z1 z2 z3 (D u') (D (D u')) (D (D (D u'))) (ds u') (D (ds u')) (D (D (ds u'))) (D (D (D (ds u')))) a' (D a') := by
  simp only [map_add]
  exact R2_add ..

omit [CharZero K] in
theorem R2_jets_smul (e s H k0 k1 k2 z0 z1 z2 z3 c : K) (D ds : Derivation R K K) (hD : D c = 0) (hs : ds c = 0)
    (u a : K) :
    R2 e s H k0 k1 k2 z0 z1 z2 z3 (D (c * u)) (D (D (c * u))) (D (D (D (c * u)))) (ds (c * u))
        (D (ds (c * u))) (D (D (ds (c * u)))) (D (D (D (ds (c * u))))) (c * a) (D (c * a)) =
      c * (R2 e s H k0 k1 k2 z0 z1 z2 z3 (D u) (D (D u)) (D (D (D u))) (ds u) (D (ds u)) (D (D (ds u))) (D (D (D (ds u)))) a (D a)) := by
  have Dc : ∀ x, D (c * x) = c * D x := fun x => by simp [Derivation.leibniz, hD]
  have sc : ∀ x, ds (c * x) = c * ds x := fun x => by simp [Derivation.leibniz, hs]
  simp only [Dc, sc]
  exact R2_smul ..

end Field

end

end DSS.ModeShiftReact
