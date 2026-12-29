import Mathlib.RingTheory.Derivation.Basic
import Mathlib.Tactic.LinearCombination

/-!
# The shift theorem at D = ∞, algebraic part (proof/A_all_modes_shift.md §1; #1329 items 1 and 2)

A *curve* is a commutative algebra `A` over `R` with two derivations, `ds` (the note's ∂_s) and `D`
(its D = (1/c)∂_t), a field `φ` (the rapidity) and a constant `σ`, with

  [∂_s, D] = −σ κ² D   and   φ_s = D² φ,   κ = D φ.

`Curve.Lin` states the linearized equations of the note's proof of the Proposition, with g = δc/c and
δκ = D δφ − g κ:

  ∂_s δφ = D δκ − g D κ,   ∂_s g = 2 σ κ δκ.

`shift_lin` is the Proposition: for a test field `u` (u_s = D² u) and `a` with
a_s = σ(κ² a + κ D f − f D κ), f = D u, the pair (D f + κ a, D a + σ κ f) solves `Lin`.
`err_ds` states the error equations of the converse (the note's "Onto", step 2).
Nothing here is analysis: the derivations are abstract, and `DSS/ModeShiftReal.lean` makes them
partial derivatives of smooth functions of (s, t).
-/

namespace DSS.ModeShift

noncomputable section

open Derivation

/-- A background: two derivations of a commutative `R`-algebra, the rapidity `φ` and the constant `σ`,
with the commutator and the heat equation of the note. -/
structure Curve (R A : Type*) [CommRing R] [CommRing A] [Algebra R A] where
  ds : Derivation R A A
  D : Derivation R A A
  φ : A
  σ : A
  ds_σ : ds σ = 0
  D_σ : D σ = 0
  comm : ∀ x, ds (D x) = D (ds x) - σ * (D φ) ^ 2 * D x
  heat : ds φ = D (D φ)

variable {R A : Type*} [CommRing R] [CommRing A] [Algebra R A]

namespace Curve

/-- κ = D φ. -/
def κ (C : Curve R A) : A := C.D C.φ

/-- δκ = D δφ − g κ. -/
def dκ (C : Curve R A) (p g : A) : A := C.D p - g * C.κ

/-- The linearized equations of section 1: ∂_s δφ = D δκ − g D κ and ∂_s g = 2 σ κ δκ. -/
def Lin (C : Curve R A) (p g : A) : Prop :=
  C.ds p = C.D (C.dκ p g) - g * C.D C.κ ∧ C.ds g = 2 * C.σ * C.κ * C.dκ p g

/-- The equation of a: a_s = σ (κ² a + κ D f − f D κ), f = D u. -/
def AEq (C : Curve R A) (u a : A) : Prop :=
  C.ds a = C.σ * (C.κ ^ 2 * a + C.κ * C.D (C.D u) - C.D u * C.D C.κ)

/-- D (x ^ 2) = 2 x D x. -/
theorem D_sq (D : Derivation R A A) (x : A) : D (x ^ 2) = 2 * x * D x := by
  rw [sq, Derivation.leibniz]; simp only [smul_eq_mul]; ring

/-- **The Proposition** (item 1 of #1329, algebraic form). Let u_s = D² u and f = D u, and let a solve
a_s = σ (κ² a + κ D f − f D κ). Then δφ = D f + κ a and δc/c = D a + σ κ f solve the linearized equations. -/
theorem shift_lin (C : Curve R A) {u a : A} (hu : C.ds u = C.D (C.D u)) (ha : C.AEq u a) :
    C.Lin (C.D (C.D u) + C.κ * a) (C.D a + C.σ * C.κ * C.D u) := by
  unfold AEq at ha
  constructor
  · simp only [dκ, κ, map_add, map_sub, Derivation.leibniz, smul_eq_mul, C.D_σ, C.comm, C.heat, hu, ha, D_sq]
    ring
  · simp only [dκ, κ, map_add, map_sub, Derivation.leibniz, smul_eq_mul, C.D_σ, C.ds_σ, C.comm, C.heat, hu, ha, D_sq]
    ring

/-- The error E₁ = D f + κ a − p of the converse. -/
def E₁ (C : Curve R A) (p f a : A) : A := C.D f + C.κ * a - p

/-- The error E₂ = D a + σ κ f − g of the converse. -/
def E₂ (C : Curve R A) (g f a : A) : A := C.D a + C.σ * C.κ * f - g

/-- **The error equations** (item 2 of #1329; the note's "Onto", step 2). Let (p, g) solve the linearized equations and
continue (f, a) in s by f_s = δκ − a D κ and a_s = σ (κ p − f D κ). Then
∂_s E₁ = −σ κ² E₁ − D κ E₂ and ∂_s E₂ = −σ κ² E₂ − σ D κ E₁. -/
theorem err_ds (C : Curve R A) {p g f a : A} (hL : C.Lin p g) (hf : C.ds f = C.dκ p g - a * C.D C.κ)
    (ha : C.ds a = C.σ * (C.κ * p - f * C.D C.κ)) :
    C.ds (C.E₁ p f a) = -(C.σ * C.κ ^ 2) * C.E₁ p f a - C.D C.κ * C.E₂ g f a ∧
      C.ds (C.E₂ g f a) = -(C.σ * C.κ ^ 2) * C.E₂ g f a - C.σ * C.D C.κ * C.E₁ p f a := by
  obtain ⟨hp, hg⟩ := hL
  constructor
  · simp only [E₁, E₂, dκ, κ, map_add, map_sub, Derivation.leibniz, smul_eq_mul, C.comm, C.heat, hf, ha, hp,
      hg] at *
    ring
  · simp only [E₁, E₂, dκ, κ, map_add, map_sub, Derivation.leibniz, smul_eq_mul, C.D_σ, C.ds_σ, C.comm, C.heat, hf,
      ha, hp, hg] at *
    ring

/-- **The powers** (item 3 of #1329). Let `S` be the change of scale by one echo, an algebra map with
D S = ℓ S D (ℓ = e^Δ, so that D has the power 1), S φ = ε φ (ε = 1 for the echo, ε = −1 for the half echo of an
odd field) and S σ = σ (`hσ`). If the test field has S u = ν u and a has ℓ S a = ε ν a (the power λ + 1 of the note),
then ℓ² S δφ = ν δφ and ℓ² S g = ε ν g: the pair has the power of u, lowered by 2 (ℓ² = e^{2Δ} is the factor of
−2). `hε` says ε² = 1; it is used for δφ only. `hσ` says σ is a constant. -/
theorem shift_power (C : Curve R A) (S : A →ₐ[R] A) {ℓ ε ν : R}
    (hD : ∀ x, C.D (S x) = algebraMap R A ℓ * S (C.D x)) (hφ : S C.φ = algebraMap R A ε * C.φ)
    (hσ : S C.σ = C.σ) (hε : ε * ε = 1) {u a : A} (hu : S u = algebraMap R A ν * u)
    (ha : algebraMap R A ℓ * S a = algebraMap R A (ε * ν) * a) :
    algebraMap R A ℓ ^ 2 * S (C.D (C.D u) + C.κ * a) = algebraMap R A ν * (C.D (C.D u) + C.κ * a) ∧
      algebraMap R A ℓ ^ 2 * S (C.D a + C.σ * C.κ * C.D u) =
        algebraMap R A (ε * ν) * (C.D a + C.σ * C.κ * C.D u) := by
  have Dc : ∀ (r : R) x, C.D (algebraMap R A r * x) = algebraMap R A r * C.D x := by
    intro r x; rw [Derivation.leibniz, Derivation.map_algebraMap]; simp
  have hf : algebraMap R A ℓ * S (C.D u) = algebraMap R A ν * C.D u := by rw [← hD, hu, Dc]
  have hk : algebraMap R A ℓ * S C.κ = algebraMap R A ε * C.κ := by unfold κ; rw [← hD, hφ, Dc]
  have hff : algebraMap R A ℓ ^ 2 * S (C.D (C.D u)) = algebraMap R A ν * C.D (C.D u) := by
    rw [sq, mul_assoc, ← hD, ← Dc, hf, Dc]
  have hDa : algebraMap R A ℓ ^ 2 * S (C.D a) = algebraMap R A (ε * ν) * C.D a := by
    rw [sq, mul_assoc, ← hD, ← Dc, ha, Dc]
  have hε' : algebraMap R A ε * algebraMap R A ε = 1 := by rw [← map_mul, hε, map_one]
  simp only [map_mul] at *
  constructor
  · simp only [map_add, map_mul, mul_add]
    linear_combination hff + (algebraMap R A ℓ * S a) * hk + (algebraMap R A ε * C.κ) * ha +
      (algebraMap R A ν * C.κ * a) * hε'
  · simp only [map_add, map_mul, mul_add, hσ]
    linear_combination hDa + (C.σ * (algebraMap R A ℓ * S (C.D u))) * hk + (C.σ * algebraMap R A ε * C.κ) * hf

end Curve

end

end DSS.ModeShift
