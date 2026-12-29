import DSS.ModeShiftMult
import Mathlib.RingTheory.PowerSeries.Derivative

/-!
# A frame of formal power series in z with coefficients in functions of τ (#1329 item 5)

The modes of the note are functions of (z, τ) with z = s/t², τ = ln(−t), analytic in z and smooth in τ. Here z
is formal: `A = R⟦X⟧`, with `R` an algebra of functions of τ (`Base`: ∂_τ, the shift of τ by one half echo, and e = e^{−τ}).
The derivations are

  ∂_s = e² ∂_X   and   D = a (∂_τ − 2 X ∂_X),

with the coefficient `a` (the note's c⁻¹ t⁻¹) a unit. `Back` is a background given by `a`, φ and σ with the two
equations of the note (`ds_a`: c_s = σ κ² c in the form ∂_s a = −σ κ² a, and `heat`), and it makes a `Frame`
(`frame`). The two hypotheses of analysis of a `Frame` are proved here: a linear system in s has a unique solution
for each value at s = 0 (a recursion on the coefficients) and what ∂_s and D both kill is fixed by the shift.

What is not shown: convergence of the series in |z| < R (the modes here are formal in z), and the conditions of
`Z0` at s = 0 that need ordinary differential equations in τ (`L0_onto`, `L0_ker`, `D0_onto`). `z0_of` gives
the other two from ν ≠ 1 and ν ≠ εℓ.
-/

namespace DSS.ModeShift.Series

noncomputable section

set_option linter.unusedSimpArgs false
set_option linter.unusedSectionVars false

open PowerSeries Derivation

/-- The functions of τ: a commutative algebra `R` over `K` with ∂_τ, the shift of τ by one half echo (`T`) and
e = e^{−τ}, which `T` rescales by ℓ⁻¹. The constants of ∂_τ are fixed by the shift. -/
structure Base (K R : Type*) [Field K] [CommRing R] [Algebra K R] where
  d : Derivation K R R
  T : R →ₐ[K] R
  e : R
  ℓ : K
  ℓ_ne : ℓ ≠ 0
  e_unit : IsUnit e
  d_e : d e = -e
  T_e : ℓ • T e = e
  d_T : ∀ x, d (T x) = T (d x)
  const : ∀ x, d x = 0 → T x = x

variable {K R : Type*} [Field K] [CharZero K] [CommRing R] [Algebra K R]

/-- ∂_τ on each coefficient. -/
def dcoFun (d : Derivation K R R) (x : R⟦X⟧) : R⟦X⟧ := PowerSeries.mk fun n => d (coeff n x)

@[simp] theorem coeff_dcoFun (d : Derivation K R R) (x : R⟦X⟧) (n : ℕ) :
    coeff n (dcoFun d x) = d (coeff n x) := by simp [dcoFun]

/-- ∂_τ on each coefficient, as a derivation. -/
def dco (d : Derivation K R R) : Derivation K R⟦X⟧ R⟦X⟧ where
  toFun := dcoFun d
  map_add' x y := by ext n; simp
  map_smul' c x := by ext n; simp
  map_one_eq_zero' := by
    show dcoFun d 1 = 0
    ext n
    simp only [coeff_dcoFun, coeff_one, map_zero]
    split_ifs <;> simp
  leibniz' x y := by
    show dcoFun d (x * y) = x • dcoFun d y + y • dcoFun d x
    ext n
    simp only [coeff_dcoFun, coeff_mul, map_sum, Derivation.leibniz, smul_eq_mul, map_add]
    rw [Finset.sum_add_distrib]
    congr 1
    rw [← Finset.Nat.sum_antidiagonal_swap]
    exact Finset.sum_congr rfl fun p _ => by simp [mul_comm]

@[simp] theorem coeff_dco (d : Derivation K R R) (x : R⟦X⟧) (n : ℕ) : coeff n (dco d x) = d (coeff n x) :=
  coeff_dcoFun d x n

/-- ∂_X. -/
def dz : Derivation K R⟦X⟧ R⟦X⟧ := (PowerSeries.derivative (R := R)).restrictScalars K

theorem coeff_dz (x : R⟦X⟧) (n : ℕ) : coeff n (dz (K := K) x) = coeff (n + 1) x * (n + 1) := by
  simp [dz, coeff_derivative]

/-- ∂_s = e² ∂_X. -/
def ds (B : Base K R) : Derivation K R⟦X⟧ R⟦X⟧ := C (B.e * B.e) • dz

/-- ∂_τ − 2 X ∂_X, the operator of D = (1/c) ∂_t in z = s/t² and τ = ln(−t) up to the factor in front. -/
def Tz (B : Base K R) : Derivation K R⟦X⟧ R⟦X⟧ := dco B.d - ((2 : R⟦X⟧) * X) • dz

theorem coeff_ds (B : Base K R) (x : R⟦X⟧) (n : ℕ) :
    coeff n (ds B x) = B.e * B.e * (coeff (n + 1) x * (n + 1)) := by
  simp only [ds, Derivation.smul_apply, smul_eq_mul, coeff_C_mul, coeff_dz]

theorem coeff_Tz (B : Base K R) (x : R⟦X⟧) (n : ℕ) :
    coeff n (Tz B x) = B.d (coeff n x) - 2 * (coeff n x * n) := by
  simp only [Tz, Derivation.sub_apply, Derivation.smul_apply, smul_eq_mul, map_sub, coeff_dco]
  rcases n with _ | n
  · simp [mul_assoc]
  · rw [show (2 : R⟦X⟧) * X * dz x = X * dz x + X * dz x by ring, map_add, coeff_succ_X_mul, coeff_dz]
    push_cast
    ring

end

end DSS.ModeShift.Series
