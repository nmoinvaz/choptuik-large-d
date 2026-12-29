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

theorem ds_Tz (B : Base K R) (x : R⟦X⟧) : ds B (Tz B x) = Tz B (ds B x) := by
  ext n
  rw [coeff_ds, coeff_Tz, coeff_Tz, coeff_ds]
  simp only [Derivation.leibniz, smul_eq_mul, B.d_e, map_add, Derivation.map_natCast,
    Derivation.map_one_eq_zero, add_zero, Nat.cast_add, Nat.cast_one]
  ring

/-- e⁻² / (n + 1), the factor that solves the coefficient n + 1 of ∂_s in terms of the coefficient n. -/
def w (B : Base K R) (n : ℕ) : R :=
  ↑(B.e_unit.unit⁻¹ * B.e_unit.unit⁻¹) * algebraMap K R ((n + 1 : K)⁻¹)

theorem w_mul (B : Base K R) (n : ℕ) : w B n * (B.e * B.e * ((n : R) + 1)) = 1 := by
  have hu : ((B.e_unit.unit⁻¹ : Rˣ) : R) * B.e = 1 := by
    have := B.e_unit.unit.inv_mul
    rwa [B.e_unit.unit_spec] at this
  have h1 : ((B.e_unit.unit⁻¹ * B.e_unit.unit⁻¹ : Rˣ) : R) * (B.e * B.e) = 1 := by
    rw [Units.val_mul]
    generalize ((B.e_unit.unit⁻¹ : Rˣ) : R) = v at hu ⊢
    calc v * v * (B.e * B.e) = (v * B.e) * (v * B.e) := by ring
      _ = 1 := by rw [hu, mul_one]
  have h2 : algebraMap K R ((n + 1 : K)⁻¹) * ((n : R) + 1) = 1 := by
    have : ((n : R) + 1) = algebraMap K R ((n : K) + 1) := by simp
    rw [this, ← map_mul, inv_mul_cancel₀ (Nat.cast_add_one_ne_zero n), map_one]
  unfold w
  calc _ = (↑(B.e_unit.unit⁻¹ * B.e_unit.unit⁻¹) * (B.e * B.e)) * (algebraMap K R ((n + 1 : K)⁻¹) * ((n : R) + 1)) := by
        ring
    _ = 1 := by rw [h1, h2, mul_one]

theorem w_cancel (B : Base K R) (n : ℕ) (x : R) : w B n * (B.e * B.e * (x * ((n : R) + 1))) = x := by
  calc _ = x * (w B n * (B.e * B.e * ((n : R) + 1))) := by ring
    _ = x := by rw [w_mul, mul_one]

theorem coeff_succ_of_ds (B : Base K R) {x y : R⟦X⟧} (h : ds B x = y) (n : ℕ) :
    coeff (n + 1) x = w B n * coeff n y := by
  rw [← h, coeff_ds, w_cancel]

theorem ds_of_coeff (B : Base K R) {x y : R⟦X⟧} (h : ∀ n, coeff (n + 1) x = w B n * coeff n y) : ds B x = y := by
  ext n
  rw [coeff_ds, h, mul_comm (w B n), ← mul_assoc, ← mul_assoc]
  calc _ = coeff n y * (w B n * (B.e * B.e * ((n : R) + 1))) := by ring
    _ = _ := by rw [w_mul, mul_one]

theorem coeff_rhs (m₁ m₂ r x y : R⟦X⟧) (n : ℕ) :
    coeff n (m₁ * x + m₂ * y + r) =
      ∑ p ∈ Finset.antidiagonal n, (coeff p.1 m₁ * coeff p.2 x + coeff p.1 m₂ * coeff p.2 y) + coeff n r := by
  simp [coeff_mul, Finset.sum_add_distrib]

/-- The right side of the coefficient n + 1, from the values of a pair at the indices up to n. -/
def stepF (B : Base K R) (m₁₁ m₁₂ m₂₁ m₂₂ r₁ r₂ : R⟦X⟧) (n : ℕ) (Z : ℕ → R × R) : R × R :=
  (w B n * (∑ p ∈ Finset.antidiagonal n, (coeff p.1 m₁₁ * (Z p.2).1 + coeff p.1 m₁₂ * (Z p.2).2) + coeff n r₁),
   w B n * (∑ p ∈ Finset.antidiagonal n, (coeff p.1 m₂₁ * (Z p.2).1 + coeff p.1 m₂₂ * (Z p.2).2) + coeff n r₂))

/-- The prefixes of the solution's coefficients. -/
def Zs (B : Base K R) (m₁₁ m₁₂ m₂₁ m₂₂ r₁ r₂ : R⟦X⟧) (x₀ y₀ : R) : ℕ → ℕ → R × R
  | 0 => fun j => if j = 0 then (x₀, y₀) else 0
  | n + 1 => Function.update (Zs B m₁₁ m₁₂ m₂₁ m₂₂ r₁ r₂ x₀ y₀ n) (n + 1)
      (stepF B m₁₁ m₁₂ m₂₁ m₂₂ r₁ r₂ n (Zs B m₁₁ m₁₂ m₂₁ m₂₂ r₁ r₂ x₀ y₀ n))

theorem Zs_agree (B : Base K R) (m₁₁ m₁₂ m₂₁ m₂₂ r₁ r₂ : R⟦X⟧) (x₀ y₀ : R) :
    ∀ n j, j ≤ n → Zs B m₁₁ m₁₂ m₂₁ m₂₂ r₁ r₂ x₀ y₀ n j = Zs B m₁₁ m₁₂ m₂₁ m₂₂ r₁ r₂ x₀ y₀ j j := by
  intro n
  induction n with
  | zero => intro j hj; obtain rfl : j = 0 := by omega
            rfl
  | succ n ih =>
    intro j hj
    rcases Nat.lt_or_ge j (n + 1) with h | h
    · rw [Zs, Function.update_of_ne (by omega)]
      exact ih j (by omega)
    · obtain rfl : j = n + 1 := by omega
      rfl

theorem stepF_congr (B : Base K R) (m₁₁ m₁₂ m₂₁ m₂₂ r₁ r₂ : R⟦X⟧) (n : ℕ) {Z Z' : ℕ → R × R}
    (h : ∀ j ≤ n, Z j = Z' j) :
    stepF B m₁₁ m₁₂ m₂₁ m₂₂ r₁ r₂ n Z = stepF B m₁₁ m₁₂ m₂₁ m₂₂ r₁ r₂ n Z' := by
  have hp : ∀ p ∈ Finset.antidiagonal n, Z p.2 = Z' p.2 := fun p hp =>
    h _ (by have := Finset.mem_antidiagonal.1 hp; omega)
  have s1 : ∑ p ∈ Finset.antidiagonal n, (coeff p.1 m₁₁ * (Z p.2).1 + coeff p.1 m₁₂ * (Z p.2).2) =
      ∑ p ∈ Finset.antidiagonal n, (coeff p.1 m₁₁ * (Z' p.2).1 + coeff p.1 m₁₂ * (Z' p.2).2) :=
    Finset.sum_congr rfl fun p hq => by rw [hp p hq]
  have s2 : ∑ p ∈ Finset.antidiagonal n, (coeff p.1 m₂₁ * (Z p.2).1 + coeff p.1 m₂₂ * (Z p.2).2) =
      ∑ p ∈ Finset.antidiagonal n, (coeff p.1 m₂₁ * (Z' p.2).1 + coeff p.1 m₂₂ * (Z' p.2).2) :=
    Finset.sum_congr rfl fun p hq => by rw [hp p hq]
  simp only [stepF, s1, s2]

/-- The coefficients of the solution. -/
def Xs (B : Base K R) (m₁₁ m₁₂ m₂₁ m₂₂ r₁ r₂ : R⟦X⟧) (x₀ y₀ : R) (n : ℕ) : R × R :=
  Zs B m₁₁ m₁₂ m₂₁ m₂₂ r₁ r₂ x₀ y₀ n n

theorem Xs_succ (B : Base K R) (m₁₁ m₁₂ m₂₁ m₂₂ r₁ r₂ : R⟦X⟧) (x₀ y₀ : R) (n : ℕ) :
    Xs B m₁₁ m₁₂ m₂₁ m₂₂ r₁ r₂ x₀ y₀ (n + 1) =
      stepF B m₁₁ m₁₂ m₂₁ m₂₂ r₁ r₂ n (Xs B m₁₁ m₁₂ m₂₁ m₂₂ r₁ r₂ x₀ y₀) := by
  have h : Zs B m₁₁ m₁₂ m₂₁ m₂₂ r₁ r₂ x₀ y₀ (n + 1) (n + 1) =
      stepF B m₁₁ m₁₂ m₂₁ m₂₂ r₁ r₂ n (Zs B m₁₁ m₁₂ m₂₁ m₂₂ r₁ r₂ x₀ y₀ n) := by
    rw [Zs, Function.update_self]
  unfold Xs
  rw [h]
  exact stepF_congr B _ _ _ _ _ _ n fun j hj => Zs_agree B _ _ _ _ _ _ x₀ y₀ n j hj

/-- A linear system in s has exactly one series solution for each value at z = 0: the hypothesis of analysis
`Frame.volterra` of the series frame. -/
theorem volterra (B : Base K R) (m₁₁ m₁₂ m₂₁ m₂₂ r₁ r₂ : R⟦X⟧) (x₀ y₀ : R) :
    ∃! xy : R⟦X⟧ × R⟦X⟧, ds B xy.1 = m₁₁ * xy.1 + m₁₂ * xy.2 + r₁ ∧ ds B xy.2 = m₂₁ * xy.1 + m₂₂ * xy.2 + r₂ ∧
      constantCoeff xy.1 = x₀ ∧ constantCoeff xy.2 = y₀ := by
  set X := Xs B m₁₁ m₁₂ m₂₁ m₂₂ r₁ r₂ x₀ y₀ with hX
  refine ⟨(PowerSeries.mk fun n => (X n).1, PowerSeries.mk fun n => (X n).2), ⟨?_, ?_, ?_, ?_⟩, ?_⟩
  · apply ds_of_coeff
    intro n
    rw [coeff_rhs, coeff_mk, hX, Xs_succ]
    simp [stepF, coeff_mk]
  · apply ds_of_coeff
    intro n
    rw [coeff_rhs, coeff_mk, hX, Xs_succ]
    simp [stepF, coeff_mk]
  · rw [← coeff_zero_eq_constantCoeff_apply, coeff_mk]; simp [hX, Xs, Zs]
  · rw [← coeff_zero_eq_constantCoeff_apply, coeff_mk]; simp [hX, Xs, Zs]
  · rintro ⟨x, y⟩ ⟨h1, h2, h3, h4⟩
    dsimp only at h1 h2 h3 h4
    rw [← coeff_zero_eq_constantCoeff_apply] at h3 h4
    have main : ∀ n, coeff n x = (X n).1 ∧ coeff n y = (X n).2 := by
      intro n
      induction n using Nat.strong_induction_on with
      | _ n ih =>
        rcases n with _ | n
        · simp [hX, Xs, Zs, h3, h4]
        · have e1 := coeff_succ_of_ds B h1 n
          have e2 := coeff_succ_of_ds B h2 n
          rw [coeff_rhs] at e1 e2
          have hs : ∀ p ∈ Finset.antidiagonal n, coeff p.2 x = (X p.2).1 ∧ coeff p.2 y = (X p.2).2 := fun p hp =>
            ih p.2 (by have := Finset.mem_antidiagonal.1 hp; omega)
          have s1 : ∑ p ∈ Finset.antidiagonal n, (coeff p.1 m₁₁ * coeff p.2 x + coeff p.1 m₁₂ * coeff p.2 y) =
              ∑ p ∈ Finset.antidiagonal n, (coeff p.1 m₁₁ * (X p.2).1 + coeff p.1 m₁₂ * (X p.2).2) :=
            Finset.sum_congr rfl fun p hp => by rw [(hs p hp).1, (hs p hp).2]
          have s2 : ∑ p ∈ Finset.antidiagonal n, (coeff p.1 m₂₁ * coeff p.2 x + coeff p.1 m₂₂ * coeff p.2 y) =
              ∑ p ∈ Finset.antidiagonal n, (coeff p.1 m₂₁ * (X p.2).1 + coeff p.1 m₂₂ * (X p.2).2) :=
            Finset.sum_congr rfl fun p hp => by rw [(hs p hp).1, (hs p hp).2]
          rw [hX, Xs_succ]
          simp only [stepF]
          rw [e1, e2, s1, s2]
          exact ⟨rfl, rfl⟩
    exact Prod.ext (PowerSeries.ext fun n => by simp [(main n).1])
      (PowerSeries.ext fun n => by simp [(main n).2])

/-- The change of scale on series: T on each coefficient. -/
def Sr (B : Base K R) : R⟦X⟧ →ₐ[K] R⟦X⟧ := mapAlgHom B.T

@[simp] theorem coeff_Sr (B : Base K R) (x : R⟦X⟧) (n : ℕ) : coeff n (Sr B x) = B.T (coeff n x) := by
  simp [Sr, mapAlgHom_apply, coeff_map]

/-- The value at z = 0. -/
def evA : R⟦X⟧ →ₐ[K] R :=
  { (constantCoeff : R⟦X⟧ →+* R) with
    commutes' := fun r => by simp [PowerSeries.algebraMap_apply] }

@[simp] theorem evA_apply (x : R⟦X⟧) : evA (K := K) x = coeff 0 x := by
  simp [evA, coeff_zero_eq_constantCoeff_apply]

theorem Tz_Sr (B : Base K R) (x : R⟦X⟧) : Tz B (Sr B x) = Sr B (Tz B x) := by
  ext n
  simp [coeff_Tz, B.d_T, map_ofNat]

theorem ds_Sr (B : Base K R) (x : R⟦X⟧) : ds B (Sr B x) = (B.ℓ * B.ℓ) • Sr B (ds B x) := by
  ext n
  rw [coeff_ds, coeff_Sr, coeff_smul, coeff_Sr, coeff_ds]
  have h : (B.ℓ • B.T B.e) * (B.ℓ • B.T B.e) = B.e * B.e := by rw [B.T_e]
  simp only [map_mul, map_add, _root_.map_natCast, map_one, Algebra.smul_def] at h ⊢
  linear_combination (-(B.T (coeff (n + 1) x) * ((n : R) + 1))) * h

/-- A background on the base: the coefficient `a` of D = a (∂_τ − 2 X ∂_X) (the note's −e^{−τ}/c, a unit), the
rapidity `φ` and the constant `σ`, with the two equations of the note and the invariance under the change of scale
by half an echo. `S_a`: ℓ S a = a (so D carries the factor ℓ), `S_φ`: S φ = ε φ. -/
structure Back (B : Base K R) where
  a : R⟦X⟧
  φ : R⟦X⟧
  σ : K
  ε : K
  a_unit : IsUnit a
  ε_sq : ε * ε = 1
  /-- φ_s = D² φ -/
  heat : ds B φ = a * Tz B (a * Tz B φ)
  /-- a_s = −σ κ² a, the commutator [∂_s, D] = −σ κ² D (c_s = σ κ² c) -/
  ds_a : ds B a = -(algebraMap K R⟦X⟧ σ * (a * Tz B φ) ^ 2) * a
  S_a : B.ℓ • Sr B a = a
  S_φ : Sr B φ = ε • φ

namespace Back

variable {B : Base K R} (b : Back B)

/-- D = a (∂_τ − 2 X ∂_X). -/
def Dd : Derivation K R⟦X⟧ R⟦X⟧ := b.a • Tz B

theorem Dd_apply (x : R⟦X⟧) : b.Dd x = b.a * Tz B x := rfl

/-- The curve of the background. -/
def curve : Curve K R⟦X⟧ where
  ds := ds B
  D := b.Dd
  φ := b.φ
  σ := algebraMap K R⟦X⟧ b.σ
  ds_σ := Derivation.map_algebraMap _ _
  D_σ := Derivation.map_algebraMap _ _
  comm x := by
    simp only [Dd_apply, Derivation.leibniz, smul_eq_mul, ds_Tz, b.ds_a]
    ring
  heat := b.heat

theorem const_fixed (x : R⟦X⟧) (h1 : ds B x = 0) (h2 : b.Dd x = 0) : Sr B x = x := by
  have hs : ∀ n, coeff (n + 1) x = 0 := fun n => by rw [coeff_succ_of_ds B h1, map_zero, mul_zero]
  have hT : Tz B x = 0 := by
    rw [Dd_apply] at h2
    exact (b.a_unit.mul_right_eq_zero).1 h2
  have h0 : B.d (coeff 0 x) = 0 := by
    have := congrArg (coeff 0) hT
    simpa [coeff_Tz] using this
  ext n
  rcases n with _ | n
  · rw [coeff_Sr, B.const _ h0]
  · rw [coeff_Sr, hs, map_zero]

theorem S_D (x : R⟦X⟧) : b.Dd (Sr B x) = B.ℓ • Sr B (b.Dd x) := by
  rw [Dd_apply, Dd_apply, Tz_Sr, map_mul, ← smul_mul_assoc, b.S_a]

theorem S_φ' : Sr B b.φ = b.ε • b.φ := b.S_φ

/-- The frame of the series background. -/
def frame : Frame K R⟦X⟧ R where
  C := b.curve
  ev := evA (K := K)
  D0 := evA (K := K) b.a • B.d
  ev_D x := by
    show evA (K := K) (b.a * Tz B x) = evA (K := K) b.a * B.d (evA (K := K) x)
    rw [map_mul]
    simp [coeff_Tz]
  ev_surj r := ⟨PowerSeries.C r, by simp [evA]⟩
  S := Sr B
  SB := B.T
  ev_S x := by simp
  ℓ := B.ℓ
  ε := b.ε
  ℓ_ne := B.ℓ_ne
  ε_sq := b.ε_sq
  S_D := b.S_D
  S_ds := ds_Sr B
  S_φ := b.S_φ
  S_σ := (Sr B).commutes b.σ
  volterra := fun m₁₁ m₁₂ m₂₁ m₂₂ r₁ r₂ x₀ y₀ => by
    exact volterra B m₁₁ m₁₂ m₂₁ m₂₂ r₁ r₂ x₀ y₀
  const_fixed := b.const_fixed

theorem D0_apply (x : R) : b.frame.D0 x = evA (K := K) b.a * B.d x := rfl

theorem D0_ker (x : R) (h : b.frame.D0 x = 0) : B.d x = 0 := by
  rw [D0_apply] at h
  exact ((b.a_unit.map (evA (K := K))).mul_right_eq_zero).1 h

/-- ∂_τ v = 0 and μ T v − ν v = w has exactly one solution, for μ ≠ ν and ∂_τ w = 0. -/
theorem D0_solve (μ ν : K) (hμ : μ ≠ ν) (w : R) (hw : b.frame.D0 w = 0) :
    ∃! v, b.frame.D0 v = 0 ∧ μ • B.T v - ν • v = w := by
  have hd := b.D0_ker w hw
  have hc : (μ - ν) ≠ 0 := sub_ne_zero.2 hμ
  have key : ∀ v, B.d v = 0 → μ • B.T v - ν • v = (μ - ν) • v := fun v hv => by
    rw [B.const v hv, sub_smul]
  refine ⟨(μ - ν)⁻¹ • w, ⟨?_, ?_⟩, ?_⟩
  · rw [D0_apply, Derivation.map_smul, hd, smul_zero, mul_zero]
  · rw [key _ (by rw [Derivation.map_smul, hd, smul_zero]), smul_smul, mul_inv_cancel₀ hc, one_smul]
  · rintro v ⟨hv1, hv2⟩
    rw [key v (b.D0_ker v hv1)] at hv2
    rw [← hv2, smul_smul, inv_mul_cancel₀ hc, one_smul]

/-- The conditions at z = 0 that need ordinary differential equations in τ: the pair (f, a) ↦ (D f + κ a,
D a + σ κ f) is onto on functions of τ, its kernel is moved by the shift as the exclusion of the note allows
(λ ≢ 1, 1 + iω), and D = a₀ ∂_τ is onto. Nothing here is proved for the base `B`: they hold for smooth
functions of τ and need the global solution of a linear system in τ. -/
structure ODE0 (ν : K) : Prop where
  L0_onto : Function.Surjective b.frame.L0
  L0_ker : ∀ w, b.frame.L0 w = 0 → ∃! v, b.frame.L0 v = 0 ∧ b.frame.SXB v - ν • v = w
  D0_onto : Function.Surjective b.frame.D0

/-- The conditions of `Z0` that need no analysis follow from the exclusions λ ≢ 2 + iω (ν ≠ 1) and λ ≢ 1
(ν ≠ ε ℓ): the constants of ∂_τ are fixed by the shift. -/
theorem z0_of {ν : K} (O : b.ODE0 ν) (h1 : ν ≠ 1) (h2 : ν ≠ b.ε * B.ℓ) : Z0 b.frame ν where
  L0_onto := O.L0_onto
  L0_ker := O.L0_ker
  D0_onto := O.D0_onto
  D0_ker_u w hw := by
    have := b.D0_solve 1 ν h1.symm w hw
    simp only [one_smul] at this
    exact this
  D0_ker_a w hw := b.D0_solve (b.ε * B.ℓ) ν h2.symm w hw

/-- **Onto** (item 5), for the series background: every pair (p, g) in the generalized ν-eigenspace of the shift that
solves the linearized equations, with g = 0 at z = 0, is (D f + κ a, D a + σ κ f) for a test field u (u_s = D² u,
f = D u) of the same generalized eigenvalue and an a with the gauge D a + σ κ f = 0 at z = 0. Series in z only; the
`ODE0` conditions at z = 0 are assumed. -/
theorem series_onto {ν : K} (O : b.ODE0 ν) (h1 : ν ≠ 1) (h2 : ν ≠ b.ε * B.ℓ) (k : ℕ) (p g : R⟦X⟧)
    (hy : ((b.frame.SY - ν • 1) ^ k) (p, g) = 0) (hL : b.frame.C.Lin p g) (hg : b.frame.ev g = 0) :
    ∃ u a : R⟦X⟧, ((b.frame.S.toLinearMap - ν • 1) ^ k) u = 0 ∧ b.frame.C.ds u = b.frame.C.D (b.frame.C.D u) ∧
      b.frame.C.AEq u a ∧ (((b.frame.ε * b.frame.ℓ) • b.frame.S.toLinearMap - ν • 1) ^ k) a = 0 ∧
      b.frame.ev (b.frame.C.D a + b.frame.C.σ * b.frame.C.κ * b.frame.C.D u) = 0 ∧
      b.frame.C.D (b.frame.C.D u) + b.frame.C.κ * a = p ∧
      b.frame.C.D a + b.frame.C.σ * b.frame.C.κ * b.frame.C.D u = g :=
  b.frame.onto (b.z0_of O h1 h2) k p g hy hL hg

/-- **One to one** (item 4), for the series background. -/
theorem series_inj {ν : K} (O : b.ODE0 ν) (h1 : ν ≠ 1) (h2 : ν ≠ b.ε * B.ℓ) (k : ℕ) {u a : R⟦X⟧}
    (hu : ((b.frame.S.toLinearMap - ν • 1) ^ k) u = 0) (hds : b.frame.C.ds u = b.frame.C.D (b.frame.C.D u))
    (hA : b.frame.C.AEq u a) (ha : (((b.frame.ε * b.frame.ℓ) • b.frame.S.toLinearMap - ν • 1) ^ k) a = 0)
    (h0 : b.frame.Lop (b.frame.C.D u, a) = 0) : u = 0 ∧ a = 0 :=
  b.frame.inj (b.z0_of O h1 h2) h1 k hu hds hA ha h0

/-- **Multiplicity** (item 6), for the series background: the generalized eigenspace of the test fields at ν and
the one of the spherical modes have the same dimension, chain by chain. -/
theorem series_multiplicity {ν : K} (O : b.ODE0 ν) (h1 : ν ≠ 1) (h2 : ν ≠ b.ε * B.ℓ) (k : ℕ) :
    Nonempty (b.frame.Uk ν k ≃ₗ[K] b.frame.Wk ν k) :=
  b.frame.multiplicity (b.z0_of O h1 h2) h1 k

end Back

end

end DSS.ModeShift.Series
