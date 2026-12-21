import Mathlib.RingTheory.PowerSeries.Order
import Mathlib.RingTheory.Derivation.Basic
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum

/-!
# Proposition S's recursion at every order (notes/SUPERCRITICAL.md §2.1; proof/FORMAL.md row 26(a); #1317)

The four equations (A), (B), E1, E2 of `solver/supercrit/expand.py`'s docstring, in z = β²x² − 1 with ε = 1/n, are
written in `R⟦ε⟧` over a differential ring `R`: a commutative ℚ-algebra with two derivations `d` (∂_z) and `D` (∂_τ at
fixed z), elements z, z + 1, β, f with chosen inverses (`zi`, `z1i`, `bi`, `fi`), `d z = 1`, `d β = d f = 0`, and an
antiderivative `I` with `d (I g) = g`. `Setup` bundles this. The series Y, C, U, S ∈ `R⟦X⟧` (X = ε) have the leading
orders Y₀ = β, C₀ = f, U₀ = (z + 1)/z, S₀ = 0. Where n appears the equations are multiplied by ε, so (A) and E2 read
`resA = 0`, `resE2 = 0` (left side minus right side), and (B), E1 are `resB = 0`, `resE1 = 0`.

* `solve_unique`: for any A_k, B_k with `d (A k) = 0 = d (B k)` there is exactly one solution `IsSol` with
  z Y_k − A_k and C_k − B_k in the image of `I`, for every k ≥ 1. It is `exists_sol` (the built series `sol`, order by
  order from `lev`, `vals`) and `sol_unique` (every solution is it). The orders are triangular: E2 gives U_k, then
  (B) gives `d (z Y_k)`, E1 gives `d C_k`, and (A) gives S_(k+1) (`solveLin`, `stage_iff`).
* `sig1`: the built S₁ is −(β + D β)/(f z²).

The proof works with Σ, S = εΣ, so that every unknown has a new coefficient at order k; `Pt` is the first-order
perturbation calculus that reads off the order-k part of each residual. What the theorem proves is the formal
statement over `R`; the smooth instance (R the smooth functions of (z, τ)) is `SuperCritSmooth.lean`.
-/

open PowerSeries
open scoped PowerSeries

namespace DSS.SuperCrit

noncomputable section

/-- The differential ring of the recursion. `zi`, `z1i`, `bi`, `fi` are the inverses of z, z + 1, β, f; `d` is ∂_z,
`D` is ∂_τ at fixed z, and `I` is an antiderivative: `d (I g) = g`. -/
structure Setup (R : Type*) [CommRing R] [Algebra ℚ R] where
  d : Derivation ℚ R R
  D : Derivation ℚ R R
  I : R →+ R
  z : R
  b : R
  f : R
  zi : R
  z1i : R
  bi : R
  fi : R
  hz : z * zi = 1
  h1 : (z + 1) * z1i = 1
  hb : b * bi = 1
  hf : f * fi = 1
  dz : d z = 1
  db : d b = 0
  df : d f = 0
  hI : ∀ g, d (I g) = g

variable {R : Type*} [CommRing R] [Algebra ℚ R]

/-! ### The series derivations -/

/-- A derivation of `R` applied to every coefficient of a series. -/
def dS (d : Derivation ℚ R R) (F : R⟦X⟧) : R⟦X⟧ := PowerSeries.mk fun n => d (coeff n F)

@[simp] theorem coeff_dS (d : Derivation ℚ R R) (F : R⟦X⟧) (n : ℕ) : coeff n (dS d F) = d (coeff n F) := by
  simp [dS]

theorem dS_add (d : Derivation ℚ R R) (F G : R⟦X⟧) : dS d (F + G) = dS d F + dS d G := by
  ext n; simp

theorem dS_sub (d : Derivation ℚ R R) (F G : R⟦X⟧) : dS d (F - G) = dS d F - dS d G := by
  ext n; simp

theorem dS_X_pow_mul (d : Derivation ℚ R R) (k : ℕ) (F : R⟦X⟧) : dS d (X ^ k * F) = X ^ k * dS d F := by
  ext n
  rw [coeff_dS, coeff_X_pow_mul', coeff_X_pow_mul']
  split_ifs <;> simp

theorem dS_X_mul (d : Derivation ℚ R R) (F : R⟦X⟧) : dS d (X * F) = X * dS d F := by
  simpa using dS_X_pow_mul d 1 F

theorem dS_C (d : Derivation ℚ R R) (r : R) : dS d (C r) = C (d r) := by
  ext n; simp [coeff_C]; split_ifs <;> simp

theorem constantCoeff_dS (d : Derivation ℚ R R) (F : R⟦X⟧) : constantCoeff (dS d F) = d (constantCoeff F) := by
  rw [← coeff_zero_eq_constantCoeff_apply, coeff_dS, coeff_zero_eq_constantCoeff_apply]

/-! ### First-order perturbations

`Pt k P P' a`: P' = P + X^k p for a series p with constant coefficient a. For k ≥ 1 the coefficient of order k of an
expression in P' is that of the expression in P plus the first-order amount. -/

/-- P' differs from P by X^k times a series with constant coefficient a. -/
def Pt (k : ℕ) (P P' : R⟦X⟧) (a : R) : Prop := ∃ p : R⟦X⟧, P' = P + X ^ k * p ∧ constantCoeff p = a

namespace Pt

variable {R : Type*} [CommRing R] {k : ℕ} {P P' Q Q' : R⟦X⟧} {a b : R}

theorem refl (k : ℕ) (P : R⟦X⟧) : Pt k P P 0 := ⟨0, by simp, by simp⟩

theorem cast (h : Pt k P P' a) (e : a = b) : Pt k P P' b := e ▸ h

theorem add (h : Pt k P P' a) (h' : Pt k Q Q' b) : Pt k (P + Q) (P' + Q') (a + b) := by
  obtain ⟨p, hp, ha⟩ := h
  obtain ⟨q, hq, hb⟩ := h'
  exact ⟨p + q, by rw [hp, hq]; ring, by rw [map_add, ha, hb]⟩

theorem neg (h : Pt k P P' a) : Pt k (-P) (-P') (-a) := by
  obtain ⟨p, hp, ha⟩ := h
  exact ⟨-p, by rw [hp]; ring, by rw [map_neg, ha]⟩

theorem sub (h : Pt k P P' a) (h' : Pt k Q Q' b) : Pt k (P - Q) (P' - Q') (a - b) := by
  obtain ⟨p, hp, ha⟩ := h
  obtain ⟨q, hq, hb⟩ := h'
  exact ⟨p - q, by rw [hp, hq]; ring, by rw [map_sub, ha, hb]⟩

theorem mul (hk : 1 ≤ k) (h : Pt k P P' a) (h' : Pt k Q Q' b) :
    Pt k (P * Q) (P' * Q') (a * constantCoeff Q + constantCoeff P * b) := by
  obtain ⟨p, hp, ha⟩ := h
  obtain ⟨q, hq, hb⟩ := h'
  refine ⟨p * Q + P * q + X ^ k * p * q, by rw [hp, hq]; ring, ?_⟩
  have : constantCoeff ((X : R⟦X⟧) ^ k) = 0 := by
    rw [map_pow, constantCoeff_X]; exact zero_pow (by omega)
  simp [map_add, map_mul, ha, hb, this]

theorem dS [Algebra ℚ R] (d : Derivation ℚ R R) (h : Pt k P P' a) : Pt k (DSS.SuperCrit.dS d P) (DSS.SuperCrit.dS d P') (d a) := by
  obtain ⟨p, hp, ha⟩ := h
  refine ⟨DSS.SuperCrit.dS d p, by rw [hp, dS_add, dS_X_pow_mul], by rw [constantCoeff_dS, ha]⟩

/-- Series that agree below order k differ by X^k times a series whose constant coefficient is the order-k
difference. -/
theorem of_agree (h : ∀ i < k, coeff i P' = coeff i P) : Pt k P P' (coeff k P' - coeff k P) := by
  have hd : (X : R⟦X⟧) ^ k ∣ P' - P := by
    rw [X_pow_dvd_iff]; intro m hm; rw [map_sub, h m hm, sub_self]
  obtain ⟨p, hp⟩ := hd
  refine ⟨p, by rw [← hp]; ring, ?_⟩
  have : coeff k (P' - P) = constantCoeff p := by
    rw [hp, coeff_X_pow_mul']
    simp [coeff_zero_eq_constantCoeff_apply]
  rw [← this, map_sub]

theorem coeff_eq (h : Pt k P P' a) : coeff k P' = coeff k P + a := by
  obtain ⟨p, hp, ha⟩ := h
  rw [hp, map_add, coeff_X_pow_mul']
  simp [coeff_zero_eq_constantCoeff_apply, ha]

end Pt

/-- Builds a `Pt` proof of a polynomial expression in series from `Pt` hypotheses on its atoms. -/
macro "pt_tac" : tactic =>
  `(tactic| repeat' (first
      | with_reducible assumption
      | with_reducible exact Pt.refl _ _
      | with_reducible apply Pt.add
      | with_reducible apply Pt.sub
      | with_reducible apply Pt.neg
      | with_reducible apply Pt.mul
      | with_reducible apply Pt.dS))

/-! ### The equations -/

section Residuals

variable (s : Setup R)

/-- U₀ = (z + 1)/z. -/
def U0 : R := (s.z + 1) * s.zi
/-- (β′/β)(z + 1)/z with β′ = D β. -/
def q1 : R := s.D s.b * s.bi * (s.z + 1) * s.zi
/-- 2(β′/β)(z + 1). -/
def q2 : R := 2 * s.D s.b * s.bi * (s.z + 1)
/-- (z + 1)/(β² z), the coefficient of Y² in P. -/
def p1 : R := (s.z + 1) * s.bi * s.bi * s.zi
/-- (z + 1)²/β⁴, the coefficient of S² in P. -/
def p2 : R := (s.z + 1) ^ 2 * s.bi ^ 4
/-- x² = (z + 1)/β². -/
def x2 : R := (s.z + 1) * s.bi * s.bi

/-- The Y-part of (A): −Y/z + 2(z+1)Y′ − (β′/β)(z+1)Y/z + DY + 2(β′/β)(z+1)Y′. -/
def LA (Y : R⟦X⟧) : R⟦X⟧ :=
  C (-s.zi) * Y + C (2 * (s.z + 1)) * dS s.d Y - C (q1 s) * Y + dS s.D Y + C (q2 s) * dS s.d Y

/-- 2S + 2(z+1)S′. -/
def Mop (S : R⟦X⟧) : R⟦X⟧ := C 2 * S + C (2 * (s.z + 1)) * dS s.d S

/-- (A) times ε, left side minus right side: ε[LA Y − z C (2S + 2(z+1)S′)] − z C (1 − ε + εU) S, since
ε(n − 1 + U) = 1 − ε + εU. -/
def resA (Y Cc U S : R⟦X⟧) : R⟦X⟧ :=
  X * (LA s Y - C s.z * Cc * Mop s S) - C s.z * Cc * (1 - X + X * U) * S

/-- (B), left side minus right side:
x²[2S + 2(z+1)S′ + DS + 2(β′/β)(z+1)S′] − C(−Y/z + 2(z+1)Y′) − C(U − 1)Y. -/
def resB (Y Cc U S : R⟦X⟧) : R⟦X⟧ :=
  C (x2 s) * (Mop s S + dS s.D S + C (q2 s) * dS s.d S) - Cc * (C (-s.zi) * Y + C (2 * (s.z + 1)) * dS s.d Y) -
    Cc * (U - 1) * Y

/-- E1, left side minus right side: ((z+1)/z) C + 2(z+1)C′ − C U. -/
def resE1 (Cc U : R⟦X⟧) : R⟦X⟧ := C (U0 s) * Cc + C (2 * (s.z + 1)) * dS s.d Cc - Cc * U

/-- E2 times ε, left side minus right side: ε 2(z+1)U′ − (1 − ε + εU)(P − U), P = (z+1)/(β² z) Y² + (z+1)²/β⁴ S². -/
def resE2 (Y U S : R⟦X⟧) : R⟦X⟧ :=
  X * (C (2 * (s.z + 1)) * dS s.d U) - (1 - X + X * U) * (C (p1 s) * Y * Y + C (p2 s) * S * S - U)

/-- (A) with S = ε Σ and the factor ε cancelled. -/
def resA' (Y Cc U Sg : R⟦X⟧) : R⟦X⟧ :=
  LA s Y - X * (C s.z * Cc * Mop s Sg) - C s.z * Cc * (1 - X + X * U) * Sg

theorem resA_X (Y Cc U Sg : R⟦X⟧) : resA s Y Cc U (X * Sg) = X * resA' s Y Cc U Sg := by
  unfold resA resA' Mop
  rw [dS_X_mul]; ring

/-- A formal solution of the four equations with the leading orders Y₀ = β, C₀ = f, U₀ = (z+1)/z, S₀ = 0, and with
z Y_k − A_k and C_k − B_k in the image of the antiderivative (k ≥ 1). -/
structure IsSol (A B : ℕ → R) (Y Cc U S : R⟦X⟧) : Prop where
  hY0 : constantCoeff Y = s.b
  hC0 : constantCoeff Cc = s.f
  hU0 : constantCoeff U = U0 s
  hS0 : constantCoeff S = 0
  eA : resA s Y Cc U S = 0
  eB : resB s Y Cc U S = 0
  e1 : resE1 s Cc U = 0
  e2 : resE2 s Y U S = 0
  nY : ∀ k, 1 ≤ k → s.z * coeff k Y - A k ∈ Set.range s.I
  nC : ∀ k, 1 ≤ k → coeff k Cc - B k ∈ Set.range s.I

end Residuals

/-- Four series: Y, C, U and Σ = S/ε. -/
structure Quad (R : Type*) [CommRing R] where
  Y : R⟦X⟧
  Cc : R⟦X⟧
  U : R⟦X⟧
  Sg : R⟦X⟧

section Lin

variable (s : Setup R)

/-- The Y-part of (A) on a constant: −y/z + 2(z+1)y′ − (β′/β)(z+1)y/z + Dy + 2(β′/β)(z+1)y′. -/
def LAv (y : R) : R := -s.zi * y + 2 * (s.z + 1) * s.d y - q1 s * y + s.D y + q2 s * s.d y

/-- The constant parts of a quadruple of series. -/
structure Quad.Const (T : Quad R) : Prop where
  hY : constantCoeff T.Y = s.b
  hC : constantCoeff T.Cc = s.f
  hU : constantCoeff T.U = U0 s

theorem U0_sub_one : U0 s - 1 = s.zi := by
  unfold U0; linear_combination s.hz

variable {s} {k : ℕ} {T Q : Quad R} {y c u σ : R}

/-- The order-k coefficient of each residual, when Y, C, U, Σ change at order k by y, c, u, σ (k ≥ 1). -/
theorem lin_E2 (hk : 1 ≤ k) (hT : Quad.Const s T) (hY : Pt k T.Y Q.Y y) (hU : Pt k T.U Q.U u)
    (hS : Pt k T.Sg Q.Sg σ) :
    coeff k (resE2 s Q.Y Q.U (X * Q.Sg)) = coeff k (resE2 s T.Y T.U (X * T.Sg)) + (u - 2 * p1 s * s.b * y) := by
  refine Pt.coeff_eq ?_
  apply Pt.cast
  · unfold resE2; pt_tac
  · simp [hT.hY, hT.hU]; ring

theorem lin_B (hk : 1 ≤ k) (hT : Quad.Const s T) (hY : Pt k T.Y Q.Y y) (hC : Pt k T.Cc Q.Cc c)
    (hU : Pt k T.U Q.U u) (hS : Pt k T.Sg Q.Sg σ) :
    coeff k (resB s Q.Y Q.Cc Q.U (X * Q.Sg)) = coeff k (resB s T.Y T.Cc T.U (X * T.Sg)) +
      (-(s.f * (-s.zi * y + 2 * (s.z + 1) * s.d y)) - s.f * s.b * u - s.f * s.zi * y) := by
  refine Pt.coeff_eq ?_
  apply Pt.cast
  · unfold resB Mop; pt_tac
  · have h := U0_sub_one s
    simp [constantCoeff_dS, hT.hY, hT.hC, hT.hU, s.db]
    linear_combination (-c * s.b - s.f * y) * h

theorem lin_E1 (hk : 1 ≤ k) (hT : Quad.Const s T) (hC : Pt k T.Cc Q.Cc c) (hU : Pt k T.U Q.U u) :
    coeff k (resE1 s Q.Cc Q.U) = coeff k (resE1 s T.Cc T.U) + (2 * (s.z + 1) * s.d c - s.f * u) := by
  refine Pt.coeff_eq ?_
  apply Pt.cast
  · unfold resE1; pt_tac
  · simp [constantCoeff_dS, hT.hC, hT.hU]; ring

theorem lin_A (hk : 1 ≤ k) (hT : Quad.Const s T) (hY : Pt k T.Y Q.Y y) (hC : Pt k T.Cc Q.Cc c)
    (hU : Pt k T.U Q.U u) (hS : Pt k T.Sg Q.Sg σ) :
    coeff k (resA' s Q.Y Q.Cc Q.U Q.Sg) = coeff k (resA' s T.Y T.Cc T.U T.Sg) +
      (LAv s y - s.z * c * constantCoeff T.Sg - s.z * s.f * σ) := by
  refine Pt.coeff_eq ?_
  apply Pt.cast
  · unfold resA' LA Mop; pt_tac
  · simp [hT.hC, LAv]; ring

end Lin

/-! ### The scalar system at one order -/

section Solve

variable (s : Setup R)

/-- 1/2 in `R`. -/
def half : R := algebraMap ℚ R (1 / 2)

theorem two_mul_half : (2 : R) * half = 1 := by
  rw [half, ← map_ofNat (algebraMap ℚ R) 2, ← map_mul]; norm_num

/-- The right side of d(z Y_k) = g: z f⁻¹ (z+1)⁻¹ (1/2) (r_B + f β r_2). -/
def gv (r2 rb : R) : R := s.z * s.fi * s.z1i * half * (rb + s.f * s.b * r2)
/-- Y_k = z⁻¹ (A_k + I g). -/
def yv (A r2 rb : R) : R := s.zi * (A + s.I (gv s r2 rb))
/-- U_k from E2. -/
def uv (r2 y : R) : R := 2 * p1 s * s.b * y - r2
/-- d C_k = (z+1)⁻¹ (1/2) (f U_k − r_1). -/
def hv (r1 u : R) : R := s.z1i * half * (s.f * u - r1)
/-- C_k = B_k + I h. -/
def cv (B r1 u : R) : R := B + s.I (hv s r1 u)
/-- Σ_k from (A). -/
def sv (ra Sg0 y c : R) : R := s.zi * s.fi * (ra + LAv s y - s.z * c * Sg0)

/-- The four coefficient equations at one order, in the unknowns y, c, u, σ. -/
def Sys (r2 rb r1 ra Sg0 y c u σ : R) : Prop :=
  r2 + (u - 2 * p1 s * s.b * y) = 0 ∧
  rb + (-(s.f * (-s.zi * y + 2 * (s.z + 1) * s.d y)) - s.f * s.b * u - s.f * s.zi * y) = 0 ∧
  r1 + (2 * (s.z + 1) * s.d c - s.f * u) = 0 ∧
  ra + (LAv s y - s.z * c * Sg0 - s.z * s.f * σ) = 0

theorem d_z_mul (y : R) : s.d (s.z * y) = y + s.z * s.d y := by
  rw [Derivation.leibniz, s.dz]; simp [smul_eq_mul]; ring

theorem p1_mul : p1 s * s.b * s.b = (s.z + 1) * s.zi := by
  unfold p1
  calc (s.z + 1) * s.bi * s.bi * s.zi * s.b * s.b = (s.z + 1) * s.zi * (s.b * s.bi) * (s.b * s.bi) := by ring
    _ = (s.z + 1) * s.zi := by rw [s.hb]; ring

theorem prod1 : (2 * half) * (s.z * s.zi) * (s.f * s.fi) * ((s.z + 1) * s.z1i) = (1 : R) := by
  rw [two_mul_half, s.hz, s.hf, s.h1]; ring

theorem prod2 : (2 * half) * ((s.z + 1) * s.z1i) = (1 : R) := by
  rw [two_mul_half, s.h1]; ring

theorem prod3 : (s.z * s.zi) * (s.f * s.fi) = (1 : R) := by
  rw [s.hz, s.hf]; ring

/-- The order-k system has exactly one solution with z y − A and c − B in the image of I. -/
theorem solveLin (A B r2 rb r1 ra Sg0 y c u σ : R) (hA : s.d A = 0) (hB : s.d B = 0) :
    (Sys s r2 rb r1 ra Sg0 y c u σ ∧ s.z * y - A ∈ Set.range s.I ∧ c - B ∈ Set.range s.I) ↔
      (y = yv s A r2 rb ∧ u = uv s r2 y ∧ c = cv s B r1 u ∧ σ = sv s ra Sg0 y c) := by
  have hpb := p1_mul s
  constructor
  · rintro ⟨⟨h1', h2', h3', h4'⟩, ⟨w, hw⟩, ⟨w', hw'⟩⟩
    have e1 : rb + s.f * s.b * r2 = 2 * s.f * (s.z + 1) * s.zi * (y + s.z * s.d y) := by
      linear_combination h2' + (s.f * s.b) * h1' + (2 * s.f * y) * hpb + (-2 * s.f * (s.z + 1) * s.d y) * s.hz
    have hdy : s.d (s.z * y) = gv s r2 rb := by
      rw [d_z_mul, gv, e1]
      linear_combination (-(y + s.z * s.d y)) * prod1 s
    have hdw : w = gv s r2 rb := by
      have h : s.d (s.z * y - A) = w := by rw [← hw]; exact s.hI w
      rw [map_sub, hA, sub_zero] at h
      rw [← h]; exact hdy
    have hzy : s.z * y = A + s.I (gv s r2 rb) := by
      rw [← hdw]; linear_combination -hw
    have hy : y = yv s A r2 rb := by
      unfold yv
      linear_combination (-y) * s.hz + s.zi * hzy
    have hu : u = uv s r2 y := by unfold uv; linear_combination h1'
    have hdc : s.d c = hv s r1 u := by
      unfold hv
      linear_combination (s.z1i * half) * h3' + (-s.d c) * prod2 s
    have hc : c = cv s B r1 u := by
      have h : s.d (c - B) = w' := by rw [← hw']; exact s.hI w'
      rw [map_sub, hB, sub_zero, hdc] at h
      unfold cv
      rw [h, hw']; ring
    refine ⟨hy, hu, hc, ?_⟩
    unfold sv
    linear_combination (-s.zi * s.fi) * h4' + (-σ) * prod3 s
  · rintro ⟨hy, hu, hc, hσ⟩
    have hzy : s.z * y = A + s.I (gv s r2 rb) := by
      rw [hy]; unfold yv
      linear_combination (A + s.I (gv s r2 rb)) * s.hz
    have hdy : y + s.z * s.d y = gv s r2 rb := by
      rw [← d_z_mul, hzy, map_add, hA, zero_add]; exact s.hI _
    have hdc : s.d c = hv s r1 u := by
      rw [hc]; unfold cv; rw [map_add, hB, zero_add]; exact s.hI _
    refine ⟨⟨?_, ?_, ?_, ?_⟩, ⟨gv s r2 rb, ?_⟩, ⟨hv s r1 u, ?_⟩⟩
    · rw [hu]; unfold uv; ring
    · rw [hu]; unfold uv
      unfold gv at hdy
      linear_combination (-(rb + s.f * s.b * r2)) * prod1 s + (-2 * s.f * (s.z + 1) * s.zi) * hdy +
        (2 * s.f * (s.z + 1) * s.d y) * s.hz + (-2 * s.f * y) * hpb
    · rw [hdc]; unfold hv
      linear_combination (s.f * u - r1) * prod2 s
    · rw [hσ]; unfold sv
      linear_combination (-(ra + LAv s y - s.z * c * Sg0)) * prod3 s
    · linear_combination (-1 : R) * hzy
    · rw [hc]; unfold cv; ring

end Solve

/-! ### The recursion -/

section Rec

variable (s : Setup R) (A B : ℕ → R)

/-- Σ₀ = S₁ = z⁻¹ f⁻¹ (the order-0 part of (A)'s Y-side) = −(β + D β)/(f z²). -/
def Sig0 : R := s.zi * s.fi * (-s.zi * s.b - q1 s * s.b + s.D s.b)

/-- The order-0 data. -/
def base0 : Quad R := ⟨C s.b, C s.f, C (U0 s), C (Sig0 s)⟩

/-- The order-k coefficients of the four residuals of E2, (B), E1, (A) at a quadruple with Y, C, U, Σ given up to
order k − 1. -/
def r2k (k : ℕ) (T : Quad R) : R := coeff k (resE2 s T.Y T.U (X * T.Sg))
def rbk (k : ℕ) (T : Quad R) : R := coeff k (resB s T.Y T.Cc T.U (X * T.Sg))
def r1k (k : ℕ) (T : Quad R) : R := coeff k (resE1 s T.Cc T.U)
def rak (k : ℕ) (T : Quad R) : R := coeff k (resA' s T.Y T.Cc T.U T.Sg)

/-- The four order-k coefficients, in the order of the triangular solve: Y_k, then U_k, C_k, Σ_k. -/
def yk (k : ℕ) (T : Quad R) : R := yv s (A k) (r2k s k T) (rbk s k T)
def uk (k : ℕ) (T : Quad R) : R := uv s (r2k s k T) (yk s A k T)
def ck (k : ℕ) (T : Quad R) : R := cv s (B k) (r1k s k T) (uk s A k T)
def gk (k : ℕ) (T : Quad R) : R := sv s (rak s k T) (constantCoeff T.Sg) (yk s A k T) (ck s A B k T)

/-- Adds the order-k terms. -/
def Quad.addAt (T : Quad R) (k : ℕ) (y c u g : R) : Quad R :=
  ⟨T.Y + X ^ k * C y, T.Cc + X ^ k * C c, T.U + X ^ k * C u, T.Sg + X ^ k * C g⟩

/-- The stage m: the four series up to order m (zero beyond it). -/
def lev : ℕ → Quad R
  | 0 => base0 s
  | m + 1 => (lev m).addAt (m + 1) (yk s A (m + 1) (lev m)) (ck s A B (m + 1) (lev m)) (uk s A (m + 1) (lev m))
      (gk s A B (m + 1) (lev m))

theorem lev_gt (m j : ℕ) (hj : m < j) :
    coeff j (lev s A B m).Y = 0 ∧ coeff j (lev s A B m).Cc = 0 ∧ coeff j (lev s A B m).U = 0 ∧
      coeff j (lev s A B m).Sg = 0 := by
  induction m with
  | zero =>
    have : j ≠ 0 := by omega
    simp [lev, base0, coeff_C, this]
  | succ m ih =>
    have h1 := ih (by omega)
    have hne : j ≠ m + 1 := by omega
    simp [lev, Quad.addAt, h1.1, h1.2.1, h1.2.2.1, h1.2.2.2, hne]

theorem lev_le (j m : ℕ) (hjm : j ≤ m) :
    coeff j (lev s A B m).Y = coeff j (lev s A B j).Y ∧ coeff j (lev s A B m).Cc = coeff j (lev s A B j).Cc ∧
      coeff j (lev s A B m).U = coeff j (lev s A B j).U ∧ coeff j (lev s A B m).Sg = coeff j (lev s A B j).Sg := by
  induction m, hjm using Nat.le_induction with
  | base => exact ⟨rfl, rfl, rfl, rfl⟩
  | succ m hm ih =>
    have hne : j ≠ m + 1 := by omega
    simp [lev, Quad.addAt, hne, ih.1, ih.2.1, ih.2.2.1, ih.2.2.2]

theorem lev_succ (m : ℕ) :
    coeff (m + 1) (lev s A B (m + 1)).Y = yk s A (m + 1) (lev s A B m) ∧
    coeff (m + 1) (lev s A B (m + 1)).Cc = ck s A B (m + 1) (lev s A B m) ∧
    coeff (m + 1) (lev s A B (m + 1)).U = uk s A (m + 1) (lev s A B m) ∧
    coeff (m + 1) (lev s A B (m + 1)).Sg = gk s A B (m + 1) (lev s A B m) := by
  have h := lev_gt s A B m (m + 1) (by omega)
  simp [lev, Quad.addAt, h.1, h.2.1, h.2.2.1, h.2.2.2]

theorem lev_const (m : ℕ) :
    Quad.Const s (lev s A B m) ∧ constantCoeff (lev s A B m).Sg = Sig0 s := by
  have h := lev_le s A B 0 m (Nat.zero_le m)
  simp only [coeff_zero_eq_constantCoeff_apply] at h
  refine ⟨⟨?_, ?_, ?_⟩, ?_⟩
  · rw [h.1]; simp [lev, base0]
  · rw [h.2.1]; simp [lev, base0]
  · rw [h.2.2.1]; simp [lev, base0]
  · rw [h.2.2.2]; simp [lev, base0]

/-- The built series: the coefficient of order k is the one in stage k. -/
def solQ : Quad R :=
  ⟨PowerSeries.mk fun k => coeff k (lev s A B k).Y, PowerSeries.mk fun k => coeff k (lev s A B k).Cc,
    PowerSeries.mk fun k => coeff k (lev s A B k).U, PowerSeries.mk fun k => coeff k (lev s A B k).Sg⟩

theorem solQ_le (m j : ℕ) (hj : j ≤ m) :
    coeff j (solQ s A B).Y = coeff j (lev s A B m).Y ∧ coeff j (solQ s A B).Cc = coeff j (lev s A B m).Cc ∧
      coeff j (solQ s A B).U = coeff j (lev s A B m).U ∧ coeff j (solQ s A B).Sg = coeff j (lev s A B m).Sg := by
  have h := lev_le s A B j m hj
  simp [solQ, h.1, h.2.1, h.2.2.1, h.2.2.2]

/-- At order m + 1 the equations for a quadruple that agrees with stage m below that order are the scalar system. -/
theorem stage (m : ℕ) (Q : Quad R)
    (hag : ∀ j ≤ m, coeff j Q.Y = coeff j (lev s A B m).Y ∧ coeff j Q.Cc = coeff j (lev s A B m).Cc ∧
      coeff j Q.U = coeff j (lev s A B m).U ∧ coeff j Q.Sg = coeff j (lev s A B m).Sg) :
    (coeff (m + 1) (resE2 s Q.Y Q.U (X * Q.Sg)) = 0 ∧ coeff (m + 1) (resB s Q.Y Q.Cc Q.U (X * Q.Sg)) = 0 ∧
      coeff (m + 1) (resE1 s Q.Cc Q.U) = 0 ∧ coeff (m + 1) (resA' s Q.Y Q.Cc Q.U Q.Sg) = 0) ↔
    Sys s (r2k s (m + 1) (lev s A B m)) (rbk s (m + 1) (lev s A B m)) (r1k s (m + 1) (lev s A B m))
      (rak s (m + 1) (lev s A B m)) (constantCoeff (lev s A B m).Sg) (coeff (m + 1) Q.Y) (coeff (m + 1) Q.Cc)
      (coeff (m + 1) Q.U) (coeff (m + 1) Q.Sg) := by
  have h0 := lev_gt s A B m (m + 1) (by omega)
  have hT := (lev_const s A B m).1
  have hP : ∀ F G : R⟦X⟧, (∀ j ≤ m, coeff j F = coeff j G) → coeff (m + 1) G = 0 →
      Pt (m + 1) G F (coeff (m + 1) F) := by
    intro F G h hg
    have := Pt.of_agree (k := m + 1) (P := G) (P' := F) (fun i hi => h i (by omega))
    rwa [hg, sub_zero] at this
  have hY := hP _ _ (fun j hj => (hag j hj).1) h0.1
  have hC := hP _ _ (fun j hj => (hag j hj).2.1) h0.2.1
  have hU := hP _ _ (fun j hj => (hag j hj).2.2.1) h0.2.2.1
  have hS := hP _ _ (fun j hj => (hag j hj).2.2.2) h0.2.2.2
  have hk : 1 ≤ m + 1 := by omega
  rw [lin_E2 hk hT hY hU hS, lin_B hk hT hY hC hU hS, lin_E1 hk hT hC hU, lin_A hk hT hY hC hU hS]
  rfl

end Rec

/-! ### Order 0 -/

section Order0

variable (s : Setup R)

/-- The order-0 coefficients of the four residuals, from the constant parts of Y, C, U, Σ. -/
theorem ord0 {Q : Quad R} (hQ : Quad.Const s Q) (hS : constantCoeff Q.Sg = Sig0 s) :
    coeff 0 (resE2 s Q.Y Q.U (X * Q.Sg)) = 0 ∧ coeff 0 (resB s Q.Y Q.Cc Q.U (X * Q.Sg)) = 0 ∧
      coeff 0 (resE1 s Q.Cc Q.U) = 0 ∧ coeff 0 (resA' s Q.Y Q.Cc Q.U Q.Sg) = 0 := by
  have hpb := p1_mul s
  have hU1 := U0_sub_one s
  simp only [coeff_zero_eq_constantCoeff_apply]
  refine ⟨?_, ?_, ?_, ?_⟩
  · simp [resE2, hQ.hY, hQ.hU]
    unfold U0 at *
    linear_combination -hpb
  · simp [resB, Mop, dS_X_mul, constantCoeff_dS, hQ.hY, hQ.hC, hQ.hU, s.db]
    linear_combination (-s.f * s.b) * hU1
  · simp [resE1, constantCoeff_dS, hQ.hC, hQ.hU, s.df]; ring
  · simp [resA', LA, constantCoeff_dS, hQ.hY, hQ.hC, hS, s.db, Sig0]
    linear_combination (-(-s.zi * s.b - q1 s * s.b + s.D s.b)) * prod3 s

end Order0

/-! ### Existence and uniqueness -/

section Main

variable (s : Setup R) (A B : ℕ → R)

theorem ord0_sg {Q : Quad R} (hQ : Quad.Const s Q) (h : coeff 0 (resA' s Q.Y Q.Cc Q.U Q.Sg) = 0) :
    constantCoeff Q.Sg = Sig0 s := by
  simp only [coeff_zero_eq_constantCoeff_apply] at h
  simp [resA', LA, constantCoeff_dS, hQ.hY, hQ.hC, s.db] at h
  unfold Sig0
  linear_combination (-s.zi * s.fi) * h + (-constantCoeff Q.Sg) * prod3 s

theorem solQ_const : Quad.Const s (solQ s A B) ∧ constantCoeff (solQ s A B).Sg = Sig0 s := by
  have h := solQ_le s A B 0 0 le_rfl
  simp only [coeff_zero_eq_constantCoeff_apply] at h
  have hc := lev_const s A B 0
  refine ⟨⟨?_, ?_, ?_⟩, ?_⟩
  · rw [h.1]; exact hc.1.hY
  · rw [h.2.1]; exact hc.1.hC
  · rw [h.2.2.1]; exact hc.1.hU
  · rw [h.2.2.2]; exact hc.2

variable {s A B}

/-- Membership in the image of `I` of the order-k normalizations, from `solveLin`. -/
theorem solQ_scalar (hA : ∀ k, s.d (A k) = 0) (hB : ∀ k, s.d (B k) = 0) (m : ℕ) :
    Sys s (r2k s (m + 1) (lev s A B m)) (rbk s (m + 1) (lev s A B m)) (r1k s (m + 1) (lev s A B m))
      (rak s (m + 1) (lev s A B m)) (constantCoeff (lev s A B m).Sg) (coeff (m + 1) (solQ s A B).Y)
      (coeff (m + 1) (solQ s A B).Cc) (coeff (m + 1) (solQ s A B).U) (coeff (m + 1) (solQ s A B).Sg) ∧
    s.z * coeff (m + 1) (solQ s A B).Y - A (m + 1) ∈ Set.range s.I ∧
    coeff (m + 1) (solQ s A B).Cc - B (m + 1) ∈ Set.range s.I := by
  have hs := solQ_le s A B (m + 1) (m + 1) le_rfl
  have e := lev_succ s A B m
  rw [hs.1, hs.2.1, hs.2.2.1, hs.2.2.2, e.1, e.2.1, e.2.2.1, e.2.2.2]
  exact (solveLin s (A (m + 1)) (B (m + 1)) _ _ _ _ _ _ _ _ _ (hA _) (hB _)).2 ⟨rfl, rfl, rfl, rfl⟩

theorem solQ_res (hA : ∀ k, s.d (A k) = 0) (hB : ∀ k, s.d (B k) = 0) :
    resE2 s (solQ s A B).Y (solQ s A B).U (X * (solQ s A B).Sg) = 0 ∧
    resB s (solQ s A B).Y (solQ s A B).Cc (solQ s A B).U (X * (solQ s A B).Sg) = 0 ∧
    resE1 s (solQ s A B).Cc (solQ s A B).U = 0 ∧
    resA' s (solQ s A B).Y (solQ s A B).Cc (solQ s A B).U (solQ s A B).Sg = 0 := by
  have hc := solQ_const s A B
  have h0 := ord0 s hc.1 hc.2
  have key : ∀ m, coeff (m + 1) (resE2 s (solQ s A B).Y (solQ s A B).U (X * (solQ s A B).Sg)) = 0 ∧
      coeff (m + 1) (resB s (solQ s A B).Y (solQ s A B).Cc (solQ s A B).U (X * (solQ s A B).Sg)) = 0 ∧
      coeff (m + 1) (resE1 s (solQ s A B).Cc (solQ s A B).U) = 0 ∧
      coeff (m + 1) (resA' s (solQ s A B).Y (solQ s A B).Cc (solQ s A B).U (solQ s A B).Sg) = 0 := by
    intro m
    rw [stage s A B m (solQ s A B) (fun j hj => solQ_le s A B m j hj)]
    exact (solQ_scalar hA hB m).1
  have z0 : ∀ n, coeff n (resE2 s (solQ s A B).Y (solQ s A B).U (X * (solQ s A B).Sg)) = 0 ∧
      coeff n (resB s (solQ s A B).Y (solQ s A B).Cc (solQ s A B).U (X * (solQ s A B).Sg)) = 0 ∧
      coeff n (resE1 s (solQ s A B).Cc (solQ s A B).U) = 0 ∧
      coeff n (resA' s (solQ s A B).Y (solQ s A B).Cc (solQ s A B).U (solQ s A B).Sg) = 0 := by
    intro n
    cases n with
    | zero => exact h0
    | succ m => exact key m
  exact ⟨PowerSeries.ext fun n => by simpa using (z0 n).1, PowerSeries.ext fun n => by simpa using (z0 n).2.1,
    PowerSeries.ext fun n => by simpa using (z0 n).2.2.1, PowerSeries.ext fun n => by simpa using (z0 n).2.2.2⟩

/-- Existence: the built series solve the four equations. -/
theorem exists_sol (hA : ∀ k, s.d (A k) = 0) (hB : ∀ k, s.d (B k) = 0) :
    IsSol s A B (solQ s A B).Y (solQ s A B).Cc (solQ s A B).U (X * (solQ s A B).Sg) := by
  have hc := solQ_const s A B
  have hr := solQ_res hA hB
  refine ⟨hc.1.hY, hc.1.hC, hc.1.hU, by simp, ?_, hr.2.1, hr.2.2.1, hr.1, ?_, ?_⟩
  · rw [resA_X, hr.2.2.2, mul_zero]
  · intro k hk
    obtain ⟨m, rfl⟩ : ∃ m, k = m + 1 := ⟨k - 1, by omega⟩
    exact (solQ_scalar hA hB m).2.1
  · intro k hk
    obtain ⟨m, rfl⟩ : ∃ m, k = m + 1 := ⟨k - 1, by omega⟩
    exact (solQ_scalar hA hB m).2.2

/-- Uniqueness in the variables (Y, C, U, Σ): every quadruple with the leading orders that solves the order-k
equations for every k and has the normalizations has the coefficients of the built one. -/
theorem solQ_unique (hA : ∀ k, s.d (A k) = 0) (hB : ∀ k, s.d (B k) = 0) {Q : Quad R} (hQ : Quad.Const s Q)
    (e2 : resE2 s Q.Y Q.U (X * Q.Sg) = 0) (eB : resB s Q.Y Q.Cc Q.U (X * Q.Sg) = 0)
    (e1 : resE1 s Q.Cc Q.U = 0) (eA : resA' s Q.Y Q.Cc Q.U Q.Sg = 0)
    (nY : ∀ k, 1 ≤ k → s.z * coeff k Q.Y - A k ∈ Set.range s.I)
    (nC : ∀ k, 1 ≤ k → coeff k Q.Cc - B k ∈ Set.range s.I) (j : ℕ) :
    coeff j Q.Y = coeff j (solQ s A B).Y ∧ coeff j Q.Cc = coeff j (solQ s A B).Cc ∧
      coeff j Q.U = coeff j (solQ s A B).U ∧ coeff j Q.Sg = coeff j (solQ s A B).Sg := by
  induction j using Nat.strong_induction_on with
  | _ j ih =>
    cases j with
    | zero =>
      have hS := ord0_sg s hQ (by rw [eA]; simp)
      have hc := solQ_const s A B
      simp only [coeff_zero_eq_constantCoeff_apply]
      rw [hQ.hY, hQ.hC, hQ.hU, hS, hc.1.hY, hc.1.hC, hc.1.hU, hc.2]
      exact ⟨rfl, rfl, rfl, rfl⟩
    | succ m =>
      have hag : ∀ i ≤ m, coeff i Q.Y = coeff i (lev s A B m).Y ∧ coeff i Q.Cc = coeff i (lev s A B m).Cc ∧
          coeff i Q.U = coeff i (lev s A B m).U ∧ coeff i Q.Sg = coeff i (lev s A B m).Sg := by
        intro i hi
        have h1 := ih i (by omega)
        have h2 := solQ_le s A B m i hi
        exact ⟨h1.1.trans h2.1, h1.2.1.trans h2.2.1, h1.2.2.1.trans h2.2.2.1, h1.2.2.2.trans h2.2.2.2⟩
      have hst := (stage s A B m Q hag).1 ⟨by rw [e2]; simp, by rw [eB]; simp, by rw [e1]; simp, by rw [eA]; simp⟩
      have hsol := (solveLin s (A (m + 1)) (B (m + 1)) _ _ _ _ _ _ _ _ _ (hA _) (hB _)).1
        ⟨hst, nY (m + 1) (by omega), nC (m + 1) (by omega)⟩
      have hs := solQ_le s A B (m + 1) (m + 1) le_rfl
      have e := lev_succ s A B m
      rw [hs.1, hs.2.1, hs.2.2.1, hs.2.2.2, e.1, e.2.1, e.2.2.1, e.2.2.2]
      refine ⟨hsol.1, ?_, ?_, ?_⟩
      · show _ = cv s (B (m + 1)) _ (uv s _ (yv s _ _ _))
        rw [hsol.2.2.1, hsol.2.1, hsol.1]
      · show _ = uv s _ (yv s _ _ _)
        rw [hsol.2.1, hsol.1]
      · show _ = sv s _ _ (yv s _ _ _) (cv s _ _ (uv s _ (yv s _ _ _)))
        rw [hsol.2.2.2, hsol.2.2.1, hsol.2.1, hsol.1]

/-- A solution of the public equations is the built one. -/
theorem IsSol.eq_solQ (hA : ∀ k, s.d (A k) = 0) (hB : ∀ k, s.d (B k) = 0) {Y Cc U S : R⟦X⟧}
    (h : IsSol s A B Y Cc U S) :
    Y = (solQ s A B).Y ∧ Cc = (solQ s A B).Cc ∧ U = (solQ s A B).U ∧ S = X * (solQ s A B).Sg := by
  obtain ⟨Sg, hSg⟩ := X_dvd_iff.mpr h.hS0
  subst hSg
  have hA' : resA' s Y Cc U Sg = 0 := by
    apply X_mul_cancel
    rw [← resA_X, h.eA, mul_zero]
  have key := solQ_unique hA hB (Q := ⟨Y, Cc, U, Sg⟩) ⟨h.hY0, h.hC0, h.hU0⟩ h.e2 h.eB h.e1 hA' h.nY h.nC
  refine ⟨?_, ?_, ?_, ?_⟩
  · exact PowerSeries.ext fun j => (key j).1
  · exact PowerSeries.ext fun j => (key j).2.1
  · exact PowerSeries.ext fun j => (key j).2.2.1
  · exact congrArg (X * ·) (PowerSeries.ext fun j => (key j).2.2.2)

/-- **Proposition S's recursion at every order.** For any A_k, B_k with `d A_k = d B_k = 0` the four equations have
exactly one solution Y, C, U, S ∈ `R⟦ε⟧` with the leading orders Y₀ = β, C₀ = f, U₀ = (z+1)/z, S₀ = 0 and with
z Y_k − A_k, C_k − B_k in the image of `I` for k ≥ 1. -/
theorem solve_unique (hA : ∀ k, s.d (A k) = 0) (hB : ∀ k, s.d (B k) = 0) :
    ∃! q : R⟦X⟧ × R⟦X⟧ × R⟦X⟧ × R⟦X⟧, IsSol s A B q.1 q.2.1 q.2.2.1 q.2.2.2 := by
  refine ⟨((solQ s A B).Y, (solQ s A B).Cc, (solQ s A B).U, X * (solQ s A B).Sg), exists_sol hA hB, ?_⟩
  rintro ⟨Y, Cc, U, S⟩ h
  obtain ⟨h1, h2, h3, h4⟩ := IsSol.eq_solQ hA hB (show IsSol s A B Y Cc U S from h)
  simp only [Prod.mk.injEq]
  exact ⟨h1, h2, h3, h4⟩

/-- S₁ = −(β + D β)/(f z²). -/
theorem sig1 (hA : ∀ k, s.d (A k) = 0) (hB : ∀ k, s.d (B k) = 0) {Y Cc U S : R⟦X⟧}
    (h : IsSol s A B Y Cc U S) : coeff 1 S = -(s.b + s.D s.b) * s.zi ^ 2 * s.fi := by
  rw [(IsSol.eq_solQ hA hB h).2.2.2, coeff_succ_X_mul]
  have := (solQ_const s A B).2
  rw [← coeff_zero_eq_constantCoeff_apply] at this
  rw [this]; unfold Sig0 q1
  linear_combination (-(s.zi * s.fi * s.D s.b)) * s.hz + (-(s.zi * s.fi * s.D s.b * (s.z + 1) * s.zi)) * s.hb

end Main

end

end DSS.SuperCrit
