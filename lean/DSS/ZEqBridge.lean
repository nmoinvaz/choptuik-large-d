import DSS.ZEqChange
import DSS.SuperCritSmooth
import Mathlib.RingTheory.PowerSeries.Trunc
import Mathlib.RingTheory.Ideal.Quotient.Operations
import Mathlib.Algebra.Polynomial.Div

/-!
# The bridge from the formal series to functions (notes/SUPERCRITICAL.md §2.1, §2.6; proof/FORMAL.md row 26(a); #1322)

`SuperCrit.lean` solves the four equations in `R⟦ε⟧`; `ZEqChange.lean` writes them at a point (z, τ) for functions of
(z, τ) (`zE1`, `zE2`, `zA`, `zB`, at ε = 1/n). This file joins the two for the smooth instance (`SuperCritSmooth.lean`).

* The truncation `tp K F` of a series at order K is a polynomial in ε. For an element g of `SmoothR` (a function of
  (s, τ), z = eˢ) let g̃(z, τ) = g(ln z, τ). `hatF K e F` is Σ_{k ≤ K} e^k F̃_k, the function of (z, τ) of the note's Ŷ_K,
  Ĉ_K, Û_K, Ŝ_K at ε = e, and `hatD d K e F` the same sum with d F_k for F_k.
* `hasZD_hatF`: Ŷ_K is differentiable at (z, τ), z > 0, with Ŷ_z = `hatD d` and Ŷ_D = `hatD D`, where d = e⁻ˢ ∂_s and
  D = ∂_τ of the smooth instance (`hasZD_tilde`: for one g, d g(ln z, τ) is ∂_z g̃ and D g(ln z, τ) is ∂_τ g̃ at fixed z).
* `resid_E1`, `resid_E2`, `resid_A`, `resid_B`: for a solution `IsSol`, the residual of each equation at the truncation
  is ε^{K+1} Q(ε) with Q a real polynomial whose coefficient j is the value at (ln z, τ) of the coefficient K + 1 + j of
  the formal residual of the truncated series (`resE1`, ..., of `SuperCrit.lean` on `↑(tp K ·)`). The coefficients
  0 … K of that residual vanish, because the solution's do. This is for every ε, with ε = 1/n for `zE2` and `zA`.
* `decay_E1`, ...: so at each point with 0 < z each residual is at most M n^{−(K+1)} for n ≥ 1, with M the sum of the
  absolute values of Q's coefficients.
-/

open PowerSeries Finset
open scoped PowerSeries

namespace DSS.ZEq

noncomputable section

/-! ## Ring homomorphisms commute with the generic residuals -/

section MapGeneric

variable {T T' : Type*} [CommRing T] [CommRing T'] (q : T →+* T')

theorem map_gLA (nzi t q1 q2 Y Yz YD : T) :
    q (gLA nzi t q1 q2 Y Yz YD) = gLA (q nzi) (q t) (q q1) (q q2) (q Y) (q Yz) (q YD) := by
  simp [gLA]

theorem map_gMop (two t S Sz : T) : q (gMop two t S Sz) = gMop (q two) (q t) (q S) (q Sz) := by
  simp [gMop]

theorem map_gA (e z Cc U S LAY MS : T) :
    q (gA e z Cc U S LAY MS) = gA (q e) (q z) (q Cc) (q U) (q S) (q LAY) (q MS) := by
  simp [gA]

theorem map_gB (x2 q2 two t nzi Cc U Y Yz S Sz SD : T) :
    q (gB x2 q2 two t nzi Cc U Y Yz S Sz SD)
      = gB (q x2) (q q2) (q two) (q t) (q nzi) (q Cc) (q U) (q Y) (q Yz) (q S) (q Sz) (q SD) := by
  simp [gB, gMop]

theorem map_gE1 (U0 t Cc Cz U : T) : q (gE1 U0 t Cc Cz U) = gE1 (q U0) (q t) (q Cc) (q Cz) (q U) := by
  simp [gE1]

theorem map_gE2 (e t p1 p2 Y U Uz S : T) :
    q (gE2 e t p1 p2 Y U Uz S) = gE2 (q e) (q t) (q p1) (q p2) (q Y) (q U) (q Uz) (q S) := by
  simp [gE2]

end MapGeneric

/-! ## Truncation -/

section Trunc

open DSS.SuperCrit

variable {R : Type*} [CommRing R]

/-- The truncation Σ_{k ≤ K} ε^k F_k, a polynomial in ε. -/
def tp (K : ℕ) (F : R⟦X⟧) : Polynomial R := PowerSeries.trunc (K + 1) F

/-- The truncation as a series. -/
def ts (K : ℕ) (F : R⟦X⟧) : R⟦X⟧ := ((tp K F : Polynomial R) : R⟦X⟧)

theorem coeff_ts (K : ℕ) (F : R⟦X⟧) (k : ℕ) : coeff k (ts K F) = if k < K + 1 then coeff k F else 0 := by
  simp [ts, tp, Polynomial.coeff_coe, PowerSeries.coeff_trunc]

theorem ts_dvd (K : ℕ) (F : R⟦X⟧) : (X : R⟦X⟧) ^ (K + 1) ∣ F - ts K F := by
  rw [X_pow_dvd_iff]
  intro m hm
  rw [map_sub, coeff_ts]
  simp [hm]

/-- The coercion of polynomials to series. -/
abbrev ι : Polynomial R →+* R⟦X⟧ := Polynomial.coeToPowerSeries.ringHom

theorem ι_tp (K : ℕ) (F : R⟦X⟧) : ι (tp K F) = ts K F := rfl

theorem ι_C (a : R) : ι (Polynomial.C a) = PowerSeries.C a := Polynomial.coe_C a

theorem ι_X : ι (Polynomial.X : Polynomial R) = PowerSeries.X := Polynomial.coe_X

section WithAlgebra

variable [Algebra ℚ R]

theorem dS_ts (d : Derivation ℚ R R) (K : ℕ) (F : R⟦X⟧) : dS d (ts K F) = ts K (dS d F) := by
  ext k
  rw [coeff_dS, coeff_ts, coeff_ts, coeff_dS]
  split_ifs <;> simp

end WithAlgebra

/-- Series that agree modulo X^{K+1}. -/
def Cong (K : ℕ) (F G : R⟦X⟧) : Prop := (X : R⟦X⟧) ^ (K + 1) ∣ F - G

theorem Cong.mk (K : ℕ) (F G : R⟦X⟧) : Cong K F G ↔
    Ideal.Quotient.mk (Ideal.span {(X : R⟦X⟧) ^ (K + 1)}) F = Ideal.Quotient.mk (Ideal.span {(X : R⟦X⟧) ^ (K + 1)}) G := by
  rw [Ideal.Quotient.eq, Ideal.mem_span_singleton]
  rfl

theorem cong_ts (K : ℕ) (F : R⟦X⟧) : Cong K (ts K F) F := by
  have := ts_dvd K F
  rw [Cong, ← neg_sub]
  exact (dvd_neg).mpr this


/-! ### The residuals of the truncation

The polynomial residuals `polE1`, ... are the generic residuals over `Polynomial R` of the truncations. Their image in
`R⟦X⟧` is the formal residual of the truncated series (`coe_polE1`, ...), whose coefficients 0 … K vanish when the
untruncated series solve the equations (`coeff_polE1`, ...). -/

variable [Algebra ℚ R] (s : Setup R)

/-- E1 of the truncation, as a polynomial in ε over R. -/
def polE1 (K : ℕ) (Cc U : R⟦X⟧) : Polynomial R :=
  gE1 (Polynomial.C (U0 s)) (Polynomial.C (2 * (s.z + 1))) (tp K Cc) (tp K (dS s.d Cc)) (tp K U)

/-- E2 (times ε) of the truncation. -/
def polE2 (K : ℕ) (Y U S : R⟦X⟧) : Polynomial R :=
  gE2 Polynomial.X (Polynomial.C (2 * (s.z + 1))) (Polynomial.C (p1 s)) (Polynomial.C (p2 s)) (tp K Y) (tp K U)
    (tp K (dS s.d U)) (tp K S)

/-- (A) (times ε) of the truncation. -/
def polA (K : ℕ) (Y Cc U S : R⟦X⟧) : Polynomial R :=
  gA Polynomial.X (Polynomial.C s.z) (tp K Cc) (tp K U) (tp K S)
    (gLA (Polynomial.C (-s.zi)) (Polynomial.C (2 * (s.z + 1))) (Polynomial.C (q1 s)) (Polynomial.C (q2 s)) (tp K Y)
      (tp K (dS s.d Y)) (tp K (dS s.D Y)))
    (gMop (Polynomial.C 2) (Polynomial.C (2 * (s.z + 1))) (tp K S) (tp K (dS s.d S)))

/-- (B) of the truncation. -/
def polB (K : ℕ) (Y Cc U S : R⟦X⟧) : Polynomial R :=
  gB (Polynomial.C (x2 s)) (Polynomial.C (q2 s)) (Polynomial.C 2) (Polynomial.C (2 * (s.z + 1)))
    (Polynomial.C (-s.zi)) (tp K Cc) (tp K U) (tp K Y) (tp K (dS s.d Y)) (tp K S) (tp K (dS s.d S))
    (tp K (dS s.D S))

theorem coe_polE1 (K : ℕ) (Cc U : R⟦X⟧) : ι (polE1 s K Cc U) = resE1 s (ts K Cc) (ts K U) := by
  rw [dict_resE1, polE1, map_gE1, ι_C, ι_C, ι_tp, ι_tp, ι_tp, dS_ts]

theorem coe_polE2 (K : ℕ) (Y U S : R⟦X⟧) : ι (polE2 s K Y U S) = resE2 s (ts K Y) (ts K U) (ts K S) := by
  rw [dict_resE2, polE2, map_gE2, ι_C, ι_C, ι_C, ι_X, ι_tp, ι_tp, ι_tp, ι_tp, dS_ts]

theorem coe_polA (K : ℕ) (Y Cc U S : R⟦X⟧) :
    ι (polA s K Y Cc U S) = resA s (ts K Y) (ts K Cc) (ts K U) (ts K S) := by
  rw [dict_resA, dict_LA, dict_Mop, polA, map_gA, map_gLA, map_gMop]
  simp only [ι_C, ι_X, ι_tp, dS_ts]

theorem coe_polB (K : ℕ) (Y Cc U S : R⟦X⟧) :
    ι (polB s K Y Cc U S) = resB s (ts K Y) (ts K Cc) (ts K U) (ts K S) := by
  rw [dict_resB, polB, map_gB]
  simp only [ι_C, ι_tp, dS_ts]

/-! Modulo X^{K+1} the residual of the truncation is the residual of the series. -/

theorem cong_resE1 (K : ℕ) (Cc U : R⟦X⟧) : Cong K (resE1 s (ts K Cc) (ts K U)) (resE1 s Cc U) := by
  rw [Cong.mk]
  have h := fun F : R⟦X⟧ => (Cong.mk K (ts K F) F).mp (cong_ts K F)
  simp only [dict_resE1, map_gE1, h, dS_ts]

theorem cong_resE2 (K : ℕ) (Y U S : R⟦X⟧) :
    Cong K (resE2 s (ts K Y) (ts K U) (ts K S)) (resE2 s Y U S) := by
  rw [Cong.mk]
  have h := fun F : R⟦X⟧ => (Cong.mk K (ts K F) F).mp (cong_ts K F)
  simp only [dict_resE2, map_gE2, h, dS_ts]

theorem cong_resA (K : ℕ) (Y Cc U S : R⟦X⟧) :
    Cong K (resA s (ts K Y) (ts K Cc) (ts K U) (ts K S)) (resA s Y Cc U S) := by
  rw [Cong.mk]
  have h := fun F : R⟦X⟧ => (Cong.mk K (ts K F) F).mp (cong_ts K F)
  simp only [dict_resA, dict_LA, dict_Mop, map_gA, map_gLA, map_gMop, h, dS_ts]

theorem cong_resB (K : ℕ) (Y Cc U S : R⟦X⟧) :
    Cong K (resB s (ts K Y) (ts K Cc) (ts K U) (ts K S)) (resB s Y Cc U S) := by
  rw [Cong.mk]
  have h := fun F : R⟦X⟧ => (Cong.mk K (ts K F) F).mp (cong_ts K F)
  simp only [dict_resB, map_gB, h, dS_ts]

omit [Algebra ℚ R] in
theorem coeff_zero_of_cong {K : ℕ} {F : R⟦X⟧} (h : Cong K F 0) (j : ℕ) (hj : j ≤ K) : coeff j F = 0 := by
  have h' : (X : R⟦X⟧) ^ (K + 1) ∣ F := by simpa [Cong] using h
  exact X_pow_dvd_iff.mp h' j (Nat.lt_succ_of_le hj)

omit [Algebra ℚ R] in
theorem coeff_ι (P : Polynomial R) (j : ℕ) : coeff j (ι P) = P.coeff j := Polynomial.coeff_coe P j

/-- The coefficients 0 … K of the formal residual of the truncation vanish when the series solve E1. -/
theorem coeff_polE1 {K : ℕ} {Cc U : R⟦X⟧} (h : resE1 s Cc U = 0) (j : ℕ) (hj : j ≤ K) :
    (polE1 s K Cc U).coeff j = 0 := by
  have := cong_resE1 s K Cc U
  rw [h] at this
  rw [← coeff_ι, coe_polE1]
  exact coeff_zero_of_cong this j hj

theorem coeff_polE2 {K : ℕ} {Y U S : R⟦X⟧} (h : resE2 s Y U S = 0) (j : ℕ) (hj : j ≤ K) :
    (polE2 s K Y U S).coeff j = 0 := by
  have := cong_resE2 s K Y U S
  rw [h] at this
  rw [← coeff_ι, coe_polE2]
  exact coeff_zero_of_cong this j hj

theorem coeff_polA {K : ℕ} {Y Cc U S : R⟦X⟧} (h : resA s Y Cc U S = 0) (j : ℕ) (hj : j ≤ K) :
    (polA s K Y Cc U S).coeff j = 0 := by
  have := cong_resA s K Y Cc U S
  rw [h] at this
  rw [← coeff_ι, coe_polA]
  exact coeff_zero_of_cong this j hj

theorem coeff_polB {K : ℕ} {Y Cc U S : R⟦X⟧} (h : resB s Y Cc U S = 0) (j : ℕ) (hj : j ≤ K) :
    (polB s K Y Cc U S).coeff j = 0 := by
  have := cong_resB s K Y Cc U S
  rw [h] at this
  rw [← coeff_ι, coe_polB]
  exact coeff_zero_of_cong this j hj

end Trunc

/-! ## Evaluating at a point and at ε = e -/

section Eval

open DSS.SuperCrit

variable {R : Type*} [CommRing R] [Algebra ℚ R] (ev : R →+* ℝ)

/-- Σ_{i ≤ K} ev(F_i) eⁱ: the truncation of F, at a point and at ε = e. -/
def hv (K : ℕ) (e : ℝ) (F : R⟦X⟧) : ℝ := ∑ i ∈ range (K + 1), ev (coeff i F) * e ^ i

/-- The evaluation of a polynomial in ε over R at a point and at ε = e. -/
def Psi (e : ℝ) : Polynomial R →+* ℝ := Polynomial.eval₂RingHom ev e

omit [Algebra ℚ R] in
theorem Psi_C (e : ℝ) (a : R) : Psi ev e (Polynomial.C a) = ev a := Polynomial.eval₂_C _ _

omit [Algebra ℚ R] in
theorem Psi_X (e : ℝ) : Psi ev e Polynomial.X = e := Polynomial.eval₂_X _ _

omit [Algebra ℚ R] in
theorem Psi_tp (e : ℝ) (K : ℕ) (F : R⟦X⟧) : Psi ev e (tp K F) = hv ev K e F :=
  PowerSeries.eval₂_trunc_eq_sum_range e ev (K + 1) F

theorem hv_dS (K : ℕ) (e : ℝ) (d : Derivation ℚ R R) (F : R⟦X⟧) :
    hv ev K e (dS d F) = ∑ i ∈ range (K + 1), ev (d (coeff i F)) * e ^ i := by
  simp [hv]

/-- A polynomial over R whose coefficients 0 … K vanish, evaluated at a point and at e, is e^{K+1} times a real
polynomial whose coefficient j is ev of the coefficient K + 1 + j. -/
theorem split_of_vanish (P : Polynomial R) (K : ℕ) (h : ∀ j ≤ K, P.coeff j = 0) :
    ∃ Q : Polynomial ℝ, (∀ j, Q.coeff j = ev (P.coeff (K + 1 + j))) ∧
      ∀ e : ℝ, Psi ev e P = e ^ (K + 1) * Q.eval e := by
  have hd : (Polynomial.X : Polynomial ℝ) ^ (K + 1) ∣ P.map ev := by
    rw [Polynomial.X_pow_dvd_iff]
    intro d hd
    rw [Polynomial.coeff_map, h d (Nat.lt_succ_iff.mp hd), map_zero]
  obtain ⟨Q, hQ⟩ := hd
  refine ⟨Q, fun j => ?_, fun e => ?_⟩
  · have := congrArg (fun p => Polynomial.coeff p (j + (K + 1))) hQ
    simp only [Polynomial.coeff_map, Polynomial.coeff_X_pow_mul] at this
    rw [← this, add_comm j]
  · show Polynomial.eval₂ ev e P = _
    rw [Polynomial.eval₂_eq_eval_map, hQ]
    simp

/-- A real polynomial is bounded on [0, 1]. -/
theorem poly_bound (Q : Polynomial ℝ) :
    ∃ M : ℝ, 0 ≤ M ∧ ∀ e : ℝ, 0 ≤ e → e ≤ 1 → |Q.eval e| ≤ M := by
  refine ⟨∑ j ∈ range (Q.natDegree + 1), |Q.coeff j|, Finset.sum_nonneg fun j _ => abs_nonneg _, fun e he0 he1 => ?_⟩
  rw [Polynomial.eval_eq_sum_range]
  refine (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun j _ => ?_)
  rw [abs_mul, abs_pow, abs_of_nonneg he0]
  exact mul_le_of_le_one_right (abs_nonneg _) (pow_le_one₀ he0 he1)

/-- The decay at ε = 1/n: e^{K+1} times a bounded factor, for n ≥ 1. -/
theorem decay_of_split (Q : Polynomial ℝ) (K : ℕ) :
    ∃ M : ℝ, 0 ≤ M ∧ ∀ n : ℝ, 1 ≤ n → |(n⁻¹) ^ (K + 1) * Q.eval n⁻¹| ≤ M * (n ^ (K + 1))⁻¹ := by
  obtain ⟨M, hM0, hM⟩ := poly_bound Q
  refine ⟨M, hM0, fun n hn => ?_⟩
  have hn0 : 0 < n := lt_of_lt_of_le one_pos hn
  have h1 : n⁻¹ ≤ 1 := inv_le_one_of_one_le₀ hn
  rw [abs_mul, abs_pow, abs_of_nonneg (inv_nonneg.mpr hn0.le), inv_pow, mul_comm]
  exact mul_le_mul_of_nonneg_right (hM _ (inv_nonneg.mpr hn0.le) h1) (inv_nonneg.mpr (pow_nonneg hn0.le _))

end Eval

/-! ## The four equations at a point -/

section Point

open DSS.SuperCrit

variable {R : Type*} [CommRing R] [Algebra ℚ R] (s : Setup R) (ev : R →+* ℝ)

theorem Psi_polE1 {z0 : ℝ} (hz : ev s.z = z0) (hzi : ev s.zi = z0⁻¹) (e : ℝ) (K : ℕ) (Cc U : R⟦X⟧) :
    Psi ev e (polE1 s K Cc U) = zE1 z0 (hv ev K e Cc) (hv ev K e (dS s.d Cc)) (hv ev K e U) := by
  unfold polE1 zE1
  rw [map_gE1 (Psi ev e)]
  simp [Psi_C, Psi_tp, U0, cU0, hz, hzi]

theorem Psi_polE2 {z0 b0 : ℝ} (hz : ev s.z = z0) (hzi : ev s.zi = z0⁻¹) (hbi : ev s.bi = b0⁻¹) (n : ℝ) (K : ℕ)
    (Y U S : R⟦X⟧) :
    Psi ev n⁻¹ (polE2 s K Y U S)
      = zE2 n b0 z0 (hv ev K n⁻¹ Y) (hv ev K n⁻¹ U) (hv ev K n⁻¹ (dS s.d U)) (hv ev K n⁻¹ S) := by
  unfold polE2 zE2
  rw [map_gE2 (Psi ev n⁻¹)]
  simp [Psi_C, Psi_X, Psi_tp, p1, p2, cp1, cp2, hz, hzi, hbi]

theorem Psi_polA {z0 b0 : ℝ} (hz : ev s.z = z0) (hzi : ev s.zi = z0⁻¹) (hbi : ev s.bi = b0⁻¹) (n : ℝ) (K : ℕ)
    (Y Cc U S : R⟦X⟧) :
    Psi ev n⁻¹ (polA s K Y Cc U S)
      = zA n b0 (ev (s.D s.b)) z0 (hv ev K n⁻¹ Y) (hv ev K n⁻¹ (dS s.d Y)) (hv ev K n⁻¹ (dS s.D Y))
          (hv ev K n⁻¹ Cc) (hv ev K n⁻¹ U) (hv ev K n⁻¹ S) (hv ev K n⁻¹ (dS s.d S)) := by
  unfold polA zA
  rw [map_gA (Psi ev n⁻¹), map_gLA (Psi ev n⁻¹), map_gMop (Psi ev n⁻¹)]
  simp [Psi_C, Psi_X, Psi_tp, q1, q2, cq1, cq2, hz, hzi, hbi]

theorem Psi_polB {z0 b0 : ℝ} (hz : ev s.z = z0) (hzi : ev s.zi = z0⁻¹) (hbi : ev s.bi = b0⁻¹) (e : ℝ) (K : ℕ)
    (Y Cc U S : R⟦X⟧) :
    Psi ev e (polB s K Y Cc U S)
      = zB b0 (ev (s.D s.b)) z0 (hv ev K e Y) (hv ev K e (dS s.d Y)) (hv ev K e Cc) (hv ev K e U)
          (hv ev K e S) (hv ev K e (dS s.d S)) (hv ev K e (dS s.D S)) := by
  unfold polB zB
  rw [map_gB (Psi ev e)]
  simp [Psi_C, Psi_tp, x2, q2, cx2, cq2, hz, hzi, hbi]

end Point

/-! ## Calculus for `HasZD` -/

section HasZDCalc

variable {F G : ℝ → ℝ → ℝ} {Fz FD Gz GD z τ : ℝ}

theorem HasZD.add (hF : HasZD F Fz FD z τ) (hG : HasZD G Gz GD z τ) :
    HasZD (fun a b => F a b + G a b) (Fz + Gz) (FD + GD) z τ := by
  unfold HasZD at *
  have := hF.add hG
  convert this using 1
  module

theorem HasZD.mul_const (hF : HasZD F Fz FD z τ) (c : ℝ) :
    HasZD (fun a b => F a b * c) (Fz * c) (FD * c) z τ := by
  unfold HasZD at *
  have := hF.mul_const c
  convert this using 1
  ext v <;> simp <;> ring

theorem HasZD.zero : HasZD (fun _ _ => (0 : ℝ)) 0 0 z τ := by
  unfold HasZD
  simpa using hasFDerivAt_const (0 : ℝ) ((z, τ) : ℝ × ℝ)

theorem HasZD.sum {G : ℕ → ℝ → ℝ → ℝ} {Gz GD : ℕ → ℝ} (h : ∀ i, HasZD (G i) (Gz i) (GD i) z τ) (m : ℕ) :
    HasZD (fun a b => ∑ i ∈ range m, G i a b) (∑ i ∈ range m, Gz i) (∑ i ∈ range m, GD i) z τ := by
  induction m with
  | zero => simpa using (HasZD.zero (z := z) (τ := τ))
  | succ m ih =>
    simp only [sum_range_succ]
    exact ih.add (h m)

end HasZDCalc

/-! ## The smooth instance -/

section Smooth

open DSS.SuperCrit

/-- Evaluation at a point of the (s, τ) plane. -/
def evAt (p : ℝ × ℝ) : SmoothR →+* ℝ where
  toFun f := f.1 p
  map_one' := rfl
  map_mul' _ _ := rfl
  map_zero' := rfl
  map_add' _ _ := rfl

/-- g̃(z, τ) = g(ln z, τ): an element of `SmoothR` as a function of (z, τ). -/
def tilde (g : SmoothR) (z τ : ℝ) : ℝ := g.1 (Real.log z, τ)

/-- Σ_{i ≤ K} g̃_i(z, τ) eⁱ: the truncation of a series as a function of (z, τ) at ε = e. -/
def hatF (K : ℕ) (e : ℝ) (F : SmoothR⟦X⟧) (z τ : ℝ) : ℝ := ∑ i ∈ range (K + 1), tilde (coeff i F) z τ * e ^ i

theorem hv_evAt (K : ℕ) (e : ℝ) (F : SmoothR⟦X⟧) (z τ : ℝ) :
    hv (evAt (Real.log z, τ)) K e F = hatF K e F z τ := rfl

variable (β γ : ℝ → ℝ) (hβ : ContDiff ℝ ∞ β) (hγ : ContDiff ℝ ∞ γ) (hβ0 : ∀ τ, 0 < β τ) (hγ0 : ∀ τ, 0 < γ τ)

local notation "sS" => smoothSetup β γ hβ hγ hβ0 hγ0

/-- ∂_z g̃ = (d g)~ and ∂_τ g̃ = (D g)~, for d = e⁻ˢ ∂_s and D = ∂_τ of the smooth instance. -/
theorem hasZD_tilde (g : SmoothR) {z : ℝ} (hz : 0 < z) (τ : ℝ) :
    HasZD (tilde g) (tilde (sS.d g) z τ) (tilde (sS.D g) z τ) z τ := by
  have hp : HasFDerivAt g.1 (fderiv ℝ g.1 (Real.log z, τ)) (Real.log z, τ) :=
    ((SmoothR.contDiff g).differentiable (by simp) _).hasFDerivAt
  have h1 : HasFDerivAt (fun q : ℝ × ℝ => Real.log q.1) _ (z, τ) :=
    (Real.hasDerivAt_log hz.ne').hasFDerivAt.comp (z, τ) (hasFDerivAt_fst (𝕜 := ℝ) (p := (z, τ)))
  have h2 := h1.prodMk (hasFDerivAt_snd (𝕜 := ℝ) (p := (z, τ)))
  have h3 := hp.comp (z, τ) h2
  unfold HasZD
  convert h3 using 1
  ext v
  · have e : (z⁻¹ * v.1, v.2) = (z⁻¹ * v.1) • ((1 : ℝ), (0 : ℝ)) + v.2 • ((0 : ℝ), (1 : ℝ)) := by
      ext <;> simp
    simp [tilde, smoothSetup, smoothDer, Derivation.mk', e, Real.exp_neg, Real.exp_log hz]
    sorry

end Smooth

end

end DSS.ZEq
