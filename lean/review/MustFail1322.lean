import DSS

/-!
#1322: 58 mutated statements under the proof scripts of the true ones in `DSS/ZEqBridge.lean` (the bridge from the
formal series to functions of (z, τ), row 26(a)). This file must NOT compile. From `lean/`:

    lake env lean review/MustFail1322.lean     -- exit 1, with 61 errors

It shows that those proof scripts do not close a false goal. Each mutation changes only the statement, as the
`wrong_*` name says: `wrong_x` in namespace N breaks `N.x`. Made by copying each true theorem and changing one thing in
its statement (a sign, a dropped term, a factor, an argument changed).
-/

set_option autoImplicit false

open PowerSeries Finset
open scoped PowerSeries ContDiff

namespace DSS.ZEq

noncomputable section

section MapGeneric

variable {T T' : Type*} [CommRing T] [CommRing T'] (q : T →+* T')

theorem wrong_map_gLA (nzi t q1 q2 Y Yz YD : T) :
    q (gLA nzi t q1 q2 Y Yz YD) = gLA (q t) (q nzi) (q q1) (q q2) (q Y) (q Yz) (q YD) := by
  simp [gLA]

theorem wrong_map_gMop (two t S Sz : T) : q (gMop two t S Sz) = gMop (q t) (q two) (q S) (q Sz) := by
  simp [gMop]

theorem wrong_map_gA (e z Cc U S LAY MS : T) :
    q (gA e z Cc U S LAY MS) = gA (q e) (q z) (q U) (q Cc) (q S) (q LAY) (q MS) := by
  simp [gA]

theorem wrong_map_gB (x2 q2 two t nzi Cc U Y Yz S Sz SD : T) :
    q (gB x2 q2 two t nzi Cc U Y Yz S Sz SD)
      = gB (q x2) (q q2) (q two) (q t) (q nzi) (q Cc) (q U) (q Y) (q S) (q Yz) (q Sz) (q SD) := by
  simp [gB, gMop]

theorem wrong_map_gE1 (U0 t Cc Cz U : T) : q (gE1 U0 t Cc Cz U) = gE1 (q U0) (q t) (q Cz) (q Cc) (q U) := by
  simp [gE1]

theorem wrong_map_gE2 (e t p1 p2 Y U Uz S : T) :
    q (gE2 e t p1 p2 Y U Uz S) = gE2 (q e) (q t) (q p1) (q p2) (q Y) (q U) (q S) (q Uz) := by
  simp [gE2]

end MapGeneric

section Trunc

open DSS.SuperCrit

variable {R : Type*} [CommRing R]

theorem wrong_coeff_ts (K : ℕ) (F : R⟦X⟧) (k : ℕ) : coeff k (ts K F) = if k < K then coeff k F else 0 := by
  simp [ts, tp, Polynomial.coeff_coe, PowerSeries.coeff_trunc]

theorem wrong_ts_dvd (K : ℕ) (F : R⟦X⟧) : (X : R⟦X⟧) ^ (K + 2) ∣ F - ts K F := by
  rw [X_pow_dvd_iff]
  intro m hm
  rw [map_sub, coeff_ts]
  simp [hm]

theorem wrong_ι_tp (K : ℕ) (F : R⟦X⟧) : ι (tp K F) = F := rfl

theorem wrong_ι_C (a : R) : ι (Polynomial.C a) = PowerSeries.C (a + 1) := Polynomial.coe_C a

theorem wrong_ι_X : ι (Polynomial.X : Polynomial R) = PowerSeries.X + 1 := Polynomial.coe_X

section WithAlgebra

variable [Algebra ℚ R]

theorem wrong_dS_ts (d : Derivation ℚ R R) (K : ℕ) (F : R⟦X⟧) : dS d (ts K F) = ts (K + 1) (dS d F) := by
  ext k
  rw [coeff_dS, coeff_ts, coeff_ts, coeff_dS]
  split_ifs <;> simp

end WithAlgebra

theorem Cong.wrong_mk (K : ℕ) (F G : R⟦X⟧) : Cong K F G ↔
    Ideal.Quotient.mk (Ideal.span {(X : R⟦X⟧) ^ (K + 2)}) F = Ideal.Quotient.mk (Ideal.span {(X : R⟦X⟧) ^ (K + 1)}) G := by
  rw [Ideal.Quotient.eq, Ideal.mem_span_singleton]
  rfl

theorem wrong_cong_ts (K : ℕ) (F : R⟦X⟧) : Cong (K + 1) (ts K F) F := by
  have := ts_dvd K F
  rw [Cong, ← neg_sub]
  exact (dvd_neg).mpr this


variable [Algebra ℚ R] (s : Setup R)

theorem wrong_coe_polE1 (K : ℕ) (Cc U : R⟦X⟧) : ι (polE1 s K Cc U) = resE1 s (ts K U) (ts K Cc) := by
  rw [dict_resE1, polE1, map_gE1, ι_C, ι_C, ι_tp, ι_tp, ι_tp, dS_ts]

theorem wrong_coe_polE2 (K : ℕ) (Y U S : R⟦X⟧) : ι (polE2 s K Y U S) = resE2 s (ts K U) (ts K Y) (ts K S) := by
  rw [dict_resE2, polE2, map_gE2, ι_C, ι_C, ι_C, ι_X, ι_tp, ι_tp, ι_tp, ι_tp, dS_ts]

theorem wrong_coe_polA (K : ℕ) (Y Cc U S : R⟦X⟧) :
    ι (polA s K Y Cc U S) = resA s (ts K Cc) (ts K Y) (ts K U) (ts K S) := by
  rw [dict_resA, dict_LA, dict_Mop, polA, map_gA, map_gLA, map_gMop]
  simp only [ι_C, ι_X, ι_tp, dS_ts]

theorem wrong_coe_polB (K : ℕ) (Y Cc U S : R⟦X⟧) :
    ι (polB s K Y Cc U S) = resB s (ts K Cc) (ts K Y) (ts K U) (ts K S) := by
  rw [dict_resB, polB, map_gB]
  simp only [ι_C, ι_tp, dS_ts]

theorem wrong_cong_resE1 (K : ℕ) (Cc U : R⟦X⟧) : Cong (K + 1) (resE1 s (ts K Cc) (ts K U)) (resE1 s Cc U) := by
  rw [Cong.mk]
  have h := fun F : R⟦X⟧ => (Cong.mk K (ts K F) F).mp (cong_ts K F)
  simp only [dict_resE1, map_gE1, h, dS_ts]

theorem wrong_cong_resE2 (K : ℕ) (Y U S : R⟦X⟧) :
    Cong (K + 1) (resE2 s (ts K Y) (ts K U) (ts K S)) (resE2 s Y U S) := by
  rw [Cong.mk]
  have h := fun F : R⟦X⟧ => (Cong.mk K (ts K F) F).mp (cong_ts K F)
  simp only [dict_resE2, map_gE2, h, dS_ts]

theorem wrong_cong_resA (K : ℕ) (Y Cc U S : R⟦X⟧) :
    Cong (K + 1) (resA s (ts K Y) (ts K Cc) (ts K U) (ts K S)) (resA s Y Cc U S) := by
  rw [Cong.mk]
  have h := fun F : R⟦X⟧ => (Cong.mk K (ts K F) F).mp (cong_ts K F)
  simp only [dict_resA, dict_LA, dict_Mop, map_gA, map_gLA, map_gMop, h, dS_ts]

theorem wrong_cong_resB (K : ℕ) (Y Cc U S : R⟦X⟧) :
    Cong (K + 1) (resB s (ts K Y) (ts K Cc) (ts K U) (ts K S)) (resB s Y Cc U S) := by
  rw [Cong.mk]
  have h := fun F : R⟦X⟧ => (Cong.mk K (ts K F) F).mp (cong_ts K F)
  simp only [dict_resB, map_gB, h, dS_ts]

omit [Algebra ℚ R] in
theorem wrong_coeff_zero_of_cong {K : ℕ} {F : R⟦X⟧} (h : Cong K F 1) (j : ℕ) (hj : j ≤ K) : coeff j F = 0 := by
  have h' : (X : R⟦X⟧) ^ (K + 1) ∣ F := by simpa [Cong] using h
  exact X_pow_dvd_iff.mp h' j (Nat.lt_succ_of_le hj)

omit [Algebra ℚ R] in
theorem wrong_coeff_ι (P : Polynomial R) (j : ℕ) : coeff j (ι P) = P.coeff (j + 1) := Polynomial.coeff_coe P j

theorem wrong_coeff_polE1 {K : ℕ} {Cc U : R⟦X⟧} (h : resE1 s Cc U = 0) (j : ℕ) (hj : j ≤ K + 1) :
    (polE1 s K Cc U).coeff j = 0 := by
  have := cong_resE1 s K Cc U
  rw [h] at this
  rw [← coeff_ι, coe_polE1]
  exact coeff_zero_of_cong this j hj

theorem wrong_coeff_polE2 {K : ℕ} {Y U S : R⟦X⟧} (h : resE2 s Y U S = 0) (j : ℕ) (hj : j ≤ K + 1) :
    (polE2 s K Y U S).coeff j = 0 := by
  have := cong_resE2 s K Y U S
  rw [h] at this
  rw [← coeff_ι, coe_polE2]
  exact coeff_zero_of_cong this j hj

theorem wrong_coeff_polA {K : ℕ} {Y Cc U S : R⟦X⟧} (h : resA s Y Cc U S = 0) (j : ℕ) (hj : j ≤ K + 1) :
    (polA s K Y Cc U S).coeff j = 0 := by
  have := cong_resA s K Y Cc U S
  rw [h] at this
  rw [← coeff_ι, coe_polA]
  exact coeff_zero_of_cong this j hj

theorem wrong_coeff_polB {K : ℕ} {Y Cc U S : R⟦X⟧} (h : resB s Y Cc U S = 0) (j : ℕ) (hj : j ≤ K + 1) :
    (polB s K Y Cc U S).coeff j = 0 := by
  have := cong_resB s K Y Cc U S
  rw [h] at this
  rw [← coeff_ι, coe_polB]
  exact coeff_zero_of_cong this j hj

theorem wrong_coeff_polE1_formula (K m : ℕ) (Cc U : R⟦X⟧) :
    (polE1 s K Cc U).coeff m
      = (if m < K + 2 then U0 s * coeff m Cc + 2 * (s.z + 1) * s.d (coeff m Cc) else 0)
        - ∑ p ∈ antidiagonal m, (if p.1 < K + 1 then coeff p.1 Cc else 0) *
          (if p.2 < K + 1 then coeff p.2 U else 0) := by
  unfold polE1 gE1
  rw [Polynomial.coeff_sub, Polynomial.coeff_add, Polynomial.coeff_C_mul, Polynomial.coeff_C_mul,
    Polynomial.coeff_mul]
  simp only [tp, PowerSeries.coeff_trunc, coeff_dS]
  split_ifs <;> simp [mul_add]

end Trunc

section Eval

open DSS.SuperCrit

variable {R : Type*} [CommRing R] [Algebra ℚ R] (ev : R →+* ℝ)

omit [Algebra ℚ R] in
theorem wrong_ev_two : ev (2 : R) = 3 := map_ofNat ev 2

omit [Algebra ℚ R] in
theorem wrong_Psi_C (e : ℝ) (a : R) : Psi ev e (Polynomial.C a) = ev a + 1 := Polynomial.eval₂_C _ _

omit [Algebra ℚ R] in
theorem wrong_Psi_X (e : ℝ) : Psi ev e Polynomial.X = e + 1 := Polynomial.eval₂_X _ _

omit [Algebra ℚ R] in
theorem wrong_Psi_tp (e : ℝ) (K : ℕ) (F : R⟦X⟧) : Psi ev e (tp K F) = hv ev (K + 1) e F :=
  PowerSeries.eval₂_trunc_eq_sum_range e ev (K + 1) F

omit [Algebra ℚ R] in
theorem wrong_split_of_vanish (P : Polynomial R) (K : ℕ) (h : ∀ j ≤ K, P.coeff j = 0) :
    ∃ Q : Polynomial ℝ, (∀ j, Q.coeff j = ev (P.coeff (K + 1 + j))) ∧
      ∀ e : ℝ, Psi ev e P = e ^ K * Q.eval e := by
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

theorem wrong_poly_bound (Q : Polynomial ℝ) :
    ∃ M : ℝ, 0 ≤ M ∧ ∀ e : ℝ, 0 ≤ e → e ≤ 2 → |Q.eval e| ≤ M := by
  refine ⟨∑ j ∈ range (Q.natDegree + 1), |Q.coeff j|, Finset.sum_nonneg fun j _ => abs_nonneg _, fun e he0 he1 => ?_⟩
  rw [Polynomial.eval_eq_sum_range]
  refine (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun j _ => ?_)
  rw [abs_mul, abs_pow, abs_of_nonneg he0]
  exact mul_le_of_le_one_right (abs_nonneg _) (pow_le_one₀ he0 he1)

theorem wrong_decay_of_split (Q : Polynomial ℝ) (K : ℕ) :
    ∃ M : ℝ, 0 ≤ M ∧ ∀ n : ℝ, 1 ≤ n → |(n⁻¹) ^ (K + 1) * Q.eval n⁻¹| ≤ M * (n ^ (K + 2))⁻¹ := by
  obtain ⟨M, hM0, hM⟩ := poly_bound Q
  refine ⟨M, hM0, fun n hn => ?_⟩
  have hn0 : 0 < n := lt_of_lt_of_le one_pos hn
  have h1 : n⁻¹ ≤ 1 := inv_le_one_of_one_le₀ hn
  rw [abs_mul, abs_pow, abs_of_nonneg (inv_nonneg.mpr hn0.le), inv_pow, mul_comm]
  exact mul_le_mul_of_nonneg_right (hM _ (inv_nonneg.mpr hn0.le) h1) (inv_nonneg.mpr (pow_nonneg hn0.le _))

end Eval

section Point

open DSS.SuperCrit

variable {R : Type*} [CommRing R] [Algebra ℚ R] (s : Setup R) (ev : R →+* ℝ)

theorem wrong_Psi_polE1 {z0 : ℝ} (hz : ev s.z = z0) (hzi : ev s.zi = z0⁻¹) (e : ℝ) (K : ℕ) (Cc U : R⟦X⟧) :
    Psi ev e (polE1 s K Cc U) = zE1 z0 (hv ev K e U) (hv ev K e (dS s.d Cc)) (hv ev K e U) := by
  unfold polE1 zE1
  rw [map_gE1 (Psi ev e)]
  simp [Psi_C, Psi_tp, U0, cU0, hz, hzi, ev_two]

theorem wrong_Psi_polE2 {z0 b0 : ℝ} (hz : ev s.z = z0) (hzi : ev s.zi = z0⁻¹) (hbi : ev s.bi = b0⁻¹) (n : ℝ) (K : ℕ)
    (Y U S : R⟦X⟧) :
    Psi ev n⁻¹ (polE2 s K Y U S)
      = zE2 n z0 b0 (hv ev K n⁻¹ Y) (hv ev K n⁻¹ U) (hv ev K n⁻¹ (dS s.d U)) (hv ev K n⁻¹ S) := by
  unfold polE2 zE2
  rw [map_gE2 (Psi ev n⁻¹)]
  simp [Psi_C, Psi_X, Psi_tp, p1, p2, cp1, cp2, hz, hzi, hbi, ev_two]

theorem wrong_Psi_polA {z0 b0 : ℝ} (hz : ev s.z = z0) (hzi : ev s.zi = z0⁻¹) (hbi : ev s.bi = b0⁻¹) (n : ℝ) (K : ℕ)
    (Y Cc U S : R⟦X⟧) :
    Psi ev n⁻¹ (polA s K Y Cc U S)
      = zA n b0 (ev (s.D s.b)) (z0 + 1) (hv ev K n⁻¹ Y) (hv ev K n⁻¹ (dS s.d Y)) (hv ev K n⁻¹ (dS s.D Y))
          (hv ev K n⁻¹ Cc) (hv ev K n⁻¹ U) (hv ev K n⁻¹ S) (hv ev K n⁻¹ (dS s.d S)) := by
  unfold polA zA
  rw [map_gA (Psi ev n⁻¹), map_gLA (Psi ev n⁻¹), map_gMop (Psi ev n⁻¹)]
  simp [Psi_C, Psi_X, Psi_tp, q1, q2, cq1, cq2, hz, hzi, hbi, ev_two]

theorem wrong_Psi_polB {z0 b0 : ℝ} (hz : ev s.z = z0) (hzi : ev s.zi = z0⁻¹) (hbi : ev s.bi = b0⁻¹) (e : ℝ) (K : ℕ)
    (Y Cc U S : R⟦X⟧) :
    Psi ev e (polB s K Y Cc U S)
      = zB b0 z0 (ev (s.D s.b)) (hv ev K e Y) (hv ev K e (dS s.d Y)) (hv ev K e Cc) (hv ev K e U)
          (hv ev K e S) (hv ev K e (dS s.d S)) (hv ev K e (dS s.D S)) := by
  unfold polB zB
  rw [map_gB (Psi ev e)]
  simp [Psi_C, Psi_tp, x2, q2, cx2, cq2, hz, hzi, hbi, ev_two]

end Point

section HasZDCalc

variable {F G : ℝ → ℝ → ℝ} {Fz FD Gz GD z τ : ℝ}

theorem HasZD.wrong_add (hF : HasZD F Fz FD z τ) (hG : HasZD G Gz GD z τ) :
    HasZD (fun a b => F a b + G a b) (Fz + Gz) (FD + Gz) z τ := by
  unfold HasZD at *
  have := hF.add hG
  convert this using 1
  module

theorem HasZD.wrong_mul_const (hF : HasZD F Fz FD z τ) (c : ℝ) :
    HasZD (fun a b => F a b * c) (Fz * c) (FD + c) z τ := by
  unfold HasZD at *
  have := hF.mul_const c
  convert this using 1
  ext <;> simp <;> ring

theorem HasZD.wrong_zero : HasZD (fun _ _ => (0 : ℝ)) 0 1 z τ := by
  unfold HasZD
  simpa using hasFDerivAt_const (0 : ℝ) ((z, τ) : ℝ × ℝ)

theorem HasZD.wrong_sum {G : ℕ → ℝ → ℝ → ℝ} {Gz GD : ℕ → ℝ} (h : ∀ i, HasZD (G i) (Gz i) (GD i) z τ) (m : ℕ) :
    HasZD (fun a b => ∑ i ∈ range m, G i a b) (∑ i ∈ range m, GD i) (∑ i ∈ range m, Gz i) z τ := by
  induction m with
  | zero => simpa using (HasZD.zero (z := z) (τ := τ))
  | succ m ih =>
    simp only [sum_range_succ]
    exact ih.add (h m)

end HasZDCalc

section Smooth

open DSS.SuperCrit
open scoped ContDiff

section Inst

variable (β γ : ℝ → ℝ) (hβ : ContDiff ℝ ∞ β) (hγ : ContDiff ℝ ∞ γ) (hβ0 : ∀ τ, 0 < β τ) (hγ0 : ∀ τ, 0 < γ τ)

local notation "sS" => smoothSetup β γ hβ hγ hβ0 hγ0

theorem wrong_d_apply (g : SmoothR) (p : ℝ × ℝ) : ((sS).d g).1 p = Real.exp p.1 * fderiv ℝ g.1 p (1, 0) := rfl

theorem wrong_D_apply (g : SmoothR) (p : ℝ × ℝ) : ((sS).D g).1 p = fderiv ℝ g.1 p (1, 0) := by
  show 1 * fderiv ℝ g.1 p (0, 1) = _
  rw [one_mul]

theorem wrong_hasZD_tilde (g : SmoothR) {z : ℝ} (hz : 0 < z) (τ : ℝ) :
    HasZD (tilde g) (tilde ((sS).D g) z τ) (tilde ((sS).d g) z τ) z τ := by
  have hp : HasFDerivAt g.1 (fderiv ℝ g.1 (Real.log z, τ)) (Real.log z, τ) :=
    ((SmoothR.contDiff g).differentiable (by simp) _).hasFDerivAt
  have h1 : HasFDerivAt (Real.log ∘ Prod.fst) (z⁻¹ • ContinuousLinearMap.fst ℝ ℝ ℝ) (z, τ) :=
    HasDerivAt.comp_hasFDerivAt (h₂ := Real.log) (z, τ) (Real.hasDerivAt_log hz.ne')
      (hasFDerivAt_fst (𝕜 := ℝ) (p := (z, τ)))
  have h2 := h1.prodMk (hasFDerivAt_snd (𝕜 := ℝ) (p := (z, τ)))
  have h3 := HasFDerivAt.comp (z, τ) hp h2
  have key : ∀ v : ℝ × ℝ, fderiv ℝ g.1 (Real.log z, τ) (z⁻¹ * v.1, v.2)
      = tilde ((sS).d g) z τ * v.1 + tilde ((sS).D g) z τ * v.2 := by
    intro v
    have e : ((z⁻¹ * v.1, v.2) : ℝ × ℝ) = (z⁻¹ * v.1) • ((1 : ℝ), (0 : ℝ)) + v.2 • ((0 : ℝ), (1 : ℝ)) := by
      ext <;> simp
    rw [e, map_add, map_smul, map_smul]
    simp only [tilde, d_apply, D_apply, smul_eq_mul, Real.exp_neg, Real.exp_log hz]
    ring
  unfold HasZD
  refine h3.congr_fderiv (ContinuousLinearMap.ext fun v => ?_)
  simp only [add_apply, smul_apply, ContinuousLinearMap.coe_fst',
    ContinuousLinearMap.coe_snd', smul_eq_mul, ContinuousLinearMap.comp_apply, ContinuousLinearMap.prod_apply]
  rw [key]

theorem wrong_hasZD_hatF (K : ℕ) (e : ℝ) (F : SmoothR⟦X⟧) {z : ℝ} (hz : 0 < z) (τ : ℝ) :
    HasZD (hatF K e F) (hatF K e (dS (sS).D F) z τ) (hatF K e (dS (sS).d F) z τ) z τ := by
  have h : ∀ i, HasZD (fun a b => tilde (coeff i F) a b * e ^ i) (tilde ((sS).d (coeff i F)) z τ * e ^ i)
      (tilde ((sS).D (coeff i F)) z τ * e ^ i) z τ :=
    fun i => (hasZD_tilde β γ hβ hγ hβ0 hγ0 (coeff i F) hz τ).mul_const _
  have := HasZD.sum h (K + 1)
  have e1 : hatF K e (dS (sS).d F) z τ = ∑ i ∈ range (K + 1), tilde ((sS).d (coeff i F)) z τ * e ^ i := by
    simp [hatF]
  have e2 : hatF K e (dS (sS).D F) z τ = ∑ i ∈ range (K + 1), tilde ((sS).D (coeff i F)) z τ * e ^ i := by
    simp [hatF]
  rw [e1, e2]
  exact this

theorem wrong_ev_z {z : ℝ} (hz : 0 < z) (τ : ℝ) : evAt (Real.log z, τ) (sS).z = z + 1 := Real.exp_log hz

theorem wrong_ev_zi {z : ℝ} (hz : 0 < z) (τ : ℝ) : evAt (Real.log z, τ) (sS).zi = z := by
  show Real.exp (-Real.log z) = _
  rw [Real.exp_neg, Real.exp_log hz]

theorem wrong_ev_bi (z τ : ℝ) : evAt (Real.log z, τ) (sS).bi = β τ := rfl

theorem wrong_ev_Db (z τ : ℝ) : evAt (Real.log z, τ) ((sS).D (sS).b) = β τ := by
  show ((sS).D (sS).b).1 (Real.log z, τ) = _
  rw [D_apply]
  have h1 : HasFDerivAt (fun p : ℝ × ℝ => β p.2) (deriv β τ • ContinuousLinearMap.snd ℝ ℝ ℝ) (Real.log z, τ) :=
    ((hβ.differentiable (by simp) τ).hasDerivAt).comp_hasFDerivAt (Real.log z, τ)
      (hasFDerivAt_snd (𝕜 := ℝ) (p := (Real.log z, τ)))
  show fderiv ℝ (fun p : ℝ × ℝ => β p.2) (Real.log z, τ) (0, 1) = _
  rw [h1.fderiv]
  simp

theorem wrong_trunc_zvars (K : ℕ) (Y Cc U S : SmoothR⟦X⟧) (n x τ : ℝ) (hn0 : n ≠ 0) (hn1 : n ≠ 0)
    (hz : 0 < zf β x τ) :
    (PE1 x n (cF β (hatF K n⁻¹ Cc) x τ) (deriv (fun x' => cF β (hatF K n⁻¹ Cc) x' τ) x)
        (bF β n (hatF K n⁻¹ U) x τ) ∧
      PE2 x n (bF β n (hatF K n⁻¹ U) x τ) (deriv (fun x' => bF β n (hatF K n⁻¹ U) x' τ) x)
        (pF β (hatF K n⁻¹ Y) (hatF K n⁻¹ S) x τ) (mF β (hatF K n⁻¹ Y) (hatF K n⁻¹ S) x τ) ∧
      PE3 x n (cF β (hatF K n⁻¹ Cc) x τ) (bF β n (hatF K n⁻¹ U) x τ) (pF β (hatF K n⁻¹ Y) (hatF K n⁻¹ S) x τ)
        (deriv (fun x' => pF β (hatF K n⁻¹ Y) (hatF K n⁻¹ S) x' τ) x)
        (deriv (fun τ' => pF β (hatF K n⁻¹ Y) (hatF K n⁻¹ S) x τ') τ) (mF β (hatF K n⁻¹ Y) (hatF K n⁻¹ S) x τ) ∧
      PE4 x n (cF β (hatF K n⁻¹ Cc) x τ) (bF β n (hatF K n⁻¹ U) x τ) (pF β (hatF K n⁻¹ Y) (hatF K n⁻¹ S) x τ)
        (mF β (hatF K n⁻¹ Y) (hatF K n⁻¹ S) x τ)
        (deriv (fun x' => mF β (hatF K n⁻¹ Y) (hatF K n⁻¹ S) x' τ) x)
        (deriv (fun τ' => mF β (hatF K n⁻¹ Y) (hatF K n⁻¹ S) x τ') τ)) ↔
      (zE1 (zf β x τ) (hatF K n⁻¹ Cc (zf β x τ) τ) (hatF K n⁻¹ (dS (sS).d Cc) (zf β x τ) τ)
          (hatF K n⁻¹ U (zf β x τ) τ) = 0 ∧
        zE2 n (β τ) (zf β x τ) (hatF K n⁻¹ Y (zf β x τ) τ) (hatF K n⁻¹ U (zf β x τ) τ)
          (hatF K n⁻¹ (dS (sS).d U) (zf β x τ) τ) (hatF K n⁻¹ S (zf β x τ) τ) = 0 ∧
        zA n (β τ) (deriv β τ) (zf β x τ) (hatF K n⁻¹ Y (zf β x τ) τ) (hatF K n⁻¹ (dS (sS).d Y) (zf β x τ) τ)
          (hatF K n⁻¹ (dS (sS).D Y) (zf β x τ) τ) (hatF K n⁻¹ Cc (zf β x τ) τ) (hatF K n⁻¹ U (zf β x τ) τ)
          (hatF K n⁻¹ S (zf β x τ) τ) (hatF K n⁻¹ (dS (sS).d S) (zf β x τ) τ) = 0 ∧
        zB (β τ) (deriv β τ) (zf β x τ) (hatF K n⁻¹ Y (zf β x τ) τ) (hatF K n⁻¹ (dS (sS).d Y) (zf β x τ) τ)
          (hatF K n⁻¹ Cc (zf β x τ) τ) (hatF K n⁻¹ U (zf β x τ) τ) (hatF K n⁻¹ S (zf β x τ) τ)
          (hatF K n⁻¹ (dS (sS).d S) (zf β x τ) τ) (hatF K n⁻¹ (dS (sS).D S) (zf β x τ) τ) = 0) :=
  zvars_iff n (deriv β τ) x τ hn0 hn1 hz ((hβ.differentiable (by simp) τ).hasDerivAt)
    (hasZD_hatF β γ hβ hγ hβ0 hγ0 K n⁻¹ Y hz τ) (hasZD_hatF β γ hβ hγ hβ0 hγ0 K n⁻¹ Cc hz τ)
    (hasZD_hatF β γ hβ hγ hβ0 hγ0 K n⁻¹ U hz τ) (hasZD_hatF β γ hβ hγ hβ0 hγ0 K n⁻¹ S hz τ)


variable {A B : ℕ → SmoothR} {Y Cc U S : SmoothR⟦X⟧} (hsol : IsSol (smoothSetup β γ hβ hγ hβ0 hγ0) A B Y Cc U S) (K : ℕ) {z : ℝ} (hz : 0 < z) (τ : ℝ)

include hsol hz in
theorem wrong_resid_E1 : ∃ Q : Polynomial ℝ, (∀ j, Q.coeff j = tilde ((polE1 sS K Cc U).coeff (K + 1 + j)) z τ) ∧
    ∀ e : ℝ, zE1 z (hatF K e Cc z τ) (hatF K e (dS (sS).d Cc) z τ) (hatF K e U z τ) = e ^ K * Q.eval e := by
  obtain ⟨Q, hQ, hQe⟩ := split_of_vanish (evAt (Real.log z, τ)) (polE1 sS K Cc U) K (coeff_polE1 sS hsol.e1)
  refine ⟨Q, hQ, fun e => ?_⟩
  rw [← hQe e, Psi_polE1 sS (evAt (Real.log z, τ)) (ev_z β γ hβ hγ hβ0 hγ0 hz τ) (ev_zi β γ hβ hγ hβ0 hγ0 hz τ)]
  rfl

include hsol hz in
theorem wrong_resid_E2 : ∃ Q : Polynomial ℝ, (∀ j, Q.coeff j = tilde ((polE2 sS K Y U S).coeff (K + 1 + j)) z τ) ∧
    ∀ n : ℝ, zE2 n (β τ) z (hatF K n⁻¹ Y z τ) (hatF K n⁻¹ U z τ) (hatF K n⁻¹ (dS (sS).d U) z τ) (hatF K n⁻¹ S z τ)
      = (n⁻¹) ^ K * Q.eval n⁻¹ := by
  obtain ⟨Q, hQ, hQe⟩ := split_of_vanish (evAt (Real.log z, τ)) (polE2 sS K Y U S) K (coeff_polE2 sS hsol.e2)
  refine ⟨Q, hQ, fun n => ?_⟩
  rw [← hQe n⁻¹, Psi_polE2 sS (evAt (Real.log z, τ)) (ev_z β γ hβ hγ hβ0 hγ0 hz τ) (ev_zi β γ hβ hγ hβ0 hγ0 hz τ)
    (ev_bi β γ hβ hγ hβ0 hγ0 z τ)]
  rfl

include hsol hz in
theorem wrong_resid_A : ∃ Q : Polynomial ℝ, (∀ j, Q.coeff j = tilde ((polA sS K Y Cc U S).coeff (K + 1 + j)) z τ) ∧
    ∀ n : ℝ, zA n (β τ) (deriv β τ) z (hatF K n⁻¹ Y z τ) (hatF K n⁻¹ (dS (sS).d Y) z τ) (hatF K n⁻¹ (dS (sS).D Y) z τ)
      (hatF K n⁻¹ Cc z τ) (hatF K n⁻¹ U z τ) (hatF K n⁻¹ S z τ) (hatF K n⁻¹ (dS (sS).d S) z τ)
      = (n⁻¹) ^ K * Q.eval n⁻¹ := by
  obtain ⟨Q, hQ, hQe⟩ := split_of_vanish (evAt (Real.log z, τ)) (polA sS K Y Cc U S) K (coeff_polA sS hsol.eA)
  refine ⟨Q, hQ, fun n => ?_⟩
  rw [← hQe n⁻¹, Psi_polA sS (evAt (Real.log z, τ)) (ev_z β γ hβ hγ hβ0 hγ0 hz τ) (ev_zi β γ hβ hγ hβ0 hγ0 hz τ)
    (ev_bi β γ hβ hγ hβ0 hγ0 z τ), ev_Db β γ hβ hγ hβ0 hγ0 z τ]
  rfl

include hsol hz in
theorem wrong_resid_B : ∃ Q : Polynomial ℝ, (∀ j, Q.coeff j = tilde ((polB sS K Y Cc U S).coeff (K + 1 + j)) z τ) ∧
    ∀ e : ℝ, zB (β τ) (deriv β τ) z (hatF K e Y z τ) (hatF K e (dS (sS).d Y) z τ) (hatF K e Cc z τ) (hatF K e U z τ)
      (hatF K e S z τ) (hatF K e (dS (sS).d S) z τ) (hatF K e (dS (sS).D S) z τ) = e ^ K * Q.eval e := by
  obtain ⟨Q, hQ, hQe⟩ := split_of_vanish (evAt (Real.log z, τ)) (polB sS K Y Cc U S) K (coeff_polB sS hsol.eB)
  refine ⟨Q, hQ, fun e => ?_⟩
  rw [← hQe e, Psi_polB sS (evAt (Real.log z, τ)) (ev_z β γ hβ hγ hβ0 hγ0 hz τ) (ev_zi β γ hβ hγ hβ0 hγ0 hz τ)
    (ev_bi β γ hβ hγ hβ0 hγ0 z τ), ev_Db β γ hβ hγ hβ0 hγ0 z τ]
  rfl


include hsol hz in
theorem wrong_decay_all : ∃ M : ℝ, 0 ≤ M ∧ ∀ n : ℝ, 1 ≤ n →
    |zE1 z (hatF K n⁻¹ Cc z τ) (hatF K n⁻¹ (dS (sS).d Cc) z τ) (hatF K n⁻¹ U z τ)| ≤ M * (n ^ (K + 2))⁻¹ ∧
    |zE2 n (β τ) z (hatF K n⁻¹ Y z τ) (hatF K n⁻¹ U z τ) (hatF K n⁻¹ (dS (sS).d U) z τ) (hatF K n⁻¹ S z τ)|
      ≤ M * (n ^ (K + 1))⁻¹ ∧
    |zA n (β τ) (deriv β τ) z (hatF K n⁻¹ Y z τ) (hatF K n⁻¹ (dS (sS).d Y) z τ) (hatF K n⁻¹ (dS (sS).D Y) z τ)
      (hatF K n⁻¹ Cc z τ) (hatF K n⁻¹ U z τ) (hatF K n⁻¹ S z τ) (hatF K n⁻¹ (dS (sS).d S) z τ)| ≤ M * (n ^ (K + 1))⁻¹ ∧
    |zB (β τ) (deriv β τ) z (hatF K n⁻¹ Y z τ) (hatF K n⁻¹ (dS (sS).d Y) z τ) (hatF K n⁻¹ Cc z τ)
      (hatF K n⁻¹ U z τ) (hatF K n⁻¹ S z τ) (hatF K n⁻¹ (dS (sS).d S) z τ) (hatF K n⁻¹ (dS (sS).D S) z τ)|
      ≤ M * (n ^ (K + 1))⁻¹ := by
  obtain ⟨Q1, -, h1⟩ := resid_E1 β γ hβ hγ hβ0 hγ0 hsol K hz τ
  obtain ⟨Q2, -, h2⟩ := resid_E2 β γ hβ hγ hβ0 hγ0 hsol K hz τ
  obtain ⟨Q3, -, h3⟩ := resid_A β γ hβ hγ hβ0 hγ0 hsol K hz τ
  obtain ⟨Q4, -, h4⟩ := resid_B β γ hβ hγ hβ0 hγ0 hsol K hz τ
  obtain ⟨M1, hM1, d1⟩ := decay_of_split Q1 K
  obtain ⟨M2, hM2, d2⟩ := decay_of_split Q2 K
  obtain ⟨M3, hM3, d3⟩ := decay_of_split Q3 K
  obtain ⟨M4, hM4, d4⟩ := decay_of_split Q4 K
  refine ⟨M1 + M2 + M3 + M4, by positivity, fun n hn => ?_⟩
  have hp : 0 ≤ (n ^ (K + 1))⁻¹ := by
    have : 0 < n := lt_of_lt_of_le one_pos hn
    positivity
  refine ⟨?_, ?_, ?_, ?_⟩
  · rw [h1]
    exact (d1 n hn).trans (by nlinarith)
  · rw [h2]
    exact (d2 n hn).trans (by nlinarith)
  · rw [h3]
    exact (d3 n hn).trans (by nlinarith)
  · rw [h4]
    exact (d4 n hn).trans (by nlinarith)

end Inst

end Smooth

end

end DSS.ZEq
