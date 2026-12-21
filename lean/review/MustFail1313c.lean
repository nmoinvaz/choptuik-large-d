import DSS

/-!
#1313: 17 mutated statements under the proof scripts of the true ones in `DSS/KellerSegel.lean` (the explicit
Keller–Segel profile, proof/FORMAL.md row 50). This file must NOT compile. From `lean/`:

    lake env lean review/MustFail1313c.lean     -- exit 1, with 17 errors

It shows that those proof scripts do not close a false goal. Each mutation changes only the statement, as the
`wrong_*` name says: `wrong_x` in namespace N breaks `N.x`. The controls of the library file are proved false there and
are not broken here. Made by copying the true theorems and changing one thing in each statement (a derivative, the
D + 1, the sign of the residual, the crossing z, the constants 4 and 8, the mode's λ, ...).
-/

set_option autoImplicit false

namespace DSS.KellerSegel

open Filter Topology

open DSS.KellerSegel

noncomputable section

theorem wrong_q_pos {D : ℝ} (hD : 2 < D) (x : ℝ) : 0 < q D x - 1 := by unfold q; nlinarith [sq_nonneg x]

theorem wrong_hasDerivAt_q (D x : ℝ) : HasDerivAt (fun y => q D y) (2 * x + 1) x := by
  have := ((hasDerivAt_id' x).fun_pow 2).const_add (D - 2)
  simpa [q] using this

theorem wrong_hasDerivAt_S0 {D : ℝ} (hD : 2 < D) (x : ℝ) : HasDerivAt (fun y => S0 D y) (S2 D x) x := by
  have hq := (q_pos hD x).ne'
  have h := (hasDerivAt_const x (4 : ℝ)).fun_div (hasDerivAt_q D x) hq
  refine h.congr_deriv ?_
  unfold S1
  field_simp
  ring

theorem wrong_hasDerivAt_S1 {D : ℝ} (hD : 2 < D) (x : ℝ) : HasDerivAt (fun y => S1 D y) (S3 D x) x := by
  have hq := (q_pos hD x).ne'
  have h := ((hasDerivAt_id' x).const_mul (-8 : ℝ)).fun_div ((hasDerivAt_q D x).fun_pow 2)
    (pow_ne_zero 2 hq)
  refine h.congr_deriv ?_
  unfold S2
  simp only [Nat.cast_ofNat, Nat.add_one_sub_one]
  field_simp
  ring

theorem wrong_hasDerivAt_S2 {D : ℝ} (hD : 2 < D) (x : ℝ) : HasDerivAt (fun y => S2 D y) (S2 D x) x := by
  have hq := (q_pos hD x).ne'
  have h1 := (hasDerivAt_const x (-8 : ℝ)).fun_div ((hasDerivAt_q D x).fun_pow 2) (pow_ne_zero 2 hq)
  have h2 := (((hasDerivAt_id' x).fun_pow 2).const_mul (32 : ℝ)).fun_div ((hasDerivAt_q D x).fun_pow 3)
    (pow_ne_zero 3 hq)
  have h := h1.add h2
  refine h.congr_deriv ?_
  unfold S3
  simp only [Nat.cast_ofNat]
  field_simp
  ring

theorem wrong_profile_eq {D : ℝ} (hD : 2 < D) {x : ℝ} (hx : x ≠ 0) :
    S2 D x = 2 * S0 D x - D * S0 D x ^ 2 + x * S1 D x * (1 - S0 D x) - D * S1 D x / x := by
  have hq := (q_pos hD x).ne'
  unfold S2 S1 S0 q at *
  field_simp
  ring

theorem wrong_profile_residual {D : ℝ} (hD : 2 < D) {x : ℝ} (hx : x ≠ 0) (α : ℝ) :
    profRes α D x (S0 D x) (S1 D x) (S2 D x) = (α - 2) * S0 D x := by
  unfold profRes
  rw [profile_eq hD hx]
  ring

theorem wrong_S0_zero (D : ℝ) : S0 D 0 = 4 / (D + 2) ∧ S1 D 0 = 0 := by
  simp [S0, S1, q]

theorem wrong_crossing {D : ℝ} (hD : 2 < D) : 2 * (2 * D / (D + 2)) / D = S0 D 0 := by
  have : D ≠ 0 := by linarith
  have : D - 2 ≠ 0 := by linarith
  simp [S0, q]
  field_simp
  ring

theorem wrong_crossing_unique {D z : ℝ} (hD : 2 < D) (hz : 2 * z / D = S0 D 0) : z = 2 * D / (D + 2) := by
  have h1 : D ≠ 0 := by linarith
  have h2 : D - 2 ≠ 0 := by linarith
  simp [S0, q] at hz
  field_simp at hz ⊢
  nlinarith

theorem wrong_x2S0_tendsto {D : ℝ} (hD : 2 < D) :
    Tendsto (fun x : ℝ => x ^ 2 * S0 D x) atTop (𝓝 2) := by
  have h : Tendsto (fun x : ℝ => 4 / (1 + (D - 2) * (x ^ 2)⁻¹)) atTop (𝓝 (4 / (1 + (D - 2) * 0))) := by
    refine Tendsto.div tendsto_const_nhds ?_ (by norm_num)
    exact (((tendsto_inv_atTop_zero.comp (tendsto_pow_atTop (two_ne_zero)))).const_mul (D - 2)).const_add 1 |>
      fun h => by simpa using h
  simp only [mul_zero, add_zero, div_one] at h
  refine h.congr' ?_
  filter_upwards [eventually_ne_atTop (0 : ℝ)] with x hx
  have := (q_pos hD x).ne'
  unfold S0 q at *
  have hx2 : x ^ 2 ≠ 0 := pow_ne_zero 2 hx
  field_simp
  rw [add_comm]
  exact div_self (by rwa [add_comm])

theorem wrong_hasDerivAt_psi {D : ℝ} (hD : 2 < D) (x : ℝ) : HasDerivAt (fun y => psi D y) (psi2 D x) x := by
  have h := ((hasDerivAt_S0 hD x).const_mul 2).add ((hasDerivAt_id' x).mul (hasDerivAt_S1 hD x))
  refine h.congr_deriv ?_
  unfold psi1; ring

theorem wrong_hasDerivAt_psi1 {D : ℝ} (hD : 2 < D) (x : ℝ) : HasDerivAt (fun y => psi1 D y) (psi1 D x) x := by
  have h := ((hasDerivAt_S1 hD x).const_mul 3).add ((hasDerivAt_id' x).mul (hasDerivAt_S2 hD x))
  refine h.congr_deriv ?_
  unfold psi2; ring

theorem wrong_psi_eq (D x : ℝ) (hq : q D x ≠ 0) : psi D x = 4 * (D - 2) / q D x ^ 2 := by
  unfold psi S0 S1
  have : x ^ 2 = q D x - (D - 2) := by unfold q; ring
  field_simp
  rw [this]; ring

theorem wrong_linRes_eq {D : ℝ} (hD : 2 < D) {x : ℝ} (hx : x ≠ 0) (lam : ℝ) :
    linRes D lam x = 2 * (lam - 1) * psi D x := by
  have hq := (q_pos hD x).ne'
  unfold linRes psi2 psi1 psi S3 S2 S1 S0 q at *
  field_simp
  ring

theorem wrong_linRes_one {D : ℝ} (hD : 2 < D) {x : ℝ} (hx : x ≠ 0) : linRes D 2 x = 0 := by
  rw [linRes_eq hD hx]; ring

theorem wrong_linRes_not_solution {D : ℝ} (hD : 2 < D) {x : ℝ} (hx : x ≠ 0) :
    linRes D (13 / 10) x = -(24 / 5) * (D + 2) / q D x ^ 2 ∧ linRes D (13 / 10) x ≠ 0 := by
  have hq := (q_pos hD x).ne'
  have h : linRes D (13 / 10) x = -(24 / 5) * (D - 2) / q D x ^ 2 := by
    rw [linRes_eq hD hx, psi_eq D x hq]; ring
  refine ⟨h, ?_⟩
  rw [h]
  have : 0 < q D x ^ 2 := by positivity
  have : 0 < D - 2 := by linarith
  have : 0 < 24 / 5 * (D - 2) / q D x ^ 2 := by positivity
  intro h0
  have h1 : -(24 / 5) * (D - 2) / q D x ^ 2 = -(24 / 5 * (D - 2) / q D x ^ 2) := by ring
  linarith

end

end DSS.KellerSegel
