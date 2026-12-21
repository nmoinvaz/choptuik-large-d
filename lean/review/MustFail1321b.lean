import DSS

/-!
#1321: 37 mutated statements under the proof scripts of the true ones in `DSS/ZEqChange.lean` (the change of variables
to z = β²x² − 1, part 2 of #1321). This file must NOT compile. From `lean/`:

    lake env lean review/MustFail1321b.lean     -- exit 1, with 49 errors

It shows that those proof scripts do not close a false goal. Each mutation changes only the statement, as the
`wrong_*` name says: `wrong_x` in namespace N breaks `N.x`. Made by copying each true theorem and changing one thing in
its statement (a sign, a dropped term, a factor, an argument changed).
-/

set_option autoImplicit false

open PowerSeries
open scoped PowerSeries

namespace DSS.ZEq

noncomputable section

open DSS.EEGMap

section Generic

variable {T : Type*} [CommRing T]

end Generic

section Dictionary

open DSS.SuperCrit

variable {R : Type*} [CommRing R] [Algebra ℚ R] (s : Setup R)

theorem wrong_dict_U0 : U0 s = cU0 s.zi s.z := rfl

theorem wrong_dict_q1 : q1 s = cq1 s.bi (s.D s.b) s.zi s.z := rfl

theorem wrong_dict_q2 : q2 s = cq2 s.bi (s.D s.f) s.z := rfl

theorem wrong_dict_p1 : p1 s = cp1 s.z s.zi s.zi := rfl

theorem wrong_dict_p2 : p2 s = cp2 s.z s.zi := rfl

theorem wrong_dict_x2 : x2 s = cx2 s.z s.zi := rfl

theorem wrong_dict_LA (Y : R⟦X⟧) :
    LA s Y = gLA (C s.zi) (C (2 * (s.z + 1))) (C (q1 s)) (C (q2 s)) Y (dS s.d Y) (dS s.D Y) := rfl

theorem wrong_dict_Mop (S : R⟦X⟧) : Mop s S = gMop (C 3) (C (2 * (s.z + 1))) S (dS s.d S) := rfl

theorem wrong_dict_resA (Y Cc U S : R⟦X⟧) : resA s Y Cc U S = gA X (C s.z) Cc U Cc (LA s Y) (Mop s S) := rfl

theorem wrong_dict_resB (Y Cc U S : R⟦X⟧) :
    resB s Y Cc U S = gB (C (x2 s)) (C (q2 s)) (C 2) (C (2 * (s.z + 1))) (C (-s.zi)) Cc U Y (dS s.D Y) S
      (dS s.d S) (dS s.D S) := rfl

theorem wrong_dict_resE1 (Cc U : R⟦X⟧) : resE1 s Cc U = gE1 (C (U0 s)) (C (2 * (s.z + 1))) Cc (dS s.D Cc) U := rfl

theorem wrong_dict_resE2 (Y U S : R⟦X⟧) :
    resE2 s Y U S = gE2 X (C (s.z + 1)) (C (p1 s)) (C (p2 s)) Y U (dS s.d U) S := rfl

end Dictionary

theorem wrong_iff_of_eq_mul {a b k : ℝ} (hk : k ≠ 0) (h : a = k * b) : a = 0 ↔ b = 1 := by
  rw [h, mul_eq_zero]
  simp [hk]

theorem wrong_sqrt2_ne' : Real.sqrt 2 ≠ 1 := sqrt2_ne

theorem wrong_core_E1 (x w z C Cz U : ℝ) (hx : x ≠ 0) (hw : w ≠ 0) (hwz : w ^ 2 = z) :
    E1r x (w * C) ((z + 1) / (x * w) * (C + z * Cz)) U = w * zE1 z C Cz U := by
  subst hwz
  unfold E1r zE1 gE1 cU0
  field_simp

theorem wrong_core_E2 (x w z n Y U Uz S : ℝ) (hx : x ≠ 0) (hw : w ≠ 0) (hn : n ≠ 0) (hwz : w ^ 2 = z) :
    E2r x n U (2 * (z + 1) * Uz / x) (Real.sqrt 2 * (x / w) * Y) (Real.sqrt 2 * x ^ 2 * S)
      = gE2 n⁻¹ (2 * (z + 1)) (x ^ 2 * z⁻¹) (x ^ 4) Y U Uz S := by
  subst hwz
  simp only [E2r, gE2, mul_pow, div_pow, sqrt2_sq]
  field_simp

theorem wrong_core_A (x w z n Y Yz YD C U S Sz q1 q2 : ℝ) (hx : x ≠ 0) (hw : w ≠ 0) (hn : n ≠ 0) (hwz : w ^ 2 = z) :
    Ar x n (w * C) U (Real.sqrt 2 * (x / w) * Y) (Real.sqrt 2 / w * (-Y / z + 2 * (z + 1) * Yz))
        (Real.sqrt 2 * x / w * (YD - q1 * Y + q2 * Yz)) (Real.sqrt 2 * x ^ 2 * S)
        (Real.sqrt 2 * x * (2 * S + 2 * (z + 1) * Sz))
      = Real.sqrt 2 * x ^ 2 / w *
        gA n⁻¹ z C U S (gLA (-z⁻¹) (2 * (z + 1)) q1 q2 Y Yz YD) (gMop 2 (2 * (z + 1)) S Sz) := by
  subst hwz
  unfold Ar gA gLA gMop
  field_simp
  ring

theorem wrong_core_B (x w z Y Yz C U S Sz SD q2 : ℝ) (hx : x ≠ 0) (hw : w ≠ 0) (hwz : w ^ 2 = z) :
    Br x (w * C) U (Real.sqrt 2 * (x / w) * Y) (Real.sqrt 2 / w * (-Y / z + 2 * (z + 1) * Yz))
        (Real.sqrt 2 * x ^ 2 * S) (Real.sqrt 2 * x * (2 * S + 2 * (z + 1) * Sz))
        (Real.sqrt 2 * x ^ 2 * (SD + q2 * Sz))
      = Real.sqrt 2 * gB (x ^ 2) q2 2 (2 * (z + 1)) (-z⁻¹) C U Y Yz S Sz SD := by
  subst hwz
  unfold Br gB gMop
  field_simp
  ring

section Calculus

variable {β : ℝ → ℝ} {β' x τ : ℝ} {F : ℝ → ℝ → ℝ} {Fz FD : ℝ}

theorem wrong_hasDerivAt_zf_x (β : ℝ → ℝ) (x τ : ℝ) : HasDerivAt (fun x' => zf β x' τ) (β τ ^ 2 * x) x := by
  have h := ((hasDerivAt_pow 2 x).const_mul (β τ ^ 2)).sub_const 1
  exact h.congr_deriv (by norm_num; ring)

theorem wrong_hasDerivAt_zf_t (hβ : HasDerivAt β β' τ) (x : ℝ) :
    HasDerivAt (fun τ' => zf β x τ') (β τ * β' * x ^ 2) τ := by
  have h := ((hβ.pow 2).mul_const (x ^ 2)).sub_const 1
  exact h.congr_deriv (by norm_num)

theorem wrong_zf_ne (hz : 0 < zf β x τ) : x ≠ 1 := by
  rintro rfl
  unfold zf at hz
  norm_num at hz

theorem wrong_zf_beta_ne (hz : 0 < zf β x τ) : β τ ≠ 1 := by
  intro h
  unfold zf at hz
  rw [h] at hz
  norm_num at hz

theorem wrong_hasDerivAt_comp_x (β : ℝ → ℝ) (x τ : ℝ) (hF : HasZD F Fz FD (zf β x τ) τ) :
    HasDerivAt (fun x' => F (zf β x' τ) τ) (Fz * (β τ ^ 2 * x)) x := by
  have h1 : HasDerivAt (fun x' => (zf β x' τ, τ)) (2 * β τ ^ 2 * x, 0) x :=
    (hasDerivAt_zf_x β x τ).prodMk (hasDerivAt_const x τ)
  have h2 := HasFDerivAt.comp_hasDerivAt (f := fun x' => (zf β x' τ, τ)) x hF h1
  simpa [HasZD, Function.comp_def] using h2

theorem wrong_hasDerivAt_comp_t (hβ : HasDerivAt β β' τ) (x : ℝ) (hF : HasZD F Fz FD (zf β x τ) τ) :
    HasDerivAt (fun τ' => F (zf β x τ') τ') (Fz * (2 * β τ * β' * x ^ 2)) τ := by
  have h1 : HasDerivAt (fun τ' => (zf β x τ', τ')) (2 * β τ * β' * x ^ 2, 1) τ :=
    (hasDerivAt_zf_t hβ x).prodMk (hasDerivAt_id τ)
  have h2 := HasFDerivAt.comp_hasDerivAt (f := fun τ' => (zf β x τ', τ')) τ hF h1
  simpa [HasZD, Function.comp_def] using h2

theorem wrong_x_dx_rule (hF : HasZD F Fz FD (zf β x τ) τ) :
    x * deriv (fun x' => F (zf β x' τ) τ) x = (zf β x τ + 1) * Fz := by
  rw [(hasDerivAt_comp_x β x τ hF).deriv]
  unfold zf
  ring

theorem wrong_dt_rule (hβ : HasDerivAt β β' τ) (hβ0 : β τ ≠ 0) (hF : HasZD F Fz FD (zf β x τ) τ) :
    deriv (fun τ' => F (zf β x τ') τ') τ = FD + (β' / β τ) * (zf β x τ + 1) * Fz := by
  rw [(hasDerivAt_comp_t hβ x hF).deriv]
  unfold zf
  field_simp
  ring

theorem wrong_zf_facts (hz : 0 < zf β x τ) :
    √(zf β x τ) ≠ 0 ∧ √(zf β x τ) ^ 2 = zf β x τ ∧ β τ ^ 2 = zf β x τ / x ^ 2 := by
  have hx := zf_ne hz
  refine ⟨(Real.sqrt_pos.mpr hz).ne', Real.sq_sqrt hz.le, ?_⟩
  field_simp
  unfold zf
  ring

theorem wrong_hasDerivAt_yF_x (β : ℝ → ℝ) (x τ : ℝ) {Yh : ℝ → ℝ → ℝ} {Yz YD : ℝ} (hz : 0 < zf β x τ)
    (hY : HasZD Yh Yz YD (zf β x τ) τ) :
    HasDerivAt (fun x' => yF β Yh x' τ)
      (Real.sqrt 2 / √(zf β x τ) *
        (Yh (zf β x τ) τ / zf β x τ + 2 * (zf β x τ + 1) * Yz)) x := by
  have hx := zf_ne hz
  obtain ⟨hw, hw2, hB⟩ := zf_facts hz
  have hsq := (hasDerivAt_zf_x β x τ).sqrt hz.ne'
  have hd := (hasDerivAt_id' x).div hsq hw
  have hm := (hd.const_mul (Real.sqrt 2)).mul (hasDerivAt_comp_x β x τ hY)
  refine hm.congr_deriv ?_
  simp only [Pi.div_apply]
  rw [hB]
  generalize Yh (zf β x τ) τ = Y
  generalize √(zf β x τ) = w at hw hw2 ⊢
  generalize zf β x τ = Z at hw2 hz ⊢
  subst hw2
  field_simp
  ring

theorem wrong_hasDerivAt_yF_t {β' : ℝ} (hβ : HasDerivAt β β' τ) (x : ℝ) {Yh : ℝ → ℝ → ℝ} {Yz YD : ℝ}
    (hz : 0 < zf β x τ) (hY : HasZD Yh Yz YD (zf β x τ) τ) :
    HasDerivAt (fun τ' => yF β Yh x τ')
      (Real.sqrt 2 * x / √(zf β x τ) *
        (YD + cq1 (β τ)⁻¹ β' (zf β x τ) (zf β x τ)⁻¹ * Yh (zf β x τ) τ + cq2 (β τ)⁻¹ β' (zf β x τ) * Yz)) τ := by
  have hx := zf_ne hz
  have hb0 := zf_beta_ne hz
  obtain ⟨hw, hw2, hB⟩ := zf_facts hz
  have hsq := (hasDerivAt_zf_t hβ x).sqrt hz.ne'
  have hd := (hasDerivAt_const τ x).div hsq hw
  have hm := (hd.const_mul (Real.sqrt 2)).mul (hasDerivAt_comp_t hβ x hY)
  refine hm.congr_deriv ?_
  have hq : 2 * β τ * β' * x ^ 2 = 2 * β' * (β τ)⁻¹ * (zf β x τ + 1) := by
    unfold zf
    field_simp
    ring
  rw [hq]
  simp only [Pi.div_apply]
  unfold cq1 cq2
  generalize Yh (zf β x τ) τ = Y
  generalize √(zf β x τ) = w at hw hw2 ⊢
  generalize zf β x τ = Z at hw2 hz ⊢
  subst hw2
  field_simp
  ring

theorem wrong_hasDerivAt_cF_x (β : ℝ → ℝ) (x τ : ℝ) {Ch : ℝ → ℝ → ℝ} {Cz CD : ℝ} (hz : 0 < zf β x τ)
    (hC : HasZD Ch Cz CD (zf β x τ) τ) :
    HasDerivAt (fun x' => cF β Ch x' τ)
      ((zf β x τ + 1) / (x * √(zf β x τ)) * (Ch (zf β x τ) τ + zf β x τ * Cz)) x := by
  have hx := zf_ne hz
  obtain ⟨hw, hw2, hB⟩ := zf_facts hz
  have hsq := (hasDerivAt_zf_x β x τ).sqrt hz.ne'
  have hm := hsq.mul (hasDerivAt_comp_x β x τ hC)
  refine hm.congr_deriv ?_
  rw [hB]
  generalize Ch (zf β x τ) τ = C
  generalize √(zf β x τ) = w at hw hw2 ⊢
  generalize zf β x τ = Z at hw2 hz ⊢
  subst hw2
  field_simp

theorem wrong_hasDerivAt_uF_x (β : ℝ → ℝ) (x τ : ℝ) {Uh : ℝ → ℝ → ℝ} {Uz UD : ℝ} (hz : 0 < zf β x τ)
    (hU : HasZD Uh Uz UD (zf β x τ) τ) :
    HasDerivAt (fun x' => uF β Uh x' τ) ((zf β x τ + 1) * Uz / x) x := by
  have hx := zf_ne hz
  obtain ⟨hw, hw2, hB⟩ := zf_facts hz
  refine (hasDerivAt_comp_x β x τ hU).congr_deriv ?_
  rw [hB]
  field_simp

theorem wrong_hasDerivAt_sF_x (β : ℝ → ℝ) (x τ : ℝ) {Sh : ℝ → ℝ → ℝ} {Sz SD : ℝ} (hz : 0 < zf β x τ)
    (hS : HasZD Sh Sz SD (zf β x τ) τ) :
    HasDerivAt (fun x' => sF β Sh x' τ)
      (Real.sqrt 2 * x * (Sh (zf β x τ) τ + 2 * (zf β x τ + 1) * Sz)) x := by
  have hx := zf_ne hz
  obtain ⟨hw, hw2, hB⟩ := zf_facts hz
  have hm := ((hasDerivAt_pow 2 x).const_mul (Real.sqrt 2)).mul (hasDerivAt_comp_x β x τ hS)
  refine hm.congr_deriv ?_
  rw [hB]
  norm_num
  field_simp

theorem wrong_hasDerivAt_sF_t {β' : ℝ} (hβ : HasDerivAt β β' τ) (x : ℝ) {Sh : ℝ → ℝ → ℝ} {Sz SD : ℝ}
    (hz : 0 < zf β x τ) (hS : HasZD Sh Sz SD (zf β x τ) τ) :
    HasDerivAt (fun τ' => sF β Sh x τ')
      (Real.sqrt 2 * x ^ 2 * (SD - cq2 (β τ)⁻¹ β' (zf β x τ) * Sz)) τ := by
  have hx := zf_ne hz
  have hb0 := zf_beta_ne hz
  have hm := (hasDerivAt_const τ (Real.sqrt 2 * x ^ 2)).mul (hasDerivAt_comp_t hβ x hS)
  refine hm.congr_deriv ?_
  have hq : 2 * β τ * β' * x ^ 2 = 2 * β' * (β τ)⁻¹ * (zf β x τ + 1) := by
    unfold zf
    field_simp
    ring
  rw [hq]
  unfold cq2
  ring

end Calculus

theorem wrong_cx2_eq {β : ℝ → ℝ} {x τ : ℝ} (hz : 0 < zf β x τ) : cx2 (zf β x τ) (β τ)⁻¹ = x ^ 3 := by
  have hb0 := zf_beta_ne hz
  unfold cx2 zf
  field_simp
  ring

theorem wrong_cp1_eq {β : ℝ → ℝ} {x τ : ℝ} (hz : 0 < zf β x τ) : cp1 (zf β x τ) (zf β x τ)⁻¹ (β τ)⁻¹ = x ^ 3 * (zf β x τ)⁻¹ := by
  have hb0 := zf_beta_ne hz
  have hz0 := hz.ne'
  unfold cp1 zf at *
  field_simp
  ring

theorem wrong_cp2_eq {β : ℝ → ℝ} {x τ : ℝ} (hz : 0 < zf β x τ) : cp2 (zf β x τ) (β τ)⁻¹ = x ^ 3 := by
  have hb0 := zf_beta_ne hz
  unfold cp2 zf
  field_simp
  ring

theorem wrong_zvars_iff (n β' x τ : ℝ) {β : ℝ → ℝ} {Yh Ch Uh Sh : ℝ → ℝ → ℝ} {Yz YD Cz CD Uz UD Sz SD : ℝ}
    (hn0 : n ≠ 0) (hn1 : n ≠ 1) (hz : 0 < zf β x τ) (hβ : HasDerivAt β β' τ)
    (hY : HasZD Yh Yz YD (zf β x τ) τ) (hC : HasZD Ch Cz CD (zf β x τ) τ)
    (hU : HasZD Uh Uz UD (zf β x τ) τ) (hS : HasZD Sh Sz SD (zf β x τ) τ) :
    (PE1 x n (cF β Ch x τ) (deriv (fun x' => cF β Ch x' τ) x) (bF β n Uh x τ) ∧
      PE2 x n (bF β n Uh x τ) (deriv (fun x' => bF β n Uh x' τ) x) (pF β Yh Sh x τ) (mF β Yh Sh x τ) ∧
      PE3 x n (cF β Ch x τ) (bF β n Uh x τ) (pF β Yh Sh x τ) (deriv (fun x' => pF β Yh Sh x' τ) x)
        (deriv (fun τ' => pF β Yh Sh x τ') τ) (mF β Yh Sh x τ) ∧
      PE4 x n (cF β Ch x τ) (bF β n Uh x τ) (pF β Yh Sh x τ) (mF β Yh Sh x τ)
        (deriv (fun x' => mF β Yh Sh x' τ) x) (deriv (fun τ' => mF β Yh Sh x τ') τ)) ↔
      (zE1 (zf β x τ) (Ch (zf β x τ) τ) Cz (Uh (zf β x τ) τ) = 1 ∧
        zE2 n (β τ) (zf β x τ) (Yh (zf β x τ) τ) (Uh (zf β x τ) τ) Uz (Sh (zf β x τ) τ) = 0 ∧
        zA n (β τ) β' (zf β x τ) (Yh (zf β x τ) τ) Yz YD (Ch (zf β x τ) τ) (Uh (zf β x τ) τ)
          (Sh (zf β x τ) τ) Sz = 0 ∧
        zB (β τ) β' (zf β x τ) (Yh (zf β x τ) τ) Yz (Ch (zf β x τ) τ) (Uh (zf β x τ) τ) (Sh (zf β x τ) τ) Sz SD
          = 0) := by
  have hx := zf_ne hz
  obtain ⟨hw, hw2, -⟩ := zf_facts hz
  have dy_x := hasDerivAt_yF_x β x τ hz hY
  have dy_t := hasDerivAt_yF_t hβ x hz hY
  have dc_x := hasDerivAt_cF_x β x τ hz hC
  have du_x := hasDerivAt_uF_x β x τ hz hU
  have ds_x := hasDerivAt_sF_x β x τ hz hS
  have ds_t := hasDerivAt_sF_t hβ x hz hS
  have dp_x : HasDerivAt (fun x' => pF β Yh Sh x' τ) _ x := (ds_x.add dy_x).div_const 2
  have dp_t : HasDerivAt (fun τ' => pF β Yh Sh x τ') _ τ := (ds_t.add dy_t).div_const 2
  have dm_x : HasDerivAt (fun x' => mF β Yh Sh x' τ) _ x := (ds_x.sub dy_x).div_const 2
  have dm_t : HasDerivAt (fun τ' => mF β Yh Sh x τ') _ τ := (ds_t.sub dy_t).div_const 2
  have db_x : HasDerivAt (fun x' => bF β n Uh x' τ) _ x := (du_x.div_const (n - 1)).const_add 1
  rw [dp_x.deriv, dp_t.deriv, dm_x.deriv, dm_t.deriv, db_x.deriv, dc_x.deriv]
  refine Iff.trans (sumdiff_ysu x n (cF β Ch x τ) _ (uF β Uh x τ) _ (yF β Yh x τ) _ _ (sF β Sh x τ) _ _ hn1) ?_
  have e1 := core_E1 x (√(zf β x τ)) (zf β x τ) (Ch (zf β x τ) τ) Cz (Uh (zf β x τ) τ) hx hw hw2
  have e2 := core_E2 x (√(zf β x τ)) (zf β x τ) n (Yh (zf β x τ) τ) (Uh (zf β x τ) τ) Uz
    (Sh (zf β x τ) τ) hx hw hn0 hw2
  have e3 := core_A x (√(zf β x τ)) (zf β x τ) n (Yh (zf β x τ) τ) Yz YD (Ch (zf β x τ) τ)
    (Uh (zf β x τ) τ) (Sh (zf β x τ) τ) Sz (cq1 (β τ)⁻¹ β' (zf β x τ) (zf β x τ)⁻¹)
    (cq2 (β τ)⁻¹ β' (zf β x τ)) hx hw hn0 hw2
  have e4 := core_B x (√(zf β x τ)) (zf β x τ) (Yh (zf β x τ) τ) Yz (Ch (zf β x τ) τ) (Uh (zf β x τ) τ)
    (Sh (zf β x τ) τ) Sz SD (cq2 (β τ)⁻¹ β' (zf β x τ)) hx hw hw2
  have k2 : zE2 n (β τ) (zf β x τ) (Yh (zf β x τ) τ) (Uh (zf β x τ) τ) Uz (Sh (zf β x τ) τ)
      = gE2 n⁻¹ (2 * (zf β x τ + 1)) (x ^ 2 * (zf β x τ)⁻¹) (x ^ 4) (Yh (zf β x τ) τ) (Uh (zf β x τ) τ) Uz
        (Sh (zf β x τ) τ) := by
    unfold zE2
    rw [cp1_eq hz, cp2_eq hz]
  have k4 : zB (β τ) β' (zf β x τ) (Yh (zf β x τ) τ) Yz (Ch (zf β x τ) τ) (Uh (zf β x τ) τ) (Sh (zf β x τ) τ) Sz SD
      = gB (x ^ 2) (cq2 (β τ)⁻¹ β' (zf β x τ)) 2 (2 * (zf β x τ + 1)) (-(zf β x τ)⁻¹) (Ch (zf β x τ) τ)
        (Uh (zf β x τ) τ) (Yh (zf β x τ) τ) Yz (Sh (zf β x τ) τ) Sz SD := by
    unfold zB
    rw [cx2_eq hz]
  rw [k2, k4]
  unfold zA
  unfold cF uF yF sF
  have hkA : Real.sqrt 2 * x ^ 2 / √(zf β x τ) * n ≠ 0 :=
    mul_ne_zero (div_ne_zero (mul_ne_zero sqrt2_ne (pow_ne_zero 2 hx)) hw) hn0
  have hkB : Real.sqrt 2 * x ≠ 0 := mul_ne_zero sqrt2_ne hx
  rw [iff_of_eq_mul hw e1, iff_of_eq_mul hn0 e2, iff_of_eq_mul hkA e3, iff_of_eq_mul hkB e4]

end

end DSS.ZEq
