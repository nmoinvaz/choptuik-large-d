import DSS

/-!
#1135: 14 mutated statements under the proof scripts of the true ones in `DSS/LemmaB50.lean` (row 12 of
proof/FORMAL.md, Lemma B5.0 of proof/C_selection.md §9; the controls are not copied). This file must NOT compile.
From `lean/`:

    lake env lean review/MustFail1135m.lean      -- exit 1, with 15 errors (a script can fail at several steps)

It shows that those proof scripts do not close a false goal. Each mutated statement is false at the point its
docstring names. Made by the scratch script `mkmustfail1135m.py`, which copies each true theorem and lemma and
changes only its statement; the sections repeat the module's `variable` lines.
-/

noncomputable section

namespace DSS.LemmaB50

section Jets

variable {ν : ℝ} (ξ ω : ℝ) (J : Jet)

/-- −ν²cη in place of +ν²cη: false at ν = 1, c = η = 1 and every other jet 0, −1 + 1 against −1 − 1. -/
theorem wrong_eq_c (hν : ν ≠ 0) :
    Rc (xo ν ξ) (no ν) J.c (cxo ν J) (bo ν J) = Ic ξ J - ν ^ 2 * Q1c J := by
  simp only [Rc, xo, no, cxo, bo, Ic, Q1c]
  field_simp
  ring

/-- ν² in place of ν⁴: false at ν = 2, η = 1 and every other jet 0, where 𝓠₂ = −1, −16 against −4. -/
theorem wrong_eq_b (hν : ν ≠ 0) :
    Rb (xo ν ξ) (no ν) (bo ν J) (bxo ν J) (po ν J) (mo ν J) = Ib J + ν ^ 2 * Q1b ξ J + ν ^ 2 * Q2b J := by
  simp only [Rb, xo, no, bo, bxo, po, mo, Ib, Q1b, Q2b]
  field_simp
  ring

/-- ν² in place of ν⁴: false at ν = 2, c = η = σ = 1 and every other jet 0, where 𝓠₂ = 1, 16 against 4. -/
theorem wrong_eq_y (hν : ν ≠ 0) :
    ν * (Rp (xo ν ξ) (no ν) ω J.c (bo ν J) (po ν J) (pxo ν J) (pθo ν J) (mo ν J) -
      Rm (xo ν ξ) (no ν) ω J.c (bo ν J) (mo ν J) (mxo ν J) (mθo ν J) (po ν J)) =
      Iy ξ ω J + ν ^ 2 * Q1y ξ J + ν ^ 2 * Q2y J := by
  simp only [Rp, Rm, xo, no, bo, po, mo, pxo, mxo, pθo, mθo, Iy, Q1y, Q2y]
  field_simp
  ring

/-- ν in place of ν²: false at ν = 2, c = η = y = 1 and every other jet 0, where 𝓠₁ = 1, 4 against 2. -/
theorem wrong_eq_s (hν : ν ≠ 0) :
    Rp (xo ν ξ) (no ν) ω J.c (bo ν J) (po ν J) (pxo ν J) (pθo ν J) (mo ν J) +
      Rm (xo ν ξ) (no ν) ω J.c (bo ν J) (mo ν J) (mxo ν J) (mθo ν J) (po ν J) =
      Is ξ ω J + ν * Q1s J := by
  simp only [Rp, Rm, xo, no, bo, po, mo, pxo, mxo, pθo, mθo, Is, Q1s]
  field_simp
  ring

/-- n = 1/n: false at n = 2. -/
theorem wrong_nu_of_n {n : ℝ} (hn : 0 < n) (ξ : ℝ) :
    (√n)⁻¹ ≠ 0 ∧ no (√n)⁻¹ = 1 / n ∧ xo (√n)⁻¹ ξ = √n * ξ ∧ ((√n)⁻¹) ^ 2 = 1 / n ∧ ((√n)⁻¹) ^ 4 = 1 / n ^ 2 := by
  have hs : √n ^ 2 = n := Real.sq_sqrt hn.le
  have h0 : √n ≠ 0 := (Real.sqrt_pos.mpr hn).ne'
  refine ⟨inv_ne_zero h0, ?_, ?_, ?_, ?_⟩
  · simp only [no, inv_pow, hs, one_div, inv_inv]
  · simp only [xo, div_inv_eq_mul]
    ring
  · rw [inv_pow, hs, one_div]
  · rw [show (4 : ℕ) = 2 * 2 from rfl, pow_mul, inv_pow, hs, one_div, inv_pow]

/-- cy² in place of ½cy²: false at ξ = c = y = 1, η = ½, c_ξ = ½, where 𝓘_c = 0 and ξc_ξ = ½ against 1. -/
theorem wrong_leading_inner (ξ ω : ℝ) (J : Jet) (hη : J.e = J.y ^ 2 / 2) :
    (Iy ξ ω J = 0 ↔ ξ ^ 2 * J.yξ + ω * ξ * J.yθ = J.c * J.s) ∧
      (Is ξ ω J = 0 ↔ ξ ^ 2 * J.sξ + ω * ξ * J.sθ = J.c * ξ * J.yξ + J.c * (J.y ^ 2 / 2 - 1) * J.y) ∧
      (Ic ξ J = 0 ↔ ξ * J.cξ = J.c * J.y ^ 2) ∧ Ib J = 0 := by
  simp only [Iy, Is, Ic, Ib, hη]
  refine ⟨⟨fun h => by linear_combination h, fun h => by linear_combination h⟩,
    ⟨fun h => by linear_combination h, fun h => by linear_combination h⟩,
    ⟨fun h => by linear_combination h, fun h => by linear_combination h⟩, by ring⟩

end Jets

section Fields

variable {ν : ℝ} {Y S H C : ℝ → ℝ → ℝ}

/-- Without the factor ν: false for F = id, ν = 2, ξ = 1, where x ↦ 2x has derivative 2, against 1. -/
theorem wrong_hasDerivAt_scaled (hν : ν ≠ 0) {F : ℝ → ℝ} {ξ : ℝ} (hF : DifferentiableAt ℝ F ξ) :
    HasDerivAt (fun x => F (ν * x)) (deriv F ξ) (ξ / ν) := by
  have h := HasDerivAt.comp_of_eq (hh₂ := hF.hasDerivAt) (hh := (hasDerivAt_id' (ξ / ν)).const_mul ν)
    (hy := (mul_div_cancel₀ ξ hν).symm)
  convert h using 1
  · rfl
  · ring

/-- p = m: false for Y = 1, S = 0, ν = 1, ξ = θ = 0, ½ against −½. -/
theorem wrong_outer_jets (hν : ν ≠ 0) {ξ θ : ℝ} (hY : DifferentiableAt ℝ (fun t => Y t θ) ξ)
    (hYθ : DifferentiableAt ℝ (fun t => Y ξ t) θ) (hS : DifferentiableAt ℝ (fun t => S t θ) ξ)
    (hSθ : DifferentiableAt ℝ (fun t => S ξ t) θ) (hH : DifferentiableAt ℝ (fun t => H t θ) ξ)
    (hC : DifferentiableAt ℝ (fun t => C t θ) ξ) :
    let J := innerJet Y S H C ξ θ
    pF ν Y S (ξ / ν) θ = mo ν J ∧ mF ν Y S (ξ / ν) θ = mo ν J ∧ bF ν H (ξ / ν) θ = bo ν J ∧
      cF ν C (ξ / ν) θ = J.c ∧ deriv (fun t => pF ν Y S t θ) (ξ / ν) = pxo ν J ∧
      deriv (fun t => mF ν Y S t θ) (ξ / ν) = mxo ν J ∧ deriv (fun t => bF ν H t θ) (ξ / ν) = bxo ν J ∧
      deriv (fun t => cF ν C t θ) (ξ / ν) = cxo ν J ∧ deriv (fun t => pF ν Y S (ξ / ν) t) θ = pθo ν J ∧
      deriv (fun t => mF ν Y S (ξ / ν) t) θ = mθo ν J := by
  intro J
  have hx : ν * (ξ / ν) = ξ := mul_div_cancel₀ ξ hν
  have dY := hasDerivAt_scaled hν hY
  have dS := hasDerivAt_scaled hν hS
  have dH := hasDerivAt_scaled hν hH
  have dC := hasDerivAt_scaled hν hC
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · simp only [pF, po, J, innerJet, hx]
  · simp only [mF, mo, J, innerJet, hx]
  · simp only [bF, bo, J, innerJet, hx]
  · simp only [cF, J, innerJet, hx]
  · have hp : HasDerivAt (fun t => pF ν Y S t θ)
        ((ν * deriv (fun t => Y t θ) ξ + ν * (ν * deriv (fun t => S t θ) ξ)) / 2) (ξ / ν) :=
      (dY.add (dS.const_mul ν)).div_const 2
    rw [hp.deriv]
    simp only [pxo, J, innerJet]
    ring
  · have hm : HasDerivAt (fun t => mF ν Y S t θ)
        ((ν * (ν * deriv (fun t => S t θ) ξ) - ν * deriv (fun t => Y t θ) ξ) / 2) (ξ / ν) :=
      ((dS.const_mul ν).sub dY).div_const 2
    rw [hm.deriv]
    simp only [mxo, J, innerJet]
    ring
  · have hb : HasDerivAt (fun t => bF ν H t θ) (ν ^ 2 * (ν * deriv (fun t => H t θ) ξ)) (ξ / ν) :=
      (dH.const_mul (ν ^ 2)).const_add 1
    rw [hb.deriv]
    simp only [bxo, J, innerJet]
    ring
  · have hc : HasDerivAt (fun t => cF ν C t θ) (ν * deriv (fun t => C t θ) ξ) (ξ / ν) := dC
    rw [hc.deriv]
    simp only [cxo, J, innerJet]
  · simp only [pF, hx]
    have hp : HasDerivAt (fun t => (Y ξ t + ν * S ξ t) / 2)
        ((deriv (fun t => Y ξ t) θ + ν * deriv (fun t => S ξ t) θ) / 2) θ :=
      (hYθ.hasDerivAt.add (hSθ.hasDerivAt.const_mul ν)).div_const 2
    rw [hp.deriv]
    simp only [pθo, J, innerJet]
  · simp only [mF, hx]
    have hm : HasDerivAt (fun t => (ν * S ξ t - Y ξ t) / 2)
        ((ν * deriv (fun t => S ξ t) θ - deriv (fun t => Y ξ t) θ) / 2) θ :=
      ((hSθ.hasDerivAt.const_mul ν).sub hYθ.hasDerivAt).div_const 2
    rw [hm.deriv]
    simp only [mθo, J, innerJet]

/-- Without the correction ν²cη: false for H = C = 1 (constants), ν = 1, ξ = θ = 0, 0 against −1. -/
theorem wrong_lemmaB50 (hν : ν ≠ 0) {ξ θ ω : ℝ} (hY : DifferentiableAt ℝ (fun t => Y t θ) ξ)
    (hYθ : DifferentiableAt ℝ (fun t => Y ξ t) θ) (hS : DifferentiableAt ℝ (fun t => S t θ) ξ)
    (hSθ : DifferentiableAt ℝ (fun t => S ξ t) θ) (hH : DifferentiableAt ℝ (fun t => H t θ) ξ)
    (hC : DifferentiableAt ℝ (fun t => C t θ) ξ) :
    let J := innerJet Y S H C ξ θ
    outerC ν H C (ξ / ν) θ = Ic ξ J ∧
      outerB ν Y S H (ξ / ν) θ = Ib J + ν ^ 2 * Q1b ξ J + ν ^ 4 * Q2b J ∧
      ν * (outerP ν Y S H C ω (ξ / ν) θ - outerM ν Y S H C ω (ξ / ν) θ) =
        Iy ξ ω J + ν ^ 2 * Q1y ξ J + ν ^ 4 * Q2y J ∧
      outerP ν Y S H C ω (ξ / ν) θ + outerM ν Y S H C ω (ξ / ν) θ = Is ξ ω J + ν ^ 2 * Q1s J := by
  intro J
  obtain ⟨h1, h2, h3, h4, h5, h6, h7, h8, h9, h10⟩ := outer_jets hν hY hYθ hS hSθ hH hC
  simp only [outerC, outerB, outerP, outerM, h1, h2, h3, h4, h5, h6, h7, h8, h9, h10]
  exact ⟨eq_c ξ J hν, eq_b ξ J hν, eq_y ξ ω J hν, eq_s ξ ω J hν⟩

end Fields

section Model

variable {A : Type*} [CommRing A] [Algebra ℝ A] (Pe Po : A →ₗ[ℝ] A)
variable {ν : ℝ} (hν : ν ≠ 0) (ξ ω : ℝ) (y yξ yθ s sξ sθ e eξ c cξ : A)
include hν

/-- ν in place of ν²: false for A = ℝ, Pe = id, ν = 2, c = η = 1, ξ = c_ξ = 0, 3 against 1. -/
theorem wrong_eq_cM :
    RcM Pe (ξ / ν) (1 / ν ^ 2) c (ν • cξ) (bM ν e) = (ξ • cξ - Pe (c * e)) + ν • Pe (c * e) := by
  simp only [RcM, bM, add_sub_cancel_left, mul_smul_comm, map_smul, smul_smul]
  match_scalars <;> field_simp
  ring

/-- ν² in place of ν⁴: false for A = ℝ, Pe = id, ν = 2, η = 1 and every other jet 0, −16 against −4. -/
theorem wrong_eq_bM :
    RbM Pe (ξ / ν) (1 / ν ^ 2) (bM ν e) (ν ^ 3 • eξ) (pM ν y s) (mM ν y s) =
      (Pe e - (1 / 2 : ℝ) • Pe (Pe (y * y))) +
        ν ^ 2 • (ξ • eξ + Pe (e * e) - Pe e - (1 / 2 : ℝ) • Pe (Pe (s * s)) - (1 / 2 : ℝ) • Pe (e * Pe (y * y))) +
        ν ^ 2 • (-Pe (e * e) - (1 / 2 : ℝ) • Pe (e * Pe (s * s))) := by
  simp only [RbM, bM, pM, mM, pow_two, add_sub_cancel_left, one_mul, mul_smul_comm, smul_mul_assoc, map_smul,
    smul_smul, mul_add, mul_sub, add_mul, sub_mul, map_add, map_sub, smul_add, smul_sub]
  match_scalars <;> field_simp <;> ring

/-- ν² in place of ν⁴: false for A = ℝ, Pe = Po = id, ν = 2, c = η = σ = 1 and every other jet 0, 15 against 3. -/
theorem wrong_eq_yM :
    ν • (RpM Pe Po (ξ / ν) (1 / ν ^ 2) ω c (bM ν e) (pM ν y s) (pxM ν yξ sξ) (pM ν yθ sθ) (mM ν y s) -
      RmM Pe Po (ξ / ν) (1 / ν ^ 2) ω c (bM ν e) (mM ν y s) (mxM ν yξ sξ) (mM ν yθ sθ) (pM ν y s)) =
      (ξ ^ 2 • yξ + (ω * ξ) • yθ - Po (c * s)) +
        ν ^ 2 • (Po (c * s) - ξ • Po (c * sξ) - Po (Pe (c * e) * s)) + ν ^ 2 • Po (Pe (c * e) * s) := by
  simp only [RpM, RmM, bM, pM, mM, pxM, mxM, add_sub_cancel_left, mul_smul_comm, smul_mul_assoc, map_smul,
    smul_smul, mul_add, mul_sub, sub_mul, map_add, map_sub, smul_add, smul_sub]
  match_scalars <;> field_simp <;> ring

/-- ν in place of ν²: false for A = ℝ, Pe = Po = id, ν = 2, c = η = y = 1 and every other jet 0, 4 against 2. -/
theorem wrong_eq_sM :
    RpM Pe Po (ξ / ν) (1 / ν ^ 2) ω c (bM ν e) (pM ν y s) (pxM ν yξ sξ) (pM ν yθ sθ) (mM ν y s) +
      RmM Pe Po (ξ / ν) (1 / ν ^ 2) ω c (bM ν e) (mM ν y s) (mxM ν yξ sξ) (mM ν yθ sθ) (pM ν y s) =
      (ξ ^ 2 • sξ + (ω * ξ) • sθ - ξ • Po (c * yξ) + Po (c * y) - Po (Pe (c * e) * y)) +
        ν • Po (Pe (c * e) * y) := by
  simp only [RpM, RmM, bM, pM, mM, pxM, mxM, add_sub_cancel_left, mul_smul_comm, smul_mul_assoc, map_smul,
    smul_smul, mul_add, mul_sub, sub_mul, map_add, map_sub, smul_add, smul_sub]
  match_scalars <;> field_simp <;> ring

end Model

section ModelId

/-- n + 1 in place of n: false at c = 1, b = 2, x = c_x = n = 0, 1 against 0. -/
theorem wrong_model_id (x n ω c cx b bx p px pθ m mx mθ : ℝ) :
    RcM LinearMap.id x n c cx b = Rc x (n + 1) c cx b ∧ RbM LinearMap.id x n b bx p m = Rb x n b bx p m ∧
      RpM LinearMap.id LinearMap.id x n ω c b p px pθ m = Rp x n ω c b p px pθ m ∧
      RmM LinearMap.id LinearMap.id x n ω c b m mx mθ p = Rm x n ω c b m mx mθ p := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;>
    simp only [RcM, RbM, RpM, RmM, Rc, Rb, Rp, Rm, LinearMap.id_apply, smul_eq_mul] <;> ring

end ModelId

end DSS.LemmaB50

end
