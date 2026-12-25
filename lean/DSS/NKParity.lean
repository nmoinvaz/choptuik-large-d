import DSS.NKSpace

/-!
# `F` preserves the odd harmonics (proof/A_all.md §2; proof/FORMAL.md row 62; #1329)

The reflection `σ` multiplies `f_{j,μ}` by `(−1)^μ` (the shift `θ → θ + π`). It is an algebra automorphism of `Alg`
(`sigma_mul`) that commutes with `∫`, `B`, `A_e` and `H_e` (diagonal or shifting in `j` only), fixes `u`, and commutes with
`exp` (`sigma_cOf`). `𝒜₁` is `{σ f = −f}` (`mem_odd_iff`).

If `Y` is odd, then `Φ(·; Y, ω)` commutes with `σ` (`Phi_sigma_of_odd`: `Φ` is even in `Y`), so by uniqueness of the fixed
point (`NKVolterra.lean`) `E = Efix` is even; then `c` is even, `W, Z, G = cZ` are odd and so is `Y − A_e(cZ)`.
This proves `ParityPres e` for every real `e` (`parityPres`), so it is not a hypothesis of `certificate_concrete` after
all.
-/

set_option linter.unusedSectionVars false

namespace DSS.NKAlgebra

open Complex

variable {ρ : ℝ} [Fact (0 < ρ)]

/-- The sign `(−1)^μ` as a bounded multiplier. -/
noncomputable def sgnB : Bdd :=
  BoundedContinuousFunction.ofNormedAddCommGroupDiscrete (fun p : Idx => ((-1 : ℂ) ^ p.2)) 1 (fun p => by
    simp)

theorem sgnB_apply (p : Idx) : sgnB p = (-1 : ℂ) ^ p.2 := rfl

theorem sgn_add (p q : Idx) : ((-1 : ℂ) ^ (p + q).2) = (-1 : ℂ) ^ p.2 * (-1 : ℂ) ^ q.2 := by
  simp [zpow_add₀]

/-- The reflection `σ`. -/
noncomputable def sigma (ρ : ℝ) [Fact (0 < ρ)] : S ρ →L[ℂ] S ρ := diagA sgnB

theorem coef_sigma (f : S ρ) (p : Idx) : Alg.coef p (sigma ρ f) = (-1 : ℂ) ^ p.2 * Alg.coef p f := by
  unfold sigma; rw [coef_diagA]; rfl

theorem sigma_sigma (f : S ρ) : sigma ρ (sigma ρ f) = f := by
  refine Alg.ext_coef fun p => ?_
  rw [coef_sigma, coef_sigma, ← mul_assoc, ← sq]
  have : ((-1 : ℂ) ^ p.2) ^ 2 = 1 := by rw [← zpow_natCast, ← zpow_mul, mul_comm, zpow_mul]; simp
  rw [this, one_mul]

theorem sigma_coe (a : Fin1 (wt ρ 0)) :
    sigma ρ (a : S ρ) = ((Fin1.opL id (fun p : Idx => ((-1 : ℂ) ^ p.2)) a : Fin1 (wt ρ 0)) : S ρ) := by
  unfold sigma diagA
  rw [Alg.opA_coe]; rfl

theorem opL_sgn_mul (a b : Fin1 (wt ρ 0)) :
    Fin1.opL id (fun p : Idx => ((-1 : ℂ) ^ p.2)) (a * b) =
      Fin1.opL id (fun p : Idx => ((-1 : ℂ) ^ p.2)) a * Fin1.opL id (fun p : Idx => ((-1 : ℂ) ^ p.2)) b := by
  refine Fin1.induction_linear (motive := fun a => Fin1.opL id (fun p : Idx => ((-1 : ℂ) ^ p.2)) (a * b) =
      Fin1.opL id (fun p : Idx => ((-1 : ℂ) ^ p.2)) a * Fin1.opL id (fun p : Idx => ((-1 : ℂ) ^ p.2)) b) a ?_ ?_ ?_
  · simp
  · intro a₁ a₂ h₁ h₂; rw [add_mul, map_add, h₁, h₂, map_add, add_mul]
  · intro p x
    refine Fin1.induction_linear (motive := fun b => Fin1.opL id (fun p : Idx => ((-1 : ℂ) ^ p.2))
        (Fin1.single p x * b) = Fin1.opL id (fun p : Idx => ((-1 : ℂ) ^ p.2)) (Fin1.single p x) *
        Fin1.opL id (fun p : Idx => ((-1 : ℂ) ^ p.2)) b) b ?_ ?_ ?_
    · simp
    · intro b₁ b₂ h₁ h₂; rw [mul_add, map_add, h₁, h₂, map_add, mul_add]
    · intro q y
      rw [Fin1.single_mul_single, Fin1.opL_single, Fin1.opL_single, Fin1.opL_single, Fin1.single_mul_single, sgn_add]
      simp only [id]
      congr 1
      ring

theorem sigma_mul (f g : S ρ) : sigma ρ (f * g) = sigma ρ f * sigma ρ g := by
  have h1 : IsClosed {f : S ρ | ∀ g, sigma ρ (f * g) = sigma ρ f * sigma ρ g} := by
    have : {f : S ρ | ∀ g, sigma ρ (f * g) = sigma ρ f * sigma ρ g} =
        ⋂ g : S ρ, {f | sigma ρ (f * g) = sigma ρ f * sigma ρ g} := by ext; simp
    rw [this]
    exact isClosed_iInter fun g => isClosed_eq ((sigma ρ).continuous.comp (continuous_id.mul continuous_const))
      (((sigma ρ).continuous.comp continuous_id).mul continuous_const)
  revert g
  refine Alg.induction_on (motive := fun f => ∀ g, sigma ρ (f * g) = sigma ρ f * sigma ρ g) h1 f fun a g => ?_
  refine Alg.induction_on (motive := fun g => sigma ρ ((a : S ρ) * g) = sigma ρ (a : S ρ) * sigma ρ g) ?_ g fun b => ?_
  · exact isClosed_eq ((sigma ρ).continuous.comp (continuous_const.mul continuous_id))
      (continuous_const.mul ((sigma ρ).continuous.comp continuous_id))
  · rw [← UniformSpace.Completion.coe_mul, sigma_coe, sigma_coe, sigma_coe, opL_sgn_mul, UniformSpace.Completion.coe_mul]

theorem sigma_one : sigma ρ (1 : S ρ) = 1 := by
  refine Alg.ext_coef fun p => ?_
  rw [coef_sigma]
  have : (1 : S ρ) = ((Fin1.single ((0 : ℕ), (0 : ℤ)) (1 : ℂ) : Fin1 (wt ρ 0)) : S ρ) := rfl
  rw [this, Alg.coef_coe]
  by_cases hp : p = (0, 0)
  · subst hp; simp
  · have : (Fin1.single ((0 : ℕ), (0 : ℤ)) (1 : ℂ) : Fin1 (wt ρ 0)).cf p = 0 := by
      simp [Ne.symm hp]
    rw [this, mul_zero]

/-- `σ` as a ring homomorphism. -/
noncomputable def sigmaRH (ρ : ℝ) [Fact (0 < ρ)] : S ρ →+* S ρ where
  toFun := sigma ρ
  map_one' := sigma_one
  map_mul' := sigma_mul
  map_zero' := map_zero _
  map_add' := map_add _

theorem sigma_exp (a : S ρ) : sigma ρ (NormedSpace.exp a) = NormedSpace.exp (sigma ρ a) :=
  NormedSpace.map_exp_of_mem_ball (𝕂 := ℂ) (sigmaRH ρ) (sigma ρ).continuous a
    ((NormedSpace.expSeries_radius_eq_top ℂ (S ρ)).symm ▸ edist_lt_top _ _)


theorem sigma_diagA (m : Bdd) (f : S ρ) : sigma ρ (diagA m f) = diagA m (sigma ρ f) :=
  Alg.ext_coef fun p => by rw [coef_sigma, coef_diagA, coef_diagA, coef_sigma]; ring

theorem sigma_integ (f : S ρ) : sigma ρ (integ ρ 0 f) = integ ρ 0 (sigma ρ f) := by
  refine Alg.ext_coef fun ⟨j, μ⟩ => ?_
  rcases j with _ | j
  · rw [coef_sigma, coef_integ_zero, coef_integ_zero]; simp
  · rw [coef_sigma, coef_integ, coef_integ, coef_sigma]; simp only; ring

theorem sigma_shiftDown (f : S ρ) : sigma ρ (shiftDown ρ 0 f) = shiftDown ρ 0 (sigma ρ f) := by
  refine Alg.ext_coef fun ⟨j, μ⟩ => ?_
  rw [coef_sigma, coef_shiftDown, coef_shiftDown, coef_sigma]

theorem sigma_Bop (ω : ℂ) (f : S ρ) : sigma ρ (Bop ρ 0 ω f) = Bop ρ 0 ω (sigma ρ f) := by
  unfold Bop; simp only [ContinuousLinearMap.comp_apply, sigma_shiftDown, sigma_diagA]

theorem sigma_Aop (e : ℝ) (ω : ℂ) (f : S ρ) : sigma ρ (Aop ρ 0 e ω f) = Aop ρ 0 e ω (sigma ρ f) := by
  unfold Aop; exact sigma_diagA _ _

theorem sigma_Hop (e : ℝ) (f : S ρ) : sigma ρ (Hop ρ 0 e f) = Hop ρ 0 e (sigma ρ f) := by
  unfold Hop; exact sigma_diagA _ _

theorem sigma_uEl : sigma ρ (uEl ρ) = uEl ρ := by
  refine Alg.ext_coef fun p => ?_
  rw [coef_sigma]
  unfold uEl
  rw [Alg.coef_coe]
  by_cases hp : p = (1, 0)
  · subst hp; simp
  · have : (Fin1.single ((1 : ℕ), (0 : ℤ)) (1 : ℂ) : Fin1 (wt ρ 0)).cf p = 0 := by simp [Ne.symm hp]
    rw [this, mul_zero]

theorem sigma_cOf (E : S ρ) : sigma ρ (cOf ρ E) = cOf ρ (sigma ρ E) := by
  unfold cOf
  rw [sigma_exp, map_smul, sigma_integ]

theorem sigma_Wof (Y E : S ρ) : sigma ρ (Wof ρ Y E) = Wof ρ (sigma ρ Y) (sigma ρ E) := by
  unfold Wof; rw [sigma_mul, sigma_cOf]

theorem sigma_Zof (ω : ℂ) (Y E : S ρ) : sigma ρ (Zof ρ ω Y E) = Zof ρ ω (sigma ρ Y) (sigma ρ E) := by
  unfold Zof; rw [sigma_Bop, sigma_Wof]

theorem sigma_Pof (e : ℝ) (ω : ℂ) (Y E : S ρ) :
    sigma ρ (Pof ρ e ω Y E) = Pof ρ e ω (sigma ρ Y) (sigma ρ E) := by
  unfold Pof
  simp only [map_smul, map_add, sigma_mul, sigma_uEl, sigma_Zof]

theorem sigma_Phi (e : ℝ) (ω : ℂ) (Y E : S ρ) :
    sigma ρ (Phi ρ e ω Y E) = Phi ρ e ω (sigma ρ Y) (sigma ρ E) := by
  unfold Phi
  simp only [sigma_Hop, map_add, map_smul, map_sub, sigma_mul, sigma_uEl, sigma_Pof]

theorem Phi_neg (e : ℝ) (ω : ℂ) (Y E : S ρ) : Phi ρ e ω (-Y) E = Phi ρ e ω Y E := by
  have hW : Wof ρ (-Y) E = -Wof ρ Y E := by unfold Wof; rw [mul_neg]
  have hZ : Zof ρ ω (-Y) E = -Zof ρ ω Y E := by unfold Zof; rw [hW, map_neg]
  have hP : Pof ρ e ω (-Y) E = Pof ρ e ω Y E := by
    unfold Pof; rw [hZ]; simp
  unfold Phi; rw [hP]

theorem sigma_Efix {e : ℝ} {ω : ℂ} {Y : S ρ} (hY : sigma ρ Y = -Y) : sigma ρ (Efix ρ e ω Y) = Efix ρ e ω Y := by
  by_cases h : ∃! E, E = Phi ρ e ω Y E
  · have h1 := Efix_spec ρ e ω Y h
    have h2 : sigma ρ (Efix ρ e ω Y) = Phi ρ e ω Y (sigma ρ (Efix ρ e ω Y)) := by
      conv_lhs => rw [h1]
      rw [sigma_Phi, hY, Phi_neg]
    exact Phi_unique e ω Y h2 h1
  · have : Efix ρ e ω Y = 0 := by simp only [Efix, h, ↓reduceDIte]
    rw [this, map_zero]

theorem odd_of_sigma {f : S ρ} (h : sigma ρ f = -f) (j : ℕ) (μ : ℤ) (hμ : Even μ) : Alg.coef (j, μ) f = 0 := by
  have h1 := congrArg (Alg.coef (j, μ)) h
  rw [coef_sigma, map_neg] at h1
  have : ((-1 : ℂ) ^ μ) = 1 := hμ.neg_one_zpow
  simp only [this, one_mul] at h1
  have h2 : (2 : ℂ) * Alg.coef (j, μ) f = 0 := by linear_combination h1
  simpa using h2

theorem sigma_of_odd {f : S ρ} (h : ∀ (j : ℕ) (μ : ℤ), Even μ → Alg.coef (j, μ) f = 0) : sigma ρ f = -f := by
  refine Alg.ext_coef fun ⟨j, μ⟩ => ?_
  rw [coef_sigma, map_neg]
  rcases Int.even_or_odd μ with hμ | hμ
  · simp [h j μ hμ]
  · simp [hμ.neg_one_zpow]

/-- **`F` preserves `𝒜₁ × ℂ`** for every real `e`. -/
theorem parityPres (e : ℝ) : ParityPres ρ e := by
  intro x hx
  have hY : sigma ρ (thetaX ρ x).1 = -(thetaX ρ x).1 := sigma_of_odd hx
  set Y := (thetaX ρ x).1 with hYdef
  set ω := (thetaX ρ x).2
  have hE : sigma ρ (Efix ρ e ω Y) = Efix ρ e ω Y := sigma_Efix hY
  set E := Efix ρ e ω Y
  have hc : sigma ρ (cOf ρ E) = cOf ρ E := by rw [sigma_cOf, hE]
  have hW : sigma ρ (Wof ρ Y E) = -Wof ρ Y E := by rw [sigma_Wof, hY, hE]; unfold Wof; rw [mul_neg]
  have hZ : sigma ρ (Zof ρ ω Y E) = -Zof ρ ω Y E := by rw [sigma_Zof, hY, hE]; unfold Zof Wof; rw [mul_neg, map_neg]
  have hG : sigma ρ (Gof ρ ω Y E) = -Gof ρ ω Y E := by
    unfold Gof; rw [sigma_mul, hc, hZ, mul_neg]
  have hF : sigma ρ (Y - Aop ρ 0 e ω (Gof ρ ω Y E)) = -(Y - Aop ρ 0 e ω (Gof ρ ω Y E)) := by
    rw [map_sub, sigma_Aop, hG, hY, map_neg]; abel
  intro j μ hμ
  have : thetaX ρ (Fx ρ e x) = Fmap ρ e (thetaX ρ x) := by simp [Fx]
  rw [this]
  exact odd_of_sigma hF j μ hμ

end DSS.NKAlgebra
