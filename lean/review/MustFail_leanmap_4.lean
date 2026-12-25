import DSS.NKFinal
import DSS.NKCertLocal
import DSS.NKLemma1

/-!
#1329 (leanmap, proof/FORMAL.md rows 61 to 63): for every theorem of `DSS/NKParity.lean`, `DSS/NKFinal.lean`, `DSS/NKEval.lean`, `DSS/NKLemma1.lean`, a copy `wrong_<name>` whose
conclusion `P` is replaced by `¬ P`, under the proof script of the true theorem. This file must NOT compile.
From `lean/`:

    lake env lean review/MustFail_leanmap_4.lean     -- exit 1, with 78 errors

Made by `review/make_mustfail_leanmap.py` from the sources.
-/

-- NKParity
set_option linter.unusedSectionVars false
namespace DSS.NKAlgebra
open Complex
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_sgnB_apply (p : Idx) : ¬ (sgnB p = (-1 : ℂ) ^ p.2) := rfl
theorem wrong_sgn_add (p q : Idx) : ¬ (((-1 : ℂ) ^ (p + q).2) = (-1 : ℂ) ^ p.2 * (-1 : ℂ) ^ q.2) := by
  simp [zpow_add₀]
theorem wrong_coef_sigma (f : S ρ) (p : Idx) : ¬ (Alg.coef p (sigma ρ f) = (-1 : ℂ) ^ p.2 * Alg.coef p f) := by
  unfold sigma; rw [coef_diagA]; rfl
theorem wrong_sigma_sigma (f : S ρ) : ¬ (sigma ρ (sigma ρ f) = f) := by
  refine Alg.ext_coef fun p => ?_
  rw [coef_sigma, coef_sigma, ← mul_assoc, ← sq]
  have : ((-1 : ℂ) ^ p.2) ^ 2 = 1 := by rw [← zpow_natCast, ← zpow_mul, mul_comm, zpow_mul]; simp
  rw [this, one_mul]
theorem wrong_sigma_coe (a : Fin1 (wt ρ 0)) : ¬ (sigma ρ (a : S ρ) = ((Fin1.opL id (fun p : Idx => ((-1 : ℂ) ^ p.2)) a : Fin1 (wt ρ 0)) : S ρ)) := by
  unfold sigma diagA
  rw [Alg.opA_coe]; rfl
theorem wrong_opL_sgn_mul (a b : Fin1 (wt ρ 0)) : ¬ (Fin1.opL id (fun p : Idx => ((-1 : ℂ) ^ p.2)) (a * b) =
      Fin1.opL id (fun p : Idx => ((-1 : ℂ) ^ p.2)) a * Fin1.opL id (fun p : Idx => ((-1 : ℂ) ^ p.2)) b) := by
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
theorem wrong_sigma_mul (f g : S ρ) : ¬ (sigma ρ (f * g) = sigma ρ f * sigma ρ g) := by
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
theorem wrong_sigma_one : ¬ (sigma ρ (1 : S ρ) = 1) := by
  refine Alg.ext_coef fun p => ?_
  rw [coef_sigma]
  have : (1 : S ρ) = ((Fin1.single ((0 : ℕ), (0 : ℤ)) (1 : ℂ) : Fin1 (wt ρ 0)) : S ρ) := rfl
  rw [this, Alg.coef_coe]
  by_cases hp : p = (0, 0)
  · subst hp; simp
  · have : (Fin1.single ((0 : ℕ), (0 : ℤ)) (1 : ℂ) : Fin1 (wt ρ 0)).cf p = 0 := by
      simp [Ne.symm hp]
    rw [this, mul_zero]
theorem wrong_sigma_exp (a : S ρ) : ¬ (sigma ρ (NormedSpace.exp a) = NormedSpace.exp (sigma ρ a)) :=
  NormedSpace.map_exp_of_mem_ball (𝕂 := ℂ) (sigmaRH ρ) (sigma ρ).continuous a
    ((NormedSpace.expSeries_radius_eq_top ℂ (S ρ)).symm ▸ edist_lt_top _ _)
theorem wrong_sigma_diagA (m : Bdd) (f : S ρ) : ¬ (sigma ρ (diagA m f) = diagA m (sigma ρ f)) :=
  Alg.ext_coef fun p => by rw [coef_sigma, coef_diagA, coef_diagA, coef_sigma]; ring
theorem wrong_sigma_integ (f : S ρ) : ¬ (sigma ρ (integ ρ 0 f) = integ ρ 0 (sigma ρ f)) := by
  refine Alg.ext_coef fun ⟨j, μ⟩ => ?_
  rcases j with _ | j
  · rw [coef_sigma, coef_integ_zero, coef_integ_zero]; simp
  · rw [coef_sigma, coef_integ, coef_integ, coef_sigma]; simp only; ring
theorem wrong_sigma_shiftDown (f : S ρ) : ¬ (sigma ρ (shiftDown ρ 0 f) = shiftDown ρ 0 (sigma ρ f)) := by
  refine Alg.ext_coef fun ⟨j, μ⟩ => ?_
  rw [coef_sigma, coef_shiftDown, coef_shiftDown, coef_sigma]
theorem wrong_sigma_Bop (ω : ℂ) (f : S ρ) : ¬ (sigma ρ (Bop ρ 0 ω f) = Bop ρ 0 ω (sigma ρ f)) := by
  unfold Bop; simp only [ContinuousLinearMap.comp_apply, sigma_shiftDown, sigma_diagA]
theorem wrong_sigma_Aop (e : ℝ) (ω : ℂ) (f : S ρ) : ¬ (sigma ρ (Aop ρ 0 e ω f) = Aop ρ 0 e ω (sigma ρ f)) := by
  unfold Aop; exact sigma_diagA _ _
theorem wrong_sigma_Hop (e : ℝ) (f : S ρ) : ¬ (sigma ρ (Hop ρ 0 e f) = Hop ρ 0 e (sigma ρ f)) := by
  unfold Hop; exact sigma_diagA _ _
theorem wrong_sigma_uEl : ¬ (sigma ρ (uEl ρ) = uEl ρ) := by
  refine Alg.ext_coef fun p => ?_
  rw [coef_sigma]
  unfold uEl
  rw [Alg.coef_coe]
  by_cases hp : p = (1, 0)
  · subst hp; simp
  · have : (Fin1.single ((1 : ℕ), (0 : ℤ)) (1 : ℂ) : Fin1 (wt ρ 0)).cf p = 0 := by simp [Ne.symm hp]
    rw [this, mul_zero]
theorem wrong_sigma_cOf (E : S ρ) : ¬ (sigma ρ (cOf ρ E) = cOf ρ (sigma ρ E)) := by
  unfold cOf
  rw [sigma_exp, map_smul, sigma_integ]
theorem wrong_sigma_Wof (Y E : S ρ) : ¬ (sigma ρ (Wof ρ Y E) = Wof ρ (sigma ρ Y) (sigma ρ E)) := by
  unfold Wof; rw [sigma_mul, sigma_cOf]
theorem wrong_sigma_Zof (ω : ℂ) (Y E : S ρ) : ¬ (sigma ρ (Zof ρ ω Y E) = Zof ρ ω (sigma ρ Y) (sigma ρ E)) := by
  unfold Zof; rw [sigma_Bop, sigma_Wof]
theorem wrong_sigma_Pof (e : ℝ) (ω : ℂ) (Y E : S ρ) : ¬ (sigma ρ (Pof ρ e ω Y E) = Pof ρ e ω (sigma ρ Y) (sigma ρ E)) := by
  unfold Pof
  simp only [map_smul, map_add, sigma_mul, sigma_uEl, sigma_Zof]
theorem wrong_sigma_Phi (e : ℝ) (ω : ℂ) (Y E : S ρ) : ¬ (sigma ρ (Phi ρ e ω Y E) = Phi ρ e ω (sigma ρ Y) (sigma ρ E)) := by
  unfold Phi
  simp only [sigma_Hop, map_add, map_smul, map_sub, sigma_mul, sigma_uEl, sigma_Pof]
theorem wrong_Phi_neg (e : ℝ) (ω : ℂ) (Y E : S ρ) : ¬ (Phi ρ e ω (-Y) E = Phi ρ e ω Y E) := by
  have hW : Wof ρ (-Y) E = -Wof ρ Y E := by unfold Wof; rw [mul_neg]
  have hZ : Zof ρ ω (-Y) E = -Zof ρ ω Y E := by unfold Zof; rw [hW, map_neg]
  have hP : Pof ρ e ω (-Y) E = Pof ρ e ω Y E := by
    unfold Pof; rw [hZ]; simp
  unfold Phi; rw [hP]
theorem wrong_sigma_Efix {e : ℝ} {ω : ℂ} {Y : S ρ} (hY : sigma ρ Y = -Y) : ¬ (sigma ρ (Efix ρ e ω Y) = Efix ρ e ω Y) := by
  by_cases h : ∃! E, E = Phi ρ e ω Y E
  · have h1 := Efix_spec ρ e ω Y h
    have h2 : sigma ρ (Efix ρ e ω Y) = Phi ρ e ω Y (sigma ρ (Efix ρ e ω Y)) := by
      conv_lhs => rw [h1]
      rw [sigma_Phi, hY, Phi_neg]
    exact Phi_unique e ω Y h2 h1
  · have : Efix ρ e ω Y = 0 := by simp only [Efix, h, ↓reduceDIte]
    rw [this, map_zero]
theorem wrong_odd_of_sigma {f : S ρ} (h : sigma ρ f = -f) (j : ℕ) (μ : ℤ) (hμ : Even μ) : ¬ (Alg.coef (j, μ) f = 0) := by
  have h1 := congrArg (Alg.coef (j, μ)) h
  rw [coef_sigma, map_neg] at h1
  have : ((-1 : ℂ) ^ μ) = 1 := hμ.neg_one_zpow
  simp only [this, one_mul] at h1
  have h2 : (2 : ℂ) * Alg.coef (j, μ) f = 0 := by linear_combination h1
  simpa using h2
theorem wrong_sigma_of_odd {f : S ρ} (h : ∀ (j : ℕ) (μ : ℤ), Even μ → Alg.coef (j, μ) f = 0) : ¬ (sigma ρ f = -f) := by
  refine Alg.ext_coef fun ⟨j, μ⟩ => ?_
  rw [coef_sigma, map_neg]
  rcases Int.even_or_odd μ with hμ | hμ
  · simp [h j μ hμ]
  · simp [hμ.neg_one_zpow]
theorem wrong_parityPres (e : ℝ) : ¬ (ParityPres ρ e) := by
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

-- NKFinal
namespace DSS.NKFinal
open Metric Set Filter Topology DSS.NKCert DSS.NKBox DSS.NKNumbers DSS.NKStored DSS.NKCertificate DSS.NKAlgebra
  DSS.NKConcrete
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_certificate_final
    (x₁ x₂ x₃ x₄ : ℝ → EOdd ρ) (X₁ X₂ X₃ X₄ : ℝ → EOdd ρ →L[ℂ] EOdd ρ)
    (h₁ : BoxHyp (fun e => parityPres e) (Icc 0 (1 / 2000)) x₁ X₁ (box1.R : ℝ) box1.Z box1.C box1.r)
    (h₂ : BoxHyp (fun e => parityPres e) (Icc (1 / 2000) (13 / 10000)) x₂ X₂ (box2.R : ℝ) box2.Z box2.C box2.r)
    (h₃ : BoxHyp (fun e => parityPres e) (Icc (13 / 10000) (21 / 6250)) x₃ X₃ (box3.R : ℝ) box3.Z box3.C box3.r)
    (h₄ : BoxHyp (fun e => parityPres e) (Icc (21 / 6250) (1 / 198)) x₄ X₄ (box4.R : ℝ) box4.Z box4.C box4.r)
    (c₁ : ContinuousOn x₁ (Icc 0 (1 / 2000)) ∧ ContinuousOn X₁ (Icc 0 (1 / 2000)))
    (c₂ : ContinuousOn x₂ (Icc (1 / 2000) (13 / 10000)) ∧ ContinuousOn X₂ (Icc (1 / 2000) (13 / 10000)))
    (c₃ : ContinuousOn x₃ (Icc (13 / 10000) (21 / 6250)) ∧ ContinuousOn X₃ (Icc (13 / 10000) (21 / 6250)))
    (c₄ : ContinuousOn x₄ (Icc (21 / 6250) (1 / 198)) ∧ ContinuousOn X₄ (Icc (21 / 6250) (1 / 198)))
    (j₁₂ : dist (x₁ (1 / 2000)) (x₂ (1 / 2000)) ≤ delta12)
    (j₂₃ : dist (x₂ (13 / 10000)) (x₃ (13 / 10000)) ≤ delta23)
    (j₃₄ : dist (x₃ (21 / 6250)) (x₄ (21 / 6250)) ≤ delta34) : ¬ (∃ z : ℝ → EOdd ρ, ContinuousOn z (Icc 0 (1 / 198)) ∧ IsPreconnected (z '' Icc 0 (1 / 198)) ∧
      Fodd ρ 0 (parityPres 0) (z 0) = 0 ∧
        ∀ D : ℝ, 200 ≤ D → Fodd ρ (1 / (D - 2)) (parityPres _) (z (1 / (D - 2))) = 0) := by
  obtain ⟨z, h1, h2, -, -, -, -, h3, h4⟩ := certificate_concrete (fun e => parityPres e) x₁ x₂ x₃ x₄ X₁ X₂ X₃ X₄
    h₁ h₂ h₃ h₄ c₁ c₂ c₃ c₄ j₁₂ j₂₃ j₃₄
  exact ⟨z, h1, h2, h3, h4⟩
theorem wrong_hasFDerivAt_Fodd_zero {x : EOdd ρ} (hω : (thetaX ρ (x : XP ρ)).2.re ≠ 0) : ¬ (HasFDerivAt (Fodd ρ 0 (parityPres 0)) (dFodd (fun e => parityPres e) 0 x) x) := by
  obtain ⟨L, hL, -⟩ := hasFDerivAt_Fmap_zero ρ (thetaX ρ (x : XP ρ)) hω
  have h1 := hasFDerivAt_Fx ρ hL
  obtain ⟨LV, hLV, -⟩ := hasFDerivAt_subtype (V := Xodd ρ) (isClosed_Xodd ρ) x.2 h1 (parityPres 0)
  exact hLV.differentiableAt.hasFDerivAt
theorem wrong_certificate_inf_final (x₀ : EOdd ρ) (X : EOdd ρ →L[ℂ] EOdd ρ)
    (hr : (inf.r : ℝ) < |(thetaX ρ (x₀ : XP ρ)).2.re|)
    (hid : IdPlusFinRank X)
    (hres : ‖X (Fodd ρ 0 (parityPres 0) x₀)‖ ≤ (inf.R : ℝ))
    (hcon : ‖ContinuousLinearMap.id ℂ (EOdd ρ) - X ∘L dFodd (fun e => parityPres e) 0 x₀‖ ≤ inf.Z)
    (hcur : ∀ x ∈ closedBall x₀ (inf.r : ℝ),
      ‖X ∘L (dFodd (fun e => parityPres e) 0 x - dFodd (fun e => parityPres e) 0 x₀)‖ ≤ inf.C * ‖x - x₀‖) : ¬ (∃! x, x ∈ closedBall x₀ (inf.r : ℝ) ∧ Fodd ρ 0 (parityPres 0) x = 0) := by
  refine certificate_inf (𝕜 := ℂ) (E := EOdd ρ) (F := Fodd ρ 0 (parityPres 0))
    (F' := dFodd (fun e => parityPres e) 0) (X := X) (x₀ := x₀) ?_
  refine ⟨hid, fun x hx => ?_, hres, hcon, hcur⟩
  have hd : dist x x₀ ≤ inf.r := hx
  have h1 : ‖(thetaX ρ (x : XP ρ)).2 - (thetaX ρ (x₀ : XP ρ)).2‖ ≤ inf.r := by
    have h2 : ‖(x : XP ρ) - (x₀ : XP ρ)‖ ≤ inf.r := by simpa [dist_eq_norm] using hd
    have h3 := norm_XP ρ ((x : XP ρ) - (x₀ : XP ρ))
    have h4 : thetaX ρ ((x : XP ρ) - (x₀ : XP ρ)) = thetaX ρ (x : XP ρ) - thetaX ρ (x₀ : XP ρ) := map_sub _ _ _
    rw [h4, Prod.fst_sub, Prod.snd_sub] at h3
    nlinarith [norm_nonneg ((thetaX ρ (x : XP ρ)).1 - (thetaX ρ (x₀ : XP ρ)).1), norm_nonneg ((thetaX ρ (x : XP ρ)).2 -
      (thetaX ρ (x₀ : XP ρ)).2)]
  have h5 : |(thetaX ρ (x₀ : XP ρ)).2.re| - |(thetaX ρ (x : XP ρ)).2.re| ≤ ‖(thetaX ρ (x : XP ρ)).2 -
      (thetaX ρ (x₀ : XP ρ)).2‖ := by
    have := Complex.abs_re_le_norm ((thetaX ρ (x : XP ρ)).2 - (thetaX ρ (x₀ : XP ρ)).2)
    rw [Complex.sub_re] at this
    calc _ ≤ |(thetaX ρ (x₀ : XP ρ)).2.re - (thetaX ρ (x : XP ρ)).2.re| := abs_sub_abs_le_abs_sub _ _
      _ = |(thetaX ρ (x : XP ρ)).2.re - (thetaX ρ (x₀ : XP ρ)).2.re| := abs_sub_comm _ _
      _ ≤ _ := this
  have hω : (thetaX ρ (x : XP ρ)).2.re ≠ 0 := by
    intro h0; rw [h0] at h5; simp at h5; linarith
  exact (hasFDerivAt_Fodd_zero hω).hasFDerivWithinAt
end DSS.NKFinal

-- NKEval
set_option linter.unusedSectionVars false
namespace DSS.NKAlgebra
open Complex Filter Topology
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_chi_add (u : ℂ) (θ : ℝ) (p q : Idx) : ¬ (chi u θ (p + q) = chi u θ p * chi u θ q) := by
  unfold chi
  simp only [Prod.fst_add, Prod.snd_add, pow_add, Int.cast_add]
  rw [show Complex.I * ((p.2 : ℂ) + (q.2 : ℂ)) * (θ : ℂ) =
    Complex.I * (p.2 : ℂ) * (θ : ℂ) + Complex.I * (q.2 : ℂ) * (θ : ℂ) by ring, Complex.exp_add]
  ring
theorem wrong_chi_zero (u : ℂ) (θ : ℝ) : ¬ (chi u θ 0 = 1) := by simp [chi]
theorem wrong_norm_exp_I (μ : ℤ) (θ : ℝ) : ¬ (‖Complex.exp (Complex.I * (μ : ℂ) * (θ : ℂ))‖ = 1) := by
  rw [show Complex.I * (μ : ℂ) * (θ : ℂ) = ((μ * θ : ℝ) : ℂ) * Complex.I by push_cast; ring]
  exact Complex.norm_exp_ofReal_mul_I _
theorem wrong_norm_chi (u : ℂ) (θ : ℝ) (p : Idx) : ¬ (‖chi u θ p‖ = ‖u‖ ^ p.1) := by
  unfold chi; rw [norm_mul, norm_pow, norm_exp_I, mul_one]
theorem wrong_norm_chi_le {u : ℂ} (hu : ‖u‖ ≤ ρ) (θ : ℝ) (p : Idx) : ¬ (‖chi u θ p‖ ≤ wt ρ 0 p) := by
  rw [norm_chi, wt_apply]
  simpa using pow_le_pow_left₀ (norm_nonneg u) hu p.1
theorem wrong_summable_chi {u : ℂ} (hu : ‖u‖ ≤ ρ) (θ : ℝ) (f : S ρ) : ¬ (Summable fun p => Alg.coef p f * chi u θ p) :=
  Summable.of_norm_bounded (Alg.summable_coef f) fun p => by
    rw [norm_mul]; exact mul_le_mul_of_nonneg_left (norm_chi_le hu θ p) (norm_nonneg _)
theorem wrong_summable_norm_chi {u : ℂ} (hu : ‖u‖ ≤ ρ) (θ : ℝ) (f : S ρ) : ¬ (Summable fun p => ‖Alg.coef p f * chi u θ p‖) :=
  Summable.of_nonneg_of_le (fun p => norm_nonneg _) (fun p => by
    rw [norm_mul]; exact mul_le_mul_of_nonneg_left (norm_chi_le hu θ p) (norm_nonneg _)) (Alg.summable_coef f)
theorem wrong_norm_evT_le {u : ℂ} (hu : ‖u‖ ≤ ρ) (θ : ℝ) (f : S ρ) : ¬ (‖evT u θ f‖ ≤ ‖f‖) := by
  rw [evT, Alg.norm_eq_tsum]
  refine (norm_tsum_le_tsum_norm (summable_norm_chi hu θ f)).trans ?_
  refine Summable.tsum_le_tsum (fun p => ?_) (summable_norm_chi hu θ f) (Alg.summable_coef f)
  rw [norm_mul]; exact mul_le_mul_of_nonneg_left (norm_chi_le hu θ p) (norm_nonneg _)
theorem wrong_evCLM_apply {u : ℂ} (hu : ‖u‖ ≤ ρ) (θ : ℝ) (f : S ρ) : ¬ (evCLM hu θ f = evT u θ f) := rfl
theorem wrong_EvF_add (u : ℂ) (θ : ℝ) (a b : Fin1 (wt ρ 0)) : ¬ (EvF u θ (a + b) = EvF u θ a + EvF u θ b) := by
  unfold EvF
  rw [Fin1.cf_add]
  exact Finsupp.sum_add_index' (fun p => by simp) (fun p x y => by ring)
theorem wrong_EvF_single (u : ℂ) (θ : ℝ) (p : Idx) (x : ℂ) : ¬ (EvF u θ (Fin1.single p x : Fin1 (wt ρ 0)) = x * chi u θ p) := by
  unfold EvF
  rw [Fin1.cf_single, Finsupp.sum_single_index]
  simp
theorem wrong_EvF_mul (u : ℂ) (θ : ℝ) (a b : Fin1 (wt ρ 0)) : ¬ (EvF u θ (a * b) = EvF u θ a * EvF u θ b) := by
  refine Fin1.induction_linear (motive := fun a => EvF u θ (a * b) = EvF u θ a * EvF u θ b) a ?_ ?_ ?_
  · simp [EvF]
  · intro a₁ a₂ h₁ h₂; rw [add_mul, EvF_add, EvF_add, h₁, h₂, add_mul]
  · intro p x
    refine Fin1.induction_linear (motive := fun b => EvF u θ (Fin1.single p x * b) =
      EvF u θ (Fin1.single p x) * EvF u θ b) b ?_ ?_ ?_
    · simp [EvF]
    · intro b₁ b₂ h₁ h₂; rw [mul_add, EvF_add, EvF_add, h₁, h₂, mul_add]
    · intro q y
      rw [Fin1.single_mul_single, EvF_single, EvF_single, EvF_single, chi_add]; ring
theorem wrong_evT_coe (u : ℂ) (θ : ℝ) (g : Fin1 (wt ρ 0)) : ¬ (evT u θ (g : S ρ) = EvF u θ g) := by
  unfold evT EvF
  rw [tsum_eq_sum (s := g.cf.support)]
  · simp [Finsupp.sum]
  · intro p hp; simp [Finsupp.notMem_support_iff.1 hp]
theorem wrong_evT_mul {u : ℂ} (hu : ‖u‖ ≤ ρ) (θ : ℝ) (f g : S ρ) : ¬ (evT u θ (f * g) = evT u θ f * evT u θ g) := by
  have h1 : IsClosed {f : S ρ | ∀ g, evT u θ (f * g) = evT u θ f * evT u θ g} := by
    have : {f : S ρ | ∀ g, evT u θ (f * g) = evT u θ f * evT u θ g} =
        ⋂ g : S ρ, {f | evT u θ (f * g) = evT u θ f * evT u θ g} := by ext; simp
    rw [this]
    exact isClosed_iInter fun g => isClosed_eq ((evCLM hu θ).continuous.comp (continuous_id.mul continuous_const))
      (((evCLM hu θ).continuous).mul continuous_const)
  revert g
  refine Alg.induction_on (motive := fun f => ∀ g, evT u θ (f * g) = evT u θ f * evT u θ g) h1 f fun a g => ?_
  refine Alg.induction_on (motive := fun g => evT u θ ((a : S ρ) * g) = evT u θ (a : S ρ) * evT u θ g) ?_ g fun b => ?_
  · exact isClosed_eq ((evCLM hu θ).continuous.comp (continuous_const.mul continuous_id))
      (continuous_const.mul (evCLM hu θ).continuous)
  · rw [← UniformSpace.Completion.coe_mul, evT_coe, evT_coe, evT_coe, EvF_mul]
theorem wrong_evT_one (u : ℂ) (θ : ℝ) : ¬ (evT u θ (1 : S ρ) = 1) := by
  have : (1 : S ρ) = ((Fin1.single ((0 : ℕ), (0 : ℤ)) (1 : ℂ) : Fin1 (wt ρ 0)) : S ρ) := rfl
  rw [this, evT_coe, EvF_single]; simp [chi]
theorem wrong_evT_exp {u : ℂ} (hu : ‖u‖ ≤ ρ) (θ : ℝ) (a : S ρ) : ¬ (evT u θ (NormedSpace.exp a) = Complex.exp (evT u θ a)) := by
  have := NormedSpace.map_exp_of_mem_ball (𝕂 := ℂ) (evRH hu θ) (evCLM hu θ).continuous a
    ((NormedSpace.expSeries_radius_eq_top ℂ (S ρ)).symm ▸ edist_lt_top _ _)
  have h2 : Complex.exp (evT u θ a) = NormedSpace.exp (evT u θ a) := congrFun Complex.exp_eq_exp_ℂ _
  rw [h2]; exact this
theorem wrong_evT_U {u : ℂ} (θ : ℝ) : ¬ (evT u θ (uEl ρ) = u) := by
  unfold uEl
  rw [evT_coe, EvF_single]; simp [chi]
theorem wrong_jpow_bound {ρ' : ℝ} (hρ' : 0 < ρ') (h : ρ' < ρ) : ¬ (∃ K : ℝ, 0 ≤ K ∧ ∀ j : ℕ, (j : ℝ) * ρ' ^ (j - 1) ≤ K * ρ ^ j) := by
  have hρ := Fact.out (p := 0 < ρ)
  set q := ρ' / ρ with hq
  have hq0 : 0 < q := div_pos hρ' hρ
  have hq1 : q < 1 := (div_lt_one hρ).2 h
  have hb := (tendsto_self_mul_const_pow_of_lt_one hq0.le hq1).bddAbove_range
  obtain ⟨K₀, hK₀⟩ := hb
  have hK₀' : ∀ n : ℕ, (n : ℝ) * q ^ n ≤ K₀ := fun n => hK₀ ⟨n, rfl⟩
  have hK0 : 0 ≤ K₀ := (hK₀' 0).trans' (by simp)
  refine ⟨K₀ / (q * ρ), by positivity, fun j => ?_⟩
  rcases j with _ | j
  · simp; positivity
  · have h1 := hK₀' (j + 1)
    have hρ'q : ρ' = q * ρ := by rw [hq]; field_simp
    have : ((j + 1 : ℕ) : ℝ) * ρ' ^ (j + 1 - 1) = ((j + 1 : ℕ) : ℝ) * q ^ (j + 1) / q * ρ ^ j := by
      rw [Nat.add_sub_cancel, hρ'q, mul_pow]; field_simp; ring
    rw [this]
    calc ((j + 1 : ℕ) : ℝ) * q ^ (j + 1) / q * ρ ^ j ≤ K₀ / q * ρ ^ j := by gcongr
      _ = K₀ / (q * ρ) * ρ ^ (j + 1) := by field_simp; ring
theorem wrong_hasDerivAt_ev_u (f : S ρ) {u : ℂ} (hu : ‖u‖ < ρ) (θ : ℝ) : ¬ (HasDerivAt (fun v : ℂ => evT v θ f)
      (∑' p : Idx, Alg.coef p f * ((p.1 : ℂ) * u ^ (p.1 - 1) * Complex.exp (Complex.I * (p.2 : ℂ) * (θ : ℂ)))) u) := by
  have hρ := Fact.out (p := 0 < ρ)
  set ρ' := (‖u‖ + ρ) / 2 with hρ'
  have hρ'0 : 0 < ρ' := by positivity
  have hρ'ρ : ρ' < ρ := by rw [hρ']; linarith
  have huρ' : ‖u‖ < ρ' := by rw [hρ']; linarith
  obtain ⟨K, hK0, hK⟩ := jpow_bound hρ'0 hρ'ρ
  have hsum : Summable fun p : Idx => ‖Alg.coef p f‖ * ((p.1 : ℝ) * ρ' ^ (p.1 - 1)) := by
    refine Summable.of_nonneg_of_le (fun p => by positivity) (fun p => ?_)
      ((Alg.summable_coef f).mul_left K)
    have := hK p.1
    simp only [wt_apply, pow_zero, mul_one]
    calc ‖Alg.coef p f‖ * ((p.1 : ℝ) * ρ' ^ (p.1 - 1)) ≤ ‖Alg.coef p f‖ * (K * ρ ^ p.1) :=
          mul_le_mul_of_nonneg_left this (norm_nonneg _)
      _ = K * (‖Alg.coef p f‖ * ρ ^ p.1) := by ring
  have := hasDerivAt_tsum_of_isPreconnected (𝕜 := ℂ) (u := fun p : Idx => ‖Alg.coef p f‖ * ((p.1 : ℝ) * ρ' ^ (p.1 - 1)))
    (g := fun (p : Idx) (v : ℂ) => Alg.coef p f * chi v θ p)
    (g' := fun (p : Idx) (v : ℂ) =>
      Alg.coef p f * ((p.1 : ℂ) * v ^ (p.1 - 1) * Complex.exp (Complex.I * (p.2 : ℂ) * (θ : ℂ))))
    (t := Metric.ball (0 : ℂ) ρ') (y₀ := u) (y := u) hsum Metric.isOpen_ball (convex_ball _ _).isPreconnected
    (fun p v _ => by
      have h1 := ((hasDerivAt_pow p.1 v).mul_const (Complex.exp (Complex.I * (p.2 : ℂ) * (θ : ℂ)))).const_mul
        (Alg.coef p f)
      simpa [chi, mul_assoc] using h1)
    (fun p v hv => by
      have hv' : ‖v‖ ≤ ρ' := (mem_ball_zero_iff.1 hv).le
      rw [norm_mul, norm_mul, norm_mul, norm_exp_I, mul_one, Complex.norm_natCast, norm_pow]
      refine mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (norm_nonneg v) hv' _)
        (Nat.cast_nonneg _)) (norm_nonneg _))
    (by simpa using huρ') (summable_chi hu.le θ f) (by simpa using huρ')
  exact this
theorem wrong_hasDerivAt_ev_θ (f : S ρ) {u : ℂ} (hu : ‖u‖ ≤ ρ) (θ : ℝ)
    (hμ : Summable fun p : Idx => ‖Alg.coef p f‖ * (|(p.2 : ℝ)| * ‖u‖ ^ p.1)) : ¬ (HasDerivAt (fun t : ℝ => evT u t f)
      (∑' p : Idx, Alg.coef p f * (u ^ p.1 * (Complex.I * (p.2 : ℂ) * Complex.exp (Complex.I * (p.2 : ℂ) * (θ : ℂ)))))
      θ) := by
  have := hasDerivAt_tsum (𝕜 := ℝ) (u := fun p : Idx => ‖Alg.coef p f‖ * (|(p.2 : ℝ)| * ‖u‖ ^ p.1))
    (g := fun (p : Idx) (t : ℝ) => Alg.coef p f * chi u t p)
    (g' := fun (p : Idx) (t : ℝ) =>
      Alg.coef p f * (u ^ p.1 * (Complex.I * (p.2 : ℂ) * Complex.exp (Complex.I * (p.2 : ℂ) * (t : ℂ)))))
    (y₀ := θ) hμ
    (fun p t => by
      have h1 : HasDerivAt (fun t : ℝ => Complex.exp (Complex.I * (p.2 : ℂ) * (t : ℂ)))
          (Complex.exp (Complex.I * (p.2 : ℂ) * (t : ℂ)) * (Complex.I * (p.2 : ℂ))) t := by
        have h0 : HasDerivAt (fun t : ℝ => (t : ℂ)) 1 t := Complex.ofRealCLM.hasDerivAt
        have := HasDerivAt.cexp (h0.const_mul (Complex.I * (p.2 : ℂ)))
        simpa using this
      have h2 := (h1.const_mul (u ^ p.1)).const_mul (Alg.coef p f)
      simp only [chi]
      convert h2 using 1
      ring)
    (fun p t => by
      simp only [norm_mul, norm_pow, norm_exp_I, Complex.norm_I, Complex.norm_intCast, one_mul, mul_one]
      exact le_of_eq (by ring))
    (summable_chi hu θ f) θ
  exact this
end DSS.NKAlgebra

-- NKLemma1
set_option linter.unusedSectionVars false
namespace DSS.NKAlgebra
open Complex Filter Topology
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_summable_dj (f : S ρ) {u : ℂ} (hu : ‖u‖ < ρ) : ¬ (Summable fun p : Idx => ‖Alg.coef p f‖ * ((p.1 : ℝ) * ‖u‖ ^ (p.1 - 1))) := by
  have hρ := Fact.out (p := 0 < ρ)
  set ρ' := (‖u‖ + ρ) / 2 with hρ'
  have hρ'0 : 0 < ρ' := by positivity
  have hρ'ρ : ρ' < ρ := by rw [hρ']; linarith
  have huρ' : ‖u‖ ≤ ρ' := by rw [hρ']; linarith
  obtain ⟨K, hK0, hK⟩ := jpow_bound hρ'0 hρ'ρ
  refine Summable.of_nonneg_of_le (fun p => by positivity) (fun p => ?_) ((Alg.summable_coef f).mul_left K)
  simp only [wt_apply, pow_zero, mul_one]
  calc ‖Alg.coef p f‖ * ((p.1 : ℝ) * ‖u‖ ^ (p.1 - 1)) ≤ ‖Alg.coef p f‖ * ((p.1 : ℝ) * ρ' ^ (p.1 - 1)) := by
        gcongr
    _ ≤ ‖Alg.coef p f‖ * (K * ρ ^ p.1) := mul_le_mul_of_nonneg_left (hK p.1) (norm_nonneg _)
    _ = K * (‖Alg.coef p f‖ * ρ ^ p.1) := by ring
theorem wrong_summable_j (f : S ρ) {u : ℂ} (hu : ‖u‖ < ρ) : ¬ (Summable fun p : Idx => ‖Alg.coef p f‖ * ((p.1 : ℝ) * ‖u‖ ^ p.1)) := by
  refine Summable.of_nonneg_of_le (fun p => by positivity) (fun p => ?_) ((summable_dj f hu).mul_left ‖u‖)
  obtain ⟨j, μ⟩ := p
  rcases j with _ | j
  · simp
  · simp only [Nat.add_sub_cancel, pow_succ]
    refine le_of_eq (by ring)
theorem wrong_u_mul_deriv (f : S ρ) (u : ℂ) (θ : ℝ) : ¬ (u * ∑' p : Idx, Alg.coef p f * ((p.1 : ℂ) * u ^ (p.1 - 1) * Complex.exp (Complex.I * (p.2 : ℂ) * (θ : ℂ))) =
      ∑' p : Idx, Alg.coef p f * ((p.1 : ℂ) * chi u θ p)) := by
  rw [← tsum_mul_left]
  refine tsum_congr fun p => ?_
  rcases hp : p.1 with _ | j
  · simp
  · simp only [chi, hp, Nat.add_sub_cancel, pow_succ]; ring
theorem wrong_tsum_lin (f : S ρ) {u : ℂ} (hu : ‖u‖ < ρ) (θ : ℝ) (a₁ a₂ : ℂ) : ¬ (∑' p : Idx, ((a₁ * (p.1 : ℂ) + a₂) * Alg.coef p f) * chi u θ p =
      a₁ * ∑' p : Idx, Alg.coef p f * ((p.1 : ℂ) * chi u θ p) + a₂ * ∑' p : Idx, Alg.coef p f * chi u θ p) := by
  have h1 : Summable fun p : Idx => Alg.coef p f * ((p.1 : ℂ) * chi u θ p) :=
    Summable.of_norm_bounded (summable_j f hu) fun p => by
      rw [norm_mul, norm_mul, norm_chi, Complex.norm_natCast]
  have h0 := summable_chi hu.le θ f
  rw [← tsum_mul_left, ← tsum_mul_left, ← (h1.mul_left a₁).tsum_add (h0.mul_left a₂)]
  refine tsum_congr fun p => ?_
  ring
theorem wrong_gen0 (f g : S ρ) {u : ℂ} (hu : ‖u‖ < ρ) (θ : ℝ) (a₁ a₂ b₁ b₂ : ℂ)
    (hid : ∀ p : Idx, (a₁ * (p.1 : ℂ) + a₂) * Alg.coef p f = (b₁ * (p.1 : ℂ) + b₂) * Alg.coef p g) : ¬ (∃ fu gu : ℂ, HasDerivAt (fun v : ℂ => evT v θ f) fu u ∧ HasDerivAt (fun v : ℂ => evT v θ g) gu u ∧
      a₁ * (u * fu) + a₂ * evT u θ f = b₁ * (u * gu) + b₂ * evT u θ g) := by
  refine ⟨_, _, hasDerivAt_ev_u f hu θ, hasDerivAt_ev_u g hu θ, ?_⟩
  rw [u_mul_deriv, u_mul_deriv]
  have h1 := tsum_lin f hu θ a₁ a₂
  have h2 := tsum_lin g hu θ b₁ b₂
  simp only [evT]
  rw [← h1, ← h2]
  exact tsum_congr fun p => by rw [hid p]
theorem wrong_norm_den_ge (a : ℝ) (μ : ℤ) (ω : ℝ) : ¬ (|(μ : ℝ)| * |ω| ≤ ‖((a : ℂ) + Complex.I * (μ : ℂ) * (ω : ℂ))‖) := by
  have := abs_mu_re_le a μ (ω : ℂ)
  simpa using this
theorem wrong_gen (f g : S ρ) {u : ℂ} (hu : ‖u‖ < ρ) (θ : ℝ) (a₁ a₂ b₁ b₂ ω : ℝ) (hω : ω ≠ 0)
    (hid : ∀ p : Idx, (((a₁ * (p.1 : ℝ) + a₂ : ℝ) : ℂ) + Complex.I * (p.2 : ℂ) * (ω : ℂ)) * Alg.coef p f =
      ((b₁ * (p.1 : ℝ) + b₂ : ℝ) : ℂ) * Alg.coef p g) : ¬ (∃ fu fθ gu : ℂ, HasDerivAt (fun v : ℂ => evT v θ f) fu u ∧ HasDerivAt (fun t : ℝ => evT u t f) fθ θ ∧
      HasDerivAt (fun v : ℂ => evT v θ g) gu u ∧
      (a₁ : ℂ) * (u * fu) + a₂ * evT u θ f + ω * fθ = b₁ * (u * gu) + b₂ * evT u θ g) := by
  have hωpos : 0 < |ω| := abs_pos.2 hω
  -- summability of `|μ| |f_p| |u|^j`
  have hμ : Summable fun p : Idx => ‖Alg.coef p f‖ * (|(p.2 : ℝ)| * ‖u‖ ^ p.1) := by
    have hg1 := summable_j g hu
    have hg0 : Summable fun p : Idx => ‖Alg.coef p g‖ * ‖u‖ ^ p.1 :=
      Summable.of_nonneg_of_le (fun p => by positivity) (fun p => by
        have := norm_chi_le hu.le θ p
        rw [norm_chi] at this
        exact mul_le_mul_of_nonneg_left this (norm_nonneg _)) (Alg.summable_coef g)
    refine Summable.of_nonneg_of_le (fun p => by positivity) (fun p => ?_)
      (((hg1.mul_left (|b₁| / |ω|)).add (hg0.mul_left (|b₂| / |ω|))))
    have h1 := norm_den_ge (a₁ * (p.1 : ℝ) + a₂) p.2 ω
    have h2 := congrArg norm (hid p)
    rw [norm_mul, norm_mul, Complex.norm_real, Real.norm_eq_abs] at h2
    have h3 : |(p.2 : ℝ)| * |ω| * ‖Alg.coef p f‖ ≤ |b₁ * (p.1 : ℝ) + b₂| * ‖Alg.coef p g‖ := by
      rw [← h2]; exact mul_le_mul_of_nonneg_right h1 (norm_nonneg _)
    have h4 : |b₁ * (p.1 : ℝ) + b₂| ≤ |b₁| * (p.1 : ℝ) + |b₂| := by
      calc _ ≤ |b₁ * (p.1 : ℝ)| + |b₂| := abs_add_le _ _
        _ = _ := by rw [abs_mul, abs_of_nonneg (Nat.cast_nonneg p.1 : (0 : ℝ) ≤ p.1)]
    have hu0 : 0 ≤ ‖u‖ ^ p.1 := by positivity
    calc ‖Alg.coef p f‖ * (|(p.2 : ℝ)| * ‖u‖ ^ p.1)
        = (|(p.2 : ℝ)| * |ω| * ‖Alg.coef p f‖) * ‖u‖ ^ p.1 / |ω| := by field_simp
      _ ≤ (|b₁ * (p.1 : ℝ) + b₂| * ‖Alg.coef p g‖) * ‖u‖ ^ p.1 / |ω| := by gcongr
      _ ≤ ((|b₁| * (p.1 : ℝ) + |b₂|) * ‖Alg.coef p g‖) * ‖u‖ ^ p.1 / |ω| := by gcongr
      _ = |b₁| / |ω| * (‖Alg.coef p g‖ * ((p.1 : ℝ) * ‖u‖ ^ p.1)) + |b₂| / |ω| * (‖Alg.coef p g‖ * ‖u‖ ^ p.1) := by
          field_simp
  refine ⟨_, _, _, hasDerivAt_ev_u f hu θ, hasDerivAt_ev_θ f hu.le θ hμ, hasDerivAt_ev_u g hu θ, ?_⟩
  rw [u_mul_deriv, u_mul_deriv]
  have h1 := tsum_lin f hu θ (a₁ : ℂ) (a₂ : ℂ)
  have h2 := tsum_lin g hu θ (b₁ : ℂ) (b₂ : ℂ)
  have hS2 : Summable fun p : Idx => Alg.coef p f * (u ^ p.1 * (Complex.I * (p.2 : ℂ) *
      Complex.exp (Complex.I * (p.2 : ℂ) * (θ : ℂ)))) :=
    Summable.of_norm_bounded hμ fun p => by
      simp only [norm_mul, norm_pow, norm_exp_I, Complex.norm_I, Complex.norm_intCast, one_mul, mul_one]
      exact le_of_eq (by ring)
  have h3 : ∑' p : Idx, (((a₁ : ℂ) * (p.1 : ℂ) + a₂ + Complex.I * (p.2 : ℂ) * (ω : ℂ)) * Alg.coef p f) * chi u θ p =
      (a₁ : ℂ) * ∑' p : Idx, Alg.coef p f * ((p.1 : ℂ) * chi u θ p) + a₂ * ∑' p : Idx, Alg.coef p f * chi u θ p +
        ω * ∑' p : Idx, Alg.coef p f * (u ^ p.1 * (Complex.I * (p.2 : ℂ) *
          Complex.exp (Complex.I * (p.2 : ℂ) * (θ : ℂ)))) := by
    have e1 : ∀ p : Idx, (((a₁ : ℂ) * (p.1 : ℂ) + a₂ + Complex.I * (p.2 : ℂ) * (ω : ℂ)) * Alg.coef p f) * chi u θ p =
        (((a₁ : ℂ) * (p.1 : ℂ) + a₂) * Alg.coef p f) * chi u θ p +
          (ω : ℂ) * (Alg.coef p f * (u ^ p.1 * (Complex.I * (p.2 : ℂ) * Complex.exp (Complex.I * (p.2 : ℂ) * (θ : ℂ))))) := by
      intro p; simp only [chi]; ring
    rw [tsum_congr e1, Summable.tsum_add, tsum_mul_left, h1]
    · have : Summable fun p : Idx => (((a₁ : ℂ) * (p.1 : ℂ) + a₂) * Alg.coef p f) * chi u θ p := by
        have := ((Summable.of_norm_bounded (summable_j f hu) fun p => by
          rw [norm_mul, norm_mul, norm_chi, Complex.norm_natCast] :
            Summable fun p : Idx => Alg.coef p f * ((p.1 : ℂ) * chi u θ p)).mul_left (a₁ : ℂ)).add
          ((summable_chi hu.le θ f).mul_left (a₂ : ℂ))
        exact this.congr fun p => by ring
      exact this
    · exact hS2.mul_left _
  simp only [evT]
  have h4 : ∑' p : Idx, (((a₁ : ℂ) * (p.1 : ℂ) + a₂ + Complex.I * (p.2 : ℂ) * (ω : ℂ)) * Alg.coef p f) * chi u θ p =
      ∑' p : Idx, (((b₁ : ℂ) * (p.1 : ℂ) + b₂) * Alg.coef p g) * chi u θ p :=
    tsum_congr fun p => by
      have := hid p
      push_cast at this
      rw [this]
  rw [← h3, h4]
  exact h2
theorem wrong_tsum_shift (F : Idx → ℂ) (h0 : ∀ μ : ℤ, F (0, μ) = 0) : ¬ (∑' p : Idx, F (p.1 + 1, p.2) = ∑' p : Idx, F p) := by
  refine Function.Injective.tsum_eq (g := fun p : Idx => (p.1 + 1, p.2)) ?_ ?_
  · intro p q h
    simp only [Prod.mk.injEq] at h
    exact Prod.ext (by omega) h.2
  · intro p hp
    obtain ⟨j, μ⟩ := p
    rcases j with _ | j
    · exact absurd (h0 μ) hp
    · exact ⟨(j, μ), rfl⟩
theorem wrong_hasDerivAt_ev_integ (E : S ρ) {u : ℂ} (hu : ‖u‖ < ρ) (θ : ℝ) : ¬ (HasDerivAt (fun v : ℂ => evT v θ (integ ρ 0 E)) (evT u θ E) u) := by
  have h := hasDerivAt_ev_u (integ ρ 0 E) hu θ
  convert h using 1
  have key := tsum_shift (fun p : Idx => Alg.coef p (integ ρ 0 E) *
    ((p.1 : ℂ) * u ^ (p.1 - 1) * Complex.exp (Complex.I * (p.2 : ℂ) * (θ : ℂ)))) (fun μ => by simp)
  rw [← key, evT]
  refine tsum_congr fun p => ?_
  obtain ⟨j, μ⟩ := p
  simp only [Nat.add_sub_cancel]
  rw [coef_integ]
  simp only [chi]
  have hj : ((j : ℂ) + 1) ≠ 0 := by exact_mod_cast Nat.succ_ne_zero j
  push_cast
  field_simp
theorem wrong_evT_half_period {u : ℂ} (θ : ℝ) {f : S ρ} (hf : sigma ρ f = -f) : ¬ (evT u (θ + Real.pi) f = -evT u θ f) := by
  unfold evT
  rw [← tsum_neg]
  refine tsum_congr fun p => ?_
  have h1 := congrArg (Alg.coef p) hf
  rw [coef_sigma, map_neg] at h1
  have h2 : chi u (θ + Real.pi) p = chi u θ p * (-1 : ℂ) ^ p.2 := by
    unfold chi
    push_cast
    rw [mul_add, show Complex.I * (p.2 : ℂ) * (θ : ℂ) + Complex.I * (p.2 : ℂ) * (Real.pi : ℂ) =
      Complex.I * (p.2 : ℂ) * (θ : ℂ) + (p.2 : ℂ) * ((Real.pi : ℂ) * Complex.I) by ring, Complex.exp_add,
      Complex.exp_int_mul, Complex.exp_pi_mul_I]
    ring
  rw [h2]
  calc Alg.coef p f * (chi u θ p * (-1 : ℂ) ^ p.2) = chi u θ p * ((-1 : ℂ) ^ p.2 * Alg.coef p f) := by ring
    _ = -(Alg.coef p f * chi u θ p) := by rw [h1]; ring
theorem wrong_evT_period {u : ℂ} (θ : ℝ) (f : S ρ) : ¬ (evT u (θ + 2 * Real.pi) f = evT u θ f) := by
  unfold evT
  refine tsum_congr fun p => ?_
  unfold chi
  push_cast
  rw [mul_add, Complex.exp_add]
  have : Complex.exp (Complex.I * (p.2 : ℂ) * (2 * (Real.pi : ℂ))) = 1 := by
    rw [show Complex.I * (p.2 : ℂ) * (2 * (Real.pi : ℂ)) = (p.2 : ℂ) * (2 * Real.pi * Complex.I) by ring]
    exact Complex.exp_int_mul_two_pi_mul_I p.2
  rw [this]; ring
theorem wrong_den_ne {a : ℝ} (ha : 0 < a) (μ : ℤ) {ω : ℝ} (hω : ω ≠ 0) : ¬ (((a : ℂ) + Complex.I * (μ : ℂ) * (ω : ℂ)) ≠ 0) := fun h =>
  ha.ne' ((den_eq_zero_iff a ha.le μ (ω : ℂ) (by simpa using hω)).1 h).1
theorem wrong_evT_add' {u : ℂ} (hu : ‖u‖ ≤ ρ) (θ : ℝ) (f g : S ρ) : ¬ (evT u θ (f + g) = evT u θ f + evT u θ g) :=
  (evCLM hu θ).map_add f g
theorem wrong_evT_sub' {u : ℂ} (hu : ‖u‖ ≤ ρ) (θ : ℝ) (f g : S ρ) : ¬ (evT u θ (f - g) = evT u θ f - evT u θ g) :=
  (evCLM hu θ).map_sub f g
theorem wrong_evT_smul' {u : ℂ} (hu : ‖u‖ ≤ ρ) (θ : ℝ) (a : ℂ) (f : S ρ) : ¬ (evT u θ (a • f) = a * evT u θ f) :=
  (evCLM hu θ).map_smul a f
theorem wrong_lemma1 {e : ℝ} (he : 0 ≤ e ∧ e < 1) {ω : ℝ} (hω : ω ≠ 0) {Y E : S ρ}
    (hE : E = Phi ρ e (ω : ℂ) Y E) (hY : Y = Aop ρ 0 e (ω : ℂ) (Gof ρ (ω : ℂ) Y E)) {u : ℂ} (hu : ‖u‖ < ρ) (θ : ℝ) : ¬ (Lemma1 e ω Y E u θ) := by
  unfold Lemma1
  have hωre : (ω : ℂ).re ≠ 0 := by simpa using hω
  have hue : ‖u‖ ≤ ρ := hu.le
  refine ⟨?_, ?_, ?_, ?_, fun f => evT_period θ f⟩
  · -- (a)
    obtain ⟨yu, yθ, gu, h1, h2, h3, h4⟩ := gen Y (Gof ρ (ω : ℂ) Y E) hu θ 2 1 (2 * e) (1 + e) ω hω (fun p => by
      obtain ⟨j, μ⟩ := p
      have h := congrArg (Alg.coef (j, μ)) hY
      rw [coef_Aop ρ 0 e (ω : ℂ) hωre] at h
      have hpos : (0 : ℝ) < 2 * (j : ℝ) + 1 := by positivity
      have hd := den_ne hpos μ hω
      push_cast at hd ⊢
      rw [h]
      field_simp
      ring)
    refine ⟨yu, yθ, gu, h1, h2, h3, ?_, ?_⟩
    · unfold Gof; exact evT_mul hue θ _ _
    · push_cast at h4; linear_combination h4
  · -- (b)
    obtain ⟨zu, zθ, wu, h1, h2, h3, h4⟩ := gen (uEl ρ * Zof ρ (ω : ℂ) Y E) (Wof ρ Y E) hu θ 2 0 2 0 ω hω (fun p => by
      obtain ⟨j, μ⟩ := p
      rw [uEl_mul]
      rcases j with _ | j
      · simp [coef_uMul_zero]
      · rw [coef_uMul_succ]
        unfold Zof
        rw [coef_Bop ρ 0 (ω : ℂ) hωre]
        have hpos : (0 : ℝ) < 2 * ((j : ℝ) + 1) := by positivity
        have hd := den_ne hpos μ hω
        push_cast at hd ⊢
        field_simp
        ring)
    refine ⟨zu, zθ, wu, h1, h2, h3, ?_, ?_, ?_⟩
    · rw [evT_mul hue θ, evT_U]
    · unfold Wof; exact evT_mul hue θ _ _
    · push_cast at h4; linear_combination h4
  · -- (c)
    set Q := Pof ρ e (ω : ℂ) Y E + (e1 e : ℂ) • (uEl ρ * (E * (Pof ρ e (ω : ℂ) Y E - E))) with hQ
    have hEQ : E = Hop ρ 0 e Q := hE
    obtain ⟨Eu, Qu, h1, h3, h4⟩ := gen0 E Q hu θ (2 * (e1 e : ℂ)) (1 + 2 * (e1 e : ℂ)) 0 1 (fun p => by
      obtain ⟨j, μ⟩ := p
      have h := congrArg (Alg.coef (j, μ)) hEQ
      rw [coef_Hop ρ 0 e he] at h
      have h0 : (0 : ℝ) ≤ e1 e := div_nonneg he.1 (by linarith [he.2])
      have hpos : (1 + (e1 e : ℂ) * (2 * (j : ℂ) + 2)) ≠ 0 := by
        have : (1 + e1 e * (2 * (j : ℝ) + 2) : ℝ) ≠ 0 := by positivity
        exact_mod_cast this
      simp only
      have hD : (2 * (e1 e : ℂ) * (j : ℂ) + (1 + 2 * (e1 e : ℂ))) = 1 + (e1 e : ℂ) * (2 * (j : ℂ) + 2) := by ring
      rw [h, hD, zero_mul, zero_add, one_mul, ← mul_assoc, mul_one_div_cancel hpos, one_mul])
    refine ⟨Eu, h1, ?_⟩
    have hv : evT u θ Q = (1 / 2 : ℂ) * (evT u θ Y * evT u θ Y + e * (u * (evT u θ (Zof ρ (ω : ℂ) Y E) *
        evT u θ (Zof ρ (ω : ℂ) Y E)))) + (e1 e : ℂ) * (u * (evT u θ E * ((1 / 2 : ℂ) * (evT u θ Y * evT u θ Y +
        e * (u * (evT u θ (Zof ρ (ω : ℂ) Y E) * evT u θ (Zof ρ (ω : ℂ) Y E)))) - evT u θ E))) := by
      have hP : evT u θ (Pof ρ e (ω : ℂ) Y E) = (1 / 2 : ℂ) * (evT u θ Y * evT u θ Y + e * (u *
          (evT u θ (Zof ρ (ω : ℂ) Y E) * evT u θ (Zof ρ (ω : ℂ) Y E)))) := by
        unfold Pof
        rw [evT_smul' hue, evT_add' hue, evT_smul' hue, evT_mul hue, evT_mul hue, evT_mul hue, evT_U]
      rw [hQ, evT_add' hue, evT_smul' hue, evT_mul hue, evT_U, evT_mul hue, evT_sub' hue, hP]
    rw [← hv]
    linear_combination h4
  · -- (d)
    have hI := hasDerivAt_ev_integ E hu θ
    have hexp := (hI.const_mul (1 / 2 : ℂ)).cexp
    have hn : ∀ᶠ v in 𝓝 u, ‖v‖ < ρ := (isOpen_lt continuous_norm continuous_const).mem_nhds hu
    have heq : (fun v : ℂ => evT v θ (cOf ρ E)) =ᶠ[𝓝 u] fun v : ℂ => Complex.exp ((1 / 2 : ℂ) * evT v θ (integ ρ 0 E)) := by
      filter_upwards [hn] with v hv
      unfold cOf
      rw [evT_exp hv.le, evT_smul' hv.le]
    refine ⟨_, hexp.congr_of_eventuallyEq heq, ?_⟩
    have hc : evT u θ (cOf ρ E) = Complex.exp ((1 / 2 : ℂ) * evT u θ (integ ρ 0 E)) := by
      unfold cOf; rw [evT_exp hue, evT_smul' hue]
    rw [hc]; ring
theorem wrong_lemma1_of_zero {e : ℝ} (he : 0 ≤ e ∧ e < 1) {ω : ℝ} (hω : ω ≠ 0) {Y : S ρ}
    (hex : ∃ E, E = Phi ρ e (ω : ℂ) Y E) (hz : (Fmap ρ e (Y, (ω : ℂ))).1 = 0) {u : ℂ} (hu : ‖u‖ < ρ) (θ : ℝ) : ¬ (Lemma1 e ω Y (Efix ρ e (ω : ℂ) Y) u θ) :=
  lemma1 he hω (Efix_spec ρ e (ω : ℂ) Y (existsUnique_of_exists e (ω : ℂ) Y hex)) (sub_eq_zero.1 hz) hu θ
end DSS.NKAlgebra
