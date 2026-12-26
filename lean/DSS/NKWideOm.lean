import DSS.NKWideB

/-!
# The column of `ω` (proof/A_all.md §3 "The column of ω", §7; nk_point.py:344-346, nk_box.py:102-125; row 84; #1329)

The unit vector `(0, 1)` of `𝒜₁ × ℂ`: `F′(0,1) = (−(A δG + Ȧ G), 0)` with `δG = c·Id·Z + c(B(Id W) + Ḃ W)`, `Ȧ = ∂_ωA`, `Ḃ = ∂_ωB`
(`Bder`, `Ader`). The field's derivative `d` solves `d = H(Z₁ (B(W Id) + Ḃ W) + R₁ d)`.

* `coef_Bder`, `norm_Bder_le`: `Ḃ f = −gg · B f`, so `‖Ḃ f‖ ≤ ‖B f‖/|ω|`.
* `hasDerivAt_Qc_om`: `∂_ω Q = Z₁ Ḃ W` (the complex version; `Qc_real`, `Z1c_real` give the real one).
-/

set_option linter.unusedSectionVars false

namespace DSS.NKWideOm

open DSS.NKAlgebra DSS.NKHigh DSS.NKWide DSS.NKWideColumn DSS.NKWideBound DSS.NKWideDelta DSS.NKWideTau DSS.NKWideTau2
  DSS.NKWideTau3 DSS.NKWideTau4 DSS.NKWideB DSS.NKComplexE DSS.NKComplexCol Filter Topology Metric Set

variable {ρ : ℝ} [Fact (0 < ρ)]

theorem coef_Bder (ω : ℂ) (f : S ρ) (j : ℕ) (μ : ℤ) :
    Alg.coef (j, μ) (Bder ρ ω f) = -(gg aB ω (j + 1, μ) * rr aB ω (j + 1, μ)) * Alg.coef (j + 1, μ) f := by
  unfold Bder
  rw [ContinuousLinearMap.comp_apply, coef_shiftDown, coef_diagA]
  simp

/-- **`‖Ḃ f‖ ≤ ‖B f‖/|ω|`**. -/
theorem norm_Bder_le {ω : ℝ} (hω : ω ≠ 0) (f : S ρ) : ‖Bder ρ (ω : ℂ) f‖ ≤ 1 / |ω| * ‖Bop ρ 0 (ω : ℂ) f‖ := by
  have hre : (ω : ℂ).re ≠ 0 := by simpa using hω
  rw [← bd_wt_iff]
  refine Bd.of_le (g := Bop ρ 0 (ω : ℂ) f) (fun p => ?_) ((bd_wt_iff.2 le_rfl).scale (c := 1 / |ω|) (by positivity))
  obtain ⟨j, μ⟩ := p
  rw [coef_Bder (ω : ℂ), coef_Bop ρ 0 (ω : ℂ) hre]
  have hrr : rr aB (ω : ℂ) (j + 1, μ) = (2 * (j + 1 : ℂ)) / ((2 * (j + 1) : ℂ) + Complex.I * μ * (ω : ℂ)) := by
    rw [rr_apply aB aB_nonneg (ω : ℂ) hre]
    unfold rrf aB
    push_cast
    ring_nf
  have hgg : ‖gg aB (ω : ℂ) (j + 1, μ)‖ ≤ 1 / |ω| := by
    have := BoundedContinuousFunction.norm_coe_le_norm (gg aB (ω : ℂ)) (j + 1, μ)
    refine this.trans ((norm_gg_le aB aB_nonneg (ω : ℂ) hre).trans ?_)
    simp
  rw [← hrr]
  simp only [norm_mul, norm_neg]
  have h0 : 0 ≤ ‖rr aB (ω : ℂ) (j + 1, μ)‖ * ‖Alg.coef (j + 1, μ) f‖ * ρ ^ (j, μ).1 :=
    mul_nonneg (mul_nonneg (norm_nonneg _) (norm_nonneg _)) (pow_nonneg (Fact.out : 0 < ρ).le _)
  calc ‖gg aB (ω : ℂ) (j + 1, μ)‖ * ‖rr aB (ω : ℂ) (j + 1, μ)‖ * ‖Alg.coef (j + 1, μ) f‖ * ρ ^ (j, μ).1
      = ‖gg aB (ω : ℂ) (j + 1, μ)‖ * (‖rr aB (ω : ℂ) (j + 1, μ)‖ * ‖Alg.coef (j + 1, μ) f‖ * ρ ^ (j, μ).1) := by ring
    _ ≤ 1 / |ω| * (‖rr aB (ω : ℂ) (j + 1, μ)‖ * ‖Alg.coef (j + 1, μ) f‖ * ρ ^ (j, μ).1) := mul_le_mul_of_nonneg_right hgg h0
    _ = _ := by ring

theorem hasDerivAt_Zof_om (ω : ℂ) (hω : ω.re ≠ 0) (Y E : S ρ) :
    HasDerivAt (fun t : ℂ => Zof ρ (ω + t) Y E) (Bder ρ ω (Wof ρ Y E)) 0 := by
  have h1 : HasFDerivAt (fun t : ℂ => ω + t) (ContinuousLinearMap.id ℂ ℂ) (0 : ℂ) := by
    simpa using (hasFDerivAt_id (0 : ℂ)).const_add ω
  have hb : HasFDerivAt (fun ω : ℂ => Bop ρ 0 ω) (ContinuousLinearMap.smulRight (1 : ℂ →L[ℂ] ℂ) (Bder ρ ω)) (ω + 0) := by
    rw [add_zero]; exact (hasDerivAt_Bop ρ 0 ω hω).hasFDerivAt
  have h2 := HasFDerivAt.comp (g := fun ω : ℂ => Bop ρ 0 ω) (0 : ℂ) hb h1
  have h3 := h2.clm_apply (hasFDerivAt_const (Wof ρ Y E) (0 : ℂ))
  have h4 := h3.hasDerivAt
  refine h4.congr_deriv ?_
  simp

/-- **`∂_ω Q = Z₁ Ḃ W`** (a complex `e`). -/
theorem hasDerivAt_Qc_om (e ω : ℂ) (hω : ω.re ≠ 0) (Y E : S ρ) :
    HasDerivAt (fun t : ℂ => Qc e (ω + t) Y E) (Z1c e ω Y E * Bder ρ ω (Wof ρ Y E)) 0 := by
  have hZ := hasDerivAt_Zof_om ω hω Y E
  have hZZ := hZ.mul hZ
  simp only [add_zero] at hZZ
  have hP : HasDerivAt (fun t : ℂ => PofC ρ e (ω + t) Y E)
      (e • (uEl ρ * (Zof ρ ω Y E * Bder ρ ω (Wof ρ Y E)))) 0 := by
    have h1 := ((hZZ.const_mul (uEl ρ)).const_smul e).const_add (Y * Y) |>.const_smul (1 / 2 : ℂ)
    have h2 : (algebraMap ℂ (S ρ) (1 / 2 : ℂ)) * 2 = 1 := by
      rw [← map_ofNat (algebraMap ℂ (S ρ)), ← map_mul]; norm_num
    have h3 := h1.congr_deriv (g' := e • (uEl ρ * (Zof ρ ω Y E * Bder ρ ω (Wof ρ Y E)))) (by
      simp only [Algebra.smul_def]
      linear_combination ((algebraMap ℂ (S ρ)) e * (uEl ρ * (Zof ρ ω Y E * Bder ρ ω (Wof ρ Y E)))) * h2)
    refine h3.congr_of_eventuallyEq (Filter.Eventually.of_forall fun t => ?_)
    simp only [PofC, Pi.smul_apply, Pi.mul_apply]
  have hQ : HasDerivAt (fun t : ℂ => PofC ρ e (ω + t) Y E + (e / (1 - e)) • (uEl ρ * (E * (PofC ρ e (ω + t) Y E - E))))
      ((1 + (e / (1 - e)) • (uEl ρ * E)) * (e • (uEl ρ * (Zof ρ ω Y E * Bder ρ ω (Wof ρ Y E))))) 0 := by
    have h1 := hP.add (((hP.sub_const E).const_mul E |>.const_mul (uEl ρ)).const_smul (e / (1 - e)))
    refine h1.congr_deriv ?_
    simp only [Algebra.smul_def]; ring
  refine hQ.congr_deriv ?_
  unfold Z1c
  simp only [Algebra.smul_def]; ring

/-- `∂_ω A_e` for a complex `e`. -/
noncomputable def AderC (ρ : ℝ) [Fact (0 < ρ)] (e ω : ℂ) : S ρ →L[ℂ] S ρ := diagA (nuBC e * (-(gg aA ω * rr aA ω)))

theorem AderC_real (e : ℝ) (ω : ℂ) : AderC ρ (e : ℂ) ω = Ader ρ e ω := by
  unfold AderC Ader; rw [nuBC_real]

theorem hasDerivAt_AopC (e ω : ℂ) (hω : ω.re ≠ 0) : HasDerivAt (fun ω => AopC ρ e ω) (AderC ρ e ω) ω := by
  have h1 := HasDerivAt.const_mul (nuBC e) (hasDerivAt_rr aA aA_nonneg ω hω)
  exact HasFDerivAt.comp_hasDerivAt ω (l := (diagCLM (w := wt ρ 0))) (f := fun ω => nuBC e * rr aA ω)
    (diagCLM (w := wt ρ 0)).hasFDerivAt h1

/-- `δG` of the column of `ω`: `δG(E, 0; a) + c Ḃ W`. -/
noncomputable def deltaGom (ω : ℂ) (Y E a : S ρ) : S ρ := deltaG ω Y E 0 a + cOf ρ E * Bder ρ ω (Wof ρ Y E)

/-- **`d/dt G(ω + t, E + t a) = δG_ω`**. -/
theorem hasDerivAt_Gof_om (ω : ℂ) (hω : ω.re ≠ 0) (Y E a : S ρ) :
    HasDerivAt (fun t : ℂ => Gof ρ (ω + t) Y (E + t • a)) (deltaGom ω Y E a) 0 := by
  have hc := hasDerivAt_cOf E a
  have hW := hc.mul_const Y
  have h1 : HasFDerivAt (fun t : ℂ => ω + t) (ContinuousLinearMap.id ℂ ℂ) (0 : ℂ) := by
    simpa using (hasFDerivAt_id (0 : ℂ)).const_add ω
  have hb : HasFDerivAt (fun ω : ℂ => Bop ρ 0 ω) (ContinuousLinearMap.smulRight (1 : ℂ →L[ℂ] ℂ) (Bder ρ ω)) (ω + 0) := by
    rw [add_zero]; exact (hasDerivAt_Bop ρ 0 ω hω).hasFDerivAt
  have h2 := HasFDerivAt.comp (g := fun ω : ℂ => Bop ρ 0 ω) (0 : ℂ) hb h1
  have hZ := (h2.clm_apply hW.hasFDerivAt).hasDerivAt
  have hG := hc.mul hZ
  simp only [zero_smul, add_zero] at hG
  refine hG.congr_deriv ?_
  unfold deltaGom deltaG Zof Wof
  simp
  rw [mul_add, mul_smul_comm]
  abel

section Real

theorem e_div_real (e : ℝ) : ((e : ℂ) / (1 - (e : ℂ))) = ((e1 e : ℝ) : ℂ) := by unfold e1; push_cast; ring

theorem Z1c_real (e : ℝ) (ω : ℂ) (Y E : S ρ) : Z1c (e : ℂ) ω Y E = Z1of e ω Y E := by
  unfold Z1c Z1of; rw [e_div_real]

theorem R1c_real (e : ℝ) (ω : ℂ) (Y E : S ρ) : R1c (e : ℂ) ω Y E = R1of e ω Y E := by
  unfold R1c R1of; rw [e_div_real]; rfl

theorem Y1c_real (e : ℝ) (Y E : S ρ) : Y1c (e : ℂ) Y E = Y1of e Y E := by
  unfold Y1c Y1of; rw [e_div_real]

theorem Qc_real (e : ℝ) (ω : ℂ) (Y E : S ρ) : Qc (e : ℂ) ω Y E = Qof e ω Y E := by
  unfold Qc Qof; rw [e_div_real]; rfl

/-- `S` of the column of `ω`: `Z₁ (B(W ½∫d) + Ḃ W) + R₁ d`. -/
noncomputable def Som (e ω : ℂ) (Y E d : S ρ) : S ρ :=
  Z1c e ω Y E * (Bop ρ 0 ω (Wof ρ Y E * Id' d) + Bder ρ ω (Wof ρ Y E)) + R1c e ω Y E * d

theorem Som_eq_add {H : S ρ →L[ℂ] S ρ} (e ω : ℂ) (Y E d : S ρ) :
    H (Z1c e ω Y E * Bop ρ 0 ω (Wof ρ Y E * Id' d) + R1c e ω Y E * d) + H (Z1c e ω Y E * Bder ρ ω (Wof ρ Y E)) =
      H (Som e ω Y E d) := by
  rw [← map_add]; congr 1; unfold Som; ring

/-- **The real field's derivative in the column of `ω`**: `d = H(Z₁(B(W ½∫d) + Ḃ W) + R₁ d)`. -/
theorem real_d_om {e : ℝ} {x₀ : S ρ × ℂ} {E₀ : S ρ} {ε : ℝ} {q : NNReal} (h : FieldContr e x₀ E₀ ε q) {dE : S ρ × ℂ →L[ℂ] S ρ}
    (hLeq : ∀ k, dE k - fderiv ℂ (PhiJ ρ e) (E₀, x₀) (dE k, 0) = fderiv ℂ (PhiJ ρ e) (E₀, x₀) (0, k)) :
    dE ((0 : S ρ), (1 : ℂ)) = Hop ρ 0 e (Som (e : ℂ) x₀.2 x₀.1 E₀ (dE ((0 : S ρ), (1 : ℂ)))) := by
  have hdiff := differentiableAt_PhiJ (ρ := ρ) e (E₀, x₀) h.re
  have hD : fderiv ℂ (PhiJ ρ e) (E₀, x₀) (0, ((0 : S ρ), (1 : ℂ))) =
      Hop ρ 0 e (Z1c (e : ℂ) x₀.2 x₀.1 E₀ * Bder ρ x₀.2 (Wof ρ x₀.1 E₀)) := by
    have hd : HasDerivAt (fun t : ℂ => PhiJ ρ e (E₀, (x₀.1, x₀.2 + t)))
        (fderiv ℂ (PhiJ ρ e) (E₀, x₀) (0, ((0 : S ρ), (1 : ℂ)))) 0 := by
      have h1 : HasDerivAt (fun t : ℂ => ((E₀, (x₀.1, x₀.2 + t)) : S ρ × (S ρ × ℂ))) (0, ((0 : S ρ), (1 : ℂ))) 0 := by
        refine HasDerivAt.prodMk (hasDerivAt_const _ _) (HasDerivAt.prodMk (hasDerivAt_const _ _) ?_)
        simpa using (hasDerivAt_id (0 : ℂ)).const_add x₀.2
      have h2 : HasFDerivAt (PhiJ ρ e) (fderiv ℂ (PhiJ ρ e) (E₀, x₀))
          ((fun t : ℂ => ((E₀, (x₀.1, x₀.2 + t)) : S ρ × (S ρ × ℂ))) 0) := by simpa using hdiff.hasFDerivAt
      exact h2.comp_hasDerivAt (0 : ℂ) h1
    have he : (fun t : ℂ => PhiJ ρ e (E₀, (x₀.1, x₀.2 + t))) = fun t : ℂ => Hop ρ 0 e (Qc (e : ℂ) (x₀.2 + t) x₀.1 E₀) := by
      funext t; simp only [PhiJ]; rw [Qc_real]; rfl
    rw [he] at hd
    exact hd.unique ((Hop ρ 0 e).hasFDerivAt.comp_hasDerivAt (0 : ℂ) (hasDerivAt_Qc_om (e : ℂ) x₀.2 h.re x₀.1 E₀))
  have h1 := hLeq ((0 : S ρ), (1 : ℂ))
  rw [D_E_apply h, hD] at h1
  have h2 : dE ((0 : S ρ), (1 : ℂ)) = dPhiE e x₀.2 x₀.1 E₀ (dE ((0 : S ρ), (1 : ℂ))) +
      Hop ρ 0 e (Z1c (e : ℂ) x₀.2 x₀.1 E₀ * Bder ρ x₀.2 (Wof ρ x₀.1 E₀)) := by rw [← h1]; abel
  have e1 : dPhiE e x₀.2 x₀.1 E₀ (dE ((0 : S ρ), (1 : ℂ))) = Hop ρ 0 e (Z1c (e : ℂ) x₀.2 x₀.1 E₀ *
      Bop ρ 0 x₀.2 (Wof ρ x₀.1 E₀ * Id' (dE ((0 : S ρ), (1 : ℂ)))) + R1c (e : ℂ) x₀.2 x₀.1 E₀ * dE ((0 : S ρ), (1 : ℂ))) := by
    rw [Z1c_real, R1c_real]; rfl
  calc dE ((0 : S ρ), (1 : ℂ)) = _ := h2
    _ = _ := by rw [e1]
    _ = _ := Som_eq_add (H := Hop ρ 0 e) (e : ℂ) x₀.2 x₀.1 E₀ (dE ((0 : S ρ), (1 : ℂ)))

end Real

/-- **The derivative of `F̃` in the direction `(a, (0, 1), 0)`**: `(−(A_e δG_ω + Ȧ G), 0)`. -/
theorem fderiv_FJ_om {e ω : ℂ} (hω : ω.re ≠ 0) {Y E : S ρ} (hdiff : DifferentiableAt ℂ (FJ ρ) ((E, (Y, ω), e) : T3 ρ)) (a : S ρ) :
    fderiv ℂ (FJ ρ) ((E, (Y, ω), e) : T3 ρ) (a, ((0 : S ρ), (1 : ℂ)), 0) =
      (-(AopC ρ e ω (deltaGom ω Y E a) + AderC ρ e ω (Gof ρ ω Y E)), 0) := by
  have h1 : HasDerivAt (fun t : ℂ => ((E + t • a, (Y, ω + t), e) : T3 ρ)) (a, ((0 : S ρ), (1 : ℂ)), 0) 0 := by
    refine HasDerivAt.prodMk ?_ (HasDerivAt.prodMk (HasDerivAt.prodMk (hasDerivAt_const _ _) ?_) (hasDerivAt_const _ _))
    · simpa using HasDerivAt.const_add E (HasDerivAt.smul_const (hasDerivAt_id (0 : ℂ)) a)
    · simpa using (hasDerivAt_id (0 : ℂ)).const_add ω
  have h2 : HasFDerivAt (FJ ρ) (fderiv ℂ (FJ ρ) ((E, (Y, ω), e) : T3 ρ))
      ((fun t : ℂ => ((E + t • a, (Y, ω + t), e) : T3 ρ)) 0) := by simpa using hdiff.hasFDerivAt
  have hd := h2.comp_hasDerivAt (0 : ℂ) h1
  have hs : HasFDerivAt (fun t : ℂ => ω + t) (ContinuousLinearMap.id ℂ ℂ) (0 : ℂ) := by
    simpa using (hasFDerivAt_id (0 : ℂ)).const_add ω
  have hb : HasFDerivAt (fun ω : ℂ => AopC ρ e ω) (ContinuousLinearMap.smulRight (1 : ℂ →L[ℂ] ℂ) (AderC ρ e ω)) (ω + 0) := by
    rw [add_zero]; exact (hasDerivAt_AopC e ω hω).hasFDerivAt
  have hA := HasFDerivAt.comp (g := fun ω : ℂ => AopC ρ e ω) (0 : ℂ) hb hs
  have hAG := (hA.clm_apply (hasDerivAt_Gof_om ω hω Y E a).hasFDerivAt).hasDerivAt
  have hF : HasDerivAt (fun t : ℂ => FJ ρ ((E + t • a, (Y, ω + t), e) : T3 ρ))
      (-(AopC ρ e ω (deltaGom ω Y E a) + AderC ρ e ω (Gof ρ ω Y E)), 0) 0 := by
    have h3 : HasDerivAt (fun t : ℂ => Y - AopC ρ e (ω + t) (Gof ρ (ω + t) Y (E + t • a)))
        (-(AopC ρ e ω (deltaGom ω Y E a) + AderC ρ e ω (Gof ρ ω Y E))) 0 := by
      have := (hasDerivAt_const (0 : ℂ) Y).sub hAG
      refine this.congr_deriv ?_
      simp [add_comm]
    exact h3.prodMk (by convert hasDerivAt_const (0 : ℂ) (Alg.coef ((0 : ℕ), (1 : ℤ)) Y + Alg.coef ((0 : ℕ), (-1 : ℤ)) Y) using 1)
  exact hd.unique hF

theorem PhiE_om_applyC {N₀ : ℕ} {e ω : ℂ} (hω : ω.re ≠ 0) {Y E : S ρ} (hdiff : DifferentiableAt ℂ (PhiE ρ N₀ e) (E, (Y, ω))) :
    fderiv ℂ (PhiE ρ N₀ e) (E, (Y, ω)) (0, ((0 : S ρ), (1 : ℂ))) = HopT ρ N₀ e (Z1c e ω Y E * Bder ρ ω (Wof ρ Y E)) := by
  have hd : HasDerivAt (fun t : ℂ => PhiE ρ N₀ e (E, (Y, ω + t))) (fderiv ℂ (PhiE ρ N₀ e) (E, (Y, ω)) (0, ((0 : S ρ), (1 : ℂ)))) 0 := by
    have h1 : HasDerivAt (fun t : ℂ => ((E, (Y, ω + t)) : S ρ × (S ρ × ℂ))) (0, ((0 : S ρ), (1 : ℂ))) 0 := by
      refine HasDerivAt.prodMk (hasDerivAt_const _ _) (HasDerivAt.prodMk (hasDerivAt_const _ _) ?_)
      simpa using (hasDerivAt_id (0 : ℂ)).const_add ω
    have h2 : HasFDerivAt (PhiE ρ N₀ e) (fderiv ℂ (PhiE ρ N₀ e) (E, (Y, ω)))
        ((fun t : ℂ => ((E, (Y, ω + t)) : S ρ × (S ρ × ℂ))) 0) := by simpa using hdiff.hasFDerivAt
    exact h2.comp_hasDerivAt (0 : ℂ) h1
  have he : (fun t : ℂ => PhiE ρ N₀ e (E, (Y, ω + t))) = fun t : ℂ => HopT ρ N₀ e (Qc e (ω + t) Y E) := rfl
  rw [he] at hd
  exact hd.unique ((HopT ρ N₀ e).hasFDerivAt.comp_hasDerivAt (0 : ℂ) (hasDerivAt_Qc_om e ω hω Y E))

section TildeOm

variable {N₀ : ℕ} {U : Set ℂ} {x₀ : ℂ → S ρ × ℂ} {E₁ : S ρ} {ε₁ q R' : ℝ}

/-- **The column of `ω` of `F̃′` at a complex `e`**: the equation of `d̃`, the contraction of its linear part and the column
`(−(A_e δG_ω + Ȧ G), 0)`. -/
theorem tilde_d_om (h : CNums N₀ U x₀ E₁ ε₁ q R') {e : ℂ} (he : e ∈ U) {Y : S ρ} {ω : ℂ} (hω : ω.re ≠ 0) (hx : x₀ e = (Y, ω)) :
    ∃ L : S ρ × ℂ →L[ℂ] S ρ, HasFDerivAt (EfT ρ N₀ E₁ ε₁ e) L (x₀ e) ∧
      L ((0 : S ρ), (1 : ℂ)) = HopT ρ N₀ e (Som e ω Y (EfT ρ N₀ E₁ ε₁ e (x₀ e)) (L ((0 : S ρ), (1 : ℂ)))) ∧
      colT ρ N₀ E₁ ε₁ e (x₀ e) ((0 : S ρ), (1 : ℂ)) =
        (-(AopC ρ e ω (deltaGom ω Y (EfT ρ N₀ E₁ ε₁ e (x₀ e)) (L ((0 : S ρ), (1 : ℂ)))) + AderC ρ e ω (Gof ρ ω Y (EfT ρ N₀ E₁ ε₁ e (x₀ e)))), 0) := by
  obtain ⟨L, hL, hLeq, hAle⟩ := hasFDerivAt_EfT h he
  set Et := EfT ρ N₀ E₁ ε₁ e (x₀ e) with hEt
  have hdiff : DifferentiableAt ℂ (PhiE ρ N₀ e) (Et, (Y, ω)) := by
    have := differentiableAt_PhiE h he Et
    rwa [hx] at this
  refine ⟨L, hL, ?_, ?_⟩
  · have h1 := hLeq ((0 : S ρ), (1 : ℂ))
    rw [hx] at h1
    rw [PhiE_E_applyC hdiff, PhiE_om_applyC hω hdiff] at h1
    have h2 : L ((0 : S ρ), (1 : ℂ)) = HopT ρ N₀ e (Z1c e ω Y Et * Bop ρ 0 ω (Wof ρ Y Et * Id' (L ((0 : S ρ), (1 : ℂ)))) +
        R1c e ω Y Et * L ((0 : S ρ), (1 : ℂ))) + HopT ρ N₀ e (Z1c e ω Y Et * Bder ρ ω (Wof ρ Y Et)) := by
      rw [← h1]; abel
    calc L ((0 : S ρ), (1 : ℂ)) = _ := h2
      _ = _ := Som_eq_add (H := HopT ρ N₀ e) e ω Y Et (L ((0 : S ρ), (1 : ℂ)))
  · rw [colT_eq h he ((0 : S ρ), (1 : ℂ)), ← L_eq_dT h he ((0 : S ρ), (1 : ℂ)) hLeq]
    have hγ : gam ρ N₀ x₀ E₁ ε₁ e = ((Et, (Y, ω), e) : T3 ρ) := Prod.ext rfl (Prod.ext hx rfl)
    rw [hγ]
    have hFd : DifferentiableAt ℂ (FJ ρ) ((Et, (Y, ω), e) : T3 ρ) := by
      have := (contDiffAt_FJ (t := ((Et, (Y, ω), e) : T3 ρ)) (by simpa [hx] using (h.good e he).1)).differentiableAt (by simp)
      exact this
    exact fderiv_FJ_om hω hFd (L ((0 : S ρ), (1 : ℂ)))

/-- The linear part of the equation of `d̃`, in norm: `‖H̃(Z₁ B(W ½∫g) + R₁ g)‖ ≤ q ‖g‖`. -/
theorem lin_part_bound {N₀ : ℕ} {e ω : ℂ} {Y E : S ρ} {Wb z1b r1b kB gH : ℝ} (hW : ‖Wof ρ Y E‖ ≤ Wb) (hZ1 : ‖Z1c e ω Y E‖ ≤ z1b)
    (hR1 : ‖R1c e ω Y E‖ ≤ r1b) (hB : ‖Bop ρ 0 ω‖ ≤ kB / ρ) (hH : ‖HopT ρ N₀ e‖ ≤ gH) (g : S ρ) :
    ‖HopT ρ N₀ e (Z1c e ω Y E * Bop ρ 0 ω (Wof ρ Y E * Id' g) + R1c e ω Y E * g)‖ ≤ qEll gH kB z1b Wb r1b * ‖g‖ := by
  have hρ : 0 < ρ := Fact.out
  have hkB : 0 ≤ kB / ρ := (norm_nonneg _).trans hB
  have hWb : 0 ≤ Wb := (norm_nonneg _).trans hW
  have hz1 : 0 ≤ z1b := (norm_nonneg _).trans hZ1
  have hgH : 0 ≤ gH := (norm_nonneg _).trans hH
  have hBapp : ∀ f : S ρ, ‖Bop ρ 0 ω f‖ ≤ kB / ρ * ‖f‖ := fun f =>
    ((Bop ρ 0 ω).le_opNorm f).trans (mul_le_mul_of_nonneg_right hB (norm_nonneg _))
  refine ((HopT ρ N₀ e).le_opNorm _).trans ?_
  refine (mul_le_mul_of_nonneg_right hH (norm_nonneg _)).trans ?_
  have t1 : ‖Z1c e ω Y E * Bop ρ 0 ω (Wof ρ Y E * Id' g)‖ ≤ z1b * (kB / ρ * (Wb * (ρ / 2 * ‖g‖))) :=
    (norm_mul_le _ _).trans (mul_le_mul hZ1 ((hBapp _).trans (mul_le_mul_of_nonneg_left
      ((norm_mul_le _ _).trans (mul_le_mul hW (norm_Id'_le g) (norm_nonneg _) hWb)) hkB)) (norm_nonneg _) hz1)
  have t2 : ‖R1c e ω Y E * g‖ ≤ r1b * ‖g‖ := (norm_mul_le _ _).trans (mul_le_mul_of_nonneg_right hR1 (norm_nonneg _))
  have : ‖Z1c e ω Y E * Bop ρ 0 ω (Wof ρ Y E * Id' g) + R1c e ω Y E * g‖ ≤ (kB * z1b * Wb / 2 + r1b) * ‖g‖ := by
    refine (norm_add_le _ _).trans ?_
    have e1 : z1b * (kB / ρ * (Wb * (ρ / 2 * ‖g‖))) = kB * z1b * Wb / 2 * ‖g‖ := by field_simp
    linarith
  unfold qEll
  calc gH * ‖Z1c e ω Y E * Bop ρ 0 ω (Wof ρ Y E * Id' g) + R1c e ω Y E * g‖ ≤ gH * ((kB * z1b * Wb / 2 + r1b) * ‖g‖) :=
        mul_le_mul_of_nonneg_left this hgH
    _ = _ := by ring

/-- The program's `opz` and the bound of the column of `ω` on the ellipse: `A (k‖Z‖/ω) opz + Ȧ-bound ‖G‖`. -/
noncomputable def opzEll (ρ gH kB z1b cb Wb Gb r1b : ℝ) : ℝ :=
  cb + gH * z1b / (1 - qEll gH kB z1b Wb r1b) * ((cb * Wb * kB + ρ * Gb) / 2)

/-- **The column of `ω` of `F̃′` on the ellipse**: `‖(−(A_e δG_ω + Ȧ G), 0)‖ ≤ A bW opz + Ad ‖G‖`, with `bW ≥ ‖Ḃ W‖` and `Ad ≥ ‖Ȧ‖`
(the program's `k‖Z‖/ω` and `(1+|e′|)k²/ω`). -/
theorem colTom_bound (h : CNums N₀ U x₀ E₁ ε₁ q R') {e : ℂ} (he : e ∈ U) {Y : S ρ} {ω : ℂ} (hω : ω.re ≠ 0) (hx : x₀ e = (Y, ω))
    {cb Wb Gb z1b r1b kB gH A Ad bW : ℝ} (hc : ‖cOf ρ (EfT ρ N₀ E₁ ε₁ e (x₀ e))‖ ≤ cb)
    (hW : ‖Wof ρ Y (EfT ρ N₀ E₁ ε₁ e (x₀ e))‖ ≤ Wb) (hG : ‖Gof ρ ω Y (EfT ρ N₀ E₁ ε₁ e (x₀ e))‖ ≤ Gb)
    (hZ1 : ‖Z1c e ω Y (EfT ρ N₀ E₁ ε₁ e (x₀ e))‖ ≤ z1b) (hR1 : ‖R1c e ω Y (EfT ρ N₀ E₁ ε₁ e (x₀ e))‖ ≤ r1b)
    (hB : ‖Bop ρ 0 ω‖ ≤ kB / ρ) (hH : ‖HopT ρ N₀ e‖ ≤ gH) (hA : ‖AopC ρ e ω‖ ≤ A) (hAd : ‖AderC ρ e ω‖ ≤ Ad)
    (hbW : ‖Bder ρ ω (Wof ρ Y (EfT ρ N₀ E₁ ε₁ e (x₀ e)))‖ ≤ bW) (hq : qEll gH kB z1b Wb r1b < 1) :
    ‖(thetaX ρ).symm (colT ρ N₀ E₁ ε₁ e (x₀ e) ((0 : S ρ), (1 : ℂ)))‖ ≤
      A * (bW * opzEll ρ gH kB z1b cb Wb Gb r1b) + Ad * Gb := by
  have hρ : 0 < ρ := Fact.out
  obtain ⟨L, hL, hLeq, hcol⟩ := tilde_d_om h he hω hx
  set Et := EfT ρ N₀ E₁ ε₁ e (x₀ e) with hEt
  have hkB : 0 ≤ kB / ρ := (norm_nonneg _).trans hB
  have hcb : 0 ≤ cb := (norm_nonneg _).trans hc
  have hWb : 0 ≤ Wb := (norm_nonneg _).trans hW
  have hGb : 0 ≤ Gb := (norm_nonneg _).trans hG
  have hz1 : 0 ≤ z1b := (norm_nonneg _).trans hZ1
  have hr1 : 0 ≤ r1b := (norm_nonneg _).trans hR1
  have hgH : 0 ≤ gH := (norm_nonneg _).trans hH
  have hbW0 : 0 ≤ bW := (norm_nonneg _).trans hbW
  have hkBnn : 0 ≤ kB := by
    have := mul_nonneg hkB hρ.le; rwa [div_mul_cancel₀ _ hρ.ne'] at this
  have hq1 : 0 < 1 - qEll gH kB z1b Wb r1b := by linarith
  have hBapp : ∀ f : S ρ, ‖Bop ρ 0 ω f‖ ≤ kB / ρ * ‖f‖ := fun f =>
    ((Bop ρ 0 ω).le_opNorm f).trans (mul_le_mul_of_nonneg_right hB (norm_nonneg _))
  -- the derivative
  have hb : ‖HopT ρ N₀ e (Z1c e ω Y Et * Bder ρ ω (Wof ρ Y Et))‖ ≤ gH * (z1b * bW) :=
    ((HopT ρ N₀ e).le_opNorm _).trans ((mul_le_mul_of_nonneg_right hH (norm_nonneg _)).trans
      (mul_le_mul_of_nonneg_left ((norm_mul_le _ _).trans (mul_le_mul hZ1 hbW (norm_nonneg _) hz1)) hgH))
  have hL1 : L ((0 : S ρ), (1 : ℂ)) = HopT ρ N₀ e (Z1c e ω Y Et * Bop ρ 0 ω (Wof ρ Y Et * Id' (L ((0 : S ρ), (1 : ℂ)))) +
      R1c e ω Y Et * L ((0 : S ρ), (1 : ℂ))) + HopT ρ N₀ e (Z1c e ω Y Et * Bder ρ ω (Wof ρ Y Et)) := by
    rw [Som_eq_add]; exact hLeq
  have hDn : ‖L ((0 : S ρ), (1 : ℂ))‖ ≤ gH * z1b * bW / (1 - qEll gH kB z1b Wb r1b) := by
    have h1 : ‖L ((0 : S ρ), (1 : ℂ))‖ ≤ qEll gH kB z1b Wb r1b * ‖L ((0 : S ρ), (1 : ℂ))‖ + gH * (z1b * bW) := by
      calc ‖L ((0 : S ρ), (1 : ℂ))‖ = ‖_‖ := congrArg norm hL1
        _ ≤ _ := (norm_add_le _ _).trans (add_le_add (lin_part_bound hW hZ1 hR1 hB hH _) hb)
    rw [le_div_iff₀ hq1]
    nlinarith
  set D := gH * z1b * bW / (1 - qEll gH kB z1b Wb r1b) with hD
  have hId : ‖Id' (L ((0 : S ρ), (1 : ℂ)))‖ ≤ ρ / 2 * D := (norm_Id'_le _).trans (mul_le_mul_of_nonneg_left hDn (by positivity))
  have hδ : ‖deltaGom ω Y Et (L ((0 : S ρ), (1 : ℂ)))‖ ≤ bW * opzEll ρ gH kB z1b cb Wb Gb r1b := by
    unfold deltaGom
    rw [deltaG_eq]
    unfold T1of T2of Mof
    have h1 : ‖Gof ρ ω Y Et * Id' (L ((0 : S ρ), (1 : ℂ)))‖ ≤ Gb * (ρ / 2 * D) :=
      (norm_mul_le _ _).trans (mul_le_mul hG hId (norm_nonneg _) hGb)
    have h2 : ‖cOf ρ Et * Bop ρ 0 ω (Wof ρ Y Et * Id' (L ((0 : S ρ), (1 : ℂ))) + cOf ρ Et * 0)‖ ≤ cb * (kB / ρ * (Wb * (ρ / 2 * D))) := by
      refine (norm_mul_le _ _).trans (mul_le_mul hc ((hBapp _).trans (mul_le_mul_of_nonneg_left ?_ hkB)) (norm_nonneg _) hcb)
      simp only [mul_zero, add_zero]
      exact (norm_mul_le _ _).trans (mul_le_mul hW hId (norm_nonneg _) hWb)
    have h3 : ‖cOf ρ Et * Bder ρ ω (Wof ρ Y Et)‖ ≤ cb * bW := (norm_mul_le _ _).trans (mul_le_mul hc hbW (norm_nonneg _) hcb)
    have := (norm_add_le _ _).trans (add_le_add ((norm_add_le _ _).trans (add_le_add h1 h2)) h3)
    refine this.trans (le_of_eq ?_)
    unfold opzEll
    rw [hD]
    field_simp
    ring
  rw [hcol, norm_XP]
  simp only [ContinuousLinearEquiv.apply_symm_apply, norm_zero, add_zero, norm_neg]
  have c1 : ‖AopC ρ e ω (deltaGom ω Y Et (L ((0 : S ρ), (1 : ℂ))))‖ ≤ A * (bW * opzEll ρ gH kB z1b cb Wb Gb r1b) :=
    ((AopC ρ e ω).le_opNorm _).trans (mul_le_mul hA hδ (norm_nonneg _) ((norm_nonneg _).trans hA))
  have c2 : ‖AderC ρ e ω (Gof ρ ω Y Et)‖ ≤ Ad * Gb :=
    ((AderC ρ e ω).le_opNorm _).trans (mul_le_mul hAd hG (norm_nonneg _) ((norm_nonneg _).trans hAd))
  exact (norm_add_le _ _).trans (add_le_add c1 c2)

end TildeOm

section FcolOm

open DSS.NKColumnBound DSS.NKCheb

variable {N₀ : ℕ} {x₀ : ℂ → S ρ × ℂ} {E₁ : S ρ} {ε₁ q R' : ℝ}

/-- **`B` for the column of `ω`**: `‖h − X̂ F̃′ h‖ ≤ 1 + XO (A bW opz + Ad ‖G‖)` on the ellipse. -/
theorem fcol_bound_om {ϱ c h : ℝ} (hC : CNums N₀ (Ue ϱ c h) x₀ E₁ ε₁ q R') {Xh : ℂ → XP ρ →L[ℂ] XP ρ} {XO : ℝ}
    (hXO : ∀ w ∈ Ell ϱ, ‖Xh w‖ ≤ XO) (hXO0 : 0 ≤ XO) {cb Wb Gb z1b r1b kB gH A Ad bW : ℝ}
    (hnum : ∀ e ∈ Ue ϱ c h, ∃ (Y : S ρ) (ω : ℂ), x₀ e = (Y, ω) ∧ ‖cOf ρ (EfT ρ N₀ E₁ ε₁ e (x₀ e))‖ ≤ cb ∧
      ‖Wof ρ Y (EfT ρ N₀ E₁ ε₁ e (x₀ e))‖ ≤ Wb ∧ ‖Gof ρ ω Y (EfT ρ N₀ E₁ ε₁ e (x₀ e))‖ ≤ Gb ∧
      ‖Z1c e ω Y (EfT ρ N₀ E₁ ε₁ e (x₀ e))‖ ≤ z1b ∧ ‖R1c e ω Y (EfT ρ N₀ E₁ ε₁ e (x₀ e))‖ ≤ r1b ∧ ‖Bop ρ 0 ω‖ ≤ kB / ρ ∧
      ‖HopT ρ N₀ e‖ ≤ gH ∧ ‖AopC ρ e ω‖ ≤ A ∧ ‖AderC ρ e ω‖ ≤ Ad ∧ ‖Bder ρ ω (Wof ρ Y (EfT ρ N₀ E₁ ε₁ e (x₀ e)))‖ ≤ bW)
    (hq : qEll gH kB z1b Wb r1b < 1) {w : ℂ} (hw : w ∈ Ell ϱ) (hh : 0 < h) :
    ‖fcol ρ N₀ E₁ ε₁ Xh c h x₀ ((0 : S ρ), (1 : ℂ)) w‖ ≤
      1 + XO * (A * (bW * opzEll ρ gH kB z1b cb Wb Gb r1b) + Ad * Gb) := by
  have he : (c : ℂ) + h * w ∈ Ue ϱ c h := mem_Ue hh hw
  obtain ⟨Y, ω, hx, hc, hW, hG, hZ1, hR1, hB, hH, hA, hAd, hbW⟩ := hnum _ he
  have hre : ω.re ≠ 0 := by
    have := (hC.good _ he).1; rwa [hx] at this
  have hcol := colTom_bound hC he hre hx hc hW hG hZ1 hR1 hB hH hA hAd hbW hq
  unfold fcol
  refine (norm_sub_le _ _).trans ?_
  have h1 : ‖(thetaX ρ).symm (((0 : S ρ), (1 : ℂ)) : S ρ × ℂ)‖ ≤ 1 := by
    rw [norm_XP]; simp
  have h2 : ‖Xh w ((thetaX ρ).symm (colT ρ N₀ E₁ ε₁ ((c : ℂ) + h * w) (x₀ ((c : ℂ) + h * w)) ((0 : S ρ), (1 : ℂ))))‖ ≤
      XO * (A * (bW * opzEll ρ gH kB z1b cb Wb Gb r1b) + Ad * Gb) :=
    ((Xh w).le_opNorm _).trans (mul_le_mul (hXO w hw) hcol (norm_nonneg _) hXO0)
  linarith

end FcolOm

end DSS.NKWideOm
