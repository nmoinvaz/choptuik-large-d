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

end DSS.NKWideOm
