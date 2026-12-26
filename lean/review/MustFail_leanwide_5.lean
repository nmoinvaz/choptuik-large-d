import DSS.NKWideWeights
import DSS.NKWideColumn
import DSS.NKWideDelta
import DSS.NKWideBound
import DSS.NKWideRefl
import DSS.NKWideContr
import DSS.NKWideTau
import DSS.NKWideTau2
import DSS.NKWideTau3
import DSS.NKWideTau4
import DSS.NKWideTau5
import DSS.NKWideTau6
import DSS.NKWideB
import DSS.NKWideOm
import DSS.NKWideTauOm
import DSS.NKWideTauNum

/-!
#1329 (leanwide, proof/FORMAL.md rows 82 to 84): for every theorem of `DSS/NKWideOm.lean`, `DSS/NKWideTauOm.lean`, `DSS/NKWideTauNum.lean`, a copy `wrong_<name>` whose
conclusion `P` is replaced by `¬ P`, under the proof script of the true theorem. This file must NOT compile.
From `lean/`:

    lake env lean review/MustFail_leanwide_5.lean     -- exit 1, with 40 errors

Made by `review/make_mustfail_leanwide.py` from the sources.
-/

-- NKWideOm
set_option linter.unusedSectionVars false
namespace DSS.NKWideOm
open DSS.NKAlgebra DSS.NKHigh DSS.NKWide DSS.NKWideColumn DSS.NKWideBound DSS.NKWideDelta DSS.NKWideTau DSS.NKWideTau2
  DSS.NKWideTau3 DSS.NKWideTau4 DSS.NKWideB DSS.NKComplexE DSS.NKComplexCol Filter Topology Metric Set
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_coef_Bder (ω : ℂ) (f : S ρ) (j : ℕ) (μ : ℤ) : ¬ (Alg.coef (j, μ) (Bder ρ ω f) = -(gg aB ω (j + 1, μ) * rr aB ω (j + 1, μ)) * Alg.coef (j + 1, μ) f) := by
  unfold Bder
  rw [ContinuousLinearMap.comp_apply, coef_shiftDown, coef_diagA]
  simp
theorem wrong_norm_Bder_le {ω : ℝ} (hω : ω ≠ 0) (f : S ρ) : ¬ (‖Bder ρ (ω : ℂ) f‖ ≤ 1 / |ω| * ‖Bop ρ 0 (ω : ℂ) f‖) := by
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
theorem wrong_hasDerivAt_Zof_om (ω : ℂ) (hω : ω.re ≠ 0) (Y E : S ρ) : ¬ (HasDerivAt (fun t : ℂ => Zof ρ (ω + t) Y E) (Bder ρ ω (Wof ρ Y E)) 0) := by
  have h1 : HasFDerivAt (fun t : ℂ => ω + t) (ContinuousLinearMap.id ℂ ℂ) (0 : ℂ) := by
    simpa using (hasFDerivAt_id (0 : ℂ)).const_add ω
  have hb : HasFDerivAt (fun ω : ℂ => Bop ρ 0 ω) (ContinuousLinearMap.smulRight (1 : ℂ →L[ℂ] ℂ) (Bder ρ ω)) (ω + 0) := by
    rw [add_zero]; exact (hasDerivAt_Bop ρ 0 ω hω).hasFDerivAt
  have h2 := HasFDerivAt.comp (g := fun ω : ℂ => Bop ρ 0 ω) (0 : ℂ) hb h1
  have h3 := h2.clm_apply (hasFDerivAt_const (Wof ρ Y E) (0 : ℂ))
  have h4 := h3.hasDerivAt
  refine h4.congr_deriv ?_
  simp
theorem wrong_hasDerivAt_Qc_om (e ω : ℂ) (hω : ω.re ≠ 0) (Y E : S ρ) : ¬ (HasDerivAt (fun t : ℂ => Qc e (ω + t) Y E) (Z1c e ω Y E * Bder ρ ω (Wof ρ Y E)) 0) := by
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
theorem wrong_AderC_real (e : ℝ) (ω : ℂ) : ¬ (AderC ρ (e : ℂ) ω = Ader ρ e ω) := by
  unfold AderC Ader; rw [nuBC_real]
theorem wrong_hasDerivAt_AopC (e ω : ℂ) (hω : ω.re ≠ 0) : ¬ (HasDerivAt (fun ω => AopC ρ e ω) (AderC ρ e ω) ω) := by
  have h1 := HasDerivAt.const_mul (nuBC e) (hasDerivAt_rr aA aA_nonneg ω hω)
  exact HasFDerivAt.comp_hasDerivAt ω (l := (diagCLM (w := wt ρ 0))) (f := fun ω => nuBC e * rr aA ω)
    (diagCLM (w := wt ρ 0)).hasFDerivAt h1
theorem wrong_hasDerivAt_Gof_om (ω : ℂ) (hω : ω.re ≠ 0) (Y E a : S ρ) : ¬ (HasDerivAt (fun t : ℂ => Gof ρ (ω + t) Y (E + t • a)) (deltaGom ω Y E a) 0) := by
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
theorem wrong_e_div_real (e : ℝ) : ¬ (((e : ℂ) / (1 - (e : ℂ))) = ((e1 e : ℝ) : ℂ)) := by unfold e1; push_cast; ring
theorem wrong_Z1c_real (e : ℝ) (ω : ℂ) (Y E : S ρ) : ¬ (Z1c (e : ℂ) ω Y E = Z1of e ω Y E) := by
  unfold Z1c Z1of; rw [e_div_real]
theorem wrong_R1c_real (e : ℝ) (ω : ℂ) (Y E : S ρ) : ¬ (R1c (e : ℂ) ω Y E = R1of e ω Y E) := by
  unfold R1c R1of; rw [e_div_real]; rfl
theorem wrong_Y1c_real (e : ℝ) (Y E : S ρ) : ¬ (Y1c (e : ℂ) Y E = Y1of e Y E) := by
  unfold Y1c Y1of; rw [e_div_real]
theorem wrong_Qc_real (e : ℝ) (ω : ℂ) (Y E : S ρ) : ¬ (Qc (e : ℂ) ω Y E = Qof e ω Y E) := by
  unfold Qc Qof; rw [e_div_real]; rfl
theorem wrong_Som_eq_add {H : S ρ →L[ℂ] S ρ} (e ω : ℂ) (Y E d : S ρ) : ¬ (H (Z1c e ω Y E * Bop ρ 0 ω (Wof ρ Y E * Id' d) + R1c e ω Y E * d) + H (Z1c e ω Y E * Bder ρ ω (Wof ρ Y E)) =
      H (Som e ω Y E d)) := by
  rw [← map_add]; congr 1; unfold Som; ring
theorem wrong_real_d_om {e : ℝ} {x₀ : S ρ × ℂ} {E₀ : S ρ} {ε : ℝ} {q : NNReal} (h : FieldContr e x₀ E₀ ε q) {dE : S ρ × ℂ →L[ℂ] S ρ}
    (hLeq : ∀ k, dE k - fderiv ℂ (PhiJ ρ e) (E₀, x₀) (dE k, 0) = fderiv ℂ (PhiJ ρ e) (E₀, x₀) (0, k)) : ¬ (dE ((0 : S ρ), (1 : ℂ)) = Hop ρ 0 e (Som (e : ℂ) x₀.2 x₀.1 E₀ (dE ((0 : S ρ), (1 : ℂ))))) := by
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
theorem wrong_fderiv_FJ_om {e ω : ℂ} (hω : ω.re ≠ 0) {Y E : S ρ} (hdiff : DifferentiableAt ℂ (FJ ρ) ((E, (Y, ω), e) : T3 ρ)) (a : S ρ) : ¬ (fderiv ℂ (FJ ρ) ((E, (Y, ω), e) : T3 ρ) (a, ((0 : S ρ), (1 : ℂ)), 0) =
      (-(AopC ρ e ω (deltaGom ω Y E a) + AderC ρ e ω (Gof ρ ω Y E)), 0)) := by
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
theorem wrong_PhiE_om_applyC {N₀ : ℕ} {e ω : ℂ} (hω : ω.re ≠ 0) {Y E : S ρ} (hdiff : DifferentiableAt ℂ (PhiE ρ N₀ e) (E, (Y, ω))) : ¬ (fderiv ℂ (PhiE ρ N₀ e) (E, (Y, ω)) (0, ((0 : S ρ), (1 : ℂ))) = HopT ρ N₀ e (Z1c e ω Y E * Bder ρ ω (Wof ρ Y E))) := by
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
theorem wrong_tilde_d_om (h : CNums N₀ U x₀ E₁ ε₁ q R') {e : ℂ} (he : e ∈ U) {Y : S ρ} {ω : ℂ} (hω : ω.re ≠ 0) (hx : x₀ e = (Y, ω)) : ¬ (∃ L : S ρ × ℂ →L[ℂ] S ρ, HasFDerivAt (EfT ρ N₀ E₁ ε₁ e) L (x₀ e) ∧
      L ((0 : S ρ), (1 : ℂ)) = HopT ρ N₀ e (Som e ω Y (EfT ρ N₀ E₁ ε₁ e (x₀ e)) (L ((0 : S ρ), (1 : ℂ)))) ∧
      colT ρ N₀ E₁ ε₁ e (x₀ e) ((0 : S ρ), (1 : ℂ)) =
        (-(AopC ρ e ω (deltaGom ω Y (EfT ρ N₀ E₁ ε₁ e (x₀ e)) (L ((0 : S ρ), (1 : ℂ)))) + AderC ρ e ω (Gof ρ ω Y (EfT ρ N₀ E₁ ε₁ e (x₀ e)))), 0)) := by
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
theorem wrong_lin_part_bound {N₀ : ℕ} {e ω : ℂ} {Y E : S ρ} {Wb z1b r1b kB gH : ℝ} (hW : ‖Wof ρ Y E‖ ≤ Wb) (hZ1 : ‖Z1c e ω Y E‖ ≤ z1b)
    (hR1 : ‖R1c e ω Y E‖ ≤ r1b) (hB : ‖Bop ρ 0 ω‖ ≤ kB / ρ) (hH : ‖HopT ρ N₀ e‖ ≤ gH) (g : S ρ) : ¬ (‖HopT ρ N₀ e (Z1c e ω Y E * Bop ρ 0 ω (Wof ρ Y E * Id' g) + R1c e ω Y E * g)‖ ≤ qEll gH kB z1b Wb r1b * ‖g‖) := by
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
theorem wrong_colTom_bound (h : CNums N₀ U x₀ E₁ ε₁ q R') {e : ℂ} (he : e ∈ U) {Y : S ρ} {ω : ℂ} (hω : ω.re ≠ 0) (hx : x₀ e = (Y, ω))
    {cb Wb Gb z1b r1b kB gH A Ad bW : ℝ} (hc : ‖cOf ρ (EfT ρ N₀ E₁ ε₁ e (x₀ e))‖ ≤ cb)
    (hW : ‖Wof ρ Y (EfT ρ N₀ E₁ ε₁ e (x₀ e))‖ ≤ Wb) (hG : ‖Gof ρ ω Y (EfT ρ N₀ E₁ ε₁ e (x₀ e))‖ ≤ Gb)
    (hZ1 : ‖Z1c e ω Y (EfT ρ N₀ E₁ ε₁ e (x₀ e))‖ ≤ z1b) (hR1 : ‖R1c e ω Y (EfT ρ N₀ E₁ ε₁ e (x₀ e))‖ ≤ r1b)
    (hB : ‖Bop ρ 0 ω‖ ≤ kB / ρ) (hH : ‖HopT ρ N₀ e‖ ≤ gH) (hA : ‖AopC ρ e ω‖ ≤ A) (hAd : ‖AderC ρ e ω‖ ≤ Ad)
    (hbW : ‖Bder ρ ω (Wof ρ Y (EfT ρ N₀ E₁ ε₁ e (x₀ e)))‖ ≤ bW) (hq : qEll gH kB z1b Wb r1b < 1) : ¬ (‖(thetaX ρ).symm (colT ρ N₀ E₁ ε₁ e (x₀ e) ((0 : S ρ), (1 : ℂ)))‖ ≤
      A * (bW * opzEll ρ gH kB z1b cb Wb Gb r1b) + Ad * Gb) := by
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
theorem wrong_fcol_bound_om {ϱ c h : ℝ} (hC : CNums N₀ (Ue ϱ c h) x₀ E₁ ε₁ q R') {Xh : ℂ → XP ρ →L[ℂ] XP ρ} {XO : ℝ}
    (hXO : ∀ w ∈ Ell ϱ, ‖Xh w‖ ≤ XO) (hXO0 : 0 ≤ XO) {cb Wb Gb z1b r1b kB gH A Ad bW : ℝ}
    (hnum : ∀ e ∈ Ue ϱ c h, ∃ (Y : S ρ) (ω : ℂ), x₀ e = (Y, ω) ∧ ‖cOf ρ (EfT ρ N₀ E₁ ε₁ e (x₀ e))‖ ≤ cb ∧
      ‖Wof ρ Y (EfT ρ N₀ E₁ ε₁ e (x₀ e))‖ ≤ Wb ∧ ‖Gof ρ ω Y (EfT ρ N₀ E₁ ε₁ e (x₀ e))‖ ≤ Gb ∧
      ‖Z1c e ω Y (EfT ρ N₀ E₁ ε₁ e (x₀ e))‖ ≤ z1b ∧ ‖R1c e ω Y (EfT ρ N₀ E₁ ε₁ e (x₀ e))‖ ≤ r1b ∧ ‖Bop ρ 0 ω‖ ≤ kB / ρ ∧
      ‖HopT ρ N₀ e‖ ≤ gH ∧ ‖AopC ρ e ω‖ ≤ A ∧ ‖AderC ρ e ω‖ ≤ Ad ∧ ‖Bder ρ ω (Wof ρ Y (EfT ρ N₀ E₁ ε₁ e (x₀ e)))‖ ≤ bW)
    (hq : qEll gH kB z1b Wb r1b < 1) {w : ℂ} (hw : w ∈ Ell ϱ) (hh : 0 < h) : ¬ (‖fcol ρ N₀ E₁ ε₁ Xh c h x₀ ((0 : S ρ), (1 : ℂ)) w‖ ≤
      1 + XO * (A * (bW * opzEll ρ gH kB z1b cb Wb Gb r1b) + Ad * Gb)) := by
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

-- NKWideTauOm
set_option linter.unusedSectionVars false
namespace DSS.NKWideTauOm
open DSS.NKAlgebra DSS.NKConcrete DSS.NKHigh DSS.NKWide DSS.NKWideColumn DSS.NKWideBound DSS.NKWideDelta DSS.NKWideTau DSS.NKWideTau2
  DSS.NKWideTau3 DSS.NKWideTau4 DSS.NKWideTau5 DSS.NKWideB DSS.NKWideOm DSS.NKComplexE DSS.NKComplexCol DSS.NKColumnBound
  DSS.NKContrNumbers Metric Set
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_delta_d_gen {e : ℝ} (he : 0 ≤ e ∧ e < 1) {N₀ : ℕ} {d dt : S ρ} (SE SEt : S ρ → S ρ)
    (hd : d = Hop ρ 0 e (SE d)) (hdt : dt = HopT ρ N₀ (e : ℂ) (SEt dt)) {qt : ℝ} (hq : qt < 1)
    (hL : ‖HopT ρ N₀ (e : ℂ) (SEt dt - SEt d)‖ ≤ qt * ‖dt - d‖) {T Δ1 : ℝ} (hT : ‖Dh ρ e N₀ (SE d)‖ ≤ T)
    (hΔ : ‖SEt d - SE d‖ ≤ Δ1) : ¬ (‖dt - d‖ ≤ (T + Δ1) / (1 - qt)) := by
  have h1 : dt - d = HopT ρ N₀ (e : ℂ) (SEt dt - SEt d) + HopT ρ N₀ (e : ℂ) (SEt d - SE d) - Dh ρ e N₀ (SE d) := by
    have key : HopT ρ N₀ (e : ℂ) (SEt dt) - Hop ρ 0 e (SE d) =
        HopT ρ N₀ (e : ℂ) (SEt dt - SEt d) + HopT ρ N₀ (e : ℂ) (SEt d - SE d) - Dh ρ e N₀ (SE d) := by
      unfold Dh
      simp only [map_sub, sub_apply]
      abel
    calc dt - d = HopT ρ N₀ (e : ℂ) (SEt dt) - Hop ρ 0 e (SE d) := by rw [← hdt, ← hd]
      _ = _ := key
  have h3 : ‖HopT ρ N₀ (e : ℂ) (SEt d - SE d)‖ ≤ Δ1 := (norm_HopT_le he N₀ _).trans hΔ
  have h4 : ‖dt - d‖ ≤ qt * ‖dt - d‖ + Δ1 + T := by
    calc ‖dt - d‖ = ‖HopT ρ N₀ (e : ℂ) (SEt dt - SEt d) + HopT ρ N₀ (e : ℂ) (SEt d - SE d) - Dh ρ e N₀ (SE d)‖ :=
          congrArg norm h1
      _ ≤ _ := (norm_sub_le _ _).trans (add_le_add ((norm_add_le _ _).trans (add_le_add hL h3)) hT)
  rw [le_div_iff₀ (by linarith)]
  nlinarith
theorem wrong_norm_coef_Bder_le {ω : ℝ} (hω : ω ≠ 0) (f : S ρ) (p : Idx) : ¬ (‖Alg.coef p (Bder ρ (ω : ℂ) f)‖ ≤ 1 / |ω| * ‖Alg.coef p (Bop ρ 0 (ω : ℂ) f)‖) := by
  have hre : (ω : ℂ).re ≠ 0 := by simpa using hω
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
  have h0 : 0 ≤ ‖rr aB (ω : ℂ) (j + 1, μ)‖ * ‖Alg.coef (j + 1, μ) f‖ := mul_nonneg (norm_nonneg _) (norm_nonneg _)
  calc ‖gg aB (ω : ℂ) (j + 1, μ)‖ * ‖rr aB (ω : ℂ) (j + 1, μ)‖ * ‖Alg.coef (j + 1, μ) f‖
      = ‖gg aB (ω : ℂ) (j + 1, μ)‖ * (‖rr aB (ω : ℂ) (j + 1, μ)‖ * ‖Alg.coef (j + 1, μ) f‖) := by ring
    _ ≤ 1 / |ω| * (‖rr aB (ω : ℂ) (j + 1, μ)‖ * ‖Alg.coef (j + 1, μ) f‖) := mul_le_mul_of_nonneg_right hgg h0
theorem wrong_bd_Bder {v : Idx → ℝ} (hv : ∀ p, 0 ≤ v p) {ω : ℝ} (hω : ω ≠ 0) {f : S ρ} {C : ℝ} (hf : Bd v C (Bop ρ 0 (ω : ℂ) f)) : ¬ (Bd v (1 / |ω| * C) (Bder ρ (ω : ℂ) f)) := by
  refine Bd.of_le (g := Bop ρ 0 (ω : ℂ) f) (fun p => ?_) ((hf.scale (c := 1 / |ω|) (by positivity)))
  calc ‖Alg.coef p (Bder ρ (ω : ℂ) f)‖ * v p ≤ (1 / |ω| * ‖Alg.coef p (Bop ρ 0 (ω : ℂ) f)‖) * v p :=
        mul_le_mul_of_nonneg_right (norm_coef_Bder_le hω f p) (hv p)
    _ = ‖Alg.coef p (Bop ρ 0 (ω : ℂ) f)‖ * (1 / |ω| * v p) := by ring
theorem wrong_D_om_apply {e : ℝ} {x₀ : S ρ × ℂ} {E₀ : S ρ} {ε : ℝ} {q : NNReal} (h : FieldContr e x₀ E₀ ε q) : ¬ (fderiv ℂ (PhiJ ρ e) (E₀, x₀) (0, ((0 : S ρ), (1 : ℂ))) = Hop ρ 0 e (Z1of e x₀.2 x₀.1 E₀ * Bder ρ x₀.2 (Wof ρ x₀.1 E₀))) := by
  have hdiff := differentiableAt_PhiJ (ρ := ρ) e (E₀, x₀) h.re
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
  have := hd.unique ((Hop ρ 0 e).hasFDerivAt.comp_hasDerivAt (0 : ℂ) (hasDerivAt_Qc_om (e : ℂ) x₀.2 h.re x₀.1 E₀))
  rw [this, Z1c_real]
theorem wrong_dE_bd_om {r : ℝ} (hr : 0 < r) {e : ℝ} {x₀ : S ρ × ℂ} {E₀ : S ρ} {ε : ℝ} {q : NNReal} (h : FieldContr e x₀ E₀ ε q) {ω : ℝ}
    (hω : ω ≠ 0) (hxω : x₀.2 = (ω : ℂ)) {cn Wn Gn y1 z1 r1 Zn : ℝ} (hF : FieldBd r 0 e (ω : ℂ) x₀.1 E₀ cn Wn Gn y1 z1 r1)
    (hZ : Bd (vW r 0 0) Zn (Zof ρ (ω : ℂ) x₀.1 E₀)) (hq1 : qB Wn z1 r1 < 1) {dE : S ρ × ℂ →L[ℂ] S ρ}
    (hLeq : ∀ k, dE k - fderiv ℂ (PhiJ ρ e) (E₀, x₀) (dE k, 0) = fderiv ℂ (PhiJ ρ e) (E₀, x₀) (0, k)) : ¬ (Bd (vW r 0 0) (z1 * (1 / |ω| * Zn) / (1 - qB Wn z1 r1)) (dE ((0 : S ρ), (1 : ℂ)))) := by
  have hvn := vW_nonneg (r := r) hr.le 0 0
  have hq0 : 0 ≤ qB Wn z1 r1 := by
    have h1 := hF.Z1.nonneg
    have h2 := hF.W.nonneg
    have h3 := hF.R1.nonneg
    unfold qB; positivity
  set D := fderiv ℂ (PhiJ ρ e) (E₀, x₀) with hD
  set A : S ρ →L[ℂ] S ρ := D.comp (ContinuousLinearMap.inl ℂ (S ρ) (S ρ × ℂ)) with hA
  have hAapp : ∀ g, A g = dPhiE e (ω : ℂ) x₀.1 E₀ g := fun g => by
    rw [hA]; simp only [ContinuousLinearMap.comp_apply, ContinuousLinearMap.inl_apply]
    rw [hD, D_E_apply h, hxω]
  have hAq : ‖A‖ ≤ q := norm_dEPhi_le h
  have hb : Bd (vW r 0 0) (z1 * (1 / |ω| * Zn)) (D (0, ((0 : S ρ), (1 : ℂ)))) := by
    rw [hD, D_om_apply h, hxω]
    have h1 := bd_Bder hvn hω (f := Wof ρ x₀.1 E₀) (C := Zn) hZ
    have h2 := Bd.mul1 hvn hvn (fun p q => vW_add hr.le (le_refl 0) 0 p q) hF.Z1 h1
    exact bd_Hop hr.le e h2
  have hv : dE ((0 : S ρ), (1 : ℂ)) = A (dE ((0 : S ρ), (1 : ℂ))) + D (0, ((0 : S ρ), (1 : ℂ))) := by
    have := hLeq ((0 : S ρ), (1 : ℂ))
    rw [hA]; simp only [ContinuousLinearMap.comp_apply, ContinuousLinearMap.inl_apply]
    rw [← this]; abel
  exact bd_neumann hvn hq0 hq1 q.2 (by exact_mod_cast h.q_lt) hAq
    (fun g C _ hg => by rw [hAapp g]; exact bd_dPhiE hr le_rfl hω hF hg) hb hv
theorem wrong_Som_real (e : ℝ) (ω : ℂ) (Y E d : S ρ) : ¬ (Som (e : ℂ) ω Y E d = SomR e ω Y E d) := by
  unfold Som SomR; rw [Z1c_real, R1c_real]
theorem wrong_SomR_lin (e : ℝ) (ω : ℂ) (Y E d dt : S ρ) : ¬ (SomR e ω Y E dt - SomR e ω Y E d = Z1of e ω Y E * Bop ρ 0 ω (Wof ρ Y E * Id' (dt - d)) + R1of e ω Y E * (dt - d)) := by
  unfold SomR
  have h1 : Wof ρ Y E * Id' dt - Wof ρ Y E * Id' d = Wof ρ Y E * Id' (dt - d) := by rw [← mul_sub, Id'_sub]
  have h2 : Bop ρ 0 ω (Wof ρ Y E * Id' dt) - Bop ρ 0 ω (Wof ρ Y E * Id' d) = Bop ρ 0 ω (Wof ρ Y E * Id' (dt - d)) := by
    rw [← map_sub, h1]
  calc _ = Z1of e ω Y E * (Bop ρ 0 ω (Wof ρ Y E * Id' dt) - Bop ρ 0 ω (Wof ρ Y E * Id' d)) + R1of e ω Y E * (dt - d) := by ring
    _ = _ := by rw [h2]
theorem wrong_SomR_diff {e : ℝ} {ω : ℝ} (hω : ω ≠ 0) (Y E Et d : S ρ) {D dZ1 nZ1 nWt nZt dW dZ dR1 : ℝ} (hd : ‖d‖ ≤ D)
    (hZ1 : ‖Z1of e (ω : ℂ) Y Et - Z1of e (ω : ℂ) Y E‖ ≤ dZ1) (hnZ1 : ‖Z1of e (ω : ℂ) Y E‖ ≤ nZ1)
    (hWt : ‖Wof ρ Y Et‖ ≤ nWt) (hZt : ‖Zof ρ (ω : ℂ) Y Et‖ ≤ nZt) (hW : ‖Wof ρ Y Et - Wof ρ Y E‖ ≤ dW)
    (hZ : ‖Zof ρ (ω : ℂ) Y Et - Zof ρ (ω : ℂ) Y E‖ ≤ dZ) (hR1 : ‖R1of e (ω : ℂ) Y Et - R1of e (ω : ℂ) Y E‖ ≤ dR1) : ¬ (‖SomR e (ω : ℂ) Y Et d - SomR e (ω : ℂ) Y E d‖ ≤
      dZ1 * (1 / ρ * (nWt * (ρ / 2 * D)) + 1 / |ω| * nZt) + nZ1 * (1 / ρ * (dW * (ρ / 2 * D)) + 1 / |ω| * dZ) + dR1 * D) := by
  have hρ : 0 < ρ := Fact.out
  have hD : 0 ≤ D := (norm_nonneg _).trans hd
  have hId : ‖Id' d‖ ≤ ρ / 2 * D := (norm_Id'_le d).trans (mul_le_mul_of_nonneg_left hd (by positivity))
  have hωa : 0 < |ω| := abs_pos.2 hω
  have h0 : SomR e (ω : ℂ) Y Et d - SomR e (ω : ℂ) Y E d =
      (Z1of e (ω : ℂ) Y Et - Z1of e (ω : ℂ) Y E) * (Bop ρ 0 (ω : ℂ) (Wof ρ Y Et * Id' d) + Bder ρ (ω : ℂ) (Wof ρ Y Et)) +
      Z1of e (ω : ℂ) Y E * (Bop ρ 0 (ω : ℂ) ((Wof ρ Y Et - Wof ρ Y E) * Id' d) + Bder ρ (ω : ℂ) (Wof ρ Y Et - Wof ρ Y E)) +
      (R1of e (ω : ℂ) Y Et - R1of e (ω : ℂ) Y E) * d := by
    unfold SomR
    have : (Wof ρ Y Et - Wof ρ Y E) * Id' d = Wof ρ Y Et * Id' d - Wof ρ Y E * Id' d := by ring
    rw [this, map_sub, map_sub]
    ring
  have b1 : ‖Bop ρ 0 (ω : ℂ) (Wof ρ Y Et * Id' d) + Bder ρ (ω : ℂ) (Wof ρ Y Et)‖ ≤ 1 / ρ * (nWt * (ρ / 2 * D)) + 1 / |ω| * nZt := by
    refine (norm_add_le _ _).trans (add_le_add ?_ ?_)
    · exact (norm_Bop_apply_le hω _).trans (mul_le_mul_of_nonneg_left
        ((norm_mul_le _ _).trans (mul_le_mul hWt hId (norm_nonneg _) ((norm_nonneg _).trans hWt))) (by positivity))
    · exact (norm_Bder_le hω _).trans (mul_le_mul_of_nonneg_left hZt (by positivity))
  have b2 : ‖Bop ρ 0 (ω : ℂ) ((Wof ρ Y Et - Wof ρ Y E) * Id' d) + Bder ρ (ω : ℂ) (Wof ρ Y Et - Wof ρ Y E)‖ ≤
      1 / ρ * (dW * (ρ / 2 * D)) + 1 / |ω| * dZ := by
    refine (norm_add_le _ _).trans (add_le_add ?_ ?_)
    · exact (norm_Bop_apply_le hω _).trans (mul_le_mul_of_nonneg_left
        ((norm_mul_le _ _).trans (mul_le_mul hW hId (norm_nonneg _) ((norm_nonneg _).trans hW))) (by positivity))
    · have : Bop ρ 0 (ω : ℂ) (Wof ρ Y Et - Wof ρ Y E) = Zof ρ (ω : ℂ) Y Et - Zof ρ (ω : ℂ) Y E := by
        unfold Zof; rw [map_sub]
      refine (norm_Bder_le hω _).trans (mul_le_mul_of_nonneg_left ?_ (by positivity))
      rw [this]; exact hZ
  rw [h0]
  have t1 : ‖(Z1of e (ω : ℂ) Y Et - Z1of e (ω : ℂ) Y E) * (Bop ρ 0 (ω : ℂ) (Wof ρ Y Et * Id' d) + Bder ρ (ω : ℂ) (Wof ρ Y Et))‖ ≤
      dZ1 * (1 / ρ * (nWt * (ρ / 2 * D)) + 1 / |ω| * nZt) := (norm_mul_le _ _).trans (mul_le_mul hZ1 b1 (norm_nonneg _) ((norm_nonneg _).trans hZ1))
  have t2 : ‖Z1of e (ω : ℂ) Y E * (Bop ρ 0 (ω : ℂ) ((Wof ρ Y Et - Wof ρ Y E) * Id' d) + Bder ρ (ω : ℂ) (Wof ρ Y Et - Wof ρ Y E))‖ ≤
      nZ1 * (1 / ρ * (dW * (ρ / 2 * D)) + 1 / |ω| * dZ) := (norm_mul_le _ _).trans (mul_le_mul hnZ1 b2 (norm_nonneg _) ((norm_nonneg _).trans hnZ1))
  have t3 : ‖(R1of e (ω : ℂ) Y Et - R1of e (ω : ℂ) Y E) * d‖ ≤ dR1 * D :=
    (norm_mul_le _ _).trans (mul_le_mul hR1 hd (norm_nonneg _) ((norm_nonneg _).trans hR1))
  have hsum : ∀ a b c : S ρ, ‖a + b + c‖ ≤ ‖a‖ + ‖b‖ + ‖c‖ := fun a b c =>
    (norm_add_le _ _).trans (add_le_add (norm_add_le _ _) le_rfl)
  exact (hsum _ _ _).trans (by linarith)
theorem wrong_tau_Gom {e : ℝ} (he : 0 ≤ e ∧ e < 1) {N₀ : ℕ} {ω : ℝ} (hω : ω ≠ 0) {Y E Et d dt : S ρ}
    (hE : E = Phi ρ e (ω : ℂ) Y E) (hEt : Et = PhiT ρ N₀ (e : ℂ) (ω : ℂ) Y Et) {qt : ℝ} (hqt : qt < 1)
    (hlip : ‖PhiT ρ N₀ (e : ℂ) (ω : ℂ) Y E - PhiT ρ N₀ (e : ℂ) (ω : ℂ) Y Et‖ ≤ qt * ‖E - Et‖)
    (hd : d = Hop ρ 0 e (SomR e (ω : ℂ) Y E d)) (hdt : dt = HopT ρ N₀ (e : ℂ) (SomR e (ω : ℂ) Y Et dt))
    (hL : ∀ g : S ρ, ‖HopT ρ N₀ (e : ℂ) (Z1of e (ω : ℂ) Y Et * Bop ρ 0 (ω : ℂ) (Wof ρ Y Et * Id' g) +
      R1of e (ω : ℂ) Y Et * g)‖ ≤ qt * ‖g‖)
    {x' : ℝ} (hx' : 1 < x') {Px Ex : ℝ} (hP : Bd (uW (ρ * x') 0) Px (Pof ρ e (ω : ℂ) Y E)) (hEx : Bd (uW (ρ * x') 0) Ex E)
    {Cx : ℝ} (hSx : Bd (uW (ρ * x') 0) Cx (SomR e (ω : ℂ) Y E d))
    {D nY nc nW nZ nG nE nZ1 : ℝ} (hdn : ‖d‖ ≤ D) (hY : ‖Y‖ ≤ nY) (hc : ‖cOf ρ E‖ ≤ nc)
    (hW : ‖Wof ρ Y E‖ ≤ nW) (hZ : ‖Zof ρ (ω : ℂ) Y E‖ ≤ nZ) (hG : ‖Gof ρ (ω : ℂ) Y E‖ ≤ nG) (hEn : ‖E‖ ≤ nE)
    (hZ1 : ‖Z1of e (ω : ℂ) Y E‖ ≤ nZ1) : ¬ (‖deltaGom (ω : ℂ) Y Et dt - deltaGom (ω : ℂ) Y E d‖ ≤ (tauGomfull ρ ω e (e1 e) x' qt Px Ex Cx D nY nc nW nZ nG nE nZ1 N₀).1 ∧
    ‖Gof ρ (ω : ℂ) Y Et - Gof ρ (ω : ℂ) Y E‖ ≤ (tauGomfull ρ ω e (e1 e) x' qt Px Ex Cx D nY nc nW nZ nG nE nZ1 N₀).2) := by
  have hρ : 0 < ρ := Fact.out
  have hρx : 0 < ρ * x' := by nlinarith
  have hE0 : ‖Et - E‖ ≤ dEnum ρ x' (e1 e) qt Px Ex N₀ := delta_E he hE hEt hqt hlip hx' hP hEx
  set dE := dEnum ρ x' (e1 e) qt Px Ex N₀ with hdE
  have hdE0 : 0 ≤ dE := (norm_nonneg _).trans hE0
  have hdc := c_diff E Et hE0
  have hdc' : ‖cOf ρ Et - cOf ρ E‖ ≤ dcnum ρ nc dE :=
    hdc.trans (mul_le_mul_of_nonneg_right hc (by have := Real.exp_pos (ρ / 2 * dE); positivity))
  set dc := dcnum ρ nc dE with hdc_def
  have hdc0 : 0 ≤ dc := (norm_nonneg _).trans hdc'
  have hdW : ‖Wof ρ Y Et - Wof ρ Y E‖ ≤ dc * nY := (W_diff Y E Et hdc').trans (mul_le_mul_of_nonneg_left hY hdc0)
  set dW := dc * nY with hdW_def
  have hdZ : ‖Zof ρ (ω : ℂ) Y Et - Zof ρ (ω : ℂ) Y E‖ ≤ dW / ρ := Z_diff hω Y E Et hdW
  set dZ := dW / ρ with hdZ_def
  have hdZ0 : 0 ≤ dZ := (norm_nonneg _).trans hdZ
  have hdG : ‖Gof ρ (ω : ℂ) Y Et - Gof ρ (ω : ℂ) Y E‖ ≤ dGnum dc nZ dZ nc := by
    have := G_diff (ω : ℂ) Y E Et hdc' hdZ hZ
    refine this.trans ?_
    unfold dGnum
    have := mul_le_mul_of_nonneg_right hc hdZ0
    linarith
  set dG := dGnum dc nZ dZ nc with hdG_def
  have hdP : ‖Pof ρ e (ω : ℂ) Y Et - Pof ρ e (ω : ℂ) Y E‖ ≤ dPnum e ρ dZ nZ := P_diff he.1 (ω : ℂ) Y E Et hdZ hZ
  set dP := dPnum e ρ dZ nZ with hdP_def
  have hdZ1 : ‖Z1of e (ω : ℂ) Y Et - Z1of e (ω : ℂ) Y E‖ ≤ dZ1num e (e1 e) ρ dE dZ nZ nE := Z1_diff he (ω : ℂ) Y E Et hE0 hdZ hZ hEn
  have hdR1 : ‖R1of e (ω : ℂ) Y Et - R1of e (ω : ℂ) Y E‖ ≤ e1 e * (ρ * (dP + 2 * dE)) := R1_diff he (ω : ℂ) Y E Et hE0 hdP
  have hWt : ‖Wof ρ Y Et‖ ≤ nW + dW := by
    calc ‖Wof ρ Y Et‖ = ‖(Wof ρ Y Et - Wof ρ Y E) + Wof ρ Y E‖ := by congr 1; abel
      _ ≤ _ := (norm_add_le _ _).trans (add_le_add hdW hW) |>.trans (le_of_eq (add_comm _ _))
  have hct : ‖cOf ρ Et‖ ≤ nc + dc := by
    calc ‖cOf ρ Et‖ = ‖(cOf ρ Et - cOf ρ E) + cOf ρ E‖ := by congr 1; abel
      _ ≤ _ := (norm_add_le _ _).trans (add_le_add hdc' hc) |>.trans (le_of_eq (add_comm _ _))
  have hGt : ‖Gof ρ (ω : ℂ) Y Et‖ ≤ nG + dG := by
    calc ‖Gof ρ (ω : ℂ) Y Et‖ = ‖(Gof ρ (ω : ℂ) Y Et - Gof ρ (ω : ℂ) Y E) + Gof ρ (ω : ℂ) Y E‖ := by congr 1; abel
      _ ≤ _ := (norm_add_le _ _).trans (add_le_add hdG hG) |>.trans (le_of_eq (add_comm _ _))
  have hZt : ‖Zof ρ (ω : ℂ) Y Et‖ ≤ nZ + dZ := by
    calc ‖Zof ρ (ω : ℂ) Y Et‖ = ‖(Zof ρ (ω : ℂ) Y Et - Zof ρ (ω : ℂ) Y E) + Zof ρ (ω : ℂ) Y E‖ := by congr 1; abel
      _ ≤ _ := (norm_add_le _ _).trans (add_le_add hdZ hZ) |>.trans (le_of_eq (add_comm _ _))
  have hΔ := SomR_diff hω Y E Et d hdn hdZ1 hZ1 hWt hZt hdW hdZ hdR1
  have hT : ‖Dh ρ e N₀ (SomR e (ω : ℂ) Y E d)‖ ≤ (x' ^ (N₀ + 1))⁻¹ * Cx := by
    have : Bd (fun p : Idx => (ρ * x') ^ p.1) Cx (SomR e (ω : ℂ) Y E d) := hSx.mono_v fun p => by rw [uW_zero]
    exact norm_Dh_le he N₀ hx' this
  have hdd : ‖dt - d‖ ≤ ((x' ^ (N₀ + 1))⁻¹ * Cx +
      (dZ1num e (e1 e) ρ dE dZ nZ nE * (1 / ρ * ((nW + dW) * (ρ / 2 * D)) + 1 / |ω| * (nZ + dZ)) +
        nZ1 * (1 / ρ * (dW * (ρ / 2 * D)) + 1 / |ω| * dZ) + e1 e * (ρ * (dP + 2 * dE)) * D)) / (1 - qt) := by
    refine delta_d_gen he (fun g => SomR e (ω : ℂ) Y E g) (fun g => SomR e (ω : ℂ) Y Et g) hd hdt hqt ?_ hT hΔ
    rw [SomR_lin]; exact hL _
  refine ⟨?_, hdG⟩
  -- deltaGom = deltaG with k = 0 plus c Ḃ W
  have h1 := delta_diff (k := (0 : S ρ)) hω Y E Et d dt (K := 0) (by simp) hdn hdd hGt hWt hct hW hc hdG hdW hdc'
  have h2 : ‖cOf ρ Et * Bder ρ (ω : ℂ) (Wof ρ Y Et) - cOf ρ E * Bder ρ (ω : ℂ) (Wof ρ Y E)‖ ≤
      dc * (1 / |ω| * (nZ + dZ)) + nc * (1 / |ω| * dZ) := by
    have e1' : cOf ρ Et * Bder ρ (ω : ℂ) (Wof ρ Y Et) - cOf ρ E * Bder ρ (ω : ℂ) (Wof ρ Y E) =
        (cOf ρ Et - cOf ρ E) * Bder ρ (ω : ℂ) (Wof ρ Y Et) + cOf ρ E * Bder ρ (ω : ℂ) (Wof ρ Y Et - Wof ρ Y E) := by
      rw [map_sub]; ring
    rw [e1']
    refine (norm_add_le _ _).trans (add_le_add ?_ ?_)
    · refine (norm_mul_le _ _).trans (mul_le_mul hdc' ((norm_Bder_le hω _).trans (mul_le_mul_of_nonneg_left hZt (by positivity)))
        (norm_nonneg _) hdc0)
    · have : Bop ρ 0 (ω : ℂ) (Wof ρ Y Et - Wof ρ Y E) = Zof ρ (ω : ℂ) Y Et - Zof ρ (ω : ℂ) Y E := by
        unfold Zof; rw [map_sub]
      refine (norm_mul_le _ _).trans (mul_le_mul hc ((norm_Bder_le hω _).trans (mul_le_mul_of_nonneg_left ?_ (by positivity)))
        (norm_nonneg _) ((norm_nonneg _).trans hc))
      rw [this]; exact hdZ
  unfold deltaGom
  have h3 : deltaG (ω : ℂ) Y Et 0 dt + cOf ρ Et * Bder ρ (ω : ℂ) (Wof ρ Y Et) - (deltaG (ω : ℂ) Y E 0 d + cOf ρ E * Bder ρ (ω : ℂ) (Wof ρ Y E)) =
      (deltaG (ω : ℂ) Y Et 0 dt - deltaG (ω : ℂ) Y E 0 d) + (cOf ρ Et * Bder ρ (ω : ℂ) (Wof ρ Y Et) - cOf ρ E * Bder ρ (ω : ℂ) (Wof ρ Y E)) := by ring
  rw [h3]
  refine (norm_add_le _ _).trans ((add_le_add h1 h2).trans (le_of_eq ?_))
  unfold tauGomfull tauGnum
  simp only []
  ring
theorem wrong_dFgen_om (e : ℝ) (x₀ : S ρ × ℂ) (Ê : S ρ) (dE : S ρ × ℂ →L[ℂ] S ρ) : ¬ (dFgen ρ e x₀ Ê dE ((0 : S ρ), (1 : ℂ)) =
      (-(Aop ρ 0 e x₀.2 (deltaGom x₀.2 x₀.1 Ê (dE ((0 : S ρ), (1 : ℂ)))) + Ader ρ e x₀.2 (Gof ρ x₀.2 x₀.1 Ê)), 0)) := by
  unfold dFgen deltaGom deltaG
  simp only [map_zero, one_smul, zero_sub, mul_zero, add_zero, Prod.mk.injEq]
  refine ⟨?_, by simp⟩
  simp only [mul_add, add_assoc]
theorem wrong_tau_colom {N₀ : ℕ} {U : Set ℂ} {x₀ : ℂ → S ρ × ℂ} {E₁ : S ρ} {ε₁ qC R' : ℝ} (hCN : CNums N₀ U x₀ E₁ ε₁ qC R')
    {P : Set ℝ} {c h x : ℝ} (hhe : 0 ≤ c + h * x ∧ c + h * x < 1) (heU : ((c + h * x : ℝ) : ℂ) ∈ U)
    (X : ℝ → EOdd ρ →L[ℂ] EOdd ρ) (x₀R : ℝ → EOdd ρ) {E₀ : S ρ} {ε : ℝ} {q : NNReal}
    (hF : FieldContrE P (c + h * x) (thetaX ρ (x₀R (c + h * x) : XP ρ)) E₀ ε q)
    {Y : S ρ} {ω : ℝ} (hω : ω ≠ 0) (hxθ : thetaX ρ (x₀R (c + h * x) : XP ρ) = (Y, (ω : ℂ)))
    (hx₀ : x₀ ((c + h * x : ℝ) : ℂ) = (Y, (ω : ℂ))) (hEball : E₀ ∈ closedBall E₁ ε₁)
    {Xh : ℂ → XP ρ →L[ℂ] XP ρ}
    (hXhX : ∀ w : EOdd ρ, Xh (x : ℂ) (w : XP ρ) = ((X (c + h * x) w : EOdd ρ) : XP ρ)) {XA XAd : ℝ} (hXA0 : 0 ≤ XA) (hXAd0 : 0 ≤ XAd)
    (hXA : ∀ f : S ρ, ‖Xh (x : ℂ) ((thetaX ρ).symm (Aop ρ 0 (c + h * x) (ω : ℂ) f, 0))‖ ≤ XA * ‖f‖)
    (hXAd : ∀ f : S ρ, ‖Xh (x : ℂ) ((thetaX ρ).symm (Ader ρ (c + h * x) (ω : ℂ) f, 0))‖ ≤ XAd * ‖f‖)
    {qt : ℝ} (hqt : qt < 1) (hqC : qC = qt) {x' : ℝ} (hx' : 1 < x') {Px Ex Cx D nY nc nW nZ nG nE nZ1 : ℝ}
    (hP : Bd (uW (ρ * x') 0) Px (Pof ρ (c + h * x) (ω : ℂ) Y E₀)) (hEx : Bd (uW (ρ * x') 0) Ex E₀)
    (hdn : ∀ dE : S ρ × ℂ →L[ℂ] S ρ,
      HasFDerivAt (fun y : S ρ × ℂ => Efix ρ (c + h * x) y.2 y.1) dE (thetaX ρ (x₀R (c + h * x) : XP ρ)) →
      (∀ k', dE k' - fderiv ℂ (PhiJ ρ (c + h * x)) (E₀, thetaX ρ (x₀R (c + h * x) : XP ρ)) (dE k', 0) =
        fderiv ℂ (PhiJ ρ (c + h * x)) (E₀, thetaX ρ (x₀R (c + h * x) : XP ρ)) (0, k')) →
      ‖dE ((0 : S ρ), (1 : ℂ))‖ ≤ D ∧ Bd (uW (ρ * x') 0) Cx (SomR (c + h * x) (ω : ℂ) Y E₀ (dE ((0 : S ρ), (1 : ℂ)))))
    (hY : ‖Y‖ ≤ nY) (hcn : ‖cOf ρ E₀‖ ≤ nc) (hW : ‖Wof ρ Y E₀‖ ≤ nW) (hZ : ‖Zof ρ (ω : ℂ) Y E₀‖ ≤ nZ)
    (hG : ‖Gof ρ (ω : ℂ) Y E₀‖ ≤ nG) (hEn : ‖E₀‖ ≤ nE) (hZ1 : ‖Z1of (c + h * x) (ω : ℂ) Y E₀‖ ≤ nZ1) : ¬ (‖((colV X x₀R (c + h * x) colW : EOdd ρ) : XP ρ) -
        fcol ρ N₀ E₁ ε₁ Xh c h x₀ (thetaX ρ ((colW : EOdd ρ) : XP ρ)) (x : ℂ)‖ ≤
      XA * (tauGomfull ρ ω (c + h * x) (e1 (c + h * x)) x' qt Px Ex Cx D nY nc nW nZ nG nE nZ1 N₀).1 +
        XAd * (tauGomfull ρ ω (c + h * x) (e1 (c + h * x)) x' qt Px Ex Cx D nY nc nW nZ nG nE nZ1 N₀).2) := by
  set e := c + h * x with he
  have hρ : 0 < ρ := Fact.out
  have hFc := hF.toFieldContr
  have hre : (ω : ℂ).re ≠ 0 := by simpa using hω
  have hθW : thetaX ρ ((colW : EOdd ρ) : XP ρ) = ((0 : S ρ), (1 : ℂ)) := by simp [colW]
  -- the real side
  obtain ⟨L, dE, hL, hdE, hLeq, hLf⟩ := hasFDerivAt_Fmap hFc
  have hxθ' : thetaX ρ (x₀R e : XP ρ) = (Y, (ω : ℂ)) := hxθ
  have hdreal : dE ((0 : S ρ), (1 : ℂ)) = Hop ρ 0 e (SomR e (ω : ℂ) Y E₀ (dE ((0 : S ρ), (1 : ℂ)))) := by
    have := real_d_om hFc hLeq
    rw [hxθ'] at this
    simpa [Som_real] using this
  have hEfix' : E₀ = Phi ρ e (ω : ℂ) Y E₀ := by
    have := hFc.fix; rw [hxθ'] at this; simpa using this
  have hLW : ((dFodd (fun e => parityPres e) e (x₀R e) colW : EOdd ρ) : XP ρ) =
      (thetaX ρ).symm (-(Aop ρ 0 e (ω : ℂ) (deltaGom (ω : ℂ) Y E₀ (dE ((0 : S ρ), (1 : ℂ)))) +
        Ader ρ e (ω : ℂ) (Gof ρ (ω : ℂ) Y E₀)), 0) := by
    rw [coe_dFodd (fun e => parityPres e) hL colW, hθW, hLf, dFgen_om, hxθ']
  -- the tilde side
  have heU' : (e : ℂ) ∈ U := heU
  obtain ⟨Lt, hLt, hdtq, hcolT⟩ := tilde_d_om hCN heU' hre hx₀
  obtain ⟨L1, -, -, hLq, -⟩ := tilde_d_c hCN heU' hx₀
  set Et := EfT ρ N₀ E₁ ε₁ (e : ℂ) (x₀ (e : ℂ)) with hEt
  have hR0 : dist (x₀ (e : ℂ)) (x₀ (e : ℂ)) < R' := by simpa using hCN.R_pos
  obtain ⟨hEtball, hEtfix0⟩ := EfT_spec hCN heU' hR0
  have hEtfix : Et = PhiT ρ N₀ (e : ℂ) (ω : ℂ) Y Et := by
    calc Et = PhiT ρ N₀ (e : ℂ) (x₀ (e : ℂ)).2 (x₀ (e : ℂ)).1 Et := hEtfix0
      _ = _ := by rw [hx₀]
  have hlip : ‖PhiT ρ N₀ (e : ℂ) (ω : ℂ) Y E₀ - PhiT ρ N₀ (e : ℂ) (ω : ℂ) Y Et‖ ≤ qt * ‖E₀ - Et‖ := by
    have := (hCN.lip (e : ℂ) heU' (x₀ (e : ℂ)) hR0).dist_le_mul E₀ hEball Et hEtball
    rw [Real.coe_toNNReal qC hCN.q_nonneg, hx₀] at this
    simpa [dist_eq_norm, hqC] using this
  have hdt : Lt ((0 : S ρ), (1 : ℂ)) = HopT ρ N₀ (e : ℂ) (SomR e (ω : ℂ) Y Et (Lt ((0 : S ρ), (1 : ℂ)))) := by
    rw [← Som_real]; exact hdtq
  obtain ⟨hDn, hSx⟩ := hdn dE hdE hLeq
  have hLq' : ∀ g : S ρ, ‖HopT ρ N₀ (e : ℂ) (Z1of e (ω : ℂ) Y Et * Bop ρ 0 (ω : ℂ) (Wof ρ Y Et * Id' g) +
      R1of e (ω : ℂ) Y Et * g)‖ ≤ qt * ‖g‖ := by
    intro g
    have := hLq g
    rw [Z1c_real, R1c_real] at this
    simpa [hqC] using this
  obtain ⟨hA1, hA2⟩ := tau_Gom (e := e) ⟨hhe.1, hhe.2⟩ (N₀ := N₀) hω (Y := Y) (E := E₀) (Et := Et) (d := dE ((0 : S ρ), (1 : ℂ)))
    (dt := Lt ((0 : S ρ), (1 : ℂ))) hEfix' hEtfix hqt hlip hdreal hdt hLq' hx' hP hEx hSx hDn hY hcn hW hZ hG hEn hZ1
  have hfcol : fcol ρ N₀ E₁ ε₁ Xh c h x₀ ((0 : S ρ), (1 : ℂ)) (x : ℂ) =
      (thetaX ρ).symm ((0 : S ρ), (1 : ℂ)) - Xh (x : ℂ) ((thetaX ρ).symm
        (-(Aop ρ 0 e (ω : ℂ) (deltaGom (ω : ℂ) Y Et (Lt ((0 : S ρ), (1 : ℂ)))) + Ader ρ e (ω : ℂ) (Gof ρ (ω : ℂ) Y Et)), 0)) := by
    unfold fcol
    have hee : ((c : ℂ) + h * (x : ℂ)) = (e : ℂ) := by rw [he]; push_cast; ring
    rw [hee, hcolT, AopC_real, AderC_real]
  rw [hθW, hfcol]
  have hcolV : ((colV X x₀R e colW : EOdd ρ) : XP ρ) = (thetaX ρ).symm ((0 : S ρ), (1 : ℂ)) -
      Xh (x : ℂ) ((thetaX ρ).symm (-(Aop ρ 0 e (ω : ℂ) (deltaGom (ω : ℂ) Y E₀ (dE ((0 : S ρ), (1 : ℂ)))) +
        Ader ρ e (ω : ℂ) (Gof ρ (ω : ℂ) Y E₀)), 0)) := by
    have h1 : colV X x₀R e colW = colW - X e (dFodd (fun e => parityPres e) e (x₀R e) colW) := rfl
    rw [h1]
    have : ((colW - X e (dFodd (fun e => parityPres e) e (x₀R e) colW) : EOdd ρ) : XP ρ) =
        ((colW : EOdd ρ) : XP ρ) - ((X e (dFodd (fun e => parityPres e) e (x₀R e) colW) : EOdd ρ) : XP ρ) := rfl
    rw [this, ← hXhX, hLW]
    have : ((colW : EOdd ρ) : XP ρ) = (thetaX ρ).symm ((0 : S ρ), (1 : ℂ)) := by
      rw [← hθW]; simp
    rw [this]
  rw [hcolV]
  have hsub : ∀ a b : S ρ, (thetaX ρ).symm (-a, 0) - (thetaX ρ).symm (-b, 0) = -(thetaX ρ).symm (a - b, 0) := by
    intro a b; rw [← map_sub, ← map_neg]; congr 1; ext <;> simp [sub_eq_add_neg, add_comm]
  set a_t := Aop ρ 0 e (ω : ℂ) (deltaGom (ω : ℂ) Y Et (Lt ((0 : S ρ), (1 : ℂ)))) + Ader ρ e (ω : ℂ) (Gof ρ (ω : ℂ) Y Et) with ha_t
  set a_r := Aop ρ 0 e (ω : ℂ) (deltaGom (ω : ℂ) Y E₀ (dE ((0 : S ρ), (1 : ℂ)))) + Ader ρ e (ω : ℂ) (Gof ρ (ω : ℂ) Y E₀) with ha_r
  have hdiff : (thetaX ρ).symm (0, 1) - Xh (x : ℂ) ((thetaX ρ).symm (-a_r, 0)) -
      ((thetaX ρ).symm (0, 1) - Xh (x : ℂ) ((thetaX ρ).symm (-a_t, 0))) =
      -(Xh (x : ℂ) ((thetaX ρ).symm (Aop ρ 0 e (ω : ℂ) (deltaGom (ω : ℂ) Y Et (Lt ((0 : S ρ), (1 : ℂ))) -
          deltaGom (ω : ℂ) Y E₀ (dE ((0 : S ρ), (1 : ℂ)))), 0)) +
      Xh (x : ℂ) ((thetaX ρ).symm (Ader ρ e (ω : ℂ) (Gof ρ (ω : ℂ) Y Et - Gof ρ (ω : ℂ) Y E₀), 0))) := by
    have h1 : (thetaX ρ).symm (-a_t, 0) - (thetaX ρ).symm (-a_r, 0) = -((thetaX ρ).symm (a_t - a_r, 0)) := hsub a_t a_r
    have h2 : a_t - a_r = Aop ρ 0 e (ω : ℂ) (deltaGom (ω : ℂ) Y Et (Lt ((0 : S ρ), (1 : ℂ))) - deltaGom (ω : ℂ) Y E₀ (dE ((0 : S ρ), (1 : ℂ)))) +
        Ader ρ e (ω : ℂ) (Gof ρ (ω : ℂ) Y Et - Gof ρ (ω : ℂ) Y E₀) := by
      rw [ha_t, ha_r, map_sub, map_sub]; abel
    have h3 : (thetaX ρ).symm (a_t - a_r, 0) = (thetaX ρ).symm (Aop ρ 0 e (ω : ℂ) (deltaGom (ω : ℂ) Y Et (Lt ((0 : S ρ), (1 : ℂ))) -
        deltaGom (ω : ℂ) Y E₀ (dE ((0 : S ρ), (1 : ℂ)))), 0) + (thetaX ρ).symm (Ader ρ e (ω : ℂ) (Gof ρ (ω : ℂ) Y Et - Gof ρ (ω : ℂ) Y E₀), 0) := by
      rw [h2, ← map_add]; congr 1; ext <;> simp
    have h4 : Xh (x : ℂ) ((thetaX ρ).symm (-a_t, 0)) - Xh (x : ℂ) ((thetaX ρ).symm (-a_r, 0)) =
        -(Xh (x : ℂ) ((thetaX ρ).symm (a_t - a_r, 0))) := by
      rw [← map_sub, h1, map_neg]
    rw [h3, map_add] at h4
    have : (thetaX ρ).symm (0, 1) - Xh (x : ℂ) ((thetaX ρ).symm (-a_r, 0)) -
        ((thetaX ρ).symm (0, 1) - Xh (x : ℂ) ((thetaX ρ).symm (-a_t, 0))) =
        Xh (x : ℂ) ((thetaX ρ).symm (-a_t, 0)) - Xh (x : ℂ) ((thetaX ρ).symm (-a_r, 0)) := by abel
    rw [this, h4]
  rw [hdiff, norm_neg]
  refine (norm_add_le _ _).trans (add_le_add ((hXA _).trans (mul_le_mul_of_nonneg_left ?_ hXA0))
    ((hXAd _).trans (mul_le_mul_of_nonneg_left ?_ hXAd0)))
  · exact hA1
  · exact hA2
end DSS.NKWideTauOm

-- NKWideTauNum
set_option linter.unusedSectionVars false
namespace DSS.NKWideTauNum
open DSS.NKAlgebra DSS.NKConcrete DSS.NKHigh DSS.NKWide DSS.NKWideColumn DSS.NKWideBound DSS.NKWideDelta DSS.NKWideTau DSS.NKWideTau2
  DSS.NKWideTau3 DSS.NKWideTau4 DSS.NKWideTau5 DSS.NKWideTau6 DSS.NKWideB DSS.NKWideOm DSS.NKWideTauOm DSS.NKComplexE DSS.NKComplexCol
  DSS.NKColumnBound DSS.NKContrNumbers Metric Set
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_hdn_colY {P : Set ℝ} {e : ℝ} {x : EOdd ρ} {E₀ : S ρ} {ε : ℝ} {q : NNReal}
    (hF : FieldContrE P e (thetaX ρ (x : XP ρ)) E₀ ε q) {Y : S ρ} {ω : ℝ} (hω : ω ≠ 0)
    (hxθ : thetaX ρ (x : XP ρ) = (Y, (ω : ℂ))) {cn Wn Gn y1 z1 r1 cx Wx Gx y1x z1x r1x : ℝ}
    (hF0 : FieldBd ρ 0 e (ω : ℂ) Y E₀ cn Wn Gn y1 z1 r1) (hq0 : qB Wn z1 r1 < 1) {x' : ℝ} (hx' : 1 < x')
    (hFx : FieldBd (ρ * x') 0 e (ω : ℂ) Y E₀ cx Wx Gx y1x z1x r1x) (hqx : qB Wx z1x r1x < 1) (p : Idx) (hp : ¬ Even p.2) : ¬ (∀ dE : S ρ × ℂ →L[ℂ] S ρ, HasFDerivAt (fun y : S ρ × ℂ => Efix ρ e y.2 y.1) dE (thetaX ρ (x : XP ρ)) →
      (∀ k', dE k' - fderiv ℂ (PhiJ ρ e) (E₀, thetaX ρ (x : XP ρ)) (dE k', 0) =
        fderiv ℂ (PhiJ ρ e) (E₀, thetaX ρ (x : XP ρ)) (0, k')) →
      ‖dE (thetaX ρ ((colY p hp : EOdd ρ) : XP ρ))‖ ≤ d0B ρ cn Wn y1 z1 r1 * ρ ^ p.1 ∧
        Bd (uW (ρ * x') 0) (CxY ρ x' cx Wx y1x z1x r1x p.1)
          (Sof e (ω : ℂ) Y E₀ (dE (thetaX ρ ((colY p hp : EOdd ρ) : XP ρ))) (thetaX ρ ((colY p hp : EOdd ρ) : XP ρ)).1)) := by
  intro dE hdE hLeq
  have hρ : 0 < ρ := Fact.out
  have hρx : 0 < ρ * x' := by nlinarith
  have hFc := hF.toFieldContr
  rw [hxθ] at hFc hdE hLeq
  have hk2 : (thetaX ρ ((colY p hp : EOdd ρ) : XP ρ)).2 = 0 := by simp [colY]
  have hk0 := bd_colY (ρ := ρ) hρ.le 0 p hp
  have hkx := bd_colY (ρ := ρ) hρx.le 0 p hp
  have hd0 := dE_bd hρ le_rfl hFc hω rfl hF0 hq0 hLeq hk2 hk0
  have hdx := dE_bd hρx le_rfl hFc hω rfl hFx hqx hLeq hk2 hkx
  refine ⟨?_, ?_⟩
  · have : Bd (fun p' : Idx => ρ ^ p'.1) (d0B ρ cn Wn y1 z1 r1 * ρ ^ p.1) (dE (thetaX ρ ((colY p hp : EOdd ρ) : XP ρ))) :=
      hd0.mono_v fun p' => by rw [vW_zero]
    exact bd_wt_iff.1 this
  · have := bd_Sof hρx le_rfl hω hFx hkx hdx
    refine (this.mono_v fun p' => ?_).mono_C (le_of_eq ?_)
    · rw [uW_zero, vW_zero]
    · unfold CxY; rfl
theorem wrong_norm_Bd_uW0 {r C : ℝ} {g : S ρ} (h : Bd (uW r 0) C g) (hr : r = ρ) : ¬ (‖g‖ ≤ C) := by
  subst hr
  exact bd_wt_iff.1 (h.mono_v fun p => by rw [uW_zero])
theorem wrong_tau_colY {N₀ : ℕ} {U : Set ℂ} {x₀ : ℂ → S ρ × ℂ} {E₁ : S ρ} {ε₁ qC R' : ℝ} (hCN : CNums N₀ U x₀ E₁ ε₁ qC R')
    {P : Set ℝ} {c h x : ℝ} (hhe : 0 ≤ c + h * x ∧ c + h * x < 1) (heU : ((c + h * x : ℝ) : ℂ) ∈ U)
    (X : ℝ → EOdd ρ →L[ℂ] EOdd ρ) (x₀R : ℝ → EOdd ρ) {E₀ : S ρ} {ε : ℝ} {q : NNReal}
    (hF : FieldContrE P (c + h * x) (thetaX ρ (x₀R (c + h * x) : XP ρ)) E₀ ε q)
    {Y : S ρ} {ω : ℝ} (hω : ω ≠ 0) (hxθ : thetaX ρ (x₀R (c + h * x) : XP ρ) = (Y, (ω : ℂ)))
    (hx₀ : x₀ ((c + h * x : ℝ) : ℂ) = (Y, (ω : ℂ))) (hEball : E₀ ∈ closedBall E₁ ε₁) (p : Idx) (hp : ¬ Even p.2)
    {Xh : ℂ → XP ρ →L[ℂ] XP ρ}
    (hXhX : ∀ w : EOdd ρ, Xh (x : ℂ) (w : XP ρ) = ((X (c + h * x) w : EOdd ρ) : XP ρ)) {XA : ℝ} (hXA0 : 0 ≤ XA)
    (hXA : ∀ f : S ρ, ‖Xh (x : ℂ) ((thetaX ρ).symm (Aop ρ 0 (c + h * x) (ω : ℂ) f, 0))‖ ≤ XA * ‖f‖)
    {qt : ℝ} (hqt : qt < 1) (hqC : qC = qt) {x' : ℝ} (hx' : 1 < x') {Px Ex nY nZ nE : ℝ}
    (hP : Bd (uW (ρ * x') 0) Px (Pof ρ (c + h * x) (ω : ℂ) Y E₀)) (hEx : Bd (uW (ρ * x') 0) Ex E₀)
    {cn Wn Gn y1 z1 r1 cx Wx Gx y1x z1x r1x : ℝ} (hF0 : FieldBd ρ 0 (c + h * x) (ω : ℂ) Y E₀ cn Wn Gn y1 z1 r1)
    (hq0 : qB Wn z1 r1 < 1) (hFx : FieldBd (ρ * x') 0 (c + h * x) (ω : ℂ) Y E₀ cx Wx Gx y1x z1x r1x) (hqx : qB Wx z1x r1x < 1)
    (hY : ‖Y‖ ≤ nY) (hZ : ‖Zof ρ (ω : ℂ) Y E₀‖ ≤ nZ) (hEn : ‖E₀‖ ≤ nE) : ¬ (‖((colV X x₀R (c + h * x) (colY p hp) : EOdd ρ) : XP ρ) -
        fcol ρ N₀ E₁ ε₁ Xh c h x₀ (thetaX ρ ((colY p hp : EOdd ρ) : XP ρ)) (x : ℂ)‖ ≤
      XA * tauGfull ρ (c + h * x) (e1 (c + h * x)) x' qt Px Ex (CxY ρ x' cx Wx y1x z1x r1x p.1) (ρ ^ p.1)
        (d0B ρ cn Wn y1 z1 r1 * ρ ^ p.1) nY cn Wn nZ Gn nE z1 N₀) := by
  have hρ : 0 < ρ := Fact.out
  have hk : ‖(thetaX ρ ((colY p hp : EOdd ρ) : XP ρ)).1‖ ≤ ρ ^ p.1 := by
    have h1 := bd_colY (ρ := ρ) hρ.le 0 p hp
    exact bd_wt_iff.1 (h1.mono_v fun p' => by rw [vW_zero])
  have hk2 : (thetaX ρ ((colY p hp : EOdd ρ) : XP ρ)).2 = 0 := by simp [colY]
  refine tau_col hCN hhe heU X x₀R hF hω hxθ hx₀ hEball (colY p hp) hk2 hXhX hXA0 hXA hqt hqC hx' hP hEx hk
    (hdn_colY hF hω hxθ hF0 hq0 hx' hFx hqx p hp) hY (norm_Bd_uW0 hF0.c rfl) (norm_Bd_uW0 hF0.W rfl) hZ (norm_Bd_uW0 hF0.G rfl) hEn
    (norm_Bd_uW0 hF0.Z1 rfl)
theorem wrong_bd_SomR {r : ℝ} (hr : 0 < r) {e : ℝ} {ω : ℝ} (hω : ω ≠ 0) {Y E : S ρ} {cn Wn Gn y1 z1 r1 : ℝ}
    (hF : FieldBd r 0 e (ω : ℂ) Y E cn Wn Gn y1 z1 r1) {Zn D : ℝ} (hZ : Bd (vW r 0 0) Zn (Zof ρ (ω : ℂ) Y E)) {d : S ρ}
    (hd : Bd (vW r 0 0) D d) : ¬ (Bd (vW r 0 0) (z1 * (r⁻¹ * (Wn * (r * D / 2)) + 1 / |ω| * Zn) + r1 * D) (SomR e (ω : ℂ) Y E d)) := by
  have hvn := vW_nonneg (r := r) hr.le 0 0
  have hm : ∀ p q, vW r 0 0 (p + q) ≤ uW r 0 p * vW r 0 0 q := fun p q => vW_add hr.le (le_refl 0) 0 p q
  have h1 : Bd (vW r 0 0) (Wn * (r * D / 2)) (Wof ρ Y E * Id' d) := Bd.mul1 hvn hvn hm hF.W (bd_Id hr hd)
  have h2 := Bd.Bop_vW hr hω h1
  have h3 := bd_Bder hvn hω (f := Wof ρ Y E) (C := Zn) hZ
  have h4 := Bd.mul1 hvn hvn hm hF.Z1 (h2.add hvn h3)
  have h5 := Bd.mul1 hvn hvn hm hF.R1 hd
  exact h4.add hvn h5
theorem wrong_hdn_colW {P : Set ℝ} {e : ℝ} {x : EOdd ρ} {E₀ : S ρ} {ε : ℝ} {q : NNReal}
    (hF : FieldContrE P e (thetaX ρ (x : XP ρ)) E₀ ε q) {Y : S ρ} {ω : ℝ} (hω : ω ≠ 0)
    (hxθ : thetaX ρ (x : XP ρ) = (Y, (ω : ℂ))) {cn Wn Gn y1 z1 r1 cx Wx Gx y1x z1x r1x Zn Zx : ℝ}
    (hF0 : FieldBd ρ 0 e (ω : ℂ) Y E₀ cn Wn Gn y1 z1 r1) (hZ0 : Bd (vW ρ 0 0) Zn (Zof ρ (ω : ℂ) Y E₀))
    (hq0 : qB Wn z1 r1 < 1) {x' : ℝ} (hx' : 1 < x')
    (hFx : FieldBd (ρ * x') 0 e (ω : ℂ) Y E₀ cx Wx Gx y1x z1x r1x) (hZx : Bd (vW (ρ * x') 0 0) Zx (Zof ρ (ω : ℂ) Y E₀))
    (hqx : qB Wx z1x r1x < 1) : ¬ (∀ dE : S ρ × ℂ →L[ℂ] S ρ, HasFDerivAt (fun y : S ρ × ℂ => Efix ρ e y.2 y.1) dE (thetaX ρ (x : XP ρ)) →
      (∀ k', dE k' - fderiv ℂ (PhiJ ρ e) (E₀, thetaX ρ (x : XP ρ)) (dE k', 0) =
        fderiv ℂ (PhiJ ρ e) (E₀, thetaX ρ (x : XP ρ)) (0, k')) →
      ‖dE ((0 : S ρ), (1 : ℂ))‖ ≤ z1 * (1 / |ω| * Zn) / (1 - qB Wn z1 r1) ∧
        Bd (uW (ρ * x') 0) (z1x * ((ρ * x')⁻¹ * (Wx * (ρ * x' * (z1x * (1 / |ω| * Zx) / (1 - qB Wx z1x r1x)) / 2)) + 1 / |ω| * Zx) +
          r1x * (z1x * (1 / |ω| * Zx) / (1 - qB Wx z1x r1x))) (SomR e (ω : ℂ) Y E₀ (dE ((0 : S ρ), (1 : ℂ))))) := by
  intro dE hdE hLeq
  have hρ : 0 < ρ := Fact.out
  have hρx : 0 < ρ * x' := by nlinarith
  have hFc := hF.toFieldContr
  rw [hxθ] at hFc hdE hLeq
  have hd0 := dE_bd_om hρ hFc hω rfl hF0 hZ0 hq0 hLeq
  have hdx := dE_bd_om hρx hFc hω rfl hFx hZx hqx hLeq
  refine ⟨?_, ?_⟩
  · have : Bd (fun p' : Idx => ρ ^ p'.1) (z1 * (1 / |ω| * Zn) / (1 - qB Wn z1 r1)) (dE ((0 : S ρ), (1 : ℂ))) :=
      hd0.mono_v fun p' => by rw [vW_zero]
    exact bd_wt_iff.1 this
  · have := bd_SomR hρx hω hFx hZx hdx
    exact this.mono_v fun p' => by rw [uW_zero, vW_zero]
theorem wrong_tau_colW {N₀ : ℕ} {U : Set ℂ} {x₀ : ℂ → S ρ × ℂ} {E₁ : S ρ} {ε₁ qC R' : ℝ} (hCN : CNums N₀ U x₀ E₁ ε₁ qC R')
    {P : Set ℝ} {c h x : ℝ} (hhe : 0 ≤ c + h * x ∧ c + h * x < 1) (heU : ((c + h * x : ℝ) : ℂ) ∈ U)
    (X : ℝ → EOdd ρ →L[ℂ] EOdd ρ) (x₀R : ℝ → EOdd ρ) {E₀ : S ρ} {ε : ℝ} {q : NNReal}
    (hF : FieldContrE P (c + h * x) (thetaX ρ (x₀R (c + h * x) : XP ρ)) E₀ ε q)
    {Y : S ρ} {ω : ℝ} (hω : ω ≠ 0) (hxθ : thetaX ρ (x₀R (c + h * x) : XP ρ) = (Y, (ω : ℂ)))
    (hx₀ : x₀ ((c + h * x : ℝ) : ℂ) = (Y, (ω : ℂ))) (hEball : E₀ ∈ closedBall E₁ ε₁)
    {Xh : ℂ → XP ρ →L[ℂ] XP ρ}
    (hXhX : ∀ w : EOdd ρ, Xh (x : ℂ) (w : XP ρ) = ((X (c + h * x) w : EOdd ρ) : XP ρ)) {XA XAd : ℝ} (hXA0 : 0 ≤ XA) (hXAd0 : 0 ≤ XAd)
    (hXA : ∀ f : S ρ, ‖Xh (x : ℂ) ((thetaX ρ).symm (Aop ρ 0 (c + h * x) (ω : ℂ) f, 0))‖ ≤ XA * ‖f‖)
    (hXAd : ∀ f : S ρ, ‖Xh (x : ℂ) ((thetaX ρ).symm (Ader ρ (c + h * x) (ω : ℂ) f, 0))‖ ≤ XAd * ‖f‖)
    {qt : ℝ} (hqt : qt < 1) (hqC : qC = qt) {x' : ℝ} (hx' : 1 < x') {Px Ex nY nE : ℝ}
    (hP : Bd (uW (ρ * x') 0) Px (Pof ρ (c + h * x) (ω : ℂ) Y E₀)) (hEx : Bd (uW (ρ * x') 0) Ex E₀)
    {cn Wn Gn y1 z1 r1 cx Wx Gx y1x z1x r1x Zn Zx : ℝ} (hF0 : FieldBd ρ 0 (c + h * x) (ω : ℂ) Y E₀ cn Wn Gn y1 z1 r1)
    (hZ0 : Bd (vW ρ 0 0) Zn (Zof ρ (ω : ℂ) Y E₀)) (hq0 : qB Wn z1 r1 < 1)
    (hFx : FieldBd (ρ * x') 0 (c + h * x) (ω : ℂ) Y E₀ cx Wx Gx y1x z1x r1x) (hZx : Bd (vW (ρ * x') 0 0) Zx (Zof ρ (ω : ℂ) Y E₀))
    (hqx : qB Wx z1x r1x < 1) (hY : ‖Y‖ ≤ nY) (hEn : ‖E₀‖ ≤ nE) : ¬ (‖((colV X x₀R (c + h * x) colW : EOdd ρ) : XP ρ) -
        fcol ρ N₀ E₁ ε₁ Xh c h x₀ (thetaX ρ ((colW : EOdd ρ) : XP ρ)) (x : ℂ)‖ ≤
      XA * (tauGomfull ρ ω (c + h * x) (e1 (c + h * x)) x' qt Px Ex
        (z1x * ((ρ * x')⁻¹ * (Wx * (ρ * x' * (z1x * (1 / |ω| * Zx) / (1 - qB Wx z1x r1x)) / 2)) + 1 / |ω| * Zx) +
          r1x * (z1x * (1 / |ω| * Zx) / (1 - qB Wx z1x r1x)))
        (z1 * (1 / |ω| * Zn) / (1 - qB Wn z1 r1)) nY cn Wn Zn Gn nE z1 N₀).1 +
      XAd * (tauGomfull ρ ω (c + h * x) (e1 (c + h * x)) x' qt Px Ex
        (z1x * ((ρ * x')⁻¹ * (Wx * (ρ * x' * (z1x * (1 / |ω| * Zx) / (1 - qB Wx z1x r1x)) / 2)) + 1 / |ω| * Zx) +
          r1x * (z1x * (1 / |ω| * Zx) / (1 - qB Wx z1x r1x)))
        (z1 * (1 / |ω| * Zn) / (1 - qB Wn z1 r1)) nY cn Wn Zn Gn nE z1 N₀).2) := by
  have hZn : ‖Zof ρ (ω : ℂ) Y E₀‖ ≤ Zn := bd_wt_iff.1 (hZ0.mono_v fun p' => by rw [vW_zero])
  exact tau_colom hCN hhe heU X x₀R hF hω hxθ hx₀ hEball hXhX hXA0 hXAd0 hXA hXAd hqt hqC hx' hP hEx
    (hdn_colW hF hω hxθ hF0 hZ0 hq0 hx' hFx hZx hqx) hY (norm_Bd_uW0 hF0.c rfl) (norm_Bd_uW0 hF0.W rfl) hZn
    (norm_Bd_uW0 hF0.G rfl) hEn (norm_Bd_uW0 hF0.Z1 rfl)
end DSS.NKWideTauNum

