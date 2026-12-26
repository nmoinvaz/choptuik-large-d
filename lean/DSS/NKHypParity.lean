import DSS.NKHypDE
import DSS.NKParity
import DSS.NKBindBox

/-!
# The parity condition `XA ≥ 1 + e` goes (`Check.hXA1`; #1329, leancurv, row 101)

`box_certificate` asks `Check.hXA1 : 1 + ef ≤ XA`: `hXA` (`‖X̂(A f, 0)‖ ≤ XA ‖f‖`) for every `f`. The program's `XA` is the norm of `X′A` on the odd harmonics: the
even harmonic `(0, 0)` has `|a| = 1 + e` above it, so `hXA1` fails for the stored numbers.

The columns of `F` are odd (`parityPres`): in the chain `tau_col`, `tau_colom`, `tau_F` → `near_col`, `omega_col`, `res_col` → `contr_box` the extension `X̂` is only
ever applied to the odd part. So the chain is run with `X̂′ = X̂ ∘ P`, `P (f, ω) = ((f − σ f)/2, ω)`, which is `X̂` on `EOdd` (`hXhX`) and kills the even part of
`f`, so that `hXA` for every `f` is the program's `Amax` on the odd harmonics (`hXA_odd`, `hXAd_odd`; `norm_a_le_odd`). No fact about the parity of the fields `E`, `dE`,
`L` is needed: the old lemmas are used unchanged with `X̂′`. `box_certificate2` is `box_certificate` with `CheckP` (`Check` without `hXA1`) and the argument `hAf : 1/√(1 + wlow²) + ef ≤ XA`.
The NKHypGrow lemmas that take `n.Check ρ` are copied with `n.CheckP ρ` (same proofs; they never use `hXA1`).
-/

set_option linter.unusedSectionVars false
set_option maxHeartbeats 1600000

namespace DSS.NKHypParity

open Metric Set DSS.NKWideBound DSS.NKBindBox DSS.NKWideContr DSS.NKColumnProg DSS.NKContrNumbers DSS.NKBindForm DSS.NKWideOm DSS.NKLipT DSS.NKComplexCol DSS.NKCenterData DSS.NKConcrete DSS.NKColumnBound DSS.NKBoxLocal DSS.NKBoxCover DSS.NKCenters DSS.NKCheb DSS.NKReal DSS.NKBoxArith DSS.NKBindCol DSS.NKBindNums DSS.NKAlgebra DSS.NKWide DSS.NKWideColumn DSS.NKWideTau DSS.NKWideB DSS.NKWideDelta DSS.NKComplexE DSS.NKFieldWF DSS.NKBindNorm DSS.NKHypGrow Filter Topology

variable {ρ : ℝ} [Fact (0 < ρ)]

section Podd

/-- The odd part `(f − σ f)/2` (the harmonics `μ` odd). -/
noncomputable def Podd (ρ : ℝ) [Fact (0 < ρ)] : S ρ →L[ℂ] S ρ := (1 / 2 : ℂ) • (ContinuousLinearMap.id ℂ (S ρ) - sigma ρ)

theorem coef_Podd (f : S ρ) (p : Idx) : Alg.coef p (Podd ρ f) = ((1 - (-1 : ℂ) ^ p.2) / 2) * Alg.coef p f := by
  unfold Podd
  simp only [smul_apply, sub_apply, ContinuousLinearMap.id_apply, map_smul, map_sub, coef_sigma, smul_eq_mul]
  ring

theorem norm_sigma_le : ‖sigma ρ‖ ≤ 1 := by
  have : ‖sgnB‖ ≤ 1 := by
    unfold sgnB
    exact BoundedContinuousFunction.norm_ofNormedAddCommGroup_le _ zero_le_one _
  exact (norm_diagA_le _).trans this

theorem norm_Podd_le : ‖Podd ρ‖ ≤ 1 := by
  unfold Podd
  calc ‖(1 / 2 : ℂ) • (ContinuousLinearMap.id ℂ (S ρ) - sigma ρ)‖ ≤ ‖(1 / 2 : ℂ)‖ * ‖ContinuousLinearMap.id ℂ (S ρ) - sigma ρ‖ := ContinuousLinearMap.opNorm_smul_le _ _
    _ ≤ (1 / 2) * (1 + 1) := by
        refine mul_le_mul (by simp) ?_ (norm_nonneg _) (by norm_num)
        exact (norm_sub_le _ _).trans (add_le_add ContinuousLinearMap.norm_id_le norm_sigma_le)
    _ = 1 := by norm_num

theorem Podd_of_odd {f : S ρ} (h : sigma ρ f = -f) : Podd ρ f = f := by
  unfold Podd
  simp only [smul_apply, sub_apply, ContinuousLinearMap.id_apply, h]
  rw [sub_neg_eq_add, ← two_smul ℂ f, smul_smul]; norm_num

/-- The projection `(f, ω) ↦ (P f, ω)` of `XP`. -/
noncomputable def Ppi (ρ : ℝ) [Fact (0 < ρ)] : XP ρ →L[ℂ] XP ρ :=
  ((thetaX ρ).symm : S ρ × ℂ →L[ℂ] XP ρ).comp ((Podd ρ).prodMap (ContinuousLinearMap.id ℂ ℂ) |>.comp (thetaX ρ : XP ρ →L[ℂ] S ρ × ℂ))

theorem thetaX_Ppi (v : XP ρ) : thetaX ρ (Ppi ρ v) = (Podd ρ (thetaX ρ v).1, (thetaX ρ v).2) := by
  simp [Ppi]; rfl

theorem norm_Ppi_le : ‖Ppi ρ‖ ≤ 1 := by
  refine ContinuousLinearMap.opNorm_le_bound _ zero_le_one fun v => ?_
  rw [norm_XP, norm_XP, thetaX_Ppi, one_mul]
  have := (Podd ρ).le_opNorm (thetaX ρ v).1
  have h2 : ‖Podd ρ (thetaX ρ v).1‖ ≤ ‖(thetaX ρ v).1‖ := this.trans (mul_le_of_le_one_left (norm_nonneg _) norm_Podd_le)
  simp only
  linarith

theorem Ppi_eodd (w : EOdd ρ) : Ppi ρ (w : XP ρ) = (w : XP ρ) := by
  have hY : sigma ρ (thetaX ρ (w : XP ρ)).1 = -(thetaX ρ (w : XP ρ)).1 := sigma_of_odd w.2
  apply (thetaX ρ).injective
  rw [thetaX_Ppi, Podd_of_odd hY]

/-- `X̂ ∘ P`: the extension of the matrices on the odd part. -/
noncomputable def XhP (K : ℕ) (S : Finset Co) (M : ℕ → Co → Co → ℂ) (s : ℂ) : XP ρ →L[ℂ] XP ρ := XhPoly K S M s ∘L Ppi ρ

theorem XhP_differentiable (K : ℕ) (S : Finset Co) (M : ℕ → Co → Co → ℂ) : Differentiable ℂ (XhP (ρ := ρ) K S M) := fun s =>
  ((XhPoly_differentiable (ρ := ρ) K S M s).clm_comp (differentiableAt_const (Ppi ρ)))

theorem XhP_real {a b : ℝ} (hab : a < b) (K : ℕ) (S : Finset Co) (M : ℕ → Co → Co → ℂ) (x : ℝ) (w : EOdd ρ) :
    XhP K S M (x : ℂ) (w : XP ρ) = ((XPoly K S M a b ((a + b) / 2 + (b - a) / 2 * x) w : EOdd ρ) : XP ρ) := by
  unfold XhP
  simp only [ContinuousLinearMap.comp_apply, Ppi_eodd]
  exact XhPoly_real hab K S M x w

theorem XhP_norm_le (K : ℕ) (S : Finset Co) (M : ℕ → Co → Co → ℂ) (s : ℂ) : ‖XhP (ρ := ρ) K S M s‖ ≤ ‖XhPoly (ρ := ρ) K S M s‖ :=
  (ContinuousLinearMap.opNorm_comp_le _ _).trans (mul_le_of_le_one_right (norm_nonneg _) norm_Ppi_le)


theorem Ppi_symm (g : S ρ) (ω : ℂ) : Ppi ρ ((thetaX ρ).symm (g, ω)) = (thetaX ρ).symm (Podd ρ g, ω) := by
  apply (thetaX ρ).injective
  rw [thetaX_Ppi]; simp

theorem q_odd {μ : ℤ} (h : ¬ Even μ) : ((1 - (-1 : ℂ) ^ μ) / 2) = 1 := by
  have : ((-1 : ℂ) ^ μ) = -1 := (Int.not_even_iff_odd.1 h).neg_one_zpow
  rw [this]; norm_num

theorem q_even {μ : ℤ} (h : Even μ) : ((1 - (-1 : ℂ) ^ μ) / 2) = 0 := by
  have : ((-1 : ℂ) ^ μ) = 1 := h.neg_one_zpow
  rw [this]; norm_num

/-- **`hXA` on the odd part**: `‖X̂(w) P (A f, 0)‖ ≤ XA ‖f‖` for every `f`, if `XA ≥ Af = 1/√(1 + wlow²) + e` (the odd harmonics outside the block) and the weighted
column sums of the block are at most `XA` (`hXA_of_cols` with `1 + e` replaced by the program's `Af`). -/
theorem hXA_odd {K : ℕ} (hK : 0 < K) {T : Finset Co} (hT : ∀ i ∈ T, OddCo i) (M : ℕ → Co → Co → ℂ) (w : ℂ) {e : ℝ} (he : 0 ≤ e)
    {ω : ℝ} (hω : ω ≠ 0) {wlow XA : ℝ} (hw : 0 < wlow) (hwω : wlow ≤ |ω|) (hAf : 1 / Real.sqrt (1 + wlow ^ 2) + e ≤ XA)
    (hin : ∀ p : Idx, some p ∈ T → ‖(1 + (e : ℂ) * (2 * p.1 + 1)) / ((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * (ω : ℂ))‖ *
      ∑ i ∈ T, ‖∑ k ∈ Finset.range K, (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval w * M k i (some p)‖ ≤ XA) (f : S ρ) :
    ‖XhP K T M w ((thetaX ρ).symm (Aop ρ 0 e (ω : ℂ) f, 0))‖ ≤ XA * ‖f‖ := by
  have hXA0 : 0 ≤ XA := le_trans (by positivity) hAf
  unfold XhP
  simp only [ContinuousLinearMap.comp_apply, Ppi_symm]
  have hre : (ω : ℂ).re ≠ 0 := by simpa using hω
  refine XhPoly_diag_le hK hT M w ((Podd ρ).comp (Aop ρ 0 e (ω : ℂ)))
    (fun p => ((1 + (e : ℂ) * (2 * p.1 + 1)) / ((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * (ω : ℂ))) * ((1 - (-1 : ℂ) ^ p.2) / 2))
    (fun f p => ?_) (fun p _ => ?_) (fun p hp => ?_) hXA0 f |>.trans_eq' ?_
  · rw [ContinuousLinearMap.comp_apply, coef_Podd]
    have := coef_Aop (ρ := ρ) 0 e (ω : ℂ) hre f p.1 p.2
    rw [this]; ring
  · rcases Int.even_or_odd p.2 with h | h
    · rw [q_even h]; simpa using hXA0
    · rw [q_odd (Int.not_even_iff_odd.2 h), mul_one]
      exact (norm_a_le_odd he hw hwω p.1 (Int.not_even_iff_odd.2 h)).trans hAf
  · have hodd : ¬ Even p.2 := hT _ hp
    rw [q_odd hodd, mul_one]; exact hin p hp
  · rfl


/-- **`hXAd` on the odd part**: `‖X̂(w) P (Ȧ f, 0)‖ ≤ XAd ‖f‖` for `XAd ≥ XA/|ω|` (`hXAd_of_cols` with the program's `Af`). -/
theorem hXAd_odd {K : ℕ} (hK : 0 < K) {T : Finset Co} (hT : ∀ i ∈ T, OddCo i) (M : ℕ → Co → Co → ℂ) (w : ℂ) {e : ℝ} (he : 0 ≤ e)
    {ω : ℝ} (hω : ω ≠ 0) {wlow XA XAd : ℝ} (hw : 0 < wlow) (hwω : wlow ≤ |ω|) (hAf : 1 / Real.sqrt (1 + wlow ^ 2) + e ≤ XA)
    (hXAd : XA / |ω| ≤ XAd)
    (hin : ∀ p : Idx, some p ∈ T → ‖(1 + (e : ℂ) * (2 * p.1 + 1)) / ((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * (ω : ℂ))‖ *
      ∑ i ∈ T, ‖∑ k ∈ Finset.range K, (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval w * M k i (some p)‖ ≤ XA) (f : S ρ) :
    ‖XhP K T M w ((thetaX ρ).symm (Ader ρ e (ω : ℂ) f, 0))‖ ≤ XAd * ‖f‖ := by
  have hXA0 : 0 ≤ XA := le_trans (by positivity) hAf
  have hre : (ω : ℂ).re ≠ 0 := by simpa using hω
  have hωp : 0 < |ω| := abs_pos.2 hω
  have hgg : ∀ p : Idx, ‖gg aA (ω : ℂ) p‖ ≤ 1 / |ω| := fun p => by
    rw [gg_apply aA aA_nonneg _ hre]
    simpa using norm_ggf_le aA aA_nonneg (ω : ℂ) hre p
  have hd : ∀ p : Idx, ‖(nuB e * rr aA (ω : ℂ)) p * (-(gg aA (ω : ℂ) p))‖ =
      ‖(1 + (e : ℂ) * (2 * p.1 + 1)) / ((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * (ω : ℂ))‖ * ‖gg aA (ω : ℂ) p‖ := fun p => by
    rw [norm_mul, norm_neg, mult_A e _ hre]
  unfold XhP
  simp only [ContinuousLinearMap.comp_apply, Ppi_symm]
  refine XhPoly_diag_le hK hT M w ((Podd ρ).comp (Ader ρ e (ω : ℂ)))
    (fun p => ((nuB e * rr aA (ω : ℂ)) p * (-(gg aA (ω : ℂ) p))) * ((1 - (-1 : ℂ) ^ p.2) / 2))
    (fun f p => ?_) (fun p _ => ?_) (fun p hp => ?_) ((div_nonneg hXA0 hωp.le).trans hXAd) f
  · rw [ContinuousLinearMap.comp_apply, coef_Podd]
    unfold Ader
    rw [coef_diagA]
    simp only [BoundedContinuousFunction.coe_mul, BoundedContinuousFunction.coe_neg, Pi.mul_apply, Pi.neg_apply]
    ring
  · rcases Int.even_or_odd p.2 with h | h
    · rw [q_even h]; simpa using (div_nonneg hXA0 hωp.le).trans hXAd
    · rw [q_odd (Int.not_even_iff_odd.2 h), mul_one, hd p]
      calc _ ≤ (1 / Real.sqrt (1 + wlow ^ 2) + e) * (1 / |ω|) :=
            mul_le_mul (norm_a_le_odd he hw hwω p.1 (Int.not_even_iff_odd.2 h)) (hgg p) (norm_nonneg _) (by positivity)
        _ ≤ XA * (1 / |ω|) := mul_le_mul_of_nonneg_right hAf (by positivity)
        _ = XA / |ω| := by ring
        _ ≤ XAd := hXAd
  · have hodd : ¬ Even p.2 := hT _ hp
    rw [q_odd hodd, mul_one, hd p]
    calc _ ≤ ‖(1 + (e : ℂ) * (2 * p.1 + 1)) / ((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * (ω : ℂ))‖ * (1 / |ω|) *
          ∑ i ∈ T, ‖∑ k ∈ Finset.range K, (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval w * M k i (some p)‖ :=
          mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left (hgg p) (norm_nonneg _)) (Finset.sum_nonneg fun _ _ => norm_nonneg _)
      _ = (‖(1 + (e : ℂ) * (2 * p.1 + 1)) / ((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * (ω : ℂ))‖ *
          ∑ i ∈ T, ‖∑ k ∈ Finset.range K, (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval w * M k i (some p)‖) / |ω| := by ring
      _ ≤ XA / |ω| := div_le_div_of_nonneg_right (hin p hp) hωp.le
      _ ≤ XAd := hXAd

end Podd

end DSS.NKHypParity
