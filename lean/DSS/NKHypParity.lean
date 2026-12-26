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

open Metric Set DSS.NKWideBound DSS.NKBindBox DSS.NKWideContr DSS.NKColumnProg DSS.NKContrNumbers DSS.NKBindForm DSS.NKWideOm DSS.NKLipT DSS.NKComplexCol DSS.NKCenterData DSS.NKConcrete DSS.NKColumnBound DSS.NKBoxLocal DSS.NKBoxCover DSS.NKCenters DSS.NKCheb DSS.NKReal DSS.NKBoxArith DSS.NKBindCol DSS.NKBindNums DSS.NKAlgebra DSS.NKWide DSS.NKWideColumn DSS.NKWideTau DSS.NKWideB DSS.NKWideDelta DSS.NKComplexE DSS.NKFieldWF DSS.NKBindNorm DSS.NKHypGrow DSS.NKCert DSS.NKBox DSS.NKNumbers DSS.NKCertificate DSS.NKFinalReal DSS.NKFinalSmooth DSS.NKBindOne DSS.NKNodes DSS.NKWideTau5 DSS.NKBindContr DSS.NKBindRes Filter Topology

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

section Copies

-- BEGIN GENERATED (review/make_nkhypparity.py)

/-- **The field at each real `e` of the box, from the numbers at the nodes** (the common part of `hflds`, `hfldsW`, `hF`): at every `e = c + h x` there
are `E₀` (with `FieldContrE`, constant the row's `q ≤ qq`) and `ω` real with `ω ≠ 0`, and the fields at `E₀` have, in both weights, norms
at most `grow`'s output of the node whose cell holds `e` (`FldCover`). -/
theorem cell_keyP (n : BoxNumbers) (hn : n.CheckP ρ) (hr0 : 0 ≤ (n.r : ℝ)) (cx : ℕ → EOdd ρ) (nd : ℕ → NodeD)
    (homegas : ∀ k < n.om.length, omegaR (cx k) = ((n.om.getD k 0 : ℚ) : ℂ))
    (hynorm : ∀ k < n.K, ‖yR (cx k)‖ ≤ (n.yk.getD k 0 : ℚ)) (hwnorm : ∀ k < n.K, ‖omegaR (cx k)‖ ≤ (n.wk.getD k 0 : ℚ))
    (hy : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.yk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) + n.R' ≤ n.y1.getD i 0)
    (hw : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.wk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) + n.R' ≤ n.w1.getD i 0)
    (ykx : ℕ → ℝ) (hykx : ∀ k < n.K, Bd (uW (ρ * n.fld.x') 0) (ykx k) (yR (cx k)))
    (hy1x : ∀ i < n.N, ∑ k ∈ Finset.range n.K, ykx k * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) ≤ (nd i).y1x)
    (hok : ∀ i < n.N, NodeOK n cx (nd i) i) (hqn : ∀ i < n.N, NodeQ n i) :
    ∀ x : ℝ, |x| ≤ 1 → ∃ (E₀ : S ρ) (ε : ℝ) (q : NNReal) (ω : ℝ) (n₁ nₓ : GN),
      FieldContrE (Icc (n.a : ℝ) n.b) (n.c + n.h * x) (thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)) E₀ ε q ∧
      (q : ℝ) ≤ n.qq ∧ ω ≠ 0 ∧
      thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ) = ((thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).1, (ω : ℂ)) ∧
      FieldNorms ρ 0 ((n.c + n.h * x : ℝ) : ℂ) (e1 (n.c + n.h * x) : ℂ) (ω : ℂ) (thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).1 E₀ n₁ ∧
      FieldNorms (ρ * n.fld.x') 0 ((n.c + n.h * x : ℝ) : ℂ) (e1 (n.c + n.h * x) : ℂ) (ω : ℂ) (thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).1 E₀ nₓ ∧
      FldCover n n₁ nₓ ∧ ∃ (i : ℕ) (E : S ρ) (ω₀ : ℝ), CellBall n cx (n.c + n.h * x) i E E₀ ω₀ := by
  have hab' : (n.a : ℝ) < n.b := by exact_mod_cast hn.hab
  have hρn : (n.rho : ℝ) = ρ := hn.hρ
  have hρ : 0 < ρ := Fact.out
  have hx' : (1 : ℝ) < n.fld.x' := by exact_mod_cast hn.hx'
  have hη : (0 : ℝ) < n.eta := by exact_mod_cast hn.hη
  have hmemx : ∀ x : ℝ, |x| ≤ 1 → n.c + n.h * x ∈ Icc (n.a : ℝ) n.b := fun x hx => by
    have := abs_le.1 hx
    unfold BoxNumbers.c BoxNumbers.h
    constructor <;> nlinarith [this.1, this.2]
  have hsx : ∀ x : ℝ, sOf (n.a : ℝ) n.b (n.c + n.h * x) = x := fun x => sOf_node hab' x
  have hRR : (0 : ℝ) < n.R' := lt_of_le_of_lt hr0 (by exact_mod_cast hn.hRR)
  intro x hx
  have he := hmemx x hx
  obtain ⟨i, hi, hlt⟩ := cover_lt hn.hN2 (fun j hj => rnode_strictAnti hn.hN2 hn.hN1000 hj) hη hx
  have hh : 0 < ((n.b : ℝ) - n.a) / 2 := by linarith
  have hgap := gapAt_pos hn.hN2 (fun j hj => rnode_strictAnti hn.hN2 hn.hN1000 hj) hi
  have hekmem : ekB n i ∈ Icc (n.a : ℝ) n.b := by
    have h1 := abs_le.1 (abs_rnode_le n.N i)
    unfold ekB
    constructor <;> nlinarith [h1.1, h1.2]
  have hsk : sOf (n.a : ℝ) n.b (ekB n i) = rnode n.N i := sOf_node hab' _
  have hlt' : |sOf (n.a : ℝ) n.b (n.c + n.h * x) - sOf (n.a : ℝ) n.b (ekB n i)| ≤ gapAt n.N (rnode n.N) i * (1 + n.eta) := by
    rw [hsx x, hsk]; exact hlt.le
  have hdiff : (n.c + n.h * x) - ekB n i = ((n.b : ℝ) - n.a) / 2 * (x - rnode n.N i) := by
    unfold ekB BoxNumbers.c BoxNumbers.h; ring
  have hde : |(n.c + n.h * x) - ekB n i| ≤ deB n i := by
    rw [hdiff, abs_mul, abs_of_pos hh]
    exact mul_le_mul_of_nonneg_left hlt.le hh.le
  have hde' : |(n.c + n.h * x) - ekB n i| < deB n i := by
    rw [hdiff, abs_mul, abs_of_pos hh]
    exact mul_lt_mul_of_pos_left hlt hh
  have hde0 : 0 ≤ deB n i := by
    unfold deB; exact mul_nonneg hh.le (mul_nonneg hgap.le (by linarith))
  have hok' := hok i hi
  dsimp only [NodeOK] at hok'
  obtain ⟨E, ω₀, hω₀, hθ, hfix, hn1, hnx, hdE, hdEx, hWb, hZb, hPb, hEb, hres, hd1, hstep, hdx, hstepx, hcov⟩ := hok'
  have har := hn.hrows i hi
  dsimp only [NodeArith] at har
  have hωsum : ω₀ = ∑ k ∈ Finset.range n.K, ((Polynomial.Chebyshev.T ℝ (k : ℤ)).eval (rnode n.N i)) * (n.om.getD k 0 : ℚ) := by
    have h1 := omegaR_chebPoly (ρ := ρ) n.K cx n.a n.b (ekB n i)
    rw [hsk, omegaR_apply, hθ] at h1
    have h2 : ((∑ k ∈ Finset.range n.K, ((Polynomial.Chebyshev.T ℝ (k : ℤ)).eval (rnode n.N i)) * (n.om.getD k 0 : ℚ) : ℝ) : ℂ) =
        ∑ k ∈ Finset.range n.K, ((Polynomial.Chebyshev.T ℝ (k : ℤ)).eval (rnode n.N i) : ℝ) • omegaR (cx k) := by
      push_cast
      refine Finset.sum_congr rfl fun k hk => ?_
      rw [← Complex.coe_smul, homegas k (by rw [hn.hlen]; exact Finset.mem_range.1 hk)]
      simp
    exact_mod_cast h1.trans h2.symm
  obtain ⟨hω0', hs1, hw1, hK, hε, hq0, hq1, hK0, hW0, hZ0, hP0, hE0, hρε, hqb, hbk0, hbk1, hbk⟩ := har
  rw [← hωsum] at hw1
  obtain ⟨ω, hωc⟩ := center_omega_real n.om cx homegas n.a n.b (n.c + n.h * x)
  rw [hn.hlen] at hωc
  have hωfloor := floor_le n.om cx homegas hab' he
  rw [hn.hlen, omegaR_apply, hωc] at hωfloor
  have hfl : (0 : ℝ) < ((floor n.om : ℚ) : ℝ) := by
    have : (1 : ℝ) ≤ ((floor n.om : ℚ) : ℝ) := by exact_mod_cast hn.hfloor
    linarith
  have hωne : ω ≠ 0 := by
    intro h0
    simp only [Complex.ofReal_re, h0, abs_zero] at hωfloor
    linarith
  have hyb : ∀ (r' σ : ℝ), 0 < r' → ∀ (yw : ℕ → ℝ), (∀ k < n.K, Bd (uW r' σ) (yw k) (yR (cx k))) →
      Bd (uW r' σ) (∑ k ∈ Finset.range n.K, yw k * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))))
        ((thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).1 -
          (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).1) := fun r' σ hr' yw hc =>
    center_move_Y hr' hab' he hekmem cx hc hlt'
  have hy1' : ‖(thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).1 -
      (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).1‖ + n.R' ≤ (n.y1.getD i 0 : ℚ) := by
    have := (bd_iff_norm.1 (hyb ρ 0 hρ (fun k => (n.yk.getD k 0 : ℚ)) (fun k hk => bd_iff_norm.2 (hynorm k hk))))
    linarith [hy i hi]
  have hy1x' := (hyb (ρ * n.fld.x') 0 (by nlinarith) ykx hykx).mono_C (hy1x i hi)
  have hw1' : ‖(thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).2 -
      (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).2‖ + n.R' ≤ (n.w1.getD i 0 : ℚ) := by
    have := center_move_ω hab' he hekmem (K := n.K) cx hlt'
    have h2 : ‖(thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).2 -
        (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).2‖ ≤ ∑ k ∈ Finset.range n.K, (n.wk.getD k 0 : ℝ) *
          min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) :=
      this.trans (Finset.sum_le_sum fun k hk =>
        mul_le_mul_of_nonneg_right (hwnorm k (Finset.mem_range.1 hk)) (le_min (by norm_num) (by positivity)))
    linarith [hw i hi]
  have hy1b : ‖(thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).1 -
      (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).1‖ ≤ (n.y1.getD i 0 : ℚ) := by linarith
  have hw1b : ‖(thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).2 -
      (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).2‖ ≤ (n.w1.getD i 0 : ℚ) := by linarith
  have hw1nn : (0 : ℝ) ≤ (n.w1.getD i 0 : ℚ) := (norm_nonneg _).trans hw1b
  have hωpos : 0 < |ω₀| := abs_pos.2 hω₀
  have hs0 : (0 : ℝ) ≤ (n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s := by
    by_contra hneg
    push Not at hneg
    exact absurd (mul_neg_of_neg_of_pos hneg hωpos) (not_lt.2 (hw1nn.trans hw1))
  have hbkl : ekB n i + deB n i < 1 := lt_of_le_of_lt hbk (by exact_mod_cast hbk1)
  have hnode := nodeBd_of_numbers (P := Icc (n.a : ℝ) n.b) (x₀ := chebPoly n.K cx n.a n.b) (le_trans (by exact_mod_cast hn.ha) hekmem.1) hde0
    hbkl hω₀ hθ hn1 hfix hs0 hs1 hw1 hdE (n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩) hWb hZb hPb hEb hres
  have hfx := nodeBd_fixed (P := Icc (n.a : ℝ) n.b) (x₀ := chebPoly n.K cx n.a n.b) hρn.symm hω₀ hθ hs1 hw1 hK hε hq0 hq1 hK0 hW0 hZ0 hP0 hE0 hρε hqb
    hbk0 hbk1 hbk (fun e' he' => le_trans (by exact_mod_cast hn.ha) he'.1) hnode
  have hq0' : (0 : ℝ) ≤ (n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).q := by exact_mod_cast hq0
  have hq1' : ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).q : ℝ) < 1 := by exact_mod_cast hq1
  have hε' : (0 : ℝ) < (n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).eps1 := by exact_mod_cast hε
  have hsub : Icc (n.a : ℝ) n.b ⊆ Ico 0 1 := fun e' he' =>
    ⟨le_trans (by exact_mod_cast hn.ha) he'.1, lt_of_le_of_lt he'.2 (by exact_mod_cast hn.hb)⟩
  have hFc := fieldContrE_node (P := Icc (n.a : ℝ) n.b) hsub (ek := ekB n i) (de := deB n i) (y1 := (n.y1.getD i 0 : ℚ))
    (w1 := (n.w1.getD i 0 : ℚ)) (R' := n.R') (q := ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).q : ℝ))
    (ε₁ := ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).eps1 : ℝ)) (Yk := (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).1)
    (ωk := (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).2) (E₁ := E) hq0' hq1' hε'
    (fun e' he' hd y hy1 hy2 E₂ hE₂ E₃ hE₃ => by
      obtain ⟨-, hL, -⟩ := hfx e' he' hd y hy1 hy2
      have := hL.dist_le_mul E₂ hE₂ E₃ hE₃
      rw [Real.coe_toNNReal _ hq0', dist_eq_norm, dist_eq_norm] at this
      exact this)
    (fun e' he' hd y hy1 hy2 => hnode.2 e' he' hd y hy1 hy2) he hde' (Y := (thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).1)
    (ω := (ω : ℂ)) hy1' (by rw [← hωc]; exact hw1') hRR (by simpa using hωne)
  obtain ⟨E₀, ε, hE₀B, hF⟩ := hFc
  have hF' : FieldContrE (Icc (n.a : ℝ) n.b) (n.c + n.h * x) (thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)) E₀ ε
      ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).q : ℝ).toNNReal := by
    have hθe : thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ) =
        ((thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).1, (ω : ℂ)) := Prod.ext rfl hωc
    rw [hθe]; exact hF
  have hfixE : E₀ = Phi ρ (n.c + n.h * x) (thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).2
      (thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).1 E₀ := hF'.toFieldContr.fix
  have hFN := cell_norms (P := Icc (n.a : ℝ) n.b) (x₀ := chebPoly n.K cx n.a n.b) (ek := ekB n i) (de := deB n i)
    (r := n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩) hρn.symm hx' hω₀ hθ (le_trans (by exact_mod_cast hn.ha) hekmem.1) hde0 hs0 hs1 hw1 hK hε hq0 hq1 hK0
    hW0 hZ0 hP0 hE0 hρε hqb hbk0 hbk1 hbk (fun e' he' => le_trans (by exact_mod_cast hn.ha) he'.1) hn1 hnx hfix hdE hdEx hWb hZb hPb hEb hres
    hd1 hstep hdx hstepx he hde hy1b hy1x' hw1b hfixE
  obtain ⟨F1, F2⟩ := hFN
  rw [hωc] at F1 F2
  have hqi : (((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).q : ℝ).toNNReal : ℝ) ≤ n.qq := by
    rw [Real.coe_toNNReal _ hq0']; exact hqn i hi
  have hcb : CellBall n cx (n.c + n.h * x) i E E₀ ω₀ := by
    obtain ⟨hmap, hlip, -⟩ := hfx (n.c + n.h * x) he hde ((thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).1,
      (thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).2) hy1b hw1b
    have hq1n : ((((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).q : ℝ).toNNReal : NNReal) : ℝ) < 1 := by
      rw [Real.coe_toNNReal _ hq0']; exact hq1'
    exact ⟨hi, he, hlt', hde, hθ, hω₀, hfix, hs0, hs1, hw1, hw1b, hmap, hlip, hq1n, hE₀B, hfixE⟩
  exact ⟨E₀, ε, _, ω, _, _, hF', hqi, hωne, Prod.ext rfl hωc, F1, F2, hcov, i, E, ω₀, hcb⟩

/-- **`hflds` and `hfldsW` of `box_certificate` from the numbers at the nodes** (`cell_keyP`, then `tauFields_of_norms`). What stays beyond `NodeOK`:
`hEball` (the real field lies in the ball of the ellipse, from `grow` on the ellipse: item 4) and the arithmetic `qB < 1`. -/
theorem flds_of_nodesP (n : BoxNumbers) (hn : n.CheckP ρ) (hr0 : 0 ≤ (n.r : ℝ)) (cx : ℕ → EOdd ρ) (E₁ : S ρ) (nd : ℕ → NodeD)
    (homegas : ∀ k < n.om.length, omegaR (cx k) = ((n.om.getD k 0 : ℚ) : ℂ))
    (hynorm : ∀ k < n.K, ‖yR (cx k)‖ ≤ (n.yk.getD k 0 : ℚ)) (hwnorm : ∀ k < n.K, ‖omegaR (cx k)‖ ≤ (n.wk.getD k 0 : ℚ))
    (hy : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.yk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) + n.R' ≤ n.y1.getD i 0)
    (hw : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.wk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) + n.R' ≤ n.w1.getD i 0)
    (ykx : ℕ → ℝ) (hykx : ∀ k < n.K, Bd (uW (ρ * n.fld.x') 0) (ykx k) (yR (cx k)))
    (hy1x : ∀ i < n.N, ∑ k ∈ Finset.range n.K, ykx k * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) ≤ (nd i).y1x)
    (hok : ∀ i < n.N, NodeOK n cx (nd i) i) (hqn : ∀ i < n.N, NodeQ n i)
    (hEball : ∀ e ∈ Icc (n.a : ℝ) n.b, ∀ E₀ : S ρ, E₀ = Phi ρ e (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).2
      (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).1 E₀ → E₀ ∈ closedBall E₁ (n.eps1 : ℝ))
    (hq : qB n.fld.Wn n.fld.z1 n.fld.r1 < 1) (hqx : qB n.fld.Wx n.fld.z1x n.fld.r1x < 1) :
    (∀ x : ℝ, |x| ≤ 1 → (0 ≤ n.c + n.h * x ∧ n.c + n.h * x < 1) ∧
      TauFields (Icc (n.a : ℝ) n.b) (chebPoly n.K cx n.a n.b) (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b) E₁ n.eps1
        (n.c + n.h * x) n.fld.x' n.fld.Px n.fld.Ex n.fld.nY n.fld.nZ n.fld.nE n.fld.cn n.fld.Wn n.fld.Gn n.fld.y1 n.fld.z1 n.fld.r1
        n.fld.cx n.fld.Wx n.fld.Gx n.fld.y1x n.fld.z1x n.fld.r1x) ∧
    (∀ x : ℝ, |x| ≤ 1 → (0 ≤ n.c + n.h * x ∧ n.c + n.h * x < 1) ∧
      TauFieldsW (Icc (n.a : ℝ) n.b) (chebPoly n.K cx n.a n.b) (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b) E₁ n.eps1
        (n.c + n.h * x) n.fld.x' n.fld.Px n.fld.Ex n.fld.nY n.fld.nE n.fld.cn n.fld.Wn n.fld.Gn n.fld.y1 n.fld.z1 n.fld.r1
        n.fld.cx n.fld.Wx n.fld.Gx n.fld.y1x n.fld.z1x n.fld.r1x n.fld.Zn n.fld.Zx) := by
  have hab' : (n.a : ℝ) < n.b := by exact_mod_cast hn.hab
  have key := cell_keyP n hn hr0 cx nd homegas hynorm hwnorm hy hw ykx hykx hy1x hok hqn
  have hmemx : ∀ x : ℝ, |x| ≤ 1 → n.c + n.h * x ∈ Icc (n.a : ℝ) n.b := fun x hx => by
    have := abs_le.1 hx
    unfold BoxNumbers.c BoxNumbers.h
    constructor <;> nlinarith [this.1, this.2]
  have hrange : ∀ x : ℝ, |x| ≤ 1 → 0 ≤ n.c + n.h * x ∧ n.c + n.h * x < 1 := fun x hx =>
    ⟨le_trans (by exact_mod_cast hn.ha) (hmemx x hx).1, lt_of_le_of_lt (hmemx x hx).2 (by exact_mod_cast hn.hb)⟩
  have hx₀ : ∀ x : ℝ, ∀ (ω : ℝ), thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ) =
      ((thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).1, (ω : ℂ)) →
      chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b ((n.c + n.h * x : ℝ) : ℂ) =
        ((thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).1, (ω : ℂ)) := fun x ω hθ => by
    rw [chebPolyC_real]; exact hθ
  constructor
  · intro x hx
    obtain ⟨E₀, ε, q, ω, n₁, nₓ, hF, -, hω, hθ, h1, hx1, hcov, -⟩ := key x hx
    refine ⟨hrange x hx, tauFields_of_norms hF hω hθ (hx₀ x ω hθ) (hEball _ (hmemx x hx) E₀ hF.toFieldContr.fix) h1 hx1 hcov.Px hcov.Ex
      hcov.nY hcov.nZ hcov.nE hcov.cn hcov.Wn hcov.Gn hcov.y1 hcov.z1 hcov.r1 hcov.cx hcov.Wx hcov.Gx hcov.y1x hcov.z1x hcov.r1x hq hqx⟩
  · intro x hx
    obtain ⟨E₀, ε, q, ω, n₁, nₓ, hF, -, hω, hθ, h1, hx1, hcov, -⟩ := key x hx
    refine ⟨hrange x hx, tauFieldsW_of_norms hF hω hθ (hx₀ x ω hθ) (hEball _ (hmemx x hx) E₀ hF.toFieldContr.fix) h1 hx1 hcov.Px hcov.Ex
      hcov.nY hcov.nE hcov.cn hcov.Wn hcov.Gn hcov.y1 hcov.z1 hcov.r1 hcov.cx hcov.Wx hcov.Gx hcov.y1x hcov.z1x hcov.r1x hcov.Zn hcov.Zx hq hqx⟩

/-- **`hF` of `box_certificate` (the far columns) from the numbers at the nodes**. -/
theorem hF_of_nodesP (n : BoxNumbers) (hn : n.CheckP ρ) (hr0 : 0 ≤ (n.r : ℝ)) (cx : ℕ → EOdd ρ) (nd : ℕ → NodeD)
    (homegas : ∀ k < n.om.length, omegaR (cx k) = ((n.om.getD k 0 : ℚ) : ℂ))
    (hynorm : ∀ k < n.K, ‖yR (cx k)‖ ≤ (n.yk.getD k 0 : ℚ)) (hwnorm : ∀ k < n.K, ‖omegaR (cx k)‖ ≤ (n.wk.getD k 0 : ℚ))
    (hy : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.yk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) + n.R' ≤ n.y1.getD i 0)
    (hw : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.wk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) + n.R' ≤ n.w1.getD i 0)
    (ykx : ℕ → ℝ) (hykx : ∀ k < n.K, Bd (uW (ρ * n.fld.x') 0) (ykx k) (yR (cx k)))
    (hy1x : ∀ i < n.N, ∑ k ∈ Finset.range n.K, ykx k * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) ≤ (nd i).y1x)
    (hok : ∀ i < n.N, NodeOK n cx (nd i) i) (hqn : ∀ i < n.N, NodeQ n i) :
    ∀ e ∈ Icc (n.a : ℝ) n.b, ∃ (E₀ : S ρ) (ε : ℝ) (q : NNReal) (ω : ℝ), ω ≠ 0 ∧
      (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).2 = (ω : ℂ) ∧
      FieldContrE (Icc (n.a : ℝ) n.b) e (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)) E₀ ε q ∧ (q : ℝ) ≤ n.qq ∧ ‖cOf ρ E₀‖ ≤ n.fld.cn ∧
      ‖Wof ρ (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).1 E₀‖ ≤ n.fld.Wn ∧
      ‖Gof ρ (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).2 (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).1 E₀‖ ≤ n.fld.Gn ∧
      ‖(1 + (e1 e : ℂ) • (uEl ρ * E₀)) * (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).1‖ ≤ n.fld.y1 ∧
      ‖(1 + (e1 e : ℂ) • (uEl ρ * E₀)) * ((e : ℂ) • (uEl ρ * Zof ρ (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).2
        (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).1 E₀))‖ ≤ n.fld.z1 := by
  have hab' : (n.a : ℝ) < n.b := by exact_mod_cast hn.hab
  have key := cell_keyP n hn hr0 cx nd homegas hynorm hwnorm hy hw ykx hykx hy1x hok hqn
  intro e he
  have hxs : |sOf (n.a : ℝ) n.b e| ≤ 1 := abs_sOf_le hab' he
  have hce : n.c + n.h * sOf (n.a : ℝ) n.b e = e := DSS.NKBindContr.e_of_s hab' e
  obtain ⟨E₀, ε, q, ω, n₁, nₓ, hF, hqq, hω, hθ, h1, hx1, hcov, -⟩ := key _ hxs
  rw [hce] at hF hθ h1
  refine ⟨E₀, ε, q, ω, hω, by rw [hθ], hF, hqq, ?_, ?_, ?_, ?_, ?_⟩
  · exact (bd_iff_norm.1 h1.hc).trans hcov.cn
  · exact (bd_iff_norm.1 h1.hW).trans hcov.Wn
  · have := bd_iff_norm.1 h1.hG; rw [hθ] at this ⊢; exact this.trans hcov.Gn
  · exact (bd_iff_norm.1 h1.hY1).trans hcov.y1
  · have := bd_iff_norm.1 h1.hZ1; rw [hθ] at this ⊢; exact this.trans hcov.z1

/-- **`hXAcol` of `box_certificate` from the numbers at the nodes** (nk_box.py:97): at each node `i` the weighted column sums
`|a_p(e_i, ω_i)| · Σ_i |Σ_k T_k(x_i) M_k(i, p)| ≤ xa0 i` (a value at one point), and
`xa0 k + (Σ nX) k de + (Σ nX_k min(2, k² gap)) · Af ≤ XA`, `k = 1/(1−s)`, `Af = 1/√(1+ω_low²) + e_f`. -/
theorem hXAcol_of_nodesP (n : BoxNumbers) (hn : n.CheckP ρ) (cx : ℕ → EOdd ρ) (Mat : ℕ → Co → Co → ℂ)
    (homegas : ∀ k < n.om.length, omegaR (cx k) = ((n.om.getD k 0 : ℚ) : ℂ)) (hwnorm : ∀ k < n.K, ‖omegaR (cx k)‖ ≤ (n.wk.getD k 0 : ℚ))
    (hw : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.wk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) ≤ n.w1.getD i 0)
    (hnM : ∀ k < n.K', ∀ c ∈ blockCo n.J n.M, ∑ i ∈ blockCo n.J n.M, ‖Mat k i c‖ ≤ (n.nX.getD k 0 : ℚ))
    (xa0 : ℕ → Idx → ℝ) (XAf : Idx → ℝ)
    (hnode : ∀ i < n.N, ∀ ω₀ : ℝ, (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).2 = (ω₀ : ℂ) →
      ∀ p : Idx, some p ∈ blockCo n.J n.M →
        ‖(1 + ((ekB n i : ℝ) : ℂ) * (2 * p.1 + 1)) / ((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * (ω₀ : ℂ))‖ *
          ∑ i' ∈ blockCo n.J n.M, ‖∑ k ∈ Finset.range n.K', (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval ((rnode n.N i : ℝ) : ℂ) * Mat k i' (some p)‖ ≤ xa0 i p)
    (hnum : ∀ i < n.N, ∀ p : Idx, some p ∈ blockCo n.J n.M → xa0 i p * (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) +
      (∑ k ∈ Finset.range n.K', (n.nX.getD k 0 : ℝ)) * (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) * deB n i +
      (∑ k ∈ Finset.range n.K', (n.nX.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta)))) *
        (1 / Real.sqrt (1 + (n.fld.wlow : ℝ) ^ 2) + n.ef) ≤ XAf p) :
    ∀ x : ℝ, |x| ≤ 1 → ∀ (Y : S ρ) (ω : ℝ), thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ) = (Y, (ω : ℂ)) →
      ∀ p : Idx, some p ∈ blockCo n.J n.M →
        ‖(1 + ((n.c + n.h * x : ℝ) : ℂ) * (2 * p.1 + 1)) / ((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * (ω : ℂ))‖ *
          ∑ i ∈ blockCo n.J n.M, ‖∑ k ∈ Finset.range n.K', (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval (x : ℂ) * Mat k i (some p)‖ ≤ XAf p := by
  have hab' : (n.a : ℝ) < n.b := by exact_mod_cast hn.hab
  have hη : (0 : ℝ) < n.eta := by exact_mod_cast hn.hη
  intro x hx Y ω hθ p hp
  have he : n.c + n.h * x ∈ Icc (n.a : ℝ) n.b := by
    have := abs_le.1 hx
    unfold BoxNumbers.c BoxNumbers.h
    constructor <;> nlinarith [this.1, this.2]
  obtain ⟨i, hi, hlt⟩ := cover_lt hn.hN2 (fun j hj => rnode_strictAnti hn.hN2 hn.hN1000 hj) hη hx
  have hh : 0 < ((n.b : ℝ) - n.a) / 2 := by linarith
  have hgap := gapAt_pos hn.hN2 (fun j hj => rnode_strictAnti hn.hN2 hn.hN1000 hj) hi
  have hgn : 0 ≤ gapAt n.N (rnode n.N) i * (1 + n.eta) := mul_nonneg hgap.le (by linarith)
  have hmin : ∀ k : ℕ, 0 ≤ min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) := fun k =>
    le_min (by norm_num) (mul_nonneg (by positivity) hgn)
  have hekmem : ekB n i ∈ Icc (n.a : ℝ) n.b := by
    have h1 := abs_le.1 (abs_rnode_le n.N i)
    unfold ekB
    constructor <;> nlinarith [h1.1, h1.2]
  have hsk : sOf (n.a : ℝ) n.b (ekB n i) = rnode n.N i := sOf_node hab' _
  have hsx : sOf (n.a : ℝ) n.b (n.c + n.h * x) = x := sOf_node hab' x
  have hlt' : |sOf (n.a : ℝ) n.b (n.c + n.h * x) - sOf (n.a : ℝ) n.b (ekB n i)| ≤ gapAt n.N (rnode n.N) i * (1 + n.eta) := by
    rw [hsx, hsk]; exact hlt.le
  have hdiff : (n.c + n.h * x) - ekB n i = ((n.b : ℝ) - n.a) / 2 * (x - rnode n.N i) := by
    unfold ekB BoxNumbers.c BoxNumbers.h; ring
  have hde : |(n.c + n.h * x) - ekB n i| ≤ deB n i := by
    rw [hdiff, abs_mul, abs_of_pos hh]
    exact mul_le_mul_of_nonneg_left hlt.le hh.le
  have har := hn.hrows i hi
  dsimp only [NodeArith] at har
  obtain ⟨hω0', hs1, hw1, -⟩ := har
  set Ω₀ : ℝ := ∑ k ∈ Finset.range n.K, ((Polynomial.Chebyshev.T ℝ (k : ℤ)).eval (rnode n.N i)) * (n.om.getD k 0 : ℚ) with hΩ₀
  have hθk : (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).2 = (Ω₀ : ℂ) := by
    rw [← omegaR_apply, omegaR_chebPoly, hsk, hΩ₀]
    push_cast
    refine Finset.sum_congr rfl fun k hk => ?_
    rw [← Complex.coe_smul, homegas k (by rw [hn.hlen]; exact Finset.mem_range.1 hk)]
    simp
  have hmv := center_move_ω hab' he hekmem (K := n.K) cx hlt'
  rw [hθ, hθk] at hmv
  have hmv2 : ‖(ω : ℂ) - (Ω₀ : ℂ)‖ ≤ (n.w1.getD i 0 : ℚ) := by
    refine hmv.trans ((Finset.sum_le_sum fun k hk => ?_).trans (hw i hi))
    exact mul_le_mul_of_nonneg_right (hwnorm k (Finset.mem_range.1 hk)) (hmin k)
  have hωabs : |ω - Ω₀| ≤ (n.w1.getD i 0 : ℚ) := by
    have := hmv2; rw [← Complex.ofReal_sub, Complex.norm_real, Real.norm_eq_abs] at this; exact this
  have hΩne : Ω₀ ≠ 0 := hω0'
  have hs0 : (0 : ℝ) ≤ (n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s := by
    by_contra hneg
    push Not at hneg
    exact absurd (mul_neg_of_neg_of_pos hneg (abs_pos.2 hΩne)) (not_lt.2 ((abs_nonneg _).trans (hωabs.trans hw1)))
  have hωs : |ω - Ω₀| ≤ (n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s * |Ω₀| := hωabs.trans hw1
  have hwlow : (n.fld.wlow : ℝ) ≤ |ω| := by
    have h1 := floor_le n.om cx homegas hab' he
    rw [hn.hlen, omegaR_apply, hθ] at h1
    simp only [Complex.ofReal_re] at h1
    exact (by exact_mod_cast hn.hwlow : (n.fld.wlow : ℝ) ≤ (floor n.om : ℝ)).trans h1
  have hw0 : (0 : ℝ) < n.fld.wlow := by exact_mod_cast hn.hwlow0
  have he0 : 0 ≤ n.c + n.h * x := le_trans (by exact_mod_cast hn.ha) he.1
  have hefb : n.c + n.h * x ≤ n.ef := he.2.trans (by exact_mod_cast hn.hef)
  have hblk : ∀ k < n.K', ∑ i' ∈ blockCo n.J n.M, ‖Mat k i' (some p)‖ ≤ (n.nX.getD k 0 : ℚ) := fun k hk => hnM k hk (some p) hp
  have hnX0 : ∀ k < n.K', (0 : ℝ) ≤ (n.nX.getD k 0 : ℚ) := fun k hk =>
    (Finset.sum_nonneg fun _ _ => norm_nonneg _).trans (hblk k hk)
  have hr1 : |rnode n.N i| ≤ 1 := abs_rnode_le n.N i
  have hCx := colsum_move (blockCo n.J n.M) n.K' (fun k i' => Mat k i' (some p)) (fun k => (n.nX.getD k 0 : ℚ)) hblk hx hr1
  set gcell : ℝ := ∑ k ∈ Finset.range n.K', (n.nX.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) with hgcell
  have hgx : ∑ k ∈ Finset.range n.K', (n.nX.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * |x - rnode n.N i|) ≤ gcell := by
    refine Finset.sum_le_sum fun k hk => mul_le_mul_of_nonneg_left (min_le_min_left _ ?_) (hnX0 k (Finset.mem_range.1 hk))
    exact mul_le_mul_of_nonneg_left (by simpa [hsx, hsk] using hlt'.trans (le_refl _)) (by positivity)
  have hgcell0 : 0 ≤ gcell := Finset.sum_nonneg fun k hk => mul_nonneg (hnX0 k (Finset.mem_range.1 hk)) (hmin k)
  have hT1 : ∀ k : ℕ, ‖(Polynomial.Chebyshev.T ℂ (k : ℤ)).eval ((rnode n.N i : ℝ) : ℂ)‖ ≤ 1 := fun k => by
    rw [T_eval_ofReal, Complex.norm_real, Real.norm_eq_abs]; exact Polynomial.Chebyshev.abs_eval_T_real_le_one _ hr1
  have hC0n : ∑ i' ∈ blockCo n.J n.M, ‖∑ k ∈ Finset.range n.K', (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval ((rnode n.N i : ℝ) : ℂ) * Mat k i' (some p)‖ ≤
      ∑ k ∈ Finset.range n.K', (n.nX.getD k 0 : ℝ) := by
    calc _ ≤ ∑ i' ∈ blockCo n.J n.M, ∑ k ∈ Finset.range n.K', ‖Mat k i' (some p)‖ := by
          refine Finset.sum_le_sum fun i' _ => (norm_sum_le _ _).trans (Finset.sum_le_sum fun k _ => ?_)
          rw [norm_mul]; exact mul_le_of_le_one_left (norm_nonneg _) (hT1 k)
      _ = ∑ k ∈ Finset.range n.K', ∑ i' ∈ blockCo n.J n.M, ‖Mat k i' (some p)‖ := Finset.sum_comm
      _ ≤ _ := Finset.sum_le_sum fun k hk => hblk k (Finset.mem_range.1 hk)
  have hmu : ¬ Even p.2 := by
    obtain h | ⟨q, -, hq, hqq⟩ := mem_blockCo.1 hp
    · exact absurd h (by simp)
    · have : q = p := Option.some.inj hqq.symm
      rw [← this]; exact hq
  have hs1' : (0 : ℝ) < 1 - (n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s := by linarith
  have hk0 : 0 ≤ 1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ)) := by positivity
  have hde0 : 0 ≤ deB n i := (abs_nonneg _).trans hde
  have hxa := xa_cell (a := ‖(1 + ((n.c + n.h * x : ℝ) : ℂ) * (2 * p.1 + 1)) / ((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * (ω : ℂ))‖)
    (a₀ := ‖(1 + ((ekB n i : ℝ) : ℂ) * (2 * p.1 + 1)) / ((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * (Ω₀ : ℂ))‖)
    (C₀ := ∑ i' ∈ blockCo n.J n.M, ‖∑ k ∈ Finset.range n.K', (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval ((rnode n.N i : ℝ) : ℂ) * Mat k i' (some p)‖)
    (Cx := ∑ i' ∈ blockCo n.J n.M, ‖∑ k ∈ Finset.range n.K', (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval (x : ℂ) * Mat k i' (some p)‖)
    (XA₀ := xa0 i p) (k := 1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (de := deB n i)
    (nXs := ∑ k ∈ Finset.range n.K', (n.nX.getD k 0 : ℝ)) (gx := gcell) (Af := 1 / Real.sqrt (1 + (n.fld.wlow : ℝ) ^ 2) + n.ef)
    hk0 hde0 hgcell0 (norm_nonneg _) (Finset.sum_nonneg fun _ _ => norm_nonneg _)
    (hCx.trans (add_le_add le_rfl hgx))
    (norm_a_cell hde hs0 hs1 hωs p.1 p.2) (hnode i hi Ω₀ hθk p hp) hC0n
    ((norm_a_le_odd he0 hw0 hwlow p.1 hmu).trans (add_le_add le_rfl hefb))
  exact hxa.trans (hnum i hi p hp)

/-- **`hC` and `hnum` of `box_certificate` from the numbers of the ellipse** (`cnums_ellipse`, `hnum_ellipse`, `norm_chebPolyC_sub_le`, `norm_HopT_le`): the
middle node's fields `g` at `e = c` (a value at one point), the coefficient norms `yk`, `wk` (the moves `Σ ‖c_k‖ (t_k + 1)` over the ellipse), `dE` (the bound of
`(H̃ − H) Q` over the ellipse: the program's `change`), and arithmetic. -/
theorem hC_hnum_of_numbersP (n : BoxNumbers) (hn : n.CheckP ρ) (hr0 : 0 ≤ (n.r : ℝ)) (cx : ℕ → EOdd ρ) (E₁ : S ρ)
    (hynorm : ∀ k < n.K, ‖yR (cx k)‖ ≤ (n.yk.getD k 0 : ℚ)) (hwnorm : ∀ k < n.K, ‖omegaR (cx k)‖ ≤ (n.wk.getD k 0 : ℚ))
    (hgaugek : ∀ k, Alg.coef ((0 : ℕ), (1 : ℤ)) (yR (cx k)) + Alg.coef ((0 : ℕ), (-1 : ℤ)) (yR (cx k)) = 0)
    {ωc : ℝ} (hωc : ωc ≠ 0) {g : GN} {y1 w1 s dE d Wb Zb Pb Eb : ℝ}
    (hxc2 : (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b (n.c : ℂ)).2 = (ωc : ℂ))
    (hn0 : FieldNorms ρ 0 (n.c : ℂ) (tp n.c : ℂ) (ωc : ℂ) (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b (n.c : ℂ)).1 E₁ g)
    (hfix : E₁ = Phi ρ n.c (ωc : ℂ) (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b (n.c : ℂ)).1 E₁)
    (hb : n.c + n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2) < 1)
    (hlow : -(1 / (2 * (n.N₀ : ℝ) + 1)) < n.c - n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2))
    (hs0 : 0 ≤ s) (hs : s < 1) (hK : 1 / (1 - s) ≤ n.ell.kB) (hε : 0 < (n.eps1 : ℝ)) (hq0 : 0 ≤ (n.fld.qt : ℝ))
    (hy1 : ∑ k ∈ Finset.range n.K, (n.yk.getD k 0 : ℝ) * (((n.vr : ℝ) ^ k + ((n.vr : ℝ) ^ k)⁻¹) / 2 + 1) ≤ y1)
    (hw1c : ∑ k ∈ Finset.range n.K, (n.wk.getD k 0 : ℝ) * (((n.vr : ℝ) ^ k + ((n.vr : ℝ) ^ k)⁻¹) / 2 + 1) ≤ w1)
    (hw1R : w1 + n.R' ≤ s * |ωc|)
    (hdE : ∀ e ∈ Ue (n.vr : ℝ) n.c n.h, ‖HopT ρ n.N₀ e (Qof n.c (ωc : ℂ) (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b (n.c : ℂ)).1 E₁) -
      Hop ρ 0 n.c (Qof n.c (ωc : ℂ) (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b (n.c : ℂ)).1 E₁)‖ ≤ dE)
    (hlast : 0 < 1 - (2 * (n.N₀ : ℝ) + 1) * max 0 (-(n.c - n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2))))
    (hgHn : (1 + (n.c + n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2))) /
      (1 - (2 * (n.N₀ : ℝ) + 1) * max 0 (-(n.c - n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)))) ≤ n.ell.gH)
    (hWb : (growOut ρ n.c (n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) (y1 + n.R') (1 / (1 - s)) g (n.eps1 : ℝ)).W ≤ Wb)
    (hZb : (growOut ρ n.c (n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) (y1 + n.R') (1 / (1 - s)) g (n.eps1 : ℝ)).Z ≤ Zb)
    (hPb : (growOut ρ n.c (n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) (y1 + n.R') (1 / (1 - s)) g (n.eps1 : ℝ)).P ≤ Pb)
    (hEb : (growOut ρ n.c (n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) (y1 + n.R') (1 / (1 - s)) g (n.eps1 : ℝ)).E ≤ Eb)
    (hqb : qbT ρ n.ell.gH (n.c + n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) (tp (n.c + n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2))) n.ell.kB Wb Zb Pb Eb n.eps1 ≤ n.fld.qt)
    (hres : stepG ρ n.c (n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) (y1 + n.R') (1 / (1 - s)) dE n.ell.gH g 0 < (1 - n.fld.qt) * n.eps1)
    (hd0 : 0 ≤ d) (hstep : stepG ρ n.c (n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) y1 (1 / (1 - s)) dE n.ell.gH g d ≤ d)
    (hcb : (growOut ρ n.c (n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) y1 (1 / (1 - s)) g d).c ≤ n.ell.cb)
    (hWb' : (growOut ρ n.c (n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) y1 (1 / (1 - s)) g d).W ≤ n.ell.Wb)
    (hGb : (growOut ρ n.c (n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) y1 (1 / (1 - s)) g d).G ≤ n.ell.Gb)
    (hy1b : (growOut ρ n.c (n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) y1 (1 / (1 - s)) g d).Y1 ≤ n.ell.y1b)
    (hz1b : (growOut ρ n.c (n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) y1 (1 / (1 - s)) g d).Z1 ≤ n.ell.z1b)
    (hr1b : (growOut ρ n.c (n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) y1 (1 / (1 - s)) g d).R1 ≤ n.ell.r1b)
    (hA : (1 + (n.c + n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2))) * (1 / (1 - s)) ≤ n.ell.A)
    (hAd : (1 + (n.c + n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2))) * (1 / (1 - s)) * (1 / ((1 - s) * |ωc|)) ≤ n.ell.Ad)
    (hbW : (growOut ρ n.c (n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) y1 (1 / (1 - s)) g d).Z * (1 / ((1 - s) * |ωc|)) ≤ n.ell.bW)
    (hYb : ∑ k ∈ Finset.range n.K, (n.yk.getD k 0 : ℝ) * (((n.vr : ℝ) ^ k + ((n.vr : ℝ) ^ k)⁻¹) / 2) ≤ n.ell.Yb) :
    CNums n.N₀ (Ue (n.vr : ℝ) n.c n.h) (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b) E₁ n.eps1 n.fld.qt n.R' ∧
    ∀ e ∈ Ue (n.vr : ℝ) n.c n.h, ∃ (Y : S ρ) (ω : ℂ),
      chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e = (Y, ω) ∧
      ‖cOf ρ (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.cb ∧
      ‖Wof ρ Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.Wb ∧
      ‖Gof ρ ω Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.Gb ∧
      ‖Y1c e Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.y1b ∧
      ‖Z1c e ω Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.z1b ∧
      ‖R1c e ω Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.r1b ∧
      ‖Bop ρ 0 ω‖ ≤ n.ell.kB / ρ ∧ ‖HopT ρ n.N₀ e‖ ≤ n.ell.gH ∧ ‖AopC ρ e ω‖ ≤ n.ell.A ∧ ‖AderC ρ e ω‖ ≤ n.ell.Ad ∧
      ‖Bder ρ ω (Wof ρ Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e)))‖ ≤ n.ell.bW ∧
      ‖Y‖ ≤ n.ell.Yb ∧ Alg.coef ((0 : ℕ), (1 : ℤ)) Y + Alg.coef ((0 : ℕ), (-1 : ℤ)) Y = 0 := by
  have hab' : (n.a : ℝ) < n.b := by exact_mod_cast hn.hab
  have hϱ : (1 : ℝ) < n.vr := by exact_mod_cast hn.hvr
  have hh : 0 < n.h := by unfold BoxNumbers.h; linarith
  have hc0 : 0 ≤ n.c := by
    have : (0 : ℝ) ≤ n.a := by exact_mod_cast hn.ha
    unfold BoxNumbers.c; linarith
  have hRR : (0 : ℝ) < n.R' := lt_of_le_of_lt hr0 (by exact_mod_cast hn.hRR)
  have hq1 : (n.fld.qt : ℝ) < 1 := by exact_mod_cast hn.hqt
  have hcdef : n.c = ((n.a : ℝ) + n.b) / 2 := rfl
  have hhdef : n.h = ((n.b : ℝ) - n.a) / 2 := rfl
  set al := (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2) with hal
  set x₀C := chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b with hx₀C
  have hdiff : Differentiable ℂ x₀C := chebPolyC_diff _ _ _ _
  have hmY : ∀ e ∈ Ue (n.vr : ℝ) n.c n.h, ‖(x₀C e).1 - (x₀C (n.c : ℂ)).1‖ ≤ y1 := by
    intro e he
    have h1 := norm_chebPolyC_sub_le hϱ hh n.K (fun k => (thetaX ρ ((cx k : EOdd ρ) : XP ρ)).1) hcdef hhdef he
    rw [hx₀C, chebPolyC_fst, chebPolyC_fst]
    refine h1.trans (le_trans (Finset.sum_le_sum fun k hk => ?_) hy1)
    exact mul_le_mul_of_nonneg_right (hynorm k (Finset.mem_range.1 hk)) (by positivity)
  have hmW : ∀ e ∈ Ue (n.vr : ℝ) n.c n.h, ‖(x₀C e).2 - (ωc : ℂ)‖ ≤ w1 := by
    intro e he
    have h1 := norm_chebPolyC_sub_le hϱ hh n.K (fun k => (thetaX ρ ((cx k : EOdd ρ) : XP ρ)).2) hcdef hhdef he
    rw [← hxc2, hx₀C, chebPolyC_snd, chebPolyC_snd]
    refine h1.trans (le_trans (Finset.sum_le_sum fun k hk => ?_) hw1c)
    exact mul_le_mul_of_nonneg_right (hwnorm k (Finset.mem_range.1 hk)) (by positivity)
  have hal0 : 0 ≤ al := by have : (0 : ℝ) < n.vr := by linarith
                           rw [hal]; positivity
  have hhal : 0 ≤ n.h * al := mul_nonneg hh.le hal0
  have hnum0 : 0 ≤ 1 + (n.c + n.h * al) := by linarith
  have hgH0 : 0 ≤ (n.ell.gH : ℝ) := le_trans (div_nonneg hnum0 hlast.le) hgHn
  have hgH : ∀ e ∈ Ue (n.vr : ℝ) n.c n.h, ‖HopT ρ n.N₀ e‖ ≤ n.ell.gH := by
    intro e he
    have h1 := norm_sub_of_mem_Ue hϱ hh he
    have hae : ‖e‖ ≤ n.c + n.h * al := by
      calc ‖e‖ = ‖(e - (n.c : ℂ)) + (n.c : ℂ)‖ := by ring_nf
        _ ≤ ‖e - (n.c : ℂ)‖ + ‖(n.c : ℂ)‖ := norm_add_le _ _
        _ ≤ n.h * al + n.c := add_le_add h1 (by rw [Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg hc0])
        _ = n.c + n.h * al := by ring
    have he1 : ‖e‖ < 1 := lt_of_le_of_lt hae hb
    have hre : n.c - n.h * al ≤ e.re := by
      have h3 : |(e - (n.c : ℂ)).re| ≤ n.h * al := (Complex.abs_re_le_norm _).trans h1
      have h4 : (e - (n.c : ℂ)).re = e.re - n.c := by simp
      rw [h4] at h3
      linarith [(abs_le.1 h3).1]
    have hmax : max 0 (-e.re) ≤ max 0 (-(n.c - n.h * al)) := max_le_max le_rfl (by linarith)
    have hlastE : 1 - (2 * (n.N₀ : ℝ) + 1) * max 0 (-(n.c - n.h * al)) ≤ 1 - (2 * (n.N₀ : ℝ) + 1) * max 0 (-e.re) :=
      sub_le_sub_left (mul_le_mul_of_nonneg_left hmax (by positivity)) _
    refine (norm_HopT_le he1 (lt_of_lt_of_le hlast hlastE)).trans (le_trans ?_ hgHn)
    exact div_le_div₀ hnum0 (by linarith [hae]) hlast hlastE
  have hRR' : (0 : ℝ) ≤ n.R' := hRR.le
  have hC := cnums_ellipse (ρ := ρ) (N₀ := n.N₀) (ϱ := (n.vr : ℝ)) (c := n.c) (h := n.h) hϱ hh hc0 hdiff hωc (Y := (x₀C (n.c : ℂ)).1) (E := E₁)
    (n := g) hn0 hfix (y1 := y1) (w1 := w1) (s := s) (R' := n.R') (dE := dE) (gH := n.ell.gH) (ε₁ := n.eps1) (q := n.fld.qt) (K := n.ell.kB)
    (Wb := Wb) (Zb := Zb) (Pb := Pb) (Eb := Eb) hb hlow hs0 hs hK hRR hε hq0 hq1 hmY hmW hw1R hdE hgH hgH0 hWb hZb hPb hEb hqb hres
  have hYb' : ∀ e ∈ Ue (n.vr : ℝ) n.c n.h, ‖(x₀C e).1‖ ≤ n.ell.Yb := by
    intro e he
    have hs' : ((e - (((((n.a : ℝ) + n.b) / 2 : ℝ)) : ℂ)) / ((((n.b : ℝ) - n.a) / 2 : ℝ) : ℂ)) ∈ Ell (n.vr : ℝ) := he
    have h1 := norm_chebPolyC_le hϱ n.K (fun k => (thetaX ρ ((cx k : EOdd ρ) : XP ρ)).1) hs'
    rw [hx₀C, chebPolyC_fst]
    unfold chebPolyC
    refine h1.trans (le_trans (Finset.sum_le_sum fun k hk => ?_) hYb)
    exact mul_le_mul_of_nonneg_right (hynorm k (Finset.mem_range.1 hk)) (by positivity)
  have hgauge' : ∀ e ∈ Ue (n.vr : ℝ) n.c n.h, Alg.coef ((0 : ℕ), (1 : ℤ)) (x₀C e).1 + Alg.coef ((0 : ℕ), (-1 : ℤ)) (x₀C e).1 = 0 := fun e _ =>
    chebPolyC_gauge n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b hgaugek e
  refine ⟨hC, fun e he => ?_⟩
  exact hnum_ellipse (ρ := ρ) (N₀ := n.N₀) (ϱ := (n.vr : ℝ)) (c := n.c) (h := n.h) hϱ hh hc0 hωc hn0 hfix hb hs0 hs hC hmY hmW (by linarith) hdE hgH hgH0 hd0 hstep
    hcb hWb' hGb hy1b hz1b hr1b hYb' hgauge' hK hA hAd hbW e he

theorem hC_hnum_of_dataP (n : BoxNumbers) (hn : n.CheckP ρ) (hr0 : 0 ≤ (n.r : ℝ)) (cx : ℕ → EOdd ρ) (E₁ : S ρ)
    (hynorm : ∀ k < n.K, ‖yR (cx k)‖ ≤ (n.yk.getD k 0 : ℚ)) (hwnorm : ∀ k < n.K, ‖omegaR (cx k)‖ ≤ (n.wk.getD k 0 : ℚ))
    (hgaugek : ∀ k, Alg.coef ((0 : ℕ), (1 : ℤ)) (yR (cx k)) + Alg.coef ((0 : ℕ), (-1 : ℤ)) (yR (cx k)) = 0) (hell : EllData ρ n cx E₁) :
    CNums n.N₀ (Ue (n.vr : ℝ) n.c n.h) (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b) E₁ n.eps1 n.fld.qt n.R' ∧
    ∀ e ∈ Ue (n.vr : ℝ) n.c n.h, ∃ (Y : S ρ) (ω : ℂ),
      chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e = (Y, ω) ∧
      ‖cOf ρ (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.cb ∧
      ‖Wof ρ Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.Wb ∧
      ‖Gof ρ ω Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.Gb ∧
      ‖Y1c e Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.y1b ∧
      ‖Z1c e ω Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.z1b ∧
      ‖R1c e ω Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.r1b ∧
      ‖Bop ρ 0 ω‖ ≤ n.ell.kB / ρ ∧ ‖HopT ρ n.N₀ e‖ ≤ n.ell.gH ∧ ‖AopC ρ e ω‖ ≤ n.ell.A ∧ ‖AderC ρ e ω‖ ≤ n.ell.Ad ∧
      ‖Bder ρ ω (Wof ρ Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e)))‖ ≤ n.ell.bW ∧
      ‖Y‖ ≤ n.ell.Yb ∧ Alg.coef ((0 : ℕ), (1 : ℤ)) Y + Alg.coef ((0 : ℕ), (-1 : ℤ)) Y = 0 :=
  hC_hnum_of_numbersP n hn hr0 cx E₁ hynorm hwnorm hgaugek (ωc := hell.ωc) hell.hωc (g := hell.g) (y1 := hell.y1) (w1 := hell.w1) (s := hell.s) (dE := hell.dE) (d := hell.d) (Wb := hell.Wb) (Zb := hell.Zb) (Pb := hell.Pb) (Eb := hell.Eb) hell.hxc2 hell.hn0 hell.hfix hell.hb hell.hlow hell.hs0 hell.hs hell.hK hell.hε hell.hq0 hell.hy1 hell.hw1c hell.hw1R hell.hdE hell.hlast hell.hgHn hell.hWb hell.hZb hell.hPb hell.hEb hell.hqb hell.hres hell.hd0 hell.hstep hell.hcb hell.hWb' hell.hGb hell.hy1b hell.hz1b hell.hr1b hell.hA hell.hAd hell.hbW hell.hYb

/-- **`grow` in another weight at a point of a cell** (the `σ`-weights of `WideAt`, nk_point.py:340-343): from the node's fields at the weight `(ρ, σ)` (a value at one point),
the weighted move `y1σ` of the center over the cell, the change `dEσ` of `H` in that weight and `step(d) ≤ d`, the real field `E₀` of the cell has the norms `growOut`
at the weight `(ρ, σ)`. The contraction of the ball is the one `cell_keyP` found (`CellBall`). -/
theorem cell_sigma_atP (n : BoxNumbers) (hn : n.CheckP ρ) (cx : ℕ → EOdd ρ) {e : ℝ} {i : ℕ} {E E₀ : S ρ} {ω₀ : ℝ} (hcb : CellBall n cx e i E E₀ ω₀)
    {σ y1σ dEσ dσ : ℝ} (hσ : 0 ≤ σ) {g : GN} (ykσ : ℕ → ℝ) (hykσ : ∀ k < n.K, Bd (uW ρ σ) (ykσ k) (yR (cx k)))
    (hy1σ : ∑ k ∈ Finset.range n.K, ykσ k * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) ≤ y1σ)
    (hg : FieldNorms ρ σ (ekB n i : ℂ) (tp (ekB n i) : ℂ) (ω₀ : ℂ) (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).1 E g)
    (hdE : Bd (uW ρ σ) dEσ (Hop ρ 0 e (Qof (ekB n i) (ω₀ : ℂ) (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).1 E) -
      Hop ρ 0 (ekB n i) (Qof (ekB n i) (ω₀ : ℂ) (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).1 E)))
    (hd0 : 0 ≤ dσ) (hstep : stepG ρ (ekB n i) (deB n i) y1σ (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) dEσ 1 g dσ ≤ dσ) :
    FieldNorms ρ σ (e : ℂ) (e1 e : ℂ) (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).2 (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).1 E₀
      (growOut ρ (ekB n i) (deB n i) y1σ (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) g dσ) := by
  have hab' : (n.a : ℝ) < n.b := by exact_mod_cast hn.hab
  have hρ : 0 < ρ := Fact.out
  have har := hn.hrows i hcb.hi
  dsimp only [NodeArith] at har
  obtain ⟨-, -, -, -, hε, -, -, -, -, -, -, -, -, -, -, hbk1, hbk⟩ := har
  have hekmem : ekB n i ∈ Icc (n.a : ℝ) n.b := by
    have h1 := abs_le.1 (abs_rnode_le n.N i)
    have hh : 0 < ((n.b : ℝ) - n.a) / 2 := by linarith
    unfold ekB
    constructor <;> nlinarith [h1.1, h1.2]
  have hek0 : 0 ≤ ekB n i := le_trans (by exact_mod_cast hn.ha) hekmem.1
  have hde0 : 0 ≤ deB n i := (abs_nonneg _).trans hcb.hde
  have hbkl : ekB n i + deB n i < 1 := lt_of_le_of_lt hbk (by exact_mod_cast hbk1)
  have hs1 : 0 < 1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ) := by linarith [hcb.hs1]
  have hk1 : 1 ≤ 1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ)) := by rw [le_div_iff₀ hs1]; linarith [hcb.hs0]
  have hy := center_move_Y (r := ρ) (σ := σ) hρ hab' hcb.he hekmem cx hykσ hcb.hlt
  have hy' : Bd (uW ρ σ) y1σ ((thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).1 -
      (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).1) := hy.mono_C hy1σ
  have hmult : ∀ (g : S ρ) (p : Idx), ‖Alg.coef p (Bop ρ 0 (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).2 g) -
      Alg.coef p (Bop ρ 0 (ω₀ : ℂ) g)‖ ≤ (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ)) - 1) * ‖Alg.coef p (Bop ρ 0 (ω₀ : ℂ) g)‖ := by
    intro g' p
    have h3 : ‖(thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).2 - (ω₀ : ℂ)‖ ≤ (n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s * |ω₀| := by
      have := hcb.hwe; rw [hcb.hθ] at this; exact this.trans hcb.hw1
    exact bop_mult_near hcb.hω₀ hcb.hs1 h3 g' p
  have hq1 : (((((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).q : ℝ).toNNReal) : NNReal) : ℝ) < 1 := hcb.hq1
  have hEB : E ∈ closedBall E ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).eps1 : ℝ) := mem_closedBall_self (by exact_mod_cast hε.le)
  exact (grow_real hρ hσ hek0 hde0 hbkl hcb.hde hk1 hcb.hω₀ hg hy' hmult hcb.hfix hdE hq1 hcb.hmap hcb.hlip hEB hcb.hE₀B hcb.hfixE hd0 hstep).2

/-- **`hW` of `box_certificate` from the numbers at the nodes**: at every real `e` of the box the numbers of the program's `wide` (`WideAt`) hold: the real field of the cell
(`cell_keyP`), its norms at the weights `(ρ, σ_l)` (`cell_sigma_atP`; `mv m` is the program's `moved(m)`, the least `op e^{-σ m}` over the weights), the column sums
`wX` of `X′` (`norm_XPoly_colY_le`), `aw m` the bound of `wX |a_p|` at the harmonic `m` (`hXAcol_of_nodesP`), the identity of `X′` outside the block (`hXout_of_form`),
and the arithmetic `wideNum ≤ Zwide`. -/
theorem hW_of_nodesP (n : BoxNumbers) (hn : n.CheckP ρ) (hr0 : 0 ≤ (n.r : ℝ)) (cx : ℕ → EOdd ρ) (Mat : ℕ → Co → Co → ℂ) (nd : ℕ → NodeD)
    (homegas : ∀ k < n.om.length, omegaR (cx k) = ((n.om.getD k 0 : ℚ) : ℂ))
    (hynorm : ∀ k < n.K, ‖yR (cx k)‖ ≤ (n.yk.getD k 0 : ℚ)) (hwnorm : ∀ k < n.K, ‖omegaR (cx k)‖ ≤ (n.wk.getD k 0 : ℚ))
    (hy : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.yk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) + n.R' ≤ n.y1.getD i 0)
    (hw : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.wk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) + n.R' ≤ n.w1.getD i 0)
    (ykx : ℕ → ℝ) (hykx : ∀ k < n.K, Bd (uW (ρ * n.fld.x') 0) (ykx k) (yR (cx k)))
    (hy1x : ∀ i < n.N, ∑ k ∈ Finset.range n.K, ykx k * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) ≤ (nd i).y1x)
    (hok : ∀ i < n.N, NodeOK n cx (nd i) i) (hqn : ∀ i < n.N, NodeQ n i)
    (hnM : ∀ k < n.K', ∀ c ∈ blockCo n.J n.M, ∑ i ∈ blockCo n.J n.M, ‖Mat k i c‖ ≤ (n.nX.getD k 0 : ℚ))
    (xa0 : ℕ → Idx → ℝ) (aw : ℕ → ℝ)
    (hnodeXA : ∀ i < n.N, ∀ ω₀ : ℝ, (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).2 = (ω₀ : ℂ) →
      ∀ p : Idx, some p ∈ blockCo n.J n.M →
        ‖(1 + ((ekB n i : ℝ) : ℂ) * (2 * p.1 + 1)) / ((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * (ω₀ : ℂ))‖ *
          ∑ i' ∈ blockCo n.J n.M, ‖∑ k ∈ Finset.range n.K', (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval ((rnode n.N i : ℝ) : ℂ) * Mat k i' (some p)‖ ≤ xa0 i p)
    (hnumAW : ∀ i < n.N, ∀ p : Idx, some p ∈ blockCo n.J n.M → xa0 i p * (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) +
      (∑ k ∈ Finset.range n.K', (n.nX.getD k 0 : ℝ)) * (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) * deB n i +
      (∑ k ∈ Finset.range n.K', (n.nX.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta)))) *
        (1 / Real.sqrt (1 + (n.fld.wlow : ℝ) ^ 2) + n.ef) ≤ aw p.2.natAbs)
    (L : ℕ) (σ : ℕ → ℝ) (hσ0 : ∀ l < L, 0 ≤ σ l) (ykσ : ℕ → ℕ → ℝ)
    (hykσ : ∀ l < L, ∀ k < n.K, Bd (uW ρ (σ l)) (ykσ l k) (yR (cx k))) (nodeσ : ℕ → ℕ → NodeS)
    (hy1σ : ∀ i < n.N, ∀ l < L, ∑ k ∈ Finset.range n.K, ykσ l k * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) ≤ (nodeσ i l).y1σ)
    (hokσ : ∀ i < n.N, ∀ l < L, NodeSigOK n cx (σ l) (nodeσ i l) i) (mv : ℕ → ℝ)
    (hmv : ∀ i < n.N, ∀ m : ℕ, ∃ l < L,
      qB (growOut ρ (ekB n i) (deB n i) (nodeσ i l).y1σ (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (nodeσ i l).g (nodeσ i l).dσ).W
        (growOut ρ (ekB n i) (deB n i) (nodeσ i l).y1σ (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (nodeσ i l).g (nodeσ i l).dσ).Z1
        (growOut ρ (ekB n i) (deB n i) (nodeσ i l).y1σ (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (nodeσ i l).g (nodeσ i l).dσ).R1 < 1 ∧
      opB ρ (growOut ρ (ekB n i) (deB n i) (nodeσ i l).y1σ (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (nodeσ i l).g (nodeσ i l).dσ).c
        (growOut ρ (ekB n i) (deB n i) (nodeσ i l).y1σ (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (nodeσ i l).g (nodeσ i l).dσ).W
        (growOut ρ (ekB n i) (deB n i) (nodeσ i l).y1σ (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (nodeσ i l).g (nodeσ i l).dσ).G
        (growOut ρ (ekB n i) (deB n i) (nodeσ i l).y1σ (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (nodeσ i l).g (nodeσ i l).dσ).Y1
        (growOut ρ (ekB n i) (deB n i) (nodeσ i l).y1σ (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (nodeσ i l).g (nodeσ i l).dσ).Z1
        (growOut ρ (ekB n i) (deB n i) (nodeσ i l).y1σ (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (nodeσ i l).g (nodeσ i l).dσ).R1 *
        Real.exp (-(σ l * m)) ≤ mv m)
    (kk : ℕ) (hkk : kk + n.M ≤ n.M₂ + 1) (haw0 : ∀ m, 0 ≤ aw m)
    (hq : qB n.fld.Wn n.fld.z1 n.fld.r1 < 1) (hqx : qB n.fld.Wx n.fld.z1x n.fld.r1x < 1)
    (hwide : wideNum ρ n.J n.M n.M₂ kk (n.fld.wlow : ℝ) n.ef n.fld.x' n.fld.cn n.fld.Wn n.fld.Gn n.fld.y1 n.fld.z1 n.fld.r1 n.fld.cx n.fld.Wx n.fld.Gx
      n.fld.y1x n.fld.z1x n.fld.r1x mv aw ≤ n.Zwide) :
    ∀ e ∈ Icc (n.a : ℝ) n.b, WideAt (XPoly n.K' (blockCo n.J n.M) Mat n.a n.b) (chebPoly n.K cx n.a n.b) (Icc (n.a : ℝ) n.b)
      n.J n.M n.M₂ n.Zwide e := by
  have hab' : (n.a : ℝ) < n.b := by exact_mod_cast hn.hab
  have hρ : 0 < ρ := Fact.out
  have hRpos : (0 : ℝ) ≤ n.R' := (lt_of_le_of_lt hr0 (by exact_mod_cast hn.hRR : (n.r : ℝ) < n.R')).le
  have hw' : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.wk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) ≤ n.w1.getD i 0 :=
    fun i hi => by linarith [hw i hi]
  have hXAc := hXAcol_of_nodesP n hn cx Mat homegas hwnorm hw' hnM xa0 (fun p => aw p.2.natAbs) hnodeXA (fun i hi p hp => hnumAW i hi p hp)
  have key := cell_keyP n hn hr0 cx nd homegas hynorm hwnorm hy hw ykx hykx hy1x hok hqn
  intro e he
  have hxs : |sOf (n.a : ℝ) n.b e| ≤ 1 := abs_sOf_le hab' he
  have hce : n.c + n.h * sOf (n.a : ℝ) n.b e = e := DSS.NKBindContr.e_of_s hab' e
  obtain ⟨E₀, ε, q, ω, n₁, nₓ, hF, hqq, hω, hθ, h1, hx1, hcov, i, E, ω₀, hcb⟩ := key _ hxs
  have hXAe := hXAc _ hxs
  rw [hce] at hF hθ h1 hx1 hcb hXAe
  have he0 : 0 ≤ e := le_trans (by exact_mod_cast hn.ha) he.1
  have hefb : e ≤ n.ef := he.2.trans (by exact_mod_cast hn.hef)
  have hωs : (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).2 = (ω : ℂ) := congrArg Prod.snd hθ
  have hwf : (n.fld.wlow : ℝ) ≤ |ω| := by
    have h1' := floor_le n.om cx homegas hab' he
    rw [hn.hlen, omegaR_apply, hωs] at h1'
    simp only [Complex.ofReal_re] at h1'
    exact (by exact_mod_cast hn.hwlow : (n.fld.wlow : ℝ) ≤ (floor n.om : ℝ)).trans h1'
  have hwf0 : (0 : ℝ) < n.fld.wlow := by exact_mod_cast hn.hwlow0
  set wX : Idx → ℝ := fun p => ∑ i' ∈ blockCo n.J n.M, ‖∑ k ∈ Finset.range n.K', (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval ((sOf (n.a : ℝ) n.b e : ℝ) : ℂ) * Mat k i' (some p)‖ with hwX
  have hcolY : ∀ p : Idx, p ∈ blockF n.J n.M → ¬ Even p.2 → some p ∈ blockCo n.J n.M := fun p hp hp2 => mem_blockCo.2 (Or.inr ⟨p, hp, hp2, rfl⟩)
  have hFbd : ∀ (r' σ' : ℝ) (m : GN), FieldNorms r' σ' (e : ℂ) (e1 e : ℂ) (ω : ℂ) (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).1 E₀ m →
      FieldBd r' σ' e (ω : ℂ) (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).1 E₀ m.c m.W m.G m.Y1 m.Z1 m.R1 := fun r' σ' m h => h.toFieldBd
  refine ⟨E₀, ε, q, ω, n.ef, n.fld.wlow, n.fld.x', kk, wX, aw, mv, n.fld.cn, n.fld.Wn, n.fld.Gn, n.fld.y1, n.fld.z1, n.fld.r1, n.fld.cx, n.fld.Wx,
    n.fld.Gx, n.fld.y1x, n.fld.z1x, n.fld.r1x, hF, hω, hωs, he0, hefb, hwf0, hwf, fun p => Finset.sum_nonneg fun _ _ => norm_nonneg _, hkk,
    hXout_of_form hn.hK' n.J n.M Mat n.a n.b e, ?_, haw0, ?_, ?_, hq, by exact_mod_cast hn.hx', ?_, hqx, ?_, hwide⟩
  · intro p hp hpF
    have := norm_XPoly_colY_le (ρ := ρ) hab' (K := n.K') (J := n.J) (M := n.M) Mat (sOf (n.a : ℝ) n.b e) p hp (hcolY p hpF hp)
    rw [show ((n.a : ℝ) + n.b) / 2 + ((n.b : ℝ) - n.a) / 2 * sOf (n.a : ℝ) n.b e = e from hce] at this
    rw [mul_comm]; exact this
  · intro p hpF hp2
    have h2 := hXAe ((thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).1) ω hθ p (hcolY p hpF hp2)
    have h3 := DSS.NKWideDelta.norm_a he0 p.1 p.2 ω
    rw [h3] at h2
    rw [mul_comm]; exact h2
  · have := hFbd ρ 0 n₁ h1
    exact ⟨this.c.mono_C hcov.cn, this.W.mono_C hcov.Wn, this.G.mono_C hcov.Gn, this.Y1.mono_C hcov.y1, this.Z1.mono_C hcov.z1, this.R1.mono_C hcov.r1⟩
  · have := hFbd (ρ * n.fld.x') 0 nₓ hx1
    exact ⟨this.c.mono_C hcov.cx, this.W.mono_C hcov.Wx, this.G.mono_C hcov.Gx, this.Y1.mono_C hcov.y1x, this.Z1.mono_C hcov.z1x, this.R1.mono_C hcov.r1x⟩
  · intro m
    obtain ⟨l, hl, hqB, hop⟩ := hmv i hcb.hi m
    obtain ⟨E'', ω₀'', hω₀'', hθ'', hfix'', hg, hdE'', hd0'', hstep''⟩ := hokσ i hcb.hi l hl
    have hωeq : ω₀'' = ω₀ := by
      have : (ω₀'' : ℂ) = (ω₀ : ℂ) := by rw [← hθ'', hcb.hθ]
      exact_mod_cast this
    subst hωeq
    have hEE : E'' = E := Phi_unique (ekB n i) (ω₀'' : ℂ) _ hfix'' hcb.hfix
    subst hEE
    have hs := cell_sigma_atP n hn cx hcb (hσ0 l hl) (ykσ l) (hykσ l hl) (hy1σ i hcb.hi l hl) hg (hdE'' e hcb.he hcb.hde) hd0'' hstep''
    have hs' : FieldNorms ρ (σ l) (e : ℂ) (e1 e : ℂ) (ω : ℂ) (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).1 E₀
        (growOut ρ (ekB n i) (deB n i) (nodeσ i l).y1σ (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (nodeσ i l).g (nodeσ i l).dσ) := by
      rw [← hωs]; exact hs
    exact ⟨σ l, _, _, _, _, _, _, hσ0 l hl, hFbd ρ (σ l) _ hs', hqB, hop⟩

/-- `NodeBd` of every node from `NodeOK` (the replacement of `hnodesB`). -/
theorem nodeBd_of_okP (n : BoxNumbers) (hn : n.CheckP ρ) (cx : ℕ → EOdd ρ) (nd : ℕ → NodeD)
    (homegas : ∀ k < n.om.length, omegaR (cx k) = ((n.om.getD k 0 : ℚ) : ℂ))
    (hok : ∀ i < n.N, NodeOK n cx (nd i) i) (hw1nn : ∀ i < n.N, (0 : ℝ) ≤ n.w1.getD i 0) :
    ∀ i < n.N, ∃ E₁ : S ρ, NodeBd (Icc (n.a : ℝ) n.b) (chebPoly n.K cx n.a n.b) (ekB n i) (deB n i) (n.y1.getD i 0) (n.w1.getD i 0)
      (n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩) E₁ := by
  have hab' : (n.a : ℝ) < n.b := by exact_mod_cast hn.hab
  have hη : (0 : ℝ) < n.eta := by exact_mod_cast hn.hη
  intro i hi
  have hh : 0 < ((n.b : ℝ) - n.a) / 2 := by linarith
  have hgap := gapAt_pos hn.hN2 (fun j hj => rnode_strictAnti hn.hN2 hn.hN1000 hj) hi
  have hekmem : ekB n i ∈ Icc (n.a : ℝ) n.b := by
    have h1 := abs_le.1 (abs_rnode_le n.N i)
    unfold ekB
    constructor <;> nlinarith [h1.1, h1.2]
  have hde0 : 0 ≤ deB n i := by
    unfold deB; exact mul_nonneg hh.le (mul_nonneg hgap.le (by linarith))
  have hsk : sOf (n.a : ℝ) n.b (ekB n i) = rnode n.N i := sOf_node hab' _
  have hok' := hok i hi
  dsimp only [NodeOK] at hok'
  obtain ⟨E, ω₀, hω₀, hθ, hfix, hn1, hnx, hdE, hdEx, hWb, hZb, hPb, hEb, hres, hd1, hstep, hdx, hstepx, hcov⟩ := hok'
  have har := hn.hrows i hi
  dsimp only [NodeArith] at har
  have hωsum : ω₀ = ∑ k ∈ Finset.range n.K, ((Polynomial.Chebyshev.T ℝ (k : ℤ)).eval (rnode n.N i)) * (n.om.getD k 0 : ℚ) := by
    have h1 := omegaR_chebPoly (ρ := ρ) n.K cx n.a n.b (ekB n i)
    rw [hsk, omegaR_apply, hθ] at h1
    have h2 : ((∑ k ∈ Finset.range n.K, ((Polynomial.Chebyshev.T ℝ (k : ℤ)).eval (rnode n.N i)) * (n.om.getD k 0 : ℚ) : ℝ) : ℂ) =
        ∑ k ∈ Finset.range n.K, ((Polynomial.Chebyshev.T ℝ (k : ℤ)).eval (rnode n.N i) : ℝ) • omegaR (cx k) := by
      push_cast
      refine Finset.sum_congr rfl fun k hk => ?_
      rw [← Complex.coe_smul, homegas k (by rw [hn.hlen]; exact Finset.mem_range.1 hk)]
      simp
    exact_mod_cast h1.trans h2.symm
  obtain ⟨hω0', hs1, hw1, hK, hε, hq0, hq1, hK0, hW0, hZ0, hP0, hE0, hρε, hqb, hbk0, hbk1, hbk⟩ := har
  rw [← hωsum] at hw1
  have hωpos : 0 < |ω₀| := abs_pos.2 hω₀
  have hs0 : (0 : ℝ) ≤ (n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s := by
    by_contra hneg
    push Not at hneg
    exact absurd (mul_neg_of_neg_of_pos hneg hωpos) (not_lt.2 ((hw1nn i hi).trans hw1))
  have hbkl : ekB n i + deB n i < 1 := lt_of_le_of_lt hbk (by exact_mod_cast hbk1)
  exact ⟨E, nodeBd_of_numbers (P := Icc (n.a : ℝ) n.b) (x₀ := chebPoly n.K cx n.a n.b) (le_trans (by exact_mod_cast hn.ha) hekmem.1) hde0
    hbkl hω₀ hθ hn1 hfix hs0 hs1 hw1 hdE (n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩) hWb hZb hPb hEb hres⟩

/-- **The certificate of one box**: from the numbers (`BoxNumbers.Check`) and what they bound, for every real `e ∈ [a, b]` the center
`Σ_k cx_k T_k(s)` has exactly one zero of `F e` in the ball of radius `r` (`UniqueZero`), it depends continuously on `e`, and it is a real,
smooth solution (`RealSolution`, `SmoothSol`). The hypotheses after `hn` are what the numbers bound (the program's ball arithmetic is
trusted for them); each is named in the table of `lean/review/leanbind_table.md`. -/
theorem box_certificate2 (n : BoxNumbers) (hn : n.CheckP ρ) (cx : ℕ → EOdd ρ) (Mat : ℕ → Co → Co → ℂ) (E₁ : S ρ)
    -- the center and the stored matrices
    (homegas : ∀ k < n.om.length, omegaR (cx k) = ((n.om.getD k 0 : ℚ) : ℂ))
    (hreal : ∀ k, reflOdd (cx k) = cx k)
    (hynorm : ∀ k < n.K, ‖yR (cx k)‖ ≤ (n.yk.getD k 0 : ℚ)) (hwnorm : ∀ k < n.K, ‖omegaR (cx k)‖ ≤ (n.wk.getD k 0 : ℚ))
    (hMrefl : ∀ k, ∀ i ∈ blockCo n.J n.M, ∀ q ∈ blockCo n.J n.M, Mat k (reflCo i) (reflCo q) = starRingEnd ℂ (Mat k i q))
    -- the nodes' neighborhoods (row 76)
    (hnodesB : ∀ i < n.N, ∃ E₁ : S ρ, NodeBd (Icc (n.a : ℝ) n.b) (chebPoly n.K cx n.a n.b)
      (((n.a : ℝ) + n.b) / 2 + ((n.b : ℝ) - n.a) / 2 * rnode n.N i)
      (((n.b : ℝ) - n.a) / 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) (n.y1.getD i 0) (n.w1.getD i 0)
      (n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩) E₁)
    (hy : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.yk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) +
      n.R' ≤ n.y1.getD i 0)
    (hw : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.wk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) +
      n.R' ≤ n.w1.getD i 0)
    -- the ellipse
    (hC : CNums n.N₀ (Ue (n.vr : ℝ) n.c n.h) (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b) E₁ n.eps1 n.fld.qt n.R')
    (hnum : ∀ e ∈ Ue (n.vr : ℝ) n.c n.h, ∃ (Y : S ρ) (ω : ℂ),
      chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e = (Y, ω) ∧
      ‖cOf ρ (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.cb ∧
      ‖Wof ρ Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.Wb ∧
      ‖Gof ρ ω Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.Gb ∧
      ‖Y1c e Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.y1b ∧
      ‖Z1c e ω Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.z1b ∧
      ‖R1c e ω Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.r1b ∧
      ‖Bop ρ 0 ω‖ ≤ n.ell.kB / ρ ∧ ‖HopT ρ n.N₀ e‖ ≤ n.ell.gH ∧ ‖AopC ρ e ω‖ ≤ n.ell.A ∧ ‖AderC ρ e ω‖ ≤ n.ell.Ad ∧
      ‖Bder ρ ω (Wof ρ Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e)))‖ ≤ n.ell.bW ∧
      ‖Y‖ ≤ n.ell.Yb ∧ Alg.coef ((0 : ℕ), (1 : ℤ)) Y + Alg.coef ((0 : ℕ), (-1 : ℤ)) Y = 0)
    (hnM : ∀ k < n.K', ∀ c ∈ blockCo n.J n.M, ∑ i ∈ blockCo n.J n.M, ‖Mat k i c‖ ≤ (n.nX.getD k 0 : ℚ))
    (hXAcol : ∀ x : ℝ, |x| ≤ 1 → ∀ (Y : S ρ) (ω : ℝ), thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ) = (Y, (ω : ℂ)) →
      ∀ p : Idx, some p ∈ blockCo n.J n.M →
        ‖(1 + ((n.c + n.h * x : ℝ) : ℂ) * (2 * p.1 + 1)) / ((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * (ω : ℂ))‖ *
          ∑ i ∈ blockCo n.J n.M, ‖∑ k ∈ Finset.range n.K', (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval (x : ℂ) * Mat k i (some p)‖ ≤ n.ell.XA)
    -- the real field at each real e
    (hflds : ∀ x : ℝ, |x| ≤ 1 → (0 ≤ n.c + n.h * x ∧ n.c + n.h * x < 1) ∧
      TauFields (Icc (n.a : ℝ) n.b) (chebPoly n.K cx n.a n.b) (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b) E₁ n.eps1
        (n.c + n.h * x) n.fld.x' n.fld.Px n.fld.Ex n.fld.nY n.fld.nZ n.fld.nE n.fld.cn n.fld.Wn n.fld.Gn n.fld.y1 n.fld.z1 n.fld.r1
        n.fld.cx n.fld.Wx n.fld.Gx n.fld.y1x n.fld.z1x n.fld.r1x)
    (hfldsW : ∀ x : ℝ, |x| ≤ 1 → (0 ≤ n.c + n.h * x ∧ n.c + n.h * x < 1) ∧
      TauFieldsW (Icc (n.a : ℝ) n.b) (chebPoly n.K cx n.a n.b) (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b) E₁ n.eps1
        (n.c + n.h * x) n.fld.x' n.fld.Px n.fld.Ex n.fld.nY n.fld.nE n.fld.cn n.fld.Wn n.fld.Gn n.fld.y1 n.fld.z1 n.fld.r1
        n.fld.cx n.fld.Wx n.fld.Gx n.fld.y1x n.fld.z1x n.fld.r1x n.fld.Zn n.fld.Zx)
    -- the values at the nodes (the program's ball arithmetic)
    (hnode : ∀ (p : Idx) (hp : ¬ Even p.2), p.1 ≤ n.J + 1 → 0 < p.2 → p.2.natAbs ≤ n.M₂ → ∀ j < n.N,
      ‖colV (XPoly n.K' (blockCo n.J n.M) Mat n.a n.b) (chebPoly n.K cx n.a n.b) (n.c + n.h * rnode n.N j) (colY p hp)‖ ≤ n.near.m * ρ ^ p.1)
    (hnodeW : ∀ j < n.N,
      ‖colV (XPoly n.K' (blockCo n.J n.M) Mat n.a n.b) (chebPoly n.K cx n.a n.b) (n.c + n.h * rnode n.N j) colW‖ ≤ n.omc.m)
    (hnodeR : ∀ j < n.N, ‖XPoly n.K' (blockCo n.J n.M) Mat n.a n.b (n.c + n.h * rnode n.N j)
      (Fodd ρ (n.c + n.h * rnode n.N j) (parityPres (n.c + n.h * rnode n.N j)) (chebPoly n.K cx n.a n.b (n.c + n.h * rnode n.N j)))‖ ≤ n.resc.m)
    -- the columns far from the block
    (hF : ∀ e ∈ Icc (n.a : ℝ) n.b, ∃ (E₀ : S ρ) (ε : ℝ) (q : NNReal) (ω : ℝ), ω ≠ 0 ∧
      (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).2 = (ω : ℂ) ∧
      FieldContrE (Icc (n.a : ℝ) n.b) e (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)) E₀ ε q ∧ (q : ℝ) ≤ n.qq ∧ ‖cOf ρ E₀‖ ≤ n.fld.cn ∧
      ‖Wof ρ (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).1 E₀‖ ≤ n.fld.Wn ∧
      ‖Gof ρ (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).2 (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).1 E₀‖ ≤ n.fld.Gn ∧
      ‖(1 + (e1 e : ℂ) • (uEl ρ * E₀)) * (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).1‖ ≤ n.fld.y1 ∧
      ‖(1 + (e1 e : ℂ) • (uEl ρ * E₀)) * ((e : ℂ) • (uEl ρ * Zof ρ (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).2
        (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).1 E₀))‖ ≤ n.fld.z1)
    (hW : ∀ e ∈ Icc (n.a : ℝ) n.b, WideAt (XPoly n.K' (blockCo n.J n.M) Mat n.a n.b) (chebPoly n.K cx n.a n.b) (Icc (n.a : ℝ) n.b)
      n.J n.M n.M₂ n.Zwide e)
    -- the second derivative (the program's `C`, nk_box.py:134 `curvature`)
    (hcurv : ∀ e ∈ Icc (n.a : ℝ) n.b, ∀ x ∈ closedBall (chebPoly n.K cx n.a n.b e) (n.r : ℝ),
      ‖XPoly n.K' (blockCo n.J n.M) Mat n.a n.b e ∘L (dFodd (fun e => parityPres e) e x -
        dFodd (fun e => parityPres e) e (chebPoly n.K cx n.a n.b e))‖ ≤ (n.C : ℝ) * ‖x - chebPoly n.K cx n.a n.b e‖)
    (hAf : 1 / Real.sqrt (1 + (n.fld.wlow : ℝ) ^ 2) + (n.ef : ℝ) ≤ n.ell.XA) :
    BoxConcl ρ n cx := by
  have hab' : (n.a : ℝ) < n.b := by exact_mod_cast hn.hab
  have hρn : (n.rho : ℝ) = ρ := hn.hρ
  have hvr : (1 : ℝ) < n.vr := by exact_mod_cast hn.hvr
  have hc0 : (0 : ℝ) < n.c₀ := by exact_mod_cast hn.hc0
  have hcos := cos_of_check hn.hcos
  have hcosR := cos_of_check hn.hcosR
  have hc0R : (0 : ℝ) < n.c₀R := by exact_mod_cast hn.hc0R
  have hrefX : ∀ e ∈ Icc (n.a : ℝ) n.b, ∀ v : EOdd ρ, XPoly n.K' (blockCo n.J n.M) Mat n.a n.b e (reflOdd v) =
      reflOdd (XPoly n.K' (blockCo n.J n.M) Mat n.a n.b e v) := fun e _ v =>
    XPoly_refl (blockCo_refl _ _) (blockCo_odd _ _) hMrefl _ _ e v
  have hrefx : ∀ e ∈ Icc (n.a : ℝ) n.b, reflOdd (chebPoly n.K cx n.a n.b e) = chebPoly n.K cx n.a n.b e :=
    fun e _ => reflOdd_chebPoly _ _ hreal _ _ _
  have hXO : ∀ w ∈ Ell (n.vr : ℝ), ‖XhP (ρ := ρ) n.K' (blockCo n.J n.M) Mat w‖ ≤ n.ell.XO := fun w hw =>
    (XhP_norm_le _ _ _ _).trans <| (XhPoly_norm_le hvr hn.hK' (blockCo_odd n.J n.M) hnM hw).trans hn.hXO
  have hXd : DifferentiableOn ℂ (XhP (ρ := ρ) n.K' (blockCo n.J n.M) Mat) (Ell (n.vr : ℝ)) :=
    (XhP_differentiable _ _ _).differentiableOn
  have hXhX : ∀ x : ℝ, |x| ≤ 1 → ∀ w : EOdd ρ, XhP n.K' (blockCo n.J n.M) Mat (x : ℂ) (w : XP ρ) =
      ((XPoly n.K' (blockCo n.J n.M) Mat n.a n.b (n.c + n.h * x) w : EOdd ρ) : XP ρ) := fun x _ w =>
    XhP_real hab' n.K' (blockCo n.J n.M) Mat x w
  have hnum1 : ∀ e ∈ Ue (n.vr : ℝ) n.c n.h, ∃ (Y : S ρ) (ω : ℂ),
      chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e = (Y, ω) ∧
      ‖cOf ρ (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.cb ∧
      ‖Wof ρ Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.Wb ∧
      ‖Gof ρ ω Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.Gb ∧
      ‖Y1c e Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.y1b ∧
      ‖Z1c e ω Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.z1b ∧
      ‖R1c e ω Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.r1b ∧
      ‖Bop ρ 0 ω‖ ≤ n.ell.kB / ρ ∧ ‖HopT ρ n.N₀ e‖ ≤ n.ell.gH ∧ ‖AopC ρ e ω‖ ≤ n.ell.A := by
    intro e he
    obtain ⟨Y, ω, h1, h2, h3, h4, h5, h6, h7, h8, h9, h10, -, -, -, -⟩ := hnum e he
    exact ⟨Y, ω, h1, h2, h3, h4, h5, h6, h7, h8, h9, h10⟩
  have hnumW1 : ∀ e ∈ Ue (n.vr : ℝ) n.c n.h, ∃ (Y : S ρ) (ω : ℂ),
      chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e = (Y, ω) ∧
      ‖cOf ρ (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.cb ∧
      ‖Wof ρ Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.Wb ∧
      ‖Gof ρ ω Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.Gb ∧
      ‖Z1c e ω Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.z1b ∧
      ‖R1c e ω Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.r1b ∧
      ‖Bop ρ 0 ω‖ ≤ n.ell.kB / ρ ∧ ‖HopT ρ n.N₀ e‖ ≤ n.ell.gH ∧ ‖AopC ρ e ω‖ ≤ n.ell.A ∧ ‖AderC ρ e ω‖ ≤ n.ell.Ad ∧
      ‖Bder ρ ω (Wof ρ Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e)))‖ ≤ n.ell.bW := by
    intro e he
    obtain ⟨Y, ω, h1, h2, h3, h4, h5, h6, h7, h8, h9, h10, h11, h12, -, -⟩ := hnum e he
    exact ⟨Y, ω, h1, h2, h3, h4, h6, h7, h8, h9, h10, h11, h12⟩
  have hnumF1 : ∀ e ∈ Ue (n.vr : ℝ) n.c n.h, ∃ (Y : S ρ) (ω : ℂ),
      chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e = (Y, ω) ∧ ‖Y‖ ≤ n.ell.Yb ∧
      ‖Gof ρ ω Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.Gb ∧
      ‖AopC ρ e ω‖ ≤ n.ell.A ∧ Alg.coef ((0 : ℕ), (1 : ℤ)) Y + Alg.coef ((0 : ℕ), (-1 : ℤ)) Y = 0 := by
    intro e he
    obtain ⟨Y, ω, h1, h2, h3, h4, h5, h6, h7, h8, h9, h10, h11, h12, h13, h14⟩ := hnum e he
    exact ⟨Y, ω, h1, h13, h4, h10, h14⟩
  have hZn' : ((n.near.m : ℝ) + n.near.τ + n.near.ε) / n.c₀ + n.near.ε + n.near.τ ≤ n.near.Z := by exact_mod_cast hn.hZn
  have hZw' : ((n.omc.m : ℝ) + n.omc.τ + n.omc.ε) / n.c₀ + n.omc.ε + n.omc.τ ≤ n.omc.Z := by exact_mod_cast hn.hZw
  have hRr' : ((n.resc.m : ℝ) + n.resc.τ + n.resc.ε) / n.c₀R + n.resc.ε + n.resc.τ ≤ n.R := by exact_mod_cast hn.hRr
  have hh0 : 0 < n.h := by unfold BoxNumbers.h; linarith
  have hwlow : ∀ x : ℝ, |x| ≤ 1 → ∀ (Y : S ρ) (ω : ℝ), thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ) = (Y, (ω : ℂ)) →
      (n.fld.wlow : ℝ) ≤ |ω| := by
    intro x hx Y ω hY
    have hmem : n.c + n.h * x ∈ Icc (n.a : ℝ) n.b := by
      have := abs_le.1 hx
      unfold BoxNumbers.c BoxNumbers.h
      constructor <;> nlinarith [this.1, this.2]
    have h1 := floor_le n.om cx homegas hab' hmem
    rw [hn.hlen] at h1
    rw [omegaR_apply, hY] at h1
    simp only [Complex.ofReal_re] at h1
    have hw0 : (n.fld.wlow : ℝ) ≤ (floor n.om : ℝ) := by exact_mod_cast hn.hwlow
    exact hw0.trans h1
  have hmem : ∀ x : ℝ, |x| ≤ 1 → n.c + n.h * x ∈ Icc (n.a : ℝ) n.b := fun x hx => by
    have := abs_le.1 hx
    unfold BoxNumbers.c BoxNumbers.h
    constructor <;> nlinarith [this.1, this.2]
  have hXA : ∀ x : ℝ, |x| ≤ 1 → ∀ (Y : S ρ) (ω : ℝ), thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ) = (Y, (ω : ℂ)) →
      ∀ f : S ρ, ‖XhP n.K' (blockCo n.J n.M) Mat (x : ℂ) ((thetaX ρ).symm (Aop ρ 0 (n.c + n.h * x) (ω : ℂ) f, 0))‖ ≤ n.ell.XA * ‖f‖ := by
    intro x hx Y ω hY f
    have hw := hwlow x hx Y ω hY
    have hw0 : (0 : ℝ) < n.fld.wlow := by exact_mod_cast hn.hwlow0
    have hωne : ω ≠ 0 := fun h => by rw [h, abs_zero] at hw; linarith
    have hex := hmem x hx
    have h1e : 1 / Real.sqrt (1 + (n.fld.wlow : ℝ) ^ 2) + (n.c + n.h * x) ≤ (n.ell.XA : ℝ) := by
      have := hex.2.trans hn.hef; linarith
    exact hXA_odd hn.hK' (blockCo_odd n.J n.M) Mat (x : ℂ) (le_trans (by exact_mod_cast hn.ha) hex.1) hωne hw0 hw h1e (hXAcol x hx Y ω hY) f
  have hXAd : ∀ x : ℝ, |x| ≤ 1 → ∀ (Y : S ρ) (ω : ℝ), thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ) = (Y, (ω : ℂ)) →
      ∀ f : S ρ, ‖XhP n.K' (blockCo n.J n.M) Mat (x : ℂ) ((thetaX ρ).symm (Ader ρ (n.c + n.h * x) (ω : ℂ) f, 0))‖ ≤ n.ell.XAd * ‖f‖ := by
    intro x hx Y ω hY f
    have hw := hwlow x hx Y ω hY
    have hw0 : (0 : ℝ) < n.fld.wlow := by exact_mod_cast hn.hwlow0
    have hωne : ω ≠ 0 := fun h => by rw [h, abs_zero] at hw; linarith
    have hex := hmem x hx
    have h1e : 1 / Real.sqrt (1 + (n.fld.wlow : ℝ) ^ 2) + (n.c + n.h * x) ≤ (n.ell.XA : ℝ) := by
      have := hex.2.trans hn.hef; linarith
    have hXAd' : (n.ell.XA : ℝ) / |ω| ≤ n.ell.XAd := by
      have h0 : (0 : ℝ) ≤ n.ell.XA := by exact_mod_cast hn.hXA0
      exact (div_le_div_of_nonneg_left h0 hw0 hw).trans (by exact_mod_cast hn.hXAdw)
    exact hXAd_odd hn.hK' (blockCo_odd n.J n.M) Mat (x : ℂ) (le_trans (by exact_mod_cast hn.ha) hex.1) hωne hw0 hw h1e hXAd'
      (hXAcol x hx Y ω hY) f
  have hZc := contr_box (ρ := ρ) (a := n.a) (b := n.b) (c := n.c) (h := n.h) (J := n.J) (M := n.M) (M₂ := n.M₂) hn.hM₂ hab' rfl rfl
    (N₀ := n.N₀) (x₀C := chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b) (E₁ := E₁) (ε₁ := n.eps1)
    (q := n.fld.qt) (R' := n.R') hvr hC hXd hXO (by exact_mod_cast hn.hXO0) hnum1 hnumW1 hn.hq (XPoly n.K' (blockCo n.J n.M) Mat n.a n.b)
    (chebPoly n.K cx n.a n.b) (Icc (n.a : ℝ) n.b) rfl hXhX (by exact_mod_cast hn.hXA0) (by exact_mod_cast hn.hXAd0) hXA hXAd (by exact_mod_cast hn.hqt) rfl (by exact_mod_cast hn.hx') hflds hfldsW
    (N := n.N) (d := n.d) (by have := hn.hN2; omega) hn.hN1000 hn.hcos.2.1 hn.hd1 hwlow
    (fun p hp hpJ x hx => hn.hτn x hx p.1 hpJ) (fun x hx ω hω => hn.hτw x hx ω hω) hnode hnodeW hc0 hcos hn.hεn hn.hεw hZn' hZw' (by exact_mod_cast hn.hqq)
    hF (fun e he => ⟨le_trans (by exact_mod_cast hn.ha) he.1, he.2.trans hn.hef⟩) hW hrefX hrefx hn.hZ
  have hres : ∀ e ∈ Icc (n.a : ℝ) n.b, ‖XPoly n.K' (blockCo n.J n.M) Mat n.a n.b e
      (Fodd ρ e (parityPres e) (chebPoly n.K cx n.a n.b e))‖ ≤ (n.R : ℝ) := by
    intro e he
    have hs := abs_sOf_le hab' he
    have h1 := res_col (ρ := ρ) (N₀ := n.N₀) (x₀ := chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b) (E₁ := E₁)
      (ε₁ := n.eps1) (q := n.fld.qt) (R' := n.R') (ϱ := n.vr) (c := n.c) (h := n.h) hvr hh0 hC hXd hXO (by exact_mod_cast hn.hXO0)
      hnumF1 (XPoly n.K' (blockCo n.J n.M) Mat n.a n.b) (chebPoly n.K cx n.a n.b) (Icc (n.a : ℝ) n.b) hXhX
      (by exact_mod_cast hn.hXA0) hXA (by exact_mod_cast hn.hqt) rfl (by exact_mod_cast hn.hx') hflds
      (τbar := n.resc.τ) (mbar := n.resc.m) (c₀ := n.c₀R) (εb := n.resc.ε) (N := n.N) (d := n.dR) (by have := hn.hN2; omega) hn.hN1000
      hn.hcosR.2.1 hn.hd1R (fun x hx => hn.hτr x hx) hnodeR hc0R hcosR hn.hεr hs
    have hce : n.c + n.h * sOf (n.a : ℝ) n.b e = e := e_of_s hab' e
    rw [hce] at h1
    exact h1.trans hRr'
  have hnodes : ∀ i < n.N, NodeNums (Icc (n.a : ℝ) n.b) (chebPoly n.K cx n.a n.b)
      (((n.a : ℝ) + n.b) / 2 + ((n.b : ℝ) - n.a) / 2 * rnode n.N i)
      (((n.b : ℝ) - n.a) / 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) (n.y1.getD i 0) (n.w1.getD i 0) := by
    intro i hi
    obtain ⟨E₁', hE⟩ := hnodesB i hi
    obtain ⟨h1, h2, h3, h4, h5, h6, h7, h8, h9, h10, h11, h12, h13, h14, h15, h16, h17⟩ := hn.hrows i hi
    refine nodeNums_of_bd (ρq := n.rho) hn.ha h15 h16 h17 hρn.symm ?_ h1 h2 h3 h4 h5 h6 h7 h8 h9 h10 h11 h12 h13 h14 hE
    have hek := omegaR_chebPoly (ρ := ρ) n.K cx n.a n.b (((n.a : ℝ) + n.b) / 2 + ((n.b : ℝ) - n.a) / 2 * rnode n.N i)
    rw [DSS.NKBoxCover.sOf_node hab'] at hek
    rw [← omegaR_apply, hek]
    rw [show (∑ k ∈ Finset.range n.K, ((Polynomial.Chebyshev.T ℝ (k : ℤ)).eval (rnode n.N i)) * (n.om.getD k 0 : ℚ) : ℝ) =
      ∑ k ∈ Finset.range n.K, ((Polynomial.Chebyshev.T ℝ (k : ℤ)).eval (rnode n.N i)) * (n.om.getD k 0 : ℚ) from rfl]
    push_cast
    refine Finset.sum_congr rfl fun k hk => ?_
    rw [← Complex.coe_smul, homegas k (by rw [hn.hlen]; exact Finset.mem_range.1 hk)]
    simp
  have hmin : ∀ i < n.N, ∀ k : ℕ, 0 ≤ min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) := fun i hi k =>
    le_min (by norm_num) (mul_nonneg (by positivity) (mul_nonneg (gapAt_pos hn.hN2 (fun j hj => rnode_strictAnti hn.hN2 hn.hN1000 hj) hi).le
      (by have : (0 : ℝ) < n.eta := by exact_mod_cast hn.hη
          linarith)))
  have hbox : BoxHypL (Icc (n.a : ℝ) n.b) (chebPoly n.K cx n.a n.b) (XPoly n.K' (blockCo n.J n.M) Mat n.a n.b) (n.R : ℝ) n.Z n.C n.r := by
    exact boxHypL_of_nodes (R' := (n.R' : ℝ)) hab' (by exact_mod_cast hn.ha) (by exact_mod_cast hn.hb) hn.hN2 hn.hN1000
      (by exact_mod_cast hn.hη) cx (fun k => blockOp (dl k) (blockCo n.J n.M) (Mat k)) (by exact_mod_cast hn.hRR)
      (fun i => (n.y1.getD i 0 : ℝ)) (fun i => (n.w1.getD i 0 : ℝ)) hnodes
      (fun i hi => (add_le_add (Finset.sum_le_sum fun k hk =>
        mul_le_mul_of_nonneg_right (hynorm k (Finset.mem_range.1 hk)) (hmin i hi k)) le_rfl).trans (hy i hi))
      (fun i hi => (add_le_add (Finset.sum_le_sum fun k hk =>
        mul_le_mul_of_nonneg_right (hwnorm k (Finset.mem_range.1 hk)) (hmin i hi k)) le_rfl).trans (hw i hi))
      (fun e _ => idfin_XPoly hn.hK' (blockCo n.J n.M) Mat _ _ e) hres hZc hcurv
  have hc : Closes (n.R : ℝ) n.Z n.C n.r := (Nums.check_iff ⟨n.R, n.Z, n.C, n.r⟩).1 hn.hclose
  have hgap := gap_of_floor n.om cx homegas hab' hn.hr1 hn.hfloor
  rw [hn.hlen] at hgap
  obtain ⟨z, hzc, hz, hs⟩ := boxHypL_branch_smooth hbox hc (continuous_chebPoly _ _ _ _).continuousOn
    (continuous_chebPoly _ _ _ _).continuousOn (fun e _ => reflOdd_chebPoly _ _ hreal _ _ _) hgap
  exact ⟨z, hzc, hz, hs⟩

-- END GENERATED

end Copies

end DSS.NKHypParity
