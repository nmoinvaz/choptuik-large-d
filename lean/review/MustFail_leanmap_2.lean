import DSS.NKFinal
import DSS.NKCertLocal
import DSS.NKLemma1

/-!
#1329 (leanmap, proof/FORMAL.md rows 61 to 63): for every theorem of `DSS/NKMap.lean`, `DSS/NKVolterra.lean`, `DSS/NKFixed.lean`, a copy `wrong_<name>` whose
conclusion `P` is replaced by `¬ P`, under the proof script of the true theorem. This file must NOT compile.
From `lean/`:

    lake env lean review/MustFail_leanmap_2.lean     -- exit 1, with 96 errors

Made by `review/make_mustfail_leanmap.py` from the sources.
-/

-- NKMap
set_option linter.unusedSectionVars false
namespace DSS.NKAlgebra
open Complex Filter Topology Asymptotics
section Ops
variable (ρ : ℝ) (k : ℕ) [Fact (0 < ρ)]
theorem wrong_wt_succ (j : ℕ) (μ : ℤ) : ¬ (wt ρ k (j + 1, μ) = ρ * wt ρ k (j, μ)) := by
  simp only [wt_apply, pow_succ]; ring
theorem wrong_wt_pred (j : ℕ) (μ : ℤ) : ¬ (wt ρ k (j, μ) = ρ * wt ρ k (j - 1, μ) ∨ j = 0) := by
  rcases j with _ | j
  · right; rfl
  · left; simp [wt_succ]
theorem wrong_tI_bound : ¬ (∀ p, ‖tI p‖ * wt ρ k ((fun p : Idx => (p.1 + 1, p.2)) p) ≤ ρ * wt ρ k p) := fun p => by
  have hρ := Fact.out (p := 0 < ρ)
  have hp := Weight.pos (w := wt ρ k) p
  have h1 : ‖tI p‖ ≤ 1 := by
    have : ((p.1 : ℝ) + 1) ≥ 1 := by linarith [(Nat.cast_nonneg p.1 : (0 : ℝ) ≤ p.1)]
    unfold tI
    rw [norm_div, norm_one, one_div]
    have e : ‖(p.1 : ℂ) + 1‖ = (p.1 : ℝ) + 1 := by
      have : ((p.1 : ℂ) + 1) = (((p.1 : ℝ) + 1 : ℝ) : ℂ) := by push_cast; ring
      rw [this, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg (by positivity)]
    rw [e]; exact inv_le_one_of_one_le₀ this
  show ‖tI p‖ * wt ρ k (p.1 + 1, p.2) ≤ ρ * wt ρ k p
  rw [wt_succ]
  nlinarith [mul_le_mul_of_nonneg_right h1 (mul_pos hρ hp).le]
theorem wrong_tS_bound : ¬ (∀ p, ‖tS p‖ * wt ρ k ((fun p : Idx => (p.1 - 1, p.2)) p) ≤ 1 / ρ * wt ρ k p) := fun p => by
  have hρ := Fact.out (p := 0 < ρ)
  have hp := Weight.pos (w := wt ρ k) p
  show ‖tS p‖ * wt ρ k (p.1 - 1, p.2) ≤ 1 / ρ * wt ρ k p
  by_cases h0 : p.1 = 0
  · simp only [tS, h0, ite_true, norm_zero, zero_mul]; positivity
  · have h := (wt_pred ρ k p.1 p.2).resolve_right h0
    simp only [tS, h0, ite_false, norm_one, one_mul]
    have : wt ρ k p = ρ * wt ρ k (p.1 - 1, p.2) := h
    rw [this, one_div, inv_mul_cancel_left₀ hρ.ne']
theorem wrong_coef_integ (f : Sp ρ k) (j : ℕ) (μ : ℤ) : ¬ (Alg.coef (j + 1, μ) (integ ρ k f) = 1 / ((j : ℂ) + 1) * Alg.coef (j, μ) f) :=
  Alg.coef_opA_of_unique (fun p => (p.1 + 1, p.2)) tI _ (j, μ)
    (fun p' h _ => by simpa [Prod.ext_iff] using h) f
theorem wrong_coef_integ_zero (f : Sp ρ k) (μ : ℤ) : ¬ (Alg.coef (0, μ) (integ ρ k f) = 0) :=
  Alg.coef_opA_of_zero (fun p => (p.1 + 1, p.2)) tI _ (0, μ)
    (fun p h => by simp [Prod.ext_iff] at h) f
theorem wrong_coef_shiftDown (f : Sp ρ k) (j : ℕ) (μ : ℤ) : ¬ (Alg.coef (j, μ) (shiftDown ρ k f) = Alg.coef (j + 1, μ) f) := by
  have := Alg.coef_opA_of_unique (fun p : Idx => (p.1 - 1, p.2)) tS (tS_bound ρ k) (j + 1, μ)
    (fun p' h hne => by
      simp only [Prod.ext_iff] at h ⊢
      refine ⟨?_, h.2⟩
      by_cases h0 : p'.1 = 0
      · exact absurd (by simp [tS, h0]) hne
      · omega) f
  unfold shiftDown
  simpa [tS] using this
theorem wrong_aA_nonneg : ¬ (∀ p, 0 ≤ aA p) := fun p => by unfold aA; positivity
theorem wrong_aB_nonneg : ¬ (∀ p, 0 ≤ aB p) := fun p => by unfold aB; positivity
theorem wrong_nuB_apply (e : ℝ) (p : Idx) : ¬ (nuB e p = (((1 / (2 * (p.1 : ℝ) + 1) + e : ℝ)) : ℂ)) := rfl
theorem wrong_coef_Aop (e : ℝ) (ω : ℂ) (hω : ω.re ≠ 0) (f : Sp ρ k) (j : ℕ) (μ : ℤ) : ¬ (Alg.coef (j, μ) (Aop ρ k e ω f) =
      (1 + e * (2 * j + 1)) / ((2 * j + 1 : ℂ) + I * μ * ω) * Alg.coef (j, μ) f) := by
  unfold Aop
  rw [coef_diagA]
  congr 1
  rw [BoundedContinuousFunction.coe_mul, Pi.mul_apply, nuB_apply, rr_apply aA aA_nonneg ω hω]
  unfold rrf aA
  have hj : (0 : ℝ) < 2 * (j : ℝ) + 1 := by positivity
  push_cast
  have hj' : (2 * (j : ℂ) + 1) ≠ 0 := by exact_mod_cast hj.ne'
  by_cases hd : (2 * (j : ℂ) + 1 + I * (μ : ℂ) * ω) = 0
  · simp [hd]
  · field_simp
theorem wrong_coef_Bop (ω : ℂ) (hω : ω.re ≠ 0) (f : Sp ρ k) (j : ℕ) (μ : ℤ) : ¬ (Alg.coef (j, μ) (Bop ρ k ω f) =
      (2 * (j + 1 : ℂ)) / ((2 * (j + 1) : ℂ) + I * μ * ω) * Alg.coef (j + 1, μ) f) := by
  unfold Bop
  rw [ContinuousLinearMap.comp_apply, coef_shiftDown, coef_diagA, rr_apply aB aB_nonneg ω hω]
  unfold rrf aB
  push_cast
  ring_nf
theorem wrong_coef_Hop (e : ℝ) (he : 0 ≤ e ∧ e < 1) (f : Sp ρ k) (j : ℕ) (μ : ℤ) : ¬ (Alg.coef (j, μ) (Hop ρ k e f) = (1 / (1 + (e1 e : ℂ) * (2 * j + 2))) * Alg.coef (j, μ) f) := by
  unfold Hop
  rw [coef_diagA]
  congr 1
  simp only [hBdd, he, and_self, dite_true, BoundedContinuousFunction.coe_ofNormedAddCommGroupDiscrete]
  push_cast; rfl
theorem wrong_norm_Hop_le (e : ℝ) : ¬ (‖Hop ρ k e‖ ≤ 1) := by
  have : ‖hBdd e‖ ≤ 1 := by
    unfold hBdd
    split_ifs with h
    · exact BoundedContinuousFunction.norm_ofNormedAddCommGroup_le _ zero_le_one _
    · simp
  exact (norm_diagA_le _).trans this
theorem wrong_norm_integ_le : ¬ (‖integ ρ k‖ ≤ ρ) := Alg.opNorm_opA_le _ _ _
theorem wrong_norm_shiftDown_le : ¬ (‖shiftDown ρ k‖ ≤ 1 / ρ) := Alg.opNorm_opA_le _ _ _
theorem wrong_norm_rrf_le_one {a : Idx → ℝ} (ha : ∀ p, 0 ≤ a p) (ω : ℝ) (p : Idx) : ¬ (‖rrf a ω p‖ ≤ 1) := by
  unfold rrf
  by_cases h0 : (a p : ℂ) + I * (p.2 : ℂ) * (ω : ℂ) = 0
  · rw [h0]; simp
  · rw [norm_div, div_le_one (norm_pos_iff.2 h0), Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg (ha p)]
    have := Complex.abs_re_le_norm ((a p : ℂ) + I * (p.2 : ℂ) * (ω : ℂ))
    rw [den_re] at this
    simpa [abs_of_nonneg (ha p)] using this
theorem wrong_norm_rr_le_one {a : Idx → ℝ} (ha : ∀ p, 0 ≤ a p) {ω : ℝ} (hω : ω ≠ 0) : ¬ (‖rr a (ω : ℂ)‖ ≤ 1) := by
  refine (BoundedContinuousFunction.norm_le zero_le_one).2 fun p => ?_
  rw [rr_apply a ha (ω : ℂ) (by simpa using hω)]
  exact norm_rrf_le_one ha ω p
theorem wrong_norm_nuB_le (e : ℝ) : ¬ (‖nuB e‖ ≤ 1 + |e|) :=
  (BoundedContinuousFunction.norm_le (by positivity)).2 fun p => by
    rw [nuB_apply, Complex.norm_real, Real.norm_eq_abs]
    have h1 : 0 < 2 * (p.1 : ℝ) + 1 := by positivity
    have h2 : 1 / (2 * (p.1 : ℝ) + 1) ≤ 1 := by
      rw [div_le_one h1]; linarith [(Nat.cast_nonneg p.1 : (0 : ℝ) ≤ p.1)]
    have h3 : 0 ≤ 1 / (2 * (p.1 : ℝ) + 1) := by positivity
    calc |1 / (2 * (p.1 : ℝ) + 1) + e| ≤ |1 / (2 * (p.1 : ℝ) + 1)| + |e| := abs_add_le _ _
      _ ≤ 1 + |e| := by rw [abs_of_nonneg h3]; linarith
theorem wrong_norm_Aop_real_le {e : ℝ} (he : 0 ≤ e) {ω : ℝ} (hω : ω ≠ 0) : ¬ (‖Aop ρ 0 e (ω : ℂ)‖ ≤ 1 + e) := by
  unfold Aop
  refine (norm_diagA_le _).trans ?_
  calc ‖nuB e * rr aA (ω : ℂ)‖ ≤ ‖nuB e‖ * ‖rr aA (ω : ℂ)‖ := norm_mul_le _ _
    _ ≤ (1 + |e|) * 1 := by
        exact mul_le_mul (norm_nuB_le e) (norm_rr_le_one aA_nonneg hω) (norm_nonneg _) (by positivity)
    _ = 1 + e := by rw [abs_of_nonneg he]; ring
theorem wrong_norm_Bop_real_le {ω : ℝ} (hω : ω ≠ 0) : ¬ (‖Bop ρ k (ω : ℂ)‖ ≤ 1 / ρ) := by
  have hρ := Fact.out (p := 0 < ρ)
  unfold Bop
  calc ‖(shiftDown ρ k).comp (diagA (rr aB (ω : ℂ)))‖ ≤ ‖shiftDown ρ k‖ * ‖diagA (rr aB (ω : ℂ))‖ :=
        ContinuousLinearMap.opNorm_comp_le _ _
    _ ≤ 1 / ρ * 1 := mul_le_mul (norm_shiftDown_le ρ k) ((norm_diagA_le _).trans (norm_rr_le_one aB_nonneg hω))
        (norm_nonneg _) (by positivity)
    _ = 1 / ρ := mul_one _
theorem wrong_hasDerivAt_Aop (e : ℝ) (ω : ℂ) (hω : ω.re ≠ 0) : ¬ (HasDerivAt (fun ω => Aop ρ k e ω) (diagA (nuB e * (-(gg aA ω * rr aA ω)))) ω) := by
  have h1 := HasDerivAt.const_mul (nuB e) (hasDerivAt_rr aA aA_nonneg ω hω)
  exact HasFDerivAt.comp_hasDerivAt ω (l := (diagCLM (w := wt ρ k))) (f := fun ω => nuB e * rr aA ω)
    (diagCLM (w := wt ρ k)).hasFDerivAt h1
theorem wrong_hasDerivAt_Bop (ω : ℂ) (hω : ω.re ≠ 0) : ¬ (HasDerivAt (fun ω => Bop ρ k ω) ((shiftDown ρ k).comp (diagA (-(gg aB ω * rr aB ω)))) ω) := by
  have h1 := hasDerivAt_rr aB aB_nonneg ω hω
  have h2 := HasFDerivAt.comp_hasDerivAt ω (l := (diagCLM (w := wt ρ k))) (f := fun ω => rr aB ω)
    (diagCLM (w := wt ρ k)).hasFDerivAt h1
  exact HasFDerivAt.comp_hasDerivAt ω (f := fun ω => (diagCLM (w := wt ρ k)) (rr aB ω))
    ((ContinuousLinearMap.compL ℂ (Sp ρ k) (Sp ρ k) (Sp ρ k)) (shiftDown ρ k)).hasFDerivAt h2
end Ops
section Field
variable (ρ : ℝ) [Fact (0 < ρ)]
theorem wrong_Efix_eq_choose (e : ℝ) (ω : ℂ) (Y : S ρ) (h : ∃! E, E = Phi ρ e ω Y E) : ¬ (Efix ρ e ω Y = h.choose) := by
  simp only [Efix, h, ↓reduceDIte]
theorem wrong_Efix_spec (e : ℝ) (ω : ℂ) (Y : S ρ) (h : ∃! E, E = Phi ρ e ω Y E) : ¬ (Efix ρ e ω Y = Phi ρ e ω Y (Efix ρ e ω Y)) := by
  rw [Efix_eq_choose ρ e ω Y h]
  exact h.choose_spec.1
theorem wrong_Efix_eq (e : ℝ) (ω : ℂ) (Y E : S ρ) (h : ∃! E, E = Phi ρ e ω Y E) (hE : E = Phi ρ e ω Y E) : ¬ (Efix ρ e ω Y = E) := by
  rw [Efix_eq_choose ρ e ω Y h]
  exact (h.choose_spec.2 E hE).symm
theorem wrong_Hop_zero (k : ℕ) : ¬ (Hop ρ k 0 = 1) := by
  refine ContinuousLinearMap.ext fun f => Alg.ext_coef fun ⟨j, μ⟩ => ?_
  rw [coef_Hop ρ k 0 ⟨le_rfl, zero_lt_one⟩]
  simp [e1]
theorem wrong_Phi_zero (ω : ℂ) (Y E : S ρ) : ¬ (Phi ρ 0 ω Y E = (1 / 2 : ℂ) • (Y * Y)) := by
  simp [Phi, Pof, Hop_zero, e1]
theorem wrong_existsUnique_zero (ω : ℂ) (Y : S ρ) : ¬ (∃! E, E = Phi ρ 0 ω Y E) :=
  ⟨(1 / 2 : ℂ) • (Y * Y), (Phi_zero ρ ω Y _).symm, fun E hE => hE.trans (Phi_zero ρ ω Y E)⟩
theorem wrong_Efix_zero (ω : ℂ) (Y : S ρ) : ¬ (Efix ρ 0 ω Y = (1 / 2 : ℂ) • (Y * Y)) :=
  Efix_eq ρ 0 ω Y _ (existsUnique_zero ρ ω Y) (Phi_zero ρ ω Y _).symm
theorem wrong_hasFDerivAt_Fgen (e : ℝ) (x : S ρ × ℂ) (hω : x.2.re ≠ 0) (E : S ρ × ℂ → S ρ)
    (dE : S ρ × ℂ →L[ℂ] S ρ) (hE : HasFDerivAt E dE x) : ¬ (∃ L : S ρ × ℂ →L[ℂ] S ρ × ℂ, HasFDerivAt (Fgen ρ e E) L x ∧ ∀ h, L h = dFgen ρ e x (E x) dE h) := by
  have hfst : HasFDerivAt (fun y : S ρ × ℂ => y.1) (ContinuousLinearMap.fst ℂ (S ρ) ℂ) x := hasFDerivAt_fst
  have hsnd : HasFDerivAt (fun y : S ρ × ℂ => y.2) (ContinuousLinearMap.snd ℂ (S ρ) ℂ) x := hasFDerivAt_snd
  have h1 := ((((1 / 2 : ℂ) • integ ρ 0 : S ρ →L[ℂ] S ρ)).hasFDerivAt (x := E x)).comp x hE
  have h2 := (hasFDerivAt_exp (𝕂 := ℂ) (x := ((1 / 2 : ℂ) • integ ρ 0 : S ρ →L[ℂ] S ρ) (E x))).comp x h1
  have hB := HasFDerivAt.comp (𝕜 := ℂ) (g := fun ω => Bop ρ 0 ω) x (hasDerivAt_Bop ρ 0 x.2 hω).hasFDerivAt hsnd
  have hA := HasFDerivAt.comp (𝕜 := ℂ) (g := fun ω => Aop ρ 0 e ω) x (hasDerivAt_Aop ρ 0 e x.2 hω).hasFDerivAt hsnd
  have hW := h2.mul hfst
  have hZ := hB.clm_apply hW
  have hG := h2.mul hZ
  have hAG := hA.clm_apply hG
  have hc1 := (Alg.coef (w := wt ρ 0) ((0 : ℕ), (1 : ℤ))).hasFDerivAt (x := x.1) |>.comp x hfst
  have hc2 := (Alg.coef (w := wt ρ 0) ((0 : ℕ), (-1 : ℤ))).hasFDerivAt (x := x.1) |>.comp x hfst
  have hF := (hfst.sub hAG).prodMk (hc1.add hc2)
  refine ⟨_, hF, fun h => ?_⟩
  simp only [dFgen, cOf, Wof, Zof, Gof, Bder, Ader]
  simp
  set c := NormedSpace.exp ((2⁻¹ : ℂ) • (integ ρ 0) (E x)) with hc
  rw [show x.1 * (c * integ ρ 0 (dE h)) = c * integ ρ 0 (dE h) * x.1 by ring,
    show Bop ρ 0 x.2 (c * x.1) * (c * integ ρ 0 (dE h)) = c * integ ρ 0 (dE h) * Bop ρ 0 x.2 (c * x.1) by ring]
  simp only [mul_add, mul_smul_comm, map_add, map_smul]
  module
theorem wrong_Fmap_zero : ¬ (Fmap ρ 0 = Fgen ρ 0 (fun y => (1 / 2 : ℂ) • (y.1 * y.1))) := by
  funext y
  simp [Fmap, Efix_zero]
theorem wrong_hasFDerivAt_Fmap_zero (x : S ρ × ℂ) (hω : x.2.re ≠ 0) : ¬ (∃ L : S ρ × ℂ →L[ℂ] S ρ × ℂ, HasFDerivAt (Fmap ρ 0) L x ∧
      ∀ h, L h = dFgen ρ 0 x ((1 / 2 : ℂ) • (x.1 * x.1)) (dEzero ρ x) h) := by
  have hfst : HasFDerivAt (fun y : S ρ × ℂ => y.1) (ContinuousLinearMap.fst ℂ (S ρ) ℂ) x := hasFDerivAt_fst
  have hE : HasFDerivAt (fun y : S ρ × ℂ => (1 / 2 : ℂ) • (y.1 * y.1)) (dEzero ρ x) x := by
    have := (hfst.mul hfst).const_smul (1 / 2 : ℂ)
    refine this.congr_fderiv (ContinuousLinearMap.ext fun h => ?_)
    simp [dEzero]
    module
  rw [Fmap_zero]
  exact hasFDerivAt_Fgen ρ 0 x hω _ _ hE
end Field
end DSS.NKAlgebra

-- NKVolterra
set_option linter.unusedSectionVars false
namespace DSS.NKAlgebra
open Complex
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_Van_zero_order (f : S ρ) : ¬ (Van 0 f) := fun j hj => absurd hj (Nat.not_lt_zero j)
theorem wrong_Van_add {n : ℕ} {f g : S ρ} (hf : Van n f) (hg : Van n g) : ¬ (Van n (f + g)) := fun j hj μ => by
  simp [hf j hj μ, hg j hj μ]
theorem wrong_Van_sub {n : ℕ} {f g : S ρ} (hf : Van n f) (hg : Van n g) : ¬ (Van n (f - g)) := fun j hj μ => by
  simp [hf j hj μ, hg j hj μ]
theorem wrong_Van_smul {n : ℕ} {f : S ρ} (c : ℂ) (hf : Van n f) : ¬ (Van n (c • f)) := fun j hj μ => by
  simp [hf j hj μ]
theorem wrong_Van_mono {n m : ℕ} {f : S ρ} (h : m ≤ n) (hf : Van n f) : ¬ (Van m f) := fun j hj μ => hf j (lt_of_lt_of_le hj h) μ
theorem wrong_van_closed (n : ℕ) : ¬ (IsClosed {f : S ρ | Van n f}) := by
  have : {f : S ρ | Van n f} = ⋂ (j : ℕ) (_ : j < n) (μ : ℤ), {f | Alg.coef (j, μ) f = 0} := by
    ext f; simp [Van]
  rw [this]
  exact isClosed_iInter fun j => isClosed_iInter fun _ => isClosed_iInter fun μ =>
    isClosed_eq (Alg.coef (j, μ)).continuous continuous_const
theorem wrong_tU_bound : ¬ (∀ p : Idx, ‖(1 : ℂ)‖ * wt ρ 0 ((fun p : Idx => (p.1 + 1, p.2)) p) ≤ ρ * wt ρ 0 p) := fun p => by
  simp only [norm_one, one_mul]; rw [wt_succ]
theorem wrong_uEl_mul (f : S ρ) : ¬ (uEl ρ * f = uMul f) := by
  refine Alg.induction_on (motive := fun f => uEl ρ * f = uMul f) ?_ f fun g => ?_
  · exact isClosed_eq (continuous_const.mul continuous_id) uMul.continuous
  · unfold uMul
    rw [Alg.opA_coe, uEl, ← UniformSpace.Completion.coe_mul]
    congr 1
    refine Fin1.induction_linear (motive := fun g => (Fin1.single ((1 : ℕ), (0 : ℤ)) (1 : ℂ) : Fin1 (wt ρ 0)) * g =
      Fin1.opL (fun p : Idx => (p.1 + 1, p.2)) (fun _ => (1 : ℂ)) g) g ?_ (fun a b ha hb => ?_) (fun p a => ?_)
    · simp
    · rw [mul_add, map_add, ha, hb]
    · rw [Fin1.single_mul_single, Fin1.opL_single]
      simp [add_comm]
      congr 1
      exact Prod.ext rfl (add_zero _)
theorem wrong_coef_uMul_succ (f : S ρ) (j : ℕ) (μ : ℤ) : ¬ (Alg.coef (j + 1, μ) (uMul f) = Alg.coef (j, μ) f) := by
  have := Alg.coef_opA_of_unique (fun p : Idx => (p.1 + 1, p.2)) (fun _ => (1 : ℂ)) tU_bound (j, μ)
    (fun p' h _ => by simpa [Prod.ext_iff] using h) f
  simpa [uMul] using this
theorem wrong_coef_uMul_zero (f : S ρ) (μ : ℤ) : ¬ (Alg.coef (0, μ) (uMul f) = 0) :=
  Alg.coef_opA_of_zero (fun p : Idx => (p.1 + 1, p.2)) (fun _ => (1 : ℂ)) tU_bound (0, μ)
    (fun p h => by simp [Prod.ext_iff] at h) f
theorem wrong_Van_uMul {n : ℕ} {f : S ρ} (hf : Van n f) : ¬ (Van (n + 1) (uMul f)) := fun j hj μ => by
  rcases j with _ | j
  · exact coef_uMul_zero f μ
  · rw [coef_uMul_succ]; exact hf j (by omega) μ
theorem wrong_Van_shiftDown {n : ℕ} {f : S ρ} (hf : Van (n + 1) f) : ¬ (Van n (DSS.NKAlgebra.shiftDown ρ 0 f)) := fun j hj μ => by
  rw [coef_shiftDown]; exact hf (j + 1) (by omega) μ
theorem wrong_Van_integ {n : ℕ} {f : S ρ} (hf : Van n f) : ¬ (Van (n + 1) (DSS.NKAlgebra.integ ρ 0 f)) := fun j hj μ => by
  rcases j with _ | j
  · exact coef_integ_zero ρ 0 f μ
  · rw [coef_integ]; simp [hf j (by omega) μ]
theorem wrong_Van_diagA {n : ℕ} {f : S ρ} (m : Bdd) (hf : Van n f) : ¬ (Van n (DSS.NKAlgebra.diagA m f)) := fun j hj μ => by
  rw [coef_diagA]; simp [hf j hj μ]
theorem wrong_Van_Bop {n : ℕ} {f : S ρ} (ω : ℂ) (hf : Van (n + 1) f) : ¬ (Van n (DSS.NKAlgebra.Bop ρ 0 ω f)) := fun j hj μ => by
  unfold DSS.NKAlgebra.Bop
  rw [ContinuousLinearMap.comp_apply, coef_shiftDown, coef_diagA]
  simp [hf (j + 1) (by omega) μ]
theorem wrong_Van_eq_mul {n : ℕ} {f : S ρ} (hf : Van n f) : ¬ (∃ h : S ρ, f = uEl ρ ^ n * h) := by
  induction n generalizing f with
  | zero => exact ⟨f, by simp⟩
  | succ n ih =>
    have h1 : f = uEl ρ * DSS.NKAlgebra.shiftDown ρ 0 f := by
      rw [uEl_mul]
      refine Alg.ext_coef fun ⟨j, μ⟩ => ?_
      rcases j with _ | j
      · rw [coef_uMul_zero]; exact (hf 0 (by omega) μ)
      · rw [coef_uMul_succ, coef_shiftDown]
    obtain ⟨h, hh⟩ := ih hf.shiftDown
    exact ⟨h, by rw [h1, hh, pow_succ]; ring⟩
theorem wrong_van_pow_mul (n : ℕ) (h : S ρ) : ¬ (Van n (uEl ρ ^ n * h)) := by
  induction n generalizing h with
  | zero => exact Van.zero_order _
  | succ n ih =>
    have : uEl ρ ^ (n + 1) * h = uMul (uEl ρ ^ n * h) := by rw [← uEl_mul]; ring
    rw [this]
    exact (ih h).uMul
theorem wrong_Van_mul {n : ℕ} {f : S ρ} (g : S ρ) (hf : Van n f) : ¬ (Van n (g * f)) := by
  obtain ⟨h, rfl⟩ := hf.eq_mul
  have : g * (uEl ρ ^ n * h) = uEl ρ ^ n * (g * h) := by ring
  rw [this]; exact van_pow_mul n _
theorem wrong_Van_uEl_mul {n : ℕ} {f : S ρ} (hf : Van n f) : ¬ (Van (n + 1) (uEl ρ * f)) := by
  rw [DSS.NKAlgebra.uEl_mul]; exact hf.uMul
theorem wrong_van_all {f : S ρ} (h : ∀ n, Van n f) : ¬ (f = 0) :=
  Alg.ext_coef fun ⟨j, μ⟩ => by simpa using h (j + 1) j (by omega) μ
theorem wrong_Van_exp_sub {n : ℕ} {a b : S ρ} (h : Van n (a - b)) : ¬ (Van n (NormedSpace.exp a - NormedSpace.exp b)) := by
  have hs := (NormedSpace.exp_series_hasSum_exp' (𝕂 := ℂ) a).sub (NormedSpace.exp_series_hasSum_exp' (𝕂 := ℂ) b)
  have hterm : ∀ N : ℕ, Van n (∑ i ∈ Finset.range N, ((i.factorial : ℂ)⁻¹ • a ^ i - (i.factorial : ℂ)⁻¹ • b ^ i)) := by
    intro N
    induction N with
    | zero => simp [Van]
    | succ N ih =>
      rw [Finset.sum_range_succ]
      refine ih.add ?_
      rw [← smul_sub]
      obtain ⟨q, hq⟩ := sub_dvd_pow_sub_pow a b N
      rw [hq]
      exact (h.mul q).smul _ |>.mono le_rfl |> fun h' => by simpa [mul_comm] using h'
  have hlim := hs.tendsto_sum_nat
  exact (van_closed (ρ := ρ) n).mem_of_tendsto hlim (Filter.Eventually.of_forall hterm)
theorem wrong_Van_Phi_sub (e : ℝ) (ω : ℂ) (Y : S ρ) {n : ℕ} {E E' : S ρ} (h : Van n (E - E')) : ¬ (Van (n + 1) (Phi ρ e ω Y E - Phi ρ e ω Y E')) := by
  have hI : Van (n + 1) ((1 / 2 : ℂ) • DSS.NKAlgebra.integ ρ 0 E - (1 / 2 : ℂ) • DSS.NKAlgebra.integ ρ 0 E') := by
    rw [← smul_sub, ← map_sub]; exact (h.integ).smul _
  have hc : Van (n + 1) (cOf ρ E - cOf ρ E') := Van.exp_sub hI
  have hW : Van (n + 1) (Wof ρ Y E - Wof ρ Y E') := by
    unfold Wof; rw [← sub_mul, mul_comm]; exact Van.mul Y hc
  have hZ : Van n (Zof ρ ω Y E - Zof ρ ω Y E') := by
    unfold Zof; rw [← map_sub]; exact Van.Bop ω hW
  have hZ2 : Van n (Zof ρ ω Y E * Zof ρ ω Y E - Zof ρ ω Y E' * Zof ρ ω Y E') := by
    have : Zof ρ ω Y E * Zof ρ ω Y E - Zof ρ ω Y E' * Zof ρ ω Y E' =
        (Zof ρ ω Y E + Zof ρ ω Y E') * (Zof ρ ω Y E - Zof ρ ω Y E') := by ring
    rw [this]; exact Van.mul _ hZ
  have hP : Van (n + 1) (Pof ρ e ω Y E - Pof ρ e ω Y E') := by
    have : Pof ρ e ω Y E - Pof ρ e ω Y E' = ((1 / 2 : ℂ) * e) • (uEl ρ * (Zof ρ ω Y E * Zof ρ ω Y E -
        Zof ρ ω Y E' * Zof ρ ω Y E')) := by
      unfold Pof; rw [mul_sub]; module
    rw [this]; exact (Van.uEl_mul hZ2).smul _
  have hQ : Van n (E * (Pof ρ e ω Y E - E) - E' * (Pof ρ e ω Y E' - E')) := by
    have : E * (Pof ρ e ω Y E - E) - E' * (Pof ρ e ω Y E' - E') =
        (Pof ρ e ω Y E - E - E') * (E - E') + E' * (Pof ρ e ω Y E - Pof ρ e ω Y E') := by ring
    rw [this]
    exact (Van.mul _ h).add ((Van.mul _ (hP.mono (Nat.le_succ n))))
  have hU : Van (n + 1) (uEl ρ * (E * (Pof ρ e ω Y E - E) - E' * (Pof ρ e ω Y E' - E'))) := Van.uEl_mul hQ
  have : Phi ρ e ω Y E - Phi ρ e ω Y E' = DSS.NKAlgebra.Hop ρ 0 e ((Pof ρ e ω Y E - Pof ρ e ω Y E') +
      (e1 e : ℂ) • (uEl ρ * (E * (Pof ρ e ω Y E - E) - E' * (Pof ρ e ω Y E' - E')))) := by
    unfold Phi; rw [← map_sub]; congr 1; simp only [mul_sub, smul_sub]; abel
  rw [this]
  exact Van.diagA _ (hP.add (hU.smul _))
theorem wrong_Phi_unique (e : ℝ) (ω : ℂ) (Y : S ρ) {E E' : S ρ} (h : E = Phi ρ e ω Y E) (h' : E' = Phi ρ e ω Y E') : ¬ (E = E') := by
  have : ∀ n, Van n (E - E') := by
    intro n
    induction n with
    | zero => exact Van.zero_order _
    | succ n ih => have := ih.Phi_sub e ω Y; rwa [← h, ← h'] at this
  exact sub_eq_zero.1 (van_all this)
theorem wrong_existsUnique_of_exists (e : ℝ) (ω : ℂ) (Y : S ρ) (h : ∃ E, E = Phi ρ e ω Y E) : ¬ (∃! E, E = Phi ρ e ω Y E) := by
  obtain ⟨E, hE⟩ := h
  exact ⟨E, hE, fun E' hE' => Phi_unique e ω Y hE' hE⟩
end DSS.NKAlgebra

-- NKFixed
namespace DSS.NKFixed
open Filter Topology Metric Asymptotics
variable {P : Type*} [NormedAddCommGroup P] [NormedSpace ℂ P]
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E] [CompleteSpace E]
theorem wrong_hasFDerivAt_fixedPoint {Φ : E × P → E} {D : E × P →L[ℂ] E} {E₀ : E} {x₀ : P} {Ef : P → E} {q : NNReal}
    {ε : ℝ} (hΦ : HasFDerivAt Φ D (E₀, x₀)) (hq : (q : ℝ) < 1) (hε : 0 < ε) (hx₀ : Ef x₀ = E₀)
    (hfix : ∀ᶠ y in 𝓝 x₀, Ef y = Φ (Ef y, y))
    (hlip : ∀ᶠ y in 𝓝 x₀, LipschitzOnWith q (fun e => Φ (e, y)) (closedBall E₀ ε))
    (hin : ∀ᶠ y in 𝓝 x₀, Ef y ∈ closedBall E₀ ε) : ¬ (∃ L : P →L[ℂ] E, HasFDerivAt Ef L x₀ ∧
      ∀ h, L h - D (L h, 0) = D (0, h)) := by
  set A : E →L[ℂ] E := D.comp (ContinuousLinearMap.inl ℂ E P) with hA
  set B : P →L[ℂ] E := D.comp (ContinuousLinearMap.inr ℂ E P) with hB
  have hΦ₀ : Φ (E₀, x₀) = E₀ := by rw [← hx₀]; exact (hfix.self_of_nhds).symm
  -- the partial derivative in `E` is a contraction
  have hAE : HasFDerivAt (fun e => Φ (e, x₀)) A E₀ := by
    have h1 : HasFDerivAt (fun e : E => (e, x₀)) (ContinuousLinearMap.inl ℂ E P) E₀ :=
      (hasFDerivAt_id E₀).prodMk (hasFDerivAt_const x₀ E₀)
    exact HasFDerivAt.comp (g := Φ) E₀ hΦ h1
  have hAq : ‖A‖ ≤ q := by
    have hl := hlip.self_of_nhds
    exact hAE.le_of_lipschitzOn (closedBall_mem_nhds E₀ hε) hl
  have hA1 : ‖A‖ < 1 := lt_of_le_of_lt hAq hq
  set u : (E →L[ℂ] E)ˣ := Units.oneSub A hA1 with hu
  have hu1 : (u : E →L[ℂ] E) = 1 - A := Units.val_oneSub A hA1
  set L : P →L[ℂ] E := ((u⁻¹ : (E →L[ℂ] E)ˣ) : E →L[ℂ] E).comp B with hL
  have hLeq : ∀ h, L h - A (L h) = B h := by
    intro h
    have h1 := congrArg (fun T : E →L[ℂ] E => T (B h)) (u.mul_inv)
    rw [hu1] at h1
    simpa [hL, sub_eq_add_neg] using h1
  have hDsplit : ∀ a b, D (a, b) = A a + B b := by
    intro a b
    have : (a, b) = (a, (0 : P)) + ((0 : E), b) := by simp
    rw [this, map_add]; simp [hA, hB]
  refine ⟨L, ?_, fun h => ?_⟩
  swap
  · rw [show D (L h, 0) = A (L h) by simp [hA], show D (0, h) = B h by simp [hB]]; exact hLeq h
  rw [hasFDerivAt_iff_isLittleO_nhds_zero]
  have hnear : Tendsto (fun h : P => x₀ + h) (𝓝 0) (𝓝 x₀) := by
    simpa using (tendsto_const_nhds (x := x₀)).add (tendsto_id : Tendsto (fun h : P => h) (𝓝 0) (𝓝 0))
  have h1 := hnear.eventually hfix
  have h2 := hnear.eventually hlip
  have h3 := hnear.eventually hin
  -- the bound ‖Ef(x₀+h) − E₀‖ = O(‖h‖)
  have hΦy : HasFDerivAt (fun y => Φ (E₀, y)) B x₀ := by
    have h1' : HasFDerivAt (fun y : P => (E₀, y)) (ContinuousLinearMap.inr ℂ E P) x₀ :=
      (hasFDerivAt_const E₀ x₀).prodMk (hasFDerivAt_id x₀)
    exact HasFDerivAt.comp (g := Φ) x₀ (by simpa using hΦ) h1'
  have hΦy' := (hasFDerivAt_iff_isLittleO_nhds_zero.1 hΦy)
  have h4 : ∀ᶠ h in 𝓝 (0 : P), ‖Φ (E₀, x₀ + h) - Φ (E₀, x₀) - B h‖ ≤ 1 * ‖h‖ := hΦy'.def one_pos
  have h5 : ∀ᶠ h in 𝓝 (0 : P), ‖Ef (x₀ + h) - E₀‖ ≤ ((‖B‖ + 1) / (1 - q)) * ‖h‖ := by
    filter_upwards [h1, h2, h3, h4] with h hf hl hi hb
    have hq0 : 0 < 1 - (q : ℝ) := by linarith
    have hE0 : E₀ ∈ closedBall E₀ ε := mem_closedBall_self hε.le
    have := hl.dist_le_mul (Ef (x₀ + h)) hi E₀ hE0
    rw [dist_eq_norm, dist_eq_norm] at this
    have e1 : Ef (x₀ + h) - E₀ = (Φ (Ef (x₀ + h), x₀ + h) - Φ (E₀, x₀ + h)) + (Φ (E₀, x₀ + h) - Φ (E₀, x₀)) := by
      rw [sub_add_sub_cancel, ← hf, hΦ₀]
    have e2 : ‖Φ (E₀, x₀ + h) - Φ (E₀, x₀)‖ ≤ (‖B‖ + 1) * ‖h‖ := by
      have : Φ (E₀, x₀ + h) - Φ (E₀, x₀) = (Φ (E₀, x₀ + h) - Φ (E₀, x₀) - B h) + B h := by abel
      rw [this]
      calc _ ≤ ‖Φ (E₀, x₀ + h) - Φ (E₀, x₀) - B h‖ + ‖B h‖ := norm_add_le _ _
        _ ≤ 1 * ‖h‖ + ‖B‖ * ‖h‖ := add_le_add hb (B.le_opNorm h)
        _ = _ := by ring
    have e3 : ‖Ef (x₀ + h) - E₀‖ ≤ q * ‖Ef (x₀ + h) - E₀‖ + (‖B‖ + 1) * ‖h‖ := by
      calc ‖Ef (x₀ + h) - E₀‖ ≤ ‖Φ (Ef (x₀ + h), x₀ + h) - Φ (E₀, x₀ + h)‖ + ‖Φ (E₀, x₀ + h) - Φ (E₀, x₀)‖ := by
            rw [e1]; exact norm_add_le _ _
        _ ≤ q * ‖Ef (x₀ + h) - E₀‖ + (‖B‖ + 1) * ‖h‖ := add_le_add (by simpa using this) e2
    rw [div_mul_eq_mul_div, le_div_iff₀ hq0]
    nlinarith
  have hKB : Tendsto (fun h : P => ((‖B‖ + 1) / (1 - q)) * ‖h‖) (𝓝 0) (𝓝 0) := by
    simpa using (continuous_norm.tendsto (0 : P)).const_mul ((‖B‖ + 1) / (1 - q))
  have hΔ : Tendsto (fun h : P => Ef (x₀ + h) - E₀) (𝓝 0) (𝓝 0) :=
    squeeze_zero_norm' (h5.mono fun h hh => hh) hKB
  have hk : Tendsto (fun h : P => (Ef (x₀ + h) - E₀, h)) (𝓝 0) (𝓝 0) := by
    rw [← Prod.mk_zero_zero]
    exact hΔ.prodMk_nhds (tendsto_id : Tendsto (fun h : P => h) (𝓝 0) (𝓝 0))
  have hΦ' := hasFDerivAt_iff_isLittleO_nhds_zero.1 hΦ
  have hbig : (fun h : P => (Ef (x₀ + h) - E₀, h)) =O[𝓝 0] fun h => h := by
    refine IsBigO.of_bound ((‖B‖ + 1) / (1 - q) + 1) (h5.mono fun h hh => ?_)
    rw [Prod.norm_def]
    refine max_le ?_ ?_ <;> nlinarith [norm_nonneg h, div_nonneg (add_nonneg (norm_nonneg B) zero_le_one)
      (sub_nonneg.2 hq.le)]
  have hr := (hΦ'.comp_tendsto hk).trans_isBigO hbig
  have hre : ∀ᶠ h in 𝓝 (0 : P), Ef (x₀ + h) - Ef x₀ - L h =
      ((u⁻¹ : (E →L[ℂ] E)ˣ) : E →L[ℂ] E)
        ((Φ ((E₀, x₀) + (Ef (x₀ + h) - E₀, h)) - Φ (E₀, x₀) - D (Ef (x₀ + h) - E₀, h))) := by
    filter_upwards [h1] with h hf
    have hz : (E₀, x₀) + (Ef (x₀ + h) - E₀, h) = (Ef (x₀ + h), x₀ + h) := by
      ext <;> simp
    have hr : Φ ((E₀, x₀) + (Ef (x₀ + h) - E₀, h)) - Φ (E₀, x₀) - D (Ef (x₀ + h) - E₀, h) =
        (Ef (x₀ + h) - E₀) - A (Ef (x₀ + h) - E₀) - B h := by
      rw [hz, ← hf, hΦ₀, hDsplit]; abel
    rw [hr, hx₀]
    have h6 := hLeq h
    have h7 : (E →L[ℂ] E) = (E →L[ℂ] E) := rfl
    have h8 : ((u : E →L[ℂ] E)) (Ef (x₀ + h) - E₀ - L h) = (Ef (x₀ + h) - E₀) - A (Ef (x₀ + h) - E₀) - B h := by
      rw [hu1]; simp only [sub_apply, one_apply_eq_self, map_sub]
      rw [← h6]; abel
    rw [← h8]
    have h9 : ((u⁻¹ : (E →L[ℂ] E)ˣ) : E →L[ℂ] E) ((u : E →L[ℂ] E) (Ef (x₀ + h) - E₀ - L h)) =
        Ef (x₀ + h) - E₀ - L h := by
      have h10 : (((u⁻¹ : (E →L[ℂ] E)ˣ) : E →L[ℂ] E) * (u : E →L[ℂ] E)) (Ef (x₀ + h) - E₀ - L h) =
          Ef (x₀ + h) - E₀ - L h := by rw [u.inv_mul]; rfl
      exact h10
    exact h9.symm
  have hbo : (fun h : P => ((u⁻¹ : (E →L[ℂ] E)ˣ) : E →L[ℂ] E)
      (Φ ((E₀, x₀) + (Ef (x₀ + h) - E₀, h)) - Φ (E₀, x₀) - D (Ef (x₀ + h) - E₀, h))) =O[𝓝 0]
      fun h => Φ ((E₀, x₀) + (Ef (x₀ + h) - E₀, h)) - Φ (E₀, x₀) - D (Ef (x₀ + h) - E₀, h) :=
    IsBigO.of_bound ‖((u⁻¹ : (E →L[ℂ] E)ˣ) : E →L[ℂ] E)‖
      (Eventually.of_forall fun h => ((u⁻¹ : (E →L[ℂ] E)ˣ) : E →L[ℂ] E).le_opNorm _)
  exact (hbo.trans_isLittleO hr).congr' (hre.mono fun h hh => hh.symm) EventuallyEq.rfl
end DSS.NKFixed
