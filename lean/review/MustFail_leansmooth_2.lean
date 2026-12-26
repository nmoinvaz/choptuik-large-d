import DSS.NKSmoothFin
import DSS.NKSmoothJoint
import DSS.NKBoxArith
import DSS.NKColumns
import DSS.NKIdFin
import DSS.NKRot
import DSS.NKEfixIFT
import DSS.NKFinalSmooth

/-!
#1329 (leansmooth, proof/FORMAL.md rows 73 to 75): for every theorem of `DSS/NKBoxArith.lean`, `DSS/NKColumns.lean`, `DSS/NKIdFin.lean`, a copy `wrong_<name>` whose
conclusion `P` is replaced by `¬ P`, under the proof script of the true theorem. This file must NOT compile.
From `lean/`:

    lake env lean review/MustFail_leansmooth_2.lean     -- exit 1, with 31 errors

Made by `review/make_mustfail_leansmooth.py` from the sources.
-/

-- NKBoxArith
set_option linter.unusedSectionVars false
namespace DSS.NKBoxArith
open DSS.NKNodes DSS.NKCheb DSS.NKAlgebra
theorem wrong_cosSeed_le {θ : ℝ} (h : |θ| ≤ 1) : ¬ (1 - θ ^ 2 / 2 - 5 * θ ^ 4 / 96 ≤ Real.cos θ) := by
  have h1 := (abs_le.1 (Real.cos_bound h)).1
  have h2 : |θ| ^ 4 = θ ^ 4 := by
    rw [show (4 : ℕ) = 2 * 2 from rfl, pow_mul, pow_mul, sq_abs]
  rw [h2] at h1
  linarith
theorem wrong_cosLow_le {θ : ℚ} (h1 : |(θ : ℝ)| ≤ 1) (k : ℕ) : ¬ ((∀ j ≤ k, 0 ≤ cosLow θ j) → (cosLow θ k : ℝ) ≤ Real.cos (2 ^ k * (θ : ℝ))) := by
  induction k with
  | zero =>
    intro _
    have := cosSeed_le h1
    simpa [cosLow, cosSeed] using this
  | succ k ih =>
    intro h
    have ih' := ih (fun j hj => h j (by omega))
    have h0 : 0 ≤ (cosLow θ k : ℝ) := by exact_mod_cast h k (by omega)
    have e1 : (2 : ℝ) ^ (k + 1) * (θ : ℝ) = 2 * (2 ^ k * (θ : ℝ)) := by ring
    rw [e1, Real.cos_two_mul]
    have : (cosLow θ (k + 1) : ℝ) = 2 * (cosLow θ k : ℝ) ^ 2 - 1 := by
      simp [cosLow, cosStep]
    rw [this]
    nlinarith [mul_le_mul ih' ih' h0 (h0.trans ih')]
theorem wrong_ezFactor_ge {N d k : ℕ} (hN : 0 < N) {θ : ℚ} (hθ0 : 0 ≤ θ) (hθ1 : θ ≤ 1)
    (hpi : (31416 / 10000 : ℚ) * d / (2 * N) ≤ 2 ^ k * θ) (hθ3 : (2 : ℚ) ^ k * θ ≤ 3)
    (hpos : ∀ j ≤ k, 0 ≤ cosLow θ j) : ¬ ((cosLow θ k : ℝ) ≤ ezFactor N d) := by
  have h1 : |(θ : ℝ)| ≤ 1 := by
    rw [abs_of_nonneg (by exact_mod_cast hθ0)]; exact_mod_cast hθ1
  have h2 := cosLow_le h1 k hpos
  have hNr : (0 : ℝ) < N := by exact_mod_cast hN
  have hpi' : Real.pi * d / (2 * N) ≤ 2 ^ k * (θ : ℝ) := by
    have h3 : ((31416 / 10000 : ℚ) * d / (2 * N) : ℝ) ≤ 2 ^ k * (θ : ℝ) := by exact_mod_cast hpi
    refine le_trans ?_ h3
    push_cast
    rw [div_le_div_iff_of_pos_right (by positivity)]
    have := Real.pi_lt_d4
    have hd0 : (0 : ℝ) ≤ d := Nat.cast_nonneg d
    nlinarith
  have hθ3' : (2 : ℝ) ^ k * (θ : ℝ) ≤ 3 := by exact_mod_cast hθ3
  refine h2.trans ?_
  unfold ezFactor
  exact Real.cos_le_cos_of_nonneg_of_le_pi (by positivity) (by linarith [Real.pi_gt_three]) hpi'
theorem wrong_box_bound {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [CompleteSpace V] {N d : ℕ} (hN : 0 < N)
    (hd : d < N) {f : ℂ → V} {ϱ B m c ε : ℝ} (hϱ : 1 < ϱ) (hf : DifferentiableOn ℂ f (Ell ϱ))
    (hB : ∀ w ∈ Ell ϱ, ‖f w‖ ≤ B) (hnode : ∀ j < N, ‖f (node N j : ℂ)‖ ≤ m) (hc0 : 0 < c) (hc : c ≤ ezFactor N d)
    (hε : 2 * B * (ϱ⁻¹) ^ d / (ϱ - 1) ≤ ε) {x : ℝ} (hx : |x| ≤ 1) : ¬ (‖f (x : ℂ)‖ ≤ (m + ε) / c + ε) := by
  have hEZ : EhlichZellerWith N d c := fun cf M hM y hy => by
    have := DSS.NKSzego.ehlichZeller_sharp hN hd cf M hM y hy
    exact le_trans (mul_le_mul_of_nonneg_left hc (abs_nonneg _)) this
  have h := DSS.NKCheb.nodes_to_box_ellipse hEZ hc0 hϱ hf hB hnode hx
  refine h.trans ?_
  have h1 : (m + 2 * B * (ϱ⁻¹) ^ d / (ϱ - 1)) / c ≤ (m + ε) / c :=
    div_le_div_of_nonneg_right (by linarith) hc0.le
  linarith
theorem wrong_exp_le_inv {x : ℝ} (h0 : 0 ≤ x) (h1 : x < 1) : ¬ (Real.exp x ≤ 1 / (1 - x)) :=
  Real.exp_bound_div_one_sub_of_interval h0 h1
theorem wrong_qb_le_rat {ρ : ℚ} [Fact (0 < (ρ : ℝ))] {e K Wb Zb Pb Eb ε : ℚ} (he : 0 ≤ e) (he1 : e < 1) (hK : 0 ≤ K) (hW : 0 ≤ Wb)
    (hZ : 0 ≤ Zb) (_hP : 0 ≤ Pb) (hE : 0 ≤ Eb) (hε : 0 ≤ ε) (hρε : ρ * ε < 1) : ¬ (qb (ρ : ℝ) (e : ℝ) (K : ℝ) (Wb : ℝ) (Zb : ℝ) (Pb : ℝ) (Eb : ℝ) (ε : ℝ) ≤ (qbRat ρ e K Wb Zb Pb Eb ε : ℝ)) := by
  have hρ : (0 : ℝ) < ρ := Fact.out
  have he0 : (0 : ℝ) ≤ e := by exact_mod_cast he
  have he1' : (e : ℝ) < 1 := by exact_mod_cast he1
  have hρε' : (ρ : ℝ) * ε < 1 := by exact_mod_cast hρε
  have hx0 : (0 : ℝ) ≤ ρ * ε := by positivity
  have hexp := exp_le_inv hx0 hρε'
  have h1 : (0 : ℝ) ≤ e1 (e : ℝ) := e1_nonneg ⟨he0, he1'⟩
  have hK' : (0 : ℝ) ≤ K := by exact_mod_cast hK
  have hW' : (0 : ℝ) ≤ Wb := by exact_mod_cast hW
  have hZ' : (0 : ℝ) ≤ Zb := by exact_mod_cast hZ
  have hE' : (0 : ℝ) ≤ Eb := by exact_mod_cast hE
  unfold qb
  have : (qbRat ρ e K Wb Zb Pb Eb ε : ℝ) =
      (1 + e1 (e : ℝ) * ρ * Eb) * (1 / 2 * (e : ℝ) * ρ * K * (1 / (1 - (ρ : ℝ) * ε)) * Zb * Wb) +
        e1 (e : ℝ) * ρ * (Pb + 2 * Eb) := by
    unfold qbRat e1
    push_cast
    ring
  rw [this]
  gcongr
theorem wrong_qb_le_box {ρ : ℝ} [Fact (0 < ρ)] {ρq b K Wb Zb Pb Eb ε q : ℚ} (hρ : ρ = ρq) (hb : b < 1) (hb0 : 0 ≤ b)
    (hK : 0 ≤ K) (hW : 0 ≤ Wb) (hZ : 0 ≤ Zb) (hP : 0 ≤ Pb) (hE : 0 ≤ Eb) (hε : 0 ≤ ε) (hρε : ρq * ε < 1)
    (hq : qbRat ρq b K Wb Zb Pb Eb ε ≤ q) {e' : ℝ} (he0 : 0 ≤ e') (he : e' ≤ (b : ℝ)) : ¬ (qb ρ e' (K : ℝ) (Wb : ℝ) (Zb : ℝ) (Pb : ℝ) (Eb : ℝ) (ε : ℝ) ≤ (q : ℝ)) := by
  subst hρ
  have hρpos : (0 : ℝ) < ρq := Fact.out
  have hρq : (0 : ℚ) < ρq := by exact_mod_cast hρpos
  have hb' : (b : ℝ) < 1 := by exact_mod_cast hb
  have h1 := qb_mono (ρ := (ρq : ℝ)) (e := e') (b := (b : ℝ)) (K := (K : ℝ)) (Wb := (Wb : ℝ)) (Zb := (Zb : ℝ))
    (Pb := (Pb : ℝ)) (Eb := (Eb : ℝ)) (ε := (ε : ℝ)) he0 he hb' (by exact_mod_cast hK) (by exact_mod_cast hW)
    (by exact_mod_cast hZ) (by exact_mod_cast hP) (by exact_mod_cast hE)
  have : Fact (0 < (ρq : ℝ)) := ⟨hρpos⟩
  have h2 := qb_le_rat (ρ := ρq) hb0 hb hK hW hZ hP hE hε hρε
  have h3 : (qbRat ρq b K Wb Zb Pb Eb ε : ℝ) ≤ q := by exact_mod_cast hq
  exact h1.trans (h2.trans h3)
end DSS.NKBoxArith

-- NKColumns
set_option linter.unusedSectionVars false
namespace DSS.NKAlgebra
open Filter Topology UniformSpace
section Columns
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_hasSum_single_coef (f : S ρ) : ¬ (HasSum (fun p : Idx => ((Fin1.single p (Alg.coef p f) : Fin1 (wt ρ 0)) : S ρ)) f) := by
  have hs : Summable fun p : Idx => ((Fin1.single p (Alg.coef p f) : Fin1 (wt ρ 0)) : S ρ) :=
    Summable.of_norm (by
      refine (Alg.summable_coef f).congr fun p => ?_
      rw [Alg.norm_ofFin, Fin1.norm_single])
  have heq : ∑' p : Idx, ((Fin1.single p (Alg.coef p f) : Fin1 (wt ρ 0)) : S ρ) = f := by
    refine Alg.ext_coef fun q => ?_
    rw [(Alg.coef q).map_tsum hs]
    simp only [Alg.coef_coe, Fin1.cf_single, Finsupp.single_apply]
    rw [tsum_eq_single q]
    · simp
    · intro p hp
      simp [hp]
  have h := hs.hasSum
  rwa [heq] at h
theorem wrong_single_eq_smul (p : Idx) (a : ℂ) : ¬ ((Fin1.single p a : Fin1 (wt ρ 0)) = a • (Fin1.single p 1 : Fin1 (wt ρ 0))) :=
  Fin1.ext fun q => by simp [Finsupp.single_apply]
theorem wrong_norm_colY (p : Idx) (hp : ¬ Even p.2) : ¬ (‖colY (ρ := ρ) p hp‖ = ρ ^ p.1) := by
  show ‖((colY p hp : EOdd ρ) : XP ρ)‖ = _
  rw [norm_XP]
  simp only [colY, ContinuousLinearEquiv.apply_symm_apply, norm_zero, add_zero, Alg.norm_ofFin, Fin1.norm_single,
    norm_one, one_mul, wt_apply, pow_zero, mul_one]
theorem wrong_norm_colW : ¬ (‖colW (ρ := ρ)‖ = 1) := by
  show ‖((colW : EOdd ρ) : XP ρ)‖ = _
  rw [norm_XP]
  simp [colW]
theorem wrong_symm_single (p : Idx) (a : ℂ) : ¬ ((thetaX ρ).symm (((Fin1.single p a : Fin1 (wt ρ 0)) : S ρ), 0) =
      a • (thetaX ρ).symm (((Fin1.single p 1 : Fin1 (wt ρ 0)) : S ρ), 0)) := by
  rw [← map_smul]
  congr 1
  rw [single_eq_smul, ← Alg.ofFin_apply, ← Alg.ofFin_apply, map_smul]
  ext <;> simp
theorem wrong_coe_colY' (p : Idx) (a : ℂ) (ha : Even p.2 → a = 0) : ¬ (((a • colY' p : EOdd ρ) : XP ρ) = (thetaX ρ).symm (((Fin1.single p a : Fin1 (wt ρ 0)) : S ρ), 0)) := by
  rw [symm_single]
  unfold colY'
  by_cases h : Even p.2
  · have := ha h
    subst this
    simp
  · simp [h, colY]
theorem wrong_opNorm_le_columns (T : EOdd ρ →L[ℂ] EOdd ρ) {Z : ℝ} (hZ : 0 ≤ Z)
    (hY : ∀ (p : Idx) (hp : ¬ Even p.2), ‖T (colY p hp)‖ ≤ Z * ρ ^ p.1) (hω : ‖T colW‖ ≤ Z) : ¬ (‖T‖ ≤ Z) := by
  refine ContinuousLinearMap.opNorm_le_bound _ hZ fun x => ?_
  set Y := (thetaX ρ (x : XP ρ)).1 with hYdef
  set ω := (thetaX ρ (x : XP ρ)).2 with hωdef
  have hxn : ‖x‖ = ‖Y‖ + ‖ω‖ := by
    show ‖(x : XP ρ)‖ = _
    exact norm_XP ρ _
  have hodd : ∀ p : Idx, Even p.2 → Alg.coef p Y = 0 := fun p hp => x.2 p.1 p.2 hp
  let xS : Finset Idx → EOdd ρ := fun F => (∑ p ∈ F, Alg.coef p Y • colY' p) + ω • colW
  have hcoe : ∀ F : Finset Idx, ((xS F : EOdd ρ) : XP ρ) =
      (thetaX ρ).symm (∑ p ∈ F, ((Fin1.single p (Alg.coef p Y) : Fin1 (wt ρ 0)) : S ρ), ω) := by
    intro F
    simp only [xS, Submodule.coe_add, Submodule.coe_sum]
    rw [Finset.sum_congr rfl fun p _ => coe_colY' p (Alg.coef p Y) (hodd p)]
    have h1 : (thetaX ρ).symm (0, ω) = ((ω • colW : EOdd ρ) : XP ρ) := by
      simp [colW, ← map_smul]
    rw [← map_sum, ← h1, ← map_add]
    congr 1
    ext <;> simp [Prod.fst_sum, Prod.snd_sum]
  have hbound : ∀ F : Finset Idx, ‖T (xS F)‖ ≤ Z * ‖x‖ := by
    intro F
    have h1 : ‖T (xS F)‖ ≤ ∑ p ∈ F, ‖Alg.coef p Y‖ * (Z * ρ ^ p.1) + ‖ω‖ * Z := by
      simp only [xS, map_add, map_sum, map_smul]
      refine (norm_add_le _ _).trans (add_le_add ((norm_sum_le _ _).trans (Finset.sum_le_sum fun p _ => ?_)) ?_)
      · rw [norm_smul]
        refine mul_le_mul_of_nonneg_left ?_ (norm_nonneg _)
        unfold colY'
        by_cases h : Even p.2
        · simp [h]; exact mul_nonneg hZ (pow_nonneg (Fact.out (p := 0 < ρ)).le _)
        · simp only [h, not_false_eq_true, ↓reduceDIte]; exact hY p h
      · rw [norm_smul]
        exact mul_le_mul_of_nonneg_left hω (norm_nonneg _)
    have h2 : ∑ p ∈ F, ‖Alg.coef p Y‖ * (Z * ρ ^ p.1) ≤ Z * ‖Y‖ := by
      have := Alg.sum_le_norm Y F
      have h3 : ∑ p ∈ F, ‖Alg.coef p Y‖ * (Z * ρ ^ p.1) = Z * ∑ p ∈ F, ‖Alg.coef p Y‖ * wt ρ 0 p := by
        rw [Finset.mul_sum]
        refine Finset.sum_congr rfl fun p _ => ?_
        simp only [wt_apply, pow_zero, mul_one]; ring
      rw [h3]
      exact mul_le_mul_of_nonneg_left this hZ
    rw [hxn]
    nlinarith
  have htend : Tendsto xS atTop (𝓝 x) := by
    rw [tendsto_subtype_rng]
    have hx : (x : XP ρ) = (thetaX ρ).symm (Y, ω) := by simp [hYdef, hωdef]
    rw [hx]
    have hS := hasSum_single_coef Y
    have : Tendsto (fun F : Finset Idx => ((xS F : EOdd ρ) : XP ρ)) atTop
        (𝓝 ((thetaX ρ).symm (Y, ω))) := by
      simp_rw [hcoe]
      exact ((thetaX ρ).symm.continuous.tendsto _).comp (hS.prodMk_nhds (tendsto_const_nhds (x := ω)))
    exact this
  have h3 : Tendsto (fun F => ‖T (xS F)‖) atTop (𝓝 ‖T x‖) :=
    (continuous_norm.tendsto _).comp ((T.continuous.tendsto _).comp htend)
  exact le_of_tendsto h3 (Eventually.of_forall hbound)
theorem wrong_opNorm_le_columns_scaled (T : EOdd ρ →L[ℂ] EOdd ρ) {Z : ℝ} (hZ : 0 ≤ Z)
    (hY : ∀ (p : Idx) (hp : ¬ Even p.2), ‖T ((((ρ ^ p.1)⁻¹ : ℝ) : ℂ) • colY p hp)‖ ≤ Z) (hω : ‖T colW‖ ≤ Z) : ¬ (‖T‖ ≤ Z) := by
  have hρ := Fact.out (p := 0 < ρ)
  refine opNorm_le_columns T hZ (fun p hp => ?_) hω
  have hpos : 0 < ρ ^ p.1 := pow_pos hρ _
  have h := hY p hp
  rw [map_smul, norm_smul, Complex.norm_real, Real.norm_of_nonneg (inv_nonneg.2 hpos.le)] at h
  have := mul_le_mul_of_nonneg_left h hpos.le
  rw [← mul_assoc, mul_inv_cancel₀ hpos.ne', one_mul] at this
  linarith
theorem wrong_contr_of_columns (X dF : EOdd ρ →L[ℂ] EOdd ρ) {Z : ℝ} (hZ : 0 ≤ Z)
    (hY : ∀ (p : Idx) (hp : ¬ Even p.2), ‖(ContinuousLinearMap.id ℂ (EOdd ρ) - X ∘L dF) (colY p hp)‖ ≤ Z * ρ ^ p.1)
    (hω : ‖(ContinuousLinearMap.id ℂ (EOdd ρ) - X ∘L dF) colW‖ ≤ Z) : ¬ (‖ContinuousLinearMap.id ℂ (EOdd ρ) - X ∘L dF‖ ≤ Z) :=
  opNorm_le_columns _ hZ hY hω
end Columns
end DSS.NKAlgebra

-- NKIdFin
set_option linter.unusedSectionVars false
namespace DSS.NKIdFin
open DSS.NKCert DSS.NKCenters Polynomial.Chebyshev
section Rank
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E]
theorem wrong_finRank_zero : ¬ (FinRank (0 : E →L[ℂ] E)) := by
  unfold FinRank
  have : LinearMap.range (((0 : E →L[ℂ] E)) : E →ₗ[ℂ] E) = ⊥ := LinearMap.range_zero
  rw [this]
  infer_instance
theorem wrong_finRank_add {A B : E →L[ℂ] E} (hA : FinRank A) (hB : FinRank B) : ¬ (FinRank (A + B)) := by
  unfold FinRank at *
  have h : LinearMap.range ((A + B : E →L[ℂ] E) : E →ₗ[ℂ] E) ≤
      LinearMap.range (A : E →ₗ[ℂ] E) ⊔ LinearMap.range (B : E →ₗ[ℂ] E) := by
    rintro _ ⟨x, rfl⟩
    exact Submodule.add_mem_sup ⟨x, rfl⟩ ⟨x, rfl⟩
  exact Submodule.finiteDimensional_of_le h
theorem wrong_finRank_neg {A : E →L[ℂ] E} (hA : FinRank A) : ¬ (FinRank (-A)) := by
  unfold FinRank at *
  have h : LinearMap.range ((-A : E →L[ℂ] E) : E →ₗ[ℂ] E) ≤ LinearMap.range (A : E →ₗ[ℂ] E) := by
    rintro _ ⟨x, rfl⟩
    exact ⟨-x, by simp⟩
  exact Submodule.finiteDimensional_of_le h
theorem wrong_finRank_sum {ι : Type*} (s : Finset ι) {A : ι → E →L[ℂ] E} (h : ∀ i ∈ s, FinRank (A i)) : ¬ (FinRank (∑ i ∈ s, A i)) := by
  classical
  induction s using Finset.induction_on with
  | empty => simpa using finRank_zero
  | insert a s ha ih =>
    rw [Finset.sum_insert ha]
    exact finRank_add (h a (Finset.mem_insert_self a s)) (ih fun i hi => h i (Finset.mem_insert_of_mem hi))
theorem wrong_real_smul_apply (r : ℝ) (A : E →L[ℂ] E) (x : E) : ¬ ((r • A) x = A ((r : ℂ) • x)) := by
  rw [smul_apply, map_smul, Complex.coe_smul]
theorem wrong_finRank_real_smul (r : ℝ) {A : E →L[ℂ] E} (hA : FinRank A) : ¬ (FinRank (r • A)) := by
  unfold FinRank at *
  have h : LinearMap.range ((r • A : E →L[ℂ] E) : E →ₗ[ℂ] E) ≤ LinearMap.range (A : E →ₗ[ℂ] E) := by
    rintro _ ⟨x, rfl⟩
    exact ⟨(r : ℂ) • x, (real_smul_apply r A x).symm⟩
  exact Submodule.finiteDimensional_of_le h
theorem wrong_finRank_of_form {ι : Type*} (s : Finset ι) (f : ι → E →L[ℂ] ℂ) (v : ι → E) : ¬ (FinRank (∑ i ∈ s, (f i).smulRight (v i))) := by
  unfold FinRank
  have h : LinearMap.range ((∑ i ∈ s, (f i).smulRight (v i) : E →L[ℂ] E) : E →ₗ[ℂ] E) ≤
      Submodule.span ℂ (Set.range fun i : s => v i) := by
    rintro _ ⟨x, rfl⟩
    simp only [ContinuousLinearMap.coe_coe, sum_apply, ContinuousLinearMap.smulRight_apply]
    refine Submodule.sum_mem _ fun i hi => Submodule.smul_mem _ _ (Submodule.subset_span ⟨⟨i, hi⟩, rfl⟩)
  have : FiniteDimensional ℂ (Submodule.span ℂ (Set.range fun i : s => v i)) :=
    FiniteDimensional.span_of_finite ℂ (Set.finite_range _)
  exact Submodule.finiteDimensional_of_le h
theorem wrong_idPlusFinRank_chebPoly {K : ℕ} (hK : 0 < K) (c : ℕ → E →L[ℂ] E) (a b e : ℝ) (h0 : FinRank (c 0 - 1))
    (hk : ∀ k, 0 < k → FinRank (c k)) : ¬ (IdPlusFinRank (chebPoly K c a b e)) := by
  obtain ⟨K', rfl⟩ : ∃ K', K = K' + 1 := ⟨K - 1, by omega⟩
  unfold IdPlusFinRank chebPoly
  rw [Finset.sum_range_succ']
  have h : (∑ k ∈ Finset.range K', ((T ℝ ((k + 1 : ℕ) : ℤ)).eval (sOf a b e)) • c (k + 1) +
      ((T ℝ ((0 : ℕ) : ℤ)).eval (sOf a b e)) • c 0 - ContinuousLinearMap.id ℂ E) =
      (c 0 - 1) + ∑ k ∈ Finset.range K', ((T ℝ ((k + 1 : ℕ) : ℤ)).eval (sOf a b e)) • c (k + 1) := by
    simp only [Nat.cast_zero, T_zero, Polynomial.eval_one, one_smul]
    rw [show ContinuousLinearMap.id ℂ E = (1 : E →L[ℂ] E) from rfl]
    abel
  rw [h]
  exact finRank_add h0 (finRank_sum _ fun k _ => finRank_real_smul _ (hk (k + 1) (by omega)))
theorem wrong_idPlusFinRank_of_lists {K : ℕ} (hK : 0 < K) {ι : Type*} (s : ℕ → Finset ι) (f : ℕ → ι → E →L[ℂ] ℂ)
    (v : ℕ → ι → E) (c : ℕ → E →L[ℂ] E) (h0 : c 0 = 1 + ∑ i ∈ s 0, (f 0 i).smulRight (v 0 i))
    (hk : ∀ k, 0 < k → c k = ∑ i ∈ s k, (f k i).smulRight (v k i)) (a b e : ℝ) : ¬ (IdPlusFinRank (chebPoly K c a b e)) :=
  idPlusFinRank_chebPoly hK c a b e (by rw [h0]; simpa using finRank_of_form (s 0) (f 0) (v 0))
    (fun k hk' => by rw [hk k hk']; exact finRank_of_form (s k) (f k) (v k))
end Rank
end DSS.NKIdFin

