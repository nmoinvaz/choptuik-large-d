import DSS.NKSmoothFin
import DSS.NKSmoothJoint
import DSS.NKBoxArith
import DSS.NKColumns
import DSS.NKIdFin

/-!
#1329 (leansmooth, proof/FORMAL.md rows 73 to 75): for every theorem of `DSS/NKSmoothFin.lean`, `DSS/NKSmoothJoint.lean`, `DSS/NKBoxArith.lean`, `DSS/NKColumns.lean`, `DSS/NKIdFin.lean`, a copy `wrong_<name>` whose
conclusion `P` is replaced by `¬ P`, under the proof script of the true theorem. This file must NOT compile.
From `lean/`:

    lake env lean review/MustFail_leansmooth.lean     -- exit 1, with 0 errors

Made by `review/make_mustfail_leansmooth.py` from the sources.
-/

-- NKSmoothFin
set_option linter.unusedSectionVars false
namespace DSS.NKAlgebra
open UniformSpace
section Radius
variable {ρ s : ℝ} [Fact (0 < ρ)] [Fact (0 < s)]
theorem wrong_wt_radius_le (hs : s ≤ ρ) (k : ℕ) : ¬ (∀ p, wt s k p ≤ wt ρ k p) := fun p => by
  have hs0 := Fact.out (p := 0 < s)
  simp only [wt_apply]
  exact mul_le_mul_of_nonneg_right (pow_le_pow_left₀ hs0.le hs _) (by positivity)
theorem wrong_coef_embR (hs : s ≤ ρ) (f : S ρ) (p : Idx) : ¬ (Alg.coef p (embR hs f) = Alg.coef p f) := Alg.coef_emb _ f p
theorem wrong_embR_smul (hs : s ≤ ρ) (a : ℂ) (f : S ρ) : ¬ (embR hs (a • f) = a • embR hs f) :=
  Alg.ext_coef fun p => by simp [coef_embR]
theorem wrong_embR_integ (hs : s ≤ ρ) (f : S ρ) : ¬ (embR hs (integ ρ 0 f) = integ s 0 (embR hs f)) := by
  refine Alg.ext_coef fun ⟨j, μ⟩ => ?_
  rcases j with _ | j
  · rw [coef_embR, coef_integ_zero, coef_integ_zero]
  · rw [coef_embR, coef_integ, coef_integ, coef_embR]
theorem wrong_embR_Bop (hs : s ≤ ρ) {ω : ℂ} (hω : ω.re ≠ 0) (f : S ρ) : ¬ (embR hs (Bop ρ 0 ω f) = Bop s 0 ω (embR hs f)) := by
  refine Alg.ext_coef fun ⟨j, μ⟩ => ?_
  rw [coef_embR, coef_Bop ρ 0 ω hω, coef_Bop s 0 ω hω, coef_embR]
theorem wrong_embR_exp (hs : s ≤ ρ) (a : S ρ) : ¬ (embR hs (NormedSpace.exp a) = NormedSpace.exp (embR hs a)) :=
  NormedSpace.map_exp_of_mem_ball (𝕂 := ℂ) (embR hs) (Alg.continuous_emb _) a
    ((NormedSpace.expSeries_radius_eq_top ℂ (S ρ)).symm ▸ edist_lt_top _ _)
theorem wrong_embR_cOf (hs : s ≤ ρ) (E : S ρ) : ¬ (embR hs (cOf ρ E) = cOf s (embR hs E)) := by
  unfold cOf
  rw [embR_exp, embR_smul, embR_integ]
end Radius
section WFin
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_wfin_mono {s s' : ℝ} (hs' : 0 ≤ s') (hs : s' ≤ s) {k : ℕ} {f : S ρ} (h : WFin s k f) : ¬ (WFin s' k f) := by
  refine Summable.of_nonneg_of_le (fun p => ?_) (fun p => ?_) h
  · have : 0 ≤ wt s' k p := by simp only [wt_apply]; positivity
    positivity
  · refine mul_le_mul_of_nonneg_left ?_ (norm_nonneg _)
    simp only [wt_apply]
    exact mul_le_mul_of_nonneg_right (pow_le_pow_left₀ hs' hs _) (by positivity)
theorem wrong_wfin_zero_of_le {s : ℝ} (hs0 : 0 ≤ s) (hs : s ≤ ρ) (f : S ρ) : ¬ (WFin s 0 f) :=
  wfin_mono hs0 hs (Alg.summable_coef f)
theorem wrong_wfin_iff {s : ℝ} [Fact (0 < s)] (k : ℕ) (f : S ρ) : ¬ (WFin s k f ↔ ∃ fk : Sp s k, ∀ p, Alg.coef p fk = Alg.coef p f) := by
  constructor
  · intro h
    exact Alg.exists_ofCoeff (w := wt s k) (fun p => Alg.coef p f) h
  · rintro ⟨fk, hfk⟩
    exact (Alg.summable_coef fk).congr fun p => by rw [hfk]
variable {s : ℝ} [Fact (0 < s)]
theorem wrong_wfin_fields (hs : s ≤ ρ) {ω : ℂ} (hω : ω.re ≠ 0) {Y E : S ρ} {k : ℕ} (hY : WFin s k Y) (hE : WFin s k E) : ¬ (WFin s k (cOf ρ E) ∧ WFin s k (Wof ρ Y E) ∧ WFin s k (Zof ρ ω Y E) ∧ WFin s k (Gof ρ ω Y E)) := by
  obtain ⟨Yk, hYk⟩ := (wfin_iff k Y).1 hY
  obtain ⟨Ek, hEk⟩ := (wfin_iff k E).1 hE
  have hYe : embK k Yk = embR hs Y := Alg.ext_coef fun p => by rw [coef_embK, coef_embR, hYk]
  have hEe : embK k Ek = embR hs E := Alg.ext_coef fun p => by rw [coef_embK, coef_embR, hEk]
  have key : ∀ (fk : Sp s k) (f : S ρ), embK k fk = embR hs f → WFin s k f := fun fk f h =>
    (wfin_iff k f).2 ⟨fk, fun p => by
      have := congrArg (Alg.coef p) h
      rwa [coef_embK, coef_embR] at this⟩
  have hc : embK k (cK k Ek) = embR hs (cOf ρ E) := by rw [embK_cK, hEe, embR_cOf]
  have hW : embK k (cK k Ek * Yk) = embR hs (Wof ρ Y E) := by
    rw [map_mul, hc, hYe]; unfold Wof; rw [map_mul]
  have hZ : embK k (Bop s k ω (cK k Ek * Yk)) = embR hs (Zof ρ ω Y E) := by
    rw [embK_Bop k hω, hW]; unfold Zof; rw [embR_Bop hs hω]
  have hG : embK k (cK k Ek * Bop s k ω (cK k Ek * Yk)) = embR hs (Gof ρ ω Y E) := by
    rw [map_mul, hc, hZ]; unfold Gof; rw [map_mul]
  exact ⟨key _ _ hc, key _ _ hW, key _ _ hZ, key _ _ hG⟩
end WFin
section Gain
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_exists_geom_bound (e r : ℝ) (he : 0 ≤ e) (hr0 : 0 ≤ r) (hr : r < 1) : ¬ (∃ C : ℝ, ∀ j : ℕ, (1 + e * (2 * (j : ℝ) + 1)) * r ^ j ≤ C) := by
  have h1 : Summable fun j : ℕ => (1 + e) * r ^ j := (summable_geometric_of_lt_one hr0 hr).mul_left _
  have hn : ‖r‖ < 1 := by rw [Real.norm_of_nonneg hr0]; exact hr
  have h2 : Summable fun j : ℕ => (2 * e) * ((j : ℝ) ^ 1 * r ^ j) :=
    (summable_pow_mul_geometric_of_norm_lt_one 1 hn).mul_left _
  have hs := h1.add h2
  have hnn : ∀ i : ℕ, 0 ≤ (1 + e) * r ^ i + (2 * e) * ((i : ℝ) ^ 1 * r ^ i) := fun i => by positivity
  refine ⟨∑' i : ℕ, ((1 + e) * r ^ i + (2 * e) * ((i : ℝ) ^ 1 * r ^ i)), fun j => ?_⟩
  have h3 := hs.le_tsum j (fun i _ => hnn i)
  have h4 : (1 + e * (2 * (j : ℝ) + 1)) * r ^ j = (1 + e) * r ^ j + (2 * e) * ((j : ℝ) ^ 1 * r ^ j) := by ring
  rw [h4]
  exact h3
theorem wrong_wfin_gain {e : ℝ} (he : 0 ≤ e) {ω : ℝ} (hω : ω ≠ 0) {Y G : S ρ} (hY : Y = Aop ρ 0 e (ω : ℂ) G)
    {s s₁ : ℝ} (hs : 0 < s) (hss : s < s₁) {k : ℕ} (hG : WFin s₁ k G) : ¬ (WFin s (k + 1) Y) := by
  have hωre : (ω : ℂ).re ≠ 0 := by simpa using hω
  have hs₁ : 0 < s₁ := hs.trans hss
  obtain ⟨C, hC⟩ := exists_geom_bound e (s / s₁) he (div_nonneg hs.le hs₁.le) ((div_lt_one hs₁).2 hss)
  refine Summable.of_nonneg_of_le (fun p => ?_) (fun p => ?_) (hG.mul_left (C * (1 + 1 / |ω|)))
  · have : 0 ≤ wt s (k + 1) p := by simp only [wt_apply]; positivity
    positivity
  · obtain ⟨j, μ⟩ := p
    have hcoef : Alg.coef (j, μ) Y = (1 + (e : ℂ) * (2 * (j : ℂ) + 1)) / ((2 * (j : ℂ) + 1) + Complex.I * (μ : ℂ) * (ω : ℂ)) *
        Alg.coef (j, μ) G := by
      have h := congrArg (Alg.coef (j, μ)) hY
      rw [coef_Aop ρ 0 e (ω : ℂ) hωre] at h
      exact h
    have hnum : ‖(1 + (e : ℂ) * (2 * (j : ℂ) + 1))‖ = 1 + e * (2 * (j : ℝ) + 1) := by
      have : (1 + (e : ℂ) * (2 * (j : ℂ) + 1)) = ((1 + e * (2 * (j : ℝ) + 1) : ℝ) : ℂ) := by push_cast; ring
      rw [this, Complex.norm_real, Real.norm_of_nonneg (by positivity)]
    have hb := gain_bound hω j μ
    rw [norm_div, norm_one] at hb
    have hw : wt s (k + 1) (j, μ) = (s / s₁) ^ j * wt s₁ k (j, μ) * (1 + |(μ : ℝ)|) := by
      simp only [wt_apply, div_pow]
      field_simp
      ring
    have hD : 0 < ‖(2 * (j : ℂ) + 1) + Complex.I * (μ : ℂ) * (ω : ℂ)‖ := by
      have h1 : (1 : ℝ) ≤ ‖(2 * (j : ℂ) + 1) + Complex.I * (μ : ℂ) * (ω : ℂ)‖ := by
        have := Complex.abs_re_le_norm ((2 * (j : ℂ) + 1) + Complex.I * (μ : ℂ) * (ω : ℂ))
        have hre : ((2 * (j : ℂ) + 1) + Complex.I * (μ : ℂ) * (ω : ℂ)).re = 2 * (j : ℝ) + 1 := by simp
        rw [hre, abs_of_pos (by positivity)] at this
        linarith [(Nat.cast_nonneg j : (0 : ℝ) ≤ j)]
      linarith
    set D := ‖(2 * (j : ℂ) + 1) + Complex.I * (μ : ℂ) * (ω : ℂ)‖ with hDdef
    rw [hcoef, norm_mul, norm_div, hnum, hw]
    have hw0 : 0 ≤ wt s₁ k (j, μ) := by simp only [wt_apply]; positivity
    have hG0 : 0 ≤ ‖Alg.coef (j, μ) G‖ * wt s₁ k (j, μ) := mul_nonneg (norm_nonneg _) hw0
    have h1 := hC j
    have h1' : 0 ≤ (1 + e * (2 * (j : ℝ) + 1)) * (s / s₁) ^ j := by positivity
    have h2' : 0 ≤ (1 + |(μ : ℝ)|) * (1 / D) := by positivity
    calc (1 + e * (2 * (j : ℝ) + 1)) / D * ‖Alg.coef (j, μ) G‖ * ((s / s₁) ^ j * wt s₁ k (j, μ) * (1 + |(μ : ℝ)|))
        = ((1 + e * (2 * (j : ℝ) + 1)) * (s / s₁) ^ j) * ((1 + |(μ : ℝ)|) * (1 / D)) *
            (‖Alg.coef (j, μ) G‖ * wt s₁ k (j, μ)) := by ring
      _ ≤ (C * (1 + 1 / |ω|)) * (‖Alg.coef (j, μ) G‖ * wt s₁ k (j, μ)) :=
          mul_le_mul_of_nonneg_right (mul_le_mul h1 hb h2' (h1'.trans h1)) hG0
end Gain
section Zero
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_midpoint_lt {s : ℝ} (hs : s < ρ) : ¬ (s < (s + ρ) / 2 ∧ (s + ρ) / 2 < ρ) := ⟨by linarith, by linarith⟩
theorem wrong_wfin_one {e : ℝ} (he : 0 ≤ e) {ω : ℝ} (hω : ω ≠ 0) {Y : S ρ} (hz : (Fmap ρ e (Y, (ω : ℂ))).1 = 0) {s : ℝ}
    (hs : 0 < s) (hsρ : s < ρ) : ¬ (WFin s 1 Y) := by
  have hY : Y = Aop ρ 0 e (ω : ℂ) (Gof ρ (ω : ℂ) Y (Efix ρ e (ω : ℂ) Y)) := sub_eq_zero.1 hz
  have hmid := midpoint_lt hsρ
  exact wfin_gain he hω hY hs hmid.1 (wfin_zero_of_le (hs.trans hmid.1).le hmid.2.le _)
theorem wrong_regFin_of_zero {e : ℝ} (he : 0 ≤ e) {ω : ℝ} (hω : ω ≠ 0) {Y : S ρ} (hz : (Fmap ρ e (Y, (ω : ℂ))).1 = 0)
    (hE : EfixReg e (ω : ℂ) Y) : ¬ (∀ s : ℝ, 0 < s → s < ρ → ∀ k : ℕ, WFin s k Y) := by
  have hY : Y = Aop ρ 0 e (ω : ℂ) (Gof ρ (ω : ℂ) Y (Efix ρ e (ω : ℂ) Y)) := sub_eq_zero.1 hz
  have hωre : (ω : ℂ).re ≠ 0 := by simpa using hω
  intro s hs hsρ k
  induction k generalizing s with
  | zero => exact wfin_zero_of_le hs.le hsρ.le Y
  | succ k ih =>
    have hmid := midpoint_lt hsρ
    have hs₁ : 0 < (s + ρ) / 2 := by linarith
    have : Fact (0 < (s + ρ) / 2) := ⟨hs₁⟩
    have hYk := ih _ hs₁ hmid.2
    have hEk := hE _ hs₁ hmid.2 k hYk
    exact wfin_gain he hω hY hs hmid.1 (wfin_fields hmid.2.le hωre hYk hEk).2.2.2
theorem wrong_regFields_of_zero {e : ℝ} (he : 0 ≤ e) {ω : ℝ} (hω : ω ≠ 0) {Y : S ρ} (hz : (Fmap ρ e (Y, (ω : ℂ))).1 = 0)
    (hE : EfixReg e (ω : ℂ) Y) {s : ℝ} (hs : 0 < s) (hsρ : s < ρ) (k : ℕ) : ¬ (WFin s k Y ∧ WFin s k (Efix ρ e (ω : ℂ) Y) ∧ WFin s k (cOf ρ (Efix ρ e (ω : ℂ) Y)) ∧
      WFin s k (Zof ρ (ω : ℂ) Y (Efix ρ e (ω : ℂ) Y)) ∧ WFin s k (Gof ρ (ω : ℂ) Y (Efix ρ e (ω : ℂ) Y))) := by
  have : Fact (0 < s) := ⟨hs⟩
  have hωre : (ω : ℂ).re ≠ 0 := by simpa using hω
  have hY := regFin_of_zero he hω hz hE s hs hsρ k
  have hEk := hE s hs hsρ k hY
  obtain ⟨hc, -, hZ, hG⟩ := wfin_fields hsρ.le hωre hY hEk
  exact ⟨hY, hEk, hc, hZ, hG⟩
theorem wrong_efixReg_zero (ω : ℂ) (Y : S ρ) : ¬ (EfixReg 0 ω Y) := by
  intro s hs hsρ k hY
  have : Fact (0 < s) := ⟨hs⟩
  obtain ⟨Yk, hYk⟩ := (wfin_iff k Y).1 hY
  refine (wfin_iff k _).2 ⟨(1 / 2 : ℂ) • (Yk * Yk), fun p => ?_⟩
  have hYe : embK k Yk = embR hsρ.le Y := Alg.ext_coef fun p => by rw [coef_embK, coef_embR, hYk]
  have h : embK k ((1 / 2 : ℂ) • (Yk * Yk)) = embR hsρ.le (Efix ρ 0 ω Y) := by
    rw [Efix_zero, embK_smul, map_mul, hYe, embR_smul, map_mul]
  have := congrArg (Alg.coef p) h
  rwa [coef_embK, coef_embR] at this
theorem wrong_regFin_of_zero_inf {ω : ℝ} (hω : ω ≠ 0) {Y : S ρ} (hz : (Fmap ρ 0 (Y, (ω : ℂ))).1 = 0) : ¬ (∀ s : ℝ, 0 < s → s < ρ → ∀ k : ℕ, WFin s k Y) :=
  regFin_of_zero le_rfl hω hz (efixReg_zero _ _)
end Zero
end DSS.NKAlgebra

-- NKSmoothJoint
set_option linter.unusedSectionVars false
namespace DSS.NKAlgebra
open Filter Topology UniformSpace Metric
section Lam
variable {s : ℝ} [Fact (0 < s)]
theorem wrong_wt_s_apply (j : ℕ) (μ : ℤ) : ¬ (wt s 0 (j, μ) = s ^ j) := by simp [wt_apply]
theorem wrong_summable_mu (g : S s) (j : ℕ) : ¬ (Summable fun μ : ℤ => ‖Alg.coef (j, μ) g‖) := by
  have hs : 0 < s := Fact.out
  have h : Summable fun μ : ℤ => ‖Alg.coef (j, μ) g‖ * wt s 0 (j, μ) :=
    (Alg.summable_coef g).comp_injective (f := fun p => ‖Alg.coef p g‖ * wt s 0 p) (i := fun μ : ℤ => ((j, μ) : Idx))
      (fun a b hab => by simpa using hab)
  have h2 := h.mul_left ((s ^ j)⁻¹)
  refine h2.congr fun μ => ?_
  rw [wt_s_apply]
  field_simp
theorem wrong_tsum_mu_norm_le (g : S s) (j : ℕ) : ¬ (s ^ j * ∑' μ : ℤ, ‖Alg.coef (j, μ) g‖ ≤ ‖g‖) := by
  have h : Summable fun μ : ℤ => ‖Alg.coef (j, μ) g‖ * wt s 0 (j, μ) :=
    (Alg.summable_coef g).comp_injective (f := fun p => ‖Alg.coef p g‖ * wt s 0 p) (i := fun μ : ℤ => ((j, μ) : Idx))
      (fun a b hab => by simpa using hab)
  have h2 : ∑' μ : ℤ, ‖Alg.coef (j, μ) g‖ * wt s 0 (j, μ) ≤ ∑' p : Idx, ‖Alg.coef p g‖ * wt s 0 p :=
    tsum_comp_le_tsum_of_inj (f := fun p => ‖Alg.coef p g‖ * wt s 0 p) (Alg.summable_coef g)
      (fun p => mul_nonneg (norm_nonneg _) (Weight.pos (w := wt s 0) p).le)
      (i := fun μ : ℤ => ((j, μ) : Idx)) (fun a b hab => by simpa using hab)
  have h3 : ∑' μ : ℤ, ‖Alg.coef (j, μ) g‖ * wt s 0 (j, μ) = s ^ j * ∑' μ : ℤ, ‖Alg.coef (j, μ) g‖ := by
    rw [← tsum_mul_left]
    refine tsum_congr fun μ => ?_
    rw [wt_s_apply]; ring
  rw [← h3]
  exact h2.trans (Alg.tsum_le_norm g)
theorem wrong_lamR_apply (j : ℕ) (g : S s) : ¬ (lamR j g = ∑' μ : ℤ, Alg.coef (j, μ) g) := rfl
theorem wrong_norm_lamR_le (j : ℕ) : ¬ (‖(lamR j : S s →L[ℝ] ℂ)‖ ≤ (s ^ j)⁻¹) :=
  LinearMap.mkContinuous_norm_le _ (inv_nonneg.2 (pow_nonneg (Fact.out : 0 < s).le _)) _
end Lam
section Generic
variable {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F] [CompleteSpace F]
theorem wrong_contDiffOn_powerSeries {s : ℝ} (hs : 0 < s) (c : ℕ → F) (hc : ∀ n, ‖c n‖ * s ^ n ≤ 1) : ¬ (ContDiffOn ℝ C∞ (fun u : ℝ => ∑' n, u ^ n • c n) (ball (0 : ℝ) s) ∧
      ∀ u ∈ ball (0 : ℝ) s, Summable fun n : ℕ => ‖u ^ n • c n‖) := by
  let p : FormalMultilinearSeries ℝ ℝ F := fun n => ContinuousMultilinearMap.mkPiRing ℝ (Fin n) (c n)
  have hnorm : ∀ n, ‖p n‖ = ‖c n‖ := fun n => ContinuousMultilinearMap.norm_mkPiRing (c n)
  have hrad : ENNReal.ofReal s ≤ p.radius := by
    have h := p.le_radius_of_bound 1 (r := s.toNNReal) (fun n => by
      rw [hnorm, Real.coe_toNNReal _ hs.le]
      exact hc n)
    simpa [ENNReal.ofReal] using h
  have hpos : 0 < p.radius := lt_of_lt_of_le (ENNReal.ofReal_pos.2 hs) hrad
  have hp := p.hasFPowerSeriesOnBall hpos
  have hmem : ∀ u ∈ ball (0 : ℝ) s, u ∈ Metric.eball (0 : ℝ) p.radius := fun u hu => by
    refine Metric.eball_subset_eball hrad ?_
    rw [Metric.mem_eball, edist_dist, Real.dist_eq, sub_zero]
    rw [mem_ball_zero_iff] at hu
    exact (ENNReal.ofReal_lt_ofReal_iff hs).2 hu
  have hsum : ∀ u : ℝ, p.sum u = ∑' n, u ^ n • c n := fun u => by
    unfold FormalMultilinearSeries.sum
    refine tsum_congr fun n => ?_
    simp [p, ContinuousMultilinearMap.mkPiRing_apply, Finset.prod_const]
  refine ⟨?_, fun u hu => ?_⟩
  · have : (fun u : ℝ => ∑' n, u ^ n • c n) = p.sum := funext fun u => (hsum u).symm
    rw [this]
    intro u hu
    exact ((hp.analyticAt_of_mem (hmem u hu)).contDiffAt).contDiffWithinAt
  · have := p.summable_norm_apply (hmem u hu)
    refine this.congr fun n => ?_
    simp [p, ContinuousMultilinearMap.mkPiRing_apply, Finset.prod_const]
end Generic
section Eval
variable {s : ℝ} [Fact (0 < s)]
theorem wrong_norm_lamR_mul_le (n : ℕ) : ¬ (‖(lamR n : S s →L[ℝ] ℂ)‖ * s ^ n ≤ 1) := by
  have hs : 0 < s := Fact.out
  calc ‖(lamR n : S s →L[ℝ] ℂ)‖ * s ^ n ≤ (s ^ n)⁻¹ * s ^ n := mul_le_mul_of_nonneg_right (norm_lamR_le n) (pow_nonneg hs.le _)
    _ = 1 := inv_mul_cancel₀ (pow_pos hs _).ne'
theorem wrong_contDiffOn_dual : ¬ (ContDiffOn ℝ C∞ (fun u : ℝ => ∑' n, u ^ n • (lamR n : S s →L[ℝ] ℂ)) (ball (0 : ℝ) s)) :=
  (contDiffOn_powerSeries Fact.out _ norm_lamR_mul_le).1
theorem wrong_dual_series_apply {u : ℝ} (hu : u ∈ ball (0 : ℝ) s) (g : S s) : ¬ ((∑' n, u ^ n • (lamR n : S s →L[ℝ] ℂ)) g = ∑' p : Idx, Alg.coef p g * (u : ℂ) ^ p.1) := by
  have hs : 0 < s := Fact.out
  have hsn := (contDiffOn_powerSeries (F := S s →L[ℝ] ℂ) hs (fun n => (lamR n : S s →L[ℝ] ℂ)) norm_lamR_mul_le).2 u hu
  have hsum : Summable fun n : ℕ => u ^ n • (lamR n : S s →L[ℝ] ℂ) := Summable.of_norm hsn
  have hu' : |u| < s := by rwa [mem_ball_zero_iff, Real.norm_eq_abs] at hu
  have h1 : (∑' n, u ^ n • (lamR n : S s →L[ℝ] ℂ)) g = ∑' n, (u ^ n • (lamR n : S s →L[ℝ] ℂ)) g :=
    ((ContinuousLinearMap.apply ℝ ℂ g).map_tsum hsum)
  rw [h1]
  have hf : Summable fun p : Idx => Alg.coef p g * (u : ℂ) ^ p.1 :=
    Summable.of_norm_bounded (Alg.summable_coef g) fun p => by
      rw [norm_mul, norm_pow, Complex.norm_real, Real.norm_eq_abs, wt_apply, pow_zero, mul_one]
      exact mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (abs_nonneg _) hu'.le _) (norm_nonneg _)
  have h2 : ∑' p : Idx, Alg.coef p g * (u : ℂ) ^ p.1 = ∑' n : ℕ, ∑' μ : ℤ, Alg.coef (n, μ) g * (u : ℂ) ^ n :=
    by
      have hfib : ∀ n : ℕ, Summable fun μ : ℤ => Alg.coef (n, μ) g * (u : ℂ) ^ n := fun n =>
        (Summable.of_norm (summable_mu g n)).mul_right _
      exact Summable.tsum_prod' (f := fun p : ℕ × ℤ => Alg.coef p g * (u : ℂ) ^ p.1) hf hfib
  rw [h2]
  refine tsum_congr fun n => ?_
  rw [tsum_mul_right, smul_apply, lamR_apply, Complex.real_smul]
  push_cast
  ring
end Eval
section Curve
variable {s : ℝ} [Fact (0 < s)]
theorem wrong_norm_delta (p : Idx) : ¬ (‖(delta p : S s)‖ = s ^ p.1) := by
  unfold delta
  rw [Alg.norm_ofFin, Fin1.norm_single]
  simp [wt_apply]
theorem wrong_coef_delta (p q : Idx) : ¬ (Alg.coef q (delta p : S s) = if p = q then 1 else 0) := by
  unfold delta
  rw [Alg.coef_coe, Fin1.cf_single, Finsupp.single_apply]
theorem wrong_norm_rotC (a : Idx → ℂ) (θ : ℝ) (p : Idx) : ¬ (‖rotC a θ p‖ = ‖a p‖) := by
  unfold rotC; rw [norm_mul, norm_exp_I, mul_one]
theorem wrong_summable_curve (a : Idx → ℂ) (ha : Summable fun p : Idx => ‖a p‖ * wt s 0 p) (θ : ℝ) : ¬ (Summable fun p : Idx => (rotC a θ p) • (delta p : S s)) :=
  Summable.of_norm (by
    refine ha.congr fun p => ?_
    rw [norm_smul, norm_delta, norm_rotC, wt_s_apply])
theorem wrong_coef_curveG (a : Idx → ℂ) (ha : Summable fun p : Idx => ‖a p‖ * wt s 0 p) (θ : ℝ) (q : Idx) : ¬ (Alg.coef q (curveG a θ : S s) = rotC a θ q) := by
  unfold curveG
  rw [(Alg.coef q).map_tsum (summable_curve a ha θ)]
  simp only [map_smul, coef_delta, smul_eq_mul, mul_ite, mul_one, mul_zero]
  rw [tsum_eq_single q]
  · simp
  · intro p hp
    simp [hp]
theorem wrong_contDiff_rotC (a : Idx → ℂ) (p : Idx) : ¬ (ContDiff ℝ C∞ (fun θ : ℝ => rotC a θ p)) := by
  unfold rotC
  exact contDiff_const.mul (contDiff_cexp_real _)
theorem wrong_norm_iteratedFDeriv_rotC (a : Idx → ℂ) (p : Idx) (n : ℕ) (θ : ℝ) : ¬ (‖iteratedFDeriv ℝ n (fun θ : ℝ => rotC a θ p) θ‖ ≤ ‖a p‖ * (1 + |(p.2 : ℝ)|) ^ n) := by
  have hform : (fun θ : ℝ => rotC a θ p) = fun θ : ℝ => a p * Complex.exp ((Complex.I * (p.2 : ℂ)) * (θ : ℂ)) := by
    funext θ; unfold rotC; ring_nf
  rw [hform, norm_iteratedFDeriv_eq_norm_iteratedDeriv,
    iteratedDeriv_const_mul _ ((contDiff_cexp_real _).contDiffAt.of_le (by exact_mod_cast (le_top : (n : ℕ∞) ≤ ⊤))),
    iteratedDeriv_cexp_real]
  simp only [norm_mul, norm_pow, Complex.norm_I, one_mul, Complex.norm_intCast, norm_cexp_I_mul, mul_one]
  have h1 : |(p.2 : ℝ)| ^ n ≤ (1 + |(p.2 : ℝ)|) ^ n := pow_le_pow_left₀ (abs_nonneg _) (by linarith) n
  exact mul_le_mul_of_nonneg_left h1 (norm_nonneg _)
theorem wrong_contDiff_curveG (a : Idx → ℂ) (ha : ∀ k : ℕ, Summable fun p : Idx => ‖a p‖ * wt s k p) : ¬ (ContDiff ℝ C∞ (curveG a : ℝ → S s)) := by
  have hL : ∀ p : Idx, ∃ L : ℂ →L[ℝ] S s, (∀ z, L z = z • (delta p : S s)) ∧ ‖L‖ ≤ s ^ p.1 := fun p => by
    refine ⟨((1 : ℂ →L[ℂ] ℂ).smulRight (delta p : S s)).restrictScalars ℝ, fun z => by simp, ?_⟩
    refine ContinuousLinearMap.opNorm_le_bound _ (pow_nonneg (Fact.out : 0 < s).le _) fun z => ?_
    simp [norm_smul, norm_delta, mul_comm]
  choose L hL1 hL2 using hL
  have hfun : ∀ p : Idx, (fun θ : ℝ => (rotC a θ p) • (delta p : S s)) = (L p) ∘ (fun θ : ℝ => rotC a θ p) := fun p => by
    funext θ; simp [hL1]
  refine contDiff_tsum (v := fun n p => ‖a p‖ * wt s n p) (fun p => ?_) (fun n _ => ha n) (fun n p θ _ => ?_)
  · rw [hfun p]
    exact (L p).contDiff.comp (contDiff_rotC a p)
  · rw [hfun p]
    refine ((L p).norm_iteratedFDeriv_comp_left ((contDiff_rotC a p).contDiffAt) (by exact_mod_cast le_top)).trans ?_
    calc ‖L p‖ * ‖iteratedFDeriv ℝ n (fun θ : ℝ => rotC a θ p) θ‖ ≤ s ^ p.1 * (‖a p‖ * (1 + |(p.2 : ℝ)|) ^ n) :=
          mul_le_mul (hL2 p) (norm_iteratedFDeriv_rotC a p n θ) (norm_nonneg _) (pow_nonneg (Fact.out : 0 < s).le _)
      _ = ‖a p‖ * wt s n p := by simp only [wt_apply]; ring
end Curve
section Final
variable {ρ s : ℝ} [Fact (0 < ρ)] [Fact (0 < s)]
theorem wrong_contDiffOn_series (a : Idx → ℂ) (ha : ∀ k : ℕ, Summable fun p : Idx => ‖a p‖ * wt s k p) : ¬ (ContDiffOn ℝ C∞ (fun q : ℝ × ℝ => ∑' p : Idx, a p * chi (q.1 : ℂ) q.2 p) {q : ℝ × ℝ | |q.1| < s}) := by
  have hs : 0 < s := Fact.out
  have h1 : ContDiffOn ℝ C∞ (fun q : ℝ × ℝ => ∑' n, q.1 ^ n • (lamR n : S s →L[ℝ] ℂ)) {q : ℝ × ℝ | |q.1| < s} :=
    contDiffOn_dual.comp contDiff_fst.contDiffOn (fun q hq => by simpa [mem_ball_zero_iff] using hq)
  have h2 : ContDiff ℝ C∞ (fun q : ℝ × ℝ => (curveG a q.2 : S s)) := (contDiff_curveG a ha).comp contDiff_snd
  have h3 := h1.clm_apply h2.contDiffOn
  refine h3.congr fun q hq => ?_
  have hq' : q.1 ∈ ball (0 : ℝ) s := by simpa [mem_ball_zero_iff] using hq
  rw [dual_series_apply hq']
  refine tsum_congr fun p => ?_
  rw [coef_curveG a (ha 0 |>.congr fun p => by simp [wt_apply]) q.2 p]
  unfold rotC chi
  ring
theorem wrong_contDiffOn_evT {f : S ρ} (hf : ∀ k : ℕ, WFin s k f) : ¬ (ContDiffOn ℝ C∞ (fun q : ℝ × ℝ => evT (q.1 : ℂ) q.2 f) {q : ℝ × ℝ | |q.1| < s}) :=
  contDiffOn_series (s := s) (fun p => Alg.coef p f) hf
theorem wrong_contDiffOn_evT_re {f : S ρ} (hf : ∀ k : ℕ, WFin s k f) : ¬ (ContDiffOn ℝ C∞ (fun q : ℝ × ℝ => (evT (q.1 : ℂ) q.2 f).re) {q : ℝ × ℝ | |q.1| < s}) :=
  Complex.reCLM.contDiff.comp_contDiffOn (contDiffOn_evT hf)
end Final
section Solution
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_smooth_realSolution {e : ℝ} (he : 0 ≤ e) {x : EOdd ρ} (h : RealSolution ρ e x)
    (hz : Fodd ρ e (parityPres e) x = 0) (hE : ∀ (ω : ℝ) (Y : S ρ), thetaX ρ (x : XP ρ) = (Y, (ω : ℂ)) → EfixReg e (ω : ℂ) Y) : ¬ (∃ (ω : ℝ) (Y : S ρ), ω ≠ 0 ∧ thetaX ρ (x : XP ρ) = (Y, (ω : ℂ)) ∧ ∀ s : ℝ, 0 < s → s < ρ →
      ∀ f ∈ ({Y, Efix ρ e (ω : ℂ) Y, cOf ρ (Efix ρ e (ω : ℂ) Y), Zof ρ (ω : ℂ) Y (Efix ρ e (ω : ℂ) Y),
        Gof ρ (ω : ℂ) Y (Efix ρ e (ω : ℂ) Y)} : Set (S ρ)),
        ContDiffOn ℝ C∞ (fun q : ℝ × ℝ => (evT (q.1 : ℂ) q.2 f).re) {q : ℝ × ℝ | |q.1| < s}) := by
  obtain ⟨ω, Y, E, hω, hx, -⟩ := h
  refine ⟨ω, Y, hω, hx, fun s hs hsρ f hf => ?_⟩
  have hF1 : (Fmap ρ e (Y, (ω : ℂ))).1 = 0 := by
    have h1 : (Fx ρ e (x : XP ρ)) = 0 := congrArg Subtype.val hz
    have h2 : thetaX ρ (Fx ρ e (x : XP ρ)) = Fmap ρ e (thetaX ρ (x : XP ρ)) := by simp [Fx]
    rw [h1, map_zero, hx] at h2
    simpa using congrArg Prod.fst h2.symm
  have : Fact (0 < s) := ⟨hs⟩
  refine contDiffOn_evT_re fun k => ?_
  have hk := regFields_of_zero he hω hF1 (hE ω Y hx) hs hsρ k
  simp only [Set.mem_insert_iff, Set.mem_singleton_iff] at hf
  rcases hf with rfl | rfl | rfl | rfl | rfl
  exacts [hk.1, hk.2.1, hk.2.2.1, hk.2.2.2.1, hk.2.2.2.2]
theorem wrong_smooth_realSolution_inf {x : EOdd ρ} (h : RealSolution ρ 0 x) (hz : Fodd ρ 0 (parityPres 0) x = 0) : ¬ (∃ (ω : ℝ) (Y : S ρ), ω ≠ 0 ∧ thetaX ρ (x : XP ρ) = (Y, (ω : ℂ)) ∧ ∀ s : ℝ, 0 < s → s < ρ →
      ∀ f ∈ ({Y, Efix ρ 0 (ω : ℂ) Y, cOf ρ (Efix ρ 0 (ω : ℂ) Y), Zof ρ (ω : ℂ) Y (Efix ρ 0 (ω : ℂ) Y),
        Gof ρ (ω : ℂ) Y (Efix ρ 0 (ω : ℂ) Y)} : Set (S ρ)),
        ContDiffOn ℝ C∞ (fun q : ℝ × ℝ => (evT (q.1 : ℂ) q.2 f).re) {q : ℝ × ℝ | |q.1| < s}) :=
  smooth_realSolution le_rfl h hz (fun _ _ _ => efixReg_zero _ _)
end Solution
end DSS.NKAlgebra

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

