import DSS.NKSmoothFin
import DSS.NKSmoothJoint
import DSS.NKBoxArith
import DSS.NKColumns
import DSS.NKIdFin
import DSS.NKRot
import DSS.NKEfixIFT
import DSS.NKFinalSmooth

/-!
#1329 (leansmooth, proof/FORMAL.md rows 73 to 75): for every theorem of `DSS/NKSmoothFin.lean`, `DSS/NKSmoothJoint.lean`, a copy `wrong_<name>` whose
conclusion `P` is replaced by `¬ P`, under the proof script of the true theorem. This file must NOT compile.
From `lean/`:

    lake env lean review/MustFail_leansmooth.lean     -- exit 1, with 49 errors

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
local notation "C∞" => ((⊤ : ℕ∞) : WithTop ℕ∞)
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
theorem wrong_contDiff_curveG_N (a : Idx → ℂ) (N : ℕ∞) (ha : ∀ k : ℕ, (k : ℕ∞) ≤ N → Summable fun p : Idx => ‖a p‖ * wt s k p) : ¬ (ContDiff ℝ N (curveG a : ℝ → S s)) := by
  have hL : ∀ p : Idx, ∃ L : ℂ →L[ℝ] S s, (∀ z, L z = z • (delta p : S s)) ∧ ‖L‖ ≤ s ^ p.1 := fun p => by
    refine ⟨((1 : ℂ →L[ℂ] ℂ).smulRight (delta p : S s)).restrictScalars ℝ, fun z => by simp, ?_⟩
    refine ContinuousLinearMap.opNorm_le_bound _ (pow_nonneg (Fact.out : 0 < s).le _) fun z => ?_
    simp [norm_smul, norm_delta, mul_comm]
  choose L hL1 hL2 using hL
  have hle : ((N : ℕ∞) : WithTop ℕ∞) ≤ C∞ := by exact_mod_cast le_top
  have hfun : ∀ p : Idx, (fun θ : ℝ => (rotC a θ p) • (delta p : S s)) = (L p) ∘ (fun θ : ℝ => rotC a θ p) := fun p => by
    funext θ; simp [hL1]
  refine contDiff_tsum (v := fun n p => ‖a p‖ * wt s n p) (fun p => ?_) ha (fun n p θ hn => ?_)
  · rw [hfun p]
    exact (L p).contDiff.comp ((contDiff_rotC a p).of_le hle)
  · rw [hfun p]
    have hn' : ((n : ℕ) : WithTop ℕ∞) ≤ ((N : ℕ∞) : WithTop ℕ∞) := by exact_mod_cast hn
    refine ((L p).norm_iteratedFDeriv_comp_left (((contDiff_rotC a p).of_le hle).contDiffAt) hn').trans ?_
    calc ‖L p‖ * ‖iteratedFDeriv ℝ n (fun θ : ℝ => rotC a θ p) θ‖ ≤ s ^ p.1 * (‖a p‖ * (1 + |(p.2 : ℝ)|) ^ n) :=
          mul_le_mul (hL2 p) (norm_iteratedFDeriv_rotC a p n θ) (norm_nonneg _) (pow_nonneg (Fact.out : 0 < s).le _)
      _ = ‖a p‖ * wt s n p := by simp only [wt_apply]; ring
theorem wrong_contDiff_curveG (a : Idx → ℂ) (ha : ∀ k : ℕ, Summable fun p : Idx => ‖a p‖ * wt s k p) : ¬ (ContDiff ℝ C∞ (curveG a : ℝ → S s)) :=
  contDiff_curveG_N a ⊤ fun k _ => ha k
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
    (hz : Fodd ρ e (parityPres e) x = 0) (hE : ∀ (ω : ℝ) (Y : S ρ), ω ≠ 0 → thetaX ρ (x : XP ρ) = (Y, (ω : ℂ)) → EfixReg e (ω : ℂ) Y) : ¬ (∃ (ω : ℝ) (Y : S ρ), ω ≠ 0 ∧ thetaX ρ (x : XP ρ) = (Y, (ω : ℂ)) ∧ ∀ s : ℝ, 0 < s → s < ρ →
      ∀ f ∈ ({Y, Efix ρ e (ω : ℂ) Y, cOf ρ (Efix ρ e (ω : ℂ) Y), Zof ρ (ω : ℂ) Y (Efix ρ e (ω : ℂ) Y),
        Gof ρ (ω : ℂ) Y (Efix ρ e (ω : ℂ) Y)} : Set (S ρ)),
        (∀ k : ℕ, WFin s k f) ∧ ContDiffOn ℝ C∞ (fun q : ℝ × ℝ => (evT (q.1 : ℂ) q.2 f).re) {q : ℝ × ℝ | |q.1| < s}) := by
  obtain ⟨ω, Y, E, hω, hx, -⟩ := h
  refine ⟨ω, Y, hω, hx, fun s hs hsρ f hf => ?_⟩
  have hF1 : (Fmap ρ e (Y, (ω : ℂ))).1 = 0 := by
    have h1 : (Fx ρ e (x : XP ρ)) = 0 := congrArg Subtype.val hz
    have h2 : thetaX ρ (Fx ρ e (x : XP ρ)) = Fmap ρ e (thetaX ρ (x : XP ρ)) := by simp [Fx]
    rw [h1, map_zero, hx] at h2
    simpa using congrArg Prod.fst h2.symm
  have : Fact (0 < s) := ⟨hs⟩
  have hall : ∀ k : ℕ, WFin s k f := fun k => by
    have hk := regFields_of_zero he hω hF1 (hE ω Y hω hx) hs hsρ k
    simp only [Set.mem_insert_iff, Set.mem_singleton_iff] at hf
    rcases hf with rfl | rfl | rfl | rfl | rfl
    exacts [hk.1, hk.2.1, hk.2.2.1, hk.2.2.2.1, hk.2.2.2.2]
  exact ⟨hall, contDiffOn_evT_re hall⟩
theorem wrong_smooth_realSolution_inf {x : EOdd ρ} (h : RealSolution ρ 0 x) (hz : Fodd ρ 0 (parityPres 0) x = 0) : ¬ (∃ (ω : ℝ) (Y : S ρ), ω ≠ 0 ∧ thetaX ρ (x : XP ρ) = (Y, (ω : ℂ)) ∧ ∀ s : ℝ, 0 < s → s < ρ →
      ∀ f ∈ ({Y, Efix ρ 0 (ω : ℂ) Y, cOf ρ (Efix ρ 0 (ω : ℂ) Y), Zof ρ (ω : ℂ) Y (Efix ρ 0 (ω : ℂ) Y),
        Gof ρ (ω : ℂ) Y (Efix ρ 0 (ω : ℂ) Y)} : Set (S ρ)),
        (∀ k : ℕ, WFin s k f) ∧ ContDiffOn ℝ C∞ (fun q : ℝ × ℝ => (evT (q.1 : ℂ) q.2 f).re) {q : ℝ × ℝ | |q.1| < s}) :=
  smooth_realSolution le_rfl h hz (fun _ _ _ _ => efixReg_zero _ _)
end Solution
end DSS.NKAlgebra

