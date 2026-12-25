import DSS.NKReal
import DSS.NKFieldWF
import DSS.NKCenterData
import DSS.NKCenters
import DSS.NKNodes
import DSS.NKSmooth
import DSS.NKCheb
import DSS.NKBern
import DSS.NKSzego
import DSS.NKBoxStep
import DSS.NKFinalReal

/-!
#1329 (leanreal, proof/FORMAL.md rows 64 to 66): for every theorem of `DSS/NKSmooth.lean`, `DSS/NKCheb.lean`, a copy `wrong_<name>` whose
conclusion `P` is replaced by `¬ P`, under the proof script of the true theorem. This file must NOT compile.
From `lean/`:

    lake env lean review/MustFail_leanreal_4.lean     -- exit 1, with 56 errors

Made by `review/make_mustfail_leanreal.py` from the sources.
-/

-- NKSmooth
set_option linter.unusedSectionVars false
namespace DSS.NKAlgebra
open UniformSpace
section Emb
variable {w w' : Idx → ℝ} [Weight w] [Weight w']
namespace Fin1
theorem wrong_cf_idRH (f : Fin1 w) : ¬ ((Fin1.idRH w w' f).cf = f.cf) := rfl
end Fin1
namespace Fin1
theorem wrong_norm_idRH_le (hle : ∀ p, w' p ≤ w p) (f : Fin1 w) : ¬ (‖Fin1.idRH w w' f‖ ≤ ‖f‖) := by
  rw [Fin1.norm_def, Fin1.norm_def, Fin1.cf_idRH]
  refine Finset.sum_le_sum fun p _ => ?_
  exact mul_le_mul_of_nonneg_left (hle p) (norm_nonneg _)
end Fin1
namespace Fin1
theorem wrong_continuous_idRH (hle : ∀ p, w' p ≤ w p) : ¬ (Continuous (Fin1.idRH w w')) :=
  AddMonoidHomClass.continuous_of_bound (Fin1.idRH w w') 1 fun f => by
    simpa using Fin1.norm_idRH_le hle f
end Fin1
namespace Alg
theorem wrong_emb_coe (hle : ∀ p, w' p ≤ w p) (g : Fin1 w) : ¬ (Alg.emb hle (g : Alg w) = ((Fin1.idRH w w' g : Fin1 w') : Alg w')) :=
  Completion.mapRingHom_coe (Fin1.continuous_idRH hle) g
end Alg
namespace Alg
theorem wrong_continuous_emb (hle : ∀ p, w' p ≤ w p) : ¬ (Continuous (Alg.emb hle)) := Completion.continuous_map
end Alg
namespace Alg
theorem wrong_coef_emb (hle : ∀ p, w' p ≤ w p) (f : Alg w) (p : Idx) : ¬ (Alg.coef p (Alg.emb hle f) = Alg.coef p f) := by
  refine Alg.induction_on (motive := fun f => Alg.coef p (Alg.emb hle f) = Alg.coef p f) ?_ f fun g => ?_
  · exact isClosed_eq ((Alg.coef p).continuous.comp (Alg.continuous_emb hle)) (Alg.coef p).continuous
  · rw [Alg.emb_coe, Alg.coef_coe, Alg.coef_coe, Fin1.cf_idRH]
end Alg
namespace Alg
theorem wrong_norm_emb_le (hle : ∀ p, w' p ≤ w p) (f : Alg w) : ¬ (‖Alg.emb hle f‖ ≤ ‖f‖) := by
  refine Alg.induction_on (motive := fun f => ‖Alg.emb hle f‖ ≤ ‖f‖) ?_ f fun g => ?_
  · exact isClosed_le (continuous_norm.comp (Alg.continuous_emb hle)) continuous_norm
  · rw [Alg.emb_coe, Alg.norm_ofFin, Alg.norm_ofFin]
    exact Fin1.norm_idRH_le hle g
end Alg
end Emb
section OfCoeff
variable {w : Idx → ℝ} [Weight w]
namespace Alg
theorem wrong_exists_ofCoeff (c : Idx → ℂ) (hc : Summable fun p => ‖c p‖ * w p) : ¬ (∃ f : Alg w, ∀ p, Alg.coef p f = c p) := by
  have hs : Summable fun p => ((Fin1.single p (c p) : Fin1 w) : Alg w) :=
    Summable.of_norm (by
      refine hc.congr fun p => ?_
      rw [Alg.norm_ofFin, Fin1.norm_single])
  refine ⟨∑' p, ((Fin1.single p (c p) : Fin1 w) : Alg w), fun q => ?_⟩
  rw [(Alg.coef q).map_tsum hs]
  simp only [Alg.coef_coe, Fin1.cf_single, Finsupp.single_apply]
  rw [tsum_eq_single q]
  · simp
  · intro p hp
    simp [hp]
end Alg
end OfCoeff
section Reg
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_wt_le (k : ℕ) : ¬ (∀ p, wt ρ 0 p ≤ wt ρ k p) := fun p => by
  have hρ := Fact.out (p := 0 < ρ)
  simp only [wt_apply, pow_zero, mul_one]
  have h1 : (1 : ℝ) ≤ (1 + |(p.2 : ℝ)|) ^ k := one_le_pow₀ (by linarith [abs_nonneg (p.2 : ℝ)])
  nlinarith [pow_pos hρ p.1]
theorem wrong_coef_embK (k : ℕ) (f : Sp ρ k) (p : Idx) : ¬ (Alg.coef p (embK k f) = Alg.coef p f) := Alg.coef_emb _ f p
theorem wrong_embK_smul (k : ℕ) (a : ℂ) (f : Sp ρ k) : ¬ (embK k (a • f) = a • embK k f) :=
  Alg.ext_coef fun p => by simp [coef_embK]
theorem wrong_embK_integ (k : ℕ) (f : Sp ρ k) : ¬ (embK k (integ ρ k f) = integ ρ 0 (embK k f)) := by
  refine Alg.ext_coef fun ⟨j, μ⟩ => ?_
  rcases j with _ | j
  · rw [coef_embK, coef_integ_zero, coef_integ_zero]
  · rw [coef_embK, coef_integ, coef_integ, coef_embK]
theorem wrong_embK_Bop (k : ℕ) {ω : ℂ} (hω : ω.re ≠ 0) (f : Sp ρ k) : ¬ (embK k (Bop ρ k ω f) = Bop ρ 0 ω (embK k f)) := by
  refine Alg.ext_coef fun ⟨j, μ⟩ => ?_
  rw [coef_embK, coef_Bop ρ k ω hω, coef_Bop ρ 0 ω hω, coef_embK]
theorem wrong_embK_exp (k : ℕ) (a : Sp ρ k) : ¬ (embK k (NormedSpace.exp a) = NormedSpace.exp (embK k a)) :=
  NormedSpace.map_exp_of_mem_ball (𝕂 := ℂ) (embK k) (Alg.continuous_emb _) a
    ((NormedSpace.expSeries_radius_eq_top ℂ (Sp ρ k)).symm ▸ edist_lt_top _ _)
theorem wrong_embK_cK (k : ℕ) (E : Sp ρ k) : ¬ (embK k (cK k E) = cOf ρ (embK k E)) := by
  unfold cK cOf
  rw [embK_exp, embK_smul, embK_integ]
theorem wrong_gain_bound {ω : ℝ} (hω : ω ≠ 0) (j : ℕ) (μ : ℤ) : ¬ ((1 + |(μ : ℝ)|) * ‖(1 : ℂ) / ((2 * (j : ℂ) + 1) + Complex.I * (μ : ℂ) * (ω : ℂ))‖ ≤ 1 + 1 / |ω|) := by
  have hω0 : 0 < |ω| := abs_pos.2 hω
  set D := ((2 * (j : ℂ) + 1) + Complex.I * (μ : ℂ) * (ω : ℂ)) with hD
  have h1 : (1 : ℝ) ≤ ‖D‖ := by
    have := Complex.abs_re_le_norm D
    have hre : D.re = 2 * (j : ℝ) + 1 := by simp [hD]
    rw [hre, abs_of_pos (by positivity)] at this
    linarith [(Nat.cast_nonneg j : (0 : ℝ) ≤ j)]
  have h2 : |(μ : ℝ)| * |ω| ≤ ‖D‖ := by
    have := Complex.abs_im_le_norm D
    have him : D.im = (μ : ℝ) * ω := by simp [hD]
    rwa [him, abs_mul] at this
  rw [norm_div, norm_one]
  have hpos : 0 < ‖D‖ := by linarith
  rw [mul_one_div, div_le_iff₀ hpos]
  have h3 : 1 / |ω| * ‖D‖ ≥ |(μ : ℝ)| := by
    rw [ge_iff_le, ← sub_nonneg]
    have : 1 / |ω| * ‖D‖ - |(μ : ℝ)| = (‖D‖ - |(μ : ℝ)| * |ω|) / |ω| := by field_simp
    rw [this]; exact div_nonneg (by linarith) hω0.le
  nlinarith
theorem wrong_reg_succ {ω : ℝ} (hω : ω ≠ 0) {Y : S ρ}
    (hY : Y = Aop ρ 0 0 (ω : ℂ) (Gof ρ (ω : ℂ) Y (Efix ρ 0 (ω : ℂ) Y))) (k : ℕ) (hk : ∃ Yk : Sp ρ k, embK k Yk = Y) : ¬ (∃ Yk' : Sp ρ (k + 1), embK (k + 1) Yk' = Y) := by
  have hωre : (ω : ℂ).re ≠ 0 := by simpa using hω
  obtain ⟨Yk, hYk⟩ := hk
  set Ek : Sp ρ k := (1 / 2 : ℂ) • (Yk * Yk) with hEk
  have hE : embK k Ek = Efix ρ 0 (ω : ℂ) Y := by
    rw [Efix_zero, hEk, embK_smul, map_mul, hYk]
  set Wk : Sp ρ k := cK k Ek * Yk with hWk
  set Zk : Sp ρ k := Bop ρ k (ω : ℂ) Wk with hZk
  set Gk : Sp ρ k := cK k Ek * Zk with hGk
  have hG : embK k Gk = Gof ρ (ω : ℂ) Y (Efix ρ 0 (ω : ℂ) Y) := by
    unfold Gof Zof Wof
    rw [hGk, hZk, hWk, map_mul, embK_cK, embK_Bop k hωre, map_mul, embK_cK, hE, hYk]
  have hcoef : ∀ j μ, Alg.coef (j, μ) Y = 1 / ((2 * (j : ℂ) + 1) + Complex.I * (μ : ℂ) * (ω : ℂ)) * Alg.coef (j, μ) Gk := by
    intro j μ
    have h := congrArg (Alg.coef (j, μ)) hY
    rw [coef_Aop ρ 0 0 (ω : ℂ) hωre, ← hG, coef_embK] at h
    simpa using h
  set c : Idx → ℂ := fun p => 1 / ((2 * (p.1 : ℂ) + 1) + Complex.I * (p.2 : ℂ) * (ω : ℂ)) * Alg.coef p Gk with hc
  have hsum : Summable fun p : Idx => ‖c p‖ * wt ρ (k + 1) p := by
    refine Summable.of_nonneg_of_le (fun p => by have := (Weight.pos (w := wt ρ (k + 1)) p); positivity) (fun p => ?_)
      ((Alg.summable_coef Gk).mul_left (1 + 1 / |ω|))
    have hw : wt ρ (k + 1) p = wt ρ k p * (1 + |(p.2 : ℝ)|) := by
      simp only [wt_apply]; ring
    have hb := gain_bound hω p.1 p.2
    rw [hw, hc]
    simp only [norm_mul]
    have hw0 : 0 ≤ wt ρ k p := (Weight.pos (w := wt ρ k) p).le
    calc ‖(1 : ℂ) / ((2 * (p.1 : ℂ) + 1) + Complex.I * (p.2 : ℂ) * (ω : ℂ))‖ * ‖Alg.coef p Gk‖ * (wt ρ k p * (1 + |(p.2 : ℝ)|))
        = ((1 + |(p.2 : ℝ)|) * ‖(1 : ℂ) / ((2 * (p.1 : ℂ) + 1) + Complex.I * (p.2 : ℂ) * (ω : ℂ))‖) * (‖Alg.coef p Gk‖ * wt ρ k p) := by ring
      _ ≤ (1 + 1 / |ω|) * (‖Alg.coef p Gk‖ * wt ρ k p) :=
          mul_le_mul_of_nonneg_right hb (mul_nonneg (norm_nonneg _) hw0)
  obtain ⟨Yk', hYk'⟩ := Alg.exists_ofCoeff (w := wt ρ (k + 1)) c hsum
  refine ⟨Yk', Alg.ext_coef fun ⟨j, μ⟩ => ?_⟩
  rw [coef_embK, hYk', hcoef j μ]
theorem wrong_regAll_of_zero {ω : ℝ} (hω : ω ≠ 0) {Y : S ρ} (hz : (Fmap ρ 0 (Y, (ω : ℂ))).1 = 0) : ¬ (RegAll Y) := by
  have hY : Y = Aop ρ 0 0 (ω : ℂ) (Gof ρ (ω : ℂ) Y (Efix ρ 0 (ω : ℂ) Y)) := sub_eq_zero.1 hz
  intro k
  induction k with
  | zero => exact ⟨Y, Alg.ext_coef fun p => coef_embK 0 Y p⟩
  | succ k ih => exact reg_succ hω hY k ih
theorem wrong_contDiff_ofReal' : ¬ (ContDiff ℝ C∞ (fun t : ℝ => (t : ℂ))) := Complex.ofRealCLM.contDiff
theorem wrong_contDiff_cexp_real (c : ℂ) : ¬ (ContDiff ℝ C∞ (fun t : ℝ => Complex.exp (c * (t : ℂ)))) :=
  Complex.contDiff_exp.comp (contDiff_const.mul contDiff_ofReal')
theorem wrong_iteratedDeriv_cexp_real (c : ℂ) (n : ℕ) : ¬ (iteratedDeriv n (fun t : ℝ => Complex.exp (c * (t : ℂ))) = fun t : ℝ => c ^ n * Complex.exp (c * (t : ℂ))) := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [iteratedDeriv_succ, ih]
    funext t
    have h : HasDerivAt (fun t : ℝ => c ^ n * Complex.exp (c * (t : ℂ))) (c ^ n * (Complex.exp (c * (t : ℂ)) * c)) t := by
      have h1 : HasDerivAt (fun t : ℝ => c * (t : ℂ)) c t := by
        simpa using ((hasDerivAt_id (t : ℝ)).ofReal_comp).const_mul c
      exact (h1.cexp).const_mul (c ^ n)
    rw [h.deriv]; ring
theorem wrong_norm_cexp_I_mul (μ : ℤ) (t : ℝ) : ¬ (‖Complex.exp ((Complex.I * (μ : ℂ)) * (t : ℂ))‖ = 1) := by
  exact norm_exp_I μ t
theorem wrong_contDiff_evT_theta {Y : S ρ} (hY : RegAll Y) {u : ℂ} (hu : ‖u‖ ≤ ρ) : ¬ (ContDiff ℝ C∞ (fun θ : ℝ => evT u θ Y)) := by
  have hρ := Fact.out (p := 0 < ρ)
  have hform : ∀ p : Idx, (fun θ : ℝ => Alg.coef p Y * chi u θ p) =
      fun θ : ℝ => (Alg.coef p Y * u ^ p.1) * Complex.exp ((Complex.I * (p.2 : ℂ)) * (θ : ℂ)) := fun p => by
    funext θ; unfold chi; ring
  have hterm : ∀ p : Idx, ContDiff ℝ C∞ (fun θ : ℝ => Alg.coef p Y * chi u θ p) := fun p => by
    rw [hform p]
    exact contDiff_const.mul (contDiff_cexp_real _)
  have hb : ∀ (n : ℕ) (p : Idx) (θ : ℝ), ‖iteratedFDeriv ℝ n (fun θ : ℝ => Alg.coef p Y * chi u θ p) θ‖ ≤
      ‖Alg.coef p Y‖ * ‖u‖ ^ p.1 * (1 + |(p.2 : ℝ)|) ^ n := fun n p θ => by
    rw [hform p, norm_iteratedFDeriv_eq_norm_iteratedDeriv,
      iteratedDeriv_const_mul _ ((contDiff_cexp_real _).contDiffAt.of_le (by exact_mod_cast (le_top : (n : ℕ∞) ≤ ⊤))), iteratedDeriv_cexp_real]
    simp only [norm_mul, norm_pow, Complex.norm_I, one_mul, Complex.norm_intCast, norm_cexp_I_mul, mul_one]
    have h1 : |(p.2 : ℝ)| ^ n ≤ (1 + |(p.2 : ℝ)|) ^ n :=
      pow_le_pow_left₀ (abs_nonneg _) (by linarith) n
    exact mul_le_mul_of_nonneg_left h1 (by positivity)
  refine contDiff_tsum (v := fun n p => ‖Alg.coef p Y‖ * ρ ^ p.1 * (1 + |(p.2 : ℝ)|) ^ n) hterm (fun n _ => ?_)
    (fun n p θ _ => (hb n p θ).trans ?_)
  · obtain ⟨Yk, hYk⟩ := hY n
    have := Alg.summable_coef Yk
    refine this.congr fun p => ?_
    rw [← hYk, coef_embK]
    simp only [wt_apply]; ring
  · refine mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (norm_nonneg _) hu _)
      (norm_nonneg _)) (by positivity)
theorem wrong_fields_emb {ω : ℝ} (hω : ω ≠ 0) {Y : S ρ} (k : ℕ) (Yk : Sp ρ k) (hYk : embK k Yk = Y) : ¬ (embK k ((1 / 2 : ℂ) • (Yk * Yk)) = Efix ρ 0 (ω : ℂ) Y ∧
    embK k (cK k ((1 / 2 : ℂ) • (Yk * Yk))) = cOf ρ (Efix ρ 0 (ω : ℂ) Y) ∧
    embK k (cK k ((1 / 2 : ℂ) • (Yk * Yk)) * Yk) = Wof ρ Y (Efix ρ 0 (ω : ℂ) Y) ∧
    embK k (Bop ρ k (ω : ℂ) (cK k ((1 / 2 : ℂ) • (Yk * Yk)) * Yk)) = Zof ρ (ω : ℂ) Y (Efix ρ 0 (ω : ℂ) Y) ∧
    embK k (cK k ((1 / 2 : ℂ) • (Yk * Yk)) * Bop ρ k (ω : ℂ) (cK k ((1 / 2 : ℂ) • (Yk * Yk)) * Yk)) =
      Gof ρ (ω : ℂ) Y (Efix ρ 0 (ω : ℂ) Y)) := by
  have hωre : (ω : ℂ).re ≠ 0 := by simpa using hω
  have hE : embK k ((1 / 2 : ℂ) • (Yk * Yk)) = Efix ρ 0 (ω : ℂ) Y := by
    rw [Efix_zero, embK_smul, map_mul, hYk]
  have hc : embK k (cK k ((1 / 2 : ℂ) • (Yk * Yk))) = cOf ρ (Efix ρ 0 (ω : ℂ) Y) := by rw [embK_cK, hE]
  have hW : embK k (cK k ((1 / 2 : ℂ) • (Yk * Yk)) * Yk) = Wof ρ Y (Efix ρ 0 (ω : ℂ) Y) := by
    unfold Wof; rw [map_mul, hc, hYk]
  have hZ : embK k (Bop ρ k (ω : ℂ) (cK k ((1 / 2 : ℂ) • (Yk * Yk)) * Yk)) =
      Zof ρ (ω : ℂ) Y (Efix ρ 0 (ω : ℂ) Y) := by
    unfold Zof; rw [embK_Bop k hωre, hW]
  refine ⟨hE, hc, hW, hZ, ?_⟩
  unfold Gof; rw [map_mul, hc, hZ]
theorem wrong_regAll_fields {ω : ℝ} (hω : ω ≠ 0) {Y : S ρ} (hY : RegAll Y) : ¬ (RegAll (Efix ρ 0 (ω : ℂ) Y) ∧ RegAll (cOf ρ (Efix ρ 0 (ω : ℂ) Y)) ∧ RegAll (Wof ρ Y (Efix ρ 0 (ω : ℂ) Y)) ∧
      RegAll (Zof ρ (ω : ℂ) Y (Efix ρ 0 (ω : ℂ) Y)) ∧ RegAll (Gof ρ (ω : ℂ) Y (Efix ρ 0 (ω : ℂ) Y))) := by
  have key : ∀ k, ∃ Yk : Sp ρ k, embK k Yk = Y := hY
  refine ⟨fun k => ?_, fun k => ?_, fun k => ?_, fun k => ?_, fun k => ?_⟩ <;> obtain ⟨Yk, hYk⟩ := key k <;>
    obtain ⟨h1, h2, h3, h4, h5⟩ := fields_emb hω k Yk hYk
  exacts [⟨_, h1⟩, ⟨_, h2⟩, ⟨_, h3⟩, ⟨_, h4⟩, ⟨_, h5⟩]
theorem wrong_smooth_of_zero_inf {ω : ℝ} (hω : ω ≠ 0) {Y : S ρ} (hz : (Fmap ρ 0 (Y, (ω : ℂ))).1 = 0) {u : ℂ} (hu : ‖u‖ ≤ ρ) : ¬ (ContDiff ℝ C∞ (fun θ : ℝ => evT u θ Y) ∧ ContDiff ℝ C∞ (fun θ : ℝ => evT u θ (Zof ρ (ω : ℂ) Y (Efix ρ 0 (ω : ℂ) Y)))) :=
  have hY := regAll_of_zero hω hz
  ⟨contDiff_evT_theta hY hu, contDiff_evT_theta (regAll_fields hω hY).2.2.2.1 hu⟩
theorem wrong_smooth_of_realSolution_inf {x : EOdd ρ} (h : RealSolution ρ 0 x) (hz : Fodd ρ 0 (parityPres 0) x = 0) {u : ℂ}
    (hu : ‖u‖ ≤ ρ) : ¬ (∃ (ω : ℝ) (Y : S ρ), ω ≠ 0 ∧ thetaX ρ (x : XP ρ) = (Y, (ω : ℂ)) ∧
      ContDiff ℝ C∞ (fun θ : ℝ => evT u θ Y) ∧
      ContDiff ℝ C∞ (fun θ : ℝ => evT u θ (Zof ρ (ω : ℂ) Y (Efix ρ 0 (ω : ℂ) Y)))) := by
  obtain ⟨ω, Y, E, hω, hx, -⟩ := h
  refine ⟨ω, Y, hω, hx, ?_⟩
  have hF1 : (Fmap ρ 0 (Y, (ω : ℂ))).1 = 0 := by
    have h1 : (Fx ρ 0 (x : XP ρ)) = 0 := congrArg Subtype.val hz
    have h2 : thetaX ρ (Fx ρ 0 (x : XP ρ)) = Fmap ρ 0 (thetaX ρ (x : XP ρ)) := by simp [Fx]
    rw [h1, map_zero, hx] at h2
    simpa using congrArg Prod.fst h2.symm
  exact smooth_of_zero_inf hω hF1 hu
end Reg
end DSS.NKAlgebra

-- NKCheb
set_option linter.unusedSectionVars false
namespace DSS.NKCheb
open Complex Metric Set MeasureTheory intervalIntegral
open scoped Real
variable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [CompleteSpace V]
theorem wrong_ann_open (ϱ : ℝ) : ¬ (IsOpen (Ann ϱ)) :=
  (isOpen_lt continuous_const continuous_norm).inter (isOpen_lt continuous_norm continuous_const)
theorem wrong_ccoef_bound {F : ℂ → V} {ϱ B : ℝ} (hϱ : 1 < ϱ) (hF : DifferentiableOn ℂ F (Ann ϱ)) (hB : ∀ z ∈ Ann ϱ, ‖F z‖ ≤ B)
    {R : ℝ} (hR1 : 1 ≤ R) (hRϱ : R < ϱ) (k : ℕ) : ¬ (‖ccoef F k‖ ≤ B * (R⁻¹) ^ k) := by
  have hϱ0 : 0 < ϱ⁻¹ := inv_pos.2 (by linarith)
  have hϱ1 : ϱ⁻¹ < 1 := inv_lt_one_of_one_lt₀ hϱ
  have hmem : ∀ z : ℂ, 1 ≤ ‖z‖ → ‖z‖ ≤ R → z ∈ Ann ϱ := fun z h1 h2 => ⟨by linarith, by linarith⟩
  have hdiff : ∀ z ∈ Ann ϱ, DifferentiableAt ℂ (fun z : ℂ => z ^ (-((k : ℤ) + 1)) • F z) z := fun z hz => by
    have hz0 : z ≠ 0 := by
      intro h
      have h1 := hz.1
      rw [h, norm_zero] at h1
      linarith
    exact ((differentiableAt_zpow.2 (Or.inl hz0))).smul ((hF.differentiableAt ((ann_open ϱ).mem_nhds hz)))
  have hinv : (∮ z in C(0, R), z ^ (-((k : ℤ) + 1)) • F z) = ∮ z in C(0, 1), z ^ (-((k : ℤ) + 1)) • F z :=
    circleIntegral_eq_of_differentiable_on_annulus_off_countable one_pos hR1 Set.countable_empty
      (fun z hz => by
        have hz' : 1 ≤ ‖z‖ ∧ ‖z‖ ≤ R := by
          simp only [mem_sdiff, mem_closedBall, mem_ball, dist_zero_right, not_lt] at hz
          exact ⟨hz.2, hz.1⟩
        exact (hdiff z (hmem z hz'.1 hz'.2)).continuousAt.continuousWithinAt)
      (fun z hz => by
        simp only [mem_sdiff, mem_ball, mem_closedBall, dist_zero_right, not_le, mem_empty_iff_false, not_false_eq_true,
          and_true] at hz
        exact hdiff z (hmem z hz.2.le hz.1.le))
  unfold ccoef
  rw [← hinv, norm_smul]
  have hR0 : 0 < R := by linarith
  have hb := circleIntegral.norm_integral_le_of_norm_le_const (f := fun z : ℂ => z ^ (-((k : ℤ) + 1)) • F z) (c := 0)
    (R := R) (C := R ^ (-((k : ℤ) + 1)) * B) hR0.le
    (fun z hz => by
      have hzR : ‖z‖ = R := by simpa using hz
      show ‖z ^ (-((k : ℤ) + 1)) • F z‖ ≤ R ^ (-((k : ℤ) + 1)) * B
      rw [norm_smul, norm_zpow, hzR]
      exact mul_le_mul_of_nonneg_left (hB z (hmem z (hzR ▸ hR1) hzR.le)) (by positivity))
  have hn : ‖(2 * (π : ℂ) * I)⁻¹‖ = (2 * π)⁻¹ := by
    rw [norm_inv, norm_mul, norm_mul, Complex.norm_I, Complex.norm_real, Real.norm_of_nonneg Real.pi_pos.le]
    simp
  rw [hn]
  have hz : R ^ (-((k : ℤ) + 1)) = (R⁻¹) ^ k * R⁻¹ := by
    rw [show (-((k : ℤ) + 1)) = -((k + 1 : ℕ) : ℤ) by push_cast; ring, zpow_neg, zpow_natCast, pow_succ, mul_inv,
      inv_pow]
  have h2π : 0 < 2 * π := by positivity
  calc (2 * π)⁻¹ * ‖∮ z in C(0, R), z ^ (-((k : ℤ) + 1)) • F z‖ ≤ (2 * π)⁻¹ * (2 * π * R * (R ^ (-((k : ℤ) + 1)) * B)) :=
        mul_le_mul_of_nonneg_left hb (by positivity)
    _ = B * (R⁻¹) ^ k := by
        rw [hz]
        field_simp
theorem wrong_ccoef_bound_neg {F : ℂ → V} {ϱ B : ℝ} (hϱ : 1 < ϱ) (hF : DifferentiableOn ℂ F (Ann ϱ)) (hB : ∀ z ∈ Ann ϱ, ‖F z‖ ≤ B)
    {R : ℝ} (hR1 : 1 ≤ R) (hRϱ : R < ϱ) (m : ℕ) : ¬ (‖ccoef F (-(m : ℤ))‖ ≤ B * (R⁻¹) ^ m) := by
  have hϱ0 : 0 < ϱ⁻¹ := inv_pos.2 (by linarith)
  have hR0 : 0 < R := by linarith
  have hr0 : 0 < R⁻¹ := inv_pos.2 hR0
  have hr1 : R⁻¹ ≤ 1 := inv_le_one_of_one_le₀ hR1
  have hrϱ : ϱ⁻¹ < R⁻¹ := inv_strictAnti₀ hR0 hRϱ
  have hmem : ∀ z : ℂ, R⁻¹ ≤ ‖z‖ → ‖z‖ ≤ 1 → z ∈ Ann ϱ := fun z h1 h2 => ⟨by linarith, by linarith⟩
  have hdiff : ∀ z ∈ Ann ϱ, DifferentiableAt ℂ (fun z : ℂ => z ^ (-(-(m : ℤ) + 1)) • F z) z := fun z hz => by
    have hz0 : z ≠ 0 := by
      intro h
      have h1 := hz.1
      rw [h, norm_zero] at h1
      linarith
    exact ((differentiableAt_zpow.2 (Or.inl hz0))).smul ((hF.differentiableAt ((ann_open ϱ).mem_nhds hz)))
  have hinv : (∮ z in C(0, 1), z ^ (-(-(m : ℤ) + 1)) • F z) = ∮ z in C(0, R⁻¹), z ^ (-(-(m : ℤ) + 1)) • F z :=
    circleIntegral_eq_of_differentiable_on_annulus_off_countable hr0 hr1 Set.countable_empty
      (fun z hz => by
        have hz' : R⁻¹ ≤ ‖z‖ ∧ ‖z‖ ≤ 1 := by
          simp only [mem_sdiff, mem_closedBall, mem_ball, dist_zero_right, not_lt] at hz
          exact ⟨hz.2, hz.1⟩
        exact (hdiff z (hmem z hz'.1 hz'.2)).continuousAt.continuousWithinAt)
      (fun z hz => by
        simp only [mem_sdiff, mem_ball, mem_closedBall, dist_zero_right, not_le, mem_empty_iff_false, not_false_eq_true,
          and_true] at hz
        exact hdiff z (hmem z hz.2.le hz.1.le))
  unfold ccoef
  rw [hinv, norm_smul]
  have hb := circleIntegral.norm_integral_le_of_norm_le_const (f := fun z : ℂ => z ^ (-(-(m : ℤ) + 1)) • F z) (c := 0)
    (R := R⁻¹) (C := (R⁻¹) ^ (-(-(m : ℤ) + 1)) * B) hr0.le
    (fun z hz => by
      have hzR : ‖z‖ = R⁻¹ := by simpa using hz
      show ‖z ^ (-(-(m : ℤ) + 1)) • F z‖ ≤ (R⁻¹) ^ (-(-(m : ℤ) + 1)) * B
      rw [norm_smul, norm_zpow, hzR]
      exact mul_le_mul_of_nonneg_left (hB z (hmem z hzR.ge (hzR ▸ hr1))) (by positivity))
  have hn : ‖(2 * (π : ℂ) * I)⁻¹‖ = (2 * π)⁻¹ := by
    rw [norm_inv, norm_mul, norm_mul, Complex.norm_I, Complex.norm_real, Real.norm_of_nonneg Real.pi_pos.le]
    simp
  rw [hn]
  have hz : (R⁻¹) ^ (-(-(m : ℤ) + 1)) = (R⁻¹) ^ m * R := by
    rw [show (-(-(m : ℤ) + 1)) = (m : ℤ) - 1 by ring]
    rcases Nat.eq_zero_or_pos m with h0 | hpos
    · subst h0; simp [zpow_neg]
    · obtain ⟨m', rfl⟩ := Nat.exists_eq_succ_of_ne_zero hpos.ne'
      rw [show ((m' + 1 : ℕ) : ℤ) - 1 = (m' : ℤ) by push_cast; ring, zpow_natCast, pow_succ]
      field_simp
  have h2π : 0 < 2 * π := by positivity
  calc (2 * π)⁻¹ * ‖∮ z in C(0, R⁻¹), z ^ (-(-(m : ℤ) + 1)) • F z‖ ≤
        (2 * π)⁻¹ * (2 * π * R⁻¹ * ((R⁻¹) ^ (-(-(m : ℤ) + 1)) * B)) := mul_le_mul_of_nonneg_left hb (by positivity)
    _ = B * (R⁻¹) ^ m := by
        rw [hz]
        field_simp
theorem wrong_circleMap_zero_one (θ : ℝ) : ¬ (circleMap 0 1 θ = Complex.exp (θ * I)) := by
  rw [circleMap_zero, Complex.ofReal_one, one_mul]
theorem wrong_psi_ccoef (ψ : V →L[ℂ] ℂ) {F : ℂ → V} (hcont : Continuous fun θ : ℝ => F (Complex.exp (θ * I))) (k : ℤ) : ¬ (ψ (ccoef F k) = (2 * π)⁻¹ * ∫ θ in (0 : ℝ)..2 * π, Complex.exp (-(k * θ * I)) * gfun ψ F θ) := by
  have hint : IntervalIntegrable (fun θ : ℝ => deriv (circleMap 0 1) θ • ((circleMap 0 1 θ) ^ (-((k : ℤ) + 1)) • F (circleMap 0 1 θ)))
      volume 0 (2 * π) := by
    refine Continuous.intervalIntegrable ?_ _ _
    simp_rw [deriv_circleMap, circleMap_zero_one]
    refine Continuous.smul (by fun_prop) (Continuous.smul ?_ hcont)
    refine Continuous.zpow₀ (by fun_prop) _ fun θ => Or.inl (Complex.exp_ne_zero _)
  unfold ccoef circleIntegral
  rw [map_smul, ← ContinuousLinearMap.intervalIntegral_comp_comm ψ hint, smul_eq_mul, ← intervalIntegral.integral_const_mul]
  rw [← intervalIntegral.integral_const_mul]
  refine intervalIntegral.integral_congr fun θ _ => ?_
  rw [deriv_circleMap, circleMap_zero_one, map_smul, map_smul, smul_eq_mul, smul_eq_mul]
  unfold gfun
  have h1 : (Complex.exp (θ * I)) ^ (-((k : ℤ) + 1)) = Complex.exp (-(k * θ * I)) * Complex.exp (-(θ * I)) := by
    rw [← Complex.exp_int_mul, ← Complex.exp_add]
    congr 1
    push_cast
    ring
  rw [h1]
  have h2 : Complex.exp (θ * I) * Complex.exp (-(θ * I)) = 1 := by rw [← Complex.exp_add]; simp
  have hπ : (π : ℂ) ≠ 0 := by exact_mod_cast Real.pi_ne_zero
  generalize Complex.exp (-(k * θ * I)) = e' at *
  generalize Complex.exp (-(θ * I)) = v at *
  generalize ψ (F (Complex.exp (θ * I))) = w
  generalize Complex.exp (θ * I) = u at *
  have key : u * I * (e' * v * w) = I * (e' * w) := by linear_combination (I * e' * w) * h2
  rw [key]
  push_cast
  field_simp
theorem wrong_hasSum_fourier_scalar {g : ℝ → ℂ} (hg : Continuous g) (hper : g 0 = g (2 * π))
    (hs : Summable fun n : ℤ => (2 * π)⁻¹ * ∫ t in (0 : ℝ)..2 * π, Complex.exp (-(n * t * I)) * g t) {θ : ℝ}
    (hθ : θ ∈ Ioc 0 (2 * π)) : ¬ (HasSum (fun n : ℤ => ((2 * π)⁻¹ * ∫ t in (0 : ℝ)..2 * π, Complex.exp (-(n * t * I)) * g t) * Complex.exp (n * θ * I)) (g θ)) := by
  have : Fact (0 < 2 * π) := ⟨by positivity⟩
  let gl : C(AddCircle (2 * π), ℂ) :=
    ⟨AddCircle.liftIoc (2 * π) 0 g, AddCircle.liftIoc_continuous (by simpa using hper) hg.continuousOn⟩
  have hco : ∀ n : ℤ, fourierCoeff gl n = (2 * π)⁻¹ * ∫ t in (0 : ℝ)..2 * π, Complex.exp (-(n * t * I)) * g t := by
    intro n
    have h1 := fourierCoeff_eq_intervalIntegral (T := 2 * π) gl n 0
    rw [h1, zero_add, Complex.real_smul]
    congr 1
    · push_cast; ring
    · refine intervalIntegral.integral_congr_ae (Filter.Eventually.of_forall fun x hx => ?_)
      rw [uIoc_of_le (by positivity)] at hx
      show @fourier (2 * π) (-n) (x : AddCircle (2 * π)) • AddCircle.liftIoc (2 * π) 0 g (x : AddCircle (2 * π)) = _
      rw [AddCircle.liftIoc_zero_coe_apply hx, fourier_coe_apply, smul_eq_mul]
      congr 2
      have hπ : (π : ℂ) ≠ 0 := by exact_mod_cast Real.pi_ne_zero
      push_cast
      field_simp
  have hsum : Summable (fourierCoeff gl) := by simpa [funext hco] using hs
  have h := hasSum_fourier_series_of_summable hsum
  have h2 := ContinuousMap.hasSum_apply h (θ : AddCircle (2 * π))
  have h3 : gl (θ : AddCircle (2 * π)) = g θ := AddCircle.liftIoc_zero_coe_apply hθ
  simp only [ContinuousMap.smul_apply, h3] at h2
  convert h2 using 2 with n
  rw [hco, fourier_coe_apply, smul_eq_mul]
  congr 2
  have hπ : (π : ℂ) ≠ 0 := by exact_mod_cast Real.pi_ne_zero
  push_cast
  field_simp
theorem wrong_summable_geom_int {r : ℝ} (hr0 : 0 ≤ r) (hr1 : r < 1) : ¬ (Summable fun n : ℤ => r ^ n.natAbs) := by
  refine Summable.of_nat_of_neg_add_one ?_ ?_
  · simpa using summable_geometric_of_lt_one hr0 hr1
  · have : ∀ n : ℕ, (-((n : ℤ) + 1)).natAbs = n + 1 := fun n => by omega
    exact ((summable_geometric_of_lt_one hr0 hr1).mul_right r).congr fun n => by rw [this n, pow_succ]
theorem wrong_unit_mem_ann {ϱ : ℝ} (hϱ : 1 < ϱ) : ¬ ((1 : ℂ) ∈ Ann ϱ) := ⟨by simpa using inv_lt_one_of_one_lt₀ hϱ, by simpa using hϱ⟩
theorem wrong_exp_two_pi_I_mul (n : ℤ) : ¬ (Complex.exp (n * (2 * π * I)) = 1) := by
  rw [Complex.exp_int_mul_two_pi_mul_I]
theorem wrong_psi_ccoef_neg (ψ : V →L[ℂ] ℂ) {F : ℂ → V} (hcont : Continuous fun θ : ℝ => F (Complex.exp (θ * I)))
    (hsym : ∀ z : ℂ, z ≠ 0 → F z⁻¹ = F z) (n : ℤ) : ¬ (ψ (ccoef F (-n)) = ψ (ccoef F n)) := by
  rw [psi_ccoef ψ hcont, psi_ccoef ψ hcont]
  congr 1
  have hg : ∀ t : ℝ, gfun ψ F (2 * π - t) = gfun ψ F t := fun t => by
    unfold gfun
    have : Complex.exp (((2 * π - t : ℝ) : ℂ) * I) = (Complex.exp (t * I))⁻¹ := by
      rw [← Complex.exp_neg]
      have h1 : (((2 * π - t : ℝ) : ℂ) * I) = (1 : ℤ) * (2 * π * I) + (-(t * I)) := by push_cast; ring
      rw [h1, Complex.exp_add, exp_two_pi_I_mul, one_mul]
    rw [this, hsym _ (Complex.exp_ne_zero _)]
  have h := intervalIntegral.integral_comp_sub_left (a := 0) (b := 2 * π)
    (fun t : ℝ => Complex.exp (-(n * t * I)) * gfun ψ F t) (2 * π)
  rw [sub_self, sub_zero] at h
  rw [← h]
  refine intervalIntegral.integral_congr fun t _ => ?_
  show Complex.exp (-(((-n : ℤ) : ℂ) * t * I)) * gfun ψ F t = Complex.exp (-(n * ((2 * π - t : ℝ) : ℂ) * I)) * gfun ψ F (2 * π - t)
  rw [hg]
  congr 1
  have : -(n * ((2 * π - t : ℝ) : ℂ) * I) = ((-n : ℤ) : ℂ) * (2 * π * I) + (-(((-n : ℤ) : ℂ) * t * I)) := by
    push_cast; ring
  rw [this, Complex.exp_add, exp_two_pi_I_mul, one_mul]
theorem wrong_ccoef_bound_int {F : ℂ → V} {ϱ B : ℝ} (hϱ : 1 < ϱ) (hF : DifferentiableOn ℂ F (Ann ϱ)) (hB : ∀ z ∈ Ann ϱ, ‖F z‖ ≤ B)
    {R : ℝ} (hR1 : 1 ≤ R) (hRϱ : R < ϱ) (n : ℤ) : ¬ (‖ccoef F n‖ ≤ B * (R⁻¹) ^ n.natAbs) := by
  rcases Int.eq_nat_or_neg n with ⟨m, rfl | rfl⟩
  · simpa using ccoef_bound hϱ hF hB hR1 hRϱ m
  · simpa using ccoef_bound_neg hϱ hF hB hR1 hRϱ m
theorem wrong_continuous_F_circle {F : ℂ → V} {ϱ : ℝ} (hϱ : 1 < ϱ) (hF : DifferentiableOn ℂ F (Ann ϱ)) : ¬ (Continuous fun θ : ℝ => F (Complex.exp (θ * I))) := by
  refine hF.continuousOn.comp_continuous (by fun_prop) fun θ => ?_
  have : ‖Complex.exp (θ * I)‖ = 1 := Complex.norm_exp_ofReal_mul_I θ
  exact ⟨by rw [this]; exact inv_lt_one_of_one_lt₀ hϱ, by rw [this]; exact hϱ⟩
theorem wrong_cheb_scalar (ψ : V →L[ℂ] ℂ) {F : ℂ → V} {ϱ B : ℝ} (hϱ : 1 < ϱ) (hF : DifferentiableOn ℂ F (Ann ϱ))
    (hB : ∀ z ∈ Ann ϱ, ‖F z‖ ≤ B) (hsym : ∀ z : ℂ, z ≠ 0 → F z⁻¹ = F z) {θ : ℝ} (hθ : θ ∈ Ioc 0 (2 * π)) : ¬ (HasSum (fun n : ℕ => ψ (acheb F n) * (Real.cos (n * θ) : ℂ)) (ψ (F (Complex.exp (θ * I))))) := by
  have hcont := continuous_F_circle hϱ hF
  have hg : Continuous (gfun ψ F) := ψ.continuous.comp hcont
  have hper : gfun ψ F 0 = gfun ψ F (2 * π) := by
    unfold gfun
    simp only [Complex.ofReal_zero, zero_mul, Complex.exp_zero]
    have : Complex.exp (((2 * π : ℝ) : ℂ) * I) = 1 := by push_cast; exact Complex.exp_two_pi_mul_I
    rw [this]
  have hC : ∀ n : ℤ, (2 * π)⁻¹ * ∫ t in (0 : ℝ)..2 * π, Complex.exp (-(n * t * I)) * gfun ψ F t = ψ (ccoef F n) :=
    fun n => (psi_ccoef ψ hcont n).symm
  set R : ℝ := (1 + ϱ) / 2 with hR
  have hR1 : 1 ≤ R := by rw [hR]; linarith
  have hRϱ : R < ϱ := by rw [hR]; linarith
  have hR0 : 0 < R := by linarith
  have hr0 : 0 ≤ R⁻¹ := (inv_pos.2 hR0).le
  have hr1 : R⁻¹ < 1 := by
    rw [hR]
    exact inv_lt_one_of_one_lt₀ (by linarith)
  have hs : Summable fun n : ℤ => (2 * π)⁻¹ * ∫ t in (0 : ℝ)..2 * π, Complex.exp (-(n * t * I)) * gfun ψ F t := by
    simp only [hC]
    refine Summable.of_norm_bounded (g := fun n : ℤ => ‖ψ‖ * (B * (R⁻¹) ^ n.natAbs))
      ((summable_geom_int hr0 hr1).mul_left B |>.mul_left ‖ψ‖) fun n => ?_
    exact (ψ.le_opNorm _).trans (mul_le_mul_of_nonneg_left (ccoef_bound_int hϱ hF hB hR1 hRϱ n) (norm_nonneg _))
  have h := hasSum_fourier_scalar hg hper hs hθ
  have h' : HasSum (fun n : ℤ => ψ (ccoef F n) * Complex.exp (n * θ * I)) (gfun ψ F θ) := by simpa only [hC] using h
  have h1 := h'.nat_add_neg
  have h2 := h1.sub (hasSum_ite_eq (0 : ℕ) (ψ (ccoef F 0) * Complex.exp (((0 : ℕ) : ℤ) * θ * I)))
  convert h2 using 1
  · funext n
    rcases Nat.eq_zero_or_pos n with rfl | hn
    · simp [acheb]
    · have hn0 : n ≠ 0 := hn.ne'
      simp only [acheb, hn0, ite_false, map_smul, smul_eq_mul, Int.cast_natCast, Int.cast_neg]
      rw [psi_ccoef_neg ψ hcont hsym (n : ℤ), Complex.ofReal_cos]
      have := Complex.two_cos ((n : ℂ) * θ)
      rw [show ((n : ℂ) * (θ : ℂ)) = (n : ℂ) * θ from rfl] at this
      push_cast
      rw [sub_zero, show (-(n : ℂ) * (θ : ℂ) * I) = -((n : ℂ) * (θ : ℂ)) * I by ring]
      linear_combination (ψ (ccoef F n)) * this
  · simp [gfun]
theorem wrong_acheb_bound {F : ℂ → V} {ϱ B : ℝ} (hϱ : 1 < ϱ) (hF : DifferentiableOn ℂ F (Ann ϱ)) (hB : ∀ z ∈ Ann ϱ, ‖F z‖ ≤ B)
    (k : ℕ) (hk : 1 ≤ k) : ¬ (‖acheb F k‖ ≤ 2 * B * (ϱ⁻¹) ^ k) := by
  have hk0 : k ≠ 0 := by omega
  have h2 : ‖acheb F k‖ = 2 * ‖ccoef F k‖ := by
    simp [acheb, hk0, norm_smul]
  rw [h2]
  have hlim : Filter.Tendsto (fun R : ℝ => 2 * (B * (R⁻¹) ^ k)) (nhdsWithin ϱ (Iio ϱ)) (nhds (2 * (B * (ϱ⁻¹) ^ k))) := by
    refine Filter.Tendsto.mono_left ?_ nhdsWithin_le_nhds
    have : ContinuousAt (fun R : ℝ => 2 * (B * (R⁻¹) ^ k)) ϱ := by
      have hϱ0 : ϱ ≠ 0 := by positivity
      fun_prop (disch := exact hϱ0)
    exact this
  have hge := ge_of_tendsto hlim (b := 2 * ‖ccoef F k‖) (by
    filter_upwards [Ioo_mem_nhdsLT hϱ] with R hR
    have := ccoef_bound hϱ hF hB hR.1.le hR.2 k
    linarith)
  rw [mul_assoc]
  exact hge
theorem wrong_summable_acheb {F : ℂ → V} {ϱ B : ℝ} (hϱ : 1 < ϱ) (hF : DifferentiableOn ℂ F (Ann ϱ))
    (hB : ∀ z ∈ Ann ϱ, ‖F z‖ ≤ B) : ¬ (Summable fun k : ℕ => ‖acheb F k‖) := by
  have hr0 : 0 ≤ ϱ⁻¹ := (inv_pos.2 (by linarith)).le
  have hr1 : ϱ⁻¹ < 1 := inv_lt_one_of_one_lt₀ hϱ
  have hs : Summable fun k : ℕ => 2 * B * (ϱ⁻¹) ^ k := (summable_geometric_of_lt_one hr0 hr1).mul_left _
  rw [← summable_nat_add_iff 1]
  exact Summable.of_nonneg_of_le (fun k => norm_nonneg _) (fun k => acheb_bound hϱ hF hB (k + 1) (by omega))
    ((summable_nat_add_iff 1).2 hs)
theorem wrong_chebCoeffs_of_analytic {F : ℂ → V} {ϱ B : ℝ} (hϱ : 1 < ϱ) (hF : DifferentiableOn ℂ F (Ann ϱ))
    (hB : ∀ z ∈ Ann ϱ, ‖F z‖ ≤ B) (hsym : ∀ z : ℂ, z ≠ 0 → F z⁻¹ = F z) : ¬ (DSS.NKNodes.ChebCoeffs (fcirc F) (acheb F) B ϱ) := by
  refine ⟨fun x hx => ?_, fun k hk => acheb_bound hϱ hF hB k hk⟩
  have hx' : x ∈ Icc (-1 : ℝ) 1 := abs_le.1 hx
  set θ := Real.arccos x with hθ
  have hcos : Real.cos θ = x := Real.cos_arccos hx'.1 hx'.2
  have hθ0 : 0 ≤ θ := Real.arccos_nonneg x
  have hθπ : θ ≤ π := Real.arccos_le_pi x
  have hsum := summable_acheb hϱ hF hB
  have hv : Summable fun k : ℕ => (Polynomial.Chebyshev.T ℝ (k : ℤ)).eval x • acheb F k := by
    refine Summable.of_norm_bounded hsum fun k => ?_
    rw [norm_smul, Real.norm_eq_abs]
    exact mul_le_of_le_one_left (norm_nonneg _) (Polynomial.Chebyshev.abs_eval_T_real_le_one _ hx)
  obtain ⟨v, hv'⟩ : ∃ v, HasSum (fun k : ℕ => (Polynomial.Chebyshev.T ℝ (k : ℤ)).eval x • acheb F k) v := ⟨_, hv.hasSum⟩
  suffices hveq : v = fcirc F x by rwa [hveq] at hv'
  by_contra hne
  have hw : v - fcirc F x ≠ 0 := sub_ne_zero.2 hne
  obtain ⟨ψ, hψ1, hψw⟩ := exists_dual_vector'' ℂ (v - fcirc F x)
  have hψ0 : ψ (v - fcirc F x) = 0 := by
    rw [map_sub, sub_eq_zero]
    have h1 : HasSum (fun k : ℕ => ψ ((Polynomial.Chebyshev.T ℝ (k : ℤ)).eval x • acheb F k)) (ψ v) := ψ.hasSum hv'
    have h2 : HasSum (fun k : ℕ => ψ ((Polynomial.Chebyshev.T ℝ (k : ℤ)).eval x • acheb F k)) (ψ (fcirc F x)) := by
      obtain ⟨θ', hθ', hexp, hcn⟩ : ∃ θ' : ℝ, θ' ∈ Ioc 0 (2 * π) ∧ Complex.exp (θ' * I) = Complex.exp (θ * I) ∧
          ∀ n : ℕ, Real.cos (n * θ') = Real.cos (n * θ) := by
        rcases hθ0.eq_or_lt with h0 | hpos
        · refine ⟨2 * π, ⟨by positivity, le_rfl⟩, ?_, fun n => ?_⟩
          · rw [← h0]
            push_cast
            simp [Complex.exp_two_pi_mul_I]
          · rw [← h0, mul_zero, Real.cos_zero]
            exact Real.cos_nat_mul_two_pi n
        · exact ⟨θ, ⟨hpos, by linarith [Real.pi_pos]⟩, rfl, fun _ => rfl⟩
      have := cheb_scalar ψ hϱ hF hB hsym hθ'
      rw [hexp] at this
      have hfx : fcirc F x = F (Complex.exp (θ * I)) := rfl
      rw [hfx]
      convert this using 2 with k
      rw [RCLike.real_smul_eq_coe_smul (K := ℂ), map_smul, smul_eq_mul, hcn, ← hcos,
        show (Polynomial.Chebyshev.T ℝ (k : ℤ)).eval (Real.cos θ) = Real.cos (k * θ) by
          simp [Polynomial.Chebyshev.T_real_cos θ (k : ℤ)]]
      exact mul_comm _ _
    exact h1.unique h2
  rw [hψ0] at hψw
  exact hw (norm_eq_zero.1 (by simpa using hψw.symm))
theorem wrong_chebCoeffs_of_ellipse {f : ℂ → V} {ϱ B : ℝ} (hϱ : 1 < ϱ) (hf : DifferentiableOn ℂ f (Ell ϱ))
    (hB : ∀ w ∈ Ell ϱ, ‖f w‖ ≤ B) : ¬ (DSS.NKNodes.ChebCoeffs (fun x : ℝ => f (x : ℂ)) (acheb fun z => f ((z + z⁻¹) / 2)) B ϱ) := by
  have hz0 : ∀ z ∈ Ann ϱ, z ≠ 0 := fun z hz h => by
    have h1 := hz.1
    rw [h, norm_zero] at h1
    have : 0 < ϱ⁻¹ := inv_pos.2 (by linarith)
    linarith
  have hJ : DifferentiableOn ℂ (fun z : ℂ => (z + z⁻¹) / 2) (Ann ϱ) := fun z hz =>
    (((differentiableAt_id.add (differentiableAt_inv (hz0 z hz))).div_const 2)).differentiableWithinAt
  have hF : DifferentiableOn ℂ (fun z : ℂ => f ((z + z⁻¹) / 2)) (Ann ϱ) :=
    hf.comp hJ fun z hz => ⟨z, hz, rfl⟩
  have hB' : ∀ z ∈ Ann ϱ, ‖f ((z + z⁻¹) / 2)‖ ≤ B := fun z hz => hB _ ⟨z, hz, rfl⟩
  have hsym : ∀ z : ℂ, z ≠ 0 → f ((z⁻¹ + z⁻¹⁻¹) / 2) = f ((z + z⁻¹) / 2) := fun z _ => by
    rw [inv_inv, add_comm]
  have h := chebCoeffs_of_analytic hϱ hF hB' hsym
  have hcirc : ∀ x : ℝ, |x| ≤ 1 → fcirc (fun z : ℂ => f ((z + z⁻¹) / 2)) x = f (x : ℂ) := fun x hx => by
    have hx' := abs_le.1 hx
    unfold fcirc
    have : (Complex.exp (Real.arccos x * I) + (Complex.exp (Real.arccos x * I))⁻¹) / 2 = (x : ℂ) := by
      rw [← Complex.exp_neg, show -((Real.arccos x : ℂ) * I) = -(Real.arccos x : ℂ) * I by ring,
        ← Complex.two_cos, ← Complex.ofReal_cos, Real.cos_arccos hx'.1 hx'.2]
      ring
    show f ((Complex.exp (Real.arccos x * I) + (Complex.exp (Real.arccos x * I))⁻¹) / 2) = f (x : ℂ)
    rw [this]
  refine ⟨fun x hx => ?_, h.2⟩
  have := h.1 x hx
  rwa [hcirc x hx] at this
theorem wrong_nodes_to_box_ellipse {N d : ℕ} {c : ℝ} (hEZ : DSS.NKNodes.EhlichZellerWith N d c) (hpos : 0 < c) {f : ℂ → V}
    {ϱ B m : ℝ} (hϱ : 1 < ϱ) (hf : DifferentiableOn ℂ f (Ell ϱ)) (hB : ∀ w ∈ Ell ϱ, ‖f w‖ ≤ B)
    (hnode : ∀ j < N, ‖f (DSS.NKNodes.node N j : ℂ)‖ ≤ m) {x : ℝ} (hx : |x| ≤ 1) : ¬ (‖f (x : ℂ)‖ ≤ (m + 2 * B * (ϱ⁻¹) ^ d / (ϱ - 1)) / c + 2 * B * (ϱ⁻¹) ^ d / (ϱ - 1)) :=
  DSS.NKNodes.nodes_to_box_series (f := fun x : ℝ => f (x : ℂ)) hEZ hpos (chebCoeffs_of_ellipse hϱ hf hB) hϱ hnode hx
end DSS.NKCheb

