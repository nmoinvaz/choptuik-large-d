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
#1329 (leanreal, proof/FORMAL.md rows 64 to 66): for every theorem of `DSS/NKReal.lean`, `DSS/NKFieldWF.lean`, a copy `wrong_<name>` whose
conclusion `P` is replaced by `¬ P`, under the proof script of the true theorem. This file must NOT compile.
From `lean/`:

    lake env lean review/MustFail_leanreal.lean     -- exit 1, with 98 errors

Made by `review/make_mustfail_leanreal.py` from the sources.
-/

-- NKReal
set_option linter.unusedSectionVars false
namespace DSS.NKAlgebra
open Complex UniformSpace
theorem wrong_rf_rf (p : Idx) : ¬ (rf (rf p) = p) := by simp [rf]
theorem wrong_rf_add (p q : Idx) : ¬ (rf (p + q) = rf p + rf q) := by
  simp only [rf, Prod.fst_add, Prod.snd_add, neg_add_rev, Prod.ext_iff, true_and]
  exact add_comm _ _
theorem wrong_rf_zero : ¬ (rf (0 : Idx) = 0) := by simp [rf]
variable {ρ : ℝ} [Fact (0 < ρ)]
namespace Fin1
theorem wrong_cf_refl (f : Fin1 (wt ρ 0)) (q : Idx) : ¬ ((refl f).cf q = starRingEnd ℂ (f.cf (rf q))) := by
  simp [refl, Finsupp.equivMapDomain_apply]
  rfl
theorem wrong_refl_single (p : Idx) (a : ℂ) : ¬ (refl (single p a : Fin1 (wt ρ 0)) = single (rf p) (starRingEnd ℂ a)) := by
  refine ext fun q => ?_
  rw [cf_refl, cf_single, cf_single, Finsupp.single_apply, Finsupp.single_apply]
  by_cases h : p = rf q
  · have : rf p = q := by rw [h, rf_rf]
    simp [h]
  · have : ¬ rf p = q := fun h' => h (by rw [← h', rf_rf])
    simp [h, this]
theorem wrong_refl_add (f g : Fin1 (wt ρ 0)) : ¬ (refl (f + g) = refl f + refl g) := by
  refine ext fun q => ?_
  simp
theorem wrong_refl_smul (a : ℂ) (f : Fin1 (wt ρ 0)) : ¬ (refl (a • f) = starRingEnd ℂ a • refl f) := by
  refine ext fun q => ?_
  simp
theorem wrong_refl_zero : ¬ (refl (0 : Fin1 (wt ρ 0)) = 0) := by
  refine ext fun q => ?_
  simp
theorem wrong_refl_one : ¬ (refl (1 : Fin1 (wt ρ 0)) = 1) := by
  rw [one_eq, refl_single, rf_zero]; simp
theorem wrong_refl_mul (a b : Fin1 (wt ρ 0)) : ¬ (refl (a * b) = refl a * refl b) := by
  refine induction_linear (motive := fun a => refl (a * b) = refl a * refl b) a ?_ ?_ ?_
  · simp [refl_zero]
  · intro a₁ a₂ h₁ h₂; rw [add_mul, refl_add, h₁, h₂, refl_add, add_mul]
  · intro p x
    refine induction_linear (motive := fun b => refl (single p x * b) = refl (single p x) * refl b) b ?_ ?_ ?_
    · simp [refl_zero]
    · intro b₁ b₂ h₁ h₂; rw [mul_add, refl_add, h₁, h₂, refl_add, mul_add]
    · intro q y
      rw [single_mul_single, refl_single, refl_single, refl_single, single_mul_single, rf_add, map_mul]
theorem wrong_norm_refl (f : Fin1 (wt ρ 0)) : ¬ (‖refl f‖ = ‖f‖) := by
  classical
  have hw : ∀ p, wt ρ 0 (rf p) = wt ρ 0 p := fun p => by simp [wt_apply, rf]
  rw [norm_eq_sum (refl f) (f.cf.support.image rf)]
  · rw [norm_eq_sum f f.cf.support subset_rfl, Finset.sum_image (fun p _ q _ h => by simpa using congrArg rf h)]
    refine Finset.sum_congr rfl fun p _ => ?_
    rw [cf_refl, rf_rf, hw, Complex.norm_conj]
  · intro q hq
    simp only [Finsupp.mem_support_iff, cf_refl, ne_eq, map_eq_zero] at hq
    exact Finset.mem_image.2 ⟨rf q, by simpa using hq, rf_rf q⟩
end Fin1
theorem wrong_continuous_reflRH : ¬ (Continuous (reflRH ρ)) := by
  refine continuous_of_continuousAt_zero (reflRH ρ).toAddMonoidHom ?_
  rw [ContinuousAt, map_zero, tendsto_iff_norm_sub_tendsto_zero]
  simpa [reflRH, Fin1.norm_refl] using tendsto_norm_zero
theorem wrong_tau_coe (g : Fin1 (wt ρ 0)) : ¬ (tau ρ (g : S ρ) = ((Fin1.refl g : Fin1 (wt ρ 0)) : S ρ)) :=
  Completion.mapRingHom_coe continuous_reflRH g
theorem wrong_continuous_tau : ¬ (Continuous (tau ρ)) := Completion.continuous_map
theorem wrong_coef_tau (f : S ρ) (p : Idx) : ¬ (Alg.coef p (tau ρ f) = starRingEnd ℂ (Alg.coef (rf p) f)) := by
  refine Alg.induction_on (motive := fun f => Alg.coef p (tau ρ f) = starRingEnd ℂ (Alg.coef (rf p) f)) ?_ f fun g => ?_
  · exact isClosed_eq ((Alg.coef p).continuous.comp continuous_tau)
      ((Complex.continuous_conj).comp (Alg.coef (rf p)).continuous)
  · rw [tau_coe, Alg.coef_coe, Alg.coef_coe, Fin1.cf_refl]
theorem wrong_tau_tau (f : S ρ) : ¬ (tau ρ (tau ρ f) = f) := by
  refine Alg.ext_coef fun p => ?_
  rw [coef_tau, coef_tau, rf_rf, Complex.conj_conj]
theorem wrong_tau_smul (a : ℂ) (f : S ρ) : ¬ (tau ρ (a • f) = starRingEnd ℂ a • tau ρ f) := by
  refine Alg.ext_coef fun p => ?_
  simp [coef_tau]
theorem wrong_norm_tau (f : S ρ) : ¬ (‖tau ρ f‖ = ‖f‖) := by
  refine Alg.induction_on (motive := fun f => ‖tau ρ f‖ = ‖f‖) ?_ f fun g => ?_
  · exact isClosed_eq (continuous_norm.comp continuous_tau) continuous_norm
  · rw [tau_coe, Alg.norm_ofFin, Alg.norm_ofFin, Fin1.norm_refl]
theorem wrong_tau_diagA (m m' : Bdd) (h : ∀ p, m' p = starRingEnd ℂ (m (rf p))) (f : S ρ) : ¬ (tau ρ (diagA m f) = diagA m' (tau ρ f)) := by
  refine Alg.ext_coef fun p => ?_
  rw [coef_tau, coef_diagA, coef_diagA, coef_tau, map_mul, h]
theorem wrong_tau_integ (f : S ρ) : ¬ (tau ρ (integ ρ 0 f) = integ ρ 0 (tau ρ f)) := by
  refine Alg.ext_coef fun ⟨j, μ⟩ => ?_
  rcases j with _ | j
  · rw [coef_tau]
    show starRingEnd ℂ (Alg.coef (0, -μ) (integ ρ 0 f)) = _
    rw [coef_integ_zero, coef_integ_zero]; simp
  · rw [coef_tau]
    show starRingEnd ℂ (Alg.coef (j + 1, -μ) (integ ρ 0 f)) = _
    rw [coef_integ, coef_integ, map_mul, coef_tau]
    simp [rf]
theorem wrong_tau_shiftDown (f : S ρ) : ¬ (tau ρ (shiftDown ρ 0 f) = shiftDown ρ 0 (tau ρ f)) := by
  refine Alg.ext_coef fun ⟨j, μ⟩ => ?_
  rw [coef_tau, coef_shiftDown, coef_shiftDown, coef_tau]
  rfl
theorem wrong_tau_uEl : ¬ (tau ρ (uEl ρ) = uEl ρ) := by
  unfold uEl
  rw [tau_coe, Fin1.refl_single]
  simp [rf]
theorem wrong_tau_rr (a : Idx → ℝ) (ha : ∀ p, 0 ≤ a p) (hs : ∀ p, a (rf p) = a p) (ω : ℂ) (p : Idx) : ¬ (rr a (starRingEnd ℂ ω) p = starRingEnd ℂ (rr a ω (rf p))) := by
  by_cases hω : ω.re ≠ 0
  · have hω' : (starRingEnd ℂ ω).re ≠ 0 := by simpa using hω
    rw [rr_apply a ha _ hω', rr_apply a ha _ hω]
    unfold rrf
    have h1 : a (p.1, -p.2) = a p := hs p
    simp [rf, h1, map_div₀, map_add, map_mul]
  · simp [rr, hω]
theorem wrong_tau_nuB (e : ℝ) (p : Idx) : ¬ (nuB e p = starRingEnd ℂ (nuB e (rf p))) := by
  simp [nuB_apply, rf, map_ofNat]
theorem wrong_tau_hBdd (e : ℝ) (p : Idx) : ¬ (hBdd e p = starRingEnd ℂ (hBdd e (rf p))) := by
  unfold hBdd
  split_ifs with h
  · simp [rf, map_ofNat]
  · simp
theorem wrong_aA_rf (p : Idx) : ¬ (aA (rf p) = aA p) := rfl
theorem wrong_aB_rf (p : Idx) : ¬ (aB (rf p) = aB p) := rfl
theorem wrong_tau_Aop (e : ℝ) (ω : ℂ) (f : S ρ) : ¬ (tau ρ (Aop ρ 0 e ω f) = Aop ρ 0 e (starRingEnd ℂ ω) (tau ρ f)) := by
  unfold Aop
  refine tau_diagA _ _ (fun p => ?_) f
  simp only [BoundedContinuousFunction.coe_mul, Pi.mul_apply, map_mul]
  rw [tau_rr aA aA_nonneg aA_rf, tau_nuB e p]
theorem wrong_tau_Bop (ω : ℂ) (f : S ρ) : ¬ (tau ρ (Bop ρ 0 ω f) = Bop ρ 0 (starRingEnd ℂ ω) (tau ρ f)) := by
  unfold Bop
  simp only [ContinuousLinearMap.comp_apply, tau_shiftDown]
  rw [tau_diagA _ _ (fun p => ?_) f]
  rw [tau_rr aB aB_nonneg aB_rf]
theorem wrong_tau_Hop (e : ℝ) (f : S ρ) : ¬ (tau ρ (Hop ρ 0 e f) = Hop ρ 0 e (tau ρ f)) := by
  unfold Hop
  exact tau_diagA _ _ (fun p => tau_hBdd e p) f
theorem wrong_tau_smul_real (r : ℝ) (f : S ρ) : ¬ (tau ρ ((r : ℂ) • f) = (r : ℂ) • tau ρ f) := by
  rw [tau_smul]; simp
theorem wrong_tau_half (f : S ρ) : ¬ (tau ρ ((1 / 2 : ℂ) • f) = (1 / 2 : ℂ) • tau ρ f) := by
  rw [tau_smul]; simp [map_ofNat]
theorem wrong_tau_exp (a : S ρ) : ¬ (tau ρ (NormedSpace.exp a) = NormedSpace.exp (tau ρ a)) :=
  NormedSpace.map_exp_of_mem_ball (𝕂 := ℂ) (tau ρ) continuous_tau a
    ((NormedSpace.expSeries_radius_eq_top ℂ (S ρ)).symm ▸ edist_lt_top _ _)
theorem wrong_tau_cOf (E : S ρ) : ¬ (tau ρ (cOf ρ E) = cOf ρ (tau ρ E)) := by
  unfold cOf; rw [tau_exp, tau_half, tau_integ]
theorem wrong_tau_Wof (Y E : S ρ) : ¬ (tau ρ (Wof ρ Y E) = Wof ρ (tau ρ Y) (tau ρ E)) := by
  unfold Wof; rw [map_mul, tau_cOf]
theorem wrong_tau_Zof (ω : ℂ) (Y E : S ρ) : ¬ (tau ρ (Zof ρ ω Y E) = Zof ρ (starRingEnd ℂ ω) (tau ρ Y) (tau ρ E)) := by
  unfold Zof; rw [tau_Bop, tau_Wof]
theorem wrong_tau_Gof (ω : ℂ) (Y E : S ρ) : ¬ (tau ρ (Gof ρ ω Y E) = Gof ρ (starRingEnd ℂ ω) (tau ρ Y) (tau ρ E)) := by
  unfold Gof; rw [map_mul, tau_cOf, tau_Zof]
theorem wrong_tau_Pof (e : ℝ) (ω : ℂ) (Y E : S ρ) : ¬ (tau ρ (Pof ρ e ω Y E) = Pof ρ e (starRingEnd ℂ ω) (tau ρ Y) (tau ρ E)) := by
  unfold Pof
  rw [tau_half, map_add, map_mul, tau_smul_real, map_mul, tau_uEl, map_mul, tau_Zof]
theorem wrong_tau_Phi (e : ℝ) (ω : ℂ) (Y E : S ρ) : ¬ (tau ρ (Phi ρ e ω Y E) = Phi ρ e (starRingEnd ℂ ω) (tau ρ Y) (tau ρ E)) := by
  unfold Phi
  rw [tau_Hop, map_add, tau_Pof, tau_smul_real, map_mul, tau_uEl, map_mul, map_sub, tau_Pof]
theorem wrong_exists_unique_refl (e : ℝ) (ω : ℂ) (Y : S ρ) (h : ∃! E, E = Phi ρ e ω Y E) : ¬ (∃! E, E = Phi ρ e (starRingEnd ℂ ω) (tau ρ Y) E) := by
  obtain ⟨E, hE, hu⟩ := h
  refine ⟨tau ρ E, show tau ρ E = Phi ρ e (starRingEnd ℂ ω) (tau ρ Y) (tau ρ E) by rw [← tau_Phi, ← hE],
    fun E' hE' => ?_⟩
  have h1 := congrArg (tau ρ) (show E' = Phi ρ e (starRingEnd ℂ ω) (tau ρ Y) E' from hE')
  rw [tau_Phi] at h1
  have : tau ρ E' = E := hu _ (by simpa [tau_tau] using h1)
  rw [← this, tau_tau]
theorem wrong_tau_Efix (e : ℝ) (ω : ℂ) (Y : S ρ) : ¬ (tau ρ (Efix ρ e ω Y) = Efix ρ e (starRingEnd ℂ ω) (tau ρ Y)) := by
  by_cases h : ∃! E, E = Phi ρ e ω Y E
  · have h' := exists_unique_refl e ω Y h
    have hs := Efix_spec ρ e ω Y h
    refine (Efix_eq ρ e _ _ _ h' ?_).symm
    conv_lhs => rw [hs]
    rw [tau_Phi]
  · have h' : ¬ ∃! E, E = Phi ρ e (starRingEnd ℂ ω) (tau ρ Y) E := fun h'' => h (by
      have := exists_unique_refl e _ _ h''
      simpa [tau_tau] using this)
    simp only [Efix, h, h', ↓reduceDIte, map_zero]
theorem wrong_reflP_reflP (x : S ρ × ℂ) : ¬ (reflP (reflP x) = x) := by
  simp [reflP, tau_tau]
theorem wrong_Fmap_reflP (e : ℝ) (x : S ρ × ℂ) : ¬ (Fmap ρ e (reflP x) = reflP (Fmap ρ e x)) := by
  unfold Fmap Fgen reflP
  simp only [tau_Efix, map_sub, tau_Aop, tau_Gof, map_add, coef_tau]
  refine Prod.ext rfl ?_
  norm_num [rf]
  ring
theorem wrong_thetaX_reflX (x : XP ρ) : ¬ (thetaX ρ (reflX x) = reflP (thetaX ρ x)) := by
  simp [reflX]
theorem wrong_norm_reflX (x : XP ρ) : ¬ (‖reflX x‖ = ‖x‖) := by
  rw [norm_XP, norm_XP, thetaX_reflX]
  simp [reflP, norm_tau]
theorem wrong_Fx_reflX (e : ℝ) (x : XP ρ) : ¬ (Fx ρ e (reflX x) = reflX (Fx ρ e x)) := by
  unfold Fx
  rw [thetaX_reflX, Fmap_reflP]
  simp [reflX]
theorem wrong_reflX_mem_Xodd {x : XP ρ} (hx : x ∈ Xodd ρ) : ¬ (reflX x ∈ Xodd ρ) := by
  intro j μ hμ
  rw [thetaX_reflX]
  show Alg.coef (j, μ) (tau ρ (thetaX ρ x).1) = 0
  rw [coef_tau]
  have : Even (-μ) := by simpa using hμ
  have h := hx j (-μ) this
  simp [rf, h]
theorem wrong_norm_reflOdd (x : EOdd ρ) : ¬ (‖reflOdd x‖ = ‖x‖) := norm_reflX (x : XP ρ)
theorem wrong_Fodd_reflOdd (e : ℝ) (hp : ParityPres ρ e) (x : EOdd ρ) : ¬ (Fodd ρ e hp (reflOdd x) = reflOdd (Fodd ρ e hp x)) := by
  ext1
  show Fx ρ e (reflX (x : XP ρ)) = reflX (Fx ρ e (x : XP ρ))
  exact Fx_reflX e _
theorem wrong_conj_chi (u : ℂ) (θ : ℝ) (p : Idx) : ¬ (starRingEnd ℂ (chi u θ p) = chi (starRingEnd ℂ u) θ (rf p)) := by
  unfold chi
  rw [map_mul, map_pow, ← Complex.exp_conj]
  congr 2
  simp [rf]
theorem wrong_conj_evT (u : ℂ) (θ : ℝ) (f : S ρ) : ¬ (starRingEnd ℂ (evT u θ f) = evT (starRingEnd ℂ u) θ (tau ρ f)) := by
  unfold evT
  rw [Complex.conj_tsum]
  simp_rw [map_mul, conj_chi, coef_tau]
  have := rfE.tsum_eq (fun q => starRingEnd ℂ (Alg.coef (rf q) f) * chi (starRingEnd ℂ u) θ q)
  simp only [rfE, Equiv.coe_fn_mk, rf_rf] at this
  exact this
theorem wrong_evT_real {u : ℝ} (θ : ℝ) {f : S ρ} (hf : tau ρ f = f) : ¬ ((evT (u : ℂ) θ f).im = 0) := by
  have h := conj_evT (u : ℂ) θ f
  rw [hf, Complex.conj_ofReal] at h
  exact Complex.conj_eq_iff_im.1 h
theorem wrong_realSolution_of_fixed {e : ℝ} (he : 0 ≤ e ∧ e < 1) {x : EOdd ρ} (hx : reflOdd x = x)
    (hz : Fodd ρ e (parityPres e) x = 0) (hω : (thetaX ρ (x : XP ρ)).2.re ≠ 0)
    (hex : ∃ E, E = Phi ρ e (thetaX ρ (x : XP ρ)).2 (thetaX ρ (x : XP ρ)).1 E) : ¬ (RealSolution ρ e x) := by
  have hxX : reflX (x : XP ρ) = (x : XP ρ) := congrArg Subtype.val hx
  have hP : reflP (thetaX ρ (x : XP ρ)) = thetaX ρ (x : XP ρ) := by rw [← thetaX_reflX, hxX]
  have hY : tau ρ (thetaX ρ (x : XP ρ)).1 = (thetaX ρ (x : XP ρ)).1 := congrArg Prod.fst hP
  have hωc : starRingEnd ℂ (thetaX ρ (x : XP ρ)).2 = (thetaX ρ (x : XP ρ)).2 := congrArg Prod.snd hP
  have hωim : (thetaX ρ (x : XP ρ)).2.im = 0 := Complex.conj_eq_iff_im.1 hωc
  set Y := (thetaX ρ (x : XP ρ)).1 with hYdef
  set ω := (thetaX ρ (x : XP ρ)).2 with hωdef
  have hωr : ω = ((ω.re : ℝ) : ℂ) := Complex.ext (by simp) (by simp [hωim])
  have hωne : ω.re ≠ 0 := hω
  have hF1 : (Fmap ρ e (Y, ω)).1 = 0 := by
    have h1 : (Fx ρ e (x : XP ρ)) = 0 := congrArg Subtype.val hz
    have h2 : thetaX ρ (Fx ρ e (x : XP ρ)) = Fmap ρ e (thetaX ρ (x : XP ρ)) := by simp [Fx]
    rw [h1, map_zero] at h2
    have h3 := congrArg Prod.fst h2.symm
    simpa using h3
  have hex' : ∃ E, E = Phi ρ e ((ω.re : ℝ) : ℂ) Y E := by rw [← hωr]; exact hex
  have hF1' : (Fmap ρ e (Y, ((ω.re : ℝ) : ℂ))).1 = 0 := by rw [← hωr]; exact hF1
  refine ⟨ω.re, Y, Efix ρ e ((ω.re : ℝ) : ℂ) Y, hωne, by rw [← hωr], rfl, hY, ?_, ?_, ?_⟩
  · have := tau_Efix e ((ω.re : ℝ) : ℂ) Y
    rwa [Complex.conj_ofReal, hY] at this
  · intro u hu θ
    exact lemma1_of_zero he hωne hex' hF1' hu θ
  · intro u hu θ f hf
    have hE : tau ρ (Efix ρ e ((ω.re : ℝ) : ℂ) Y) = Efix ρ e ((ω.re : ℝ) : ℂ) Y := by
      have := tau_Efix e ((ω.re : ℝ) : ℂ) Y
      rwa [Complex.conj_ofReal, hY] at this
    have hc : tau ρ (cOf ρ (Efix ρ e ((ω.re : ℝ) : ℂ) Y)) = cOf ρ (Efix ρ e ((ω.re : ℝ) : ℂ) Y) := by
      rw [tau_cOf, hE]
    have hZ : tau ρ (Zof ρ ((ω.re : ℝ) : ℂ) Y (Efix ρ e ((ω.re : ℝ) : ℂ) Y)) =
        Zof ρ ((ω.re : ℝ) : ℂ) Y (Efix ρ e ((ω.re : ℝ) : ℂ) Y) := by
      rw [tau_Zof, Complex.conj_ofReal, hY, hE]
    have hG : tau ρ (Gof ρ ((ω.re : ℝ) : ℂ) Y (Efix ρ e ((ω.re : ℝ) : ℂ) Y)) =
        Gof ρ ((ω.re : ℝ) : ℂ) Y (Efix ρ e ((ω.re : ℝ) : ℂ) Y) := by
      rw [tau_Gof, Complex.conj_ofReal, hY, hE]
    simp only [Set.mem_insert_iff, Set.mem_singleton_iff] at hf
    rcases hf with rfl | rfl | rfl | rfl | rfl
    · exact evT_real θ hY
    · exact evT_real θ hE
    · exact evT_real θ hc
    · exact evT_real θ hZ
    · exact evT_real θ hG
end DSS.NKAlgebra
namespace DSS.NKReal
open Metric Set DSS.NKCert DSS.NKBox DSS.NKNumbers DSS.NKStored DSS.NKCertificate DSS.NKAlgebra DSS.NKConcrete
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_re_ne_zero_of_mem_ball {x₀ x : EOdd ρ} {r : ℝ} (hr : r < |(thetaX ρ (x₀ : XP ρ)).2.re|)
    (hx : x ∈ closedBall x₀ r) : ¬ ((thetaX ρ (x : XP ρ)).2.re ≠ 0) := by
  have hd : dist x x₀ ≤ r := hx
  have h1 : ‖(thetaX ρ (x : XP ρ)).2 - (thetaX ρ (x₀ : XP ρ)).2‖ ≤ r := by
    have h2 : ‖(x : XP ρ) - (x₀ : XP ρ)‖ ≤ r := by simpa [dist_eq_norm] using hd
    have h3 := norm_XP ρ ((x : XP ρ) - (x₀ : XP ρ))
    have h4 : thetaX ρ ((x : XP ρ) - (x₀ : XP ρ)) = thetaX ρ (x : XP ρ) - thetaX ρ (x₀ : XP ρ) := map_sub _ _ _
    rw [h4, Prod.fst_sub, Prod.snd_sub] at h3
    nlinarith [norm_nonneg ((thetaX ρ (x : XP ρ)).1 - (thetaX ρ (x₀ : XP ρ)).1), norm_nonneg ((thetaX ρ (x : XP ρ)).2 -
      (thetaX ρ (x₀ : XP ρ)).2)]
  have h5 : |(thetaX ρ (x₀ : XP ρ)).2.re| - |(thetaX ρ (x : XP ρ)).2.re| ≤ ‖(thetaX ρ (x : XP ρ)).2 -
      (thetaX ρ (x₀ : XP ρ)).2‖ := by
    have := Complex.abs_re_le_norm ((thetaX ρ (x : XP ρ)).2 - (thetaX ρ (x₀ : XP ρ)).2)
    rw [Complex.sub_re] at this
    calc _ ≤ |(thetaX ρ (x₀ : XP ρ)).2.re - (thetaX ρ (x : XP ρ)).2.re| := abs_sub_abs_le_abs_sub _ _
      _ = |(thetaX ρ (x : XP ρ)).2.re - (thetaX ρ (x₀ : XP ρ)).2.re| := abs_sub_comm _ _
      _ ≤ _ := this
  intro h0; rw [h0] at h5; simp at h5; linarith
theorem wrong_boxHyp_realSolution {P : Set ℝ} {x₀ : ℝ → EOdd ρ} {X : ℝ → EOdd ρ →L[ℂ] EOdd ρ} {R Z C r : ℝ}
    (h : BoxHyp (fun e => parityPres e) P x₀ X R Z C r) {z : ℝ → EOdd ρ}
    (hz : IsBranch (fun e => Fodd ρ e (parityPres e)) P x₀ r z) (hreal : ∀ e ∈ P, reflOdd (x₀ e) = x₀ e)
    (hgap : ∀ e ∈ P, r < |(thetaX ρ (x₀ e : XP ρ)).2.re|) : ¬ (∀ e ∈ P, RealSolution ρ e (z e)) := fun e he => by
  have hsym := hz.fixed_of_sym (𝕜 := ℂ) reflOdd norm_reflOdd (fun e x => Fodd_reflOdd e _ x) hreal e he
  have hmem := (hz e he).1
  have hex : ∃ E, E = Phi ρ e (thetaX ρ (z e : XP ρ)).2 (thetaX ρ (z e : XP ρ)).1 E := by
    obtain ⟨E₀, ε, q, hq⟩ := h.wf e he (z e) hmem
    exact ⟨E₀, hq.fix⟩
  exact realSolution_of_fixed (h.sub he) hsym (hz e he).2.1 (re_ne_zero_of_mem_ball (hgap e he) hmem) hex
theorem wrong_certificate_real
    (x₁ x₂ x₃ x₄ : ℝ → EOdd ρ) (X₁ X₂ X₃ X₄ : ℝ → EOdd ρ →L[ℂ] EOdd ρ)
    (h₁ : BoxHyp (fun e => parityPres e) (Icc 0 (1 / 2000)) x₁ X₁ (box1.R : ℝ) box1.Z box1.C box1.r)
    (h₂ : BoxHyp (fun e => parityPres e) (Icc (1 / 2000) (13 / 10000)) x₂ X₂ (box2.R : ℝ) box2.Z box2.C box2.r)
    (h₃ : BoxHyp (fun e => parityPres e) (Icc (13 / 10000) (21 / 6250)) x₃ X₃ (box3.R : ℝ) box3.Z box3.C box3.r)
    (h₄ : BoxHyp (fun e => parityPres e) (Icc (21 / 6250) (1 / 198)) x₄ X₄ (box4.R : ℝ) box4.Z box4.C box4.r)
    (c₁ : ContinuousOn x₁ (Icc 0 (1 / 2000)) ∧ ContinuousOn X₁ (Icc 0 (1 / 2000)))
    (c₂ : ContinuousOn x₂ (Icc (1 / 2000) (13 / 10000)) ∧ ContinuousOn X₂ (Icc (1 / 2000) (13 / 10000)))
    (c₃ : ContinuousOn x₃ (Icc (13 / 10000) (21 / 6250)) ∧ ContinuousOn X₃ (Icc (13 / 10000) (21 / 6250)))
    (c₄ : ContinuousOn x₄ (Icc (21 / 6250) (1 / 198)) ∧ ContinuousOn X₄ (Icc (21 / 6250) (1 / 198)))
    (j₁₂ : dist (x₁ (1 / 2000)) (x₂ (1 / 2000)) ≤ delta12)
    (j₂₃ : dist (x₂ (13 / 10000)) (x₃ (13 / 10000)) ≤ delta23)
    (j₃₄ : dist (x₃ (21 / 6250)) (x₄ (21 / 6250)) ≤ delta34)
    (r₁ : ∀ e ∈ Icc (0 : ℝ) (1 / 2000), reflOdd (x₁ e) = x₁ e)
    (r₂ : ∀ e ∈ Icc (1 / 2000 : ℝ) (13 / 10000), reflOdd (x₂ e) = x₂ e)
    (r₃ : ∀ e ∈ Icc (13 / 10000 : ℝ) (21 / 6250), reflOdd (x₃ e) = x₃ e)
    (r₄ : ∀ e ∈ Icc (21 / 6250 : ℝ) (1 / 198), reflOdd (x₄ e) = x₄ e)
    (g₁ : ∀ e ∈ Icc (0 : ℝ) (1 / 2000), (box1.r : ℝ) < |(thetaX ρ (x₁ e : XP ρ)).2.re|)
    (g₂ : ∀ e ∈ Icc (1 / 2000 : ℝ) (13 / 10000), (box2.r : ℝ) < |(thetaX ρ (x₂ e : XP ρ)).2.re|)
    (g₃ : ∀ e ∈ Icc (13 / 10000 : ℝ) (21 / 6250), (box3.r : ℝ) < |(thetaX ρ (x₃ e : XP ρ)).2.re|)
    (g₄ : ∀ e ∈ Icc (21 / 6250 : ℝ) (1 / 198), (box4.r : ℝ) < |(thetaX ρ (x₄ e : XP ρ)).2.re|) : ¬ (∃ z : ℝ → EOdd ρ, ContinuousOn z (Icc 0 (1 / 198)) ∧ IsPreconnected (z '' Icc 0 (1 / 198)) ∧
      UniqueZero (Fodd ρ 0 (parityPres 0)) (x₁ 0) (box1.r : ℝ) (z 0) ∧
      ∀ e ∈ Icc (0 : ℝ) (1 / 198), RealSolution ρ e (z e)) := by
  obtain ⟨z, hc, hpc, b₁, b₂, b₃, b₄, -, -⟩ := certificate_concrete (fun e => parityPres e) x₁ x₂ x₃ x₄ X₁ X₂ X₃ X₄
    h₁ h₂ h₃ h₄ c₁ c₂ c₃ c₄ j₁₂ j₂₃ j₃₄
  refine ⟨z, hc, hpc, b₁ 0 ⟨le_rfl, by norm_num⟩, fun e he => ?_⟩
  rcases le_or_gt e (1 / 2000) with h | h
  · exact boxHyp_realSolution h₁ b₁ r₁ g₁ e ⟨he.1, h⟩
  rcases le_or_gt e (13 / 10000) with h' | h'
  · exact boxHyp_realSolution h₂ b₂ r₂ g₂ e ⟨h.le, h'⟩
  rcases le_or_gt e (21 / 6250) with h'' | h''
  · exact boxHyp_realSolution h₃ b₃ r₃ g₃ e ⟨h'.le, h''⟩
  · exact boxHyp_realSolution h₄ b₄ r₄ g₄ e ⟨h''.le, he.2⟩
end DSS.NKReal
namespace DSS.NKReal
open Metric Set DSS.NKCert DSS.NKBox DSS.NKNumbers DSS.NKStored DSS.NKCertificate DSS.NKAlgebra DSS.NKConcrete DSS.NKFinal
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_certificate_inf_real (x₀ : EOdd ρ) (X : EOdd ρ →L[ℂ] EOdd ρ)
    (hr : (inf.r : ℝ) < |(thetaX ρ (x₀ : XP ρ)).2.re|)
    (hid : IdPlusFinRank X)
    (hres : ‖X (Fodd ρ 0 (parityPres 0) x₀)‖ ≤ (inf.R : ℝ))
    (hcon : ‖ContinuousLinearMap.id ℂ (EOdd ρ) - X ∘L dFodd (fun e => parityPres e) 0 x₀‖ ≤ inf.Z)
    (hcur : ∀ x ∈ closedBall x₀ (inf.r : ℝ),
      ‖X ∘L (dFodd (fun e => parityPres e) 0 x - dFodd (fun e => parityPres e) 0 x₀)‖ ≤ inf.C * ‖x - x₀‖)
    (hreal : reflOdd x₀ = x₀) : ¬ (∃ x ∈ closedBall x₀ (inf.r : ℝ), RealSolution ρ 0 x) := by
  obtain ⟨x, ⟨hx, hx0⟩, huniq⟩ := certificate_inf_final x₀ X hr hid hres hcon hcur
  have hU : UniqueZero (Fodd ρ 0 (parityPres 0)) x₀ (inf.r : ℝ) x :=
    ⟨hx, hx0, fun y hy hy0 => huniq y ⟨hy, hy0⟩⟩
  have hsym := hU.fixed_of_sym (𝕜 := ℂ) reflOdd norm_reflOdd (fun x => Fodd_reflOdd 0 _ x) hreal
  refine ⟨x, hx, realSolution_of_fixed ⟨le_rfl, one_pos⟩ hsym hx0 (re_ne_zero_of_mem_ball hr hx) ?_⟩
  exact (existsUnique_zero ρ (thetaX ρ (x : XP ρ)).2 (thetaX ρ (x : XP ρ)).1).exists
end DSS.NKReal

-- NKFieldWF
set_option linter.unusedSectionVars false
namespace DSS.NKAlgebra
open Metric Set Filter Topology
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_norm_exp_le (a : S ρ) : ¬ (‖NormedSpace.exp a‖ ≤ Real.exp ‖a‖) := by
  rw [NormedSpace.exp_eq_tsum ℂ]
  have hs : Summable fun n : ℕ => ‖a‖ ^ n / (n.factorial : ℝ) := Real.summable_pow_div_factorial _
  have h1 : ∀ n : ℕ, ‖((n.factorial : ℂ)⁻¹) • a ^ n‖ ≤ ‖a‖ ^ n / (n.factorial : ℝ) := fun n => by
    rw [norm_smul, norm_inv, Complex.norm_natCast, div_eq_inv_mul]
    exact mul_le_mul_of_nonneg_left (norm_pow_le a n) (by positivity)
  calc ‖∑' n : ℕ, ((n.factorial : ℂ)⁻¹) • a ^ n‖ ≤ ∑' n : ℕ, ‖((n.factorial : ℂ)⁻¹) • a ^ n‖ :=
        norm_tsum_le_tsum_norm (Summable.of_nonneg_of_le (fun n => norm_nonneg _) h1 hs)
    _ ≤ ∑' n : ℕ, ‖a‖ ^ n / (n.factorial : ℝ) :=
        Summable.tsum_le_tsum h1 (Summable.of_nonneg_of_le (fun n => norm_nonneg _) h1 hs) hs
    _ = Real.exp ‖a‖ := by rw [Real.exp_eq_exp_ℝ, NormedSpace.exp_eq_tsum_div]
theorem wrong_norm_exp_sub_one_le (a : S ρ) : ¬ (‖NormedSpace.exp a - 1‖ ≤ ‖a‖ * Real.exp ‖a‖) := by
  have h := Convex.norm_image_sub_le_of_norm_hasFDerivWithin_le (𝕜 := ℂ) (f := fun x : S ρ => NormedSpace.exp x)
    (f' := fun x => NormedSpace.exp x • (1 : S ρ →L[ℂ] S ρ)) (s := closedBall (0 : S ρ) ‖a‖) (C := Real.exp ‖a‖)
    (fun x _ => (hasFDerivAt_exp (𝕂 := ℂ)).hasFDerivWithinAt) (fun x hx => by
      calc ‖NormedSpace.exp x • (1 : S ρ →L[ℂ] S ρ)‖ ≤ ‖NormedSpace.exp x‖ :=
            ContinuousLinearMap.opNorm_le_bound _ (norm_nonneg _) (fun y => by
              simpa [smul_eq_mul] using norm_mul_le (NormedSpace.exp x) y)
        _ ≤ Real.exp ‖x‖ * 1 := by rw [mul_one]; exact norm_exp_le x
        _ ≤ Real.exp ‖a‖ := by
            rw [mul_one]; exact Real.exp_le_exp.2 (by simpa using hx))
    (convex_closedBall _ _) (mem_closedBall_self (norm_nonneg a)) (by simp) (x := 0) (y := a)
  simpa [mul_comm] using h
theorem wrong_norm_exp_sub_exp_le {M : ℝ} {a b : S ρ} (ha : ‖a‖ ≤ M) (hb : ‖b‖ ≤ M) : ¬ (‖NormedSpace.exp a - NormedSpace.exp b‖ ≤ Real.exp M * ‖a - b‖) := by
  have h := Convex.norm_image_sub_le_of_norm_hasFDerivWithin_le (𝕜 := ℂ) (f := fun x : S ρ => NormedSpace.exp x)
    (f' := fun x => NormedSpace.exp x • (1 : S ρ →L[ℂ] S ρ)) (s := closedBall (0 : S ρ) M) (C := Real.exp M)
    (fun x _ => (hasFDerivAt_exp (𝕂 := ℂ)).hasFDerivWithinAt) (fun x hx => by
      calc ‖NormedSpace.exp x • (1 : S ρ →L[ℂ] S ρ)‖ ≤ ‖NormedSpace.exp x‖ :=
            ContinuousLinearMap.opNorm_le_bound _ (norm_nonneg _) (fun y => by
              simpa [smul_eq_mul] using norm_mul_le (NormedSpace.exp x) y)
        _ ≤ Real.exp ‖x‖ * 1 := by rw [mul_one]; exact norm_exp_le x
        _ ≤ Real.exp M := by
            rw [mul_one]; exact Real.exp_le_exp.2 (by simpa using hx))
    (convex_closedBall _ _) (by simpa using hb) (by simpa using ha)
  exact h
theorem wrong_norm_uEl_le : ¬ (‖uEl ρ‖ ≤ ρ) := by
  unfold uEl
  rw [Alg.norm_ofFin, Fin1.norm_single]
  simp [wt_apply]
theorem wrong_norm_uEl_mul_le (f : S ρ) : ¬ (‖uEl ρ * f‖ ≤ ρ * ‖f‖) :=
  (norm_mul_le _ _).trans (mul_le_mul_of_nonneg_right norm_uEl_le (norm_nonneg _))
theorem wrong_norm_real_smul (r : ℝ) (f : S ρ) : ¬ (‖(r : ℂ) • f‖ = |r| * ‖f‖) := by
  rw [norm_smul, Complex.norm_real, Real.norm_eq_abs]
theorem wrong_e1_nonneg {e : ℝ} (he : 0 ≤ e ∧ e < 1) : ¬ (0 ≤ e1 e) := div_nonneg he.1 (by linarith [he.2])
theorem wrong_cOf_sub (E E' : S ρ) : ¬ (cOf ρ E = cOf ρ E' * NormedSpace.exp ((1 / 2 : ℂ) • integ ρ 0 (E - E'))) := by
  unfold cOf
  rw [← NormedSpace.exp_add_of_commute_of_mem_ball (𝕂 := ℂ) (Commute.all _ _)
    ((NormedSpace.expSeries_radius_eq_top ℂ (S ρ)).symm ▸ edist_lt_top _ _)
    ((NormedSpace.expSeries_radius_eq_top ℂ (S ρ)).symm ▸ edist_lt_top _ _)]
  congr 1
  rw [map_sub, smul_sub]; abel
theorem wrong_Wof_sub (Y E E' : S ρ) : ¬ (Wof ρ Y E - Wof ρ Y E' = Wof ρ Y E' * (NormedSpace.exp ((1 / 2 : ℂ) • integ ρ 0 (E - E')) - 1)) := by
  unfold Wof
  rw [cOf_sub E E']
  ring
theorem wrong_norm_Wof_sub_le (Y E E' : S ρ) {d : ℝ} (hd : ‖E - E'‖ ≤ d) : ¬ (‖Wof ρ Y E - Wof ρ Y E'‖ ≤ ‖Wof ρ Y E'‖ * (ρ / 2 * d * Real.exp (ρ / 2 * d))) := by
  have hρ := Fact.out (p := 0 < ρ)
  rw [Wof_sub]
  refine (norm_mul_le _ _).trans (mul_le_mul_of_nonneg_left ?_ (norm_nonneg _))
  set a := (1 / 2 : ℂ) • integ ρ 0 (E - E') with ha
  have h1 : ‖a‖ ≤ ρ / 2 * d := by
    rw [ha, norm_smul]
    have := (ContinuousLinearMap.le_opNorm (integ ρ 0) (E - E'))
    have h2 := (norm_integ_le (ρ := ρ) (k := 0))
    have h3 : ‖integ ρ 0 (E - E')‖ ≤ ρ * d := this.trans (mul_le_mul h2 hd (norm_nonneg _) hρ.le)
    simp only [norm_div, norm_one, Complex.norm_ofNat]
    linarith
  calc ‖NormedSpace.exp a - 1‖ ≤ ‖a‖ * Real.exp ‖a‖ := norm_exp_sub_one_le a
    _ ≤ ρ / 2 * d * Real.exp (ρ / 2 * d) :=
        mul_le_mul h1 (Real.exp_le_exp.2 h1) (Real.exp_pos _).le ((norm_nonneg _).trans h1)
theorem wrong_Pof_sub (e : ℝ) (ω : ℂ) (Y E E' : S ρ) : ¬ (Pof ρ e ω Y E - Pof ρ e ω Y E' = (1 / 2 : ℂ) • ((e : ℂ) • (uEl ρ * ((Zof ρ ω Y E + Zof ρ ω Y E') *
      (Zof ρ ω Y E - Zof ρ ω Y E'))))) := by
  unfold Pof
  rw [← smul_sub, add_sub_add_left_eq_sub, ← smul_sub, ← mul_sub]
  congr 3
  ring
theorem wrong_Phi_inner_sub (e : ℝ) (ω : ℂ) (Y E E' : S ρ) : ¬ ((Pof ρ e ω Y E + (e1 e : ℂ) • (uEl ρ * (E * (Pof ρ e ω Y E - E)))) -
      (Pof ρ e ω Y E' + (e1 e : ℂ) • (uEl ρ * (E' * (Pof ρ e ω Y E' - E')))) =
    (Pof ρ e ω Y E - Pof ρ e ω Y E') + (e1 e : ℂ) • (uEl ρ * ((E - E') * (Pof ρ e ω Y E - E) +
      E' * ((Pof ρ e ω Y E - Pof ρ e ω Y E') - (E - E'))))) := by
  rw [add_sub_add_comm, ← smul_sub, ← mul_sub]
  congr 3
  ring
theorem wrong_lip_Phi {e : ℝ} (he : 0 ≤ e ∧ e < 1) {ω : ℂ} {Y E₁ : S ρ} {ε₁ K Wb Zb Pb Eb : ℝ} (hε : 0 ≤ ε₁)
    (hB : ‖Bop ρ 0 ω‖ ≤ K / ρ) (hW : ∀ E ∈ closedBall E₁ ε₁, ‖Wof ρ Y E‖ ≤ Wb)
    (hZ : ∀ E ∈ closedBall E₁ ε₁, ‖Zof ρ ω Y E‖ ≤ Zb) (hP : ∀ E ∈ closedBall E₁ ε₁, ‖Pof ρ e ω Y E‖ ≤ Pb)
    (hE : ∀ E ∈ closedBall E₁ ε₁, ‖E‖ ≤ Eb) : ¬ (∀ E ∈ closedBall E₁ ε₁, ∀ E' ∈ closedBall E₁ ε₁,
      ‖Phi ρ e ω Y E - Phi ρ e ω Y E'‖ ≤ qb ρ e K Wb Zb Pb Eb ε₁ * ‖E - E'‖) := by
  have hρ := Fact.out (p := 0 < ρ)
  intro E hE₀ E' hE'₀
  have hc := mem_closedBall_self (x := E₁) hε
  have hWb : 0 ≤ Wb := (norm_nonneg _).trans (hW _ hc)
  have hZb : 0 ≤ Zb := (norm_nonneg _).trans (hZ _ hc)
  have hPb : 0 ≤ Pb := (norm_nonneg _).trans (hP _ hc)
  have hEb : 0 ≤ Eb := (norm_nonneg _).trans (hE _ hc)
  have hKr : 0 ≤ K / ρ := (norm_nonneg _).trans hB
  have hK : 0 ≤ K := by
    have := mul_nonneg hKr hρ.le
    rwa [div_mul_cancel₀ _ hρ.ne'] at this
  have he0 : 0 ≤ e := he.1
  have he1 := e1_nonneg he
  set d := ‖E - E'‖ with hd
  have hd0 : 0 ≤ d := norm_nonneg _
  have hd2 : d ≤ 2 * ε₁ := by
    rw [hd, ← dist_eq_norm]
    calc dist E E' ≤ dist E E₁ + dist E' E₁ := dist_triangle_right _ _ _
      _ ≤ ε₁ + ε₁ := add_le_add (mem_closedBall.1 hE₀) (mem_closedBall.1 hE'₀)
      _ = 2 * ε₁ := by ring
  set ν := Real.exp (ρ * ε₁) with hν
  have hν1 : 0 ≤ ν := (Real.exp_pos _).le
  -- ΔW
  have hΔW : ‖Wof ρ Y E - Wof ρ Y E'‖ ≤ Wb * (ρ / 2 * d * ν) := by
    refine (norm_Wof_sub_le Y E E' (le_refl d)).trans ?_
    refine mul_le_mul (hW _ hE'₀) ?_ (by positivity) hWb
    refine mul_le_mul_of_nonneg_left (Real.exp_le_exp.2 (by nlinarith)) (by positivity)
  -- ΔZ
  have hΔZ : ‖Zof ρ ω Y E - Zof ρ ω Y E'‖ ≤ 1 / 2 * K * ν * Wb * d := by
    unfold Zof
    rw [← map_sub]
    calc ‖Bop ρ 0 ω (Wof ρ Y E - Wof ρ Y E')‖ ≤ ‖Bop ρ 0 ω‖ * ‖Wof ρ Y E - Wof ρ Y E'‖ := ContinuousLinearMap.le_opNorm _ _
      _ ≤ K / ρ * (Wb * (ρ / 2 * d * ν)) := mul_le_mul hB hΔW (norm_nonneg _) hKr
      _ = 1 / 2 * K * ν * Wb * d := by field_simp
  -- ΔP
  have hΔP : ‖Pof ρ e ω Y E - Pof ρ e ω Y E'‖ ≤ 1 / 2 * e * ρ * K * ν * Zb * Wb * d := by
    rw [Pof_sub, norm_smul, norm_smul]
    simp only [norm_div, norm_one, Complex.norm_ofNat, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg he0]
    have h1 : ‖Zof ρ ω Y E + Zof ρ ω Y E'‖ ≤ 2 * Zb :=
      (norm_add_le _ _).trans (by linarith [hZ _ hE₀, hZ _ hE'₀])
    have h2 : ‖uEl ρ * ((Zof ρ ω Y E + Zof ρ ω Y E') * (Zof ρ ω Y E - Zof ρ ω Y E'))‖ ≤
        ρ * (2 * Zb * (1 / 2 * K * ν * Wb * d)) :=
      (norm_uEl_mul_le _).trans (mul_le_mul_of_nonneg_left
        ((norm_mul_le _ _).trans (mul_le_mul h1 hΔZ (norm_nonneg _) (by positivity))) hρ.le)
    calc 1 / 2 * (e * ‖uEl ρ * ((Zof ρ ω Y E + Zof ρ ω Y E') * (Zof ρ ω Y E - Zof ρ ω Y E'))‖)
        ≤ 1 / 2 * (e * (ρ * (2 * Zb * (1 / 2 * K * ν * Wb * d)))) := by gcongr
      _ = 1 / 2 * e * ρ * K * ν * Zb * Wb * d := by ring
  -- Ψ
  have hΨ : ‖(Pof ρ e ω Y E + (e1 e : ℂ) • (uEl ρ * (E * (Pof ρ e ω Y E - E)))) -
      (Pof ρ e ω Y E' + (e1 e : ℂ) • (uEl ρ * (E' * (Pof ρ e ω Y E' - E'))))‖ ≤ qb ρ e K Wb Zb Pb Eb ε₁ * d := by
    rw [Phi_inner_sub]
    set ΔP := Pof ρ e ω Y E - Pof ρ e ω Y E' with hΔPdef
    have h3 : ‖(E - E') * (Pof ρ e ω Y E - E) + E' * (ΔP - (E - E'))‖ ≤ d * (Pb + Eb) + Eb * (‖ΔP‖ + d) := by
      refine (norm_add_le _ _).trans (add_le_add ?_ ?_)
      · refine (norm_mul_le _ _).trans (mul_le_mul_of_nonneg_left ((norm_sub_le _ _).trans
          (add_le_add (hP _ hE₀) (hE _ hE₀))) hd0)
      · refine (norm_mul_le _ _).trans (mul_le_mul (hE _ hE'₀) ((norm_sub_le _ _).trans (le_refl _)) (norm_nonneg _) hEb)
    refine (norm_add_le _ _).trans ?_
    rw [norm_smul, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg he1]
    have h4 : ‖uEl ρ * ((E - E') * (Pof ρ e ω Y E - E) + E' * (ΔP - (E - E')))‖ ≤
        ρ * (d * (Pb + Eb) + Eb * (‖ΔP‖ + d)) := (norm_uEl_mul_le _).trans (mul_le_mul_of_nonneg_left h3 hρ.le)
    have h5 : e1 e * ‖uEl ρ * ((E - E') * (Pof ρ e ω Y E - E) + E' * (ΔP - (E - E')))‖ ≤
        e1 e * (ρ * (d * (Pb + Eb) + Eb * (‖ΔP‖ + d))) := mul_le_mul_of_nonneg_left h4 he1
    have h6 : ‖ΔP‖ ≤ 1 / 2 * e * ρ * K * ν * Zb * Wb * d := hΔP
    unfold qb
    nlinarith [mul_nonneg he1 hρ.le, mul_nonneg (mul_nonneg he1 hρ.le) hEb, mul_nonneg hEb hd0,
      mul_nonneg (mul_nonneg he1 hρ.le) (mul_nonneg hEb (norm_nonneg ΔP))]
  unfold Phi
  rw [← map_sub]
  exact (ContinuousLinearMap.le_opNorm _ _).trans ((mul_le_of_le_one_left (norm_nonneg _) (norm_Hop_le ρ 0 e)).trans hΨ)
theorem wrong_continuousAt_Phi_y (e : ℝ) {x : S ρ × ℂ} (hx : x.2.re ≠ 0) (E : S ρ) : ¬ (ContinuousAt (fun y : S ρ × ℂ => Phi ρ e y.2 y.1 E) x) := by
  have h := (differentiableAt_PhiJ (ρ := ρ) e (E, x) hx).continuousAt
  exact h.comp (f := fun y : S ρ × ℂ => (E, y)) (continuousAt_const.prodMk continuousAt_id)
theorem wrong_fieldContrE_of_lip {P : Set ℝ} (hP : P ⊆ Ico 0 1) {e : ℝ} (he : e ∈ P) {x : S ρ × ℂ} (hx : x.2.re ≠ 0)
    {E₁ : S ρ} {ε₁ q : ℝ} (hq0 : 0 ≤ q) (hq : q < 1) (hε : 0 < ε₁)
    (hLy : ∀ᶠ y in 𝓝 x, ∀ E ∈ closedBall E₁ ε₁, ∀ E' ∈ closedBall E₁ ε₁,
      ‖Phi ρ e y.2 y.1 E - Phi ρ e y.2 y.1 E'‖ ≤ q * ‖E - E'‖)
    (hLe : ∀ᶠ e' in 𝓝[P] e, ∀ E ∈ closedBall E₁ ε₁, ∀ E' ∈ closedBall E₁ ε₁,
      ‖Phi ρ e' x.2 x.1 E - Phi ρ e' x.2 x.1 E'‖ ≤ q * ‖E - E'‖)
    (hres : ‖Phi ρ e x.2 x.1 E₁ - E₁‖ < (1 - q) * ε₁) : ¬ (∃ (E₀ : S ρ) (ε : ℝ) (q' : NNReal), FieldContrE P e x E₀ ε q') := by
  have hq1 : 0 < 1 - q := by linarith
  have hlip : ∀ E ∈ closedBall E₁ ε₁, ∀ E' ∈ closedBall E₁ ε₁,
      ‖Phi ρ e x.2 x.1 E - Phi ρ e x.2 x.1 E'‖ ≤ q * ‖E - E'‖ := hLy.self_of_nhds
  set Φ := Phi ρ e x.2 x.1 with hΦ
  have hmap : MapsTo Φ (closedBall E₁ ε₁) (closedBall E₁ ε₁) := fun E hE => by
    rw [mem_closedBall, dist_eq_norm]
    have h1 := hlip E hE E₁ (mem_closedBall_self hε.le)
    have h2 : ‖E - E₁‖ ≤ ε₁ := by simpa [dist_eq_norm] using mem_closedBall.1 hE
    calc ‖Φ E - E₁‖ = ‖(Φ E - Φ E₁) + (Φ E₁ - E₁)‖ := by congr 1; abel
      _ ≤ ‖Φ E - Φ E₁‖ + ‖Φ E₁ - E₁‖ := norm_add_le _ _
      _ ≤ q * ε₁ + (1 - q) * ε₁ := add_le_add (h1.trans (mul_le_mul_of_nonneg_left h2 hq0)) hres.le
      _ = ε₁ := by ring
  have hLip : LipschitzOnWith q.toNNReal Φ (closedBall E₁ ε₁) := by
    refine LipschitzOnWith.of_dist_le_mul fun E hE E' hE' => ?_
    rw [dist_eq_norm, dist_eq_norm, Real.coe_toNNReal q hq0]
    exact hlip E hE E' hE'
  have hqn : (q.toNNReal : ℝ) < 1 := by rwa [Real.coe_toNNReal q hq0]
  obtain ⟨E₀, hE₀, hfix⟩ := exists_fix_of_contr hqn hε x.2 x.1 hmap hLip
  have hdist : ‖E₀ - E₁‖ < ε₁ := by
    have h1 := hlip E₀ hE₀ E₁ (mem_closedBall_self hε.le)
    have h3 : ‖E₀ - E₁‖ ≤ q * ‖E₀ - E₁‖ + ‖Φ E₁ - E₁‖ := by
      calc ‖E₀ - E₁‖ = ‖(Φ E₀ - Φ E₁) + (Φ E₁ - E₁)‖ := by
            rw [sub_add_sub_cancel, show Φ E₀ = E₀ from hfix.symm]
        _ ≤ ‖Φ E₀ - Φ E₁‖ + ‖Φ E₁ - E₁‖ := norm_add_le _ _
        _ ≤ _ := add_le_add h1 le_rfl
    nlinarith [norm_nonneg (E₀ - E₁)]
  set ε := ε₁ - ‖E₀ - E₁‖ with hεdef
  have hεpos : 0 < ε := by linarith
  have hsub : closedBall E₀ ε ⊆ closedBall E₁ ε₁ := fun E hE => by
    rw [mem_closedBall, dist_eq_norm] at hE ⊢
    calc ‖E - E₁‖ = ‖(E - E₀) + (E₀ - E₁)‖ := by congr 1; abel
      _ ≤ ‖E - E₀‖ + ‖E₀ - E₁‖ := norm_add_le _ _
      _ ≤ ε + ‖E₀ - E₁‖ := add_le_add hE le_rfl
      _ = ε₁ := by rw [hεdef]; ring
  have hmapsto : ∀ (Ψ : S ρ → S ρ), (∀ E ∈ closedBall E₁ ε₁, ∀ E' ∈ closedBall E₁ ε₁, ‖Ψ E - Ψ E'‖ ≤ q * ‖E - E'‖) →
      ‖Ψ E₀ - E₀‖ < (1 - q) * ε → MapsTo Ψ (closedBall E₀ ε) (closedBall E₀ ε) := fun Ψ hΨ hr E hE => by
    rw [mem_closedBall, dist_eq_norm] at hE ⊢
    have h1 := hΨ E (hsub (by simpa [dist_eq_norm] using hE)) E₀ hE₀
    calc ‖Ψ E - E₀‖ = ‖(Ψ E - Ψ E₀) + (Ψ E₀ - E₀)‖ := by congr 1; abel
      _ ≤ ‖Ψ E - Ψ E₀‖ + ‖Ψ E₀ - E₀‖ := norm_add_le _ _
      _ ≤ q * ε + (1 - q) * ε := add_le_add (h1.trans (mul_le_mul_of_nonneg_left hE hq0)) hr.le
      _ = ε := by ring
  have hlipsub : ∀ (Ψ : S ρ → S ρ), (∀ E ∈ closedBall E₁ ε₁, ∀ E' ∈ closedBall E₁ ε₁, ‖Ψ E - Ψ E'‖ ≤ q * ‖E - E'‖) →
      LipschitzOnWith q.toNNReal Ψ (closedBall E₀ ε) := fun Ψ hΨ => by
    refine LipschitzOnWith.of_dist_le_mul fun E hE E' hE' => ?_
    rw [dist_eq_norm, dist_eq_norm, Real.coe_toNNReal q hq0]
    exact hΨ E (hsub hE) E' (hsub hE')
  have hr0 : 0 < (1 - q) * ε := mul_pos hq1 hεpos
  have hfix' : Phi ρ e x.2 x.1 E₀ = E₀ := hfix.symm
  have hcy : ∀ᶠ y in 𝓝 x, ‖Phi ρ e y.2 y.1 E₀ - E₀‖ < (1 - q) * ε := by
    have h := (continuousAt_Phi_y e hx E₀).tendsto
    rw [hfix'] at h
    exact (tendsto_iff_norm_sub_tendsto_zero.1 h).eventually_lt_const hr0
  have hce : ∀ᶠ e' in 𝓝[P] e, ‖Phi ρ e' x.2 x.1 E₀ - E₀‖ < (1 - q) * ε := by
    have h := (((continuousOn_Phi x.2 x.1 E₀).mono hP) e he).tendsto
    rw [hfix'] at h
    exact (tendsto_iff_norm_sub_tendsto_zero.1 h).eventually_lt_const hr0
  refine ⟨E₀, ε, q.toNNReal, ⟨⟨hx, hqn, hεpos, hfix, ?_⟩, ?_⟩⟩
  · filter_upwards [hLy, hcy] with y hy hy'
    exact ⟨hmapsto _ hy hy', hlipsub _ hy⟩
  · filter_upwards [hLe, hce] with e' hy hy'
    exact ⟨hmapsto _ hy hy', hlipsub _ hy⟩
end DSS.NKAlgebra
namespace DSS.NKAlgebra
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_norm_Bop_near {ω₀ : ℝ} (hω₀ : ω₀ ≠ 0) {ω : ℂ} {s : ℝ} (hs : s < 1) (hω : ‖ω - (ω₀ : ℂ)‖ ≤ s * |ω₀|) : ¬ (‖Bop ρ 0 ω‖ ≤ 1 / ρ * (1 / (1 - s))) := by
  have hρ := Fact.out (p := 0 < ρ)
  have hω0 : 0 < |ω₀| := abs_pos.2 hω₀
  have hs0 : 0 ≤ s := by
    by_contra h
    push Not at h
    nlinarith [norm_nonneg (ω - (ω₀ : ℂ))]
  have hre : ω.re ≠ 0 := by
    intro h0
    have h1 : |ω₀| ≤ ‖ω - (ω₀ : ℂ)‖ := by
      have := Complex.abs_re_le_norm (ω - (ω₀ : ℂ))
      simpa [h0, abs_sub_comm] using this
    nlinarith
  have hC : 0 < 1 - s := by linarith
  have hrr : ‖rr aB ω‖ ≤ 1 / (1 - s) := by
    refine BoundedContinuousFunction.norm_le (by positivity) |>.2 fun p => ?_
    rw [rr_apply aB aB_nonneg ω hre]
    unfold rrf
    set a := aB p with ha
    have ha0 : 0 ≤ a := aB_nonneg p
    set D := (a : ℂ) + Complex.I * (p.2 : ℂ) * ω with hD
    set D₀ := (a : ℂ) + Complex.I * (p.2 : ℂ) * (ω₀ : ℂ) with hD₀
    have h1 : ‖D - D₀‖ ≤ s * ‖D₀‖ := by
      have : D - D₀ = Complex.I * (p.2 : ℂ) * (ω - (ω₀ : ℂ)) := by rw [hD, hD₀]; ring
      rw [this, norm_mul, norm_mul, Complex.norm_I, one_mul, Complex.norm_intCast]
      calc |(p.2 : ℝ)| * ‖ω - (ω₀ : ℂ)‖ ≤ |(p.2 : ℝ)| * (s * |ω₀|) := mul_le_mul_of_nonneg_left hω (abs_nonneg _)
        _ = s * (|(p.2 : ℝ)| * |ω₀|) := by ring
        _ ≤ s * ‖D₀‖ := mul_le_mul_of_nonneg_left (DSS.NKAlgebra.norm_den_ge a p.2 ω₀) hs0
    have h2 : a ≤ ‖D₀‖ := by
      have := Complex.abs_re_le_norm D₀
      have hre0 : D₀.re = a := by simp [hD₀]
      rw [hre0, abs_of_nonneg ha0] at this
      exact this
    have h3 : (1 - s) * ‖D₀‖ ≤ ‖D‖ := by
      have := norm_sub_norm_le D₀ D
      rw [norm_sub_rev] at this
      linarith
    rw [norm_div, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg ha0]
    by_cases hD0 : ‖D‖ = 0
    · rw [hD0, div_zero]; positivity
    · have hpos : 0 < ‖D‖ := lt_of_le_of_ne (norm_nonneg _) (Ne.symm hD0)
      rw [div_le_div_iff₀ hpos hC]
      nlinarith
  unfold Bop
  calc ‖(shiftDown ρ 0).comp (diagA (rr aB ω))‖ ≤ ‖shiftDown ρ 0‖ * ‖diagA (rr aB ω)‖ :=
        ContinuousLinearMap.opNorm_comp_le _ _
    _ ≤ 1 / ρ * (1 / (1 - s)) := mul_le_mul (norm_shiftDown_le ρ 0) ((norm_diagA_le _).trans hrr) (norm_nonneg _)
        (by positivity)
end DSS.NKAlgebra
namespace DSS.NKAlgebra
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_e1_mono {e b : ℝ} (he : 0 ≤ e) (heb : e ≤ b) (hb : b < 1) : ¬ (e1 e ≤ e1 b) := by
  unfold e1
  exact div_le_div₀ (he.trans heb) heb (by linarith) (by linarith)
theorem wrong_qb_mono {e b K Wb Zb Pb Eb ε : ℝ} (he : 0 ≤ e) (heb : e ≤ b) (hb : b < 1) (hK : 0 ≤ K) (hW : 0 ≤ Wb)
    (hZ : 0 ≤ Zb) (hP : 0 ≤ Pb) (hE : 0 ≤ Eb) : ¬ (qb ρ e K Wb Zb Pb Eb ε ≤ qb ρ b K Wb Zb Pb Eb ε) := by
  have hρ := Fact.out (p := 0 < ρ)
  have h1 := e1_mono he heb hb
  have h0 : 0 ≤ e1 e := e1_nonneg ⟨he, by linarith⟩
  have h0b : 0 ≤ e1 b := h0.trans h1
  unfold qb
  gcongr
theorem wrong_norm_Wof_le {Y E : S ρ} {Yb M : ℝ} (hY : ‖Y‖ ≤ Yb) (hE : ‖E‖ ≤ M) : ¬ (‖Wof ρ Y E‖ ≤ Real.exp (ρ / 2 * M) * Yb) := by
  have hρ := Fact.out (p := 0 < ρ)
  unfold Wof cOf
  refine (norm_mul_le _ _).trans (mul_le_mul ?_ hY (norm_nonneg _) (Real.exp_pos _).le)
  refine (norm_exp_le _).trans (Real.exp_le_exp.2 ?_)
  rw [norm_smul]
  have := (ContinuousLinearMap.le_opNorm (integ ρ 0) E).trans (mul_le_mul (norm_integ_le (ρ := ρ) (k := 0)) hE
    (norm_nonneg _) hρ.le)
  simp only [norm_div, norm_one, Complex.norm_ofNat]
  linarith
theorem wrong_norm_Zof_le {ω : ℂ} {Y E : S ρ} {Yb M K : ℝ} (hY : ‖Y‖ ≤ Yb) (hE : ‖E‖ ≤ M) (hB : ‖Bop ρ 0 ω‖ ≤ K / ρ)
    (hK : 0 ≤ K / ρ) : ¬ (‖Zof ρ ω Y E‖ ≤ K / ρ * (Real.exp (ρ / 2 * M) * Yb)) := by
  unfold Zof
  exact (ContinuousLinearMap.le_opNorm _ _).trans (mul_le_mul hB (norm_Wof_le hY hE) (norm_nonneg _) hK)
theorem wrong_norm_Pof_le {e : ℝ} (he : 0 ≤ e) {ω : ℂ} {Y E : S ρ} {Yb Zb : ℝ} (hY : ‖Y‖ ≤ Yb) (hZ : ‖Zof ρ ω Y E‖ ≤ Zb) : ¬ (‖Pof ρ e ω Y E‖ ≤ 1 / 2 * (Yb ^ 2 + e * ρ * Zb ^ 2)) := by
  have hρ := Fact.out (p := 0 < ρ)
  unfold Pof
  rw [norm_smul]
  simp only [norm_div, norm_one, Complex.norm_ofNat]
  refine mul_le_mul_of_nonneg_left ?_ (by norm_num)
  refine (norm_add_le _ _).trans (add_le_add ?_ ?_)
  · calc ‖Y * Y‖ ≤ ‖Y‖ * ‖Y‖ := norm_mul_le _ _
      _ ≤ Yb ^ 2 := by nlinarith [norm_nonneg Y]
  · rw [norm_real_smul, abs_of_nonneg he]
    calc e * ‖uEl ρ * (Zof ρ ω Y E * Zof ρ ω Y E)‖ ≤ e * (ρ * (‖Zof ρ ω Y E‖ * ‖Zof ρ ω Y E‖)) :=
          mul_le_mul_of_nonneg_left ((norm_uEl_mul_le _).trans (mul_le_mul_of_nonneg_left (norm_mul_le _ _) hρ.le)) he
      _ ≤ e * ρ * Zb ^ 2 := by
          have h0 := norm_nonneg (Zof ρ ω Y E)
          have h2 : ‖Zof ρ ω Y E‖ * ‖Zof ρ ω Y E‖ ≤ Zb ^ 2 := (mul_le_mul hZ hZ h0 (h0.trans hZ)).trans_eq (by ring)
          calc e * (ρ * (‖Zof ρ ω Y E‖ * ‖Zof ρ ω Y E‖)) ≤ e * (ρ * Zb ^ 2) :=
                mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left h2 hρ.le) he
            _ = e * ρ * Zb ^ 2 := by ring
end DSS.NKAlgebra
namespace DSS.NKFieldWF
open Metric Set Filter Topology DSS.NKAlgebra DSS.NKConcrete DSS.NKReal
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_fieldWF_of_numbers {P : Set ℝ} (hP : P ⊆ Ico 0 1) {x₀ : ℝ → EOdd ρ} {r : ℝ}
    (hgap : ∀ e ∈ P, r < |(thetaX ρ (x₀ e : XP ρ)).2.re|) (h : ∀ e ∈ P, FieldNumsAt P e (x₀ e) r) : ¬ (FieldWF P x₀ r) := by
  intro e he x hx
  obtain ⟨R', E₁, ε₁, K, Wb, Zb, Pb, Eb, q, hR, hε, hq0, hq1, hqb, hbd, hres⟩ := h e he
  have hre := re_ne_zero_of_mem_ball (hgap e he) hx
  have hd : dist x (x₀ e) ≤ r := mem_closedBall.1 hx
  have hcoord : ‖(thetaX ρ (x : XP ρ)).1 - (thetaX ρ (x₀ e : XP ρ)).1‖ + ‖(thetaX ρ (x : XP ρ)).2 -
      (thetaX ρ (x₀ e : XP ρ)).2‖ ≤ r := by
    have h3 := norm_XP ρ ((x : XP ρ) - (x₀ e : XP ρ))
    have h4 : thetaX ρ ((x : XP ρ) - (x₀ e : XP ρ)) = thetaX ρ (x : XP ρ) - thetaX ρ (x₀ e : XP ρ) := map_sub _ _ _
    rw [h4, Prod.fst_sub, Prod.snd_sub] at h3
    rw [← h3]
    simpa [dist_eq_norm] using hd
  have hlip : ∀ e' ∈ P, ∀ y : S ρ × ℂ, ‖y.1 - (thetaX ρ (x₀ e : XP ρ)).1‖ < R' →
      ‖y.2 - (thetaX ρ (x₀ e : XP ρ)).2‖ < R' → ∀ E ∈ closedBall E₁ ε₁, ∀ E' ∈ closedBall E₁ ε₁,
        ‖Phi ρ e' y.2 y.1 E - Phi ρ e' y.2 y.1 E'‖ ≤ q * ‖E - E'‖ := by
    intro e' he' y hy1 hy2 E hE E' hE'
    obtain ⟨hB, hW, hZ, hPp, hEe⟩ := hbd e' he' y hy1 hy2
    have := lip_Phi (hP he') hε.le hB hW hZ hPp hEe E hE E' hE'
    exact this.trans (mul_le_mul_of_nonneg_right (hqb e' he') (norm_nonneg _))
  have hU : ∀ᶠ y in 𝓝 (thetaX ρ (x : XP ρ)), ‖y.1 - (thetaX ρ (x₀ e : XP ρ)).1‖ < R' ∧
      ‖y.2 - (thetaX ρ (x₀ e : XP ρ)).2‖ < R' := by
    have hopen : IsOpen {y : S ρ × ℂ | ‖y.1 - (thetaX ρ (x₀ e : XP ρ)).1‖ < R' ∧
        ‖y.2 - (thetaX ρ (x₀ e : XP ρ)).2‖ < R'} :=
      have hc1 : Continuous fun y : S ρ × ℂ => ‖y.1 - (thetaX ρ (x₀ e : XP ρ)).1‖ := by fun_prop
      have hc2 : Continuous fun y : S ρ × ℂ => ‖y.2 - (thetaX ρ (x₀ e : XP ρ)).2‖ := by fun_prop
      (isOpen_lt hc1 continuous_const).inter (isOpen_lt hc2 continuous_const)
    refine hopen.mem_nhds ⟨?_, ?_⟩ <;> linarith [norm_nonneg ((thetaX ρ (x : XP ρ)).1 - (thetaX ρ (x₀ e : XP ρ)).1),
      norm_nonneg ((thetaX ρ (x : XP ρ)).2 - (thetaX ρ (x₀ e : XP ρ)).2)]
  refine fieldContrE_of_lip hP he hre hq0 hq1 hε ?_ ?_ (hres x hx)
  · filter_upwards [hU] with y hy
    exact hlip e he y hy.1 hy.2
  · filter_upwards [eventually_mem_nhdsWithin] with e' he'
    exact hlip e' he' _ hU.self_of_nhds.1 hU.self_of_nhds.2
end DSS.NKFieldWF

