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
#1329 (leanreal, proof/FORMAL.md rows 64 to 66): for every theorem of `DSS/NKFieldWF.lean`, a copy `wrong_<name>` whose
conclusion `P` is replaced by `¬ P`, under the proof script of the true theorem. This file must NOT compile.
From `lean/`:

    lake env lean review/MustFail_leanreal_2.lean     -- exit 1, with 24 errors

Made by `review/make_mustfail_leanreal.py` from the sources.
-/

-- NKFieldWF
set_option linter.unusedSectionVars false
namespace DSS.NKAlgebra
open Metric Set Filter Topology
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_norm_one_S : ¬ (‖(1 : S ρ)‖ = 1) := by
  have h := Alg.norm_ofFin (1 : Fin1 (wt ρ 0))
  rw [Fin1.norm_one'] at h
  have h1 : (((1 : Fin1 (wt ρ 0)) : Alg (wt ρ 0))) = (1 : S ρ) := rfl
  rw [h1] at h
  exact h
theorem wrong_norm_exp_le (a : S ρ) : ¬ (‖NormedSpace.exp a‖ ≤ Real.exp ‖a‖) := by
  have : NormOneClass (S ρ) := ⟨norm_one_S⟩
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

