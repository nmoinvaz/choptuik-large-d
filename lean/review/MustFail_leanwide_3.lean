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
#1329 (leanwide, proof/FORMAL.md rows 82 to 84): for every theorem of `DSS/NKWideTau.lean`, `DSS/NKWideTau2.lean`, `DSS/NKWideTau3.lean`, `DSS/NKWideTau4.lean`, a copy `wrong_<name>` whose
conclusion `P` is replaced by `¬ P`, under the proof script of the true theorem. This file must NOT compile.
From `lean/`:

    lake env lean review/MustFail_leanwide_3.lean     -- exit 1, with 39 errors

Made by `review/make_mustfail_leanwide.py` from the sources.
-/

-- NKWideTau
set_option linter.unusedSectionVars false
namespace DSS.NKWideTau
open DSS.NKAlgebra DSS.NKHigh DSS.NKWide DSS.NKWideColumn DSS.NKWideBound DSS.NKComplexE Filter Topology
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_hc_real {e : ℝ} (m : ℕ) : ¬ (hc (e : ℂ) m = (((1 / (1 + e1 e * (2 * (m : ℝ) + 2)) : ℝ)) : ℂ)) := by
  unfold hc e1; push_cast; ring_nf
theorem wrong_h_mem {e : ℝ} (he : 0 ≤ e ∧ e < 1) (m : ℕ) : ¬ (0 ≤ 1 / (1 + e1 e * (2 * (m : ℝ) + 2)) ∧
    1 / (1 + e1 e * (2 * (m : ℝ) + 2)) ≤ 1) := by
  have h1 := e1_nonneg he
  have h2 : (0 : ℝ) ≤ e1 e * (2 * (m : ℝ) + 2) := by positivity
  refine ⟨by positivity, ?_⟩
  rw [div_le_one (by linarith)]; linarith
theorem wrong_norm_coef_Dh {e : ℝ} (he : 0 ≤ e ∧ e < 1) (N₀ : ℕ) (f : S ρ) (p : Idx) : ¬ (‖Alg.coef p (Dh ρ e N₀ f)‖ ≤ (if N₀ < p.1 then 1 else 0) * ‖Alg.coef p f‖) := by
  obtain ⟨j, μ⟩ := p
  unfold Dh
  rw [sub_apply, coef_Hop_sub_HopT ρ he N₀ f j μ, norm_mul]
  by_cases hj : j ≤ N₀
  · have h1 : hc (e : ℂ) (min j N₀) = 1 / (1 + (e1 e : ℂ) * (2 * j + 2)) := by
      unfold hc; rw [min_eq_left hj]; unfold e1; push_cast; ring_nf
    rw [h1, sub_self, norm_zero, zero_mul]
    simp only [not_lt.2 hj, ite_false, zero_mul, le_refl]
  · have hj' : N₀ < j := not_le.1 hj
    simp only [hj', ite_true, one_mul]
    refine mul_le_of_le_one_left (norm_nonneg _) ?_
    have h1 : (1 / (1 + (e1 e : ℂ) * (2 * j + 2))) = (((1 / (1 + e1 e * (2 * (j : ℝ) + 2)) : ℝ)) : ℂ) := by push_cast; ring
    rw [h1, hc_real, ← Complex.ofReal_sub, Complex.norm_real, Real.norm_eq_abs, abs_le]
    obtain ⟨a0, a1⟩ := h_mem he j
    obtain ⟨b0, b1⟩ := h_mem he (min j N₀)
    constructor <;> linarith
theorem wrong_norm_Dh_le {e : ℝ} (he : 0 ≤ e ∧ e < 1) (N₀ : ℕ) {x' : ℝ} (hx' : 1 < x') {C : ℝ} {f : S ρ}
    (hf : Bd (fun p : Idx => (ρ * x') ^ p.1) C f) : ¬ (‖Dh ρ e N₀ f‖ ≤ (x' ^ (N₀ + 1))⁻¹ * C) := by
  have hρ : 0 < ρ := Fact.out
  have hx0 : 0 < x' := by linarith
  rw [← bd_wt_iff]
  refine Bd.of_le (g := f) (fun p => ?_) (hf.scale (c := (x' ^ (N₀ + 1))⁻¹) (by positivity))
  refine (mul_le_mul_of_nonneg_right (norm_coef_Dh he N₀ f p) (pow_nonneg hρ.le _)).trans ?_
  by_cases hp : N₀ < p.1
  · simp only [hp, ite_true, one_mul]
    have h1 : x' ^ (N₀ + 1) ≤ x' ^ p.1 := pow_le_pow_right₀ hx'.le hp
    have h2 : 0 ≤ ‖Alg.coef p f‖ * ρ ^ p.1 := mul_nonneg (norm_nonneg _) (pow_nonneg hρ.le _)
    calc ‖Alg.coef p f‖ * ρ ^ p.1 = ‖Alg.coef p f‖ * ρ ^ p.1 * 1 := by ring
      _ ≤ ‖Alg.coef p f‖ * ρ ^ p.1 * ((x' ^ (N₀ + 1))⁻¹ * x' ^ p.1) := by
          refine mul_le_mul_of_nonneg_left ?_ h2
          rw [inv_mul_eq_div, le_div_iff₀ (by positivity)]; linarith
      _ = ‖Alg.coef p f‖ * ((x' ^ (N₀ + 1))⁻¹ * (ρ * x') ^ p.1) := by rw [mul_pow]; ring
  · simp only [hp, ite_false, zero_mul]
    have : 0 ≤ ‖Alg.coef p f‖ * ((x' ^ (N₀ + 1))⁻¹ * (ρ * x') ^ p.1) := by positivity
    exact this
theorem wrong_Phi_eq_Q (e : ℝ) (ω : ℂ) (Y E : S ρ) : ¬ (Phi ρ e ω Y E = Hop ρ 0 e (Qof e ω Y E)) := rfl
theorem wrong_PhiT_real_eq (N₀ : ℕ) {e : ℝ} (ω : ℂ) (Y E : S ρ) : ¬ (PhiT ρ N₀ (e : ℂ) ω Y E = HopT ρ N₀ (e : ℂ) (Qof e ω Y E)) := by
  unfold PhiT Qof
  rw [PofC_real]
  congr 3
  unfold e1; push_cast; ring
theorem wrong_bd_uEl {r : ℝ} (hr : 0 ≤ r) (σ : ℝ) : ¬ (Bd (uW r σ) r (uEl ρ)) := by
  classical
  intro F
  have hk : ∀ q : Idx, Alg.coef q (uEl ρ) = if ((1 : ℕ), (0 : ℤ)) = q then 1 else 0 := by
    intro q
    simp [uEl, Alg.coef_coe, Fin1.cf_single, Finsupp.single_apply]
  simp only [hk]
  have hv : uW r σ ((1 : ℕ), (0 : ℤ)) = r := by simp [uW]
  calc ∑ q ∈ F, ‖(if ((1 : ℕ), (0 : ℤ)) = q then (1 : ℂ) else 0)‖ * uW r σ q ≤
        ∑ q ∈ F, (if ((1 : ℕ), (0 : ℤ)) = q then uW r σ q else 0) := by
        refine Finset.sum_le_sum fun q _ => ?_
        split_ifs <;> simp
    _ ≤ r := by
        rw [Finset.sum_ite_eq]
        split_ifs
        · rw [hv]
        · exact hr
theorem wrong_bd_Q {r σ : ℝ} (hr : 0 < r) (hσ : 0 ≤ σ) {e : ℝ} (he : 0 ≤ e ∧ e < 1) {ω : ℂ} {Y E : S ρ} {Pn En : ℝ}
    (hP : Bd (uW r σ) Pn (Pof ρ e ω Y E)) (hE : Bd (uW r σ) En E) : ¬ (Bd (uW r σ) (Pn + e1 e * (r * (En * (Pn + En)))) (Qof e ω Y E)) := by
  have hn : ∀ p, 0 ≤ uW r σ p := uW_nonneg hr.le σ
  have hmul : ∀ p q, uW r σ (p + q) ≤ uW r σ p * uW r σ q := fun p q => uW_add hr.le hσ p q
  have h1 : Bd (uW r σ) (Pn + En) (Pof ρ e ω Y E - E) := hP.sub hn hE
  have h2 := Bd.mul1 hn hn hmul hE h1
  have h3 := Bd.mul1 hn hn hmul (bd_uEl (ρ := ρ) hr.le σ) h2
  have h4 := h3.smul (e1 e : ℂ)
  have h5 := hP.add hn h4
  refine h5.mono_C (le_of_eq ?_)
  have : ‖(e1 e : ℂ)‖ = e1 e := by rw [Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg (e1_nonneg he)]
  rw [this]
theorem wrong_delta_E {e : ℝ} (he : 0 ≤ e ∧ e < 1) {N₀ : ℕ} {ω : ℝ} {Y E Et : S ρ} (hE : E = Phi ρ e (ω : ℂ) Y E)
    (hEt : Et = PhiT ρ N₀ (e : ℂ) (ω : ℂ) Y Et) {q : ℝ} (hq : q < 1)
    (hlip : ‖PhiT ρ N₀ (e : ℂ) (ω : ℂ) Y E - PhiT ρ N₀ (e : ℂ) (ω : ℂ) Y Et‖ ≤ q * ‖E - Et‖) {x' : ℝ} (hx' : 1 < x')
    {Pn En : ℝ} (hP : Bd (uW (ρ * x') 0) Pn (Pof ρ e (ω : ℂ) Y E)) (hEx : Bd (uW (ρ * x') 0) En E) : ¬ (‖Et - E‖ ≤ (x' ^ (N₀ + 1))⁻¹ * (Pn + e1 e * (ρ * x' * (En * (Pn + En)))) / (1 - q)) := by
  have hρ : 0 < ρ := Fact.out
  have hρx : 0 < ρ * x' := by nlinarith
  have hQ := bd_Q hρx le_rfl he hP hEx
  have hQ' : Bd (fun p : Idx => (ρ * x') ^ p.1) (Pn + e1 e * (ρ * x' * (En * (Pn + En)))) (Qof e (ω : ℂ) Y E) :=
    hQ.mono_v fun p => by rw [uW_zero]
  have hD := norm_Dh_le he N₀ hx' hQ'
  have h1 : E - Et = Dh ρ e N₀ (Qof e (ω : ℂ) Y E) + (PhiT ρ N₀ (e : ℂ) (ω : ℂ) Y E - PhiT ρ N₀ (e : ℂ) (ω : ℂ) Y Et) := by
    have e1' : Phi ρ e (ω : ℂ) Y E = Hop ρ 0 e (Qof e (ω : ℂ) Y E) := rfl
    have e2 : PhiT ρ N₀ (e : ℂ) (ω : ℂ) Y E = HopT ρ N₀ (e : ℂ) (Qof e (ω : ℂ) Y E) := PhiT_real_eq N₀ _ _ _
    unfold Dh
    rw [sub_apply, ← hEt, e2, ← e1', ← hE]
    abel
  have h2 : ‖E - Et‖ ≤ (x' ^ (N₀ + 1))⁻¹ * (Pn + e1 e * (ρ * x' * (En * (Pn + En)))) + q * ‖E - Et‖ := by
    calc ‖E - Et‖ = ‖Dh ρ e N₀ (Qof e (ω : ℂ) Y E) + (PhiT ρ N₀ (e : ℂ) (ω : ℂ) Y E - PhiT ρ N₀ (e : ℂ) (ω : ℂ) Y Et)‖ :=
          congrArg norm h1
      _ ≤ _ := (norm_add_le _ _).trans (add_le_add hD hlip)
  rw [← norm_neg (Et - E), neg_sub]
  rw [le_div_iff₀ (by linarith)]
  nlinarith
end DSS.NKWideTau

-- NKWideTau2
set_option linter.unusedSectionVars false
namespace DSS.NKWideTau2
open DSS.NKAlgebra DSS.NKHigh DSS.NKWide DSS.NKWideColumn DSS.NKWideBound DSS.NKWideTau DSS.NKComplexE
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_c_diff (E Et : S ρ) {dE : ℝ} (h : ‖Et - E‖ ≤ dE) : ¬ (‖cOf ρ Et - cOf ρ E‖ ≤ ‖cOf ρ E‖ * (ρ / 2 * dE * Real.exp (ρ / 2 * dE))) := by
  have hρ : 0 < ρ := Fact.out
  have h1 : cOf ρ Et - cOf ρ E = cOf ρ E * (NormedSpace.exp ((1 / 2 : ℂ) • integ ρ 0 (Et - E)) - 1) := by
    rw [cOf_sub Et E]; ring_nf
  rw [h1]
  refine (norm_mul_le _ _).trans (mul_le_mul_of_nonneg_left ?_ (norm_nonneg _))
  set a := (1 / 2 : ℂ) • integ ρ 0 (Et - E) with ha
  have h1 : ‖a‖ ≤ ρ / 2 * dE := by
    rw [ha, norm_smul]
    have := (ContinuousLinearMap.le_opNorm (integ ρ 0) (Et - E))
    have h2 := (norm_integ_le (ρ := ρ) (k := 0))
    have h3 : ‖integ ρ 0 (Et - E)‖ ≤ ρ * dE := this.trans (mul_le_mul h2 h (norm_nonneg _) hρ.le)
    simp only [norm_div, norm_one, Complex.norm_ofNat]
    linarith
  calc ‖NormedSpace.exp a - 1‖ ≤ ‖a‖ * Real.exp ‖a‖ := norm_exp_sub_one_le a
    _ ≤ ρ / 2 * dE * Real.exp (ρ / 2 * dE) :=
        mul_le_mul h1 (Real.exp_le_exp.2 h1) (Real.exp_pos _).le ((norm_nonneg _).trans h1)
theorem wrong_W_diff (Y E Et : S ρ) {dc : ℝ} (h : ‖cOf ρ Et - cOf ρ E‖ ≤ dc) : ¬ (‖Wof ρ Y Et - Wof ρ Y E‖ ≤ dc * ‖Y‖) := by
  have : Wof ρ Y Et - Wof ρ Y E = (cOf ρ Et - cOf ρ E) * Y := by unfold Wof; ring
  rw [this]
  exact (norm_mul_le _ _).trans (mul_le_mul_of_nonneg_right h (norm_nonneg _))
theorem wrong_Z_diff {ω : ℝ} (hω : ω ≠ 0) (Y E Et : S ρ) {dW : ℝ} (h : ‖Wof ρ Y Et - Wof ρ Y E‖ ≤ dW) : ¬ (‖Zof ρ (ω : ℂ) Y Et - Zof ρ (ω : ℂ) Y E‖ ≤ dW / ρ) := by
  have hρ : 0 < ρ := Fact.out
  have : Zof ρ (ω : ℂ) Y Et - Zof ρ (ω : ℂ) Y E = Bop ρ 0 (ω : ℂ) (Wof ρ Y Et - Wof ρ Y E) := by
    unfold Zof; rw [map_sub]
  rw [this]
  calc ‖Bop ρ 0 (ω : ℂ) (Wof ρ Y Et - Wof ρ Y E)‖ ≤ ‖Bop ρ 0 (ω : ℂ)‖ * ‖Wof ρ Y Et - Wof ρ Y E‖ := (Bop ρ 0 (ω : ℂ)).le_opNorm _
    _ ≤ 1 / ρ * dW := mul_le_mul (norm_Bop_real_le ρ 0 hω) h (norm_nonneg _) (by positivity)
    _ = dW / ρ := by ring
theorem wrong_G_diff (ω : ℂ) (Y E Et : S ρ) {dc dZ nZ : ℝ} (hc : ‖cOf ρ Et - cOf ρ E‖ ≤ dc)
    (hZ : ‖Zof ρ ω Y Et - Zof ρ ω Y E‖ ≤ dZ) (hnZ : ‖Zof ρ ω Y E‖ ≤ nZ) : ¬ (‖Gof ρ ω Y Et - Gof ρ ω Y E‖ ≤ dc * (nZ + dZ) + ‖cOf ρ E‖ * dZ) := by
  have h1 : Gof ρ ω Y Et - Gof ρ ω Y E = (cOf ρ Et - cOf ρ E) * Zof ρ ω Y Et + cOf ρ E * (Zof ρ ω Y Et - Zof ρ ω Y E) := by
    unfold Gof; ring
  have hZt : ‖Zof ρ ω Y Et‖ ≤ nZ + dZ := by
    calc ‖Zof ρ ω Y Et‖ = ‖(Zof ρ ω Y Et - Zof ρ ω Y E) + Zof ρ ω Y E‖ := by congr 1; abel
      _ ≤ _ := ((norm_add_le _ _).trans (add_le_add hZ hnZ)).trans (le_of_eq (add_comm _ _))
  have hdc0 : 0 ≤ dc := (norm_nonneg _).trans hc
  rw [h1]
  refine (norm_add_le _ _).trans (add_le_add ((norm_mul_le _ _).trans (mul_le_mul hc hZt (norm_nonneg _) hdc0)) ?_)
  exact (norm_mul_le _ _).trans (mul_le_mul_of_nonneg_left hZ (norm_nonneg _))
theorem wrong_P_diff {e : ℝ} (he : 0 ≤ e) (ω : ℂ) (Y E Et : S ρ) {dZ nZ : ℝ} (hZ : ‖Zof ρ ω Y Et - Zof ρ ω Y E‖ ≤ dZ)
    (hnZ : ‖Zof ρ ω Y E‖ ≤ nZ) : ¬ (‖Pof ρ e ω Y Et - Pof ρ e ω Y E‖ ≤ 1 / 2 * (e * (ρ * (dZ * (2 * nZ + dZ))))) := by
  have hρ : 0 < ρ := Fact.out
  have h1 : Pof ρ e ω Y Et - Pof ρ e ω Y E = (1 / 2 : ℂ) • ((e : ℂ) • (uEl ρ * ((Zof ρ ω Y Et - Zof ρ ω Y E) *
      (Zof ρ ω Y Et + Zof ρ ω Y E)))) := by
    unfold Pof
    rw [← smul_sub, add_sub_add_left_eq_sub, ← smul_sub, ← mul_sub]
    congr 3
    ring
  have hdZ0 : 0 ≤ dZ := (norm_nonneg _).trans hZ
  have hnZ0 : 0 ≤ nZ := (norm_nonneg _).trans hnZ
  have hsum : ‖Zof ρ ω Y Et + Zof ρ ω Y E‖ ≤ 2 * nZ + dZ := by
    have : Zof ρ ω Y Et + Zof ρ ω Y E = (Zof ρ ω Y Et - Zof ρ ω Y E) + 2 • Zof ρ ω Y E := by
      rw [two_smul]; abel
    rw [this]
    refine (norm_add_le _ _).trans ?_
    have : ‖(2 : ℕ) • Zof ρ ω Y E‖ ≤ 2 * nZ := by
      rw [← Nat.cast_smul_eq_nsmul ℂ, norm_smul]
      simp only [Nat.cast_ofNat, Complex.norm_ofNat]
      linarith
    linarith
  rw [h1, norm_smul, norm_smul]
  have h2 : ‖(1 / 2 : ℂ)‖ = 1 / 2 := by simp
  have h3 : ‖(e : ℂ)‖ = e := by rw [Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg he]
  rw [h2, h3]
  have h4 : ‖uEl ρ * ((Zof ρ ω Y Et - Zof ρ ω Y E) * (Zof ρ ω Y Et + Zof ρ ω Y E))‖ ≤ ρ * (dZ * (2 * nZ + dZ)) :=
    (norm_mul_le _ _).trans (mul_le_mul norm_uEl_le ((norm_mul_le _ _).trans (mul_le_mul hZ hsum (norm_nonneg _) hdZ0))
      (norm_nonneg _) hρ.le)
  have : 0 ≤ e * ‖uEl ρ * ((Zof ρ ω Y Et - Zof ρ ω Y E) * (Zof ρ ω Y Et + Zof ρ ω Y E))‖ := by positivity
  nlinarith
theorem wrong_norm_e1_smul_uEl_mul {e : ℝ} (he : 0 ≤ e ∧ e < 1) (f : S ρ) : ¬ (‖(e1 e : ℂ) • (uEl ρ * f)‖ ≤ e1 e * (ρ * ‖f‖)) := by
  rw [norm_smul, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg (e1_nonneg he)]
  exact mul_le_mul_of_nonneg_left (norm_uEl_mul_le f) (e1_nonneg he)
theorem wrong_norm_one_add_le {e : ℝ} (he : 0 ≤ e ∧ e < 1) (E : S ρ) {nE : ℝ} (h : ‖E‖ ≤ nE) : ¬ (‖(1 + (e1 e : ℂ) • (uEl ρ * E))‖ ≤ 1 + e1 e * (ρ * nE)) := by
  have hρ : 0 < ρ := Fact.out
  have h1 : ‖(1 : S ρ)‖ ≤ 1 := by
    have : ‖(1 : S ρ)‖ = ‖((1 : Fin1 (wt ρ 0)) : S ρ)‖ := rfl
    rw [this, Alg.norm_ofFin, Fin1.norm_eq]; exact (Fin1.norm_one' (w := wt ρ 0)).le
  refine (norm_add_le _ _).trans (add_le_add h1 ((norm_e1_smul_uEl_mul he E).trans ?_))
  exact mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left h hρ.le) (e1_nonneg he)
theorem wrong_Y1_diff {e : ℝ} (he : 0 ≤ e ∧ e < 1) (Y E Et : S ρ) {dE : ℝ} (h : ‖Et - E‖ ≤ dE) : ¬ (‖Y1of e Y Et - Y1of e Y E‖ ≤ e1 e * (ρ * dE) * ‖Y‖) := by
  have : Y1of e Y Et - Y1of e Y E = ((e1 e : ℂ) • (uEl ρ * (Et - E))) * Y := by
    unfold Y1of; rw [mul_sub, smul_sub]; ring
  rw [this]
  refine (norm_mul_le _ _).trans (mul_le_mul_of_nonneg_right ((norm_e1_smul_uEl_mul he _).trans ?_) (norm_nonneg _))
  exact mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left h (Fact.out : 0 < ρ).le) (e1_nonneg he)
theorem wrong_Z1_diff {e : ℝ} (he : 0 ≤ e ∧ e < 1) (ω : ℂ) (Y E Et : S ρ) {dE dZ nZ nE : ℝ} (hE : ‖Et - E‖ ≤ dE)
    (hZ : ‖Zof ρ ω Y Et - Zof ρ ω Y E‖ ≤ dZ) (hnZ : ‖Zof ρ ω Y E‖ ≤ nZ) (hnE : ‖E‖ ≤ nE) : ¬ (‖Z1of e ω Y Et - Z1of e ω Y E‖ ≤ e * ρ * (e1 e * (ρ * dE) * (nZ + dZ) + (1 + e1 e * (ρ * nE)) * dZ)) := by
  have hρ : 0 < ρ := Fact.out
  have h0 : Z1of e ω Y Et - Z1of e ω Y E = ((e1 e : ℂ) • (uEl ρ * (Et - E))) * ((e : ℂ) • (uEl ρ * Zof ρ ω Y Et)) +
      (1 + (e1 e : ℂ) • (uEl ρ * E)) * ((e : ℂ) • (uEl ρ * (Zof ρ ω Y Et - Zof ρ ω Y E))) := by
    unfold Z1of
    simp only [mul_sub, smul_sub, add_mul, one_mul]
    ring_nf
  have hdZ0 : 0 ≤ dZ := (norm_nonneg _).trans hZ
  have hnZ0 : 0 ≤ nZ := (norm_nonneg _).trans hnZ
  have hdE0 : 0 ≤ dE := (norm_nonneg _).trans hE
  have hZt : ‖Zof ρ ω Y Et‖ ≤ nZ + dZ := by
    calc ‖Zof ρ ω Y Et‖ = ‖(Zof ρ ω Y Et - Zof ρ ω Y E) + Zof ρ ω Y E‖ := by congr 1; abel
      _ ≤ _ := ((norm_add_le _ _).trans (add_le_add hZ hnZ)).trans (le_of_eq (add_comm _ _))
  have h3 : ∀ f : S ρ, ‖(e : ℂ) • (uEl ρ * f)‖ ≤ e * (ρ * ‖f‖) := fun f => by
    rw [norm_smul, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg he.1]
    exact mul_le_mul_of_nonneg_left (norm_uEl_mul_le f) he.1
  have h1 : ‖(e1 e : ℂ) • (uEl ρ * (Et - E))‖ ≤ e1 e * (ρ * dE) :=
    (norm_e1_smul_uEl_mul he _).trans (mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left hE hρ.le) (e1_nonneg he))
  have h2 : ‖(e : ℂ) • (uEl ρ * Zof ρ ω Y Et)‖ ≤ e * (ρ * (nZ + dZ)) :=
    (h3 _).trans (mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left hZt hρ.le) he.1)
  have h4 : ‖(e : ℂ) • (uEl ρ * (Zof ρ ω Y Et - Zof ρ ω Y E))‖ ≤ e * (ρ * dZ) :=
    (h3 _).trans (mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left hZ hρ.le) he.1)
  have h5 := norm_one_add_le he E hnE
  rw [h0]
  refine (norm_add_le _ _).trans ?_
  have t1 : ‖((e1 e : ℂ) • (uEl ρ * (Et - E))) * ((e : ℂ) • (uEl ρ * Zof ρ ω Y Et))‖ ≤ e1 e * (ρ * dE) * (e * (ρ * (nZ + dZ))) :=
    (norm_mul_le _ _).trans (mul_le_mul h1 h2 (norm_nonneg _) (by have := e1_nonneg he; positivity))
  have t2 : ‖(1 + (e1 e : ℂ) • (uEl ρ * E)) * ((e : ℂ) • (uEl ρ * (Zof ρ ω Y Et - Zof ρ ω Y E)))‖ ≤
      (1 + e1 e * (ρ * nE)) * (e * (ρ * dZ)) :=
    (norm_mul_le _ _).trans (mul_le_mul h5 h4 (norm_nonneg _) (by have := e1_nonneg he; have : 0 ≤ nE := (norm_nonneg _).trans hnE; positivity))
  calc _ ≤ e1 e * (ρ * dE) * (e * (ρ * (nZ + dZ))) + (1 + e1 e * (ρ * nE)) * (e * (ρ * dZ)) := add_le_add t1 t2
    _ = _ := by ring
theorem wrong_R1_diff {e : ℝ} (he : 0 ≤ e ∧ e < 1) (ω : ℂ) (Y E Et : S ρ) {dE dP : ℝ} (hE : ‖Et - E‖ ≤ dE)
    (hP : ‖Pof ρ e ω Y Et - Pof ρ e ω Y E‖ ≤ dP) : ¬ (‖R1of e ω Y Et - R1of e ω Y E‖ ≤ e1 e * (ρ * (dP + 2 * dE))) := by
  have hρ : 0 < ρ := Fact.out
  have h0 : R1of e ω Y Et - R1of e ω Y E = (e1 e : ℂ) • (uEl ρ * ((Pof ρ e ω Y Et - Pof ρ e ω Y E) - (2 : ℂ) • (Et - E))) := by
    unfold R1of; rw [← smul_sub, ← mul_sub]; congr 2; rw [smul_sub]; abel
  rw [h0]
  refine (norm_e1_smul_uEl_mul he _).trans (mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left ?_ hρ.le) (e1_nonneg he))
  refine (norm_sub_le _ _).trans ?_
  have : ‖(2 : ℂ) • (Et - E)‖ ≤ 2 * dE := by
    rw [norm_smul]; simp only [Complex.norm_ofNat]
    exact mul_le_mul_of_nonneg_left hE (by norm_num)
  linarith
end DSS.NKWideTau2

-- NKWideTau3
set_option linter.unusedSectionVars false
namespace DSS.NKWideTau3
open DSS.NKAlgebra DSS.NKHigh DSS.NKWide DSS.NKWideColumn DSS.NKWideBound DSS.NKWideDelta DSS.NKWideTau DSS.NKWideTau2 DSS.NKComplexE
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_norm_Id'_le (g : S ρ) : ¬ (‖Id' g‖ ≤ ρ / 2 * ‖g‖) := by
  unfold Id'
  rw [norm_smul]
  have : ‖(1 / 2 : ℂ)‖ = 1 / 2 := by simp
  rw [this]
  have h3 : ‖integ ρ 0 g‖ ≤ ρ * ‖g‖ := ((integ ρ 0).le_opNorm _).trans
    (mul_le_mul_of_nonneg_right (norm_integ_le ρ 0) (norm_nonneg _))
  linarith
theorem wrong_norm_Bop_apply_le {ω : ℝ} (hω : ω ≠ 0) (f : S ρ) : ¬ (‖Bop ρ 0 (ω : ℂ) f‖ ≤ 1 / ρ * ‖f‖) :=
  ((Bop ρ 0 (ω : ℂ)).le_opNorm _).trans (mul_le_mul_of_nonneg_right (norm_Bop_real_le ρ 0 hω) (norm_nonneg _))
theorem wrong_Id'_sub (g h : S ρ) : ¬ (Id' g - Id' h = Id' (g - h)) := by
  unfold Id'; rw [map_sub, smul_sub]
theorem wrong_S_lin (e : ℝ) (ω : ℂ) (Y E d dt k : S ρ) : ¬ (Sof e ω Y E dt k - Sof e ω Y E d k =
      Z1of e ω Y E * Bop ρ 0 ω (Wof ρ Y E * Id' (dt - d)) + R1of e ω Y E * (dt - d)) := by
  unfold Sof
  have : Wof ρ Y E * Id' dt + cOf ρ E * k - (Wof ρ Y E * Id' d + cOf ρ E * k) = Wof ρ Y E * Id' (dt - d) := by
    rw [← Id'_sub]; ring
  have h2 : Bop ρ 0 ω (Wof ρ Y E * Id' dt + cOf ρ E * k) - Bop ρ 0 ω (Wof ρ Y E * Id' d + cOf ρ E * k) =
      Bop ρ 0 ω (Wof ρ Y E * Id' (dt - d)) := by rw [← map_sub, this]
  calc _ = Z1of e ω Y E * (Bop ρ 0 ω (Wof ρ Y E * Id' dt + cOf ρ E * k) - Bop ρ 0 ω (Wof ρ Y E * Id' d + cOf ρ E * k)) +
        R1of e ω Y E * (dt - d) := by ring
    _ = _ := by rw [h2]
theorem wrong_S_diff {e : ℝ} {ω : ℝ} (hω : ω ≠ 0) (Y E Et d k : S ρ) {K D dY1 dZ1 nZ1 nWt nct dW dc dR1 : ℝ}
    (hk : ‖k‖ ≤ K) (hd : ‖d‖ ≤ D) (hY1 : ‖Y1of e Y Et - Y1of e Y E‖ ≤ dY1)
    (hZ1 : ‖Z1of e (ω : ℂ) Y Et - Z1of e (ω : ℂ) Y E‖ ≤ dZ1) (hnZ1 : ‖Z1of e (ω : ℂ) Y E‖ ≤ nZ1)
    (hWt : ‖Wof ρ Y Et‖ ≤ nWt) (hct : ‖cOf ρ Et‖ ≤ nct) (hW : ‖Wof ρ Y Et - Wof ρ Y E‖ ≤ dW)
    (hc : ‖cOf ρ Et - cOf ρ E‖ ≤ dc) (hR1 : ‖R1of e (ω : ℂ) Y Et - R1of e (ω : ℂ) Y E‖ ≤ dR1) : ¬ (‖Sof e (ω : ℂ) Y Et d k - Sof e (ω : ℂ) Y E d k‖ ≤
      dY1 * K + dZ1 * (1 / ρ * (nWt * (ρ / 2 * D) + nct * K)) + nZ1 * (1 / ρ * (dW * (ρ / 2 * D) + dc * K)) + dR1 * D) := by
  have hρ : 0 < ρ := Fact.out
  have hK : 0 ≤ K := (norm_nonneg _).trans hk
  have hD : 0 ≤ D := (norm_nonneg _).trans hd
  have hId : ‖Id' d‖ ≤ ρ / 2 * D := (norm_Id'_le d).trans (mul_le_mul_of_nonneg_left hd (by positivity))
  have h0 : Sof e (ω : ℂ) Y Et d k - Sof e (ω : ℂ) Y E d k =
      (Y1of e Y Et - Y1of e Y E) * k +
      (Z1of e (ω : ℂ) Y Et - Z1of e (ω : ℂ) Y E) * Bop ρ 0 (ω : ℂ) (Wof ρ Y Et * Id' d + cOf ρ Et * k) +
      Z1of e (ω : ℂ) Y E * Bop ρ 0 (ω : ℂ) ((Wof ρ Y Et - Wof ρ Y E) * Id' d + (cOf ρ Et - cOf ρ E) * k) +
      (R1of e (ω : ℂ) Y Et - R1of e (ω : ℂ) Y E) * d := by
    unfold Sof
    have : (Wof ρ Y Et - Wof ρ Y E) * Id' d + (cOf ρ Et - cOf ρ E) * k =
        (Wof ρ Y Et * Id' d + cOf ρ Et * k) - (Wof ρ Y E * Id' d + cOf ρ E * k) := by ring
    rw [this, map_sub]
    ring
  have b1 : ‖Bop ρ 0 (ω : ℂ) (Wof ρ Y Et * Id' d + cOf ρ Et * k)‖ ≤ 1 / ρ * (nWt * (ρ / 2 * D) + nct * K) := by
    refine (norm_Bop_apply_le hω _).trans (mul_le_mul_of_nonneg_left ?_ (by positivity))
    refine (norm_add_le _ _).trans (add_le_add ((norm_mul_le _ _).trans (mul_le_mul hWt hId (norm_nonneg _) ((norm_nonneg _).trans hWt)))
      ((norm_mul_le _ _).trans (mul_le_mul hct hk (norm_nonneg _) ((norm_nonneg _).trans hct))))
  have b2 : ‖Bop ρ 0 (ω : ℂ) ((Wof ρ Y Et - Wof ρ Y E) * Id' d + (cOf ρ Et - cOf ρ E) * k)‖ ≤
      1 / ρ * (dW * (ρ / 2 * D) + dc * K) := by
    refine (norm_Bop_apply_le hω _).trans (mul_le_mul_of_nonneg_left ?_ (by positivity))
    refine (norm_add_le _ _).trans (add_le_add ((norm_mul_le _ _).trans (mul_le_mul hW hId (norm_nonneg _) ((norm_nonneg _).trans hW)))
      ((norm_mul_le _ _).trans (mul_le_mul hc hk (norm_nonneg _) ((norm_nonneg _).trans hc))))
  rw [h0]
  have t1 : ‖(Y1of e Y Et - Y1of e Y E) * k‖ ≤ dY1 * K := (norm_mul_le _ _).trans (mul_le_mul hY1 hk (norm_nonneg _) ((norm_nonneg _).trans hY1))
  have t2 : ‖(Z1of e (ω : ℂ) Y Et - Z1of e (ω : ℂ) Y E) * Bop ρ 0 (ω : ℂ) (Wof ρ Y Et * Id' d + cOf ρ Et * k)‖ ≤
      dZ1 * (1 / ρ * (nWt * (ρ / 2 * D) + nct * K)) :=
    (norm_mul_le _ _).trans (mul_le_mul hZ1 b1 (norm_nonneg _) ((norm_nonneg _).trans hZ1))
  have t3 : ‖Z1of e (ω : ℂ) Y E * Bop ρ 0 (ω : ℂ) ((Wof ρ Y Et - Wof ρ Y E) * Id' d + (cOf ρ Et - cOf ρ E) * k)‖ ≤
      nZ1 * (1 / ρ * (dW * (ρ / 2 * D) + dc * K)) :=
    (norm_mul_le _ _).trans (mul_le_mul hnZ1 b2 (norm_nonneg _) ((norm_nonneg _).trans hnZ1))
  have t4 : ‖(R1of e (ω : ℂ) Y Et - R1of e (ω : ℂ) Y E) * d‖ ≤ dR1 * D :=
    (norm_mul_le _ _).trans (mul_le_mul hR1 hd (norm_nonneg _) ((norm_nonneg _).trans hR1))
  have hsum : ∀ a b c d : S ρ, ‖a + b + c + d‖ ≤ ‖a‖ + ‖b‖ + ‖c‖ + ‖d‖ := fun a b c d =>
    (norm_add_le _ _).trans (add_le_add ((norm_add_le _ _).trans (add_le_add (norm_add_le _ _) le_rfl)) le_rfl)
  exact (hsum _ _ _ _).trans (by linarith)
theorem wrong_norm_HopT_le {e : ℝ} (he : 0 ≤ e ∧ e < 1) (N₀ : ℕ) (f : S ρ) : ¬ (‖HopT ρ N₀ (e : ℂ) f‖ ≤ ‖f‖) := by
  rw [← bd_wt_iff]
  refine Bd.of_le (g := f) (fun p => ?_) (bd_wt_iff.2 le_rfl)
  obtain ⟨j, μ⟩ := p
  rw [coef_HopT, norm_mul, hc_real, Complex.norm_real, Real.norm_eq_abs]
  obtain ⟨a0, a1⟩ := h_mem he (min j N₀)
  have : |1 / (1 + e1 e * (2 * ((min j N₀ : ℕ) : ℝ) + 2))| ≤ 1 := by rw [abs_of_nonneg a0]; exact a1
  have h2 : 0 ≤ ‖Alg.coef (j, μ) f‖ * ρ ^ (j, μ).1 := mul_nonneg (norm_nonneg _) (pow_nonneg (Fact.out : 0 < ρ).le _)
  calc _ = |1 / (1 + e1 e * (2 * ((min j N₀ : ℕ) : ℝ) + 2))| * (‖Alg.coef (j, μ) f‖ * ρ ^ (j, μ).1) := by ring
    _ ≤ 1 * (‖Alg.coef (j, μ) f‖ * ρ ^ (j, μ).1) := mul_le_mul_of_nonneg_right this h2
    _ = _ := by ring
theorem wrong_delta_d {e : ℝ} (he : 0 ≤ e ∧ e < 1) {N₀ : ℕ} {ω : ℂ} {Y E Et d dt k : S ρ}
    (hd : d = Hop ρ 0 e (Sof e ω Y E d k)) (hdt : dt = HopT ρ N₀ (e : ℂ) (Sof e ω Y Et dt k)) {qt : ℝ} (hq : qt < 1)
    (hL : ∀ g : S ρ, ‖HopT ρ N₀ (e : ℂ) (Z1of e ω Y Et * Bop ρ 0 ω (Wof ρ Y Et * Id' g) + R1of e ω Y Et * g)‖ ≤ qt * ‖g‖)
    {T Δ1 : ℝ} (hT : ‖Dh ρ e N₀ (Sof e ω Y E d k)‖ ≤ T) (hΔ : ‖Sof e ω Y Et d k - Sof e ω Y E d k‖ ≤ Δ1) : ¬ (‖dt - d‖ ≤ (T + Δ1) / (1 - qt)) := by
  have h1 : dt - d = HopT ρ N₀ (e : ℂ) (Sof e ω Y Et dt k - Sof e ω Y Et d k) +
      HopT ρ N₀ (e : ℂ) (Sof e ω Y Et d k - Sof e ω Y E d k) - Dh ρ e N₀ (Sof e ω Y E d k) := by
    have key : HopT ρ N₀ (e : ℂ) (Sof e ω Y Et dt k) - Hop ρ 0 e (Sof e ω Y E d k) =
        HopT ρ N₀ (e : ℂ) (Sof e ω Y Et dt k - Sof e ω Y Et d k) +
        HopT ρ N₀ (e : ℂ) (Sof e ω Y Et d k - Sof e ω Y E d k) - Dh ρ e N₀ (Sof e ω Y E d k) := by
      unfold Dh
      simp only [map_sub, sub_apply]
      abel
    calc dt - d = HopT ρ N₀ (e : ℂ) (Sof e ω Y Et dt k) - Hop ρ 0 e (Sof e ω Y E d k) := by rw [← hdt, ← hd]
      _ = _ := key
  have h2 : ‖HopT ρ N₀ (e : ℂ) (Sof e ω Y Et dt k - Sof e ω Y Et d k)‖ ≤ qt * ‖dt - d‖ := by
    rw [S_lin]; exact hL _
  have h3 : ‖HopT ρ N₀ (e : ℂ) (Sof e ω Y Et d k - Sof e ω Y E d k)‖ ≤ Δ1 := (norm_HopT_le he N₀ _).trans hΔ
  have h4 : ‖dt - d‖ ≤ qt * ‖dt - d‖ + Δ1 + T := by
    calc ‖dt - d‖ = ‖HopT ρ N₀ (e : ℂ) (Sof e ω Y Et dt k - Sof e ω Y Et d k) +
          HopT ρ N₀ (e : ℂ) (Sof e ω Y Et d k - Sof e ω Y E d k) - Dh ρ e N₀ (Sof e ω Y E d k)‖ := congrArg norm h1
      _ ≤ _ := (norm_sub_le _ _).trans (add_le_add ((norm_add_le _ _).trans (add_le_add h2 h3)) hT)
  rw [le_div_iff₀ (by linarith)]
  nlinarith
theorem wrong_delta_diff {ω : ℝ} (hω : ω ≠ 0) (Y E Et d dt k : S ρ) {K D dd nGt nWt nct nW nc dG dW dc : ℝ} (hk : ‖k‖ ≤ K)
    (hd : ‖d‖ ≤ D) (hdd : ‖dt - d‖ ≤ dd) (hGt : ‖Gof ρ (ω : ℂ) Y Et‖ ≤ nGt) (hWt : ‖Wof ρ Y Et‖ ≤ nWt) (hct : ‖cOf ρ Et‖ ≤ nct)
    (hW : ‖Wof ρ Y E‖ ≤ nW) (hc : ‖cOf ρ E‖ ≤ nc) (hG : ‖Gof ρ (ω : ℂ) Y Et - Gof ρ (ω : ℂ) Y E‖ ≤ dG)
    (hdW : ‖Wof ρ Y Et - Wof ρ Y E‖ ≤ dW) (hdc : ‖cOf ρ Et - cOf ρ E‖ ≤ dc) : ¬ (‖deltaG (ω : ℂ) Y Et k dt - deltaG (ω : ℂ) Y E k d‖ ≤
      ρ / 2 * dd * (nGt + nct * nWt / ρ) + ρ / 2 * D * dG + nct / ρ * (ρ / 2 * D * dW + dc * K) +
        dc / ρ * (ρ / 2 * D * nW + nc * K)) := by
  have hρ : 0 < ρ := Fact.out
  have hK : 0 ≤ K := (norm_nonneg _).trans hk
  have hD : 0 ≤ D := (norm_nonneg _).trans hd
  have hdd0 : 0 ≤ dd := (norm_nonneg _).trans hdd
  rw [deltaG_eq, deltaG_eq]
  unfold T1of T2of Mof
  have hId : ‖Id' d‖ ≤ ρ / 2 * D := (norm_Id'_le d).trans (mul_le_mul_of_nonneg_left hd (by positivity))
  have hIdd : ‖Id' dt - Id' d‖ ≤ ρ / 2 * dd := by
    rw [Id'_sub]; exact (norm_Id'_le _).trans (mul_le_mul_of_nonneg_left hdd (by positivity))
  have h0 : Gof ρ (ω : ℂ) Y Et * Id' dt + cOf ρ Et * Bop ρ 0 (ω : ℂ) (Wof ρ Y Et * Id' dt + cOf ρ Et * k) -
      (Gof ρ (ω : ℂ) Y E * Id' d + cOf ρ E * Bop ρ 0 (ω : ℂ) (Wof ρ Y E * Id' d + cOf ρ E * k)) =
      (Id' dt - Id' d) * Gof ρ (ω : ℂ) Y Et + Id' d * (Gof ρ (ω : ℂ) Y Et - Gof ρ (ω : ℂ) Y E) +
      cOf ρ Et * Bop ρ 0 (ω : ℂ) (Wof ρ Y Et * (Id' dt - Id' d)) +
      cOf ρ Et * Bop ρ 0 (ω : ℂ) ((Wof ρ Y Et - Wof ρ Y E) * Id' d + (cOf ρ Et - cOf ρ E) * k) +
      (cOf ρ Et - cOf ρ E) * Bop ρ 0 (ω : ℂ) (Wof ρ Y E * Id' d + cOf ρ E * k) := by
    have e1 : Wof ρ Y Et * Id' dt + cOf ρ Et * k - (Wof ρ Y E * Id' d + cOf ρ E * k) =
        Wof ρ Y Et * (Id' dt - Id' d) + ((Wof ρ Y Et - Wof ρ Y E) * Id' d + (cOf ρ Et - cOf ρ E) * k) := by ring
    have e2 : Bop ρ 0 (ω : ℂ) (Wof ρ Y Et * Id' dt + cOf ρ Et * k) =
        Bop ρ 0 (ω : ℂ) (Wof ρ Y E * Id' d + cOf ρ E * k) +
        (Bop ρ 0 (ω : ℂ) (Wof ρ Y Et * (Id' dt - Id' d)) +
          Bop ρ 0 (ω : ℂ) ((Wof ρ Y Et - Wof ρ Y E) * Id' d + (cOf ρ Et - cOf ρ E) * k)) := by
      rw [← map_add, ← map_add]; congr 1
      have : Wof ρ Y Et * Id' dt + cOf ρ Et * k = (Wof ρ Y E * Id' d + cOf ρ E * k) +
          (Wof ρ Y Et * (Id' dt - Id' d) + ((Wof ρ Y Et - Wof ρ Y E) * Id' d + (cOf ρ Et - cOf ρ E) * k)) := by
        linear_combination e1
      rw [this]
    rw [e2]
    ring
  rw [h0]
  have hMt : ‖Bop ρ 0 (ω : ℂ) (Wof ρ Y Et * (Id' dt - Id' d))‖ ≤ 1 / ρ * (nWt * (ρ / 2 * dd)) :=
    (norm_Bop_apply_le hω _).trans (mul_le_mul_of_nonneg_left
      ((norm_mul_le _ _).trans (mul_le_mul hWt hIdd (norm_nonneg _) ((norm_nonneg _).trans hWt))) (by positivity))
  have hM1 : ‖Bop ρ 0 (ω : ℂ) ((Wof ρ Y Et - Wof ρ Y E) * Id' d + (cOf ρ Et - cOf ρ E) * k)‖ ≤
      1 / ρ * (dW * (ρ / 2 * D) + dc * K) :=
    (norm_Bop_apply_le hω _).trans (mul_le_mul_of_nonneg_left
      ((norm_add_le _ _).trans (add_le_add ((norm_mul_le _ _).trans (mul_le_mul hdW hId (norm_nonneg _) ((norm_nonneg _).trans hdW)))
        ((norm_mul_le _ _).trans (mul_le_mul hdc hk (norm_nonneg _) ((norm_nonneg _).trans hdc))))) (by positivity))
  have hM2 : ‖Bop ρ 0 (ω : ℂ) (Wof ρ Y E * Id' d + cOf ρ E * k)‖ ≤ 1 / ρ * (nW * (ρ / 2 * D) + nc * K) :=
    (norm_Bop_apply_le hω _).trans (mul_le_mul_of_nonneg_left
      ((norm_add_le _ _).trans (add_le_add ((norm_mul_le _ _).trans (mul_le_mul hW hId (norm_nonneg _) ((norm_nonneg _).trans hW)))
        ((norm_mul_le _ _).trans (mul_le_mul hc hk (norm_nonneg _) ((norm_nonneg _).trans hc))))) (by positivity))
  have t1 : ‖(Id' dt - Id' d) * Gof ρ (ω : ℂ) Y Et‖ ≤ ρ / 2 * dd * nGt :=
    (norm_mul_le _ _).trans (mul_le_mul hIdd hGt (norm_nonneg _) (by positivity))
  have t2 : ‖Id' d * (Gof ρ (ω : ℂ) Y Et - Gof ρ (ω : ℂ) Y E)‖ ≤ ρ / 2 * D * dG :=
    (norm_mul_le _ _).trans (mul_le_mul hId hG (norm_nonneg _) (by positivity))
  have t3 : ‖cOf ρ Et * Bop ρ 0 (ω : ℂ) (Wof ρ Y Et * (Id' dt - Id' d))‖ ≤ nct * (1 / ρ * (nWt * (ρ / 2 * dd))) :=
    (norm_mul_le _ _).trans (mul_le_mul hct hMt (norm_nonneg _) ((norm_nonneg _).trans hct))
  have t4 : ‖cOf ρ Et * Bop ρ 0 (ω : ℂ) ((Wof ρ Y Et - Wof ρ Y E) * Id' d + (cOf ρ Et - cOf ρ E) * k)‖ ≤
      nct * (1 / ρ * (dW * (ρ / 2 * D) + dc * K)) :=
    (norm_mul_le _ _).trans (mul_le_mul hct hM1 (norm_nonneg _) ((norm_nonneg _).trans hct))
  have t5 : ‖(cOf ρ Et - cOf ρ E) * Bop ρ 0 (ω : ℂ) (Wof ρ Y E * Id' d + cOf ρ E * k)‖ ≤ dc * (1 / ρ * (nW * (ρ / 2 * D) + nc * K)) :=
    (norm_mul_le _ _).trans (mul_le_mul hdc hM2 (norm_nonneg _) ((norm_nonneg _).trans hdc))
  have hsum : ∀ a b c d e : S ρ, ‖a + b + c + d + e‖ ≤ ‖a‖ + ‖b‖ + ‖c‖ + ‖d‖ + ‖e‖ := fun a b c d e =>
    (norm_add_le _ _).trans (add_le_add ((norm_add_le _ _).trans (add_le_add ((norm_add_le _ _).trans
      (add_le_add (norm_add_le _ _) le_rfl)) le_rfl)) le_rfl)
  refine (hsum _ _ _ _ _).trans ?_
  have : ρ / 2 * dd * (nGt + nct * nWt / ρ) + ρ / 2 * D * dG + nct / ρ * (ρ / 2 * D * dW + dc * K) +
      dc / ρ * (ρ / 2 * D * nW + nc * K) =
      ρ / 2 * dd * nGt + ρ / 2 * D * dG + nct * (1 / ρ * (nWt * (ρ / 2 * dd))) + nct * (1 / ρ * (dW * (ρ / 2 * D) + dc * K)) +
        dc * (1 / ρ * (nW * (ρ / 2 * D) + nc * K)) := by
    field_simp
    ring
  rw [this]
  linarith
end DSS.NKWideTau3

-- NKWideTau4
set_option linter.unusedSectionVars false
namespace DSS.NKWideTau4
open DSS.NKAlgebra DSS.NKHigh DSS.NKWide DSS.NKWideColumn DSS.NKWideBound DSS.NKWideDelta DSS.NKWideTau DSS.NKWideTau2
  DSS.NKWideTau3 DSS.NKComplexE DSS.NKComplexCol Filter Topology
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_hasDerivAt_Q_E (e : ℝ) (ω : ℂ) (Y E g : S ρ) : ¬ (HasDerivAt (fun t : ℂ => Qof e ω Y (E + t • g)) (Z1of e ω Y E * Bop ρ 0 ω (Wof ρ Y E * Id' g) + R1of e ω Y E * g) 0) := by
  set Id : S ρ := Id' g with hId
  have hc := hasDerivAt_cOf E g
  have hW : HasDerivAt (fun t : ℂ => Wof ρ Y (E + t • g)) (cOf ρ E * Id * Y) 0 :=
    HasDerivAt.congr_deriv (hc.mul_const Y) rfl
  have hZ : HasDerivAt (fun t : ℂ => Zof ρ ω Y (E + t • g)) (Bop ρ 0 ω (cOf ρ E * Id * Y)) 0 :=
    (Bop ρ 0 ω).hasFDerivAt.comp_hasDerivAt (0 : ℂ) hW
  have hZZ := hZ.mul hZ
  simp only [zero_smul, add_zero] at hZZ
  have hE : HasDerivAt (fun t : ℂ => E + t • g) g 0 := by
    simpa using HasDerivAt.const_add E (HasDerivAt.smul_const (hasDerivAt_id (0 : ℂ)) g)
  have hP : HasDerivAt (fun t : ℂ => Pof ρ e ω Y (E + t • g))
      ((e : ℂ) • (uEl ρ * (Zof ρ ω Y E * Bop ρ 0 ω (cOf ρ E * Id * Y)))) 0 := by
    have h1 := ((hZZ.const_mul (uEl ρ)).const_smul (e : ℂ)).const_add (Y * Y) |>.const_smul (1 / 2 : ℂ)
    have h2 : (algebraMap ℂ (S ρ) (1 / 2 : ℂ)) * 2 = 1 := by
      rw [← map_ofNat (algebraMap ℂ (S ρ)), ← map_mul]; norm_num
    have h3 := h1.congr_deriv (g' := (e : ℂ) • (uEl ρ * (Zof ρ ω Y E * Bop ρ 0 ω (cOf ρ E * Id * Y)))) (by
      simp only [Algebra.smul_def]
      simp only [Zof, Wof] at *
      linear_combination ((algebraMap ℂ (S ρ)) (e : ℂ) * (uEl ρ * (Bop ρ 0 ω (cOf ρ E * Y) * Bop ρ 0 ω (cOf ρ E * Id * Y)))) * h2)
    refine h3.congr_of_eventuallyEq (Filter.Eventually.of_forall fun t => ?_)
    simp only [Pof, Pi.smul_apply, Pi.mul_apply]
  have hQ := hP.add ((((hE.mul (hP.sub hE))).const_mul (uEl ρ)).const_smul (e1 e : ℂ))
  simp only [Pi.sub_apply, zero_smul, add_zero] at hQ
  refine hQ.congr_deriv ?_
  unfold Z1of R1of
  have hWe : Wof ρ Y E * Id = cOf ρ E * Id * Y := by unfold Wof; ring
  rw [hWe]
  simp only [Algebra.smul_def, map_ofNat]
  ring
theorem wrong_hasDerivAt_Q_Y (e : ℝ) (ω : ℂ) (Y k E : S ρ) : ¬ (HasDerivAt (fun t : ℂ => Qof e ω (Y + t • k) E) (Y1of e Y E * k + Z1of e ω Y E * Bop ρ 0 ω (cOf ρ E * k)) 0) := by
  have hZ : ∀ t : ℂ, Zof ρ ω (Y + t • k) E = Zof ρ ω Y E + t • Bop ρ 0 ω (cOf ρ E * k) := by
    intro t; unfold Zof Wof; rw [mul_add, map_add, mul_smul_comm, map_smul]
  have hY : HasDerivAt (fun t : ℂ => Y + t • k) k 0 := by
    simpa using HasDerivAt.const_add Y (HasDerivAt.smul_const (hasDerivAt_id (0 : ℂ)) k)
  have hZd : HasDerivAt (fun t : ℂ => Zof ρ ω Y E + t • Bop ρ 0 ω (cOf ρ E * k)) (Bop ρ 0 ω (cOf ρ E * k)) 0 := by
    simpa using HasDerivAt.const_add (Zof ρ ω Y E) (HasDerivAt.smul_const (hasDerivAt_id (0 : ℂ)) (Bop ρ 0 ω (cOf ρ E * k)))
  have hYY := hY.mul hY
  have hZZ := hZd.mul hZd
  have hP : HasDerivAt (fun t : ℂ => Pof ρ e ω (Y + t • k) E)
      (Y * k + (e : ℂ) • (uEl ρ * (Zof ρ ω Y E * Bop ρ 0 ω (cOf ρ E * k)))) 0 := by
    have h1 := ((hYY.add ((hZZ.const_mul (uEl ρ)).const_smul (e : ℂ))).const_smul (1 / 2 : ℂ))
    have h2 : (algebraMap ℂ (S ρ) (1 / 2 : ℂ)) * 2 = 1 := by
      rw [← map_ofNat (algebraMap ℂ (S ρ)), ← map_mul]; norm_num
    have h3 := h1.congr_deriv (g' := Y * k + (e : ℂ) • (uEl ρ * (Zof ρ ω Y E * Bop ρ 0 ω (cOf ρ E * k)))) (by
      simp only [zero_smul, add_zero]
      simp only [Algebra.smul_def]
      linear_combination (Y * k + algebraMap ℂ (S ρ) (e : ℂ) * (uEl ρ * (Zof ρ ω Y E * Bop ρ 0 ω (cOf ρ E * k)))) * h2)
    refine h3.congr_of_eventuallyEq (Filter.Eventually.of_forall fun t => ?_)
    simp only [Pof, hZ, Pi.smul_apply, Pi.add_apply, Pi.mul_apply]
  have hQ : HasDerivAt (fun t : ℂ => Pof ρ e ω (Y + t • k) E + (e1 e : ℂ) • (uEl ρ * (E * (Pof ρ e ω (Y + t • k) E - E))))
      ((1 + (e1 e : ℂ) • (uEl ρ * E)) * (Y * k + (e : ℂ) • (uEl ρ * (Zof ρ ω Y E * Bop ρ 0 ω (cOf ρ E * k))))) 0 := by
    have h1 := hP.add (((hP.sub_const E).const_mul E |>.const_mul (uEl ρ)).const_smul (e1 e : ℂ))
    refine h1.congr_deriv ?_
    simp only [Algebra.smul_def]; ring
  refine hQ.congr_deriv ?_
  unfold Y1of Z1of
  simp only [Algebra.smul_def]; ring
theorem wrong_PhiE_E_apply {N₀ : ℕ} {e : ℝ} {ω : ℝ} {Y E : S ρ}
    (hdiff : DifferentiableAt ℂ (PhiE ρ N₀ (e : ℂ)) (E, (Y, (ω : ℂ)))) (g : S ρ) : ¬ (fderiv ℂ (PhiE ρ N₀ (e : ℂ)) (E, (Y, (ω : ℂ))) (g, 0) =
      HopT ρ N₀ (e : ℂ) (Z1of e (ω : ℂ) Y E * Bop ρ 0 (ω : ℂ) (Wof ρ Y E * Id' g) + R1of e (ω : ℂ) Y E * g)) := by
  have hd : HasDerivAt (fun t : ℂ => PhiE ρ N₀ (e : ℂ) (E + t • g, (Y, (ω : ℂ))))
      (fderiv ℂ (PhiE ρ N₀ (e : ℂ)) (E, (Y, (ω : ℂ))) (g, 0)) 0 := by
    have h1 : HasDerivAt (fun t : ℂ => ((E + t • g, (Y, (ω : ℂ))) : S ρ × (S ρ × ℂ))) (g, 0) 0 := by
      refine HasDerivAt.prodMk ?_ (hasDerivAt_const _ _)
      simpa using HasDerivAt.const_add E (HasDerivAt.smul_const (hasDerivAt_id (0 : ℂ)) g)
    have h2 : HasFDerivAt (PhiE ρ N₀ (e : ℂ)) (fderiv ℂ (PhiE ρ N₀ (e : ℂ)) (E, (Y, (ω : ℂ))))
        ((fun t : ℂ => ((E + t • g, (Y, (ω : ℂ))) : S ρ × (S ρ × ℂ))) 0) := by simpa using hdiff.hasFDerivAt
    exact h2.comp_hasDerivAt (0 : ℂ) h1
  have he : (fun t : ℂ => PhiE ρ N₀ (e : ℂ) (E + t • g, (Y, (ω : ℂ)))) =
      fun t : ℂ => HopT ρ N₀ (e : ℂ) (Qof e (ω : ℂ) Y (E + t • g)) := by
    funext t; exact PhiT_real_eq N₀ _ _ _
  rw [he] at hd
  exact hd.unique ((HopT ρ N₀ (e : ℂ)).hasFDerivAt.comp_hasDerivAt (0 : ℂ) (hasDerivAt_Q_E e (ω : ℂ) Y E g))
theorem wrong_PhiE_Y_apply {N₀ : ℕ} {e : ℝ} {ω : ℝ} {Y E : S ρ}
    (hdiff : DifferentiableAt ℂ (PhiE ρ N₀ (e : ℂ)) (E, (Y, (ω : ℂ)))) (k : S ρ) : ¬ (fderiv ℂ (PhiE ρ N₀ (e : ℂ)) (E, (Y, (ω : ℂ))) (0, (k, 0)) =
      HopT ρ N₀ (e : ℂ) (Y1of e Y E * k + Z1of e (ω : ℂ) Y E * Bop ρ 0 (ω : ℂ) (cOf ρ E * k))) := by
  have hd : HasDerivAt (fun t : ℂ => PhiE ρ N₀ (e : ℂ) (E, (Y + t • k, (ω : ℂ))))
      (fderiv ℂ (PhiE ρ N₀ (e : ℂ)) (E, (Y, (ω : ℂ))) (0, (k, 0))) 0 := by
    have h1 : HasDerivAt (fun t : ℂ => ((E, (Y + t • k, (ω : ℂ))) : S ρ × (S ρ × ℂ))) (0, (k, 0)) 0 := by
      refine HasDerivAt.prodMk (hasDerivAt_const _ _) (HasDerivAt.prodMk ?_ (hasDerivAt_const _ _))
      simpa using HasDerivAt.const_add Y (HasDerivAt.smul_const (hasDerivAt_id (0 : ℂ)) k)
    have h2 : HasFDerivAt (PhiE ρ N₀ (e : ℂ)) (fderiv ℂ (PhiE ρ N₀ (e : ℂ)) (E, (Y, (ω : ℂ))))
        ((fun t : ℂ => ((E, (Y + t • k, (ω : ℂ))) : S ρ × (S ρ × ℂ))) 0) := by simpa using hdiff.hasFDerivAt
    exact h2.comp_hasDerivAt (0 : ℂ) h1
  have he : (fun t : ℂ => PhiE ρ N₀ (e : ℂ) (E, (Y + t • k, (ω : ℂ)))) =
      fun t : ℂ => HopT ρ N₀ (e : ℂ) (Qof e (ω : ℂ) (Y + t • k) E) := by
    funext t; exact PhiT_real_eq N₀ _ _ _
  rw [he] at hd
  exact hd.unique ((HopT ρ N₀ (e : ℂ)).hasFDerivAt.comp_hasDerivAt (0 : ℂ) (hasDerivAt_Q_Y e (ω : ℂ) Y k E))
theorem wrong_Sof_eq_add {H : S ρ →L[ℂ] S ρ} (e : ℝ) (ω : ℂ) (Y E d k : S ρ) : ¬ (H (Z1of e ω Y E * Bop ρ 0 ω (Wof ρ Y E * Id' d) + R1of e ω Y E * d) +
      H (Y1of e Y E * k + Z1of e ω Y E * Bop ρ 0 ω (cOf ρ E * k)) = H (Sof e ω Y E d k)) := by
  rw [← map_add]
  congr 1
  unfold Sof
  have : Bop ρ 0 ω (Wof ρ Y E * Id' d + cOf ρ E * k) = Bop ρ 0 ω (Wof ρ Y E * Id' d) + Bop ρ 0 ω (cOf ρ E * k) := map_add _ _ _
  rw [this]; ring
theorem wrong_real_d_eq {e : ℝ} {x₀ : S ρ × ℂ} {E₀ : S ρ} {ε : ℝ} {q : NNReal} (h : FieldContr e x₀ E₀ ε q) {dE : S ρ × ℂ →L[ℂ] S ρ}
    (hLeq : ∀ k, dE k - fderiv ℂ (PhiJ ρ e) (E₀, x₀) (dE k, 0) = fderiv ℂ (PhiJ ρ e) (E₀, x₀) (0, k)) {k : S ρ × ℂ}
    (hk2 : k.2 = 0) : ¬ (dE k = Hop ρ 0 e (Sof e x₀.2 x₀.1 E₀ (dE k) k.1)) := by
  have h1 := hLeq k
  rw [D_E_apply h, D_zero_k h hk2] at h1
  have h2 : dE k = dPhiE e x₀.2 x₀.1 E₀ (dE k) + dPhiY e x₀.2 x₀.1 k.1 E₀ := by rw [← h1]; abel
  have e1 : dPhiE e x₀.2 x₀.1 E₀ (dE k) = Hop ρ 0 e (Z1of e x₀.2 x₀.1 E₀ * Bop ρ 0 x₀.2 (Wof ρ x₀.1 E₀ * Id' (dE k)) +
      R1of e x₀.2 x₀.1 E₀ * dE k) := rfl
  have e2 : dPhiY e x₀.2 x₀.1 k.1 E₀ = Hop ρ 0 e (Y1of e x₀.1 E₀ * k.1 + Z1of e x₀.2 x₀.1 E₀ * Bop ρ 0 x₀.2 (cOf ρ E₀ * k.1)) := by
    unfold dPhiY Y1of Z1of
    congr 1
    simp only [Algebra.smul_def]; ring
  calc dE k = dPhiE e x₀.2 x₀.1 E₀ (dE k) + dPhiY e x₀.2 x₀.1 k.1 E₀ := h2
    _ = _ := by rw [e1, e2]
    _ = _ := Sof_eq_add (H := Hop ρ 0 e) e x₀.2 x₀.1 E₀ (dE k) k.1
section Tilde
variable {N₀ : ℕ} {U : Set ℂ} {x₀ : ℂ → S ρ × ℂ} {E₁ : S ρ} {ε₁ q R' : ℝ}
theorem wrong_differentiableAt_PhiE (h : CNums N₀ U x₀ E₁ ε₁ q R') {e : ℂ} (he : e ∈ U) (E : S ρ) : ¬ (DifferentiableAt ℂ (PhiE ρ N₀ e) (E, x₀ e)) := by
  have h1 : DifferentiableAt ℂ (PsiJ ρ N₀) ((E, x₀ e, e) : T3 ρ) :=
    (contDiffAt_PsiJ (N₀ := N₀) (t := ((E, x₀ e, e) : T3 ρ)) (h.good e he)).differentiableAt (by simp)
  have h2 : DifferentiableAt ℂ (fun p : S ρ × (S ρ × ℂ) => ((p.1, p.2, e) : T3 ρ)) (E, x₀ e) :=
    differentiableAt_fst.prodMk (differentiableAt_snd.prodMk (differentiableAt_const e))
  have h3 : PhiE ρ N₀ e = PsiJ ρ N₀ ∘ fun p : S ρ × (S ρ × ℂ) => ((p.1, p.2, e) : T3 ρ) := rfl
  rw [h3]
  exact DifferentiableAt.comp (g := PsiJ ρ N₀) (E, x₀ e) h1 h2
theorem wrong_tilde_d {e : ℝ} (h : CNums N₀ U x₀ E₁ ε₁ q R') (he : (e : ℂ) ∈ U) {Y : S ρ} {ω : ℝ} (hω : ω ≠ 0)
    (hx : x₀ (e : ℂ) = (Y, (ω : ℂ))) : ¬ (∃ L : S ρ × ℂ →L[ℂ] S ρ, HasFDerivAt (EfT ρ N₀ E₁ ε₁ (e : ℂ)) L (x₀ (e : ℂ)) ∧
      (∀ k : S ρ, L (k, 0) = HopT ρ N₀ (e : ℂ) (Sof e (ω : ℂ) Y (EfT ρ N₀ E₁ ε₁ (e : ℂ) (x₀ (e : ℂ))) (L (k, 0)) k)) ∧
      (∀ g : S ρ, ‖HopT ρ N₀ (e : ℂ) (Z1of e (ω : ℂ) Y (EfT ρ N₀ E₁ ε₁ (e : ℂ) (x₀ (e : ℂ))) *
          Bop ρ 0 (ω : ℂ) (Wof ρ Y (EfT ρ N₀ E₁ ε₁ (e : ℂ) (x₀ (e : ℂ))) * Id' g) +
          R1of e (ω : ℂ) Y (EfT ρ N₀ E₁ ε₁ (e : ℂ) (x₀ (e : ℂ))) * g)‖ ≤ q * ‖g‖) ∧
      (∀ hd : S ρ × ℂ, colT ρ N₀ E₁ ε₁ (e : ℂ) (x₀ (e : ℂ)) hd =
        dFgen ρ e (x₀ (e : ℂ)) (EfT ρ N₀ E₁ ε₁ (e : ℂ) (x₀ (e : ℂ))) L hd)) := by
  obtain ⟨L, hL, hLeq, hAle⟩ := hasFDerivAt_EfT h he
  refine ⟨L, hL, fun k => ?_, fun g => ?_, fun hd => ?_⟩
  · set Et := EfT ρ N₀ E₁ ε₁ (e : ℂ) (x₀ (e : ℂ)) with hEt
    have hdiff : DifferentiableAt ℂ (PhiE ρ N₀ (e : ℂ)) (Et, (Y, (ω : ℂ))) := by
      have := differentiableAt_PhiE h he Et
      rwa [hx] at this
    have h1 := hLeq (k, 0)
    rw [hx] at h1
    rw [PhiE_E_apply hdiff, PhiE_Y_apply hdiff] at h1
    have h2 : L (k, 0) = HopT ρ N₀ (e : ℂ) (Z1of e (ω : ℂ) Y Et * Bop ρ 0 (ω : ℂ) (Wof ρ Y Et * Id' (L (k, 0))) +
        R1of e (ω : ℂ) Y Et * L (k, 0)) + HopT ρ N₀ (e : ℂ) (Y1of e Y Et * k + Z1of e (ω : ℂ) Y Et * Bop ρ 0 (ω : ℂ) (cOf ρ Et * k)) := by
      rw [← h1]; abel
    calc L (k, 0) = _ := h2
      _ = _ := Sof_eq_add (H := HopT ρ N₀ (e : ℂ)) e (ω : ℂ) Y Et (L (k, 0)) k
  · set Et := EfT ρ N₀ E₁ ε₁ (e : ℂ) (x₀ (e : ℂ)) with hEt
    have hdiff : DifferentiableAt ℂ (PhiE ρ N₀ (e : ℂ)) (Et, (Y, (ω : ℂ))) := by
      have := differentiableAt_PhiE h he Et
      rwa [hx] at this
    have h3 := ((fderiv ℂ (PhiE ρ N₀ (e : ℂ)) (Et, x₀ (e : ℂ))).comp (ContinuousLinearMap.inl ℂ (S ρ) (S ρ × ℂ))).le_opNorm g
    simp only [ContinuousLinearMap.comp_apply, ContinuousLinearMap.inl_apply] at h3
    rw [hx] at h3
    rw [PhiE_E_apply hdiff] at h3
    rw [hx] at hAle
    exact h3.trans (mul_le_mul_of_nonneg_right hAle (norm_nonneg _))
  · have hre : (x₀ (e : ℂ)).2.re ≠ 0 := by
      rw [hx]; simpa using hω
    obtain ⟨L', hL', hLf⟩ := hasFDerivAt_Fgen ρ e (x₀ (e : ℂ)) hre (EfT ρ N₀ E₁ ε₁ (e : ℂ)) L hL
    unfold colT
    have : (fun y : S ρ × ℂ => FgenC ρ (e : ℂ) (fun y' => EfT ρ N₀ E₁ ε₁ (e : ℂ) y') y) =
        Fgen ρ e (EfT ρ N₀ E₁ ε₁ (e : ℂ)) := by
      funext y; exact FgenC_real ρ e _ y
    rw [this, hL'.fderiv, hLf]
end Tilde
end DSS.NKWideTau4

