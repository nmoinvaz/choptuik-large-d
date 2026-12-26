import DSS.NKBoxLocal
import DSS.NKBoxCover
import DSS.NKBoxShift
import DSS.NKBoxAllow
import DSS.NKHoloFix
import DSS.NKComplexE
import DSS.NKComplexCol
import DSS.NKColumnBound
import DSS.NKColumnProg
import DSS.NKContrNumbers
import DSS.NKHigh
import DSS.NKLipT

/-!
#1329 (leanbox, proof/FORMAL.md rows 76 to 78): for every theorem of `DSS/NKComplexE.lean`, `DSS/NKComplexCol.lean`, `DSS/NKColumnBound.lean`, `DSS/NKColumnProg.lean`, a copy `wrong_<name>` whose
conclusion `P` is replaced by `¬ P`, under the proof script of the true theorem. This file must NOT compile.
From `lean/`:

    lake env lean review/MustFail_leanbox_3.lean     -- exit 1, with 63 errors

Made by `review/make_mustfail_leanbox.py` from the sources.
-/

-- NKComplexE
set_option linter.unusedSectionVars false
namespace DSS.NKComplexE
open Filter Topology Metric Set DSS.NKAlgebra
local notation "C∞" => ((⊤ : ℕ∞) : WithTop ℕ∞)
variable (ρ : ℝ) [Fact (0 < ρ)]
theorem wrong_nuBC_real (e : ℝ) : ¬ (nuBC (e : ℂ) = nuB e) := by
  ext p
  simp only [nuBC, nuB_apply, BoundedContinuousFunction.coe_ofNormedAddCommGroupDiscrete]
  push_cast; rfl
theorem wrong_AopC_real (e : ℝ) (ω : ℂ) : ¬ (AopC ρ (e : ℂ) ω = Aop ρ 0 e ω) := by
  simp [AopC, Aop, nuBC_real]
theorem wrong_coef_HopT (N₀ : ℕ) (e : ℂ) (f : S ρ) (j : ℕ) (μ : ℤ) : ¬ (Alg.coef (j, μ) (HopT ρ N₀ e f) = hc e (min j N₀) * Alg.coef (j, μ) f) := by
  unfold HopT
  rw [FunLike.coe_sum, Finset.sum_apply, map_sum]
  simp only [FunLike.coe_smul, Pi.smul_apply, map_smul, coef_diagA, smul_eq_mul, indB,
    BoundedContinuousFunction.coe_ofNormedAddCommGroupDiscrete]
  rw [Finset.sum_eq_single (min j N₀)]
  · simp
  · intro m _ hm
    have : ¬ (min j N₀ = m) := fun h => hm h.symm
    simp [this]
  · intro h
    exfalso; exact h (Finset.mem_range.2 (by omega))
theorem wrong_PofC_real (e : ℝ) (ω : ℂ) (Y E : S ρ) : ¬ (PofC ρ (e : ℂ) ω Y E = Pof ρ e ω Y E) := rfl
theorem wrong_FgenC_real (e : ℝ) (E : S ρ × ℂ → S ρ) (y : S ρ × ℂ) : ¬ (FgenC ρ (e : ℂ) E y = Fgen ρ e E y) := by
  simp [FgenC, Fgen, AopC_real]
section Smooth
variable {ρ}
theorem wrong_isOpen_re_ne : ¬ (IsOpen {ω : ℂ | ω.re ≠ 0}) := isOpen_ne_fun Complex.continuous_re continuous_const
theorem wrong_isBLM_diag : ¬ (IsBoundedLinearMap ℂ (fun m : Bdd => (diagA m : S ρ →L[ℂ] S ρ))) :=
  { map_add := fun x y => diagA_add x y
    map_smul := fun c x => diagA_smul c x
    bound := ⟨1, one_pos, fun m => by simpa using norm_diagA_le (w := wt ρ 0) m⟩ }
theorem wrong_contDiff_diag : ¬ (ContDiff ℂ C∞ (fun m : Bdd => (diagA m : S ρ →L[ℂ] S ρ))) := isBLM_diag.contDiff
theorem wrong_differentiableAt_Bop (ω : ℂ) (hω : ω.re ≠ 0) : ¬ (DifferentiableAt ℂ (fun ω => Bop ρ 0 ω) ω) := by
  have := DifferentiableAt.comp (𝕜 := ℂ) (g := fun ω => Bop ρ 0 ω) ω (hasDerivAt_Bop ρ 0 ω hω).differentiableAt
    (differentiableAt_id (x := ω))
  exact this
theorem wrong_contDiffAt_Bop {ω₀ : ℂ} (h : ω₀.re ≠ 0) : ¬ (ContDiffAt ℂ C∞ (fun ω => Bop ρ 0 ω) ω₀) := by
  have hd : DifferentiableOn ℂ (fun ω => Bop ρ 0 ω) {ω : ℂ | ω.re ≠ 0} := fun ω hω =>
    (differentiableAt_Bop ω hω).differentiableWithinAt
  exact (DifferentiableOn.analyticOnNhd hd isOpen_re_ne ω₀ h).contDiffAt
theorem wrong_contDiffAt_rrA {ω₀ : ℂ} (h : ω₀.re ≠ 0) : ¬ (ContDiffAt ℂ C∞ (fun ω => rr aA ω) ω₀) := by
  have hd : DifferentiableOn ℂ (fun ω => rr aA ω) {ω : ℂ | ω.re ≠ 0} := fun ω hω =>
    (hasDerivAt_rr aA aA_nonneg ω hω).differentiableAt.differentiableWithinAt
  exact (DifferentiableOn.analyticOnNhd hd isOpen_re_ne ω₀ h).contDiffAt
theorem wrong_nuBC_eq (e : ℂ) : ¬ (nuBC e = nuBC 0 + e • (1 : Bdd)) := by
  ext p
  simp [nuBC]
theorem wrong_contDiff_nuBC : ¬ (ContDiff ℂ C∞ nuBC) := by
  have : nuBC = fun e : ℂ => nuBC 0 + e • (1 : Bdd) := funext nuBC_eq
  rw [this]
  exact contDiff_const.add (contDiff_id.smul contDiff_const)
theorem wrong_contDiffAt_AopC {p₀ : ℂ × ℂ} (h : p₀.2.re ≠ 0) : ¬ (ContDiffAt ℂ C∞ (fun p : ℂ × ℂ => AopC ρ p.1 p.2) p₀) := by
  unfold AopC
  have h1 : ContDiffAt ℂ C∞ (fun p : ℂ × ℂ => rr aA p.2) p₀ := (contDiffAt_rrA h).comp p₀ contDiffAt_snd
  have h2 : ContDiff ℂ C∞ (fun p : ℂ × ℂ => nuBC p.1) := contDiff_nuBC.comp contDiff_fst
  exact (contDiff_diag (ρ := ρ)).contDiffAt.comp p₀ (h2.contDiffAt.mul h1)
theorem wrong_contDiff_hc (m : ℕ) {e₀ : ℂ} (h1 : 1 - e₀ ≠ 0) (h2 : 1 + e₀ / (1 - e₀) * (2 * (m : ℂ) + 2) ≠ 0) : ¬ (ContDiffAt ℂ C∞ (fun e => hc e m) e₀) := by
  unfold hc
  have h3 : ContDiffAt ℂ C∞ (fun e : ℂ => e / (1 - e)) e₀ := contDiffAt_id.div (contDiffAt_const.sub contDiffAt_id) h1
  exact contDiffAt_const.div (contDiffAt_const.add (h3.mul contDiffAt_const)) h2
theorem wrong_contDiffAt_HopT {N₀ : ℕ} {e₀ : ℂ} (h : Good N₀ e₀ 1) : ¬ (ContDiffAt ℂ C∞ (fun e => HopT ρ N₀ e) e₀) := by
  unfold HopT
  refine ContDiffAt.sum fun m hm => ?_
  exact (contDiff_hc m h.2.1 (h.2.2 m (by simpa [Nat.lt_succ_iff] using hm))).smul contDiffAt_const
end Smooth
section Fields
variable {ρ}
theorem wrong_contDiffAt_ZP {t₀ : S ρ × (S ρ × ℂ) × ℂ} (h : t₀.2.1.2.re ≠ 0) : ¬ (ContDiffAt ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ => Zof ρ t.2.1.2 t.2.1.1 t.1) t₀ ∧
    ContDiffAt ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ => PofC ρ t.2.2 t.2.1.2 t.2.1.1 t.1) t₀) := by
  have hY : ContDiff ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ => t.2.1.1) := contDiff_fst.comp (contDiff_fst.comp contDiff_snd)
  have hω : ContDiff ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ => t.2.1.2) := contDiff_snd.comp (contDiff_fst.comp contDiff_snd)
  have he : ContDiff ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ => t.2.2) := contDiff_snd.comp contDiff_snd
  have hE : ContDiff ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ => t.1) := contDiff_fst
  have hc : ContDiff ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ => cOf ρ t.1) := by
    unfold cOf
    exact contDiff_exp_S.comp (((1 / 2 : ℂ) • integ ρ 0).contDiff.comp hE)
  have hW : ContDiff ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ => Wof ρ t.2.1.1 t.1) := hc.mul hY
  have hB : ContDiffAt ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ => Bop ρ 0 t.2.1.2) t₀ :=
    ContDiffAt.comp (g := fun ω => Bop ρ 0 ω) t₀ (contDiffAt_Bop h) hω.contDiffAt
  have hZ : ContDiffAt ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ => Zof ρ t.2.1.2 t.2.1.1 t.1) t₀ := hB.clm_apply hW.contDiffAt
  refine ⟨hZ, ?_⟩
  unfold PofC
  exact ((hY.contDiffAt.mul hY.contDiffAt).add (he.contDiffAt.smul (contDiffAt_const.mul (hZ.mul hZ)))).const_smul (1 / 2 : ℂ)
theorem wrong_contDiffAt_PhiT {N₀ : ℕ} {t₀ : S ρ × (S ρ × ℂ) × ℂ} (h : Good N₀ t₀.2.2 t₀.2.1.2) : ¬ (ContDiffAt ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ => PhiT ρ N₀ t.2.2 t.2.1.2 t.2.1.1 t.1) t₀) := by
  obtain ⟨-, hP⟩ := contDiffAt_ZP (t₀ := t₀) h.1
  have he : ContDiff ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ => t.2.2) := contDiff_snd.comp contDiff_snd
  have hE : ContDiff ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ => t.1) := contDiff_fst
  have he1 : ContDiffAt ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ => t.2.2 / (1 - t.2.2)) t₀ :=
    he.contDiffAt.div (contDiffAt_const.sub he.contDiffAt) h.2.1
  have hH : ContDiffAt ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ => HopT ρ N₀ t.2.2) t₀ :=
    ContDiffAt.comp (g := fun e => HopT ρ N₀ e) t₀ (contDiffAt_HopT (ρ := ρ) (N₀ := N₀) (e₀ := t₀.2.2) (show Good N₀ t₀.2.2 1 from ⟨by simp, h.2.1, h.2.2⟩)) he.contDiffAt
  unfold PhiT
  exact hH.clm_apply (hP.add (he1.smul (contDiffAt_const.mul (hE.contDiffAt.mul (hP.sub hE.contDiffAt)))))
theorem wrong_contDiffAt_FgenC_fst {t₀ : S ρ × (S ρ × ℂ) × ℂ} (h : t₀.2.1.2.re ≠ 0) : ¬ (ContDiffAt ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ => t.2.1.1 - AopC ρ t.2.2 t.2.1.2 (Gof ρ t.2.1.2 t.2.1.1 t.1)) t₀) := by
  obtain ⟨hZ, -⟩ := contDiffAt_ZP (t₀ := t₀) h
  have hY : ContDiff ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ => t.2.1.1) := contDiff_fst.comp (contDiff_fst.comp contDiff_snd)
  have hω : ContDiff ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ => t.2.1.2) := contDiff_snd.comp (contDiff_fst.comp contDiff_snd)
  have he : ContDiff ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ => t.2.2) := contDiff_snd.comp contDiff_snd
  have hE : ContDiff ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ => t.1) := contDiff_fst
  have hc : ContDiff ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ => cOf ρ t.1) := by
    unfold cOf
    exact contDiff_exp_S.comp (((1 / 2 : ℂ) • integ ρ 0).contDiff.comp hE)
  have hG : ContDiffAt ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ => Gof ρ t.2.1.2 t.2.1.1 t.1) t₀ := hc.contDiffAt.mul hZ
  have hA : ContDiffAt ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ => AopC ρ t.2.2 t.2.1.2) t₀ := by
    unfold AopC
    have h1 : ContDiffAt ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ => rr aA t.2.1.2) t₀ :=
      ContDiffAt.comp (g := fun ω => rr aA ω) t₀ (contDiffAt_rrA h) hω.contDiffAt
    have h2 : ContDiff ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ => nuBC t.2.2) := contDiff_nuBC.comp he
    exact (contDiff_diag (ρ := ρ)).contDiffAt.comp t₀ (h2.contDiffAt.mul h1)
  exact hY.contDiffAt.sub (hA.clm_apply hG)
theorem wrong_contDiffAt_FgenC_snd (t₀ : S ρ × (S ρ × ℂ) × ℂ) : ¬ (ContDiffAt ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ =>
      Alg.coef ((0 : ℕ), (1 : ℤ)) t.2.1.1 + Alg.coef ((0 : ℕ), (-1 : ℤ)) t.2.1.1) t₀) := by
  have hY : ContDiff ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ => t.2.1.1) := contDiff_fst.comp (contDiff_fst.comp contDiff_snd)
  have h1 : ContDiff ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ => Alg.coef ((0 : ℕ), (1 : ℤ)) t.2.1.1) :=
    (Alg.coef ((0 : ℕ), (1 : ℤ))).contDiff.comp hY
  have h2 : ContDiff ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ => Alg.coef ((0 : ℕ), (-1 : ℤ)) t.2.1.1) :=
    (Alg.coef ((0 : ℕ), (-1 : ℤ))).contDiff.comp hY
  exact (h1.add h2).contDiffAt
theorem wrong_contDiffAt_FgenC {t₀ : S ρ × (S ρ × ℂ) × ℂ} (h : t₀.2.1.2.re ≠ 0) : ¬ (ContDiffAt ℂ C∞ (fun t : S ρ × (S ρ × ℂ) × ℂ => FgenC ρ t.2.2 (fun _ => t.1) t.2.1) t₀) :=
  (contDiffAt_FgenC_fst h).prodMk (contDiffAt_FgenC_snd t₀)
end Fields
theorem wrong_good_of_re {N₀ : ℕ} {e ω : ℂ} (hω : ω.re ≠ 0) (he1 : ‖e‖ < 1) (hre : -(1 / (2 * (N₀ : ℝ) + 1)) < e.re) : ¬ (Good N₀ e ω) := by
  have h1 : 1 - e ≠ 0 := by
    intro h
    have : e = 1 := by linear_combination -h
    rw [this] at he1; simp at he1
  refine ⟨hω, h1, fun m hm => ?_⟩
  intro h0
  have h2 : 1 + e * (2 * (m : ℂ) + 1) = 0 := by
    have : (1 + e / (1 - e) * (2 * (m : ℂ) + 2)) * (1 - e) = 1 + e * (2 * (m : ℂ) + 1) := by
      field_simp; ring
    rw [← this, h0, zero_mul]
  have h3 := congrArg Complex.re h2
  simp at h3
  have hm' : (m : ℝ) ≤ N₀ := by exact_mod_cast hm
  have hpos : (0 : ℝ) < 2 * (N₀ : ℝ) + 1 := by positivity
  have hmpos : (0 : ℝ) < 2 * (m : ℝ) + 1 := by positivity
  have h4 : -(1 / (2 * (m : ℝ) + 1)) ≤ -(1 / (2 * (N₀ : ℝ) + 1)) := by
    rw [neg_le_neg_iff]
    exact one_div_le_one_div_of_le hmpos (by linarith)
  have h5 : -(1 / (2 * (m : ℝ) + 1)) < e.re := lt_of_le_of_lt h4 hre
  have h6 : e.re * (2 * (m : ℝ) + 1) > -1 := by
    have := mul_lt_mul_of_pos_right h5 hmpos
    rw [neg_mul, one_div, inv_mul_cancel₀ hmpos.ne'] at this
    linarith
  nlinarith
section HopReal
theorem wrong_coef_Hop_sub_HopT {e : ℝ} (he : 0 ≤ e ∧ e < 1) (N₀ : ℕ) (f : S ρ) (j : ℕ) (μ : ℤ) : ¬ (Alg.coef (j, μ) (Hop ρ 0 e f - HopT ρ N₀ (e : ℂ) f) =
      (1 / (1 + (e1 e : ℂ) * (2 * j + 2)) - hc (e : ℂ) (min j N₀)) * Alg.coef (j, μ) f) := by
  rw [map_sub, coef_Hop ρ 0 e he, coef_HopT]
  ring
theorem wrong_Hop_eq_HopT_low {e : ℝ} (he : 0 ≤ e ∧ e < 1) (N₀ : ℕ) {f : S ρ} (hf : ∀ j μ, N₀ < j → Alg.coef (j, μ) f = 0) : ¬ (Hop ρ 0 e f = HopT ρ N₀ (e : ℂ) f) := by
  refine Alg.ext_coef fun ⟨j, μ⟩ => ?_
  have := coef_Hop_sub_HopT ρ he N₀ f j μ
  rw [map_sub] at this
  by_cases hj : j ≤ N₀
  · have h1 : hc (e : ℂ) (min j N₀) = 1 / (1 + (e1 e : ℂ) * (2 * j + 2)) := by
      unfold hc; rw [min_eq_left hj]; unfold e1; push_cast; ring_nf
    rw [h1] at this
    exact sub_eq_zero.1 (by rw [this]; ring)
  · rw [coef_Hop ρ 0 e he, coef_HopT, hf j μ (by omega)]; simp
end HopReal
end DSS.NKComplexE

-- NKComplexCol
set_option linter.unusedSectionVars false
namespace DSS.NKComplexCol
open Metric Set Filter Topology DSS.NKAlgebra DSS.NKComplexE DSS.NKHoloFix
local notation "C∞" => ((⊤ : ℕ∞) : WithTop ℕ∞)
variable {ρ : ℝ} [Fact (0 < ρ)]
section Fix
variable {N₀ : ℕ} {U : Set ℂ} {x₀ : ℂ → S ρ × ℂ} {E₁ : S ρ} {ε₁ q R' : ℝ}
theorem wrong_maps_ball (h : CNums N₀ U x₀ E₁ ε₁ q R') {e : ℂ} (he : e ∈ U) {y : S ρ × ℂ} (hy : dist y (x₀ e) < R') : ¬ (MapsTo (PhiT ρ N₀ e y.2 y.1) (closedBall E₁ ε₁) (closedBall E₁ ε₁)) := by
  intro E hE
  have h1 := (h.lip e he y hy).dist_le_mul E hE E₁ (mem_closedBall_self h.ε_pos.le)
  rw [Real.coe_toNNReal q h.q_nonneg] at h1
  have h2 := h.res e he y hy
  rw [mem_closedBall, dist_eq_norm] at hE ⊢
  simp only [dist_eq_norm] at h1
  calc ‖PhiT ρ N₀ e y.2 y.1 E - E₁‖ = ‖(PhiT ρ N₀ e y.2 y.1 E - PhiT ρ N₀ e y.2 y.1 E₁) + (PhiT ρ N₀ e y.2 y.1 E₁ - E₁)‖ := by
        congr 1; abel
    _ ≤ ‖PhiT ρ N₀ e y.2 y.1 E - PhiT ρ N₀ e y.2 y.1 E₁‖ + ‖PhiT ρ N₀ e y.2 y.1 E₁ - E₁‖ := norm_add_le _ _
    _ ≤ q * ‖E - E₁‖ + (1 - q) * ε₁ := add_le_add h1 h2.le
    _ ≤ q * ε₁ + (1 - q) * ε₁ := by gcongr; exact h.q_nonneg
    _ = ε₁ := by ring
theorem wrong_exists_fix (h : CNums N₀ U x₀ E₁ ε₁ q R') {e : ℂ} (he : e ∈ U) {y : S ρ × ℂ} (hy : dist y (x₀ e) < R') : ¬ (∃ E ∈ closedBall E₁ ε₁, E = PhiT ρ N₀ e y.2 y.1 E) := by
  have hmap := maps_ball h he hy
  have hc : ContractingWith q.toNNReal (hmap.restrict (PhiT ρ N₀ e y.2 y.1) (closedBall E₁ ε₁) (closedBall E₁ ε₁)) :=
    ⟨by rw [← NNReal.coe_lt_coe, Real.coe_toNNReal q h.q_nonneg]; simpa using h.q_lt,
      (hmap.lipschitzOnWith_iff_restrict).1 (h.lip e he y hy)⟩
  obtain ⟨E, hE, hfix, -⟩ := hc.exists_fixedPoint' isClosed_closedBall.isComplete hmap (mem_closedBall_self h.ε_pos.le)
    (edist_ne_top _ _)
  exact ⟨E, hE, hfix.symm⟩
theorem wrong_fix_unique (h : CNums N₀ U x₀ E₁ ε₁ q R') {e : ℂ} (he : e ∈ U) {y : S ρ × ℂ} (hy : dist y (x₀ e) < R')
    {E E' : S ρ} (hE : E ∈ closedBall E₁ ε₁) (hE' : E' ∈ closedBall E₁ ε₁) (h1 : E = PhiT ρ N₀ e y.2 y.1 E)
    (h2 : E' = PhiT ρ N₀ e y.2 y.1 E') : ¬ (E = E') := by
  have := (h.lip e he y hy).dist_le_mul E hE E' hE'
  rw [Real.coe_toNNReal q h.q_nonneg, ← h1, ← h2] at this
  by_contra hne
  have hd : 0 < dist E E' := dist_pos.2 hne
  nlinarith [h.q_lt]
theorem wrong_EfT_spec (h : CNums N₀ U x₀ E₁ ε₁ q R') {e : ℂ} (he : e ∈ U) {y : S ρ × ℂ} (hy : dist y (x₀ e) < R') : ¬ (EfT ρ N₀ E₁ ε₁ e y ∈ closedBall E₁ ε₁ ∧ EfT ρ N₀ E₁ ε₁ e y = PhiT ρ N₀ e y.2 y.1 (EfT ρ N₀ E₁ ε₁ e y)) := by
  have hex := exists_fix h he hy
  unfold EfT
  simp only [hex, ↓reduceDIte]
  exact ⟨hex.choose_spec.1, hex.choose_spec.2⟩
theorem wrong_EfT_eq (h : CNums N₀ U x₀ E₁ ε₁ q R') {e : ℂ} (he : e ∈ U) {y : S ρ × ℂ} (hy : dist y (x₀ e) < R') {E : S ρ}
    (hE : E ∈ closedBall E₁ ε₁) (hf : E = PhiT ρ N₀ e y.2 y.1 E) : ¬ (EfT ρ N₀ E₁ ε₁ e y = E) := by
  obtain ⟨h1, h2⟩ := EfT_spec h he hy
  exact fix_unique h he hy h1 hE h2 hf
end Fix
section Smooth2
variable {N₀ : ℕ} {U : Set ℂ} {x₀ : ℂ → S ρ × ℂ} {E₁ : S ρ} {ε₁ q R' : ℝ}
theorem wrong_contDiffAt_PsiJ {t : T3 ρ} (h : Good N₀ t.2.2 t.2.1.2) : ¬ (ContDiffAt ℂ C∞ (PsiJ ρ N₀) t) := contDiffAt_PhiT h
theorem wrong_contDiffAt_FJ {t : T3 ρ} (h : t.2.1.2.re ≠ 0) : ¬ (ContDiffAt ℂ C∞ (FJ ρ) t) := contDiffAt_FgenC h
theorem wrong_differentiableAt_curve {g : ℂ → S ρ} {e : ℂ} (hg : DifferentiableAt ℂ g e) (hx : DifferentiableAt ℂ x₀ e) : ¬ (DifferentiableAt ℂ (fun e => ((g e, x₀ e, e) : T3 ρ)) e) :=
  hg.prodMk (hx.prodMk differentiableAt_id)
theorem wrong_holo_E (h : CNums N₀ U x₀ E₁ ε₁ q R') : ¬ (DifferentiableOn ℂ (fun e => EfT ρ N₀ E₁ ε₁ e (x₀ e)) U) := by
  have hR : ∀ e, dist (x₀ e) (x₀ e) < R' := fun e => by simpa using h.R_pos
  refine holo_fixedPoint (T := fun e v => PhiT ρ N₀ e (x₀ e).2 (x₀ e).1 v) h.isOpen h.ε_pos h.q_nonneg h.q_lt
    (fun e he => maps_ball h he (hR e)) (fun e he => h.lip e he _ (hR e)) ?_ _
    (fun e he => EfT_spec h he (hR e))
  intro g hg hgm e he
  have hn : U ∈ nhds e := h.isOpen.mem_nhds he
  have hc := differentiableAt_curve (x₀ := x₀) (hg.differentiableAt hn) (h.diff.differentiableAt hn)
  have hP : DifferentiableAt ℂ (PsiJ ρ N₀) ((g e, x₀ e, e) : T3 ρ) :=
    (contDiffAt_PsiJ (N₀ := N₀) (t := ((g e, x₀ e, e) : T3 ρ)) (h.good e he)).differentiableAt (by simp)
  exact (DifferentiableAt.comp (g := PsiJ ρ N₀) e hP hc).differentiableWithinAt
set_option maxHeartbeats 800000 in
theorem wrong_hasFDerivAt_EfT (h : CNums N₀ U x₀ E₁ ε₁ q R') {e : ℂ} (he : e ∈ U) : ¬ (∃ L : S ρ × ℂ →L[ℂ] S ρ, HasFDerivAt (EfT ρ N₀ E₁ ε₁ e) L (x₀ e) ∧
      (∀ k, L k - fderiv ℂ (PhiE ρ N₀ e) (EfT ρ N₀ E₁ ε₁ e (x₀ e), x₀ e) (L k, 0) =
        fderiv ℂ (PhiE ρ N₀ e) (EfT ρ N₀ E₁ ε₁ e (x₀ e), x₀ e) (0, k)) ∧
      ‖(fderiv ℂ (PhiE ρ N₀ e) (EfT ρ N₀ E₁ ε₁ e (x₀ e), x₀ e)).comp (ContinuousLinearMap.inl ℂ (S ρ) (S ρ × ℂ))‖ ≤ q) := by
  set x := x₀ e with hx
  set E₀ := EfT ρ N₀ E₁ ε₁ e x with hE₀
  have hR0 : dist x x < R' := by simpa using h.R_pos
  obtain ⟨hE₀m, hE₀f⟩ := EfT_spec h he hR0
  have hq1 : 0 < 1 - q := by linarith [h.q_lt]
  have hE₀E : ‖E₀ - E₁‖ < ε₁ := by
    have h1 := (h.lip e he x hR0).dist_le_mul E₀ hE₀m E₁ (mem_closedBall_self h.ε_pos.le)
    rw [Real.coe_toNNReal q h.q_nonneg] at h1
    simp only [dist_eq_norm] at h1
    have h2 := h.res e he x hR0
    have h3 : E₀ - E₁ = (PhiT ρ N₀ e x.2 x.1 E₀ - PhiT ρ N₀ e x.2 x.1 E₁) + (PhiT ρ N₀ e x.2 x.1 E₁ - E₁) := by
      rw [sub_add_sub_cancel, ← hE₀f]
    have h4 : ‖E₀ - E₁‖ < q * ‖E₀ - E₁‖ + (1 - q) * ε₁ := by
      calc ‖E₀ - E₁‖ = ‖(PhiT ρ N₀ e x.2 x.1 E₀ - PhiT ρ N₀ e x.2 x.1 E₁) + (PhiT ρ N₀ e x.2 x.1 E₁ - E₁)‖ := by rw [← h3]
        _ ≤ _ := norm_add_le _ _
        _ < q * ‖E₀ - E₁‖ + (1 - q) * ε₁ := add_lt_add_of_le_of_lt h1 h2
    nlinarith
  set ε := ε₁ - ‖E₀ - E₁‖ with hε
  have hεpos : 0 < ε := by linarith
  have hsub : closedBall E₀ ε ⊆ closedBall E₁ ε₁ := fun E hE => by
    rw [mem_closedBall, dist_eq_norm] at hE ⊢
    calc ‖E - E₁‖ = ‖(E - E₀) + (E₀ - E₁)‖ := by congr 1; abel
      _ ≤ ‖E - E₀‖ + ‖E₀ - E₁‖ := norm_add_le _ _
      _ ≤ ε₁ := by linarith
  have hgood := h.good e he
  have hΦ : DifferentiableAt ℂ (PhiE ρ N₀ e) (E₀, x) := by
    have h1 : DifferentiableAt ℂ (PsiJ ρ N₀) ((E₀, x, e) : T3 ρ) :=
      (contDiffAt_PsiJ (N₀ := N₀) (t := ((E₀, x, e) : T3 ρ)) hgood).differentiableAt (by simp)
    have h2 : DifferentiableAt ℂ (fun p : S ρ × (S ρ × ℂ) => ((p.1, p.2, e) : T3 ρ)) (E₀, x) :=
      differentiableAt_fst.prodMk (differentiableAt_snd.prodMk (differentiableAt_const e))
    have h3 : PhiE ρ N₀ e = PsiJ ρ N₀ ∘ fun p : S ρ × (S ρ × ℂ) => ((p.1, p.2, e) : T3 ρ) := rfl
    rw [h3]
    exact DifferentiableAt.comp (g := PsiJ ρ N₀) (E₀, x) h1 h2
  have hq' : ((q.toNNReal : NNReal) : ℝ) < 1 := by rw [Real.coe_toNNReal q h.q_nonneg]; exact h.q_lt
  have hnear : ∀ᶠ y in nhds x, dist y x < R' := Metric.ball_mem_nhds x h.R_pos
  have hcont : ContinuousAt (fun y : S ρ × ℂ => PhiT ρ N₀ e y.2 y.1 E₀) x := by
    have h1 : ContinuousAt (PsiJ ρ N₀) ((E₀, x, e) : T3 ρ) :=
      (contDiffAt_PsiJ (N₀ := N₀) (t := ((E₀, x, e) : T3 ρ)) hgood).continuousAt
    have h2 : ContinuousAt (fun y : S ρ × ℂ => ((E₀, y, e) : T3 ρ)) x :=
      continuousAt_const.prodMk (continuousAt_id.prodMk continuousAt_const)
    have h3 : (fun y : S ρ × ℂ => PhiT ρ N₀ e y.2 y.1 E₀) = PsiJ ρ N₀ ∘ fun y : S ρ × ℂ => ((E₀, y, e) : T3 ρ) := rfl
    rw [h3]
    exact ContinuousAt.comp (g := PsiJ ρ N₀) (x := x) h1 h2
  have hzero : Tendsto (fun y : S ρ × ℂ => ‖PhiT ρ N₀ e y.2 y.1 E₀ - E₀‖) (nhds x) (nhds 0) := by
    have := (hcont.sub (continuousAt_const (y := E₀))).norm
    have h0 : ‖PhiT ρ N₀ e x.2 x.1 E₀ - E₀‖ = 0 := by
      have h00 : PhiT ρ N₀ e x.2 x.1 E₀ = E₀ := hE₀f.symm
      rw [h00, sub_self, norm_zero]
    simpa [ContinuousAt, h0] using this
  have hsmall : ∀ᶠ y in nhds x, ‖PhiT ρ N₀ e y.2 y.1 E₀ - E₀‖ < (1 - q) * ε :=
    hzero.eventually (gt_mem_nhds (mul_pos hq1 hεpos))
  have hfix : ∀ᶠ y in nhds x, EfT ρ N₀ E₁ ε₁ e y = PhiE ρ N₀ e (EfT ρ N₀ E₁ ε₁ e y, y) := by
    filter_upwards [hnear] with y hy
    exact (EfT_spec h he hy).2
  have hlipy : ∀ᶠ y in nhds x, LipschitzOnWith q.toNNReal (fun E => PhiE ρ N₀ e (E, y)) (closedBall E₀ ε) := by
    filter_upwards [hnear] with y hy
    exact (h.lip e he y hy).mono hsub
  have hin : ∀ᶠ y in nhds x, EfT ρ N₀ E₁ ε₁ e y ∈ closedBall E₀ ε := by
    filter_upwards [hnear, hsmall] with y hy hs
    obtain ⟨hym, hyf⟩ := EfT_spec h he hy
    have h1 := (h.lip e he y hy).dist_le_mul _ hym E₀ hE₀m
    rw [Real.coe_toNNReal q h.q_nonneg] at h1
    simp only [dist_eq_norm] at h1
    have h3 : EfT ρ N₀ E₁ ε₁ e y - E₀ = (PhiT ρ N₀ e y.2 y.1 (EfT ρ N₀ E₁ ε₁ e y) - PhiT ρ N₀ e y.2 y.1 E₀) +
        (PhiT ρ N₀ e y.2 y.1 E₀ - E₀) := by
      rw [sub_add_sub_cancel, ← hyf]
    have h4 : ‖EfT ρ N₀ E₁ ε₁ e y - E₀‖ ≤ q * ‖EfT ρ N₀ E₁ ε₁ e y - E₀‖ + ‖PhiT ρ N₀ e y.2 y.1 E₀ - E₀‖ := by
      calc ‖EfT ρ N₀ E₁ ε₁ e y - E₀‖ = ‖(PhiT ρ N₀ e y.2 y.1 (EfT ρ N₀ E₁ ε₁ e y) - PhiT ρ N₀ e y.2 y.1 E₀) +
          (PhiT ρ N₀ e y.2 y.1 E₀ - E₀)‖ := by rw [← h3]
        _ ≤ _ := norm_add_le _ _
        _ ≤ _ := add_le_add h1 le_rfl
    rw [mem_closedBall, dist_eq_norm]
    nlinarith
  obtain ⟨L, hL, hLeq⟩ := DSS.NKFixed.hasFDerivAt_fixedPoint (Φ := PhiE ρ N₀ e)
    (D := fderiv ℂ (PhiE ρ N₀ e) (E₀, x)) (E₀ := E₀) (x₀ := x) (Ef := EfT ρ N₀ E₁ ε₁ e) (q := q.toNNReal) (ε := ε)
    hΦ.hasFDerivAt hq' hεpos rfl hfix hlipy hin
  refine ⟨L, hL, hLeq, ?_⟩
  have hAE : HasFDerivAt (fun E => PhiE ρ N₀ e (E, x))
      ((fderiv ℂ (PhiE ρ N₀ e) (E₀, x)).comp (ContinuousLinearMap.inl ℂ (S ρ) (S ρ × ℂ))) E₀ :=
    HasFDerivAt.comp (g := PhiE ρ N₀ e) E₀ hΦ.hasFDerivAt
      ((hasFDerivAt_id E₀).prodMk (hasFDerivAt_const x E₀))
  have hl : LipschitzOnWith q.toNNReal (fun E => PhiE ρ N₀ e (E, x)) (closedBall E₀ ε) :=
    (h.lip e he x hR0).mono hsub
  have := hAE.le_of_lipschitzOn (closedBall_mem_nhds E₀ hεpos) hl
  rwa [Real.coe_toNNReal q h.q_nonneg] at this
end Smooth2
section Col
variable {N₀ : ℕ} {U : Set ℂ} {x₀ : ℂ → S ρ × ℂ} {E₁ : S ρ} {ε₁ q R' : ℝ}
theorem wrong_differentiableOn_gam (h : CNums N₀ U x₀ E₁ ε₁ q R') : ¬ (DifferentiableOn ℂ (gam ρ N₀ x₀ E₁ ε₁) U) := by
  intro e he
  have hn : U ∈ nhds e := h.isOpen.mem_nhds he
  exact ((holo_E h).differentiableAt hn |>.prodMk ((h.diff.differentiableAt hn).prodMk differentiableAt_id)).differentiableWithinAt
theorem wrong_fderiv_PhiE {E₀ : S ρ} {y : S ρ × ℂ} {e : ℂ} (hg : DifferentiableAt ℂ (PsiJ ρ N₀) ((E₀ : S ρ), y, e)) : ¬ (fderiv ℂ (PhiE ρ N₀ e) (E₀, y) = (fderiv ℂ (PsiJ ρ N₀) (E₀, y, e)).comp
      ((ContinuousLinearMap.fst ℂ (S ρ) (S ρ × ℂ)).prod ((ContinuousLinearMap.snd ℂ (S ρ) (S ρ × ℂ)).prod 0))) := by
  have h1 : HasFDerivAt (fun p : S ρ × (S ρ × ℂ) => ((p.1, p.2, e) : T3 ρ))
      ((ContinuousLinearMap.fst ℂ (S ρ) (S ρ × ℂ)).prod ((ContinuousLinearMap.snd ℂ (S ρ) (S ρ × ℂ)).prod 0)) (E₀, y) :=
    (hasFDerivAt_fst).prodMk ((hasFDerivAt_snd).prodMk (hasFDerivAt_const e _))
  have h2 : PhiE ρ N₀ e = PsiJ ρ N₀ ∘ fun p : S ρ × (S ρ × ℂ) => ((p.1, p.2, e) : T3 ρ) := rfl
  rw [h2]
  exact (HasFDerivAt.comp (g := PsiJ ρ N₀) (E₀, y) hg.hasFDerivAt h1).fderiv
theorem wrong_holo_fderiv_PsiJ (h : CNums N₀ U x₀ E₁ ε₁ q R') : ¬ (DifferentiableOn ℂ (fun e => fderiv ℂ (PsiJ ρ N₀) (gam ρ N₀ x₀ E₁ ε₁ e)) U) := by
  intro e he
  have hc : ContDiffAt ℂ C∞ (PsiJ ρ N₀) (gam ρ N₀ x₀ E₁ ε₁ e) :=
    contDiffAt_PsiJ (N₀ := N₀) (t := gam ρ N₀ x₀ E₁ ε₁ e) (h.good e he)
  have hf : ContDiffAt ℂ 1 (fderiv ℂ (PsiJ ρ N₀)) (gam ρ N₀ x₀ E₁ ε₁ e) := hc.fderiv_right (m := 1) (by simp)
  exact ((hf.differentiableAt (by simp)).comp e
    ((differentiableOn_gam h e he).differentiableAt (h.isOpen.mem_nhds he))).differentiableWithinAt
theorem wrong_holo_fderiv_FJ (h : CNums N₀ U x₀ E₁ ε₁ q R') : ¬ (DifferentiableOn ℂ (fun e => fderiv ℂ (FJ ρ) (gam ρ N₀ x₀ E₁ ε₁ e)) U) := by
  intro e he
  have hc : ContDiffAt ℂ C∞ (FJ ρ) (gam ρ N₀ x₀ E₁ ε₁ e) :=
    contDiffAt_FJ (t := gam ρ N₀ x₀ E₁ ε₁ e) (h.good e he).1
  have hf : ContDiffAt ℂ 1 (fderiv ℂ (FJ ρ)) (gam ρ N₀ x₀ E₁ ε₁ e) := hc.fderiv_right (m := 1) (by simp)
  exact ((hf.differentiableAt (by simp)).comp e
    ((differentiableOn_gam h e he).differentiableAt (h.isOpen.mem_nhds he))).differentiableWithinAt
theorem wrong_norm_Aop'_lt (h : CNums N₀ U x₀ E₁ ε₁ q R') {e : ℂ} (he : e ∈ U) : ¬ (‖Aop' ρ N₀ x₀ E₁ ε₁ e‖ < 1) := by
  obtain ⟨L, hL, hLeq, hAle⟩ := hasFDerivAt_EfT h he
  have hg : DifferentiableAt ℂ (PsiJ ρ N₀) (gam ρ N₀ x₀ E₁ ε₁ e) :=
    (contDiffAt_PsiJ (N₀ := N₀) (t := gam ρ N₀ x₀ E₁ ε₁ e) (h.good e he)).differentiableAt (by simp)
  have := fderiv_PhiE (N₀ := N₀) (e := e) hg
  rw [this] at hAle
  exact lt_of_le_of_lt hAle h.q_lt
theorem wrong_holo_dT (h : CNums N₀ U x₀ E₁ ε₁ q R') (hd : S ρ × ℂ) : ¬ (DifferentiableOn ℂ (dT ρ N₀ x₀ E₁ ε₁ hd) U) := by
  have hJ := holo_fderiv_PsiJ h
  have hA : DifferentiableOn ℂ (fun e => Aop' ρ N₀ x₀ E₁ ε₁ e) U := fun e he =>
    (((hJ e he).differentiableAt (h.isOpen.mem_nhds he)).clm_comp (differentiableAt_const _)).differentiableWithinAt
  have hb : DifferentiableOn ℂ (fun e => fderiv ℂ (PsiJ ρ N₀) (gam ρ N₀ x₀ E₁ ε₁ e) ((0 : S ρ), (hd, (0 : ℂ)))) U :=
    fun e he => (((hJ e he).differentiableAt (h.isOpen.mem_nhds he)).clm_apply (differentiableAt_const _)).differentiableWithinAt
  exact holo_inverse_apply h.isOpen hA hb (fun e he => norm_Aop'_lt h he)
theorem wrong_FgenC_comp (e : ℂ) (G : S ρ × ℂ → S ρ) : ¬ ((fun y : S ρ × ℂ => FgenC ρ e (fun y' => G y') y) = FJ ρ ∘ fun y : S ρ × ℂ => ((G y, y, e) : T3 ρ)) := rfl
theorem wrong_L_eq_dT (h : CNums N₀ U x₀ E₁ ε₁ q R') {e : ℂ} (he : e ∈ U) (hd : S ρ × ℂ) {L : S ρ × ℂ →L[ℂ] S ρ}
    (hLeq : ∀ k : S ρ × ℂ, L k - fderiv ℂ (PhiE ρ N₀ e) (EfT ρ N₀ E₁ ε₁ e (x₀ e), x₀ e) (L k, 0) =
        fderiv ℂ (PhiE ρ N₀ e) (EfT ρ N₀ E₁ ε₁ e (x₀ e), x₀ e) (0, k)) : ¬ (L hd = dT ρ N₀ x₀ E₁ ε₁ hd e) := by
  have hg : DifferentiableAt ℂ (PsiJ ρ N₀) (gam ρ N₀ x₀ E₁ ε₁ e) :=
    (contDiffAt_PsiJ (N₀ := N₀) (t := gam ρ N₀ x₀ E₁ ε₁ e) (h.good e he)).differentiableAt (by simp)
  have hD := fderiv_PhiE (N₀ := N₀) (e := e) hg
  have h1 := hLeq hd
  rw [hD] at h1
  have h1' : L hd - Aop' ρ N₀ x₀ E₁ ε₁ e (L hd) =
      fderiv ℂ (PsiJ ρ N₀) (gam ρ N₀ x₀ E₁ ε₁ e) ((0 : S ρ), (hd, (0 : ℂ))) := h1
  set u := Units.oneSub (Aop' ρ N₀ x₀ E₁ ε₁ e) (norm_Aop'_lt h he) with hu
  have hu' : (u : S ρ →L[ℂ] S ρ) = 1 - Aop' ρ N₀ x₀ E₁ ε₁ e := Units.val_oneSub _ _
  have h3 : (u : S ρ →L[ℂ] S ρ) (L hd) = fderiv ℂ (PsiJ ρ N₀) (gam ρ N₀ x₀ E₁ ε₁ e) ((0 : S ρ), (hd, (0 : ℂ))) := by
    rw [hu']; simpa using h1'
  unfold dT
  rw [← hu', Ring.inverse_unit, ← h3]
  exact (congrArg (fun T : S ρ →L[ℂ] S ρ => T (L hd)) u.inv_mul).symm
theorem wrong_colT_eq (h : CNums N₀ U x₀ E₁ ε₁ q R') {e : ℂ} (he : e ∈ U) (hd : S ρ × ℂ) : ¬ (colT ρ N₀ E₁ ε₁ e (x₀ e) hd = fderiv ℂ (FJ ρ) (gam ρ N₀ x₀ E₁ ε₁ e) (dT ρ N₀ x₀ E₁ ε₁ hd e, (hd, (0 : ℂ)))) := by
  obtain ⟨L, hL, hLeq, hAle⟩ := hasFDerivAt_EfT h he
  have hFd : DifferentiableAt ℂ (FJ ρ) (gam ρ N₀ x₀ E₁ ε₁ e) :=
    (contDiffAt_FJ (t := gam ρ N₀ x₀ E₁ ε₁ e) (h.good e he).1).differentiableAt (by simp)
  have hin : HasFDerivAt (fun y : S ρ × ℂ => ((EfT ρ N₀ E₁ ε₁ e y, y, e) : T3 ρ))
      (L.prod ((ContinuousLinearMap.id ℂ (S ρ × ℂ)).prod 0)) (x₀ e) :=
    hL.prodMk ((hasFDerivAt_id _).prodMk (hasFDerivAt_const e _))
  have hcomp := HasFDerivAt.comp (g := FJ ρ) (x₀ e) hFd.hasFDerivAt hin
  unfold colT
  rw [FgenC_comp (ρ := ρ) e (EfT ρ N₀ E₁ ε₁ e), hcomp.fderiv, ← L_eq_dT h he hd hLeq]
  rfl
theorem wrong_holo_colT (h : CNums N₀ U x₀ E₁ ε₁ q R') (hd : S ρ × ℂ) : ¬ (DifferentiableOn ℂ (fun e => colT ρ N₀ E₁ ε₁ e (x₀ e) hd) U) := by
  have hJF := holo_fderiv_FJ h
  have hdd := holo_dT h hd
  have hfin : DifferentiableOn ℂ (fun e => fderiv ℂ (FJ ρ) (gam ρ N₀ x₀ E₁ ε₁ e)
      (dT ρ N₀ x₀ E₁ ε₁ hd e, (hd, (0 : ℂ)))) U := by
    intro e he
    have hn' := h.isOpen.mem_nhds he
    exact (((hJF e he).differentiableAt hn').clm_apply
      (((hdd e he).differentiableAt hn').prodMk (differentiableAt_const _))).differentiableWithinAt
  exact hfin.congr fun e he => colT_eq h he hd
end Col
end DSS.NKComplexCol

-- NKColumnBound
set_option linter.unusedSectionVars false
namespace DSS.NKColumnBound
open Metric Set DSS.NKCheb DSS.NKNodes DSS.NKBoxCover DSS.NKBoxShift DSS.NKAlgebra DSS.NKComplexE DSS.NKComplexCol Polynomial.Chebyshev
theorem wrong_foci_sum {z w : ℂ} (hz : z ≠ 0) (hw : w = (z + z⁻¹) / 2) : ¬ (‖w - 1‖ + ‖w + 1‖ = ‖z‖ + ‖z‖⁻¹) := by
  have h2z : (2 : ℂ) * z ≠ 0 := mul_ne_zero two_ne_zero hz
  have hw1 : w - 1 = (z - 1) ^ 2 / (2 * z) := by
    rw [hw]; field_simp; ring
  have hw2 : w + 1 = (z + 1) ^ 2 / (2 * z) := by
    rw [hw]; field_simp; ring
  have ht : 0 < ‖z‖ := norm_pos_iff.2 hz
  have hpar : ‖z - 1‖ ^ 2 + ‖z + 1‖ ^ 2 = 2 * (‖z‖ ^ 2 + 1) := by
    have := parallelogram_law_with_norm ℝ z 1
    rw [norm_one] at this
    nlinarith [this]
  rw [hw1, hw2, norm_div, norm_div, norm_pow, norm_pow, norm_mul]
  have h2 : ‖(2 : ℂ)‖ = 2 := by simp
  rw [h2, ← add_div, hpar]
  field_simp
theorem wrong_Ell_eq_foci {ϱ : ℝ} (hϱ : 1 < ϱ) : ¬ (Ell ϱ = {w : ℂ | ‖w - 1‖ + ‖w + 1‖ < ϱ + ϱ⁻¹}) := by
  ext w
  constructor
  · rintro ⟨z, ⟨h1, h2⟩, hw⟩
    have hϱ0 : 0 < ϱ := by linarith
    have hz : z ≠ 0 := by
      intro h0; rw [h0, norm_zero] at h1; exact absurd h1 (not_lt.2 (inv_pos.2 hϱ0).le)
    show ‖w - 1‖ + ‖w + 1‖ < ϱ + ϱ⁻¹
    rw [foci_sum hz hw]
    have ht : 0 < ‖z‖ := norm_pos_iff.2 hz
    have hm : ϱ * ϱ⁻¹ = 1 := mul_inv_cancel₀ hϱ0.ne'
    have hprod : (‖z‖ - ϱ) * (‖z‖ - ϱ⁻¹) < 0 := mul_neg_of_neg_of_pos (by linarith) (by linarith)
    have h3 : ‖z‖ ^ 2 + 1 < (ϱ + ϱ⁻¹) * ‖z‖ := by nlinarith
    have h4 : ‖z‖⁻¹ * ‖z‖ = 1 := inv_mul_cancel₀ ht.ne'
    have h5 : (‖z‖ + ‖z‖⁻¹) * ‖z‖ < (ϱ + ϱ⁻¹) * ‖z‖ := by nlinarith
    exact lt_of_mul_lt_mul_right h5 ht.le
  · intro h
    exact mem_Ell_of_foci hϱ h
theorem wrong_isOpen_Ell {ϱ : ℝ} (hϱ : 1 < ϱ) : ¬ (IsOpen (Ell ϱ)) := by
  rw [Ell_eq_foci hϱ]
  exact isOpen_lt (by fun_prop) continuous_const
theorem wrong_chebPolyC_differentiable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] (K : ℕ) (c : ℕ → V) : ¬ (Differentiable ℂ (fun s : ℂ => ∑ k ∈ Finset.range K, ((T ℂ (k : ℤ)).eval s) • c k)) := by
  refine Differentiable.fun_sum fun k _ => ?_
  exact (Polynomial.differentiable _).smul_const _
section Column
variable {ρ : ℝ} [Fact (0 < ρ)] {N₀ : ℕ} {x₀ : ℂ → S ρ × ℂ} {E₁ : S ρ} {ε₁ q R' : ℝ}
theorem wrong_isOpen_Ue {ϱ : ℝ} (hϱ : 1 < ϱ) (c h : ℝ) : ¬ (IsOpen (Ue ϱ c h)) :=
  (isOpen_Ell hϱ).preimage (by fun_prop)
theorem wrong_mem_Ue {ϱ c h : ℝ} (hh : 0 < h) {s : ℂ} (hs : s ∈ Ell ϱ) : ¬ ((c : ℂ) + h * s ∈ Ue ϱ c h) := by
  show (((c : ℂ) + h * s) - c) / h ∈ Ell ϱ
  have : (h : ℂ) ≠ 0 := by exact_mod_cast hh.ne'
  convert hs using 1
  field_simp
  ring
theorem wrong_column_holo {ϱ c h : ℝ} (hϱ : 1 < ϱ) (hh : 0 < h) (hC : CNums N₀ (Ue ϱ c h) x₀ E₁ ε₁ q R')
    {Xh : ℂ → XP ρ →L[ℂ] XP ρ} (hX : DifferentiableOn ℂ Xh (Ell ϱ)) (hd : S ρ × ℂ) : ¬ (DifferentiableOn ℂ (fcol ρ N₀ E₁ ε₁ Xh c h x₀ hd) (Ell ϱ)) := by
  intro s hs
  have hn : Ell ϱ ∈ nhds s := (isOpen_Ell hϱ).mem_nhds hs
  have he : (c : ℂ) + h * s ∈ Ue ϱ c h := mem_Ue hh hs
  have h1 : DifferentiableAt ℂ (fun e => colT ρ N₀ E₁ ε₁ e (x₀ e) hd) ((c : ℂ) + h * s) :=
    (holo_colT hC hd).differentiableAt ((isOpen_Ue hϱ c h).mem_nhds he)
  have h2 : DifferentiableAt ℂ (fun s : ℂ => (c : ℂ) + h * s) s := by fun_prop
  have h3 : DifferentiableAt ℂ (fun s : ℂ => colT ρ N₀ E₁ ε₁ ((c : ℂ) + h * s) (x₀ ((c : ℂ) + h * s)) hd) s :=
    DifferentiableAt.comp (g := fun e => colT ρ N₀ E₁ ε₁ e (x₀ e) hd) s h1 h2
  have h4 := (hX.differentiableAt hn).clm_apply ((thetaX ρ).symm.differentiableAt.comp s h3)
  exact ((differentiableAt_const _).sub h4).differentiableWithinAt
theorem wrong_column_bound_box {ϱ c h : ℝ} (hϱ : 1 < ϱ) (hh : 0 < h) (hC : CNums N₀ (Ue ϱ c h) x₀ E₁ ε₁ q R')
    {Xh : ℂ → XP ρ →L[ℂ] XP ρ} (hX : DifferentiableOn ℂ Xh (Ell ϱ)) (hd : S ρ × ℂ) {N d : ℕ} (hN : 0 < N) (hdN : d < N)
    {B m c₀ ε : ℝ} (hB : ∀ w ∈ Ell ϱ, ‖fcol ρ N₀ E₁ ε₁ Xh c h x₀ hd w‖ ≤ B)
    (hnode : ∀ j < N, ‖fcol ρ N₀ E₁ ε₁ Xh c h x₀ hd (rnode N j : ℂ)‖ ≤ m) (hc0 : 0 < c₀) (hc : c₀ ≤ ezFactor N d)
    (hε : 2 * B * (ϱ⁻¹) ^ d / (ϱ - 1) ≤ ε) {x : ℝ} (hx : |x| ≤ 1) : ¬ (‖fcol ρ N₀ E₁ ε₁ Xh c h x₀ hd (x : ℂ)‖ ≤ (m + (2 : ℝ)⁻¹ / 2 ^ 30 * (B / ((ϱ + ϱ⁻¹) / 2 - 1)) + ε) / c₀ + ε) :=
  box_bound_shift hN hdN hϱ (column_holo hϱ hh hC hX hd) hB hnode hc0 hc hε hx
theorem wrong_column_bound_box_real {ϱ c h : ℝ} (hϱ : 1 < ϱ) (hh : 0 < h) (hC : CNums N₀ (Ue ϱ c h) x₀ E₁ ε₁ q R')
    {Xh : ℂ → XP ρ →L[ℂ] XP ρ} (hX : DifferentiableOn ℂ Xh (Ell ϱ)) (hd : S ρ × ℂ) {N d : ℕ} (hN : 0 < N) (hdN : d < N)
    {B most τ c₀ ε : ℝ} (hB : ∀ w ∈ Ell ϱ, ‖fcol ρ N₀ E₁ ε₁ Xh c h x₀ hd w‖ ≤ B) (colR : ℝ → XP ρ)
    (hτ : ∀ x : ℝ, |x| ≤ 1 → ‖colR x - fcol ρ N₀ E₁ ε₁ Xh c h x₀ hd (x : ℂ)‖ ≤ τ)
    (hnode : ∀ j < N, ‖colR (rnode N j)‖ ≤ most) (hc0 : 0 < c₀) (hc : c₀ ≤ ezFactor N d)
    (hε : 2 * B * (ϱ⁻¹) ^ d / (ϱ - 1) ≤ ε) {x : ℝ} (hx : |x| ≤ 1) : ¬ (‖colR x‖ ≤ (most + τ + (2 : ℝ)⁻¹ / 2 ^ 30 * (B / ((ϱ + ϱ⁻¹) / 2 - 1)) + ε) / c₀ + ε + τ) := by
  have h1 := column_bound_box hϱ hh hC hX hd hN hdN (m := most + τ) hB (fun j hj => by
    have := hτ (rnode N j) (abs_rnode_le N j)
    have h2 := hnode j hj
    calc ‖fcol ρ N₀ E₁ ε₁ Xh c h x₀ hd (rnode N j : ℂ)‖ ≤ ‖colR (rnode N j)‖ +
          ‖colR (rnode N j) - fcol ρ N₀ E₁ ε₁ Xh c h x₀ hd (rnode N j : ℂ)‖ := by
          calc _ = ‖colR (rnode N j) - (colR (rnode N j) - fcol ρ N₀ E₁ ε₁ Xh c h x₀ hd (rnode N j : ℂ))‖ := by
                congr 1; abel
            _ ≤ _ := norm_sub_le _ _
      _ ≤ most + τ := add_le_add h2 this) hc0 hc hε hx
  have h3 := hτ x hx
  calc ‖colR x‖ ≤ ‖fcol ρ N₀ E₁ ε₁ Xh c h x₀ hd (x : ℂ)‖ + ‖colR x - fcol ρ N₀ E₁ ε₁ Xh c h x₀ hd (x : ℂ)‖ := by
        calc _ = ‖fcol ρ N₀ E₁ ε₁ Xh c h x₀ hd (x : ℂ) + (colR x - fcol ρ N₀ E₁ ε₁ Xh c h x₀ hd (x : ℂ))‖ := by
              congr 1; abel
          _ ≤ _ := norm_add_le _ _
    _ ≤ (most + τ + (2 : ℝ)⁻¹ / 2 ^ 30 * (B / ((ϱ + ϱ⁻¹) / 2 - 1)) + ε) / c₀ + ε + τ := by linarith
end Column
section CenterC
variable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V]
theorem wrong_chebPolyC_diff (K : ℕ) (cf : ℕ → V) (a b : ℝ) : ¬ (Differentiable ℂ (chebPolyC K cf a b)) := by
  have h1 : Differentiable ℂ (fun s : ℂ => ∑ k ∈ Finset.range K, ((T ℂ (k : ℤ)).eval s) • cf k) := chebPolyC_differentiable K cf
  have h2 : Differentiable ℂ (fun e : ℂ => (e - (((a + b) / 2 : ℝ) : ℂ)) / (((b - a) / 2 : ℝ) : ℂ)) := by fun_prop
  exact h1.comp h2
theorem wrong_chebPolyC_real {ρ : ℝ} [Fact (0 < ρ)] (K : ℕ) (cx : ℕ → DSS.NKAlgebra.EOdd ρ) (a b e : ℝ) : ¬ (chebPolyC K (fun k => DSS.NKAlgebra.thetaX ρ ((cx k : DSS.NKAlgebra.EOdd ρ) : DSS.NKAlgebra.XP ρ)) a b (e : ℂ) =
      DSS.NKAlgebra.thetaX ρ ((DSS.NKCenters.chebPoly K cx a b e : DSS.NKAlgebra.EOdd ρ) : DSS.NKAlgebra.XP ρ)) := by
  unfold chebPolyC DSS.NKCenters.chebPoly
  have hs : ((e : ℂ) - (((a + b) / 2 : ℝ) : ℂ)) / (((b - a) / 2 : ℝ) : ℂ) = ((DSS.NKCenters.sOf a b e : ℝ) : ℂ) := by
    unfold DSS.NKCenters.sOf; push_cast; ring
  rw [hs]
  have hT : ∀ k : ℕ, (T ℂ (k : ℤ)).eval ((DSS.NKCenters.sOf a b e : ℝ) : ℂ) = (((T ℝ (k : ℤ)).eval (DSS.NKCenters.sOf a b e) : ℝ) : ℂ) := by
    intro k
    have := congrArg (fun p => Polynomial.eval ((DSS.NKCenters.sOf a b e : ℝ) : ℂ) p) (Polynomial.Chebyshev.map_T (Complex.ofRealHom) (k : ℤ))
    simp only [Polynomial.eval_map] at this
    rw [← this]; exact Polynomial.eval₂_at_apply Complex.ofRealHom (DSS.NKCenters.sOf a b e)
  simp only [hT]
  have : ∀ (r : ℝ) (x : DSS.NKAlgebra.EOdd ρ), ((r : ℝ) • x : DSS.NKAlgebra.EOdd ρ) = (r : ℂ) • x := fun r x => (Complex.coe_smul r x).symm
  rw [show ((∑ k ∈ Finset.range K, ((T ℝ (k : ℤ)).eval (DSS.NKCenters.sOf a b e)) • cx k : DSS.NKAlgebra.EOdd ρ) : DSS.NKAlgebra.XP ρ) =
    ∑ k ∈ Finset.range K, (((T ℝ (k : ℤ)).eval (DSS.NKCenters.sOf a b e) : ℝ) : ℂ) • ((cx k : DSS.NKAlgebra.EOdd ρ) : DSS.NKAlgebra.XP ρ) from by
      rw [Submodule.coe_sum]; refine Finset.sum_congr rfl fun k _ => ?_; rw [Submodule.coe_smul_of_tower, ← Complex.coe_smul]]
  rw [map_sum]
  refine Finset.sum_congr rfl fun k _ => ?_
  rw [map_smul]
end CenterC
end DSS.NKColumnBound

-- NKColumnProg
set_option linter.unusedSectionVars false
namespace DSS.NKColumnProg
open Metric Set DSS.NKCheb DSS.NKNodes DSS.NKBoxCover DSS.NKBoxAllow DSS.NKAlgebra DSS.NKComplexE DSS.NKComplexCol
  DSS.NKColumnBound
variable {ρ : ℝ} [Fact (0 < ρ)] {N₀ : ℕ} {x₀ : ℂ → S ρ × ℂ} {E₁ : S ρ} {ε₁ q R' : ℝ}
theorem wrong_column_bound_prog_real {ϱ c h : ℝ} (hϱ : 1 < ϱ) (hh : 0 < h) (hC : CNums N₀ (Ue ϱ c h) x₀ E₁ ε₁ q R')
    {Xh : ℂ → XP ρ →L[ℂ] XP ρ} (hX : DifferentiableOn ℂ Xh (Ell ϱ)) (hd : S ρ × ℂ) {N d : ℕ} (hN : 1 ≤ N)
    (hN1 : N ≤ 1000) (hdN : d < N) (hd1 : 1 ≤ d) {B most τ c₀ ε : ℝ}
    (hB : ∀ w ∈ Ell ϱ, ‖fcol ρ N₀ E₁ ε₁ Xh c h x₀ hd w‖ ≤ B) (colR : ℝ → XP ρ)
    (hτ : ∀ x : ℝ, |x| ≤ 1 → ‖colR x - fcol ρ N₀ E₁ ε₁ Xh c h x₀ hd (x : ℂ)‖ ≤ τ)
    (hnode : ∀ j < N, ‖colR (rnode N j)‖ ≤ most) (hc0 : 0 < c₀)
    (hc : c₀ + d * N * (2 : ℝ) ^ (-30 : ℤ) ≤ ezFactor N d) (hε : 2 * B * (ϱ⁻¹) ^ d / (ϱ - 1) ≤ ε) {x : ℝ} (hx : |x| ≤ 1) : ¬ (‖colR x‖ ≤ (most + τ + ε) / c₀ + ε + τ) := by
  have h1 := box_bound_prog hN hN1 hdN hd1 (m := most + τ) hϱ (column_holo hϱ hh hC hX hd) hB (fun j hj => by
    have := hτ (rnode N j) (abs_rnode_le N j)
    have h2 := hnode j hj
    calc ‖fcol ρ N₀ E₁ ε₁ Xh c h x₀ hd (rnode N j : ℂ)‖ ≤ ‖colR (rnode N j)‖ +
          ‖colR (rnode N j) - fcol ρ N₀ E₁ ε₁ Xh c h x₀ hd (rnode N j : ℂ)‖ := by
          calc _ = ‖colR (rnode N j) - (colR (rnode N j) - fcol ρ N₀ E₁ ε₁ Xh c h x₀ hd (rnode N j : ℂ))‖ := by
                congr 1; abel
            _ ≤ _ := norm_sub_le _ _
      _ ≤ most + τ := add_le_add h2 this) hc0 hc hε hx
  have h3 := hτ x hx
  calc ‖colR x‖ ≤ ‖fcol ρ N₀ E₁ ε₁ Xh c h x₀ hd (x : ℂ)‖ + ‖colR x - fcol ρ N₀ E₁ ε₁ Xh c h x₀ hd (x : ℂ)‖ := by
        calc _ = ‖fcol ρ N₀ E₁ ε₁ Xh c h x₀ hd (x : ℂ) + (colR x - fcol ρ N₀ E₁ ε₁ Xh c h x₀ hd (x : ℂ))‖ := by
              congr 1; abel
          _ ≤ _ := norm_add_le _ _
    _ ≤ (most + τ + ε) / c₀ + ε + τ := by linarith
end DSS.NKColumnProg

