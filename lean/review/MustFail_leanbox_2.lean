import DSS.NKBoxLocal
import DSS.NKBoxCover
import DSS.NKBoxShift
import DSS.NKHoloFix
import DSS.NKComplexE
import DSS.NKComplexCol
import DSS.NKColumnBound

/-!
#1329 (leanbox, proof/FORMAL.md rows 76 to 78): for every theorem of `DSS/NKBoxShift.lean`, `DSS/NKHoloFix.lean`, `DSS/NKComplexE.lean`, a copy `wrong_<name>` whose
conclusion `P` is replaced by `¬ P`, under the proof script of the true theorem. This file must NOT compile.
From `lean/`:

    lake env lean review/MustFail_leanbox_2.lean     -- exit 1, with 35 errors

Made by `review/make_mustfail_leanbox.py` from the sources.
-/

-- NKBoxShift
set_option linter.unusedSectionVars false
namespace DSS.NKBoxShift
open Metric Set DSS.NKCheb DSS.NKNodes DSS.NKBoxCover DSS.NKBoxArith
theorem wrong_mem_Ell_of_foci {ϱ : ℝ} (hϱ : 1 < ϱ) {w : ℂ} (h : ‖w - 1‖ + ‖w + 1‖ < ϱ + ϱ⁻¹) : ¬ (w ∈ Ell ϱ) := by
  obtain ⟨u, hu⟩ : ∃ u : ℂ, u ^ 2 = w ^ 2 - 1 := IsAlgClosed.exists_pow_nat_eq (w ^ 2 - 1) (two_pos : 0 < 2)
  set z : ℂ := w + u with hz
  have hzz : z * (w - u) = 1 := by
    have : z * (w - u) = w ^ 2 - u ^ 2 := by rw [hz]; ring
    rw [this, hu]; ring
  have hz0 : z ≠ 0 := by
    intro h0; rw [h0, zero_mul] at hzz; exact zero_ne_one hzz
  have hinv : z⁻¹ = w - u := by
    rw [inv_eq_of_mul_eq_one_right hzz]
  have hw : w = (z + z⁻¹) / 2 := by rw [hinv, hz]; ring
  have hq : z ^ 2 + 1 = 2 * w * z := by rw [hz]; linear_combination hu
  have h2z : (2 : ℂ) * z ≠ 0 := mul_ne_zero two_ne_zero hz0
  have hw1 : w - 1 = (z - 1) ^ 2 / (2 * z) := by
    rw [eq_div_iff h2z]; linear_combination (-1 : ℂ) * hq
  have hw2 : w + 1 = (z + 1) ^ 2 / (2 * z) := by
    rw [eq_div_iff h2z]; linear_combination (-1 : ℂ) * hq
  have ht : 0 < ‖z‖ := norm_pos_iff.2 hz0
  have hpar : ‖z - 1‖ ^ 2 + ‖z + 1‖ ^ 2 = 2 * (‖z‖ ^ 2 + 1) := by
    have := parallelogram_law_with_norm ℝ z 1
    rw [norm_one] at this
    have e1 : ‖z + 1‖ ^ 2 = ‖z + 1‖ * ‖z + 1‖ := sq _
    nlinarith [this]
  have hsum : ‖w - 1‖ + ‖w + 1‖ = ‖z‖ + ‖z‖⁻¹ := by
    rw [hw1, hw2, norm_div, norm_div, norm_pow, norm_pow, norm_mul]
    have h2 : ‖(2 : ℂ)‖ = 2 := by simp
    rw [h2, ← add_div, hpar]
    field_simp
  rw [hsum] at h
  have h1 : ‖z‖ ^ 2 + 1 < (ϱ + ϱ⁻¹) * ‖z‖ := by
    have := mul_lt_mul_of_pos_right h ht
    rw [add_mul, inv_mul_cancel₀ ht.ne'] at this
    nlinarith [this]
  have hϱ0 : 0 < ϱ := by linarith
  have hϱi : ϱ⁻¹ < ϱ := by
    have : ϱ⁻¹ < 1 := inv_lt_one_of_one_lt₀ hϱ
    linarith
  have hprod : (‖z‖ - ϱ) * (‖z‖ - ϱ⁻¹) < 0 := by
    have : ϱ * ϱ⁻¹ = 1 := mul_inv_cancel₀ hϱ0.ne'
    nlinarith
  refine ⟨z, ?_, hw⟩
  rcases mul_neg_iff.1 hprod with ⟨ha, hb⟩ | ⟨ha, hb⟩
  · linarith
  · exact ⟨by linarith, by linarith⟩
theorem wrong_closedBall_subset_Ell {ϱ : ℝ} (hϱ : 1 < ϱ) {x : ℝ} (hx : |x| ≤ 1) {t : ℝ} (ht : t < (ϱ + ϱ⁻¹) / 2 - 1) : ¬ (closedBall (x : ℂ) t ⊆ Ell ϱ) := by
  intro w hw
  apply mem_Ell_of_foci hϱ
  have hw' : ‖w - (x : ℂ)‖ ≤ t := by simpa [dist_eq_norm] using mem_closedBall.1 hw
  have h1 : ‖w - 1‖ ≤ t + ‖(x : ℂ) - 1‖ := by
    calc ‖w - 1‖ = ‖(w - (x : ℂ)) + ((x : ℂ) - 1)‖ := by congr 1; ring
      _ ≤ _ := (norm_add_le _ _).trans (add_le_add_left hw' _)
  have h2 : ‖w + 1‖ ≤ t + ‖(x : ℂ) + 1‖ := by
    calc ‖w + 1‖ = ‖(w - (x : ℂ)) + ((x : ℂ) + 1)‖ := by congr 1; ring
      _ ≤ _ := (norm_add_le _ _).trans (add_le_add_left hw' _)
  have e1 : ‖(x : ℂ) - 1‖ = 1 - x := by
    rw [← Complex.ofReal_one, ← Complex.ofReal_sub, Complex.norm_real, Real.norm_eq_abs,
      abs_of_nonpos (by linarith [(abs_le.1 hx).2])]; ring
  have e2 : ‖(x : ℂ) + 1‖ = x + 1 := by
    rw [← Complex.ofReal_one, ← Complex.ofReal_add, Complex.norm_real, Real.norm_eq_abs,
      abs_of_nonneg (by linarith [(abs_le.1 hx).1])]
  rw [e1] at h1
  rw [e2] at h2
  linarith
section Cauchy
variable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V]
theorem wrong_norm_deriv_ell {f : ℂ → V} {ϱ B : ℝ} (hϱ : 1 < ϱ) (hf : DifferentiableOn ℂ f (Ell ϱ))
    (hB : ∀ w ∈ Ell ϱ, ‖f w‖ ≤ B) {x : ℝ} (hx : |x| ≤ 1) {t : ℝ} (ht0 : 0 < t) (ht : t < (ϱ + ϱ⁻¹) / 2 - 1) : ¬ (‖deriv f (x : ℂ)‖ ≤ B / t) := by
  have hsub : closedBall (x : ℂ) t ⊆ Ell ϱ := closedBall_subset_Ell hϱ hx ht
  refine Complex.norm_deriv_le_of_forall_mem_sphere_norm_le ht0 ?_ (fun z hz => hB z (hsub (sphere_subset_closedBall hz)))
  exact (hf.mono (by rw [closure_ball _ ht0.ne']; exact hsub)).diffContOnCl
variable [CompleteSpace V]
theorem wrong_a_sub_one_pos {ϱ : ℝ} (hϱ : 1 < ϱ) : ¬ (0 < (ϱ + ϱ⁻¹) / 2 - 1) := by
  have hϱ0 : 0 < ϱ := by linarith
  have : ϱ * ϱ⁻¹ = 1 := mul_inv_cancel₀ hϱ0.ne'
  have h2 : 0 < (ϱ - 1) ^ 2 := by nlinarith
  have h3 : 0 < ϱ⁻¹ := inv_pos.2 hϱ0
  nlinarith
theorem wrong_cauchy_shift {f : ℂ → V} {ϱ B : ℝ} (hϱ : 1 < ϱ) (hf : DifferentiableOn ℂ f (Ell ϱ))
    (hB : ∀ w ∈ Ell ϱ, ‖f w‖ ≤ B) {x x' : ℝ} (hx : |x| ≤ 1) (hx' : |x'| ≤ 1) : ¬ (‖f (x : ℂ) - f (x' : ℂ)‖ ≤ B / ((ϱ + ϱ⁻¹) / 2 - 1) * |x - x'|) := by
  set a1 := (ϱ + ϱ⁻¹) / 2 - 1 with ha1
  have ha1p : 0 < a1 := a_sub_one_pos hϱ
  have key : ∀ t, 0 < t → t < a1 → ‖f (x : ℂ) - f (x' : ℂ)‖ ≤ B / t * |x - x'| := by
    intro t ht0 ht
    have hder : ∀ y ∈ Icc (-1 : ℝ) 1, HasDerivWithinAt (fun u : ℝ => f (u : ℂ)) (deriv f (y : ℂ)) (Icc (-1 : ℝ) 1) y := by
      intro y hy
      have hy1 : |y| ≤ 1 := abs_le.2 ⟨hy.1, hy.2⟩
      have hsub := closedBall_subset_Ell hϱ hy1 ht
      have hnhds : Ell ϱ ∈ nhds (y : ℂ) := Filter.mem_of_superset (closedBall_mem_nhds _ ht0) hsub
      have hh : HasDerivAt (fun u : ℝ => (u : ℂ)) 1 y := Complex.ofRealCLM.hasDerivAt
      have h2 := (hf.differentiableAt hnhds).hasDerivAt.scomp y hh
      rw [one_smul] at h2
      exact h2.hasDerivWithinAt
    have hbd : ∀ y ∈ Icc (-1 : ℝ) 1, ‖deriv f (y : ℂ)‖ ≤ B / t := fun y hy =>
      norm_deriv_ell hϱ hf hB (abs_le.2 ⟨hy.1, hy.2⟩) ht0 ht
    have := Convex.norm_image_sub_le_of_norm_hasDerivWithin_le hder hbd (convex_Icc (-1 : ℝ) 1)
      (show x' ∈ Icc (-1 : ℝ) 1 from ⟨(abs_le.1 hx').1, (abs_le.1 hx').2⟩)
      (show x ∈ Icc (-1 : ℝ) 1 from ⟨(abs_le.1 hx).1, (abs_le.1 hx).2⟩)
    simpa [Real.norm_eq_abs] using this
  have hlim : Filter.Tendsto (fun t : ℝ => B / t * |x - x'|) (nhdsWithin a1 (Iio a1)) (nhds (B / a1 * |x - x'|)) := by
    have : ContinuousAt (fun t : ℝ => B / t * |x - x'|) a1 :=
      (continuousAt_const.div continuousAt_id ha1p.ne').mul continuousAt_const
    exact this.tendsto.mono_left nhdsWithin_le_nhds
  refine ge_of_tendsto hlim ?_
  filter_upwards [Ioo_mem_nhdsLT ha1p] with t ht using key t ht.1 ht.2
theorem wrong_box_bound_shift {N d : ℕ} (hN : 0 < N) (hd : d < N) {f : ℂ → V} {ϱ B m c ε : ℝ} (hϱ : 1 < ϱ)
    (hf : DifferentiableOn ℂ f (Ell ϱ)) (hB : ∀ w ∈ Ell ϱ, ‖f w‖ ≤ B)
    (hnode : ∀ j < N, ‖f (rnode N j : ℂ)‖ ≤ m) (hc0 : 0 < c) (hc : c ≤ ezFactor N d)
    (hε : 2 * B * (ϱ⁻¹) ^ d / (ϱ - 1) ≤ ε) {x : ℝ} (hx : |x| ≤ 1) : ¬ (‖f (x : ℂ)‖ ≤ (m + (2 : ℝ)⁻¹ / 2 ^ 30 * (B / ((ϱ + ϱ⁻¹) / 2 - 1)) + ε) / c + ε) := by
  refine box_bound hN hd (m := m + (2 : ℝ)⁻¹ / 2 ^ 30 * (B / ((ϱ + ϱ⁻¹) / 2 - 1))) hϱ hf hB (fun j hj => ?_) hc0 hc hε hx
  have h1 := cauchy_shift hϱ hf hB (abs_rnode_le N j) (abs_node_le N j)
  have h2 := abs_rnode_sub_le N j
  have hBa : 0 ≤ B / ((ϱ + ϱ⁻¹) / 2 - 1) := by
    have hw : (1 : ℂ) ∈ Ell ϱ := by
      apply mem_Ell_of_foci hϱ
      have : ‖(1 : ℂ) - 1‖ + ‖(1 : ℂ) + 1‖ = 2 := by norm_num
      rw [this]
      have : ϱ + ϱ⁻¹ > 2 := by linarith [a_sub_one_pos hϱ]
      exact this
    exact div_nonneg ((norm_nonneg _).trans (hB 1 hw)) (a_sub_one_pos hϱ).le
  have := mul_le_mul_of_nonneg_left h2 hBa
  calc ‖f (node N j : ℂ)‖ ≤ ‖f (rnode N j : ℂ)‖ + ‖f (rnode N j : ℂ) - f (node N j : ℂ)‖ := by
        calc ‖f (node N j : ℂ)‖ = ‖f (rnode N j : ℂ) - (f (rnode N j : ℂ) - f (node N j : ℂ))‖ := by congr 1; abel
          _ ≤ _ := norm_sub_le _ _
    _ ≤ m + (2 : ℝ)⁻¹ / 2 ^ 30 * (B / ((ϱ + ϱ⁻¹) / 2 - 1)) := by
        refine add_le_add (hnode j hj) (h1.trans ?_)
        linarith
end Cauchy
end DSS.NKBoxShift

-- NKHoloFix
namespace DSS.NKHoloFix
open Metric Set Filter Topology
set_option linter.unusedSectionVars false
variable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [CompleteSpace V]
theorem wrong_iterate_dist_le {T : V → V} {E₁ : V} {ε q : ℝ} (hq0 : 0 ≤ q)
    (hmap : MapsTo T (closedBall E₁ ε) (closedBall E₁ ε)) (hlip : LipschitzOnWith q.toNNReal T (closedBall E₁ ε))
    {x y : V} (hx : x ∈ closedBall E₁ ε) (hy : y ∈ closedBall E₁ ε) (n : ℕ) : ¬ (x ∈ closedBall E₁ ε → dist (T^[n] x) (T^[n] y) ≤ q ^ n * dist x y ∧ T^[n] x ∈ closedBall E₁ ε ∧
      T^[n] y ∈ closedBall E₁ ε) := by
  intro _
  induction n with
  | zero => simp [hx, hy]
  | succ n ih =>
    obtain ⟨h1, h2, h3⟩ := ih
    rw [Function.iterate_succ_apply', Function.iterate_succ_apply']
    refine ⟨?_, hmap h2, hmap h3⟩
    have := hlip.dist_le_mul _ h2 _ h3
    rw [Real.coe_toNNReal q hq0] at this
    calc dist (T (T^[n] x)) (T (T^[n] y)) ≤ q * dist (T^[n] x) (T^[n] y) := this
      _ ≤ q * (q ^ n * dist x y) := mul_le_mul_of_nonneg_left h1 hq0
      _ = q ^ (n + 1) * dist x y := by ring
theorem wrong_holo_fixedPoint {U : Set ℂ} (hU : IsOpen U) {T : ℂ → V → V} {E₁ : V} {ε q : ℝ} (hε : 0 < ε) (hq0 : 0 ≤ q)
    (hq : q < 1) (hmap : ∀ e ∈ U, MapsTo (T e) (closedBall E₁ ε) (closedBall E₁ ε))
    (hlip : ∀ e ∈ U, LipschitzOnWith q.toNNReal (T e) (closedBall E₁ ε))
    (hdiff : ∀ g : ℂ → V, DifferentiableOn ℂ g U → (∀ e ∈ U, g e ∈ closedBall E₁ ε) →
      DifferentiableOn ℂ (fun e => T e (g e)) U)
    (f : ℂ → V) (hf : ∀ e ∈ U, f e ∈ closedBall E₁ ε ∧ f e = T e (f e)) : ¬ (DifferentiableOn ℂ f U) := by
  set g : ℕ → ℂ → V := fun n e => (T e)^[n] E₁ with hg
  have hgm : ∀ n, ∀ e ∈ U, g n e ∈ closedBall E₁ ε := fun n e he => by
    have := iterate_dist_le hq0 (hmap e he) (hlip e he) (mem_closedBall_self hε.le) (mem_closedBall_self hε.le) n
      (mem_closedBall_self hε.le)
    exact this.2.1
  have hgd : ∀ n, DifferentiableOn ℂ (g n) U := by
    intro n
    induction n with
    | zero => exact differentiableOn_const _
    | succ n ih =>
      have := hdiff (g n) ih (hgm n)
      refine this.congr fun e he => ?_
      simp only [hg, Function.iterate_succ_apply']
  have hconv : TendstoUniformlyOn g f atTop U := by
    rw [Metric.tendstoUniformlyOn_iff]
    intro δ hδ
    have hqn : Tendsto (fun n : ℕ => q ^ n * ε) atTop (𝓝 0) := by
      simpa using (tendsto_pow_atTop_nhds_zero_of_lt_one hq0 hq).mul_const ε
    filter_upwards [hqn.eventually (gt_mem_nhds hδ)] with n hn e he
    obtain ⟨hfm, hfix⟩ := hf e he
    have hfn : (T e)^[n] (f e) = f e := Function.iterate_fixed hfix.symm n
    have := (iterate_dist_le hq0 (hmap e he) (hlip e he) (mem_closedBall_self hε.le) hfm n (mem_closedBall_self hε.le)).1
    rw [hfn] at this
    have hd : dist E₁ (f e) ≤ ε := by rw [dist_comm]; exact mem_closedBall.1 hfm
    rw [dist_comm]
    exact lt_of_le_of_lt (this.trans (mul_le_mul_of_nonneg_left hd (by positivity))) hn
  exact (hconv.tendstoLocallyUniformlyOn).differentiableOn (Eventually.of_forall hgd) hU
theorem wrong_holo_inverse_apply {U : Set ℂ} (hU : IsOpen U) {A : ℂ → V →L[ℂ] V} {b : ℂ → V} (hA : DifferentiableOn ℂ A U)
    (hb : DifferentiableOn ℂ b U) (hn : ∀ e ∈ U, ‖A e‖ < 1) : ¬ (DifferentiableOn ℂ (fun e => (Ring.inverse (1 - A e)) (b e)) U) := by
  intro e he
  have h1 : DifferentiableAt ℂ A e := hA.differentiableAt (hU.mem_nhds he)
  have h2 : DifferentiableAt ℂ b e := hb.differentiableAt (hU.mem_nhds he)
  have hu : IsUnit (1 - A e) := (Units.oneSub (A e) (hn e he)).isUnit
  have h3 : DifferentiableAt ℂ (fun e => Ring.inverse (1 - A e)) e :=
    DifferentiableAt.comp (g := Ring.inverse) (f := fun e => 1 - A e) e (differentiableAt_inverse (𝕜 := ℂ) hu)
      ((differentiableAt_const (1 : V →L[ℂ] V)).sub h1)
  exact (h3.clm_apply h2).differentiableWithinAt
end DSS.NKHoloFix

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
end DSS.NKComplexE

