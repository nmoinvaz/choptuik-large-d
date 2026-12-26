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
#1329 (leanbox, proof/FORMAL.md rows 76 to 78): for every theorem of `DSS/NKBoxShift.lean`, `DSS/NKBoxAllow.lean`, `DSS/NKHoloFix.lean`, a copy `wrong_<name>` whose
conclusion `P` is replaced by `¬ P`, under the proof script of the true theorem. This file must NOT compile.
From `lean/`:

    lake env lean review/MustFail_leanbox_2.lean     -- exit 1, with 22 errors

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

-- NKBoxAllow
set_option linter.unusedSectionVars false
namespace DSS.NKBoxAllow
open Metric Set Finset DSS.NKCheb DSS.NKNodes DSS.NKBoxCover DSS.NKBoxArith Polynomial.Chebyshev
theorem wrong_δr_pos : ¬ (0 < δr) := by unfold δr; positivity
theorem wrong_δr_small : ¬ (δr < 1 / 10 ^ 9) := by unfold δr; norm_num
theorem wrong_sin_half_ge {N : ℕ} (hN : 1 ≤ N) : ¬ (1 / (N : ℝ) ≤ Real.sin (Real.pi / (2 * N))) := by
  have hNr : (0 : ℝ) < N := by exact_mod_cast hN
  have := Real.mul_le_sin (by positivity : 0 ≤ Real.pi / (2 * N)) (by
    rw [div_le_div_iff₀ (by positivity) (by norm_num)]
    have : (1 : ℝ) ≤ N := by exact_mod_cast hN
    nlinarith [Real.pi_pos])
  have e : 2 / Real.pi * (Real.pi / (2 * N)) = 1 / N := by field_simp
  rwa [e] at this
theorem wrong_arccos_shift {N j : ℕ} (hN : 1 ≤ N) (hN1 : N ≤ 1000) (hj : j < N) {y : ℝ} (hy : |y - node N j| ≤ δr) : ¬ (|Real.arccos y - (2 * j + 1) / (2 * N) * Real.pi| ≤ 1.01 * N * δr) := by
  have hNr : (0 : ℝ) < N := by exact_mod_cast hN
  have hNr1 : (N : ℝ) ≤ 1000 := by exact_mod_cast hN1
  set θ : ℝ := (2 * j + 1) / (2 * N) * Real.pi with hθ
  set α : ℝ := Real.pi / (2 * N) with hα
  have hα0 : 0 < α := by positivity
  have hαpi : α ≤ Real.pi / 2 := by
    rw [hα, div_le_div_iff₀ (by positivity) (by norm_num)]
    have : (1 : ℝ) ≤ N := by exact_mod_cast hN
    nlinarith [Real.pi_pos]
  have hjr : (j : ℝ) + 1 ≤ N := by exact_mod_cast hj
  have hθ1 : α ≤ θ := by
    rw [hθ, hα, div_mul_eq_mul_div, div_le_div_iff_of_pos_right (by positivity : (0 : ℝ) < 2 * N)]
    have : (0 : ℝ) ≤ j := Nat.cast_nonneg j
    nlinarith [Real.pi_pos]
  have hθ2 : θ ≤ Real.pi - α := by
    rw [hθ, hα]
    have : (2 * (j : ℝ) + 1) / (2 * N) * Real.pi + Real.pi / (2 * N) = (j + 1) / N * Real.pi := by field_simp; ring
    have h2 : (j + 1 : ℝ) / N * Real.pi ≤ Real.pi := by
      rw [div_mul_eq_mul_div, div_le_iff₀ hNr]; nlinarith [Real.pi_pos]
    linarith
  have hnode : node N j = Real.cos θ := rfl
  have hcosα : |Real.cos θ| ≤ Real.cos α := by
    rw [abs_le]
    constructor
    · have : Real.cos (Real.pi - α) ≤ Real.cos θ :=
        Real.cos_le_cos_of_nonneg_of_le_pi (by linarith [Real.pi_pos]) (by linarith [Real.pi_pos]) hθ2
      rw [Real.cos_pi_sub] at this; linarith
    · exact Real.cos_le_cos_of_nonneg_of_le_pi hα0.le (by linarith [Real.pi_pos]) hθ1
  set c₁ : ℝ := Real.cos α + δr with hc₁
  have hsinα : 1 / (N : ℝ) ≤ Real.sin α := sin_half_ge hN
  have hcosα0 : 0 ≤ Real.cos α := Real.cos_nonneg_of_mem_Icc ⟨by linarith [Real.pi_pos], hαpi⟩
  have hcosα1 : Real.cos α ≤ 1 := Real.cos_le_one _
  have hsq : Real.cos α ^ 2 + Real.sin α ^ 2 = 1 := by rw [add_comm]; exact Real.sin_sq_add_cos_sq α
  have hδ := δr_small
  have hδ0 := δr_pos
  have hden : 1 / (1.01 * (N : ℝ)) ^ 2 ≤ 1 - c₁ ^ 2 := by
    have h1 : 1 / (N : ℝ) ^ 2 ≤ Real.sin α ^ 2 := by
      rw [← one_div_pow]; exact pow_le_pow_left₀ (by positivity) hsinα 2
    have h2 : c₁ ^ 2 ≤ Real.cos α ^ 2 + 3 * δr := by
      rw [hc₁]; nlinarith
    have h3 : 1 / (1.01 * (N : ℝ)) ^ 2 + 3 * δr ≤ 1 / (N : ℝ) ^ 2 := by
      have hu0 : 1 / (1000 : ℝ) ^ 2 ≤ 1 / (N : ℝ) ^ 2 :=
        one_div_le_one_div_of_le (by positivity) (pow_le_pow_left₀ hNr.le hNr1 2)
      have hu : (1 : ℝ) / 1000000 ≤ 1 / (N : ℝ) ^ 2 := by
        calc (1 : ℝ) / 1000000 = 1 / (1000 : ℝ) ^ 2 := by norm_num
          _ ≤ _ := hu0
      have he : 1 / (1.01 * (N : ℝ)) ^ 2 = (1 / (N : ℝ) ^ 2) * (10000 / 10201) := by
        field_simp; norm_num
      have hδ' : δr < (1 : ℝ) / 1000000000 := by have := hδ; norm_num at this ⊢; linarith
      rw [he]
      linarith
    nlinarith
  have hc₁1 : c₁ < 1 := by
    have : 0 < 1 / (1.01 * (N : ℝ)) ^ 2 := by positivity
    nlinarith
  have hy1 : |y| ≤ c₁ := by
    calc |y| = |(y - Real.cos θ) + Real.cos θ| := by ring_nf
      _ ≤ |y - Real.cos θ| + |Real.cos θ| := abs_add_le _ _
      _ ≤ δr + Real.cos α := add_le_add (hnode ▸ hy) hcosα
      _ = c₁ := by rw [hc₁]; ring
  have hc₁0 : 0 ≤ c₁ := by rw [hc₁]; linarith
  have hKpos : 0 < √(1 - c₁ ^ 2) := Real.sqrt_pos.2 (by nlinarith [show 0 < 1 / (1.01 * (N : ℝ)) ^ 2 by positivity])
  have hK : 1 / √(1 - c₁ ^ 2) ≤ 1.01 * N := by
    have h1 : 1 / (1.01 * (N : ℝ)) ≤ √(1 - c₁ ^ 2) := by
      refine (Real.le_sqrt (by positivity) (by nlinarith [show 0 < 1 / (1.01 * (N : ℝ)) ^ 2 by positivity])).2 ?_
      rw [one_div_pow] at *
      exact hden
    exact (one_div_le hKpos (by positivity)).2 h1
  have hmv := Convex.norm_image_sub_le_of_norm_hasDerivWithin_le (𝕜 := ℝ) (f := Real.arccos)
    (f' := fun t => -(1 / √(1 - t ^ 2))) (s := Icc (-c₁) c₁) (C := 1 / √(1 - c₁ ^ 2))
    (fun t ht => (Real.hasDerivAt_arccos (by intro h; have := ht.1; linarith) (by intro h; have := ht.2; linarith)).hasDerivWithinAt)
    (fun t ht => by
      rw [norm_neg, Real.norm_eq_abs, abs_of_nonneg (by positivity)]
      refine one_div_le_one_div_of_le hKpos (Real.sqrt_le_sqrt ?_)
      have : t ^ 2 ≤ c₁ ^ 2 := by nlinarith [ht.1, ht.2]
      linarith) (convex_Icc _ _) (x := Real.cos θ) (y := y)
    ⟨by have := (abs_le.1 hcosα).1; rw [hc₁]; linarith [δr_pos], by have := (abs_le.1 hcosα).2; rw [hc₁]; linarith [δr_pos]⟩
    ⟨(abs_le.1 hy1).1, (abs_le.1 hy1).2⟩
  have hac : Real.arccos (Real.cos θ) = θ := Real.arccos_cos (by linarith) (by linarith [Real.pi_pos])
  rw [hac] at hmv
  rw [Real.norm_eq_abs, Real.norm_eq_abs] at hmv
  have hy' : |y - Real.cos θ| ≤ δr := hnode ▸ hy
  calc |Real.arccos y - θ| ≤ 1 / √(1 - c₁ ^ 2) * |y - Real.cos θ| := hmv
    _ ≤ 1.01 * N * δr := mul_le_mul hK hy' (abs_nonneg _) (by positivity)
theorem wrong_cpoly_cont (d : ℕ) (cf : ℕ → ℝ) : ¬ (Continuous (cpoly d cf)) := by
  unfold cpoly
  exact continuous_finsetSum _ fun k _ => continuous_const.mul (Polynomial.continuous _)
theorem wrong_exists_max (d : ℕ) (cf : ℕ → ℝ) : ¬ (∃ S : ℝ, 0 ≤ S ∧ (∀ x : ℝ, |x| ≤ 1 → |cpoly d cf x| ≤ S) ∧
    ∃ x : ℝ, |x| ≤ 1 ∧ |cpoly d cf x| = S) := by
  obtain ⟨x, hx, hmax⟩ := (isCompact_Icc (a := (-1 : ℝ)) (b := 1)).exists_isMaxOn ⟨0, by norm_num⟩
    (continuous_abs.comp (cpoly_cont d cf)).continuousOn
  refine ⟨|cpoly d cf x|, abs_nonneg _, fun y hy => hmax ⟨(abs_le.1 hy).1, (abs_le.1 hy).2⟩, x, abs_le.2 hx, rfl⟩
theorem wrong_cpoly_shift {N j d : ℕ} (hN : 1 ≤ N) (hN1 : N ≤ 1000) (hj : j < N) (hd : 1 ≤ d) (cf : ℕ → ℝ) {S : ℝ}
    (hS : ∀ x : ℝ, |x| ≤ 1 → |cpoly d cf x| ≤ S) : ¬ (|cpoly d cf (rnode N j) - cpoly d cf (node N j)| ≤ d * S * (1.01 * N * δr)) := by
  have : NeZero d := ⟨by omega⟩
  have hS' : ∀ θ : ℝ, |DSS.NKBern.tre d cf θ| ≤ S := fun θ => by
    rw [DSS.NKBern.tre_eq_cpoly]; exact hS _ (Real.abs_cos_le_one θ)
  have hy1 : |rnode N j| ≤ 1 := abs_rnode_le N j
  have hy : |rnode N j - node N j| ≤ δr := abs_rnode_sub_le N j
  have hsh := arccos_shift hN hN1 hj hy
  set θ : ℝ := (2 * j + 1) / (2 * N) * Real.pi with hθ
  have hnode : node N j = Real.cos θ := rfl
  have hmv := Convex.norm_image_sub_le_of_norm_hasDerivWithin_le (𝕜 := ℝ) (f := DSS.NKBern.tre d cf)
    (f' := fun t => (DSS.NKBern.dtrig d (DSS.NKBern.coefOf cf) t).re) (s := Set.univ) (C := d * S)
    (fun t _ => (DSS.NKBern.hasDerivAt_tre d cf t).hasDerivWithinAt)
    (fun t _ => by rw [Real.norm_eq_abs]; exact DSS.NKBern.bernstein_cos d cf hS' t) convex_univ
    (x := θ) (y := Real.arccos (rnode N j)) trivial trivial
  rw [Real.norm_eq_abs, Real.norm_eq_abs, DSS.NKBern.tre_eq_cpoly, DSS.NKBern.tre_eq_cpoly,
    Real.cos_arccos (abs_le.1 hy1).1 (abs_le.1 hy1).2, ← hnode] at hmv
  calc |cpoly d cf (rnode N j) - cpoly d cf (node N j)| ≤ d * S * |Real.arccos (rnode N j) - θ| := hmv
    _ ≤ d * S * (1.01 * N * δr) := mul_le_mul_of_nonneg_left hsh (mul_nonneg (Nat.cast_nonneg d) ((abs_nonneg _).trans (hS 0 (by norm_num))))
theorem wrong_ez_shift {N d : ℕ} (hN : 1 ≤ N) (hN1 : N ≤ 1000) (hd : d < N) (hd1 : 1 ≤ d) : ¬ (EZShift N d (ezFactor N d - d * N * (2 : ℝ) ^ (-30 : ℤ))) := by
  intro cf M hM x hx
  obtain ⟨S, hS0, hS, x₁, hx₁, hx₁S⟩ := exists_max d cf
  have hM0 : 0 ≤ M := (abs_nonneg _).trans (hM 0 (by omega))
  have hnodes : ∀ j < N, |cpoly d cf (node N j)| ≤ M + d * S * (1.01 * N * δr) := fun j hj => by
    have h1 := cpoly_shift hN hN1 hj hd1 cf hS
    have h2 := hM j hj
    calc |cpoly d cf (node N j)| = |cpoly d cf (rnode N j) - (cpoly d cf (rnode N j) - cpoly d cf (node N j))| := by ring_nf
      _ ≤ |cpoly d cf (rnode N j)| + |cpoly d cf (rnode N j) - cpoly d cf (node N j)| := abs_sub _ _
      _ ≤ _ := add_le_add h2 h1
  have hez := DSS.NKSzego.ehlichZeller_sharp (by omega : 0 < N) hd cf _ hnodes x₁ hx₁
  rw [hx₁S] at hez
  have hδ : (1.01 : ℝ) * δr ≤ (2 : ℝ) ^ (-30 : ℤ) := by
    unfold δr; rw [zpow_neg, zpow_ofNat]; norm_num
  have hdN : (0 : ℝ) ≤ d * N := by positivity
  have hc : S * (ezFactor N d - d * N * (2 : ℝ) ^ (-30 : ℤ)) ≤ M := by
    have : S * (d * N * (2 : ℝ) ^ (-30 : ℤ)) ≥ S * (d * N * (1.01 * δr)) :=
      mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left hδ hdN) hS0
    have e : (d : ℝ) * S * (1.01 * N * δr) = S * (d * N * (1.01 * δr)) := by ring
    rw [e] at hez
    rw [mul_sub]
    have h5 := sub_le_sub hez this
    rw [add_sub_cancel_right] at h5
    exact h5
  by_cases hneg : ezFactor N d - d * N * (2 : ℝ) ^ (-30 : ℤ) ≤ 0
  · nlinarith [abs_nonneg (cpoly d cf x)]
  · push Not at hneg
    exact (mul_le_mul_of_nonneg_right (hS x hx) hneg.le).trans hc
section Vector
variable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℝ V]
theorem wrong_ez_banach_shift {N d : ℕ} {c : ℝ} (hEZ : EZShift N d c) (a : ℕ → V) {M : ℝ}
    (hM : ∀ j < N, ‖vpoly d a (rnode N j)‖ ≤ M) {x : ℝ} (hx : |x| ≤ 1) : ¬ (‖vpoly d a x‖ * c ≤ M) := by
  obtain ⟨g, hg1, hgx⟩ := exists_dual_vector'' ℝ (vpoly d a x)
  have hc : ∀ y, cpoly d (fun k => g (a k)) y = g (vpoly d a y) := fun y => by
    unfold cpoly vpoly
    rw [map_sum]
    refine Finset.sum_congr rfl fun k _ => ?_
    rw [map_smul, smul_eq_mul, mul_comm]
  have h := hEZ (fun k => g (a k)) M (fun j hj => by
    rw [hc]
    exact ((g.le_opNorm _).trans (mul_le_of_le_one_left (norm_nonneg _) hg1)).trans (hM j hj) |>.trans' (by
      rw [Real.norm_eq_abs])) x hx
  rw [hc, hgx] at h
  simpa [abs_of_nonneg (norm_nonneg _)] using h
theorem wrong_nodes_to_box_shift {N d : ℕ} {c : ℝ} (hEZ : EZShift N d c) (hpos : 0 < c) (f : ℝ → V) (a : ℕ → V) {ε m : ℝ}
    (happ : ∀ x : ℝ, |x| ≤ 1 → ‖f x - vpoly d a x‖ ≤ ε) (hnode : ∀ j < N, ‖f (rnode N j)‖ ≤ m) {x : ℝ} (hx : |x| ≤ 1) : ¬ (‖f x‖ ≤ (m + ε) / c + ε) := by
  have hp : ‖vpoly d a x‖ ≤ (m + ε) / c := by
    rw [le_div_iff₀ hpos]
    exact ez_banach_shift hEZ a (M := m + ε) (fun j hj => by
      have h1 := happ (rnode N j) (abs_rnode_le N j)
      calc ‖vpoly d a (rnode N j)‖ ≤ ‖f (rnode N j)‖ + ‖f (rnode N j) - vpoly d a (rnode N j)‖ := by
            calc ‖vpoly d a (rnode N j)‖ = ‖f (rnode N j) - (f (rnode N j) - vpoly d a (rnode N j))‖ := by congr 1; abel
              _ ≤ _ := norm_sub_le _ _
        _ ≤ m + ε := add_le_add (hnode j hj) h1) hx
  calc ‖f x‖ ≤ ‖vpoly d a x‖ + ‖f x - vpoly d a x‖ := by
        calc ‖f x‖ = ‖vpoly d a x + (f x - vpoly d a x)‖ := by congr 1; abel
          _ ≤ _ := norm_add_le _ _
    _ ≤ (m + ε) / c + ε := add_le_add hp (happ x hx)
end Vector
theorem wrong_box_bound_prog {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [CompleteSpace V] {N d : ℕ} (hN : 1 ≤ N)
    (hN1 : N ≤ 1000) (hd : d < N) (hd1 : 1 ≤ d) {f : ℂ → V} {ϱ B m c ε : ℝ} (hϱ : 1 < ϱ)
    (hf : DifferentiableOn ℂ f (Ell ϱ)) (hB : ∀ w ∈ Ell ϱ, ‖f w‖ ≤ B) (hnode : ∀ j < N, ‖f (rnode N j : ℂ)‖ ≤ m)
    (hc0 : 0 < c) (hc : c + d * N * (2 : ℝ) ^ (-30 : ℤ) ≤ ezFactor N d)
    (hε : 2 * B * (ϱ⁻¹) ^ d / (ϱ - 1) ≤ ε) {x : ℝ} (hx : |x| ≤ 1) : ¬ (‖f (x : ℂ)‖ ≤ (m + ε) / c + ε) := by
  have hEZ : EZShift N d c := fun cf M hM y hy => by
    have := ez_shift hN hN1 hd hd1 cf M hM y hy
    refine le_trans (mul_le_mul_of_nonneg_left ?_ (abs_nonneg _)) this
    linarith
  have hser := DSS.NKCheb.chebCoeffs_of_ellipse hϱ hf hB
  have happ : ∀ y : ℝ, |y| ≤ 1 → ‖f (y : ℂ) - vpoly d (DSS.NKCheb.acheb fun z => f ((z + z⁻¹) / 2)) y‖ ≤ ε :=
    fun y hy => (DSS.NKNodes.tail_bound hser hϱ d hy).trans hε
  exact nodes_to_box_shift hEZ hc0 (fun y : ℝ => f (y : ℂ)) _ happ hnode hx
end DSS.NKBoxAllow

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

