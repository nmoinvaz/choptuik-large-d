import DSS.NKBoxCover
import Mathlib.Analysis.Complex.Liouville
import Mathlib.Analysis.Complex.Polynomial.Basic

/-!
# The shift of the nodes (proof/A_all.md §7; row 77; #1329)

The program takes the nodes `rnode N j` (rounded to `2⁻³⁰`, `NKBoxCover`) while `box_bound` takes the zeros `node N j` of `T_N`.

* `mem_Ell_of_foci`: `‖w − 1‖ + ‖w + 1‖ < ϱ + 1/ϱ` puts `w` in the ellipse `Ell ϱ` (the image of the annulus), since
  `z = w + √(w² − 1)` has `‖w − 1‖ + ‖w + 1‖ = ‖z‖ + 1/‖z‖` (parallelogram law).
* `closedBall_subset_Ell`: the disc of radius `t < a − 1`, `a = (ϱ + 1/ϱ)/2`, about a point of `[−1, 1]` lies in `Ell ϱ`.
* `cauchy_shift`: `f` analytic on `Ell ϱ`, `‖f‖ ≤ B` there: `‖f(x) − f(x')‖ ≤ |x − x'| B/(a − 1)` on `[−1, 1]`.
* `box_bound_shift`: `box_bound` with the values `f(rnode N j)` in place of `f(node N j)`: the bound is `(m + δ B/(a−1) + ε)/c + ε`
  for `‖f(rnode N j)‖ ≤ m`, `δ = 2⁻³¹`.
-/

set_option linter.unusedSectionVars false

namespace DSS.NKBoxShift

open Metric Set DSS.NKCheb DSS.NKNodes DSS.NKBoxCover DSS.NKBoxArith

theorem mem_Ell_of_foci {ϱ : ℝ} (hϱ : 1 < ϱ) {w : ℂ} (h : ‖w - 1‖ + ‖w + 1‖ < ϱ + ϱ⁻¹) : w ∈ Ell ϱ := by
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

theorem closedBall_subset_Ell {ϱ : ℝ} (hϱ : 1 < ϱ) {x : ℝ} (hx : |x| ≤ 1) {t : ℝ} (ht : t < (ϱ + ϱ⁻¹) / 2 - 1) :
    closedBall (x : ℂ) t ⊆ Ell ϱ := by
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

theorem norm_deriv_ell {f : ℂ → V} {ϱ B : ℝ} (hϱ : 1 < ϱ) (hf : DifferentiableOn ℂ f (Ell ϱ))
    (hB : ∀ w ∈ Ell ϱ, ‖f w‖ ≤ B) {x : ℝ} (hx : |x| ≤ 1) {t : ℝ} (ht0 : 0 < t) (ht : t < (ϱ + ϱ⁻¹) / 2 - 1) :
    ‖deriv f (x : ℂ)‖ ≤ B / t := by
  have hsub : closedBall (x : ℂ) t ⊆ Ell ϱ := closedBall_subset_Ell hϱ hx ht
  refine Complex.norm_deriv_le_of_forall_mem_sphere_norm_le ht0 ?_ (fun z hz => hB z (hsub (sphere_subset_closedBall hz)))
  exact (hf.mono (by rw [closure_ball _ ht0.ne']; exact hsub)).diffContOnCl

variable [CompleteSpace V]

theorem a_sub_one_pos {ϱ : ℝ} (hϱ : 1 < ϱ) : 0 < (ϱ + ϱ⁻¹) / 2 - 1 := by
  have hϱ0 : 0 < ϱ := by linarith
  have : ϱ * ϱ⁻¹ = 1 := mul_inv_cancel₀ hϱ0.ne'
  have h2 : 0 < (ϱ - 1) ^ 2 := by nlinarith
  have h3 : 0 < ϱ⁻¹ := inv_pos.2 hϱ0
  nlinarith

/-- **Cauchy's estimate on the segment**: `f` analytic on the ellipse `Ell ϱ` with `‖f‖ ≤ B` there is `B/(a − 1)`-Lipschitz on
`[−1, 1]`, `a = (ϱ + ϱ⁻¹)/2` the long half axis. -/
theorem cauchy_shift {f : ℂ → V} {ϱ B : ℝ} (hϱ : 1 < ϱ) (hf : DifferentiableOn ℂ f (Ell ϱ))
    (hB : ∀ w ∈ Ell ϱ, ‖f w‖ ≤ B) {x x' : ℝ} (hx : |x| ≤ 1) (hx' : |x'| ≤ 1) :
    ‖f (x : ℂ) - f (x' : ℂ)‖ ≤ B / ((ϱ + ϱ⁻¹) / 2 - 1) * |x - x'| := by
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

/-- **`box_bound` with the program's nodes**: the values at the nodes `rnode N j`, rounded to `2⁻³⁰`, bound the box by
`(m + 2⁻³¹ B/(a − 1) + ε)/c + ε`. -/
theorem box_bound_shift {N d : ℕ} (hN : 0 < N) (hd : d < N) {f : ℂ → V} {ϱ B m c ε : ℝ} (hϱ : 1 < ϱ)
    (hf : DifferentiableOn ℂ f (Ell ϱ)) (hB : ∀ w ∈ Ell ϱ, ‖f w‖ ≤ B)
    (hnode : ∀ j < N, ‖f (rnode N j : ℂ)‖ ≤ m) (hc0 : 0 < c) (hc : c ≤ ezFactor N d)
    (hε : 2 * B * (ϱ⁻¹) ^ d / (ϱ - 1) ≤ ε) {x : ℝ} (hx : |x| ≤ 1) :
    ‖f (x : ℂ)‖ ≤ (m + (2 : ℝ)⁻¹ / 2 ^ 30 * (B / ((ϱ + ϱ⁻¹) / 2 - 1)) + ε) / c + ε := by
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
