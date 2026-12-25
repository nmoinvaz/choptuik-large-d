import DSS.NKFieldWF
import Mathlib.Analysis.Complex.ExponentialBounds

/-!
Review of #1329 (leanreal, proof/FORMAL.md rows 64 to 66): the hypotheses `FieldWF` and `BoxHyp` of the concrete certificate can be
met together by one toy instance, so `certificate_final` and `certificate_real` are not vacuous in them. Run from `lean/`:

    lake env lean review/NonVacuous_leanreal.lean

`ρ = 1/25`, the center `(Y, ω) = (0, 1)` (the trivial solution `Y = 0`, whose field is `E = 0` and `F = 0`), for every `e ∈ [0, 1/198]`.

* `fieldWF_toy`: `FieldWF` holds at `Icc 0 (1/198)` with `r = 1/100`, through `fieldWF_of_numbers` (the numbers `K = 21/20`,
  `Wb = 3/50`, `Zb = 2`, `Pb = 1/100`, `Eb = 1/100`, `ε₁ = 1/100`, `q = 1/2`), i.e. the crude bounds of
  `norm_Wof_le`, `norm_Zof_le`, `norm_Pof_le` close for a small `Y`. This one has a positive radius and `e > 0`.
* `boxHyp_toy`: `BoxHyp` for `P = {0}` with `X = 1`, `R = 0`, `C = 0`, `r = 0` and `Z = ‖1 − F′(x₀)‖`. The radius is `0`
  on purpose: the curvature inequality on a positive ball is a Lipschitz bound of `F′`, which is not proved in Lean. So this only
  shows that the structure's fields do not contradict one another, not that `Closes` holds (it cannot at `Y = 0`: `F′` does not
  involve `ω` there).
These are toy numbers: they say nothing about the stored `R, Z, C, r` of the note.
-/

set_option linter.unusedSectionVars false

namespace DSS.NKReal.Review

open Metric Set Filter Topology DSS.NKAlgebra DSS.NKConcrete DSS.NKFieldWF DSS.NKReal DSS.NKCert

instance : Fact (0 < (1 / 25 : ℝ)) := ⟨by norm_num⟩

/-- The center `(0, 1)` in `𝒜₁ × ℂ`. -/
noncomputable def center : EOdd (1 / 25 : ℝ) :=
  ⟨(thetaX (1 / 25 : ℝ)).symm ((0 : S (1 / 25 : ℝ)), (1 : ℂ)), fun j μ _ => by simp⟩

theorem thetaX_center : thetaX (1 / 25 : ℝ) (center : XP (1 / 25 : ℝ)) = ((0 : S (1 / 25 : ℝ)), (1 : ℂ)) := by
  simp [center]

theorem exp_le_three {x : ℝ} (hx : x ≤ 1) : Real.exp x ≤ 3 :=
  (Real.exp_le_exp.2 hx).trans (by have := Real.exp_one_lt_d9; norm_num at this ⊢; linarith)

/-- The crude bounds of the fields at a point of the box, for `e ≤ 1/198`. -/
theorem toy_bounds {e : ℝ} (he : 0 ≤ e ∧ e ≤ 1 / 198) {y : S (1 / 25 : ℝ) × ℂ} (h1 : ‖y.1‖ ≤ 1 / 50)
    (h2 : ‖y.2 - 1‖ ≤ 1 / 50) :
    ‖Bop (1 / 25 : ℝ) 0 y.2‖ ≤ 21 / 20 / (1 / 25) ∧ (∀ E ∈ closedBall (0 : S (1 / 25 : ℝ)) (1 / 100), ‖Wof (1 / 25 : ℝ) y.1 E‖ ≤ 3 / 50) ∧
      (∀ E ∈ closedBall (0 : S (1 / 25 : ℝ)) (1 / 100), ‖Zof (1 / 25 : ℝ) y.2 y.1 E‖ ≤ 2) ∧
      (∀ E ∈ closedBall (0 : S (1 / 25 : ℝ)) (1 / 100), ‖Pof (1 / 25 : ℝ) e y.2 y.1 E‖ ≤ 1 / 2 * ((1 / 50) ^ 2 + e * (1 / 25) * 2 ^ 2)) := by
  have hB : ‖Bop (1 / 25 : ℝ) 0 y.2‖ ≤ 21 / 20 / (1 / 25) := by
    have := norm_Bop_near (ρ := (1 / 25 : ℝ)) (ω₀ := 1) one_ne_zero (ω := y.2) (s := 1 / 50) (by norm_num)
      (by simpa using h2)
    refine this.trans ?_
    norm_num
  have hE : ∀ E ∈ closedBall (0 : S (1 / 25 : ℝ)) (1 / 100), ‖E‖ ≤ 1 / 100 := fun E hE => by
    simpa [dist_eq_norm] using mem_closedBall.1 hE
  have hW : ∀ E ∈ closedBall (0 : S (1 / 25 : ℝ)) (1 / 100), ‖Wof (1 / 25 : ℝ) y.1 E‖ ≤ 3 / 50 := fun E hE₀ => by
    refine (norm_Wof_le h1 (hE E hE₀)).trans ?_
    have := exp_le_three (x := 1 / 25 / 2 * (1 / 100)) (by norm_num)
    nlinarith
  refine ⟨hB, hW, fun E hE₀ => ?_, fun E hE₀ => ?_⟩
  · have hZ := norm_Zof_le (K := 21 / 20) h1 (hE E hE₀) hB (by norm_num)
    refine hZ.trans ?_
    have := exp_le_three (x := 1 / 25 / 2 * (1 / 100)) (by norm_num)
    nlinarith
  · have hZ : ‖Zof (1 / 25 : ℝ) y.2 y.1 E‖ ≤ 2 := by
      have hZ := norm_Zof_le (K := 21 / 20) h1 (hE E hE₀) hB (by norm_num)
      refine hZ.trans ?_
      have := exp_le_three (x := 1 / 25 / 2 * (1 / 100)) (by norm_num)
      nlinarith
    exact norm_Pof_le he.1 h1 hZ

theorem fieldNums_toy {e : ℝ} (he : e ∈ Icc (0 : ℝ) (1 / 198)) :
    FieldNumsAt (Icc (0 : ℝ) (1 / 198)) e center (1 / 100) := by
  refine ⟨1 / 50, 0, 1 / 100, 21 / 20, 3 / 50, 2, 1 / 100, 1 / 100, 1 / 2, by norm_num, by norm_num, by norm_num,
    by norm_num, ?_, ?_, ?_⟩
  · intro e' he'
    refine (qb_mono he'.1 he'.2 (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
      (by norm_num)).trans ?_
    have h3 : Real.exp (1 / 25 * (1 / 100) : ℝ) ≤ 3 := exp_le_three (by norm_num)
    unfold qb e1
    nlinarith
  · intro e' he' y hy1 hy2
    rw [thetaX_center] at hy1 hy2
    simp only [sub_zero] at hy1
    obtain ⟨hB, hW, hZ, hP⟩ := toy_bounds he' hy1.le hy2.le
    refine ⟨hB, hW, hZ, fun E hE => (hP E hE).trans ?_, fun E hE => by simpa [dist_eq_norm] using mem_closedBall.1 hE⟩
    have := he'.2
    nlinarith
  · intro x hx
    have hd : dist x center ≤ 1 / 100 := mem_closedBall.1 hx
    have hcoord : ‖(thetaX (1 / 25 : ℝ) (x : XP (1 / 25 : ℝ))).1 - (thetaX (1 / 25 : ℝ) (center : XP (1 / 25 : ℝ))).1‖ +
        ‖(thetaX (1 / 25 : ℝ) (x : XP (1 / 25 : ℝ))).2 - (thetaX (1 / 25 : ℝ) (center : XP (1 / 25 : ℝ))).2‖ ≤ 1 / 100 := by
      have h3 := norm_XP (1 / 25 : ℝ) ((x : XP (1 / 25 : ℝ)) - (center : XP (1 / 25 : ℝ)))
      have h4 : thetaX (1 / 25 : ℝ) ((x : XP (1 / 25 : ℝ)) - (center : XP (1 / 25 : ℝ))) =
          thetaX (1 / 25 : ℝ) (x : XP (1 / 25 : ℝ)) - thetaX (1 / 25 : ℝ) (center : XP (1 / 25 : ℝ)) := map_sub _ _ _
      rw [h4, Prod.fst_sub, Prod.snd_sub] at h3
      rw [← h3]
      simpa [dist_eq_norm] using hd
    rw [thetaX_center] at hcoord
    simp only [sub_zero] at hcoord
    have h1 : ‖(thetaX (1 / 25 : ℝ) (x : XP (1 / 25 : ℝ))).1‖ ≤ 1 / 50 := by
      linarith [norm_nonneg ((thetaX (1 / 25 : ℝ) (x : XP (1 / 25 : ℝ))).2 - 1)]
    have h2 : ‖(thetaX (1 / 25 : ℝ) (x : XP (1 / 25 : ℝ))).2 - 1‖ ≤ 1 / 50 := by
      linarith [norm_nonneg (thetaX (1 / 25 : ℝ) (x : XP (1 / 25 : ℝ))).1]
    obtain ⟨-, -, hZ, -⟩ := toy_bounds he h1 h2
    have hZ0 := hZ 0 (mem_closedBall_self (by norm_num))
    have hP := norm_Pof_le (ρ := (1 / 25 : ℝ)) he.1 h1 hZ0
    have hPhi : Phi (1 / 25 : ℝ) e (thetaX (1 / 25 : ℝ) (x : XP (1 / 25 : ℝ))).2 (thetaX (1 / 25 : ℝ) (x : XP (1 / 25 : ℝ))).1 0 - 0 =
        Hop (1 / 25 : ℝ) 0 e (Pof (1 / 25 : ℝ) e (thetaX (1 / 25 : ℝ) (x : XP (1 / 25 : ℝ))).2
          (thetaX (1 / 25 : ℝ) (x : XP (1 / 25 : ℝ))).1 0) := by
      simp [Phi]
    rw [hPhi]
    refine lt_of_le_of_lt ((ContinuousLinearMap.le_opNorm _ _).trans ((mul_le_of_le_one_left (norm_nonneg _)
      (norm_Hop_le (1 / 25 : ℝ) 0 e)))) (lt_of_le_of_lt hP ?_)
    have := he.2
    nlinarith

/-- **`FieldWF` is met**: radius `1/100`, `e ∈ [0, 1/198]`. -/
theorem fieldWF_toy : FieldWF (ρ := (1 / 25 : ℝ)) (Icc (0 : ℝ) (1 / 198)) (fun _ => center) (1 / 100) :=
  fieldWF_of_numbers (fun e he => ⟨he.1, he.2.trans_lt (by norm_num)⟩)
    (fun e he => by
      rw [thetaX_center]; norm_num)
    (fun e he => fieldNums_toy he)

theorem fieldWF_mono {P P' : Set ℝ} (hP : P ⊆ P') {x₀ : ℝ → EOdd (1 / 25 : ℝ)} {r r' : ℝ} (hr : r ≤ r')
    (h : FieldWF P' x₀ r') : FieldWF P x₀ r := fun e he x hx => by
  obtain ⟨E₀, ε, q, hq⟩ := h e (hP he) x (closedBall_subset_closedBall hr hx)
  exact ⟨E₀, ε, q, { hq.toFieldContr with contr_e := (hq.contr_e).filter_mono (nhdsWithin_mono e hP) }⟩

/-- At the trivial solution `F(0, 1) = 0` (at `e = 0`). -/
theorem Fodd_center : Fodd (1 / 25 : ℝ) 0 (parityPres 0) center = 0 := by
  ext1
  show Fx (1 / 25 : ℝ) 0 (center : XP (1 / 25 : ℝ)) = 0
  unfold Fx
  rw [thetaX_center, Fmap_zero]
  unfold Fgen
  simp [Gof, Zof, Wof]

theorem boxHyp_toy :
    BoxHyp (ρ := (1 / 25 : ℝ)) (fun e => parityPres e) {0} (fun _ => center)
      (fun _ => ContinuousLinearMap.id ℂ _) 0
      ‖ContinuousLinearMap.id ℂ (EOdd (1 / 25 : ℝ)) - ContinuousLinearMap.id ℂ _ ∘L dFodd (fun e => parityPres e) 0 center‖
      0 0 where
  sub := fun e he => by rw [mem_singleton_iff.1 he]; exact ⟨le_rfl, one_pos⟩
  wf := fieldWF_mono (fun e he => by rw [mem_singleton_iff.1 he]; exact ⟨le_rfl, by norm_num⟩) (by norm_num) fieldWF_toy
  idfin := fun e he => by
    show FiniteDimensional ℂ (LinearMap.range ((ContinuousLinearMap.id ℂ (EOdd (1 / 25 : ℝ)) -
      ContinuousLinearMap.id ℂ (EOdd (1 / 25 : ℝ)) : EOdd (1 / 25 : ℝ) →L[ℂ] EOdd (1 / 25 : ℝ)) :
      EOdd (1 / 25 : ℝ) →ₗ[ℂ] EOdd (1 / 25 : ℝ)))
    rw [sub_self, ContinuousLinearMap.toLinearMap_zero, LinearMap.range_zero]
    infer_instance
  res := fun e he => by
    rw [mem_singleton_iff.1 he]
    simp only [Fodd_center, map_zero]
    exact norm_zero.le
  contr := fun e he => by rw [mem_singleton_iff.1 he]
  curv := fun e he x hx => by
    have : x = center := by simpa using mem_closedBall.1 hx
    subst this
    simp only [sub_self, ContinuousLinearMap.comp_zero, norm_zero, zero_mul]
    exact ContinuousLinearMap.opNorm_zero.le

end DSS.NKReal.Review
