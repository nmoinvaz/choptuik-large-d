import DSS.NKColumnProg
import DSS.NKHigh
import DSS.NKColumns
import DSS.NKFinalSmooth

/-!
# `BoxHyp.contr` from the numbers of the program (proof/A_all.md §3, §7; row 78; #1329)

`unit_col_bound`: for a column `v ∈ EOdd` (a unit vector), the real column `(1 − X(e) dF(e, x₀(e))) v` is at most
`(most + τ + ε)/c₀ + ε + τ` at every `e = c + h x`, `|x| ≤ 1` (`column_bound_prog_real`, with `colR` the real column).

`contr_of_numbers`: if every column of `Near` (a set of indices, the program's `j ≤ J+1`, `|μ| ≤ M₂`) is bounded by `Znear ρ^j`,
every other column by `Zfar ρ^j` and the column of `ω` by `Zw` at every `e` of the box, then `‖1 − X dF‖ ≤ max(Znear, Zfar, Zw)`:
the note's `Z ≤ max(block columns, high, wide)`. `Zfar` is the program's `max(high, wide)`: the far columns are a hypothesis here
(the bounds of the note's §3 "High powers" and "High harmonics"; not in Lean).
-/

set_option linter.unusedSectionVars false

namespace DSS.NKContrNumbers

open Metric Set DSS.NKCheb DSS.NKNodes DSS.NKBoxCover DSS.NKBoxAllow DSS.NKAlgebra DSS.NKConcrete DSS.NKReal DSS.NKComplexE
  DSS.NKComplexCol DSS.NKColumnBound DSS.NKColumnProg

variable {ρ : ℝ} [Fact (0 < ρ)]

/-- The real column `(1 − X(e) dF(e, x₀(e))) v`. -/
noncomputable def colV (X : ℝ → EOdd ρ →L[ℂ] EOdd ρ) (x₀R : ℝ → EOdd ρ) (e : ℝ) (v : EOdd ρ) : EOdd ρ :=
  (ContinuousLinearMap.id ℂ (EOdd ρ) - X e ∘L dFodd (fun e => parityPres e) e (x₀R e)) v

/-- **A unit column on the whole box**, in the program's formula (`column_bound_prog_real` for the real column). -/
theorem unit_col_bound {N₀ : ℕ} {x₀ : ℂ → S ρ × ℂ} {E₁ : S ρ} {ε₁ q R' : ℝ} {ϱ c h : ℝ} (hϱ : 1 < ϱ) (hh : 0 < h)
    (hC : CNums N₀ (Ue ϱ c h) x₀ E₁ ε₁ q R') {Xh : ℂ → XP ρ →L[ℂ] XP ρ} (hX : DifferentiableOn ℂ Xh (Ell ϱ))
    (X : ℝ → EOdd ρ →L[ℂ] EOdd ρ) (x₀R : ℝ → EOdd ρ) (v : EOdd ρ) {N d : ℕ} (hN : 1 ≤ N) (hN1 : N ≤ 1000)
    (hdN : d < N) (hd1 : 1 ≤ d) {B most τ c₀ ε : ℝ}
    (hB : ∀ w ∈ Ell ϱ, ‖fcol ρ N₀ E₁ ε₁ Xh c h x₀ (thetaX ρ (v : XP ρ)) w‖ ≤ B)
    (hτ : ∀ x : ℝ, |x| ≤ 1 → ‖((colV X x₀R (c + h * x) v : EOdd ρ) : XP ρ) -
      fcol ρ N₀ E₁ ε₁ Xh c h x₀ (thetaX ρ (v : XP ρ)) (x : ℂ)‖ ≤ τ)
    (hnode : ∀ j < N, ‖((colV X x₀R (c + h * rnode N j) v : EOdd ρ) : XP ρ)‖ ≤ most) (hc0 : 0 < c₀)
    (hc : c₀ + d * N * (2 : ℝ) ^ (-30 : ℤ) ≤ ezFactor N d) (hε : 2 * B * (ϱ⁻¹) ^ d / (ϱ - 1) ≤ ε) {x : ℝ} (hx : |x| ≤ 1) :
    ‖colV X x₀R (c + h * x) v‖ ≤ (most + τ + ε) / c₀ + ε + τ :=
  column_bound_prog_real hϱ hh hC hX (thetaX ρ (v : XP ρ)) hN hN1 hdN hd1 hB
    (fun x : ℝ => ((colV X x₀R (c + h * x) v : EOdd ρ) : XP ρ)) hτ hnode hc0 hc hε hx

/-- **`Z ≤ max(block columns, high, wide)`**: `BoxHyp.contr` from the bounds of the columns. -/
theorem contr_of_numbers (X : ℝ → EOdd ρ →L[ℂ] EOdd ρ) (x₀R : ℝ → EOdd ρ) (P : Set ℝ) (Near : Set Idx)
    {Znear Zfar Zw : ℝ}
    (hnear : ∀ (p : Idx) (hp : ¬ Even p.2), p ∈ Near → ∀ e ∈ P, ‖colV X x₀R e (colY p hp)‖ ≤ Znear * ρ ^ p.1)
    (hfar : ∀ (p : Idx) (hp : ¬ Even p.2), p ∉ Near → ∀ e ∈ P, ‖colV X x₀R e (colY p hp)‖ ≤ Zfar * ρ ^ p.1)
    (hω : ∀ e ∈ P, ‖colV X x₀R e colW‖ ≤ Zw) :
    ∀ e ∈ P, ‖ContinuousLinearMap.id ℂ (EOdd ρ) - X e ∘L dFodd (fun e => parityPres e) e (x₀R e)‖ ≤
      max (max Znear Zfar) Zw := by
  intro e he
  have hρ : ∀ p : Idx, 0 < ρ ^ p.1 := fun p => pow_pos (Fact.out (p := 0 < ρ)) _
  have hZw : 0 ≤ Zw := (norm_nonneg _).trans (hω e he)
  refine contr_of_columns (X e) (dFodd (fun e => parityPres e) e (x₀R e)) ((hZw.trans (le_max_right _ _))) (fun p hp => ?_)
    (hω e he |>.trans (le_trans (le_max_right _ _) le_rfl))
  by_cases hn : p ∈ Near
  · exact (hnear p hp hn e he).trans (mul_le_mul_of_nonneg_right ((le_max_left _ _).trans (le_max_left _ _)) (hρ p).le)
  · exact (hfar p hp hn e he).trans (mul_le_mul_of_nonneg_right ((le_max_right _ _).trans (le_max_left _ _)) (hρ p).le)

/-- The note's `high` for the numbers `cn, Wn, Gn, y1, z1, qq` and the largest `e`, `ef`, at the powers `≥ J + 2`
(nk_point.py:348, without the rounding term). -/
noncomputable def zHigh (ρ : ℝ) (J : ℕ) (ef cn Wn Gn y1 z1 qq : ℝ) : ℝ :=
  (1 / (2 * ((J + 1 : ℕ) : ℝ) + 1) + ef) *
    (cn ^ 2 / ρ + ((y1 + z1 * cn / ρ) / (1 - qq)) * (cn * Wn + ρ * Gn) / (2 * (((J + 1 : ℕ) : ℝ) + 2)))

/-- **`Z ≤ max(block columns, high, wide)`, with `high` from the norms of the fields**: the columns at the powers `≥ J + 2`
(`high_column_nums`), the near columns (`j ≤ J + 1`, `|μ| ≤ M₂`, `Znear`), the columns at high harmonics (`j ≤ J + 1`, `|μ| > M₂`,
`Zwide`) and the column of `ω` (`Zw`) bound `‖1 − X dF‖` at every `e` of `P`. Hypotheses: at each `e` a contracted ball of the
field with `q ≤ qq` and the norms `cn, Wn, Gn, y1, z1`; `ω` real; `X` the identity on the vectors of order `J + 1` with no `ω`
part; and the bounds `Znear`, `Zwide`, `Zw` (the program's block columns, `wide` and the column of `ω`). -/
theorem contr_of_near_high_wide (X : ℝ → EOdd ρ →L[ℂ] EOdd ρ) (x₀R : ℝ → EOdd ρ) (P : Set ℝ)
    (J M₂ : ℕ) {ef cn Wn Gn y1 z1 qq Znear Zwide Zw : ℝ} (hqq : qq < 1)
    (he : ∀ e ∈ P, 0 ≤ e ∧ e ≤ ef)
    (hF : ∀ e ∈ P, ∃ (E₀ : S ρ) (ε : ℝ) (q : NNReal) (ω : ℝ), ω ≠ 0 ∧ (thetaX ρ (x₀R e : XP ρ)).2 = (ω : ℂ) ∧
      FieldContrE P e (thetaX ρ (x₀R e : XP ρ)) E₀ ε q ∧ (q : ℝ) ≤ qq ∧ ‖cOf ρ E₀‖ ≤ cn ∧
      ‖Wof ρ (thetaX ρ (x₀R e : XP ρ)).1 E₀‖ ≤ Wn ∧
      ‖Gof ρ (thetaX ρ (x₀R e : XP ρ)).2 (thetaX ρ (x₀R e : XP ρ)).1 E₀‖ ≤ Gn ∧
      ‖(1 + (e1 e : ℂ) • (uEl ρ * E₀)) * (thetaX ρ (x₀R e : XP ρ)).1‖ ≤ y1 ∧
      ‖(1 + (e1 e : ℂ) • (uEl ρ * E₀)) * ((e : ℂ) • (uEl ρ * Zof ρ (thetaX ρ (x₀R e : XP ρ)).2
        (thetaX ρ (x₀R e : XP ρ)).1 E₀))‖ ≤ z1)
    (hX : ∀ e ∈ P, ∀ v : EOdd ρ, DSS.NKAlgebra.Van (J + 1) (thetaX ρ (v : XP ρ)).1 → (thetaX ρ (v : XP ρ)).2 = 0 → X e v = v)
    (hnear : ∀ (p : Idx) (hp : ¬ Even p.2), p.1 ≤ J + 1 → (p.2).natAbs ≤ M₂ → ∀ e ∈ P,
      ‖colV X x₀R e (colY p hp)‖ ≤ Znear * ρ ^ p.1)
    (hwide : ∀ (p : Idx) (hp : ¬ Even p.2), p.1 ≤ J + 1 → M₂ < (p.2).natAbs → ∀ e ∈ P,
      ‖colV X x₀R e (colY p hp)‖ ≤ Zwide * ρ ^ p.1)
    (hω : ∀ e ∈ P, ‖colV X x₀R e colW‖ ≤ Zw) :
    ∀ e ∈ P, ‖ContinuousLinearMap.id ℂ (EOdd ρ) - X e ∘L dFodd (fun e => parityPres e) e (x₀R e)‖ ≤
      max (max Znear Zwide) (max (zHigh ρ J ef cn Wn Gn y1 z1 qq) Zw) := by
  have hρ : 0 < ρ := Fact.out
  have hnear' : ∀ (p : Idx) (hp : ¬ Even p.2), p ∈ {p : Idx | p.1 ≤ J + 1} → ∀ e ∈ P,
      ‖colV X x₀R e (colY p hp)‖ ≤ max Znear Zwide * ρ ^ p.1 := by
    intro p hp hpJ e he'
    have hpJ' : p.1 ≤ J + 1 := hpJ
    have hρp : 0 ≤ ρ ^ p.1 := (pow_pos hρ _).le
    by_cases hm : (p.2).natAbs ≤ M₂
    · exact (hnear p hp hpJ' hm e he').trans (mul_le_mul_of_nonneg_right (le_max_left _ _) hρp)
    · exact (hwide p hp hpJ' (by omega) e he').trans (mul_le_mul_of_nonneg_right (le_max_right _ _) hρp)
  have hfar' : ∀ (p : Idx) (hp : ¬ Even p.2), p ∉ {p : Idx | p.1 ≤ J + 1} → ∀ e ∈ P,
      ‖colV X x₀R e (colY p hp)‖ ≤ zHigh ρ J ef cn Wn Gn y1 z1 qq * ρ ^ p.1 := by
    intro p hp hpJ e he'
    have hpJ' : J + 2 ≤ p.1 := by
      have : ¬ p.1 ≤ J + 1 := hpJ
      omega
    obtain ⟨E₀, ε, q, ω, hω0, hxω, hFc, hq, hc, hW, hG, hy, hz⟩ := hF e he'
    have hk : DSS.NKAlgebra.Van (J + 1 + 1) (thetaX ρ ((colY p hp : EOdd ρ) : XP ρ)).1 := by
      intro j hj μ
      have : p ≠ (j, μ) := fun h => by
        have h1 := congrArg Prod.fst h
        simp only at h1
        omega
      simp only [colY, ContinuousLinearEquiv.apply_symm_apply, Alg.coef_coe, Fin1.cf_single, Finsupp.single_apply]
      simp [this]
    have hk2 : (thetaX ρ ((colY p hp : EOdd ρ) : XP ρ)).2 = 0 := by
      simp [colY]
    have h1 := DSS.NKHigh.high_column_nums (fun e => parityPres e) (he e he').1 hFc hω0 hxω (X e) (m := J + 1) (hX e he') (colY p hp) hk hk2
      hc hW hG hy hz
    have hnk : ‖(thetaX ρ ((colY p hp : EOdd ρ) : XP ρ)).1‖ = ρ ^ p.1 := by
      have h2 := norm_colY (ρ := ρ) p hp
      have h3 : ‖(colY p hp : EOdd ρ)‖ = ‖((colY p hp : EOdd ρ) : XP ρ)‖ := rfl
      rw [h3, norm_XP, hk2, norm_zero, add_zero] at h2
      exact h2
    rw [hnk] at h1
    refine h1.trans (mul_le_mul_of_nonneg_right ?_ (pow_pos hρ _).le)
    unfold zHigh
    have hqnn : (0 : ℝ) ≤ q := q.2
    have hq1 : (q : ℝ) < 1 := hFc.toFieldContr.q_lt
    have hcn : 0 ≤ cn := (norm_nonneg _).trans hc
    have hWn : 0 ≤ Wn := (norm_nonneg _).trans hW
    have hGn : 0 ≤ Gn := (norm_nonneg _).trans hG
    have hy0 : 0 ≤ y1 := (norm_nonneg _).trans hy
    have hz0 : 0 ≤ z1 := (norm_nonneg _).trans hz
    have hd : (y1 + z1 * cn / ρ) / (1 - (q : ℝ)) ≤ (y1 + z1 * cn / ρ) / (1 - qq) :=
      div_le_div_of_nonneg_left (by positivity) (by linarith) (by linarith)
    have hee := (he e he').2
    have he0 := (he e he').1
    push_cast
    have hJ0 : (0 : ℝ) ≤ 1 / (2 * ((J : ℝ) + 1) + 1) := by positivity
    refine mul_le_mul (add_le_add le_rfl hee) (add_le_add le_rfl ?_) ?_ (by linarith)
    · exact div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_right hd (by positivity)) (by positivity)
    · have : 0 ≤ (y1 + z1 * cn / ρ) / (1 - (q : ℝ)) := by
        have : 0 < 1 - (q : ℝ) := by linarith
        positivity
      positivity
  have := contr_of_numbers X x₀R P {p : Idx | p.1 ≤ J + 1} (Znear := max Znear Zwide)
    (Zfar := zHigh ρ J ef cn Wn Gn y1 z1 qq) (Zw := Zw) hnear' hfar' hω
  intro e he'
  refine (this e he').trans ?_
  simp only [max_assoc]; exact le_rfl

end DSS.NKContrNumbers
