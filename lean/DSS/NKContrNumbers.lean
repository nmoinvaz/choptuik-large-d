import DSS.NKColumnProg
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

end DSS.NKContrNumbers
