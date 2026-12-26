import DSS.NKBoxAllow
import DSS.NKColumnBound

/-!
# The columns on the box, in the formula of `nk_box.py` (proof/A_all.md §7; row 78; #1329)

`column_bound_prog_real`: with the numbers of the program's `join` (`most`, `τ`, `B`, `ϱ`, `d`, `N`, `cos' = cos(πd/(2N)) − d N 2⁻³⁰`,
`ε = 2Bϱ^{-d}/(ϱ − 1)`): the real column of `1 − X′F′` is at most `(most + τ + ε)/cos' + ε + τ` on the whole box. Hypotheses:
`CNums` (the numbers of `grow` on the ellipse), `B` on the ellipse, the node values `most`, and `τ` (`H` frozen above `N₀`).
-/

set_option linter.unusedSectionVars false

namespace DSS.NKColumnProg

open Metric Set DSS.NKCheb DSS.NKNodes DSS.NKBoxCover DSS.NKBoxAllow DSS.NKAlgebra DSS.NKComplexE DSS.NKComplexCol
  DSS.NKColumnBound

variable {ρ : ℝ} [Fact (0 < ρ)] {N₀ : ℕ} {x₀ : ℂ → S ρ × ℂ} {E₁ : S ρ} {ε₁ q R' : ℝ}

theorem column_bound_prog_real {ϱ c h : ℝ} (hϱ : 1 < ϱ) (hh : 0 < h) (hC : CNums N₀ (Ue ϱ c h) x₀ E₁ ε₁ q R')
    {Xh : ℂ → XP ρ →L[ℂ] XP ρ} (hX : DifferentiableOn ℂ Xh (Ell ϱ)) (hd : S ρ × ℂ) {N d : ℕ} (hN : 1 ≤ N)
    (hN1 : N ≤ 1000) (hdN : d < N) (hd1 : 1 ≤ d) {B most τ c₀ ε : ℝ}
    (hB : ∀ w ∈ Ell ϱ, ‖fcol ρ N₀ E₁ ε₁ Xh c h x₀ hd w‖ ≤ B) (colR : ℝ → XP ρ)
    (hτ : ∀ x : ℝ, |x| ≤ 1 → ‖colR x - fcol ρ N₀ E₁ ε₁ Xh c h x₀ hd (x : ℂ)‖ ≤ τ)
    (hnode : ∀ j < N, ‖colR (rnode N j)‖ ≤ most) (hc0 : 0 < c₀)
    (hc : c₀ + d * N * (2 : ℝ) ^ (-30 : ℤ) ≤ ezFactor N d) (hε : 2 * B * (ϱ⁻¹) ^ d / (ϱ - 1) ≤ ε) {x : ℝ} (hx : |x| ≤ 1) :
    ‖colR x‖ ≤ (most + τ + ε) / c₀ + ε + τ := by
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
