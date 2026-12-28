import DSS.NKHypCurv4

/-!
# The contraction about the center at a node, and the norms at the center (#1329, leancurv4, proof/FORMAL.md rows 137 ff.)

`NKHypGrow.nodeBd_fixed` gives, for every `(e′, Y, ω)` in the node's reach, a `q`-Lipschitz self-map `Φ_{e′}(·; Y, ω)` of the ball `B(E₁, ε₁)` about the node's fixed point `E₁`.
`BallContr` (NKHypCurv3) asks for a ball about the center's fixed point `E₀` of `Φ(·; ω + δ h, Y + L h)` for every `‖h‖ < t`.
The two balls differ, and `reach_at` (about each point's own fixed point) does not serve. A ball `B(E₀, ε₁ − d₀)` about `E₀`, with `d₀ ≥ ‖E₀ − E₁‖`, lies in `B(E₁, ε₁)` and is mapped into itself
by every `Φ_h` exactly when `2 d₀ + step(0) ≤ (1 − q) ε₁` (`recenter`), with `d₀ = step(0) / (1 − q)` (`fix_dist_le`). The program's test is `step(0) < (1 − q) ε₁` only.
So the node's data prove `BallContr` under the named inequality `hrad`: `2 · step(0)/(1 − q) + step(0) ≤ (1 − q) ε₁` at every node.
-/

set_option linter.unusedSectionVars false
set_option maxHeartbeats 1600000

namespace DSS.NKHypCurv5

section Abstract

open Metric Set

variable {A : Type*} [NormedAddCommGroup A]

/-- A fixed point in the ball of a `q`-Lipschitz self-map is within `r / (1 − q)` of a point whose residual is at most `r`. -/
theorem fix_dist_le {Φ : A → A} {E₁ E₀ : A} {ε₁ q r : ℝ} (hq1 : q < 1)
    (hlip : ∀ E ∈ closedBall E₁ ε₁, ∀ E' ∈ closedBall E₁ ε₁, ‖Φ E - Φ E'‖ ≤ q * ‖E - E'‖)
    (hE₀ : E₀ ∈ closedBall E₁ ε₁) (hE₁ : E₁ ∈ closedBall E₁ ε₁) (hfix : Φ E₀ = E₀) (hres : ‖Φ E₁ - E₁‖ ≤ r) :
    ‖E₀ - E₁‖ ≤ r / (1 - q) := by
  rw [le_div_iff₀ (by linarith)]
  have h1 := hlip E₀ hE₀ E₁ hE₁
  rw [hfix] at h1
  have h2 : ‖E₀ - E₁‖ ≤ ‖E₀ - Φ E₁‖ + ‖Φ E₁ - E₁‖ := by
    calc ‖E₀ - E₁‖ = ‖(E₀ - Φ E₁) + (Φ E₁ - E₁)‖ := by congr 1; abel
      _ ≤ _ := norm_add_le _ _
  nlinarith [norm_nonneg (E₀ - E₁)]

/-- **The ball about a point near the node's fixed point.** If `Φ` is `q`-Lipschitz on `B(E₁, ε₁)`, `‖Φ E₁ − E₁‖ ≤ r`, `‖E₀ − E₁‖ ≤ d₀` and `2 d₀ + r ≤ (1 − q) ε₁`,
then `B(E₀, ε₁ − d₀)` is nonempty (`d₀ < ε₁`), is mapped into itself by `Φ` and `Φ` is `q`-Lipschitz on it. -/
theorem recenter {Φ : A → A} {E₁ E₀ : A} {ε₁ q r d₀ : ℝ} (hε : 0 < ε₁) (hq0 : 0 ≤ q)
    (hlip : ∀ E ∈ closedBall E₁ ε₁, ∀ E' ∈ closedBall E₁ ε₁, ‖Φ E - Φ E'‖ ≤ q * ‖E - E'‖)
    (hres : ‖Φ E₁ - E₁‖ ≤ r) (hd : ‖E₀ - E₁‖ ≤ d₀) (hc : 2 * d₀ + r ≤ (1 - q) * ε₁) :
    0 < ε₁ - d₀ ∧ MapsTo Φ (closedBall E₀ (ε₁ - d₀)) (closedBall E₀ (ε₁ - d₀)) ∧
      ∀ E ∈ closedBall E₀ (ε₁ - d₀), ∀ E' ∈ closedBall E₀ (ε₁ - d₀), ‖Φ E - Φ E'‖ ≤ q * ‖E - E'‖ := by
  have hr0 : 0 ≤ r := (norm_nonneg _).trans hres
  have hd0 : 0 ≤ d₀ := (norm_nonneg _).trans hd
  have hpos : 0 < ε₁ - d₀ := by nlinarith
  have hsub : closedBall E₀ (ε₁ - d₀) ⊆ closedBall E₁ ε₁ := fun E hE => by
    rw [mem_closedBall_iff_norm] at hE ⊢
    calc ‖E - E₁‖ = ‖(E - E₀) + (E₀ - E₁)‖ := by congr 1; abel
      _ ≤ ‖E - E₀‖ + ‖E₀ - E₁‖ := norm_add_le _ _
      _ ≤ ε₁ := by linarith
  have hE₀ : E₀ ∈ closedBall E₁ ε₁ := by
    rw [mem_closedBall_iff_norm]; linarith
  have hE₁ : E₁ ∈ closedBall E₁ ε₁ := mem_closedBall_self hε.le
  refine ⟨hpos, fun E hE => ?_, fun E hE E' hE' => hlip E (hsub hE) E' (hsub hE')⟩
  have hEb := hsub hE
  have h1 := hlip E hEb E₀ hE₀
  have h2 := hlip E₀ hE₀ E₁ hE₁
  rw [mem_closedBall_iff_norm] at hE ⊢
  have h3 : ‖Φ E - E₀‖ ≤ ‖Φ E - Φ E₀‖ + (‖Φ E₀ - Φ E₁‖ + ‖Φ E₁ - E₁‖ + ‖E₁ - E₀‖) := by
    calc ‖Φ E - E₀‖ = ‖(Φ E - Φ E₀) + ((Φ E₀ - Φ E₁) + (Φ E₁ - E₁) + (E₁ - E₀))‖ := by congr 1; abel
      _ ≤ ‖Φ E - Φ E₀‖ + ‖(Φ E₀ - Φ E₁) + (Φ E₁ - E₁) + (E₁ - E₀)‖ := norm_add_le _ _
      _ ≤ _ := by
        gcongr
        calc ‖(Φ E₀ - Φ E₁) + (Φ E₁ - E₁) + (E₁ - E₀)‖ ≤ ‖(Φ E₀ - Φ E₁) + (Φ E₁ - E₁)‖ + ‖E₁ - E₀‖ := norm_add_le _ _
          _ ≤ ‖Φ E₀ - Φ E₁‖ + ‖Φ E₁ - E₁‖ + ‖E₁ - E₀‖ := by gcongr; exact norm_add_le _ _
  rw [norm_sub_rev E₁ E₀] at h3
  nlinarith [norm_nonneg (E - E₀)]

/-- `recenter` in the form of `BallContr`: for `Φ_h` with the hypotheses of `recenter` there are `ε > 0` and `q < 1` with `Φ_h` mapping `B(E₀, ε)` into itself and `q`-Lipschitz there. -/
theorem recenter_ball {Φ : A → A} {E₁ E₀ : A} {ε₁ q r d₀ : ℝ} (hε : 0 < ε₁) (hq0 : 0 ≤ q) (hq1 : q < 1)
    (hlip : ∀ E ∈ closedBall E₁ ε₁, ∀ E' ∈ closedBall E₁ ε₁, ‖Φ E - Φ E'‖ ≤ q * ‖E - E'‖)
    (hres : ‖Φ E₁ - E₁‖ ≤ r) (hd : ‖E₀ - E₁‖ ≤ d₀) (hc : 2 * d₀ + r ≤ (1 - q) * ε₁) :
    ∃ (ε : ℝ) (q' : NNReal), 0 < ε ∧ q' < 1 ∧ MapsTo Φ (closedBall E₀ ε) (closedBall E₀ ε) ∧ LipschitzOnWith q' Φ (closedBall E₀ ε) := by
  obtain ⟨hpos, hm, hl⟩ := recenter hε hq0 hlip hres hd hc
  refine ⟨ε₁ - d₀, q.toNNReal, hpos, ?_, hm, LipschitzOnWith.of_dist_le_mul fun E hE E' hE' => ?_⟩
  · rw [← NNReal.coe_lt_coe, Real.coe_toNNReal _ hq0]; simpa using hq1
  · rw [dist_eq_norm, dist_eq_norm, Real.coe_toNNReal _ hq0]
    exact hl E hE E' hE'

end Abstract

end DSS.NKHypCurv5
