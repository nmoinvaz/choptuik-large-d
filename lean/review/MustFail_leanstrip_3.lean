import DSS.StripLemma1
import DSS.StripStep2b
import DSS.StripCone

/-!
#1329 leanstrip: mutated statements of `DSS/StripLemma1.lean` (proof/FORMAL.md rows 79 to 81).
This file must NOT compile. From `lean/`:

    lake env lean review/MustFail_leanstrip_3.lean     -- exit 1, with 11 errors

Each `wrong_x`, declared in the namespace of the library's `x`, is its statement changed so that it is false or
unprovable (a changed constant, a dropped hypothesis), or, for a helper lemma, its conclusion with a false conjunct
`0 = 1` added. The proof is `apply x <;> assumption`, which cannot close it, so every break fails for that reason and
not because a name is unknown. Made by `review/gen_leanstrip.py`.
-/

set_option autoImplicit false

namespace DSS.Strip
open Real Set Filter Topology Metric MeasureTheory BoundedContinuousFunction
open DSS.EchoFreeContract (bfun)

theorem wrong_omegaML_one (M L : ℝ) (hM : 0 < M) (hL : 0 < L) :
    omegaML M L 1 = 1 := by
  apply omegaML_one <;> assumption

theorem wrong_control_slit_two_sides (M L : ℝ) (hM : 0 < M) (hL : 0 < L) :
    (∃ x y : ℝ, 0 < x ∧ x < 1 ∧ 1 < y ∧ omegaML M L (x : ℂ) = omegaML M L (y : ℂ)) ∧ (0 : ℕ) = 1 := by
  apply control_slit_two_sides <;> assumption

theorem wrong_ball_no_zero {ω : ℂ} {d : ℝ} (h : d ≤ ‖ω‖) :
    ((0 : ℂ) ∉ ball ω d) ∧ (0 : ℕ) = 1 := by
  apply ball_no_zero <;> assumption

theorem wrong_ball_no_slit {ω w : ℂ} {d : ℝ} (hre : ω.re ≤ 0) (hd : d ≤ ‖ω‖) (hw : w ∈ ball ω d) :
    (¬(w.im = 0 ∧ 0 ≤ w.re)) ∧ (0 : ℕ) = 1 := by
  apply ball_no_slit <;> assumption

theorem wrong_ball_slit_side {ω s w : ℂ} {d : ℝ} (hd : d ≤ ‖ω‖) (hs : s ∈ ball ω d) (hw : w ∈ ball ω d)
    (hs0 : s.im = 0) (hs1 : 0 ≤ s.re) (hw0 : w.im = 0) :
    (0 ≤ w.re) ∧ (0 : ℕ) = 1 := by
  apply ball_slit_side <;> assumption

theorem wrong_lemma1_pkg (M L : ℝ) (hM : 0 < M) (hL : 0 < L) {ω a b : ℂ} {d : ℝ} (hd : 0 < d)
    (hb : ‖b‖ = 1) (hω : 0 ≤ ((ω - a) / b).im) (Z : ℂ → ℂ) (Y : Set ℂ)
    (hcont : ContinuousOn Z Y)
    (hspec : ∀ w ∈ Y, Z w ∈ Hbar M L ∧ omegaML M L (Z w) = w ∧
      (w ∈ stripSet M L → 0 < (Z w).im) ∧ (w ∉ stripSet M L → (Z w).im = 0))
    (hdiffY : DifferentiableOn ℂ Z (stripSet M L ∩ Y))
    (hside : ∀ w ∈ ball ω d, 0 ≤ ((w - a) / b).im → w ∈ Y)
    (hline : ∀ w ∈ ball ω d, ((w - a) / b).im = 0 → w ∉ stripSet M L)
    (hopen : ∀ w ∈ ball ω d, 0 < ((w - a) / b).im → w ∈ stripSet M L)
    (h0 : (0 : ℂ) ∉ ball ω d) :
    ∃ F : ℂ → ℂ, DifferentiableOn ℂ F (ball ω d) ∧
      (∀ w ∈ ball ω d, 0 ≤ ((w - a) / b).im → F w = Z w) ∧
      ∀ c₀ : ℝ, (c₀ = 0 ∨ c₀ = -(L / M) ∨ c₀ = 1) → ‖deriv F ω / (Z ω - c₀)‖ ≤ 3 / d := by
  apply lemma1_pkg <;> assumption

theorem wrong_Zup_eq_Zst (M L : ℝ) (hM : 0 < M) (hL : 0 < L) {w : ℂ} (h1 : w ∈ Yup L) (h2 : w ∈ Yst M L) :
    (Zup M L w = Zst M L w) ∧ (0 : ℕ) = 1 := by
  apply Zup_eq_Zst <;> assumption

theorem wrong_Zlo_eq_Zst (M L : ℝ) (hM : 0 < M) (hL : 0 < L) {w : ℂ} (h1 : w ∈ Ylo M) (h2 : w ∈ Yst M L) :
    (Zlo M L w = Zst M L w) ∧ (0 : ℕ) = 1 := by
  apply Zlo_eq_Zst <;> assumption

theorem wrong_lemma1_up (M L : ℝ) (hM : 0 < M) (hL : 0 < L) {ω : ℂ} {d : ℝ} (hd : 0 < d) (hdω : d ≤ ‖ω‖)
    (hdL : 2 * d ≤ L * π) (hdM : 2 * d ≤ M * π) (h0 : 0 ≤ ω.im) (h1 : ω.im ≤ L * π) :
    ∃ F : ℂ → ℂ, DifferentiableOn ℂ F (ball ω d) ∧ F ω = Zup M L ω ∧
      (∀ w ∈ ball ω d, 0 < w.im → w.im < L * π → F w = Zup M L w) ∧
      ∀ c₀ : ℝ, (c₀ = 0 ∨ c₀ = -(L / M) ∨ c₀ = 1) → ‖deriv F ω / (Zup M L ω - c₀)‖ ≤ 3 / d := by
  apply lemma1_up <;> assumption

theorem wrong_lemma1_lo (M L : ℝ) (hM : 0 < M) (hL : 0 < L) {ω : ℂ} {d : ℝ} (hd : 0 < d) (hdω : d ≤ ‖ω‖)
    (hdL : 2 * d ≤ L * π) (hdM : 2 * d ≤ M * π) (h0 : -(M * π) ≤ ω.im) (h1 : ω.im ≤ 0) :
    ∃ F : ℂ → ℂ, DifferentiableOn ℂ F (ball ω d) ∧ F ω = Zlo M L ω ∧
      (∀ w ∈ ball ω d, -(M * π) < w.im → w.im < 0 → F w = Zlo M L w) ∧
      ∀ c₀ : ℝ, (c₀ = 0 ∨ c₀ = -(L / M) ∨ c₀ = 1) → ‖deriv F ω / (Zlo M L ω - c₀)‖ ≤ 3 / d := by
  apply lemma1_lo <;> assumption

theorem wrong_lemma1_st (M L : ℝ) (hM : 0 < M) (hL : 0 < L) {ω : ℂ} {d : ℝ} (hd : 0 < d) (hdω : d ≤ ‖ω‖)
    (hdN : 2 * d ≤ (M + L) * π) (hre : ω.re ≤ 0) (h0 : -(M * π) ≤ ω.im) (h1 : ω.im ≤ L * π) :
    ∃ F : ℂ → ℂ, DifferentiableOn ℂ F (ball ω d) ∧ F ω = Zst M L ω ∧
      (∀ w ∈ ball ω d, -(M * π) < w.im → w.im < L * π → F w = Zst M L w) ∧
      ∀ c₀ : ℝ, (c₀ = 0 ∨ c₀ = -(L / M) ∨ c₀ = 1) → ‖deriv F ω / (Zst M L ω - c₀)‖ ≤ 3 / d := by
  apply lemma1_st <;> assumption

end DSS.Strip
