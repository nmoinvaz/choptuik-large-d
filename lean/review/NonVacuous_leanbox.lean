import DSS.NKBoxLocal
import DSS.NKColumns

/-!
#1329 (leanbox, rows 76 to 78): the hypotheses of `NKBoxLocal` hold somewhere. `NodeNums` at `e = 0` for the center `(Y, ω) = (0, 1)`: `Y = 0` gives `W = Z = P = 0`,
`Φ(E) = 0`, so every number is `0` and the ball `closedBall 0 1` is contracted with `q = 0`. From `lean/`:

    lake env lean review/NonVacuous_leanbox.lean        -- exit 0
-/

namespace DSS.NKBoxLocal

open DSS.NKAlgebra Metric Set

variable {ρ : ℝ} [Fact (0 < ρ)]

theorem nodeNums_toy : NodeNums ({0} : Set ℝ) (fun _ => (colW : EOdd ρ)) 0 0 0 0 := by
  have hθ : thetaX ρ ((colW : EOdd ρ) : XP ρ) = (0, 1) := by simp [colW]
  refine ⟨1, 0, 0, 1, 1, 0, 0, 0, 1, 0, one_ne_zero, ?_, by norm_num, by norm_num, by norm_num, one_pos, le_rfl, one_pos, ?_, ?_, ?_⟩
  · rw [hθ]; simp
  · intro e' he' _
    rw [show e' = 0 from he']
    simp [qb, e1]
  · intro e' he' _ y hy1 hy2
    rw [hθ] at hy1 hy2
    have h1 : y.1 = 0 := by simpa using hy1
    have h2 : y.2 = 1 := by
      have : ‖y.2 - 1‖ ≤ 0 := by simpa using hy2
      exact sub_eq_zero.1 (norm_le_zero_iff.1 this)
    rw [show e' = 0 from he']
    refine ⟨fun E _ => ?_, fun E _ => ?_, fun E _ => ?_, fun E hE => ?_⟩
    · simp [Wof, h1]
    · simp [Zof, Wof, h1]
    · simp [Pof, Zof, Wof, h1]
    · simpa using mem_closedBall_zero_iff.1 hE
  · intro e' he' _ y hy1 hy2
    rw [hθ] at hy1 hy2
    have h1 : y.1 = 0 := by simpa using hy1
    rw [show e' = 0 from he']
    simp [Phi, Pof, Zof, Wof, h1, Hop_zero]

end DSS.NKBoxLocal
