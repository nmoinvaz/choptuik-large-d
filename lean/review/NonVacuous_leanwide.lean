import DSS.NKWideContr
import DSS.NKWideTauNum

/-!
#1329 (leanwide, rows 82 to 84): two hypotheses of `wide_column` hold somewhere. At `e = 0` with the center `(Y, ω) = (0, 1)` (`colW`):
`fieldContrE_toy` is the field contraction (`q = 0`), and `fieldBd_toy` is the bundle `FieldBd` with every number `0` or `1`.
The full instance of `wide_column` is not made here: its elaboration passes 1600000 heartbeats.
From `lean/`:

    lake env lean review/NonVacuous_leanwide.lean        -- exit 0
-/

namespace DSS.NKWideBound

open DSS.NKAlgebra DSS.NKWide DSS.NKWideColumn DSS.NKWideDelta Metric Set Filter Topology

variable {ρ : ℝ} [Fact (0 < ρ)]

theorem fieldContrE_toy : FieldContrE ({0} : Set ℝ) 0 (thetaX ρ ((colW : EOdd ρ) : XP ρ)) (0 : S ρ) 1 0 := by
  have hθ : thetaX ρ ((colW : EOdd ρ) : XP ρ) = (0, 1) := by simp [colW]
  rw [hθ]
  have hPhi : ∀ (ω : ℂ) (Y E : S ρ), Phi ρ 0 ω Y E = (1 / 2 : ℂ) • (Y * Y) := fun ω Y E => Phi_zero ρ ω Y E
  refine ⟨⟨by simp, by simp, one_pos, by rw [hPhi]; simp, ?_⟩, ?_⟩
  · have h1 : ∀ᶠ y : S ρ × ℂ in 𝓝 ((0 : S ρ), (1 : ℂ)), ‖y.1‖ ≤ 1 := by
      have : Tendsto (fun y : S ρ × ℂ => ‖y.1‖) (𝓝 ((0 : S ρ), (1 : ℂ))) (𝓝 0) := by
        simpa using (continuous_fst.norm.tendsto ((0 : S ρ), (1 : ℂ)))
      exact this.eventually (ge_mem_nhds one_pos)
    filter_upwards [h1] with y hy
    refine ⟨fun E _ => ?_, ?_⟩
    · rw [hPhi, mem_closedBall_zero_iff, norm_smul]
      have : ‖(1 / 2 : ℂ)‖ = 1 / 2 := by simp
      rw [this]
      calc 1 / 2 * ‖y.1 * y.1‖ ≤ 1 / 2 * (‖y.1‖ * ‖y.1‖) := by gcongr; exact norm_mul_le _ _
        _ ≤ 1 := by nlinarith [norm_nonneg y.1]
    · have : ∀ E E' : S ρ, Phi ρ 0 y.2 y.1 E = Phi ρ 0 y.2 y.1 E' := fun E E' => by rw [hPhi, hPhi]
      exact LipschitzOnWith.of_dist_le_mul fun E _ E' _ => by simp [this E E']
  · filter_upwards [self_mem_nhdsWithin] with e' he'
    have : e' = 0 := he'
    subst this
    refine ⟨fun E _ => ?_, ?_⟩
    · rw [hPhi]; simp
    · have : ∀ E E' : S ρ, Phi ρ 0 (1 : ℂ) 0 E = Phi ρ 0 (1 : ℂ) 0 E' := fun E E' => by rw [hPhi, hPhi]
      exact LipschitzOnWith.of_dist_le_mul fun E _ E' _ => by simp [this E E']

theorem bd_one {r σ : ℝ} : Bd (uW r σ) 1 (1 : S ρ) := by
  classical
  intro F
  have hk : ∀ q : Idx, Alg.coef q (1 : S ρ) = if q = 0 then 1 else 0 := by
    intro q
    have : (1 : S ρ) = ((1 : Fin1 (wt ρ 0)) : S ρ) := rfl
    rw [this, Alg.coef_coe, Fin1.one_eq]
    simp [Fin1.cf_single, Finsupp.single_apply, eq_comm]
  simp only [hk]
  have hv : uW r σ 0 = 1 := by simp [uW]
  calc ∑ q ∈ F, ‖(if q = 0 then (1 : ℂ) else 0)‖ * uW r σ q ≤ ∑ q ∈ F, (if q = 0 then uW r σ q else 0) := by
        refine Finset.sum_le_sum fun q _ => ?_
        split_ifs <;> simp
    _ ≤ 1 := by
        rw [Finset.sum_ite_eq']
        split_ifs
        · rw [hv]
        · exact zero_le_one

theorem fieldBd_toy {r : ℝ} (σ : ℝ) : FieldBd r σ 0 (1 : ℂ) (0 : S ρ) (0 : S ρ) 1 0 0 0 0 0 := by
  have hc : cOf ρ (0 : S ρ) = 1 := by simp [cOf]
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩
  · rw [hc]; exact bd_one
  · simp [Wof]; exact Bd.zero le_rfl
  · simp [Gof, Zof, Wof]; exact Bd.zero le_rfl
  · simp; exact Bd.zero le_rfl
  · simp [Z1of, Zof, Wof, e1]; exact Bd.zero le_rfl
  · simp [R1of, e1]; exact Bd.zero le_rfl


end DSS.NKWideBound
