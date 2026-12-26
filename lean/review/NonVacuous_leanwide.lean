import DSS.NKWideContr
import DSS.NKWideTauNum

/-!
#1329 (leanwide, rows 82 to 84): the hypotheses of `wide_column` hold somewhere. At `e = 0` with the center `(Y, ω) = (0, 1)` (`colW`):
`Y = 0` gives `c = 1`, `W = Z = G = P = 0`, `Φ(E) = 0`, so the field contracts with `q = 0` and every number of the bundles is `0` or `1`;
`X` is the identity, `wX = 1`, `aw = 1`, and the column `(0, 9)` is bounded by `wideNum`. From `lean/`:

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

set_option maxHeartbeats 1600000 in
/-- **`wide_column` applies**: at `e = 0`, center `colW`, `X = 1`, the column `(0, 9)` is bounded by `ρ⁰ · wideNum`. -/
theorem wide_column_toy :
    ‖(ContinuousLinearMap.id ℂ (EOdd ρ) - (fun _ : ℝ => ContinuousLinearMap.id ℂ (EOdd ρ)) 0 ∘L
        DSS.NKConcrete.dFodd (fun e => parityPres e) 0 (colW : EOdd ρ)) (colY ((0 : ℕ), (9 : ℤ)) (by decide))‖ ≤
      ρ ^ ((0 : ℕ), (9 : ℤ)).1 * wideNum ρ 2 5 7 3 1 0 2 1 0 0 0 0 0 1 0 0 0 0 0 (fun _ => opB ρ 1 0 0 0 0 0) (fun _ => 1) := by
  have hθ : thetaX ρ ((colW : EOdd ρ) : XP ρ) = (0, 1) := by simp [colW]
  have hρ : 0 < ρ := Fact.out
  have hF0 : FieldBd ρ 0 0 ((1 : ℝ) : ℂ) (thetaX ρ ((colW : EOdd ρ) : XP ρ)).1 (0 : S ρ) 1 0 0 0 0 0 := by
    rw [hθ]; simpa using fieldBd_toy (ρ := ρ) (r := ρ) 0
  have hFx : FieldBd (ρ * 2) 0 0 ((1 : ℝ) : ℂ) (thetaX ρ ((colW : EOdd ρ) : XP ρ)).1 (0 : S ρ) 1 0 0 0 0 0 := by
    rw [hθ]; simpa using fieldBd_toy (ρ := ρ) (r := ρ * 2) 0
  refine wide_column (P := {0}) (fun e => parityPres e) (e := 0) (ef := 0) le_rfl le_rfl fieldContrE_toy (ω := 1) one_ne_zero
    (by rw [hθ]; simp) (wf := 1) one_pos (by simp) (fun _ => ContinuousLinearMap.id ℂ (EOdd ρ)) (wX := fun _ => 1)
    (fun _ => zero_le_one) 2 5 7 3 (by norm_num) (fun v _ _ => rfl) (fun p hp _ => by simp [norm_colY]) ((0 : ℕ), (9 : ℤ))
    (by decide) (by norm_num) (by norm_num) (aw := fun _ => 1) (fun _ => zero_le_one) ?_ hF0 (by simp [qB]) (x' := 2) (by norm_num) hFx
    (by simp [qB]) (mv := fun _ => opB ρ 1 0 0 0 0 0) ?_
  · intro p _ hp
    have h1 : 1 / dn p.1 p.2 1 ≤ 1 := by
      rw [div_le_one (dn_pos _ _ _)]
      have := two_j_le_dn p.1 p.2 1
      have : (1 : ℝ) ≤ 2 * (p.1 : ℝ) + 1 := by linarith [(Nat.cast_nonneg p.1 : (0 : ℝ) ≤ p.1)]
      linarith [two_j_le_dn p.1 p.2 1]
    simpa using h1
  · intro n
    exact ⟨0, 1, 0, 0, 0, 0, 0, le_rfl, by rw [hθ]; simpa using fieldBd_toy (ρ := ρ) (r := ρ) 0, by simp [qB], by simp⟩

end DSS.NKWideBound
