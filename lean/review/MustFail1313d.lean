import DSS

/-!
#1313: 6 mutated statements under the proof scripts of the true ones in `DSS/FreeFieldFacts.lean` (the two free-field
facts, proof/FORMAL.md row 51). This file must NOT compile. From `lean/`:

    lake env lean review/MustFail1313d.lean     -- exit 1, with 6 errors

It shows that those proof scripts do not close a false goal. Each mutation changes only the statement, as the
`wrong_*` name says: `wrong_x` in namespace N breaks `N.x`. The controls of the library file are proved false there and
are not broken here. Made by copying the true theorems and changing one thing in each statement (n = 2 for n = 1, the
conclusion C(1, s) ≠ 0 turned into = 0, the power N + 1 cut to N, ...).
-/

set_option autoImplicit false

namespace DSS.FreeFieldFacts

open Complex Filter Topology Finset

open DSS.FreeFieldFacts

noncomputable section

theorem wrong_C1_eq_Cns (s : ℂ) : C1 s = DSS.Proposition2.Cns 2 s := by
  unfold C1 DSS.Proposition2.Cns
  have h1 : ((((1 : ℕ) : ℂ) + 1) / 2) = 1 := by norm_num
  have h2 : s + 1 - (((1 : ℕ) : ℂ)) / 2 = s + 1 / 2 := by push_cast; ring
  have h3 : (2 + s) / 2 = 1 + s / 2 := by ring
  rw [h1, h2, h3, Complex.Gamma_one]
  ring

theorem wrong_C1_ne_zero (w : ℝ) (hw : w ≠ 0) (μ : ℤ) (hμ : Odd μ) :
    let s : ℂ := ((μ * w : ℝ) : ℂ) * I
    (∀ k : ℕ, s + 1 / 2 ≠ -k) ∧ (∀ k : ℕ, (1 + s) / 2 ≠ -k) ∧ (∀ k : ℕ, 1 + s / 2 ≠ -k) ∧
      DifferentiableAt ℂ Gamma (s + 1 / 2) ∧ DifferentiableAt ℂ Gamma ((1 + s) / 2) ∧
      DifferentiableAt ℂ Gamma (1 + s / 2) ∧ Gamma (s + 1 / 2) ≠ 0 ∧ Gamma ((1 + s) / 2) ≠ 0 ∧
      Gamma (1 + s / 2) ≠ 0 ∧ C1 s = 0 := by
  intro s
  have hμ0 : (μ : ℝ) ≠ 0 := by
    have : μ ≠ 0 := by rintro rfl; simp at hμ
    exact_mod_cast this
  have him : (μ : ℝ) * w ≠ 0 := mul_ne_zero hμ0 hw
  have h1 : ∀ k : ℕ, s + 1 / 2 ≠ -k := DSS.Proposition2.not_pole_of_im (by simp [s, him])
  have h2 : ∀ k : ℕ, (1 + s) / 2 ≠ -k := DSS.Proposition2.not_pole_of_im (by simp [s, him])
  have h3 : ∀ k : ℕ, 1 + s / 2 ≠ -k := DSS.Proposition2.not_pole_of_im (by simp [s, him])
  refine ⟨h1, h2, h3, Complex.differentiableAt_Gamma _ h1, Complex.differentiableAt_Gamma _ h2,
    Complex.differentiableAt_Gamma _ h3, Gamma_ne_zero h1, Gamma_ne_zero h2, Gamma_ne_zero h3, ?_⟩
  unfold C1
  exact div_ne_zero (Gamma_ne_zero h1) (mul_ne_zero (Gamma_ne_zero h2) (Gamma_ne_zero h3))

section series

variable {𝕜 : Type*} [NormedField 𝕜]

theorem wrong_binom_series (N : ℕ) {l : 𝕜} (hl : ‖l‖ < 1) :
    HasSum (fun j : ℕ => ((N + j).choose N : 𝕜) * l ^ j) (((1 - l)⁻¹) ^ N) := by
  have h := hasSum_choose_mul_geometric_of_norm_lt_one' N hl
  rw [Ring.inverse_eq_inv'] at h
  simpa [add_comm] using h

theorem wrong_binom_series_zpow (N : ℕ) {l : 𝕜} (hl : ‖l‖ < 1) :
    HasSum (fun j : ℕ => ((N + j).choose N : 𝕜) * l ^ j) ((1 - l) ^ (-(N : ℤ))) := by
  rw [show (-((N : ℤ) + 1)) = -((N + 1 : ℕ) : ℤ) by push_cast; ring, zpow_neg, zpow_natCast, ← inv_pow]
  exact binom_series N hl

theorem wrong_binom_series_ge (N : ℕ) {l : 𝕜} (hl : ‖l‖ < 1) :
    HasSum (fun k : ℕ => if N ≤ k then (k.choose N : 𝕜) * l ^ (k - N) else 0) (((1 - l)⁻¹) ^ N) := by
  set f : ℕ → 𝕜 := fun k => if N ≤ k then (k.choose N : 𝕜) * l ^ (k - N) else 0 with hfdef
  have hf : ∑ i ∈ Finset.range N, f i = 0 :=
    Finset.sum_eq_zero (fun i hi => by simp [hfdef, not_le.2 (Finset.mem_range.1 hi)])
  refine (hasSum_nat_add_iff' N).1 ?_
  rw [hf, sub_zero]
  convert binom_series N hl using 1
  ext j
  simp [hfdef, add_comm]

end series

theorem wrong_half_series (N : ℕ) :
    HasSum (fun j : ℕ => ((N + j).choose N : ℝ) * (1 / 2) ^ j) (2 ^ N) := by
  have := binom_series N (l := (1 / 2 : ℝ)) (by norm_num [abs_of_pos])
  convert this using 2
  norm_num

end

end DSS.FreeFieldFacts
