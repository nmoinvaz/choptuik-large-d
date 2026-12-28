import DSS.HorizonResonant
import DSS.HorizonRate
import DSS.HorizonField

/-!
Axioms of the theorems of `DSS/HorizonResonant.lean`, `DSS/HorizonRate.lean`, `DSS/HorizonField.lean` (#1329, leanhorizon2, proof/FORMAL.md rows 112 to 114). Run from `lean/` after `lake build`:

    lake env lean review/Axioms_leanhorizon2.lean

Every theorem must list only propext, Classical.choice and Quot.sound (`decide +kernel` adds none).
Made by `review/make_mustfail_leanhorizon2.py` from the sources.
-/

-- HorizonResonant
namespace DSS.HorizonResonant
open Set Filter Topology MeasureTheory Real intervalIntegral DSS.HorizonExponent
noncomputable section
#print axioms forced_full
#print axioms res_E_periodic
#print axioms res_E_bounds
#print axioms res_h_periodic
#print axioms res_h_continuous
#print axioms res_int_h
#print axioms res_form
#print axioms resonant_periodic_iff
#print axioms resonant_linear
#print axioms resonant_unbounded
#print axioms resonant_log
end
end DSS.HorizonResonant

-- HorizonRate
namespace DSS.HorizonRate
open Set Filter Topology MeasureTheory Real intervalIntegral DSS.HorizonExponent DSS.HorizonPerturbed
noncomputable section
#print axioms Eint_pos
#print axioms Eint_zero
#print axioms Eint_hasDerivAt
#print axioms Eint_continuous
#print axioms var_const
#print axioms exp_int_le
#print axioms grow_of_g_le
#print axioms delta_bound
#print axioms delta_integrable
#print axioms delta_int_le
#print axioms int_c_sub_rate
#print axioms K_form_rate
#print axioms rate_K_bounds
#print axioms Eint_form
#print axioms E_K_eps
#print axioms Elo_pos
#print axioms Elo_le_Ehi
#print axioms E_K_bounds
#print axioms forced_tail
#print axioms tail_F_bound
#print axioms rate_C_nonneg
#print axioms w_deriv
#print axioms w_f_bound
#print axioms two_sided_of_close
#print axioms exp_tendsto_zero
#print axioms exp_small
#print axioms w_limit
#print axioms E_grow_neg
#print axioms m_limit_neg
#print axioms w_abs_le
#print axioms exp_int_pos
#print axioms tail_F_bound_up
#print axioms w_bound_gt_one
#print axioms w_bound_eq_one
#print axioms abs_tendsto_of_lower
#print axioms m_neg_diverges
#print axioms w_bound_lt_one
end
end DSS.HorizonRate

-- HorizonField
namespace DSS.HorizonField
open Set Filter Topology MeasureTheory Real intervalIntegral DSS.HorizonExponent DSS.HorizonPerturbed DSS.HorizonRate
noncomputable section
#print axioms exp_tail
#print axioms integrable_of_exp_dom
#print axioms ftc_tail
section Dist
variable {K : ℝ → ℝ} {c₁ c₂ a τ₀ : ℝ}
#print axioms K_pos_of_lo
#print axioms dist_bounds
#print axioms dist_K_bounds
end Dist
section Field
variable {K μ : ℝ → ℝ} {c₁ c₂ a τ₀ : ℝ}
#print axioms Kpow_bounds
#print axioms K_div_pow
#print axioms field_upper
#print axioms abs_int_eq_int_abs
#print axioms field_lower
#print axioms const_sign
#print axioms horizon_field
end Field
end
end DSS.HorizonField

