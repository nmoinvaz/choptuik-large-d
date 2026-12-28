import DSS.HorizonFlip
import DSS.HorizonFieldFlip

/-!
Axioms of the theorems of `DSS/HorizonFlip.lean`, `DSS/HorizonFieldFlip.lean` (#1329, leanhorizon3, proof/FORMAL.md rows 115 to 117). Run from `lean/` after `lake build`:

    lake env lean review/Axioms_leanhorizon3.lean

Every theorem must list only propext, Classical.choice and Quot.sound (`decide +kernel` adds none).
Made by `review/make_mustfail_leanhorizon3.py` from the sources.
-/

-- HorizonFlip
namespace DSS.HorizonFlip
open Set Filter Topology MeasureTheory Real intervalIntegral DSS.HorizonExponent DSS.HorizonResonant
noncomputable section
#print axioms Ea_pos
#print axioms Aint_hasDerivAt
#print axioms Ea_hasDerivAt
#print axioms Ea_continuous
#print axioms Ea_zero
#print axioms Ea_shift
#print axioms Jint_hasDerivAt
#print axioms Jint_continuous
#print axioms Jint_shift
#print axioms mA_hasDerivAt
#print axioms mA_zero
#print axioms mA_anti
#print axioms anti_unique
#print axioms Aint_abs_le
#print axioms Jint_abs_le
#print axioms mA_bound
#print axioms antiperiodic_solution
#print axioms anti_is_periodic_unique
#print axioms anti_forces_p
#print axioms res_E_period_h
#print axioms res_int_zero
#print axioms res_flip_periodic
#print axioms res_flip_bounded
end
end DSS.HorizonFlip

-- HorizonFieldFlip
namespace DSS.HorizonFieldFlip
open Set Filter Topology MeasureTheory Real intervalIntegral DSS.HorizonExponent DSS.HorizonPerturbed DSS.HorizonRate
  DSS.HorizonField DSS.HorizonFlip
noncomputable section
#print axioms uniform_bound_ps
#print axioms uniform_bound
#print axioms W_uniform
#print axioms P_uniform
#print axioms Ag_uniform
#print axioms Pf_uniform
#print axioms horizon_field_flip
#print axioms horizon_field_flip_uniform
#print axioms counterF_bound_pos
#print axioms pointwise_bound_not_enough
#print axioms rayℓ_continuous
#print axioms rayℓ_nonneg
#print axioms exp_ray
#print axioms ray_nonneg
#print axioms rayℓ_hasDerivAt
#print axioms instμ_continuous
#print axioms instPh_hasDerivAt
#print axioms mA_zero_data
#print axioms capstone_instance
#print axioms capstone_instance_uniform
#print axioms forcedP_continuous
#print axioms forcedP_anti
#print axioms forced_mean
#print axioms forcedB_pos
#print axioms forcedB_hasDerivAt
#print axioms forcedB_periodic
#print axioms forcedU_hasDerivAt
#print axioms exp_forcedU
#print axioms forcedU_continuous
#print axioms forcedKr_eq
#print axioms forcedℓ_nonneg
#print axioms forced_ray_nonneg
#print axioms forcedℓ_hasDerivAt
#print axioms forcedKr_continuous
#print axioms Ea_const_continuous
#print axioms forcedμ_continuous
#print axioms forcedPh_hasDerivAt
#print axioms forced_mP_ne_zero
#print axioms capstone_instance_forced
end
end DSS.HorizonFieldFlip

