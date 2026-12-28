import DSS.HorizonExponent
import DSS.HorizonPerturbed

/-!
Axioms of the theorems of `DSS/HorizonExponent.lean`, `DSS/HorizonPerturbed.lean` (#1329, leanhorizon, proof/FORMAL.md rows 109 to 111). Run from `lean/` after `lake build`:

    lake env lean review/Axioms_leanhorizon.lean

Every theorem must list only propext, Classical.choice and Quot.sound (`decide +kernel` adds none).
Made by `review/make_mustfail_leanhorizon.py` from the sources.
-/

-- HorizonExponent
namespace DSS.HorizonExponent
open Set Filter Topology MeasureTheory Real intervalIntegral
noncomputable section
#print axioms Phi_hasDerivAt
#print axioms Phi_continuous
#print axioms Pf_hasDerivAt
#print axioms Pf_continuous
#print axioms Pf_periodic
#print axioms Pf_bounded
#print axioms ode_full
#print axioms integral_c_sub
#print axioms hom_form
#print axioms K_form
#print axioms K_bounds
#print axioms free_form
#print axioms abs_mul_rpow
#print axioms rate_bounded
#print axioms rate_zero
#print axioms lam_eq
#print axioms exponent_bounded
#print axioms exponent_unique
#print axioms one_add_eps
#print axioms mean_g_eq
#print axioms mean_nonneg
#print axioms expA_period
#print axioms shift_hom
#print axioms periodic_unique
#print axioms m_decomp
#print axioms eps_mul
#print axioms eps_neg_iff
#print axioms eps_zero_iff
#print axioms eps_gt_neg_half
#print axioms eps_nonneg
#print axioms eps_pos
#print axioms slope_sq_integrable_gen
#print axioms slope_sq_integrable
#print axioms diff_hom
#print axioms note_form
#print axioms horizon_exponent
end
end DSS.HorizonExponent

-- HorizonPerturbed
namespace DSS.HorizonPerturbed
open Set Filter Topology MeasureTheory Real intervalIntegral DSS.HorizonExponent
noncomputable section
#print axioms ode_half
#print axioms int_abs_le
#print axioms int_pert
#print axioms perturbed_form
#print axioms perturbed_bounded
#print axioms perturbed_unique
#print axioms perturbed_bounded_K
end
end DSS.HorizonPerturbed

