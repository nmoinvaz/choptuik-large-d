import DSS

/-!
Axioms of the #1130 identities and their controls. Run from `lean/` after `lake build`:

    lake env lean review/Axioms1130.lean
-/

#print axioms DSS.MomentumConstraint.choptuik_identity
#print axioms DSS.MomentumConstraint.gundlach_identity
#print axioms DSS.MomentumConstraint.slaving_forms
#print axioms DSS.MomentumConstraint.hasDerivAt_B
#print axioms DSS.MomentumConstraint.hasDerivAt_resA
#print axioms DSS.MomentumConstraint.hasDerivAt_resS
#print axioms DSS.MomentumConstraint.hasDerivAt_hrhs
#print axioms DSS.MomentumConstraint.hasDerivAt_hrhsτ
#print axioms DSS.MomentumConstraint.hasDerivAt_flux
#print axioms DSS.MomentumConstraint.choptuik_hax
#print axioms DSS.MomentumConstraint.choptuik_haτ
#print axioms DSS.MomentumConstraint.gundlach_hsx
#print axioms DSS.MomentumConstraint.choptuik_fields
#print axioms DSS.MomentumConstraint.gundlach_fields
#print axioms DSS.MomentumConstraint.choptuik_control
#print axioms DSS.MomentumConstraint.gundlach_control
#print axioms DSS.MomentumConstraint.slaving_control
#print axioms DSS.MomentumConstraint.hasDerivAt_hrhs_control
#print axioms DSS.MomentumConstraint.hasDerivAt_flux_control
#print axioms DSS.MomentumConstraint.hasDerivAt_resA_control
#print axioms DSS.MomentumConstraint.hasDerivAt_resS_control
#print axioms DSS.MomentumConstraint.hasDerivAt_B_control
#print axioms DSS.MomentumConstraint.choptuik_hax_control
#print axioms DSS.MomentumConstraint.choptuik_haτ_control
#print axioms DSS.MomentumConstraint.gundlach_hsx_control
#print axioms DSS.MomentumConstraint.choptuik_fields_control
#print axioms DSS.MomentumConstraint.gundlach_fields_control
#print axioms DSS.FactoredGundlach.leading_balance
#print axioms DSS.FactoredGundlach.hasDerivAt_factor
#print axioms DSS.FactoredGundlach.phaseN_det
#print axioms DSS.FactoredGundlach.phaseN_det_real
#print axioms DSS.FactoredGundlach.phaseN_roots
#print axioms DSS.FactoredGundlach.phaseN_slow_null
#print axioms DSS.FactoredGundlach.phaseN_fast_null
#print axioms DSS.FactoredGundlach.band_det
#print axioms DSS.FactoredGundlach.band_singular
#print axioms DSS.FactoredGundlach.band_fast_null
#print axioms DSS.FactoredGundlach.centre_rows
#print axioms DSS.FactoredGundlach.hasDerivAt_rowGp
#print axioms DSS.FactoredGundlach.hasDerivAt_rowGm
#print axioms DSS.FactoredGundlach.centre_jet
#print axioms DSS.FactoredGundlach.muC_det
#print axioms DSS.FactoredGundlach.centre_exponents
#print axioms DSS.FactoredGundlach.centre_vector_one
#print axioms DSS.FactoredGundlach.centre_vector_two
#print axioms DSS.FactoredGundlach.leading_balance_control
#print axioms DSS.FactoredGundlach.phaseN_det_control
#print axioms DSS.FactoredGundlach.phaseN_roots_control
#print axioms DSS.FactoredGundlach.phaseN_fast_null_control
#print axioms DSS.FactoredGundlach.band_det_control
#print axioms DSS.FactoredGundlach.centre_rows_control
#print axioms DSS.FactoredGundlach.centre_exponents_control
#print axioms DSS.FactoredGundlach.centre_vector_one_control
#print axioms DSS.FactoredGundlach.hasDerivAt_factor_control
#print axioms DSS.FactoredGundlach.hasDerivAt_rowGp_control
#print axioms DSS.FactoredGundlach.hasDerivAt_rowGm_control
#print axioms DSS.FactoredGundlach.centre_jet_control
#print axioms DSS.MobiusForm.hasDerivAt_S0
#print axioms DSS.MobiusForm.hasDerivAt_E
#print axioms DSS.MobiusForm.exp_nS0
#print axioms DSS.MobiusForm.mobius_form
#print axioms DSS.MobiusForm.exp_nS0_mobius
#print axioms DSS.MobiusForm.mobius_form_control
#print axioms DSS.MobiusForm.hasDerivAt_S0_control
#print axioms DSS.MobiusForm.hasDerivAt_E_control
