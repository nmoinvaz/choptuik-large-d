import DSS

/-!
Axioms of the #1130 identities and their controls. Run from `lean/` after `lake build`:

    lake env lean review/Axioms1130.lean
-/

#print axioms DSS.MomentumConstraint.formA_identity
#print axioms DSS.MomentumConstraint.formS_identity
#print axioms DSS.MomentumConstraint.slaving_forms
#print axioms DSS.MomentumConstraint.hasDerivAt_B
#print axioms DSS.MomentumConstraint.hasDerivAt_resA
#print axioms DSS.MomentumConstraint.hasDerivAt_resS
#print axioms DSS.MomentumConstraint.formA_control
#print axioms DSS.MomentumConstraint.formS_control
#print axioms DSS.MomentumConstraint.slaving_control
#print axioms DSS.FactoredFormS.leading_balance
#print axioms DSS.FactoredFormS.hasDerivAt_factor
#print axioms DSS.FactoredFormS.phaseN_det
#print axioms DSS.FactoredFormS.phaseN_det_real
#print axioms DSS.FactoredFormS.phaseN_roots
#print axioms DSS.FactoredFormS.phaseN_slow_null
#print axioms DSS.FactoredFormS.phaseN_fast_null
#print axioms DSS.FactoredFormS.band_det
#print axioms DSS.FactoredFormS.band_singular
#print axioms DSS.FactoredFormS.band_fast_null
#print axioms DSS.FactoredFormS.centre_rows
#print axioms DSS.FactoredFormS.muC_det
#print axioms DSS.FactoredFormS.centre_exponents
#print axioms DSS.FactoredFormS.centre_vector_one
#print axioms DSS.FactoredFormS.centre_vector_two
#print axioms DSS.FactoredFormS.leading_balance_control
#print axioms DSS.FactoredFormS.phaseN_det_control
#print axioms DSS.FactoredFormS.phaseN_roots_control
#print axioms DSS.FactoredFormS.phaseN_fast_null_control
#print axioms DSS.FactoredFormS.band_det_control
#print axioms DSS.FactoredFormS.centre_rows_control
#print axioms DSS.FactoredFormS.centre_exponents_control
#print axioms DSS.FactoredFormS.centre_vector_one_control
#print axioms DSS.MobiusForm.hasDerivAt_S0
#print axioms DSS.MobiusForm.exp_nS0
#print axioms DSS.MobiusForm.mobius_form
#print axioms DSS.MobiusForm.exp_nS0_mobius
#print axioms DSS.MobiusForm.mobius_form_control
#print axioms DSS.MobiusForm.hasDerivAt_S0_control
