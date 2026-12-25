import DSS

/-!
Axioms of the #1133 lemmas (band 1 of the factored Gundlach form) and their controls. Run from `lean/` after `lake
build`:

    lake env lean review/Axioms1133.lean
-/

#print axioms DSS.FactoredBand1.hasDerivAt_ratio
#print axioms DSS.FactoredBand1.hasDerivAt_EN
#print axioms DSS.FactoredBand1.hasDerivAt_ENr
#print axioms DSS.FactoredBand1.hasDerivAt_EN_control
#print axioms DSS.FactoredBand1.hasDerivAt_ENr_control
#print axioms DSS.FactoredBand1.hasDerivAt_EN_mul
#print axioms DSS.FactoredBand1.conj_EN
#print axioms DSS.FactoredBand1.conj_EN_control
#print axioms DSS.FactoredBand1.jet_add_smul
#print axioms DSS.FactoredBand1.eps_part_EN
#print axioms DSS.FactoredBand1.eps_part_EN_control
#print axioms DSS.FactoredBand1.hasDerivAt_ENr_mul
#print axioms DSS.FactoredBand1.conj_ENr
#print axioms DSS.FactoredBand1.conj_ENr_control
#print axioms DSS.FactoredBand1.eps_part_ENr
#print axioms DSS.FactoredBand1.eps_part_ENr_control
#print axioms DSS.FactoredBand1.coeff_invOneSubPow
#print axioms DSS.FactoredBand1.coeff_one_sub_X_pow
#print axioms DSS.FactoredBand1.splitY_eq_coeff
#print axioms DSS.FactoredBand1.splitB_eq_coeff
#print axioms DSS.FactoredBand1.one_sub_X_pow_mul_inv
#print axioms DSS.FactoredBand1.C_inv_mul_C
#print axioms DSS.FactoredBand1.splitB_splitY
#print axioms DSS.FactoredBand1.splitY_splitB
#print axioms DSS.FactoredBand1.ENps_eq
#print axioms DSS.FactoredBand1.coeff_ENps_mul
#print axioms DSS.FactoredBand1.split_gap
#print axioms DSS.FactoredBand1.split_map
#print axioms DSS.FactoredBand1.split_inv
#print axioms DSS.FactoredBand1.split_onto
#print axioms DSS.FactoredBand1.hasSum_invOneSubPow
#print axioms DSS.FactoredBand1.hasSum_X_pow_mul
#print axioms DSS.FactoredBand1.hasSum_ENps_mul
#print axioms DSS.FactoredBand1.hasSum_ENps_mul_control
#print axioms DSS.FactoredBand1.split_b0
#print axioms DSS.FactoredBand1.split_map_control_pow
#print axioms DSS.FactoredBand1.split_map_control_binom
#print axioms DSS.FactoredBand1.split_inv_control_sign
#print axioms DSS.FactoredBand1.split_b0_control
