import DSS

/-!
Axioms of the #1312 lemmas of row 46 (the n-monotonicity steps of B8's constants, proof/FORMAL.md row 46:
`DSS/ConstantsMonotone.lean`) and their controls. Run from `lean/` after `lake build`:

    lake env lean review/Axioms1312c.lean
-/

#print axioms DSS.ConstantsMonotone.rhoZ_eq
#print axioms DSS.ConstantsMonotone.rhoMax_eq_rhoZ
#print axioms DSS.ConstantsMonotone.rhoMax_eq
#print axioms DSS.ConstantsMonotone.rhoMax_antitone
#print axioms DSS.ConstantsMonotone.Rp_sq_le
#print axioms DSS.ConstantsMonotone.rhoZ_antitone
#print axioms DSS.ConstantsMonotone.rho_le_rhoZ
#print axioms DSS.ConstantsMonotone.rho_le_rhoMax_n0
#print axioms DSS.ConstantsMonotone.sum_le_at_n0
#print axioms DSS.ConstantsMonotone.bound_transfer
#print axioms DSS.ConstantsMonotone.lemmaW
#print axioms DSS.ConstantsMonotone.control_rhoZ_monotone
#print axioms DSS.ConstantsMonotone.control_sum_pos_exponent
#print axioms DSS.ConstantsMonotone.control_W_w_minus_one
