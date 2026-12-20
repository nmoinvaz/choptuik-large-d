import DSS.EEGProfile

/-!
Axioms of the #1308 lemmas (the echo profile's closed forms, proof/FORMAL.md row 25) and their controls. Run from
`lean/` after `lake build`:

    lake env lean review/Axioms1308.lean
-/

#print axioms DSS.EEGProfile.exp_pair
#print axioms DSS.EEGProfile.exp_neg_cast
#print axioms DSS.EEGProfile.hosc_re
#print axioms DSS.EEGProfile.hosc_im
#print axioms DSS.EEGProfile.hosc_normSq
#print axioms DSS.EEGProfile.normSq_hosc
#print axioms DSS.EEGProfile.Dq_pos
#print axioms DSS.EEGProfile.hosc_ne_zero
#print axioms DSS.EEGProfile.betaH_eq
#print axioms DSS.EEGProfile.aux_E
#print axioms DSS.EEGProfile.numE_eq
#print axioms DSS.EEGProfile.denE_eq
#print axioms DSS.EEGProfile.betaE_eq
#print axioms DSS.EEGProfile.shift_mul
#print axioms DSS.EEGProfile.betaE'_eq
#print axioms DSS.EEGProfile.one_sub_sq_ne_zero
#print axioms DSS.EEGProfile.betaP_eq
#print axioms DSS.EEGProfile.norm_zF
#print axioms DSS.EEGProfile.hosc_eq_zF
#print axioms DSS.EEGProfile.inv_hosc
#print axioms DSS.EEGProfile.term_re
#print axioms DSS.EEGProfile.hasSum_termF
#print axioms DSS.EEGProfile.hasDerivAt_numR
#print axioms DSS.EEGProfile.hasDerivAt_numR'
#print axioms DSS.EEGProfile.ode
#print axioms DSS.EEGProfile.hasDerivAt_hosc
#print axioms DSS.EEGProfile.hasDerivAt_hp
#print axioms DSS.EEGProfile.hosc_ode
#print axioms DSS.EEGProfile.g_ode
#print axioms DSS.EEGProfile.half_abs_lt_one
#print axioms DSS.EEGProfile.control_sign_q
#print axioms DSS.EEGProfile.control_F_value
#print axioms DSS.EEGProfile.control_F_sign
#print axioms DSS.EEGProfile.control_E
#print axioms DSS.EEGProfile.control_P
#print axioms DSS.EEGProfile.control_Dq_pos
#print axioms DSS.EEGProfile.control_ode
#print axioms DSS.EEGProfile.control_hosc_ode
#print axioms DSS.EEGProfile.control_g_ode
