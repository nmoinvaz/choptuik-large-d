import DSS

/-!
Axioms of the #1314 lemma B3.1 (proof/FORMAL.md row 44: the characteristic variable of proof/B3_borel.md §2.1: `DSS/CharVariable.lean`) and its controls. Run from `lean/` after
`lake build`:

    lake env lean review/Axioms1314d.lean
-/

#print axioms DSS.CharVariable.one_sub_sq_ne_zero
#print axioms DSS.CharVariable.im_T
#print axioms DSS.CharVariable.T_mem_slitPlane
#print axioms DSS.CharVariable.Phi_im
#print axioms DSS.CharVariable.Phi_mem_Sigma
#print axioms DSS.CharVariable.T_ne_zero
#print axioms DSS.CharVariable.hasDerivAt_Phi
#print axioms DSS.CharVariable.Phi_deriv_ne_zero
#print axioms DSS.CharVariable.exp_two_Phi
#print axioms DSS.CharVariable.Phi_injOn
#print axioms DSS.CharVariable.exp2_mem_slitPlane
#print axioms DSS.CharVariable.one_add_exp2_mem_slitPlane
#print axioms DSS.CharVariable.Psi_sq
#print axioms DSS.CharVariable.T_Psi
#print axioms DSS.CharVariable.Phi_Psi
#print axioms DSS.CharVariable.Psi_mem_Omega
#print axioms DSS.CharVariable.Psi_Phi
#print axioms DSS.CharVariable.Phi_bijOn
#print axioms DSS.CharVariable.Psi_bijOn
#print axioms DSS.CharVariable.ofReal_mem_Omega
#print axioms DSS.CharVariable.ofReal_mem_Sigma
#print axioms DSS.CharVariable.Phi_real
#print axioms DSS.CharVariable.Psi_real
#print axioms DSS.CharVariable.psiR_mem
#print axioms DSS.CharVariable.phiR_psiR
#print axioms DSS.CharVariable.psiR_phiR
#print axioms DSS.CharVariable.phiR_bijOn
#print axioms DSS.CharVariable.Phi_tendsto_above
#print axioms DSS.CharVariable.Phi_tendsto_below
#print axioms DSS.CharVariable.T_imag
#print axioms DSS.CharVariable.T_real
#print axioms DSS.CharVariable.Phi_imag_axis
#print axioms DSS.CharVariable.Phi_imag_axis_neg
#print axioms DSS.CharVariable.Phi_slit_above
#print axioms DSS.CharVariable.Phi_slit_below
#print axioms DSS.CharVariable.slit_control
#print axioms DSS.CharVariable.bij_control
