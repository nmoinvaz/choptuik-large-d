import DSS

/-!
Axioms of the #1135 theorems for Lemma B2(M) of the M-harmonic model (row 11 of proof/FORMAL.md) and their controls:
every theorem of `DSS/FastEigenvaluesM.lean`. Run from `lean/` after `lake build`:

    lake env lean review/Axioms1135za.lean
-/

#print axioms DSS.FastEigenvaluesM.charpoly_prod_of_snd
#print axioms DSS.FastEigenvaluesM.charpoly_prod_of_fst
#print axioms DSS.FastEigenvaluesM.charpoly_of_eigenbasis
#print axioms DSS.FastEigenvaluesM.charpoly_smul_id
#print axioms DSS.FastEigenvaluesM.rhs_eqs
#print axioms DSS.FastEigenvaluesM.rhs_split
#print axioms DSS.FastEigenvaluesM.F1_slow
#print axioms DSS.FastEigenvaluesM.jac_apply
#print axioms DSS.FastEigenvaluesM.hasFDerivAt_F1
#print axioms DSS.FastEigenvaluesM.charpoly_jac
#print axioms DSS.FastEigenvaluesM.inverse_apply_cancel
#print axioms DSS.FastEigenvaluesM.apply_inverse_cancel
#print axioms DSS.FastEigenvaluesM.invA_C
#print axioms DSS.FastEigenvaluesM.invB_C
#print axioms DSS.FastEigenvaluesM.Meo_invA
#print axioms DSS.FastEigenvaluesM.Meo_invB
#print axioms DSS.FastEigenvaluesM.ell_jac
#print axioms DSS.FastEigenvaluesM.jac_right
#print axioms DSS.FastEigenvaluesM.lamU_injective
#print axioms DSS.FastEigenvaluesM.jac_eq_zero_iff
#print axioms DSS.FastEigenvaluesM.jac_sq_eq_zero
#print axioms DSS.FastEigenvaluesM.isUnit_of_eigenbasis
#print axioms DSS.FastEigenvaluesM.lamU_of_eigenbasis
#print axioms DSS.FastEigenvaluesM.charpoly_jac_of_eigenbasis
#print axioms DSS.FastEigenvaluesM.charpoly_jac_const
#print axioms DSS.FastEigenvaluesM.zero_mem_Ev
#print axioms DSS.FastEigenvaluesM.prodL_apply
#print axioms DSS.FastEigenvaluesM.harm_one
#print axioms DSS.FastEigenvaluesM.cmat_herm
#print axioms DSS.FastEigenvaluesM.harm_eig
#print axioms DSS.FastEigenvaluesM.injective_of_eigenbasis
#print axioms DSS.FastEigenvaluesM.lemmaB2M
#print axioms DSS.FastEigenvaluesM.lemmaB2M_kernel
#print axioms DSS.FastEigenvaluesM.card_Od_3
#print axioms DSS.FastEigenvaluesM.card_Ev_3
#print axioms DSS.FastEigenvaluesM.card_Od_1
#print axioms DSS.FastEigenvaluesM.card_Ev_1
#print axioms DSS.FastEigenvaluesM.mem_Ev_neg
#print axioms DSS.FastEigenvaluesM.control_not_diagonal
#print axioms DSS.FastEigenvaluesM.control_kernel_needs_injective
#print axioms DSS.FastEigenvaluesM.control_count
