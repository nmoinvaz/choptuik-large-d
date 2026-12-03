import DSS

/-!
Axioms of the #1135 theorems for the kernel and the eigenvectors of Lemma B2(M) on the real fields (FORMAL.md row 11),
and their controls: every theorem of `DSS/FastEigenvaluesMRealKer.lean`. Run from `lean/` after `lake build`:

    lake env lean review/Axioms1135zt.lean
-/

#print axioms DSS.FastEigenvaluesM.inner_re
#print axioms DSS.FastEigenvaluesM.meo_mem
#print axioms DSS.FastEigenvaluesM.CR_apply
#print axioms DSS.FastEigenvaluesM.CR_sym
#print axioms DSS.FastEigenvaluesM.finrank_VR
#print axioms DSS.FastEigenvaluesM.eig_real
#print axioms DSS.FastEigenvaluesM.kernel_real
#print axioms DSS.FastEigenvaluesM.finrank_WR
#print axioms DSS.FastEigenvaluesM.cj_c
#print axioms DSS.FastEigenvaluesM.cj_p
#print axioms DSS.FastEigenvaluesM.Yu_mem
#print axioms DSS.FastEigenvaluesM.Yb_mem
#print axioms DSS.FastEigenvaluesM.K_mem
#print axioms DSS.FastEigenvaluesM.PsiL_apply
#print axioms DSS.FastEigenvaluesM.meo_inj
#print axioms DSS.FastEigenvaluesM.Psi_inj
#print axioms DSS.FastEigenvaluesM.AB_units
#print axioms DSS.FastEigenvaluesM.lamU_eig
#print axioms DSS.FastEigenvaluesM.charpoly_CR
#print axioms DSS.FastEigenvaluesM.eig_of_vec
#print axioms DSS.FastEigenvaluesM.comp_mem
#print axioms DSS.FastEigenvaluesM.lam_ofReal
#print axioms DSS.FastEigenvaluesM.Yu_eig
#print axioms DSS.FastEigenvaluesM.Yb_eig
#print axioms DSS.FastEigenvaluesM.Psi_u
#print axioms DSS.FastEigenvaluesM.Psi_b
#print axioms DSS.FastEigenvaluesM.Psi_k
#print axioms DSS.FastEigenvaluesM.finrank_dom
#print axioms DSS.FastEigenvaluesM.ker_jacR
#print axioms DSS.FastEigenvaluesM.finrank_ker
#print axioms DSS.FastEigenvaluesM.rootMult_zero
#print axioms DSS.FastEigenvaluesM.dirs_real
#print axioms DSS.FastEigenvaluesM.eigenbasis_real
#print axioms DSS.FastEigenvaluesM.univ_Od1
#print axioms DSS.FastEigenvaluesM.meo1
#print axioms DSS.FastEigenvaluesM.vo1_ext
#print axioms DSS.FastEigenvaluesM.meo_one
#print axioms DSS.FastEigenvaluesM.control_kernel_needs_gamma
#print axioms DSS.FastEigenvaluesM.control_meo_real
#print axioms DSS.FastEigenvaluesM.control_exchanged
