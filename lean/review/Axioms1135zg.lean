import DSS

/-!
Axioms of the #1135 theorems for Lemma B2(M) for the real system, the counts and min c ≤ γᵢ ≤ max c (FORMAL.md
row 11), and their controls: every theorem of `DSS/FastEigenvaluesMReal.lean`. Run from `lean/` after `lake build`:

    lake env lean review/Axioms1135zg.lean
-/

#print axioms DSS.FastEigenvaluesM.Od_odd
#print axioms DSS.FastEigenvaluesM.card_Od
#print axioms DSS.FastEigenvaluesM.Ev_odd
#print axioms DSS.FastEigenvaluesM.card_Ev
#print axioms DSS.FastEigenvaluesM.Od_even
#print axioms DSS.FastEigenvaluesM.card_Od_even
#print axioms DSS.FastEigenvaluesM.Ev_even
#print axioms DSS.FastEigenvaluesM.card_Ev_even
#print axioms DSS.FastEigenvaluesM.e_mul
#print axioms DSS.FastEigenvaluesM.integral_e
#print axioms DSS.FastEigenvaluesM.continuous_ee
#print axioms DSS.FastEigenvaluesM.ee_mul
#print axioms DSS.FastEigenvaluesM.star_ee
#print axioms DSS.FastEigenvaluesM.integral_sum_ee
#print axioms DSS.FastEigenvaluesM.ext0_eq_sum
#print axioms DSS.FastEigenvaluesM.quad_eq
#print axioms DSS.FastEigenvaluesM.continuous_field
#print axioms DSS.FastEigenvaluesM.norm_ee
#print axioms DSS.FastEigenvaluesM.norm_field_le
#print axioms DSS.FastEigenvaluesM.mem_Od_neg
#print axioms DSS.FastEigenvaluesM.star_field
#print axioms DSS.FastEigenvaluesM.star_field_of_isReal
#print axioms DSS.FastEigenvaluesM.ext0_one
#print axioms DSS.FastEigenvaluesM.one_isReal
#print axioms DSS.FastEigenvaluesM.cmat_one
#print axioms DSS.FastEigenvaluesM.field_one
#print axioms DSS.FastEigenvaluesM.quad_re
#print axioms DSS.FastEigenvaluesM.eig_bounds
#print axioms DSS.FastEigenvaluesM.eig_iInf_iSup
#print axioms DSS.FastEigenvaluesM.cj_apply
#print axioms DSS.FastEigenvaluesM.ext0_cj
#print axioms DSS.FastEigenvaluesM.ext0_self
#print axioms DSS.FastEigenvaluesM.isReal_iff_cj
#print axioms DSS.FastEigenvaluesM.cj_cj
#print axioms DSS.FastEigenvaluesM.ofReal_smul
#print axioms DSS.FastEigenvaluesM.mem_fixSub
#print axioms DSS.FastEigenvaluesM.coe_sum_smul
#print axioms DSS.FastEigenvaluesM.linIndep_fix
#print axioms DSS.FastEigenvaluesM.span_fix
#print axioms DSS.FastEigenvaluesM.charpoly_fix
#print axioms DSS.FastEigenvaluesM.ext0_neg
#print axioms DSS.FastEigenvaluesM.prodL_cj
#print axioms DSS.FastEigenvaluesM.Dθ_apply
#print axioms DSS.FastEigenvaluesM.Dθ_cj
#print axioms DSS.FastEigenvaluesM.cj_one
#print axioms DSS.FastEigenvaluesM.inverse_conj
#print axioms DSS.FastEigenvaluesM.conjY_apply
#print axioms DSS.FastEigenvaluesM.RealProducts.invA
#print axioms DSS.FastEigenvaluesM.RealProducts.invB
#print axioms DSS.FastEigenvaluesM.RealProducts.F1
#print axioms DSS.FastEigenvaluesM.RealProducts.jac
#print axioms DSS.FastEigenvaluesM.RealProducts.rhs
#print axioms DSS.FastEigenvaluesM.harm_real
#print axioms DSS.FastEigenvaluesM.conjY_conjY
#print axioms DSS.FastEigenvaluesM.mem_realY
#print axioms DSS.FastEigenvaluesM.F1_mem
#print axioms DSS.FastEigenvaluesM.rhs_mem
#print axioms DSS.FastEigenvaluesM.jac_mem
#print axioms DSS.FastEigenvaluesM.isReal_neg
#print axioms DSS.FastEigenvaluesM.jacR_apply
#print axioms DSS.FastEigenvaluesM.lemmaB2M_real
#print axioms DSS.FastEigenvaluesM.lemmaB2M_real_odd
#print axioms DSS.FastEigenvaluesM.coef_field
#print axioms DSS.FastEigenvaluesM.isReal_iff_field
#print axioms DSS.FastEigenvaluesM.mem_realY_field
#print axioms DSS.FastEigenvaluesM.control_sampled
#print axioms DSS.FastEigenvaluesM.control_no_i
#print axioms DSS.FastEigenvaluesM.control_nonsym
