import DSS

/-!
Axioms of the #1309 lemmas (Lemma R, proof/FORMAL.md row 27: `DSS/LemmaRAlg.lean`, `DSS/LemmaRLocal.lean`,
`DSS/LemmaRJac.lean`) and their controls. Run from `lean/` after `lake build`:

    lake env lean review/Axioms1309.lean
-/

#print axioms DSS.LemmaRAlg.det_T_eq
#print axioms DSS.LemmaRAlg.schur_det_ne_zero_iff
#print axioms DSS.LemmaRAlg.schur_det_ne_zero
#print axioms DSS.LemmaRAlg.sylvester_det
#print axioms DSS.LemmaRAlg.sylvester_unit
#print axioms DSS.LemmaRAlg.sylvester_step
#print axioms DSS.LemmaRAlg.constraint_unit
#print axioms DSS.LemmaRAlg.control_no_schur
#print axioms DSS.LemmaRAlg.control_sylvester
#print axioms DSS.LemmaRLocal.T_apply
#print axioms DSS.LemmaRLocal.schur_apply
#print axioms DSS.LemmaRLocal.hDeriv_apply
#print axioms DSS.LemmaRLocal.fst_T_graph
#print axioms DSS.LemmaRLocal.schur_injective
#print axioms DSS.LemmaRLocal.schur_equiv
#print axioms DSS.LemmaRLocal.psiEquiv_coe
#print axioms DSS.LemmaRLocal.psiEquiv_apply
#print axioms DSS.LemmaRLocal.psiEquiv_symm_apply
#print axioms DSS.LemmaRLocal.hasFDerivAt_psi
#print axioms DSS.LemmaRLocal.contDiffAt_psi
#print axioms DSS.LemmaRLocal.graph_exists
#print axioms DSS.LemmaRLocal.tau_exists
#print axioms DSS.LemmaRLocal.lemmaR_part1_local
#print axioms DSS.LemmaRLocal.part1_local_u
#print axioms DSS.LemmaRLocal.part1_box
#print axioms DSS.LemmaRLocal.counterexample_global
#print axioms DSS.LemmaRJac.comp_graph
#print axioms DSS.LemmaRJac.jac_alg
#print axioms DSS.LemmaRJac.jac_inv
#print axioms DSS.LemmaRJac.constraint_equiv
#print axioms DSS.LemmaRJac.graph_inv
#print axioms DSS.LemmaRJac.lemmaR_part3
#print axioms DSS.LemmaRJac.lemmaR_jacobian
#print axioms DSS.LemmaRJac.simple_iff
