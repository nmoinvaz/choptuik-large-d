import DSS

/-!
Axioms of the #1311 lemmas (the bordered determinant, Jacobi's formula and the J–M relation, proof/FORMAL.md row 40:
`DSS/BorderedJacobi.lean`) and their controls. Run from `lean/` after `lake build`:

    lake env lean review/Axioms1311.lean
-/

#print axioms DSS.BorderedJacobi.bordered_det_of_unit
#print axioms DSS.BorderedJacobi.bordered_det
#print axioms DSS.BorderedJacobi.hasDerivAt_det
#print axioms DSS.BorderedJacobi.adjugate_rankone
#print axioms DSS.BorderedJacobi.det_J
#print axioms DSS.BorderedJacobi.det_J_factor
#print axioms DSS.BorderedJacobi.det_J_eq_zero_iff
#print axioms DSS.BorderedJacobi.control_bordered_sign
#print axioms DSS.BorderedJacobi.control_jacobi_no_adj
#print axioms DSS.BorderedJacobi.control_detJ_sign
