import DSS

/-!
Axioms of the #1135 lemmas for row 11 of proof/FORMAL.md (Lemma B2(M) of proof/C_selection.md §3.2: the fast
eigenvalues of the order-n part, λ_u = c²/(x (x² − c²)) and −1/x, with left and right eigenvectors) and their controls:
every theorem of `DSS/FastEigenvalues.lean`. Run from `lean/` after `lake build`:

    lake env lean review/Axioms1135f.lean
-/

#print axioms DSS.FastEigenvalues.rhs_eqs
#print axioms DSS.FastEigenvalues.rhs_split
#print axioms DSS.FastEigenvalues.F1_eq_zero_iff
#print axioms DSS.FastEigenvalues.quot_hasFDerivAt
#print axioms DSS.FastEigenvalues.hasFDerivAt_F1
#print axioms DSS.FastEigenvalues.charpoly_shape
#print axioms DSS.FastEigenvalues.charpoly_jac
#print axioms DSS.FastEigenvalues.jac_right
#print axioms DSS.FastEigenvalues.det_R
#print axioms DSS.FastEigenvalues.jac_left
#print axioms DSS.FastEigenvalues.det_L
#print axioms DSS.FastEigenvalues.hasDerivAt_Phi
#print axioms DSS.FastEigenvalues.charpoly_control
#print axioms DSS.FastEigenvalues.jacobian_control
