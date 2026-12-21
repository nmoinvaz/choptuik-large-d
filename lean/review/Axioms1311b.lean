import DSS

/-!
Axioms of the #1311 lemmas (the momentum constraint along E1–E4, proof/FORMAL.md row 41: `DSS/CssConstraint.lean`) and
their controls. Run from `lean/` after `lake build`:

    lake env lean review/Axioms1311b.lean
-/

#print axioms DSS.CssConstraint.jet_M
#print axioms DSS.CssConstraint.jet_K
#print axioms DSS.CssConstraint.hasDerivAt_dMc
#print axioms DSS.CssConstraint.hasDerivAt_Mc
#print axioms DSS.CssConstraint.hasDerivAt_dKc
#print axioms DSS.CssConstraint.hasDerivAt_Kc
#print axioms DSS.CssConstraint.control_jet_M_sign
#print axioms DSS.CssConstraint.control_jet_K_const
