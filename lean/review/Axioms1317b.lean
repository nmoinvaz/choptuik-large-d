import DSS

/-!
Axioms of the #1317 lemmas of the smooth instance of Proposition S's recursion (`DSS/SuperCritSmooth.lean`, proof/FORMAL.md
row 26(a)): differentiation under the integral sign at every order, the smoothness of the antiderivative, the
instance's derivation facts, the smooth form of Proposition S and the two controls. Run from `lean/` after `lake build`:

    lake env lean review/Axioms1317b.lean
-/

#print axioms DSS.SuperCrit.contDiff_integral_unit
#print axioms DSS.SuperCrit.SmoothR.contDiff
#print axioms DSS.SuperCrit.hasDerivAt_s
#print axioms DSS.SuperCrit.smoothI_contDiff
#print axioms DSS.SuperCrit.smoothI_add
#print axioms DSS.SuperCrit.d_ofTau
#print axioms DSS.SuperCrit.proposition_S_smooth
#print axioms DSS.SuperCrit.control_I_ne_one
#print axioms DSS.SuperCrit.control_A_matters
