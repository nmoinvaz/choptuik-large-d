import DSS.EEGMap

/-!
Axioms of the #1308 lemmas (EEG's equations (3a)–(3d) as the repository's E1–E4, proof/FORMAL.md row 28) and their
controls. Run from `lean/` after `lake build`:

    lake env lean review/Axioms1308b.lean
-/

#print axioms DSS.EEGMap.sqrt2_sq
#print axioms DSS.EEGMap.sqrt2_ne
#print axioms DSS.EEGMap.core_3a
#print axioms DSS.EEGMap.core_3b
#print axioms DSS.EEGMap.core_3c
#print axioms DSS.EEGMap.core_3d
#print axioms DSS.EEGMap.core_AB
#print axioms DSS.EEGMap.core_BB
#print axioms DSS.EEGMap.core_b
#print axioms DSS.EEGMap.hasDerivAt_PiF_x
#print axioms DSS.EEGMap.hasDerivAt_PiF_t
#print axioms DSS.EEGMap.hasDerivAt_PsiF_x
#print axioms DSS.EEGMap.hasDerivAt_PsiF_t
#print axioms DSS.EEGMap.hasDerivAt_OmF_x
#print axioms DSS.EEGMap.hasDerivAt_pF_x
#print axioms DSS.EEGMap.hasDerivAt_pF_t
#print axioms DSS.EEGMap.hasDerivAt_mF_x
#print axioms DSS.EEGMap.hasDerivAt_mF_t
#print axioms DSS.EEGMap.hasDerivAt_bF_x
#print axioms DSS.EEGMap.map_3a
#print axioms DSS.EEGMap.map_3b
#print axioms DSS.EEGMap.map_3c
#print axioms DSS.EEGMap.map_3d
#print axioms DSS.EEGMap.map_AB
#print axioms DSS.EEGMap.map_BB
#print axioms DSS.EEGMap.map_b
#print axioms DSS.EEGMap.control_eps
#print axioms DSS.EEGMap.control_psi
#print axioms DSS.EEGMap.control_3b
#print axioms DSS.EEGMap.control_AB
#print axioms DSS.EEGMap.control_BB
#print axioms DSS.EEGMap.control_b
