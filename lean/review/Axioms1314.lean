import DSS

/-!
Axioms of the #1314 lemma G (proof/FORMAL.md row 47: the gluing of proof/A_certify.md §12.3: `DSS/LemmaG.lean`) and
its controls. Run from `lean/` after `lake build`:

    lake env lean review/Axioms1314.lean
-/

#print axioms DSS.LemmaG.local_unique
#print axioms DSS.LemmaG.eqOn_of_solves
#print axioms DSS.LemmaG.solves_congr
#print axioms DSS.LemmaG.isOpen_U
#print axioms DSS.LemmaG.gluing
#print axioms DSS.LemmaG.solves_zero_of_locConst
#print axioms DSS.LemmaG.connected_control
#print axioms DSS.LemmaG.agreement_control
