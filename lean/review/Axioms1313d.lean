import DSS

/-!
Axioms of the #1313 lemmas (proof/FORMAL.md row 51: two free-field facts: `DSS/FreeFieldFacts.lean`) and their controls. Run from `lean/` after
`lake build`:

    lake env lean review/Axioms1313d.lean
-/

#print axioms DSS.FreeFieldFacts.C1_eq_Cns
#print axioms DSS.FreeFieldFacts.C1_ne_zero
#print axioms DSS.FreeFieldFacts.binom_series
#print axioms DSS.FreeFieldFacts.binom_series_zpow
#print axioms DSS.FreeFieldFacts.binom_series_ge
#print axioms DSS.FreeFieldFacts.half_series
#print axioms DSS.FreeFieldFacts.C1_control
#print axioms DSS.FreeFieldFacts.binom_control
