import DSS

/-!
Axioms of the #1313 lemmas (proof/FORMAL.md row 49: Kol's exponents: `DSS/KolExponents.lean`) and their controls. Run from `lean/` after
`lake build`:

    lake env lean review/Axioms1313b.lean
-/

#print axioms DSS.KolExponents.PD_eq
#print axioms DSS.KolExponents.disc_nonneg
#print axioms DSS.KolExponents.P_eq_zero_iff
#print axioms DSS.KolExponents.roots_D
#print axioms DSS.KolExponents.sPlus_eq_sMinus_iff
#print axioms DSS.KolExponents.sPlus_root
#print axioms DSS.KolExponents.sPlus_add_sMinus
#print axioms DSS.KolExponents.sPlus_bounds
#print axioms DSS.KolExponents.factor_P
#print axioms DSS.KolExponents.P_aSeries
#print axioms DSS.KolExponents.sPlus_sub_le
#print axioms DSS.KolExponents.sPlus_asymptotic
#print axioms DSS.KolExponents.P_div_tendsto
#print axioms DSS.KolExponents.roots_control
#print axioms DSS.KolExponents.sPlus_asymptotic_control
#print axioms DSS.KolExponents.P_div_tendsto_control
