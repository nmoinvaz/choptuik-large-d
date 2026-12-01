import DSS

/-!
Axioms of the #1135 lemmas for row 5 of proof/FORMAL.md (Proposition 2 of the math paper: the selection at x = 0
by Abel's identity for row 3's equation, with the basis x loc₁(x²), x loc₂(x²)) and their controls: every theorem of
`DSS/Proposition2Selection.lean`. Run from `lean/` after `lake build`:

    lake env lean review/Axioms1135e.lean
-/

#print axioms DSS.Proposition2.lwr_deriv
#print axioms DSS.Proposition2.lspan_of_wr
#print axioms DSS.Proposition2.abel_const
#print axioms DSS.Proposition2.ysol_of_lop
#print axioms DSS.Proposition2.R_ne
#print axioms DSS.Proposition2.ysol_of_sol
#print axioms DSS.Proposition2.wr_Y
#print axioms DSS.Proposition2.one_sub_sq_ne
#print axioms DSS.Proposition2.hasDerivAt_muY
#print axioms DSS.Proposition2.muY_identity
#print axioms DSS.Proposition2.sq_lt_one_of_mem
#print axioms DSS.Proposition2.muY_ne
#print axioms DSS.Proposition2.abel_Y
#print axioms DSS.Proposition2.wr_ne_of_ne
#print axioms DSS.Proposition2.nd_loc
#print axioms DSS.Proposition2.basis
#print axioms DSS.Proposition2.multiple_of_wr
#print axioms DSS.Proposition2.yr_eq
#print axioms DSS.Proposition2.ysol_yr
#print axioms DSS.Proposition2.continuousAt_yr
#print axioms DSS.Proposition2.yr_ne
#print axioms DSS.Proposition2.selection_of_tendsto
#print axioms DSS.Proposition2.muY_zero
#print axioms DSS.Proposition2.tendsto_muY
#print axioms DSS.Proposition2.selection
#print axioms DSS.Proposition2.selection_zero
#print axioms DSS.Proposition2.selection_odd
#print axioms DSS.Proposition2.selection_control
#print axioms DSS.Proposition2.ysol_two
#print axioms DSS.Proposition2.selection_two_control
