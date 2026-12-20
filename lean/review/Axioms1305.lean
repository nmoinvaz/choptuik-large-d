import DSS

/-!
Axioms of the #1305 theorems for Proposition 3 with tails that vary with n (row 7 of proof/FORMAL.md): every theorem
of `DSS/Proposition3Bdd.lean`, controls included. Run from `lean/` after `lake build`:

    lake env lean review/Axioms1305.lean
-/

#print axioms DSS.Proposition3.Bd.const
#print axioms DSS.Proposition3.Bd.add
#print axioms DSS.Proposition3.Bd.neg
#print axioms DSS.Proposition3.Bd.sub
#print axioms DSS.Proposition3.Bd.mul
#print axioms DSS.Proposition3.Bd.pow
#print axioms DSS.Proposition3.orders_vanish_bdd
#print axioms DSS.Proposition3.bd_of_tendsto_zero
#print axioms DSS.Proposition3.bd_Q3
#print axioms DSS.Proposition3.bd_Q4
#print axioms DSS.Proposition3.T30_withTail
#print axioms DSS.Proposition3.T31_withTail
#print axioms DSS.Proposition3.T40_withTail
#print axioms DSS.Proposition3.T41_withTail
#print axioms DSS.Proposition3.res3_tendsto_iff_bdd
#print axioms DSS.Proposition3.res4_tendsto_iff_bdd
#print axioms DSS.Proposition3.proposition3_bdd
#print axioms DSS.Proposition3.fast_J1
#print axioms DSS.Proposition3.h_sq
#print axioms DSS.Proposition3.h_pow
#print axioms DSS.Proposition3.lin3_withTail
#print axioms DSS.Proposition3.lin4_withTail
#print axioms DSS.Proposition3.control_unbounded_if
#print axioms DSS.Proposition3.control_unbounded_onlyif
