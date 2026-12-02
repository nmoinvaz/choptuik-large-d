import DSS

/-!
Axioms of the #1135 theorems for Proposition 4's step (ii), Watson's lemma (FORMAL.md row 8), and their controls:
every theorem of `DSS/Proposition4Watson.lean`. Run from `lean/` after `lake build`:

    lake env lean review/Axioms1135zf.lean
-/

#print axioms DSS.Proposition4Watson.laplace_cpow
#print axioms DSS.Proposition4Watson.cpow_ofReal_ne_zero
#print axioms DSS.Proposition4Watson.integrableOn_laplace_cpow
#print axioms DSS.Proposition4Watson.laplace_rpow
#print axioms DSS.Proposition4Watson.integrableOn_laplace_rpow
#print axioms DSS.Proposition4Watson.exp_neg_div_le
#print axioms DSS.Proposition4Watson.norm_exp_div
#print axioms DSS.Proposition4Watson.partialSum_eq
#print axioms DSS.Proposition4Watson.local_bound
#print axioms DSS.Proposition4Watson.rem_bound
#print axioms DSS.Proposition4Watson.exp_split
#print axioms DSS.Proposition4Watson.integrableOn_shift
#print axioms DSS.Proposition4Watson.laplace_poly
#print axioms DSS.Proposition4Watson.watson
#print axioms DSS.Proposition4Watson.integrableOn_eul
#print axioms DSS.Proposition4Watson.integrableOn_tauI
#print axioms DSS.Proposition4Watson.integrableOn_G
#print axioms DSS.Proposition4Watson.re_beta
#print axioms DSS.Proposition4Watson.exists_eps0
#print axioms DSS.Proposition4Watson.analyticAt_Hg
#print axioms DSS.Proposition4Watson.step_ii
#print axioms DSS.Proposition4Watson.y_watson
#print axioms DSS.Proposition4Watson.control_laplace
#print axioms DSS.Proposition4Watson.control_rate
#print axioms DSS.Proposition4Watson.control_delta
