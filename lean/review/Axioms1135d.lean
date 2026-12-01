import DSS

/-!
Axioms of the #1135 lemmas for row 5 of proof/FORMAL.md (Proposition 2 of the math paper: Cramer's rule, the
Wronskian of the local solutions at t = 1 and the connection formula with its singular coefficient) and their
controls: every theorem of `DSS/Proposition2Connection.lean`. Run from `lean/` after `lake build`:

    lake env lean review/Axioms1135d.lean
-/

#print axioms DSS.Proposition2.Sol.mono
#print axioms DSS.Proposition2.wr_deriv
#print axioms DSS.Proposition2.ofReal_one_sub
#print axioms DSS.Proposition2.one_sub_ne
#print axioms DSS.Proposition2.span_of_wr
#print axioms DSS.Proposition2.hasDerivAt_dF
#print axioms DSS.Proposition2.norm_real_lt
#print axioms DSS.Proposition2.norm_one_sub_lt
#print axioms DSS.Proposition2.hasDerivAt_one_sub
#print axioms DSS.Proposition2.sol_F
#print axioms DSS.Proposition2.sol_loc₁
#print axioms DSS.Proposition2.one_sub_cpow_succ
#print axioms DSS.Proposition2.sol_loc₂
#print axioms DSS.Proposition2.wr_loc_eq
#print axioms DSS.Proposition2.continuousAt_F_one_sub
#print axioms DSS.Proposition2.continuousAt_dF_one_sub
#print axioms DSS.Proposition2.wrV_continuousAt
#print axioms DSS.Proposition2.wrV_one
#print axioms DSS.Proposition2.wr_loc_ne_zero
#print axioms DSS.Proposition2.analyticAt_F_one_sub
#print axioms DSS.Proposition2.not_pole_sigma
#print axioms DSS.Proposition2.connection
#print axioms DSS.Proposition2.nd_of_im
#print axioms DSS.Proposition2.nd_of_re
#print axioms DSS.Proposition2.lightcone_connection
#print axioms DSS.Proposition2.lightcone_connection_y
#print axioms DSS.Proposition2.wr_loc_control
#print axioms DSS.Proposition2.span_of_wr_control
#print axioms DSS.Proposition2.connection_control
