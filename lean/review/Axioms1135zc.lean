import DSS

/-!
Axioms of the #1135 theorems for the split of route 3's one-step model, r_j = rint (P6_route3.md §10), and their
controls: every theorem of `DSS/Route3Split.lean`. Run from `lean/` after `lake build`:

    lake env lean review/Axioms1135zc.lean
-/

#print axioms DSS.Route3Split.al_eq
#print axioms DSS.Route3Split.be_eq
#print axioms DSS.Route3Split.A_eq
#print axioms DSS.Route3Split.cj_eq
#print axioms DSS.Route3Split.T_zero'
#print axioms DSS.Route3Split.T_succ'
#print axioms DSS.Route3Split.T1_eq
#print axioms DSS.Route3Split.lapG_one
#print axioms DSS.Route3Split.lapG_two
#print axioms DSS.Route3Split.lapG_succ
#print axioms DSS.Route3Split.split_sums
#print axioms DSS.Route3Split.triple
#print axioms DSS.Route3Split.cj_mul
#print axioms DSS.Route3Split.d3_step
#print axioms DSS.Route3Split.single_step
#print axioms DSS.Route3Split.sum3_comb
#print axioms DSS.Route3Split.split_terms
#print axioms DSS.Route3Split.Cg_lam
#print axioms DSS.Route3Split.sum4_comm
#print axioms DSS.Route3Split.regroup
#print axioms DSS.Route3Split.split_family
#print axioms DSS.Route3Split.split_index
#print axioms DSS.Route3Split.adm_M3
#print axioms DSS.Route3Split.rintM_M3
#print axioms DSS.Route3Split.split_M3
#print axioms DSS.Route3Split.adm_minus
#print axioms DSS.Route3Split.adm_plus
#print axioms DSS.Route3Split.F2_minus
#print axioms DSS.Route3Split.F2_plus
#print axioms DSS.Route3Split.single_F2_zero
#print axioms DSS.Route3Split.Cg_minus
#print axioms DSS.Route3Split.Cg_plus
#print axioms DSS.Route3Split.rho_self
#print axioms DSS.Route3Split.weight_pm
#print axioms DSS.Route3Split.tail_split_minus
#print axioms DSS.Route3Split.tail_split_zero
#print axioms DSS.Route3Split.tail_split_plus
#print axioms DSS.Route3Split.control_j1
#print axioms DSS.Route3Split.control_no_far
#print axioms DSS.Route3Split.control_ok
