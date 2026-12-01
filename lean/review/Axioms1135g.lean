import DSS

/-!
Axioms of the #1135 lemmas for row 19 of proof/FORMAL.md (P6 route 3: the O(1/j) cancellations of
notes/P6_route3.md §1–2, for any inputs, target ν and ω ≠ 0) and their controls:
every theorem of `DSS/Route3Cancel.lean`. Run from `lean/` after `lake build`:

    lake env lean review/Axioms1135g.lean
-/

#print axioms DSS.Route3Cancel.tendsto_inv_ofReal
#print axioms DSS.Route3Cancel.lin_ratio
#print axioms DSS.Route3Cancel.lin_inv
#print axioms DSS.Route3Cancel.lin_ne
#print axioms DSS.Route3Cancel.re_al
#print axioms DSS.Route3Cancel.re_be
#print axioms DSS.Route3Cancel.A_sub1
#print axioms DSS.Route3Cancel.A_sub2
#print axioms DSS.Route3Cancel.lim_r0
#print axioms DSS.Route3Cancel.facts
#print axioms DSS.Route3Cancel.lim_cj
#print axioms DSS.Route3Cancel.lim_near1
#print axioms DSS.Route3Cancel.lim_r1
#print axioms DSS.Route3Cancel.lim_near2
#print axioms DSS.Route3Cancel.lim_psi
#print axioms DSS.Route3Cancel.lim_demix
#print axioms DSS.Route3Cancel.lim_near
#print axioms DSS.Route3Cancel.lim_far
#print axioms DSS.Route3Cancel.lim_single
#print axioms DSS.Route3Cancel.Inputs.sum3_comm
#print axioms DSS.Route3Cancel.Inputs.sum_near_eq
#print axioms DSS.Route3Cancel.Inputs.tendsto_ite
#print axioms DSS.Route3Cancel.Inputs.tendsto_jC
#print axioms DSS.Route3Cancel.Inputs.cancel
#print axioms DSS.Route3Cancel.Inputs.cancel_nat
#print axioms DSS.Route3Cancel.cancel_h1
#print axioms DSS.Route3Cancel.cancel_h3
#print axioms DSS.Route3Cancel.cancel_nu
#print axioms DSS.Route3Cancel.h1_demix
#print axioms DSS.Route3Cancel.h1_psi
#print axioms DSS.Route3Cancel.h3_demix
#print axioms DSS.Route3Cancel.demix_control
#print axioms DSS.Route3Cancel.psi_control
#print axioms DSS.Route3Cancel.h1_symF
#print axioms DSS.Route3Cancel.h1_symG
