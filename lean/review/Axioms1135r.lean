import DSS

/-!
Axioms of the #1135 theorems for row 10 (c) of proof/FORMAL.md (Proposition 5 (i)–(ii) of the math paper: the
symmetries of the heat system, the ε-derivative of the family t + εη, the linearized inner equations and the λ = 2
mode) and their controls: every theorem of `DSS/Lambda2Linear.lean`. Run from `lean/` after `lake build`:

    lake env lean review/Axioms1135r.lean
-/

#print axioms DSS.Lambda2Linear.pt_Yr
#print axioms DSS.Lambda2Linear.ps_Yr
#print axioms DSS.Lambda2Linear.ps_Cr
#print axioms DSS.Lambda2Linear.A1_reparam
#print axioms DSS.Lambda2Linear.A2_reparam
#print axioms DSS.Lambda2Linear.A3_reparam
#print axioms DSS.Lambda2Linear.heat_reparam
#print axioms DSS.Lambda2Linear.diff_line_t
#print axioms DSS.Lambda2Linear.diff_line_s
#print axioms DSS.Lambda2Linear.Heat_reparam
#print axioms DSS.Lambda2Linear.pt_scale
#print axioms DSS.Lambda2Linear.ps_scale
#print axioms DSS.Lambda2Linear.A1_scale
#print axioms DSS.Lambda2Linear.A2_scale
#print axioms DSS.Lambda2Linear.A3_scale
#print axioms DSS.Lambda2Linear.Heat_scale
#print axioms DSS.Lambda2Linear.isOpen_H
#print axioms DSS.Lambda2Linear.cdAt
#print axioms DSS.Lambda2Linear.hps
#print axioms DSS.Lambda2Linear.hpt
#print axioms DSS.Lambda2Linear.c1_ps
#print axioms DSS.Lambda2Linear.c1_pt
#print axioms DSS.Lambda2Linear.comm2
#print axioms DSS.Lambda2Linear.hasDerivAt_sq_id
#print axioms DSS.Lambda2Linear.sqD
#print axioms DSS.Lambda2Linear.lin1_eq
#print axioms DSS.Lambda2Linear.lin2_eq
#print axioms DSS.Lambda2Linear.lin3_eq
#print axioms DSS.Lambda2Linear.ps_of_zero
#print axioms DSS.Lambda2Linear.pt_of_zero
#print axioms DSS.Lambda2Linear.mode2
#print axioms DSS.Lambda2Linear.inv_tq_sq
#print axioms DSS.Lambda2Linear.curve
#print axioms DSS.Lambda2Linear.sq_eq
#print axioms DSS.Lambda2Linear.fam_y
#print axioms DSS.Lambda2Linear.fam_s
#print axioms DSS.Lambda2Linear.hasDerivAt_eta
#print axioms DSS.Lambda2Linear.fam_c
#print axioms DSS.Lambda2Linear.mode2_family
#print axioms DSS.Lambda2Linear.lps
#print axioms DSS.Lambda2Linear.lpt
#print axioms DSS.Lambda2Linear.hasDerivAt_expl
#print axioms DSS.Lambda2Linear.ps_pert
#print axioms DSS.Lambda2Linear.pt_pert
#print axioms DSS.Lambda2Linear.aff
#print axioms DSS.Lambda2Linear.lin_E1
#print axioms DSS.Lambda2Linear.lin_E2
#print axioms DSS.Lambda2Linear.lin_E3
#print axioms DSS.Lambda2Linear.control_lambda_one
#print axioms DSS.Lambda2Linear.control_no_eta_prime
#print axioms DSS.Lambda2Linear.control_sigma_weight
#print axioms DSS.Lambda2Linear.control_m2
#print axioms DSS.Lambda2Linear.minus_eta
#print axioms DSS.Lambda2Linear.control_minus_eta
