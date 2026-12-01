import DSS

/-!
Axioms of the #1135 lemmas for row 20 of proof/FORMAL.md (P6 route 3: the hand lemmas B2 and B3 of
notes/P6_route3.md §10.1, for real ω and real labels) and their controls:
every theorem of `DSS/Route3Weights.lean`. Run from `lean/` after `lake build`:

    lake env lean review/Axioms1135h.lean
-/

#print axioms DSS.Route3.alpha_add_ne
#print axioms DSS.Route3.beta_add_ne
#print axioms DSS.Route3.a_ne
#print axioms DSS.Route3.T_ne
#print axioms DSS.Route3.rho_zero
#print axioms DSS.Route3.norm_rho_succ
#print axioms DSS.Route3.B2_anti
#print axioms DSS.Route3.B2_le_one
#print axioms DSS.Route3.B2_mono
#print axioms DSS.Route3.Pn_GammaSeq
#print axioms DSS.Route3.norm_Pn_ratio
#print axioms DSS.Route3.tendsto_Pn_ratio
#print axioms DSS.Route3.rho_eq
#print axioms DSS.Route3.B2_tendsto
#print axioms DSS.Route3.B2_le_Plim
#print axioms DSS.Route3.norm_Gamma_half_sq
#print axioms DSS.Route3.norm_Gamma_one_sq
#print axioms DSS.Route3.alpha_eq
#print axioms DSS.Route3.beta_eq
#print axioms DSS.Route3.norm_Gamma_ab_sq
#print axioms DSS.Route3.Plim_sq
#print axioms DSS.Route3.sinh_ratio_le
#print axioms DSS.Route3.Plim_sq_le
#print axioms DSS.Route3.pi_ω_eq
#print axioms DSS.Route3.pi_ω_le
#print axioms DSS.Route3.pi_ω_ge
#print axioms DSS.Route3.exp_pi_ω_le
#print axioms DSS.Route3.exp_neg_le
#print axioms DSS.Route3.P_le
#print axioms DSS.Route3.weight_minus
#print axioms DSS.Route3.weight_plus
#print axioms DSS.Route3.a_neg
#print axioms DSS.Route3.T_neg
#print axioms DSS.Route3.norm_T_pm
#print axioms DSS.Route3.norm_T_rho
#print axioms DSS.Route3.B3_ratio
#print axioms DSS.Route3.B3
#print axioms DSS.Route3.B3_le
#print axioms DSS.Route3.B3_plus
#print axioms DSS.Route3.B3_phys
#print axioms DSS.Route3.norm_a_sq
#print axioms DSS.Route3.rho_one_gt
#print axioms DSS.Route3.B2i_control
#print axioms DSS.Route3.Plim_control
#print axioms DSS.Route3.Plim_sq_control
#print axioms DSS.Route3.B3_control
