import DSS

/-!
Axioms of the #1135 theorems for row 9 of proof/FORMAL.md (the heat form of the inner problem, GAMMA.md §3: the
change of variables turns the inner residuals into √2 s, 2s√s and 2s times the heat residuals, and for ω ≠ 0 the two
systems are equivalent) and their controls: every theorem of `DSS/HeatForm.lean`. Run from `lean/` after `lake build`:

    lake env lean review/Axioms1135p.lean
-/

#print axioms DSS.HeatForm.rho_pos
#print axioms DSS.HeatForm.rho_sq
#print axioms DSS.HeatForm.rho_eq
#print axioms DSS.HeatForm.xi_pos
#print axioms DSS.HeatForm.hasDerivAt_rho
#print axioms DSS.HeatForm.hasDerivAt_xi_t
#print axioms DSS.HeatForm.hasDerivAt_xi_s
#print axioms DSS.HeatForm.hasDerivAt_th
#print axioms DSS.HeatForm.fderiv_apply
#print axioms DSS.HeatForm.hasDerivAt_comp_t
#print axioms DSS.HeatForm.hasDerivAt_comp_s
#print axioms DSS.HeatForm.L_eq_rho_dt
#print axioms DSS.HeatForm.xi_dxi_eq
#print axioms DSS.HeatForm.pt_Yh
#print axioms DSS.HeatForm.pt_Sh
#print axioms DSS.HeatForm.ps_Ch
#print axioms DSS.HeatForm.ps_Yh
#print axioms DSS.HeatForm.E1_eq
#print axioms DSS.HeatForm.E2_eq
#print axioms DSS.HeatForm.E3_eq
#print axioms DSS.HeatForm.inner_iff_heat_at
#print axioms DSS.HeatForm.tq_neg
#print axioms DSS.HeatForm.sq_pos
#print axioms DSS.HeatForm.th_tq
#print axioms DSS.HeatForm.xi_sq
#print axioms DSS.HeatForm.tq_th
#print axioms DSS.HeatForm.sq_xi
#print axioms DSS.HeatForm.inner_iff_heat
#print axioms DSS.HeatForm.Yh_toY
#print axioms DSS.HeatForm.Sh_toS
#print axioms DSS.HeatForm.Ch_toC
#print axioms DSS.HeatForm.diff_Psi
#print axioms DSS.HeatForm.diff_sq
#print axioms DSS.HeatForm.diff_comp
#print axioms DSS.HeatForm.toY_diff
#print axioms DSS.HeatForm.toS_diff
#print axioms DSS.HeatForm.toC_diff
#print axioms DSS.HeatForm.ps_congr
#print axioms DSS.HeatForm.pt_congr
#print axioms DSS.HeatForm.heat_congr
#print axioms DSS.HeatForm.heat_iff_inner
#print axioms DSS.HeatForm.heat_eq
#print axioms DSS.HeatForm.control_theta_sign
#print axioms DSS.HeatForm.control_no_sqrt2
#print axioms DSS.HeatForm.control_cubic
#print axioms DSS.HeatForm.control_s_scale
#print axioms DSS.HeatForm.control_omega_zero
