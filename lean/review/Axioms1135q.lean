import DSS

/-!
Axioms of the #1135 theorems for row 16 of proof/FORMAL.md (the Darboux telescoping of σ₁, D_entire.md §6: the exact
split of the increment into F, ρG and the left-out sum, the j² limits of F and G, the bounds and monotonicity of r_m,
log-convexity of t_l and summation by parts) and their controls: every theorem of `DSS/DarbouxSigma.lean`. Run from
`lean/` after `lake build`:

    lake env lean review/Axioms1135q.lean
-/

#print axioms DSS.DarbouxSigma.ne_neg_nat
#print axioms DSS.DarbouxSigma.nat_add_ne
#print axioms DSS.DarbouxSigma.A_ne
#print axioms DSS.DarbouxSigma.T_zero
#print axioms DSS.DarbouxSigma.T_succ
#print axioms DSS.DarbouxSigma.T_ne
#print axioms DSS.DarbouxSigma.T_eq_poch
#print axioms DSS.DarbouxSigma.K_ne
#print axioms DSS.DarbouxSigma.base_mul_T
#print axioms DSS.DarbouxSigma.darboux
#print axioms DSS.DarbouxSigma.d3_succ
#print axioms DSS.DarbouxSigma.d3_eq
#print axioms DSS.DarbouxSigma.base_eq
#print axioms DSS.DarbouxSigma.R_div_K
#print axioms DSS.DarbouxSigma.dR
#print axioms DSS.DarbouxSigma.rho_succ
#print axioms DSS.DarbouxSigma.A_sub
#print axioms DSS.DarbouxSigma.rho_step
#print axioms DSS.DarbouxSigma.A_conj
#print axioms DSS.DarbouxSigma.T_conj
#print axioms DSS.DarbouxSigma.norm_rho
#print axioms DSS.DarbouxSigma.Icc_one
#print axioms DSS.DarbouxSigma.Icc_one_succ
#print axioms DSS.DarbouxSigma.range_ends
#print axioms DSS.DarbouxSigma.bj_split
#print axioms DSS.DarbouxSigma.T_add2
#print axioms DSS.DarbouxSigma.T_add3
#print axioms DSS.DarbouxSigma.g0_one
#print axioms DSS.DarbouxSigma.g0_two
#print axioms DSS.DarbouxSigma.g2_one
#print axioms DSS.DarbouxSigma.g2_two
#print axioms DSS.DarbouxSigma.sel_eq
#print axioms DSS.DarbouxSigma.split
#print axioms DSS.DarbouxSigma.cancel_exact
#print axioms DSS.DarbouxSigma.DFx_ne
#print axioms DSS.DarbouxSigma.DGx_ne
#print axioms DSS.DarbouxSigma.I_pows
#print axioms DSS.DarbouxSigma.symF_x
#print axioms DSS.DarbouxSigma.symG_x
#print axioms DSS.DarbouxSigma.x_lt
#print axioms DSS.DarbouxSigma.x_tendsto
#print axioms DSS.DarbouxSigma.lim_symF
#print axioms DSS.DarbouxSigma.lim_symG
#print axioms DSS.DarbouxSigma.t_succ
#print axioms DSS.DarbouxSigma.t_pos
#print axioms DSS.DarbouxSigma.r_sq
#print axioms DSS.DarbouxSigma.r_nonneg
#print axioms DSS.DarbouxSigma.r_ge
#print axioms DSS.DarbouxSigma.r_le
#print axioms DSS.DarbouxSigma.r_mono
#print axioms DSS.DarbouxSigma.r_mono'
#print axioms DSS.DarbouxSigma.t_logconv
#print axioms DSS.DarbouxSigma.t_prod_anti
#print axioms DSS.DarbouxSigma.t_prod_le_ends
#print axioms DSS.DarbouxSigma.t_ratio
#print axioms DSS.DarbouxSigma.sbp
#print axioms DSS.DarbouxSigma.phi_ne
#print axioms DSS.DarbouxSigma.sbp_G
#print axioms DSS.DarbouxSigma.one_add_ne
#print axioms DSS.DarbouxSigma.phix_eq
#print axioms DSS.DarbouxSigma.Q_tendsto
#print axioms DSS.DarbouxSigma.sbp_G_tail
#print axioms DSS.DarbouxSigma.control_mono_m0
#print axioms DSS.DarbouxSigma.control_mono_w
#print axioms DSS.DarbouxSigma.control_logconv_l0
#print axioms DSS.DarbouxSigma.control_r_ge_one
#print axioms DSS.DarbouxSigma.control_lim_symF
#print axioms DSS.DarbouxSigma.control_lim_symG
