import DSS

/-!
Axioms of the #1135 theorems of Proposition 4 step (v) and eq:prop4 (FORMAL.md row 8), and their controls: every theorem
of `DSS/Proposition4Product.lean`. Run from `lean/` after `lake build`:

    lake env lean review/Axioms1135pa.lean
-/

#print axioms DSS.Proposition4Product.Asymp.isBigO_one
#print axioms DSS.Proposition4Product.isBigO_poly
#print axioms DSS.Proposition4Product.asymp_mul
#print axioms DSS.Proposition4Product.Asymp.const_mul
#print axioms DSS.Proposition4Product.Asymp.congr
#print axioms DSS.Proposition4Product.asymp_of_hasFPowerSeriesAt
#print axioms DSS.Proposition4Product.asymp_unique
#print axioms DSS.Proposition4Product.dcoef_zero
#print axioms DSS.Proposition4Product.asymp_one_add_cpow
#print axioms DSS.Proposition4Product.dcoef_bound
#print axioms DSS.Proposition4Product.ccoef_zero
#print axioms DSS.Proposition4Product.wsum_le_of_geom
#print axioms DSS.Proposition4Product.wsum_le_of_gevrey
#print axioms DSS.Proposition4Product.ccoef_bound
#print axioms DSS.Proposition4Product.P_ne_zero
#print axioms DSS.Proposition4Product.y_asymp
#print axioms DSS.Proposition4Product.y_unique
#print axioms DSS.Proposition4Product.all_of_eventually
#print axioms DSS.Proposition4Product.all_of_eventually_one
#print axioms DSS.Proposition4Product.Mk_eq
#print axioms DSS.Proposition4Product.Gamma_alpha_ne_zero
#print axioms DSS.Proposition4Product.Gamma_beta_ne_zero
#print axioms DSS.Proposition4Product.Gamma_gamma_ne_zero
#print axioms DSS.Proposition4Product.Lc_ne_zero
#print axioms DSS.Proposition4Product.T_ne_zero
#print axioms DSS.Proposition4Product.K0_ne_zero
#print axioms DSS.Proposition4Product.T_identity
#print axioms DSS.Proposition4Product.norm_T_neg_one
#print axioms DSS.Proposition4Product.weight_ne_one
#print axioms DSS.Proposition4Product.norm_Mk_ge
#print axioms DSS.Proposition4Product.norm_T_zero
#print axioms DSS.Proposition4Product.gamma_gfac
#print axioms DSS.Proposition4Product.R_eventually
#print axioms DSS.Proposition4Product.K0_acoef
#print axioms DSS.Proposition4Product.ycoef_eq
#print axioms DSS.Proposition4Product.norm_le_one_add
#print axioms DSS.Proposition4Product.upper_at
#print axioms DSS.Proposition4Product.error_at
#print axioms DSS.Proposition4Product.gfac_pos
#print axioms DSS.Proposition4Product.eq_prop4
#print axioms DSS.Proposition4Product.Mk_ne_zero
#print axioms DSS.Proposition4Product.two_bounds_absurd
#print axioms DSS.Proposition4Product.control_drop_neg_one
#print axioms DSS.Proposition4Product.scaled_not_asymp
#print axioms DSS.Proposition4Product.two_cpow_I_half_ne_one
#print axioms DSS.Proposition4Product.control_K_scale
#print axioms DSS.Proposition4Product.control_combine
