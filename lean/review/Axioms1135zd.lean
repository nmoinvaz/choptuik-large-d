import DSS

/-!
Axioms of the #1135 theorems for the rates of Proposition 4's steps (vi) and (iv) (FORMAL.md row 8) and their
controls: every theorem of `DSS/Proposition4Rate.lean`. Run from `lean/` after `lake build`:

    lake env lean review/Axioms1135zd.lean
-/

#print axioms DSS.Proposition4Rate.norm_prod_one_add_sub_one_sub_sum_le
#print axioms DSS.Proposition4Rate.exp_sub_one_sub_mono
#print axioms DSS.Proposition4Rate.telescope_eq
#print axioms DSS.Proposition4Rate.telescope_bound
#print axioms DSS.Proposition4Rate.telescope_bound2
#print axioms DSS.Proposition4Rate.inv_sq_le_telescope
#print axioms DSS.Proposition4Rate.sum_inv_sq_le
#print axioms DSS.Proposition4Rate.sum_inv_cube_le
#print axioms DSS.Proposition4Rate.sum_telescope
#print axioms DSS.Proposition4Rate.norm_mul_add_ge
#print axioms DSS.Proposition4Rate.Gamma_add_ne_zero
#print axioms DSS.Proposition4Rate.Fr_step
#print axioms DSS.Proposition4Rate.Fr_tendsto
#print axioms DSS.Proposition4Rate.Fr_tendsto_shift
#print axioms DSS.Proposition4Rate.natCast_add_eq
#print axioms DSS.Proposition4Rate.norm_u_le
#print axioms DSS.Proposition4Rate.norm_e_le
#print axioms DSS.Proposition4Rate.sum_norm_u_le
#print axioms DSS.Proposition4Rate.Fr_bound
#print axioms DSS.Proposition4Rate.Fr_bound2
#print axioms DSS.Proposition4Rate.ratio_hyp
#print axioms DSS.Proposition4Rate.ratio_q
#print axioms DSS.Proposition4Rate.norm_q
#print axioms DSS.Proposition4Rate.k0_hyp
#print axioms DSS.Proposition4Rate.ratio_bound
#print axioms DSS.Proposition4Rate.ratio_second
#print axioms DSS.Proposition4Rate.eventually_k0
#print axioms DSS.Proposition4Rate.ratio_isBigO
#print axioms DSS.Proposition4Rate.ratio_second_isBigO
#print axioms DSS.Proposition4Rate.not_isBigO_inv
#print axioms DSS.Proposition4Rate.control_ratio_coeff
#print axioms DSS.Proposition4Rate.control_ratio_rate
#print axioms DSS.Proposition4Rate.Gamma_sub_ne_zero
#print axioms DSS.Proposition4Rate.ofReal_cpow_ne_zero
#print axioms DSS.Proposition4Rate.g_step
#print axioms DSS.Proposition4Rate.u_bound
#print axioms DSS.Proposition4Rate.g_tendsto
#print axioms DSS.Proposition4Rate.g_bound
#print axioms DSS.Proposition4Rate.Gamma_ne_zero_of_im
#print axioms DSS.Proposition4Rate.kap_pos
#print axioms DSS.Proposition4Rate.Q_eq
#print axioms DSS.Proposition4Rate.Q_bound
#print axioms DSS.Proposition4Rate.Q_isBigO
#print axioms DSS.Proposition4Rate.Q_tendsto
#print axioms DSS.Proposition4Rate.prefactor_isBigO
#print axioms DSS.Proposition4Rate.Q0_mul
#print axioms DSS.Proposition4Rate.control_no_two
