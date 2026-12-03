import DSS

/-!
Axioms of the #1135 theorems for row 8 of proof/FORMAL.md (Proposition 4 of paper/math: the singularities and the
branch of H, the constants K_ℓ, the ℓ = −1 weight, the Gamma ratio, Lemma product and the x-interval) and their
controls: every theorem of `DSS/Proposition4.lean`. Run from `lean/` after `lake build`:

    lake env lean review/Axioms1135t.lean
-/

#print axioms DSS.Proposition4.tau_re
#print axioms DSS.Proposition4.tau_im
#print axioms DSS.Proposition4.tau_zero
#print axioms DSS.Proposition4.tau_neg_one
#print axioms DSS.Proposition4.exp_two_Phi
#print axioms DSS.Proposition4.exp_neg_two_tau
#print axioms DSS.Proposition4.w_tau
#print axioms DSS.Proposition4.w_eq_zero_iff
#print axioms DSS.Proposition4.hasDerivAt_w
#print axioms DSS.Proposition4.deriv_w_tau
#print axioms DSS.Proposition4.exp_two_tau
#print axioms DSS.Proposition4.one_sub_exp_eq_zero_iff
#print axioms DSS.Proposition4.norm_tau_sq
#print axioms DSS.Proposition4.norm_tau_neg_one
#print axioms DSS.Proposition4.norm_tau_ge
#print axioms DSS.Proposition4.norm_tau0_lt_pi_iff
#print axioms DSS.Proposition4.norm_tau0_gt_pi_iff
#print axioms DSS.Proposition4.norm_I_pi_int
#print axioms DSS.Proposition4.nearest_inside
#print axioms DSS.Proposition4.nearest_outside
#print axioms DSS.Proposition4.hasDerivAt_one_sub_exp
#print axioms DSS.Proposition4.q_of_ne
#print axioms DSS.Proposition4.q_zero
#print axioms DSS.Proposition4.differentiable_q
#print axioms DSS.Proposition4.Hg_real
#print axioms DSS.Proposition4.ray_signs
#print axioms DSS.Proposition4.div_mem_slitPlane
#print axioms DSS.Proposition4.log_div_of_im
#print axioms DSS.Proposition4.tau_im_ne_zero
#print axioms DSS.Proposition4.tau_ne_zero
#print axioms DSS.Proposition4.tau_arg_ne_pi
#print axioms DSS.Proposition4.q_tau
#print axioms DSS.Proposition4.q_ray_slit
#print axioms DSS.Proposition4.w_ray_slit
#print axioms DSS.Proposition4.differentiableAt_Hg
#print axioms DSS.Proposition4.branch
#print axioms DSS.Proposition4.Hg_ray
#print axioms DSS.Proposition4.h_limit
#print axioms DSS.Proposition4.log_neg_tau_zero
#print axioms DSS.Proposition4.log_neg_tau_neg_one
#print axioms DSS.Proposition4.K_identity
#print axioms DSS.Proposition4.term_identity
#print axioms DSS.Proposition4.tau_zero_conj
#print axioms DSS.Proposition4.arg_tau_neg_one_mem
#print axioms DSS.Proposition4.arg_tau_zero
#print axioms DSS.Proposition4.weight
#print axioms DSS.Proposition4.weight_lt_one_iff
#print axioms DSS.Proposition4.Gamma_add_nat_succ
#print axioms DSS.Proposition4.R_tendsto
#print axioms DSS.Proposition4.add_nat_ne_zero
#print axioms DSS.Proposition4.gamma_ratio
#print axioms DSS.Proposition4.fact_ratio
#print axioms DSS.Proposition4.pow_ratio
#print axioms DSS.Proposition4.pow_le_nat
#print axioms DSS.Proposition4.product_bound
#print axioms DSS.Proposition4.product_lemma
#print axioms DSS.Proposition4.control_product
#print axioms DSS.Proposition4.abs_Phi_lt_iff
#print axioms DSS.Proposition4.abs_Phi_lt_iff'
#print axioms DSS.Proposition4.exp_sqrt3_pi_bounds
#print axioms DSS.Proposition4.xm_xp_bounds
#print axioms DSS.Proposition4.control_interval
#print axioms DSS.Proposition4.Kc_ne_zero
#print axioms DSS.Proposition4.tau_cpow_ne_zero
#print axioms DSS.Proposition4.neg_one_term_not_small
#print axioms DSS.Proposition4.term_conj
#print axioms DSS.Proposition4.control_mu_neg
#print axioms DSS.Proposition4.control_K_sign
