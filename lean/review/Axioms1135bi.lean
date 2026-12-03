import DSS

/-!
Axioms of the #1135 theorems of Proposition 4 step (iv), Binet's series of the prefactor (FORMAL.md row 8), and their
controls: every theorem of `DSS/Proposition4Binet.lean`. Run from `lean/` after `lake build`:

    lake env lean review/Axioms1135bi.lean
-/

#print axioms DSS.Proposition4Binet.weight_le
#print axioms DSS.Proposition4Binet.norm_coeff_mul_le
#print axioms DSS.Proposition4Binet.wsum_nonneg
#print axioms DSS.Proposition4Binet.wsum_mul
#print axioms DSS.Proposition4Binet.wsum_one
#print axioms DSS.Proposition4Binet.wsum_pow
#print axioms DSS.Proposition4Binet.term_le_wsum
#print axioms DSS.Proposition4Binet.pexp_bound
#print axioms DSS.Proposition4Binet.isBigO_cpow_nat
#print axioms DSS.Proposition4Binet.pow_isBigO_pow
#print axioms DSS.Proposition4Binet.tendsto_pow_nhdsGT
#print axioms DSS.Proposition4Binet.coeff_mk_pow_eq_zero
#print axioms DSS.Proposition4Binet.pexp_eq_sum
#print axioms DSS.Proposition4Binet.coeff_trunc_pow
#print axioms DSS.Proposition4Binet.eval_trunc
#print axioms DSS.Proposition4Binet.exp_asymp
#print axioms DSS.Proposition4Binet.hasDerivAt_one_sub_exp_neg
#print axioms DSS.Proposition4Binet.E_of_ne
#print axioms DSS.Proposition4Binet.E_zero
#print axioms DSS.Proposition4Binet.differentiable_E
#print axioms DSS.Proposition4Binet.E_ne_zero
#print axioms DSS.Proposition4Binet.exp_neg_lt_one
#print axioms DSS.Proposition4Binet.one_sub_exp_ofReal
#print axioms DSS.Proposition4Binet.E_ofReal_ne_zero
#print axioms DSS.Proposition4Binet.hasDerivAt_Nn
#print axioms DSS.Proposition4Binet.Nn_zero
#print axioms DSS.Proposition4Binet.differentiable_Nn
#print axioms DSS.Proposition4Binet.dslope_Nn_zero
#print axioms DSS.Proposition4Binet.M_of_ne
#print axioms DSS.Proposition4Binet.differentiable_M
#print axioms DSS.Proposition4Binet.Nn_sub
#print axioms DSS.Proposition4Binet.M_zero
#print axioms DSS.Proposition4Binet.F_zero
#print axioms DSS.Proposition4Binet.differentiableAt_F
#print axioms DSS.Proposition4Binet.norm_exp_sub_one_sub_le
#print axioms DSS.Proposition4Binet.norm_exp_sub_one_le'
#print axioms DSS.Proposition4Binet.F_ofReal
#print axioms DSS.Proposition4Binet.norm_F_le
#print axioms DSS.Proposition4Binet.continuousOn_F
#print axioms DSS.Proposition4Binet.norm_cexp_neg_mul
#print axioms DSS.Proposition4Binet.norm_exp_mul_F_le
#print axioms DSS.Proposition4Binet.integrableOn_F
#print axioms DSS.Proposition4Binet.differentiableOn_H
#print axioms DSS.Proposition4Binet.laplace_term
#print axioms DSS.Proposition4Binet.re_nat_add_one
#print axioms DSS.Proposition4Binet.laplace_nat
#print axioms DSS.Proposition4Binet.integrableOn_laplace_nat
#print axioms DSS.Proposition4Binet.laplace_nat_real
#print axioms DSS.Proposition4Binet.frullani
#print axioms DSS.Proposition4Binet.integrableOn_frullani
#print axioms DSS.Proposition4Binet.norm_I_le
#print axioms DSS.Proposition4Binet.I_sub
#print axioms DSS.Proposition4Binet.step_factor
#print axioms DSS.Proposition4Binet.g_eq
#print axioms DSS.Proposition4Binet.hasFPowerSeriesOnBall_H
#print axioms DSS.Proposition4Binet.hasFPowerSeriesAt_H
#print axioms DSS.Proposition4Binet.I_kap
#print axioms DSS.Proposition4Binet.watson_H
#print axioms DSS.Proposition4Binet.tendsto_two_mul
#print axioms DSS.Proposition4Binet.L_asymp_succ
#print axioms DSS.Proposition4Binet.L_asymp
#print axioms DSS.Proposition4Binet.Q_eventually
#print axioms DSS.Proposition4Binet.Q_asymp
#print axioms DSS.Proposition4Binet.bcoef_zero
#print axioms DSS.Proposition4Binet.hser_coeff_zero
#print axioms DSS.Proposition4Binet.bcoef_one
#print axioms DSS.Proposition4Binet.norm_ell_le
#print axioms DSS.Proposition4Binet.bcoef_bound
#print axioms DSS.Proposition4Binet.binet
#print axioms DSS.Proposition4Binet.control_b1
#print axioms DSS.Proposition4Binet.control_frullani_sign
#print axioms DSS.Proposition4Binet.control_step_term
#print axioms DSS.Proposition4Binet.control_F_analytic
