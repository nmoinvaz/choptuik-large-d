import DSS

/-!
Axioms of the #1135 lemmas for rows 2–5 of proof/FORMAL.md (Proposition 2 of the math paper: C(n, s) ≠ 0, the
reduction to Gauss's equation, ₂F₁'s derivative and equation, and the light-cone coefficient without the connection
formula) and their controls: every theorem of `DSS/Proposition2.lean`. Run from `lean/` after `lake build`:

    lake env lean review/Axioms1135c.lean
-/

#print axioms DSS.Proposition2.not_pole_of_im
#print axioms DSS.Proposition2.not_pole_of_re
#print axioms DSS.Proposition2.Cns_ne_zero
#print axioms DSS.Proposition2.hasDerivAt_ofReal
#print axioms DSS.Proposition2.reduction
#print axioms DSS.Proposition2.sq_mem
#print axioms DSS.Proposition2.Lop_gauss
#print axioms DSS.Proposition2.Cns_ne_zero_control
#print axioms DSS.Proposition2.reduction_control
#print axioms DSS.Proposition2.Lop_gauss_control
#print axioms DSS.Proposition2.ND.succ
#print axioms DSS.Proposition2.F_eq_tsum
#print axioms DSS.Proposition2.T_zero
#print axioms DSS.Proposition2.T_succ
#print axioms DSS.Proposition2.T_rec
#print axioms DSS.Proposition2.summable_T
#print axioms DSS.Proposition2.hasDerivAt_series
#print axioms DSS.Proposition2.hasDerivAt_F
#print axioms DSS.Proposition2.hasSum_F
#print axioms DSS.Proposition2.hasSum_sh
#print axioms DSS.Proposition2.gauss_F
#print axioms DSS.Proposition2.ND_abk
#print axioms DSS.Proposition2.y_solves
#print axioms DSS.Proposition2.ND_one
#print axioms DSS.Proposition2.hasDerivAt_F_control
#print axioms DSS.Proposition2.gauss_F_control
#print axioms DSS.Proposition2.y_solves_control
#print axioms DSS.Proposition2.hasSum_F1
#print axioms DSS.Proposition2.ND_re
#print axioms DSS.Proposition2.E_succ
#print axioms DSS.Proposition2.binom_ode
#print axioms DSS.Proposition2.binom
#print axioms DSS.Proposition2.poch_eq_prod
#print axioms DSS.Proposition2.poch_ne_zero
#print axioms DSS.Proposition2.GammaSeq_eq
#print axioms DSS.Proposition2.E_real
#print axioms DSS.Proposition2.ratio_tendsto
#print axioms DSS.Proposition2.hasSum_E_real
#print axioms DSS.Proposition2.tendsto_one_sub_rpow
#print axioms DSS.Proposition2.abel
#print axioms DSS.Proposition2.ND.add_nat
#print axioms DSS.Proposition2.Pm_succ
#print axioms DSS.Proposition2.Pm_eq
#print axioms DSS.Proposition2.iteratedDeriv_F
#print axioms DSS.Proposition2.deriv_limit
#print axioms DSS.Proposition2.analyticAt_F
#print axioms DSS.Proposition2.not_analytic
#print axioms DSS.Proposition2.not_analytic_sq
#print axioms DSS.Proposition2.sigma_abk
#print axioms DSS.Proposition2.not_pole_abk
#print axioms DSS.Proposition2.lightcone_coeff
#print axioms DSS.Proposition2.y_not_analytic
#print axioms DSS.Proposition2.tendsto_cpow_mul
#print axioms DSS.Proposition2.Hs_analytic
#print axioms DSS.Proposition2.Hs_one
#print axioms DSS.Proposition2.iteratedDeriv_form
#print axioms DSS.Proposition2.form_limit
#print axioms DSS.Proposition2.coeff_unique
#print axioms DSS.Proposition2.lightcone_coeff_unique
#print axioms DSS.Proposition2.T_one
#print axioms DSS.Proposition2.binom_control
#print axioms DSS.Proposition2.abel_control
#print axioms DSS.Proposition2.iteratedDeriv_F_control
#print axioms DSS.Proposition2.deriv_limit_control
#print axioms DSS.Proposition2.lightcone_coeff_control
#print axioms DSS.Proposition2.not_analytic_control
#print axioms DSS.Proposition2.y_not_analytic_control
#print axioms DSS.Proposition2.coeff_unique_control
