import DSS

/-!
Axioms of the #1329 theorems of `DSS/EchoFreeCont.lean`, `DSS/EchoFreeFlow.lean`, `DSS/EchoFreeSlowCont.lean`, `DSS/EchoFreeUnif.lean` and
`DSS/EchoFreePole.lean` (Theorem 1 of notes/NEW_MATH.md, steps 2 and 3: the center's constant C(N) is continuous between whole numbers and
has the pole of the normal form; proof/FORMAL.md rows 85 and 86). Run from `lean/` after `lake build`:

    lake env lean review/Axioms_leannode.lean

Each must print only propext, Classical.choice and Quot.sound.
-/

-- row 85: the center series depend continuously on the datum a; the start in the cone is uniform
#print axioms DSS.EchoFreeCont.coeff_cont_built
#print axioms DSS.EchoFreeCont.ev_joint
#print axioms DSS.EchoFreeCont.center_ev_joint
#print axioms DSS.EchoFreeCont.center_start_unif

-- row 85: the plane flow depends continuously on N (Grönwall)
#print axioms DSS.EchoFreeFlow.fld_lip_joint
#print axioms DSS.EchoFreeFlow.flow_compare
#print axioms DSS.EchoFreeFlow.chi_lip
#print axioms DSS.EchoFreeFlow.flow_cont

-- row 85: the slow series depend continuously on N, one radius near a non-whole N₀
#print axioms DSS.EchoFreeSlowCont.Rj_cont
#print axioms DSS.EchoFreeSlowCont.echoA_cont
#print axioms DSS.EchoFreeSlowCont.slow_unif

-- row 85: the rate, the explicit constants, the center's constant, its continuity
#print axioms DSS.EchoFreeUnif.rate_lemma
#print axioms DSS.EchoFreeUnif.s_decay_explicit
#print axioms DSS.EchoFreeUnif.rderiv
#print axioms DSS.EchoFreeUnif.H_bound_explicit
#print axioms DSS.EchoFreeUnif.dev_explicit
#print axioms DSS.EchoFreeUnif.cone_s_decay_explicit
#print axioms DSS.EchoFreeUnif.plane_sol
#print axioms DSS.EchoFreeUnif.valid_of_start
#print axioms DSS.EchoFreeUnif.valid_agree
#print axioms DSS.EchoFreeUnif.decay_unif
#print axioms DSS.EchoFreeUnif.cont_of_rate
#print axioms DSS.EchoFreeUnif.center_data_exists
#print axioms DSS.EchoFreeUnif.limit_exists_valid
#print axioms DSS.EchoFreeUnif.center_const_exists
#print axioms DSS.EchoFreeUnif.Cc_spec
#print axioms DSS.EchoFreeUnif.Lf_cont
#print axioms DSS.EchoFreeUnif.aof_cont
#print axioms DSS.EchoFreeUnif.Cc_continuousAt
#print axioms DSS.EchoFreeUnif.Cc_continuousOn_gap

-- row 86: the reference curve, the residual, the bound on C + a_K, the pole, NormalFormData for the center, the zeros
#print axioms DSS.EchoFreeUnif.one_sub_rpow_bound
#print axioms DSS.EchoFreeUnif.theta_deriv
#print axioms DSS.EchoFreeUnif.theta_resonance
#print axioms DSS.EchoFreeUnif.theta_bound
#print axioms DSS.EchoFreeUnif.theta'_bound
#print axioms DSS.EchoFreeUnif.EPhi_abstract
#print axioms DSS.EchoFreeUnif.forced_bound
#print axioms DSS.EchoFreeUnif.rderiv_forced
#print axioms DSS.EchoFreeUnif.coe_Ppoly
#print axioms DSS.EchoFreeUnif.coe_Epoly
#print axioms DSS.EchoFreeUnif.coeff_Eser_congr
#print axioms DSS.EchoFreeUnif.Eser_trunc_low
#print axioms DSS.EchoFreeUnif.Eser_trunc_k
#print axioms DSS.EchoFreeUnif.tt_trunc_zero
#print axioms DSS.EchoFreeUnif.sq2_trunc_zero
#print axioms DSS.EchoFreeUnif.Eser_trunc_high
#print axioms DSS.EchoFreeUnif.Pv_deriv
#print axioms DSS.EchoFreeUnif.eval_Ppoly
#print axioms DSS.EchoFreeUnif.eval_Epoly
#print axioms DSS.EchoFreeUnif.Epoly_coeff
#print axioms DSS.EchoFreeUnif.Epoly_resid
#print axioms DSS.EchoFreeUnif.Pv_bound
#print axioms DSS.EchoFreeUnif.tail_bound
#print axioms DSS.EchoFreeUnif.echoA_cont_le
#print axioms DSS.EchoFreeUnif.pole_one
#print axioms DSS.EchoFreeUnif.coeff_trunc_high
#print axioms DSS.EchoFreeUnif.pole_consts_cont
#print axioms DSS.EchoFreeUnif.Bpole_cont
#print axioms DSS.EchoFreeUnif.pole_bound_at
#print axioms DSS.EchoFreeUnif.pole_limit
#print axioms DSS.EchoFreeUnif.normalFormData_Cc
#print axioms DSS.EchoFreeUnif.echoFree_zeros_center
