import DSS

/-!
Axioms of the #1329 Theorem 1 of notes/NEW_MATH.md (proof/FORMAL.md rows 55 to 57: `DSS/EchoFreeSigns.lean`,
`DSS/EchoFreeAlgebra.lean`, `DSS/EchoFreeCone.lean`, `DSS/EchoFreeZero.lean`) and their controls. Run from `lean/`
after `lake build`:

    lake env lean review/Axioms_leanecho.lean

Each must print only propext, Classical.choice and Quot.sound.
-/

-- row 55: the signs
#print axioms DSS.EchoFreeSigns.tt_congr
#print axioms DSS.EchoFreeSigns.sq2_congr
#print axioms DSS.EchoFreeSigns.cub_congr
#print axioms DSS.EchoFreeSigns.Rj_congr
#print axioms DSS.EchoFreeSigns.stepA_congr
#print axioms DSS.EchoFreeSigns.P_of_lt
#print axioms DSS.EchoFreeSigns.P_of_le
#print axioms DSS.EchoFreeSigns.echoA_zero
#print axioms DSS.EchoFreeSigns.echoA_eq_step
#print axioms DSS.EchoFreeSigns.echoA_one
#print axioms DSS.EchoFreeSigns.echoA_spec
#print axioms DSS.EchoFreeSigns.S6
#print axioms DSS.EchoFreeSigns.Rj_pos
#print axioms DSS.EchoFreeSigns.echoA_pos
#print axioms DSS.EchoFreeSigns.echoR_pos
#print axioms DSS.EchoFreeSigns.echoR_control_n4
#print axioms DSS.EchoFreeSigns.echoR_control_edge
#print axioms DSS.EchoFreeSigns.echoA_spec_control
#print axioms DSS.EchoFreeSigns.S6_control
-- row 55: the identities S1 to S7
#print axioms DSS.EchoFreeAlgebra.beta_eq
#print axioms DSS.EchoFreeAlgebra.S1
#print axioms DSS.EchoFreeAlgebra.G_eq
#print axioms DSS.EchoFreeAlgebra.derivs
#print axioms DSS.EchoFreeAlgebra.S2
#print axioms DSS.EchoFreeAlgebra.S3
#print axioms DSS.EchoFreeAlgebra.S4a
#print axioms DSS.EchoFreeAlgebra.S4b
#print axioms DSS.EchoFreeAlgebra.S4_ineq
#print axioms DSS.EchoFreeAlgebra.S5_expand
#print axioms DSS.EchoFreeAlgebra.S5_root
#print axioms DSS.EchoFreeAlgebra.S5_lt_half
#print axioms DSS.EchoFreeAlgebra.hasDerivAt_W
#print axioms DSS.EchoFreeAlgebra.hasDerivAt_beta
#print axioms DSS.EchoFreeAlgebra.S3_fields
#print axioms DSS.EchoFreeAlgebra.coeff_ser_eq
#print axioms DSS.EchoFreeAlgebra.coeff_X_add_ser
#print axioms DSS.EchoFreeAlgebra.coeff_sq
#print axioms DSS.EchoFreeAlgebra.coeff_cub
#print axioms DSS.EchoFreeAlgebra.Eser_eq
#print axioms DSS.EchoFreeAlgebra.coeff_ser
#print axioms DSS.EchoFreeAlgebra.coeff_ser_echoA
#print axioms DSS.EchoFreeAlgebra.point_eqs
#print axioms DSS.EchoFreeAlgebra.point_M
#print axioms DSS.EchoFreeAlgebra.S3_control
#print axioms DSS.EchoFreeAlgebra.S2_control
#print axioms DSS.EchoFreeAlgebra.S7_control
-- row 56: the cone
#print axioms DSS.EchoFreeCone.fld_eq
#print axioms DSS.EchoFreeCone.br_pos
#print axioms DSS.EchoFreeCone.pos_of_transversal
#print axioms DSS.EchoFreeCone.cone_invariant_gen
#print axioms DSS.EchoFreeCone.cone_invariant
#print axioms DSS.EchoFreeCone.cone_invariant_Ioc
#print axioms DSS.EchoFreeCone.psi_tendsto
#print axioms DSS.EchoFreeCone.cl_mem
#print axioms DSS.EchoFreeCone.cl_of_mem
#print axioms DSS.EchoFreeCone.cl_lipschitz
#print axioms DSS.EchoFreeCone.fld_bound
#print axioms DSS.EchoFreeCone.fld_contDiffOn
#print axioms DSS.EchoFreeCone.clField_lipschitz
#print axioms DSS.EchoFreeCone.clField_continuousOn
#print axioms DSS.EchoFreeCone.cone_exists
#print axioms DSS.EchoFreeCone.cone_unique
#print axioms DSS.EchoFreeCone.cone_exists_Ioc
#print axioms DSS.EchoFreeCone.q_pos
#print axioms DSS.EchoFreeCone.transversal_control
#print axioms DSS.EchoFreeCone.q_pos_control
#print axioms DSS.EchoFreeCone.psi_tendsto_control
-- row 57: the zero
#print axioms DSS.EchoFreeZero.zero_between
#print axioms DSS.EchoFreeZero.xi_pow
#print axioms DSS.EchoFreeZero.normal_form_solution
#print axioms DSS.EchoFreeZero.const_of_curve
#print axioms DSS.EchoFreeZero.limit_of_rep
#print axioms DSS.EchoFreeZero.normalForm_of_data
#print axioms DSS.EchoFreeZero.Cmodel_of_mem
#print axioms DSS.EchoFreeZero.Cmodel_data
#print axioms DSS.EchoFreeZero.zero_in_gap
#print axioms DSS.EchoFreeZero.echoFree_zeros
#print axioms DSS.EchoFreeZero.echoFree_rsq
#print axioms DSS.EchoFreeZero.zero_between_control
