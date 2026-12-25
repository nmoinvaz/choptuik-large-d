import DSS.EchoFreeSRec
import DSS.EchoFreeSBound
import DSS.EchoFreeSTail
import DSS.EchoFreeSGeom
import DSS.EchoFreeSWsum
import DSS.EchoFreeSMain
import DSS.EchoFreeSMach
import DSS.EchoFreeSCheck
import DSS.EchoFreeSQ
import DSS.EchoFreeS
import DSS.EchoFreeSInst
import DSS.EchoFreeSRoute
import DSS.EchoFreeLimit
import DSS.EchoFreeCount
import DSS.EchoFreeContract
import DSS.EchoFreeContractPath
import DSS.EchoFreeContractInt

/-!
Axioms of the #1329 part 3 library (proof/FORMAL.md rows 58 to 60: `DSS/EchoFreeS*.lean`, `EchoFreeLimit.lean`,
`EchoFreeCount.lean`, `EchoFreeContract*.lean`). Run from `lean/` after `lake build`:

    lake env lean review/Axioms_leanwhole.lean

Every theorem must print only propext, Classical.choice, Quot.sound (the `decide +kernel` theorems `check_n` use no
other axiom; there is no `native_decide`).
-/

#print axioms DSS.EchoFreeS.seqG_succ
#print axioms DSS.EchoFreeS.b_one
#print axioms DSS.EchoFreeS.b_succ
#print axioms DSS.EchoFreeS.b_four
#print axioms DSS.EchoFreeS.b_eq_pairs
#print axioms DSS.EchoFreeS.b_decomp
#print axioms DSS.EchoFreeS.abs_term_le
#print axioms DSS.EchoFreeS.sum_le_via_map
#print axioms DSS.EchoFreeS.restBound
#print axioms DSS.EchoFreeS.pos_of_win
#print axioms DSS.EchoFreeS.chain
#print axioms DSS.EchoFreeS.W_succ_le
#print axioms DSS.EchoFreeS.geom_sum
#print axioms DSS.EchoFreeS.poly_A
#print axioms DSS.EchoFreeS.Aq_step
#print axioms DSS.EchoFreeS.Gq_step
#print axioms DSS.EchoFreeS.PI_mono
#print axioms DSS.EchoFreeS.Gq_mono
#print axioms DSS.EchoFreeS.inner_le
#print axioms DSS.EchoFreeS.tgt_sum_le
#print axioms DSS.EchoFreeS.W_anti
#print axioms DSS.EchoFreeS.W_two_le
#print axioms DSS.EchoFreeS.W_two_le'
#print axioms DSS.EchoFreeS.sum_le_via_mapQ
#print axioms DSS.EchoFreeS.Wsum_le
#print axioms DSS.EchoFreeS.env_ratio
#print axioms DSS.EchoFreeS.env_dom
#print axioms DSS.EchoFreeS.win_step
#print axioms DSS.EchoFreeS.tail
#print axioms DSS.EchoFreeS.dot_map_range
#print axioms DSS.EchoFreeS.run_inv
#print axioms DSS.EchoFreeS.getD_run
#print axioms DSS.EchoFreeS.Cert_congr
#print axioms DSS.EchoFreeS.PIr_eq
#print axioms DSS.EchoFreeS.PIf_eq
#print axioms DSS.EchoFreeS.CertT_imp
#print axioms DSS.EchoFreeS.check_sound
#print axioms DSS.EchoFreeS.aQ_mul_pow
#print axioms DSS.EchoFreeS.lateSign_of_win
#print axioms DSS.EchoFreeS.lateSign_of_check
#print axioms DSS.EchoFreeS.aQ_four
#print axioms DSS.EchoFreeS.not_lateSign_four
#print axioms DSS.EchoFreeS.check_5
#print axioms DSS.EchoFreeS.check_20
#print axioms DSS.EchoFreeS.check_range
#print axioms DSS.EchoFreeS.lateSign_range
#print axioms DSS.EchoFreeS.prod_pos_of_sign
#print axioms DSS.EchoFreeS.infinitely_many_members
#print axioms DSS.EchoFreeLimit.c_zero
#print axioms DSS.EchoFreeLimit.c_succ
#print axioms DSS.EchoFreeLimit.c_pos
#print axioms DSS.EchoFreeLimit.c_ge
#print axioms DSS.EchoFreeLimit.factorial_le_c
#print axioms DSS.EchoFreeLimit.coeff_X_mul_derivative
#print axioms DSS.EchoFreeLimit.c_series_eq
#print axioms DSS.EchoFreeLimit.radius_eq_zero
#print axioms DSS.EchoFreeCount.count_exists_unique
#print axioms DSS.EchoFreeCount.count_location
#print axioms DSS.EchoFreeCount.count_three_quarters
#print axioms DSS.EchoFreeCount.count_infinite
#print axioms DSS.EchoFreeCount.nonvacuous
#print axioms DSS.EchoFreeCount.nonvacuous_value
#print axioms DSS.EchoFreeContract.D_facts
#print axioms DSS.EchoFreeContract.c_bound
#print axioms DSS.EchoFreeContract.inv_sub_one_bound
#print axioms DSS.EchoFreeContract.bfun_bound
#print axioms DSS.EchoFreeContract.bfun_lip
#print axioms DSS.EchoFreeContract.sqrt2_mul_34
#print axioms DSS.EchoFreeContract.sqrt2_mul_30
#print axioms DSS.EchoFreeContract.path_re
#print axioms DSS.EchoFreeContract.path_norm_ge
#print axioms DSS.EchoFreeContract.path_mem
#print axioms DSS.EchoFreeContract.path_lip
#print axioms DSS.EchoFreeContract.d_ge
#print axioms DSS.EchoFreeContract.norm_one_add_I
#print axioms DSS.EchoFreeContract.T_ball
#print axioms DSS.EchoFreeContract.T_lip
