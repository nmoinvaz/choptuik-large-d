import DSS

/-!
Axioms of the #1329 theorems of `DSS/EchoFreeCenter.lean` (Theorem 1 of notes/NEW_MATH.md: the center's solution, its start in the cone,
the node at N not whole; proof/FORMAL.md row 67). Run from `lean/` after `lake build`:

    lake env lean review/Axioms_leancenter.lean

Each must print only propext, Classical.choice and Quot.sound.
-/

-- row 67: the centre's solution (majorants, functions, E1-E4, M = 0, beta = a)
#print axioms DSS.EchoFreeCenter.conv_le
#print axioms DSS.EchoFreeCenter.nm_mul
#print axioms DSS.EchoFreeCenter.nm_nonneg
#print axioms DSS.EchoFreeCenter.nm_add
#print axioms DSS.EchoFreeCenter.nm_C_mul
#print axioms DSS.EchoFreeCenter.nm_one_le
#print axioms DSS.EchoFreeCenter.nm_split
#print axioms DSS.EchoFreeCenter.midW_sum
#print axioms DSS.EchoFreeCenter.built_rec
#print axioms DSS.EchoFreeCenter.mid_sub_one
#print axioms DSS.EchoFreeCenter.midW_sub_one
#print axioms DSS.EchoFreeCenter.rho_mid_le
#print axioms DSS.EchoFreeCenter.rho_sumd_le
#print axioms DSS.EchoFreeCenter.abs_inv_le_one
#print axioms DSS.EchoFreeCenter.b_le
#print axioms DSS.EchoFreeCenter.c_le
#print axioms DSS.EchoFreeCenter.abs_pval_le
#print axioms DSS.EchoFreeCenter.abs_mval_le
#print axioms DSS.EchoFreeCenter.sumd_sub_one
#print axioms DSS.EchoFreeCenter.R3_le
#print axioms DSS.EchoFreeCenter.R4_le
#print axioms DSS.EchoFreeCenter.shift_sum_le
#print axioms DSS.EchoFreeCenter.nm_Gs
#print axioms DSS.EchoFreeCenter.arith_b
#print axioms DSS.EchoFreeCenter.arith_y
#print axioms DSS.EchoFreeCenter.arith_final
#print axioms DSS.EchoFreeCenter.sum_b
#print axioms DSS.EchoFreeCenter.sum_c
#print axioms DSS.EchoFreeCenter.pm_le
#print axioms DSS.EchoFreeCenter.sum_Y
#print axioms DSS.EchoFreeCenter.step
#print axioms DSS.EchoFreeCenter.X0_pos
#print axioms DSS.EchoFreeCenter.X0_le
#print axioms DSS.EchoFreeCenter.rho0_pos
#print axioms DSS.EchoFreeCenter.tt_bound
#print axioms DSS.EchoFreeCenter.term_le_tt
#print axioms DSS.EchoFreeCenter.coeff_bound
#print axioms DSS.EchoFreeCenter.Ok.norm_summable
#print axioms DSS.EchoFreeCenter.Ok.summable
#print axioms DSS.EchoFreeCenter.ok_of_bound
#print axioms DSS.EchoFreeCenter.Ok.add
#print axioms DSS.EchoFreeCenter.Ok.neg
#print axioms DSS.EchoFreeCenter.Ok.sub
#print axioms DSS.EchoFreeCenter.Ok.C_mul
#print axioms DSS.EchoFreeCenter.Ok.const
#print axioms DSS.EchoFreeCenter.Ok.one
#print axioms DSS.EchoFreeCenter.Ok.X
#print axioms DSS.EchoFreeCenter.Ok.mul
#print axioms DSS.EchoFreeCenter.Ok.pow2
#print axioms DSS.EchoFreeCenter.Ok.deriv
#print axioms DSS.EchoFreeCenter.ev_add
#print axioms DSS.EchoFreeCenter.ev_neg
#print axioms DSS.EchoFreeCenter.ev_sub
#print axioms DSS.EchoFreeCenter.ev_C_mul
#print axioms DSS.EchoFreeCenter.ev_const
#print axioms DSS.EchoFreeCenter.ev_one
#print axioms DSS.EchoFreeCenter.ev_X
#print axioms DSS.EchoFreeCenter.ev_mul
#print axioms DSS.EchoFreeCenter.ev_pow2
#print axioms DSS.EchoFreeCenter.hasDerivAt_ev
#print axioms DSS.EchoFreeCenter.Mhat_diff
#print axioms DSS.EchoFreeCenter.coeff_X_diff
#print axioms DSS.EchoFreeCenter.zero_of_diff
#print axioms DSS.EchoFreeCenter.Mhat_zero
#print axioms DSS.EchoFreeCenter.Hhat_diff
#print axioms DSS.EchoFreeCenter.Hhat_eq
#print axioms DSS.EchoFreeCenter.ev_eqs
#print axioms DSS.EchoFreeCenter.ok_built
#print axioms DSS.EchoFreeCenter.center_sol_ne
#print axioms DSS.EchoFreeCenter.center_eqs
#print axioms DSS.EchoFreeCenter.center_M
#print axioms DSS.EchoFreeCenter.center_beta
#print axioms DSS.EchoFreeCenter.center_hasDerivAt
