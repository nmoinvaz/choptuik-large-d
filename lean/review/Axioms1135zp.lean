import DSS

/-!
Axioms of the #1135 theorems for Darboux's theorem and step (iii) of Proposition 4 (FORMAL.md row 8), and their
controls: every theorem of `DSS/DarbouxCoeff.lean` and `DSS/DarbouxH.lean`. Run from `lean/` after `lake build`:

    lake env lean review/Axioms1135zp.lean
-/

#print axioms DSS.DarbouxCoeff.not_neg_nat
#print axioms DSS.DarbouxCoeff.A_eq_R
#print axioms DSS.DarbouxCoeff.norm_A_eq
#print axioms DSS.DarbouxCoeff.A_upper
#print axioms DSS.DarbouxCoeff.A_lower
#print axioms DSS.DarbouxCoeff.one_le_succ
#print axioms DSS.DarbouxCoeff.Dec.C_nonneg
#print axioms DSS.DarbouxCoeff.Dec.mono
#print axioms DSS.DarbouxCoeff.Dec.add
#print axioms DSS.DarbouxCoeff.Dec.const_mul
#print axioms DSS.DarbouxCoeff.summable_succ_rpow
#print axioms DSS.DarbouxCoeff.sum_antidiag_le
#print axioms DSS.DarbouxCoeff.sum_antidiag_le'
#print axioms DSS.DarbouxCoeff.pair_bound
#print axioms DSS.DarbouxCoeff.Dec.mul
#print axioms DSS.DarbouxCoeff.Dec.summable_norm
#print axioms DSS.DarbouxCoeff.tail_succ
#print axioms DSS.DarbouxCoeff.tsum_eq_tail
#print axioms DSS.DarbouxCoeff.quot_identity
#print axioms DSS.DarbouxCoeff.Dec.quot_dec
#print axioms DSS.DarbouxCoeff.A_zero
#print axioms DSS.DarbouxCoeff.A_pascal
#print axioms DSS.DarbouxCoeff.Bin_pascal
#print axioms DSS.DarbouxCoeff.Dec.bin
#print axioms DSS.DarbouxCoeff.Ser.bin
#print axioms DSS.DarbouxCoeff.Ser.mul
#print axioms DSS.DarbouxCoeff.Ser.coeff_eq
#print axioms DSS.DarbouxCoeff.holo_ser_dec
#print axioms DSS.DarbouxCoeff.Ser.boundary
#print axioms DSS.DarbouxCoeff.not_int
#print axioms DSS.DarbouxCoeff.hc_sub
#print axioms DSS.DarbouxCoeff.one_sub_mem_slitPlane
#print axioms DSS.DarbouxCoeff.lam_cube
#print axioms DSS.DarbouxCoeff.cube_identity
#print axioms DSS.DarbouxCoeff.coeff_Bin
#print axioms DSS.DarbouxCoeff.mk_coeff'
#print axioms DSS.DarbouxCoeff.Dec.binP
#print axioms DSS.DarbouxCoeff.Dec.addP
#print axioms DSS.DarbouxCoeff.Dec.CmulP
#print axioms DSS.DarbouxCoeff.Dec.mkP
#print axioms DSS.DarbouxCoeff.Ser.binP
#print axioms DSS.DarbouxCoeff.Dec.CpowP
#print axioms DSS.DarbouxCoeff.Dec.three1P
#print axioms DSS.DarbouxCoeff.Dec.three2P
#print axioms DSS.DarbouxCoeff.coeff_of_identity
#print axioms DSS.DarbouxCoeff.bound_of_identity
#print axioms DSS.DarbouxCoeff.darboux
#print axioms DSS.DarbouxH.exists_log_ball
#print axioms DSS.DarbouxH.eventuallyEq_of_exp
#print axioms DSS.DarbouxH.one_sub_div_mem_slitPlane
#print axioms DSS.DarbouxH.eq_on_segment
#print axioms DSS.DarbouxH.tau_ne
#print axioms DSS.DarbouxH.w_factor
#print axioms DSS.DarbouxH.differentiable_wq
#print axioms DSS.DarbouxH.ne_zero_of_factor
#print axioms DSS.DarbouxH.wq_ne_zero
#print axioms DSS.DarbouxH.wq_ne_zero_ball
#print axioms DSS.DarbouxH.q_ne_zero
#print axioms DSS.DarbouxH.const_of_ray
#print axioms DSS.DarbouxH.re_alpha
#print axioms DSS.DarbouxH.exists_E
#print axioms DSS.DarbouxH.consts
#print axioms DSS.DarbouxH.step_iii
#print axioms DSS.DarbouxH.choose_eq_Gamma
#print axioms DSS.DarbouxH.hcl_ne_zero
#print axioms DSS.DarbouxH.term_ne_zero
#print axioms DSS.DarbouxH.norm_term_ge
#print axioms DSS.DarbouxH.delta_bound
#print axioms DSS.DarbouxH.hc_alpha
#print axioms DSS.DarbouxH.step_iii_paper
#print axioms DSS.DarbouxH.exists_series
#print axioms DSS.DarbouxH.uniq
#print axioms DSS.DarbouxH.no_bound
#print axioms DSS.DarbouxH.control_of
#print axioms DSS.DarbouxH.control_drop
#print axioms DSS.DarbouxH.choose_shift
#print axioms DSS.DarbouxH.control_shift
#print axioms DSS.DarbouxH.exp_two_pi_ne_one
#print axioms DSS.DarbouxH.control_branch
