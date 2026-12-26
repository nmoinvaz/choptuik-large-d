import DSS

/-!
Axioms of the #1329 theorems of `DSS/EchoFreeStart.lean`, `DSS/EchoFreeNode.lean`, `DSS/EchoFreeDecay.lean` and `DSS/EchoFreeCapstone.lean` (Theorem 1 of notes/NEW_MATH.md: the center's solution, its start in the cone,
the node at N not whole; proof/FORMAL.md rows 68 and 69). Run from `lean/` after `lake build`:

    lake env lean review/Axioms_leancenter2.lean

Each must print only propext, Classical.choice and Quot.sound.
-/

-- row 68: the start in the cone, the plane flow, the solution reaches y = 1
#print axioms DSS.EchoFreeStart.gg_transversal
#print axioms DSS.EchoFreeStart.S4_invariant_Ioc
#print axioms DSS.EchoFreeStart.coeff_sh
#print axioms DSS.EchoFreeStart.ok_sh_of
#print axioms DSS.EchoFreeStart.ev_sh
#print axioms DSS.EchoFreeStart.ev_zero
#print axioms DSS.EchoFreeStart.sh_add
#print axioms DSS.EchoFreeStart.coeff_two
#print axioms DSS.EchoFreeStart.ok_sh
#print axioms DSS.EchoFreeStart.chic_eq
#print axioms DSS.EchoFreeStart.ev_continuousAt
#print axioms DSS.EchoFreeStart.Ec_zero
#print axioms DSS.EchoFreeStart.Ec_continuousAt
#print axioms DSS.EchoFreeStart.center_start
#print axioms DSS.EchoFreeStart.beta_center
#print axioms DSS.EchoFreeStart.center_curve_ode
#print axioms DSS.EchoFreeStart.aof_spec
#print axioms DSS.EchoFreeStart.center_q_pos
#print axioms DSS.EchoFreeStart.center_P_pos
#print axioms DSS.EchoFreeStart.center_reaches_cone
#print axioms DSS.EchoFreeStart.coeff_zero_of_ev_zero
#print axioms DSS.EchoFreeStart.eq_zero_of_ev_zero
#print axioms DSS.EchoFreeStart.series_eq_of_ev_eq
#print axioms DSS.EchoFreeStart.sol_of_eqs
#print axioms DSS.EchoFreeStart.center_unique

-- row 69: the node at N not whole: divisors, the analytic slow curve
#print axioms DSS.EchoFreeNode.div1_ge
#print axioms DSS.EchoFreeNode.div1_min
#print axioms DSS.EchoFreeNode.div2_ge
#print axioms DSS.EchoFreeNode.div2_ge_near
#print axioms DSS.EchoFreeNode.sq2_zero_one
#print axioms DSS.EchoFreeNode.sum_range_shift
#print axioms DSS.EchoFreeNode.sq2_sum
#print axioms DSS.EchoFreeNode.cub_le
#print axioms DSS.EchoFreeNode.cubW_sum
#print axioms DSS.EchoFreeNode.slow_step
#print axioms DSS.EchoFreeNode.exists_gap
#print axioms DSS.EchoFreeNode.slowB_pos
#print axioms DSS.EchoFreeNode.slowRho_pos
#print axioms DSS.EchoFreeNode.slowRho_mul
#print axioms DSS.EchoFreeNode.slow_bound
#print axioms DSS.EchoFreeNode.slow_ok
#print axioms DSS.EchoFreeNode.ne_of_gap
#print axioms DSS.EchoFreeNode.Eser_zero
#print axioms DSS.EchoFreeNode.ev_zero_series
#print axioms DSS.EchoFreeNode.ev_two
#print axioms DSS.EchoFreeNode.slow_curve
#print axioms DSS.EchoFreeNode.slow_curve_zero
#print axioms DSS.EchoFreeNode.Hf_bound
#print axioms DSS.EchoFreeNode.deviation
#print axioms DSS.EchoFreeNode.abs_ev_le
#print axioms DSS.EchoFreeNode.deriv_bound
#print axioms DSS.EchoFreeNode.slow_curve_deviation

-- row 68: psi^2/w tends to 0 at the cone
#print axioms DSS.EchoFreeDecay.barrier_down
#print axioms DSS.EchoFreeDecay.decay_ineq
#print axioms DSS.EchoFreeDecay.s_decay
#print axioms DSS.EchoFreeDecay.exists_small
#print axioms DSS.EchoFreeDecay.cone_s_decay
#print axioms DSS.EchoFreeDecay.cone_s_tendsto
#print axioms DSS.EchoFreeDecay.center_s_decay

-- row 69: the center's curve at the node
#print axioms DSS.EchoFreeCapstone.Hf_bound_pow
#print axioms DSS.EchoFreeCapstone.deviation_pow
#print axioms DSS.EchoFreeCapstone.pow_bound
#print axioms DSS.EchoFreeCapstone.slow_ev_bound
#print axioms DSS.EchoFreeCapstone.plane_from_cone
#print axioms DSS.EchoFreeCapstone.center_curve_deviation
