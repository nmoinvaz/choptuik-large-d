import DSS

/-!
Axioms of the #1135 theorems for Proposition 3's consequences (i) and (iii) (row 7 of proof/FORMAL.md) and their
controls: every theorem of `DSS/Proposition3Cons.lean`. Run from `lean/` after `lake build`:

    lake env lean review/Axioms1135zb.lean
-/

#print axioms DSS.Proposition3Cons.chr_zero
#print axioms DSS.Proposition3Cons.chr_eq_iff
#print axioms DSS.Proposition3Cons.tendsto_chr
#print axioms DSS.Proposition3Cons.uIcc_sub
#print axioms DSS.Proposition3Cons.kern_eq_comp
#print axioms DSS.Proposition3Cons.int_kern_eq
#print axioms DSS.Proposition3Cons.intervalIntegrable_sq
#print axioms DSS.Proposition3Cons.Hosc_periodic
#print axioms DSS.Proposition3Cons.continuous_Hosc
#print axioms DSS.Proposition3Cons.Hosc_bound
#print axioms DSS.Proposition3Cons.int_kern_light_cone
#print axioms DSS.Proposition3Cons.light_cone_bound
#print axioms DSS.Proposition3Cons.g_eq
#print axioms DSS.Proposition3Cons.kern_nonneg
#print axioms DSS.Proposition3Cons.gravity_le_one
#print axioms DSS.Proposition3Cons.gravity_light_cone
#print axioms DSS.Proposition3Cons.gravity_tendsto_zero
#print axioms DSS.Proposition3Cons.exp_nPhi
#print axioms DSS.Proposition3Cons.fastDiff_eq
#print axioms DSS.Proposition3Cons.centre_limit
#print axioms DSS.Proposition3Cons.a0_eq_zero_of_tendsto
#print axioms DSS.Proposition3Cons.regular_of_bounded
#print axioms DSS.Proposition3Cons.regular_of_tendsto_zero
#print axioms DSS.Proposition3Cons.consequence_iii
#print axioms DSS.Proposition3Cons.consequence_iii_vanish
#print axioms DSS.Proposition3Cons.consequence_i
#print axioms DSS.Proposition3Cons.integral_sin_sq_two_pi
#print axioms DSS.Proposition3Cons.avgF2_sin
#print axioms DSS.Proposition3Cons.avgF2_one
#print axioms DSS.Proposition3Cons.exists_log_eq
#print axioms DSS.Proposition3Cons.control_w0
#print axioms DSS.Proposition3Cons.control_exponent_sign
#print axioms DSS.Proposition3Cons.control_n2
#print axioms DSS.Proposition3Cons.control_centre_power
