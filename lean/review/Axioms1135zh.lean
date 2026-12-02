import DSS

/-!
Axioms of the #1135 theorems for ⟨F²⟩ of a trigonometric polynomial and Proposition 3 (i)'s profile (FORMAL.md
row 7), and their controls: every theorem of `DSS/Proposition3Mean.lean`. Run from `lean/` after `lake build`:

    lake env lean review/Axioms1135zh.lean
-/

#print axioms DSS.Proposition3Cons.integral_cos_int
#print axioms DSS.Proposition3Cons.integral_sin_int
#print axioms DSS.Proposition3Cons.continuous_trm
#print axioms DSS.Proposition3Cons.integral_trm
#print axioms DSS.Proposition3Cons.trm_mul
#print axioms DSS.Proposition3Cons.integral_trm_mul
#print axioms DSS.Proposition3Cons.avgF2_trig
#print axioms DSS.Proposition3Cons.avgF2_two_sines
#print axioms DSS.Proposition3Cons.avgF2_profile
#print axioms DSS.Proposition3Cons.profile_continuous
#print axioms DSS.Proposition3Cons.profile_periodic
#print axioms DSS.Proposition3Cons.light_cone_profile
#print axioms DSS.Proposition3Cons.consequence_i_profile
#print axioms DSS.Proposition3Cons.control_same_freq
#print axioms DSS.Proposition3Cons.control_zero_freq
#print axioms DSS.Proposition3Cons.control_no_half
