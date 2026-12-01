import DSS

/-!
Axioms of the #1135 lemmas for row 22 of proof/FORMAL.md (the ℓ = 2 operator of notes/L2_MODE.md §8.3 as the
ℓ = 0 operator conjugated by sY; L2_C2_REVIEW.md finding 7) and their controls:
every theorem of `DSS/L2Operator.lean`. Run from `lean/` after `lake build`:

    lake env lean review/Axioms1135i.lean
-/

#print axioms DSS.L2Operator.ds_sph
#print axioms DSS.L2Operator.dt_sph
#print axioms DSS.L2Operator.dχ_sph
#print axioms DSS.L2Operator.ds_conj
#print axioms DSS.L2Operator.dt_conj
#print axioms DSS.L2Operator.dχ_conj
#print axioms DSS.L2Operator.rowW_sph
#print axioms DSS.L2Operator.rowE_sph
#print axioms DSS.L2Operator.rowW_conj
#print axioms DSS.L2Operator.rowE_conj
#print axioms DSS.L2Operator.deriv_cos_two
#print axioms DSS.L2Operator.bracket_cos_two
#print axioms DSS.L2Operator.W_conj_l2
#print axioms DSS.L2Operator.E_conj_l2
#print axioms DSS.L2Operator.W_conj_l2_warps
#print axioms DSS.L2Operator.E_conj_l2_warps
#print axioms DSS.L2Operator.deriv_cos_sq
#print axioms DSS.L2Operator.bracket_cos_sq
#print axioms DSS.L2Operator.W_conj_cos_sq
#print axioms DSS.L2Operator.E_conj_cos_sq
#print axioms DSS.L2Operator.sin_pi_div_four_ne
#print axioms DSS.L2Operator.cos_pi_div_four_ne
#print axioms DSS.L2Operator.W_control
#print axioms DSS.L2Operator.E_control
#print axioms DSS.L2Operator.bracket_control
