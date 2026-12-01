import DSS

/-!
Axioms of the #1135 lemmas for row 7 of proof/FORMAL.md (Proposition 3 of the math paper: the fast mode, its
transport equation eq:transport and the solution eq:transportsol along the characteristics) and their controls:
every theorem of `DSS/Proposition3.lean`. Run from `lean/` after `lake build`:

    lake env lean review/Axioms1135k.lean
-/

#print axioms DSS.Proposition3.hasDerivAt_line
#print axioms DSS.Proposition3.hasDerivAt_E3
#print axioms DSS.Proposition3.hasDerivAt_E4
#print axioms DSS.Proposition3.lin3_smul
#print axioms DSS.Proposition3.lin4_smul
#print axioms DSS.Proposition3.hasDerivAt_Phi
#print axioms DSS.Proposition3.hasDerivAt_fast
#print axioms DSS.Proposition3.hasDerivAt_B
#print axioms DSS.Proposition3.expand3
#print axioms DSS.Proposition3.expand4
#print axioms DSS.Proposition3.orders_vanish
#print axioms DSS.Proposition3.continuous_Q3
#print axioms DSS.Proposition3.continuous_Q4
#print axioms DSS.Proposition3.res3_tendsto_iff
#print axioms DSS.Proposition3.res4_tendsto_iff
#print axioms DSS.Proposition3.tendsto_h
#print axioms DSS.Proposition3.res3_sqrt
#print axioms DSS.Proposition3.res4_sqrt
#print axioms DSS.Proposition3.leading_iff
#print axioms DSS.Proposition3.leading_B
#print axioms DSS.Proposition3.Phi_unique
#print axioms DSS.Proposition3.Fast.dPhi_mul
#print axioms DSS.Proposition3.Fast.with
#print axioms DSS.Proposition3.transport_iff_defect
#print axioms DSS.Proposition3.transport_F
#print axioms DSS.Proposition3.solv_identity
#print axioms DSS.Proposition3.solvable_iff
#print axioms DSS.Proposition3.proposition3
#print axioms DSS.Proposition3.hasDerivAt_chr
#print axioms DSS.Proposition3.hasDerivAt_dx
#print axioms DSS.Proposition3.hasDerivAt_dθ
#print axioms DSS.Proposition3.hasDerivAt_along
#print axioms DSS.Proposition3.transport_iff_char
#print axioms DSS.Proposition3.continuousOn_kern
#print axioms DSS.Proposition3.hasDerivAt_int_kern
#print axioms DSS.Proposition3.g_ode
#print axioms DSS.Proposition3.g_pos
#print axioms DSS.Proposition3.ode_multiples
#print axioms DSS.Proposition3.transport_iff_formula
#print axioms DSS.Proposition3.fast_jet
#print axioms DSS.Proposition3.proposition3_full
#print axioms DSS.Proposition3.control_slow
#print axioms DSS.Proposition3.fast_J0
#print axioms DSS.Proposition3.control_transport_sign
#print axioms DSS.Proposition3.control_prefactor
#print axioms DSS.Proposition3.control_dc_scale
