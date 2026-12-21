import DSS

/-!
Axioms of the #1313 lemmas (proof/FORMAL.md row 50: the explicit Keller–Segel profile: `DSS/KellerSegel.lean`) and their controls. Run from `lean/` after
`lake build`:

    lake env lean review/Axioms1313c.lean
-/

#print axioms DSS.KellerSegel.q_pos
#print axioms DSS.KellerSegel.hasDerivAt_q
#print axioms DSS.KellerSegel.hasDerivAt_S0
#print axioms DSS.KellerSegel.hasDerivAt_S1
#print axioms DSS.KellerSegel.hasDerivAt_S2
#print axioms DSS.KellerSegel.profile_eq
#print axioms DSS.KellerSegel.profile_residual
#print axioms DSS.KellerSegel.S0_zero
#print axioms DSS.KellerSegel.crossing
#print axioms DSS.KellerSegel.crossing_unique
#print axioms DSS.KellerSegel.x2S0_tendsto
#print axioms DSS.KellerSegel.hasDerivAt_psi
#print axioms DSS.KellerSegel.hasDerivAt_psi1
#print axioms DSS.KellerSegel.psi_eq
#print axioms DSS.KellerSegel.linRes_eq
#print axioms DSS.KellerSegel.linRes_one
#print axioms DSS.KellerSegel.linRes_not_solution
#print axioms DSS.KellerSegel.profile_control
#print axioms DSS.KellerSegel.linRes_control
#print axioms DSS.KellerSegel.crossing_control
