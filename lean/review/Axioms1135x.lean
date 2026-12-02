import DSS

/-!
Axioms of the #1135 theorems for C₃ at the ω of §6.5's table (row 16 part B of proof/FORMAL.md, proof/D_entire.md
§6.3 and §6.5: C₃ = 105.45, 109.80 and 114.32 at 0.99, 1 and 1.01 ω∞ for J = 1600, 113.07 at ω∞ for J = 200) and
their controls: every theorem of `DSS/DarbouxSigmaBw.lean`. Run from `lean/` after `lake build`:

    lake env lean review/Axioms1135x.lean
-/

#print axioms DSS.DarbouxSigmaBw.r_le_of
#print axioms DSS.DarbouxSigmaBw.C3_of
#print axioms DSS.DarbouxSigmaBw.rest_sum_of
#print axioms DSS.DarbouxSigmaBw.rest_tsum_of
#print axioms DSS.DarbouxSigmaBw.abs_cw
#print axioms DSS.DarbouxSigmaBw.BHi_99
#print axioms DSS.DarbouxSigmaBw.BHi_100
#print axioms DSS.DarbouxSigmaBw.BHi_101
#print axioms DSS.DarbouxSigmaBw.BHi_100_200
#print axioms DSS.DarbouxSigmaBw.C3_99
#print axioms DSS.DarbouxSigmaBw.C3_100
#print axioms DSS.DarbouxSigmaBw.C3_101
#print axioms DSS.DarbouxSigmaBw.C3_100_200
#print axioms DSS.DarbouxSigmaBw.rest_tsum_99
#print axioms DSS.DarbouxSigmaBw.rest_tsum_100
#print axioms DSS.DarbouxSigmaBw.rest_tsum_101
#print axioms DSS.DarbouxSigmaBw.rest_tsum_100_200
#print axioms DSS.DarbouxSigmaBw.control_BHi_99
#print axioms DSS.DarbouxSigmaBw.control_BHi_101
#print axioms DSS.DarbouxSigmaBw.control_BHi_omega
#print axioms DSS.DarbouxSigmaBw.control_R0
#print axioms DSS.DarbouxSigmaBw.control_BHi_99_800
#print axioms DSS.DarbouxSigmaBw.control_BHi_100_200
