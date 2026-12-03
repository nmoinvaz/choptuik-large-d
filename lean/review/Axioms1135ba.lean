import DSS

/-!
Axioms of the #1135 theorems of Lemma B6′ in full (FORMAL.md row 15), and their controls: every theorem of
`DSS/LemmaB6PVolterra.lean`, `DSS/LemmaB6PTransport.lean`, `DSS/LemmaB6PPower.lean` and `DSS/LemmaB6PSolve.lean`. Run
from `lean/` after `lake build`:

    lake env lean review/Axioms1135ba.lean
-/

#print axioms DSS.LemmaB6PVolterra.bw_pos
#print axioms DSS.LemmaB6PVolterra.bw_zero
#print axioms DSS.LemmaB6PVolterra.one_le_bw
#print axioms DSS.LemmaB6PVolterra.continuous_bw
#print axioms DSS.LemmaB6PVolterra.monotoneOn_bw
#print axioms DSS.LemmaB6PVolterra.hasDerivAt_bw
#print axioms DSS.LemmaB6PVolterra.integral_bw
#print axioms DSS.LemmaB6PVolterra.volterra
#print axioms DSS.LemmaB6PVolterra.kernel_integrable
#print axioms DSS.LemmaB6PVolterra.volterra_kernel
#print axioms DSS.LemmaB6PVolterra.control_unweighted
#print axioms DSS.LemmaB6PVolterra.control_rho_one
#print axioms DSS.LemmaB6PTransport.norm_kern
#print axioms DSS.LemmaB6PTransport.continuousOn_pw
#print axioms DSS.LemmaB6PTransport.comp_eq_one_comm
#print axioms DSS.LemmaB6PTransport.norm_apply_le_of_norm_le_one
#print axioms DSS.LemmaB6PTransport.norm_one_le
#print axioms DSS.LemmaB6PTransport.transport
#print axioms DSS.LemmaB6PPower.sum_smul_mul_sum_smul
#print axioms DSS.LemmaB6PPower.norm_epow
#print axioms DSS.LemmaB6PPower.hasDerivAt_epow
#print axioms DSS.LemmaB6PPower.hasDerivAt_pw
#print axioms DSS.LemmaB6PPower.pw_comp_pw
#print axioms DSS.LemmaB6PPower.pw_neg_comp
#print axioms DSS.LemmaB6PPower.comp_pw_neg
#print axioms DSS.LemmaB6PPower.norm_pw_le
#print axioms DSS.LemmaB6PSolve.intervalIntegrable_of_bound
#print axioms DSS.LemmaB6PSolve.integral_G
#print axioms DSS.LemmaB6PSolve.norm_AG
#print axioms DSS.LemmaB6PSolve.solve_r
#print axioms DSS.LemmaB6PSolve.lemmaB6P_full
#print axioms DSS.LemmaB6PSolve.control_frobenius_order
#print axioms DSS.LemmaB6PSolve.frobenius_order_attained
