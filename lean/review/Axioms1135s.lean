import DSS

/-!
Axioms of the #1135 theorems for row 15 of proof/FORMAL.md (Lemma B6′ of proof/C_selection.md §12: the phase,
the transport, the Laplace bound and the Gronwall bounds) and their controls: every theorem of
`DSS/LemmaB6P.lean`. Run from `lean/` after `lake build`:

    lake env lean review/Axioms1135s.lean
-/

#print axioms DSS.LemmaB6P.hasDerivAt_PhiR
#print axioms DSS.LemmaB6P.ell_eq_PhiR
#print axioms DSS.LemmaB6P.psi_eq
#print axioms DSS.LemmaB6P.hasDerivAt_psi
#print axioms DSS.LemmaB6P.ell_zero
#print axioms DSS.LemmaB6P.ell_pos
#print axioms DSS.LemmaB6P.half_le_ell
#print axioms DSS.LemmaB6P.ell_monotoneOn
#print axioms DSS.LemmaB6P.psi_strictMonoOn
#print axioms DSS.LemmaB6P.exp_npsi
#print axioms DSS.LemmaB6P.wt_eq
#print axioms DSS.LemmaB6P.wt_add
#print axioms DSS.LemmaB6P.wt_zero
#print axioms DSS.LemmaB6P.wt_nonneg
#print axioms DSS.LemmaB6P.continuousAt_wt
#print axioms DSS.LemmaB6P.continuousOn_wt
#print axioms DSS.LemmaB6P.tendsto_exp_npsi
#print axioms DSS.LemmaB6P.hasDerivAt_exp_npsi
#print axioms DSS.LemmaB6P.hasDerivAt_wt
#print axioms DSS.LemmaB6P.continuousAt_ell
#print axioms DSS.LemmaB6P.hasDerivAt_ansatz
#print axioms DSS.LemmaB6P.transport_cancel
#print axioms DSS.LemmaB6P.laplace
#print axioms DSS.LemmaB6P.integral_wt_eq
#print axioms DSS.LemmaB6P.laplace_exp
#print axioms DSS.LemmaB6P.v_bound
#print axioms DSS.LemmaB6P.gronwall_history
#print axioms DSS.LemmaB6P.remainder_bound
#print axioms DSS.LemmaB6P.exp_sub_one_le_mul_exp
#print axioms DSS.LemmaB6P.lemmaB6P_remainder
#print axioms DSS.LemmaB6P.sup_bound_end
#print axioms DSS.LemmaB6P.control_psi_sign
#print axioms DSS.LemmaB6P.control_ell_one
#print axioms DSS.LemmaB6P.control_unpinned
#print axioms DSS.LemmaB6P.control_backward
