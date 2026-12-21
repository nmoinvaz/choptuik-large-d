import DSS

/-!
Axioms of the #1321 part 2 lemmas (`DSS/ZEqChange.lean`, row 26(a)): the change of variables to z = β²x² − 1, its two
derivative rules, the dictionary to `SuperCrit.lean`'s residuals, and their controls. Run from `lean/` after
`lake build`:

    lake env lean review/Axioms1321b.lean
-/

#print axioms DSS.ZEq.dict_U0
#print axioms DSS.ZEq.dict_q1
#print axioms DSS.ZEq.dict_q2
#print axioms DSS.ZEq.dict_p1
#print axioms DSS.ZEq.dict_p2
#print axioms DSS.ZEq.dict_x2
#print axioms DSS.ZEq.dict_LA
#print axioms DSS.ZEq.dict_Mop
#print axioms DSS.ZEq.dict_resA
#print axioms DSS.ZEq.dict_resB
#print axioms DSS.ZEq.dict_resE1
#print axioms DSS.ZEq.dict_resE2
#print axioms DSS.ZEq.iff_of_eq_mul
#print axioms DSS.ZEq.sqrt2_ne'
#print axioms DSS.ZEq.core_E1
#print axioms DSS.ZEq.core_E2
#print axioms DSS.ZEq.core_A
#print axioms DSS.ZEq.core_B
#print axioms DSS.ZEq.hasDerivAt_zf_x
#print axioms DSS.ZEq.hasDerivAt_zf_t
#print axioms DSS.ZEq.zf_ne
#print axioms DSS.ZEq.zf_beta_ne
#print axioms DSS.ZEq.hasDerivAt_comp_x
#print axioms DSS.ZEq.hasDerivAt_comp_t
#print axioms DSS.ZEq.x_dx_rule
#print axioms DSS.ZEq.dt_rule
#print axioms DSS.ZEq.zf_facts
#print axioms DSS.ZEq.hasDerivAt_yF_x
#print axioms DSS.ZEq.hasDerivAt_yF_t
#print axioms DSS.ZEq.hasDerivAt_cF_x
#print axioms DSS.ZEq.hasDerivAt_uF_x
#print axioms DSS.ZEq.hasDerivAt_sF_x
#print axioms DSS.ZEq.hasDerivAt_sF_t
#print axioms DSS.ZEq.cx2_eq
#print axioms DSS.ZEq.cp1_eq
#print axioms DSS.ZEq.cp2_eq
#print axioms DSS.ZEq.zvars_iff
#print axioms DSS.ZEq.control_x_dx
#print axioms DSS.ZEq.control_dt
#print axioms DSS.ZEq.control_zE1
#print axioms DSS.ZEq.control_eps
