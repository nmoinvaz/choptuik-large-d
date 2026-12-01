import DSS

/-!
Axioms of the #1135 lemmas for row 13 of proof/FORMAL.md (Lemma B5.1 (1)–(2) of proof/C_selection.md §10.1: the
phase Φ continued into the upper (lower) quadrant is w + iπ/2 (w − iπ/2), and nw = 1/(2u) + 1/(4nu²) + …) and their
controls: every theorem and lemma of `DSS/LemmaB51.lean`. Run from `lean/` after `lake build`:

    lake env lean review/Axioms1135n.lean
-/

#print axioms DSS.LemmaB51.wC_ofReal
#print axioms DSS.LemmaB51.Phi_real
#print axioms DSS.LemmaB51.im_one_sub_inv_sq
#print axioms DSS.LemmaB51.one_sub_sq_eq
#print axioms DSS.LemmaB51.Phi_upper
#print axioms DSS.LemmaB51.Phi_lower
#print axioms DSS.LemmaB51.continuousAt_wC
#print axioms DSS.LemmaB51.Phi_up
#print axioms DSS.LemmaB51.Phi_dn
#print axioms DSS.LemmaB51.exp_Phi_upper
#print axioms DSS.LemmaB51.exp_Phi_lower
#print axioms DSS.LemmaB51.mem_V_of_im_ne
#print axioms DSS.LemmaB51.mem_V_of_real
#print axioms DSS.LemmaB51.V_real
#print axioms DSS.LemmaB51.Qup_subset_V
#print axioms DSS.LemmaB51.Qdn_subset_V
#print axioms DSS.LemmaB51.isOpen_V
#print axioms DSS.LemmaB51.starConvex_V
#print axioms DSS.LemmaB51.isPreconnected_V
#print axioms DSS.LemmaB51.Phi_differentiableOn
#print axioms DSS.LemmaB51.continuation_eq
#print axioms DSS.LemmaB51.lemmaB51_1
#print axioms DSS.LemmaB51.V_admissible
#print axioms DSS.LemmaB51.nw_of_sq
#print axioms DSS.LemmaB51.nw_hasSum
#print axioms DSS.LemmaB51.nwTerm_head
#print axioms DSS.LemmaB51.nw_sub_le
#print axioms DSS.LemmaB51.exp_nw
#print axioms DSS.LemmaB51.nw_ofReal
#print axioms DSS.LemmaB51.nwR_sub_ge
#print axioms DSS.LemmaB51.Qup_neBot
#print axioms DSS.LemmaB51.Qdn_neBot
#print axioms DSS.LemmaB51.control_up_sign
#print axioms DSS.LemmaB51.control_no_limit
#print axioms DSS.LemmaB51.control_rel_nu
