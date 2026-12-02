import DSS

/-!
Axioms of the #1135 theorems for route 3's interior r_j (notes/P6_route3.md §10.1, B3 and B5: the triples, the bound
|r_j| ≤ CrTot ν P |p|/j² and the hypothesis `hr` of `tail_minus`, `tail_zero` and `tail_plus`) and their controls: every
theorem of `DSS/Route3Interior.lean`. Run from `lean/` after `lake build`:

    lake env lean review/Axioms1135w.lean
-/

#print axioms DSS.Route3Interior.t_zero
#print axioms DSS.Route3Interior.t_prod_le_k
#print axioms DSS.Route3Interior.lapse
#print axioms DSS.Route3Interior.t_le_ratio
#print axioms DSS.Route3Interior.gam_pos
#print axioms DSS.Route3Interior.iv_pos
#print axioms DSS.Route3Interior.piece
#print axioms DSS.Route3Interior.sumA
#print axioms DSS.Route3Interior.piece'
#print axioms DSS.Route3Interior.sumB
#print axioms DSS.Route3Interior.sumC
#print axioms DSS.Route3Interior.norm_X_le
#print axioms DSS.Route3Interior.norm_lapG_le
#print axioms DSS.Route3Interior.norm_bI_le
#print axioms DSS.Route3Interior.mem_trip
#print axioms DSS.Route3Interior.trip_minus
#print axioms DSS.Route3Interior.trip_zero
#print axioms DSS.Route3Interior.trip_plus
#print axioms DSS.Route3Interior.card_trip_minus
#print axioms DSS.Route3Interior.card_trip_zero
#print axioms DSS.Route3Interior.card_trip_plus
#print axioms DSS.Route3Interior.PA_le
#print axioms DSS.Route3Interior.arith
#print axioms DSS.Route3Interior.rint_le
#print axioms DSS.Route3Interior.rint_minus
#print axioms DSS.Route3Interior.rint_zero
#print axioms DSS.Route3Interior.rint_plus
#print axioms DSS.Route3Interior.tail_minus'
#print axioms DSS.Route3Interior.tail_zero'
#print axioms DSS.Route3Interior.tail_plus'
#print axioms DSS.Route3Interior.control_label_only
#print axioms DSS.Route3Interior.control_LWx
#print axioms DSS.Route3Interior.control_P_one
#print axioms DSS.Route3Interior.control_nu_one
