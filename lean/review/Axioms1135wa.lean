import DSS

/-!
Axioms of the #1135 theorems of row 21's last two links (FORMAL.md row 21) and their controls: every theorem of
`DSS/Route3Linear.lean` and `DSS/Route3Whole.lean`. Run from `lean/` after `lake build`:

    lake env lean review/Axioms1135wa.lean
-/

#print axioms DSS.Route3Linear.lapG_mul
#print axioms DSS.Route3Linear.Xf_mul
#print axioms DSS.Route3Linear.pow3
#print axioms DSS.Route3Linear.Ss_scale
#print axioms DSS.Route3Linear.Sd_scale
#print axioms DSS.Route3Linear.d3_scale
#print axioms DSS.Route3Linear.F2_scale
#print axioms DSS.Route3Linear.E_scale
#print axioms DSS.Route3Linear.dpsi_scale
#print axioms DSS.Route3Linear.R_scale
#print axioms DSS.Route3Linear.dR_scale
#print axioms DSS.Route3Linear.M3_scale
#print axioms DSS.Route3Linear.ok_M3
#print axioms DSS.Route3Linear.dR_M3
#print axioms DSS.Route3Linear.norm_dR_M3
#print axioms DSS.Route3Linear.dR_cube
#print axioms DSS.Route3Linear.control_scale_filter
#print axioms DSS.Route3Whole.join
#print axioms DSS.Route3Whole.Mh_minus
#print axioms DSS.Route3Whole.Mh_zero
#print axioms DSS.Route3Whole.Mh_plus
#print axioms DSS.Route3Whole.tail_of
#print axioms DSS.Route3Whole.tail_minus
#print axioms DSS.Route3Whole.tail_zero
#print axioms DSS.Route3Whole.tail_plus
#print axioms DSS.Route3Whole.head_eq
#print axioms DSS.Route3Whole.whole_of
#print axioms DSS.Route3Whole.head_minus
#print axioms DSS.Route3Whole.head_zero
#print axioms DSS.Route3Whole.head_plus
#print axioms DSS.Route3Whole.whole_minus
#print axioms DSS.Route3Whole.whole_zero
#print axioms DSS.Route3Whole.whole_plus
#print axioms DSS.Route3Whole.exp_3_lt
#print axioms DSS.Route3Whole.control_whole_p
#print axioms DSS.Route3Whole.control_head_p
