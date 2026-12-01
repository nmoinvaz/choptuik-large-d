import DSS

/-!
Axioms of the #1135 row 21 lemmas (P6 route 3: the tail's hand lemmas, Cr's final test, the C_μ assembly, the tail
sum and the head checks) and their controls: every theorem of `DSS/Route3Tail.lean` and `DSS/Route3Head.lean`. Run
from `lean/` after `lake build`:

    lake env lean review/Axioms1135b.lean
-/

#print axioms DSS.Route3.norm_a
#print axioms DSS.Route3.B1_lower
#print axioms DSS.Route3.B1_mono
#print axioms DSS.Route3.t_eq_norm_T
#print axioms DSS.Route3.r_ge
#print axioms DSS.Route3.r_pos
#print axioms DSS.Route3.t_pos
#print axioms DSS.Route3.t_succ
#print axioms DSS.Route3.r_sq
#print axioms DSS.Route3.r_le_succ
#print axioms DSS.Route3.r_mono
#print axioms DSS.Route3.t_mul_le
#print axioms DSS.Route3.lapse_sum
#print axioms DSS.Route3.t_ratio
#print axioms DSS.Route3.t_ratio'
#print axioms DSS.Route3.inv_factor
#print axioms DSS.Route3.B4_c
#print axioms DSS.Route3.B4_s
#print axioms DSS.Route3.ω_pos
#print axioms DSS.Route3.ω_le
#print axioms DSS.Route3.ω_sq_le
#print axioms DSS.Route3.r_le_of_sq
#print axioms DSS.Route3.r_sq_le
#print axioms DSS.Route3.ω_sq_le'
#print axioms DSS.Route3.r0_le
#print axioms DSS.Route3.r1_le
#print axioms DSS.Route3.r2_le
#print axioms DSS.Route3.invk_le
#print axioms DSS.Route3.CrTot_le
#print axioms DSS.Route3.CrHi3
#print axioms DSS.Route3.CrHi6
#print axioms DSS.Route3.t_one
#print axioms DSS.Route3.t_two
#print axioms DSS.Route3.t_three
#print axioms DSS.Route3.t_le
#print axioms DSS.Route3.Cr_three
#print axioms DSS.Route3.Cr_six
#print axioms DSS.Route3.prod_inv_eq
#print axioms DSS.Route3.t_ratio_invk
#print axioms DSS.Route3.assembly
#print axioms DSS.Route3.sum_inv_sq_aux
#print axioms DSS.Route3.tail_sum
#print axioms DSS.Route3.nu_div_j0
#print axioms DSS.Route3.Cr_at
#print axioms DSS.Route3.tail_minus
#print axioms DSS.Route3.tail_zero
#print axioms DSS.Route3.tail_plus
#print axioms DSS.Route3.tail_total
#print axioms DSS.Route3.ω_ge
#print axioms DSS.Route3.r_le_succ_control
#print axioms DSS.Route3.CrHi3_control
#print axioms DSS.Route3.tail_sum_control
#print axioms DSS.Route3.nu_div_j0_control
#print axioms DSS.Route3.Lexp_pos
#print axioms DSS.Route3.Lexp_le
#print axioms DSS.Route3.Lpow_le
#print axioms DSS.Route3.mem_oddNu
#print axioms DSS.Route3.entry_of_cover
#print axioms DSS.Route3.odd_ge_101
#print axioms DSS.Route3.head_le
#print axioms DSS.Route3.whole_le
#print axioms DSS.Route3.head_minus
#print axioms DSS.Route3.head_zero
#print axioms DSS.Route3.head_plus
#print axioms DSS.Route3.whole_minus
#print axioms DSS.Route3.whole_zero
#print axioms DSS.Route3.whole_plus
#print axioms DSS.Route3.headCheck_control_minus
#print axioms DSS.Route3.headCheck_control_zero
#print axioms DSS.Route3.headCheck_control_plus
#print axioms DSS.Route3.wholeCheck_control_minus
#print axioms DSS.Route3.wholeCheck_control_zero
#print axioms DSS.Route3.wholeCheck_control_plus
#print axioms DSS.Route3.cover_control
