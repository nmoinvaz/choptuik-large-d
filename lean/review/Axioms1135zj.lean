import DSS

/-!
Axioms of the #1135 theorems for component 0 of route 3's hC, §10.2's sup for the family ν of μ = ν (FORMAL.md
row 21), and their controls: every theorem of `DSS/Route3Sup.lean`. Run from `lean/` after `lake build`:

    lake env lean review/Axioms1135zj.lean
-/

#print axioms DSS.Route3Sup.famNu_cover
#print axioms DSS.Route3Sup.loM_le
#print axioms DSS.Route3Sup.le_hiM
#print axioms DSS.Route3Sup.ev_le_hiB
#print axioms DSS.Route3Sup.loB_le_ev
#print axioms DSS.Route3Sup.sq_le_sqB
#print axioms DSS.Route3Sup.sqLo_le_sq
#print axioms DSS.Route3Sup.loP_le_evP
#print axioms DSS.Route3Sup.evP_le_hiP
#print axioms DSS.Route3Sup.Fam.ok_sound
#print axioms DSS.Route3Sup.Fam.bad_sound
#print axioms DSS.Route3Sup.Fam.cover_sound
#print axioms DSS.Route3Sup.F2_zero
#print axioms DSS.Route3Sup.Cg_zero_nu
#print axioms DSS.Route3Sup.T1_sum
#print axioms DSS.Route3Sup.Cg_ab
#print axioms DSS.Route3Sup.Pab_red
#print axioms DSS.Route3Sup.Cg_mul
#print axioms DSS.Route3Sup.PRg_cast
#print axioms DSS.Route3Sup.PIg_cast
#print axioms DSS.Route3Sup.sq_norm_Qc
#print axioms DSS.Route3Sup.PR_scale
#print axioms DSS.Route3Sup.PI_scale
#print axioms DSS.Route3Sup.prod_scale
#print axioms DSS.Route3Sup.evP_pos
#print axioms DSS.Route3Sup.norm_C_sq
#print axioms DSS.Route3Sup.ω_ge
#print axioms DSS.Route3Sup.ω_le
#print axioms DSS.Route3Sup.C_zero_nu_le
#print axioms DSS.Route3Sup.hC_zero
#print axioms DSS.Route3Sup.control_cover12
#print axioms DSS.Route3Sup.boxCtl_bad
#print axioms DSS.Route3Sup.control_S_one
