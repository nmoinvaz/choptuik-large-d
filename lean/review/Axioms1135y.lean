import DSS

/-!
Axioms of the #1135 theorems for def:Mmodel's per-product projection (row 6 of proof/FORMAL.md) and their controls:
every theorem of `DSS/Proposition1Proj.lean`. Run from `lean/` after `lake build`:

    lake env lean review/Axioms1135y.lean
-/

#print axioms DSS.Proposition1.HS.add
#print axioms DSS.Proposition1.HS.sub
#print axioms DSS.Proposition1.HS.smul
#print axioms DSS.Proposition1.HS.mul
#print axioms DSS.Proposition1.HS.xd
#print axioms DSS.Proposition1.HS.one
#print axioms DSS.Proposition1.HS.mk
#print axioms DSS.Proposition1.HS.cwm_into
#print axioms DSS.Proposition1.cwm_congr
#print axioms DSS.Proposition1.Data.zmod2_cases
#print axioms DSS.Proposition1.Data.Split.P_mem
#print axioms DSS.Proposition1.Data.Split.F_mem
#print axioms DSS.Proposition1.Data.Split.K_mem
#print axioms DSS.Proposition1.Data.Split.good
#print axioms DSS.Proposition1.Data.Split.P_add
#print axioms DSS.Proposition1.Data.Split.proj
#print axioms DSS.Proposition1.Data.eqsMM_iff
#print axioms DSS.Proposition1.Data.par_of_truncMM
#print axioms DSS.Proposition1.Data.truncMM_iff
#print axioms DSS.Proposition1.Data.solMM_iff
#print axioms DSS.Proposition1.Data.solMM_iff_sol
#print axioms DSS.Proposition1.Data.lemmaB1M_MM
#print axioms DSS.Proposition1.coeff_fmul
#print axioms DSS.Proposition1.tp_ext
#print axioms DSS.Proposition1.mem_Htp
#print axioms DSS.Proposition1.tp_grading
#print axioms DSS.Proposition1.fmul_mem
#print axioms DSS.Proposition1.zmod2_ne
#print axioms DSS.Proposition1.tp_split
#print axioms DSS.Proposition1.mmodel_existsUnique
#print axioms DSS.Proposition1.mmodel_sol_iff
#print axioms DSS.Proposition1.control_cwm_congr
#print axioms DSS.Proposition1.control_grading
#print axioms DSS.Proposition1.control_split
