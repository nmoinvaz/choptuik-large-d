import DSS

/-!
Axioms of the #1316 lemmas of row 43's existence and uniqueness of the formal centre solution
(`DSS/CentreExist.lean`) and their controls. Run from `lean/` after `lake build`:

    lake env lean review/Axioms1316.lean
-/

#print axioms DSS.CentreSeries.Agree.refl
#print axioms DSS.CentreSeries.Agree.add
#print axioms DSS.CentreSeries.Agree.sub
#print axioms DSS.CentreSeries.Agree.mul
#print axioms DSS.CentreSeries.Agree.C_mul
#print axioms DSS.CentreSeries.Agree.sq
#print axioms DSS.CentreSeries.mid_congr
#print axioms DSS.CentreSeries.sumd_congr
#print axioms DSS.CentreSeries.dt_eq
#print axioms DSS.CentreSeries.dt_ne
#print axioms DSS.CentreSeries.Gs_congr
#print axioms DSS.CentreSeries.Zb_congr
#print axioms DSS.CentreSeries.bval_congr
#print axioms DSS.CentreSeries.cval_congr
#print axioms DSS.CentreSeries.R3_congr
#print axioms DSS.CentreSeries.R4_congr
#print axioms DSS.CentreSeries.pval_congr
#print axioms DSS.CentreSeries.mval_congr
#print axioms DSS.CentreSeries.hk1_ne
#print axioms DSS.CentreSeries.hk2_ne
#print axioms DSS.CentreSeries.coef_e2
#print axioms DSS.CentreSeries.coef_e1
#print axioms DSS.CentreSeries.coeff_zero_Gs
#print axioms DSS.CentreSeries.coef_e3
#print axioms DSS.CentreSeries.coef_e4
#print axioms DSS.CentreSeries.solve2_conv
#print axioms DSS.CentreSeries.sol_coeff_vals
#print axioms DSS.CentreSeries.vals_coeff_eqs
#print axioms DSS.CentreSeries.stepSt_coeff
#print axioms DSS.CentreSeries.stepSt_top
#print axioms DSS.CentreSeries.st_zero
#print axioms DSS.CentreSeries.st_stable
#print axioms DSS.CentreSeries.agree_st
#print axioms DSS.CentreSeries.built_vals
#print axioms DSS.CentreSeries.coeff_zero_built
#print axioms DSS.CentreSeries.coeff_one_built
#print axioms DSS.CentreSeries.sol_low
#print axioms DSS.CentreSeries.centre_sol
#print axioms DSS.CentreSeries.centre_unique
#print axioms DSS.CentreSeries.centre_exists_unique
#print axioms DSS.CentreSeries.centre_coeff_mem
#print axioms DSS.CentreSeries.centre_gauge_exists
#print axioms DSS.CentreSeries.control_unique_no_datum
#print axioms DSS.CentreSeries.control_dt_pos
