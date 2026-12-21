import DSS

/-!
Axioms of the #1312 lemmas of row 43's rational dependence on n (`DSS/CentreSeries.lean`) and their controls. Run from
`lean/` after `lake build`:

    lake env lean review/Axioms1312d.lean
-/

#print axioms DSS.CentreSeries.S_mono
#print axioms DSS.CentreSeries.n_mem
#print axioms DSS.CentreSeries.a_mem
#print axioms DSS.CentreSeries.inv_mem_S
#print axioms DSS.CentreSeries.inv_nat_mem
#print axioms DSS.CentreSeries.half_mem
#print axioms DSS.CentreSeries.Low.add
#print axioms DSS.CentreSeries.Low.sub
#print axioms DSS.CentreSeries.Low.neg
#print axioms DSS.CentreSeries.Low.mul
#print axioms DSS.CentreSeries.Low.C_mul
#print axioms DSS.CentreSeries.Low.one
#print axioms DSS.CentreSeries.Low.mono
#print axioms DSS.CentreSeries.mid_mem
#print axioms DSS.CentreSeries.coeff_mul_split
#print axioms DSS.CentreSeries.coeff_zero_mul'
#print axioms DSS.CentreSeries.coeff_X_d
#print axioms DSS.CentreSeries.coeff_XX_d
#print axioms DSS.CentreSeries.sumd_mem
#print axioms DSS.CentreSeries.coeff_X_c_d
#print axioms DSS.CentreSeries.solve2
#print axioms DSS.CentreSeries.step
#print axioms DSS.CentreSeries.coeff_mem
#print axioms DSS.CentreSeries.coeff_one_mul
#print axioms DSS.CentreSeries.coeff_X_X_d1
#print axioms DSS.CentreSeries.coeff_X_c_d1
#print axioms DSS.CentreSeries.coeff_X_d1
#print axioms DSS.CentreSeries.data_of_sol
#print axioms DSS.CentreSeries.coeff_mem_gauge
#print axioms DSS.CentreSeries.control_split_drop
#print axioms DSS.CentreSeries.control_solve2_plus
