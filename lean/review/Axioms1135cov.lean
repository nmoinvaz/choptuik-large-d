import DSS

/-!
#1135, coverage: the theorems that no other Axioms file prints (the review rule of `review/ci_review.py`). They are
the #1077 certificates' lemmas (`Krawczyk`, `KrawczykN`, `NonVacuous`, `InnerConstant`, the excited M = 3 instances)
and the two lemmas that `@[ext]` makes on `Proposition1.Seqs`. From `lean/`:

    lake env lean review/Axioms1135cov.lean

Each must use only propext, Classical.choice and Quot.sound.
-/

#print axioms DSS.Krawczyk.BoxData.toBox_apply
#print axioms DSS.Krawczyk.Data.C_nonneg
#print axioms DSS.Krawczyk.Data.check_spec
#print axioms DSS.Krawczyk.Data.det_ne_zero
#print axioms DSS.Krawczyk.Data.entry_mem
#print axioms DSS.Krawczyk.Data.rowY_mem
#print axioms DSS.Krawczyk.Data.row_bound
#print axioms DSS.Krawczyk.DataN.C_nonneg
#print axioms DSS.Krawczyk.DataN.check_spec
#print axioms DSS.Krawczyk.DataN.det_ne_zero
#print axioms DSS.Krawczyk.DataN.entry_mem
#print axioms DSS.Krawczyk.DataN.row_bound
#print axioms DSS.Krawczyk.I.abs_le_mag
#print axioms DSS.Krawczyk.I.mag_nonneg
#print axioms DSS.Krawczyk.I.mem_add
#print axioms DSS.Krawczyk.I.mem_const
#print axioms DSS.Krawczyk.I.mem_smul
#print axioms DSS.Krawczyk.I.mem_sub
#print axioms DSS.Krawczyk.M1arb_nonvacuous
#print axioms DSS.Krawczyk.M1capd_nonvacuous
#print axioms DSS.Krawczyk.M3cert_detY
#print axioms DSS.Krawczyk.M3cert_nonvacuous
#print axioms DSS.Krawczyk.M3exc1Wide_check_fails
#print axioms DSS.Krawczyk.M3exc1_check
#print axioms DSS.Krawczyk.M3exc1_detY
#print axioms DSS.Krawczyk.M3exc1_nonvacuous
#print axioms DSS.Krawczyk.M3exc1_unique_simple_zero
#print axioms DSS.Krawczyk.M3exc2Wide_check_fails
#print axioms DSS.Krawczyk.M3exc2_check
#print axioms DSS.Krawczyk.M3exc2_detY
#print axioms DSS.Krawczyk.M3exc2_nonvacuous
#print axioms DSS.Krawczyk.M3exc2_unique_simple_zero
#print axioms DSS.Krawczyk.M5cert_detY
#print axioms DSS.Krawczyk.M5cert_nonvacuous
#print axioms DSS.Krawczyk.detY_fires
#print axioms DSS.Krawczyk.exists_map
#print axioms DSS.Krawczyk.exists_mapN
#print axioms DSS.Proposition1.Seqs.ext
#print axioms DSS.Proposition1.Seqs.ext_iff
#print axioms DSS.two_cpow_neg_half
