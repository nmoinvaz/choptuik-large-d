import DSS

/-!
Axioms of the #1312 lemmas of row 43 (the scaling symmetry and the centre's indicial matrix, proof/FORMAL.md row 43:
`DSS/CentreGauge.lean`) and their controls. Run from `lean/` after `lake build`:

    lake env lean review/Axioms1312b.lean
-/

#print axioms DSS.CentreGauge.eqs_scale
#print axioms DSS.CentreGauge.solves_scale
#print axioms DSS.CentreGauge.centreMat_00
#print axioms DSS.CentreGauge.centreMat_01
#print axioms DSS.CentreGauge.centreMat_10
#print axioms DSS.CentreGauge.centreMat_11
#print axioms DSS.CentreGauge.indicial_pow
#print axioms DSS.CentreGauge.det_centreMat
#print axioms DSS.CentreGauge.centreMat_invertible_iff
#print axioms DSS.CentreGauge.centreMat_one_ker
#print axioms DSS.CentreGauge.det_note_printed
#print axioms DSS.CentreGauge.control_scale_no_c
#print axioms DSS.CentreGauge.control_det_sign
#print axioms DSS.CentreGauge.control_note_printed
