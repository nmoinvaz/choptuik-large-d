import DSS.ModeShiftConvMaj

/-!
#1329: the axioms of the convolution lemma and the quadratic majorant (`DSS/ModeShiftConvMaj.lean`,
proof/A_series_convergence.md section 4; proof/FORMAL.md rows 178 on). From `lean/`:

    lake env lean review/Axioms_leanconvmaj.lean     -- exit 0, every list inside propext, Classical.choice, Quot.sound
-/

#print axioms DSS.ModeShiftConvMaj.sum_inv_sq
#print axioms DSS.ModeShiftConvMaj.sum_inv_pow
#print axioms DSS.ModeShiftConvMaj.split_term
#print axioms DSS.ModeShiftConvMaj.conv_bound
#print axioms DSS.ModeShiftConvMaj.conv_class
#print axioms DSS.ModeShiftConvMaj.quad_class
