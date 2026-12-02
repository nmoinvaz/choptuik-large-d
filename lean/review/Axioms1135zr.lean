import DSS

/-!
Axioms of the #1135 theorems for the WKB orders past the first of Proposition 3 (iii) (FORMAL.md row 7), and their
controls: every theorem of `DSS/Proposition3Orders.lean`. Run from `lean/` after `lake build`:

    lake env lean review/Axioms1135zr.lean
-/

#print axioms DSS.Proposition3Orders.hasDerivAt_E1
#print axioms DSS.Proposition3Orders.hasDerivAt_E2
#print axioms DSS.Proposition3Orders.lin1_smul
#print axioms DSS.Proposition3Orders.lin2_smul
#print axioms DSS.Proposition3Orders.S1_link
#print axioms DSS.Proposition3Orders.S2_link
#print axioms DSS.Proposition3Orders.S3_link
#print axioms DSS.Proposition3Orders.S4_link
#print axioms DSS.Proposition3Orders.S1_map
#print axioms DSS.Proposition3Orders.S2_map
#print axioms DSS.Proposition3Orders.S3_map
#print axioms DSS.Proposition3Orders.S4_map
#print axioms DSS.Proposition3Orders.S3_trunc
#print axioms DSS.Proposition3Orders.S3_shift
#print axioms DSS.Proposition3Orders.S4_shift
#print axioms DSS.Proposition3Orders.coeffS1
#print axioms DSS.Proposition3Orders.coeffS2
#print axioms DSS.Proposition3Orders.S3_expand
#print axioms DSS.Proposition3Orders.S4_expand
#print axioms DSS.Proposition3Orders.coeff0S3
#print axioms DSS.Proposition3Orders.coeff2S3
#print axioms DSS.Proposition3Orders.coeff0S4
#print axioms DSS.Proposition3Orders.coeff2S4
#print axioms DSS.Proposition3Orders.coeffS3
#print axioms DSS.Proposition3Orders.coeffS4
#print axioms DSS.Proposition3Orders.isOpen_strip
#print axioms DSS.Proposition3Orders.mem_strip
#print axioms DSS.Proposition3Orders.dvd_mk
#print axioms DSS.Proposition3Orders.dxt_zero
#print axioms DSS.Proposition3Orders.dvd_ser
#print axioms DSS.Proposition3Orders.xdP
#print axioms DSS.Proposition3Orders.xdP_ne
#print axioms DSS.Proposition3Orders.one_sub_xdP
#print axioms DSS.Proposition3Orders.dP_mul
#print axioms DSS.Proposition3Orders.bc_vanish
#print axioms DSS.Proposition3Orders.orders_vanish
#print axioms DSS.Proposition3Orders.lowest
#print axioms DSS.Proposition3Orders.no_fast_mode
#print axioms DSS.Proposition3Orders.wave_off
#print axioms DSS.Proposition3Orders.mono_eq
#print axioms DSS.Proposition3Orders.ser_wave
#print axioms DSS.Proposition3Orders.serx_wave
#print axioms DSS.Proposition3Orders.sert_wave
#print axioms DSS.Proposition3Orders.ser_zero
#print axioms DSS.Proposition3Orders.fU_diff
#print axioms DSS.Proposition3Orders.dx_fU
#print axioms DSS.Proposition3Orders.dx_fV
#print axioms DSS.Proposition3Orders.wave_S3
#print axioms DSS.Proposition3Orders.wave_S4
#print axioms DSS.Proposition3Orders.wave_solves
#print axioms DSS.Proposition3Orders.bg0
#print axioms DSS.Proposition3Orders.wave_diff
#print axioms DSS.Proposition3Orders.free_fast
#print axioms DSS.Proposition3Orders.control_n2
#print axioms DSS.Proposition3Orders.control_order0
#print axioms DSS.Proposition3Orders.control_b2
#print axioms DSS.Proposition3Orders.control_p0
