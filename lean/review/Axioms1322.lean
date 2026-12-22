import DSS

/-!
Axioms of the #1322 part (a) theorems (`DSS/ZEqBridge.lean`, row 26(a)): the truncation of the formal series as a polynomial
in ε, its residual's low coefficients, the smooth instance's ∂_z and ∂_τ, the bridge to functions of (z, τ), the four
residuals as ε^{K+1} Q(ε), the decay bound, and the control. Run from `lean/` after `lake build`:

    lake env lean review/Axioms1322.lean
-/

#print axioms DSS.ZEq.map_gLA
#print axioms DSS.ZEq.map_gMop
#print axioms DSS.ZEq.map_gA
#print axioms DSS.ZEq.map_gB
#print axioms DSS.ZEq.map_gE1
#print axioms DSS.ZEq.map_gE2
#print axioms DSS.ZEq.coeff_ts
#print axioms DSS.ZEq.ts_dvd
#print axioms DSS.ZEq.ι_tp
#print axioms DSS.ZEq.ι_C
#print axioms DSS.ZEq.ι_X
#print axioms DSS.ZEq.dS_ts
#print axioms DSS.ZEq.Cong.mk
#print axioms DSS.ZEq.cong_ts
#print axioms DSS.ZEq.coe_polE1
#print axioms DSS.ZEq.coe_polE2
#print axioms DSS.ZEq.coe_polA
#print axioms DSS.ZEq.coe_polB
#print axioms DSS.ZEq.cong_resE1
#print axioms DSS.ZEq.cong_resE2
#print axioms DSS.ZEq.cong_resA
#print axioms DSS.ZEq.cong_resB
#print axioms DSS.ZEq.coeff_zero_of_cong
#print axioms DSS.ZEq.coeff_ι
#print axioms DSS.ZEq.coeff_polE1
#print axioms DSS.ZEq.coeff_polE2
#print axioms DSS.ZEq.coeff_polA
#print axioms DSS.ZEq.coeff_polB
#print axioms DSS.ZEq.coeff_polE1_formula
#print axioms DSS.ZEq.ev_two
#print axioms DSS.ZEq.Psi_C
#print axioms DSS.ZEq.Psi_X
#print axioms DSS.ZEq.Psi_tp
#print axioms DSS.ZEq.split_of_vanish
#print axioms DSS.ZEq.poly_bound
#print axioms DSS.ZEq.decay_of_split
#print axioms DSS.ZEq.Psi_polE1
#print axioms DSS.ZEq.Psi_polE2
#print axioms DSS.ZEq.Psi_polA
#print axioms DSS.ZEq.Psi_polB
#print axioms DSS.ZEq.HasZD.add
#print axioms DSS.ZEq.HasZD.mul_const
#print axioms DSS.ZEq.HasZD.zero
#print axioms DSS.ZEq.HasZD.sum
#print axioms DSS.ZEq.d_apply
#print axioms DSS.ZEq.D_apply
#print axioms DSS.ZEq.hasZD_tilde
#print axioms DSS.ZEq.hasZD_hatF
#print axioms DSS.ZEq.ev_z
#print axioms DSS.ZEq.ev_zi
#print axioms DSS.ZEq.ev_bi
#print axioms DSS.ZEq.ev_Db
#print axioms DSS.ZEq.trunc_zvars
#print axioms DSS.ZEq.resid_E1
#print axioms DSS.ZEq.resid_E2
#print axioms DSS.ZEq.resid_A
#print axioms DSS.ZEq.resid_B
#print axioms DSS.ZEq.decay_all
#print axioms DSS.ZEq.control_decay_order
