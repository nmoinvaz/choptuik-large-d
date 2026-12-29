import DSS.ModeShift
import DSS.ModeShiftReal
import DSS.ModeShiftModes
import DSS.ModeShiftOnto
import DSS.ModeShiftMult
import DSS.ModeShiftSeries
import DSS.ModeShiftSmooth
import DSS.ModeShiftODE
import DSS.ModeShiftODE0
import DSS.ModeShiftSmoothBack
import DSS.ModeShiftConv
import DSS.ModeShiftBack
import DSS.ModeShiftNontriv
import DSS.ModeShiftReactR
import DSS.ModeShiftReact
import DSS.ModeShiftTri
import DSS.ModeShiftSurj
import DSS.ModeShiftSurj2
import DSS.ModeShiftSurj3
import DSS.ModeShiftSurj4
import DSS.ModeShiftSurj5
import DSS.ModeShiftSurj6
import DSS.ModeShiftBgM
import DSS.ModeShiftBgFix
import DSS.ModeShiftBg
import DSS.ModeShiftBg2
import DSS.ModeShiftBg3
import DSS.ModeShiftBg4

/-!
Axioms of the theorems of `DSS/ModeShift.lean`, `DSS/ModeShiftReal.lean`, `DSS/ModeShiftModes.lean`, `DSS/ModeShiftOnto.lean`, `DSS/ModeShiftMult.lean`, `DSS/ModeShiftSeries.lean`, `DSS/ModeShiftSmooth.lean`, `DSS/ModeShiftODE.lean`, `DSS/ModeShiftODE0.lean`, `DSS/ModeShiftSmoothBack.lean`, `DSS/ModeShiftConv.lean`, `DSS/ModeShiftBack.lean`, `DSS/ModeShiftNontriv.lean`, `DSS/ModeShiftReactR.lean`, `DSS/ModeShiftReact.lean`, `DSS/ModeShiftTri.lean`, `DSS/ModeShiftSurj.lean`, `DSS/ModeShiftSurj2.lean`, `DSS/ModeShiftSurj3.lean`, `DSS/ModeShiftSurj4.lean`, `DSS/ModeShiftSurj5.lean`, `DSS/ModeShiftSurj6.lean`, `DSS/ModeShiftBgM.lean`, `DSS/ModeShiftBgFix.lean`, `DSS/ModeShiftBg.lean`, `DSS/ModeShiftBg2.lean`, `DSS/ModeShiftBg3.lean`, `DSS/ModeShiftBg4.lean` (the shift theorem for growing modes, proof/A_all_modes_shift.md;
proof/FORMAL.md rows 150 on). Run from `lean/` after `lake build`:

    lake env lean review/Axioms_leanshift.lean

Each must print only propext, Classical.choice and Quot.sound.
-/

#print axioms DSS.ModeShift.Curve.D_sq
#print axioms DSS.ModeShift.Curve.shift_lin
#print axioms DSS.ModeShift.Curve.err_ds
#print axioms DSS.ModeShift.Curve.shift_power
#print axioms DSS.ModeShift.Real.sm_cd
#print axioms DSS.ModeShift.Real.sm_diff
#print axioms DSS.ModeShift.Real.smooth_fderiv
#print axioms DSS.ModeShift.Real.fderiv_dir
#print axioms DSS.ModeShift.Real.ds_dt
#print axioms DSS.ModeShift.Real.shift_lin_real
#print axioms DSS.ModeShift.pow_intertwine
#print axioms DSS.ModeShift.prod_pow
#print axioms DSS.ModeShift.gen_bij
#print axioms DSS.ModeShift.Frame.S_κ
#print axioms DSS.ModeShift.Frame.S_Dκ
#print axioms DSS.ModeShift.Frame.Lop_SX
#print axioms DSS.ModeShift.Frame.Nop_SX
#print axioms DSS.ModeShift.Frame.Rop_SY
#print axioms DSS.ModeShift.Frame.evP_equivariant
#print axioms DSS.ModeShift.Frame.vol_zero
#print axioms DSS.ModeShift.Frame.evP_surj
#print axioms DSS.ModeShift.Frame.L0_SX
#print axioms DSS.ModeShift.Frame.D0_SB
#print axioms DSS.ModeShift.Frame.Nop_eq_zero
#print axioms DSS.ModeShift.Frame.onto
#print axioms DSS.ModeShift.pow_eigen
#print axioms DSS.ModeShift.Frame.SB_κ0
#print axioms DSS.ModeShift.Frame.SB_σ0
#print axioms DSS.ModeShift.Frame.Psi_S
#print axioms DSS.ModeShift.Frame.Zop_S
#print axioms DSS.ModeShift.Frame.fwd_exists
#print axioms DSS.ModeShift.Frame.a_unique
#print axioms DSS.ModeShift.Frame.SX_pow_zero
#print axioms DSS.ModeShift.Frame.pair_mem
#print axioms DSS.ModeShift.Frame.Linop_eq_zero_iff
#print axioms DSS.ModeShift.Frame.inj
#print axioms DSS.ModeShift.Frame.mem_Uk
#print axioms DSS.ModeShift.Frame.mem_Wk
#print axioms DSS.ModeShift.Frame.mem_Vk
#print axioms DSS.ModeShift.Frame.multiplicity
#print axioms DSS.ModeShift.Frame.multiplicity_finrank
#print axioms DSS.ModeShift.Series.coeff_dcoFun
#print axioms DSS.ModeShift.Series.coeff_dco
#print axioms DSS.ModeShift.Series.coeff_dz
#print axioms DSS.ModeShift.Series.coeff_ds
#print axioms DSS.ModeShift.Series.coeff_Tz
#print axioms DSS.ModeShift.Series.ds_Tz
#print axioms DSS.ModeShift.Series.w_mul
#print axioms DSS.ModeShift.Series.w_cancel
#print axioms DSS.ModeShift.Series.coeff_succ_of_ds
#print axioms DSS.ModeShift.Series.ds_of_coeff
#print axioms DSS.ModeShift.Series.coeff_rhs
#print axioms DSS.ModeShift.Series.Zs_agree
#print axioms DSS.ModeShift.Series.stepF_congr
#print axioms DSS.ModeShift.Series.Xs_succ
#print axioms DSS.ModeShift.Series.volterra
#print axioms DSS.ModeShift.Series.coeff_Sr
#print axioms DSS.ModeShift.Series.evA_apply
#print axioms DSS.ModeShift.Series.Tz_Sr
#print axioms DSS.ModeShift.Series.ds_Sr
#print axioms DSS.ModeShift.Series.Back.Dd_apply
#print axioms DSS.ModeShift.Series.Back.const_fixed
#print axioms DSS.ModeShift.Series.Back.S_D
#print axioms DSS.ModeShift.Series.Back.S_φ'
#print axioms DSS.ModeShift.Series.Back.D0_apply
#print axioms DSS.ModeShift.Series.Back.D0_ker
#print axioms DSS.ModeShift.Series.Back.D0_solve
#print axioms DSS.ModeShift.Series.Back.z0_of
#print axioms DSS.ModeShift.Series.Back.series_onto
#print axioms DSS.ModeShift.Series.Back.series_inj
#print axioms DSS.ModeShift.Series.Back.series_multiplicity
#print axioms DSS.ModeShift.Series.sm
#print axioms DSS.ModeShift.Series.sm_deriv
#print axioms DSS.ModeShift.Series.sm_dat
#print axioms DSS.ModeShift.Series.smoothD_apply
#print axioms DSS.ModeShift.Series.antideriv
#print axioms DSS.ModeShift.Series.smoothD_sexp
#print axioms DSS.ModeShift.Series.sexp_mul_neg
#print axioms DSS.ModeShift.Series.ode1
#print axioms DSS.ModeShift.Series.sexp_neg_mul
#print axioms DSS.ModeShift.Series.const_of_smoothD
#print axioms DSS.ModeShift.Series.ode_hom
#print axioms DSS.ModeShift.Series.dC
#print axioms DSS.ModeShift.Series.pair_solve
#print axioms DSS.ModeShift.Series.d_Em
#print axioms DSS.ModeShift.Series.d_Ep
#print axioms DSS.ModeShift.Series.Ep_Em
#print axioms DSS.ModeShift.Series.psi_ker
#print axioms DSS.ModeShift.Series.ker_psi
#print axioms DSS.ModeShift.Series.psi1_apply
#print axioms DSS.ModeShift.Series.psi2_apply
#print axioms DSS.ModeShift.Series.psi_inj
#print axioms DSS.ModeShift.Series.shift_Em
#print axioms DSS.ModeShift.Series.shift_Ep
#print axioms DSS.ModeShift.Series.shift_psi_one
#print axioms DSS.ModeShift.Series.shift_psi_neg
#print axioms DSS.ModeShift.Series.pair_ker
#print axioms DSS.ModeShift.Series.Back.alpha_unit
#print axioms DSS.ModeShift.Series.Back.phi0_shift
#print axioms DSS.ModeShift.Series.Back.L0_apply
#print axioms DSS.ModeShift.Series.Back.SXB_apply
#print axioms DSS.ModeShift.Series.Back.ode0
#print axioms DSS.ModeShift.Series.ds_C
#print axioms DSS.ModeShift.Series.Sr_C
#print axioms DSS.ModeShift.Series.Back.smooth_onto
#print axioms DSS.ModeShift.Series.Back.smooth_inj
#print axioms DSS.ModeShift.Series.Back.smooth_multiplicity
#print axioms DSS.ModeShift.Series.smoothBack_multiplicity
#print axioms DSS.ModeShift.Series.N_w
#print axioms DSS.ModeShift.Series.term_bound
#print axioms DSS.ModeShift.Series.step_bound
#print axioms DSS.ModeShift.Series.coeff_bound
#print axioms DSS.ModeShift.Series.summable_radius
#print axioms DSS.ModeShift.Series.supN_mul
#print axioms DSS.ModeShift.Series.smooth_coeff_bound
#print axioms DSS.ModeShift.Series.Pre_agree
#print axioms DSS.ModeShift.Series.Seq_zero
#print axioms DSS.ModeShift.Series.Seq_succ
#print axioms DSS.ModeShift.Series.Seq_unique
#print axioms DSS.ModeShift.Series.agr_mul
#print axioms DSS.ModeShift.Series.agr_Tz
#print axioms DSS.ModeShift.Series.agr_neg
#print axioms DSS.ModeShift.Series.agr_rφ
#print axioms DSS.ModeShift.Series.agr_ra
#print axioms DSS.ModeShift.Series.pF_congr
#print axioms DSS.ModeShift.Series.sol_heat
#print axioms DSS.ModeShift.Series.sol_ds_a
#print axioms DSS.ModeShift.Series.coeff_zero_solφ
#print axioms DSS.ModeShift.Series.coeff_zero_sola
#print axioms DSS.ModeShift.Series.eqs_unique
#print axioms DSS.ModeShift.Series.equiv_eqs
#print axioms DSS.ModeShift.Series.Back.exists_of_data
#print axioms DSS.ModeShift.Series.Back.unique_of_data
#print axioms DSS.ModeShift.Series.Back.existsUnique_of_data
#print axioms DSS.ModeShift.Series.expNeg_mul_unit
#print axioms DSS.ModeShift.Series.expNeg_mul_period
#print axioms DSS.ModeShift.Series.dataBack_spec
#print axioms DSS.ModeShift.Series.dataBack_unique
#print axioms DSS.ModeShift.Series.smooth_existsUnique
#print axioms DSS.ModeShift.Series.dataBack_multiplicity
#print axioms DSS.ModeShift.Series.cosτ_shift
#print axioms DSS.ModeShift.Series.cosτ_ne_zero
#print axioms DSS.ModeShift.Series.cosBack_spec
#print axioms DSS.ModeShift.Series.cosBack_φ_ne
#print axioms DSS.ModeShift.Series.cosBack_onto
#print axioms DSS.ModeShift.Series.cosBack_inj
#print axioms DSS.ModeShift.Series.cosBack_multiplicity
#print axioms DSS.ModeShiftReact.R1_add
#print axioms DSS.ModeShiftReact.R1_smul
#print axioms DSS.ModeShiftReact.R1_zero
#print axioms DSS.ModeShiftReact.R2_add
#print axioms DSS.ModeShiftReact.R2_smul
#print axioms DSS.ModeShiftReact.R2_zero
#print axioms DSS.ModeShiftReact.D_ofNat
#print axioms DSS.ModeShiftReact.Bg.heat0
#print axioms DSS.ModeShiftReact.Bg.e1_zero
#print axioms DSS.ModeShiftReact.Bg.E_zero
#print axioms DSS.ModeShiftReact.Bg.rho1_zero
#print axioms DSS.ModeShiftReact.Bg.rho2_zero
#print axioms DSS.ModeShiftReact.Bg.toCurve_AEq
#print axioms DSS.ModeShiftReact.Bg.lin_iff
#print axioms DSS.ModeShiftReact.Bg.shift_lin_zero
#print axioms DSS.ModeShiftReact.Bg.h_eq
#print axioms DSS.ModeShiftReact.Bg.e1_eq
#print axioms DSS.ModeShiftReact.Bg.ds_ζ
#print axioms DSS.ModeShiftReact.Bg.ds_E
#print axioms DSS.ModeShiftReact.Bg.rho1_eq
#print axioms DSS.ModeShiftReact.Bg.rho2_eq
#print axioms DSS.ModeShiftReact.R1_jets_add
#print axioms DSS.ModeShiftReact.R1_jets_smul
#print axioms DSS.ModeShiftReact.R2_jets_add
#print axioms DSS.ModeShiftReact.R2_jets_smul
#print axioms DSS.ModeShift.Tri.sol_eq
#print axioms DSS.ModeShift.Tri.tri_unique
#print axioms DSS.ModeShift.Tri.tri_order
#print axioms DSS.ModeShift.Tri.tri_exists
#print axioms DSS.ModeShift.Series.vz_iff
#print axioms DSS.ModeShift.Series.vz_mul
#print axioms DSS.ModeShift.Series.vz_add
#print axioms DSS.ModeShift.Series.vz_sub
#print axioms DSS.ModeShift.Series.vz_X_mul
#print axioms DSS.ModeShift.Series.vz_mono
#print axioms DSS.ModeShift.Series.FBack.D_apply
#print axioms DSS.ModeShift.Series.FBack.ds_apply
#print axioms DSS.ModeShift.Series.FBack.S_D_fb
#print axioms DSS.ModeShift.Series.FBack.coeff_Pa
#print axioms DSS.ModeShift.Series.Δa_surj
#print axioms DSS.ModeShift.Series.Δa_inj
#print axioms DSS.ModeShift.Series.FBack.Pa_tri
#print axioms DSS.ModeShift.Series.FBack.AEq_iff
#print axioms DSS.ModeShift.Series.FBack.Pa_exists
#print axioms DSS.ModeShift.Series.FBack.Pa_order
#print axioms DSS.ModeShift.Series.FBack.Pa_unique
#print axioms DSS.ModeShift.Series.FBack.a_exists
#print axioms DSS.ModeShift.Series.FBack.a_form
#print axioms DSS.ModeShift.Series.FBack.aeq_unique
#print axioms DSS.ModeShift.Series.FBack.vz_Tz
#print axioms DSS.ModeShift.Series.FBack.vz_D
#print axioms DSS.ModeShift.Series.FBack.a_vz
#print axioms DSS.ModeShift.Series.FBack.AEq_add
#print axioms DSS.ModeShift.Series.FBack.AEq_smul
#print axioms DSS.ModeShift.Series.FBack.aOf_spec
#print axioms DSS.ModeShift.Series.FBack.aOf_unique
#print axioms DSS.ModeShift.Series.FBack.aMap_spec
#print axioms DSS.ModeShift.Series.FBack.Sκ_fb
#print axioms DSS.ModeShift.Series.FBack.Sκ_D_fb
#print axioms DSS.ModeShift.Series.FBack.S_DDu
#print axioms DSS.ModeShift.Series.FBack.S_h
#print axioms DSS.ModeShift.Series.FBack.aMap_S
#print axioms DSS.ModeShift.Series.FBack.Phi_S
#print axioms DSS.ModeShift.Series.FBack.Tz_X_pow_mul
#print axioms DSS.ModeShift.Series.FBack.D_X_pow_mul
#print axioms DSS.ModeShift.Series.FBack.ξ_apply
#print axioms DSS.ModeShift.Series.FBack.coeff_zero_Dn
#print axioms DSS.ModeShift.Series.FBack.Phi_tri
#print axioms DSS.ModeShift.Series.d_e_pow
#print axioms DSS.ModeShift.Series.ker_T
#print axioms DSS.ModeShift.Series.d_pow_mul
#print axioms DSS.ModeShift.Series.FBack.a0_unit
#print axioms DSS.ModeShift.Series.FBack.a0_S
#print axioms DSS.ModeShift.Series.FBack.ξ_T
#print axioms DSS.ModeShift.Series.FBack.ker_ξ
#print axioms DSS.ModeShift.Series.FBack.ξ_onto
#print axioms DSS.ModeShift.Series.FBack.ker_bij
#print axioms DSS.ModeShift.Series.FBack.ker_T_ξ
#print axioms DSS.ModeShift.Series.FBack.stage1
#print axioms DSS.ModeShift.Series.FBack.stage2
#print axioms DSS.ModeShift.Series.FBack.Delta_surj
#print axioms DSS.ModeShift.Series.FBack.Delta_inj
#print axioms DSS.ModeShift.Series.FBack.coeff_pow_Sop
#print axioms DSS.ModeShift.Series.FBack.Phi_mem
#print axioms DSS.ModeShift.Series.FBack.Phi_exists
#print axioms DSS.ModeShift.Series.FBack.Phi_unique
#print axioms DSS.ModeShift.Series.FBack.Phi_order
#print axioms DSS.ModeShift.Series.vz_ds
#print axioms DSS.ModeShift.Series.coeff_sEl_mul_succ
#print axioms DSS.ModeShift.Series.coeff_zero_sEl_mul
#print axioms DSS.ModeShift.Series.vz_sEl_mul
#print axioms DSS.ModeShift.Series.coeff_alg_mul
#print axioms DSS.ModeShift.Series.Δg_surj
#print axioms DSS.ModeShift.Series.Δg_inj
#print axioms DSS.ModeShift.Series.FBack.dS_zero
#print axioms DSS.ModeShift.Series.FBack.ρ2_split
#print axioms DSS.ModeShift.Series.FBack.Pg_apply
#print axioms DSS.ModeShift.Series.FBack.coeff_ds_X
#print axioms DSS.ModeShift.Series.FBack.coeff_sEl_ds_ds
#print axioms DSS.ModeShift.Series.FBack.coeff_Pg
#print axioms DSS.ModeShift.Series.FBack.g_exists
#print axioms DSS.ModeShift.Series.FBack.g_unique
#print axioms DSS.ModeShift.Series.FBack.gOf_spec
#print axioms DSS.ModeShift.Series.FBack.mode_of_u
#print axioms DSS.ModeShift.Series.FBack.u_of_mode
#print axioms DSS.ModeShift.Series.einv_sq
#print axioms DSS.ModeShift.Series.d_einv
#print axioms DSS.ModeShift.Series.coeff_sEl
#print axioms DSS.ModeShift.Series.ds_sEl
#print axioms DSS.ModeShift.Series.Tz_sEl
#print axioms DSS.ModeShift.Series.two_half
#print axioms DSS.ModeShift.Series.smoothF_diag
#print axioms DSS.ModeShift.Series.smoothF_nu
#print axioms DSS.ModeShift.Series.smooth_u_of_mode
#print axioms DSS.ModeShiftReact.theta_mom
#print axioms DSS.ModeShift.Series.cg_add
#print axioms DSS.ModeShift.Series.cg_sub
#print axioms DSS.ModeShift.Series.cg_mul
#print axioms DSS.ModeShift.Series.cg_ds
#print axioms DSS.ModeShift.Series.cg_Tz
#print axioms DSS.ModeShift.Series.cg_sEl
#print axioms DSS.ModeShift.Series.cg_sc
#print axioms DSS.ModeShift.Series.cg_sh
#print axioms DSS.ModeShift.Series.cg_trans
#print axioms DSS.ModeShift.Series.cg_coeff
#print axioms DSS.ModeShift.Series.fix_existsUnique
#print axioms DSS.ModeShift.Series.phi_contr
#print axioms DSS.ModeShift.Series.coeff_sEl_ds
#print axioms DSS.ModeShift.Series.phi_fix_iff
#print axioms DSS.ModeShift.Series.T_einv
#print axioms DSS.ModeShift.Series.Sr_sEl
#print axioms DSS.ModeShift.Series.exists_unique_Eqs
#print axioms DSS.ModeShift.Series.Eqs_equiv
#print axioms DSS.ModeShift.Series.mom_zero
#print axioms DSS.ModeShift.Series.exists_FBack
#print axioms DSS.ModeShift.Series.T_cos
#print axioms DSS.ModeShift.Series.d_cos
#print axioms DSS.ModeShift.Series.cos_FBack
#print axioms DSS.ModeShift.Series.cos_u_of_mode
