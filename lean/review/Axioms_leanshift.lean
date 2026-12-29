import DSS.ModeShift
import DSS.ModeShiftReal
import DSS.ModeShiftModes
import DSS.ModeShiftOnto
import DSS.ModeShiftMult

/-!
Axioms of the theorems of `DSS/ModeShift.lean`, `DSS/ModeShiftReal.lean`, `DSS/ModeShiftModes.lean`,
`DSS/ModeShiftOnto.lean` and `DSS/ModeShiftMult.lean` (the shift theorem for growing modes, proof/A_all_modes_shift.md;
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
