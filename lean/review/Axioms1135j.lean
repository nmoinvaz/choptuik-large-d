import DSS

/-!
Axioms of the #1135 lemmas for row 23 of proof/FORMAL.md (the ℓ = 2 forcing identity F̃⁽²⁾ + F̃⁽⁰⁾ = 𝓛₀[(0, Φ_s)] of
notes/L2_MODE.md §9.2 on the leading background; L2_C2_REVIEW.md findings 2 and 3) and their controls:
every theorem of `DSS/L2Forcing.lean`. Run from `lean/` after `lake build`:

    lake env lean review/Axioms1135j.lean
-/

#print axioms DSS.L2Forcing.near_s
#print axioms DSS.L2Forcing.near_t
#print axioms DSS.L2Forcing.contDiffAt_of
#print axioms DSS.L2Forcing.line_s
#print axioms DSS.L2Forcing.line_t
#print axioms DSS.L2Forcing.has_ps
#print axioms DSS.L2Forcing.has_pt
#print axioms DSS.L2Forcing.smooth_pt
#print axioms DSS.L2Forcing.smooth_ps
#print axioms DSS.L2Forcing.comm
#print axioms DSS.L2Forcing.pt_of_eq
#print axioms DSS.L2Forcing.ps_of_eq
#print axioms DSS.L2Forcing.pt_congr
#print axioms DSS.L2Forcing.pt_zero
#print axioms DSS.L2Forcing.ps_zero
#print axioms DSS.L2Forcing.sum_W_jet
#print axioms DSS.L2Forcing.sum_E_jet
#print axioms DSS.L2Forcing.phi_s
#print axioms DSS.L2Forcing.c_s
#print axioms DSS.L2Forcing.phi_st
#print axioms DSS.L2Forcing.phi_stt
#print axioms DSS.L2Forcing.c_st
#print axioms DSS.L2Forcing.ps_P1
#print axioms DSS.L2Forcing.ps_C1
#print axioms DSS.L2Forcing.ps_P2
#print axioms DSS.L2Forcing.phi_ss
#print axioms DSS.L2Forcing.c_ss
#print axioms DSS.L2Forcing.sum_W
#print axioms DSS.L2Forcing.sum_E
#print axioms DSS.L2Forcing.G_W
#print axioms DSS.L2Forcing.G_E
#print axioms DSS.L2Forcing.GW_eq
#print axioms DSS.L2Forcing.GE_eq
#print axioms DSS.L2Forcing.translation_W
#print axioms DSS.L2Forcing.translation_E
#print axioms DSS.L2Forcing.lapse_W
#print axioms DSS.L2Forcing.lapse_E
#print axioms DSS.L2Forcing.Y_s
#print axioms DSS.L2Forcing.S_s
#print axioms DSS.L2Forcing.F2W_heat
#print axioms DSS.L2Forcing.F0W_heat
#print axioms DSS.L2Forcing.F2E_heat
#print axioms DSS.L2Forcing.F0E_heat
#print axioms DSS.L2Forcing.G_W_heat
#print axioms DSS.L2Forcing.G_E_heat
#print axioms DSS.L2Forcing.dw_s
#print axioms DSS.L2Forcing.dw_t
#print axioms DSS.L2Forcing.cw_ne
#print axioms DSS.L2Forcing.ps_cw
#print axioms DSS.L2Forcing.pt_cw
#print axioms DSS.L2Forcing.ps_Φw
#print axioms DSS.L2Forcing.pt_Φw
#print axioms DSS.L2Forcing.wave
#print axioms DSS.L2Forcing.mem0
#print axioms DSS.L2Forcing.cw0
#print axioms DSS.L2Forcing.wave_GW
#print axioms DSS.L2Forcing.wave_GE
#print axioms DSS.L2Forcing.control_sign_W
#print axioms DSS.L2Forcing.control_sign_E
#print axioms DSS.L2Forcing.control_lapse_W
#print axioms DSS.L2Forcing.control_lapse_E
