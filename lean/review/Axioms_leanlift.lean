import DSS

/-!
Axioms of the #1329 theorems of `DSS/EchoFreeLiftAlg.lean`, `EchoFreeLiftX.lean`, `EchoFreeLiftGlue.lean`, `EchoFreeLiftSol.lean`,
`EchoFreeLift.lean`, `EchoFreeLiftZero.lean`, `EchoFreeLiftSmooth.lean`, `EchoFreeLiftCone.lean`, `EchoFreeLiftFlat.lean`,
`EchoFreeLiftConv.lean` and `EchoFreeLiftThm.lean` (Theorem 1 of notes/NEW_MATH.md in x: the lift of the plane curve to fields of x,
smooth at the light cone; proof/FORMAL.md rows 97 to 99). Run from `lean/` after `lake build`:

    lake env lean review/Axioms_leanlift.lean

Each must print only propext, Classical.choice and Quot.sound.
-/

-- row 97: the inverse algebra (E1 to E4 and M = 0 from the plane curve)
#print axioms DSS.EchoFreeLiftAlg.bw_sub_one
#print axioms DSS.EchoFreeLiftAlg.lift_M
#print axioms DSS.EchoFreeLiftAlg.lift_eqs
#print axioms DSS.EchoFreeLiftAlg.hasDerivAt_qw
#print axioms DSS.EchoFreeLiftAlg.hasDerivAt_lift

-- row 97: x along the curve, its inverse
#print axioms DSS.EchoFreeLiftX.qw_bounds
#print axioms DSS.EchoFreeLiftX.hq_eq
#print axioms DSS.EchoFreeLiftX.hq_bounds
#print axioms DSS.EchoFreeLiftX.hint_pos
#print axioms DSS.EchoFreeLiftX.hint_continuousOn
#print axioms DSS.EchoFreeLiftX.Lint_hasDerivAt
#print axioms DSS.EchoFreeLiftX.Lint_continuousOn
#print axioms DSS.EchoFreeLiftX.x_along_curve
#print axioms DSS.EchoFreeLiftX.inv_anti

-- row 97: gluing solutions of E1 to E4
#print axioms DSS.EchoFreeLiftGlue.solvesAt_congr
#print axioms DSS.EchoFreeLiftGlue.eqs_solve
#print axioms DSS.EchoFreeLiftGlue.eqs_of_G
#print axioms DSS.EchoFreeLiftGlue.hasDerivAt_of_local
#print axioms DSS.EchoFreeLiftGlue.glue_solves

-- row 97: the solution in x from the plane curve; the series fields are the formula fields
#print axioms DSS.EchoFreeLiftSol.fld_dpx
#print axioms DSS.EchoFreeLiftSol.formula_solves
#print axioms DSS.EchoFreeLiftSol.series_eq_formula

-- row 97: one solution from the center to the cone
#print axioms DSS.EchoFreeLift.formula_tendsto
#print axioms DSS.EchoFreeLift.continuousAt_glue
#print axioms DSS.EchoFreeLift.lift_core
#print axioms DSS.EchoFreeLift.exists_solution_to_cone

-- row 98: C = 0 means psi_c = psi_0
#print axioms DSS.EchoFreeLiftZero.valid_zero

-- row 98: smoothness
#print axioms DSS.EchoFreeLiftSmooth.contDiffOn_ev_nat
#print axioms DSS.EchoFreeLiftSmooth.contDiffOn_ev
#print axioms DSS.EchoFreeLiftSmooth.contDiffAt_ev
#print axioms DSS.EchoFreeLiftSmooth.solves_smooth

-- row 98: the analytic curve through the cone
#print axioms DSS.EchoFreeLiftCone.qs_eq
#print axioms DSS.EchoFreeLiftCone.psi0_eq
#print axioms DSS.EchoFreeLiftCone.Sf_contDiffOn
#print axioms DSS.EchoFreeLiftCone.exists_r0
#print axioms DSS.EchoFreeLiftCone.Q_contDiffOn
#print axioms DSS.EchoFreeLiftCone.Gf_contDiffOn
#print axioms DSS.EchoFreeLiftCone.Gf_neg
#print axioms DSS.EchoFreeLiftCone.Phi_hasDerivAt
#print axioms DSS.EchoFreeLiftCone.Phi_zero
#print axioms DSS.EchoFreeLiftCone.Xt_contDiffOn
#print axioms DSS.EchoFreeLiftCone.Xt_hasDerivAt
#print axioms DSS.EchoFreeLiftCone.Xt_zero
#print axioms DSS.EchoFreeLiftCone.Xt_pos
#print axioms DSS.EchoFreeLiftCone.Xt_strictAnti
#print axioms DSS.EchoFreeLiftCone.X_eq_Xt
#print axioms DSS.EchoFreeLiftCone.inverse_near
#print axioms DSS.EchoFreeLiftCone.psi0_dpx
#print axioms DSS.EchoFreeLiftCone.solvesAt_limit
#print axioms DSS.EchoFreeLiftCone.kN_rel
#print axioms DSS.EchoFreeLiftCone.fields_eq
#print axioms DSS.EchoFreeLiftCone.tilde_contDiffAt
#print axioms DSS.EchoFreeLiftCone.tilde_solvesAt_ne
#print axioms DSS.EchoFreeLiftCone.solution_smooth_at_cone

-- row 98: flatness (the converse)
#print axioms DSS.EchoFreeLiftFlat.taylor_lim
#print axioms DSS.EchoFreeLiftFlat.rpow_split
#print axioms DSS.EchoFreeLiftFlat.tendsto_rpow_zero
#print axioms DSS.EchoFreeLiftFlat.lim_lower
#print axioms DSS.EchoFreeLiftFlat.flat_zero

-- row 98: the converse, and smooth at the cone exactly when C = 0
#print axioms DSS.EchoFreeLiftConv.lift_isLift
#print axioms DSS.EchoFreeLiftConv.converse_smooth
#print axioms DSS.EchoFreeLiftConv.smooth_extension_of_Cc_zero
#print axioms DSS.EchoFreeLiftConv.smooth_iff_Cc_zero

-- row 99: Theorem 1 in x
#print axioms DSS.EchoFreeLiftThm.coneSolution_of_Cc_zero
#print axioms DSS.EchoFreeLiftThm.theorem1_in_x
