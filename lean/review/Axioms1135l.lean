import DSS

/-!
Axioms of the #1135 lemmas for row 10 of proof/FORMAL.md (the λ = 2 mode of GAMMA.md §4, parts (a) and (b): the
s-shift's coefficients a_k, h_m and the gauge condition P + ωP′ = −2F²) and their controls: every theorem and lemma
of `DSS/Lambda2Mode.lean`. Run from `lean/` after `lake build`:

    lake env lean review/Axioms1135l.lean
-/

#print axioms DSS.Lambda2Mode.exp_two_tau
#print axioms DSS.Lambda2Mode.sOf_pos
#print axioms DSS.Lambda2Mode.sqrt_two_sOf
#print axioms DSS.Lambda2Mode.xiOf_sOf
#print axioms DSS.Lambda2Mode.hasDerivAt_xiOf
#print axioms DSS.Lambda2Mode.shift_y
#print axioms DSS.Lambda2Mode.shift_sigma
#print axioms DSS.Lambda2Mode.shift_c
#print axioms DSS.Lambda2Mode.norm_deriv_term_le
#print axioms DSS.Lambda2Mode.hasDerivAt_series
#print axioms DSS.Lambda2Mode.summable_series
#print axioms DSS.Lambda2Mode.summable_series_deriv
#print axioms DSS.Lambda2Mode.mul_series_deriv
#print axioms DSS.Lambda2Mode.yser_eq
#print axioms DSS.Lambda2Mode.cser_eq
#print axioms DSS.Lambda2Mode.hyp_y
#print axioms DSS.Lambda2Mode.hyp_c
#print axioms DSS.Lambda2Mode.hasDerivAt_yser
#print axioms DSS.Lambda2Mode.hasDerivAt_cser
#print axioms DSS.Lambda2Mode.norm_aco_le
#print axioms DSS.Lambda2Mode.summable_aco
#print axioms DSS.Lambda2Mode.norm_hco_le
#print axioms DSS.Lambda2Mode.summable_hco
#print axioms DSS.Lambda2Mode.y_shift_series
#print axioms DSS.Lambda2Mode.c_shift_series
#print axioms DSS.Lambda2Mode.hser_zero
#print axioms DSS.Lambda2Mode.delta_y
#print axioms DSS.Lambda2Mode.delta_c
#print axioms DSS.Lambda2Mode.yshift_odd
#print axioms DSS.Lambda2Mode.cshift_even
#print axioms DSS.Lambda2Mode.one_add_I_ne_zero
#print axioms DSS.Lambda2Mode.hasDerivAt_harmonic
#print axioms DSS.Lambda2Mode.harmonic_iff
#print axioms DSS.Lambda2Mode.fourierCoeffOn_add
#print axioms DSS.Lambda2Mode.fourierCoeffOn_deriv
#print axioms DSS.Lambda2Mode.fourier_solution
#print axioms DSS.Lambda2Mode.one_sub_exp_ne
#print axioms DSS.Lambda2Mode.hasDerivAt_Psol
#print axioms DSS.Lambda2Mode.Psol_periodic
#print axioms DSS.Lambda2Mode.Psol_solves
#print axioms DSS.Lambda2Mode.solution_unique
#print axioms DSS.Lambda2Mode.Psol_contDiff
#print axioms DSS.Lambda2Mode.Psol_smooth
#print axioms DSS.Lambda2Mode.centre_cancel
#print axioms DSS.Lambda2Mode.gauge_exists_unique
#print axioms DSS.Lambda2Mode.gauge_harmonics
#print axioms DSS.Lambda2Mode.gauge_fixes_centre
#print axioms DSS.Lambda2Mode.control_complex_omega
#print axioms DSS.Lambda2Mode.control_no_weight
#print axioms DSS.Lambda2Mode.control_aco_index
#print axioms DSS.Lambda2Mode.control_drop_omega
#print axioms DSS.Lambda2Mode.control_no_periodic
#print axioms DSS.Lambda2Mode.control_gauge_sign
