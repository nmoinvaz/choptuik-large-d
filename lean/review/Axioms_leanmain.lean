import DSS

/-!
Axioms of the #1329 theorems of `DSS/MainEchoFree.lean` (the statement file: the Einstein equations in (t, r), echo-free solutions,
Theorem 1, the controls) and of `DSS/MainEchoFreeLemmas.lean` (the chain rule from E1 to E4 in x to the equations in (t, r), the
smoothness of the profiles, the center's series, the fields of a cone solution); proof/FORMAL.md rows 104 and 105.
Run from `lean/` after `lake build`:

    lake env lean review/Axioms_leanmain.lean

Each must print only propext, Classical.choice and Quot.sound.
-/

-- row 104: the statement file
#print axioms DSS.MainEchoFree.theorem1
#print axioms DSS.MainEchoFree.flat_einsteinScalar
#print axioms DSS.MainEchoFree.flat_echoFree
#print axioms DSS.MainEchoFree.flat_not_echoFree
#print axioms DSS.MainEchoFree.planted_not_einsteinScalar

-- row 105: the chain rule, the algebra of the four equations
#print axioms DSS.MainEchoFreeLemmas.pos_of_ode
#print axioms DSS.MainEchoFreeLemmas.alg_hamiltonian
#print axioms DSS.MainEchoFreeLemmas.alg_slicing
#print axioms DSS.MainEchoFreeLemmas.alg_momentum
#print axioms DSS.MainEchoFreeLemmas.alg_dtphi
#print axioms DSS.MainEchoFreeLemmas.alg_wave
#print axioms DSS.MainEchoFreeLemmas.alg_wave2
#print axioms DSS.MainEchoFreeLemmas.hasDerivAt_prof_r
#print axioms DSS.MainEchoFreeLemmas.hasDerivAt_prof_t
#print axioms DSS.MainEchoFreeLemmas.mem_prof
#print axioms DSS.MainEchoFreeLemmas.dr_phi
#print axioms DSS.MainEchoFreeLemmas.dt_phi
#print axioms DSS.MainEchoFreeLemmas.hamiltonian_eq
#print axioms DSS.MainEchoFreeLemmas.slicing_eq
#print axioms DSS.MainEchoFreeLemmas.momentum_eq
#print axioms DSS.MainEchoFreeLemmas.wave_eq

-- row 105: smoothness, the center's series, the fields of a cone solution
#print axioms DSS.MainEchoFreeLemmas.isOpen_reg
#print axioms DSS.MainEchoFreeLemmas.mem_prof'
#print axioms DSS.MainEchoFreeLemmas.contDiffOn_prof
#print axioms DSS.MainEchoFreeLemmas.contDiffOn_phi
#print axioms DSS.MainEchoFreeLemmas.ev_zero
#print axioms DSS.MainEchoFreeLemmas.K_const
#print axioms DSS.MainEchoFreeLemmas.analyticAt_ev
#print axioms DSS.MainEchoFreeLemmas.ok_shiftS
#print axioms DSS.MainEchoFreeLemmas.ev_shiftS
#print axioms DSS.MainEchoFreeLemmas.ok_primS
#print axioms DSS.MainEchoFreeLemmas.deriv_primS
#print axioms DSS.MainEchoFreeLemmas.sqrt_eq_exp
#print axioms DSS.MainEchoFreeLemmas.center_clause
#print axioms DSS.MainEchoFreeLemmas.good_of_cone
