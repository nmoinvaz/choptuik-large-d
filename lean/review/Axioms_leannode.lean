import DSS

/-!
Axioms of the #1329 theorems of `DSS/EchoFreeCont.lean`, `DSS/EchoFreeFlow.lean`, `DSS/EchoFreeSlowCont.lean` and `DSS/EchoFreeUnif.lean`
(Theorem 1 of notes/NEW_MATH.md, step 2: the center's constant C(N) is continuous between whole numbers; proof/FORMAL.md row 85).
Run from `lean/` after `lake build`:

    lake env lean review/Axioms_leannode.lean

Each must print only propext, Classical.choice and Quot.sound.
-/


-- row 85: the center series depend continuously on the datum a; the start in the cone is uniform
#print axioms DSS.EchoFreeCont.coeff_cont_built
#print axioms DSS.EchoFreeCont.ev_joint
#print axioms DSS.EchoFreeCont.center_ev_joint
#print axioms DSS.EchoFreeCont.center_start_unif

-- row 85: the plane flow depends continuously on N (Grönwall)
#print axioms DSS.EchoFreeFlow.fld_lip_joint
#print axioms DSS.EchoFreeFlow.flow_compare
#print axioms DSS.EchoFreeFlow.chi_lip
#print axioms DSS.EchoFreeFlow.flow_cont

-- row 85: the slow series depend continuously on N, one radius near a non-whole N₀
#print axioms DSS.EchoFreeSlowCont.Rj_cont
#print axioms DSS.EchoFreeSlowCont.echoA_cont
#print axioms DSS.EchoFreeSlowCont.slow_unif

-- row 85: the rate, the explicit constants, the center's constant, its continuity, the zeros given the pole
#print axioms DSS.EchoFreeUnif.rate_lemma
#print axioms DSS.EchoFreeUnif.s_decay_explicit
#print axioms DSS.EchoFreeUnif.rderiv
#print axioms DSS.EchoFreeUnif.H_bound_explicit
#print axioms DSS.EchoFreeUnif.dev_explicit
#print axioms DSS.EchoFreeUnif.cone_s_decay_explicit
#print axioms DSS.EchoFreeUnif.plane_sol
#print axioms DSS.EchoFreeUnif.valid_of_start
#print axioms DSS.EchoFreeUnif.valid_agree
#print axioms DSS.EchoFreeUnif.decay_unif
#print axioms DSS.EchoFreeUnif.cont_of_rate
#print axioms DSS.EchoFreeUnif.center_data_exists
#print axioms DSS.EchoFreeUnif.limit_exists_valid
#print axioms DSS.EchoFreeUnif.center_const_exists
#print axioms DSS.EchoFreeUnif.Cc_spec
#print axioms DSS.EchoFreeUnif.Lf_cont
#print axioms DSS.EchoFreeUnif.aof_cont
#print axioms DSS.EchoFreeUnif.Cc_continuousAt
#print axioms DSS.EchoFreeUnif.Cc_continuousOn_gap
#print axioms DSS.EchoFreeUnif.echoFree_zeros_Cc
