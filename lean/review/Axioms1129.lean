import DSS.HookDefect

/-!
Review of #1129's H3 lemma (`DSS/HookDefect.lean`). From `lean/` after `lake build`:

    lake env lean review/Axioms1129.lean

Each theorem must use only propext, Classical.choice and Quot.sound.
-/

#print axioms DSS.HookDefect.affine_const
#print axioms DSS.HookDefect.affine_add
#print axioms DSS.HookDefect.affine_const_mul
#print axioms DSS.HookDefect.affine_mul_const
#print axioms DSS.HookDefect.affine_sum
#print axioms DSS.HookDefect.hook_start
#print axioms DSS.HookDefect.recomputed
#print axioms DSS.HookDefect.lt_or_lt_of_add_lt_two_mul
#print axioms DSS.HookDefect.cauchy_hookedAffine
#print axioms DSS.HookDefect.cauchy3_hookedAffine
#print axioms DSS.HookDefect.defect_eq
#print axioms DSS.HookDefect.not_affine_sq
#print axioms DSS.HookDefect.cauchy_not_affine_at_two_mul
#print axioms DSS.HookDefect.defect_eq_needs_vanishing
