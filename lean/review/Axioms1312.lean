import DSS

/-!
Axioms of the #1312 lemmas (the weak-direction bound and the grip on Δ, proof/FORMAL.md row 48:
`DSS/WeakDirections.lean`) and their controls. Run from `lean/` after `lake build`:

    lake env lean review/Axioms1312.lean
-/

#print axioms DSS.WeakDirections.gram_isHermitian
#print axioms DSS.WeakDirections.rightVec_orthonormal
#print axioms DSS.WeakDirections.gram_mulVec_rightVec
#print axioms DSS.WeakDirections.parseval
#print axioms DSS.WeakDirections.isUnit_gram
#print axioms DSS.WeakDirections.lam_eq
#print axioms DSS.WeakDirections.lam_pos
#print axioms DSS.WeakDirections.inv_gram_mulVec
#print axioms DSS.WeakDirections.rowNorm_sq_gram
#print axioms DSS.WeakDirections.rowNorm_sq
#print axioms DSS.WeakDirections.projV_sq
#print axioms DSS.WeakDirections.projV_mem
#print axioms DSS.WeakDirections.projV_orth
#print axioms DSS.WeakDirections.norm_sq_coeff
#print axioms DSS.WeakDirections.weak_bound
#print axioms DSS.WeakDirections.weak_bound_div
#print axioms DSS.WeakDirections.sigmaMin_nonneg
#print axioms DSS.WeakDirections.sigmaMin_le
#print axioms DSS.WeakDirections.grip_invariant
#print axioms DSS.WeakDirections.reparam_bound
#print axioms DSS.WeakDirections.sv_one
#print axioms DSS.WeakDirections.control_grip
#print axioms DSS.WeakDirections.control_weak_half
#print axioms DSS.WeakDirections.control_sigmaMin_half
