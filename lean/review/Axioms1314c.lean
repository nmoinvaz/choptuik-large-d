import DSS

/-!
Axioms of the #1314 lemmas (proof/FORMAL.md row 45: Lemma 5 of proof/B5_inner.md §3: `DSS/B5Kernels.lean`) and their controls. Run from `lean/` after
`lake build`:

    lake env lean review/Axioms1314c.lean
-/

#print axioms DSS.B5Kernels.hasDerivAt_pathF
#print axioms DSS.B5Kernels.norm_deriv_pathF
#print axioms DSS.B5Kernels.norm_pathF
#print axioms DSS.B5Kernels.fast_pointwise
#print axioms DSS.B5Kernels.integral_exp_neg_le
#print axioms DSS.B5Kernels.fast_kernel
#print axioms DSS.B5Kernels.norm_pathR
#print axioms DSS.B5Kernels.hasDerivAt_pathR
#print axioms DSS.B5Kernels.norm_deriv_pathR
#print axioms DSS.B5Kernels.pathR_end
#print axioms DSS.B5Kernels.slow_kernel
#print axioms DSS.B5Kernels.bmode_kernel
#print axioms DSS.B5Kernels.fast_control
#print axioms DSS.B5Kernels.slow_control
