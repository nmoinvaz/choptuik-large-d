import DSS

/-!
Axioms of the #1317 lemmas of Proposition S's recursion at every order (`DSS/SuperCrit.lean`, proof/FORMAL.md row
26(a)): the series derivations, the perturbation calculus `Pt`, the order-k parts of the four residuals, the scalar
solve, the stages and the existence and uniqueness theorems. Run from `lean/` after `lake build`:

    lake env lean review/Axioms1317.lean
-/

#print axioms DSS.SuperCrit.coeff_dS
#print axioms DSS.SuperCrit.dS_add
#print axioms DSS.SuperCrit.dS_sub
#print axioms DSS.SuperCrit.dS_X_pow_mul
#print axioms DSS.SuperCrit.dS_X_mul
#print axioms DSS.SuperCrit.dS_C
#print axioms DSS.SuperCrit.constantCoeff_dS
#print axioms DSS.SuperCrit.Pt.refl
#print axioms DSS.SuperCrit.Pt.cast
#print axioms DSS.SuperCrit.Pt.add
#print axioms DSS.SuperCrit.Pt.neg
#print axioms DSS.SuperCrit.Pt.sub
#print axioms DSS.SuperCrit.Pt.mul
#print axioms DSS.SuperCrit.Pt.dS
#print axioms DSS.SuperCrit.Pt.of_agree
#print axioms DSS.SuperCrit.Pt.coeff_eq
#print axioms DSS.SuperCrit.resA_X
#print axioms DSS.SuperCrit.U0_sub_one
#print axioms DSS.SuperCrit.lin_E2
#print axioms DSS.SuperCrit.lin_B
#print axioms DSS.SuperCrit.lin_E1
#print axioms DSS.SuperCrit.lin_A
#print axioms DSS.SuperCrit.two_mul_half
#print axioms DSS.SuperCrit.d_z_mul
#print axioms DSS.SuperCrit.p1_mul
#print axioms DSS.SuperCrit.prod1
#print axioms DSS.SuperCrit.prod2
#print axioms DSS.SuperCrit.prod3
#print axioms DSS.SuperCrit.solveLin
#print axioms DSS.SuperCrit.lev_gt
#print axioms DSS.SuperCrit.lev_le
#print axioms DSS.SuperCrit.lev_succ
#print axioms DSS.SuperCrit.lev_const
#print axioms DSS.SuperCrit.solQ_le
#print axioms DSS.SuperCrit.stage
#print axioms DSS.SuperCrit.ord0
#print axioms DSS.SuperCrit.ord0_sg
#print axioms DSS.SuperCrit.solQ_const
#print axioms DSS.SuperCrit.solQ_scalar
#print axioms DSS.SuperCrit.solQ_res
#print axioms DSS.SuperCrit.exists_sol
#print axioms DSS.SuperCrit.solQ_unique
#print axioms DSS.SuperCrit.IsSol.eq_solQ
#print axioms DSS.SuperCrit.solve_unique
#print axioms DSS.SuperCrit.sig1
