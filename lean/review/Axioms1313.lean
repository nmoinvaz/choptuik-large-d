import DSS

/-!
Axioms of the #1313 lemmas (proof/FORMAL.md row 42: Lemmas O, L, C and Identity H of proof/B_tail_M7.md §6: `DSS/OrderCounting.lean`) and their controls. Run from `lean/` after
`lake build`:

    lake env lean review/Axioms1313.lean
-/

#print axioms DSS.OrderCounting.outside_bound
#print axioms DSS.OrderCounting.outsideTrunc_bound
#print axioms DSS.OrderCounting.order_bound
#print axioms DSS.OrderCounting.lemmaO
#print axioms DSS.OrderCounting.lemmaO_trunc
#print axioms DSS.OrderCounting.sigma_same
#print axioms DSS.OrderCounting.sigma_same_trunc
#print axioms DSS.OrderCounting.f_same
#print axioms DSS.OrderCounting.order_bound_control
#print axioms DSS.OrderCounting.order_bound_control_le
#print axioms DSS.OrderCounting.order_ge
#print axioms DSS.OrderCounting.lemmaL
#print axioms DSS.OrderCounting.lemmaL_threshold
#print axioms DSS.OrderCounting.prod_sub_prod_one
#print axioms DSS.OrderCounting.lemmaL_linear
#print axioms DSS.OrderCounting.lemmaL_control_zero
#print axioms DSS.OrderCounting.lemmaC
#print axioms DSS.OrderCounting.lemmaC_M
#print axioms DSS.OrderCounting.lemmaC_sup
#print axioms DSS.OrderCounting.lemmaC_control
#print axioms DSS.OrderCounting.identityH_ftc
#print axioms DSS.OrderCounting.hasDerivAt_tuned
#print axioms DSS.OrderCounting.identityH
#print axioms DSS.OrderCounting.hasDerivAt_tuned_control
