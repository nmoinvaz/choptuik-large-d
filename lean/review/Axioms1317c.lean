import DSS

/-!
Axioms of the #1317 lemmas of row 26(b)'s definitional half (`DSS/RobertsXi.lean`): ξ = t∂_t + r∂_r kills every
function of t/r. Run from `lean/` after `lake build`:

    lake env lean review/Axioms1317c.lean
-/

#print axioms DSS.RobertsXi.xi_ratio
#print axioms DSS.RobertsXi.xi_eq_zero_of_ratio
#print axioms DSS.RobertsXi.not_ratio_of_xi_ne
