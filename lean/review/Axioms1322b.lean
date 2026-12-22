import DSS

/-!
Axioms of the #1322 part (b) theorems (`DSS/RobertsXiBranch.lean`, row 26(b)): ξ = t∂_t + r∂_r is −∂_τ at fixed x for
τ = −ln(−t), x = r/(−t); the field is not a function of t/r near a point where ∂_τ Φ ≠ 0; on the leading order of the
branch c Π = f β and ξψ = −√n f β ≠ 0; and the controls. Run from `lean/` after `lake build`:

    lake env lean review/Axioms1322b.lean
-/

#print axioms DSS.RobertsXi.hasDerivAt_tauOf
#print axioms DSS.RobertsXi.hasDerivAt_xOf_t
#print axioms DSS.RobertsXi.hasDerivAt_xOf_r
#print axioms DSS.RobertsXi.xi_eq_neg_dtau
#print axioms DSS.RobertsXi.dt_eq
#print axioms DSS.RobertsXi.xi_eq_zero_of_ratio_near
#print axioms DSS.RobertsXi.not_ratio_near
#print axioms DSS.RobertsXi.c_mul_pi
#print axioms DSS.RobertsXi.xi_psi
#print axioms DSS.RobertsXi.xi_psi_ne
#print axioms DSS.RobertsXi.xi_psi_lo
#print axioms DSS.RobertsXi.not_ratio_branch
#print axioms DSS.RobertsXi.control_xi_sign
#print axioms DSS.RobertsXi.control_regular
