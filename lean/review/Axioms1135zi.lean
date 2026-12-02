import DSS

/-!
Axioms of the #1135 theorems for B6's weight W at j₀ on route 3 (FORMAL.md row 21), and their controls: every
theorem of `DSS/Route3W.lean`. Run from `lean/` after `lake build`:

    lake env lean review/Axioms1135zi.lean
-/

#print axioms DSS.Route3W.fac_nonneg
#print axioms DSS.Route3W.G_nonneg
#print axioms DSS.Route3W.norm_rho_sq
#print axioms DSS.Route3W.ratio_anti
#print axioms DSS.Route3W.fac_anti
#print axioms DSS.Route3W.G_anti
#print axioms DSS.Route3W.half_ω
#print axioms DSS.Route3W.X_ge
#print axioms DSS.Route3W.X_le
#print axioms DSS.Route3W.W_three
#print axioms DSS.Route3W.W_four
#print axioms DSS.Route3W.fac_le_crude
#print axioms DSS.Route3W.Kc_nonneg
#print axioms DSS.Route3W.Kc_le
#print axioms DSS.Route3W.W_five
#print axioms DSS.Route3W.W_le
#print axioms DSS.Route3W.weight_pm_W
#print axioms DSS.Route3W.tail_split_minus_W
#print axioms DSS.Route3W.tail_split_zero_W
#print axioms DSS.Route3W.tail_split_plus_W
#print axioms DSS.Route3W.not_le_of_G
#print axioms DSS.Route3W.control_W_tight
#print axioms DSS.Route3W.control_j9
#print axioms DSS.Route3W.control_nu2
