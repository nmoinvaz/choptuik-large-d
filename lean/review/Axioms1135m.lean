import DSS

/-!
Axioms of the #1135 lemmas for row 12 of proof/FORMAL.md (Lemma B5.0 of proof/C_selection.md §9: the exact
equations in the inner variables are 𝓘 + ν²𝓠₁ + ν⁴𝓠₂, also for the M-harmonic model) and their controls: every
theorem and lemma of `DSS/LemmaB50.lean`. Run from `lean/` after `lake build`:

    lake env lean review/Axioms1135m.lean
-/

#print axioms DSS.LemmaB50.eq_c
#print axioms DSS.LemmaB50.eq_b
#print axioms DSS.LemmaB50.eq_y
#print axioms DSS.LemmaB50.eq_s
#print axioms DSS.LemmaB50.hasDerivAt_scaled
#print axioms DSS.LemmaB50.outer_jets
#print axioms DSS.LemmaB50.lemmaB50
#print axioms DSS.LemmaB50.nu_of_n
#print axioms DSS.LemmaB50.eq_cM
#print axioms DSS.LemmaB50.eq_bM
#print axioms DSS.LemmaB50.eq_yM
#print axioms DSS.LemmaB50.eq_sM
#print axioms DSS.LemmaB50.model_id
#print axioms DSS.LemmaB50.leading_inner
#print axioms DSS.LemmaB50.control_no_nu
#print axioms DSS.LemmaB50.control_unscaled_sigma
#print axioms DSS.LemmaB50.control_b_quartic
#print axioms DSS.LemmaB50.control_c_sign
#print axioms DSS.LemmaB50.control_readme_sign
#print axioms DSS.LemmaB50.control_model_unprojected
