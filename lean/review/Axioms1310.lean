import DSS

/-!
Axioms of the #1310 lemmas (the existence of f^r in Lemma R, proof/FORMAL.md row 27: `DSS/LemmaRExist.lean`) and
their controls. Run from `lean/` after `lake build`:

    lake env lean review/Axioms1310.lean
-/

#print axioms DSS.LemmaRExist.alg_left
#print axioms DSS.LemmaRExist.alg_right
#print axioms DSS.LemmaRExist.fiberEquiv_apply
#print axioms DSS.LemmaRExist.Lq_split
#print axioms DSS.LemmaRExist.psiPEquiv_coe
#print axioms DSS.LemmaRExist.lemmaR_exists
#print axioms DSS.LemmaRExist.lemmaR_full
#print axioms DSS.LemmaRExist.control_no_fr
#print axioms DSS.LemmaRExist.control_inverse
