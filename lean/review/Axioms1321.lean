import DSS

/-!
Axioms of the #1321 part 1 lemmas (`DSS/ZEqSumDiff.lean`, row 26(a)): the paper's E1–E4 are the sum and difference form
of `expand.py`'s four equations, and their controls. Run from `lean/` after `lake build`:

    lake env lean review/Axioms1321.lean
-/

#print axioms DSS.ZEq.pe3_iff
#print axioms DSS.ZEq.pe4_iff
#print axioms DSS.ZEq.ar_eq
#print axioms DSS.ZEq.br_eq
#print axioms DSS.ZEq.pe1_iff
#print axioms DSS.ZEq.e2r_eq
#print axioms DSS.ZEq.pe2_iff
#print axioms DSS.ZEq.pe34_iff
#print axioms DSS.ZEq.sumdiff
#print axioms DSS.ZEq.sumdiff_ysu
#print axioms DSS.ZEq.control_n1
#print axioms DSS.ZEq.control_ar
#print axioms DSS.ZEq.control_br
#print axioms DSS.ZEq.control_E1
#print axioms DSS.ZEq.control_E4
