#!/usr/bin/env python3
"""nk_point_tol_check.py CENTRE.json J M: nk_point.py's warning about --tol, on the matrices at a finite D (#361, proof/A_all_second_box.md section 3).

The second solution has |X'A| 1.3e9 and the default --tol=2e-9 leaves about that much of E's derivative, so the warning must fire at the default and not at 1e-14.
CENTRE is any saved center at a finite D (a small first-solution one serves); its |X'A| is replaced by 1.3e9. --mutate=loose takes the default for both and must
exit 1. The options of nk_point.py apply."""
import json
import sys
from fractions import Fraction

from flint import arb

from nk_point import Matrices, Point, kw, remainder_warning

f, J, M = [v for v in sys.argv[1:] if not v.startswith("--")][:3]
D = json.load(open(f))["D"]
assert D != "inf", "at D = infinity there is no iteration"
e = 1 / (Fraction(D) - 2)
pt = Point(arb(e.numerator) / e.denominator, Fraction(kw.get("rho", "41/1024")), int(J), int(M), lambda *v: None)
full, w, Eh = pt.load(f)
pt.defect(pt.real(full), w, Eh, True, 5)
pt.st.derivative_fields()
said = []
for tol in (2e-9, 2e-9 if kw.get("mutate") == "loose" else 1e-14):
    mt = Matrices(pt.st, pt.J, pt.M2, pt.Lm, pt.N1, tol)
    said.append(remainder_warning(mt, 1.3e9))
    print(f"--tol={tol:.0e}: {mt.m_it} steps, {mt.rem:.1e} left; {said[-1] or 'no warning'}")
ok = said[0] is not None and said[1] is None
print(f"{'PASS' if ok else 'FAIL'}: the warning fires at the default and not at 1e-14")
sys.exit(int(not ok))
