#!/usr/bin/env python3
"""rescale_centre_361.py SRC.json NUM DEN OUT.json

The same centre at rho NUM/DEN.  The coefficients of a centre are stored scaled by rho^j, so a new rho multiplies the one
of power j by (rho'/rho)^j; the function is unchanged.  Reads `nk_point.py`'s centre files ("Y" a list, "rho" a string)
and `nk_second.py`'s ("Yre", "Yim", "cre", "cim" arrays of integers on the 2^-S grid, "rho" a pair); the first keeps its
hi + lo pairs (hi the double of the sum, lo the double of what is left)."""
import sys, json
from fractions import Fraction

src, num, den, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
d = json.load(open(src))
if "Y" in d:
    q = Fraction(num, den) / Fraction(d["rho"])
    for v in d["Y"]:
        for a, b in ((2, 4), (3, 5)):
            t = (Fraction(v[a]) + Fraction(v[b])) * q ** v[0]; hi = float(t); v[a] = hi; v[b] = float(t - Fraction(hi))
    d["rho"] = f"{num}/{den}"
else:
    q = Fraction(num, den) / Fraction(*d["rho"])
    for k in ("Yre", "Yim", "cre", "cim"): d[k] = [[str(round(int(x) * q ** j)) for x in row] for j, row in enumerate(d[k])]
    d["rho"] = [num, den]
json.dump(d, open(out, "w"))
