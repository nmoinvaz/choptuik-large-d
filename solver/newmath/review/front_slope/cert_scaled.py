#!/usr/bin/env python3
"""cert_scaled.py: front_slope_cert.py with the r1 term of its right side multiplied by a factor, to see whether the enclosure moves as the center does (#1326 review).

    cert_scaled.py FACTOR run CENTER.json --J=48 --M=41 --x=4/5 --k=2 [--out=FILE.json] [--expect=VALUE]

Runs the source of solver/newmath/front_slope_cert.py (read, not edited) with the line `r1 = Gu.rat(2, 1)` replaced by `r1 = Gu.rat(2 * FACTOR, 1)`.  FACTOR 1 is the
unmutated run.  The factor changes a1 by (FACTOR - 1) times the part of a1 that r1 carries (0.0758 in solution 1, by the note's --mutate=r1), so the center of the enclosure
must move by that, and the enclosure must keep a half-width of the same size.  Exit code: the program's (1 when the enclosure does not contain --expect, default the fit value)."""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "..", "..", "front_slope_cert.py")
fac = sys.argv[1]
sys.argv = [SRC] + sys.argv[2:]
code = open(SRC).read()
old = "r1 = Gu.rat(2, 1)"
assert code.count(old) == 1, "the line to replace is not there exactly once"
code = code.replace(old, f"r1 = Gu.rat(2 * {fac}, 1)")
code = code.replace("HERE = os.path.dirname(os.path.abspath(__file__))", f"HERE = {os.path.abspath(os.path.join(HERE, '..', '..'))!r}")
exec(compile(code, SRC, "exec"), {"__name__": "__main__", "__file__": SRC})
