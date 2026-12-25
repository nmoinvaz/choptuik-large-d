#!/usr/bin/env python3
"""shift_guard_89.py [--mutate=noguard]: shift_to refuses a centre of degree above 0 and zero width (#89).

Exits 0 when shift_to(centre with two coefficients, amin = bmax) raises and a centre with one coefficient is returned.
--mutate=noguard runs a copy of shift_to without that assert, which must exit 1."""
import inspect
import sys
from fractions import Fraction

import numpy as np

import nk_box_second as nb


def centre(n):
    z = np.zeros((n, 2, 3), dtype=object); z[:] = 0
    cen = {k: (z.copy(), z.copy()) for k in ("Y", "c", "E", "Z")}
    cen.update(w=[0] * n, amin=Fraction(1, 300), bmax=Fraction(1, 300))
    return cen


def main():
    shift_to = nb.shift_to
    if "--mutate=noguard" in sys.argv:
        src = "\n".join(l for l in inspect.getsource(nb.shift_to).splitlines() if "needs a width" not in l)
        exec(src, nb.__dict__)
        shift_to = nb.__dict__["shift_to"]
    e = Fraction(1, 300)
    out = shift_to(centre(1), e, e, 3)
    assert out["w"] == [0] * 4, "a centre with one coefficient is returned"
    try:
        shift_to(centre(2), e, e, 3)
    except AssertionError as ex:
        print("a centre of degree 1 with no width refused:", ex)
        return 0
    print("a centre of degree 1 with no width was returned: FAILS")
    return 1


if __name__ == "__main__":
    sys.exit(main())
