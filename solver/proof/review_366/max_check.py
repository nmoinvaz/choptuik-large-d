#!/usr/bin/env python3
"""Issue #366 follow-up F5 (proof/B8_arc_review.md): the maxima of b8_alg.bsup, b8m_bounds.improve and of
b8m_lc.py, b8m_h8.py and b8m_lcj.py compare exact arb points, not their doubles.

1. Planted pair: a = 1 and a + 2^-80, exact points with the same double, as the bounds of two regions. b8_alg.bsup over
   the two regions, in both orders, must return a + 2^-80 exactly. A float key returns the first of the two.
2. No call of max or min in b8_alg.py, b8m_bounds.py, b8m_lc.py, b8m_h8.py or b8m_lcj.py takes a key.

    python3 max_check.py [--mutate=float_key|float_key_lc|float_key_h8|float_key_lcj]   (from solver/proof/review_366)
    mutation float_key: bsup keyed by float and one keyed max added to the scanned source, as before the fix; both
    checks must fail. Mutations float_key_lc, float_key_h8 and float_key_lcj: one keyed max added to that script's source only; check 2
    must fail.
    Exit 1 if a check fails.
"""
import ast
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
MUT_FILE = dict(float_key_lc="b8m_lc.py", float_key_h8="b8m_h8.py", float_key_lcj="b8m_lcj.py")
MUT = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), "")

from flint import arb, ctx  # noqa: E402
import b8_alg as E  # noqa: E402
import b8_formal as BF  # noqa: E402
ctx.prec = BF.PREC

if MUT == "float_key":
    E.bsup = lambda b, regions: max((E.bsup_r(b, r) for r in regions), key=float)


def planted():
    box = dict(Xlo=arb(1), Xhi=arb(2), thlo=arb(0), thhi=arb(1), rho=arb(1), far=False)
    E.configure({"P": dict(box), "Q": dict(box)}, arb(10))
    a = arb(1)
    b = a + arb(2) ** -80
    ok = float(a) == float(b) and b > a
    m = E.B.mono({"P": a, "Q": b})
    for order in (("P", "Q"), ("Q", "P")):
        v = E.bsup(m, order)
        good = v.rad() == 0 and v == b
        print(f"bsup over {order}: {'the larger' if good else 'NOT the larger'}")
        ok = ok and good
    return ok


def keyed_max(paths):
    found = []
    for p in paths:
        src = open(p).read()
        if MUT == "float_key" or MUT_FILE.get(MUT) == os.path.basename(p):
            src += "\nmax([1.0], key=float)\n"
        for node in ast.walk(ast.parse(src)):
            if (isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id in ("max", "min")
                    and any(kw.arg == "key" for kw in node.keywords)):
                found.append(f"{os.path.basename(p)}:{node.lineno}")
    print("keyed max/min calls: " + (", ".join(found) if found else "none"))
    return not found


def main():
    ok1 = planted()
    ok2 = keyed_max([os.path.join(HERE, "..", f) for f in ("b8_alg.py", "b8m_bounds.py", "b8m_lc.py", "b8m_h8.py", "b8m_lcj.py")])
    print("PASS" if ok1 and ok2 else "FAIL")
    return 0 if ok1 and ok2 else 1


if __name__ == "__main__":
    sys.exit(main())
