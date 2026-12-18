#!/usr/bin/env python3
"""Review of #360: two C^2 box runs of one chart, at different Taylor orders, must overlap.

Both runs enclose the same true values at xi1, if box b lies in box a: Y l (c + Q q) (= Y gt(0)), Y l V0 (= Y Dgt(0)) and
Y l W (D^2 gt over the box, which on b's box is contained in a's). They differ only in the trajectory's and the step
Jacobian's Taylor orders (CERTIFY_M_NTAY, CERTIFY_M_NJAC), so their truncations and remainders differ. A remainder
that is too small at one order shows as a separation |mid a - mid b| / (rad a + rad b) > 1 somewhere. This is the
step-halving check of certify_M2_lohner.py selftest (M = 1 and 3 at NJ = 8) carried to the run of record (M = 7 at
orders 28/16 against 20/12). It cannot see an error that both orders share, and it is weak where run a's radii are wide.

    python3 review_360/cross_order.py BOX_A.json BOX_B.json          from solver/proof (Y from run b)

Exit 0 if every entry overlaps. On raw I360-dh610 (2130d173a): the order 20 main box against the order 28 main and
fallback boxes overlaps (largest separation 2.3e-10); the order 28 lin2 box (secondvar's sign flipped) is separated by
9.9e3 and exits 1. The w0 and chart boxes overlap: those mutations widen W as much as they move it.
"""
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from flint import arb, arb_mat, ctx  # noqa: E402
import certify_M as CM  # noqa: E402
import certify_M_sys as CS  # noqa: E402
import certify_M2_lohner as C2  # noqa: E402


def assembled(bx, Yl=None):
    """(Y l, {"Yg", "G1", "G2"}) of a saved C^2 run; Y from this run unless Y l is given"""
    ctx.prec = CM.KPREC
    ell = CM.jump_rows(CS.SysM(bx["M"]))
    c, Q, q, var, w2, _ = C2.load2(bx["sets"])
    if Yl is None:
        LV0 = arb_mat(CM.apply_var(ell, var))
        m = LV0.nrows()
        Yb = arb_mat([[arb(LV0[i, j].mid()) for j in range(m)] for i in range(m)]).inv()
        Yl = arb_mat([[arb(Yb[i, j].mid()) for j in range(m)] for i in range(m)]) * ell
    return Yl, {"Yg": [[x] for x in CM.apply_set(Yl, c, Q, q)], "G1": CM.apply_var(Yl, var),
                "G2": CM.apply_var(Yl, w2)}


def separation(a, b):
    d, r = abs(a.mid() - b.mid()), a.rad() + b.rad()
    return float((d / r).mid()) if r > 0 else (0.0 if d == 0 else float("inf"))


def main(fa, fb):
    A, B = json.load(open(fa)), json.load(open(fb))
    if not (A["M"] == B["M"] and A["p"] == B["p"] and A["C"] == B["C"] and A["Gamma"] == B["Gamma"]):
        raise SystemExit("the two runs are not of the same chart")
    if not all(arb(x).upper() <= arb(y).upper() for x, y in zip([B["h"]] + B["w"], [A["h"]] + A["w"])):
        raise SystemExit("box b must lie in box a")
    Yl, sb = assembled(B)
    _, sa = assembled(A, Yl)
    worst = 0.0
    for key, what in (("Yg", "Y gt(0)"), ("G1", "Y Dgt(0)"), ("G2", "Y D^2 gt over the box")):
        w, at = 0.0, None
        for i, (ra, rb) in enumerate(zip(sa[key], sb[key])):
            for j, (x, y) in enumerate(zip(ra, rb)):
                v = separation(x, y)
                if v > w:
                    w, at = v, (i, j, float(x.mid()), float(x.rad()), float(y.mid()), float(y.rad()))
        worst = max(worst, w)
        print(f"   {what:22s} largest |mid a - mid b| / (rad a + rad b) {w:.3e} at row {at[0]}, column {at[1]}: "
              f"a {at[2]:+.6e} +- {at[3]:.2e}, b {at[4]:+.6e} +- {at[5]:.2e}")
    ok = worst <= 1
    print(f"cross_order: orders {A.get('orders')} vs {B.get('orders')}, mutations {A.get('mutate')} vs {B.get('mutate')}: "
          f"{'OVERLAP' if ok else 'SEPARATED'}")
    return ok


if __name__ == "__main__":
    if len(sys.argv) != 3:
        print(__doc__)
        sys.exit(2)
    sys.exit(0 if main(sys.argv[1], sys.argv[2]) else 1)
