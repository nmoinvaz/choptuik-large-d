#!/usr/bin/env python3
"""The control of the guard "0 in q" of the Lohner integrators (#1155): the mean-value form of a step needs the centre c in
the set c + Q q, i.e. 0 in every component of q (validated_int.require_zero_in_q). Checks, each with its verdict:
  * the guard accepts a q containing 0 and raises RuntimeError for a q that does not (a unit case);
  * validated_int.Lohner.step, certify_M_lohner.LohnerM.step, certify_M2_lohner.LohnerM2.step and
    b7_adjoint.AdjLohner.step (a copy of Lohner.step with an adjoint block) each raise that error when the first
    component of their q is moved off 0 (the mutation), and do not on the clean set (a C^2 step at M = 1 goes through,
    and one step of lemma P's adjoint run from b7_box_point.json).
    python3 lohner_guard_check.py         exit 0 if every verdict is as expected
"""
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from flint import acb, arb, acb_mat, ctx

import validated_int as VI
import certify_M_sys as CS
import certify_M_lohner as CL
import certify_M2_lohner as C2
import lemma6_usys_M as UM
import b7_adjoint as B7

ok = True


def verdict(name, got, want):
    global ok
    good = got == want
    ok &= good
    print(f"{name}: {got}; expected {want}  {'OK' if good else 'UNEXPECTED'}")


def raises(f):
    try:
        f()
    except RuntimeError as e:
        return "RuntimeError: " + str(e)[:60]
    return "no error"


def raises_type(f):
    try:
        f()
    except RuntimeError as e:
        return type(e).__name__
    return "no error"


ctx.prec = 256
verdict("unit: q containing 0", raises(lambda: VI.require_zero_in_q([arb(0, 1e-9), arb(1e-12, 1e-9)])), "no error")
verdict("unit: q = 1 +- 1e-9 (mutation)", raises(lambda: VI.require_zero_in_q([arb(0, 1e-9), arb(1, 1e-9)]))[:12], "RuntimeError")
verdict("unit: the error is a LohnerGuardError", raises_type(lambda: VI.require_zero_in_q([arb(1, 1e-9)])),
        "LohnerGuardError")

# validated_int.Lohner on lemma 6a's system: the guard is the first statement of step
s6 = UM.SysXiM(3)
n = s6.n
lo = VI.Lohner(s6, [acb(0)] * n, acb_mat([[1 if i == j else 0 for j in range(n)] for i in range(n)]),
               [acb(arb(0, 1e-12))] * n, 24)
lo.q[0] = arb(1, 1e-12)
verdict("validated_int.Lohner.step, q[0] = 1 (mutation)", raises(lambda: lo.step(VI.Leg("real", "0.3", "0.067"), 0.0, 1e-3))[:12],
        "RuntimeError")

# the C^2 set at M = 1 of certify_M2_lohner's step-halving check: LohnerM2 (and so LohnerM's step wrapper)
rng = np.random.default_rng(3)
s = CS.SysM(1)
phi0 = 3 * arb.pi() / 8
leg = CS.LegM("ray", "0.1", "0.2", phi0)
p = [arb("2.5421480475"), arb("0.7769940136")]
_, vals, ders = CS.start_series(p, 1, "0.1", phi0, 40)
W0 = CS.W0()
c = [acb(v.mid()) for v in vals]
cols = [[acb(v.mid()) for v in ders[k]] for k in range(2)]


def start2():
    Wc = [[acb(0) for _ in range(s.nd)] for _ in range(3)]
    return C2.start_set2(s, c, W0 * p[1], cols, [arb(0), W0], Wc, [acb(arb(0, 1e-30)), acb(arb(0, 1e-30))], 24, 8)


clean = start2()
verdict("LohnerM2.step, clean set", clean.step(leg, 0.0, 2.0 ** -10), True)
mut = start2()
mut.q[0] = arb(1, 1e-12)
verdict("LohnerM2.step, q[0] = 1 (mutation)", raises(lambda: mut.step(leg, 0.0, 2.0 ** -10))[:12], "RuntimeError")
l1 = CL.start_set(s, c, W0 * p[1], [[acb(v.mid()) for v in ders[k]] for k in range(2)], [arb(0), W0], dx=None, N=24, NJ=8)
l1.q[0] = arb(1, 1e-12)
verdict("LohnerM.step, q[0] = 1 (mutation)", raises(lambda: l1.step(leg, 0.0, 2.0 ** -10))[:12], "RuntimeError")
# lemma P's AdjLohner, from the stored point box at xi1 = 0.3: the first step of the backward run
with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "b7_box_point.json")) as fh:
    bx = json.load(fh)


def adj_set():
    return B7.adjoint_start([B7.p_acb(p) for p in bx["yX_xi1"]], B7.p_acb(bx["w"]), B7.p_acb(bx["Abox"]))


adj_leg = VI.Leg("real", B7.XI1, B7.XIL)
verdict("AdjLohner.step, clean set", adj_set().step(adj_leg, 0.0, 2.0 ** -10), True)
adj = adj_set()
adj.q[0] = arb(1, 1e-12)
verdict("AdjLohner.step, q[0] = 1 (mutation)", raises(lambda: adj.step(adj_leg, 0.0, 2.0 ** -10))[:12], "RuntimeError")
print("LOHNER GUARD " + ("ALL AS EXPECTED" if ok else "SOME UNEXPECTED"))
sys.exit(0 if ok else 1)
