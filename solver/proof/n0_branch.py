#!/usr/bin/env python3
"""Where the lateral inner solution of n0_inner.py stops being analytic (the branch point z* of Y_in), at M = 1 and M > 1.
Double precision, NOT rigorous: numerical evidence.

Y_in is integrated from the formal series at |z| = z0 out along a ray of angle theta, in the state (P, Phi, C) of
b5_system.Model.f_0. Two routes to the same end point (rho, theta_t) are compared:
    A  the ray at theta_A = pi/2 + kappa (the lateral path's ray) out to |z| = rho, then the arc |z| = rho up to theta_t
    B  the ray at theta_t straight out to |z| = rho
They agree to the integrator's error unless the closed loop A - B, the sector theta_A < arg z < theta_t, |z| < rho, holds
a branch point of Y_in; then they differ by order 1. So
    rho*  the smallest rho at which d(rho, theta_t) = |Y_A - Y_B|/|Y_B| exceeds D_ON, for theta_t beyond arg z*,
    arg*  the smallest theta_t at which d exceeds D_ON for rho beyond |z*|, taken at rho = 1.25 rho* so that the loop holds
          no singularity but the nearest one (at rho = 0.2 it also holds a second singularity of Y_in, at M = 1 near
          |z| = 0.18 and arg z = 2.12, and the bisection found that one's angle),
both found by bisection, give z* = rho* e^{i arg*}. The planted check: at M = 1 the branch point is
z* = xi*^2 = 0.1034 e^{2.2043i} (proof/A_certify.md 12.1), and the search must find it within 2 %.

    python3 n0_branch.py [--M=1|3|5] [--kappa=0.3]          locate z*; exit 0 if (M = 1) it agrees with the known value
    python3 n0_branch.py scan --rhos=0.05,0.1,0.15 --theta=2.6 [--M=3]      d(rho, theta_t) at the listed rho
    python3 n0_branch.py arc --rho=0.04 [--M=3]
                                             Y_in along the arc |z| = rho from arg z = pi/2 + kappa down to 0 (every 0.1 rad):
                                             the largest |P|, |Phi|, |C| there. A bounded profile means that a large Z1 or r is
                                             the growth of the linearization, not a singularity of Y_in
    python3 n0_branch.py stokes --in=a.json,b.json [--mutate=cossign]
                                             the Stokes-geometry limit of the lateral path: rho_S = (1 - cos a)/(2 M w a),
                                             a = pi/2 + kappa, where the harmonic-M fast mode e^{-cos(t)/(2 rho) - M w t},
                                             carried from t = a to t = 0 along the arc |z| = rho, stops decaying (its
                                             amplitude changes by exp(-(1 - cos a)/(2 rho) + M w a)). Above rho_S the end
                                             value of |Z1_Phi,-M|/u* grows like that factor: the check asks that the growth
                                             between consecutive u* >= 0.8 rho_S match the factor's within 25 %. --mutate=cossign
                                             takes (1 + cos a)/2 for (1 - cos a)/2 (the exponent 46 % smaller): the
                                             check must fail
    python3 n0_branch.py --mutate=thetaA     route A's ray at theta_A = 2.6, past z*: the loop no longer holds it, so the
                                             search finds nothing and the planted check must fail (exit 0 when caught)
    python3 n0_branch.py --mutate=argwide    arg* searched at rho = 0.2 as before: it reads the second singularity's
                                             angle, and the planted check must fail (exit 0 when caught)
"""
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import la  # noqa: E402
import n0_inner as NI  # noqa: E402

OPTS, POS, MUT = NI.OPTS, NI.POS, NI.MUT
cis, NY, W = NI.cis, NI.NY, NI.W
Z0 = float(OPTS.get("z0", "2e-3"))
KAP = float(OPTS.get("kappa", "0.3"))
THETA_A = 2.6 if MUT == "thetaA" else math.pi / 2 + KAP
D_ON = 1e-4
KNOWN = (0.1034, 2.2043)                                      # M = 1: |z*|, arg z* (A_certify.md 12.1)


def y_end(theta_ray, rho, theta_end=None):
    """Y_in at rho e^{i theta_end}: the ray at theta_ray from |z| = Z0 out to rho, then the arc at rho to theta_end"""
    th = theta_ray
    Y0 = NI.series_state(Z0 * cis(th))
    Ua, e = 1 / Z0, cis(-th)

    def ray(s, y):
        z, dz = cis(th) / (Ua - s), cis(th) / (Ua - s) ** 2
        return NI.pack([[dz * x for x in NI.f0(z, NI.unpack(y, 1)[0])]])
    y, _, _ = NI.dopri(ray, 0.0, Ua - 1 / rho, NI.pack([Y0]))
    if theta_end is not None and theta_end != th:
        sg = 1 if theta_end > th else -1

        def arc(s, y):
            z = rho * cis(th + sg * s)
            return NI.pack([[sg * 1j * z * x for x in NI.f0(z, NI.unpack(y, 1)[0])]])
        y, _, _ = NI.dopri(arc, 0.0, abs(theta_end - th), y)
    return NI.unpack(y, 1)[0]


def dist(rho, theta_t):
    ya, yb = y_end(THETA_A, rho, theta_t), y_end(theta_t, rho)
    return max(abs(a - b) for a, b in zip(ya, yb)) / max(abs(b) for b in yb)


def locate(theta_hi=2.6, rho_hi=0.2):
    """(rho*, arg*) or None: the loop of theta_hi holds a branch point within rho_hi?"""
    try:
        d_hi = dist(rho_hi, theta_hi)
    except RuntimeError:
        d_hi = math.inf
    print(f"  d(rho = {rho_hi}, theta_t = {theta_hi}) = {d_hi:.3e}")
    if not d_hi > D_ON:
        return None
    lo, hi = Z0 * 5, rho_hi                                  # rho*: smallest rho with d > D_ON at theta_t = theta_hi
    for _ in range(14):
        mid = (lo + hi) / 2
        try:
            d = dist(mid, theta_hi)
        except RuntimeError:
            d = math.inf
        lo, hi = (lo, mid) if d > D_ON else (mid, hi)
    rho_s = hi
    rho_arg = rho_hi if MUT == "argwide" else min(rho_hi, 1.25 * rho_s)
    lo, hi = THETA_A + 1e-3, theta_hi                         # arg*: smallest theta_t with d > D_ON at rho_arg
    for _ in range(14):
        mid = (lo + hi) / 2
        try:
            d = dist(rho_arg, mid)
        except RuntimeError:
            d = math.inf
        lo, hi = (lo, mid) if d > D_ON else (mid, hi)
    return rho_s, hi


def arc():
    rho = float(OPTS["rho"])
    al = math.pi / 2 + KAP
    y = NI.pack([y_end(al, rho)])
    th, no = al, NI.NO
    while th > 1e-12:
        nxt = max(0.0, th - 0.1)

        def f(s, y, th=th):
            z = rho * cis(th - s)
            return NI.pack([[-1j * z * x for x in NI.f0(z, NI.unpack(y, 1)[0])]])
        y, _, _ = NI.dopri(f, 0.0, th - nxt, y)
        th = nxt
        v = NI.unpack(y, 1)[0]
        print(f"M = {NI.M}, rho = {rho}, arg z = {th:.3f}: max|P| {max(abs(c) for c in v[:no]):.4g}, "
              f"max|Phi| {max(abs(c) for c in v[no:2 * no]):.4g}, max|C| {max(abs(c) for c in v[2 * no:]):.4g}")
    return 0


def stokes():
    import json
    rows, meta = {}, None
    for f in OPTS["in"].split(","):
        d = json.load(open(f))
        meta = meta or d
        rows.update({r["ustar"]: r for r in d["rows"]})
    Mh, w = meta.get("M", 1), meta["w"]
    al = math.pi / 2 + meta["kappa"]
    c = (1 + la.fcos(al)) / 2 if MUT == "cossign" else (1 - la.fcos(al)) / 2
    rho_s = c / (Mh * w * al)
    print(f"M = {Mh}, omega = {w:.4f}, alpha = {al:.4f}: rho_S = (1 - cos a)/(2 M w a) = {rho_s:.4f}" + (f"   [MUTATION {MUT}]" if MUT else ""))
    us = [u for u in sorted(rows) if u >= 0.8 * rho_s]
    ok = len(us) >= 3
    for u1, u2 in zip(us, us[1:]):
        meas = la.flog(rows[u2]["x1_mu"][0] / rows[u1]["x1_mu"][0])        # the harmonic mu = -M
        pred = c * (1 / u1 - 1 / u2)
        good = abs(meas / pred - 1) < 0.25
        ok &= good
        print(f"  u* {u1} -> {u2}: ln(x_-M ratio) = {meas:.3f}, c (1/u1 - 1/u2) = {pred:.3f}, ratio {meas / pred:.3f}: {good}")
    print(f"checks: {'PASS' if ok else 'FAIL'}")
    if MUT:
        print(f"MUTATION {MUT}: the check must FAIL: {'caught' if not ok else 'NOT caught'}")
        return 0 if not ok else 3
    return 0 if ok else 1


if __name__ == "__main__":
    if POS and POS[0] == "arc":
        sys.exit(arc())
    if POS and POS[0] == "stokes":
        sys.exit(stokes())
    if POS and POS[0] == "scan":
        th = float(OPTS.get("theta", "2.6"))
        for r in [float(x) for x in OPTS["rhos"].split(",")]:
            print(f"M = {NI.M}: rho = {r}, theta_t = {th}: d = {dist(r, th):.3e}", flush=True)
        sys.exit(0)
    print(f"M = {NI.M}, centre {NI.BN.CENTRES[NI.M]}, theta_A = {THETA_A:.4f}" + (f"   [MUTATION {MUT}]" if MUT else ""))
    d_small = dist(0.03, 2.6)
    print(f"  no branch point inside at rho = 0.03: d = {d_small:.3e} (< {D_ON:g}): {d_small < D_ON}")
    res = locate()
    if res is None:
        print("  no branch point found with |z| < 0.2 and arg z in (theta_A, 2.6]")
        ok = False
    else:
        rho_s, arg_s = res
        print(f"  z* ~ {rho_s:.4f} e^({arg_s:.4f} i)   (bisection to 2^-14 of the range; d jumps from < {D_ON:g} to > {D_ON:g})")
        ok = True
        if NI.M == 1:
            ok = abs(rho_s - KNOWN[0]) < 0.02 * KNOWN[0] and abs(arg_s - KNOWN[1]) < 0.02 * KNOWN[1]
            print(f"  planted check: M = 1's z* = {KNOWN[0]} e^({KNOWN[1]} i) within 2 %: {ok}")
    ok = ok and d_small < D_ON
    print(f"checks: {'PASS' if ok else 'FAIL'}")
    if MUT:
        print(f"MUTATION {MUT}: the check must FAIL: {'caught' if not ok else 'NOT caught'}")
        sys.exit(0 if not ok else 3)
    sys.exit(0 if ok else 1)
