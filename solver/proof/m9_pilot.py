#!/usr/bin/env python3
"""Planning tools for a point certificate at M = 9 harmonics (#360). Nothing here is rigorous.

1. probe: where y+ is singular beside the certificate's path (proof/A_lemmas_M.md sections 5 and 9). y+ comes from the
   formal series at |u| = 1/r0^2 on the start ray, integrated in double precision (DOP853) along the ray and along arcs
   |u| = const to the real axis (lemma6b1_estimate_M.py's right-hand side). At points of the annulus: Taylor
   coefficients by Picard iteration (lemma6b1_estimate_M.root_test's way), the root test for the distance to the
   nearest singularity, and the ratio method (C. Domb, M. F. Sykes, Proc. R. Soc. A 240 (1957) 214) for where it is.
2. chart: the centre record certify_M2.py chart reads (p^, the tilt C) from a record of m7_zero_mp.py. A run record
   keeps Dg to 20 digits, which at M = 9 leaves C wrong in the fourth: enough to plan with, not for a certificate,
   whose centre record is m7_zero_mp.py check --out (60 digits).

    python3 m9_pilot.py probe --M=9 --p=A,wf,B3,C3,...,B9,C9 --out=f.json
    python3 m9_pilot.py control [--mutate=sign]     M = 1: the branch point that the ratio method finds must be one:
                                                    y must not come back after a loop around it (integrated with
                                                    lemma6b1_estimate.py's own right-hand side). The loop around
                                                    proof/A_certify.md 12.1's u* = 9.6746 e^{-2.2043 i} is reported.
                                                    --mutate=sign flips a sign in the Taylor recursion's equations
                                                    and must fail (exit 1)
    python3 m9_pilot.py chart --M=9 --rec=newton.json --out=centre.json [--p=...]

probe and control need scipy.
"""
import json
import os
import sys
import time

import mpmath
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from flint import acb, arb, acb_series, ctx  # noqa: E402

K_MAX = 80                                     # Taylor order of the singularity estimates
BITS = 192
LOOP_R = 0.05


def cis(t):
    """exp(i t), by mpmath: the same bits on every platform (check_la_sites.py)"""
    return complex(mpmath.expj(float(t)))


U_NOTE = 9.6746 * cis(-2.2043)                 # the M = 1 branch point as proof/A_certify.md 12.1 gives it


def opts_of(argv):
    return {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else True) for a in argv if a.startswith("--")}


def taylor(M, c, y, w, n, mutate=None):
    """the Taylor coefficients of y at c, to order n: one list of complex per component"""
    import lemma6_usys_M as UM
    ctx.prec = BITS
    ctx.cap = n + 1
    zs = 1 / acb_series([acb(c.real, c.imag), 1], prec=n + 1)
    zero = acb_series([0], prec=n + 1)
    Y0 = [acb(v.real, v.imag) for v in y]
    Ys = [acb_series([v], prec=n + 1) for v in Y0]
    wa = acb(w.real, w.imag)
    for _ in range(n):
        Fs = UM.rhs_gen_M(M, Ys, zs, wa, zero, mutate=mutate)
        Ys = [acb_series([Y0[i]], prec=n + 1) + Fs[i].integral() for i in range(len(Y0))]
    out = []
    for s in Ys:
        cs = s.coeffs()
        out.append([complex(cs[k].mid()) if k < len(cs) else 0j for k in range(n + 1)])
    return out


def singularity(M, c, y, w, mutate=None):
    """(distance by the root test at k = K_MAX - 20 .. K_MAX, position by the ratio method at the same k's)"""
    cs = taylor(M, c, y, w, K_MAX, mutate)
    ks = list(range(K_MAX - 20, K_MAX + 1, 5))
    dist = [float(1 / mpmath.root(max(abs(s[k]) for s in cs), k)) for k in ks]
    lead = max(range(len(cs)), key=lambda i: abs(cs[i][K_MAX - 1]))
    s = cs[lead]

    def ratio(k):
        return s[k] / s[k - 1]                 # = a (1 - (1 + alpha) / k + ...), a = 1 / (position - c)
    pos = [c + 1 / (k * ratio(k) - (k - 1) * ratio(k - 1)) for k in ks]
    return dist, pos


def y_plus(M, pstr, rho0, arg):
    """y+ on the ray arg u = arg from |u| = rho0 (the series) inward, and a function giving the arc |u| = rho from it"""
    import fixed_point_M as FPM
    import lemma6b1_estimate_M as EM
    ctx.prec = 256
    FPM.ZEROS[M] = list(pstr)
    sa, N, P, Q, C, _ = FPM.setup_M([acb(arb(v)) for v in pstr], M, f"{float(1 / mpmath.sqrt(rho0)):.10f}")
    e = cis(arg)
    z0 = 1 / acb(rho0 * e.real, rho0 * e.imag)
    w = sa.w
    y = [P[m](z0) for m in sa.odd]
    y += [Q[m](z0) - (1 + acb(0, 1) * m * w) * P[m](z0) for m in sa.odd]
    y += [EM.KAP * (C[n](z0) - (1 if n == 0 else 0)) for n in sa.even]
    y0 = np.array([complex(v.mid()) for v in y])
    wc = complex(w.mid())
    ray = EM.integrate(lambda t: (t * e, e), y0, rho0, 8.0, M, wc)

    arcs = {}

    def arc(rho):
        if rho not in arcs:
            arcs[rho] = EM.integrate(lambda s, r=rho: (r * cis(s), 1j * r * cis(s)), EM.val(ray, rho),
                                     arg, 0.0, M, wc)
        return arcs[rho]

    def at(rho, t):
        return None if t - arc(rho).t[-1] > 1e-12 else EM.val(arc(rho), t)

    def reached(rho):
        return float(arc(rho).t[-1])
    return at, reached, wc, ray


def probe(o):
    M = int(o["M"])
    pstr = o["p"].split(",")
    assert len(pstr) == M + 1, "--p takes M + 1 values"
    arg = -5 * np.pi / 8                       # u = xi^-2 on the certificate's start ray arg xi = 5 pi / 16
    t00 = time.time()
    rho0 = 1 / (0.049 * 0.049)
    at, reached, w, ray = y_plus(M, pstr, rho0, arg)
    out = {"M": M, "p": pstr, "rho0": rho0, "arg": arg, "K": K_MAX, "bits": BITS, "ray_ok": bool(ray.success),
           "ray_to": float(ray.t[-1]), "arcs": [], "points": []}
    print(f"M = {M}: ray arg u = -5 pi / 8 from |u| = {rho0:.1f} reached |u| = {ray.t[-1]:.1f}", flush=True)
    for r_xi in (0.09, 0.10, 0.11, 0.115, 0.12, 0.13, 0.15):
        rho = r_xi ** -2
        end = reached(rho)
        out["arcs"].append({"rho_xi": r_xi, "abs_u": rho, "arg_reached": end})
        print(f"arc |xi| = {r_xi} (|u| = {rho:.1f}): arg u reached {end:+.4f} (0 is the real axis)", flush=True)
        for t in (arg, -3 * np.pi / 8, -np.pi / 4, -np.pi / 8, -np.pi / 16, -np.pi / 32, 0.0):
            y = at(rho, t)
            if y is None:
                continue
            c = complex(rho * cis(t))
            dist, pos = singularity(M, c, y, w)
            out["points"].append({"rho_xi": r_xi, "abs_u": rho, "arg": t, "max_y": max(abs(complex(v)) for v in y),
                                  "dist": dist, "pos": [[p.real, p.imag] for p in pos]})
            p = pos[-1]
            print(f"   arg {t:+.3f}: max|y| {max(abs(complex(v)) for v in y):.2e}; distance {dist[-1]:6.2f} ({dist[0]:6.2f} at k-20); "
                  f"at |u| = {abs(p):6.2f}, arg {float(mpmath.arg(p)):+.3f} (|xi| = {float(1 / mpmath.sqrt(abs(p))):.4f}); "
                  f"k-20 gives |u| = {abs(pos[0]):6.2f}, arg {float(mpmath.arg(pos[0])):+.3f}", flush=True)
    out["sec"] = time.time() - t00
    with open(o["out"], "w") as fh:
        json.dump(out, fh, indent=1)
    print(f"[{out['sec']:.0f} s] -> {o['out']}")
    return 0


def loop_miss(us):
    """|y(after) - y(before)| / |y| for a loop of radius LOOP_R around us, at M = 1"""
    import lemma6b1_estimate as E
    th = float(mpmath.arg(us))
    e = cis(th)
    sr = E.integrate(E.ray, E.start(260), 260, 5)
    y = E.val(E.integrate(E.arc(10.6), E.val(sr, 10.6), -3 * np.pi / 4, th), th)
    r1 = abs(us) + LOOP_R
    y1 = E.val(E.integrate(lambda t: (t * e, e), y, 10.6, r1), r1)
    s = E.integrate(lambda t: (us + LOOP_R * e * cis(t), 1j * LOOP_R * e * cis(t)), y1, 0.0, 2 * np.pi)
    return max(abs(complex(v)) for v in E.val(s, 2 * np.pi) - y1) / max(abs(complex(v)) for v in y1)


def control(o):
    mutate = o.get("mutate")
    if mutate not in (None, "sign"):
        raise SystemExit("--mutate=sign only")
    import fixed_point_M as FPM
    at, reached, w, _ = y_plus(1, FPM.ZEROS[1], 262.0, -3 * np.pi / 4)
    t = float(mpmath.arg(U_NOTE))
    found = []
    for rho in (12.0, 14.0):
        y = at(rho, t)
        c = complex(rho * cis(t))
        dist, pos = singularity(1, c, y, w, mutate)
        found.append(pos[-1])
        print(f"c = {rho} e^({t:+.4f} i): distance {dist[-1]:.3f}; position |u| = {abs(pos[-1]):.4f}, "
              f"arg {float(mpmath.arg(pos[-1])):+.4f}")
    spread = abs(found[0] - found[1])
    miss, note = loop_miss(found[0]), loop_miss(U_NOTE)
    bad = not (spread < 0.05 and miss > 0.1)
    print(f"the two centres differ by {spread:.1e} (limit 0.05); loop around the point found: miss {miss:.2e} "
          f"(a branch point needs > 0.1)")
    print(f"loop around A_certify.md 12.1's u*: miss {note:.2e}")
    print("control " + ("FAIL" if bad else "PASS") + (f" [mutated: {mutate}]" if mutate else ""))
    return 1 if bad else 0


def chart(o):
    import certify_M as CM
    M = int(o["M"])
    with open(o["rec"]) as fh:
        d = json.load(fh)
    r = d["history"][-1]
    ctx.prec = CM.KPREC
    Dg = [[arb(arb(x).mid()) for x in row] for row in r["Dg"]]
    C = CM.tilt_from(Dg, M)
    pstr = o["p"].split(",") if "p" in o else r["p_out"]
    out = {"M": M, "path": d["path"], "p_out": pstr, "p_in": pstr, "C": [[x.str(60) for x in row] for row in C],
           "from": os.path.basename(o["rec"]), "note": "centre and tilt for certify_M2.py chart (numerics)"}
    with open(o["out"], "w") as fh:
        json.dump(out, fh, indent=1)
    print(f"centre record M = {M}: tilt from {o['rec']} -> {o['out']}")
    return 0


def main():
    argv = sys.argv[1:]
    if not argv or argv[0] not in ("probe", "control", "chart"):
        print(__doc__)
        return 2
    return {"probe": probe, "control": control, "chart": chart}[argv[0]](opts_of(argv))


if __name__ == "__main__":
    sys.exit(main())
