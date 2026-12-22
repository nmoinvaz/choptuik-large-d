#!/usr/bin/env python3
"""Review of proof/B3_scope.md 15 (#364): direct integration of the ORIGINAL projected M = 3 model in x (float64 Radau; resolves R only where |R| exceeds about 1e-8: the far points), against
the certified bounds and against the formal series of b8m3_review_direct.py.

The model is that of B8_constants.md 1.1 in b8m3_ref.py's scaled variables (p = e^(1/2) P, m = e^(1/2) M, b - 1 = beta/(n - 1)):
    x c' = [c beta];   e (x beta' + [beta beta] - (1 - e) h - e [beta h]) + (1 - e) beta = 0,  h = [PP] + [MM]
    e (x^2 P' - x [c P'] + x Om P - [[c beta] P] + [c P]) - [c (P + M)]/2 = 0
    e (x^2 M' + x [c M'] + x Om M + [[c beta] M] - [c M]) + [c (P + M)]/2 = 0
Start on the ray arg x = alpha at |x| = x0 from the K = 4 series (the fast modes die like (x0/x)^n, the slow ones are exact to
e^5); c(0) = c^K(0) is then carried by the equation (x c' = [c beta] fixes c up to c(0)).  Integrate out along the ray, then along
arcs |x| = r down in argument (the fast kernel decays along them, Lemma K.2).  R = Z - Z^K in the variables (V, S, beta, c).

    python3 b8m3_review_ode.py L [--kp=7] [--x0=0.01] [--rtol=1e-9] [--ctl=slow|start]
    --ctl=start  start with the fast components S, beta doubled: the integration must forget them (exit 0 expected);
                 --ctl=slow starts with V doubled: the remainder must blow up (exit 1)
exit 0 iff, at the points where the series remainder |R_V| exceeds 1e-8 (resolved by float64), the ODE remainder is below the bound and within 1% of the series one; elsewhere |ODE - series| < 20 rtol 100.
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
POS = [a for a in sys.argv[1:] if not a.startswith("--")]
sys.argv = [sys.argv[0]]
import mpmath as mp                       # noqa: E402
from scipy.integrate import solve_ivp     # noqa: E402
import b8m3_review_direct as D            # noqa: E402

REF = D.REF
O, E = D.O, D.E
CTL = OPTS.get("ctl", "")
mp.mp.dps = 30


def build(L, kp):
    P, Mm, be, c, mod, omg = D.series(kp)
    VF, SF, bF, cF, DF = D.reduced(P, Mm, be, c, kp)
    VT, ST, bT, cT, DT = D.reduced(P, Mm, be, c, D.K)
    return dict(P=P, M=Mm, be=be, c=c, VF=VF, SF=SF, bF=bF, cF=cF, VT=VT, ST=ST, bT=bT, cT=cT)


def conv_np(a, ka, b, kb, kout):
    out = np.zeros(len(kout), dtype=complex)
    for ia, u in enumerate(ka):
        for ib, w in enumerate(kb):
            s = u + w
            if s in kout:
                out[kout.index(s)] += a[ia] * b[ib]
    return out


def opmat(c):
    Cm = np.zeros((4, 4), dtype=complex)
    for i, mu in enumerate(O):
        for j, nu in enumerate(O):
            if mu - nu in E:
                Cm[i, j] = c[E.index(mu - nu)]
    return Cm


def make_rhs(ep, om):
    Om = np.diag([1j * m * om for m in O])

    def f(xv, y):
        P, M, be, c = y[0:4], y[4:8], y[8:13], y[13:18]
        Cm = opmat(c)
        cb = conv_np(c, E, be, E, E)
        Bb = opmat(cb)
        S2 = Cm @ (P + M)
        rp = -xv * Om @ P + Bb @ P - Cm @ P + S2 / (2 * ep)
        rm = -xv * Om @ M - Bb @ M + Cm @ M - S2 / (2 * ep)
        dP = np.linalg.solve(xv * xv * np.eye(4) - xv * Cm, rp)
        dM = np.linalg.solve(xv * xv * np.eye(4) + xv * Cm, rm)
        h = conv_np(P, O, P, O, E) + conv_np(M, O, M, O, E)
        bb = conv_np(be, E, be, E, E)
        bh = conv_np(be, E, h, E, E)
        dbe = (-bb + (1 - ep) * h + ep * bh) - (1 - ep) * be / ep
        return np.concatenate([dP, dM, dbe / xv, cb / xv])      # dP, dM are x-derivatives already; x beta', x c' are the right sides
    return f


def to_vec(ser_P, ser_M, ser_be, ser_c, ep, xv):
    ev = lambda p: complex(D.ev(p, ep, xv))
    return np.array([ev(ser_P[m]) for m in O] + [ev(ser_M[m]) for m in O] + [ev(ser_be[k]) for k in E] + [ev(ser_c[k]) for k in E])


def reduced_of(y, xv):
    """(V, S, beta, c) of a state vector"""
    P, M, be, c = y[0:4], y[4:8], y[8:13], y[13:18]
    S, Dl = P + M, P - M
    V = opmat(c) @ Dl / xv - S
    return V, S, be, c


def mulc(v, z):
    """multiply the packed complex vector v = (re, im) by the complex scalar z"""
    w = v[:18] + 1j * v[18:]
    w = w * z
    return np.concatenate([w.real, w.imag])


def main():
    L = float(POS[0])
    kp = int(OPTS.get("kp", "7"))
    x0 = float(OPTS.get("x0", "0.01"))
    rtol = float(OPTS.get("rtol", "1e-9"))
    rtol_abs = rtol * 100                              # |Z| up to ~100 at the far points
    n, ep = mp.exp(L), mp.exp(-L)
    epf, nf = float(ep), float(n)
    om = float(D.W0 * D.WF)
    S = build(L, kp)
    h = {r["L0"]: r for r in json.load(open(os.path.join(HERE, "b8m3_scan_K4_arc_zero.json")))["records"] if r.get("closes")}[L]["hyp"]
    alpha = float(D.ALPHA)
    # the K = 4 series for the start, in the solution's gauge (orders <= 4 are the light-cone ones)
    PT = {m: REF.trunc_e(S["P"][m], 4) for m in O}
    MT = {m: REF.trunc_e(S["M"][m], 4) for m in O}
    BT = {k: REF.trunc_e(S["be"][k], 4) for k in E}
    CT_ = {k: REF.trunc_e(S["c"][k], 4) for k in E}
    xs = x0 * complex(np.cos(alpha), np.sin(alpha))
    y0 = to_vec(PT, MT, BT, CT_, ep, mp.mpc(xs))
    if CTL == "start":
        y0[8:13] *= 2
        y0[0:8] = y0[0:8] * 1.0
    if CTL == "slow":
        y0[0:4] *= 2
        y0[4:8] *= 2
    fc = make_rhs(epf, om)
    c2r = lambda z: np.concatenate([z.real, z.imag])
    r2c = lambda v: v[:18] + 1j * v[18:]
    f = lambda xv, yr: c2r(fc(xv, r2c(yr)))              # real 36-vector wrapper (Radau has no complex domain)
    y0 = c2r(y0)
    rmax = float(n ** D.GAMMA)
    targets = []
    for r in (1.5, 10.0, 30.0, rmax):
        targets.append((r, alpha))
    arcs = [(rmax, 0.6), (rmax, 0.0), (10.0, 0.0), (1.5, 0.0)]
    # ray: x = s e^{i alpha}
    ea = complex(np.cos(alpha), np.sin(alpha))
    ray = solve_ivp(lambda s, y: mulc(f(s * ea, y), ea), (x0, rmax), y0, method="Radau", rtol=rtol, atol=1e-18,
                    t_eval=[t[0] for t in targets])
    if not ray.success:
        print("ray failed:", ray.message)
        return 2
    out = []
    ok = True
    worst = dict(V=0, S=0, b=0, c=0)

    def report(r, a, y):
        xv = r * complex(np.cos(a), np.sin(a))
        V, Sv, be, c = reduced_of(y[:18] + 1j * y[18:], xv)
        # series (kp) reduced remainder and the K = 4 series at the same point
        mx = mp.mpc(xv)
        RV = D.evv(S["VF"], ep, mx, O) - D.evv(S["VT"], ep, mx, O)
        RS = D.evv(S["SF"], ep, mx, O) - D.evv(S["ST"], ep, mx, O)
        Rc = D.evv(S["cF"], ep, mx, E) - D.evv(S["cT"], ep, mx, E)
        VT = np.array([complex(u) for u in D.evv(S["VT"], ep, mx, O)])
        ST = np.array([complex(u) for u in D.evv(S["ST"], ep, mx, O)])
        bT = np.array([complex(u) for u in D.evv(S["bT"], ep, mx, E)])
        cT = np.array([complex(u) for u in D.evv(S["cT"], ep, mx, E)])
        oV, oS, oc = V - VT, Sv - ST, c - cT
        ob = be - bT
        q = D.qop(ep, mx, D.mp.mpf(om), D.evv(S["VT"], ep, mx, O), D.evv(S["ST"], ep, mx, O),
                  D.evv(S["bT"], ep, mx, E), D.evv(S["cT"], ep, mx, E))
        qn = np.array([[complex(q[i, j]) for j in range(4)] for i in range(5)])
        obh = ob - qn @ oS
        rho, th = (1 + r) ** 2 / nf, r / (1 + r)
        l1 = lambda v: float(np.sum(np.abs(v)))
        ratio = dict(V=l1(oV) / (h["V"] * rho ** 5), S=l1(oS) / (h["S"] * th * rho ** 5), b=l1(obh) / (h["b"] * th * rho ** 5),
                     c=l1(oc) / (h["c"] * rho ** 5))
        # agreement of the ODE remainder with the series remainder (relative to the series remainder)
        sV, sc = np.array([complex(u) for u in RV]), np.array([complex(u) for u in Rc])
        agree = dict(V=l1(oV - sV), c=l1(oc - sc), RV=l1(sV), Rc=l1(sc))
        if agree["RV"] > 1e-8:        # the series remainder is resolved by the integration (|R_V| above 1e-8)
            for k in worst:
                worst[k] = max(worst[k], ratio[k])
            agree["res"] = max(agree["V"] / agree["RV"], agree["c"] / agree["Rc"])
        else:
            agree["res"] = 0.0
        print(f"|x| = {r:8.3f} arg = {a:.3f}: ratio to bound V {ratio['V']:.3e} S {ratio['S']:.3e} b^ {ratio['b']:.3e} c {ratio['c']:.3e};"
              f" |ODE - series|: V {agree['V']:.2e} c {agree['c']:.2e} (series R_V {agree['RV']:.2e}, R_c {agree['Rc']:.2e})", flush=True)
        out.append((r, a, ratio, agree))

    for (r, a), y in zip(targets, ray.y.T):
        report(r, a, y)
    # arcs: from the ray point of radius r, decreasing the argument; solve at t = alpha - target arg
    for (r, a) in arcs:
        if r in [t[0] for t in targets]:
            yr = ray.y[:, [t[0] for t in targets].index(r)]
        else:                                           # a radius not on the ray list: integrate the ray there first
            sol = solve_ivp(lambda s, y: mulc(f(s * ea, y), ea), (x0, r), y0, method="Radau", rtol=rtol, atol=1e-18)
            yr = sol.y[:, -1]
        # arc x = r e^{i (alpha - u)}, dx/du = -i x
        arc = solve_ivp(lambda u, y: mulc(f(r * np.exp(1j * (alpha - u)), y), (-1j) * r * np.exp(1j * (alpha - u))), (0, alpha - a), yr,
                        method="Radau", rtol=rtol, atol=1e-18)
        if not arc.success:
            print("arc failed", r, a, arc.message)
            return 2
        report(r, a, arc.y[:, -1])
    agree_bad = [o for o in out if (o[3]["res"] > 1e-2) or o[3]["V"] > 20 * rtol_abs or o[3]["c"] > 20 * rtol_abs]
    over = [k for k, v in worst.items() if v >= 1]
    print("largest ratios: " + ", ".join(f"{k} {v:.3e}" for k, v in worst.items()))
    print(f"points where |ODE - series| exceeds 20 x rtol x 100 ({20 * rtol_abs:.1e}), or 1% of the series remainder where that is "
          f"above 1e-8: {len(agree_bad)}")
    return 0 if not over and not agree_bad else 1


if __name__ == "__main__":
    sys.exit(main())
