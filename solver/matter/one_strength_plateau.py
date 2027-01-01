#!/usr/bin/env python3
"""one_strength_plateau.py table A.npz [B.npz] [--n=10]: the long stay after the last echo of a run of one_strength_jump.py
(#1331; notes/WHICH_SOLUTION.md).  Per decade of s: the center's drift dF0/dln s, the edge speed b, the peak of 1 - g, and for a
pair the growth of the difference of the two runs at equal s (not at equal step: a shift of the end time u* moves a run along
the solution at rate 1 and would hide the mode).
one_strength_plateau.py profile A.npz [--n=10] [--lo=1e-9 --hi=1e-6] [--nu=VALUE] [--bar=2e-3]: on the stored fields of the stay, F(x) - F(0)
and g(x) against the uniform collapse (a = |T|^(1/(n + 1)), phi = rc ln|T|, rc = sqrt(n/(n + 1))/nu) in the code's gauge, in closed form; exit 1
when a difference passes the bar.  --nu=VALUE replaces nu = sqrt(2 n), the factor between the files' phi (Ric = d phi d phi) and the code's.
one_strength_plateau.py selftest [--mutate=step]: a planted pair with drift rc and difference growing as s^-lam read at equal s
returns rc and lam; the pair is shifted in step, so reading it at equal step (--mutate=step) must fail (exit 1)."""
import sys

import numpy as np

import one_strength as OS

def cols(t):
    return np.log(t[:, 3]), t[:, 9] + t[:, 10], t[:, 5] + t[:, 6], t[:, 11]


def decades(ls, lo=-4, hi=-13):
    for d in range(lo, hi, -1):
        yield d, (ls < d * np.log(10)) & (ls > (d - 1) * np.log(10))


def aligned(la, va, lb, vb, sel):
    x = la[sel]
    return x, va[sel] - np.interp(-x, -lb, vb)


def growth(x, d):
    k = np.abs(d) > 0
    return -np.polyfit(x[k], np.log(np.abs(d[k])), 1)[0] if k.sum() > 10 else np.nan


def table(kw, A):
    n = int(kw.get("n", 10))
    ta = np.load(A[1])["tr"]
    la, fa, ba, oa = cols(ta)
    pair = len(A) > 2
    if pair:
        tb = np.load(A[2])["tr"]
        lb, fb, bb, ob = cols(tb)
    print(f"{'s from':>8} {'rc':>9} {'sqrt(2n) rc':>11} {'b':>9} {'1-g peak':>9}" + (f" {'lam f0':>7} {'lam b':>7} {'lam o':>7}" if pair else ""))
    out = []
    for d, sel in decades(la):
        if sel.sum() < 20:
            continue
        rc = np.polyfit(la[sel], fa[sel], 1)[0]
        row = [rc, np.sqrt(2 * n) * rc, ba[sel].mean(), oa[sel].mean()]
        s = f"{'1e%d' % d:>8} {rc:9.5f} {row[1]:11.5f} {row[2]:9.6f} {row[3]:9.6f}"
        if pair:
            lam = []
            for va, vb in ((fa, fb), (ba, bb), (oa, ob)):
                x, dd = aligned(la, va, lb, vb, sel)
                lam.append(growth(x, dd))
            row += lam
            s += " " + " ".join(f"{v:7.4f}" for v in lam)
        print(s)
        out.append((d, row))
    return out


def uniform(n, x, nu=None):
    """the uniform collapse in the code's gauge on the outgoing cone of center time T_c = -1: ds^2 = -dT^2 + a^2 dX^2 with
    a = |T|^p, p = 1/(n+1), conformal time eta = -|T|^(1-p)/(1-p); the cone is eta = eta_c + X and the edge is the ingoing ray
    through the center's singular point, X_a = -eta_c/2.  Returns F(x) - F(0) with phi = rc ln|T|, g = (grad r)^2 = 1 - p^2 r^2/T^2,
    and the edge speed b = -ds/dT_c.  rc = 1/sqrt(2 (n + 1)) is the files' sqrt(n/(n + 1)) in the code's phi (phi_files = nu phi_code,
    nu = sqrt(2 n))."""
    p = 1 / (n + 1)
    nu = np.sqrt(2 * n) if nu is None else nu
    rc = np.sqrt(n / (n + 1)) / nu
    eta_c = -1 / (1 - p)
    X = np.linspace(0, -eta_c / 2, 200001)
    T = ((1 - p) * (-eta_c - X)) ** (1 / (1 - p))
    r = T ** p * X
    xx = r / r[-1]
    F = rc * np.log(T)
    g = 1 - p * p * r * r / (T * T)
    return np.interp(x, xx, F) - F[0], np.interp(x, xx, g), r[-1]


def profile(kw, A):
    n = int(kw.get("n", 10))
    nu = float(kw["nu"]) if "nu" in kw else None
    X = np.load(A[1])
    tr = X["tr"]
    G = OS.grid(int(kw.get("J", 80)))
    lo, hi = float(kw.get("lo", 1e-9)), float(kw.get("hi", 1e-6))
    print(f"{'step':>7} {'s':>9} {'max|dF|':>10} {'at x':>6} {'max|dg|':>10} {'at x':>6} {'1-g edge':>9} {'1-g peak':>9} {'b - b_unif':>11}")
    worst = [0.0, 0.0]
    for i, k in enumerate(X["dn"]):
        j = int(np.searchsorted(tr[:, 0], k))
        s = tr[j, 3]
        if not lo < s < hi:
            continue
        F = X["dFh"][i] + X["dFl"][i]
        g = G.eval(F)[2]
        Fp, gp, bu = uniform(n, G.x, nu)
        dF, dg = np.abs((F - F[0]) - Fp), np.abs(g - gp)
        worst = [max(worst[0], dF.max()), max(worst[1], dg.max())]
        o = (1 - g)[G.x <= 1 / 1.05 + 1e-9]
        print(f"{int(k):7d} {s:9.2e} {dF.max():10.2e} {G.x[dF.argmax()]:6.3f} {dg.max():10.2e} {G.x[dg.argmax()]:6.3f} "
              f"{1 - g[-1]:9.5f} {o.max():9.5f} {tr[j, 5] + tr[j, 6] - bu:11.2e}")
    print(f"largest over the window: |F - F(0) - F_unif| {worst[0]:.2e}, |g - g_unif| {worst[1]:.2e}; b_unif {uniform(n, G.x)[2]:.8f}")
    return 0 if worst[0] < float(kw.get("bar", 2e-3)) and worst[1] < float(kw.get("bar", 2e-3)) else 1


def selftest(kw):
    rc, lam, sh = .2132, .9092, 2e-2
    ls = np.linspace(np.log(1e-4), np.log(1e-11), 40000)
    s = np.exp(ls)

    def mk(warp, mode):
        t = np.zeros((len(ls), 13))
        t[:, 3] = s ** (1 + warp)
        t[:, 9] = rc * np.log(t[:, 3])
        t[:, 5] = .5132 + mode * 1e-3 * t[:, 3] ** -lam
        t[:, 11] = .00787
        return t

    ta, tb = mk(0.0, 0), mk(sh, 1)
    tb[:, 0] = ta[:, 0] = np.arange(len(ls))
    la, fa, ba, oa = cols(ta)
    lb, fb, bb, ob = cols(tb)
    sel = (la < np.log(1e-5)) & (la > np.log(1e-9))
    if kw.get("mutate") == "step":
        d = ba[sel] - bb[sel]
        x = la[sel]
    else:
        x, d = aligned(la, ba, lb, bb, sel)
    got = growth(x, d)
    r = np.polyfit(la[sel], fa[sel], 1)[0]
    ok = abs(got / lam - 1) < 1e-3 and abs(r / rc - 1) < 1e-3
    print(f"planted rc {rc} lam {lam}: read rc {r:.5f} lam {got:.5f} {'PASS' if ok else 'FAIL'}")
    return 0 if ok else 1


def main(argv):
    kw, A = OS.args(argv)
    if A[0] == "table":
        table(kw, A)
        return 0
    if A[0] == "profile":
        return profile(kw, A)
    if A[0] == "selftest":
        return selftest(kw)
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
