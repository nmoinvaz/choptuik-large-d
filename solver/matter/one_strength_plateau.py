#!/usr/bin/env python3
"""one_strength_plateau.py table A.npz [B.npz] [--n=10]: the long stay after the last echo of a run of one_strength_jump.py
(#1331; notes/WHICH_SOLUTION.md).  Per decade of s: the center's drift dF0/dln s, the edge speed b, the peak of 1 - g, and for a
pair the growth of the difference of the two runs at equal s (not at equal step: a shift of the end time u* moves a run along
the solution at rate 1 and would hide the mode).
one_strength_plateau.py profile A.npz [--n=10] [--rc=VALUE]: on the stored fields of the stay, 1 - g against the flat
homogeneous collapse (phi = r ln(-T), a = (-T)^(1/(n+1))): 1 - g = (x/n)^2 exp(2 (F(1) - F(x))/rc), whose drift is rc = 1/sqrt(2(n+1)) in the
code's normalization of F (sqrt(2n) rc = sqrt(n/(n+1)), the solution of notes/NEW_MATH.md with f = 0).  Prints the largest difference.
one_strength_plateau.py selftest [--mutate=step]: a planted pair with drift rc and difference growing as s^-lam read at equal s
returns rc and lam; the pair is shifted in step, so reading it at equal step (--mutate=step) must fail (exit 1)."""
import sys

import numpy as np

import one_strength as OS

NO_ECHO = {0: 0.953462589245592, 1: 1.44458016380746, 2: 1.75412081704782, 3: 1.96829398773975}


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
    rc0 = 1 / np.sqrt(2 * (n + 1))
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


def profile(kw, A):
    n = int(kw.get("n", 10))
    X = np.load(A[1])
    G = OS.grid(80)
    rc = float(kw.get("rc", 1 / np.sqrt(2 * (n + 1))))
    tr = X["tr"]
    worst, rel = 0.0, 0.0
    print(f"{'step':>7} {'s':>9} {'max|g - g_pred|':>16} {'max |.|/(1-g)':>14}")
    for i, k in enumerate(X["dn"]):
        s = tr[k, 3]
        if not (1e-10 < s < 1e-5):
            continue
        F = X["dFh"][i] + X["dFl"][i]
        g = G.eval(F)[2]
        pred = (G.x / n) ** 2 * np.exp(2 * (F[-1] - F) / rc)
        d = np.abs((1 - g) - pred)
        m = (G.x > .2)
        worst = max(worst, d.max())
        rel = max(rel, (d[m] / (1 - g)[m]).max())
        print(f"{int(k):7d} {s:9.2e} {d.max():16.3e} {(d[m] / (1 - g)[m]).max():14.3e}")
    print(f"largest |g - g_pred| {worst:.3e}; largest relative to 1 - g for x > .2: {rel:.3e}; rc {rc:.6f}")
    return 0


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
