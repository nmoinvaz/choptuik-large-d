#!/usr/bin/env python3
"""Referee's own computation of the smooth members and of every printed number that rests on them (paper/echofree).

Method, chosen without reading the repository's programs.  With v = (1+w)^2, s = 1/v and F = (1+w)(1-psi) the paper's
(2.3) is -2 s F' = F + 2N(F-1)/(1-s+kappa(1-sF)^2), regular at the centre s = 0.  F is stepped by Taylor series
(python-flint, 200 bits) to w0 and compared there with the analytic curve through the cone, psi = sum a_j w^j from (3.1).
At D = infinity the limit equation 2 F_g = F/g + lam (F-1) g/(F^2-g), g = 1-1/zeta, lam = n k^2 is continued through the
upper half plane from zeta = 0+ to zeta < 0, and a member is a zero of Im F there.

  python3 solver/newmath/paper_review_members.py            all, exit 0 when every printed digit is right
  python3 solver/newmath/paper_review_members.py --mutate kappa   wrong kappa: must exit 1
"""
import argparse
import sys
from fractions import Fraction

from flint import acb, acb_mat, arb, arb_mat, ctx

ap = argparse.ArgumentParser()
ap.add_argument("--mutate", default="")
ap.add_argument("--scan", action="store_true", help="look for members missing from the table")
ap.add_argument("--D", type=int, nargs="*", help="dimensions of the scan")
args = ap.parse_args() if __name__ == "__main__" else ap.parse_args([])
ctx.prec = 300
P = 90
fails = []


def say(ok, text):
    print(("ok    " if ok else "FAIL  ") + text)
    if not ok:
        fails.append(text)


def mid(x):
    return arb(x.mid())


def dot(u, v):
    if not u:
        return arb(0)
    return (arb_mat(1, len(u), u) * arb_mat(len(v), 1, v))[0, 0]


def cdot(u, v):
    if not u:
        return acb(0)
    return (acb_mat(1, len(u), u) * acb_mat(len(v), 1, v))[0, 0]


def kap(n, N):
    k = 2 * N / n - 1
    return k if args.mutate != "kappa" else 2 * N / n


def centre(n, N, s1):
    """F(s1) of the solution regular at s = 0."""
    ka = kap(n, N)
    F = [n / (n + 1)]
    U = [arb(0)]
    V = [arb(1)]
    G = [1 + ka]
    for k in range(1, P + 1):
        U.append(F[k - 1])
        om = [1 - U[0]] + [-x for x in U[1:]]
        V.append(dot(om[: k + 1], om[k::-1]))
        G.append(ka * V[k] - (1 if k == 1 else 0))
        # coefficient k of (1+2 s d/ds)F * G ... : sum F_i G_{k-i} + 2 sum i F_i G_{k-i} + 2N F_k = 0
        rhs = dot([(1 + 2 * i) * F[i] for i in range(k)], G[k:0:-1])
        F.append(mid(-rhs / (G[0] * (1 + 2 * k) + 2 * N)))
    r = arb("0.2") if n > 1.5 else arb("0.1")
    s = r.min(s1)
    val = arb(0)
    for c in reversed(F):
        val = val * s + c
    val = mid(val)
    # radius of the local series is at most the distance to s = 1 (cone)
    while s < s1:
        h = ((1 - s) / 5).min(s / 3).min(s1 - s)
        F = [val]
        U, V, G, D = [], [], [], []
        for k in range(0, P):
            U.append(s * F[k] + (F[k - 1] if k else 0))
            om = [1 - U[0]] + [-x for x in U[1:]]
            V.append(dot(om, om[::-1]))
            G.append(ka * V[k] + ((1 - s) if k == 0 else (-1 if k == 1 else 0)))
            D.append(2 * (s * G[k] + (G[k - 1] if k else 0)))
            H = dot(F, G[::-1]) + 2 * N * (F[k] - (1 if k == 0 else 0))
            rhs = -H - dot([(i + 1) * F[i + 1] for i in range(k)], D[k:0:-1])
            F.append(mid(rhs / ((k + 1) * D[0])))
        val = arb(0)
        for c in reversed(F):
            val = val * h + c
        val = mid(val)
        s = s + h if s + h < s1 else s1
        if (s1 - s).abs_upper() < 1e-50:
            break
    return val


def cone(n, N, w0, jm=220):
    ka = kap(n, N)
    a = [arb(0), N / (N - 1)]
    T = [arb(0), 1 + a[1]]
    s2 = [arb(0), arb(0)]
    for j in range(2, jm + 1):
        s2.append(dot(T[1:j], T[j - 1:0:-1]))
        # [T^2 psi']_j = (j+1)/3 [T^3]_{j+1} - [T^2]_j
        cub = dot(T[1:j], s2[j:1:-1]) * (j + 1) / 3 - s2[j]
        a.append(mid(((j - 1 - 2 * N) * a[j - 1] + ka * cub) / (2 * (N - j))))
        T.append(a[j])
    v = arb(0)
    for c in reversed(a):
        v = v * w0 + c
    tail = (abs(a[-1]) * w0 ** jm)
    return v, tail


W0 = arb("0.015")


SCAN = 24


def mismatch(n, N):
    n, N = arb(n), arb(N)
    w0 = W0
    ps, tail = cone(n, N, w0)
    while not tail < 1e-30:                       # the radius of the series falls as N comes near 1
        w0 = w0 / 2
        if w0 < 1e-5:
            raise ArithmeticError(f"series at the cone not converged: n = {n}, N = {N}, tail {tail}")
        ps, tail = cone(n, N, w0)
    psi = 1 - centre(n, N, 1 / (1 + w0) ** 2) / (1 + w0)
    return psi - ps


def root(n, lo, hi, f=mismatch, tol=1e-16):
    lo, hi = arb(lo), arb(hi)
    fl, fh = mid(f(n, lo)), mid(f(n, hi))
    if not (fl * fh < 0):
        return None
    for _ in range(200):
        # Illinois
        x = mid(hi - fh * (hi - lo) / (fh - fl))
        fx = mid(f(n, x))
        if fx * fh < 0:
            lo, fl = hi, fh
        else:
            fl = fl / 2
        hi, fh = x, fx
        if abs(hi - lo) < tol or abs(fx) < 1e-80:
            break
    return hi


def R_exact(n, l):
    """R_l at N = l as a fraction."""
    N = Fraction(l)
    ka = 2 * N / n - 1
    a = [Fraction(0), N / (N - 1)]
    for j in range(2, l + 1):
        T = [Fraction(0), 1 + a[1]] + a[2:]
        cub = sum(T[p] * T[r] * (j + 1 - p - r) * a[j + 1 - p - r] for p in range(1, j) for r in range(1, j + 1 - p)
                  if j + 1 - p - r <= j - 1)
        R = (j - 1 - 2 * N) * a[j - 1] + ka * cub
        if j == l:
            return R
        a.append(R / (2 * (N - j)))


if __name__ == "__main__":
    print("R_l in D = 4 and D = 5, exact")
    for l, want in ((2, "12"), (3, "405/2"), (4, "42560/9"), (5, "8859375/64")):
        r = R_exact(2, l)
        say(r == Fraction(want), f"D = 4  R_{l} = {r}, printed {want}")
    for l in range(2, 7):
        print(f"      D = 5  R_{l} at N = {l}: {R_exact(3, l)}")

    print("Table 2")
    T = {4: "1.500000 2.359225 3.299013 4.266022 5.245242 6.230958 / 0.333333 0.576132 0.696879 0.765590 0.809351 0.839511",
         7: "3.000000 3.824487 4.735219 5.681476 6.645667 7.620133 / 0.166667 0.346318 0.472041 0.559973 0.623815 0.671922",
         12: "5.500000 6.318566 7.222240 8.162174 9.121046 10.091085 / 0.090909 0.208681 0.307694 0.387418 0.451817 0.504513",
         22: "10.500000 11.316896 12.218152 13.155542 14.111982 15.079778 / 0.047619 0.116366 0.181546 0.239864 0.291382 0.336860"}
    for D, row in T.items():
        n = D - 2
        Ns, ks = (x.split() for x in row.split("/"))
        say(abs(float(Ns[0]) - (n + 1) / 2) < 1e-9 and abs(float(ks[0]) - 1 / (n + 1)) < 5.1e-7, f"D = {D} row 0")
        if D in (4, 12, 22):
            m0 = mismatch(n, Fraction(n + 1, 2).__float__())
            say(bool(abs(m0) < 1e-20), f"D = {D} row 0 is analytic: mismatch {float(m0):.1e}")
        for j in range(1, 6):
            g = float(Ns[j])
            r = root(n, g - 2e-3, g + 2e-3)
            if r is None:
                say(False, f"D = {D} row {j}: no sign change near {g}")
                continue
            k2 = 1 - arb(n) / (2 * r)
            say(f"{float(r):.6f}" == Ns[j] and f"{float(k2):.6f}" == ks[j],
                f"D = {D} row {j}: N = {r.str(16, radius=False)}  k^2 = {k2.str(12, radius=False)}, printed {Ns[j]} {ks[j]}")

    if args.scan:
        print("Scan for members between N = n/2 and row 5: sign changes of the mismatch inside each (l, l+1)")
        for D in args.D or (4, 5, 6, 7, 8, 12, 16, 22):
            n = D - 2
            found = []
            for l in range(n // 2, n // 2 + 7):
                g = [max(l, n / 2) + (l + 1 - max(l, n / 2)) * (i + 0.5) / SCAN for i in range(SCAN)]
                g = [x for x in g if x > 1.02]
                val = [float(mismatch(n, x)) for x in g]
                for x0, x1, f0, f1 in zip(g, g[1:], val, val[1:]):
                    if f0 * f1 < 0:
                        found.append(round(0.5 * (x0 + x1) - n / 2, 2))
            print(f"      D = {D}: k^2 N of the sign changes {found}")

    print()
    print(f"{len(fails)} failures")
    sys.exit(1 if fails else 0)
