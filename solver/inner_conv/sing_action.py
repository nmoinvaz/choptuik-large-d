#!/usr/bin/env python3
"""sing_action.py: the singular point next to the center of a D = infinity state, and the action to it (#1326).

    sing_action.py table N:STATE:SEED... [--top=300] [--orders=..] [--prec=1500] [--F=6] [--work=DIR] [--out=CSV] [--lnk=CSV]
        rows of data/sing_action.csv; SEED is a guess of Y.  ln_K is the column ln_K_0 of --lnk (data/sqrtlaw_table.csv, or
        data/ladder_arms_zero.csv of notes/ARMS_APART.md with its terms in omega), ln_rest = ln_K - ln omega - size_added
    sing_action.py g N:STATE:SEED... [--top=300] [--work=DIR] [--out=CSV]
        g = omega^2 (C^2 - C0^2) eta on the real line at eta = 1 + S/S0: data/sing_action_g.csv.  k = g eta/C0^2 is
        (omega eta)^2 times the relative correction; +- is half the range over 3 Pade orders and F = 6 against F = 3
    sing_action.py held LABEL:STATE:SEED... [--out=CSV]
        the action from only 90, 100 and 110 terms, at F = 6, 3 and 12: data/sing_action_held.csv.  For states whose
        series is noise from about term 125, such as one solved at a held shape
    sing_action.py check [--mutate=coef|scale|map]
        planted series with a known answer; exit 1 on a miss

u = S/(S + F S0); another F is a check on the point.  Y_dev is the median distance of the orders' roots from Y,
size_spread half the range over the Pade orders.

The singular points are at S/S0 + 1 = Y/omega and its conjugate.  The Taylor series of C^2 itself in u = S/(S + 6 S0)
is formed (per angle exp of the integral of q, then the mean).  Y is the median over orders of the roots of
second-order differential approximants (Guttmann and Joyce, J. Phys. A 5, L81, 1972; Fisher and Au-Yang, J. Phys. A 12,
1677, 1979).  The action is the path integral of sqrtlaw.py's size_added with C^2 taken to Y itself: Pade approximants
of the series after a conformal map of the disk onto the plane cut along the two rays through the singular points (the
use of such maps: Costin and Dunne, Commun. Math. Phys. 392, 863, 2022).  Nothing is extrapolated.

size_center is the part of size_added from C^2 - C0^2, the rest being closed forms.

A float64 state has too few digits for the terms used here: give it a solved text state.
"""

import csv
import math
import os
import sys
import tempfile

import numpy as np
from flint import acb, acb_poly, arb, arb_mat, arb_series, ctx, fmpz

import ladder_law_source as src

OPT = src.law.OPT
HERE = os.path.dirname(os.path.abspath(__file__))
ETA = (0.5, 0.35, 0.25, 0.18, 0.14, 0.11, 0.09)
F, PREC, THETA = float(OPT.get("F", 6)), int(OPT.get("prec", 1500)), 256
ORDERS = (15, 18, 20, 22, 25, 30, 35, *range(40, 151, 5))
if "orders" in OPT:
    ORDERS = tuple(map(int, OPT["orders"].split(",")))
PADE = (30, 35, 40, 45, 50, 60, 70)


def harmonics(path, top):
    """Taylor coefficients in u of the odd harmonics, in full precision"""
    src.F = F
    _, k, w, S0, B = src.powers(path, top=8)
    ctx.prec = PREC
    t = open(path).read().split()
    M, J, a = int(t[0]), int(t[1]), arb(t[2])
    K, n = (M + 1) // 2, min(J - 45, top)
    r = arb(2 * F * S0 / w**2) / a
    fac = [arb(fmpz.fac_ui(j)) for j in range(J + 1)]
    ctx.cap = J + 1
    H = acb_poly([(1 - r) ** d / fac[d] for d in range(J + 1)])
    U = []
    for i in range(K):
        Y = [acb(arb(t[4 + 4 * K * j + 2 * i]), arb(t[5 + 4 * K * j + 2 * i])).mid() for j in range(J + 1)]
        P = acb_poly([0] + [Y[j] * r**j / fac[j - 1] for j in range(1, J + 1)]) * H
        U.append([Y[0]] + [(P[m] * fac[m - 1]).mid() for m in range(1, n + 1)])
    return U, float(w), float(S0), float(B)


def series(path, top):
    """Taylor coefficients in u of C^2"""
    U, w, S0, B = harmonics(path, top)
    n, K = len(U[0]) - 1, len(U)
    ctx.prec, ctx.cap = PREC, n + 1
    A = arb_mat([[U[i][m].real.mid() for i in range(K)] + [U[i][m].imag.mid() for i in range(K)] for m in range(n + 1)])
    th = [arb(j) / THETA for j in range(THETA)]  # half a period in units of pi: every harmonic is odd
    T = arb_mat(
        [[(2 * (t * (2 * i + 1)).cos_pi()).mid() for t in th] for i in range(K)]
        + [[(-2 * (t * (2 * i + 1)).sin_pi()).mid() for t in th] for i in range(K)]
    )
    V = A * T
    wt = arb_series([arb(F * S0) * (m + 1) / arb(w) ** 2 / 2 for m in range(n)])
    total = [arb(0)] * (n + 1)
    for j in range(THETA):
        y = arb_series([V[m, j].mid() for m in range(n + 1)])
        f = arb_series([c.mid() for c in (y * y).coeffs()]) * wt
        c = arb_series([c.mid() for c in f.coeffs()]).integral().exp().coeffs()
        total = [(s + v).mid() for s, v in zip(total, c + [arb(0)] * (n + 1 - len(c)))]
    mean = arb_series([(s / THETA).mid() for s in total])
    return [c.mid() for c in (mean * mean).coeffs()], w, S0, B


def approximant(c, d):
    """P2 of P2 f'' + P1 f' + P0 f = R with all degrees d, from the first 4 d + 5 coefficients"""
    ff = lambda k, j: 1 if j == 0 else (k if j == 1 else k * (k - 1))
    A, b, n = [], [], 4 * d + 3
    for m in range(n):
        row = []
        for j, lo in ((2, 1), (1, 0), (0, 0)):
            row += [ff(m - p + j, j) * c[m - p + j] if p <= m else arb(0) for p in range(lo, d + 1)]
        row += [arb(-1) if m == p else arb(0) for p in range(d + 1)]
        A.append(row[:n])
        b.append([-ff(m + 2, 2) * c[m + 2]])
    x = arb_mat(A).solve(arb_mat(b), algorithm="approx")
    return [arb(1)] + [x[p, 0].mid() for p in range(d)]


def root(P, z):
    """Newton from z; nan when it does not settle"""
    z = acb(z.real, z.imag)
    for _ in range(60):
        v, dv = acb(0), acb(0)
        for a in reversed(P):
            dv = (dv * z + v).mid()
            v = (v * z + a).mid()
        step = (v / dv).mid()
        z = (z - step).mid()
        if abs(complex(step)) < 1e-14:
            return complex(z)
    return complex("nan")


def point(c, w, seed, orders=ORDERS):
    """Y and the median distance from it of the roots of the orders from 40 that the series allows (for a short series
    its five highest); only roots within 1 of the seed count"""
    ctx.prec = PREC
    u0 = (seed / w - 1) / (F + seed / w - 1)
    got = []
    able = [d for d in orders if 4 * d + 5 <= len(c)]
    high = [d for d in able if d >= 40]
    for d in high if len(high) >= 3 else able[-5:]:
        u = root(approximant(c, d), u0)
        got.append((F * u / (1 - u) + 1) * w)
    v = np.array([y for y in got if abs(y - seed) < 1.0])
    if len(v) < 3:
        return None, float("nan")
    Y = complex(np.median(v.real), np.median(v.imag))
    return Y, float(np.median(abs(v - Y)))


def cut_map(u, mutate=False):
    """u = k z (1 - z)^(-2a) (1 + z)^(2a - 2) with the tip z0 of the unit circle on u"""
    a = abs(math.atan2(u.imag, u.real)) / math.pi
    z0 = [z for z in np.roots([1, 2 * (2 * a - 1), 1]) if z.imag >= 0][0]
    shape = lambda z: z * (1 - z) ** (-2 * a) * (1 + z) ** (2 * a - 2)
    return a, z0, abs(u) / abs(shape(z0)), shape


def composed(c, a, k, mutate=False):
    """the series in z"""
    ctx.prec, ctx.cap = PREC, len(c)
    z, A = arb_series([0, 1]), arb(a)
    u = z * arb(k) * ((1 - z).log() * (-2 * A) + (1 + z).log() * (2 * A - (1 if mutate else 2))).exp()
    u = arb_series([0] + [x.mid() for x in u.coeffs()[1:]])
    P = arb_series([c[-1]])
    for j in range(len(c) - 2, -1, -1):
        P = P * u + c[j]
    return [x.mid() for x in P.coeffs()]


def pade(c, L):
    ctx.prec = PREC
    A = arb_mat([[c[m - j] for j in range(1, L + 1)] for m in range(L + 1, 2 * L + 1)])
    q = A.solve(arb_mat([[-c[m]] for m in range(L + 1, 2 * L + 1)]), algorithm="approx")
    q = [arb(1)] + [q[j, 0].mid() for j in range(L)]
    p = [sum((q[j] * c[m - j] for j in range(m + 1)), arb(0)).mid() for m in range(L + 1)]
    P, Q = acb_poly(p), acb_poly(q)
    return lambda z: complex(P(acb(z.real, z.imag)) / Q(acb(z.real, z.imag)))


def action(c, w, S0, B, Y, N=2001):
    """size_added at Y: the median over the Pade orders, half their range, and the median part from C^2 - C0^2"""
    us = (Y / w - 1) / (F + Y / w - 1)
    a, z0, k, shape = cut_map(us)
    cz = composed(c, a, k)
    t = np.linspace(0, 1, N)
    z = (1 - (1 - t) ** 2) * z0
    u = k * shape(z)
    S = F * S0 * u / (1 - u)
    y = np.linspace(0, 1, 4001) ** 2 * (S[-1] + S0)
    h = np.r_[0, w * w * src.closed(y[1:], B) / (4 * (y[1:] - S0) ** 2)]
    center = np.trapezoid(h, y) + 1j * w * np.log(-S[-1] / S0)
    C0 = np.r_[1, src.closed(S[1:] + S0, B)]
    got = []
    for L in PADE:
        if 2 * L + 1 <= len(cz):
            C2 = pade(cz, L)
            g = np.zeros(N, complex)
            g[1:] = w * w * (np.array([C2(v) for v in z[1:]]) - C0[1:]) / (4 * S[1:] ** 2)
            g[0] = g[1]
            got.append(-np.trapezoid(g, S) - center)
    v = np.array([x.real for x in got])
    return float(np.median(v)), float(np.ptp(v) / 2), float(np.median(v) + center.real)


def cached(n, path, work):
    """series(path), kept in work"""
    cache = f"{work}/c2_{n}_{OPT.get('top', 300)}_{PREC}_{F:g}.txt"
    if os.path.exists(cache):
        t = open(cache).read().split()
        ctx.prec = PREC
        return ([arb(x).mid() for x in t[3:]], *map(float, t[:3]))
    c, w, S0, B = series(path, int(OPT.get("top", 300)))
    with open(cache, "w") as f:
        f.write("\n".join([repr(w), repr(S0), repr(B)] + [x.str(int(PREC * 0.29), radius=False) for x in c]) + "\n")
    return c, w, S0, B


def save(path, head, rows):
    with open(path, "w", newline="") as f:
        csv.writer(f, lineterminator="\n").writerows([head.split(",")] + rows)


def gfun(items):
    global F
    work, out = OPT.get("work") or tempfile.mkdtemp(), []
    head = "solution,omega,S0,B,eta,g,g_spread,g_over_1meta2,k"
    for item in items:
        n, path, seed = item.split(":")
        got = []
        for F in (6.0, 3.0):
            c, w, S0, B = cached(int(n), path, work)
            us = (complex(seed) / w - 1) / (F + complex(seed) / w - 1)
            a, z0, k, shape = cut_map(us)
            cz = composed(c, a, k)

            def S_of(z):
                u = k * shape(complex(z))
                return F * S0 * u / (1 - u)

            zs = -np.linspace(0, 0.995, 4000)[1:]
            ss = np.array([S_of(v) for v in zs]).real
            zz = [float(np.interp(e - 1, ss[::-1] / S0, zs[::-1])) for e in ETA]
            for _ in range(3):  # secant steps for z at each eta
                slope = [(S_of(z + 1e-7) - S_of(z - 1e-7)).real / (2e-7 * S0) for z in zz]
                zz = [z - (S_of(z).real / S0 - e + 1) / d for z, e, d in zip(zz, ETA, slope)]
            for L in [L for L in PADE if 2 * L + 1 <= len(cz)][-3:]:
                C2 = pade(cz, L)
                got.append([(w * w * (C2(complex(z)) - src.closed(S_of(z) + S0, B))).real * e for z, e in zip(zz, ETA)])
        mid, half = np.median(got, 0), np.ptp(got, 0) / 2
        for e, g, h in zip(ETA, mid, half):
            C0 = complex(src.closed(e * S0, B)).real
            vals = [f"{g:.4f}", f"{h:.4f}", f"{g / (1 - e) ** 2:.4f}", f"{g * e / C0:.4f}"]
            out.append([n, f"{w:.6f}", f"{S0:.6f}", f"{B:.6f}", f"{e:g}"] + vals)
            print(*out[-1], flush=True)
        save(OPT.get("out") or f"{HERE}/data/sing_action_g.csv", head, out)


def table(items):
    with open(OPT.get("lnk") or f"{HERE}/data/sqrtlaw_table.csv") as f:
        K = {int(r["solution"]): float(r["ln_K_0"]) for r in csv.DictReader(f)}
    head = "solution,omega,state,terms,Y_re,Y_im,Y_dev,size_added,size_spread,size_center,ln_K,ln_rest"
    path_out, rows = OPT.get("out") or f"{HERE}/data/sing_action.csv", {}
    if os.path.exists(path_out):
        with open(path_out) as f:
            got = list(csv.reader(f))
        if got[0] == head.split(","):
            rows = {int(r[0]): r for r in got[1:]}
    work = OPT.get("work") or tempfile.mkdtemp()
    for item in items:
        n, path, seed = item.split(":")
        n = int(n)
        c, w, S0, B = cached(n, path, work)
        Y, dev = point(c, w, complex(seed))
        if Y is None:
            print(f"n={n}: fewer than 3 orders find a point within 1 of {seed}", flush=True)
            continue
        size, spread, part = action(c, w, S0, B, Y)
        lnK = K.get(n)
        row = [n, f"{w:.6f}", os.path.basename(path), len(c), f"{Y.real:.4f}", f"{Y.imag:.4f}", f"{dev:.4f}"]
        row += [f"{size:.4f}", f"{spread:.4f}", f"{part:.4f}"]
        row += [f"{lnK:.4f}", f"{lnK - math.log(w) - size:.4f}"] if lnK else ["", ""]
        print(*row, flush=True)
        rows[n] = row
        save(path_out, head, [rows[k] for k in sorted(rows)])


def held(items):
    global F
    head = "label,state,omega,B,terms,F,Y_re,Y_im,Y_dev,size_added,size_spread"
    out = []
    for item in items:
        label, path, seed = item.split(":")
        for top in (90, 100, 110):
            for F in (6.0, 3.0, 12.0):
                c, w, S0, B = series(path, top)
                Y, dev = point(c, w, complex(seed))
                row = [label, os.path.basename(path), f"{w:.6f}", f"{B:.6f}", top, f"{F:g}"]
                if Y is None:
                    row += [""] * 5
                else:
                    size, spread, _ = action(c, w, S0, B, Y)
                    row += [f"{Y.real:.4f}", f"{Y.imag:.4f}", f"{dev:.4f}", f"{size:.4f}", f"{spread:.4f}"]
                print(*row, flush=True)
                out.append(row)
                save(OPT.get("out") or f"{HERE}/data/sing_action_held.csv", head, out)


def check():
    """f = (1 + u) ((1 - u/u1) (1 - u/conj u1))^(-1/2) + 1/(2 - u), singular first at u1 and its conjugate"""
    mutate = OPT.get("mutate", "")
    u1 = complex(-0.22, 0.09)
    ctx.prec, ctx.cap = PREC, 201
    x, re, im = arb_series([0, 1]), arb(u1.real), arb(u1.imag)
    r2 = re * re + im * im
    f = (1 + x) * (1 - x * (2 * re / r2) + x * x / r2).rsqrt() + 1 / (2 - x)
    c = [v.mid() for v in f.coeffs()]
    if mutate == "coef":
        c[60] = (c[60] * (1 + arb("1e-6"))).mid()
    if mutate == "scale":  # moves every singular point by 1 part in 1e4
        c = [(v * (1 + arb("1e-4")) ** m).mid() for m, v in enumerate(c)]
    u = [root(approximant(c, d), u1 * 1.05) for d in (30, 35, 40)]
    miss = max(abs(y - u1) for y in u)
    a, z0, k, shape = cut_map(u1)
    z = 0.95 * z0
    at = k * shape(z)
    exact = (1 + at) / np.sqrt(1 - at * 2 * u1.real / abs(u1) ** 2 + at**2 / abs(u1) ** 2) + 1 / (2 - at)
    value = abs(pade(composed(c, a, k, mutate == "map"), 60)(z) - exact) / abs(exact)
    ok = miss < 1e-8 and value < 1e-8  # nan must fail
    print(f"point missed by {miss:.1e}, value at 0.95 of the way missed by {value:.1e}: {'ok' if ok else 'FAIL'}")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    v = [a for a in sys.argv[1:] if not a.startswith("--")]
    if v[0] == "check":
        check()
    elif v[0] == "table":
        table(v[1:])
    elif v[0] == "g":
        gfun(v[1:])
    elif v[0] == "held":
        held(v[1:])
    else:
        sys.exit(__doc__)
