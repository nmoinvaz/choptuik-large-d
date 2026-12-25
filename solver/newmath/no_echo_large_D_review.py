#!/usr/bin/env python3
"""no_echo_large_D_review.py [PART ...] [--mutate=sign|term|corner] [--csv=FILE]: a referee's checks of
notes/NO_ECHO_LARGE_D.md and notes/NEW_MATH.md, sharing no code with the author's scripts.

PART is algebra, members, bounds, phase, thm1 or thm2; all of them without a part. Exit 1 when a check fails.
  algebra  sympy: the plane equation from the field equations, then (1), (2), M, (T).
  members  smooth solutions from the Taylor series at the center alone: with z = c/x, chi = psi - 1 = g(t)/z,
           t = 1/z^2, a smooth member has g analytic past the cone t = 1, so it is a zero in N of a high
           Taylor coefficient of g taken at a point t0 whose nearest singularity would be the cone.
  bounds   |a_i| <= 4/d, |b| <= 34/d, |db/de| <= 30/d, |e| and |E| on the path of step 4, at kappa 0.01, 1, 100.
  phase    formula (4), and the count of step 6 at members found by the series method.
  thm1     Theorem 1: the identities of steps 1 and 4, the signs of part (c), and part (a) at N <= 1.
  thm2     the band of Theorem 2's step 2, its sums, and the late signs at D = 5, 13, 23, 34.
Numerical checks in mpmath or double precision, no enclosures.
The table of quoted numbers, from the repository root (about 3 minutes):
    python3 solver/newmath/no_echo_large_D_review.py --csv=solver/newmath/no_echo_large_D_review.csv
--mutate=sign flips the sign of the constant term of (1 + w) psi - w, term drops a3 from (2), corner takes
omega_t at the strip's bottom corner instead of the top one; each must fail."""
import csv
import os
import sys
from functools import lru_cache

import mpmath as mp
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp

HERE = os.path.dirname(os.path.abspath(__file__))
args = [a for a in sys.argv[1:] if not a.startswith("--")]
opts = dict((a[2:].split("=", 1) + ["1"])[:2] for a in sys.argv[1:] if a.startswith("--"))
MUT = opts.get("mutate")
BAD = 0
ROWS = []


def check(name, ok):
    global BAD
    BAD += not ok
    print(f"{name}: {'OK' if ok else 'FAIL'}", flush=True)


def row(part, case, quantity, value, bound=""):
    ROWS.append([part, case, quantity, value, bound])


# ---------------------------------------------------------------- algebra

def algebra():
    x, c, p, m, n, w, s, Q = sp.symbols("x c p m n w psi Q")
    zero = lambda e: sp.simplify(sp.together(e)) == 0
    q = ((x - c) * p**2 + (x + c) * m**2) / x
    dot = {x: x, c: c * q, p: c * (q * p - p + n / 2 * (p + m)) / (x - c), m: c * (-q * m + m - n / 2 * (p + m)) / (x + c)}
    D = lambda f: sum(sp.diff(f, v) * e for v, e in dot.items())
    b = ((c - x) * p - (c + x) * m) / (2 * x)
    W = c / x - 1
    psi = W * p / b
    check("first integral b is constant", zero(D(b)))
    Qf = 2 * n * b**2 / n
    N = n / (2 * (1 - Qf))
    ka = Qf / (1 - Qf)
    sg = -1 if MUT == "sign" else 1
    check("plane equation (S3)", zero((W * (W + 2) + ka * (W + psi)**2) * D(psi) - 2 * N * ((1 + W) * psi - sg * W) * D(W)))

    # the note's (1) in zeta, f
    ze, f, fz, lam = sp.symbols("zeta f f_zeta lam")
    K = Q / (1 - Q)
    nn = lam / Q
    NN = nn / (2 * (1 - Q))
    U = (1 + w)**2 / Q
    Z = 1 / (1 - U)
    psi_ = 1 - (1 + f) / (1 + w)
    dpsi = -fz * sp.diff(Z, w) / (1 + w) + (1 + f) / (1 + w)**2
    e0 = (w * (w + 2) + K * (w + psi_)**2) * dpsi - 2 * NN * ((1 + w) * psi_ - w)
    one = lambda zz: (((zz + K) / (1 + K)) * (1 + 2 * zz * f) + zz**2 * f**2) * (2 * zz * (zz - 1) * fz - 1 - f) - lam * (zz - 1)**2 * f
    ratio = sp.factor(sp.together(e0 / one(ze).subs(ze, Z)))
    check("(1) is the plane equation", not ratio.has(f) and not ratio.has(fz) and ratio != 0)

    # (2): change to h = f/p
    L, h, kk = sp.symbols("L h kappa")
    z = ze - 1
    La = 2 * L / (1 + kk)
    cc = (ze + kk) / (1 + kk)
    a1, a2, a3 = ze * (ze + kk) / (L * z**2), (ze + kk) / (L * z), ze / (L * z)
    dzdw = ze * (ze + kk) / (L * z)
    P = (a1 - a2) / 2
    G = a1 * (a1 - a3) / 4
    hw = sp.Symbol("h_omega")
    dP = sp.diff(P, ze) * dzdw
    f_ = P * h
    fzeta = (P * hw + dP * h) / dzdw
    eq1 = (cc * (1 + 2 * ze * f_) + ze**2 * f_**2) * (2 * ze * z * fzeta - 1 - f_) - La * z**2 * f_
    hsol = sp.solve(sp.together(eq1).as_numer_denom()[0], hw)[0]
    a3t = 0 if MUT == "term" else a3
    rhs = h / (1 + a1 * h + G * h**2) + 1 + ((5 * a1 - a2) / 2 - a3t) * h
    check("(2) follows from (1)", zero(hsol - rhs))
    check("p = c/(lambda z^2), 2 zeta p = a1, zeta^2 p^2/c = g",
          zero(P - cc / (La * z**2)) and zero(2 * ze * P - a1) and zero(ze**2 * P**2 / cc - G))

    hc, h1 = sp.symbols("h_c h_1")
    A1, A3 = sp.symbols("A1 A3")
    Dn = lambda h: 1 + A1 * h + A1 * (A1 - A3) / 4 * h**2
    M = (1 - A1 * (A1 - A3) / 4 * hc * h1) / (Dn(hc) * Dn(h1))
    check("difference: f/D(h) rate", zero(hc / Dn(hc) - h1 / Dn(h1) - (hc - h1) * M))
    t, ec, e1 = sp.symbols("t e_c e_1")
    ser = sp.series(M.subs({A1: t * A1, A3: t * A3, hc: -1 + t * ec, h1: -1 + t * e1}, simultaneous=True), t, 0, 3).removeO()
    check("M = 1 + p + 2 a1 + E with E of second order in (a, e)", zero(ser.coeff(t, 0) - 1) and zero(ser.coeff(t, 1) - 2 * A1))
    e = sp.Symbol("e")
    hh = -1 + e
    bb = hh / (1 + A1 * hh + A1 * (A1 - A3) / 4 * hh**2) + 1 - e
    check("b = h/D - h", zero(bb - (hh / Dn(hh) - hh)))

    om = sp.Symbol("omega")
    F = sp.Function("F")(om)
    a = 1 / (2 * om)
    ht = 4 * om * (F - 1)
    T = sp.diff(ht, om) - (ht / (1 + a * ht + a**2 / 4 * ht**2) + 1 + sp.Rational(5, 2) * a * ht)
    fT = F - 1
    T2 = sp.diff(fT, om) - (fT / (1 + fT)**2 + (1 + fT) / (4 * om))
    check("limit of (2) is (T)", zero(T - 4 * om * T2))
    xx = -1 / (4 * om)
    X = sp.Symbol("x")
    G_ = sp.Function("G")
    lhs = (sp.diff(G_(xx), om) - (G_(xx) - 1) / G_(xx)**2 - G_(xx) / (4 * om)).doit()
    form = 4 * X**2 * sp.diff(G_(X), X) - (G_(X) - 1) / G_(X)**2 + X * G_(X)
    check("(T) is F = 1 + x F^2 (F + 4 x F_x)", zero((lhs.subs(om, -1 / (4 * X)).doit()) - form))


# ---------------------------------------------------------------- members from the center series

def center(N, n, K):
    """g(t) = sum g_k t^k, chi = g(t)/z, t = 1/z^2; (1 - t + kappa (1 + t g)^2)(g + 2 t g') + 2 N (g + s) = 0"""
    ka = 2 * N / n - 1
    s = -1 if MUT == "sign" else 1
    g = [-2 * N * s / (1 + ka + 2 * N)]
    h = [g[0]]
    g2 = []
    for k in range(1, K + 1):
        g2.append(mp.fsum(g[i] * g[k - 1 - i] for i in range(k)))
        S = mp.fsum((2 * ka * g[j] - (1 if j == 0 else 0)) * h[k - 1 - j] for j in range(k))
        if k >= 2:
            S += ka * mp.fsum(g2[j] * h[k - 2 - j] for j in range(k - 1))
        g.append(-S / ((1 + ka) * (2 * k + 1) + 2 * N))
        h.append((2 * k + 1) * g[k])
    return g


def local(N, n, t0, g0, K):
    """Taylor coefficients at t0 of the solution with g(t0) = g0"""
    ka = 2 * N / n - 1
    s = -1 if MUT == "sign" else 1
    g = [g0]
    U = [1 + t0 * g0]
    F = []
    for k in range(K):
        if k:
            U.append(t0 * g[k] + g[k - 1])
        F.append(ka * mp.fsum(U[i] * U[k - i] for i in range(k + 1)) + (1 - t0 if k == 0 else -1 if k == 1 else 0))
        h = [(2 * i + 1) * g[i] + 2 * t0 * (i + 1) * g[i + 1] for i in range(k)]
        S = mp.fsum(F[k - i] * h[i] for i in range(k)) + 2 * N * (g[k] + (s if k == 0 else 0))
        g.append((-S / F[0] - (2 * k + 1) * g[k]) / (2 * t0 * (k + 1)))
    return g


def walk(N, n, t0, wk=60, frac=6, start=120):
    """g(t0), carried from the center's series by Taylor steps of (1 - t)/frac"""
    t = mp.mpf("0.3")
    val = mp.polyval(center(N, n, start)[::-1], t)
    while t < t0 - mp.mpf("1e-30"):
        h = min(t0 - t, (1 - t) / frac)
        val = mp.polyval(local(N, n, t, val, wk)[::-1], h)
        t += h
    return val


def member(n, guess, t0, K, step=None, **kw):
    f = lambda N: local(N, n, t0, walk(N, n, t0, **kw), K)[-1] * (1 - t0)**K
    a = mp.mpf(guess)
    return mp.findroot(f, (a, a + mp.mpf(step or "1e-4")), solver="secant", tol=mp.mpf("1e-40"), maxsteps=40, verify=False)


def members():
    mp.mp.dps = 80
    plane = {}
    with open(os.path.join(HERE, "no_echo_plane.csv")) as fh:
        for r in csv.DictReader(fh):
            plane.setdefault(int(float(r["D"])) if float(r["D"]).is_integer() else float(r["D"]), []).append(float(r["N"]))
    guess = {4: ["1.5", "2.3592", "3.299", "4.266", "5.245"], 7: ["3.0", "3.8245", "4.7352", "5.6815", "6.6457"],
             12: ["5.5", "6.3186", "7.2222", "8.1622", "9.121"], 42: ["20.5", "21.3164", "22.217", "23.1535", "24.109"]}
    for D, gs in guess.items():
        n = D - 2
        worst = 0
        for j, gu in enumerate(gs):
            if D == 4:
                a = member(n, gu, mp.mpf("0.93"), 140, wk=60, frac=6)
                b = member(n, a, mp.mpf("0.94"), 200, wk=70, frac=8)
            else:
                a = member(n, gu, mp.mpf("0.6"), 100, wk=60, frac=6)
                b = member(n, a, mp.mpf("0.7"), 140, wk=70, frac=8)
            r = mp.sqrt(n * (1 - n / (2 * b)))
            L = b - mp.mpf(n) / 2
            diff = min([abs(float(b) - v) for v in plane.get(D, [])] + [9.0])
            # no_echo_plane.py skips the exact member N = (n + 1)/2 where it is a whole number; D 42 is not in the table
            if D in plane and not (j == 0 and D % 2):
                worst = max(worst, diff)
            row("members", f"D={D} j={j}", "N", mp.nstr(b, 16))
            row("members", f"D={D} j={j}", "r", mp.nstr(r, 14))
            row("members", f"D={D} j={j}", "L-j+1/4", mp.nstr(L - j + mp.mpf(1) / 4, 8))
            row("members", f"D={D} j={j}", "change of N between two truncations", mp.nstr(abs(b - a), 3))
            print(f"   D {D}  j {j}  N {mp.nstr(b, 14)}  r {mp.nstr(r, 12)}  moved {mp.nstr(abs(b - a), 2)}  "
                  f"from plane.csv {diff:.1e}", flush=True)
        if D in plane:
            check(f"members at D {D} agree with no_echo_plane.csv (largest difference {worst:.1e})", worst < 2e-9)
    mp.mp.dps = 120
    n = 40
    worst = 0
    with open(os.path.join(HERE, "no_echo_rule.csv")) as fh:
        rule = [r for r in csv.DictReader(fh) if int(r["n"]) == n and int(r["m"]) in (6, 8, 10)]
    for r in rule:
        N = member(n, mp.mpf(r["N"]) + mp.mpf("3e-7"), mp.mpf("0.6"), 130, step="1e-6", wk=60, frac=6)
        diff = abs(float(N) - float(r["N"]))
        worst = max(worst, diff)
        row("members", f"D=42 rule m={r['m']}", "N", mp.nstr(N, 16))
    check(f"members at D 42, rule.csv m = 6, 8, 10 (largest difference {worst:.1e})", worst < 1e-10)


# ---------------------------------------------------------------- the strip

class Strip:
    """omega = N ln((zeta + kappa)/(1 + kappa)) - n/2 ln zeta on the upper half plane"""

    def __init__(self, lam, ka):
        self.ka = ka
        self.lam = lam
        self.n = lam * (1 + ka) / ka
        self.L = self.n * ka / 2
        self.N = self.n / 2 + self.L

    def omega(self, s):
        return self.N * np.log1p((s - 1) / (1 + self.ka)) - self.n / 2 * np.log(s)

    def ds(self, s):
        return 1 / (self.N / (s + self.ka) - self.n / 2 / s)

    def corner(self, R):
        """omega_t = -X + i L pi, on the top line; the mutation takes the bottom line's corner instead"""
        height = -self.n * np.pi / 2 if MUT == "corner" else self.L * np.pi
        return complex(-(self.L * np.pi + 2 * R), height * (1 - 1e-12))

    def a(self, s):
        z = s - 1
        return s * (s + self.ka) / (self.L * z * z), (s + self.ka) / (self.L * z), s / (self.L * z)

    def polish(self, s, w):
        last = np.inf
        for _ in range(40):
            step = (self.omega(s) - w) * self.ds(s)
            scale = min(abs(s), abs(s + self.ka), abs(s - 1))
            size = abs(step) / scale
            if size > 0.3:
                step *= 0.3 / size
            s = s - step
            if s.imag < 0:
                s = complex(s.real, -s.imag)
            # stop at convergence, or where rounding stops the steps from shrinking
            if size < 1e-13 or (size < 1e-7 and size >= 0.5 * last):
                return s
            last = size
        return s

    def follow(self, s, w0, w1):
        w = w0
        while w != w1:
            scale = min(abs(s), abs(s + self.ka), abs(s - 1))
            room = 0.25 * scale / abs(self.ds(s))
            d = w1 - w
            if abs(d) > room:
                d *= room / abs(d)
                nxt = w + d
            else:
                nxt = w1
            k1 = self.ds(s)
            k2 = self.ds(s + (nxt - w) * k1 / 2)
            s = self.polish(s + (nxt - w) * k2, nxt)
            w = nxt
        return s

    def at(self, w):
        """zeta(w): from the negative axis, up or down, then across"""
        assert w.imag != 0 or w.real < 0, "on the slit, say which side"
        w0 = -1e-3 + 0j
        s = self.polish(1 + 2j * np.sqrt(1e-3 / self.lam), w0)
        A = max(1.0, -w.real)
        s = self.follow(s, w0, -A + 0j)
        s = self.follow(s, -A + 0j, -A + 1j * w.imag)
        return self.follow(s, -A + 1j * w.imag, w)


def pieces(S, s, h):
    a1, a2, a3 = S.a(s)
    g = a1 * (a1 - a3) / 4
    D = 1 + a1 * h + g * h * h
    a3t = 0 if MUT == "term" else a3
    return a1, a2, a3t, g, D


def bfun(S, s, e):
    h = -1 + e
    a1, a2, a3, g, D = pieces(S, s, h)
    return -h * h * (a1 + g * h) / D + (2.5 * a1 - a2 / 2 - a3) * h


def bde(S, s, e):
    h = -1 + e
    a1, a2, a3, g, D = pieces(S, s, h)
    return (1 - g * h * h) / D**2 - 1 + 2.5 * a1 - a2 / 2 - a3


def samples(S):
    """points of the closed slit strip, a little inside its four boundary lines"""
    low, up = -S.n * np.pi / 2, S.L * np.pi
    big = min(3 * S.N * np.pi, 20 * min(S.L, S.n / 2))
    out = []
    for r in np.geomspace(2e-3, big, 9):
        for th in np.linspace(-np.pi + 1e-6, np.pi - 1e-6, 18):
            w = r * np.exp(1j * th)
            if low < w.imag < up:
                out.append(w)
    for x in np.geomspace(2e-3, big, 12):
        out += [x + 1e-7j, x - 1e-7j]
    for x in np.concatenate([-np.geomspace(1e-2, big, 6), np.geomspace(1e-2, big, 6)]):
        out += [complex(x, up * (1 - 1e-9)), complex(x, low * (1 - 1e-9))]
    return out


def bounds():
    for ka in (0.01, 1.0, 100.0):
        for lam in (2.0, 400.0):
            S = Strip(lam, ka)
            wa = wb = 0
            where = None
            pts = samples(S)
            miss = 0
            for w in pts:
                s = S.at(w)
                miss = max(miss, abs(S.omega(s) - w) / max(1, abs(w)))
                a = max(abs(v) for v in S.a(s))
                d = min(abs(w), np.pi * lam / 4)
                wa = max(wa, a * d / 4)
                if w.real <= 0:
                    d = min(abs(w), np.pi * S.N / 2)
                    if a * d / 4 > wb:
                        wb, where = a * d / 4, w
            case = f"kappa={ka:g} lambda={lam:g}"
            row("bounds", case, "max |a_i| d/4, d = min(|w|, pi lambda/4)", f"{wa:.4f}", 1)
            row("bounds", case, "max |a_i| d/4 left of 0, d = min(|w|, pi N/2)", f"{wb:.4f}", 1)
            row("bounds", case, "points", len(pts))
            check(f"Lemma |a_i| <= 4/d, {case}: {wa:.3f}, {wb:.3f} of the bound, {len(pts)} points, map residual {miss:.0e}",
                  wa <= 1 and wb <= 1 and miss < 1e-7)
        S = Strip(400.0, ka)
        circle = 0.5 * np.exp(2j * np.pi * np.arange(48) / 48)
        mb = md = 0
        count = 0
        for w in samples(S):
            for scale in (1.0, -1.0):
                v = w
                d = min(abs(v), np.pi * (S.N / 2 if v.real <= 0 else S.lam / 4))
                if d < 128:
                    continue
                s = S.at(v)
                count += 1
                mb = max(mb, max(abs(bfun(S, s, e)) for e in circle) * d)
                md = max(md, max(abs(bde(S, s, e)) for e in circle) * d)
                break
        for x in np.concatenate([-np.geomspace(128, 2000, 8), np.geomspace(128, 2000, 8)]):
            for y in (1e-7, -1e-7, 1.0, -1.0, 128.0, -128.0):
                v = complex(x, y)
                d = min(abs(v), np.pi * (S.N / 2 if x <= 0 else S.lam / 4))
                if d < 128 or not -S.n * np.pi / 2 < y < S.L * np.pi:
                    continue
                s = S.at(v)
                count += 1
                mb = max(mb, max(abs(bfun(S, s, e)) for e in circle) * d)
                md = max(md, max(abs(bde(S, s, e)) for e in circle) * d)
        case = f"kappa={ka:g} lambda=400"
        row("bounds", case, "max |b| d, |e| <= 1/2, d >= 128", f"{mb:.4f}", 34)
        row("bounds", case, "max |db/de| d", f"{md:.4f}", 30)
        check(f"|b| <= 34/d and |db/de| <= 30/d, {case}: {mb:.2f}, {md:.2f}, {count} points", mb <= 34 and md <= 30)


# ---------------------------------------------------------------- the two solutions and formula (4)

def solve(S, sg, w0, T):
    """h = -1 + e on the horizontal line Im omega = sg*T0 and down the diagonal to w0 = -2R: sg = -1 the center's, +1 the
    other. Returns zeta(w0), e(w0), and the largest |e| d met."""
    R = -w0 / 2
    far = complex(R + T, sg * R)
    corner = complex(-R, sg * R)
    s = S.at(far)
    e = -bfun(S, s, -bfun(S, s, 0j))
    worst = [0.0]
    y = np.array([s, e])
    for p0, p1 in ((far, corner), (corner, complex(w0, 0))):
        d = p1 - p0

        def rhs(t, y, p0=p0, d=d):
            w = p0 + t * d
            worst[0] = max(worst[0], abs(y[1]) * min(abs(w), np.pi * (S.N / 2 if w.real <= 0 else S.lam / 4)))
            return [d * S.ds(y[0]), d * (y[1] + bfun(S, y[0], y[1]))]

        sol = solve_ivp(rhs, (0, 1), y, method="DOP853", rtol=1e-12, atol=1e-15)
        y = sol.y[:, -1]
        y[0] = S.polish(y[0], p1)
    return y[0], y[1], worst[0]


def carry(S, s, ec, e1, p0, p1, stat):
    d = p1 - p0

    def rhs(t, y):
        s, ec, e1 = y[0], y[1], y[2]
        hc, h1 = -1 + ec, -1 + e1
        a1, a2, a3, g, Dc = pieces(S, s, hc)
        D1 = 1 + a1 * h1 + g * h1 * h1
        P = (a1 - a2) / 2
        M = P + (1 - g * hc * h1) / (Dc * D1)
        E = M - 1 - P - 2 * a1
        w = p0 + t * d
        dist = min(abs(w), np.pi * S.N / 2)
        stat[0] = max(stat[0], abs(E) * dist**2)
        stat[1] = max(stat[1], max(abs(ec), abs(e1)) * dist)
        return [d * S.ds(s), d * (ec + bfun(S, s, ec)), d * (e1 + bfun(S, s, e1)), d * M, d * E, abs(d) * abs(E)]

    sol = solve_ivp(rhs, (0, 1), np.array([s, ec, e1, 0, 0, 0], complex), method="DOP853", rtol=1e-11, atol=1e-14)
    y = sol.y[:, -1]
    return S.polish(y[0], p1), y[1], y[2], y[3], y[4], y[5].real


def run(S, R, T=45.0):
    w0 = -2.0 * R
    s, ec, wc = solve(S, -1, w0, T)
    _, e1, w1 = solve(S, 1, w0, T)
    X = S.L * np.pi + 2 * R
    stat = [0.0, 0.0]
    s0 = s
    s, ec_, e1_, I1, J1, K1 = carry(S, s, ec, e1, complex(w0, 0), complex(-X, 0), stat)
    st, ec_, e1_, I2, J2, K2 = carry(S, s, ec_, e1_, complex(-X, 0), S.corner(R), stat)
    # delta(w0) = p (h_c - h_1)
    a1, a2, _ = S.a(s0)
    delta0 = (a1 - a2) / 2 * (ec - e1)
    arg_t = np.angle(delta0) + (I1 + I2).imag
    z0, zt = s0 - 1, st - 1
    bracket = (0.5 * (np.angle(zt) - np.angle(st)) + 2 * np.angle(zt)) - (0.5 * (np.angle(z0) - np.angle(s0)) + 2 * np.angle(z0))
    return dict(delta0=delta0, arg_t=arg_t, bracket=bracket, Iim=(J1 + J2).imag, Iabs=K1 + K2, E=stat[0],
                e=max(stat[1], wc, w1), z0=z0, s0=s0, st=st)


def phase():
    for ka in (0.01, 1.0, 100.0):
        for R in (128.0, 256.0):
            S = Strip(2 * R, ka)
            o = run(S, R)
            case = f"kappa={ka:g} R={R:g} lambda={2 * R:g}"
            # formula (4): the change of arg delta is pi L + bracket + Im int E, the bracket taken from zeta at the two ends
            res = (o["arg_t"] - np.angle(o["delta0"]) - np.pi * S.L - o["bracket"] - o["Iim"]) / np.pi
            row("phase", case, "max |e| d", f"{o['e']:.4f}")
            row("phase", case, "max |E| d^2", f"{o['E']:.4f}")
            row("phase", case, "R int |E| |dw|", f"{R * o['Iabs']:.4f}")
            row("phase", case, "residual of (4) over pi: change of arg delta - pi L - bracket - Im int E", f"{res:.2e}")
            row("phase", case, "bracket/pi", f"{o['bracket'] / np.pi:.6f}")
            row("phase", case, "R Im int E/pi", f"{R * o['Iim'] / np.pi:.6f}")
            print(f"   {case}: |e|d {o['e']:.3f}  |E|d^2 {o['E']:.3f}  R int|E| {R * o['Iabs']:.3f}  "
                  f"bracket/pi {o['bracket'] / np.pi:.4f}  Im int E/pi {o['Iim'] / np.pi:.2e}  residual {res:.1e}", flush=True)
            check(f"(4) {case}: |e| <= C/d, |E| <= C/d^2, int|E| <= C/R with C = 30", o["e"] < 30 and o["E"] < 200
                  and R * o["Iabs"] < 30)
            check(f"(4) {case}: the phase's residual {abs(res):.1e} pi", abs(res) < 1e-6)
    # the bracket of (4) tends to 3 pi/4 as lambda grows at fixed R
    for ka in (0.01, 1.0, 100.0):
        for lam in (2.56e4, 2.56e6):
            S = Strip(lam, ka)
            R = 128.0
            s0 = S.at(-2 * R + 0j)
            st = S.at(S.corner(R))
            br = [0.5 * (np.angle(v - 1) - np.angle(v)) + 2 * np.angle(v - 1) for v in (s0, st)]
            v = (br[1] - br[0]) / np.pi
            row("phase", f"kappa={ka:g} R=128 lambda={lam:g}", "bracket/pi", f"{v:.6f}", 0.75)
            check(f"step 6, kappa {ka:g}, lambda {lam:g}: bracket/pi = {v:.5f}", abs(v - 0.75) < 2 * np.sqrt(R / lam))
    # Stokes side: arg delta(w0) -> +-pi/2 as lambda grows
    for ka in (1e-4, 0.01, 1.0, 100.0):
        for lam in (1e3, 1e5):
            S = Strip(lam, ka)
            R = 8.0
            s, ec, _ = solve(S, -1, -2 * R, 45.0)
            _, e1, _ = solve(S, 1, -2 * R, 45.0)
            a1, a2, _ = S.a(s)
            d0 = (a1 - a2) / 2 * (ec - e1)
            v = np.angle(d0) / np.pi
            row("phase", f"kappa={ka:g} R=8 lambda={lam:g}", "arg delta(w0)/pi", f"{v:.6f}")
            row("phase", f"kappa={ka:g} R=8 lambda={lam:g}", "|delta(w0)| e^(2R)", f"{abs(d0) * np.exp(2 * R):.6f}")
            check(f"step 5, kappa {ka:g}, lambda {lam:g}: arg delta(w0)/pi = {v:.5f}, |delta| e^16 = {abs(d0) * np.exp(16):.4f}",
                  abs(abs(v) - 0.5) < 0.1 * (1000 / lam)**0.5 + 0.01)
    # the exact statement: at a member arg delta(wt)/pi is whole, for any solution real on the top line
    mp.mp.dps = 120
    for n, gu in ((10, "7.166388645"), (10, "9.097770597"), (40, "27.029480755"), (40, "28.998223474")):
        N = float(member(n, mp.mpf(gu) + mp.mpf("3e-7"), mp.mpf("0.6"), 100, step="1e-6", wk=50, frac=6))
        ka = 2 * N / n - 1
        S = Strip(n * ka / (1 + ka), ka)
        o = run(S, 6.0)
        v = o["arg_t"] / np.pi
        off = v - round(v)
        row("phase", f"n={n} member N={N:.9f}", "arg delta(wt)/pi minus a whole number", f"{off:.2e}")
        row("phase", f"n={n} member N={N:.9f}", "L", f"{S.L:.9f}")
        check(f"step 6 at the member n {n}, N {N:.9f} (L {S.L:.4f}): arg delta(wt)/pi = {v:.8f}", abs(off) < 2e-5)


# ---------------------------------------------------------------- Theorem 1

def thm1():
    x, c, p, m, n, w, s, N = sp.symbols("x c p m n w psi N")
    zero = lambda e: sp.simplify(sp.together(e)) == 0
    q = ((x - c) * p**2 + (x + c) * m**2) / x
    dot = {x: x, c: c * q, p: c * (q * p - p + n / 2 * (p + m)) / (x - c), m: c * (-q * m + m - n / 2 * (p + m)) / (x + c)}
    D = lambda f: sum(sp.diff(f, v) * e for v, e in dot.items())
    check("S2 x q' = (n - 1 + q)(p^2 + m^2 - q)", zero(D(q) - (n - 1 + q) * (p**2 + m**2 - q)))
    ka = 2 * N / n - 1
    Q = ka / (1 + ka)
    bracket = w * (w + 2) + ka * (w + s)**2
    b2 = Q / 2
    qp = 2 * b2 * (2 * w * (1 - s) - s**2) / (w * (w + 2))
    check("S4 1 - q = (1 - Q) bracket/(w(w+2))", zero((1 - qp) * w * (w + 2) - (1 - Q) * bracket))
    y, chi = sp.symbols("y chi")
    lhs = (bracket.subs({w: y - 1, s: 1 - chi}), 2 * N * ((1 + w) * s - w).subs({w: y - 1, s: 1 - chi}))
    check("step 1: bracket = y^2 - 1 + kappa (y - chi)^2, (1+w) psi - w = 1 - y chi",
          zero(lhs[0] - (y**2 - 1 + ka * (y - chi)**2)) and zero(lhs[1] - 2 * N * (1 - y * chi)))
    t = (2 * N - 1) / (N - 1)
    check("S6 kappa t^2 - (2N - 1)", zero(ka * t**2 - (2 * N - 1) - N * (2 * N - 1) * ((4 - n) * N - 2) / (n * (N - 1)**2)))
    j = sp.Symbol("j")
    check("step 4: (j-1)(2N-1) - (2N+1-j) = 2N(j-2)", zero((j - 1) * (2 * N - 1) - (2 * N + 1 - j) - 2 * N * (j - 2)))
    from fractions import Fraction
    check("step 4: R_2 = 0 at n = 3, N = 2, and R_2 > 0 at n = 2", Rk(3, 2) == 0 and Rk(2, 2) > 0)
    for nn in (4, 5, 6, 8, 10, 14, 20, 28, 40):
        lo = nn // 2 + 1
        sg = [Rk(nn, k) for k in range(lo, lo + 24)]
        same = sum(1 for u, v in zip(sg, sg[1:]) if u * v > 0)
        row("thm1", f"D={nn + 2}", f"k in {lo}..{lo + 22} with R_k R_(k+1) > 0", same, "22 or 23")
        check(f"(c) D {nn + 2}: R_k and R_(k+1) share a sign for {same} of 23 k from {lo}", same >= 22)

    # (a): the cone at N <= 1, by the series continuation
    mp.mp.dps = 40
    for D_, Qv in (("3.5", "0.1"), ("3.2", "0.1"), ("3.5", "0.5"), ("4", "0.1")):
        nn = mp.mpf(D_) - 2
        Nv = nn / (2 * (1 - mp.mpf(Qv)))
        out = []
        for delta in (mp.mpf("1e-6"), mp.mpf("1e-8"), mp.mpf("1e-10")):
            t0 = 1 - delta
            g = walk(Nv, nn, t0, wk=30, frac=5, start=80)
            W = 1 / mp.sqrt(t0) - 1
            out.append((W, 1 + g * mp.sqrt(t0)))
        ratio = [v / W for W, v in out]
        expo = mp.log(out[2][1] / out[1][1]) / mp.log(out[2][0] / out[1][0])
        case = f"D={D_} Q={Qv}"
        row("thm1", case, "N", mp.nstr(Nv, 8))
        row("thm1", case, "psi/w at 1 - c^2/x^2 = 1e-6, 1e-8, 1e-10", " ".join(mp.nstr(v, 6) for v in ratio))
        row("thm1", case, "d ln psi / d ln w", mp.nstr(expo, 6), "1 if the scalar's derivative is finite")
        if Nv < 1:
            check(f"(a) fails at {case} (N {mp.nstr(Nv, 4)}): psi ~ w^{mp.nstr(expo, 4)}, psi/w = "
                  f"{', '.join(mp.nstr(v, 4) for v in ratio)}", abs(expo - Nv) < 0.03 and ratio[2] > 2 * ratio[1])
        else:
            a1 = Nv / (Nv - 1)
            check(f"(a) holds at {case} (N {mp.nstr(Nv, 4)}): psi/w = {mp.nstr(ratio[2], 6)}, a_1 = {mp.nstr(a1, 6)}",
                  abs(ratio[2] / a1 - 1) < 0.1)

    # the same by a second route: the plane equation in ln w, from the center's leading term at y = 200
    for D_, Qv in ((3.5, 0.1), (3.2, 0.1), (3.5, 0.5)):
        nn = D_ - 2
        Nv = nn / (2 * (1 - Qv))
        kv = Qv / (1 - Qv)

        def f(u, v, Nv=Nv, kv=kv):
            W = np.exp(u)
            return [W * 2 * Nv * ((1 + W) * v[0] - W) / (W * (W + 2) + kv * (W + v[0])**2)]

        ev = [np.log(1e-8), np.log(1e-10)]
        sol = solve_ivp(f, (np.log(199.0), ev[-1]), [1 - nn / (nn + 1) / 200], t_eval=ev, method="DOP853",
                        rtol=1e-12, atol=1e-30)
        expo = np.log(sol.y[0][1] / sol.y[0][0]) / np.log(1e-2)
        case = f"D={D_} Q={Qv}"
        row("thm1", case, "d ln psi / d ln w, scipy in ln w, w = 1e-8 to 1e-10", f"{expo:.6f}")
        want = min(Nv, 1.0)
        check(f"(a) second route at {case}: psi ~ w^{expo:.4f}, min(N, 1) = {want:.4f}", abs(expo - want) < 0.02)


# ---------------------------------------------------------------- Theorem 2

def thm2():
    from math import factorial
    # the sums of the band inequality: p + s = l with 1 <= p, s <= m = j + 1 - l, m the largest of the three indices
    def Tj(j, restrict=True, bound=False):
        fac = [mp.mpf(factorial(i)) for i in range(j + 2)]
        terms = []
        for l in range(3, 2 * (j + 1) // 3 + 1):
            m = j + 1 - l
            top = min(l - 1, m) if restrict else l - 1
            if bound:
                inner = mp.mpf("3.1") * fac[l - 1] if l <= m + 1 else l * fac[l - m] * fac[m]
            else:
                inner = mp.fsum(fac[p] * fac[l - p] for p in range(l - top, top + 1))
            terms.append(mp.mpf(3)**l * inner * fac[m] / fac[j - 1])
        return terms

    mp.mp.dps = 30
    for bound, name in ((False, "exact inner sum"), (True, "inner sum bounded by 3.1 (l-1)!")):
        worst = [0, 0, 0, 0]
        for j in list(range(300, 420)) + [600, 1000, 2000]:
            t = Tj(j, bound=bound)
            for i, v in enumerate((t[0], t[1], mp.fsum(t[2:]), mp.fsum(t))):
                worst[i] = max(worst[i], v * (j - 1))
        for q_, v, b in zip(("first term", "second term", "others", "all of T_j"), worst, (167.4, 5.1, 41, 240)):
            row("thm2", f"j = 300..419, 600, 1000, 2000; {name}", f"max (j-1) {q_}", mp.nstr(v, 8), b)
        check(f"(j - 1) T_j, {name}: terms {', '.join(mp.nstr(v, 6) for v in worst)}",
              worst[0] <= 167.45 and worst[1] <= 5.15 and worst[2] < 41 and worst[3] < 240)
    ends = all(max(t[2:]) <= max(t[2], t[-1]) for j in range(300, 1200, 7) for t in (Tj(j, bound=True),))
    check("(j - 1) T_j: no middle term exceeds both end values, j = 300..1196 in steps of 7", ends)
    loose = mp.fsum(Tj(300, restrict=False)) * 299
    row("thm2", "j = 300, p and s not held below j+1-l", "(j-1) T_j", mp.nstr(loose, 4), 240)
    check(f"without p, s <= j + 1 - l the bound is false: (j - 1) T_300 = {mp.nstr(loose, 4)}", loose > 240)

    # the band at eps = 0 and the late signs, from the cone's recursion
    mp.mp.dps = 60
    for D in [d for d in range(4, 35) if d != 6]:
        n = D - 2
        mp.mp.dps = 60
        q = mp.mpf(1) / n
        J = 420 if D in (5, 13, 23, 34) else 300
        a = [mp.mpf(0), mp.mpf(1)]
        T = [mp.mpf(0), mp.mpf(2)]
        T2 = [mp.mpf(0), mp.mpf(0), mp.mpf(4)]
        for j in range(2, J + 1):
            # [T^2 psi']_j = sum_i T2_i (j - i + 1) a_{j-i+1}; the i = 2 term holds a_{j-1}, i = j holds a_1
            T2_known = mp.fsum(T2[i] * (j - i + 1) * a[j - i + 1] for i in range(2, j))
            # i = j needs T2_j, made of T_1..T_{j-1}
            T2j = mp.fsum(T[i] * T[j - i] for i in range(1, j))
            if j > 2:
                T2.append(T2j)
            tail = (T2[j] * a[1]) if j >= 2 else 0
            a.append(-a[j - 1] + q * (T2_known + tail))
            T.append(a[j])
        ratios = [a[j] / a[j - 1] / (q * j) for j in range(2, J + 1) if a[j - 1] != 0]
        I0 = max([j for j in range(2, J + 1) if not 2 * q * j <= a[j] / a[j - 1] <= 6 * q * j] or [1])
        K = max(abs(2 if i == 1 else a[i]) / ((6 * q)**i * mp.factorial(i)) for i in range(1, 301))
        ineq = 1 + 2880 * q**3 * K**2
        start = J >= max(300, 3 * I0 + 3)
        in_band = all(2 * q * j <= a[j] / a[j - 1] <= 6 * q * j for j in range(I0 + 1, J + 1))
        row("thm2", f"D={D}", "I0", I0)
        row("thm2", f"D={D}", "K", mp.nstr(K, 8))
        row("thm2", f"D={D}", "1 + 2880 q^3 K^2 over 2 q J at J = 300", mp.nstr(ineq / (2 * q * 300), 6), "below 1")
        row("thm2", f"D={D}", f"a_j/(a_(j-1) q j) at j = {J}", mp.nstr(ratios[-1], 8), "2 to 6")
        sigma = mp.sign(a[J])
        check(f"D {D}: I0 {I0}, K {mp.nstr(K, 5)}, (1 + 2880 q^3 K^2)/(2 q 300) = {mp.nstr(ineq / (600 * q), 4)}, "
              f"band from I0 to {J}, sign of a_J {int(sigma):+d}", ineq < 2 * q * 300 and 300 >= 3 * I0 + 3 and in_band)

        if D not in (5, 13, 23, 34):
            continue
        # exact late signs R_k at N = k
        signs = []
        for k in range(2, 81):
            signs.append(int(mp.sign(Rk(n, k))))
        first = 2 + max([i for i, v in enumerate(signs) if v != signs[-1]] or [-1]) + 1
        row("thm2", f"D={D}", "sign of R_k from k", f"{signs[-1]:+d} from {first} to 80")
        check(f"D {D}: R_k has the sign {signs[-1]:+d} of a_J for k = {first}..80", signs[-1] == int(sigma) and first <= 40)


def Rk(n, k):
    """R_k at N = k: 2(N - j) a_j = (j - 1 - 2N) a_{j-1} + kappa [w^j] (w + psi)^2 psi', exact rationals"""
    from fractions import Fraction
    N = Fraction(k)
    ka = 2 * N / n - 1
    a = [Fraction(0), N / (N - 1)]
    T = [Fraction(0), 1 + a[1]]
    T2 = [Fraction(0), Fraction(0)]
    for j in range(2, k + 1):
        T2.append(sum(T[i] * T[j - i] for i in range(1, j)))
        R = (j - 1 - 2 * N) * a[j - 1] + ka * sum(T2[i] * (j - i + 1) * a[j - i + 1] for i in range(2, j + 1))
        if j == k:
            return R
        a.append(R / (2 * (N - j)))
        T.append(a[j])


PARTS = dict(algebra=algebra, members=members, bounds=bounds, phase=phase, thm1=thm1, thm2=thm2)

if __name__ == "__main__":
    for name in args or PARTS:
        print(f"== {name}", flush=True)
        PARTS[name]()
    if opts.get("csv"):
        with open(opts["csv"], "w", newline="") as fh:
            w = csv.writer(fh, lineterminator="\n")
            w.writerow(["part", "case", "quantity", "value", "bound"])
            w.writerows(ROWS)
    print("PASS" if not BAD else f"FAIL ({BAD})")
    sys.exit(BAD > 0)
