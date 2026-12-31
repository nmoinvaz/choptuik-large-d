#!/usr/bin/env python3
"""no_echo_lower_next.py: the next order of the growing modes of a solution without an echo at D = infinity from the solutions below it (notes/NO_ECHO_LOWER.md, sections 6 to 8, #1326).

    no_echo_lower_next.py center   [--mutate=g]       the center's next term g(y) = 2 ln(1+y) - 2y/(1+y) against the center's own series at three solutions
    no_echo_lower_next.py exponent [--mutate=term]    the next order of the two exponents, symbolically, and the turning-point integral of the g term, J = 2 pi |2x-1|
    no_echo_lower_next.py straight [--mutate=level]   center c^2 = 1 + r^2 u exactly: which quantity its zeros step by 1 in, at r = 16, 32, 64 (about 2 minutes)
    no_echo_lower_next.py planted  [--mutate=sign]    center 1 + y + y^2/r^2: does the zero move by the integral G of the next order?  It does not (about 1 minute)
    no_echo_lower_next.py modes j:K:k1,k2,... [--procs=N] [--cut=1.25 [--mutate=table]]   top modes of solution j (k = j - m), added to no_echo_lower_top.csv
    no_echo_lower_next.py pairs j ... [--procs=N] [--cut=1.25] [--mutate=drop]   all modes of solution j by sign changes, winding number and Newton, added to no_echo_lower_pairs.csv
    no_echo_lower_next.py beyond [--mutate=line]    the center continued past y = -1: it stays positive there and is not 1 + y
    no_echo_lower_next.py turning [--mutate=scale]  the nearest pair of complex turning points does not supply what the modes at index 20 need
    no_echo_lower_next.py finite [--mutate=inf]    the simplest carry-over to finite D against the stored modes at D = 12 and 22
    no_echo_lower_next.py compare [--mutate=lower|branch]   the formulas on the stored and the new modes, written to no_echo_lower_next.csv

Variables: growth = 2 + nu, y = r^2 u, center C = c^2 = 1 + y + g(y)/r^2 + ..., nu = r^2 x (1 - x).  Lower-solution formula: x = r_m/r_j.  Top formula: x = sqrt(1 - 2 (j - m)/r_j^2).
Indexes run from 0 with r_0 = 1, as in no_echo_lower.py.  python-flint throughout; the zeros are of a late coefficient, taken at midpoints (not enclosures)."""
import csv
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor

from flint import acb, arb, ctx

HERE = os.path.dirname(os.path.abspath(__file__)); ARGV = sys.argv[1:]
MUT = next((v[9:] for v in ARGV if v.startswith("--mutate=")), ""); PROCS = int(next((v[8:] for v in ARGV if v.startswith("--procs=")), "1"))
CUT = float(next((v[6:] for v in ARGV if v.startswith("--cut=")), "1"))
WORDS = [v for v in ARGV if not v.startswith("--")]; CMD = WORDS[0] if WORDS else "compare"
path = lambda n: os.path.join(HERE, n)


def rows(name):
    with open(path(name), newline="") as h: return list(csv.DictReader(h))


TEXT = {int(q["number"]) - 1: q["r"] for q in rows("no_echo_phase.csv")}
R = {j: float(v) for j, v in TEXT.items()}


def modes_module():
    keep, sys.argv = sys.argv, ["x", f"--prec={ctx.prec}"]; sys.path.insert(0, HERE)
    import no_echo
    import no_echo_modes
    sys.argv = keep; return no_echo_modes, no_echo


def strength(j, K):
    """r_j to the working precision, from the stored digits"""
    _, ne = modes_module(); r = arb(TEXT[j]); a, b = r - arb("1e-17"), r + arb("1e-17"); s = ne.sign(None, a, K)
    if s * ne.sign(None, b, K) >= 0: raise SystemExit(f"index {j}: K = {K} is too small to hold the strength")
    for _ in range(int(ctx.prec * 0.6)):
        m = ((a + b) / 2).mid(); a, b = (m, b) if ne.sign(None, m, K) == s else (a, m)
    return ((a + b) / 2).mid()


def sign(v): return (v > 0) - (v < 0)


def refine(f, a, b, fa, fb, tol):
    """Illinois rule on a bracket"""
    side, m = 0, (a + b) / 2
    for _ in range(80):
        new = ((b - (b - a) * fb / (fb - fa)) if fb != fa else (a + b) / 2).mid(); fm = f(new)
        if abs(float(new - m)) < tol and abs(float((new - m) / (b - a))) < 0.5: return float(new)
        m = new
        if sign(fm) == sign(fa):
            a, fa = m, fm; fb = fb / 2 if side == -1 else fb; side = -1
        elif sign(fm) == 0: return float(m)
        else:
            b, fb = m, fm; fa = fa / 2 if side == 1 else fa; side = 1
    return float(m)


def scan(f, lo, hi, step, tol=1e-11):
    out, x, a, fa = [], lo, None, None
    while x < hi:
        b = arb(x); fb = f(b)
        if fa is not None and sign(fa) * sign(fb) < 0: out.append(refine(f, a, b, fa, fb, tol))
        a, fa, x = b, fb, x + step
    return out


def ex(nu, r): return (1 + math.sqrt(max(0.0, 1 - 4 * nu / r**2))) / 2


def top_x(j, m, r): return math.sqrt(max(0.0, 1 - 2 * (j - m) / r**2))


# ---------------------------------------------------------------- the center
def g_series(k):
    """coefficient of y^k of 2 ln(1+y) - 2y/(1+y)"""
    return 0.0 if k < 2 else 2 * (-1) ** (k - 1) / k - 2 * (-1) ** (k - 1)


def center():
    ctx.prec = 600; M, _ = modes_module(); got = {}
    for j in (10, 20, 39):
        r = arb(TEXT[j]); K = 7; ph, c, ic, f, ka, dk, kk = [arb(0)], [arb(1)], [], [], [], [], []
        for k in range(K):
            ic.append(arb(1) if k == 0 else -M.cv(c, ic, k, 1)); f.append(r if k == 0 else -2 * k * ph[k]); ka.append(M.cv(f, ic, k)); dk.append(-(1 + 2 * k) * ka[k])
            ph.append(M.cv(dk, ic, k) / (k + 1)); kk.append(M.cv(ka, ka, k)); c.append(M.cv(kk, c, k) / (k + 1))
        C = [M.cv(c, c, k) for k in range(K)]                                     # in w = u/2
        got[j] = [float(((C[k] / (2 * r * r) ** k - (1 if k < 2 else 0)) * r * r).mid()) for k in range(K)]
    h = {j: 1 / R[j] ** 2 for j in got}; bad = 0
    for k in range(6):
        lim = sum(got[a][k] * math.prod(-h[b] / (h[a] - h[b]) for b in got if b != a) for a in got)          # quadratic in 1/r^2
        want = g_series(k) * (1.02 if MUT == "g" and k == 3 else 1); ok = abs(lim - want) < 3e-3; bad += not ok
        print("ok  " if ok else "FAIL", f"y^{k}: (C - 1 - y) r^2 = " + ", ".join(f"{got[j][k]:+.5f}" for j in got) + f"; limit {lim:+.5f}, g {want:+.5f}")
    print("PASS" if not bad else "FAIL"); return int(bad > 0)


# ---------------------------------------------------------------- the exponents
def exponent():
    import mpmath as mp
    import sympy as sp
    y, mu = sp.symbols("y mu"); C = sp.Function("C")(y); R_ = sp.sqrt(C * (C - 4 * mu * y)); B = C - 2 * mu * y; bad = 0
    p0 = {s: (B + s * R_) / (4 * y**2) for s in (1, -1)}
    p1 = {s: -(4 * y**2 * sp.diff(p0[s], y) + (6 * y - 2 * y**2 * sp.diff(C, y) / C) * p0[s] + mu * (1 - y * sp.diff(C, y) / C)) / (8 * y**2 * p0[s] + 4 * y * mu - 2 * C) for s in (1, -1)}
    want = (C - (2 if MUT == "term" else 1) * y * sp.diff(C, y)) / (2 * y * R_)
    cc, d = sp.symbols("c d"); gap = (p1[1] - p1[-1] - want).subs(sp.Derivative(C, y), d).subs(C, cc)
    worst = max(abs(complex(sp.N(gap.subs({y: a, mu: b, cc: e, d: f}), 30))) for a, b, e, f in (map(lambda v: sp.Rational(v, 100), q) for q in ((30, 10, 140, 90), (-40, 7, 55, 110), (170, -30, 290, 80))))
    ok = worst < 1e-20; bad += not ok; print("ok  " if ok else "FAIL", f"difference of the next-order exponents = (C - y C')/(2 y R), three points: {worst:.1e}")
    for x in (0.55, 0.7, 0.9, 0.98):
        u = mp.mpf(x); muv = u * (1 - u); a = 1 - 4 * muv; h = (1 - a) / 2; m = (1 + a) / 2
        reg = mp.quad(lambda t: -h * mp.cos(t) * (2 * mp.log(2 * h) + 4 * mp.log(mp.cos(t / 2)) - 2 * mp.log(m - h * mp.cos(t))), [0, mp.pi])
        J = reg + 2 * mp.pi                                                       # the finite part of 2 cos t/(1 + cos t) is 2 pi
        ok = abs(J - 2 * mp.pi * (2 * u - 1)) < 1e-10; bad += not ok; print("ok  " if ok else "FAIL", f"x = {x}: J = {mp.nstr(J, 12)}, 2 pi (2x - 1) = {mp.nstr(2 * mp.pi * (2 * u - 1), 12)}")
    print("PASS" if not bad else "FAIL"); return int(bad > 0)


# ---------------------------------------------------------------- centers given as polynomials in u
def late(C, C2, Cp, nu, K):
    """late coefficient of chi = sum a_n u^n for the center C (list of coefficients in u), C2 = C^2, Cp = C'"""
    c1 = 2 * (2 * nu + 3); nn = nu * (nu + 1); a = [arb(1)]; d = len(C) - 1; w = 2 * d + 1
    for n in range(K):
        s = arb(0)
        for k in range(min(n, d) + 1):
            m = n - k; s += C[k] * a[m] * (4 * m * (m - 1) + c1 * m + nn)
        for k in range(1, min(n, w - 1) + 1): s -= 2 * C2[k] * (n - k + 1) * a[n - k + 1]
        for k in range(min(n - 1, d - 1) + 1):
            m = n - k - 1; s -= Cp[k] * a[m] * (2 * m + nu)
        a.append((s / (2 * (n + 1))).mid())
    return a[-1]


def poly_center(r, b=0):
    C = [arb(1), arb(r * r)] + ([arb(b) * arb(r * r)] if b else []); d = len(C) - 1
    C2 = [sum((C[i] * C[k - i] for i in range(max(0, k - d), min(k, d) + 1)), arb(0)) for k in range(2 * d + 1)]
    return C, C2, [(k + 1) * C[k + 1] for k in range(d)]


def near(c, K, g, w, step=0.2):
    return scan(lambda v: late(*c, v, K), g - w, g + w, step, 1e-9)


SIZES = {16: (1300, 3200), 32: (4500, 11000), 64: (16000, 40000), 12: (800, 2000), 24: (2500, 6000), 48: (9000, 22000)}


def straight_one(job):
    r, x = job; K, ctx.prec = SIZES[r]; nu = r * r * x * (1 - x); z = near(poly_center(r), K, nu, 1.55)
    top = [r * r * ex(v, r) ** 2 / 2 for v in z]; other = [r * math.sqrt(r * r - 4 * v) / 2 for v in z]
    return r, x, z, [top[i] - top[i + 1] for i in range(len(z) - 1)], [other[i] - other[i + 1] for i in range(len(z) - 1)]


def straight():
    with ProcessPoolExecutor(PROCS) as pool: out = list(pool.map(straight_one, [(r, x) for r in (16, 32, 64) for x in (0.95, 0.9, 0.8)]))
    table = []; bad = []
    for r, x, z, a, b in out:
        ma, mb = sum(a) / len(a), sum(b) / len(b); table.append((r, x, len(a), f"{ma:.4f}", f"{mb:.4f}", f"{z[0]:.6f}"))
        print(f"r {r:2d} x {x}: mean step of N = r^2 x^2/2: {ma:.4f}; of r sqrt(r^2 - 4 nu)/2: {mb:.4f}")
    for row in table:
        if row[0] == 64 and abs(float(row[3 if MUT == "level" else 4]) - 1) > 0.03: bad.append(f"x {row[1]}")
    if not MUT:
        with open(path("no_echo_lower_straight.csv"), "w", newline="") as h: csv.writer(h, lineterminator="\n").writerows([("r", "x", "steps", "step_top", "step_other", "first_zero_nu")] + table)
    print("PASS" if not bad else "FAIL: at r = 64 the step is not 1 at " + ", ".join(bad)); return int(bool(bad))


def planted():
    bad = []; table = []
    for r in (12, 24, 48):
        K, ctx.prec = SIZES[r]
        for xq in (0.98, 0.95):
            z0 = near(poly_center(r), K, r * r * xq * (1 - xq), 0.6, 0.11)[0]; z = min(near(poly_center(r, 1), K, z0, 0.45, 0.09), key=lambda v: abs(v - z0))
            x = ex(z, r); h = 2 * x * (1 - x); G = h * h / (4 * (2 * x - 1) ** 3) * (-1 if MUT == "sign" else 1); shift = r * r * (x * x - ex(z0, r) ** 2) / 2
            table.append((r, xq, shift, G)); print(f"r {r} x {x:.5f}: zero {z0:.7f} -> {z:.7f}, move in N {shift:+.6f}, G {G:+.6f}, ratio {shift / G:+.2f}")
    if any(s * g <= 0 for _, _, s, g in table): bad.append("sign")
    far = [s / g for r, x, s, g in table if x == 0.95]
    if not (far[0] < far[1] < far[2]): bad.append("the ratio at x = 0.95 does not rise with r")
    print(("PASS: the move has the sign of G, and at x = 0.95 it does NOT tend to G" if not bad else "FAIL: " + ", ".join(bad))); return int(bool(bad))


# ---------------------------------------------------------------- modes of the members
def top_one(job):
    j, K, ks = job; ctx.prec = max(700, int(2.1 * K)); M, _ = modes_module(); r = strength(j, K); rr = float(r); B = M.back_inf(r, K); f = lambda l: M.mode_inf(B, l, K).mid(); out = []; E = [0.0, 0.0]; t = time.time()
    for k in range(1, max(ks) + 1):
        guess = E[-1] if k < 3 else 2 * E[-1] - E[-2]; x = math.sqrt(max(0.0, 1 - 2 * (k + guess) / rr**2)); g = 2 + rr * rr * x * (1 - x); z = []
        for w in (0.02, 0.06, 0.15):
            a, b = arb(g - w), arb(g + w); fa, fb = f(a), f(b)
            if sign(fa) * sign(fb) < 0: z = refine(f, a, b, fa, fb, 1e-11); break
        if not z: print(f"index {j} k {k}: no sign change near {g:.4f}", flush=True); break
        nu = z - 2; res = rr * rr * (1 - ex(nu, rr) ** 2) / 2 - k; E.append(res)
        if k in ks: out.append((j, k, K, f"{rr:.15f}", f"{nu:.10f}", f"{res:+.7f}")); print(f"index {j} k {k}: nu {nu:.9f}, E {res:+.6f}  ({time.time() - t:.0f}s)", flush=True)
    return out


def modes():
    jobs = [(int(a), int(int(b) * CUT), [int(v) for v in c.split(",")]) for a, b, c in (w.split(":") for w in WORDS[1:])]
    with ProcessPoolExecutor(PROCS) as pool: new = [q for part in pool.map(top_one, jobs) for q in part]
    if CUT != 1:                                                                  # another length of the series: compare with the table, write nothing
        table = {(int(q["index"]), int(q["k"])): float(q["nu"]) + (1e-3 if MUT == "table" else 0) for q in rows("no_echo_lower_top.csv")}; move = max(abs(float(q[4]) - table[q[0], q[1]]) for q in new)
        print(f"{len(new)} modes, largest move from the table {move:.1e}"); return int(move > 1e-6)
    name = "no_echo_lower_top.csv"; old = [tuple(q.values()) for q in rows(name)] if os.path.exists(path(name)) else []
    keep = {(str(q[0]), str(q[1])): tuple(map(str, q)) for q in old + new}
    with open(path(name), "w", newline="") as h: csv.writer(h, lineterminator="\n").writerows([("index", "k", "K", "r", "nu", "E")] + sorted(keep.values(), key=lambda q: (int(q[0]), int(q[1]))))
    return 0


def pair_one(j):
    K = int(max(230, 17 * j) * CUT); ctx.prec = 700; M, _ = modes_module(); r = strength(j, K); rr = float(r); B = M.back_inf(r, K); t = time.time()
    f = lambda l: M.mode_inf(B, l, K).mid(); hi = rr * rr / 4 + 2.6; lo = 2.5
    real = scan(f, lo, hi, 0.02, 1e-10)
    wind, big = M.winding(lambda l: M.mode_inf(B, l, K), lo, hi, 1.0, step=0.2)
    want = round(wind); pairs = []
    form = sorted(2 + R[m] * (rr - R[m]) for m in range(1, j)); ends = [lo] + real + [hi]
    seeds = [complex((a + b) / 2, s) for a, b in zip(form, form[1:]) if b - a < 0.25 for s in (0.02, 0.1)]
    seeds += [complex((a + b) / 2, s) for a, b in sorted(zip(ends, ends[1:]), key=lambda q: q[0] - q[1]) for s in (0.03, 0.15)]
    for z0 in seeds:
        if len(real) + 2 * len(pairs) >= want: break
        z = acb(z0.real, z0.imag)
        for _ in range(30):
            h = acb(1e-8); slope = (M.mode_inf(B, z + h, K) - M.mode_inf(B, z - h, K)) / (2 * h); s = M.mode_inf(B, z, K) / slope
            if not abs(complex(s)) < 0.5: s = s * 0.5 / abs(complex(s)) if math.isfinite(abs(complex(s))) else acb(0.3)
            z = acb((z - s).real.mid(), (z - s).imag.mid())
            if abs(complex(s)) < 1e-10: break
        v = complex(z); v = complex(v.real, abs(v.imag))
        if abs(complex(s)) < 1e-8 and lo < v.real < hi and 1e-5 < v.imag < 1.0 and all(abs(v - p) > 1e-5 for p in pairs): pairs.append(v)
    print(f"index {j}: {len(real)} real and {len(pairs)} pairs, winding {wind:.4f} (largest step {big:.2f}), {time.time() - t:.0f}s", flush=True)
    out = [(j, K, f"{rr:.15f}", f"{v:.8f}", "0.000000", f"{wind:.4f}", f"{big:.2f}") for v in real]
    for p in pairs: out += [(j, K, f"{rr:.15f}", f"{p.real:.8f}", f"{s * p.imag:.6f}", f"{wind:.4f}", f"{big:.2f}") for s in (1, -1)]
    return out


def pairs():
    js = [int(v) for v in WORDS[1:]]
    with ProcessPoolExecutor(PROCS) as pool: new = list(pool.map(pair_one, sorted(js, reverse=True)))
    bad = []
    for part in new:
        j, count, wind = part[0][0], len(part) - (1 if MUT == "drop" else 0), float(part[0][5])
        if not (abs(wind - round(wind)) < 0.05 and float(part[0][6]) < 1.6 and count == round(wind) == j - 1): bad.append(f"index {j}: {count} zeros, winding {wind}, expected {j - 1}")
    if CUT != 1:                                                                  # another length of the series: compare with the table, write nothing
        table = rows("no_echo_lower_pairs.csv")
        for part in new:
            was = sorted((float(q["growth"]), float(q["im"])) for q in table if int(q["index"]) == part[0][0]); now = sorted((float(q[3]), float(q[4])) for q in part)
            move = max((abs(complex(*a) - complex(*b)) for a, b in zip(was, now)), default=9.0); print(f"index {part[0][0]}: largest move from the table {move:.1e}")
            if len(was) != len(now) or move > 1e-6: bad.append(f"index {part[0][0]} moves with the length of the series")
    elif not MUT:
        name = "no_echo_lower_pairs.csv"; keep = [q for q in ([tuple(q.values()) for q in rows(name)] if os.path.exists(path(name)) else []) if int(q[0]) not in js]
        allrows = sorted(keep + [tuple(map(str, q)) for part in new for q in part], key=lambda q: (int(q[0]), float(q[3]), float(q[4])))
        with open(path(name), "w", newline="") as h: csv.writer(h, lineterminator="\n").writerows([("index", "K", "r", "growth", "im", "winding", "largest_step")] + allrows)
    print("PASS" if not bad else "FAIL: " + "; ".join(bad)); return int(bool(bad))


# ---------------------------------------------------------------- the center past y = -1
class Center:
    """c = sqrt(C) and F, dC/dy = F^2, integrated from the center's series at y = -0.4 along straight segments (float64, scipy DOP853)"""

    def __init__(self, j):
        import numpy as np
        ctx.prec = 700; M, _ = modes_module(); r = arb(TEXT[j]); ph, c, ic, f, ka, dk, kk = [arb(0)], [arb(1)], [], [], [], [], []
        for k in range(90):
            ic.append(arb(1) if k == 0 else -M.cv(c, ic, k, 1)); f.append(r if k == 0 else -2 * k * ph[k]); ka.append(M.cv(f, ic, k)); dk.append(-(1 + 2 * k) * ka[k])
            ph.append(M.cv(dk, ic, k) / (k + 1)); kk.append(M.cv(ka, ka, k)); c.append(M.cv(kk, c, k) / (k + 1))
        co = np.array([float((c[k] / (2 * r * r) ** k).mid()) for k in range(90)]); self.np = np; self.r = float(r); self.y0 = -0.4
        c0 = np.polyval(co[::-1], self.y0); d0 = np.polyval((co[1:] * np.arange(1, 90))[::-1], self.y0); self.s0 = np.array([c0, np.sqrt(2 * c0 * d0)], dtype=complex)

    def rhs(self, y, v):
        c, F = v; C = c * c
        return self.np.array([F * F / (2 * c), self.r**2 * C * (F - 1) / (2 * y * y) - F / (2 * y) + F**3 / (2 * C)])

    def leg(self, a, b, v, dense=False):
        from scipy.integrate import solve_ivp
        out = solve_ivp(lambda t, w: (b - a) * self.rhs(a + t * (b - a), w), (0, 1), v, method="DOP853", rtol=1e-12, atol=1e-15, dense_output=dense)
        if not out.success: raise SystemExit(f"integration to {b} failed")
        return out.y[:, -1], out.sol

    def at(self, *points):
        a, v = self.y0, self.s0
        for b in points: v = self.leg(a, b, v)[0]; a = b
        return v


def beyond():
    bad = []
    for j in (10, 20, 39):
        S = Center(j); got = [S.at(*p)[0] ** 2 for p in ((-1.5,), (-1 + 0.5j, -1.5), (-1 - 0.5j, -1.5))]
        if MUT == "line": got = [complex(-0.5)] * 3
        ok = max(abs(v - got[0]) for v in got) < 1e-8 and got[0].real > 0 and abs(got[0] + 0.5) > 0.4
        print(("ok  " if ok else "FAIL") + f" index {j}: C at y = -1.5 along the axis, above and below: " + ", ".join(f"{v.real:.6f}{v.imag:+.0e}i" for v in got) + "; 1 + y = -0.5")
        if not ok: bad.append(f"index {j}")
    print("PASS" if not bad else "FAIL: " + ", ".join(bad)); return int(bool(bad))


def turning():
    """the nearest pair of turning points C = 4 mu y at index 20: what its integral takes off the pole term, against what the computed modes need"""
    import numpy as np
    S = Center(20); r = R[20]; yt = -1.05 + 0.6j; nodes, weights = np.polynomial.legendre.leggauss(80); nodes = (nodes + 1) / 2; weights = weights / 2
    comp = {int(q["k"]): float(q["computed"]) - 2 for q in rows("no_echo_lower_next.csv") if q["formula"] == "lower" and q["index"] == "20" and float(q["im"]) == 0}
    table = []; bad = []
    for k in (1, 3, 5, 8, 10):
        mu = comp[k] / r**2
        for _ in range(60):
            c, F = S.at(yt); step = (c * c - 4 * mu * yt) / (F * F - 4 * mu); step *= min(1, 0.08 / max(abs(step), 1e-30)); yt -= step
            if abs(step) < 1e-10: break
        else: raise SystemExit(f"no turning point at k = {k}")
        cuts = []
        for base in (yt.real, yt.real + 0.15):                                   # y = base + (1 - u^2)(yt - base) takes out the square root at yt
            v = S.at(base); sol = S.leg(base, yt, v, True)[1]; total = 0; last = np.sqrt(v[0] ** 2 - 4 * mu * base)
            for u, w in zip(nodes[::-1], weights[::-1]):
                t = 1 - u * u; y = base + t * (yt - base); c = sol(t)[0]; q = np.sqrt(c * c - 4 * mu * y); q = -q if abs(q - last) > abs(q + last) else q; last = q
                total += w * 2 * u * c * q / y**2 * (yt - base)
            cuts.append(r * r / (2 * np.pi) * abs(total.imag) * (5 if MUT == "scale" else 1))
        need = r * r * (1 - 2 * mu) / 2 - R[20 - k] ** 2 / 2; table.append((k, cuts[0], need))
        print(f"k {k:2d}: turning point {yt.real:+.4f} {yt.imag:+.4f}i, its integral {cuts[0]:.4f} (other path {cuts[1] - cuts[0]:+.0e}), the mode needs {need:.4f}")
        if abs(cuts[1] - cuts[0]) > 1e-8: bad.append(f"paths at k = {k}")
    if not (max(c for _, c, _ in table) < 0.5 and table[-1][2] > 1.5): bad.append("sizes")
    print("PASS: the integral stays under 0.5 while the modes need more than 1.5" if not bad else "FAIL: " + ", ".join(bad)); return int(bool(bad))


# ---------------------------------------------------------------- finite D
def finite():
    """the simplest carry-over to finite D, growth = (1 - r^2/n)(k + 1) with n = D - 2 and k = 1 .. j, against the stored modes"""
    worst = {}
    for q in rows("no_echo_modes.csv"):
        if q["D"] not in ("12", "22") or int(q["j"]) < 1: continue
        D, j, r = int(q["D"]), int(q["j"]), float(q["r"]); got = sorted(v for v in map(float, q["real_rates"].split()) if v > 1.01)
        f = [(1 - (0 if MUT == "inf" else r * r / (D - 2))) * (k + 1) for k in range(1, j + 1)]
        if len(got) != j: print(f"D {D} index {j}: {len(got)} stored modes above 1, {j} expected"); return 1
        worst[D, j] = max(abs(a - b) for a, b in zip(f, got)); print(f"D {D} index {j}: largest miss {worst[D, j]:.4f}")
    high = max(worst.values()); ok = 0.05 < high < 0.2
    print(("PASS" if ok else "FAIL") + f": the bar of 0.05 is missed, largest miss {high:.4f}"); return int(not ok)


# ---------------------------------------------------------------- the comparison
def spectra():
    """index -> computed modes above growth 2.5, the stored ones up to index 10 and those of pairs from 11"""
    d = {}
    for q in rows("no_echo_lower_modes.csv"):
        j = int(q["index"])
        if j <= 10 and float(q["growth"]) > 2.5: d.setdefault(j, []).append(complex(float(q["growth"]), float(q["im"])))
    for j, v in d.items():                                                        # the stored list holds one row of each pair twice: make them conjugates
        seen = set()
        for i, z in enumerate(v):
            if z.imag:
                if z in seen: v[i] = z.conjugate()
                seen.add(z)
    if os.path.exists(path("no_echo_lower_pairs.csv")):
        for q in rows("no_echo_lower_pairs.csv"): d.setdefault(int(q["index"]), []).append(complex(float(q["growth"]), float(q["im"])))
    return d


def predict(j, m, kind):
    r = R[j]
    if kind == "lower":
        n = m + 1 if MUT == "lower" else m
        return 2 + R[n] * (r - R[n])
    x = top_x(j, m, r)
    return 2 + r * r * x * (1 - x) * (1 if MUT != "branch" else (1 + x) / (1 - x + 1e-9))


def compare():
    out = []; worst = {}; bad = []
    for j, v in sorted(spectra().items()):
        if j < 2: continue
        v = sorted(v, key=lambda z: (z.real, z.imag))
        if len(v) != j - 1: bad.append(f"count {j}"); continue
        for kind in ("lower", "top"):
            f = sorted((predict(j, m, kind), m) for m in range(1, j))
            for (p, m), z in zip(f, v):
                out.append((j, kind, m, j - m, f"{top_x(j, m, R[j]) if kind == 'top' else R[m] / R[j]:.6f}", f"{p:.6f}", f"{z.real:.6f}", f"{z.imag:.6f}", f"{p - z.real:+.6f}"))
            worst[j, kind] = max(abs(complex(p - z.real, z.imag)) for (p, m), z in zip(f, v))
    top = rows("no_echo_lower_top.csv")
    for q in top:
        j, k, nu = int(q["index"]), int(q["k"]), float(q["nu"]); m = j - k; r = float(q["r"])
        for kind in ("lower", "top"):
            if kind == "lower" and m + (MUT == "lower") not in R: continue
            p = predict(j, m, kind) if kind == "lower" else 2 + r * r * (lambda x: x * (1 - x) * (1 if MUT != "branch" else (1 + x) / (1 - x)))(math.sqrt(1 - 2 * k / r**2))
            out.append((j, kind + "_high", m, k, f"{ex(nu, r):.6f}", f"{p:.6f}", f"{2 + nu:.6f}", "0.000000", f"{p - 2 - nu:+.6f}"))
    one_down = [abs(float(o[8])) for o in out if o[1] == "top_high" and o[3] == 1]
    print(f"top formula one level below the own field, indexes 10 to 73: largest miss {max(one_down):.4f}")
    if max(one_down) > 0.01: bad.append("top formula at k = 1")
    for j in sorted({j for j, _ in worst}): print(f"index {j:2d}: largest miss, lower formula {worst[j, 'lower']:.4f}, top formula {worst[j, 'top']:.4f}")
    # which two lower solutions make each complex pair, and how close their formula values are
    near_real, pairs_at = [], []
    for j in sorted({o[0] for o in out if o[1] == "lower"}):
        q = [o for o in out if o[0] == j and o[1] == "lower"]
        for a, b in zip(q, q[1:]):
            gap = float(b[5]) - float(a[5]); cx = float(a[7]) != 0 and a[6] == b[6]
            if cx: pairs_at.append((j, a[2], b[2], float(a[6]), abs(float(a[7])), gap))
            elif float(a[7]) == 0 and float(b[7]) == 0: near_real.append((gap, j, a[2], b[2]))
    for j, m, n, g, im, gap in pairs_at: print(f"pair at index {j:2d}: lower {m} and {n}, growth {g:.4f} +- {im:.4f} i, formula values {gap:.4f} apart")
    if pairs_at:
        widest = max(p[5] for p in pairs_at); below = [r for r in near_real if r[0] < widest]
        print(f"{len(pairs_at)} pairs, formula gaps {min(p[5] for p in pairs_at):.4f} to {widest:.4f}; {len(below)} neighbouring real modes have a smaller gap than {widest:.4f}, the smallest {min(near_real)[0]:.4f}")
    # the top formula's residual over r^2 at x = 0.9: it would go to 0 if the formula were the leading order there
    limit = []
    for j in (29, 43, 73):
        q = sorted((ex(float(t["nu"]), float(t["r"])), 1 - ex(float(t["nu"]), float(t["r"])) ** 2 - 2 * int(t["k"]) / float(t["r"]) ** 2) for t in top if int(t["index"]) == j)
        for (a, u), (b, v) in zip(q, q[1:]):
            if a <= 0.9 < b:
                limit.append((j, (u + (v - u) * (0.9 - a) / (b - a)) / 2)); print(f"x = 0.90, index {j}: (1 - x^2)/2 - k/r^2 = {limit[-1][1]:+.6f}")
    # the lower formula at one place x = 0.85 of the spectrum: E = r^2 (x^2 - (r_m/r_j)^2)/2 against r^2
    pts = []
    for j in (10, 15, 29, 43):
        q = sorted((float(o[4]), float(o[8]), o[2]) for o in out if o[0] == j and o[1] == ("lower" if j <= 15 else "lower_high"))
        if j <= 15:                                                               # column 4 holds r_m/r_j there: take x of the computed mode
            q = sorted((ex(float(o[6]) - 2, R[j]), float(o[8]), o[2]) for o in out if o[0] == j and o[1] == "lower" and float(o[7]) == 0)
        for (a, _, m), (b, _, n) in zip(q, q[1:]):
            if a <= 0.85 < b:
                E = [R[j] ** 2 * (xx * xx - (R[mm] / R[j]) ** 2) / 2 for xx, mm in ((a, m), (b, n))]; pts.append((R[j] ** 2, E[0] + (E[1] - E[0]) * (0.85 - a) / (b - a), j))
    for r2, E, j in pts: print(f"x = 0.85, index {j}: r^2 = {r2:.2f}, N(x) - r_m^2/2 = {E:+.4f}, over r^2 {E / r2:+.5f}")
    grow = len(pts) == 4 and all(abs(b[1]) > 1.3 * abs(a[1]) for a, b in zip(pts, pts[1:])); one = not grow
    print("the miss of the lower formula at x = 0.85 " + ("does NOT grow with r" if one else "grows with r at every step: it is not one function of r_m/r_j"))
    if not grow: bad.append("growth")
    ref = {j: max(abs(complex(float(q["miss"]), float(q["im"]))) for q in rows("no_echo_lower.csv") if int(q["index"]) == j and q["lower"] != q["index"]) for j in range(2, 11)}
    for j in range(2, 11):
        if abs(worst.get((j, "lower"), 9) - ref[j]) > 2e-5: bad.append(f"index {j}: the stored table has {ref[j]:.6f}")
    for j in (8, 9, 10, 15, 20):
        if (j, "top") in worst: print(f"bar, index {j:2d}: " + (f"{worst[j, 'lower']:.4f} -> {worst[j, 'top']:.4f}, factor {worst[j, 'lower'] / worst[j, 'top']:.2f}"))
    if not MUT:
        with open(path("no_echo_lower_next.csv"), "w", newline="") as h: csv.writer(h, lineterminator="\n").writerows([("index", "formula", "lower", "k", "x", "value", "computed", "im", "miss")] + out)
    print("PASS" if not bad else "FAIL: " + ", ".join(bad)); return int(bool(bad))


if __name__ == "__main__":
    sys.exit(dict(center=center, exponent=exponent, straight=straight, planted=planted, modes=modes, pairs=pairs, finite=finite, beyond=beyond, turning=turning, compare=compare)[CMD]())
