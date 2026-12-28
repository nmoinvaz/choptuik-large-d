#!/usr/bin/env python3
"""limit_second.py: the curve F(x), Delta*sqrt(n) = F(k/n), n = D - 2, k and n -> infinity (#1326), second derivation.

Written from the field equations of series_state_check.py, not from the notes' text (notes/LIMIT_CURVE_SECOND.md).
With S = w^2 u/2, m = w^2/(2n) = 2 pi^2/F^2 and C(S) the mean of c over a period of the center's curve, a disturbance
exp(-Lambda) has Lambda' du = -w^2 C^2 dS / (4 S (S - m C^2)): poles at the center S = 0 and at the light cone
S* = m C(S*)^2.  The center curve is the exact family of LADDER_LAW.md step 1,
C^2(S) = 2/(pi^2 B) K(-1/(exp(4B(S+S0)) - 1))^2 with C(0) = 1, one number b0 = 2 B S0 (tanh b0 = shape number).  The two conditions, with I the
integral of C^2/(4S(S - mC^2)) from -S0 to infinity along a path above both poles:

    Re I = 0         (sizes equal)          x = k/n = -m Im I / pi        (phases differ by 2 pi per solution)

    python3 limit_second.py point --x=0.2          b0, m, F, S* at one x
    python3 limit_second.py check [--mutate=M]     the checks; exit 1 when one fails.  M: below, nocone, shift, pole
    python3 limit_second.py g --csv=FILE [--procs=1]   the responses g_s(x), g_p(x) of F to the formal first correction:
        Delta sqrt(n) = F (1 + [g_s + g_p (ln w + c)] / sqrt(k)), size part g_s and phase part per unit of ln w + c
    python3 limit_second.py table --csv=FILE [--procs=4] [--dps=20]     x, F (and b0, m, S*), 41 values from 0.005 to 5.
        Written from this directory:  python3 limit_second.py table --csv=data/limit_second.csv

The contour is the method (no principal value, no Gauss-Legendre panels); Im I is also the residues, which `check` compares.
Needs mpmath (no numpy, no long double)."""
import argparse
import csv
import math
import multiprocessing as mpr
import sys

import mpmath as mp

MUT = ""
HFAC = 0.4


def core(b0):
    """B and S0 of the curve with shape number tanh(b0) and C(0) = 1."""
    B = 2 / mp.pi ** 2 * mp.ellipk(-1 / mp.expm1(2 * b0)) ** 2
    return B, b0 / (2 * B)


def C2(S, B, S0):
    """C(S)^2, analytic in S above the real axis up to the zigzag at S0 + S = i pi / (2B)."""
    return 2 / (mp.pi ** 2 * B) * mp.ellipk(-1 / mp.expm1(4 * B * (S + S0))) ** 2


def cone(m, B, S0):
    """The smallest positive root of S = m C(S)^2 (bisection: g(0) < 0)."""
    g = lambda S: S - m * C2(S, B, S0)
    lo, hi = mp.mpf(0), m * mp.mpf("1.2")
    while g(hi) < 0:
        lo, hi = hi, hi * 1.5
    for _ in range(int(mp.mp.prec * 1.1) + 5):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if g(mid) < 0 else (lo, mid)
    return (lo + hi) / 2


def contour_I(b0, m, hfac=None):
    """I and the cone: the integral of f = C^2/(4S(S - mC^2)) from -S0 to infinity above the poles at 0 and S*."""
    hfac = HFAC if hfac is None else hfac
    B, S0 = core(b0)
    Ss = cone(m, B, S0)
    sgn = -1 if MUT == "below" else 1
    mm = m * (2 if MUT == "shift" else 1)
    if MUT == "nocone":
        f = lambda S: C2(S, B, S0) / (4 * S * S)
    else:
        f = lambda S: C2(S, B, S0) / (4 * S * (S - mm * C2(S, B, S0)))
    href = min(Ss, S0, mp.pi / (2 * B))
    h = sgn * hfac * href
    if MUT == "pole":
        f0 = f
        f = lambda S: f0(S) / (S - 0.35j * href)
    T = max(5 * S0, 4 * Ss)
    xs = sorted({-S0 / 2, -4 * Ss, -Ss, mp.mpf(0), Ss, 4 * Ss, 2 * Ss + S0})
    xs = [v for v in xs if v >= -S0 / 2]
    path = [mp.mpf(-S0)] + [mp.mpc(v, h) for v in xs] + [mp.mpf(T)]
    tot = mp.quad(f, path, maxdegree=8) + mp.quad(f, [T, mp.inf])
    return tot, Ss, B, S0


def x_of(m, I):
    return -m * I.imag / mp.pi


def x_residues(b0, m, Ss, B, S0):
    """x from the two residues: (m/4) C2'(S*)/(1 - m C2'(S*))."""
    d = mp.diff(lambda s: C2(s, B, S0), Ss)
    return m / 4 * d / (1 - m * d)


def solve_m(b0, m0, eps=None):
    """The m with Re I = -eps(m) at shape b0 (Re I falls with m): bracket from m0, then Illinois."""
    f = lambda m: contour_I(b0, m)[0].real + (eps(m) if eps else 0)
    lo = hi = m0
    f0 = f(m0)
    if f0 > 0:
        flo, fhi = f0, None
        while fhi is None or fhi > 0:
            lo = hi; flo = f0 if fhi is None else fhi
            hi = hi * mp.mpf("1.3"); fhi = f(hi)
            if hi > 20:
                raise ValueError("no zero in m")
        a, fa, b, fb = lo, flo, hi, fhi
    else:
        fhi = f0
        fl = None
        while fl is None or fl < 0:
            hi = lo; fhi = f0 if fl is None else fl
            lo = lo / mp.mpf("1.3"); fl = f(lo)
            if lo < mp.mpf(10) ** -12:
                raise ValueError("no zero in m")
        a, fa, b, fb = lo, fl, hi, fhi
    tol = mp.mpf(10) ** (-(mp.mp.dps - 8))
    side = 0
    for _ in range(60):
        c = (a * fb - b * fa) / (fb - fa)
        fc = f(c)
        if abs(fc) < tol * 10 or abs(b - a) < tol * c:
            return c
        if fc * fb > 0:
            b, fb = c, fc
            if side == -1: fa /= 2
            side = -1
        else:
            a, fa = c, fc
            if side == 1: fb /= 2
            side = 1
    return c


def at_beta(b0, mg, eps=None):
    m = solve_m(b0, mg, eps)
    I, Ss, B, S0 = contour_I(b0, m)
    return m, x_of(m, I), Ss, I, B, S0


L_C = -mp.log(mp.mpf("0.02752"))


def guess_ell(x):
    """A rough start for ell = ln(1/b0) from the first runs; the secant corrects it."""
    pts = [(0.0, L_C), (0.0255, 3.912), (0.084, 4.605), (0.146, 5.298), (0.233, 6.215), (0.373, 7.601),
           (0.469, 8.517), (0.619, 9.903), (1.113, 13.816)]
    if x >= pts[-1][0]:
        return mp.mpf(pts[-1][1] + (x - pts[-1][0]) / 0.126)
    for (x0, l0), (x1, l1) in zip(pts, pts[1:]):
        if x0 <= x <= x1:
            return mp.mpf(l0 + (l1 - l0) * (x - x0) / (x1 - x0))


def guess_m(x):
    return mp.mpf(min(0.947 * x, 0.06) if x < 0.06 else 0.06)


def at_x(x, dps=None, lam=0, wsize=0, wphase=0):
    """b0, m, F, S* with k/n = x.  lam = 1/sqrt(k) with the first correction of the formal conditions:
    size  Re I = -wsize (pi/2)/w,   phase  x = x0(b0, m) - wphase (m/(pi w)),   w = sqrt(2 m n) = sqrt(2 m/x)/lam;
    at lam = 0 the leading order, the curve F(x)."""
    if dps: mp.mp.dps = dps
    x = mp.mpf(x); lam = mp.mpf(lam)
    st = {"m": guess_m(x)}
    eps = (lambda m: wsize * lam * mp.pi / 2 * mp.sqrt(x / (2 * m))) if lam else None
    dx = (lambda m: wphase * lam / mp.pi * mp.sqrt(m * x / 2)) if lam else (lambda m: 0)
    def X(ell):
        m, xx, *_ = at_beta(mp.exp(-ell), st["m"], eps)
        st["m"] = m
        return xx - dx(m)
    l0 = guess_ell(float(x))
    ell = mp.findroot(lambda l: X(l) - x, (l0, l0 + mp.mpf("0.05")), solver="secant", tol=mp.mpf(10) ** (-(mp.mp.dps - 6)) * x, maxsteps=40)
    b0 = mp.exp(-ell)
    m, xx, Ss, I, B, S0 = at_beta(b0, st["m"], eps)
    xx -= dx(m)
    return {"x": x, "F": 2 * mp.pi / mp.sqrt(2 * m), "b0": b0, "m": m, "Sstar": Ss, "xres": x_residues(b0, m, Ss, B, S0), "xc": xx}


def xgrid():
    return [mp.mpf("0.005") * mp.mpf(1000) ** (mp.mpf(i) / 40) for i in range(41)]


def _job(args):
    x, dps = args
    mp.mp.dps = dps
    r = at_x(x)
    return [float(r[k]) for k in ("x", "F", "b0", "m", "Sstar")]


def _gjob(args):
    x, dps = args
    mp.mp.dps = dps
    lam = mp.mpf("1e-3")
    r0 = at_x(x); rs = at_x(x, lam=lam, wsize=1); rp = at_x(x, lam=lam, wphase=1)
    F0 = r0["F"]
    return [float(x), float(F0), float((rs["F"] - F0) / (lam * F0)), float((rp["F"] - F0) / (lam * F0)), float(r0["m"])]


def beta_c():
    """The shape at which Re of the finite part at n = infinity vanishes (m -> 0)."""
    f = lambda b: mp.quad(lambda S: C2(S, *core(b)) / (4 * S * S), [mp.mpf(-core(b)[1]), mp.mpc(-core(b)[1] / 2, core(b)[1] * .3), mp.mpc(core(b)[1] / 2, core(b)[1] * .3), 5 * core(b)[1]]).real \
        + mp.quad(lambda S: C2(S, *core(b)) / (4 * S * S), [5 * core(b)[1], mp.inf]).real
    return mp.findroot(f, mp.mpf("0.0275"), tol=1e-12)


def check():
    mp.mp.dps = 20
    bad = []

    def ok(name, cond, val):
        print(f"  {'ok  ' if cond else 'FAIL'} {name}: {val}", flush=True)
        if not cond: bad.append(name)

    def run(fn):
        try:
            fn()
        except Exception as e:
            ok(fn.__name__, False, f"raised {type(e).__name__}: {e}")

    def c1():  # n = infinity: shape number and the step of w^2 (LADDER_LAW.md: 0.02752 and 1.895, tail form)
        bc = beta_c(); B, S0 = core(bc); d0 = mp.diff(lambda s: C2(s, B, S0), 0)
        ok("n=inf shape number 0.02752", abs(bc - mp.mpf("0.02752")) < 3e-5, mp.nstr(bc, 6))
        ok("n=inf step of w^2, 8/C2'(0), 1.895", abs(8 / d0 - mp.mpf("1.895")) < 0.003, mp.nstr(8 / d0, 6))

    def c2():  # height of the path: no pole between the path and the axis except 0 and S*
        b0 = mp.mpf("0.003"); m = solve_m(b0, mp.mpf("0.06"))
        Ia = contour_I(b0, m, 0.2)[0]; Ib = contour_I(b0, m, 0.7)[0]
        ok("path height 0.2 against 0.7", abs(Ia - Ib) < 1e-9, mp.nstr(abs(Ia - Ib), 3))
        I, Ss, B, S0 = contour_I(b0, m); xc = x_of(m, I); xr = x_residues(b0, m, Ss, B, S0)
        ok("x: contour Im against residues", abs(xc - xr) < 1e-9 and xc > 0, f"{mp.nstr(xc, 10)} {mp.nstr(xr, 10)}")
        ok("Re I = 0 at the solved m", abs(I.real) < 1e-9, mp.nstr(I.real, 3))

    def c3():  # working precision
        r20 = at_x("0.2", 20); r35 = at_x("0.2", 35); mp.mp.dps = 20
        ok("F(0.2) at 20 and 35 digits", abs(r20["F"] - r35["F"]) < 1e-9, f"{mp.nstr(r20['F'], 12)} {mp.nstr(r35['F'], 12)}")

    def c4():  # x -> 0: F sqrt(x) -> 2 pi / sqrt(2 * 4 / C2'(0)) = pi sqrt(C2'(0)/2)
        B, S0 = core(beta_c()); d0 = mp.diff(lambda s: C2(s, B, S0), 0)
        lim = mp.pi * mp.sqrt(d0 / 2); r = at_x("0.001")
        ok("x->0: F sqrt(x) near pi sqrt(C2'(0)/2)", abs(r["F"] * mp.sqrt(r["x"]) / lim - 1) < 0.02,
           f"{mp.nstr(r['F'] * mp.sqrt(r['x']), 6)} against {mp.nstr(lim, 6)}")

    def c5():  # x -> infinity: F - 16 x -> 4 (hand derivation, notes/LIMIT_CURVE_SECOND.md); the miss is 0.166 at x = 5
        r = at_x("5")
        ok("x=5: F - 16 x within 0.3 of 4", abs(r["F"] - 16 * r["x"] - 4) < 0.3, mp.nstr(r["F"] - 16 * r["x"], 6))

    for fn in (c1, c2, c3, c4, c5): run(fn)
    return 1 if bad else 0


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["point", "check", "table", "g"])
    ap.add_argument("--x", default="0.2"); ap.add_argument("--csv"); ap.add_argument("--procs", type=int, default=4)
    ap.add_argument("--dps", type=int, default=20); ap.add_argument("--mutate", default="")
    a = ap.parse_args()
    MUT = a.mutate
    mp.mp.dps = a.dps
    if a.cmd == "point":
        r = at_x(a.x)
        print({k: mp.nstr(v, 12) for k, v in r.items()})
    elif a.cmd == "check":
        sys.exit(check())
    elif a.cmd == "g":
        if not a.csv: sys.exit("g needs --csv=FILE")
        xs = ["0.005", "0.01", "0.02", "0.05", "0.1", "0.15", "0.2", "0.3", "0.5", "1", "2"]
        with mpr.get_context("spawn").Pool(a.procs) as pool:
            rows = pool.map(_gjob, [(x, a.dps) for x in xs], chunksize=1)
        with open(a.csv, "w", newline="") as fh:
            w = csv.writer(fh); w.writerow(["x", "F", "g_s", "g_p", "m"])
            for r in rows: w.writerow([f"{v:.10g}" for v in r])
        print(f"wrote {a.csv}: {len(rows)} rows")
    else:
        if not a.csv: sys.exit("table needs --csv=FILE")
        with mpr.get_context("spawn").Pool(a.procs) as pool:
            rows = pool.map(_job, [(x, a.dps) for x in xgrid()], chunksize=1)
        with open(a.csv, "w", newline="") as fh:
            w = csv.writer(fh); w.writerow(["x", "F", "b0", "m", "Sstar"])
            for r in rows: w.writerow([f"{v:.12g}" for v in r])
        print(f"wrote {a.csv}: {len(rows)} rows")
