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
    python3 limit_second.py check [--mutate=M]     the checks; exit 1 when one fails.  M: below, nocone, shift, pole, eik, wavy
    python3 limit_second.py g --csv=FILE [--procs=1]   the responses g_s(x), g_p(x) of F to the formal first correction:
        Delta sqrt(n) = F (1 + [g_s + g_p (ln w + c)] / sqrt(k)), size part g_s and phase part per unit of ln w + c
    python3 limit_second.py data --csv=FILE        the solved periods against F and the correction (needs numpy, scipy; reads data/limit_second_g.csv)
    python3 limit_second.py table --csv=FILE [--procs=4] [--dps=20]     x, F (and b0, m, S*), 41 values from 0.005 to 5.
        Written from this directory:  python3 limit_second.py table --csv=data/limit_second.csv
        and  python3 limit_second.py g --csv=data/limit_second_g.csv --procs=3
        and  python3 limit_second.py data --csv=data/limit_second_data.csv

The contour is the method (no principal value, no Gauss-Legendre panels); Im I is also the residues, which `check` compares.
Needs mpmath (no numpy, no long double)."""
import argparse
import csv
import math
import os
import multiprocessing as mpr
import sys

import mpmath as mp

MUT = ""
HFAC = 0.4
HERE = os.path.dirname(os.path.abspath(__file__))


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


def data(gcsv, out):
    """The solved periods against F and the first correction (numpy and scipy, through step_scaling.py).  Per x: g(k) =
    (Delta sqrt(n)/F - 1) sqrt(k) for the solutions 3 to 11 at D = k/x + 2, and the slope of g against ln k over k = 5..11;
    at D = infinity the same slope from omega^2 = a k + c0 + sqrt(k)(b0 + b1 ln k), solutions 12 to 100, a = 8/C2'(0)."""
    import numpy as np
    sys.path.insert(0, HERE)
    import step_scaling as ss
    T = ss.periods(); rows = []; g = {float(r["x"]): r for r in csv.DictReader(open(gcsv))}
    print("x      F      g_s     g_p/2 (predicted slope of g in ln k)   observed slope, k=5..11   g(k=3), g(k=11)   F from 3 terms in k^-1/2, k=5..11")
    for x, r in sorted(g.items()):
        F = float(r["F"]); v = {k: ss.at(T, k, k / x + 2) * math.sqrt(k / x) for k in range(3, 12) if ss.inside(T, k, k / x + 2)}
        gk = {k: (w / F - 1) * math.sqrt(k) for k, w in v.items()}
        use = [k for k in gk if k >= 5]
        f3 = float(np.linalg.lstsq(np.array([[1, k ** -.5, 1 / k] for k in use]), np.array([v[k] for k in use]), rcond=None)[0][0]) if len(use) >= 4 else float("nan")
        for k in gk: rows.append([x, k, v[k], F, gk[k], f3])
        if len(use) >= 4:
            sl = np.polyfit([math.log(k) for k in use], [gk[k] for k in use], 1)[0]
            print(f"{x:5.3f} {F:7.3f} {float(r['g_s']):+7.3f} {float(r['g_p']) / 2:+9.4f} {sl:+14.4f}   {gk.get(3, float('nan')):+.3f} {gk.get(11, float('nan')):+.3f}   {f3:.3f} ({100 * (f3 / F - 1):+.1f}%)")
    B, S0 = core(beta_c()); a = float(8 / mp.diff(lambda s: C2(s, B, S0), 0))
    w = {int(r["solution"]): float(r["omega"]) for r in csv.DictReader(open(f"{HERE}/data/ladder_law_states.csv"))}
    ks = [k for k in sorted(w) if k >= 12]
    A = np.array([[1, math.sqrt(k), math.sqrt(k) * math.log(k)] for k in ks]); y = np.array([w[k] ** 2 - a * k for k in ks])
    c = np.linalg.lstsq(A, y, rcond=None)[0]; c2 = np.linalg.lstsq(A[:, :2], y, rcond=None)[0]
    print(f"D = infinity, solutions 12 to 100, a = {a:.5f}: g0 = {-c[1] / (2 * a):+.3f}, slope in ln k = {-c[2] / (2 * a):+.4f} (rms {np.sqrt(np.mean((A @ c - y) ** 2)):.4f});"
          f" without the log term g0 = {-c2[1] / (2 * a):+.3f} (rms {np.sqrt(np.mean((A[:, :2] @ c2 - y) ** 2)):.4f})")
    rows.append([0, 0, 0, 0, -c[2] / (2 * a), 0])
    with open(out, "w", newline="") as fh:
        wr = csv.writer(fh); wr.writerow(["x", "k", "delta_sqrt_n", "F", "g", "F_fit3"]); wr.writerows([f"{v:.10g}" if i != 1 else str(int(v)) for i, v in enumerate(r)] for r in rows)
    print(f"wrote {out}")


def beta_c():
    """The shape at which Re of the finite part at n = infinity vanishes (m -> 0)."""
    f = lambda b: mp.quad(lambda S: C2(S, *core(b)) / (4 * S * S), [mp.mpf(-core(b)[1]), mp.mpc(-core(b)[1] / 2, core(b)[1] * .3), mp.mpc(core(b)[1] / 2, core(b)[1] * .3), 5 * core(b)[1]]).real \
        + mp.quad(lambda S: C2(S, *core(b)) / (4 * S * S), [5 * core(b)[1], mp.inf]).real
    return mp.findroot(f, mp.mpf("0.0275"), tol=1e-12)


def eikonal_residual(w, m, v):
    """The tail ODE for c = const, v (2T+1+i w)(2T+2+i w) Y = 2 (2T+n-1) T Y with n = w^2/(2m) (exact, hypergeometric,
    a = (1+i w)/2, b = 1+i w/2, c = (n+1)/2), against Y = exp(-Lambda), T Y/Y = n/(2(v-1)): the residual over n^2/(v-1)."""
    n = w * w / (2 * m); lam = 1j * w; a = 1 + lam; b = 2 + lam
    sg = -1 if MUT == "eik" else 1
    tau = n / (2 * (v - sg)); Tt = -n * v / (2 * (v - sg) ** 2)
    R = (v - 1) * 4 * (Tt + tau ** 2) + 2 * v * (a + b) * tau + v * a * b - 2 * (n - 1) * tau
    return abs(R / (n * n / (v - 1)))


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

    def c0():  # the eikonal against the exact tail ODE: the residual falls like 1/w
        r = [eikonal_residual(mp.mpf(w), mp.mpf("0.06"), mp.mpf("2.5")) for w in (40, 160, 640)]
        ok("eikonal residual falls like 1/w (ratios 4 and 4)", abs(r[0] / r[1] - 4) < 0.1 and abs(r[1] / r[2] - 4) < 0.1 and r[2] < 2e-3,
           f"{mp.nstr(r[0], 4)} {mp.nstr(r[1], 4)} {mp.nstr(r[2], 4)}")

    def c6():  # S - m C^2 has one positive root, so the cone is one pole
        cnt = []
        for b0, m in (("0.02144", "0.0165"), ("0.01057", "0.0458"), ("0.002216", "0.0638"), ("4.5e-5", "0.0464")):
            B, S0 = core(mp.mpf(b0)); m = mp.mpf(m)
            wav = (lambda S: 1 + mp.mpf("0.9") * mp.sin(40 * mp.log(S))) if MUT == "wavy" else (lambda S: 1)
            g = [mp.exp(mp.mpf(t) / 12) for t in range(-100, 100)]
            v = [S - m * C2(S, B, S0) * wav(S) for S in g]
            cnt.append(sum(1 for a, b in zip(v, v[1:]) if a * b < 0))
        ok("one positive root of S - m C^2 at four (b0, m)", cnt == [1, 1, 1, 1], cnt)

    def c1():  # n = infinity: shape number and the step of w^2 (LADDER_LAW.md: 0.02752 and 1.895, tail form)
        bc = beta_c(); B, S0 = core(bc); d0 = mp.diff(lambda s: C2(s, B, S0), 0)
        ok("n=inf shape number 0.02752", abs(bc - mp.mpf("0.02752")) < 3e-5, mp.nstr(bc, 6))
        ok("n=inf step of w^2, 8/C2'(0), 1.895", abs(8 / d0 - mp.mpf("1.895")) < 0.003, mp.nstr(8 / d0, 6))

    def c2():  # height of the path: no pole between the path and the axis except 0 and S*
        b0 = mp.mpf("0.003")
        Ia = contour_I(b0, mp.mpf("0.06"), 0.2)[0]; Ib = contour_I(b0, mp.mpf("0.06"), 0.7)[0]
        ok("path height 0.2 against 0.7", abs(Ia - Ib) < 1e-9, mp.nstr(abs(Ia - Ib), 3))
        m = solve_m(b0, mp.mpf("0.06"))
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

    for fn in (c0, c6, c1, c2, c3, c4, c5):
        run(fn)
        if MUT and bad:
            break
    return 1 if bad else 0


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["point", "check", "table", "g", "data"])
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
    elif a.cmd == "data":
        if not a.csv: sys.exit("data needs --csv=FILE")
        data(f"{HERE}/data/limit_second_g.csv", a.csv)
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
