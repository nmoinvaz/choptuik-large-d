#!/usr/bin/env python3
"""How B(1)'s threshold estimate ln n0(M) grows with the number of harmonics M (proof/B3_scope.md 8, 9): fits of
a + b M^2, a M^p and a + b M^p by least squares (la.lstsq; for a + b M^p, a and b by la.lstsq at each p and p by a
scan and golden-section search of the sum of squared residuals), the exponent p of a + b M^p through three points
exactly (the last three), and the local exponents ln(y2/y1)/ln(M2/M1). Double precision; the inputs are estimates
(b5_numeric.py zmax --ref), so the fits are numerical evidence about an estimate. With three points a + b M^2 has one
degree of freedom and a + b M^p none; with four, two and one.

    python3 n0_growth.py planted                      the fits on synthetic data with known answers, at M = 1, 3, 5 and
                                                      at M = 1, 3, 5, 7; exit 0 if all pass
    python3 n0_growth.py planted --mutate=col|pow|ratio|pcol
                                                      col: the M^2 column replaced by M; pow: the slope of ln y on
                                                      ln M taken against M; ratio: the three-point exponent solved with
                                                      its last M less 1; pcol: the M^p column of the least-squares
                                                      a + b M^p taken as M^2 at every p. Exit 0 when the planted check
                                                      catches the mutation, 3 when it does not, 2 for an unknown name
    python3 n0_growth.py fit RUN_M1.json RUN_M3.json RUN_M5.json [RUN_M7.json] [--json=out.json]
                                                      the zmax --ref runs at kappa = 0.3: ln n0 with the working Z at
                                                      B(1)'s fraction of Z_max (ln_n0_frac) and at B(1)'s sampled root
                                                      (ln_n0), and 1/Z_max
"""
import json
import math
import sys

import numpy as np
from flint import arb

import la

OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
MUT = OPTS.get("mutate")


def fit_m2(Ms, ys):
    """least squares y = a + b M^2: (a, b, residuals)"""
    col = [float(m) for m in Ms] if MUT == "col" else [float(m * m) for m in Ms]      # MUTATION col
    A = np.array([[1.0, c] for c in col])
    r = la.lstsq(A, np.array(ys, dtype=float), cov=False)
    a, b = (float(v) for v in r.x)
    return a, b, [y - (a + b * c) for y, c in zip(ys, col)]


def fit_pow(Ms, ys):
    """least squares ln y = ln a + p ln M: (a, p, residuals in ln y)"""
    lm = [float(m) for m in Ms] if MUT == "pow" else [la.flog(float(m)) for m in Ms]  # MUTATION pow
    ly = [la.flog(float(y)) for y in ys]
    r = la.lstsq(np.array([[1.0, x] for x in lm]), np.array(ly), cov=False)
    c, p = (float(v) for v in r.x)
    a = float(la.exp(arb(c)).mid())
    return a, p, [v - (c + p * x) for v, x in zip(ly, lm)]


def exponent3(Ms, ys):
    """the p of y = a + b M^p through three points (M1 < M2 < M3): R(p) = (M3^p - M2^p)/(M2^p - M1^p) equals
    (y3 - y2)/(y2 - y1); R increases with p, so bisection on [0.01, 12]. Returns (a, b, p)"""
    m1, m2, m3 = (float(m) for m in Ms)
    if MUT == "ratio":
        m3 = m3 - 1.0                                                                     # MUTATION ratio
    target = (ys[2] - ys[1]) / (ys[1] - ys[0])
    R = lambda p: (la.fpow(m3, p) - la.fpow(m2, p)) / (la.fpow(m2, p) - la.fpow(m1, p))
    lo, hi = 0.01, 12.0
    if not R(lo) < target < R(hi):
        return None
    for _ in range(200):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if R(mid) < target else (lo, mid)
    p = (lo + hi) / 2
    b = (ys[1] - ys[0]) / (la.fpow(m2, p) - la.fpow(m1, p))
    return ys[0] - b * la.fpow(m1, p), b, p


def fit_mp(Ms, ys, plo=0.05, phi=6.0, dp=0.05):
    """least squares y = a + b M^p: for each p, (a, b) by la.lstsq on the columns 1 and M^p (la.fpow_columns); p
    minimizes the sum S(p) of squared residuals, found on a grid of step dp in [plo, phi] and refined by golden-section
    search on the grid's bracket. Returns (a, b, p, residuals, S), or None if the minimum is at an end of the grid"""
    u = np.array([float(m) for m in Ms])
    y = np.array(ys, dtype=float)

    def solve(p):
        (col,) = la.fpow_columns(u, [2.0 if MUT == "pcol" else p])                          # MUTATION pcol
        r = la.lstsq(np.array([[1.0, float(c)] for c in col]), y, cov=False)
        a, b = (float(v) for v in r.x)
        res = [float(v) for v in y - (a + b * col)]
        return a, b, res, sum(v * v for v in res)

    grid = [plo + k * dp for k in range(int(round((phi - plo) / dp)) + 1)]
    S = [solve(p)[3] for p in grid]
    k = min(range(len(grid)), key=lambda i: S[i])
    if k in (0, len(grid) - 1):
        return None
    lo, hi = grid[k - 1], grid[k + 1]
    g = (math.sqrt(5) - 1) / 2
    x1, x2 = hi - g * (hi - lo), lo + g * (hi - lo)
    s1, s2 = solve(x1)[3], solve(x2)[3]
    while hi - lo > 1e-12:
        if s1 <= s2:
            hi, x2, s2 = x2, x1, s1
            x1 = hi - g * (hi - lo)
            s1 = solve(x1)[3]
        else:
            lo, x1, s1 = x1, x2, s2
            x2 = lo + g * (hi - lo)
            s2 = solve(x2)[3]
    p = (lo + hi) / 2
    a, b, res, s = solve(p)
    return a, b, p, res, s


def local_exponents(Ms, ys):
    """ln(y_{i+1}/y_i)/ln(M_{i+1}/M_i) for each pair of neighbouring points"""
    return [(la.flog(float(y2)) - la.flog(float(y1))) / (la.flog(float(m2)) - la.flog(float(m1)))
            for m1, m2, y1, y2 in zip(Ms, Ms[1:], ys, ys[1:])]


def dof(n):
    return f"{n} degree{'' if n == 1 else 's'} of freedom"


def report(name, Ms, ys):
    a, b, res = fit_m2(Ms, ys)
    ap, p, resp = fit_pow(Ms, ys)
    e3 = exponent3(Ms[-3:], ys[-3:])
    mp_ = fit_mp(Ms, ys) if len(Ms) > 3 else None
    loc = local_exponents(Ms, ys)
    print(f"{name}: values " + ", ".join(f"{y:.6g} (M = {m})" for m, y in zip(Ms, ys)))
    print(f"   a + b M^2: a = {a:.6g}, b = {b:.6g}; residuals " + ", ".join(f"{v:+.4g}" for v in res)
          + f" (largest {max(abs(v) for v in res) / max(ys):.2%} of the largest value; {dof(len(Ms) - 2)})")
    print(f"   a M^p: a = {ap:.6g}, p = {p:.6g}; residuals in ln y " + ", ".join(f"{v:+.4g}" for v in resp))
    print("   local exponents ln(y2/y1)/ln(M2/M1): " + ", ".join(f"{v:.4g} (M = {m1} to {m2})"
                                                              for v, m1, m2 in zip(loc, Ms, Ms[1:])))
    last3 = ", ".join(str(m) for m in Ms[-3:])
    if e3:
        print(f"   a + b M^p through the three points M = {last3}: p = {e3[2]:.6g}, a = {e3[0]:.6g}, b = {e3[1]:.6g}")
    else:
        print(f"   a + b M^p through the three points M = {last3}: no p in [0.01, 12]")
    if len(Ms) > 3:
        if mp_:
            print(f"   a + b M^p by least squares: p = {mp_[2]:.6g}, a = {mp_[0]:.6g}, b = {mp_[1]:.6g}; residuals "
                  + ", ".join(f"{v:+.4g}" for v in mp_[3]) + f" ({dof(len(Ms) - 3)})")
        else:
            print("   a + b M^p by least squares: the minimum is at an end of p's grid [0.05, 6]")
    return dict(values=ys, m2=dict(a=a, b=b, residuals=res), pow=dict(a=ap, p=p, residuals=resp),
                local_exponents=loc, exponent3_last=dict(M=Ms[-3:], a=e3[0], b=e3[1], p=e3[2]) if e3 else None,
                mp_lsq=dict(a=mp_[0], b=mp_[1], p=mp_[2], residuals=mp_[3]) if mp_ else None)


def close(x, y, tol=1e-9):
    return abs(x - y) <= tol * max(1.0, abs(y))


def planted():
    """synthetic data through the same code: y = 70 + 20 M^2, y = 90 M^1.4, y = 50 + 10 M^1.5 at M = 1, 3, 5"""
    Ms = [1, 3, 5]
    ok = {}
    y1 = [70.0 + 20.0 * m * m for m in Ms]
    a, b, res = fit_m2(Ms, y1)
    ok["a + b M^2 on 70 + 20 M^2: a = 70, b = 20, residuals 0"] = close(a, 70) and close(b, 20) and max(map(abs, res)) < 1e-9
    e = exponent3(Ms, y1)
    ok["three-point exponent on 70 + 20 M^2: p = 2, a = 70, b = 20"] = bool(e) and close(e[2], 2) and close(e[0], 70) and close(e[1], 20)
    y2 = [90.0 * la.fpow(float(m), 1.4) for m in Ms]
    ap, p, _ = fit_pow(Ms, y2)
    ok["a M^p on 90 M^1.4: a = 90, p = 1.4"] = close(ap, 90) and close(p, 1.4)
    y3 = [50.0 + 10.0 * la.fpow(float(m), 1.5) for m in Ms]
    e = exponent3(Ms, y3)
    ok["three-point exponent on 50 + 10 M^1.5: p = 1.5, a = 50, b = 10"] = bool(e) and close(e[2], 1.5) and close(e[0], 50) and close(e[1], 10)
    a, b, res = fit_m2(Ms, y3)
    ok["a + b M^2 on 50 + 10 M^1.5: a misfit is seen (largest residual above 1 % of the largest value)"] = \
        max(map(abs, res)) > 0.01 * max(y3)
    M4 = [1, 3, 5, 7]
    y1 = [70.0 + 20.0 * m * m for m in M4]
    a, b, res = fit_m2(M4, y1)
    ok["four points: a + b M^2 on 70 + 20 M^2: a = 70, b = 20, residuals 0"] = \
        close(a, 70) and close(b, 20) and max(map(abs, res)) < 1e-9
    y2 = [90.0 * la.fpow(float(m), 1.4) for m in M4]
    ap, p, _ = fit_pow(M4, y2)
    ok["four points: a M^p on 90 M^1.4: a = 90, p = 1.4"] = close(ap, 90) and close(p, 1.4)
    y4 = [60.0 + 15.0 * la.fpow(float(m), 1.8) for m in M4]
    f = fit_mp(M4, y4)
    ok["four points: least-squares a + b M^p on 60 + 15 M^1.8: p = 1.8, a = 60, b = 15, residuals 0"] = \
        bool(f) and close(f[2], 1.8, 1e-7) and close(f[0], 60, 1e-7) and close(f[1], 15, 1e-7) and max(map(abs, f[3])) < 1e-6
    e = exponent3(M4[-3:], y4[-3:])
    ok["three-point exponent on 60 + 15 M^1.8 at M = 3, 5, 7: p = 1.8"] = bool(e) and close(e[2], 1.8)
    f = fit_mp(Ms, y3)
    ok["three points: least-squares a + b M^p on 50 + 10 M^1.5 equals the three-point exponent, p = 1.5"] = \
        bool(f) and close(f[2], 1.5, 1e-7) and close(f[0], 50, 1e-7) and close(f[1], 10, 1e-7)
    y3 = [50.0 + 10.0 * la.fpow(float(m), 1.5) for m in M4]
    a, b, res = fit_m2(M4, y3)
    ok["four points: a + b M^2 on 50 + 10 M^1.5: a misfit is seen (largest residual above 1 % of the largest value)"] = \
        max(map(abs, res)) > 0.01 * max(y3)
    loc = local_exponents(M4, y2)
    ok["local exponents on 90 M^1.4: 1.4 at every pair"] = all(close(v, 1.4) for v in loc)
    for k, v in ok.items():
        print(f"{'PASS' if v else 'FAIL'}  {k}")
    return all(ok.values())


def fit(paths):
    runs = [json.load(open(p)) for p in paths]
    Ms = [r["M"] for r in runs]
    if Ms != sorted(Ms) or len(set(Ms)) != len(Ms) or len(Ms) not in (3, 4):
        sys.exit(f"three or four runs in increasing M, got M = {Ms}")
    vs = [r["vs_M1"]["0.3"] for r in runs]
    out = dict(M=Ms, files=paths)
    out["ln_n0_frac"] = report("ln n0, working Z at B(1)'s fraction of Z_max (kappa = 0.3)", Ms, [v["ln_n0_frac"] for v in vs])
    out["ln_n0_root"] = report("ln n0, working Z at B(1)'s sampled root 0.9371 (kappa = 0.3)", Ms, [v["ln_n0"] for v in vs])
    out["inv_zmax"] = report("1/Z_max (kappa = 0.3)", Ms, [1 / r["kappa"]["0.3"]["zlo"] for r in runs])
    if "json" in OPTS:
        with open(OPTS["json"], "w") as f:
            json.dump(out, f, indent=1)


if __name__ == "__main__":
    if MUT not in (None, "col", "pow", "ratio", "pcol"):
        print(f"unknown mutation {MUT}")
        sys.exit(2)
    cmd = ARGS[0] if ARGS else "planted"
    if cmd == "planted":
        good = planted()
        print(f"planted check: {'ALL PASS' if good else 'SOME FAIL'}" + (f"  [MUTATION {MUT}: {'NOT caught' if good else 'caught'}]" if MUT else ""))
        sys.exit((3 if good else 0) if MUT else (0 if good else 1))
    elif cmd == "fit":
        if MUT:
            sys.exit("mutations apply to the planted check only")
        fit(ARGS[1:])
