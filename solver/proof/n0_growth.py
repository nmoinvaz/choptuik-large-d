#!/usr/bin/env python3
"""How B(1)'s threshold estimate ln n0(M) grows with the number of harmonics M (proof/B3_scope.md 8): fits of
a + b M^2 and a M^p by least squares (la.lstsq), and the exponent p of a + b M^p through three points exactly.
Double precision; the inputs are estimates (b5_numeric.py zmax --ref), so the fits are numerical evidence about an
estimate. Three points fix two parameters loosely: one degree of freedom is left, and the residuals are the only
measure of misfit.

    python3 n0_growth.py planted                      the fits on synthetic data with known answers; exit 0 if all pass
    python3 n0_growth.py planted --mutate=col|pow|ratio
                                                      col: the M^2 column replaced by M; pow: the slope of ln y on
                                                      ln M taken against M; ratio: the three-point exponent solved with
                                                      M = 4 in place of 5. Exit 0 when the planted check catches the
                                                      mutation, 3 when it does not, 2 for an unknown name
    python3 n0_growth.py fit RUN_M1.json RUN_M3.json RUN_M5.json [--json=out.json]
                                                      the zmax --ref runs at kappa = 0.3: ln n0 with the working Z at
                                                      B(1)'s fraction of Z_max (ln_n0_frac) and at B(1)'s sampled root
                                                      (ln_n0), and 1/Z_max
"""
import json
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
        m3 = 4.0                                                                          # MUTATION ratio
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


def report(name, Ms, ys):
    a, b, res = fit_m2(Ms, ys)
    ap, p, resp = fit_pow(Ms, ys)
    e3 = exponent3(Ms, ys)
    print(f"{name}: values " + ", ".join(f"{y:.6g} (M = {m})" for m, y in zip(Ms, ys)))
    print(f"   a + b M^2: a = {a:.6g}, b = {b:.6g}; residuals " + ", ".join(f"{v:+.4g}" for v in res)
          + f" (largest {max(abs(v) for v in res) / max(ys):.2%} of the largest value)")
    print(f"   a M^p: a = {ap:.6g}, p = {p:.6g}; residuals in ln y " + ", ".join(f"{v:+.4g}" for v in resp))
    if e3:
        print(f"   a + b M^p through the three points: p = {e3[2]:.6g}, a = {e3[0]:.6g}, b = {e3[1]:.6g}")
    else:
        print("   a + b M^p through the three points: no p in [0.01, 12]")
    return dict(values=ys, m2=dict(a=a, b=b, residuals=res), pow=dict(a=ap, p=p, residuals=resp),
                exponent3=dict(a=e3[0], b=e3[1], p=e3[2]) if e3 else None)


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
    for k, v in ok.items():
        print(f"{'PASS' if v else 'FAIL'}  {k}")
    return all(ok.values())


def fit(paths):
    runs = [json.load(open(p)) for p in paths]
    Ms = [r["M"] for r in runs]
    if Ms != sorted(Ms) or len(Ms) != 3:
        sys.exit(f"three runs in increasing M, got M = {Ms}")
    vs = [r["vs_M1"]["0.3"] for r in runs]
    out = dict(M=Ms, files=paths)
    out["ln_n0_frac"] = report("ln n0, working Z at B(1)'s fraction of Z_max (kappa = 0.3)", Ms, [v["ln_n0_frac"] for v in vs])
    out["ln_n0_root"] = report("ln n0, working Z at B(1)'s sampled root 0.9371 (kappa = 0.3)", Ms, [v["ln_n0"] for v in vs])
    out["inv_zmax"] = report("1/Z_max (kappa = 0.3)", Ms, [1 / r["kappa"]["0.3"]["zlo"] for r in runs])
    if "json" in OPTS:
        with open(OPTS["json"], "w") as f:
            json.dump(out, f, indent=1)


if __name__ == "__main__":
    if MUT not in (None, "col", "pow", "ratio"):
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
        fit(ARGS[1:4])
