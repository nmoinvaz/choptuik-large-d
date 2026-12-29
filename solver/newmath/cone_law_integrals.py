#!/usr/bin/env python3
"""cone_law_integrals.py: exact averages over one echo of the equations of outer_patch.py, at every n = D - 2 (notes/CONNECTION_LAWS.md, 4).

Variables of solver/cauchy/outer_patch.py: s = ln(r/(-u)), tau = -ln(-u), b = a^2, g = (n - 1)(b - 1), K = r/(u dr/du), p and m = r d(phi) along the outgoing and ingoing ray.
<...> is the mean over an echo in tau.

  symbolic                      each average is the mean of a combination of the equations and a tau derivative
  cone [--mutate=g]             on the past light cone, every solution of cone_data.csv: <g> = <2 m^2>, <(n - 1 + 2 m^2)/b> = n - 1
  outward [--csv=FILE] [--mutate=dev]   off the cone, by outer_patch.py's own steps from the stored cone data, to s = 1:
                                <2 (p^2 - m^2)/K> = <2 p^2> - <g> at each s, and the changes of <ln K>, <ln b> against integrals over s
  curve [--mutate=long]         the limit curve of large omega: the chord <cosh phi> of one echo stays, so the length at late times is <cosh phi> at the center
--mutate: g, n - 1 taken as n in the averages; dev, 2 m^2 for 2 p^2; long, the chord with phi for phi/2.  Exit 1 when a bar is missed."""
import csv
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, "..", "..")
from cone_law import KW, MUT, cone_rows, fourier, say

CASES = ("4:64:1", "10:48:1", "36.073229:32:1", "16:48:3")


def symbolic():
    import sympy as sp
    t, s, n = sp.symbols("tau s n", positive=True); b, K, p, m = (sp.Function(c)(t, s) for c in "bKpm"); g = (n - 1) * (b - 1); H = n / 2; G = g if MUT != "g" else n * (b - 1)      # G only in the averages
    ps = sp.Function("Ps")(t, s); rule = {sp.diff(b, s): b * (2 * p**2 - g), sp.diff(K, s): K * (1 - g), sp.diff(m, s): m - g * m - H * (p + m), sp.diff(p, s): ps}
    d = lambda f: sp.diff(f, s).subs(rule); left = (1 - K) * d(b) - K * sp.diff(b, t) - b * (2 * m**2 - g); pe = (1 - K) * ps - K * sp.diff(p, t) - p + g * p + H * (p + m); bad = 0
    z = lambda e: sp.simplify(sp.expand(e)) == 0
    bad += say(z(d(sp.log(K)) - (1 - G)), "<ln K>_s = 1 - <g>")
    bad += say(z(d(sp.log(b)) - (2 * p**2 - G)) and z(d(sp.log(K / b)) - (1 - 2 * p**2)), "<ln b>_s = <2 p^2> - <g>, so <ln(K/b)>_s = 1 - <2 p^2>")
    bad += say(z(2 * (p**2 - m**2) / K - (2 * p**2 - G) - sp.diff(sp.log(b), t) - left / (b * K)), "<2 (p^2 - m^2)/K> = <2 p^2> - <g>: the left-over equation over b K")
    bad += say(z((left / b**2).subs(K, 1) - (sp.diff(1 / b, t) - ((n - 1 + 2 * m**2) / b - (n - 1)))), "K = 1: <(n - 1 + 2 m^2)/b> = n - 1, the balance of the mass r^(n - 1)(1 - 1/b)")
    q = 1 / K - 1; bad += say(z(d(q * p**2 / 2) - (-(1 - g) * p**2 / (2 * K) + (p * sp.diff(p, t) + ((1 - g) * p**2 - H * p * (p + m)) / K) + p * pe / K)), "<(1/K - 1) p^2>_s = <(1 - g) p^2/K> - n <p (p + m)/K>")
    bad += say(z(d(m**2) - (2 * (1 - g) * m**2 - n * m * (p + m))), "<m^2>_s = 2 <(1 - g) m^2> - n <m (p + m)>")
    u, v, lam, x = sp.symbols("u v lambda x"); r, A, B = (sp.Function(c)(u, v) for c in "rAB"); k = n if MUT != "g" else n + 1
    uv = lambda f: -n / 2 * (sp.diff(r, u) * sp.diff(f, v) + sp.diff(r, v) * sp.diff(f, u)) / r; cur = lambda c: r**k * (A * sp.diff(B, c) - B * sp.diff(A, c))
    bad += say(z((sp.diff(cur(v), u) + sp.diff(cur(u), v)).subs({sp.diff(A, u, v): uv(A), sp.diff(B, u, v): uv(B)})), "two test waves: r^n (A dB - B dA) is conserved, weight n, so rates lam and n - lam are paired")
    e = lambda l: (n / 2 - l) / (1 - x); bad += say(z(e(lam) + e(k - lam)), "and their exponents at a cone, (n/2 - lam)/(1 - x), are opposite")
    return bad


def cone():
    w1 = w2 = 0.0; k = 0
    for (s, D), v in cone_rows().items():
        M, Delta, h = v[0]
        if M > 400: continue
        n = float(D) - 2; c = n - 1 if MUT != "g" else n; m = np.concatenate([h, -h]); w = np.linalg.solve(-fourier(M, Delta) + np.diag(2 * m * m + n - 1), np.full(2 * M, n - 1.0))
        w1 = max(w1, abs(np.mean(c * (1 / w - 1)) / np.mean(2 * m * m) - 1)); w2 = max(w2, abs(np.mean((c + 2 * m * m) * w) / c - 1)); k += 1
    return say(w1 < 1e-8, f"{k} solutions on the cone: <g> = <2 m^2> to {w1:.1e} (bar 1e-8; b is solved from the equation that gives it)") + say(w2 < 1e-8, f"<(n - 1 + 2 m^2)/b> = n - 1 to {w2:.1e} (bar 1e-8)")


def outward():
    sys.path.insert(0, os.path.join(ROOT, "solver/cauchy")); import outer_patch as O; mp = O.mp; bad, rows = 0, []; mean = lambda f: float(sum(f) / len(f))
    for case in CASES:
        o = O.Outer(case, 160); n = float(o.n); S = o.cone_series(60); s, h0 = mp("0.05"), 0.05; st = [O.horner(A, s) for A in S]; x, w = np.polynomial.legendre.leggauss(8)
        ln = lambda f: np.array([O.gmpy2.log(v) for v in f], dtype=object); a0 = mean(ln(st[2])), mean(ln(st[0])); I = np.zeros(2); worst = [0.0, 0.0, 0.0]
        dev = lambda b, m, K, p: (mean(1 - (o.n - 1) * (b - 1)), mean(2 * (p * p if MUT != "dev" else m * m) - (o.n - 1) * (b - 1)))
        while s < 1:
            A = o.step_series(*st, 24); h = min(10 ** ((-18 + O.lg(X[0]) - O.lg(X[k])) / k) for X in (A[1], A[3]) for k in (23, 24)); h = min(h, 0.25, float(1 - s), 3 * float(1 - 1 / min(st[2])) / float(o.M * 2 * math.pi / o.Delta))      # the last bound: explicit steps stay stable
            for xi, wi in zip(x, w): I += wi * h / 2 * np.array(dev(*[O.horner(X, mp((1 + xi) * h / 2)) for X in A]))
            st = [O.horner(X, mp(h)) for X in A]; s += mp(h); b, m, K, p = st; g = (o.n - 1) * (b - 1); p2 = p * p if MUT != "dev" else m * m
            e3 = abs(mean(2 * (p * p - m * m) / K - 2 * p2 + g)) / mean(2 * p * p + 2 * m * m); e = (e3, abs(mean(ln(K)) - a0[0] - I[0]), abs(mean(ln(b)) - a0[1] - I[1])); worst = [max(u, v) for u, v in zip(worst, e)]
            if not all(math.isfinite(v) for v in e): worst[0] = math.inf; break
            rows.append([case, f"{float(s):.6f}", f"{mean(2 * p * p):.12f}", f"{mean(2 * m * m):.12f}", f"{mean(g):.12f}"] + [f"{v:.1e}" for v in e])
        bad += say(max(worst) < 1e-8, f"D:points:solution {case} to s 1: left-over average {worst[0]:.1e}, <ln K> {worst[1]:.1e}, <ln b> {worst[2]:.1e} (bar 1e-8)")
    if "csv" in KW:
        with open(KW["csv"], "w", newline="") as f: csv.writer(f, lineterminator="\n").writerows([["case", "s", "two_p2", "two_m2", "mean_g", "miss_left_over", "miss_ln_K", "miss_ln_b"]] + rows)
    return bad


def curve():
    """dl = d phi/kappa on the limit curve kappa^2 = a - B cosh 2 phi (LADDER_LAW.md, step 1), a = B coth 2 B (S + S0); phi = phi0 sin y"""
    from scipy.integrate import quad
    bad = 0
    for kk in (0.03, 0.3, 0.7):
        S0 = math.atanh(kk) / 2; out = []                      # B = 1, lengths in its unit
        for S in (0.0, 0.5, 3.0):
            a = 1 / math.tanh(2 * (S + S0)); f0 = math.acosh(a) / 2; q = 1 if MUT != "long" else 2
            sh = lambda v: math.sinh(v) / v if v > 1e-12 else 1.0                      # a - cosh 2 phi = 2 sinh(phi0 - phi) sinh(phi0 + phi)
            f = lambda y, c: (math.cosh(q * f0 * math.sin(y)) if c else 1) / math.sqrt(2 * sh(f0 * (1 - math.sin(y))) * sh(f0 * (1 + math.sin(y))))
            out.append([2 * quad(f, -math.pi / 2, math.pi / 2, args=(c,), epsabs=1e-12, epsrel=1e-12, limit=200)[0] for c in (0, 1)])
        ch = [o[1] for o in out]; e = max(abs(c / (2 * math.pi / math.sqrt(2)) - 1) for c in ch)
        bad += say(e < 1e-10, f"shape number {kk}: chord over 2 pi/sqrt(2 B) - 1 at S 0, 0.5, 3: {e:.1e}; length {', '.join(f'{o[0]:.6f}' for o in out)} goes to the chord {ch[0]:.6f}")
    return bad


if __name__ == "__main__":
    fs = {"symbolic": symbolic, "cone": cone, "outward": outward, "curve": curve}; pick = [a for a in sys.argv[1:] if not a.startswith("--")] or list(fs); bad = sum(int(fs[a]()) for a in pick)
    print("PASS" if not bad else f"{bad} FAILED"); sys.exit(bool(bad))
