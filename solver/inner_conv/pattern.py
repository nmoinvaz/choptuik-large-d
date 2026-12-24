#!/usr/bin/env python3
"""pattern.py CENTER.json [--M=21] [--J=16] [--out=PRED.json]: the rate at which the center coefficients of each solution grow, and the next solution
from the ones before it, tested on those that are known.

CENTER.json is center_dd.py's (keys s1/..., s2/... at one D). The coefficients D_(j, mu) come from D_(0, mu) and omega by the recursion in 300
bits. The nearest singularities are a pair u = rho e^(+-i phi), so three terms in a row obey D_(j+1) = b D_j - c D_(j-1), b = 2 cos(phi)/rho,
c = 1/rho^2: b and c by least squares over the harmonics."""
import json
import sys

import numpy as np
from flint import acb, arb, ctx

from conv_mp import Series

ctx.prec = 300
a = [x for x in sys.argv[1:] if not x.startswith("--")]; kw = dict(x[2:].split("=", 1) for x in sys.argv[1:] if x.startswith("--")); M, J = int(kw.get("M", 21)), int(kw.get("J", 16))
Q = json.load(open(a[0])); K = (M + 1) // 2; sol = {}
for key, q in Q.items():
    n = int(key.split("/")[0][1:]); D0 = [acb(arb(x), arb(y)) for x, y in q["coef"][0]][:K]; D0[0] = acb(0, D0[0].imag); s = Series(M, 1 / (arb(q["D"]) - 2)); D = s.run(D0, arb(q["omega"]), J)
    P = np.array([[complex(float(v.real.mid()), float(v.imag.mid())) for v in (D.val[j][m + 2 * D.L] for m in range(1, M + 1, 2))] for j in range(J + 2)]); sol[n] = dict(D0=P[0], P=P, Delta=float(q["Delta"]))
    def pair(j, W=4):                                      # the pair's rate from the orders j - 1 ... j + W
        X = np.concatenate([np.stack([P[i, :7], -P[i - 1, :7]], 1) * abs(P[i]).max() ** -1 for i in range(j, j + W)]); y = np.concatenate([P[i + 1, :7] * abs(P[i]).max() ** -1 for i in range(j, j + W)])
        c = np.linalg.lstsq(np.concatenate([X.real, X.imag]), np.concatenate([y.real, y.imag]), rcond=None)[0]; r = c[1] ** -0.5 if c[1] > 0 else np.nan; return r, np.degrees(np.arccos(np.clip(c[0] * r / 2, -1, 1)))
    sol[n]["pair"] = pair(5); g = [abs(P[j]).max() / abs(P[j + 1]).max() for j in range(J + 1)]
    print(f"solution {n}: Delta {q['Delta'][:12]}  A {abs(P[0, 0]):.6f}  radius by pairs at j 3, 5, 7, 9: " + ", ".join("%.4f at %.0f" % pair(j) for j in (3, 5, 7, 9)) + "   size falls by " + " ".join(f"{v:.3f}" for v in g), flush=True)


def law(ns, ys, n, kind):
    """the polynomial through the points in the chosen variable"""
    x = {"n": lambda k: k, "1/(n+1)": lambda k: 1 / (k + 1), "1/(n+2)": lambda k: 1 / (k + 2), "sqrt": lambda k: np.sqrt(k)}[kind]; t = 0
    for i in ns:
        w = ys[i]
        for k in ns:
            if k != i: w = w * (x(n) - x(k)) / (x(i) - x(k))
        t = t + w
    return t


def predict(n, ns, kind):
    """D_0 (the logarithm of size and the phase per harmonic, against the first) and Delta of solution n from the solutions ns"""
    L = {k: np.log(np.abs(sol[k]["D0"])) + 1j * np.unwrap(np.angle(sol[k]["D0"] / sol[k]["D0"][0])) for k in ns}
    return np.exp(law(ns, L, n, kind)) * -1j, law(ns, {k: sol[k]["Delta"] for k in ns}, n, kind)


out = {}
for n in range(4, max(sol) + 3):
    for K0 in (3, 4):
        ns = [k for k in sorted(sol) if n - K0 <= k < n]
        if len(ns) < K0: continue
        for kind in ("n", "sqrt", "1/(n+1)", "1/(n+2)"):
            D0, De = predict(n, ns, kind); out[f"{n}/{K0}/{kind}"] = dict(Delta=De, D0=[[v.real, v.imag] for v in D0]); t = sol.get(n)
            err = f"   errors: Delta {De - t['Delta']:+.1e}, A {abs(D0[0]) - abs(t['D0'][0]):+.1e}, harmonics {np.abs(D0 - t['D0']).max():.1e}" if t else ""
            print(f"{n} from {ns} in {kind:8s}: Delta {De:.6f}  A {abs(D0[0]):.5f}  h3 {abs(D0[1] / D0[0]):.4f}{err}")
if "out" in kw: json.dump(out, open(kw["out"], "w"))
