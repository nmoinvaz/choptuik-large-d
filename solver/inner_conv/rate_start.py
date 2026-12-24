#!/usr/bin/env python3
"""rate_start.py CENTER.json KEY M:J:RHO [--j=4] [--from=PRED.json:NAME] [--out=STATE.npz] [--want=DELTA]: solve conv.py's system from a solution's
first coefficients alone. The recursion gives the orders up to j; past that it only grows its own error, so the rest are filled in at the measured
rate: D_(i+1) = b D_i - c D_(i-1) (pattern.py). --from takes D_0 and the period from a prediction instead of CENTER.json, which then gives only D."""
import json
import sys

import numpy as np
from flint import acb, arb, ctx

from conv import Conv, save
from conv_mp import Series

ctx.prec = 300
a = [x for x in sys.argv[1:] if not x.startswith("--")]; kw = dict(x[2:].split("=", 1) for x in sys.argv[1:] if x.startswith("--"))
Q = json.load(open(a[0])); q = Q[a[1]]; e = 1 / (arb(q["D"]) - 2); want = float(kw.get("want", q["Delta"]))
if "from" in kw:
    f, name = kw["from"].split(":"); p = json.load(open(f))[name]; first = [acb(x, y) for x, y in p["D0"]]; w = arb(2 * np.pi / p["Delta"]); want = float(kw.get("want", "nan"))
else: first = [acb(arb(x), arb(y)) for x, y in q["coef"][0]]; w = arb(q["omega"])
first[0] = acb(0, first[0].imag); best = None
for M, J, rho in ((int(x), int(y), float(z)) for x, y, z in (v.split(":") for v in a[2].split(","))):
    if best is None:
        for jc in [int(v) for v in kw.get("j", "3,4,5").split(",")]:
            K = (M + 1) // 2; s = Series(M, e); D = s.run(first[:K], w, jc); P = np.zeros((J + 1, K), complex)
            for j in range(jc + 1): P[j] = [complex(float(v.real.mid()), float(v.imag.mid())) for v in (D.val[j][m + 2 * D.L] for m in range(1, M + 1, 2))]
            i = range(max(1, jc - 2), jc); W = [abs(P[k]).max() ** -1 for k in i]; X = np.concatenate([np.stack([P[k], -P[k - 1]], 1) * v for k, v in zip(i, W)]); y = np.concatenate([P[k + 1] * v for k, v in zip(i, W)])
            b, c = np.linalg.lstsq(np.concatenate([X.real, X.imag]), np.concatenate([y.real, y.imag]), rcond=None)[0]; r = abs(c) ** -0.5
            for j in range(jc, J): P[j + 1] = b * P[j] - c * P[j - 1]
            t = Conv(M, J, rho, float(e)); x0 = t.pack(P * rho ** np.arange(J + 1)[:, None], float(w)); r0 = np.linalg.norm(t.res(x0)); x, rr, st = t.newton(x0, it=25); De = 2 * np.pi / x[t.n]; A = abs(x[0] + 1j * x[1])
            print(f"M {M} J {J} rho {rho} first {jc + 1} orders, rate {r:.4f} at {np.degrees(np.arccos(np.clip(b * r / 2, -1, 1))):.0f}: |R| {r0:.1e} -> {rr:.1e}, step {st:.0e}, Delta {De:.10f}  A {A:.6f}  minus wanted {De - want:+.1e}", flush=True)
            if rr < 1e-9 and (best is None or abs(De - want) < abs(best[2] - want)): best = (t, x, De)
        if best is None: sys.exit(1)
        t, x, _ = best
    else:
        n = Conv(M, J, rho, float(e)); x, rr, st = n.newton(n.lift(t, x)); t = n; De = 2 * np.pi / x[t.n]
        print(f"M {M} J {J} rho {rho}: |R| {rr:.1e}, step {st:.0e}, Delta {De:.10f}  A {abs(x[0] + 1j * x[1]):.6f}  minus wanted {De - want:+.1e}", flush=True)
if "out" in kw: save(kw["out"], t, x)
