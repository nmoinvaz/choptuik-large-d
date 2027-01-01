#!/usr/bin/env python3
"""cone_gravity.py: C = 2m/r^(D-3) on the past light cone between and at the reversals of the field (notes/REVERSAL_FORMULA.md, section 3; #1326).

    cone_gravity.py table NAME=STATE.txt ... --bin=FILE   cone_gravity.csv from flow_period's solution files (`track`): NAME is k_GRID, one row per state
    cone_gravity.py --check [--mutate=level|orbit|data]   the exact reversal: its metric gives C = (1 + (n-1) t^2)/n^2 (sympy), and the equation on the cone, integrated along
                                                          dg/dtau = (1 - g^2)(s + g), has its least C at 1/n^2 and g = -1/sqrt(n+1) there, before the field turns (n = 1.5 to 8).  The stored rows:
                                                          solutions 5 and 6 at D 4 and 5 within 1e-3 of 1/n^2.  exit 1 on a miss"""
import csv
import math
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

OUT = Path(__file__).resolve().parent / "cone_gravity.csv"
KW = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a); ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
COLS = ["solution", "D", "grid", "half_period", "least_C", "rate_at_least_C", "largest_C", "share_within_1_percent"]


def table():
    import numpy as np
    from scipy.interpolate import CubicSpline

    def row(a):
        name, path = a.split("=", 1); k, grid = name.split("_", 1); head = open(path).read(300).split("\n"); D = float(head[1].split()[0]) + 2; h = float(head[2].split()[0])
        with tempfile.TemporaryFile("w+") as f:
            subprocess.run([KW["bin"], "track", path], stdout=f, stderr=subprocess.DEVNULL, check=True); f.seek(0); T = np.loadtxt(f)
        if T[-1, 0] < 0.995 * h: sys.exit(f"{path}: the track covers {T[-1, 0]:.3f} of {h:.3f}")
        T = T[T[:, 0] < h * (1 - 1e-9)]; i = [0]                    # a piece ends with a step that can be tiny
        for j in range(1, len(T)):
            if T[j, 0] - T[i[-1], 0] > 1e-4: i.append(j)
        s, C = T[i, 0], T[i, 3] / (T[i, 3] + D - 3); f = CubicSpline(np.r_[s, h], np.r_[C, C[0]], bc_type="periodic"); x = np.linspace(0, h, 40001)[:-1]; c = f(x)
        g = np.sqrt(np.maximum((c * (D - 3) - f(x, 1)) / (1 - c), 0)); j = int(c.argmin())
        return [k, f"{D:g}", grid, f"{h:.10g}", f"{c[j]:.8f}", f"{g[j]:.5f}", f"{c.max():.8f}", f"{float(np.mean(np.abs(c * (D - 2) - 1) < .01)):.3f}"]

    with ThreadPoolExecutor(4) as pool: rows = list(pool.map(row, ARGS[1:]))
    with open(OUT, "w", newline="") as f: w = csv.writer(f, lineterminator="\n"); w.writerow(COLS); w.writerows(rows)


def check():
    import sympy as sp
    from scipy.integrate import solve_ivp
    mut = KW.get("mutate", ""); bad = 0

    def say(name, ok, text): nonlocal bad; bad += not ok; print(("ok    " if ok else "FAIL  ") + name + ": " + text)
    n, t, th, ch = sp.symbols("n t theta chi", positive=True); s2 = n + 1; lnr = (sp.log(sp.cosh(ch)) + sp.sqrt(s2) * th) / n
    grad = (n - 1) * (sp.diff(lnr, th) ** 2 - sp.diff(lnr, ch) ** 2)                                   # |grad r|^2 with ds^2 = r^2 (dtheta^2 - dchi^2)/(n-1)
    C = sp.simplify((1 - grad).subs(sp.tanh(ch), t).rewrite(sp.exp)); want = (1 + (n - 1) * sp.tanh(ch) ** 2) / n ** 2 * (sp.Rational(101, 100) if mut == "level" else 1)
    miss = max(abs(float((1 - grad - want).subs({n: a, ch: b}))) for a in (1.5, 2, 3, 6) for b in (0.1, 0.7, 2.0)); say("metric", miss < 1e-14, f"C = (1 + (n-1) tanh^2 chi)/n^2, largest miss {miss:.1e}")
    for m in (1.5, 2, 3, 4, 8):
        r = math.sqrt(m + 1) * (1.02 if mut == "orbit" else 1); e = 1e-7
        rhs = lambda g, y: [(y[0] * (m - 1 + g * g) - g * g) / ((1 - g * g) * (r + g))]
        o = solve_ivp(rhs, (1 - e, -0.9), [1 / m], rtol=1e-11, atol=1e-13, dense_output=True); G = [1 - e - (1.9 - e) * i / 20000 for i in range(20001)]; c = [float(v) for v in o.sol(G)[0]]; i = min(range(len(c)), key=c.__getitem__)
        say(f"orbit n = {m:g}", abs(c[i] * m * m - 1) < 1e-6 and abs(G[i] + (m + 1) ** -0.5) < 2e-3, f"least C {c[i]:.9f} at g = {G[i]:.4f}; 1/n^2 = {1 / m / m:.9f}, -1/sqrt(n+1) = {-(m + 1) ** -0.5:.4f}")
    for x in csv.DictReader(open(OUT)):
        N = float(x["D"]) - 2; d = float(x["least_C"]) * (1.01 if mut == "data" else 1) * N * N - 1; top = 1 - float(x["largest_C"]) * N; tested = x["solution"] in "56" and float(x["D"]) <= 5
        line = f"least C over 1/n^2 - 1 = {d:+.1e}, 1 - n largest C = {top:.1e}, within 1 % of 1/n {x['share_within_1_percent']} of the time"
        say(f"solution {x['solution']} D {x['D']}", abs(d) < 1e-3 and 0 < top < 1e-3, line) if tested else print(f"      solution {x['solution']} D {x['D']}: {line}")
    print("PASS" if not bad else f"FAIL: {bad}"); return bool(bad)


if __name__ == "__main__":
    sys.exit(check() if "--check" in sys.argv else table() if ARGS[:1] == ["table"] else __doc__)
