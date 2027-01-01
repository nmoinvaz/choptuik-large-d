#!/usr/bin/env python3
"""flip_shell.py: the reversal of the field as a shell that runs inward, against the exact reversal (notes/REVERSAL_FORMULA.md, section 5; #1326).

    flip_shell.py row K=SOLUTION.txt [--N=16 --steps=16]     on each outgoing ray of a stored solution at D = 4 (flow_period, evolved by family_referee.py) the place X = r/R of the least
                                                             2m/r, R the past light cone on the ray; clock sigma = -ln R since 2m/r was least on the cone.  Least values above 0.3 are
                                                             small waves between two reversals and are left out, and so is X below 1.5 times the place of the largest 2m/r (the core)
    flip_shell.py table ROWS.txt ...                         flip_shell.csv
    flip_shell.py --check [--mutate=speed|clock|data]        exact: the curve solves the null condition of the metric (sympy) and falls like the power (s+1)/(s-1) far in.  Rows of solutions
                                                             3 to 6: within 2 % in X of the curve, and the median distance falls from solution to solution; exit 1 on a miss"""
import csv
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent; OUT = HERE / "flip_shell.csv"; CORE = {int(r["solution"]): float(r["radius_over_cone"]) for r in csv.DictReader(open(HERE / "largest_gravity.csv"))}
KW = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a); ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]


def curve(sigma, n=2, s=None):
    """ln X of the shell chi = 0 at the clock sigma: sigma = s d/(2n) - ln cosh(d/2)/n, ln X = -s d/(2n) - ln cosh(d/2)/n"""
    s = s or math.sqrt(n + 1); lo, hi = 0.0, 200.0; lc = lambda d: abs(d) / 2 + math.log1p(math.exp(-abs(d))) - math.log(2)
    for _ in range(80):
        d = (lo + hi) / 2; lo, hi = (d, hi) if s * d / (2 * n) - lc(d) / n < sigma else (lo, d)
    return -s * d / (2 * n) - lc(d) / n


def row():
    import numpy as np
    keep, sys.argv = sys.argv, sys.argv[:1]; sys.path.insert(0, str(HERE)); import family_referee as r; sys.argv = keep
    k, path = ARGS[1].split("=", 1); N, M = int(KW.get("N", 16)), int(KW.get("steps", 16)); o = r.Saved(path); z = np.geomspace(1e-4, 1, 3000); found, cone = [], []
    for j, g in enumerate(o.grids(N)):
        U = o(j, g.X)[:, None]
        for m in range(M):
            G = np.exp(2 * g.C @ (g.X * (g.DB @ U[:, 0])**2)); p = g.at((1 - (g.B @ G) / G)[:, None], z)[:, 0]; t = (j + m / M) * o.h / o.S; cone.append(p[-1])
            for i in range(1, len(z) - 1):
                if p[i] < p[i - 1] and p[i] <= p[i + 1] and p[i] < 0.3:
                    a, b, c = p[i - 1:i + 2]; found.append((t, math.exp(math.log(z[i]) + (a - c) / (2 * (a - 2 * b + c)) * math.log(z[1] / z[0])), b))
            U = g.evolve(U, o.h / o.S / M)
    c, i = np.array(cone), int(np.argmin(cone)); a, b, d = c[i - 1], c[i], c[(i + 1) % len(c)]; t0 = (i + (a - d) / (2 * (a - 2 * b + d))) * o.h / len(c)
    for t, x, v in sorted(((t - t0) % o.h, x, v) for t, x, v in found):
        if x > 1.5 * CORE[int(k)] and t < 2.5: print(f"{k},4,{t:.5f},{x:.6f},{v:.5f}", flush=True)


def table():
    R = sorted({tuple(l.strip().split(",")) for f in ARGS[1:] for l in open(f) if l.count(",") == 4 and l[0].isdigit()}, key=lambda r: (int(r[0]), float(r[2])))
    with open(OUT, "w", newline="") as f: w = csv.writer(f, lineterminator="\n"); w.writerow(["solution", "D", "clock", "X", "least_2m_over_r"]); w.writerows(R)


def check():
    import statistics as st
    import sympy as sp
    mut = KW.get("mutate", ""); bad = 0

    def say(name, ok, text): nonlocal bad; bad += not ok; print("ok  " if ok else "FAIL", name + ":", text)
    n, d, th, ch = sp.symbols("n d theta chi", positive=True); s = sp.sqrt(n + 1); lnr = lambda a, b: (sp.log(sp.cosh(b)) - s * a) / n              # time runs with theta, r falls
    shell, cone = lnr(d, 0), lnr(d / 2, -d / 2)                                                                            # the ray theta - chi = d meets the cone theta + chi = 0 there
    e = [abs(float((-cone - (s * d / (2 * n) - sp.log(sp.cosh(d / 2)) / n)).subs({n: a, d: b}))) + abs(float((shell - cone - (-s * d / (2 * n) - sp.log(sp.cosh(d / 2)) / n)).subs({n: a, d: b}))) for a in (2, 3, 5) for b in (.3, 2, 9)]
    say("curve from the metric", max(e) < 1e-14, f"largest miss {max(e):.0e}")
    for a in (2, 3, 4): q = math.sqrt(a + 1); p = -(curve(9, a) - curve(8, a)); say(f"power at D = {a + 2}", abs(p / ((q + 1) / (q - 1)) - 1) < 1e-5, f"{p:.5f}, (s+1)/(s-1) = {(q + 1) / (q - 1):.5f}")
    R = {}
    for x in csv.DictReader(open(OUT)): R.setdefault(int(x["solution"]), []).append((float(x["clock"]) + (.05 if mut == "clock" else 0), float(x["X"]) * (1.05 if mut == "data" else 1)))
    med = {}
    for k in sorted(R):
        miss = [math.log(x) - curve(t, 2, 1.9 if mut == "speed" else None) for t, x in R[k]]; med[k] = st.median(abs(v) for v in miss)
        text = f"{len(miss)} rays, X {max(x for _, x in R[k]):.3f} to {min(x for _, x in R[k]):.4f}, ln X off by {med[k]:.4f} in the median, {max(abs(v) for v in miss):.4f} at most"
        say(f"solution {k}", max(abs(v) for v in miss) < 0.02, text) if k >= 3 else print("     solution", k, text)
    say("closer from solution to solution", med[3] > med[4] > med[5] > med[6], str({k: round(v, 4) for k, v in med.items()}))
    print("PASS" if not bad else f"FAIL: {bad}"); return bool(bad)


if __name__ == "__main__":
    sys.exit(check() if "--check" in sys.argv else {"row": row, "table": table}.get(ARGS[0] if ARGS else "", lambda: __doc__)())
