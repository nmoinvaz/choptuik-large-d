#!/usr/bin/env python3
"""largest_gravity.py: the largest 2m/r inside the past light cone of each DSS solution at D = 4 (notes/FAMILY_REFEREE.md, #1326).

    largest_gravity.py row K=SOLUTION.txt [--N=16 --steps=24]   one row: each stored piece of a flow_period solution (raw I1326-flow-low-mm5, I1326-flow6-mm5) is evolved in short steps by
                                                                family_referee.py's own evolution; the maximum over r is taken on the Chebyshev interpolant, that over time by a parabola
    largest_gravity.py table ROWS.txt ...                       largest_gravity.csv from the printed rows
    largest_gravity.py --check [--mutate=order|horizon|one]     solution 1 meets 0.5328 within 0.005, solutions 2 to 6 fall from one to the next and lie between 0.546 and 0.550, the place
                                                                of the peak moves inward, and two grids agree to 1e-5; exit 1 on a miss"""
import csv
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent; OUT = HERE / "largest_gravity.csv"; COLS = ["solution", "D", "N", "steps", "largest_2m_over_r", "radius_over_cone", "phase"]
KW = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a); ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]


def row():
    import numpy as np
    keep, sys.argv = sys.argv, sys.argv[:1]; sys.path.insert(0, str(HERE)); import family_referee as r; sys.argv = keep
    k, path = ARGS[1].split("=", 1); N, M = int(KW.get("N", 16)), int(KW.get("steps", 24)); o = r.Saved(path); z = np.geomspace(1e-5, 1, 1500); T, V, Z = [], [], []
    for j, g in enumerate(o.grids(N)):
        U = o(j, g.X)[:, None]
        for m in range(M):
            G = np.exp(2 * g.C @ (g.X * (g.DB @ U[:, 0])**2)); p = g.at((1 - (g.B @ G) / G)[:, None], z)[:, 0]; i = int(p.argmax())      # 1 - 2m/r is the mean of G over its value
            T.append((j + m / M) / o.S); V.append(p[i]); Z.append(z[i]); U = g.evolve(U, o.h / o.S / M)
    i = int(np.argmax(V)); a, b, c = V[i - 1], V[i], V[(i + 1) % len(V)]
    print(f"{k},4,{N},{M},{b - (a - c)**2 / (8 * (a - 2 * b + c)):.6f},{Z[i]:.5f},{T[i]:.4f}", flush=True)


def table():
    R = sorted({tuple(l.strip().split(",")) for f in ARGS[1:] for l in open(f) if l.count(",") == 6 and l[0].isdigit()})
    with open(OUT, "w", newline="") as f: w = csv.writer(f, lineterminator="\n"); w.writerow(COLS); w.writerows(R)


def check():
    mut = KW.get("mutate", ""); best = {}
    for x in csv.DictReader(open(OUT)): best.setdefault(int(x["solution"]), []).append((int(x["N"]), float(x["largest_2m_over_r"]), float(x["radius_over_cone"])))
    v = {k: max(r)[1] for k, r in best.items()}; z = {k: max(r)[2] for k, r in best.items()}; bad = 0
    if mut == "order": v[3], v[5] = v[5], v[3]
    if mut == "horizon": v = {k: a * 1.01 for k, a in v.items()}
    if mut == "one": v[1] += 0.01
    for name, ok in (("six solutions", sorted(v) == [1, 2, 3, 4, 5, 6]), ("solution 1", abs(v[1] - 0.5328) < 0.005), ("solutions 2 to 6 fall", all(v[k] > v[k + 1] for k in range(2, 6))),
                     ("solutions 2 to 6 between 0.546 and 0.550", all(0.546 < v[k] < 0.550 for k in range(2, 7))), ("the peak moves inward", all(z[k] > z[k + 1] for k in range(1, 6))),
                     ("two grids agree to 1e-5", all(max(a[1] for a in r) - min(a[1] for a in r) < 1e-5 for r in best.values() if len(r) > 1) and sum(len(r) > 1 for r in best.values()) >= 2)):
        bad += not ok; print("ok  " if ok else "FAIL", name)
    print("PASS" if not bad else f"FAIL: {bad}", {k: round(a, 5) for k, a in v.items()}); return bool(bad)


if __name__ == "__main__":
    sys.exit(check() if "--check" in sys.argv else {"row": row, "table": table}.get(ARGS[0] if ARGS else "", lambda: __doc__)())
