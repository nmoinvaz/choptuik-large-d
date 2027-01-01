#!/usr/bin/env python3
"""cone_field.py: the scalar field inside the past light cone of Choptuik's solution at D = 4 over half an echoing period (notes/FLOW_PERIOD.md, #1326), for Fig. 1 of paper/family.

    cone_field.py table STATE.txt               cone_field.csv: one row for each outgoing light ray and each place on it, from a solution file of flow_period (s1_4_G3.txt of raw
                                                I1326-flow-low-mm5). time: the proper time left at the center when the ray leaves it, 1 where phi passes zero there. cone: the area radius
                                                at which the ray meets the past light cone of the singularity. x: the area radius over cone. field: phi, with G_ab = 4 (d_a phi d_b phi - ...)
    cone_field.py --check [--mutate=scale|clock]   after half a period time and cone are smaller by exp(-Delta/2) and phi has the opposite sign; at the center phi is that of family_fields.csv,
                                                which another program read; exit 1 on a miss"""
import csv
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent; OUT = HERE / "cone_field.csv"; ROWS, PLACES, FINE = 72, 40, 4096
MUT = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), ""); ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]


def table():
    import numpy as np
    from scipy.interpolate import CubicSpline
    from scipy.optimize import brentq
    sys.path.insert(0, str(HERE)); keep, sys.argv = sys.argv, sys.argv[:1]; import family_referee as r; sys.argv = keep
    o = r.Saved(ARGS[1]); S, h = o.S, o.h; X = np.r_[0, np.geomspace(1e-3, 1, PLACES)]; field, mean = [], []
    for j, g in enumerate(o.grids(16)):
        H = o(j, g.X); field.append(g.at((g.B @ H)[:, None], X)[:, 0]); mean.append((g.B @ np.exp(2 * g.C @ (g.X * (g.DB @ H)**2)))[-1])
    field, mean = np.array(field), np.array(mean); phi = CubicSpline(np.arange(2 * S + 1) * h / S, np.r_[field, -field, field[:1]], bc_type="periodic")
    # the cone moves in by d(cone)/d(time at the center) = -mean/2, so with cone = exp(-s) the time left is exp(-s) times the integral of 2 exp(-x)/mean(s + x)
    rate = CubicSpline(np.arange(S + 1) * h / S, np.r_[mean, mean[:1]], bc_type="periodic"); x = np.arange(FINE) * h / FINE; k = np.fft.fftfreq(FINE, 1 / FINE) * 2 * math.pi / h
    left = np.fft.ifft(np.fft.fft(2 / rate(x)) / (1 - 1j * k)).real; left = CubicSpline(np.r_[x, h], np.r_[left, left[0]], bc_type="periodic")
    a = np.linspace(0, 2 * h, 400); f = phi(a)[:, 0]; i = next(i for i in range(399) if f[i] < 0 <= f[i + 1]); s0 = brentq(lambda s: float(phi(s)[0]), a[i], a[i + 1]); t0 = float(left(s0 % h))
    with open(OUT, "w", newline="") as q:
        w = csv.writer(q, lineterminator="\n"); w.writerow(["time", "cone", "x", "field"])
        for i in range(ROWS + 1):
            s = h * i / ROWS; w.writerows((f"{float(left((s0 + s) % h)) / t0 * math.exp(-s):.7f}", f"{math.exp(-s) / t0:.7f}", f"{a:.5f}", f"{b:.5f}") for a, b in zip(X, phi((s0 + s) % (2 * h))))


def check():
    R = {}; bad = 0
    for q in csv.DictReader(open(OUT, newline="")): R.setdefault((float(q["time"]), float(q["cone"])), []).append((float(q["x"]), float(q["field"]) * (1.05 if MUT == "scale" else 1)))
    K = sorted(R, reverse=True); first, last = K[0], K[-1]; F = [(float(q["time"]), float(q["field"]), float(q["period"])) for q in csv.DictReader(open(HERE / "family_fields.csv", newline="")) if q["solution"] == "1"]; fall = math.exp(-F[0][2] / 2)

    def other(t):
        i = min(range(len(F) - 1), key=lambda i: abs(F[i][0] + F[i + 1][0] - 2 * t)); (a, u, _), (b, v, _) = F[i], F[i + 1]; return u + (v - u) * (t - a) / (b - a)
    for name, miss, most in (("rows", abs(len(K) - ROWS - 1) + sum(len(v) != PLACES + 1 for v in R.values()), 0), ("time and cone after half a period", max(abs(b / a / fall - 1) for a, b in zip(first, last)), 1e-5),
                             ("opposite sign after half a period", max(abs(a[1] + b[1]) for a, b in zip(R[first], R[last])), 1e-4), ("center against family_fields.csv", max(abs(R[k][0][1] - other(-math.log(k[0]) * (1.05 if MUT == "clock" else 1))) for k in K), 2e-3)):
        ok = miss <= most; bad += not ok; print(f"{'ok  ' if ok else 'FAIL'} {name}: {miss:.1e}, allowed {most:g}")
    sys.exit(bool(bad))


if __name__ == "__main__":
    if "--check" in sys.argv: check()
    elif ARGS[:1] == ["table"]: table()
    else: sys.exit(__doc__)
