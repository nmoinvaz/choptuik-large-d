#!/usr/bin/env python3
"""rest_shape.py: the rate of the center between two reversals against the share of the half period, solutions 3 to 6 at D = 4 to 7 (notes/CORE_RINGS.md, section 4b; #1326).

    rest_shape.py table STATE.txt ... --bin=PROGRAM    rest_shape.csv: D = 4 from solution_harmonics.csv, the other D from states of flow_period (raw2 I1326-growthdd/states, named s5_6_G3.txt for
                                                       solution 5 at D = 6), read with its command track. Exits 1 when a mean rate misses core_rings_slopes.csv by 1e-5 at the same half period
    rest_shape.py --check [--mutate=time|swap|scale]   solutions 4 and up at one D agree within 0.05 for shares 0.3 to 0.5, and the D = 4 rows are those of solution_harmonics.csv. Exits 1 on a miss.
                                                       time: compare at the same time instead of the same share; swap: a solution of another D; scale: one curve 5 % too fast
    rest_shape.py line                                 the curve against a path of constant distance from the fixed point of the boost (growth_low_d_path.csv)

F = sqrt2 |d phi/d ln T| at the center, T the proper time left; share = (time -ln T since the field's reversal) / (half a period)."""
import csv
import math
import os
import subprocess
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent; OUT = HERE / "rest_shape.csv"; N = 8192; SHARES = [i / 20 for i in range(1, 20)]; MIDDLE = [0.3, 0.35, 0.4, 0.45, 0.5]
KW = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a); ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]; MUT = KW.get("mutate", "")


def rows(name): return list(csv.DictReader(l for l in open(HERE / name) if l[0] != "#"))


def at_four(k):
    """half period and F at N + 1 even steps from one reversal to the next, from the Fourier coefficients"""
    c = [(int(r["n"]), float(r["cos_part"]), float(r["sin_part"])) for r in rows("solution_harmonics.csv") if r["solution"] == str(k) and r["function"] == "center"]
    P = float(next(r["period"] for r in rows("solution_harmonics.csv") if r["solution"] == str(k))); w = 2 * math.pi / P; n, a, b = np.array(c).T; x = np.outer(np.arange(N) * P / 2 / N, n * w)
    return P / 2, turned(math.sqrt(2) * (np.cos(x) @ (n * w * b) - np.sin(x) @ (n * w * a)))


def turned(F): z = int(np.argmin(np.abs(F[:N]))); G = np.abs(np.roll(F[:N], -z)); return np.r_[G, G[0]]


def at_state(path):
    """the same from a state: the field's slope along the cone, carried to the center along the outgoing rays"""
    from scipy.interpolate import make_interp_spline
    h = float(open(path).read().split("\n")[2].split()[0]); track = subprocess.run([os.path.expanduser(KW["bin"]), "track", path], capture_output=True, text=True, check=True).stdout
    s, p, g, _ = np.array([[float(v) for v in l.split()] for l in track.splitlines() if l]).T

    def per(f, sign): return make_interp_spline(np.r_[s - h, s, s + h, s + 2 * h, 3 * h], np.r_[sign * f, f, sign * f, f, sign * f[0]], k=5)
    n = 2 * N; x = np.arange(n) * h / n; k = np.fft.fftfreq(n, 1 / n) * 2 * math.pi / h; left = np.fft.ifft(np.fft.fft(per(2 / g, 1)(x)) / (1 - 1j * k)).real
    left = make_interp_spline(np.r_[x - h, x, x + h, x + 2 * h, 3 * h], np.r_[left, left, left, left, left[0]], k=5); near = np.linspace(-h / 2, 2.6 * h, 40001); U = near - np.log(left(near))
    v = np.interp(np.interp(0, near, U) + np.arange(N) * h / N, U, near); return h, turned(math.sqrt(2) * per(p, -1)(v) * left(v))


def table():
    mean = {(r["solution"], float(r["D"])): (float(r["half_period"]), float(r["mean_rate"])) for r in rows("core_rings_slopes.csv")}; out, bad = ["solution,D,half_period,share,rate"], 0
    for k, D, (h, F) in [(k, 4.0, at_four(k)) for k in (3, 4, 5, 6)] + [(int(Path(p).name[1]), float(Path(p).name.split("_")[1]), at_state(p)) for p in ARGS[1:]]:
        ref = mean.get((str(k), D)); m = F[:N].mean(); same = bool(ref) and abs(h / ref[0] - 1) < 1e-6; bad += same and abs(m / ref[1] - 1) > 1e-5
        print(f"solution {k}, D {D:g}: half period {h:.6f}, mean rate {m:.6f}, " + ("no stored one" if not ref else f"off the stored one by {abs(m / ref[1] - 1):.1e}" + ("" if same else f" (from another state, half period {ref[0]:.6f}: not counted)")))
        out += [f"{k},{D:g},{h:.6f},{x:.2f},{F[round(x * N)]:.5f}" for x in SHARES]
    OUT.write_text("\n".join(out) + "\n"); return bool(bad)


def check():
    R = {}; bad = 0
    for r in rows("rest_shape.csv"): R.setdefault((int(r["solution"]), float(r["D"])), (float(r["half_period"]), []))[1].append(float(r["rate"]))
    if MUT == "swap": R[(5, 4.0)] = R[(5, 6.0)]
    if MUT == "scale": R[(6, 5.0)] = (R[(6, 5.0)][0], [1.05 * v for v in R[(6, 5.0)][1]])
    for D in sorted({d for _, d in R}):
        q = {k: v for (k, d), v in R.items() if d == D and k >= 4}
        if len(q) < 2: continue
        short = min(h for h, _ in q.values()); F = {k: [float(np.interp(x * (short / h if MUT == "time" else 1), SHARES, f)) for x in MIDDLE] for k, (h, f) in q.items()}
        gap = max(max(c) - min(c) for c in zip(*F.values())); ok = gap < 0.05; bad += not ok; print("ok  " if ok else "FAIL", f"D {D:g}, solutions {' '.join(map(str, sorted(q)))}: within {gap:.3f} for shares 0.3 to 0.5 (bar 0.05)")
    far = max(abs(f[i] - F[round(x * N)]) for k in (3, 4, 5, 6) for h, F in [at_four(k)] for _, f in [R[(k, 4.0)]] for i, x in enumerate(SHARES)); ok = far < 1e-4; bad += not ok; print("ok  " if ok else "FAIL", f"D 4 rows against solution_harmonics.csv: {far:.1e}")
    print("PASS" if not bad else "FAIL"); return bool(bad)


def line():
    """F/sqrt(F^2 - 1) against the share, 0.25 to 0.6: a path at the constant distance rho0 from the fixed point of the boost makes it straight, with the slope sqrt(n) h/rho0"""
    size = {(r["solution"], float(r["D"])): 2 * float(r["rho0"]) / float(r["period"]) for r in rows("growth_low_d_path.csv")}; R = {}
    for r in rows("rest_shape.csv"): R.setdefault((float(r["D"]), r["solution"]), []).append((float(r["share"]), float(r["rate"])))
    for (D, k), q in sorted(R.items()):
        x, F = np.array([c for c in q if 0.249 < c[0] < 0.601]).T; y = F / np.sqrt(F * F - 1); p = np.polyfit(x, y, 1); c = size.get((k, D)); want = math.sqrt(D - 2) / c if c else 0
        print(f"D {D:g}, solution {k}: slope {p[0]:.4f}, bend {100 * np.abs(np.polyval(p, x) / y - 1).max():.2f} %, " + (f"rho0/h {c:.4f} asks for {want:.4f}, off by {100 * (p[0] / want - 1):+.1f} %" if c else "rho0 not stored"))


if __name__ == "__main__":
    sys.exit(table() if ARGS[:1] == ["table"] else line() if ARGS[:1] == ["line"] else check())
