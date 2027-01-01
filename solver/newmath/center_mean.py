#!/usr/bin/env python3
"""center_mean.py: the mean of the center's rate F over three variables, from a `flow_period track` file (columns s, p0, g1, q^2).

    center_mean.py mean TRK H [--solution=K] [--write]   F = sqrt2 |p0| T/R at the samples s of the track, T/R(s) = int_0^inf 2 e^-x / g1(s + x) dx, g1 periodic in s with
                                                         period H (the half period); prints the mean of F over the samples, over s (trapezoid, closed at H) and over -ln T
                                                         (the weight 2 / (g1 T/R) = -d ln T / ds, the mean of center_rate.csv); --solution=K at D = 4 compares the last with
                                                         mean_rate of center_rate.csv (exit 1 above 2e-3 relative); --write adds the row to center_mean.csv
    center_mean.py selftest [--mutate=clock|samples|open|g1]   a planted g1 = 1 / (1 + a cos(2 pi s / H)) and p0 = c (1 + b sin(2 pi s / H)), whose T/R is closed form,
                                                         on steps of the track's uneven kind, against the mean over ln T read off a uniform grid of ln T; exit 1 above 1e-5.
                                                         The mutations use the weight of s, of the samples, a track left open at H, and a constant g1, and must exit 1

T is the proper time left at the center, s = -ln R the flow clock, so ln T = ln (T/R) - s and d ln T / ds = -2 / (g1 T/R). The track has uneven steps in s
(0.0009 to 0.016 for solution 4 at D = 4), so its mean over the samples is over nothing in particular, and the mean over s is a mean over the flow clock; center_rate.csv
takes a mean over ln T at the center. The tracks of solutions 4 to 6 are in the raw folder I1335-ringturn-dh170/track (git clone
https://github.com/nmoinvaz/choptuik-large-d-raw2 ../choptuik-large-d-raw2). Needs numpy and scipy."""
import csv
import math
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.interpolate import CubicSpline

HERE = Path(__file__).resolve().parent
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
KW = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
MUT = KW.get("mutate", "")
COLUMNS = ["solution", "D", "half_period", "samples", "mean_samples", "mean_over_s", "mean_over_lnT", "mean_rate_center_rate", "miss"]


def t_over_r(s, g1, h):
    """T/R at each s from the periodic spline of g1"""
    cs = CubicSpline(np.r_[s, h], np.r_[g1, g1[0]], bc_type="periodic")

    def one(x):
        f = lambda sig: 2 * np.exp(-sig) / cs((x + sig) % h)
        return sum(quad(f, k * h, (k + 1) * h, limit=200)[0] for k in range(int(40 / h) + 2))
    return np.array([one(x) for x in s])


def means(s, p0, g1, tr, h):
    """the three means of F = sqrt2 |p0| T/R: over the samples, over s, over -ln T (the weight 2 / (g1 T/R)), each on the track closed at h"""
    F = math.sqrt(2) * np.abs(p0) * tr
    w = 2 / (g1 * tr)
    if MUT == "clock":
        w = np.ones_like(w)
    if MUT != "open":
        s, F, w = np.r_[s, h], np.r_[F, F[0]], np.r_[w, w[0]]
    by_samples = float(F.mean()) if MUT != "samples" else float(np.trapezoid(F, s) / (s[-1] - s[0]))
    by_s = float(np.trapezoid(F, s) / (s[-1] - s[0]))
    by_lnt = float(np.trapezoid(F * w, s) / np.trapezoid(w, s))
    if MUT == "samples":
        by_lnt = float(F.mean())
    return by_samples, by_s, by_lnt, float(np.trapezoid(w, s))


def selftest():
    h, a, b, c = 7.5, 0.35, 0.5, 1.7
    k = 2 * math.pi / h
    steps = np.r_[np.full(300, 0.004), np.full(200, 0.016), np.full(300, 0.004), np.full(150, 0.03)]
    s = np.r_[0, np.cumsum(steps)]
    s = s[s < h - 0.01]
    g1 = 1 / (1 + a * np.cos(k * s))
    if MUT == "g1":
        g1 = np.ones_like(s)
    p0 = c * (1 + b * np.sin(k * s))
    tr = t_over_r(s, g1, h)
    exact = 2 + 2 * a * (np.cos(k * s) - k * np.sin(k * s)) / (1 + k * k)
    bad = 0
    e = float(np.abs(tr / exact - 1).max())
    ok = e < 1e-6
    bad += not ok
    print("ok  " if ok else "FAIL", f"T/R against its closed form: {e:.1e}")
    by_samples, by_s, by_lnt, wsum = means(s, p0, g1, tr, h)
    x = np.linspace(0, h, 400001)
    Tx = 2 + 2 * a * (np.cos(k * x) - k * np.sin(k * x)) / (1 + k * k)
    lnT = np.log(Tx) - x
    Fx = math.sqrt(2) * c * np.abs(1 + b * np.sin(k * x)) * Tx
    u = np.linspace(lnT[-1], lnT[0], 2000001)
    want = float(np.mean(np.interp(u, lnT[::-1], Fx[::-1])))
    ok = abs(by_lnt / want - 1) < 1e-5
    bad += not ok
    print("ok  " if ok else "FAIL", f"mean over ln T {by_lnt:.6f} against the uniform grid of ln T {want:.6f}")
    ok = abs(wsum / h - 1) < 1e-5
    bad += not ok
    print("ok  " if ok else "FAIL", f"the weight integrates to {wsum:.6f} over s, ln T falls by h = {h}")
    ok = abs(by_s / want - 1) > 0.02 and abs(by_samples / want - 1) > 0.02
    bad += not ok
    print("ok  " if ok else "FAIL", f"the mean over s ({by_s:.4f}) and over the samples ({by_samples:.4f}) differ from it by more than 2%")
    print("PASS" if not bad else "FAIL")
    return bool(bad)


def mean_cmd():
    trk, h = ARGS[1], float(ARGS[2])
    a = np.loadtxt(trk)
    s, p0, g1 = a[:, 0], a[:, 1], a[:, 2]
    tr = t_over_r(s, g1, h)
    by_samples, by_s, by_lnt, wsum = means(s, p0, g1, tr, h)
    print(f"{trk}: {len(s)} samples, s from {s[0]:.4f} to {s[-1]:.4f}, half period {h}")
    print(f"weight 2 / (g1 T/R) integrates to {wsum:.5f} over the closed s range (ln T falls by h)")
    print(f"mean over the samples {by_samples:.4f}")
    print(f"mean over s           {by_s:.4f}")
    print(f"mean over -ln T       {by_lnt:.4f}")
    miss = ""
    ref = ""
    if "solution" in KW:
        ref = next(r["mean_rate"] for r in csv.DictReader(open(HERE / "center_rate.csv")) if r["solution"] == KW["solution"])
        miss = by_lnt / float(ref) - 1
        print(f"center_rate.csv mean_rate of solution {KW['solution']} {ref}: the mean over -ln T differs by {miss:+.1e}")
    if "write" in KW:
        row = dict(zip(COLUMNS, [KW.get("solution", ""), KW.get("D", ""), h, len(s), f"{by_samples:.4f}", f"{by_s:.4f}", f"{by_lnt:.4f}", ref, f"{miss:.1e}" if miss != "" else ""]))
        path = HERE / "center_mean.csv"
        rows = [r for r in csv.DictReader(open(path))] if path.exists() else []
        rows = [r for r in rows if r["solution"] != row["solution"] or r["D"] != row["D"]] + [row]
        with open(path, "w", newline="") as f:
            wr = csv.DictWriter(f, COLUMNS, lineterminator="\n")
            wr.writeheader()
            wr.writerows(sorted(rows, key=lambda r: (r["solution"], r["D"])))
    return 1 if miss != "" and abs(miss) > 2e-3 else 0


if __name__ == "__main__":
    cmd = ARGS[0] if ARGS else ""
    sys.exit({"selftest": selftest, "mean": mean_cmd}.get(cmd, lambda: print(__doc__) or 2)())
