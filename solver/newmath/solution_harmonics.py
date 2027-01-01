#!/usr/bin/env python3
"""solution_harmonics.py: the free data of solutions 1 to 6 at D = 4 as Fourier coefficients, from which a second program can start (notes/FLOW_PERIOD.md, #1326). Data of paper/family.

    solution_harmonics.py table STATE.txt ... --bin=PROGRAM    solution_harmonics.csv, from solution files of flow_period in the order of the solutions (the finest grid of each: raw I1326-flow-low-mm5
                                         s1, s2, s3, s5 _4_G3, I1326-flowperiods-mm5 s4_4_G2, I1326-flow6-mm5 s6_4_G3). Exits 1 when the sums miss the stored states
    solution_harmonics.py --check [--mutate=drop|phase|scale|cone|radius]    the sums against family_fields.csv (center) and cone_field.csv (cone, solution 1), and the size of the last harmonics; exit 1 on a miss

Each function is the sum over the rows of cos_part cos(n x) + sin_part sin(n x), x = 2 pi s / period, s = -ln T, T the proper time left at the center when an outgoing light ray leaves it, s = 0 where the
field at the center passes zero upward:
    center   phi at the center, odd n                          phi as in G_ab = 4 (d_a phi d_b phi - g_ab (d phi)^2 / 2); with G = 1 units (G_ab = 8 pi T_ab) the field is phi / sqrt(2 pi)
    cone     phi where the ray meets the past light cone of the singularity, odd n
    radius   the area radius there over T, even n"""
import csv
import math
import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent; OUT = HERE / "solution_harmonics.csv"; GRID, DROP = 8192, 1e-11
HEAD = """# Discretely self-similar solutions 1 to 6 of the spherically symmetric massless scalar field with gravity in four dimensions, D = 4.
# Each function is the sum over its rows of cos_part cos(n x) + sin_part sin(n x), x = 2 pi s / period, s = -ln T. T is the proper time left at the center when an outgoing light ray leaves it.
# s = 0 where the field at the center passes zero upward. The period is the paper's Delta; after half of it center and cone change sign. Coefficients below 1e-11 are left out.
# center: the field phi at the center. cone: phi where that ray meets the past light cone of the singularity. radius: the area radius there, divided by T.
# phi is scaled so that G_ab = 4 (d_a phi d_b phi - g_ab (d phi)^2 / 2). With G_ab = 8 pi T_ab the field is phi / sqrt(2 pi).
"""
KW = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a); ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]; MUT = KW.get("mutate", "")


def read(path):
    """the half period h and, on a uniform grid of u over the whole period, phi at the center, phi on the cone and R/T; then the same at the stored pieces, from the states themselves"""
    import numpy as np
    from scipy.interpolate import make_interp_spline
    sys.path.insert(0, str(HERE)); keep, sys.argv = sys.argv, sys.argv[:1]; import family_referee as r; sys.argv = keep
    o = r.Saved(path); h = o.h; track = subprocess.run([os.path.expanduser(KW["bin"]), "track", path], capture_output=True, text=True, check=True).stdout; s, p, g, q2 = np.array([[float(v) for v in l.split()] for l in track.splitlines() if l]).T

    def per(f, sign): return make_interp_spline(np.r_[s - h, s, s + h, s + 2 * h, 3 * h], np.r_[sign * f, f, sign * f, f, sign * f[0]], k=5)
    n = 2 * GRID; x = np.arange(n) * h / n; k = np.fft.fftfreq(n, 1 / n) * 2 * math.pi / h
    left = per(np.r_[2 / g], 1)(x); left = np.fft.ifft(np.fft.fft(left) / (1 - 1j * k)).real; y = np.r_[x - h, x, x + h, x + 2 * h, 3 * h]; left = make_interp_spline(y, np.r_[left, left, left, left, left[0]], k=5)   # T/R along the cone
    # the track gives q2 = g/gbar - 1 on the cone, so 2 m/r = q2/(1 + q2) there, and the field equation along the cone, d(2 m)/d ln r = 2 r (1 - 2 m/r) (d phi/d ln r)^2, gives the rate of phi up to its sign
    square = np.maximum(q2 - per(q2, 1).derivative()(s) / (1 + q2), 0) / 2; q = np.sqrt(square); i = int(np.argmin(square)); turns = [c for c in (i - 1, i, i + 1) if 3 <= c <= len(q) - 3]
    if turns: q[min(turns, key=lambda c: abs(np.diff(np.r_[q[c - 3:c], -q[c:c + 3]], 2)).max()):] *= -1
    total = per(q, -1).antiderivative()
    cone = lambda v: total(v) - (total(0) + total(h)) / 2
    U = lambda v: v - np.log(left(v)); u0 = float(U(0.0)); u = u0 + np.arange(2 * GRID) * h / GRID; near = np.linspace(-h / 2, 2.6 * h, 40001); v = np.interp(u, U(near), near); ray = per(g, 1)
    for _ in range(4): v -= (U(v) - u) * ray(v) * left(v) / 2                     # d u/d s = 2 / (g T/R)
    assert abs(U(v) - u).max() < 1e-12
    slope = per(p, -1)(v) * left(v); f = np.fft.fft(slope); m = np.fft.fftfreq(len(u), 1 / len(u)); f[1:] /= 1j * m[1:] * math.pi / h; f[0] = 0; center = np.fft.ifft(f).real
    at = np.arange(o.S) * h / o.S; stored = [(float(H[0]), float((G.B @ H)[-1])) for G, H in ((G, o(j, G.X)) for j, G in enumerate(o.grids(20)))]
    return h, u, center, cone(v), 1 / left(v), U(at), np.array(stored)


def table():
    import numpy as np
    out, bad = [], 0
    for k, path in enumerate(ARGS[1:], 1):
        h, u, center, cone, radius, at, stored = read(path); n = len(u); c = np.fft.rfft(center) / n; w = math.pi / h
        value = lambda c, x: (c[0].real + 2 * np.sum(c[1:200 * k + 200] * np.exp(1j * np.outer(x, np.arange(1, 200 * k + 200))), axis=1)).real
        if value(c, np.array([w * (at[0] - u[0])]))[0] * stored[0, 0] < 0: center = -center; c = -c
        if np.mean(cone[:: n // 64] * center[:: n // 64]) * np.mean(stored[:, 0] * stored[:, 1]) < 0 or abs(cone[0] - stored[0, 1]) > abs(cone[0] + stored[0, 1]): cone = -cone
        i = next(i for i in range(n) if center[i - 1] < 0 <= center[i]); a, b = u[i] - h / GRID, u[i]
        for _ in range(60):
            mid = (a + b) / 2; a, b = (mid, b) if value(c, np.array([w * (mid - u[0])]))[0] < 0 else (a, mid)
        zero = (a + b) / 2; turn = np.exp(1j * w * (zero - u[0]) * np.arange(n // 2 + 1)); need = {}
        for name, f, odd in (("center", center, 1), ("cone", cone, 1), ("radius", radius, 0)):
            c = np.fft.rfft(f) / n * turn; c[1:] *= 2; wrong = float(abs(c[1 - odd::2]).max()); last = max(j for j in range(odd, n // 4, 2) if abs(c[j]) > DROP); rows = [(j, float(c[j].real), float(-c[j].imag)) for j in range(odd, last + 1, 2)]; out += [(k, f"{2 * h:.13f}", name, j, f"{a:.13f}", f"{b:.13f}") for j, a, b in rows]
            x = w * (u[:: 7] - zero); total = sum(a * np.cos(j * x) + b * np.sin(j * x) for j, a, b in rows); tail = np.cumsum([math.hypot(a, b) for _, a, b in rows][::-1])[::-1]; need[name] = next((i for i, t in enumerate(tail) if t < 1e-8), len(rows))
            miss = float(abs(total - f[:: 7]).max()); xs = w * (at - zero); here = {"center": stored[:, 0], "cone": stored[:, 1]}.get(name); state = float(abs(sum(a * np.cos(j * xs) + b * np.sin(j * xs) for j, a, b in rows) - here).max()) if here is not None else 0.0; ok = miss < 1e-8 and wrong < 1e-8 and state < (1e-8 if name == "center" else 1e-5); bad += not ok
            print(f"{'ok  ' if ok else 'FAIL'} solution {k}, {name}: {len(rows)} harmonics to n = {last}, {need[name]} of them for 1e-8; sum against the function {miss:.1e}, against the stored pieces {state:.1e}, harmonics of the other kind {wrong:.1e}")
    with open(OUT, "w", newline="") as q: q.write(HEAD); w = csv.writer(q, lineterminator="\n"); w.writerow(["solution", "period", "function", "n", "cos_part", "sin_part"]); w.writerows(out)
    sys.exit(bool(bad))


def check():
    R, per, bad = {}, {}, 0
    for q in csv.DictReader(l for l in open(OUT, newline="") if l[0] != "#"): k = int(q["solution"]); per[k] = float(q["period"]); R.setdefault((k, q["function"]), []).append((int(q["n"]), float(q["cos_part"]), float(q["sin_part"])))
    if MUT == "drop": R[3, "center"].pop(4)
    if MUT == "phase": R[2, "center"] = [(n, a, -b) for n, a, b in R[2, "center"]]
    if MUT == "scale": R[6, "center"] = [(n, a, b * 1.00001) for n, a, b in R[6, "center"]]
    if MUT == "cone": R[1, "cone"] = [(n, a, b * 1.01) for n, a, b in R[1, "cone"]]
    if MUT == "radius": R[1, "radius"] = [(n, a * 1.0001, b) for n, a, b in R[1, "radius"]]
    value = lambda key, x: sum(a * math.cos(n * x) + b * math.sin(n * x) for n, a, b in R[key]); F = {}
    for q in csv.DictReader(open(HERE / "family_fields.csv", newline="")): F.setdefault(int(q["solution"]), []).append((float(q["period"]), float(q["field"])))

    def say(name, miss, most):
        nonlocal bad
        ok = miss <= most; bad += not ok; print(f"{'ok  ' if ok else 'FAIL'} {name}: {miss:.1e}, allowed {most:g}")
    for k, v in sorted(F.items()):
        # that file holds the field at the points of a grid of 8192 a period that lie nearest to its 301 times, counted from the first one after the zero
        a, b, n = 0.0, 2 * math.pi / 8192, len(v) - 1
        for _ in range(50): mid = (a + b) / 2; a, b = (mid, b) if value((k, "center"), mid) < v[0][1] else (a, mid)
        say(f"solution {k}, center against family_fields.csv", max(abs(value((k, "center"), a + 2 * math.pi * round(8192 * i / n) / 8192) - f) for i, (_, f) in enumerate(v)), 2e-6); say(f"solution {k}, period", abs(per[k] - v[0][0]), 1e-9)
        for f in ("center", "cone", "radius"): say(f"solution {k}, {f}: the last two harmonics", sum(math.hypot(a, b) for _, a, b in R[k, f][-2:]), 1e-10)
    C = {}
    for q in csv.DictReader(open(HERE / "cone_field.csv", newline="")): C[float(q["time"])] = (float(q["cone"]), float(q["field"]))
    say("solution 1, radius over T against cone_field.csv", max(abs(value((1, "radius"), -2 * math.pi * math.log(t) / per[1]) - r / t) for t, (r, _) in C.items()), 2e-5); say("solution 1, field on the cone against cone_field.csv", max(abs(value((1, "cone"), -2 * math.pi * math.log(t) / per[1]) - f) for t, (_, f) in C.items()), 5e-5)
    sys.exit(bool(bad) or len(F) != 6)


if __name__ == "__main__":
    if "--check" in sys.argv: check()
    elif ARGS[:1] == ["table"]: table()
    else: sys.exit(__doc__)
