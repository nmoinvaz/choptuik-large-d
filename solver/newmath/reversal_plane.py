#!/usr/bin/env python3
"""reversal_plane.py: the rate of the field at the center beside one reversal, continued to complex time (notes/CENTER_POLE.md, #1326).

    reversal_plane.py table STATE.txt [--bin=FILE]  reversal_plane_curve.csv: F on the real axis, and reversal_plane.csv: log10 |F| on a grid of complex x = -ln T, x = 0 at a reversal of solution 4 at D = 4, F = sqrt2 dphi/dln T
    reversal_plane.py --check [--mutate=data|half]   the singularity nearest to real time: its distance against center_pole.csv (1e-3) and its residue against 1/sqrt(D - 1) (2 %); and the same code on
                                                  tanh, whose singularities are known; exit 1 on a miss

STATE.txt is s4_4_G2.txt of raw I1326-flow-mm5, a solution file of flow_period, whose program must be built (flow_period.py, BIN).  F is continued by a rational approximation (AAA: Nakatsukasa, Sete and Trefethen, SIAM J. Sci. Comput. 40,
A1494 (2018)).  The approximation replaces the cut that starts at the singularity by a row of poles above it, so the values there are not drawn."""
import csv
import math
import sys
from pathlib import Path

import numpy as np
from scipy.linalg import eig

HERE = Path(__file__).resolve().parent; OUT, CURVE = HERE / "reversal_plane.csv", HERE / "reversal_plane_curve.csv"; MUT = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--mutate=")), "")


def aaa(x, f, tol):
    J, zs, fs, R = list(range(len(x))), [], [], np.full(len(x), f.mean())
    for _ in range(40):
        k = max(J, key=lambda i: abs(f[i] - R[i])); zs.append(x[k]); fs.append(f[k]); J.remove(k); C = 1 / (x[J][:, None] - np.array(zs)); w = np.linalg.svd((f[J][:, None] - np.array(fs)) * C)[2][-1]; R = f.copy(); R[J] = (C @ (w * fs)) / (C @ w)
        if abs(f - R).max() < tol * abs(f).max(): break
    zs, fs, n = np.array(zs), np.array(fs), len(zs); B = np.eye(n + 1); B[0, 0] = 0; P = eig(np.block([[np.zeros((1, 1)), w[None]], [np.ones((n, 1)), np.diag(zs)]]), B)[0]; P = P[np.isfinite(P)]
    return (lambda z: (w * fs / (z - zs)).sum() / (w / (z - zs)).sum()), P, np.array([(w * fs / (q - zs)).sum() / (-(w / (q - zs) ** 2).sum()) for q in P])


def nearest(P, res):
    k = min((i for i in range(len(P)) if P[i].imag > 0.02 and abs(P[i].real) < 0.3 and abs(res[i]) > 0.2), key=lambda i: P[i].imag); return P[k], res[k]


def curve():
    Q = [(float(r["x"]), float(r["rate"])) for r in csv.DictReader(open(CURVE, newline=""))]; x, f = (np.array(c) for c in zip(*Q)); return x, f * (1 + 0.05 * np.sin(9 * x)) if MUT == "data" else f


def read(state):
    keep, sys.argv = sys.argv, sys.argv[:1]; sys.path.insert(0, str(HERE)); import flow_period as fp; sys.argv = keep; fp.BIN = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--bin=")), fp.BIN)
    D, h, u, F, _ = fp.center(state); u = -np.asarray(u); o = np.argsort(u); u, F = u[o], np.asarray(F)[o]; k = next(i for i in range(len(F) - 1) if F[i] < 0 <= F[i + 1] and abs(u[i] - u.mean()) < h)
    a = u[k] - F[k] * (u[k + 1] - u[k]) / (F[k + 1] - F[k]); m = abs(u - a) < 1.1; x, f = u[m] - a, F[m]; n = np.linspace(0, len(x) - 1, 500).astype(int)
    with open(CURVE, "w", newline="") as q: w = csv.writer(q, lineterminator="\n"); w.writerow(["x", "rate"]); w.writerows((f"{b:.14g}", f"{c:.14g}") for b, c in zip(x[n], f[n]))


def main():
    if "table" in sys.argv: read(sys.argv[sys.argv.index("table") + 1])
    x, f = curve(); F, P, res = aaa(x, f, 1e-9); p, q = nearest(P, res); print(f"singularity at {p:.5f}, residue {q:.5f}, 1/sqrt(3) = {1 / math.sqrt(3):.5f}")
    if "--check" not in sys.argv:
        with open(OUT, "w", newline="") as h:
            w = csv.writer(h, lineterminator="\n"); w.writerow(["x", "y", "log10_rate"])
            for b in np.linspace(-0.3, 0.3, 61): w.writerows((f"{a:.3f}", f"{b:.3f}", f"{math.log10(max(abs(F(complex(a, b) + 1e-9)), 1e-6)):.3f}") for a in np.linspace(-0.6, 0.6, 81))
        return
    d = next(float(r["delta"]) for r in csv.DictReader(y for y in open(HERE / "center_pole.csv", newline="") if y[0] != "#") if r["solution"] == "4" and float(r["D"]) == 4) * (2 if MUT == "half" else 1); ok = abs(p.imag - d) < 1e-3 and abs(abs(q) * math.sqrt(3) - 1) < 0.02
    print(f"{'ok  ' if ok else 'FAIL'} distance {p.imag:.5f} against {d:.5f}"); t = np.linspace(-3, 3, 400); _, P, res = aaa(t, np.round(np.tanh(2 * t), 6), 1e-5); a, b = nearest(P, res); good = abs(a - 0.25j * math.pi) < 2e-3 and abs(b - 0.5) < 0.01
    print(f"{'ok  ' if good else 'FAIL'} tanh 2t: {a:.4f} against {math.pi / 4:.4f}i, residue {b:.4f} against 0.5"); sys.exit(not (ok and good))


if __name__ == "__main__": main()
