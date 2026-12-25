#!/usr/bin/env python3
"""How large each field of the RT solution becomes as D falls to 3, and whether the sizes point to one end of the branch.

    python3 solver/rt/rt_sizes.py OUT.csv STATE...    states of rtshoot (`rtshoot 1`) of one solution on dense nodes
    python3 solver/rt/rt_sizes.py --selftest          planted laws and planted peaks

A STATE is on nodes at most 0.02 apart, as for rt_peak.py. The fields are W = eps omega_1, eps = sqrt(D - 3), and s_i, d_i
(i = 2, 3, 4). Of each the size is the largest |f| over 0 <= xi < 1 and t, from a spline around the largest value on the
grid; _mean is that of its mean over t, _osc that of the rest. Then, from neighboring states (no fit):

  q       -d ln size / d ln eps
  e0, r   of the law (eps - e0)^-r through the state: 1/q = (1 - e0/eps) / r is a line in 1/eps
  _s      e0 and r from the size's slope in eps, which a constant added to the law leaves alone

A size that follows such a law gives the same e0 and r at every state; for a power of eps e0 is 0.
"""
import csv
import sys

import numpy as np
from scipy.interpolate import CubicSpline, RectBivariateSpline

from rt_turn import load, slope

FIELDS = "W s2 d2 s3 d3 s4 d4".split()
SIZES = ["Delta", "mu"] + FIELDS + [f + p for f in FIELDS[:5] for p in ("_mean", "_osc")]
UP = 8


def fine(f, half):
    """rows f, each one period on m points, at UP points per point; half: f changes sign over the period"""
    m = f.shape[1]
    k = np.arange(-(m // 2), m - m // 2)
    c = np.fft.fft(f * np.exp(-1j * np.pi * np.arange(m) / m) if half else f, axis=1)[:, k % m] / m
    if not half:
        c[:, 0] = 0
    p = np.zeros((len(f), UP * m), complex)
    p[:, k % (UP * m)] = c
    d = np.fft.ifft(p, axis=1) * UP * m
    return (d * np.exp(1j * np.pi * np.arange(UP * m) / (UP * m)) if half else d).real


def top(f, x, half):
    """the largest |f|, its xi and its t / (2 pi), of rows f at the nodes x"""
    n = f.shape[1]
    i, j = np.unravel_index(np.abs(f).argmax(), f.shape)
    a = max(0, min(i - 5, len(x) - 11))
    jj = np.arange(j - 40, j + 41)
    sign = np.sign(f[i, j]) * np.where(((jj < 0) | (jj >= n)) & half, -1.0, 1.0)
    sp = RectBivariateSpline(x[a:a + 11], jj.astype(float), f[a:a + 11][:, jj % n] * sign, kx=5, ky=5)
    lo, hi, tl, th = x[max(i - 3, 0)], x[min(i + 3, len(x) - 1)], j - 32.0, j + 32.0
    for _ in range(9):
        u, v = np.linspace(lo, hi, 61), np.linspace(tl, th, 129)
        g = sp(u, v)
        p, q = np.unravel_index(g.argmax(), g.shape)
        du, dv = (hi - lo) / 12, (th - tl) / 12
        lo, hi, tl, th = max(u[p] - du, x[0]), min(u[p] + du, x[-1]), v[q] - dv, v[q] + dv
    return g.max(), u[p], (v[q] / n) % 1


def sizes(path):
    eps, D, m, nodes, z = load(path)
    x = np.array([0.0] + nodes)
    out = {"eps": eps, "D": D, "Delta": 2 * np.pi * (2 * z[-1] + z[m:2 * m].mean()), "mu": z[-1]}
    center = {2: z[:m], 4: z[m:2 * m], 6: z[2 * m:3 * m]}
    for j, f in enumerate(FIELDS):
        a = np.array([center.get(j, np.zeros(m))] + [z[m * (3 + 7 * i + j):][:m] for i in range(len(nodes))])
        b = fine(a * (eps if f == "W" else 1), j >= 5)
        out[f], out[f + "_xi"], out[f + "_t"] = top(b, x, j >= 5)
        if j < 5:
            mean = b.mean(1)
            out[f + "_mean"] = np.abs(CubicSpline(x, mean)(np.linspace(0, x[-1], 20001))).max()
            out[f + "_osc"] = top(b - mean[:, None], x, False)[0]
    return out


def law(eps, y):
    q = -slope(np.log(eps), np.log(np.abs(y))[:, None], 2)[:, 0]
    k = slope(1 / eps, (1 / q)[:, None], 1)[:, 0]
    c = 1 / q - k / eps
    return q, -k / c, 1 / c


def law_of_slope(eps, y):
    out = np.full((2, len(eps)), np.nan)
    _, e0, r = law(eps[2:-2], slope(eps, y[:, None], 2)[2:-2, 0])
    out[:, 2:-2] = e0, r - 1
    return out


def table(paths):
    R = sorted((sizes(p) for p in paths), key=lambda r: r["eps"])
    eps = np.array([r["eps"] for r in R])
    for n in SIZES:
        y = np.array([r[n] for r in R])
        for name, v in zip(("q", "e0", "r", "e0_s", "r_s"), (*law(eps, y), *law_of_slope(eps, y))):
            for r, a in zip(R, v):
                r[f"{name}_{n}"] = a
    return R


def selftest():
    eps = np.concatenate([[0.00268, 0.0029], np.arange(0.00307, 0.0036, 5e-5), np.geomspace(0.0037, 0.03, 30)])
    ok = True
    for name, y, r, e0, of_slope in [
            ("(eps - 0.0024)^-0.5", (eps - 0.0024) ** -0.5, 0.5, 0.0024, False), ("eps^-0.27", eps ** -0.27, 0.27, 0, False),
            ("5 + (eps - 0.0019)^-0.34", 5 + (eps - 0.0019) ** -0.34, 0.34, 0.0019, True),
            ("5 - ln(eps - 0.0024)", 5 - np.log(eps - 0.0024), 0, 0.0024, True)]:
        e, p = law_of_slope(eps, y) if of_slope else law(eps, y)[1:]
        good = np.allclose(e[5:12], e0, atol=5e-5) and np.allclose(p[5:12], r, atol=0.03)
        if of_slope:
            good &= not np.allclose(law(eps, y)[1][5:12], e0, atol=5e-5)
        ok &= good
        print(f"{name}: e0 {e[5]:.5f} to {e[11]:.5f}, r {p[5]:.3f} to {p[11]:.3f}: {'as planted' if good else 'WRONG'}")
    x, t = np.arange(50) / 50, np.arange(128) / 128
    ridge = x[:, None] - 0.413 - np.sin(2 * np.pi * (t - 0.39)) / (4 * np.pi)
    for name, f, half, want in [
            ("a peak of a field that changes sign", 2.5 * np.exp(-((x[:, None] - 0.413) / 0.11) ** 2) * np.cos(np.pi * (t - 0.977)), True, (2.5, 0.413, 0.977)),
            ("a peak on a slanted ridge", 3 * np.exp(-(ridge / 0.05) ** 2 + 8 * (np.cos(2 * np.pi * (t - 0.39)) - 1)), False, (3, 0.413, 0.39))]:
        g = top(fine(f, half), x, half)
        good = np.allclose(g, want, rtol=1e-4)
        ok &= good
        print(f"{name}: {g[0]:.6f} at xi {g[1]:.5f}, t {g[2]:.5f}: {'as planted' if good else 'WRONG'}")
    return ok


if __name__ == "__main__":
    if sys.argv[1:] == ["--selftest"]:
        sys.exit(0 if selftest() else 1)
    R = table(sys.argv[2:])
    with open(sys.argv[1], "w", newline="") as f:
        w = csv.DictWriter(f, list(R[0]), lineterminator="\n")
        w.writeheader()
        w.writerows([{k: "" if np.isnan(v) else f"{v:.16g}" if k in ("eps", "D") else f"{v:.8g}" for k, v in r.items()} for r in R])
