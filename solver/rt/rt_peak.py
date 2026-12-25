#!/usr/bin/env python3
"""The peak of omega_1 inside the light cone of the RT solutions as D falls to 3: its height, place, widths and area.

    python3 solver/rt/rt_peak.py OUT.csv NAME=STATE,STATE,... [NAME=...]     one solution per NAME
    python3 solver/rt/rt_peak.py --selftest                                 a planted peak of known numbers

A STATE is a file of rtshoot (`rtshoot 1`) on nodes at most 0.01 apart around the peak: `rtshoot regrid STATE OUT
--nodes=...` moves a stored state there without a new solve (rt_peak.csv: 0.02 apart, 0.005 from 0.2 to 0.62, and 0.985,
0.99, 0.993, 0.996, 0.998, 0.999, 0.9999). omega_1 is interpolated by its harmonics in t and by a cubic spline in xi, in
float64: nodes twice as far apart move the numbers by up to 4e-4 of their size. Columns, with e = D - 3:

  height              the largest |omega_1| over 0 < xi < 1 and t, with its sign
  xi, t               its place; t as a fraction of the period 2 pi
  width_xi, width_t   the full widths at half height along xi at that t and along t at that xi; empty where omega_1
                      stays above half its height all period
  area_xi             the integral of omega_1 over width_xi
  height_x_width      height * width_xi, constant for a front
  height_x_width_t    height * width_t
  area_all            the integral of omega_1 over 0 < xi < 1 at that t
  sqrt_e_*            sqrt(e) times the height and area_xi: of W = sqrt(e) omega_1
  slope_*             the local exponent d ln|.| / d ln e against the row before of the same solution
"""
import csv
import struct
import sys

import numpy as np
from scipy.interpolate import CubicSpline, RectBivariateSpline
from scipy.optimize import brentq

UP = 16  # points in t per grid point
COLS = ["height", "xi", "t", "width_xi", "width_t", "area_xi", "height_x_width", "height_x_width_t", "area_all"]


def load(path):
    """D, M, the nodes and omega_1 (nodes, t) of a state"""
    L = open(path).read().split("\n")
    assert L[0] == "rtshoot 1", path
    i = next(k for k, l in enumerate(L) if l.startswith("n ")) + 1
    n = int(L[i - 1].split()[1])
    z = np.array([struct.unpack(">d", bytes.fromhex(l.split()[0]))[0] for l in L[i : i + n]])
    M = int(L[2].split()[1])
    x = np.array([float(v) for v in L[3].split()[1:]])
    f = z[3 * M : (3 + 7 * len(x)) * M].reshape(len(x), 7, M)
    return float(L[1].split()[1]), M, x, f[:, 0]


def finer(w):
    """omega_1 on UP times as many points in t, by its harmonics"""
    M = w.shape[1]
    c = np.fft.rfft(w, axis=1)
    c[:, -1] *= 0.5
    pad = np.zeros((w.shape[0], M * UP // 2 + 1), complex)
    pad[:, : c.shape[1]] = c
    return np.fft.irfft(pad, M * UP, axis=1) * UP


def half(g, a, b, sign, h):
    """The first place from a towards b where g falls to h / 2, NaN without one"""
    s = np.linspace(a, b, 4001)
    v = sign * g(s) - h / 2
    k = np.flatnonzero(v < 0)
    if not len(k):
        return np.nan
    return brentq(lambda y: sign * g(y) - h / 2, s[k[0] - 1], s[k[0]])


def peak(x, w, together=True):
    """The columns of COLS for omega_1 = w on the nodes x; without `together`, the control's top"""
    f = finer(w)
    N = f.shape[1]
    # omega_1 is odd in xi: 0 at the centre
    xs = np.concatenate([[0.0], x])
    f = np.vstack([np.zeros(N), f])
    sp = CubicSpline(xs, f, axis=0)
    s = np.linspace(xs[0], xs[-1], 4001)
    v = sp(s)
    i, j = np.unravel_index(np.argmax(np.abs(v)), v.shape)
    sign = np.sign(v[i, j])
    # the top between grid points, by Newton's method in both variables: the ridge is oblique, so one variable at a time
    # would end beside it
    ends = np.arange(-UP, N + UP)
    bi = RectBivariateSpline(xs, ends / N, f[:, ends % N], s=0)
    x0, q = s[i], j / N
    for _ in range(20 if together else 0):
        d = lambda a, b: bi.ev(x0, q, a, b)
        step = np.linalg.solve([[d(2, 0), d(1, 1)], [d(1, 1), d(0, 2)]], [d(1, 0), d(0, 1)])
        x0, q = x0 - step[0], q - step[1]
        if np.abs(step).max() < 1e-11:
            break
    if together and np.abs(step).max() >= 1e-11:
        raise ValueError("no maximum of omega_1 near its largest grid value")
    ct = CubicSpline(np.arange(N + 1) / N, np.concatenate([f, f[:, :1]], 1), axis=1, bc_type="periodic")
    gx = CubicSpline(xs, ct(q % 1.0))
    if not together:
        r = gx.derivative().roots(extrapolate=False)
        x0 = r[np.argmax(sign * gx(r))]
    h = float(sign * gx(x0))
    lo, hi = half(gx, x0, 0.0, sign, h), half(gx, x0, xs[-1], sign, h)
    gt = CubicSpline(np.arange(-N, 2 * N + 1) / N, np.tile(sp(x0), 4)[: 3 * N + 1], bc_type="natural")
    tl, tr = half(gt, q, q - 1, sign, h), half(gt, q, q + 1, sign, h)
    if tr - tl > 1:
        tl = np.nan
    area = [float(gx.integrate(a, b)) for a, b in ((lo, hi), (0.0, xs[-1]))]
    out = [sign * h, x0, q % 1.0, hi - lo, tr - tl, area[0], sign * h * (hi - lo), sign * h * (tr - tl)]
    return out + area[1:]


def selftest():
    """An oblique Gaussian ridge of known height, place and widths, for two sets of numbers. The controls: a width read
    one node too large, and the top taken in one variable at a time. Both must miss the planted numbers."""
    x = np.concatenate([np.arange(0.02, 0.2, 0.02), np.arange(0.2, 0.62, 0.005), np.arange(0.62, 1.0, 0.02)])
    M, bad = 96, 0
    t = np.arange(M) / M
    for H, x0, t0, sx, st in ((50.0, 0.371, 0.443, 0.03, 0.06), (100.0, 0.366, 0.452, 0.02, 0.05)):
        u, bump = (x[:, None] - x0) / sx, 0
        for k in (-1, 0, 1):
            v = (t + k - t0) / st
            bump = bump + np.exp(-(u**2 + v**2 + 1.6 * u * v) / 2)
        w = -H * bump
        c = 2 * np.sqrt(2 * np.log(2))
        # the area of a Gaussian over its full width at half height is erf(sqrt(ln 2)) of it all, 0.76096811
        want = [-H, x0, t0, c * sx, c * st, -H * sx * np.sqrt(2 * np.pi) * 0.7609681085]
        for name, a, b in zip(COLS, peak(x, w), want):
            ok = abs(a / b - 1) < 1e-4
            bad += not ok
            print(f"{name:10s} {a:.8g} planted {b:.8g} {'ok' if ok else 'FAIL'}")
    flat = peak(x, w * 0 - np.exp(-(((x[:, None] - 0.37) / 0.03) ** 2) / 2) * (1 + 0.1 * np.cos(2 * np.pi * t)))[4]
    print("a ridge above half its height all period: width_t", flat, "ok" if np.isnan(flat) else "FAIL")
    bad += not np.isnan(flat)
    got = peak(x, w)[3]
    fires = abs((got + 0.005) / (c * sx) - 1) > 1e-4
    print("control, a width one node too large:", "caught" if fires else "NOT caught")
    alone = [abs(a / b - 1) > 1e-4 for a, b in zip(peak(x, w, together=False)[1:3], want[1:3])]
    print("control, the top in t on the grid, then in xi:", "caught" if any(alone) else "NOT caught")
    return int(bad > 0 or not fires or not any(alone))


def main(out, groups):
    rows = []
    for g in groups:
        name, files = g.split("=")
        last = None
        for D, M, x, w in sorted((load(p) for p in files.split(",")), key=lambda r: (-r[0], -r[1])):
            v = peak(x, w)
            fmt = lambda a: "" if np.isnan(a) else f"{a:.8g}"
            row = dict(solution=name, D=repr(D), M=M, **{c: fmt(a) for c, a in zip(COLS, v)})
            e = D - 3
            row.update({f"sqrt_e_{c}": fmt(np.sqrt(e) * v[COLS.index(c)]) for c in ("height", "area_xi")})
            for c, a, b in zip(COLS, v, last[1] if last else v):
                known = last and e != last[0] and not np.isnan(a * b)
                row["slope_" + c] = f"{np.log(abs(a / b)) / np.log(e / last[0]):.4f}" if known else ""
            last = (e, v)
            rows.append(row)
    with open(out, "w", newline="") as f:
        c = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        c.writeheader()
        c.writerows(rows)
    show = ["solution", "D", "M"] + COLS + ["sqrt_e_height", "sqrt_e_area_xi"]
    print(" ".join(f"{c:>13s}" for c in show))
    for r in rows:
        print(" ".join(f"{str(r[c])[:12]:>13s}" for c in show))
    print("local exponents in D - 3")
    for r in rows:
        print(" ".join(f"{str(r[c])[:12]:>13s}" for c in show[:3] + ["slope_" + c for c in COLS]))


if __name__ == "__main__":
    if sys.argv[1:] == ["--selftest"]:
        sys.exit(selftest())
    main(sys.argv[1], sys.argv[2:])
