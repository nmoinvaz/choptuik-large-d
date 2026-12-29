#!/usr/bin/env python3
"""A second program for LIGHT_RAYS.md: where do the longest-lived light rays hang, on a ring or on the light cone?

It shares only the stored backgrounds with light_rays.py.  Rays run in Cartesian (X, Y) = x (cos phi, sin phi) of the
self-similar frame, with h = X.p + alpha sqrt(|p|^2 + (1/a^2 - 1)(p.X/x)^2), smooth at the center, so no ray is
reflected; starts are random in x, direction and phase, not a grid.  A ray that lives long hangs near an orbit that
stays: circling at x < 1 for a ring (radial cosine 0), radial and ingoing for the ray on the cone (cosine -1).
So the test: no ray that lives 4 half echoes or more has |radial cosine| < 1/2 for half of its life or more.

    light_rays_check.py STATE.npz ... [--rays=20000] [--out=CSV]     exit 1 when such a ray circles
    light_rays_check.py flat                                         also compares positions with the exact straight lines
    light_rays_check.py ring                                         planted light ring at x = 1/3: must exit 1

    light_rays_check.py flat ring STATE.npz ... --out=light_rays_check.csv      the stored table

STATE.npz are the samples of `light_rays.py sample` (raw folder I1335-lightrays-sprite, bg/)."""
import csv, os, sys
import numpy as np
from numpy.polynomial import chebyshev as C
from scipy.interpolate import RectBivariateSpline

KW = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--"))
ARGS = [v for v in sys.argv[1:] if not v.startswith("--")]
STEPS, PERIODS, LONG, BAR = 100, 6, 4.0, 0.5


def spline(xs, tg, v):
    return RectBivariateSpline(xs, tg, v, kx=5, ky=5)


def state(path):
    z = np.load(path); F, om, n = z["F"], float(z["om"]), float(z["n"]); m, N = F.shape[1], F.shape[2]
    u = np.cos(np.pi * np.arange(m) / (m - 1)); xs = np.linspace(0, 1, 301)
    V = C.chebvander(1 - 2 * xs ** 2, m - 1) @ np.linalg.inv(C.chebvander(u, m - 1))
    wrap = lambda G: np.concatenate([G[:, -6:], G, G[:, :7]], axis=1); tg = np.arange(-6, N + 7) * 2 * np.pi / (om * N)
    a, c = V @ F[2], V @ F[3]
    return dict(a=spline(xs, tg, wrap(a)), al=spline(xs, tg, wrap(a * c)), T=np.pi / om, D=n + 2, shift=1.0, lo=0.0)


def flat():
    xs, tg, o = np.linspace(0, 1, 50), np.linspace(-1, 4, 40), np.ones((50, 40))
    return dict(a=spline(xs, tg, o), al=spline(xs, tg, o), T=1.0, D=4, shift=1.0, lo=0.0)


def ring(M=1 / 9):
    xs, tg = np.linspace(0.24, 1, 400), np.linspace(-1, 4, 40); f = 1 - 2 * M / xs; o = np.ones(40)
    return dict(a=spline(xs, tg, np.outer(f ** -0.5, o)), al=spline(xs, tg, np.outer(f ** 0.5, o)), T=1.0, D=4, shift=0.0, lo=0.24)


def flow(b, t, X, p):
    x = np.sqrt((X ** 2).sum(0)) + 1e-300; xc = np.clip(x, b["lo"], 1); t = t % (2 * b["T"])
    a, ax, al, alx = b["a"].ev(xc, t), b["a"].ev(xc, t, dx=1), b["al"].ev(xc, t), b["al"].ev(xc, t, dx=1)
    e = X / x; q = (p * e).sum(0); w = 1 / a ** 2 - 1; G = np.sqrt((p ** 2).sum(0) + w * q ** 2); dq = (p - q * e) / np.maximum(x, 1e-9)
    return b["shift"] * X + al * (p + w * q * e) / G, -b["shift"] * p - alx * G * e - al * (-ax / a ** 3 * q ** 2 * e + w * q * dq) / G, q / (a * G)


def survey(b, num, seed=11):
    """lives in half echoes, and x and the radial cosine of every ray at each step"""
    g = np.random.default_rng(seed); x0 = b["lo"] + (0.999 - b["lo"]) * g.random(num); th = np.pi * g.random(num); t = 2 * b["T"] * g.random(num)
    X = np.stack([x0, 0 * x0]); p = np.stack([np.cos(th) * b["a"].ev(x0, t), np.sin(th)]); i = np.arange(num); life = np.zeros(num); path = []; dt = b["T"] / STEPS
    end = np.zeros((2, num))
    for _ in range(PERIODS * STEPS):
        k1 = flow(b, t, X, p); path.append((i, np.sqrt((X ** 2).sum(0)), k1[2]))
        k2 = flow(b, t + dt / 2, X + dt / 2 * k1[0], p + dt / 2 * k1[1]); k3 = flow(b, t + dt / 2, X + dt / 2 * k2[0], p + dt / 2 * k2[1]); k4 = flow(b, t + dt, X + dt * k3[0], p + dt * k3[1])
        X = X + dt / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]); p = p + dt / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1]); p = p / np.sqrt((p ** 2).sum(0)); t = t + dt
        r = np.sqrt((X ** 2).sum(0)); ok = (r < 1) & ((r > b["lo"] + 1e-3) | (b["lo"] == 0)); life[i] += 1 / STEPS; end[:, i] = X
        X, p, t, i = X[:, ok], p[:, ok], t[ok], i[ok]
        if not i.size: break
    return life, path, x0, th, end


def one(name):
    b = ring() if name == "ring" else flat() if name == "flat" else state(name); num = int(KW.get("rays", 20000)); life, path, x0, th, end = survey(b, num); rows = []; share = np.zeros(num)
    for ids, x, s in path: share[ids] += np.abs(s) < 0.5
    for i in np.flatnonzero(life >= LONG - 1e-9):
        ids, x, s = path[int(life[i] * STEPS / 2) - 1]; j = np.searchsorted(ids, i); rows.append((life[i], x[j], s[j], share[i] / (life[i] * STEPS)))
    r = np.array(rows).reshape(-1, 4); bad = 0
    if name == "flat":
        w = np.flatnonzero(life >= 1 - 1e-9); tau = life[w]
        e = np.stack([x0[w] * np.exp(tau) + np.cos(th[w]) * (np.exp(tau) - 1), np.sin(th[w]) * (np.exp(tau) - 1)]); miss = float(np.abs(end[:, w] - e).max())
        bad |= miss > 1e-7; print(f"{'FAIL' if miss > 1e-7 else 'ok  '} flat: {w.size} rays of one period or more end within {miss:.1e} of the exact straight lines (bar 1e-7)")
    top = float(r[:, 3].max()); circ = top >= BAR; bad |= circ
    count = [int((life > k + 1e-9).sum()) for k in range(1, 6)]
    print(f"{'FAIL' if circ else 'ok  '} {os.path.basename(name)}: inside after 1 to 5 half echoes {count} of {num}; {len(r)} live {LONG:g} or more, at half of their life x {r[:, 1].min():.3f} to {r[:, 1].max():.3f}, radial cosine {r[:, 2].min():.4f} to {r[:, 2].max():.4f}; largest share of a life spent circling {top:.3f} (bar {BAR})")
    return bad, [os.path.basename(name)[:-4] if name.endswith(".npz") else name, f"{b['D']:g}", num, *count, len(r), f"{r[:, 1].min():.4f}", f"{r[:, 1].max():.4f}", f"{r[:, 2].min():.4f}", f"{r[:, 2].max():.4f}", f"{r[:, 3].min():.4f}", f"{top:.4f}"]


if __name__ == "__main__":
    if not ARGS: sys.exit(__doc__)
    res = [one(a) for a in ARGS]
    if "out" in KW:
        with open(KW["out"], "w", newline="") as h:
            w = csv.writer(h, lineterminator="\n"); w.writerow("state,D,rays,after_1,after_2,after_3,after_4,after_5,long,x_min,x_max,cosine_min,cosine_max,circling_min,circling_max".split(",")); w.writerows(r for _, r in res)
    sys.exit(1 if any(b for b, _ in res) else 0)
