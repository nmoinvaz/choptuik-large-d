#!/usr/bin/env python3
"""light_ring_size.py: the true size of a light ring while the solution shrinks (notes/LIGHT_MOVIE.md, #1335).

    light_ring_size.py table STATE.rts [--mutate=sign|phase]    light_ring_size.csv: the two light rings of Choptuik's solution at D = 3.3 over half a period, from light_movie_pair_one.csv, with the area
                                                          radius r along each, in units of its start
    light_ring_size.py ray SAMPLE.npz [--start=AIM,PHASE]  light_ray_four.csv: the ray with the most turns in Choptuik's solution at D = 4, from light cone to light cone, in the coordinate xi
                                                          (SAMPLE.npz by `light_rays_higher.py sample s1_4.0.rts --Nq=160`, the state of raw I1335-waves2-surface)
    light_ring_size.py --check [--mutate=half|open|ray]      the stored table: each ring is back at its xi, its radius has fallen by e^(-Delta/2), Delta from hp/data/solutions_all_D.csv; the ray's turns against
                                                          solver/newmath/light_rays_turns.csv; exit 1 on a miss

The state is in the gauge of Reiterer and Trubowitz (solver/rt/gg_to_rt.py).  D^s = s d_t + mu (1 + s xi) d_xi are its null directions, and D^s ln r = mu / xi - omega_2^s, so
    d ln r / d xi = 1 / xi - (omega_2^+ + omega_2^-) / (2 mu),     d ln r / dt + mu xi d ln r / d xi = (omega_2^- - omega_2^+) / 2.
STATE.rts is lowDhm_D3.3000_M160_o96.rts of raw I1328-modes-sprite3.  The radius is integrated along the stored ray.  The fall of ln r does not depend on the moment at which the ray
starts, so a second test follows the angle: on a null ray (d angle)^2 = (rho / mu xi)^2 [(1 - xi^2) dT^2 + 2 xi d xi dT - d xi^2], T = mu t, must give the stored turns.
--mutate=sign takes omega_2^+ with the wrong sign, --mutate=phase starts the ray a tenth of a half period late; both must exit 1."""
import csv
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]; KW = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a); MUT = KW.get("mutate", "")
OUT, RAY, D0 = HERE / "light_ring_size.csv", HERE / "light_ray_four.csv", 3.3


def half_period():
    rows = [r for r in csv.DictReader(open(HERE.parents[1] / "hp/data/solutions_all_D.csv", newline="", encoding="utf-8")) if r["solution"] == "1" and abs(float(r["D"]) - D0) < 1e-9]
    return float(rows[0]["Delta"]) / 2


def rings():
    R = {}
    for r in csv.DictReader(open(HERE / "light_movie_pair_one.csv", newline="", encoding="utf-8")):
        if float(r["D"]) == D0: R.setdefault(r["ring"], []).append((float(r["half_periods"]), float(r["x"]), float(r["turns"])))
    return R


def table(state):
    import numpy as np
    from scipy.interpolate import CubicSpline, RectBivariateSpline
    keep, sys.argv = sys.argv, sys.argv[:1]; sys.path[:0] = [str(HERE), str(HERE.parent / "rt")]
    from rt_shoot_check import Eqs, unpack
    from scipy.integrate import solve_ivp
    sys.argv = keep
    D, mu, M, nodes, cen, st, cone = unpack(state); q = Eqs(D, mu, M); assert abs(D - D0) < 1e-12
    grid = np.linspace(0.12, 0.6, 97); Y = np.zeros((len(grid), 7, M)); nodes, st = list(nodes), list(st)
    for i, x in enumerate(grid):
        k = max(j for j in range(len(nodes)) if nodes[j] <= x + 1e-12)
        Y[i] = st[k] if x - nodes[k] < 1e-12 else solve_ivp(q.rhs, (nodes[k], x), st[k].ravel(), method="DOP853", rtol=1e-11, atol=1e-11).y[:, -1].reshape(7, M)
    plus, minus = Y[:, 1] * (-1 if MUT == "sign" else 1), Y[:, 2]; t = 2 * np.pi * np.arange(-4, M + 5) / M; wrap = np.arange(-4, M + 5) % M
    rho = mu + grid[:, None] * (Y[:, 0] - Y[:, 1] - Y[:, 2]) / 2; sr = RectBivariateSpline(grid, t, rho[:, wrap]); bad = 0
    sp = RectBivariateSpline(grid, t, ((plus + minus) / 2)[:, wrap]); sm = RectBivariateSpline(grid, t, ((minus - plus) / 2)[:, wrap]); rows = []
    for ring, P in rings().items():
        h, x, turns = (np.array(c) for c in zip(*P)); s = 2 * np.pi * h; path = CubicSpline(s, x); fine = np.linspace(s[0], s[-1], 4801); X, V = path(fine), path(fine, 1); T = (fine + (0.2 * np.pi if MUT == "phase" else 0)) % (2 * np.pi)
        gx = 1 / X - sp(X, T, grid=False) / mu; gt = sm(X, T, grid=False) - mu * X * gx; f = gt + V * gx
        total = lambda g: np.concatenate([[0], np.cumsum((g[1:] + g[:-1]) / 2 * np.diff(fine))]); lnr = total(f)
        v = V / mu; angle = total(mu * sr(X, T, grid=False) / (mu * X) * np.sqrt(np.maximum(1 - X ** 2 + 2 * X * v - v ** 2, 0))) / 2 / np.pi; off = np.abs(np.interp(s, fine, angle) - turns).max()
        ok = abs(-lnr[-1] - half_period()) < 1e-5 and off < 1e-3; bad += not ok; print(f"{'ok  ' if ok else 'FAIL'} {ring}: ln r falls by {-lnr[-1]:.7f} in half a period, Delta/2 = {half_period():.7f}; turns within {off:.1e}")
        rows += [(ring, f"{a:.6f}", f"{b:.7f}", f"{c:.7f}", f"{math.exp(np.interp(2 * np.pi * a, fine, lnr)):.7f}") for a, b, c in P]
    if bad: sys.exit(1)
    with open(OUT, "w", newline="") as o: w = csv.writer(o, lineterminator="\n"); w.writerow(["ring", "half_periods", "xi", "turns", "radius"]); w.writerows(rows)


def ray(sample):
    import numpy as np
    keep, sys.argv = sys.argv, sys.argv[:1]; sys.path.insert(0, str(HERE)); import light_rays_check as K; sys.argv = keep
    b = K.state(sample); aim, phase = (float(v) for v in KW["start"].split(",")) if "start" in KW else map(float, K.most_turns(sample)[1][-2:]); print(f"--start={aim:.6f},{phase:.4f}"); th, t = math.pi - aim, np.array([phase * 2 * b["T"]]); x0 = np.array([0.995]); X = np.stack([x0, 0 * x0]); p = np.stack([np.cos(th) * b["a"].ev(x0, t), np.sin([th])]); p = p / np.sqrt((p ** 2).sum(0))
    dt, angle, out = b["T"] / 800, 0.0, [(0.995, 0.0)]
    for k in range(20 * 800):
        k1 = K.flow(b, t, X, p); k2 = K.flow(b, t + dt / 2, X + dt / 2 * k1[0], p + dt / 2 * k1[1]); k3 = K.flow(b, t + dt / 2, X + dt / 2 * k2[0], p + dt / 2 * k2[1]); k4 = K.flow(b, t + dt, X + dt * k3[0], p + dt * k3[1])
        Y = X + dt / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]); p = p + dt / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1]); p = p / np.sqrt((p ** 2).sum(0)); t = t + dt; angle += float(np.arctan2(X[0] * Y[1] - X[1] * Y[0], (X * Y).sum(0))[0]); X = Y; x = float(np.hypot(*X)[0])
        if abs(angle) / 2 / np.pi > out[-1][1] + 0.008 or abs(x - out[-1][0]) > 0.02 or x >= 1: out.append((min(x, 1.0), abs(angle) / 2 / np.pi))
        if x >= 1: break
    with open(RAY, "w", newline="") as h: w = csv.writer(h, lineterminator="\n"); w.writerow(["xi", "turns"]); w.writerows((f"{a:.6f}", f"{c:.6f}") for a, c in out)
    print(len(out), "points,", out[-1])


def check():
    T = half_period() * (1.01 if MUT == "half" else 1); bad = 0
    for ring in ("inner", "outer"):
        R = [r for r in csv.DictReader(open(OUT, newline="")) if r["ring"] == ring]; fall = -math.log(float(R[-1]["radius"])); back = float(R[-1]["xi"]) - float(R[0]["xi"]) + (0.01 if MUT == "open" else 0)
        ok = abs(fall - T) < 1e-3 and abs(back) < 1e-4; bad += not ok
        print(f"{'ok  ' if ok else 'FAIL'} {ring}: ln r falls by {fall:.6f} against Delta/2 = {T:.6f}, xi is back within {abs(back):.1e}, {float(R[-1]['turns']):.4f} turns")
    Q = list(csv.DictReader(open(RAY, newline=""))); most = max(float(r["level_7"]) for r in csv.DictReader(open(HERE / "light_rays_turns.csv", newline="")) if r["D"] == "4" and r["state"] not in ("flat", "ring")); mine = float(Q[-1]["turns"]) * (1.02 if MUT == "ray" else 1); ok = abs(mine - most) < 2e-3 and float(Q[0]["xi"]) > 0.99 and float(Q[-1]["xi"]) == 1; bad += not ok
    print(f"{'ok  ' if ok else 'FAIL'} the ray at D = 4: {mine:.4f} turns from light cone to light cone, stored {most:.4f}, closest at xi {min(float(r['xi']) for r in Q):.3f}")
    sys.exit(bad > 0)


if __name__ == "__main__":
    if "--check" in sys.argv: check()
    elif ARGS[:1] == ["table"]: table(ARGS[1])
    elif ARGS[:1] == ["ray"]: ray(ARGS[1])
    else: sys.exit(__doc__)
