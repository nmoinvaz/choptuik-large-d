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

    light_rays_check.py flat ring STATE.npz ... --out=light_rays_check.csv      the stored table; with `turns` or
        `caught` first, light_rays_turns.csv and light_rays_caught.csv

    light_rays_check.py turns flat|ring|STATE.npz ... [--out=CSV]    the most turns around the center over all aims and
        echo phases of rays that start at x = 0.995, refined seven times around the largest: it stops growing without a
        ring and grows at every level with one (`turns ring` must exit 1).  Followed backward, every ray inside comes in
        along the cone, so these starts meet all of them

    light_rays_check.py caught flat|STATE.npz ... [--halves=60] [--steps=200] [--out=CSV]    how many of 4000 rays that
        start inside (x from 0.005 to 0.6, any direction and phase) are still inside after 1 to 60 half echoes; exit 1
        when some are caught, unless --expect=caught is given, which reverses it

    light_rays_check.py rings light_rays_rings.csv STATE.npz ... [--mutate=x]      follows the closed rays that light_rays.py found

STATE.npz are the samples of `light_rays.py sample` (raw folders I1335-lightrays-sprite, and I1335-lightring-dh610 below D = 6, bg/)."""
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
    u = np.cos(np.pi * np.arange(m) / (m - 1)); xs = np.linspace(0, 1, 701) ** 2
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


def background(name):
    return ring() if name == "ring" else flat() if name == "flat" else state(name)


def turns(b, x0, th, t, steps=100):
    X = np.stack([x0, 0 * x0]); p = np.stack([np.cos(th) * b["a"].ev(x0, t % (2 * b["T"])), np.sin(th)]); i = np.arange(x0.size); angle = np.zeros(x0.size); dt = b["T"] / steps
    for _ in range(12 * steps):
        k1 = flow(b, t, X, p); k2 = flow(b, t + dt / 2, X + dt / 2 * k1[0], p + dt / 2 * k1[1]); k3 = flow(b, t + dt / 2, X + dt / 2 * k2[0], p + dt / 2 * k2[1]); k4 = flow(b, t + dt, X + dt * k3[0], p + dt * k3[1])
        Y = X + dt / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]); p = p + dt / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1]); p = p / np.sqrt((p ** 2).sum(0)); t = t + dt
        angle[i] += np.arctan2(X[0] * Y[1] - X[1] * Y[0], (X * Y).sum(0)); r = np.sqrt((Y ** 2).sum(0)); ok = (r < 1) & ((r > b["lo"] + 1e-3) | (b["lo"] == 0))
        X, p, t, i = Y[:, ok], p[:, ok], t[ok], i[ok]
        if not i.size: break
    return np.abs(angle) / (2 * np.pi)


def most_turns(name, x0=0.995, naim=121, nphase=24, levels=7):
    b = background(name); lo, hi, tc, tw = np.log(1e-6), np.log(np.pi / 2), b["T"], b["T"]; top = []
    for _ in range(levels):
        q, t = (v.ravel() for v in np.meshgrid(np.linspace(lo, hi, naim), np.linspace(tc - tw, tc + tw, nphase))); v = turns(b, np.full(q.size, x0), np.pi - np.exp(q), t); j = int(np.argmax(v)); th = np.pi - np.exp(q)
        top.append(float(v[j])); w = (hi - lo) / 20; lo, hi, tc, tw = max(np.log(1e-6), q[j] - w), min(np.log(np.pi / 2), q[j] + w), t[j], tw / 4; naim, nphase = 61, 12
    fine = float(turns(b, np.array([x0]), np.array([th[j]]), np.array([t[j]]), 400)[0]); bad = top[-1] - top[-3] > 0.01 or abs(fine - top[-1]) > 0.01
    print(f"{'FAIL' if bad else 'ok  '} {os.path.basename(name)}: most turns by level {' '.join(f'{v:.4f}' for v in top)}; {fine:.4f} at a quarter of the step (bars 0.01)")
    return bad, [os.path.basename(name)[:-4] if name.endswith(".npz") else name, f"{b['D']:g}", *(f"{v:.4f}" for v in top), f"{fine:.4f}", f"{np.pi - th[j]:.6f}", f"{(t[j] / (2 * b['T'])) % 1:.4f}"]


def caught(name, num=4000):
    b = background(name); halves, steps = int(KW.get("halves", 60)), int(KW.get("steps", 200)); g = np.random.default_rng(5)
    x0 = np.exp(g.uniform(np.log(0.005), np.log(0.6), num)); th = np.pi * g.random(num); t = 2 * b["T"] * g.random(num); X = np.stack([x0, 0 * x0]); p = np.stack([np.cos(th) * b["a"].ev(x0, t), np.sin(th)])
    i = np.arange(num); dt = b["T"] / steps; left = []; lo, hi = np.full(num, 9.0), np.zeros(num)
    for _ in range(halves):
        for _ in range(steps if i.size else 0):
            k1 = flow(b, t, X, p); k2 = flow(b, t + dt / 2, X + dt / 2 * k1[0], p + dt / 2 * k1[1]); k3 = flow(b, t + dt / 2, X + dt / 2 * k2[0], p + dt / 2 * k2[1]); k4 = flow(b, t + dt, X + dt * k3[0], p + dt * k3[1])
            X = X + dt / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]); p = p + dt / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1]); p = p / np.sqrt((p ** 2).sum(0)); t = t + dt
            r = np.sqrt((X ** 2).sum(0)); lo[i], hi[i] = np.minimum(lo[i], r), np.maximum(hi[i], r); ok = r < 1; X, p, t, i = X[:, ok], p[:, ok], t[ok], i[ok]
            if not i.size: break
        left.append(int(i.size))
    marks = [k for k in (1, 2, 3, 5, 8, 12, 20, 30, 45, 60) if k <= halves]; want = KW.get("expect") == "caught"; bad = bool(i.size) != want
    span = [f"{lo[i].min():.4f}", f"{hi[i].max():.4f}"] if i.size else ["", ""]
    print(f"{'FAIL' if bad else 'ok  '} {os.path.basename(name)}: inside after {', '.join(map(str, marks))} half echoes: {', '.join(str(left[k - 1]) for k in marks)} of {num}" + (f"; the last stay between x {span[0]} and {span[1]}" if i.size else ""))
    return bad, [os.path.basename(name)[:-4] if name.endswith(".npz") else name, f"{b['D']:g}", num, steps, *(left[k - 1] for k in marks), *[""] * (10 - len(marks)), *span]


def closing(path, name):
    """the closed rays of `light_rays.py rings` for this state, followed for one closing by this program: relative miss in x, and in turns"""
    b = state(name); bad, me = False, os.path.basename(name)[:-4]
    for r in csv.DictReader(open(path)):
        if r["state"] != me or not r["x"]: continue
        x0 = float(r["x"]) * (1.01 if KW.get("mutate") == "x" else 1); X = np.array([[x0], [0.0]]); p = np.array([[float(r["y"])], [1.0]]); p = p / np.sqrt((p ** 2).sum(0)); t = np.array([0.0]); dt = b["T"] / 400; turn = 0.0
        for _ in range(400 * int(r["half_echoes"])):
            k1 = flow(b, t, X, p); k2 = flow(b, t + dt / 2, X + dt / 2 * k1[0], p + dt / 2 * k1[1]); k3 = flow(b, t + dt / 2, X + dt / 2 * k2[0], p + dt / 2 * k2[1]); k4 = flow(b, t + dt, X + dt * k3[0], p + dt * k3[1])
            Y = X + dt / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]); p = p + dt / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1]); p = p / np.sqrt((p ** 2).sum(0)); t = t + dt
            turn += float(np.arctan2(X[0] * Y[1] - X[1] * Y[0], (X * Y).sum(0))[0]) / 2 / np.pi; X = Y
        miss, dt_ = abs(float(np.sqrt((X ** 2).sum())) / x0 - 1), abs(abs(turn) - float(r["turns"])); fail = miss > 1e-3 or dt_ > 1e-3; bad |= fail
        print(f"{'FAIL' if fail else 'ok  '} {me}: ring at x {x0:.6f} ({r['kind']}) is back at x within {miss:.1e} of itself, turns {abs(turn):.4f} against {float(r['turns']):.4f} (bars 1e-3)")
    return bad


def one(name):
    b = background(name); num = int(KW.get("rays", 20000)); life, path, x0, th, end = survey(b, num); rows = []; share = np.zeros(num)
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
    if ARGS[0] == "rings": sys.exit(int(any([closing(ARGS[1], a) for a in ARGS[2:]])))
    mode = {"turns": most_turns, "caught": caught}.get(ARGS[0]); res = [mode(a) for a in ARGS[1:]] if mode else [one(a) for a in ARGS]
    head = "state,D,rays,steps,after_1,after_2,after_3,after_5,after_8,after_12,after_20,after_30,after_45,after_60,x_min,x_max" if mode is caught else "state,D,level_1,level_2,level_3,level_4,level_5,level_6,level_7,fine_step,aim_rad,phase" if mode else "state,D,rays,after_1,after_2,after_3,after_4,after_5,long,x_min,x_max,cosine_min,cosine_max,circling_min,circling_max"
    if "out" in KW:
        with open(KW["out"], "w", newline="") as h:
            w = csv.writer(h, lineterminator="\n"); w.writerow(head.split(",")); w.writerows(r for _, r in res)
    sys.exit(1 if any(b for b, _ in res) else 0)
