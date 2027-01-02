#!/usr/bin/env python3
"""The gain of the loop at fields that are not solutions, D 4: measured against calculated (notes/REST_GAIN_REVIEW.md sections 4 to 6, #1326).

The fields are those of rest_held.py: half period h and size A are held, two pushes close the half period, and the misfit on the light cone is c. Measured is 1 - c/c_t,
c_t the closed form of the later reversals' tails (rest_held.tails_part). Calculated is the core's wave over those tails from the center's course alone: the tail
y - 1 = Phi_F(z) + F' Y1(z) of a core whose rate F drifts, F' = dF/d(-ln T), times the factor of the later reversals at the F of each moment, along ln(r/T) = 0.6 and 1 from
0.04 to 0.7 of the rest. It is the gain of wip/i1326-story-oscillator, story_oscillator.py `gain`, written a second time: Phi and Y1 are integrated here from the field equations.

Run from the repository's root as `python3 solver/newmath/rest_gain_held.py CMD`.

  check [--mutate=swap|steady|sign]  both columns of rest_gain_held.csv again, from c and from the stored courses, within 2e-3, and the count of fields within the bar, 10 % and
                                     0.05 of a turn. Exits 1 on a difference. swap: each field gets the center's course of another one. steady: F' left out. sign: F' reversed
  write DIR                          both tables from the states DIR/*.pkl that `rest_held.py walk` keeps, a third of a minute each on one core after Newton's method
  table                              the rows as markdown

rest_gain_held.csv: one row per field. rest_gain_held_course.csv: field f = sqrt2 |phi|, ln(time left) on the plane and rate F at the center against the share of the rest. Float64."""
import csv
import glob
import math
import os
import pickle
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROWS, COURSE = (os.path.join(HERE, f) for f in ("rest_gain_held.csv", "rest_gain_held_course.csv"))
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
MUT = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
sys.argv = sys.argv[:1]
sys.path.insert(0, HERE)
import rest_held as rh  # noqa: E402
import rest_length as rl  # noqa: E402
import rest_length_review as review  # noqa: E402

NAMED = {2: "solution 2", 3: "solution 3", 4: "solution 4"}
SHARE = np.round(np.arange(0, 0.8001, 0.01), 2)
FIELDS = ["field", "h", "A", "c_re", "c_im", "w", "wait", "q0", "measured_size", "measured_turns", "calculated_size", "calculated_turns", "steady_size", "steady_turns"]


def drifting_core(n, F, z0=-7.0, z1=4.0, step=0.004, eps=1e-3, d=1e-5):
    """y - 1 of steady cores of the rates F on z = ln(r/T), T the center's time left at the same field, and its change per unit of dF/d(-ln T)"""
    F = np.asarray(F, float)

    def slopes(p, m, F, d=0.0, dp=0.0, dm=0.0, dE=0.0):
        """of w+ and w-, r (Pi +- grad) of sqrt2 phi, and y; the last four arguments are the drift and what it multiplies"""
        y = p * m - F * (p - m) + d * dE
        P, Q = (p + m) / 2, (p - m) / 2
        return ((y - 1) * P + (y + n - 1) * Q - d / F * m * dp) / (m / F - 1), ((y + n - 1) * Q - (y - 1) * P - d / F * p * dm) / (p / F + 1), y

    def rhs(s):
        p, m, pu, mu, pd, md, p1, m1 = s
        E = lambda a, b, G: np.log1p((a * b - G * (a - b)) / (n - 1))  # noqa: E731
        by_F = (pu - pd) / 2 / eps, (mu - md) / 2 / eps, (E(pu, mu, F + eps) - E(pd, md, F - eps)) / 2 / eps
        g, u, v = slopes(p, m, F), slopes(p + d * p1, m + d * m1, F, d, *by_F), slopes(p - d * p1, m - d * m1, F, -d, *by_F)
        out = [*g[:2], *slopes(pu, mu, F + eps)[:2], *slopes(pd, md, F - eps)[:2], (u[0] - v[0]) / 2 / d, (u[1] - v[1]) / 2 / d]
        return np.array(out), g[2] - 1, (u[2] - v[2]) / 2 / d
    e = math.exp(z0)
    s = np.array([v for G in (F, F + eps, F - eps) for v in (G * e + G * e * e / (n + 1), G * e - G * e * e / (n + 1))] + [0 * F + e * e / (n + 1), 0 * F - e * e / (n + 1)])
    z, y, y1 = z0 + step * np.arange(round((z1 - z0) / step) + 1), [], []
    for _ in z:
        k1, a, b = rhs(s)
        y.append(a)
        y1.append(b)
        k2 = rhs(s + step / 2 * k1)[0]
        k3 = rhs(s + step / 2 * k2)[0]
        s = s + step / 6 * (k1 + 2 * k2 + 2 * k3 + rhs(s + step * k3)[0])
    return z, np.array(y), np.array(y1)


TOOLS = []


def tools():
    if not TOOLS:
        from scipy.interpolate import CubicSpline, RectBivariateSpline
        F = np.arange(1.2, 8.0, 0.05)
        z, y, y1 = drifting_core(2.0, F)
        i = (z > -0.6) & (np.arange(len(z)) % 5 == 0)
        f = np.array([review.core_factor(4.0, float(v)) for v in F])
        TOOLS.extend([RectBivariateSpline(F, z[i], v[i].T) for v in (y, y1)] + [CubicSpline(F, np.log(np.abs(f)) + 1j * np.unwrap(np.angle(f)))])
    return TOOLS


def gain(c, drift=1.0):
    """c: h, and f, L, F against SHARE"""
    from scipy.interpolate import CubicSpline
    tail, change, factor = tools()
    x, out = np.linspace(0.04, 0.7, 160), []
    f, L, F = (CubicSpline(SHARE, c[u])(x) for u in "fLF")
    v = drift * np.gradient(F, -L)
    for z in (0.6, 1.0):
        X, T = math.sqrt(2) * (L + z), math.sqrt(2) * f + c["h"] * rl.S4 / math.sqrt(2)
        i = (X < 0) & (X * X > 1.02 * T * T + 1)
        Q = np.clip(F[i], 1.2, 7.9)
        y, y1 = tail.ev(Q, z) + v[i] * change.ev(Q, z), tail.ev(Q, z, dy=1) + v[i] * change.ev(Q, z, dy=1)
        E = np.exp(X[i] / math.sqrt(2))
        run = rl.flux(4.0, c["h"], X[i], T[i], y * E, (y1 + y) * E / math.sqrt(2))
        out.append(np.sum(np.diff(np.r_[0, run]) * np.exp(factor(Q))) / rl.target(4.0, c["h"]))
    return complex(np.mean(out))


def measured(r):
    v = {k: float(r[k]) for k in ("h", "w", "wait", "q0")}
    return 1 - complex(float(r["c_re"]), float(r["c_im"])) / rh.tails_part(v)


def course(q, sub=12):
    """the center over the rest of a held field, T from dr/du = -Gb/2 along the light cone, and the origin of the plane from the cone's field where that runs fastest"""
    from scipy.interpolate import CubicSpline
    s, phi, cone, Gb, h, k = [], [], [], [], q.h, np.arange(-2, 4)
    for j, f in enumerate(q.f):
        for i in range(sub):
            H = f.evolve(q.H[j], h / q.S * i / sub, 1e-9)[0] if i else q.H[j]
            s.append((j + i / sub) * h / q.S)
            phi.append(H[0])
            cone.append((f.g.P @ H)[-1])
            Gb.append(f.g.terms(H)[2][-1])
    s, up = np.array(s), -np.sign(phi[0])
    field, edge, gb = (CubicSpline(np.concatenate([s + j * h for j in k]), np.concatenate([g ** abs(j) * np.array(v) for j in k])) for v, g in ((phi, -1), (cone, -1), (Gb, 1)))
    x, y, z = np.linspace(0, h, 6001), np.linspace(0, 2 * h, 24001), np.linspace(-h / 2, h / 2, 10001)
    w = CubicSpline(y, 2 * np.exp(-y) / gb(y)).antiderivative()
    T = w(h) / (1 - math.exp(-h)) - w(x)
    a = z[np.argmax(up * edge(z, 1))]
    L = np.log(T) - (-a + up * math.sqrt(2) * edge(a) + h * rl.S4 / 2)
    share = (L[0] - L) / (L[0] - L[-1])
    return {"h": h, "f": np.interp(SHARE, share, up * math.sqrt(2) * field(x)), "L": np.interp(SHARE, share, L), "F": np.interp(SHARE, share, up * math.sqrt(2) * field(x, 1) * T * gb(x) / 2 / np.exp(-x))}


def name(h, A):
    return next((NAMED[k] for k in NAMED if math.hypot(h - rh.SOLVED[k][0], A - rh.SOLVED[k][1]) < 1e-5), f"{h:.3f}_{A:.3f}")


def parts(v):
    return f"{abs(v):.4f}", f"{np.angle(v) / 2 / math.pi:+.4f}"


def one(path):
    rh.Held.P = tuple(map(float, pickle.load(open(path, "rb"))["P"]))
    q = rh.load(path)
    q.solve()
    r = rh.row(q)
    c, misfit = course(q), rh.read(r)[0]
    row = dict(field=name(q.h, q.A), h=f"{q.h:.9f}", A=f"{q.A:.9f}", c_re=f"{misfit.real:.8e}", c_im=f"{misfit.imag:.8e}", w=f"{r['w']:.8f}", wait=f"{r['wait']:.5f}", q0=f"{r['q0']:.0f}")
    return fill(row, c), c


def fill(row, c):
    for what, v in (("measured", measured(row)), ("calculated", gain(c)), ("steady", gain(c, 0.0))):
        row[what + "_size"], row[what + "_turns"] = parts(v)
    return row


def write(directory):
    from concurrent.futures import ProcessPoolExecutor
    paths = {}
    for p in sorted(glob.glob(os.path.join(directory, "*.pkl"))):
        d = pickle.load(open(p, "rb"))
        if isinstance(d, dict) and "P" in d and d.get("n") == 2.0:
            paths.setdefault((round(float(d["h"]), 6), round(float(d["A"]), 6)), p)
    with ProcessPoolExecutor(3) as pool:
        got = sorted(pool.map(one, paths.values()), key=lambda v: (float(v[0]["h"]), float(v[0]["A"])))
    with open(ROWS, "w", newline="") as f:
        w = csv.DictWriter(f, FIELDS, lineterminator="\n")
        w.writeheader()
        w.writerows(r for r, _ in got)
    with open(COURSE, "w") as f:
        f.write("field,share,f,ln_time_left,rate\n")
        f.writelines(f"{r['field']},{x:.2f},{a:.6f},{b:.6f},{g:.6f}\n" for r, c in got for x, a, b, g in zip(SHARE, c["f"], c["L"], c["F"]))
    return 0


def rows():
    return list(csv.DictReader(open(ROWS)))


def value(r, what):
    return float(r[what + "_size"]) * np.exp(2j * math.pi * float(r[what + "_turns"]))


def check():
    R, C = rows(), {}
    for r in csv.DictReader(open(COURSE)):
        C.setdefault(r["field"], []).append([float(r[k]) for k in ("f", "ln_time_left", "rate")])
    names, far, met = [r["field"] for r in R], 0.0, 0
    for i, r in enumerate(R):
        c = dict(zip("fLF", np.array(C[names[(i + len(R) // 2) % len(R)] if MUT == "swap" else r["field"]]).T), h=float(r["h"]))
        new, old = (measured(r), gain(c, {"steady": 0.0, "sign": -1.0}.get(MUT, 1.0))), (value(r, "measured"), value(r, "calculated"))
        off = max(abs(a - b) for a, b in zip(new, old))
        far, q = max(far, off), new[1] / new[0]
        good = abs(abs(q) - 1) < 0.1 and abs(np.angle(q)) < 0.1 * math.pi
        met += good and not r["field"].startswith("solution")
        print(f"{r['field']:12s} measured {rl.show(new[0])}, calculated {rl.show(new[1])}, over each other {rl.show(q)}{'' if good else '   over the bar'}" + ("" if off < 2e-3 else f"   DIFFERS by {off:.3f}"), flush=True)
    others = sum(not v.startswith("solution") for v in names)
    print(f"{met} of {others} fields that are no solutions within 10 % and 0.05 of a turn")
    return 0 if rl.verdict(far < 2e-3, f"both columns come back within {far:.1e} (bar 2e-3)") else 1


def table():
    show = lambda v: f"{abs(v):.2f} at {np.angle(v) / 2 / math.pi:+.2f}"  # noqa: E731
    print("| h | A | measured | calculated | calculated over measured |\n|---|---|---|---|---|")
    for r in rows():
        q = value(r, "calculated") / value(r, "measured")
        extra = ", " + r["field"] if r["field"].startswith("solution") else ""
        print(f"| {float(r['h']):.3f} | {float(r['A']):.3f}{extra} | {show(value(r, 'measured'))} | {show(value(r, 'calculated'))} | {abs(q):.2f}, {np.angle(q) / 2 / math.pi:+.3f} |")
    return 0


if __name__ == "__main__":
    command = {"check": check, "table": table}
    sys.exit(write(ARGS[1]) if ARGS[:1] == ["write"] and len(ARGS) == 2 else command[ARGS[0]]() if len(ARGS) == 1 and ARGS[0] in command else __doc__)
