#!/usr/bin/env python3
"""The gain of the loop at fields that are not solutions, D 4: measured against calculated (notes/REST_GAIN_REVIEW.md sections 4 to 6, #1326).

The fields are those of rest_held.py: half period h and size A are held, two pushes close the half period, and the misfit on the light cone is c. Measured is 1 - c/c_t,
c_t the closed form of the later reversals' tails (rest_held.tails_part). Calculated is the core's wave over those tails from the center's course alone: the tail
y - 1 = Phi_F(z) + F' Y1(z) of a core whose rate F drifts, F' = dF/d(-ln T), times the factor of the later reversals at the F of each moment, along ln(r/T) = 0.6 and 1 from
0.04 to 0.7 of the rest. It is the gain of wip/i1326-story-oscillator, story_oscillator.py `gain`, written a second time: Phi and Y1 are integrated here from the field equations.

Run from the repository's root as `python3 solver/newmath/rest_gain_held.py CMD`.

  check [--mutate=swap|steady|sign|mass|n2]  both columns of rest_gain_held.csv again, from c and from the stored courses, within 2e-3, and the count of fields within the bar, 10 % and
                                     0.05 of a turn. Exits 1 on a difference. swap: each field gets the center's course of another one. steady: F' left out. sign: F' reversed. mass: mass 2. n2: the rate and shift of the light cone's tail written for n = 2, which are wrong at any other n
  write DIR [--procs=N]              both tables from the states DIR/*.pkl that `rest_held.py walk` keeps, a third of a minute each on one core after Newton's method
  split [--mutate=swap|steady|sign|mass]  not forecast. (1) the tails' part that the calculated gain asks for, c/(1 - gain), over its closed form c_t. (2) the calculated gain against the
                                     ratio of the two free parts that rest_held.py fits to the misfits c of all its fields, for four forms of the fit. Exits 1 when a field is
                                     more than 15 % or 0.05 of a turn off the fit of rest_held.py. Two minutes
  kappa                              not forecast. 1 - c/(kappa c_t) as the measured gain, kappa the tails' part over c_t from the free fit to the misfits c alone, without all rows
                                     within 0.03, and within 0.25, of the field that is scored. Controls: kappa 1, that of another field, and with its phase reversed. Exits 1 when
                                     a control meets the bar as often as kappa does. Some minutes on three processes
  field DIR                          not forecast. y - 1 of the solved solutions 2, 3 and 4 (solution_2.pkl, ... in DIR) at ln(r/T) = 0.3, 0.6 and 1 against the steady tail and
                                     the tail with the drift term, 0.12 to 0.65 of the rest
  far DIR [--mutate=clock|cone]      not forecast. Solutions 2 and 3 of DIR's states read with the exact center of center_exact.py (notes/CENTER_EXACT.md), its course taken from the held state's
                                     harmonics: the gain of the loop, open and closed at the cut, at ln(r/T) = 0.6 and 1 and far out at 1.5 and 2, with the exact wave from 0.2 to 0.55 of the rest.
                                     Exits 1 when the center's clock v is not within 3e-3 of the state's. clock: v of the state 0.05 off. cone: the center placed 0.05 off against the light cone
  table                              the rows as markdown

rest_gain_held.csv (D 5: rest_gain_held_D5.csv): one row per field. rest_gain_held_course.csv (D 5: rest_gain_held_D5_course.csv): field f = sqrt2 |phi|, ln(time left) on the plane and rate F at the center against the share of the rest. rest_gain_held_D5_far.csv (`far`): solution, reading, size and turns of the gain at solutions 2 and 3. Float64."""
import csv
import glob
import math
import os
import pickle
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
MUT = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
DD = float(next((a[4:] for a in sys.argv[1:] if a.startswith("--D=")), 4))
PROCS = int(next((a[8:] for a in sys.argv[1:] if a.startswith("--procs=")), 3))
NN, SS = DD - 2, math.sqrt(DD - 1)
ROWS, COURSE, FAR = (os.path.join(HERE, f.format("" if DD == 4 else f"_D{DD:g}")) for f in ("rest_gain_held{}.csv", "rest_gain_held{}_course.csv", "rest_gain_held{}_far.csv"))
sys.argv = sys.argv[:1] + [f"--D={DD:g}"]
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
FLOW = max(1.2, round(0.05 * math.ceil(1.01 * math.sqrt(8 / (8 - NN)) / 0.05), 2))      # the tail of a steady core oscillates above F^2 = 8/(8 - n)


def tools():
    if not TOOLS:
        from scipy.interpolate import CubicSpline, RectBivariateSpline
        F = np.arange(FLOW, 8.0, 0.05)
        z, y, y1 = drifting_core(NN, F)
        i = (z > -0.6) & (np.arange(len(z)) % 5 == 0)
        f = np.array([review.core_factor(DD, float(v)) for v in F])
        TOOLS.extend([RectBivariateSpline(F, z[i], v[i].T) for v in (y, y1)] + [CubicSpline(F, np.log(np.abs(f)) + 1j * np.unwrap(np.angle(f)))])
    return TOOLS


def gain(c, drift=1.0, start=0.04):
    """c: h, and f, L, F against SHARE"""
    from scipy.interpolate import CubicSpline
    tail, change, factor = tools()
    x, out = np.linspace(start, 0.7, 160), []
    f, L, F = (CubicSpline(SHARE, c[u])(x) for u in "fLF")
    v = drift * np.gradient(F, -L)
    rate, shift = (1 / math.sqrt(NN), SS / math.sqrt(NN)) if MUT == "n2" else (math.sqrt(NN) / 2, math.sqrt(NN) * SS / 2)
    for z in (0.6, 1.0):
        X, T = math.sqrt(NN) * (L + z), math.sqrt(NN) * f + c["h"] * shift
        i = (X < 0) & (X * X > 1.02 * T * T + 1)
        Q = np.clip(F[i], FLOW, 7.9)
        y, y1 = tail.ev(Q, z) + v[i] * change.ev(Q, z), tail.ev(Q, z, dy=1) + v[i] * change.ev(Q, z, dy=1)
        E = np.exp(rate * X[i])
        run = rl.flux(DD, c["h"], X[i], T[i], y * E, (y1 + y * NN / 2) * E / math.sqrt(NN), 2.0 if MUT == "mass" else None)
        out.append(np.sum(np.diff(np.r_[0, run]) * np.exp(factor(Q))) / rl.target(DD, c["h"]))
    return complex(np.mean(out))


def measured(r):
    v = {k: float(r[k]) for k in ("h", "w", "wait", "q0")}
    return 1 - complex(float(r["c_re"]), float(r["c_im"])) / rh.tails_part(v)


def clock(q, sub=12):
    """the center over the half period of a held field: its field, the cone's field and Gb as functions of the clock, the sign of the rise, and T from dr/du = -Gb/2 along the light cone"""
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
    x, y = np.linspace(0, h, 6001), np.linspace(0, 2 * h, 24001)
    w = CubicSpline(y, 2 * np.exp(-y) / gb(y)).antiderivative()
    return field, edge, gb, up, x, w(h) / (1 - math.exp(-h)) - w(x)


def course(q, sub=12):
    """the center over the rest of a held field, and the origin of the plane from the cone's field where that runs fastest"""
    field, edge, gb, up, x, T = clock(q, sub)
    h, z = q.h, np.linspace(-q.h / 2, q.h / 2, 10001)
    a = z[np.argmax(up * edge(z, 1))]
    L = np.log(T) - (-a + up * math.sqrt(2) * edge(a) + h * SS / 2)
    share = (L[0] - L) / (L[0] - L[-1])
    return {"h": h, "f": np.interp(SHARE, share, up * math.sqrt(2) * field(x)), "L": np.interp(SHARE, share, L), "F": np.interp(SHARE, share, up * math.sqrt(2) * field(x, 1) * T * gb(x) / 2 / np.exp(-x))}


def name(h, A):
    return next((NAMED[k] for k in NAMED if k in rh.SOLVED and math.hypot(h - rh.SOLVED[k][0], A - rh.SOLVED[k][1]) < 1e-5), f"{h:.3f}_{A:.3f}")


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
        if isinstance(d, dict) and "P" in d and d.get("n") == NN:
            paths.setdefault((round(float(d["h"]), 6), round(float(d["A"]), 6)), p)
    with ProcessPoolExecutor(PROCS) as pool:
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


def again():
    """(row, measured, calculated) of every field, from c and the stored course"""
    R, C = rows(), {}
    for r in csv.DictReader(open(COURSE)):
        C.setdefault(r["field"], []).append([float(r[k]) for k in ("f", "ln_time_left", "rate")])
    names = [r["field"] for r in R]
    for i, r in enumerate(R):
        c = dict(zip("fLF", np.array(C[names[(i + len(R) // 2) % len(R)] if MUT == "swap" else r["field"]]).T), h=float(r["h"]))
        yield r, measured(r), gain(c, {"steady": 0.0, "sign": -1.0}.get(MUT, 1.0))


def check():
    names, far, met = [r["field"] for r in rows()], 0.0, 0
    for r, *new in again():
        old = value(r, "measured"), value(r, "calculated")
        off = max(abs(a - b) for a, b in zip(new, old))
        far, q = max(far, off), new[1] / new[0]
        good = abs(abs(q) - 1) < 0.1 and abs(np.angle(q)) < 0.1 * math.pi
        met += good and not r["field"].startswith("solution")
        print(f"{r['field']:12s} measured {rl.show(new[0])}, calculated {rl.show(new[1])}, over each other {rl.show(q)}{'' if good else '   over the bar'}" + ("" if off < 2e-3 else f"   DIFFERS by {off:.3f}"), flush=True)
    others = sum(not v.startswith("solution") for v in names)
    print(f"{met} of {others} fields that are no solutions within 10 % and 0.05 of a turn")
    return 0 if rl.verdict(far < 2e-3, f"both columns come back within {far:.1e} (bar 2e-3)") else 1


def split():
    held, turns = [v for v in again() if not v[0]["field"].startswith("solution")], lambda v: np.angle(v) / 2 / math.pi
    away = [(r, (1 - u) / (1 - g)) for r, u, g in held if abs(1 - g) > 0.3]
    for r, q in away:
        print(f"{r['field']:12s} the tails' part over c_t {rl.show(q)}")
    print(f"{len(away)} fields with |1 - gain| above 0.3: size {min(abs(q) for _, q in away):.2f} to {max(abs(q) for _, q in away):.2f}, turns {min(turns(q) for _, q in away):+.3f} to {max(turns(q) for _, q in away):+.3f}")
    Q, inside, ok = rh.fields(), [v for v in held if float(v[0]["h"]) < rh.SOLVED[3][0]], True
    h, A, c, ct = (np.array([q[k] for q in Q]) for k in ("h", "A", "c", "ct"))
    far = np.minimum(*(np.hypot(h - rh.SOLVED[k][0], A - rh.SOLVED[k][1]) for k in (2, 3)))
    for text, order, least in (("as in rest_held.py", (1, 2), 0.0), ("the same without fields within 0.4 of solutions 2 and 3", (1, 2), 0.4), ("both linear", (1, 1), 0.0), ("both quadratic", (2, 2), 0.0)):
        i = far >= least
        a, b, rms = rh.two_parts(h[i], A[i], c[i], order, tries=12)
        if np.median(np.abs(np.log(np.abs(a(h, A) / ct)))) > np.median(np.abs(np.log(np.abs(b(h, A) / ct)))):
            a, b = b, a                                     # the first part is the tails'
        q = np.array([g / complex(b(float(r["h"]), float(r["A"])) / a(float(r["h"]), float(r["A"]))) for r, _, g in inside])
        print(f"fit {text}, rms {rms:.4f}: calculated over fitted gain at {len(q)} fields, size {abs(q).min():.2f} to {abs(q).max():.2f}, turns {turns(q).min():+.3f} to {turns(q).max():+.3f}", flush=True)
        if text.startswith("as in"):
            ok = max(abs(abs(q) - 1)) < 0.15 and max(abs(turns(q))) < 0.05
    sizes = [abs(g) for _, _, g in inside]
    return 0 if rl.verdict(ok, f"every field within 15 % and 0.05 of a turn of the first fit, over gains of size {min(sizes):.2f} to {max(sizes):.2f}") else 1


def tails_left_out(job):
    """kappa at the field (h, A) from the free fit of one form to the rows farther than `least` from it"""
    h0, A0, ct0, order, least = job
    Q = rh.fields()
    h, A, c, ct = (np.array([q[k] for q in Q]) for k in ("h", "A", "c", "ct"))
    i = np.hypot(h - h0, A - A0) > least
    a, b, rms = rh.two_parts(h[i], A[i], c[i], order, tries=12)
    if np.median(np.abs(np.log(np.abs(a(h, A) / ct)))) > np.median(np.abs(np.log(np.abs(b(h, A) / ct)))):
        return -complex(b(h0, A0)) / ct0, rms               # c = a - b, and here the second is the tails'
    return complex(a(h0, A0)) / ct0, rms


def kappa():
    from concurrent.futures import ProcessPoolExecutor
    turns = lambda v: np.angle(v) / 2 / math.pi  # noqa: E731
    F = [r for r in rows() if not r["field"].startswith("solution") and float(r["h"]) < rh.SOLVED[3][0]]
    u, g = (np.array([value(r, k) for r in F]) for k in ("measured", "calculated"))
    ct = [rh.tails_part({k: float(r[k]) for k in ("h", "w", "wait", "q0")}) for r in F]
    M = np.stack([np.ones(len(F)), u], 1)
    (a, b), *_ = np.linalg.lstsq(M, g, rcond=None)
    print(f"straight line, calculated = a + b measured: a {rl.show(a)}, b {rl.show(b)}, rms {np.sqrt(np.mean(abs(M @ [a, b] - g)**2)):.3f} against {np.sqrt(np.mean(abs(u - g)**2)):.3f}; one kappa {rl.show((a + b) / b)}, calculated over true gain {rl.show(a + b)}")

    def score(text, k):
        q = g / (1 - (1 - u) / k)
        met = (np.abs(np.abs(q) - 1) < 0.1) & (np.abs(turns(q)) < 0.05)
        print(f"  {text:34s} {met.sum():2d} of {len(q)} within 10 % and 0.05 of a turn, size {abs(q).min():.2f} to {abs(q).max():.2f}, turns {turns(q).min():+.3f} to {turns(q).max():+.3f}, rms {np.sqrt(np.mean(abs(q - 1)**2)):.3f}", flush=True)
        return met.sum()
    best, others = [], [score("kappa 1", np.ones(len(F)))]
    with ProcessPoolExecutor(PROCS) as pool:
        for text, order, least in (("(1, 2), without the field", (1, 2), 0.03), ("(1, 2), without 0.25 around it", (1, 2), 0.25), ("(1, 1), without the field", (1, 1), 0.03), ("(2, 2), without the field", (2, 2), 0.03)):
            k, rms = map(np.array, zip(*pool.map(tails_left_out, [(float(r["h"]), float(r["A"]), c, order, least) for r, c in zip(F, ct)])))
            print(f"fit of orders {text}, rms {rms.min():.4f} to {rms.max():.4f}: kappa {abs(k).min():.2f} to {abs(k).max():.2f} at {turns(k).min():+.3f} to {turns(k).max():+.3f}")
            best.append(score("its own", k))
            if order == (1, 2):
                others += [score("that of another field", np.roll(k, len(k) // 2)), score("with its phase reversed", np.conj(k))]
            if len(best) == 1:
                for r, v in zip(F, k):
                    m = 1 - (1 - value(r, "measured")) / v
                    print(f"    {r['field']}: kappa {rl.show(v)}, measured {rl.show(m)}, calculated {rl.show(value(r, 'calculated'))}, over each other {rl.show(value(r, 'calculated') / m)}")
    return 0 if rl.verdict(best[0] > max(others), f"kappa of the field itself brings in {best[0]}, the controls at most {max(others)}") else 1


def field(directory):
    from scipy.interpolate import CubicSpline
    tail, change, _ = tools()
    for k in (2, 3, 4):
        path = os.path.join(directory, f"solution_{k}.pkl")
        rh.Held.P = tuple(map(float, pickle.load(open(path, "rb"))["P"]))
        q = rh.load(path)
        c, h, n, up, rays = course(q), q.h, 2001, -np.sign(q.H[0][0]), []
        x = np.linspace(0.02, 0.78, n)
        f, L, F = (CubicSpline(SHARE, c[u])(x) for u in "fLF")
        drift = np.gradient(F, -L)
        for j, fl in enumerate(q.f):
            for i in range(12):
                H = fl.evolve(q.H[j], h / q.S * i / 12, 1e-9)[0] if i else q.H[j]
                _, G, gb = fl.g.terms(H)
                rays.append(((j + i / 12) * h / q.S, fl.g.X, up * math.sqrt(2) * (fl.g.P @ H), G / gb - 2, gb[-1], up * math.sqrt(2) * H[0]))
        s0, f0 = np.array([r[0] for r in rays]), np.array([r[5] for r in rays])
        gb = CubicSpline(np.concatenate([s0 + j * h for j in (0, 1, 2)]), np.tile([r[4] for r in rays], 3))
        y = np.linspace(0, 2 * h, 24001)
        w = CubicSpline(y, 2 * np.exp(-y) / gb(y)).antiderivative()
        shift = np.median([math.log(w(h) / (1 - math.exp(-h)) - w(s)) - np.interp(v, f, L) for s, v in zip(s0, f0) if f[300] < v < f[1500]])   # ln(time left) on the ray's own scale
        for z0 in (0.3, 0.6, 1.0):
            got = []
            for s, X, v, y1, _, _ in rays:
                i = (X > 0) & (v > f[0]) & (v < f[-1])
                z = np.log(X[i]) - s - np.interp(v[i], f, L) - shift
                at = np.where((z[:-1] < z0) & (z[1:] >= z0))[0]
                if len(at) and 3 < at[0] < len(z) - 5 and np.all(np.diff(z[at[0] - 3:at[0] + 5]) > 1e-9):
                    m = slice(at[0] - 3, at[0] + 5)
                    fit = np.polyfit(z[m] - z0, np.c_[y1[i][m], np.interp(v[i], f, x)[m]], 5)[-1]
                    got.append(fit)
            y1, share = np.array(got).T
            i = (share > 0.12) & (share < 0.65) & (np.interp(share, x, F) < 5.9) & (np.interp(share, x, F) > 1.22)
            Q = np.interp(share[i], x, F)
            a, b = tail.ev(Q, z0), np.interp(share[i], x, drift) * change.ev(Q, z0)
            rms = lambda v: math.sqrt(np.mean(v**2))  # noqa: E731
            print(f"solution {k}, ln(r/T) {z0}: rms of y - 1 {rms(y1[i]):.3f}, off the steady tail {rms(y1[i] - a):.3f}, off the tail with drift {rms(y1[i] - a - b):.3f}; best factor on the drift term {np.sum((y1[i] - a) * b) / np.sum(b * b):.2f}", flush=True)
    return 0


def harmonics(q, N=32768):
    """half period and odd harmonics (order, cos part, sin part) of the field phi at the center against tau = -ln T, 0 where it rises through zero: the course center_exact.Center takes"""
    from scipy.interpolate import CubicSpline
    from scipy.optimize import brentq
    field, _, _, _, x, T = clock(q)
    h, tau = q.h, -np.log(T)
    half = CubicSpline(tau, field(x))

    def at(t):
        j = np.floor((np.asarray(t) - tau[0]) / h)
        return np.where(j % 2 == 0, 1.0, -1.0) * half(tau[0] + (np.asarray(t) - tau[0]) - j * h)
    t = tau[0] + 2 * h * np.arange(4097) / 4096
    i = int(np.argmax((at(t[:-1]) < 0) & (at(t[1:]) >= 0))) + 1
    zero = brentq(lambda u: float(at(u)), t[i - 1], t[i], xtol=1e-13)
    c = np.fft.rfft(at(zero + 2 * h * np.arange(N) / N)) / (N / 2)
    n = np.arange(1, N // 2, 2)
    size = np.abs(c[n])
    n = n[: np.argmax(size < max(1e-11, 20 * np.median(size[-60:])))]
    return h, (n, c[n].real, -c[n].imag)


def far(directory):
    import center_exact as ce
    ce.MUT = MUT if MUT == "cone" else None
    found = {}
    for p in sorted(glob.glob(os.path.join(directory, "*.pkl"))):
        d = pickle.load(open(p, "rb"))
        if isinstance(d, dict) and "P" in d and d.get("n") == NN:
            found.update({k: p for k, (h, A) in rh.SOLVED.items() if math.hypot(float(d["h"]) - h, float(d["A"]) - A) < 1e-5 and k not in found})
    out, ok = [], True
    for k, p in sorted(found.items()):
        rh.Held.P = tuple(map(float, pickle.load(open(p, "rb"))["P"]))
        q = rh.load(p)
        q.solve()
        mine = course(q)
        A = abs(mine["f"][0])
        v = mine["L"][0] + SS * A - q.h / 2 + (0.05 if MUT == "clock" else 0)
        c = ce.Center(DD, k, course=harmonics(q))
        ce.CENTERS[DD, k] = c
        rec = ce.course_of(c, (DD, k))
        good = abs(c.v - v) < 3e-3 and abs(c.A - A) < 1e-3
        ok &= good
        print(f"solution {k}: v {c.v:.4f} from the center, {v:.4f} from the held state; A {c.A:.4f} and {A:.4f}; {len(c.w)} points" + ("" if good else "   MISSED"), flush=True)
        r = ce.Reading(rec)
        got = {"inner, open, z 0.6 and 1": ce.as_now(rec), "open, z 1.5": ce.as_now(rec, depths=(1.5,)), "open, z 2": ce.as_now(rec, depths=(2.0,))}
        for z in (1.0, 1.5, 2.0):
            for cut in (0.55, 0.45, 0.35, 0.25, 0.15):
                with np.errstate(all="ignore"):
                    try:
                        g = r.closed(z, cut)
                    except ValueError:
                        continue
                if np.isfinite(g):
                    got[f"closed, z {z:g}, cut {cut:g}"] = g
                    if cut == 0.55 and z > 1:
                        got[f"closed, z {z:g}, cut 0.55, exact wave from 0.2 to 0.55"] = g + ce.exact_less(DD, k, rec, z)
                    break
            else:
                print(f"  closed, z {z:g}: the ray is not spacelike at any cut from 0.55 down to 0.15", flush=True)
        got.update({f"inner, open, z 0.6 and 1, start {s:g}": gain(mine, start=s) for s in (0.03, 0.04, 0.05, 0.06, 0.08)})
        for name, g in got.items():
            print(f"  {name}: {abs(g):.3f} at {np.angle(g) / 2 / math.pi:+.3f}", flush=True)
            out.append((k, name, f"{abs(g):.4f}", f"{np.angle(g) / 2 / math.pi:+.4f}"))
    if MUT is None:
        with open(FAR, "w", newline="") as f:
            csv.writer(f, lineterminator="\n").writerows([("solution", "reading", "size", "turns"), *out])
    print(("pass: " if ok else "FAIL: ") + "the center's clock v within 3e-3 and its size A within 1e-3 of the held state's, at each solution")
    return 0 if ok and found else 1


def table():
    show = lambda v: f"{abs(v):.2f} at {np.angle(v) / 2 / math.pi:+.2f}"  # noqa: E731
    print("| h | A | measured | calculated | calculated over measured |\n|---|---|---|---|---|")
    for r in rows():
        q = value(r, "calculated") / value(r, "measured")
        extra = ", " + r["field"] if r["field"].startswith("solution") else ""
        print(f"| {float(r['h']):.3f} | {float(r['A']):.3f}{extra} | {show(value(r, 'measured'))} | {show(value(r, 'calculated'))} | {abs(q):.2f}, {np.angle(q) / 2 / math.pi:+.3f} |")
    return 0


if __name__ == "__main__":
    command, reads = {"check": check, "split": split, "kappa": kappa, "table": table}, {"write": write, "field": field, "far": far}
    sys.exit(reads[ARGS[0]](ARGS[1]) if len(ARGS) == 2 and ARGS[0] in reads else command[ARGS[0]]() if len(ARGS) == 1 and ARGS[0] in command else __doc__)
