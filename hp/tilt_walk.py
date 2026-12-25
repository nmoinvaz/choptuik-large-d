#!/usr/bin/env python3
"""tilt_walk.py: walk an echoing solution down in D on tilted lines over several segments, form A, double-double (#1326).

The chart is tilt_span.py's: x = xi + h(theta) beta(xi) between two nodes. All states kept for the predictor (at most --keep, 4) lie on one chart, one grid and one M:
a new chart, a new first node or a new M moves them all.

    tilt_walk.py start DIR X1.npz X2.npz X3.npz ...    x-chart states of `tilt_span.py x` at three D or more: the chart from the lowest D, every state moved to it
    tilt_walk.py walk DIR --to=5 [--step=0.0625]       extrapolate in D, Newton, next step from the start's error; writes DIR/walk.csv and DIR/D<D>.npz
    tilt_walk.py back DIR/D<D>.npz X.npz               the tilted state read back at X.npz's nodes in x, against X.npz: exit 0 if it agrees to --bar_back (1e-9)
    tilt_walk.py cuts DIR/D<D>.npz                     |F| of a stored state with 60 more center and 100 more horizon terms and a finer plan: exit 0 under 1e-18
--bar=2e-5 (the start's error the step aims at), --max_step=0.125, --min_step=0.00390625, --p1bar=1e-5 (p1's top harmonic over its largest: above it M goes up),
--rechart=0.6 (a new chart when the margin's m falls below this part of what a new one would give, tried every --every=4 points), --tail=1e-22 (the last terms of the
center and horizon series at the first and last node: above it a new first node or more terms), --Ms=64,96,128,160,192, --Mstop=192"""
import csv
import os
import sys
import time
from fractions import Fraction

import numpy as np

from tilt_span import HM, Lines, TS, args, bump, design, kw, newton, node, say, solver

STEP, TO, KEEP = float(kw.get("step", 0.0625)), float(kw.get("to", 5)), int(kw.get("keep", 4))
BAR, UNIT = float(kw.get("bar", 2e-5)), 1 / 256


def slope(x, a, b):
    s = np.clip((x - a) / (b - a), 0, 1)
    return 32 * s * (1 - s) * (1 - 2 * s) / (b - a)


class Tilted(Lines):
    """Lines of a state on tilted lines, read at a given x"""
    def __init__(self, s, zh, zl, meta):
        super().__init__(s, zh, zl, meta)
        self.a, self.b = meta["valley"]
        self.h = np.asarray(meta["h"])

    def at(self, x):
        xi = np.asarray(x, float).copy()
        for _ in range(60):
            d = (xi + self.h * bump(xi, self.a, self.b) - x) / (1 + self.h * slope(xi, self.a, self.b))
            xi = xi - d
            if np.abs(d).max() < 1e-15:
                break
        else:
            raise SystemExit(f"the lines cannot be read at x: last step {np.abs(d).max():.1e}")
        return super().at(xi)


def lines(z, meta):
    s = solver(meta)
    return (Tilted if "h" in meta else Lines)(s, z, np.zeros_like(z), meta)


def plan(z, meta):
    meta = {k: v for k, v in meta.items() if k != "segs"}
    s = solver(meta)
    meta["segs"] = [list(g) for g in s.plan(z, np.zeros_like(z), TS, HM)]
    return meta


def moved(L, z, meta, h, hp, a, b):
    M, K = meta["M"], len(meta["nodes"])
    out = [z[:2 * M]] + [L.at(x + h * bump(x, a, b)).ravel() for x in meta["nodes"]] + [z[2 * M + 4 * M * K:]]
    return np.concatenate(out), dict(meta, valley=[a, b], h=h.tolist(), hp=hp.tolist())


def chart(z, meta):
    """the chart for this state, with its smallest margin and the lines' smallest slope"""
    L = lines(z, meta)
    a, b = (float(v) for v in kw["span"].split(",")) if "span" in kw else (meta["nodes"][0], meta["nodes"][-1])
    margin, h, hp = design(L, 2 * np.pi / z[-1], a, b, int(kw.get("harm", 8)))
    x = np.linspace(a, b, 400)
    low = (1 + h[:, None] * slope(x, a, b)).min()
    say(f"  the lines' smallest slope dx/dxi {low:.3f}")
    if low < 0.05:
        raise SystemExit("the tilted lines cross")
    return L, h, hp, a, b


def inner(z, meta):
    """the smallest margin (c - x + omega h' beta)/x over the nodes strictly inside the chart, over beta there"""
    a, b = meta["valley"]
    om, h, hp, out = 2 * np.pi / z[-1], np.asarray(meta["h"]), np.asarray(meta["hp"]), []
    for i, xi in enumerate(meta["nodes"]):
        bt = float(bump(xi, a, b))
        x = xi + h * bt
        g = ((node(z, meta["M"], i)[3] - x + om * hp * bt) / x).min()
        out.append(g)
    return out


def tops(z, meta):
    """p1's two highest harmonics over its largest"""
    M = meta["M"]
    a = np.abs(np.fft.fft(z[:M] * np.exp(-1j * np.pi * np.arange(M) / M)))
    k = np.abs(2 * np.fft.fftfreq(M, 1 / M) + 1)
    return a[k >= M - 3].max() / a.max()


def tails(s, zh, zl, meta):
    """the last four terms of the center series at the first node and of the horizon series at the last one, over the largest term"""
    out = []
    for side, u in ((0, meta["nodes"][0]), (1, 1.0 - meta["nodes"][-1])):
        a, b = s.series(np.asarray(zh), np.asarray(zl), side, True)
        f = np.abs((np.asarray(a) + np.asarray(b)).reshape(-1, 4 * meta["M"])).max(1)
        t = np.log10(np.maximum(f, 1e-300)) + np.arange(len(f)) * np.log10(u / s.series_scale(side))
        out.append(10 ** float(t[-4:].max() - t.max()))
    return out


def Dval(meta): return float(meta["D_str"])


def write(path, z, zl, meta):
    from hpkernel.driver import save
    save(path, z, zl, meta)


def start():
    from hpkernel.driver import load
    d = args[1]
    os.makedirs(d, exist_ok=True)
    st = sorted((load(f) for f in args[2:]), key=lambda v: -Dval(v[2]))
    zh, zl, meta = st[-1]
    L, h, hp, a, b = chart(zh + zl, meta)
    for zh, zl, meta in st:
        z, m = moved(lines(zh + zl, meta), zh + zl, meta, h, hp, a, b)
        m = plan(z, m)
        zh, zl, F = newton(solver(m), z, np.zeros_like(z), m)
        if F > 1e-18:
            return 1
        write(f"{d}/D{Dval(m)}.npz", zh, zl, dict(m, F=F))
    return 0


def everything(hist, change):
    return [change(z, m) for z, m in hist]


def add_first(z, meta):
    from hpkernel.driver import renode
    x = float(f"{0.7 * meta['nodes'][0]:.3g}")
    new = [x] + meta["nodes"]
    zh, zl = renode(solver(meta), z, np.zeros_like(z), meta["nodes"], new, meta["M"])
    return zh + zl, plan(zh + zl, dict(meta, nodes=new))


def raise_M(z, meta):
    from hpkernel.driver import resample_z
    M = meta["M"]
    N = next(m for m in map(int, kw.get("Ms", "64,96,128,160,192").split(",")) if m > M)
    r = resample_z(z, M, N, len(meta["nodes"]))
    r = np.asarray(r[0]) + np.asarray(r[1]) if isinstance(r, tuple) else np.asarray(r)
    f = np.fft.fft(np.asarray(meta["h"])) / M
    k = np.fft.fftfreq(M, 1 / M)
    th = np.pi * np.arange(N) / N
    ev = lambda g: sum((g[i] * np.exp(2j * k[i] * th)).real for i in range(M) if 2 * abs(k[i]) < M)
    new = dict(meta, M=N, h=ev(f).tolist(), hp=ev(2j * k * f).tolist())
    return r, plan(r, new)


def walk():
    from hpkernel.driver import load
    d = args[1]
    files = sorted((f for f in os.listdir(d) if f.startswith("D") and f.endswith(".npz")), key=lambda f: float(f[1:-4]))[:KEEP][::-1]
    hist = [(a + b, m) for a, b, m in (load(f"{d}/{f}") for f in files)]
    last = hist[-1][1]
    for z, m in hist:
        if (m["M"], m["nodes"], m["h"]) != (last["M"], last["nodes"], last["h"]):
            raise SystemExit("the stored states do not share one chart, grid and M: start from the last ones moved together")
    step, new = STEP, not os.path.exists(f"{d}/walk.csv")
    out = open(f"{d}/walk.csv", "a", newline="")
    w = csv.writer(out)
    if new:
        w.writerow("D M Delta F start_error newton_steps margin_nodes p1_top center_tail horizon_tail kc ks nodes seconds".split())
    count, stop = 0, float(kw.get("min_step", UNIT))
    while Dval(hist[-1][1]) > TO + 1e-9:
        t = time.time()
        z0, m0 = hist[-1]
        D = Fraction(m0["D_str"]) - Fraction(max(1, round(step / UNIT)), 256)
        ds = np.array([Dval(m) for _, m in hist])
        w0 = np.array([np.prod([(float(D) - e) / (f - e) for e in ds if e != f]) for f in ds])
        z = np.tensordot(w0, np.array([v for v, _ in hist]), 1)
        meta = plan(z, dict(m0, D=float(D), D_str=str(float(D))))
        s = solver(meta)
        say(f"D {float(D)}: step {ds[-1] - float(D):g}, M {meta['M']}, {len(hist)} states, start |F| {np.abs(np.add(*s.residual(z, np.zeros_like(z)))).max():.1e}")
        try:
            zh, zl, F = newton(s, z, np.zeros_like(z), meta)
        except Exception as e:      # the kernel refuses a start whose lines leave the chart
            say(f"  Newton stopped: {e}")
            F = np.inf
        if not F < 1e-20:
            step = (ds[-1] - float(D)) / 2
            if step < stop:
                say("FAIL: no step above the smallest one converges")
                return 1
            say(f"  not converged, step {step:g}")
            continue
        y, err = zh + zl, float(np.abs(zh + zl - z).max())
        cen, hor = tails(s, zh, zl, meta)
        p1, mar = tops(y, meta), inner(y, meta)
        write(f"{d}/D{float(D)}.npz", zh, zl, dict(meta, F=F))
        w.writerow([float(D), meta["M"], f"{float(zh[-1])!r}{float(zl[-1]):+.17g}", f"{F:.1e}", f"{err:.1e}", len(meta["segs"]), " ".join(f"{v:.3f}" for v in mar), f"{p1:.1e}", f"{cen:.0e}", f"{hor:.0e}",
                    meta["kc"], meta["ks"], " ".join(f"{x:g}" for x in meta["nodes"]), round(time.time() - t)])
        out.flush()
        say(f"SOLVED D {float(D)} Delta {zh[-1] + zl[-1]:.15f} M {meta['M']} start error {err:.1e} smallest margin {min(mar):.4f} p1 top {p1:.1e} tails {cen:.0e} {hor:.0e} {time.time() - t:.0f} s")
        hist = (hist + [(y, meta)])[-KEEP:]
        count += 1
        step = min(float(kw.get("max_step", 0.125)), (ds[-1] - float(D)) * float(np.clip((BAR / err) ** (1 / len(ds)), 0.5, 1.5)))
        tail = float(kw.get("tail", 1e-22))
        if cen > tail:
            hist = everything(hist, add_first)
            say(f"  new first node {hist[-1][1]['nodes'][0]}")
        if hor > tail:
            hist = everything(hist, lambda z, m: (z, dict(m, ks=m["ks"] + 100)))
            say(f"  horizon series of {hist[-1][1]['ks']} terms")
        if p1 > float(kw.get("p1bar", 1e-5)):
            if meta["M"] >= int(kw.get("Mstop", 192)):
                say(f"STOP: p1's top harmonic {p1:.1e} at M {meta['M']}")
                return 2
            hist = everything(hist, raise_M)
            say(f"  M {hist[-1][1]['M']}")
        if count % int(kw.get("every", 4)) == 0:
            L, h, hp, a, b = chart(*hist[-1])
            hist = [moved(lines(z, m), z, m, h, hp, a, b) for z, m in hist]
            hist = [(z, plan(z, m)) for z, m in hist]
            say("  every kept state moved to a new chart")
    say(f"walk end at D {Dval(hist[-1][1])}")
    return 0


def back():
    from hpkernel.driver import load
    a, b, m = load(args[1])
    p, q, x = load(args[2])
    L, M, z = lines(a + b, m), x["M"], p + q
    e = [float(np.abs(L.at(np.full(M, v)) - node(z, M, i)).max()) for i, v in enumerate(x["nodes"])]
    ok = max(e) < float(kw.get("bar_back", 1e-9))
    say("back in x, per node: " + " ".join(f"{v:.1e}" for v in e) + f"; Delta {(a[-1] - p[-1]) + (b[-1] - q[-1]):+.1e}: {'PASS' if ok else 'FAIL'}")
    return 0 if ok else 1


def cuts():
    from hpkernel.driver import load
    a, b, m = load(args[1])
    out = []
    for name, dc, dk, fine in (("as solved", 0, 0, 0), ("center +60", 60, 0, 0), ("horizon +100", 0, 100, 0), ("finer plan", 0, 0, 1)):
        n = dict(m, kc=m["kc"] + dc, ks=m["ks"] + dk)
        s = solver(n)
        if fine:
            s.set_segs([list(g) for g in s.plan(a, b, 1e-32, HM / 2)])
        out.append(float(np.abs(np.add(*s.residual(a, b))).max()))
        say(f"{name}: |F| {out[-1]:.1e}")
    return 0 if max(out) < 1e-18 else 1


if __name__ == "__main__":
    sys.exit(dict(start=start, walk=walk, back=back, cuts=cuts)[args[0]]())
