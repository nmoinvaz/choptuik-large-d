#!/usr/bin/env python3
"""tilt_span.py: a form S state solved again in form A on tilted lines x = xi + h(theta) beta(xi) over several segments (#1326).

Below about D 5.4 the second solution has c = x at some angles (the sonic closing of notes/LOW_D_CONTINUE.md), over x from 0.1 to 0.6 instead of 0.01 to 0.02. One bump beta
between two nodes far apart keeps c - x + omega x_theta positive as long as the theta-mean of c - x is positive enough. c - x closes at the horizon x = 1 for every
state, so no bump widens it at the last node b. h' is a trigonometric polynomial with the largest m in (c - x + omega h' beta)/x >= 0.8 r + m beta over angles and radii,
r the smallest (c - x)/x at the two ends of the bump (a linear program, with c read on the tilted lines). A chart with max |h'| under 1e-3 is refused: it tests nothing.

    tilt_span.py x STATE_S.npz OUT_X.npz [--add=0.8] [--threads=4]        form S to form A, Newton with every segment in x
    tilt_span.py tilt OUT_X.npz OUT_T.npz [--harm=8] [--span=0.035,0.9]       the chart, the state moved to its lines, Newton there; prints Delta against OUT_X's
    tilt_span.py control OUT_T.npz                                            |F| of the converged tilted state without the chart's term: exit 0 if it is above 1e-6
--mutate=flat asks for the same margin everywhere, which gives no tilt: `tilt` must then exit 1. --tol_step (1e-28), --hmax (0.05), --tol (1e-26): the plan's and Newton's bars"""
import json
import sys
import time

import numpy as np

args = [v for v in sys.argv[1:] if not v.startswith("--")]
kw = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--"))
TH, TS, HM, TOL = int(kw.get("threads", 4)), float(kw.get("tol_step", 1e-28)), float(kw.get("hmax", 0.05)), float(kw.get("tol", 1e-26))
t0 = time.time()


def say(*v): print(f"[{time.time() - t0:5.0f} s]", *v, flush=True)


def solver(meta, chart=True, mutate=0):
    from hpkernel.driver import make_solver
    s = make_solver(meta["D_str"], meta["M"], nodes=meta["nodes"], kt=meta["kt"], kc=meta["kc"], ks=meta["ks"], threads=TH)
    if chart and "h" in meta:
        z = [0.0] * meta["M"]
        s.set_tilt(meta["valley"][0], meta["valley"][1], meta["h"], z, meta["hp"], z, mutate)
    if "segs" in meta:
        s.set_segs(meta["segs"])
    return s


def node(z, M, i): return z[2 * M + 4 * M * i:2 * M + 4 * M * (i + 1)].reshape(4, M)


def top(z, meta):
    """p's part above 3/4 of the kept harmonics against its largest, over the nodes"""
    M, worst = meta["M"], 0.0
    sign = np.exp(-1j * np.pi * np.arange(M) / M)
    for i in range(len(meta["nodes"])):
        a = np.abs(np.fft.fft(node(z, M, i)[0] * sign))
        k = np.abs(2 * np.fft.fftfreq(M, 1 / M) + 1)
        worst = max(worst, a[k > 0.75 * M].max() / a.max())
    return worst


def newton(s, zh, zl, meta):
    from hpkernel.driver import newton_solve
    zh, zl, hist = newton_solve(s, zh, zl, tol=TOL, it_max=14, jac=kw.get("jac", "dd"), verbose=False)
    for r in hist:
        say(f"  |F| {r['F']:.2e}  dz {r.get('dz', 0):.2e}  lam {r.get('lam', 1)}")
    F = np.abs(np.add(*s.residual(zh, zl))).max()
    say(f"Delta {zh[-1] + zl[-1]:.16f}  |F| {F:.2e}  p's top quarter of harmonics {top(np.asarray(zh), meta):.1e}  steps {[len(g) - 1 for g in meta['segs']]}")
    return np.asarray(zh), np.asarray(zl), float(F)


def to_x():
    from form_s import s_to_a
    from hpkernel.driver import renode, save
    from octo_corrector import load_o
    z8, m = load_o(args[1])
    M, nodes = int(m["M"]), [float(v) for v in m["nodes"]]
    zs = np.asarray(z8[0], float) + np.asarray(z8[1], float)
    z = s_to_a(zs, float(m["D_str"]), M, len(nodes), nodes)
    meta = dict(D=float(m["D_str"]), D_str=m["D_str"], M=M, nodes=nodes, kt=36, kc=int(m["kc"]), ks=int(m["ks"]), source=args[1])
    s = solver(meta)
    more = [float(v) for v in kw.get("add", "").split(",") if v]
    zh, zl = renode(s, z, np.zeros_like(z), nodes, nodes + more, M)
    meta["nodes"] = nodes + more
    s = solver(meta)
    meta["segs"] = [list(g) for g in s.plan(zh, zl, TS, HM)]
    s.set_segs(meta["segs"])
    say(f"form S Delta {zs[-1]:.16f}; start |F| {np.abs(np.add(*s.residual(zh, zl))).max():.2e}")
    zh, zl, F = newton(s, zh, zl, meta)
    save(args[2], zh, zl, dict(meta, F=F))
    return 0 if F < 1e-18 else 1


class Lines:
    """the x-chart solution as polynomials in x on every segment, per angle"""
    def __init__(self, s, zh, zl, meta, n=24):
        from hpkernel.driver import renode
        self.M, self.nodes = meta["M"], meta["nodes"]
        self.t = np.cos(np.pi * np.arange(n) / (n - 1))[::-1]
        self.w = (-1.0) ** np.arange(n)
        self.w[[0, -1]] /= 2
        self.f = []
        segs = meta.get("segs") or s.plan(zh, zl, TS, HM)
        for a, b, g in zip(self.nodes, self.nodes[1:], segs):
            x = [float(v) for v in (a + b) / 2 + (b - a) / 2 * self.t]
            x[0], x[-1] = a, b
            h, low = renode(s, zh, zl, self.nodes, x, self.M, h=float(np.abs(np.diff(g)).min()))
            if not np.isfinite(h).all():
                raise SystemExit(f"the state cannot be read between {a:g} and {b:g}")
            self.f.append((np.asarray(h) + np.asarray(low))[2 * self.M:2 * self.M + 4 * self.M * n].reshape(n, 4, self.M))

    def at(self, x):
        """the four fields at x[j] for each angle j"""
        out = np.empty((4, self.M))
        for j, v in enumerate(x):
            b = min(max(int(np.searchsorted(self.nodes, v, side="right")) - 1, 0), len(self.f) - 1)
            lo, hi = self.nodes[b], self.nodes[b + 1]
            d = (2 * v - lo - hi) / (hi - lo) - self.t
            k = np.argmin(np.abs(d))
            if abs(d[k]) < 1e-14:
                out[:, j] = self.f[b][k, :, j]
            else:
                q = self.w / d
                out[:, j] = q @ self.f[b][:, :, j] / q.sum()
        return out


def bump(x, a, b):
    s = np.clip((x - a) / (b - a), 0, 1)
    return 16 * s * s * (1 - s) ** 2


def design(L, omega, a, b, harm):
    """(margin, h, h'): the margin's linear program, repeated with c read on the last chart's lines"""
    from scipy.optimize import linprog
    M = L.M
    th = np.pi * np.arange(M) / M
    k = np.arange(1, harm + 1)
    B = np.hstack([np.cos(2 * np.outer(th, k)), np.sin(2 * np.outer(th, k))])      # h' = B q
    H = np.hstack([np.sin(2 * np.outer(th, k)) / (2 * k), -np.cos(2 * np.outer(th, k)) / (2 * k)])
    xi = np.concatenate([np.linspace(p, q, 9)[:-1] for p, q in zip(L.nodes, L.nodes[1:])] + [[L.nodes[-1]]])
    bt = bump(xi, a, b)
    q = np.zeros(2 * harm)
    flat = kw.get("mutate") == "flat"
    r0 = 0.0 if flat else 0.8 * min(((L.at(np.full(M, v))[3] - v) / v).min() for v in (max(a, L.nodes[0]), min(b, L.nodes[-1])))
    for _ in range(int(kw.get("rounds", 6))):
        X = np.clip(xi[:, None] + np.outer(bt, H @ q), L.nodes[0], L.nodes[-1])
        c = np.array([L.at(x)[3] for x in X])
        rows, rhs = [], []
        for i in range(len(xi)):
            if bt[i] > 0:       # (r0 + m beta) x - omega beta B q <= c - x, and the m equation's x + c - omega beta B q >= 0.2 x
                rows += [np.hstack([-omega * bt[i] * B, (1 if flat else bt[i]) * X[i][:, None]]), np.hstack([omega * bt[i] * B, np.zeros((M, 1))])]
                rhs += [c[i] - X[i] - r0 * X[i], 0.8 * X[i] + c[i]]
            elif flat:
                rows.append(np.hstack([np.zeros((M, 2 * harm)), X[i][:, None]]))
                rhs.append(c[i] - X[i])
        r = linprog(np.r_[np.zeros(2 * harm), -1.0], np.vstack(rows), np.concatenate(rhs), bounds=[(None, None)] * (2 * harm + 1))
        if r.status:
            raise SystemExit(f"the chart's linear program: {r.message}")
        q = r.x[:-1]
        true = min(((np.array([L.at(np.clip(x, L.nodes[0], L.nodes[-1]))[3] for x in [xi[i] + bt[i] * (H @ q)]])[0] - xi[i] - bt[i] * (H @ q) + omega * bt[i] * (B @ q)) / (xi[i] + bt[i] * (H @ q))).min() for i in range(len(xi)))
        say(f"  chart: m {r.x[-1]:.4f}, smallest margin {true:.4f} x on its own lines (the ends' {r0:.4f} x), max |h'| {np.abs(B @ q).max():.3f}, max |h| {np.abs(H @ q).max():.3f}")
    if np.abs(B @ q).max() < 1e-3 or true <= 0:
        raise SystemExit(f"no chart: margin {true:.4f} x, max |h'| {np.abs(B @ q).max():.1e}")
    return true, H @ q, B @ q


def tilt():
    from hpkernel.driver import load, save
    zh, zl, meta = load(args[1])
    M, z = meta["M"], zh + zl
    s = solver(meta, chart=False)
    L = Lines(s, zh, zl, meta)
    a, b = (float(v) for v in kw["span"].split(",")) if "span" in kw else (meta["nodes"][0], meta["nodes"][-1])
    margin, h, hp = design(L, 2 * np.pi / z[-1], a, b, int(kw.get("harm", 8)))
    plain = min((node(z, M, i)[3] - x).min() / x for i, x in enumerate(meta["nodes"]))
    hx = lambda x: x + h * bump(x, a, b)
    say(f"smallest (c - x)/x at the nodes in x {plain:.4f}, on the tilted lines {margin:.4f}")
    say("  per node, in x and tilted: " + " ".join(f"{x:g} {((node(z, M, i)[3] - x) / x).min():.3f} {((L.at(hx(x))[3] - hx(x) + 2 * np.pi / z[-1] * hp * bump(x, a, b)) / hx(x)).min():.3f}" for i, x in enumerate(meta["nodes"])))
    out = [z[:2 * M]] + [L.at(x + h * bump(x, a, b)).ravel() for x in meta["nodes"]] + [z[2 * M + 4 * M * len(meta["nodes"]):]]
    new = dict(meta, valley=[a, b], h=h.tolist(), hp=hp.tolist(), margin=margin, Delta_x=repr(float(z[-1])))
    new.pop("segs")
    y, y0 = np.concatenate(out), np.zeros_like(z)
    s = solver(new)
    new["segs"] = [list(g) for g in s.plan(y, y0, TS, HM)]
    s.set_segs(new["segs"])
    say(f"start |F| {np.abs(np.add(*s.residual(y, y0))).max():.2e}")
    yh, yl, F = newton(s, y, y0, new)
    save(args[2], yh, yl, dict(new, F=F))
    say(f"Delta on the tilted lines less Delta in x: {(yh[-1] - zh[-1]) + (yl[-1] - zl[-1]):+.2e}")
    return 0 if F < 1e-18 else 1


def control():
    from hpkernel.driver import load
    zh, zl, meta = load(args[1])
    F = [float(np.abs(np.add(*solver(meta, mutate=m).residual(zh, zl))).max()) for m in (0, 1)]
    ok = F[0] < 1e-18 and not F[1] < 1e-6
    say(f"|F| with the chart {F[0]:.2e}, without its term {F[1]:.2e}: {'PASS' if ok else 'FAIL'}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(dict(x=to_x, tilt=tilt, control=control)[args[0]]())
