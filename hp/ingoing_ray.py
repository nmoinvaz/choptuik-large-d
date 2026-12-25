#!/usr/bin/env python3
"""How close an ingoing ray comes to closing after one period inside the horizon (#1326).

    python3 ingoing_ray.py planted [--mutate=k|sign]        made fields whose rays are known exactly, with and without a closed one
    python3 ingoing_ray.py state STATE.npz --name=first --src=RAW_PATH --csv=OUT.csv [--mutate=node|kappa|slope]
    python3 ingoing_ray.py table RAW_DIR                   every state of STATES and LEVELS (RAW_DIR: a clone of choptuik-large-d-raw)
                                                           into data/ingoing_ray.csv, one process each;
                                                           --reuse=A.csv,B.csv copies the rows those hold

A ray is omega x_theta = x - c(theta, x), and c has period pi. P1(x0) is x after one period, 0 if the ray reaches the
center. The measure is the drop of ln(x/(1 - x)) over a period, drop = ln(x0 (1 - P1) / ((1 - x0) P1)), at its least
over the x0 that survive and over eight starting phases: a closed ray has drop = 0, and a ray that reaches the center
has an infinite drop. At the horizon drop tends to ln P1'(1) = pi kappa/omega, kappa = 1 - <c_x(theta, 1)>, with
c_x(theta, 1) = (D - 3)(a_h^2 - 1) from the horizon data. c is read over 0 < x < 1 from the state (the kernel's centre
series, Taylor steps and horizon series) into Chebyshev polynomials on every segment; the horizon series is read from
x = 0.8 (or the last node) on, since at D 100 its radius in 1 - x is 0.30. drop's error is its largest change
under: every other node left out (two ways), 32 points a segment for 24, and twice the theta steps.

Exit 1 if the c read from neighboring nodes does not join (above 1e-9, or 1e-4 for a converted state, whose join
measures its grid's error), if c_x at x = 1 disagrees with a_h, or if the rays next to the horizon disagree with the
limit. A state with form S is converted to form A in float64.
"""
import csv
import os
import subprocess
import sys

import numpy as np

args = [a for a in sys.argv[1:] if not a.startswith("--")]
kw = dict((a[2:].split("=", 1) + ["1"])[:2] for a in sys.argv[1:] if a.startswith("--"))
NT = 2048                                           # RK4 steps over one period
PHASES = 8
X0 = np.unique(np.concatenate([np.linspace(0.005, 0.99, 198), 1 - np.logspace(-2, -4, 21)]))
STATES = dict(
    first=["I1177-win2/below216_records/D100.0/record/release_ls_h25_D100.0000.npz",
           "I141-mac/states/modecount_state_D30.0688_M64.npz",
           "I1176-dh170/inputs/up_D10.0000.npz",
           "I1231-dh170c/d8.0/states/lift1231_D8.0000_M96.npz",
           "I1231-dh170b/states/lift1231_D7.0000_M96.npz",
           "I1231-macm3e/states/lift1231e_D7.5000_M96.npz",
           "I1231-dh170b/states/lift1231_D6.0000_M96.npz",
           "I95-mac/states/lowDn_D4.0000_M64.npz",
           "I1231-dh610/states/lift1231w_D3.5000_M320.npz",
           "I1231-dh610/states/lift1231u_D3.2000_M384.npz",
           "I1231-mm5/states/lift1231_D3.0500_M512.npz",
           "I1153-dh610/march/mqf_D3.0200_M320.npz",
           "I1274-dh610/d3009625_m320_h22/run_newton.npz",
           "I1153-mm5/frontier/h22/W66_r5/nh30884375h22wr_D3.008844_M320.npz"],
    second=["I1326-dh370/low/walk/D80/D80/release_ls_h13_D80.0000.npz",
            "I1326-dh370/low/walk/D44/D44/release_ls_h13_D44.0000.npz",
            "I1326-dh370/scan/full/k21/D36/jump_s_D36.0000.npz",
            "I1326-dh370/scan/full/lift/M64_knone_D12/jump_s_D12.0000.npz",
            "I1326-dh370/scan/full/lift/M64_knone_D10/jump_s_D10.0000.npz",
            "I1326-dh370/scan/full/lift/rs96_M96_knone_D8_s/jump_s_D8.0000.npz",
            "I1326-dh370/scan/full/lift/M64_knone_D7.5_d5/jump_s_D7.5000.npz",
            "I1326-dh370/scan/full/lift/M48_k21_D7/jump_s_D7.0000.npz"])
# the same solutions at lower M, for the error in M
LEVELS = dict(
    first=["I1231-macm3/states/lift1231_D3.5000_M256.npz"],
    second=["I1326-dh370/scan/full/lift/M48_k21_D12/jump_s_D12.0000.npz",
            "I1326-dh370/scan/full/lift/M48_k21_D10/jump_s_D10.0000.npz",
            "I1326-dh370/scan/full/lift/M48_k21_D8/jump_s_D8.0000.npz",
            "I1326-dh370/scan/full/lift/M48_k21rs_D7.5c330g028/jump_s_D7.5000.npz"])
XM = 0.8                                            # the horizon series is read from here on, Taylor steps below
JOIN_A, JOIN_S, ONE_BAR, KAPPA_BAR, SLOPE_BAR = 1e-9, 1e-4, 1e-10, 1e-9, 2e-3


def cheb(n):
    t = np.cos(np.pi * np.arange(n) / (n - 1))[::-1]
    w = (-1.0) ** np.arange(n)
    w[[0, -1]] /= 2
    return t, w


def points(a, b, t):
    x = (a + b) / 2 + (b - a) / 2 * t
    x[0], x[-1] = a, b
    return x


def bary(x, t, w, values):
    """values[:, k] at the nodes t[k] of [-1, 1], each row at its own x"""
    d = x[:, None] - t
    hit = np.abs(d) < 1e-14
    d[hit] = 1
    q = w / d
    out = (q * values).sum(1) / q.sum(1)
    at = hit.any(1)
    out[at] = values[at, hit[at].argmax(1)]
    return out


def fine(c, g):
    """c[..., j] at theta = pi j/M, Fourier-interpolated to g angles"""
    M = c.shape[-1]
    f = np.fft.rfft(c, axis=-1)
    f[..., M // 2] *= 0.5
    return np.fft.irfft(f, g, axis=-1) * g / M


def rays(breaks, F, omega, x0, nt, sign=-1.0):
    """P1 for every phase and x0; F[segment, point, angle] is c"""
    G = 2 * nt
    t, w = cheb(F.shape[1])
    Ft = np.moveaxis(fine(F, G), 2, 0)
    breaks = np.asarray(breaks)
    base = np.repeat(np.arange(PHASES) * (G // PHASES), len(x0))
    x = np.tile(x0, PHASES)
    alive = np.ones(x.size, bool)
    H = np.pi / nt

    def slope(j, x):
        x = np.clip(x, 0.0, 1.0)
        b = np.clip(np.searchsorted(breaks, x, side="right") - 1, 0, len(breaks) - 2)
        s = (2 * x - breaks[b] - breaks[b + 1]) / (breaks[b + 1] - breaks[b])
        return (x + sign * bary(s, t, w, Ft[(base + j) % G, b])) / omega

    for j in range(0, G, 2):
        k1 = slope(j, x)
        k2 = slope(j + 1, x + H / 2 * k1)
        k3 = slope(j + 1, x + H / 2 * k2)
        k4 = slope(j + 2, x + H * k3)
        x = x + H / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        alive &= x > 0
        x = np.clip(x, 0.0, 1.0)
    return np.where(alive, x, 0.0).reshape(PHASES, len(x0))


def measure(breaks, F, omega, kappa, nt=NT, sign=-1.0):
    P = rays(breaks, F, omega, X0, nt, sign)
    with np.errstate(divide="ignore"):
        drop = np.log(X0 * (1 - P) / ((1 - X0) * P))
    end = np.pi * kappa / omega
    ph, i = np.unravel_index(drop.argmin(), drop.shape)
    low = P[:, X0 <= 0.999] / X0[X0 <= 0.999]
    r = np.unravel_index(low.argmax(), low.shape)
    alive = X0[P[0] > 0]
    return dict(P=P, drop=min(drop[ph, i], end), drop_x0=X0[i] if drop[ph, i] < end else 1.0,
                drop09=drop[:, X0 <= 0.9].min(), ratio=low[r], ratio_x0=X0[r[1]], x_fall=alive[0] if alive.size else 1.0,
                slope=np.exp(end))


def planted():
    """c = x - omega v(x) g(theta), v = k (x - x1)(1 - x), g = 1 + 0.3 cos 2 theta: y = (x - x1)/(1 - x) grows by exp(k (1 - x1) pi)
    over a period from any phase, and x = x1 is a closed ray when x1 < 1"""
    M, n, omega, k, bad = 32, 24, 2.0, 0.6, 0
    nodes = [0, 0.1, 0.3, 0.5, 0.7, 0.9, 1]
    t = cheb(n)[0]
    g = 1 + 0.3 * np.cos(2 * np.pi * np.arange(M) / M)
    kf = k * (1.01 if kw.get("mutate") == "k" else 1.0)
    for x1, closed in ((0.5, True), (1.2, False)):
        x = np.array([points(a, b, t) for a, b in zip(nodes, nodes[1:])])
        F = x[:, :, None] - omega * (kf * (x - x1) * (1 - x))[:, :, None] * g
        r = measure(nodes, F, omega, -omega * k * (1 - x1), sign=1.0 if kw.get("mutate") == "sign" else -1.0)
        y = (X0 - x1) / (1 - X0) * np.exp(k * (1 - x1) * np.pi)
        inside = y >= -x1 if x1 < 1 else y <= -x1
        exact = np.where(inside, (x1 + y) / (1 + np.where(inside, y, 0)), 0.0)
        err = np.abs(r["P"] - exact).max()
        near = abs((1 - r["P"][0, -1]) / (1 - X0[-1]) / r["slope"] - 1)
        ok = err < 1e-8 and near < SLOPE_BAR and (r["drop"] <= 0) == closed
        print(f"x1 {x1}: {'one closed ray' if closed else 'no closed ray'}; drop {r['drop']:.4f} at x0 {r['drop_x0']:.4f}; "
              f"max |P1 - exact| {err:.1e}; next to the horizon {near:.1e} off the limit: {'PASS' if ok else 'FAIL'}")
        bad += not ok
    return 1 if bad else 0


class State:
    def __init__(self, path):
        sys.argv = ["tilt_span.py", "none", "--threads=1"]
        import tilt_span
        from form_s import s_to_a
        from octo_corrector import load_o
        self.t = tilt_span
        z8, m = load_o(path)
        self.D_str = m.get("D_str") or str(m["D"])
        M, nodes = int(m["M"]), [float(v) for v in m["nodes"]]
        self.converted = m.get("form") == "S"
        if self.converted:
            z = s_to_a(np.asarray(z8[0], float) + np.asarray(z8[1], float), float(self.D_str), M, len(nodes), nodes)
            zh, zl = z, np.zeros_like(z)
            meta = dict(kt=36, kc=int(m["kc"]), ks=int(m["ks"]))
        else:
            zh, zl, meta = np.array(z8[0], float), np.array(z8[1], float), dict(m)
        meta.update(D=float(self.D_str), D_str=self.D_str, M=M, nodes=nodes)
        self.zh, self.zl, self.meta, self.M, self.nodes = zh, zl, meta, M, nodes
        self.valley = meta.get("valley", [0, 0]) if "h" in meta else [0, 0]
        s = self.solver = self.make(meta)
        segs = meta.get("segs") or s.plan(zh, zl, tilt_span.TS, tilt_span.HM)
        self.step = [float(np.abs(np.diff(g)).min()) for g in segs]
        self.omega = 2 * np.pi / (zh[-1] + zl[-1])
        a_h = zh[-1 - M:-1] + zl[-1 - M:-1]
        self.n1 = float(self.D_str) - 3.0
        self.kappa = 1 - self.n1 * np.mean(a_h * a_h - 1)

    def make(self, meta):
        meta = {k: v for k, v in meta.items() if k != "segs"}
        return self.t.solver(meta)

    def table(self, n=24, keep=None):
        """(breaks, c[segment, point, angle]) on the physical x, from the nodes in keep"""
        from hpkernel.driver import renode
        M, t = self.M, cheb(n)[0]
        w = cheb(n)[1]
        keep = list(range(len(self.nodes))) if keep is None else keep
        nodes = [self.nodes[i] for i in keep]
        blocks = lambda z: np.concatenate([z[:2 * M]] + [z[2 * M + 4 * M * i:2 * M + 4 * M * (i + 1)] for i in keep]     # noqa: E731
                                          + [z[2 * M + 4 * M * len(self.nodes):]])
        zh, zl = blocks(self.zh), blocks(self.zl)
        s = self.solver if len(keep) == len(self.nodes) else self.make(dict(self.meta, nodes=nodes))
        breaks = [0.0] + nodes + ([XM] if nodes[-1] < XM else []) + [1.0]
        F = []
        for i, (a, b) in enumerate(zip(breaks, breaks[1:])):
            x = points(a, b, t)
            step = min(self.step[keep[i - 1]:keep[i]]) if 0 < i < len(nodes) else 0.004
            out = i == len(nodes) and b < 1                          # the last node to XM, outward
            if i == 0 or (i >= len(nodes) and not out):             # the centre or the horizon series
                h, low = renode(s, zh, zl, nodes, [float(v) for v in x], M, beyond="horizon")
                c = (np.asarray(h) + np.asarray(low))[2 * M:2 * M + 4 * M * n].reshape(n, 4, M)[:, 3]
            else:
                c = self.walk(s, zh, zl, nodes, i - 1, x, min(self.step[-1], 0.004) if out else step)
            if not np.isfinite(c).all():
                raise SystemExit(f"the state cannot be read between {a:g} and {b:g}")
            b0, b1 = self.valley
            if b0 <= a and b <= b1 and b1 > b0:                      # chart lines x = xi + 16 q^2 (1-q)^2 h(theta)
                c = self.unchart(x, c, t, w, a, b)
            F.append(c)
        return breaks, np.array(F)

    def walk(self, s, zh, zl, nodes, i, x, step):
        """c at x above nodes[i], by Taylor steps from one point of x to the next (renode starts each at the node)"""
        M = self.M
        node = lambda z, k: z[2 * M + 4 * M * k:2 * M + 4 * M * (k + 1)]     # noqa: E731
        c = np.empty((len(x), M))
        at, sh, sl = nodes[i], node(zh, i), node(zl, i)
        for k in np.argsort(x):
            v = float(x[k])
            if v in nodes:                                          # a stored state, not integrated
                j = nodes.index(v)
                c[k] = node(zh, j)[3 * M:] + node(zl, j)[3 * M:]
                continue
            if v > at:
                xs = list(np.linspace(at, v, max(2, int(np.ceil((v - at) / step))) + 1))
                xs[-1] = v
                sh, sl = (np.asarray(u) for u in s.integrate(zh, zl, sh, sl, xs))
                at = v
            c[k] = np.asarray(sh)[3 * M:] + np.asarray(sl)[3 * M:]
        return c

    def unchart(self, x, c, t, w, a, b):
        b0, b1 = self.valley
        out = np.empty_like(c)
        for j, h in enumerate(self.meta["h"]):
            xi = x.copy()
            for _ in range(30):
                q = (xi - b0) / (b1 - b0)
                f = xi + 16 * q * q * (1 - q) ** 2 * h - x
                xi -= f / (1 + 32 * q * (1 - q) * (1 - 2 * q) * h / (b1 - b0))
            assert np.abs(f).max() < 1e-13 * b1
            xi = np.clip(xi, a, b)
            out[:, j] = bary((2 * xi - a - b) / (b - a), t, w, np.broadcast_to(c[:, j], (len(x), len(x))))
        return out

    def join(self):
        """the largest jump in c between a node and the reading from its neighbor or series"""
        from hpkernel.driver import renode
        M, nodes, s = self.M, self.nodes, self.solver
        node = lambda z, i: z[2 * M + 4 * M * i:2 * M + 4 * M * (i + 1)]     # noqa: E731
        c = lambda v: np.asarray(v)[-M:]                                     # noqa: E731
        stored = lambda i: (node(self.zh, i) + node(self.zl, i))[3 * M:]      # noqa: E731
        worst = 0.0
        for i in range(len(nodes) - 1):
            a, b = nodes[i], nodes[i + 1]
            xs = list(np.linspace(a, b, max(2, int(np.ceil((b - a) / self.step[i]))) + 1))
            xs[-1] = b
            h, low = s.integrate(self.zh, self.zl, node(self.zh, i), node(self.zl, i), xs)
            worst = max(worst, np.abs(c(h) + c(low) - stored(i + 1)).max())
        c_of = lambda h: h[2 * M + 3 * M:2 * M + 4 * M]                 # noqa: E731
        worst = max(worst, np.abs(c_of(renode(s, self.zh, self.zl, nodes, [nodes[0] * (1 - 1e-12)], M)[0]) - stored(0)).max())
        if nodes[-1] < XM:                                              # at XM, the Taylor steps against the horizon series
            h, low = renode(s, self.zh, self.zl, nodes, [XM], M, h=min(self.step[-1], 0.004), beyond="integrate")
            want, x = c_of(h + low), XM
        else:
            want, x = stored(len(nodes) - 1), nodes[-1] * (1 + 1e-12)
        return max(worst, np.abs(c_of(renode(s, self.zh, self.zl, nodes, [x], M)[0]) - want).max())


def state():
    src, out = os.path.abspath(args[1]), os.path.abspath(kw["csv"])
    mutate = kw.get("mutate")
    S = State(src)
    M = S.M
    if mutate == "node":
        i = len(S.nodes) // 2
        S.zh = S.zh.copy()
        S.zh[2 * M + 4 * M * i + 3 * M:2 * M + 4 * M * (i + 1)] *= 1 + 1e-3
    join = S.join()
    breaks, F = S.table()
    one = np.abs(F[-1, -1] - 1).max()
    t, w = cheb(F.shape[1])
    d1 = w[:-1] / w[-1] / (1 - t[:-1])                              # the derivative at the last Chebyshev point
    cx = 2 / (breaks[-1] - breaks[-2]) * (np.append(d1, -d1.sum()) @ F[-1])
    kappa = S.kappa if mutate != "kappa" else 1 - (S.n1 + 2) / S.n1 * (1 - S.kappa)
    kdiff = abs(kappa - (1 - cx.mean()))
    r = measure(breaks, F, S.omega, kappa)
    num = (1 - r["P"][0, -1]) / (1 - X0[-1])
    want = r["slope"] if mutate != "slope" else r["slope"] ** 2
    srel = abs(num / want - 1)

    # good_lines.py's starts and ratio, at phase 0
    b0, b1 = S.valley
    lo, hi = S.nodes[0], S.nodes[-1]
    gx = (np.linspace(1.35 * lo, 0.8 * hi, 80) if b1 <= b0 else np.linspace(lo + 0.05 * (hi - lo), hi - 0.05 * (hi - lo), 60))
    gl = (rays(breaks, F, S.omega, gx, NT)[0] / gx).max()

    bars = join < (JOIN_S if S.converted else JOIN_A) and kdiff < KAPPA_BAR * (1 + abs(kappa)) and srel < SLOPE_BAR and one < ONE_BAR
    var, notes = [], []
    if bars and not mutate:
        K, ends = len(S.nodes), {0, len(S.nodes) - 1}
        ends |= {i for i, x in enumerate(S.nodes) if x in S.valley}
        for name, drop in (("odd", 1), ("even", 0)):
            keep = [i for i in range(K) if i in ends or i % 2 != drop]
            try:
                v = measure(*S.table(keep=keep), S.omega, kappa)
                var.append((v["drop"], v["drop09"], v["ratio"]))
            except SystemExit as e:
                notes.append(f"{name}: {e}")
        for v in (measure(*S.table(n=32), S.omega, kappa), measure(breaks, F, S.omega, kappa, nt=2 * NT)):
            var.append((v["drop"], v["drop09"], v["ratio"]))
    err = np.abs(np.array(var) - (r["drop"], r["drop09"], r["ratio"])).max(0) if var else (np.nan,) * 3

    print(f"{kw['name']} D {S.D_str} M {M}: least drop {r['drop']:.6f} at x0 {r['drop_x0']:.4f} (+- {err[0]:.1e}); over x0 <= 0.9 {r['drop09']:.6f} "
          f"(+- {err[1]:.1e}); kappa {kappa:.6f}; P1'(1) {r['slope']:.6f}; rays from x0 < {r['x_fall']:.3f} reach the center")
    print(f"  join {join:.1e}, |c(1) - 1| {one:.1e}, kappa against c_x {kdiff:.1e}, rays at 1e-4 against the limit {srel:.1e}; "
          f"max P1/x0 {r['ratio']:.6f} at x0 {r['ratio_x0']:.4f}; on good_lines.py's starts {gl:.4f}; {'PASS' if bars else 'FAIL'}")
    for n in notes:
        print(" ", n)
    if not bars or mutate:
        return 0 if bars else 1
    row = dict(solution=kw["name"], D=S.D_str, M=M, state=kw["src"], omega=f"{S.omega:.12f}", kappa=f"{kappa:.10f}",
               slope_h=f"{r['slope']:.10f}", drop=f"{r['drop']:.10f}", drop_err=f"{err[0]:.1e}", drop_x0=f"{r['drop_x0']:.6f}",
               drop09=f"{r['drop09']:.10f}", drop09_err=f"{err[1]:.1e}", ratio=f"{r['ratio']:.10f}", ratio_err=f"{err[2]:.1e}",
               ratio_x0=f"{r['ratio_x0']:.6f}", ratio_gl=f"{gl:.6f}", x_fall=f"{r['x_fall']:.4f}", join=f"{join:.1e}",
               kappa_diff=f"{kdiff:.1e}", slope_rel=f"{srel:.1e}", readings=len(var))
    write(out, row)
    return 0


def write(out, row):
    new = not os.path.exists(out)
    with open(out, "a", newline="") as f:
        wr = csv.DictWriter(f, row, lineterminator="\n")
        if new:
            wr.writeheader()
        wr.writerow(row)


def table():
    here = os.path.dirname(os.path.abspath(__file__))
    out, bad = os.path.join(here, "data", "ingoing_ray.csv"), 0
    done = {}
    for name in kw.get("reuse", "").split(","):               # rows of an earlier run, not recomputed
        if name:
            with open(name, newline="") as f:
                done.update({r["state"]: r for r in csv.DictReader(f)})
    if os.path.exists(out):
        os.remove(out)
    for name, paths in list(STATES.items()) + list(LEVELS.items()):
        for path in paths:
            if path in done:
                write(out, done[path])
                continue
            r = subprocess.run([sys.executable, os.path.abspath(__file__), "state", os.path.join(args[1], path),
                                f"--name={name}", f"--src={path}", f"--csv={out}"])
            print(f"exit {r.returncode} {path}", flush=True)
            bad += r.returncode != 0
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(dict(planted=planted, state=state, table=table)[args[0]]())
