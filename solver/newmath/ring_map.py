#!/usr/bin/env python3
"""Light rings (closed rays of the half-echo map) of stored states, on an inner region 0 <= x <= X, at real and complex x.

    ring_map.py sample STATE.npz ... --out=DIR [--Nq=200] [--X=0.3] [--refine=2]
    ring_map.py scan BG.npz ... [--csv=CSV] [--steps=200] [--harm=K] [--tau0=phase]
    ring_map.py ring BG.npz ... --guess=x,y [--csv=CSV] [--steps=200,400] [--harm=K] [--tau0=phase]
    ring_map.py follow BG.npz ... --guess=x,y [...]     as ring, in the order given: each starts where the last two in D point

BG is a sample of `sample` (or of light_rays.py / light_rays_higher.py, X = 1). x = r/(-t), y = x pi as in light_rays.py;
guesses may be complex (0.09-0.008j,-0.89+0.02j). tau0 is in half echoes."""
import csv, os, sys, time
import numpy as np
from numpy.polynomial import chebyshev as C

HERE = os.path.dirname(os.path.abspath(__file__))
ARGS = [v for v in sys.argv[1:] if not v.startswith("--")]
KW = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[1:] if v.startswith("--"))
_keep, sys.argv = sys.argv, sys.argv[:1]          # light_rays.py reads sys.argv when imported
sys.path.insert(0, HERE)
import light_rays as lr
sys.argv = _keep


# ---------------------------------------------------------------------------------------------- the sample
def sample(state, Nq, X, refine):
    """p, m, a, c of a stored state at x_i = X sqrt(q_i), q Chebyshev-Lobatto on [0, 1]; also the largest jump at a shooting node"""
    for p in ("..", os.path.join("..", "inner_conv")):
        sys.path.insert(0, os.path.join(HERE, p))
    import dss_colloc
    from dss import DSSMulti
    zh, meta = dss_colloc.load_state(state); nodes0 = list(meta["nodes"])
    sm = DSSMulti(nodes=nodes0, u0=1 - nodes0[-1], n=meta["D"] - 2, N=2 * meta["M"], Kc=meta["kc"], Ks=meta["ks"], x0=nodes0[0], log_steps=400)
    p1, c0, states, mS, aS, om = sm.unpack_ms(zh[None, :]); nodes = sm.nodes
    q = (1 - np.cos(np.pi * np.arange(Nq + 1) / Nq)) / 2; xs = X * np.sqrt(q)
    assert X <= nodes[-1], "X above the last shooting node"
    Pc, Mc, Ac, Cc = sm.centre_series(p1, c0, om)
    out = np.zeros((5, Nq + 1, sm.N)); join = 0.0
    def step(s, xa, xb):          # the tau-derivative term is stiff as c - x gets small
        gap = max(float((s[3] - xa).min()), 1e-4)
        return sm.integrate(s, xa, xb, max(refine * sm.nseg(xa, xb, om), int(np.ceil((xb - xa) * 0.5 * sm.N * float(np.max(om)) / gap))), om)
    centre = [[v for v in S[:40]] for S in (Pc, Mc, Ac, Cc)]          # the higher terms overflow and add nothing below the first node
    k, s, at = -1, None, None
    for i, x in enumerate(xs):
        if x <= nodes[0]:
            v = np.stack([sm.eval_series(S, x) for S in centre])
        else:
            kk = max(j for j in range(len(nodes)) if nodes[j] <= x)
            if kk != k:
                if s is not None:          # march on to the next shooting node and compare with the state's own value there
                    join = float(np.maximum(join, np.abs(step(s, at, nodes[k + 1]) - states[k + 1])[2:].max()))
                k, s, at = kk, states[kk], nodes[kk]
            if x > at:
                s, at = step(s, at, x), x
            v = s
        out[:4, i] = v[:, 0]
    assert np.isfinite(out).all(), f"the integration blew up at x = {xs[~np.isfinite(out[:4]).all((0, 2))][:3]}: raise --refine"
    return out, float(om[0]), float(meta["D"]) - 2, join


def cmd_sample():
    nq, X, refine = int(KW.get("Nq", 200)), float(KW.get("X", 0.3)), int(KW.get("refine", 20))
    os.makedirs(KW["out"], exist_ok=True)
    for f in ARGS[1:]:
        t = time.time(); F, om, n, join = sample(f, nq, X, refine)
        o = os.path.join(KW["out"], f"{os.path.basename(f)[:-4]}_X{X:g}_nq{nq}_r{refine}.npz")
        np.savez(o, F=F, om=om, n=n, X=X, join=join)
        print(f"{o}: join {join:.1e}, {time.time() - t:.0f} s", flush=True)


# ---------------------------------------------------------------------------------------------- the background
class Bg(lr.State):
    """lr.State on 0 <= x <= X, q = (x/X)^2, also at complex x; Chebyshev terms below `cut` of the largest are dropped"""
    XLO = 1e-4

    def __init__(s, path, harm=None, cut=1e-15, xscale=1.0, shift=0.0):
        super().__init__(path)
        z = np.load(path); s.X = float(z["X"]) if "X" in z.files else 1.0
        if harm is not None:
            use = s.kk <= harm; s.Ck, s.kk, s.ww = s.Ck[:, :, use], s.kk[use], s.ww[use]
        s.cut, s.shift, s.memo, s.name = cut, shift, {}, os.path.basename(path)[:-4]
        s.X *= xscale

    def cheb(s, tau):
        key = complex(tau)
        if key not in s.memo:
            t = tau + s.shift * s.Delta / 2
            if np.iscomplexobj(t):                     # the analytic continuation in tau of the real Fourier series
                ph = np.exp(1j * s.om * s.kk * t)
                cf = 0.5 * (s.Ck @ (s.ww * ph) + np.conj(s.Ck) @ (s.ww / ph))
            else:
                cf = s.coef(t)
            big = np.abs(cf).max(0); last = int(np.nonzero(big > s.cut * big.max())[0].max()) + 1
            cf = cf[:, :max(8, last)]; d = lambda v: -2 * C.chebder(v)
            s.memo[key] = (cf[0], cf[1], d(cf[0]), d(d(cf[0])), d(cf[1]))
        return s.memo[key]

    def eval(s, tau, x):
        x = np.asarray(x)
        if not np.iscomplexobj(x):
            x = np.clip(x.astype(float), 0.5 * s.XLO, s.X)
        a_, c_, d1, d2, _ = s.cheb(tau); X2 = s.X ** 2; u = 1 - 2 * x ** 2 / X2
        a, c, aq, aqq = (C.chebval(u, v) for v in (a_, c_, d1, d2))
        ax = 2 * x * aq / X2; axx = 2 * aq / X2 + 4 * x ** 2 * aqq / X2 ** 2
        k = s.n - 1; cx = c * k * (a ** 2 - 1) / x
        cxx = cx * k * (a ** 2 - 1) / x + c * k * (2 * a * ax / x - (a ** 2 - 1) / x ** 2)
        return a, ax, axx, a * c, ax * c + a * cx, axx * c + 2 * ax * cx + a * cxx

    def miss(s, tau, x):
        """relative miss of the interpolant's x c_x against (n - 1) c (a^2 - 1)"""
        a_, c_, _, _, cq_ = s.cheb(tau); u = 1 - 2 * x ** 2 / s.X ** 2
        a, c, cq = (C.chebval(u, v) for v in (a_, c_, cq_))
        rhs = (s.n - 1) * c * (a ** 2 - 1)
        return np.abs(2 * x ** 2 / s.X ** 2 * cq - rhs) / np.abs(rhs)


def half(bg, z, tau0, nsteps, path=None):
    """the half-echo map from tau0: end point, derivative (2, 2), angle, the points (tau, x, y) on the way in `path`"""
    T = bg.Delta / 2; h = T / nsteps; z = np.array(z).reshape(2, 1); P = np.eye(2, dtype=z.dtype)[:, :, None]; ang = 0

    def f(t, z, P):
        X, Y, Ph, J = lr.field_y(bg, t, z[0], z[1])
        return np.stack([X, Y]), np.einsum("ijb,jkb->ikb", J, P), Ph[0]
    for k in range(nsteps):
        t = tau0 + k * h
        if path is not None:
            path.append((t, z[0, 0], z[1, 0]))
        a = f(t, z, P); b = f(t + h / 2, z + h / 2 * a[0], P + h / 2 * a[1])
        c = f(t + h / 2, z + h / 2 * b[0], P + h / 2 * b[1]); d = f(t + h, z + h * c[0], P + h * c[1])
        z = z + h / 6 * (a[0] + 2 * b[0] + 2 * c[0] + d[0]); P = P + h / 6 * (a[1] + 2 * b[1] + 2 * c[1] + d[1])
        ang = ang + h / 6 * (a[2] + 2 * b[2] + 2 * c[2] + d[2])
    return z[:, 0], P[:, :, 0], ang


def newton(bg, z, tau0, nsteps, it=60):
    """fixed point of the half-echo map from the guess z = (x, y); None when it does not converge"""
    z = np.array(z)
    for _ in range(it):
        e, P, _ = half(bg, z, tau0, nsteps)
        if not (np.isfinite(e).all() and np.isfinite(P).all()):
            return None
        dz = np.linalg.solve(P - np.eye(2), z - e)
        lam = min(1.0, 0.3 * abs(z[0]) / max(abs(dz[0]), 1e-300), max(0.05, 0.1 * abs(z[1])) / max(abs(dz[1]), 1e-300))
        z = z + lam * dz
        if abs(dz[0]) < 1e-11 * abs(z[0]) and abs(dz[1]) < 1e-11:
            break
    else:
        return None
    path = []
    e, P, ang = half(bg, z, tau0, nsteps, path)
    if not np.abs(e - z).max() < 1e-8:
        return None
    path = np.array(path)
    miss = max(float(bg.miss(float(t.real), x)) for t, x, _ in path[::max(1, nsteps // 20)])
    return dict(x=z[0], y=z[1], turns=ang / (2 * np.pi), trace=np.trace(P), det=np.linalg.det(P), residual=float(np.abs(e - z).max()),
                miss=miss, xmin=float(np.abs(path[:, 1]).min()), xmax=float(np.abs(path[:, 1]).max()))


FIELDS = ["state", "D", "nodes", "X", "harmonics", "steps", "tau0", "x_re", "x_im", "y_re", "y_im", "turns_re", "turns_im",
          "trace_re", "trace_im", "det_minus_1", "residual", "slope_miss_path", "x_path_min", "x_path_max"]


def row(bg, nsteps, tau0, r):
    nq = np.load(os.path.join(bg.dir, bg.name + ".npz"))["F"].shape[1] - 1
    f = lambda v: f"{v:.10g}"
    return [bg.name, f"{bg.n + 2:g}", nq, f"{bg.X:g}", int(bg.kk.max()), nsteps, f"{tau0:g}", f(r["x"].real), f(r["x"].imag), f(r["y"].real),
            f(r["y"].imag), f(abs(r["turns"].real)), f(r["turns"].imag), f(r["trace"].real), f(r["trace"].imag), f"{abs(r['det'] - 1):.1e}",
            f"{r['residual']:.1e}", f"{r['miss']:.1e}", f(r["xmin"]), f(r["xmax"])]


def write(rows):
    if "csv" in KW and rows:
        new = not os.path.exists(KW["csv"])
        with open(KW["csv"], "a", newline="") as h:
            w = csv.writer(h, lineterminator="\n")
            if new:
                w.writerow(FIELDS)
            w.writerows(rows)


def load(path):
    bg = Bg(path, harm=int(KW["harm"]) if "harm" in KW else None)
    bg.dir = os.path.dirname(os.path.abspath(path))
    return bg


def show(bg, n, tau0, r):
    c = lambda v: f"{v.real:.8g}" if abs(v.imag) < 1e-12 else f"{v.real:.8g}{v.imag:+.8g}j"
    print(f"{bg.name} steps {n} tau0 {tau0:g}: x {c(r['x'])} y {c(r['y'])} turns {c(r['turns'])} trace {c(r['trace'])} "
          f"det-1 {abs(r['det'] - 1):.0e} miss {r['miss']:.1e} x on path {r['xmin']:.4f} .. {r['xmax']:.4f}", flush=True)


def cmd_scan():
    for f in ARGS[1:]:
        bg = load(f); n = int(KW.get("steps", 200)); tau0 = float(KW.get("tau0", 0)); t = time.time()
        xg = np.geomspace(0.001, 0.5 * bg.X, int(KW.get("nx", 24))); sg = np.linspace(-0.96, 0.96, int(KW.get("ns", 21)))
        z, Phi, ang, nr = lr.newton_scan(bg, tau0 * bg.Delta / 2, bg.Delta / 2, xg, sg, nsteps=n, xlim=(bg.XLO, bg.X))
        found = []
        for j in np.argsort(nr):
            if nr[j] < 1e-9 and not any(abs(z[0, j] - w[0]) < 1e-5 and abs(z[1, j] - w[1]) < 1e-4 for w in found):
                found.append(z[:, j])
        rows = []
        for w in sorted(found, key=lambda v: v[0]):
            r = newton(bg, w, tau0 * bg.Delta / 2, n)
            if r is None:
                print(f"{bg.name}: scan point x {w[0]:.6f} not confirmed"); continue
            show(bg, n, tau0, r); rows.append(row(bg, n, tau0, r))
        print(f"{bg.name}: {len(rows)} closed rays from {len(nr)} starts, {time.time() - t:.0f} s", flush=True)
        write(rows)


def cmd_ring():
    guess = [complex(v) for v in KW["guess"].split(",")]
    if all(v.imag == 0 for v in guess):
        guess = [v.real for v in guess]
    for f in ARGS[1:]:
        bg = load(f); tau0 = float(KW.get("tau0", 0)); z = np.array(guess); rows = []
        for n in [int(v) for v in KW.get("steps", "200,400").split(",")]:
            r = newton(bg, z, tau0 * bg.Delta / 2, n)
            if r is None:
                print(f"{bg.name} steps {n}: no convergence", flush=True); break
            z = np.array([r["x"], r["y"]]); show(bg, n, tau0, r); rows.append(row(bg, n, tau0, r))
        write(rows)


def cmd_follow():
    guess = [complex(v) for v in KW["guess"].split(",")]
    if all(v.imag == 0 for v in guess):
        guess = [v.real for v in guess]
    tau0 = float(KW.get("tau0", 0)); done = []
    for f in ARGS[1:]:
        bg = load(f); D = bg.n + 2; z = np.array(guess)
        if len(done) > 1:
            (D1, z1), (D2, z2) = done[-2:]
            if D2 != D1:
                z = z2 + (z2 - z1) * (D - D2) / (D2 - D1)
        elif done:
            z = done[-1][1]
        rows = []
        for n in [int(v) for v in KW.get("steps", "200").split(",")]:
            r = newton(bg, z, tau0 * bg.Delta / 2, n)
            if r is None:
                print(f"{bg.name} steps {n}: no convergence from x {z[0]:.6g}", flush=True); break
            z = np.array([r["x"], r["y"]]); show(bg, n, tau0, r); rows.append(row(bg, n, tau0, r))
        write(rows)
        if rows:
            done.append((D, z))


if __name__ == "__main__":
    {"sample": cmd_sample, "scan": cmd_scan, "ring": cmd_ring, "follow": cmd_follow}[ARGS[0]]()
