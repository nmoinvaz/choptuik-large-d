#!/usr/bin/env python3
"""Light rings (closed rays of the half-echo map) of stored states, on an inner region 0 <= x <= X, at real and complex x.

    ring_map.py sample STATE.npz ... --out=DIR [--Nq=200] [--X=0.3] [--lo=0] [--refine=20]
    ring_map.py window SAMPLE.npz ... --lo=L --X=X --out=DIR [--Nq=160]   a sample on 0 <= x <= X taken again on a window, at
                                                             real x; also for the states of light_rays_higher.py (c = 1)
    ring_map.py interp BG.npz ... --D=D1,D2 --out=DIR   samples at other D: the polynomial in D through the given ones
    ring_map.py scan BG.npz ... [--csv=CSV] [--steps=200] [--harm=K] [--tau0=phase]
    ring_map.py ring BG.npz ... --guess=x,y [--csv=CSV] [--steps=200,400] [--harm=K] [--terms=K] [--tau0=phase]
    ring_map.py follow BG.npz ... --guess=x,y [...]     as ring, in the order given: each starts where the last two in D point
    ring_map.py bridge A.npz B.npz --guess=x,y [...]    the ring of A carried to B through mixtures of the two samples (same
                                                         window), in adaptive steps; only the ring of B is written
    ring_map.py rates RINGS.csv ... --waves=CSV,... --csv=CSV   solved wave rates against (D-2)/2 - (L Im(angle) + |Im w|/2)/T,
                                                               L = l + (D-3)/2, 2 cos w = trace, T = Delta/2
    ring_map.py complex --raw=CLONE --rt=DIR --out=DIR   ring_map_complex.csv and ring_map_merge.csv: the ring at complex x
                                                          above the merger in both gauges, and the real pair just below it.
                                                          --rt holds the .rts states of solution 1
    ring_map.py low --raw=CLONE --extra=DIR --out=DIR   ring_map_low.csv: both real rings from D 3.2 down, two samplings each

BG is a sample of `sample` (or of light_rays.py / light_rays_higher.py, X = 1).  --lo samples the window lo <= x <= X
in plain x: at complex x a fit from the center converges slowly, a window around the path fast.  --terms cuts its series. x = r/(-t), y = x pi as in light_rays.py;
guesses may be complex (0.09-0.008j,-0.89+0.02j). tau0 is in half echoes."""
import csv, os, subprocess, sys, tempfile, time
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
def sample(state, Nq, X, refine, lo=0.0):
    """p, m, a, c of a stored state at Chebyshev-Lobatto q on [0, 1]; also the largest jump at a shooting node.
    lo = 0: x = X sqrt(q), for functions even in x.  lo > 0: x = lo + (X - lo) q, a window away from the center."""
    for p in ("..", os.path.join("..", "inner_conv")):
        sys.path.insert(0, os.path.join(HERE, p))
    import dss_colloc
    from dss import DSSMulti
    zh, meta = dss_colloc.load_state(state); nodes0 = list(meta["nodes"])
    sm = DSSMulti(nodes=nodes0, u0=1 - nodes0[-1], n=meta["D"] - 2, N=2 * meta["M"], Kc=meta["kc"], Ks=meta["ks"], x0=nodes0[0], log_steps=400)
    p1, c0, states, mS, aS, om = sm.unpack_ms(zh[None, :]); nodes = sm.nodes
    q = (1 - np.cos(np.pi * np.arange(Nq + 1) / Nq)) / 2; xs = lo + (X - lo) * q if lo else X * np.sqrt(q)
    assert X <= nodes[-1], "X above the last shooting node"
    Pc, Mc, Ac, Cc = sm.centre_series(p1, c0, om)
    out = np.zeros((5, Nq + 1, sm.N), ); join = 0.0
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
    nq, X, refine, lo = int(KW.get("Nq", 200)), float(KW.get("X", 0.3)), int(KW.get("refine", 20)), float(KW.get("lo", 0))
    os.makedirs(KW["out"], exist_ok=True)
    for f in ARGS[1:]:
        t = time.time(); F, om, n, join = sample(f, nq, X, refine, lo)
        o = os.path.join(KW["out"], f"{os.path.basename(f)[:-4]}_X{X:g}_nq{nq}_r{refine}{f'_lo{lo:g}' if lo else ''}.npz")
        np.savez(o, F=F, om=om, n=n, X=X, join=join, lo=lo)
        print(f"{o}: join {join:.1e}, {time.time() - t:.0f} s", flush=True)


def cmd_window():
    os.makedirs(KW["out"], exist_ok=True); lo, X, nq = float(KW["lo"]), float(KW["X"]), int(KW.get("Nq", 160))
    for f in ARGS[1:]:
        z = np.load(f); F = z["F"]; top = float(z["X"]) if "X" in z.files else 1.0
        q = (1 - np.cos(np.pi * np.arange(F.shape[1]) / (F.shape[1] - 1))) / 2
        new = (1 - np.cos(np.pi * np.arange(nq + 1) / nq)) / 2; x = lo + (X - lo) * new
        V = C.chebvander(1 - 2 * q, len(q) - 1); W = C.chebvander(1 - 2 * (x / top) ** 2, len(q) - 1)
        G = np.stack([W @ np.linalg.solve(V, v) for v in F])
        o = os.path.join(KW["out"], f"{os.path.basename(f)[:-4]}_lo{lo:g}_X{X:g}.npz")
        np.savez(o, F=G, om=z["om"], n=z["n"], X=X, lo=lo, join=z["join"] if "join" in z.files else 0.0, rt="gauge" in z.files and str(z["gauge"]) == "rt")
        print(o)


def resample(f, N):
    """periodic samples along the last axis, on N points"""
    k = min(f.shape[-1], N) // 2; F = np.fft.rfft(f, axis=-1)[..., :k] / f.shape[-1]
    return np.fft.irfft(F, n=N, axis=-1) * N


def interpolate(files, D):
    """the sample at D: a, c and the period as polynomials in D through the samples given, at fixed x and tau"""
    zs = [np.load(f) for f in files]; z0 = zs[0]
    assert all(float(z["X"]) == float(z0["X"]) and float(z["lo"]) == float(z0["lo"]) and z["F"].shape[1] == z0["F"].shape[1] for z in zs), "different windows"
    Ds = [float(z["n"]) + 2 for z in zs]; N = min(z["F"].shape[2] for z in zs)
    wt = [np.prod([(D - e) / (d - e) for e in Ds if e != d]) for d in Ds]
    F = sum(w * resample(z["F"], N) for w, z in zip(wt, zs)); period = sum(w * 2 * np.pi / float(z["om"]) for w, z in zip(wt, zs))
    return dict(F=F, om=2 * np.pi / period, n=D - 2, X=float(z0["X"]), lo=float(z0["lo"]), join=max(float(z["join"]) for z in zs), rt=any("rt" in z.files and bool(z["rt"]) for z in zs))


def cmd_interp():
    os.makedirs(KW["out"], exist_ok=True)
    for D in (float(v) for v in KW["D"].split(",")):
        o = os.path.join(KW["out"], f"interp_D{D:.5f}_of{len(ARGS) - 1}.npz"); np.savez(o, **interpolate(ARGS[1:], D)); print(o)


def periods():
    """D -> echo period Delta of solution 1"""
    with open(os.path.join(HERE, "..", "..", "hp", "data", "solutions_all_D.csv")) as f:
        rows = [(float(r["D"]), float(r["Delta"])) for r in csv.DictReader(f) if r["solution"] == "1" and r["best"] == "1"]
    return np.array(sorted(rows)).T


def near(Ds, values, D):
    """the cubic through the four values nearest D"""
    i = np.argsort(np.abs(Ds - D))[:4]
    return sum(values[j] * np.prod([(D - Ds[k]) / (Ds[j] - Ds[k]) for k in i if k != j]) for j in i)


def cmd_rates():
    rings = {}
    for f in ARGS[1:]:
        with open(f) as h:
            for r in csv.DictReader(h):
                c = lambda k: complex(float(r[k + "_re"]), float(r[k + "_im"]))
                rings[float(r["D"])] = (c("turns"), c("trace"))
    Ds = np.array(sorted(rings)); turns, trace = (np.array([rings[d][i] for d in Ds]) for i in (0, 1))
    pD, pT = periods(); out = []
    for f in KW["waves"].split(","):
        with open(f) as h:
            for r in csv.DictReader(h):
                l, D, solved = int(r["l"]), float(r["D"]), float(r["re"])
                if not Ds.min() - 1e-9 <= D <= Ds.max() + 1e-9 or r.get("ok", "yes") != "yes" or r.get("rank", "1") != "1" or r.get("converged", "1") != "1":
                    continue
                T = near(pD, pT, D) / 2; a, tr = near(Ds, turns, D), near(Ds, trace, D); w = np.arccos(tr / 2 + 0j); L = l + (D - 3) / 2
                ring = (D - 2) / 2 - (L * 2 * np.pi * abs(a.imag) + abs(w.imag) / 2) / T
                out.append(dict(D=f"{D:.6f}", l=l, solved=f"{solved:.6f}", ring=f"{ring.real:.6f}", ring_minus_solved=f"{ring.real - solved:.6f}", L_times_it=f"{L * (ring.real - solved):.4f}", waves=os.path.basename(f)))
    out.sort(key=lambda r: (float(r["D"]), r["l"]))
    with open(KW["csv"], "w", newline="") as h:
        w = csv.DictWriter(h, list(out[0]), lineterminator="\n"); w.writeheader(); w.writerows(out)
    for r in out:
        print(*r.values())


# ---------------------------------------------------------------------------------------------- the background
class Bg(lr.State):
    """lr.State on a sampled range, also at complex x: q = (x/X)^2 on [0, X], or q = (x - lo)/(X - lo) on a window.  Chebyshev terms below `cut` of the largest are dropped"""
    XLO = 1e-4

    def __init__(s, path, harm=None, cut=1e-15, shift=0.0, terms=None):
        z = np.load(path); s.X = float(z["X"]) if "X" in z.files else 1.0
        super().__init__(path)
        s.lo = float(z["lo"]) if "lo" in z.files else 0.0
        s.rt = ("rt" in z.files and bool(z["rt"])) or ("gauge" in z.files and str(z["gauge"]) == "rt")          # c = 1 in place of the slicing equation
        if harm is not None:
            use = np.abs(s.kk) <= harm; s.Ck, s.kk, s.ww = s.Ck[:, :, use], s.kk[use], s.ww[use]
        s.cut, s.shift, s.terms, s.memo, s.name = cut, shift, terms, {}, os.path.basename(path)[:-4]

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
            cf = cf[:, :min(s.terms or last, max(8, last))]; d = lambda v: -2 * C.chebder(v)
            s.memo[key] = (cf[0], cf[1], d(cf[0]), d(d(cf[0])), d(cf[1]))
        return s.memo[key]

    def q(s, x):
        """q, dq/dx, d2q/dx2"""
        if s.lo:
            return (x - s.lo) / (s.X - s.lo), 1 / (s.X - s.lo), 0.0
        return (x / s.X) ** 2, 2 * x / s.X ** 2, 2 / s.X ** 2

    def eval(s, tau, x):
        x = np.asarray(x)
        if not np.iscomplexobj(x):
            x = np.clip(x.astype(float), s.lo or 0.5 * s.XLO, s.X)
        a_, c_, d1, d2, _ = s.cheb(tau); q, q1, q2 = s.q(x); u = 1 - 2 * q
        a, c, aq, aqq = (C.chebval(u, v) for v in (a_, c_, d1, d2))
        ax = aq * q1; axx = aqq * q1 ** 2 + aq * q2
        k = 0 if s.rt else s.n - 1; cx = c * k * (a ** 2 - 1) / x
        cxx = cx * k * (a ** 2 - 1) / x + c * k * (2 * a * ax / x - (a ** 2 - 1) / x ** 2)
        return a, ax, axx, a * c, ax * c + a * cx, axx * c + 2 * ax * cx + a * cxx

    def miss(s, tau, x):
        """relative miss of the interpolant's x c_x against (n - 1) c (a^2 - 1); nan where c = 1"""
        if s.rt:
            return np.full(np.shape(x), np.nan)
        a_, c_, _, _, cq_ = s.cheb(tau); q, q1, _ = s.q(x); u = 1 - 2 * q
        a, c, cq = (C.chebval(u, v) for v in (a_, c_, cq_))
        rhs = (s.n - 1) * c * (a ** 2 - 1)
        return np.abs(x * cq * q1 - rhs) / np.abs(rhs)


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
          "trace_re", "trace_im", "det_minus_1", "residual", "slope_miss_path", "x_path_min", "x_path_max", "radial_terms", "window_lo", "gauge"]


def row(bg, nsteps, tau0, r):
    nq = np.load(os.path.join(bg.dir, bg.name + ".npz"))["F"].shape[1] - 1
    f = lambda v: f"{v:.10g}"
    return [bg.name, f"{bg.n + 2:g}", nq, f"{bg.X:g}", int(bg.kk.max()), nsteps, f"{tau0:g}", f(r["x"].real), f(r["x"].imag), f(r["y"].real),
            f(r["y"].imag), f(abs(r["turns"].real)), f(r["turns"].imag), f(r["trace"].real), f(r["trace"].imag), f"{abs(r['det'] - 1):.1e}",
            f"{r['residual']:.1e}", f"{r['miss']:.1e}", f(r["xmin"]), f(r["xmax"]), bg.terms or "", f"{bg.lo:g}" if bg.lo else "0", "rt" if bg.rt else "polar"]


def write(rows):
    if "csv" in KW and rows:
        new = not os.path.exists(KW["csv"])
        with open(KW["csv"], "a", newline="") as h:
            w = csv.writer(h, lineterminator="\n")
            if new:
                w.writerow(FIELDS)
            w.writerows(rows)


def load(path):
    bg = Bg(path, harm=int(KW["harm"]) if "harm" in KW else None, terms=int(KW["terms"]) if "terms" in KW else None)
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


def cmd_bridge():
    bridge(ARGS[1], ARGS[2], np.array([complex(v) for v in KW["guess"].split(",")]), int(KW.get("steps", 200)), float(KW.get("tau0", 0)))


def bridge(A, B, z, n, tau0):
    za, zb = np.load(A), np.load(B)
    N = min(za["F"].shape[2], zb["F"].shape[2]); FA, FB = resample(za["F"], N), resample(zb["F"], N)
    PA, PB = 2 * np.pi / float(za["om"]), 2 * np.pi / float(zb["om"])
    assert float(za["X"]) == float(zb["X"]) and float(za["lo"]) == float(zb["lo"]) and FA.shape == FB.shape, "different windows"
    with tempfile.TemporaryDirectory() as tmp:
        def mixed(l):
            o = os.path.join(tmp, "mixed.npz")
            np.savez(o, F=(1 - l) * FA + l * FB, om=2 * np.pi / ((1 - l) * PA + l * PB), n=(1 - l) * float(za["n"]) + l * float(zb["n"]),
                     X=float(za["X"]), lo=float(za["lo"]), join=0.0, rt="rt" in za.files and bool(za["rt"]))
            return load(o)
        l, dl, done = 0.0, 0.1, []
        while l < 1:
            m = min(1.0, l + dl) if done else 0.0
            guess = z if len(done) < 2 else done[-1][1] + (done[-1][1] - done[-2][1]) * (m - done[-1][0]) / (done[-1][0] - done[-2][0])
            bg = mixed(m)
            r = newton(bg, guess, tau0 * bg.Delta / 2, n, it=15)
            if r is None or (done and (abs(r["x"] - guess[0]) > 0.01 or abs(r["y"] - guess[1]) > 0.1)):          # a jump to another ring
                dl /= 2
                assert done and dl > 1e-3, f"lost at lambda {l:.4f}"
                continue
            z = np.array([r["x"], r["y"]]); l = m; done.append((l, z)); dl = min(0.2, dl * 1.5)
            print(f"lambda {l:.4f} x {r['x']:.6f} y {r['y']:.6f} turns {r['turns']:.5f} trace {r['trace']:.4f}", flush=True)
    bg = load(B); r = newton(bg, z, tau0 * bg.Delta / 2, n); assert r is not None, "no ring at B"
    show(bg, n, tau0, r); write([row(bg, n, tau0, r)])


POLAR = (3.45, 3.475, 3.5, 3.55)          # lift1231 states; other D up to 3.55 are cubics through these four
BELOW = (3.45, 3.455, 3.46, 3.462, 3.4625)          # the real pair up to the merger
DOWN = (3.475, 3.47, 3.466, 3.464, 3.4635, 3.4632, 3.4629)
UP = (3.475, 3.48, 3.49, 3.5, 3.51, 3.52, 3.525, 3.53, 3.54, 3.55)
REAL_START = ([0.079500349, -0.85820153], [0.094770337, -0.90297764])          # D 3.45
CX_START = [0.090897 - 0.007864j, -0.888621 + 0.023958j]          # D 3.475
RT = [("rt1_D3.5_M48", (45, 30)), ("rt1_D3.5_M64", (45, 30)), ("D3.525", (45, 30)), ("D3.625", (45, 30)), ("rt1_D3.7_M48", (45, 30)),
      ("rt1_D3.7_M64", (45, 30)), ("D3.725", (45, 30)), ("D3.825", (45, 30)), ("D3.85", (45, 30)), ("D3.9", (45, 30)),
      ("s4", (30, 24)), ("s4_64", (30, 24))]
RT_START = [0.373379 - 0.047852j, -0.858465 + 0.320318j]          # D 3.5
RT_FAR = [("s4_64", "s6", (20, 16)), ("s4_64", "s6_64", (20, 16)), ("s6", "s10", (20, 16))]          # D 6 and 10, bridged


def cmd_complex():
    out = KW["out"]; os.makedirs(out, exist_ok=True); csvs = {k: os.path.join(HERE, f"ring_map_{k}.csv") for k in ("complex", "merge")}
    assert not any(os.path.exists(v) for v in csvs.values()), f"{list(csvs.values())} exist"

    def run(*a):
        subprocess.run([sys.executable, *a], check=True, stdout=subprocess.DEVNULL)

    def polar(D, M):
        name = lambda d: os.path.join(out, f"lift1231_D{d:.4f}_M{M}_X0.18_nq160_r20_lo0.02.npz")
        for d in POLAR:
            if not os.path.exists(name(d)):
                F, om, n, join = sample(os.path.join(KW["raw"], "I1231-macm3", "states", f"lift1231_D{d:.4f}_M{M}.npz"), 160, 0.18, 20, 0.02)
                np.savez(name(d), F=F, om=om, n=n, X=0.18, join=join, lo=0.02)
        if D in POLAR:
            return name(D)
        o = os.path.join(out, f"interp_D{D:.5f}_M{M}.npz")
        if not os.path.exists(o):
            np.savez(o, **interpolate([name(d) for d in POLAR], D))
        return o

    def rt(name):
        o = os.path.join(out, f"{name}_nq200_lo0.1_X0.8.npz")
        if not os.path.exists(o):
            run(os.path.join(HERE, "light_rays_higher.py"), "sample", os.path.join(KW["rt"], name + ".rts"), f"--out={out}", "--Nq=200")
            run(os.path.abspath(__file__), "window", os.path.join(out, name + "_nq200.npz"), "--lo=0.1", "--X=0.8", f"--out={out}")
        return o

    def solve(path, z, csv_name, terms, steps=200, tau0=0.0):
        KW["terms"], KW["csv"] = str(terms), csvs[csv_name]
        bg = load(path); r = newton(bg, z, tau0 * bg.Delta / 2, steps)
        assert r is not None, f"{bg.name}: no ring from {z}"
        show(bg, steps, tau0, r); write([row(bg, steps, tau0, r)])
        return np.array([r["x"], r["y"]])

    def chain(Ds, z, csv_name, M, terms):
        done = []
        for D in Ds:
            if len(done) > 1:
                (D1, z1), (D2, z2) = done[-2:]; z = z2 + (z2 - z1) * (D - D2) / (D2 - D1)
            z = solve(polar(D, M), z, csv_name, terms, 400); done.append((D, z))
        return dict(done)

    for M, terms in ((192, 90), (192, 60), (256, 90)):
        for start in REAL_START:
            chain(BELOW, np.array(start), "merge", M, terms)
        chain(DOWN, np.array(CX_START), "complex", M, terms)
        at = chain(UP, np.array(CX_START), "complex", M, terms)
    KW["terms"] = "90"; path = []; half(load(polar(3.5, 192)), at[3.5], 0.0, 400, path)
    solve(polar(3.5, 192), np.array(path[200][1:]), "complex", 90, 400, tau0=0.5)          # path[200] is the ring a quarter echo on
    z = np.array(RT_START); done = []
    for name, cuts in RT:
        D = float(np.load(rt(name))["n"]) + 2
        if len(done) > 1:
            (D1, z1), (D2, z2) = done[-2:]; z = z2 + (z2 - z1) * (D - D2) / (D2 - D1)
        z = solve(rt(name), z, "complex", cuts[0])
        for t in cuts[1:]:
            solve(rt(name), z, "complex", t)
        if not done or D != done[-1][0]:
            done.append((D, z))
    at = {"s4_64": z}
    for a, b, cuts in RT_FAR:
        o = os.path.join(out, f"bridge_{b}.csv"); assert not os.path.exists(o), f"{o} exists"
        KW["terms"], KW["csv"] = str(cuts[0]), o
        bridge(rt(a), rt(b), at[a], 200, 0.0)
        with open(o) as h:
            r = list(csv.DictReader(h))[-1]
        at[b] = np.array([complex(float(r["x_re"]), float(r["x_im"])), complex(float(r["y_re"]), float(r["y_im"]))])
        for t in cuts:
            solve(rt(b), at[b], "complex", t)


# states of the two real rings below D 3.2: (D, where, file); "tree" is this repository, "raw" a clone of choptuik-large-d-raw, "extra" the raw folder of these runs
LOW = [(3.2, "tree", "lowDhm_x0.000625-0.9_D3.2000_M192"), (3.2, "tree", "lowDhm_x0.000625-0.9_D3.2000_M160"),
       (3.175, "tree", "lowDhm_x0.000625-0.9_D3.1750_M192"), (3.15, "tree", "lowDhm_x0.000625-0.95_D3.1500_M256"),
       (3.125, "tree", "lowDhm_x0.000625-0.95_D3.1250_M256"), (3.1125, "raw", "I1231-macm3/states/lift1231_D3.1125_M320"),
       (3.1125, "raw", "I1231-macm3/states/lift1231_D3.1125_M384"), (3.1, "extra", "lift1231_D3.1000_M384"),
       (3.0475, "raw", "I1231-macm3/states/lift1231_D3.0475_M512"), (3.045, "raw", "T82-win/states/lowDhm_x0.000157-0.975_D3.0450_M384"),
       (3.0438, "raw", "T105-win2/states/lowDhm_x0.000157-0.975_D3.0438_M384")]
START = {"steady": [0.029721845, -1.1773018], "unsteady": [0.065789385, -0.77715951]}          # D 3.2, lowDhm M 192
START_AT = {(3.0475, "unsteady"): [0.029575288, -0.5868075]}          # too far from D 3.1 to extrapolate to


def cmd_low():
    where = {"tree": os.path.join(HERE, "..", "..", "hp", "data", "lowD_states"), "raw": KW["raw"], "extra": KW["extra"]}
    out = KW["out"]; os.makedirs(out, exist_ok=True)
    KW.setdefault("csv", os.path.join(HERE, "ring_map_low.csv"))
    assert not os.path.exists(KW["csv"]), f"{KW['csv']} exists"
    done = {k: {} for k in START}
    for D, root, name in LOW:
        for X, nq, steps in ((0.1, 300, (400,)), (0.08, 400, (400, 800))) if D > 3.06 else ((0.05, 300, (400,)), (0.07, 400, (400, 800))):
            refine = 20 if D > 3.06 else 60          # 20 is too coarse at D 3.0475 away from the center
            path = os.path.join(out, f"{os.path.basename(name)}_X{X:g}_nq{nq}_r{refine}.npz")
            if not os.path.exists(path):
                F, om, n, join = sample(os.path.join(where[root], name + ".npz"), nq, X, refine)
                np.savez(path, F=F, om=om, n=n, X=X, join=join)
            bg = load(path); assert abs(bg.n + 2 - D) < 1e-9
            for kind, start in START.items():
                prior = [(np.log(d - 3), z) for d, z in done[kind].items() if d != D][-2:]
                z = np.array(START_AT.get((D, kind), start))
                if (D, kind) in START_AT:
                    pass
                elif D in done[kind]:
                    z = done[kind][D]
                elif len(prior) == 2:
                    z = prior[1][1] + (prior[1][1] - prior[0][1]) * (np.log(D - 3) - prior[1][0]) / (prior[1][0] - prior[0][0])
                elif prior:
                    z = prior[0][1]
                rows = []
                for n in steps:
                    r = newton(bg, z, 0.0, n)
                    assert r is not None, f"{bg.name} {kind}: no convergence from {z}"
                    assert r["xmax"] < 0.999 * X, f"{bg.name} {kind}: the ray leaves the sample"
                    z = np.array([r["x"], r["y"]]); show(bg, n, 0.0, r); rows.append(row(bg, n, 0.0, r))
                write(rows); done[kind][D] = z


if __name__ == "__main__":
    {"sample": cmd_sample, "interp": cmd_interp, "window": cmd_window, "rates": cmd_rates, "scan": cmd_scan, "ring": cmd_ring, "follow": cmd_follow, "complex": cmd_complex, "bridge": cmd_bridge, "low": cmd_low}[ARGS[0]]()
