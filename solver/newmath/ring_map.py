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
                                                               L = l + (D-3)/2, 2 cos w = trace, T = Delta/2, and the
                                                               turning speeds (L Re(angle) + Re(w)/2)/T.  In solver/newmath:
                                                               rates ring_map_complex.csv ring_map_beyond.csv --csv=ring_map_rates.csv --waves=
                                                               ring_waves_rates.csv,wave_lobes_rates.csv,wave_lobes_above.csv,
                                                               wave_second_rates.csv,ring_waves_cause_rates.csv
    ring_map.py complex --raw=CLONE --rt=DIR --out=DIR   ring_map_complex.csv and ring_map_merge.csv: the ring at complex x
                                                          above the merger in both gauges, and the real pair just below it.
                                                          --rt holds the .rts states of solution 1
    ring_map.py low --raw=CLONE --extra=DIR --out=DIR   ring_map_low.csv: both real rings from D 3.2 down, two samplings each
    ring_map.py above --rt=DIR --out=DIR               ring_map_above.csv: solutions 2 and 3 past their last real rings
    ring_map.py pairs SAMPLE.npz ... --solution=K --csv=ring_map_pairs.csv   every closed ray of the states of one solution
    ring_map.py shoot SAMPLE.npz ... --rays=x,y;x,y --solution=K --csv=ring_map_pairs.csv   very unstable rays, by multiple shooting
    ring_map.py lower --rt=DIR --out=DIR [--mutate=window]   ring_map_above_lower.csv: the pairs that end below the last one;
                                                       the mutation cuts the window into the rays and must exit 1
    ring_map.py pairs SAMPLE.npz ... --solution=K --xmin=0.005 --nx=56 --csv=ring_map_small.csv   the states just above D = 3
    ring_map.py smallnear SAMPLE.npz ... --solution=K --start=D0 --D=D1,... --out=DIR --csv=ring_map_small.csv   the same rays near where they meet
    ring_map.py small --csv=ring_map_small_ends.csv [--mutate=drop]   the extra pair close to the center: where it is found and where it ends
    ring_map.py merger --csv=ring_map_merger.csv [--mutate=pair]   D and turns where each pair of real rays meets
    ring_map.py map --csv=ring_map_whole.csv --branches=ring_map_branches.csv [--mutate=order]   one table of every pair
    ring_map.py beyond --raw=CLONE --out=DIR           ring_map_beyond.csv, ring_map_branch.csv, ring_map_point.csv: the ring
                                                       on the rational continuation and the nearest singular point
    ring_map.py bend --raw=CLONE --out=DIR             ring_map_bend.csv: the ring along time paths bent into complex tau
    ring_map.py sample STATE --out=DIR --Nq=240 --X=0.18 --lo=0.02      ring_map_nodes.csv, the complex ring of solution 1 on
    ring_map.py ring SAMPLE --guess=x,y --terms=90 --csv=ring_map_nodes.csv   240 nodes (states lift1231_D3.5000 and D3.5500, M 192;
                                                       D 3.55 also with --steps=400,800)
    ring_map.py slope --raw=CLONE --out=DIR            ring_map_slope.csv: the largest slope of the ray equations on the ring's path
    ring_map.py growth --raw=CLONE --out=DIR           ring_map_growth.csv: D where the ring's rate is zero, against the solved
    ring_map.py check --raw=CLONE --out=DIR --waves=wave_lobes_rates.csv [--mutate=phase|neighbor|real]

BG is a sample of `sample` (or of light_rays.py / light_rays_higher.py, X = 1).  --lo samples the window lo <= x <= X
in plain x: at complex x a fit from the center converges slowly, a window around the path fast.  --terms cuts its series. x = r/(-t), y = x pi as in light_rays.py;
guesses may be complex (0.09-0.008j,-0.89+0.02j). tau0 is in half echoes."""
import csv, os, subprocess, sys, tempfile, time
import numpy as np
import scipy.linalg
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
                per = 2 * np.pi / T; wrap = lambda u: abs(u - per * np.round(u / per))            # rates repeat modulo 2 pi i / T and come in conjugate pairs
                im = wrap((L * 2 * np.pi * a.real + w.real / 2) / T); im_solved = float(r["im_folded"])
                out.append(dict(D=f"{D:.6f}", l=l, solved=f"{solved:.6f}", ring=f"{ring.real:.6f}", ring_minus_solved=f"{ring.real - solved:.6f}", L_times_ring_minus_solved=f"{L * (ring.real - solved):.4f}",
                                im_solved=f"{im_solved:.6f}", im_ring=f"{im:.6f}", im_ring_minus_solved=f"{im - im_solved:.6f}", waves=os.path.basename(f)))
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


def half(bg, z, tau0, nsteps, path=None, bend=0.0):
    """the half-echo map from tau0: end point, derivative (2, 2), angle, the points (tau, x, y) on the way in `path`.  With bend the time path
    leaves the real axis, tau + i bend sin(pi (tau - tau0) / T), and returns at the end"""
    T = bg.Delta / 2; h = T / nsteps; z = np.array(z).reshape(2, 1); P = np.eye(2, dtype=z.dtype)[:, :, None]; ang = 0

    def f(t, z, P):
        w = 1
        if bend:
            u = np.pi * (t - tau0) / T; w = 1 + 1j * bend * np.pi / T * np.cos(u); t = t + 1j * bend * np.sin(u)
        X, Y, Ph, J = lr.field_y(bg, t, z[0], z[1])
        return np.stack([X, Y]) * w, np.einsum("ijb,jkb->ikb", J, P) * w, Ph[0] * w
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


# ---------------------------------------------------------------------------------------------- past the series: rational continuation in x
def rational_fit(z, f, tol=1e-12, mmax=40):
    """AAA (Nakatsukasa, Sete and Trefethen 2018): support points, values and barycentric weights"""
    free = np.ones(len(z), bool); Z, F, cols = [], [], []; r = np.full(len(z), f.mean())
    for _ in range(mmax):
        j = np.argmax(np.abs(f - r) * free); Z.append(z[j]); F.append(f[j]); free[j] = False
        with np.errstate(all="ignore"):
            cols.append(1 / (z - z[j]))
        M = np.array(cols).T; A = f[:, None] * M - M * np.array(F)
        w = np.linalg.svd(A[free], full_matrices=False)[2][-1].conj()
        r = f.copy(); r[free] = (M[free] @ (w * np.array(F))) / (M[free] @ w)
        if np.abs(f - r).max() < tol * np.abs(f).max():
            break
    return np.array(Z), np.array(F), w


def rational_eval(rat, x):
    """value and first two derivatives"""
    Z, F, w = rat; u = 1 / (x[:, None] - Z)
    N, D = u @ (w * F), u @ w; N1, D1 = -(u ** 2) @ (w * F), -(u ** 2) @ w; N2, D2 = 2 * (u ** 3) @ (w * F), 2 * (u ** 3) @ w
    r = N / D; r1 = (N1 - r * D1) / D
    return r, r1, (N2 - 2 * r1 * D1 - r * D2) / D


def rational_poles(rat, strip=0.1):
    """poles with 0 < Re x < 0.3 and -strip < Im x <= 0, residues below 1e-6 (noise) left out"""
    Z, F, w = rat; n = len(Z); B = np.eye(n + 1); B[0, 0] = 0
    E = np.zeros((n + 1, n + 1), complex); E[0, 1:] = w; E[1:, 0] = 1; E[1:, 1:] = np.diag(Z)
    p = scipy.linalg.eigvals(E, B); p = p[np.isfinite(p)]
    res = [(1 / (q - Z) @ (w * F)) / (-(1 / (q - Z) ** 2) @ w) for q in p]
    return [q for q, v in zip(p, res) if 0 < q.real < 0.3 and -strip < q.imag <= 0.002 and abs(v) > 1e-6]


class Rational:
    """a background with a and alpha at each time replaced by rational functions of x fitted on the real window of `bg`"""
    def __init__(s, bg, npts=300, mmax=40):
        s.b, s.mmax, s.memo = bg, mmax, {}
        s.name, s.dir, s.Delta, s.n, s.lo, s.X, s.rt, s.sh, s.terms, s.kk = bg.name, bg.dir, bg.Delta, bg.n, bg.lo, bg.X, bg.rt, bg.sh, bg.terms, bg.kk
        s.x = np.linspace(bg.lo, bg.X, npts)

    def fits(s, tau):
        key = complex(tau)
        if key not in s.memo:
            v = s.b.eval(float(key.real) if key.imag == 0 else key, s.x); z = s.x.astype(complex)
            s.memo[key] = tuple(rational_fit(z, np.asarray(v[i]).ravel().astype(complex), mmax=s.mmax) for i in (0, 3))
        return s.memo[key]

    def eval(s, tau, x):
        x = np.asarray(x); flat = np.atleast_1d(x).ravel().astype(complex); fa, fl = s.fits(tau)
        out = (*rational_eval(fa, flat), *rational_eval(fl, flat))
        if not np.iscomplexobj(x):
            out = tuple(v.real for v in out)
        return tuple(v.reshape(x.shape) for v in out)

    def miss(s, tau, x):
        a, ax, _, al, alx, _ = (complex(v[0]) for v in s.eval(tau, np.array([x])))
        c = al / a; rhs = (s.n - 1) * c * (a ** 2 - 1)
        return abs(complex(x) * (alx - c * ax) / a - rhs) / abs(rhs)

    def singular(s, tau):
        """the singular points both fits have (to 2e-3)"""
        fa, fl = s.fits(tau); other = rational_poles(fl)
        return [q for q in rational_poles(fa) if other and min(abs(q - v) for v in other) < 2e-3]


# polar states past D 3.45: (D, state in the raw clone, window end, nodes)
BEYOND = [(D, f"I1231-macm3/states/lift1231_D{D:.4f}_M{M}", X, Nq) for D, M, X, Nq in
          ((3.475, 192, 0.18, 160), (3.5, 192, 0.18, 160), (3.55, 192, 0.18, 160), (3.6, 160, 0.18, 160), (3.65, 192, 0.18, 160),
           (3.69, 192, 0.18, 160), (3.75, 160, 0.25, 200), (3.8, 160, 0.25, 200))]
BEYOND += [(4.0, f"T45-win/hp/data/lowD_states/d4hm15_D4.0000_M{M}", 0.32, 200) for M in (160, 192)]
# each of three D sampled four ways: (harmonics, window, nodes)
POINT_D = (3.475, 3.5, 3.55)
POINT = [(192, 0.02, 0.18, 160), (256, 0.02, 0.18, 160), (192, 0.02, 0.18, 240), (192, 0.045, 0.125, 160)]


def window_file(state, out, X, Nq, lo=0.02):
    o = os.path.join(out, f"{os.path.basename(state)}_X{X:g}_nq{Nq}_r20_lo{lo:g}.npz")
    if not os.path.exists(o):
        F, om, n, join = sample(state + ".npz", Nq, X, 20, lo); np.savez(o, F=F, om=om, n=n, X=X, join=join, lo=lo)
    return o


def table(name, rows):
    path = os.path.join(HERE, f"ring_map_{name}.csv")
    with open(path, "x", newline="") as h:
        w = csv.DictWriter(h, list(rows[0]), lineterminator="\n"); w.writeheader(); w.writerows(rows)


def cmd_beyond():
    """the complex ring on the rational continuation, the singular point the two fits share over half an echo, and their distance from the path"""
    os.makedirs(KW["out"], exist_ok=True); KW["terms"] = "90"; rings, branch, done = [], [], []
    KW["csv"] = os.path.join(HERE, "ring_map_beyond.csv"); assert not os.path.exists(KW["csv"]), KW["csv"]
    at = {3.475: CX_START, 3.5: [0.094619 - 0.014231j, -0.896872 + 0.044495j]}
    for D, state, X, Nq in BEYOND:
        bg = Rational(load(window_file(os.path.join(KW["raw"], state), KW["out"], X, Nq)))
        if D in at:
            z = np.array(at[D])
        elif done and done[-1][0] == D:
            z = done[-1][1]
        else:
            (D1, z1), (D2, z2) = done[-2:]; z = z2 + (z2 - z1) * (D - D2) / (D2 - D1)
        r = newton(bg, z, 0.0, 200); assert r is not None, f"{bg.name}: no ring from {z}"
        z = np.array([r["x"], r["y"]])
        if not done or done[-1][0] != D:
            done.append((D, z))
        rr = row(bg, 200, 0.0, r); rr[FIELDS.index("gauge")] = "polar-rational"; rings.append(rr); show(bg, 200, 0.0, r)
        path = []; half(bg, z, 0.0, 200, path); T = bg.Delta / 2; best, gap, near_axis = None, [], []
        for t, x, _ in path[::4]:
            pts = bg.singular(t)
            if pts:
                q = min(pts, key=lambda v: abs(v.imag)); gap.append(x.real - q.real); near_axis.append((abs(q.imag), t.real / T, q))
                d = min((abs(x - v), t.real / T, x, v) for v in pts)
                best = d if best is None or d < best else best
        _, tau, q = min(near_axis, key=lambda v: v[0])
        branch.append(dict(D=f"{D:g}", state=bg.name, times_found=len(gap), least_distance=f"{best[0]:.4f}", at_tau_over_T=f"{best[1]:.2f}", least_re_gap=f"{min(gap):.4f}",
                           nearest_axis_re=f"{q.real:.4f}", nearest_axis_im=f"{q.imag:.4f}", nearest_axis_tau_over_T=f"{tau:.2f}",
                           path_im_min=f"{min(p[1].imag for p in path):.4f}", path_im_max=f"{max(p[1].imag for p in path):.4f}"))
        print(*branch[-1].values(), flush=True)
    write(rings)
    point = []
    for D, (M, lo, X, Nq) in ((D, v) for D in POINT_D for v in POINT):
        bg = Rational(load(window_file(os.path.join(KW["raw"], f"I1231-macm3/states/lift1231_D{D:.4f}_M{M}"), KW["out"], X, Nq, lo)))
        for f in (0.4, 0.48):
            q = min(bg.singular(f * bg.Delta / 2), key=lambda v: abs(v.imag))
            point.append(dict(D=f"{D:g}", harmonics=M, window_lo=lo, window_hi=X, nodes=Nq, tau_over_T=f, re=f"{q.real:.4f}", im=f"{q.imag:.4f}"))
            print(*point[-1].values(), flush=True)
    table("branch", branch); table("point", point)


def cmd_bend():
    """the D 3.5 and 3.55 rings with the time path bent into the complex plane both ways, at several harmonic counts"""
    os.makedirs(KW["out"], exist_ok=True); KW["terms"] = "90"; rows = []
    for D, start in ((3.5, [0.094619 - 0.014231j, -0.896872 + 0.044495j]), (3.55, [0.101941 - 0.023409j, -0.913527 + 0.075308j])):
        path = window_file(os.path.join(KW["raw"], f"I1231-macm3/states/lift1231_D{D:.4f}_M192"), KW["out"], 0.18, 160)
        for harm, bend in [(128, b) for b in (0.0, 0.03, -0.03, 0.05, -0.05)] + [(h, b) for h in (64, 96, 160, 192) for b in (0.05, -0.05)] + [(h, b) for h in (96, 128, 192) for b in (0.08, -0.08)]:
            KW["harm"] = str(harm); bg = Rational(load(path)); z = np.array(start, complex)
            for _ in range(8):
                e, P, _a = half(bg, z, 0.0, 200, bend=bend); dz = np.linalg.solve(P - np.eye(2), z - e); z = z + dz
                if not np.isfinite(dz).all() or np.abs(dz).max() < 1e-9:
                    break
            e, P, ang = half(bg, z, 0.0, 200, bend=bend); turns, tr = ang / (2 * np.pi), np.trace(P)
            rows.append(dict(D=D, harmonics=harm, bend=bend, x_re=f"{z[0].real:.7f}", x_im=f"{z[0].imag:.7f}", turns_re=f"{turns.real:.6f}", turns_im=f"{turns.imag:.6f}",
                             trace_re=f"{tr.real:.5f}", trace_im=f"{tr.imag:.5f}", residual=f"{np.abs(e - z).max():.1e}"))
            print(*rows[-1].values(), flush=True)
    KW.pop("harm"); table("bend", rows)


def cmd_slope():
    """the largest entry of d(x', y')/d(x, y) on the path of the complex ring, on the window sample, its rational continuation and a fit from
    the center out"""
    os.makedirs(KW["out"], exist_ok=True); KW["terms"] = "90"; rows = []
    for D, start in ((3.475, CX_START), (3.5, [0.094619 - 0.014231j, -0.896872 + 0.044495j]), (3.55, [0.101941 - 0.023409j, -0.913527 + 0.075308j])):
        state = os.path.join(KW["raw"], f"I1231-macm3/states/lift1231_D{D:.4f}_M192")
        whole = os.path.join(KW["out"], f"lift1231_D{D:.4f}_M192_X0.15_nq200_r20.npz")
        if not os.path.exists(whole):
            F, om, n, join = sample(state + ".npz", 200, 0.15, 20); np.savez(whole, F=F, om=om, n=n, X=0.15, join=join)
        window = load(window_file(state, KW["out"], 0.18, 160))
        for name, bg in (("window", window), ("continuation", Rational(window)), ("from the center", load(whole))):
            z = np.array(start, complex)
            try:
                r = newton(bg, z, 0.0, 200)
            except np.linalg.LinAlgError:
                r = None
            if r is not None:
                z = np.array([r["x"], r["y"]])
            path = []; half(bg, z, 0.0, 200, path); T = bg.Delta / 2
            v = [(np.abs(lr.field_y(bg, t, np.array([x]), np.array([y]))[3]).max(), t / T, x) for t, x, y in path]
            top, at, x = max(v, key=lambda w: w[0] if np.isfinite(w[0]) else np.inf)
            rows.append(dict(D=f"{D:g}", background=name, ring_closes="yes" if r is not None else "no", largest_slope=f"{top:.4g}", at_tau_over_T=f"{at:.2f}",
                             x_re=f"{x.real:.4f}", x_im=f"{x.imag:.4f}", trace_re="" if r is None else f"{r['trace'].real:.4f}", trace_im="" if r is None else f"{r['trace'].imag:.4f}"))
            print(*rows[-1].values(), flush=True)
    table("slope", rows)


def ring_rate(D, l, Delta, turns, trace):
    """growth rate the closed ray gives a test wave with l lobes"""
    w = np.arccos(trace / 2 + 0j); L = l + (D - 3) / 2
    return (D - 2) / 2 - (L * 2 * np.pi * abs(turns.imag) + abs(w.imag) / 2) / (Delta / 2)


def cmd_growth():
    """the D where the ring's rate is zero, against the D where growth of the solved waves ends"""
    os.makedirs(KW["out"], exist_ok=True); KW["terms"] = "90"; rings = {}
    state = lambda d: os.path.join(KW["raw"], "I1231-macm3", "states", f"lift1231_D{d:.4f}_M{160 if d == 3.6 else 192}")
    solved = {}
    with open(os.path.join(HERE, "wave_lobes_zeros.csv")) as h:
        solved.update({int(r["l"]): (float(r["D_end"]), "wave_lobes_zeros.csv") for r in csv.DictReader(h)})
    with open(os.path.join(HERE, "wave_second_zeros.csv")) as h:
        solved.update({int(r["l"]): (float(r["D"]), "wave_second_zeros.csv") for r in csv.DictReader(h) if r["quantity"] == "growth ends" and int(r["l"]) in (2, 4)})

    def ring(D):
        if D not in rings:
            near4 = POLAR if D <= 3.55 else (3.5, 3.55, 3.6, 3.65)
            o = os.path.join(KW["out"], f"interp_D{D:.8f}.npz")
            np.savez(o, **interpolate([window_file(state(d), KW["out"], 0.18, 160) for d in near4], D))
            bg = Rational(load(o))                                              # the series alone misses the ring above D 3.55
            if rings:
                k = sorted(rings, key=lambda d: abs(d - D))[:2]; z = rings[k[0]][0]
                if len(k) > 1:
                    z = z + (rings[k[1]][0] - z) * (D - k[0]) / (k[1] - k[0])
            else:
                z = np.array(CX_START)
            r = newton(bg, z, 0.0, 200); assert r is not None, f"D {D}: no ring"
            rings[D] = (np.array([r["x"], r["y"]]), bg.Delta, r["turns"], r["trace"])
        return rings[D]

    ring(3.475); ring(3.5); rows = []
    for l in (2, 4, 8, 16, 32, 64, 128, 256):
        f = lambda D: ring_rate(D, l, *ring(D)[1:]).real
        D0, D1 = 3.475, 3.5
        for _ in range(30):
            f0, f1 = f(D0), f(D1)
            D2 = round(min(max(D1 - f1 * (D1 - D0) / (f1 - f0), 3.4640), 3.65), 8)
            D0, D1 = D1, D2
            if abs(D1 - D0) < 2e-6:
                break
        assert abs(f(D1)) < 1e-3, f"l {l}: no zero, rate {f(D1)} at D {D1}"
        s, src = solved.get(l, (None, ""))
        rows.append(dict(l=l, D_end_ring=f"{D1:.5f}", D_end_solved="" if s is None else f"{s:.5f}", ring_minus_solved="" if s is None else f"{D1 - s:.5f}", solved_from=src))
        print(*rows[-1].values(), flush=True)
    table("growth", rows)


# ---------------------------------------------------------------------------------------------- solutions 2 and 3
# the last pair of real rings: states, two D below the merger with both rings (x, y) of light_rays_higher_rings.csv, then the D to go through
HIGHER = {2: dict(states={3.43125: "s2_D3.431250000000008", 3.53125: "s2_D3.531250000000008", 3.73125: "s2_D3.731250000000008", 3.93125: "s2_D3.9312500000000083", 4.13125: "s2_D4.1312500000000085"},
                  real={3.53125: ([0.216562268, 0.202843997], [0.374800648, -1.68548905]), 3.73125: ([0.28630823, -0.528999313], [0.323920136, -0.833395482])},
                  D=(3.738, 3.742, 3.746, 3.75, 3.76, 3.78, 3.83125, 3.93125, 4.13125)),
          3: dict(states={3.75: "s3_3.75", 3.8: "s3_3.8", 3.85: "s3_3.85", 3.9: "s3_3.9", 3.95: "s3_3.95"},
                  real={3.8: ([0.183744552, -0.0146666899], [0.24763797, -0.733225902]), 3.85: ([0.198761568, -0.191774079], [0.234573726, -0.563723504])},
                  D=(3.86, 3.866, 3.87, 3.873, 3.876, 3.88, 3.89, 3.9, 3.95))}
# the pairs that end below the last one, the same way: the two real rays are picked from ring_map_pairs.csv by their turns at two states below the merger
LOWER = {(2, "second"): dict(states={3.2975: "s2_D3.297500000000008", 3.3375: "s2_D3.337500000000008", 3.38125: "s2_D3.381250000000008", 3.43125: "s2_D3.431250000000008"},
                                  real=(3.2975, 3.3375), turns=2.2, D=(3.338, 3.3382, 3.34, 3.345, 3.35, 3.36, 3.38125, 3.43125)),
         (3, "second"): dict(states={3.45: "s3_3.45", 3.5: "s3_3.5", 3.55: "s3_3.55", 3.6: "s3_3.6"},
                             real=(3.45, 3.5), turns=2.6, D=(3.503, 3.504, 3.505, 3.506, 3.508, 3.51, 3.52, 3.55, 3.6)),
         (3, "third"): dict(window=(0.04, 0.6), states={3.2: "s3_3.2", 3.22: "s3_3.22", 3.26: "s3_3.26", 3.3: "s3_3.3"},
                            real=(3.2, 3.22), turns=3.4, D=(3.23, 3.235, 3.24, 3.245, 3.248, 3.25, 3.252, 3.255, 3.26, 3.28, 3.3))}


def lower_table():
    """LOWER with the two real rays [x, y] at each of its two starting states filled in: the two rays of the state whose turns are nearest the pair's"""
    with open(os.path.join(HERE, "ring_map_pairs.csv")) as h:
        R = list(csv.DictReader(h))
    out = {}
    for (sol, pair), H in LOWER.items():
        real = {}
        for D in H["real"]:
            v = [r for r in R if int(r["solution"]) == sol and abs(float(r["D"]) - D) < 2e-5 and -4 < float(r["trace"]) < 16]
            v = sorted(sorted(v, key=lambda r: abs(float(r["turns"]) - H["turns"]))[:2], key=lambda r: float(r["x"]))
            assert len(v) == 2, (sol, pair, D, len(v))
            real[D] = tuple([float(r["x"]), float(r["y"])] for r in v)
        out[sol, pair] = dict(H, real=real, through=4)          # one polynomial over a whole pair, or it jumps next to the merger
    return out


def cmd_above(table=None, name="ring_map_above.csv"):
    """the last real pair of solutions 2 and 3 up to its merger, and the complex ring above it.  RT samples in a window, quadratic in D between states"""
    table = table or {(sol, "last"): H for sol, H in HIGHER.items()}
    mut = KW.get("mutate"); assert mut in (None, "window"), mut
    out = KW["out"]; os.makedirs(out, exist_ok=True); KW["csv"] = os.path.join(out if mut else HERE, name); assert not os.path.exists(KW["csv"]), KW["csv"]
    lo, X = 0.08, 0.6

    def state(name):
        o = os.path.join(out, f"{name}_nq200_lo{lo:g}_X{X:g}.npz")
        if not os.path.exists(o):
            for a in ((os.path.join(HERE, "light_rays_higher.py"), "sample", os.path.join(KW["rt"], name + ".rts"), f"--out={out}", "--Nq=200"),
                      (os.path.abspath(__file__), "window", os.path.join(out, name + "_nq200.npz"), f"--lo={lo}", f"--X={X}", f"--out={out}")):
                subprocess.run([sys.executable, *a], check=True, stdout=subprocess.DEVNULL)
        return o

    def solve(sol, D, z, terms):
        KW["terms"] = str(terms); states = H["states"]
        if D in states:
            path = state(states[D])
        else:
            near3 = sorted(states, key=lambda d: abs(d - D))[:H.get("through", 3)]
            path = os.path.join(out, f"interp_s{sol}_D{D:.5f}.npz")
            if not os.path.exists(path):
                np.savez(path, **interpolate([state(states[d]) for d in near3], D))
        bg = load(path); r = newton(bg, z, 0.0, 200)
        if r is None:
            print(f"solution {sol} D {D:g} terms {terms}: no ring from {z}", flush=True); return None
        if np.isrealobj(z) and not (bg.lo <= r["xmin"] and r["xmax"] <= bg.X):   # real x is clamped to the window, and the map is then not that of the state
            sys.exit(f"FAIL solution {sol} D {D:g}: the ray runs over {r['xmin']:.4f} .. {r['xmax']:.4f}, outside the window {bg.lo:g} .. {bg.X:g}")
        show(bg, 200, 0.0, r); rr = dict(zip(FIELDS, row(bg, 200, 0.0, r))); rr["solution"] = sol; write_one(rr if name == "ring_map_above.csv" else dict(rr, pair=pair_name))
        return np.array([r["x"], r["y"]]), r["trace"]

    def write_one(rr):
        new = not os.path.exists(KW["csv"])
        with open(KW["csv"], "a", newline="") as h:
            w = csv.DictWriter(h, list(rr), lineterminator="\n")
            if new:
                w.writeheader()
            w.writerow(rr)

    for (sol, pair_name), H in table.items():
        lo, X = (0.15, 0.6) if mut else H.get("window", (0.08, 0.6))
        (D1, p1), (D2, p2) = H["real"].items(); p1, p2 = np.array(p1), np.array(p2); found = []
        for D, pair in ((D1, p1), (D2, p2)):
            got = [solve(sol, D, z, 45)[0].real for z in pair]; found.append((D, np.array(got)))
        for D in H["D"]:
            (Da, a), (Db, b) = found[-2:]
            mean = lambda v: v.mean(axis=0); q = lambda v: ((v[1] - v[0]) / 2) ** 2          # both linear in D through a fold
            m = mean(b) + (mean(b) - mean(a)) * (D - Db) / (Db - Da); qq = q(b) + (q(b) - q(a)) * (D - Db) / (Db - Da)
            if qq[0] <= 0:
                break
            h = np.sqrt(np.abs(qq)) * np.sign(b[1] - b[0])
            got = [solve(sol, D, z, 45) for z in (m - h, m + h)]
            if any(g is None for g in got) or abs(got[0][0][0] - got[1][0][0]) < 1e-5:
                break
            pair = np.array([g[0].real for g in got]); found.append((D, pair))
            for z in pair:
                solve(sol, D, z, 30)
        (Da, a), (Db, b) = found[-2:]
        qa, qb = ((a[1, 0] - a[0, 0]) / 2) ** 2, ((b[1, 0] - b[0, 0]) / 2) ** 2; Dm = Db + qb * (Db - Da) / (qa - qb)
        print(f"solution {sol}: the real pair ends at D {Dm:.5f}", flush=True)
        sign = np.sign(b[1] - b[0]); base = (b.mean(axis=0), Db); slope = (b.mean(axis=0) - a.mean(axis=0)) / (Db - Da)
        rate = (((a[1] - a[0]) / 2) ** 2 - ((b[1] - b[0]) / 2) ** 2) / (Db - Da); done = []
        for D in (d for d in H["D"] if d > Dm):
            sq = np.sqrt(D - Dm)
            if len(done) > 1:
                (s1, z1), (s2, z2) = done[-2:]; z = z2 + (z2 - z1) * (sq - s2) / (s2 - s1)
            else:
                z = base[0] + slope * (D - base[1]) - 1j * sign * np.sqrt(np.abs(rate)) * sq
            got = solve(sol, D, z, 45)
            if got is None:
                break
            done.append((sq, got[0])); solve(sol, D, got[0], 30)


def search(bg, z, nsteps=200, its=50):
    """every start z (2, B) to a fixed point of the half-echo map by Newton, the step cut to a quarter while it does not improve.  Returns (x, y, turns, trace, det) of the distinct ones"""
    T = bg.Delta / 2; xlim = (bg.XLO, 1.0)

    def P(v):
        e, Phi, ang, alive, _, _ = lr.rk4(bg, 0.0, T, v, nsteps, xlim)
        nr = np.abs(e - v).max(0); nr[~alive | ~np.isfinite(nr)] = np.inf
        return e - v, Phi, ang, nr
    r, Phi, ang, nr = P(z); lam = np.ones(z.shape[1]); keep = np.isfinite(nr)
    z, r, Phi, ang, nr, lam = z[:, keep], r[:, keep], Phi[:, :, keep], ang[keep], nr[keep], lam[keep]; got = []
    for it in range(its):
        done = nr < 1e-9
        for j in np.flatnonzero(done):
            if all(abs(z[0, j] - o[0]) > 1e-5 or abs(z[1, j] - o[1]) > 1e-4 for o in got):
                M = Phi[:, :, j]; got.append((z[0, j], z[1, j], abs(ang[j]) / 2 / np.pi, M[0, 0] + M[1, 1], M[0, 0] * M[1, 1] - M[0, 1] * M[1, 0]))
        keep = ~done & (lam > 1 / 300)
        if it and it % 8 == 0:                                                    # starts that have run together are followed once
            _, first = np.unique(np.round(z[0] * 1e5) + 1j * np.round(z[1] * 1e4), return_index=True)
            once = np.zeros(z.shape[1], bool); once[first] = True; keep &= once
        z, r, Phi, ang, nr, lam = z[:, keep], r[:, keep], Phi[:, :, keep], ang[keep], nr[keep], lam[keep]
        if not z.shape[1]:
            break
        A = Phi - np.eye(2)[:, :, None]; det = A[0, 0] * A[1, 1] - A[0, 1] * A[1, 0]; det = np.where(np.abs(det) < 1e-14, 1e-14, det)
        dz = np.stack([-(A[1, 1] * r[0] - A[0, 1] * r[1]) / det, -(-A[1, 0] * r[0] + A[0, 0] * r[1]) / det])
        lim = np.minimum(1.0, 0.25 * (0.2 + np.abs(z)) / np.maximum(np.abs(dz), 1e-300)).min(0)
        v = z + lam * lim * dz; v[0] = np.maximum(v[0], 1e-3)
        r2, Phi2, ang2, nr2 = P(v); ok = nr2 < nr
        z = np.where(ok, v, z); r = np.where(ok, r2, r); Phi = np.where(ok, Phi2, Phi); ang = np.where(ok, ang2, ang); nr = np.where(ok, nr2, nr)
        lam = np.where(ok, np.minimum(1.0, 2 * lam), lam / 4)
    return sorted(got)


def net(bg, nx, ns):
    X, S = np.meshgrid(np.geomspace(float(KW.get("xmin", 0.03)), 0.8, nx), np.linspace(-0.98, 0.98, ns)); X, S = X.ravel(), S.ravel()
    return np.stack([X, bg.eval(0.0, X)[0] * S / np.sqrt(1 - S ** 2)])


def cmd_pairs():
    """every closed ray of a list of states of one solution, by a finer net with shortened steps, then carried between the states.  args: SAMPLE.npz ...
    --solution=K --csv=OUT [--nx=48 --ns=41 --xmin=0.03] [--net=old: the 26 x 21 net of the first search, to see what the shortened step alone finds]"""
    import light_rays_higher as H
    S = H.rt_state_class(lr); states = [(S(f), os.path.basename(f)[:-4], f) for f in ARGS[1:]]
    states.sort(key=lambda v: v[0].n); old = KW.get("net") == "old"; found, how = [], []
    for bg, name, f in states:
        if old:
            X, Sg = np.meshgrid(np.geomspace(0.004, 0.9, 26), np.linspace(-0.96, 0.96, 21)); X, Sg = X.ravel(), Sg.ravel()
            start = np.stack([X, bg.eval(0.0, X)[0] * Sg / np.sqrt(1 - Sg ** 2)])
        else:
            start = net(bg, int(KW.get("nx", 48)), int(KW.get("ns", 41)))
        got = search(bg, start); found.append(got); how.append(["net"] * len(got))
        print(f"{name} D {bg.n + 2:g} net: " + " ".join(f"({o[0]:.5f} {o[2]:.4f} {o[3]:+.3f})" for o in got), flush=True)
    for _ in range(3 if not old else 0):
        new = 0
        for order in (range(1, len(states)), range(len(states) - 2, -1, -1)):
            for i in order:
                j = i - 1 if order.step == 1 else i + 1
                if not found[j]:
                    continue
                start = [np.array([o[0], o[1]]) for o in found[j]]
                k = 2 * j - i                                                    # the state on the far side, to extrapolate
                if 0 <= k < len(states):
                    Di, Dj, Dk = states[i][0].n, states[j][0].n, states[k][0].n
                    for o in found[j]:
                        near = min(found[k], key=lambda q: abs(q[2] - o[2]) + abs(q[0] - o[0]), default=None)
                        if near is not None and Dj != Dk:
                            start.append(np.array([o[0], o[1]]) + (np.array([o[0], o[1]]) - np.array(near[:2])) * (Di - Dj) / (Dj - Dk))
                for o in search(states[i][0], np.array(start).T):
                    if all(abs(o[0] - q[0]) > 1e-5 or abs(o[1] - q[1]) > 1e-4 for q in found[i]):
                        found[i].append(o); how[i].append("carried"); new += 1
                        print(f"{states[i][1]} D {states[i][0].n + 2:g} carried: ({o[0]:.5f} {o[2]:.4f} {o[3]:+.3f})", flush=True)
        if not new:
            break
    with open(os.path.join(HERE, "light_rays_higher_rings.csv")) as h:
        before = [v for v in csv.DictReader(h) if v["x"] and v["solution"] == KW["solution"]]
    rows = []
    for (bg, name, f), got, hw in zip(states, found, how):
        for o, w in sorted(zip(got, hw)):
            was = any(abs(float(v["D"]) - bg.n - 2) < 1e-5 and abs(float(v["x"]) - o[0]) < 2e-5 and abs(float(v["y"]) - o[1]) < 2e-4 for v in before)
            fine = search(bg, np.array([[o[0]], [o[1]]]), 400, 8)
            diff = (abs(fine[0][2] - o[2]), abs(fine[0][3] - o[3]) / max(1, abs(o[3]))) if fine else (np.nan, np.nan)
            rows.append(dict(solution=KW["solution"], state=name, D=f"{bg.n + 2:.6f}", x=f"{o[0]:.9g}", y=f"{o[1]:.9g}", turns=f"{o[2]:.9g}", trace=f"{o[3]:.9g}", det=f"{o[4]:.9g}",
                             kind="stable" if abs(o[3]) < 2 else "unstable", found_by=w, in_first_search="yes" if was else "no", turns_change_at_twice_steps=f"{diff[0]:.1e}", trace_change_at_twice_steps=f"{diff[1]:.1e}"))
    new_file = not os.path.exists(KW["csv"])
    with open(KW["csv"], "a", newline="") as h:
        w = csv.DictWriter(h, list(rows[0]), lineterminator="\n")
        if new_file:
            w.writeheader()
        w.writerows(rows)


class Batched:
    """an RT state with its own time offset for each point, so that all shooting pieces integrate at once"""
    def __init__(s, bg, offset):
        s.b, s.offset = bg, offset

    def __getattr__(s, k):
        return getattr(s.b, k)

    def eval(s, tau, x):
        b = s.b; C = b.C; x = np.clip(np.asarray(x, float), 0.5 * b.XLO, 1.0); u = 1 - 2 * x ** 2
        a_ = (b.Ck[0] @ (b.ww[:, None] * np.exp(1j * b.om * b.kk[:, None] * (tau + s.offset)[None, :]))).real
        d1 = -2 * C.chebder(a_); d2 = -2 * C.chebder(d1); at = lambda c: C.chebval(u, c, tensor=False)
        a = at(a_); aq = at(d1); ax = 2 * x * aq; axx = 2 * aq + 4 * x ** 2 * at(d2)
        return a, ax, axx, a, ax, axx


def shoot(bg, Z, nsteps=25, its=40):
    """multiple shooting over half an echo from the orbit guess Z (2, K).  Returns (orbit, x, y, turns, trace, det) or None"""
    K = Z.shape[1]; T = bg.Delta / 2; xlim = (bg.XLO, 1.0); bb = Batched(bg, np.arange(K) * T / K)

    def P(V):
        e, Phi, a, alive, _, _ = lr.rk4(bb, 0.0, T / K, V, nsteps, xlim)
        if not alive.all() or not np.isfinite(e).all():
            return None
        return e - np.roll(V, -1, axis=1), list(np.moveaxis(Phi, 2, 0)), a.sum()

    cur = P(Z); lam = 1.0
    if cur is None:
        return None
    for _ in range(its):
        r, M, ang = cur
        if np.abs(r).max() < 1e-10:
            tot = np.eye(2)
            for m in M:
                tot = m @ tot
            return Z, Z[0, 0], Z[1, 0], abs(ang) / 2 / np.pi, np.trace(tot), np.linalg.det(tot)
        J = np.zeros((2 * K, 2 * K))
        for k in range(K):
            j = (k + 1) % K; J[2 * k:2 * k + 2, 2 * k:2 * k + 2] = M[k]; J[2 * k:2 * k + 2, 2 * j:2 * j + 2] -= np.eye(2)
        dz = -np.linalg.solve(J, r.T.ravel()).reshape(K, 2).T
        dz *= min(1.0, (0.25 * (0.2 + np.abs(Z)) / np.maximum(np.abs(dz), 1e-300)).min())
        while True:
            V = Z + lam * dz; new = None if V[0].min() <= bg.XLO else P(V)
            if new is not None and np.linalg.norm(new[0]) < np.linalg.norm(r):
                Z, cur, lam = V, new, min(1.0, 2 * lam); break
            lam /= 4
            if lam < 1e-4:
                return None


def orbit(bg, x, y, K, nsteps=25):
    """the K points of the ray from (x, y), or None"""
    Z = np.zeros((2, K)); v = np.array([[x], [y]]); T = bg.Delta / 2
    for k in range(K):
        Z[:, k] = v[:, 0]; v, _, _, alive, _, _ = lr.rk4(bg, k * T / K, T / K, v, nsteps, (bg.XLO, 1.0))
        if not alive[0]:
            return None
    return Z


def cmd_shoot():
    """carry the rays of ring_map_pairs.csv to the states that lack them, by multiple shooting from the neighbor state's orbit.  args: SAMPLE.npz ... --solution=K --csv=ring_map_pairs.csv [--K=16]"""
    import light_rays_higher as H
    S = H.rt_state_class(lr); states = sorted(((S(f), os.path.basename(f)[:-4]) for f in ARGS[1:]), key=lambda v: v[0].n); K = int(KW.get("K", 16))
    with open(KW["csv"]) as h:
        rows = [r for r in csv.DictReader(h) if r["solution"] == KW["solution"]]
    have = [[(float(r["x"]), float(r["y"]), float(r["turns"]), float(r["trace"]), float(r["det"])) for r in rows if r["state"] == name] for _, name in states]
    new = [[] for _ in states]
    same = lambda a, b: abs(a[0] - b[0]) < 1e-4 and abs(a[2] - b[2]) < 5e-3   # the net's rays have half the steps of a shot one
    todo = [(i, o, None) for i in range(len(states)) for o in have[i]]
    while todo:
        j, o, prev = todo.pop()                                                  # a ray at state j and, if it was carried there, (state, orbit) it came from
        Zj = orbit(states[j][0], o[0], o[1], K)
        if Zj is None:
            continue
        for i in (j - 1, j + 1):
            if not 0 <= i < len(states) or (prev and prev[0] == i):
                continue
            Di, Dj = states[i][0].n, states[j][0].n; k = 2 * j - i; Zk = prev[1] if prev and prev[0] == k else None
            if Zk is None and 0 <= k < len(states) and have[k]:
                q = min(have[k], key=lambda q: abs(q[2] - o[2]) + abs(q[0] - o[0])); Zk = orbit(states[k][0], q[0], q[1], K)
            guesses = ([Zj + (Zj - Zk) * (Di - Dj) / (Dj - states[k][0].n)] if Zk is not None else []) + [Zj]
            for G in guesses:
                got = shoot(states[i][0], G)
                if got is None:
                    continue
                v = got[1:]
                if not any(same(v, q) for q in have[i]):
                    have[i].append(v); new[i].append(v); todo.append((i, v, (j, Zj)))
                    print(f"{states[i][1]} D {Di + 2:g} shot: ({v[0]:.5f} {v[2]:.4f} {v[3]:+.3f}) det {v[4]:.8f}", flush=True)
                break
    add = []
    for (bg, name), got in zip(states, new):
        for o in sorted(got):
            fine = shoot(bg, orbit(bg, o[0], o[1], K, 50), 50)
            diff = (abs(fine[3] - o[2]), abs(fine[4] - o[3]) / max(1, abs(o[3]))) if fine else (np.nan, np.nan)
            add.append(dict(solution=KW["solution"], state=name, D=f"{bg.n + 2:.6f}", x=f"{o[0]:.9g}", y=f"{o[1]:.9g}", turns=f"{o[2]:.9g}", trace=f"{o[3]:.9g}", det=f"{o[4]:.9g}",
                            kind="stable" if abs(o[3]) < 2 else "unstable", found_by="shot", in_first_search="no", turns_change_at_twice_steps=f"{diff[0]:.1e}", trace_change_at_twice_steps=f"{diff[1]:.1e}"))
    if add:
        with open(KW["csv"], "a", newline="") as h:
            csv.DictWriter(h, list(add[0]), lineterminator="\n").writerows(add)
    print(f"solution {KW['solution']}: {len(add)} rays added")


def merger_cases(read):
    """(solution, pair, file, {D: its two real rays as (x, turns, trace), by x}) near each pair's end"""
    def states(rows, sol, pick):
        """D -> [(x, turns, trace) of the lower ray, of the upper ray] for the pair `pick` chooses"""
        out = {}
        for D in sorted({float(r["D"]) for r in rows}):
            v = sorted((float(r.get("x", r.get("x_re"))), float(r.get("turns", r.get("turns_re"))), float(r.get("trace", r.get("trace_re")))) for r in rows if float(r["D"]) == D)
            got = pick(D, v)
            if got:
                out[D] = got
        return out

    merge = [r for r in read("ring_map_merge.csv") if r["harmonics"] == "192" and r["radial_terms"] == "90"]
    above = [r for r in read("ring_map_above.csv") if r["radial_terms"] == "45" and float(r["x_im"]) == 0]
    lower = [r for r in read("ring_map_above_lower.csv") if r["radial_terms"] == "45" and float(r["x_im"]) == 0]
    two = lambda D, v: v if len(v) == 2 else None

    cases = [("1", "last", "ring_map_merge.csv", states(merge, "1", two))]
    for sol in "23":
        cases.append((sol, "last", "ring_map_above.csv", states([r for r in above if r["solution"] == sol], sol, two)))
        for pair in ("second", "third")[:int(sol) - 1]:
            cases.append((sol, pair, "ring_map_above_lower.csv", states([r for r in lower if r["solution"] == sol and r["pair"] == pair], sol, two)))
    return cases


def cmd_merger():
    """D and turns where each pair of real rays meets, from the stored rings: the mean x is taken linear in D, and ((x2 - x1)/2)^2 too.  The mean trace there must be 2 within 0.05.
    args: --csv=OUT [--mutate=pair: one ray of the pair is taken from another pair, must exit 1]"""
    mut = KW.get("mutate"); assert mut in (None, "pair"), mut

    def read(f):
        with open(os.path.join(HERE, f)) as h:
            return list(csv.DictReader(h))

    cases = merger_cases(read)
    if mut == "pair":
        other = cases[2][3]                                                     # solution 3, last pair
        for c in cases:
            if c[3] is not other:
                for D in list(c[3]):
                    c[3][D] = [c[3][D][0], other[max(other)][1]]
    rows, bad = [], 0
    for sol, pair, source, S in cases:
        D = sorted(S)

        def fit(Da, Db):
            q = lambda v: ((v[1][0] - v[0][0]) / 2) ** 2
            Dm = Db + q(S[Db]) * (Db - Da) / (q(S[Da]) - q(S[Db]))
            at = lambda i: (lambda a, b: b + (b - a) * (Dm - Db) / (Db - Da))((S[Da][0][i] + S[Da][1][i]) / 2, (S[Db][0][i] + S[Db][1][i]) / 2)
            return Dm, at(1), at(2), at(0)

        Dm, turns, trace, x = fit(D[-2], D[-1]); prev = fit(D[-3], D[-2])[0] if len(D) > 2 else np.nan
        ok = abs(trace - 2) < 0.05 and (np.isnan(prev) or abs(prev - Dm) < 0.01); bad += not ok
        print(f"solution {sol} pair {pair}: meets at D {Dm:.5f} (from the states below {prev:.5f}), turns {turns:.4f}, mean trace {trace:.4f} {'ok' if ok else 'FAIL'}")
        rows.append(dict(solution=sol, pair=pair, D_meet=f"{Dm:.5f}", D_meet_from_states_below=f"{prev:.5f}", turns=f"{turns:.4f}", x=f"{x:.5f}", trace=f"{trace:.4f}",
                         from_D=f"{D[-2]:g}", to_D=f"{D[-1]:g}", source=source))
    if bad:
        sys.exit(1)
    if not mut:
        with open(KW["csv"], "w", newline="") as h:
            w = csv.DictWriter(h, list(rows[0]), lineterminator="\n"); w.writeheader(); w.writerows(rows)


def cmd_lower():
    """the same for the pairs that end below the last one"""
    cmd_above(lower_table(), "ring_map_above_lower.csv")


def cmd_map():
    """one table of every pair: the D where its two real rays were found, its turns, where it ends, and how far its complex ring was followed.
    Rays at one D are paired in order of turns, the pair with the most turns first.  Each pair must have one ray with a trace below 2 and one above.
    args: --csv=OUT --branches=OUT2 (the turns and trace of each ray of each pair at each D) [--mutate=order: pairs taken one ray off, must exit 1]"""
    mut = KW.get("mutate"); assert mut in (None, "order"), mut

    def read(f):
        with open(os.path.join(HERE, f)) as h:
            return list(csv.DictReader(h))

    merger = {(r["solution"], r["pair"]): r for r in read("ring_map_merger.csv")}
    names = ("last", "second", "third")
    rays = {}                                                                   # (solution, D) -> [(turns, trace)]
    def add(sol, D, turns, trace):
        got = rays.setdefault((sol, round(float(D), 4)), [])
        if not any(abs(turns - t) < 5e-3 and abs(trace - q) < 0.02 * max(1, abs(q)) for t, q in got):
            got.append((turns, trace))
    for r in read("ring_map_low.csv"):
        add("1", r["D"], float(r["turns_re"]), float(r["trace_re"]))
    for r in read("light_rays_rings.csv"):
        if r["x"] and r["half_echoes"] == "1":
            add("1", r["D"], float(r["turns"]), float(r["trace"]))
    for r in read("light_rays_higher_rings.csv") + read("ring_map_pairs.csv"):
        if r["x"] and r["solution"] in ("2", "3"):
            add(r["solution"], r["D"], float(r["turns"]), float(r["trace"]))
    far = {}
    for f in ("ring_map_complex.csv", "ring_map_beyond.csv", "ring_map_above.csv", "ring_map_above_lower.csv"):
        for r in read(f):
            if float(r["x_im"]) != 0:
                key = (r.get("solution") or "1", r.get("pair") or "last"); far[key] = max(far.get(key, 0), float(r["D"]))
    found, bad, skipped = {}, 0, []
    for (sol, D), v in sorted(rays.items()):
        alive = [n for n in names if (sol, n) in merger and float(merger[sol, n]["D_meet"]) > D]
        v = sorted(v)
        if len(v) != 2 * len(alive):
            skipped.append(f"solution {sol} D {D:g}: {len(v)} rays, {len(alive)} pairs"); continue
        if mut == "order":
            v = v[1:] + v[:1]
        for k, name in enumerate(alive):                                        # the pair that ends last has the most turns
            lo, hi = v[len(v) - 2 * k - 2], v[len(v) - 2 * k - 1]
            if not (lo[1] < 2 < hi[1]):
                print(f"FAIL solution {sol} pair {name} D {D:g}: traces {lo[1]:.4g}, {hi[1]:.4g}"); bad += 1
            found.setdefault((sol, name), {})[D] = (lo, hi)
    for line in skipped:
        print("left out:", line)
    for sol, name, _, near in merger_cases(read):
        for D, two in near.items():
            if D < float(merger[sol, name]["D_meet"]):
                found[sol, name].setdefault(round(D, 4), tuple(sorted((t, q) for _, t, q in two)))
    rows = []
    for (sol, name), m in sorted(merger.items(), key=lambda v: (v[0][0], names.index(v[0][1]))):
        S = found[sol, name]; a, b = min(S), max(S); c = min(S, key=lambda d: abs(d - 3.1))
        rows.append(dict(solution=sol, pair=name, real_from_D=f"{a:g}", real_to_D=f"{b:g}", turns_near_D_3p1=f"{S[c][0][0]:.3f} {S[c][1][0]:.3f}", trace_near_D_3p1=f"{S[c][0][1]:.4g} {S[c][1][1]:.4g}",
                         near_D=f"{c:g}", D_meet=m["D_meet"], turns_at_meet=m["turns"], complex_to_D=f"{far.get((sol, name), float('nan')):g}"))
        print(" ".join(f"{k} {v}" for k, v in rows[-1].items()))
    if bad:
        sys.exit(1)
    if not mut:
        with open(KW["csv"], "w", newline="") as h:
            w = csv.DictWriter(h, list(rows[0]), lineterminator="\n"); w.writeheader(); w.writerows(rows)
        with open(KW["branches"], "w", newline="") as h:
            w = csv.writer(h, lineterminator="\n"); w.writerow(("solution", "pair", "D", "ray", "turns", "trace"))
            for (sol, name), S in sorted(found.items()):
                for D, two in sorted(S.items()):
                    w.writerows((sol, name, f"{D:g}", k, f"{t:.6g}", f"{q:.6g}") for k, (t, q) in zip(("fewer turns", "more turns"), two))


def cmd_smallnear():
    """the two rays close to the center, followed to D between the stored states, the background interpolated in D (Lagrange, all the states given).
    args: SAMPLE.npz ... --solution=K --start=D0 --D=D1,D2,... --out=DIR --csv=ring_map_small.csv.  The rays at the state D0 are taken from the CSV and followed to D1, D2, ... in turn"""
    import light_rays_higher as H
    S = H.rt_state_class(lr); Z = [dict(np.load(f)) for f in ARGS[1:]]; Ds = [float(z["n"]) + 2 for z in Z]; os.makedirs(KW["out"], exist_ok=True)
    with open(KW["csv"]) as h:
        old = list(csv.DictReader(h))
    start = [r for r in old if r["solution"] == KW["solution"] and abs(float(r["D"]) - float(KW["start"])) < 1e-6 and float(r["x"]) < 0.09]
    start = {round(float(r["trace"]) > 2): np.array([float(r["x"]), float(r["y"])]) for r in start}
    trail = [(float(KW["start"]), [start[0], start[1]])]
    for D in map(float, KW["D"].split(",")):
        w = [np.prod([(D - b) / (a - b) for j, b in enumerate(Ds) if j != i]) for i, a in enumerate(Ds)]
        f = os.path.join(KW["out"], f"s{KW['solution']}interp_D{D:.5f}.npz")
        np.savez(f, **{k: (Z[0][k] if k == "gauge" else sum(wi * z[k] for wi, z in zip(w, Z))) for k in Z[0]})
        bg = S(f); bg.miss = lambda t, x: float("nan"); got = []
        for k in range(2):
            (Db, b), (Da, a) = trail[-1], trail[-2] if len(trail) > 1 else trail[-1]
            guess = b[k] + (b[k] - a[k]) * (D - Db) / (Db - Da) if Db != Da else b[k]
            r = newton(bg, guess, 0.0, 200) or newton(bg, b[k], 0.0, 200)
            assert r, f"ray {k} lost at D {D:g}"
            fine = newton(bg, np.array([r["x"], r["y"]]), 0.0, 400)
            got.append(dict(solution=KW["solution"], state=os.path.basename(f)[:-4], D=f"{D:.6f}", x=f"{r['x']:.9g}", y=f"{r['y']:.9g}", turns=f"{r['turns']:.9g}", trace=f"{r['trace']:.9g}",
                            det=f"{r['det']:.9g}", kind="stable" if abs(r["trace"]) < 2 else "unstable", found_by="followed between states", in_first_search="no",
                            turns_change_at_twice_steps=f"{abs(fine['turns'] - r['turns']):.1e}", trace_change_at_twice_steps=f"{abs(fine['trace'] - r['trace']) / max(1, abs(r['trace'])):.1e}"))
            print(f"D {D:g} x {r['x']:.6f} y {r['y']:.5f} turns {r['turns']:.5f} trace {r['trace']:+.4f}", flush=True)
        trail.append((D, [np.array([float(g["x"]), float(g["y"])]) for g in got]))
        with open(KW["csv"], "a", newline="") as h:
            csv.DictWriter(h, list(got[0]), lineterminator="\n").writerows(got)


def cmd_small():
    """the extra pair of rays close to the center just above D = 3 (x below 0.09): where it was found, where it was not, and where the two rays meet on top.
    The rows of ring_map_small.csv are those of `pairs ... --xmin=0.005 --nx=56`.  args: --csv=ring_map_small_ends.csv [--mutate=drop: one ray of a pair left out, must exit 1]"""
    mut = KW.get("mutate"); assert mut in (None, "drop"), mut
    near, rows, bad = {}, [], 0
    for f in ("ring_map_small.csv", "ring_map_pairs.csv", "light_rays_higher_rings.csv"):
        with open(os.path.join(HERE, f)) as h:
            for r in csv.DictReader(h):
                if r["x"] and r["solution"] in ("2", "3"):
                    got = near.setdefault((r["solution"], round(float(r["D"]), 6)), {})
                    if float(r["x"]) < 0.09:
                        got.setdefault(r["state"], []).append((float(r["turns"]), float(r["trace"])))
    for sol in "23":
        found, absent = {}, []
        for (k, D), states in sorted(near.items()):
            if k != sol:
                continue
            if not states:
                absent.append(D); continue
            sets = [sorted(set(v)) for v in states.values()]
            if mut == "drop" and not found:
                sets = [v[:1] for v in sets]
            for v in sets:
                if len(v) != 2 or not min(t for _, t in v) < 2 < max(t for _, t in v):
                    print(f"FAIL solution {sol} D {D:g}: {len(v)} rays close to the center, traces {[t for _, t in v]}"); bad += 1
            if len(sets) > 1 and any(abs(a[0] - b[0]) > 1e-2 for v in sets[1:] for a, b in zip(sets[0], v)):
                print(f"FAIL solution {sol} D {D:g}: two states disagree"); bad += 1
            found[D] = sets[0]
        if bad:
            continue
        have = sorted(found); gap = lambda D: (found[D][0][1] - found[D][1][1]) ** 2   # linear in D near a meeting of two rays
        def meet(a, b):
            end = b + gap(b) * (b - a) / (gap(a) - gap(b))
            line = lambda i: (lambda u, v: v + (v - u) * (end - b) / (b - a))(*(sum(t[i] for t in found[D]) / 2 for D in (a, b)))
            return end, line(0), line(1)
        end, turns, trace = meet(*have[-2:]); above = min(D for D in absent if D > have[-1]); below = max((D for D in absent if D < have[0]), default=float("nan"))
        ok = abs(trace - 2) < 0.05 and have[-1] < end < above
        row = dict(solution=sol, found_from_D=f"{have[0]:g}", found_to_D=f"{have[-1]:g}", not_found_above_at_D=f"{above:g}", meet_D=f"{end:.4f}", turns_at_meet=f"{turns:.3f}", mean_trace_at_meet=f"{trace:.3f}",
                   not_found_below_at_D="", lower_meet_D="", turns_at_lower_meet="", mean_trace_at_lower_meet="")
        if not np.isnan(below):
            lend, lturns, ltrace = meet(have[1], have[0]); ok &= abs(ltrace - 2) < 0.05 and below < lend < have[0]
            row.update(not_found_below_at_D=f"{below:g}", lower_meet_D=f"{lend:.4f}", turns_at_lower_meet=f"{lturns:.3f}", mean_trace_at_lower_meet=f"{ltrace:.3f}")
        bad += not ok; rows.append(row)
        print(" ".join(f"{k} {v}" for k, v in row.items()), "ok" if ok else "FAIL")
    if bad:
        sys.exit(1)
    if not mut:
        with open(KW["csv"], "w", newline="") as h:
            w = csv.DictWriter(h, list(rows[0]), lineterminator="\n"); w.writeheader(); w.writerows(rows)


class Shifted:
    """control: the background a quarter echo late for the third quarter of the path"""
    def __init__(s, bg):
        s.b = bg

    def __getattr__(s, k):
        return getattr(s.b, k)

    def eval(s, tau, x):
        T = s.Delta / 2
        return s.b.eval(tau + 0.5 * T if 0.5 <= (np.real(tau) / T) % 1 < 0.75 else tau, x)

    def miss(s, tau, x):
        return s.b.miss(tau, x)


def cmd_check():
    """the D 3.5 complex ring from the polar series against the stored ring of the second gauge and against the solved wave at l = 128.
    --mutate=phase (the background a quarter echo late on part of the path), neighbor (the state of D 3.55) or real (a real start) must exit 1"""
    mut = KW.get("mutate"); assert mut in (None, "phase", "neighbor", "real"), mut
    os.makedirs(KW["out"], exist_ok=True); KW["terms"] = "90"; D = 3.5
    bg = load(window_file(os.path.join(KW["raw"], f"I1231-macm3/states/lift1231_D{3.55 if mut == 'neighbor' else D:.4f}_M192"), KW["out"], 0.18, 160))
    if mut == "phase":
        bg = Shifted(bg)
    start = np.array([0.094619 - 0.014231j, -0.896872 + 0.044495j])
    if mut == "real":
        start = start.real
    if mut == "neighbor":
        start = np.array([0.101941 - 0.023409j, -0.913527 + 0.075311j])   # its own ring, so that the comparisons are what fails
    try:
        r = newton(bg, start, 0.0, 400)
    except np.linalg.LinAlgError:
        r = None
    fails = []

    def check(name, ok, detail):
        print(("PASS " if ok else "FAIL ") + f"{name}: {detail}", flush=True)
        if not ok:
            fails.append(name)

    check("ring", r is not None, "Newton closes the ray" if r is not None else "no closed ray from this start")
    if r is not None:
        with open(os.path.join(HERE, "ring_map_complex.csv")) as h:
            ref = [v for v in csv.DictReader(h) if v["gauge"] == "rt" and abs(float(v["D"]) - D) < 1e-9][-1]
        cx = lambda k: complex(float(ref[k + "_re"]), float(ref[k + "_im"]))
        dt, dn = abs(r["trace"] - cx("trace")), abs(r["turns"] - cx("turns"))
        check("second gauge", dt < 0.01 and dn < 2e-5, f"trace differs by {dt:.2e} (bar 0.01), turns by {dn:.2e} (bar 2e-5)")
        check("determinant", abs(r["det"] - 1) < 1e-6, f"|det - 1| = {abs(r['det'] - 1):.1e}")
        with open(KW["waves"]) as h:
            solved = [float(v["re"]) for v in csv.DictReader(h) if v["l"] == "128" and abs(float(v["D"]) - D) < 1e-9][-1]
        miss = ring_rate(D, 128, bg.Delta, r["turns"], r["trace"]).real - solved
        check("solved wave", abs(miss) < 0.005, f"ring rate - solved rate at l = 128 is {miss:+.4f} (bar 0.005)")
    print("FAILED: " + ", ".join(fails) if fails else "all checks passed")
    sys.exit(1 if fails else 0)


# states of the two real rings below D 3.2: (D, where, file); "tree" is this repository, "raw" a clone of choptuik-large-d-raw, "extra" the raw folder of these runs
LOW = [(3.2, "tree", "lowDhm_x0.000625-0.9_D3.2000_M192"), (3.2, "tree", "lowDhm_x0.000625-0.9_D3.2000_M160"),
       (3.175, "tree", "lowDhm_x0.000625-0.9_D3.1750_M192"), (3.15, "tree", "lowDhm_x0.000625-0.95_D3.1500_M256"),
       (3.125, "tree", "lowDhm_x0.000625-0.95_D3.1250_M256"), (3.1125, "raw", "I1231-macm3/states/lift1231_D3.1125_M320"),
       (3.1125, "raw", "I1231-macm3/states/lift1231_D3.1125_M384"), (3.1, "extra", "lift1231_D3.1000_M384"),
       (3.0475, "raw", "I1231-macm3/states/lift1231_D3.0475_M512"), (3.045, "raw", "T82-win/states/lowDhm_x0.000157-0.975_D3.0450_M384"),
       (3.04375, "raw", "T105-win2/states/lowDhm_x0.000157-0.975_D3.0438_M384")]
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
    {"sample": cmd_sample, "interp": cmd_interp, "window": cmd_window, "rates": cmd_rates, "scan": cmd_scan, "ring": cmd_ring, "follow": cmd_follow, "complex": cmd_complex, "bridge": cmd_bridge, "low": cmd_low,
     "beyond": cmd_beyond, "bend": cmd_bend, "growth": cmd_growth, "slope": cmd_slope, "above": cmd_above, "lower": cmd_lower, "check": cmd_check, "pairs": cmd_pairs, "shoot": cmd_shoot, "merger": cmd_merger, "map": cmd_map, "small": cmd_small, "smallnear": cmd_smallnear}[ARGS[0]]()
