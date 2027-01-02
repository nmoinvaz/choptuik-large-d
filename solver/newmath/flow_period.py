#!/usr/bin/env python3
"""Periods of discretely self-similar solutions from the flow of one function (notes/FLOW_PERIOD.md, #1326).

The program is the Rust crate solver/newmath/flow_period (its README has the commands). This script makes its starts and checks its
solutions. Run from the repository's root as `python3 solver/newmath/flow_period.py CMD`.

  start IN OUT [--pieces=20] [--bin=PROGRAM] [--xc=X] [--deg=10] [--x1=A --xs=B --k=K]
                                               a start from a stored state (.rts) or from a saved solution of the Python flow programs
                                               (.npz with h, n, N, X, H); xc: the stored state's innermost element uses its center series
                                               only up to x = xc and is integrated outward from its first node beyond (default: the series
                                               all the way); deg: degree of the fit that gives the series on the cone; x1, xs, k: the
                                               series range of the start's grid
  center FILES... [--mutate=flip|clock]        the pole beside the center's reversal: its distance, its strength against 1/sqrt(D-1),
                                               and K sqrt(D-1); exits 1 when a strength is off by more than 3 %
  table DIR [--write] [--keep]                 from the logs DIR/logs/*.log and the solutions DIR/sol/*.txt: flow_period.csv (the accepted
                                               periods, one row per solution and D), flow_period_solves.csv (one row per solve) and
                                               flow_period_newton.csv (the Newton steps of the solves at D = 6); --keep leaves the rows of
                                               every other solution and D as they are, and the Newton file
  n0 DIR [--write] [--mutate=n0]               flow_period_n0.csv: the solves of one D on grids of several n0; exits 1 unless they agree within 1e-12 from
                                               n0 = 32 on and the coarser ones are off by 1e-7 or more (n0: the coarser ones relabeled 32)
  walk POINTS [--write]                        flow_period_walk6.csv: the walk of solution 6 down in D on the first grid alone, from its points.csv
  cone DIR [--write]                           flow_period_cone.csv: how light rays separate near the past light cone in the accepted solutions
  check [--mutate=period|error|moved|known|pole|bare|floor]  flow_period.csv against flow_period_solves.csv and against the known
                                               periods at D >= 6.25 (bare: no row may do without moved starts; floor: an error under 1e-12)
  smooth [--mutate=stored]                     each period of solution 5 against the polynomial in ln(D - 2) through the 14 nearest others; exits 1
                                               when one from D 6.25 to 6.8 is off by more than 1e-8 (stored: one stored period put in)
  plot [--check]                               flow_period.svg from the tables and flow_period_walk.csv: periods below D = 6 of an earlier run of
                                               solver/rt that kept its start, never in the tables
  selftest [--mutate=edge|field|radius|stored] solves solution 5 at D = 7 from a period 0.1 % too high; exits 1 unless it is 8.27828618524
                                               within 1e-9, and unless the pole and the unused field equation pass (2 minutes on 8 threads)
"""
import csv
import glob
import math
import os
import re
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
KW = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
BIN = os.path.expanduser(KW.get("bin", os.path.join(HERE, "flow_period", "target", "release", "flow_period")))
CHEB = np.polynomial.chebyshev


def points(n):
    return -np.cos(np.pi * np.arange(n) / (n - 1))


def bary(z, f):
    """the polynomial through f at points(len(f)), at each z"""
    w = (-1.0)**np.arange(len(f))
    w[0] /= 2
    w[-1] /= 2
    d = np.atleast_1d(z)[:, None] - points(len(f))
    hit = np.abs(d) < 1e-15
    d[hit] = 1
    c = w / d
    v = c @ f / c.sum(1)
    i, k = np.where(hit)
    v[i] = f[k]
    return v


def primitive(n):
    """the matrix that integrates from the first of points(n)"""
    x = points(n)
    w = (-1.0)**np.arange(n)
    w[0] /= 2
    w[-1] /= 2
    d = x[:, None] - x + np.eye(n)
    D = w / w[:, None] / d
    D -= np.diag(D.sum(1))
    B = D.copy()
    B[0] = np.eye(n)[0]
    inv = np.linalg.inv(B)
    inv[:, 0] = 0
    return D, inv


class Stored:
    """H = phi + (2/n) r phi_r on the light rays u = const of a state of the solver solver/rt, as a function of X = r/R"""
    N = 24  # points in xi between two nodes

    def __init__(s, path):
        import reversal_core as rc
        Q, rt_limit, s.rs, _ = rc.readers()
        from rt_shoot_check import Eqs, unpack_z
        from scipy.integrate import solve_ivp
        st = rt_limit.load_state(path)
        s.D, s.mu, s.Delta = float(st["D"]), st["mu"], st["Delta"]
        s.n, s.h, s.a = s.D - 2, s.Delta / 2, s.Delta / 4 / math.pi
        # at the center the lapse is p(t) exp(-a t) and T = q(t) exp(-a t)
        nq = Q.NQ
        t = 2 * np.pi * np.arange(nq) / nq
        p = np.exp(-.5 * Q.trig(Q.antiderivative(st["f"]["d3"][0.0]), t, 2 * np.pi))
        s.k = np.fft.fftfreq(nq, 1 / nq)
        s.ph = np.fft.fft(p) / nq
        s.qh = s.ph / (s.a - 1j * s.k)
        F = -s.rs.fourier(st["f"]["d4"][0.0], t, True) / 2 * s.series(s.qh, t) / s.series(s.ph, t)
        lnT = np.log(s.series(s.qh, t))
        rate = np.fft.ifft(1j * s.k * np.fft.fft(lnT)).real - s.a
        s.kk = s.k + .5
        s.cph = np.fft.fft(F * rate / math.sqrt(2) * np.exp(-.5j * t)) / nq / (1j * s.kk)  # phi at the center
        head, parts = s.rs.read(path)
        cen, node, _, mu = unpack_z(head, parts)
        eq = Eqs(head["D"], mu, head["M"])
        xi = [0.0] + list(head["nodes"]) + [.988]
        c = (points(s.N) + 1) / 2
        s.x, s.y, s.worst = [], [], 0.0
        for i in range(len(xi) - 1):
            x = xi[i] + (xi[i + 1] - xi[i]) * c
            if i == 0:
                xc = float(KW.get("xc", "inf"))
                y = [None] + [eq.centre(cen, v)[0].reshape(7, -1) for v in x[1:] if v <= xc]
                hi = x[1:][x[1:] > xc]
                if len(hi):
                    b = solve_ivp(eq.rhs, (x[-1], x[len(y) - 1]), node[0].ravel(), method="DOP853", rtol=1e-12, atol=1e-13, t_eval=list(hi[::-1]) + [x[len(y) - 1]])
                    z = list(b.y.T.reshape(-1, 7, head["M"]))
                    s.worst = max(s.worst, np.abs(z[-1] - y[-1]).max())
                    y += z[:-1][::-1]
            else:
                y0 = node[i - 1].reshape(7, -1)
                y = [y0] + list(solve_ivp(eq.rhs, (x[0], x[-1]), y0.ravel(), method="DOP853", rtol=1e-12, atol=1e-13, t_eval=x[1:]).y.T.reshape(-1, 7, head["M"]))
            if i < len(node):
                s.worst = max(s.worst, np.abs(y[-1] - node[i].reshape(7, -1)).max())
            s.x.append(x)
            s.y.append(y)
        cone = Q.cone_rt(st)
        m = len(cone.V)
        s.tc = 2 * np.pi * np.arange(-m, 3 * m) / m
        s.lnR = np.concatenate([cone.u - k * s.h for k in (-1, 0, 1, 2)])
        s.D_, s.I_ = primitive(s.N)

    def series(s, c, t):
        return (np.exp(1j * np.outer(np.atleast_1d(t), s.k)) @ c).real

    def ray(s, clock):
        """ln X (X in the first piece) and H at the points of each piece, on the ray that meets the past light cone at ln R = -clock"""
        t0 = np.interp(clock, -(s.lnR - s.lnR[len(s.lnR) // 4]), s.tc) - math.log(2) / s.mu
        lap = (np.exp(-s.a * t0) * s.series(s.ph, t0))[0]
        f, mu, L, out = s.rs.fourier, s.mu, 0.0, []
        for i, (x, ys) in enumerate(zip(s.x, s.y)):
            plus, qv = np.full(s.N, mu), np.zeros(s.N)
            for j, v in enumerate(x):
                if v > 0:
                    t = np.array([(t0 + math.log1p(v) / mu) % (4 * np.pi)])
                    plus[j] = mu - v * f(ys[j][1], t, False)[0]
                    qv[j] = v * f(ys[j][5], t, True)[0] / plus[j]
            c = (x[-1] - x[0]) / 2
            if i == 0:
                g = np.empty(s.N)
                g[1:] = (plus[1:] / (mu * (1 + x[1:])) - 1) / x[1:]
                g[0] = np.polyfit(x[1:7], g[1:7], 5)[-1]
                a = s.I_ @ (g * c)
                lr = np.r_[-np.inf, math.log(lap / mu) + np.log(x[1:]) + a[1:]]
            else:
                lr = L + s.I_ @ (plus / (x * mu * (1 + x)) * c)
            L = lr[-1]
            out.append((x, lr, qv))
        # from the last point to the cone xi = 1 by polynomials
        x, lr, qv = out[-1]
        z = lambda v: 2 * (v - x[0]) / (x[-1] - x[0]) - 1
        cq, cl = CHEB.chebfit(z(x), qv, 14), CHEB.chebfit(z(x), lr, 14)
        xs = x[-1] + (1 - x[-1]) * (points(s.N) + 1) / 2
        out.append((xs, CHEB.chebval(z(xs), cl), CHEB.chebval(z(xs), cq)))
        lrc, phi, res = out[-1][1][-1], (np.exp(1j * t0 * s.kk) @ s.cph).real, []
        for i, (x, lr, qv) in enumerate(out):
            w = qv / math.sqrt(2)
            if i == 0:
                key = np.r_[0, np.exp(lr[1:] - lrc)]
                p1 = np.r_[0, w[1:] / key[1:]]
                p1[0] = np.polyfit(key[1:8], p1[1:8], 6)[-1]
                g = p1 * (s.D_ @ key)
            else:
                key = lr - lrc
                g = w * (s.D_ @ key)
            p = phi + s.I_ @ g
            phi = p[-1]
            res.append((key, p + 2 / s.n * w))
        return res

    def __call__(s, clock):
        res = s.ray(clock)

        def H(X):
            X = np.minimum(np.atleast_1d(X), 1.0)
            out = np.empty(len(X))
            left = np.ones(len(X), bool)
            for i, (key, h) in enumerate(res):
                top = key[-1] if i == 0 else math.exp(key[-1])
                m = left & ((X <= top) | (i == len(res) - 1))
                left &= ~m
                if m.any():
                    v = X[m] if i == 0 else np.log(X[m])
                    lo, hi = np.full(len(v), -1.0), np.ones(len(v))
                    for _ in range(54):
                        mid = (lo + hi) / 2
                        up = bary(mid, key) < v
                        lo, hi = np.where(up, mid, lo), np.where(up, hi, mid)
                    out[m] = bary((lo + hi) / 2, h)
            return out
        return H


class Saved:
    """a solution saved by the Python flow programs: X and H of each piece, domains of N points (the first in X, the others in ln X)"""

    def __init__(s, path):
        z = np.load(path, allow_pickle=True)
        s.n, s.h, s.N = float(z["n"]), float(z["h"]), int(z["N"])
        s.X, s.H = [np.asarray(v, float) for v in z["X"]], [np.asarray(v, float) for v in z["H"]]
        s.S, s.D = len(s.H), s.n + 2

    def __call__(s, clock):
        j = clock / s.h * s.S
        if abs(j - round(j)) > 1e-9:
            sys.exit(f"this file has {s.S} pieces: ask for --pieces={s.S}")
        X, H = s.X[round(j)], s.H[round(j)]

        def f(x):
            x = np.minimum(np.atleast_1d(x), 1.0)
            out = np.empty(len(x))
            for a in range(0, len(X) - 1, s.N - 1):
                b = slice(a, a + s.N)
                g = (lambda v: v) if a == 0 else np.log
                m = (x <= X[b][-1] * (1 + 1e-14)) & ((x > X[a]) | (a == 0))
                if m.any():
                    lo, hi = g(X[a]) if a else 0.0, g(X[b][-1])
                    out[m] = bary(2 * (g(x[m]) - lo) / (hi - lo) - 1, H[b])
            return out
        return f


def start(src, out):
    s = Stored(src) if src.endswith(".rts") else Saved(src)
    S = int(KW.get("pieces", getattr(s, "S", 20)))
    g = subprocess.run([BIN, "grid", f"d={s.D!r}", "j=14", *(f"{k}={KW[k]}" for k in ("x1", "xs", "k") if k in KW)], capture_output=True, text=True, check=True).stdout.split("\n")
    X = np.array([float(v) for v in g[2:] if v])
    spec = g[0].split()
    xs, K = float(spec[7]), int(spec[8])
    rows = ["flow 1", f"{s.D - 2!r} 0", f"{float(s.h)!r} 0 {S}", g[0]]
    deg = int(KW.get("deg", "10"))
    w = float(KW.get("yw", ".2"))
    y = -w - w * np.cos(np.pi * np.arange(6 * deg) / (6 * deg - 1))
    for j in range(S):
        f = s(j * s.h / S)
        c = CHEB.chebfit(y / w + 1, f(np.exp(y)), deg)  # near the cone a polynomial in ln X, as Taylor coefficients
        p = np.polynomial.Chebyshev(c, domain=[-2 * w, 0]).convert(kind=np.polynomial.Polynomial, domain=[-1, 1], window=[-1, 1]).coef
        b = np.zeros(K + 1)
        b[:len(p)] = p * xs**np.arange(len(p))
        rows += [g[1]] + [f"{float(v)!r} 0" for v in np.r_[f(X), b]]
    open(out, "w").write("\n".join(rows) + "\n")
    print(f"{out}: D {s.D:g}, period {2 * s.h:.12f}, {S} pieces")


def center(path):
    """ln T (T the proper time left) and F = sqrt2 dphi/dln T at the center on a uniform grid over a whole period, and half of it"""
    from scipy.interpolate import make_interp_spline
    head = open(path).read(400).split("\n")
    D, h, S = float(head[1].split()[0]) + 2, float(head[2].split()[0]), int(head[2].split()[2])
    t = np.array([[float(v) for v in r.split()] for r in subprocess.run([BIN, "track", path], capture_output=True, text=True, check=True).stdout.split("\n") if r])
    s, p, g1 = t[:, 0], t[:, 1], t[:, 2]
    if KW.get("mutate") == "clock":
        g1 = np.full_like(g1, g1.mean())
    # du/ds = 2 R/g1 with R = exp(-s): e^s du/ds repeats after h, so T e^s = int_0^inf 2 exp(-x)/g1(s + x) dx does too
    n = 8192
    x = np.arange(n) * h / n
    per = lambda f, sg: make_interp_spline(np.r_[s - h, s, s + h, 2 * h], np.r_[sg * f, f, sg * f, f[0]], k=5)
    a = per(2 / g1, 1)(x)
    k = np.fft.fftfreq(n, 1 / n) * 2 * math.pi / h
    Te = np.fft.ifft(np.fft.fft(a) / (1 - 1j * k)).real
    F = -math.sqrt(2) * per(p, -1)(x) * Te
    lnT = np.log(Te) - x
    o = np.argsort(np.r_[lnT, lnT - h])
    v = np.r_[F, -F][o]
    w = np.r_[lnT, lnT - h][o]
    sp = make_interp_spline(np.r_[w - 2 * h, w, w + 2 * h], np.r_[v, v, v], k=5)
    u = lnT.max() - np.arange(n) * 2 * h / n
    return D, h, u, sp(u), t


def pole(D, h, u, F):
    """distance and strength of the pole nearest the real axis with |residue| near 1/sqrt(D-1), and K sqrt(D-1)"""
    from scipy.interpolate import AAA
    r = AAA(np.exp(1j * np.pi * u[::4] / h), F[::4].astype(complex), rtol=1e-6, max_terms=80)
    z, c = r.poles(), r.residues()
    m = np.abs(z) > 1e-8
    L, c = np.log(z[m]) * h / (1j * np.pi), c[m] / z[m] * h / (1j * np.pi)
    q = sorted((v.imag, abs(e) * math.sqrt(D - 1)) for v, e in zip(L, c) if 1e-6 < v.imag < .6 and abs(abs(e) * math.sqrt(D - 1) - 1) < .15)
    if not q:
        return float("nan"), float("nan"), float("nan")
    y = np.r_[F, F[:2]]
    top = [y[i] for i in range(1, len(F) + 1) if y[i] > y[i - 1] and y[i] >= y[i + 1] and y[i] > .4 * F.max()]
    return q[0][0], q[0][1], q[0][0] * math.sqrt(max(top) * min(top) * (D - 1))


def centers(paths):
    ok = True
    for p in paths:
        D, h, u, F, t = center(p)
        if KW.get("mutate") == "flip":
            F = np.abs(F)
        d, st, K = pole(D, h, u, F)
        ok &= abs(st - 1) < .03
        print(f"{os.path.basename(p)}: D {D:g} period {2 * h:.10f} pole at {d:.5f} strength x sqrt(D-1) {st:.4f} K sqrt(D-1) {K:.4f} largest q^2 on the cone {t[:, 3].max():.8f}")
    return ok


FIELDS = ["solution", "D", "start", "start_period", "n0", "nn", "nf", "jn", "wn", "wf", "x1", "xs", "k", "pieces", "rtol", "cfl", "period", "residual", "last_step", "steps", "solution_file"]
BEST = ["solution", "D", "period", "error", "solves", "grids", "pieces", "moved_starts", "stored", "stored_method", "stored_error", "new_minus_stored", "residual", "unused_equation", "pole", "strength", "K", "largest_q2"]
NEWTON = ["run", "step", "period"]
CONE = ["solution", "D", "kappa", "ray_factor", "rough_growth", "exponent"]
N0 = ["solution", "D", "n0", "nn", "nf", "k", "rtol", "cfl", "start_period", "period", "residual", "less_finest"]
WALK = ["solution", "D", "period", "grid", "pieces", "start_residual", "miss", "iterations"]
# these rest on two grids without a start moved to each side, and their error is at least FLOOR
TWO_GRIDS = {(4, float(d)) for d in "5.39 5.5 5.6 5.7 5.8 5.9 6 6.1 6.2 6.35 6.5 6.6 6.65 6.8 7 7.2 7.4 7.5 8".split()}
FLOOR = "1e-12"
KNOWN = {(5, 7.5): "7.5087868349211", (5, 7.0): "8.2782861852458", (5, 6.6): "9.0317519486929", (5, 6.25): "9.8186308576636"}  # inner_conv/log_colloc.py --exact, raw I1326-s5exact-win2
TAILS = {7.5: 2e-10, 7.0: 2e-11, 6.6: 1e-11, 6.25: 6e-13}  # the harmonics' tail of those solves
MOVED = 1e-3  # a start counts as moved when its period is at least this far from the end
STORED = os.path.join(HERE, "..", "..", "hp", "data", "solutions_all_D.csv")


def read_log(path):
    """one solve from its log, or None when it did not converge; the log's name is s<solution>_<D>_<grid>_<start>"""
    t = open(path).read()
    end = re.search(r"^SOLVED D \S+ period (\S+) (\S+)", t, re.M)
    name = re.match(r"s(\d+)_([\d.]+)_([^.]*)(?:\.log)$", os.path.basename(path))
    if not end or not name:
        return None
    first = t.split("\n")[0]
    g = dict(re.findall(r"(\w+): ([\d.]+)", first))
    row = {"solution": int(name[1]), "D": name[2], "start": name[3], "start_period": re.search(r"start period (\S+)", first)[1], "period": end[1], "solution_file": os.path.basename(end[2])}
    row.update({k: g[k] for k in ("n0", "nn", "nf", "jn", "wn", "wf", "x1", "xs", "k")})
    row.update(pieces=re.search(r"pieces (\d+)", first)[1], rtol=re.search(r"rtol (\S+)", first)[1], cfl=(re.search(r"cfl (\S+)", first) or [0, "5"])[1])
    its = re.findall(r"(?:-> |same matrix: residual )(\S+) .*?next (\S+)", t)
    row.update(residual=its[-1][0], last_step=its[-1][1], steps=len(its))
    return row


def table(folder):
    from decimal import Decimal
    rows = [r for r in map(read_log, sorted(glob.glob(os.path.join(folder, "logs", "*.log")))) if r]
    for r in rows:
        r["start_period"], r["period"] = f"{float(r['start_period']):.9f}", str(round(Decimal(r["period"]), 16))
    rows.sort(key=lambda r: (r["solution"], float(r["D"]), int(r["nn"]), r["start"]))
    old = {}
    for r in csv.DictReader(open(STORED)):
        if r["best"] == "1" and r["method"] != "flow":
            old[int(r["solution"]), float(r["D"])] = r
    # a D that is in flow_period.csv keeps the value it was compared with, since the best row there is now this program's
    for r in csv.DictReader(open(os.path.join(HERE, "flow_period.csv"))):
        if r["stored"]:
            old[int(r["solution"]), float(r["D"])] = {"Delta": r["stored"], "method": r["stored_method"], "error": r["stored_error"]}
    best = []
    for key in sorted({(r["solution"], float(r["D"])) for r in rows}):
        q = [r for r in rows if (r["solution"], float(r["D"])) == key]
        top = max(q, key=lambda r: (int(r["nn"]), int(r["nf"])))
        p = [Decimal(r["period"]) for r in q]
        both = all(any(x * (float(r["start_period"]) - float(top["period"])) >= MOVED for r in q) for x in (1, -1))
        if len({(r["nn"], r["nf"]) for r in q}) < 2 or not (both or key in TWO_GRIDS):
            print(f"solution {key[0]} D {key[1]:g}: not accepted yet (two grids, and starts moved to both sides), {top['period']}")
            continue
        moved = sorted(f"{float(r['start_period']) - float(top['period']):+.0e}" for r in q if abs(float(r["start_period"]) - float(top["period"])) >= MOVED)
        path = os.path.join(folder, "sol", top["solution_file"])
        D, h, u, F, t = center(path)
        d, st, K = pole(D, h, u, F)
        meter = subprocess.run([BIN, "constraint", path], capture_output=True, text=True, check=True).stdout.split()[-1]
        # the spread, or the distance from an independent period where that is larger
        error = max([max(p) - min(p)] + ([] if both else [Decimal(FLOOR)]) + [abs(Decimal(top["period"]) - Decimal(KNOWN[key])) for _ in range(key in KNOWN)])
        s = old.get(key)
        best.append(dict(zip(BEST, (key[0], f"{key[1]:g}", top["period"], f"{error:.1e}", len(q), len({(r["n0"], r["nn"], r["nf"]) for r in q}),
                                    " ".join(sorted({r["pieces"] for r in q})), " ".join(moved) or "no",
                                    *((s["Delta"], s["method"], s["error"], f"{Decimal(top['period']) - Decimal(s['Delta']):.2e}") if s else ("",) * 4),
                                    top["residual"], meter, f"{d:.5f}", f"{st:.4f}", f"{K:.4f}", f"{t[:, 3].max():.8f}"))))
    newton = []
    for path in sorted(glob.glob(os.path.join(folder, "logs", "s5_6_*.log"))):
        t = open(path).read()
        p = [re.search(r"start period (\S+)", t)[1]] + re.findall(r"period (\S+) next", t)
        newton += [dict(zip(NEWTON, (os.path.basename(path)[5:-4], i, f"{float(v):.13f}"))) for i, v in enumerate(p)]
    for name, f, r in (("flow_period_solves.csv", FIELDS, rows), ("flow_period.csv", BEST, best), ("flow_period_newton.csv", NEWTON, newton)):
        if "keep" in KW:
            if name == "flow_period_newton.csv":
                continue
            new = {(str(x["solution"]), float(x["D"])) for x in rows}
            r = sorted([x for x in csv.DictReader(open(os.path.join(HERE, name))) if (x["solution"], float(x["D"])) not in new] + r,
                       key=lambda x: (int(x["solution"]), float(x["D"]), int(x.get("nn") or 0), x.get("start", "")))
        if "write" in KW:
            with open(os.path.join(HERE, name), "w", newline="") as o:
                w = csv.DictWriter(o, f, lineterminator="\n")
                w.writeheader()
                w.writerows(r)
    for r in best:
        print(" ".join(f"{k}={r[k]}" for k in BEST))
    return True


def n0(folder):
    """the solves of one (solution, D) on grids of several n0 (flow_period_n0.csv): with n0 below 32 the period is off by at least 1e-7, from 32 on
    the solves agree within 1e-12 whatever their nn, nf, k, rtol, cfl or start; exits 1 when not"""
    from decimal import Decimal
    rows = [r for r in map(read_log, sorted(glob.glob(os.path.join(folder, "logs", "*.log")))) if r]
    edge = 20 if KW.get("mutate") == "n0" else 32
    ref = Decimal(max(rows, key=lambda r: (int(r["n0"]), int(r["nn"]), int(r["nf"])))["period"])
    rows.sort(key=lambda r: (int(r["n0"]), int(r["nn"]), int(r["nf"]), int(r["k"]), r["rtol"], r["cfl"], float(r["start_period"])))
    out = [dict(zip(N0, (r["solution"], r["D"], r["n0"], r["nn"], r["nf"], r["k"], r["rtol"], r["cfl"], f"{float(r['start_period']):.9f}", str(round(Decimal(r["period"]), 16)),
                         r["residual"], f"{Decimal(r['period']) - ref:+.2e}"))) for r in rows]
    fine = [abs(Decimal(r["period"]) - ref) for r in rows if int(r["n0"]) >= edge]
    coarse = [abs(Decimal(r["period"]) - ref) for r in rows if int(r["n0"]) < edge]
    for r in out:
        print(" ".join(f"{k}={v}" for k, v in r.items()))
    if "write" in KW:
        with open(os.path.join(HERE, "flow_period_n0.csv"), "w", newline="") as o:
            w = csv.DictWriter(o, N0, lineterminator="\n")
            w.writeheader()
            w.writerows(out)
    ok = bool(fine) and bool(coarse) and max(fine) < Decimal("1e-12") and min(coarse) >= Decimal("1e-7")
    print(f"n0 from {edge}: {len(fine)} solves within {max(fine):.1e}; n0 below {edge}: {len(coarse)} solves", *([f"off by {min(coarse):.1e} to {max(coarse):.1e}"] if coarse else []), "PASS" if ok else "FAIL")
    return ok


def walk(path):
    from decimal import Decimal
    rows = [dict(zip(WALK, (6, r["D"], str(round(Decimal(r["period"]), 16)), "20/24/18", r["pieces"], r["start_residual"], r["miss"], r["iterations"]))) for r in csv.DictReader(open(path))]
    rows.sort(key=lambda r: float(r["D"]))
    if "write" in KW:
        with open(os.path.join(HERE, "flow_period_walk6.csv"), "w", newline="") as o:
            w = csv.DictWriter(o, WALK, lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
    for r in rows:
        print(" ".join(f"{k}={v}" for k, v in r.items()))
    return True


def cone(folder):
    """kappa = int (1 - q^2) ds over half a period on the cone: ln X of a ray near the cone grows by exp(kappa), a rough error by
    exp(n h/2 - kappa); a function ~ |ln X|^p repeats itself for p = n h/(2 kappa) - 1"""
    out = []
    for r in csv.DictReader(open(os.path.join(HERE, "flow_period.csv"))):
        t = max(glob.glob(os.path.join(folder, "sol", f"s{r['solution']}_{r['D']}_G*.txt")), key=os.path.getsize)
        D, h, u, F, t = center(t)
        s, q2, n = np.r_[t[:, 0], h], np.r_[t[:, 3], t[0, 3]], D - 2
        kappa = ((1 - q2[1:]) + (1 - q2[:-1])) @ np.diff(s) / 2
        out.append(dict(zip(CONE, (r["solution"], r["D"], f"{kappa:.4f}", f"{math.exp(kappa):.3f}", f"{math.exp(n * h / 2 - kappa):.2e}", f"{n * h / 2 / kappa - 1:.2f}"))))
        print(" ".join(f"{k}={v}" for k, v in out[-1].items()))
    if "write" in KW:
        with open(os.path.join(HERE, "flow_period_cone.csv"), "w", newline="") as o:
            w = csv.DictWriter(o, CONE, lineterminator="\n")
            w.writeheader()
            w.writerows(out)
    return True


def check():
    from decimal import Decimal
    mut, ok = KW.get("mutate"), True
    rows = list(csv.DictReader(open(os.path.join(HERE, "flow_period.csv"))))
    solves = list(csv.DictReader(open(os.path.join(HERE, "flow_period_solves.csv"))))
    if mut in ("period", "error", "moved", "pole"):
        rows[0].update({"period": {"period": str(Decimal(rows[0]["period"]) + Decimal("1e-8"))}, "error": {"error": "1e-30"}, "moved": {"moved_starts": "no"}, "pole": {"strength": "1.1"}}[mut])
    if mut == "floor":
        next(r for r in rows if r["moved_starts"] == "no")["error"] = "5e-13"
    known = {k: str(Decimal(v) + Decimal("1e-7")) if mut == "known" else v for k, v in KNOWN.items()}
    for r in rows:
        key = r["solution"], float(r["D"])
        q = [s for s in solves if (s["solution"], float(s["D"])) == key]
        p = [Decimal(s["period"]) for s in q]
        far = [s for s in q if abs(float(s["start_period"]) - float(r["period"])) >= MOVED]
        moved = [] if r["moved_starts"] == "no" else r["moved_starts"].split()
        both = "+" in r["moved_starts"] and "-" in r["moved_starts"].replace("e-", "e")
        two = (int(r["solution"]), float(r["D"])) in TWO_GRIDS and mut != "bare"
        tests = {"period is one of its solves": Decimal(r["period"]) in p, "error covers the solves": max(abs(v - Decimal(r["period"])) for v in p) <= Decimal(r["error"]) * Decimal("1.06"),
                 "at least two grids": len({(s["nn"], s["nf"]) for s in q}) >= 2, "starts moved to both sides": len(moved) == len(far) and (both or two),
                 "error at least 1e-12 without them": both or Decimal(r["error"]) >= Decimal(FLOOR),
                 "residual": float(r["residual"]) < 1e-13, "pole": abs(float(r["strength"]) - 1) < .03}
        k = known.get((int(r["solution"]), float(r["D"])))
        if k:
            miss = abs(Decimal(k) - Decimal(r["period"]))
            tests["known period within 1e-9"] = miss < Decimal("1e-9")
            tests["error covers the known period"] = miss <= Decimal(r["error"]) * Decimal("1.06")
        bad = [n for n, t in tests.items() if not t]
        ok &= not bad
        print(f"solution {r['solution']} D {r['D']}: {r['period']} +- {r['error']}" + (f", known {Decimal(r['period']) - Decimal(k):+.1e}" if k else "") + ("  FAIL: " + ", ".join(bad) if bad else ""))
    print("PASS" if ok else "FAIL")
    return ok


def smooth():
    """a period that misses the smooth curve through its neighbors is wrong; the other way round this test says nothing"""
    import mpmath as mp
    mp.mp.dps, ok = 40, True
    R = {mp.mpf(r["D"]): r for r in csv.DictReader(open(os.path.join(HERE, "flow_period.csv"))) if r["solution"] == "5"}
    T = {D: mp.mpf(r["stored"] if KW.get("mutate") == "stored" and r["D"] == "6.5" else r["period"]) for D, r in R.items()}

    def through_others(D):
        # the 14 nearest: through all of them the errors of the far ones grow to 1e-8 near D 6.8
        x = {d: mp.log(d - 2) for d in sorted((d for d in T if d != D), key=lambda d: abs(mp.log((d - 2) / (D - 2))))[:14]}
        return mp.fsum(T[d] * mp.fprod((mp.log(D - 2) - b) / (a - b) for e, b in x.items() if e != d) for d, a in x.items())
    for D, r in sorted(R.items()):
        line = through_others(D)
        inner = mp.mpf("6.25") <= D <= mp.mpf("6.8")
        bad = inner and abs(T[D] - line) > 1e-8
        ok &= not bad
        print(f"D {r['D']:>6}: period less the curve {float(T[D] - line):+.1e}" + (f", stored period less the curve {float(mp.mpf(r['stored']) - line):+.1e}" if r["stored"] else "") + ("  FAIL" if bad else "" if inner else "  (near an end, not judged)"))
    print("PASS" if ok else "FAIL")
    return ok


def plot():
    sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
    import data_graphs as G
    import solution_colors
    ink, soft = G.INK, G.INK_SOFT
    C = solution_colors.ramp([1, 2, 3, 4, 5])
    new = list(csv.DictReader(open(os.path.join(HERE, "flow_period_newton.csv"))))
    best = [r for r in csv.DictReader(open(os.path.join(HERE, "flow_period.csv"))) if r["stored"]]
    six = next(r for r in best if r["solution"] == "5" and float(r["D"]) == 6)
    end, old = float(six["period"]), float(six["stored"])
    svg = G.Svg(1100)
    y0 = G.caption(svg, 16, 26, "Solution 5: every start ends at one period, and the older periods below D = 6 leave it",
                   "Left: one dot per Newton step at D = 6. Right: the periods of an older program, one dot per dimension D.")
    t, H = y0 + 52, 430
    svg.text(76, t - 12, "D = 6: every start ends at the same period", size=15, fill=ink, weight=700)
    svg.text(640, t - 12, "Below D = 6 the older periods fall behind", size=15, fill=ink, weight=700)
    X, Y = G.axes(svg, 76, t, 430, H, (-.2, 5.2), (10.4622, 10.4698), "Newton step", "period of solution 5 at D = 6", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:.3f}")
    svg.text(X(5.1), Y(end) - 12, f"new: {end:.9f}", size=13, fill=ink, anchor="end")
    svg.text(X(5.1), Y(old) + 40, f"dashed: stored value {old:.6f}", size=13, fill=soft, anchor="end")
    svg.add(f'<line x1="{X(-.2):.1f}" x2="{X(5.2):.1f}" y1="{Y(old):.1f}" y2="{Y(old):.1f}" stroke="{soft}" stroke-width="1.5" stroke-dasharray="6 5"/>')
    for i, (run, label, c) in enumerate((("G1_up", "period 0.003 too high", G.SERIES[1]), ("G1_state", "stored state", G.SERIES[2]), ("G1_dn", "period 0.003 too low", G.SERIES[0]))):
        q = [(int(r["step"]), float(r["period"])) for r in new if r["run"] == run and int(r["step"]) <= 5]
        if not q:
            continue
        q += [(j, q[-1][1]) for j in range(q[-1][0] + 1, 6)]
        svg.add('<polyline fill="none" stroke="%s" stroke-width="2.4" points="%s"/>' % (c, " ".join(f"{X(a):.1f},{Y(b):.1f}" for a, b in q)))
        for a, b in q:
            svg.add(f'<circle cx="{X(a):.1f}" cy="{Y(b):.1f}" r="5.5" fill="{c}" stroke="{G.SURFACE}" stroke-width="1.1"><title>{label}, step {a}: {b:.10f}</title></circle>')
        svg.add(f'<circle cx="{X(2.35):.1f}" cy="{Y(10.4694) + 22 * i:.1f}" r="5.5" fill="{c}"/>')
        svg.text(X(2.35) + 12, Y(10.4694) + 22 * i + 5, "start: " + label, size=13, fill=ink)
    period = {(r["solution"], float(r["D"])): float(r["period"]) for r in csv.DictReader(open(os.path.join(HERE, "flow_period.csv")))}
    pts = [(int(r["solution"]), float(r["D"]), -float(r["new_minus_stored"]), "stored") for r in best if int(r["solution"]) > 3]  # 1 to 3 have one D, under the dot of 4
    pts += [(5, float(r["D"]), float(r["older"]) - period["5", float(r["D"])], "earlier run") for r in csv.DictReader(open(os.path.join(HERE, "flow_period_walk.csv"))) if ("5", float(r["D"])) in period]
    X2, Y2 = G.axes(svg, 640, t, 430, H, (3.9, 8.1), (-.08, .012), "spacetime dimension D", "older period minus new period", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:.2f}")
    svg.line(X2(3.9), Y2(0), X2(8.1), Y2(0), ink, 1.5)
    svg.text(X2(8.05), Y2(0) - 12, "line: the new periods", size=13, fill=ink, anchor="end")
    for k, D, d, what in pts:
        svg.add(f'<circle cx="{X2(D):.1f}" cy="{Y2(d):.1f}" r="6" fill="{C[k]}" stroke="{G.SURFACE}" stroke-width="1.1"><title>solution {k}, D {D:g}, {what}: {d:+.1e}</title></circle>')
    for i, k in enumerate(sorted({p[0] for p in pts})):
        svg.add(f'<circle cx="{X2(6.1):.1f}" cy="{Y2(-.045) + 22 * i:.1f}" r="6" fill="{C[k]}"/>')
        svg.text(X2(6.1) + 12, Y2(-.045) + 22 * i + 5, f"solution {k}", size=13, fill=ink)
    h = G.footnote(svg, ["flow_period_newton.csv, flow_period.csv, flow_period_walk.csv, #1326"], None, ["numerical evidence"], t + H + 60, "https://github.com/nmoinvaz/choptuik-large-d")
    text, out = svg.finish(h), os.path.join(HERE, "flow_period.svg")
    if "check" in KW:
        return open(out).read() == text
    open(out, "w").write(text)
    return True


def selftest():
    mut = KW.get("mutate")
    known, ok = 8.2782861852458, True
    with tempfile.TemporaryDirectory() as tmp:
        out = os.path.join(tmp, "s5_7.txt")
        extra = [f"mutate={mut}"] if mut in ("edge", "field", "radius") else []
        extra.append("it=3")  # enough without a mutation; with the wrong radius many more would follow
        r = subprocess.run([BIN, "solve", os.path.join(HERE, "flow_period", "start_s5_D7.txt"), out, "dh=0.00414", *extra], capture_output=True, text=True)
        print(r.stdout[-400:])
        if r.returncode:
            return False
        p = 2 * float(open(out).read().split()[4])
        if mut == "stored":
            p = 2 * float(open(os.path.join(HERE, "flow_period", "start_s5_D7.txt")).read().split()[4]) * 1.001
        ok &= abs(p - known) < 1e-9
        print(f"period {p:.12f}, known {known}: {p - known:+.1e}")
        for c in (["lin", out], ["constraint", out]):
            q = subprocess.run([BIN, *c], capture_output=True, text=True)
            ok &= q.returncode == 0
            print(q.stdout.strip().split("\n")[-1])
        ok &= float(q.stdout.split()[-1]) < 1e-9
        ok &= centers([out])
    print("PASS" if ok else "FAIL")
    return ok


if __name__ == "__main__":
    sys.exit(not {"start": lambda: start(*ARGS[1:3]) or True, "center": lambda: centers(ARGS[1:]), "table": lambda: table(ARGS[1]), "n0": lambda: n0(ARGS[1]), "walk": lambda: walk(ARGS[1]), "cone": lambda: cone(ARGS[1]), "check": check, "smooth": smooth, "plot": plot, "selftest": selftest}[ARGS[0]]())
