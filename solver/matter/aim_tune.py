#!/usr/bin/env python3
"""aim_tune.py: strength and aim tuned together for a collapse started next to solution 2 at D = 12 (#1331; notes/AIM_TUNE.md).

    aim_tune.py refs   --in=DIR --out=DIR [--J=80]      (reference states of solutions 1 and 2, their maps and growing modes)
    aim_tune.py border --refs=FILE --name=NAME --out=DIR [--sol=2] [--mode=3] [--eps=1e-3] [--J=80] [--cut=0.45] [--margin=1.6]
                       [--bh=0.8] [--tol=1e-15 (dd: 1e-24)] [--aim=T] [--dd] [--mid=P] [--width=W] [--step=S] [--mutate=horizon]   (bisection in p)

    aim_tune.py table  --refs=FILE[,FILE] --dir=DIR [--out=data] [--field=NAME,...]     (CSV files from DIR's runs; distances to the first refs)

    aim_tune.py check  [--data=data] [--mutate=swap|aim|horizon|rate|known]            (exit 1 on a missed bar)

table writes aim_tune_runs.csv (one row per border), aim_tune_zeros.csv (every zero of both ends), aim_tune_bracket.csv (how each
bracket shrank), aim_tune_field.csv (the field at the center, for --field) and aim_tune_refs.csv (the reference states and maps).
The stored ones in data/ are from RAW = I1331-aim12-win2 of choptuik-large-d-raw2:
    aim_tune.py table --refs=RAW/refs/refs_J80.npz,RAW/refs/refs_J60.npz --dir=RAW/runs --field=s2_m2_e1e-3_J80
plot_aim_tune.py draws data/aim_tune.svg from them.

DIR of --in holds s1_c_2.txt and s2_c_2.txt of raw I1331-cutpick-dh370/in/cone (rows r phi S h, first line # R1 value).
The field and the flow are one_strength.py's grid: phi(x) on an outgoing null cone, x = r/s, and the edge r = s is an ingoing
light ray, so the run is the exact domain of dependence of its data.  The field's equation then holds no s and no u.  u is the
central proper time.

The aim.  At every zero of d phi/du at the center the domain is cut to s = C g, with g the central time since the last zero, the
run's own length.  So the frame follows the run's own end point and no end time is chosen.  Cutting a domain of dependence
changes nothing inside it.  After the last zero the edge is a light ray, which reaches the center a margin later than the end
point: a black hole that forms near it is inside the domain.  --aim=T instead holds an end time: the domain is cut to
s <= KAPPA (T - u) throughout (the control with a wrong end point); its border is then between a black hole before T and none.

The state at a zero, with phi(0) taken out and the sign set so that d2 phi/dr2 > 0 at the center, is the canonical state S.  The
map from one zero to the next is one half echo.  The echoing solutions are its fixed points, C g is exp(-Delta/2), and the
eigenvalues of its Jacobian are exp(lambda Delta/2), with no mode of the end time.  The Jacobian is taken on the smooth functions
sum of c_k (T_k(2x - 1) - T_k(-1)), k <= MODES, by the complex step (Squire and Trapp 1998): the polynomial grid multiplies a
single grid point's value by up to 1e5 within one half echo (a short wave focusing at the center), so differences do not serve.

The start field reaches past the light cone by the factor margin, by rational continuation.  Nothing out there can reach the
center before the end point, but the grid is spectral and the field there must be smooth: a join or a damped tail sends a short
wave inward, and it forms a black hole of its own.

The one tuned strength p multiplies the start field by 1 + p.  A run is a black hole when 2m/r^(D-3) passes bh, or breaks down from above BROKE,
and has dispersed when a half echo's largest stays under QUIET.  When the edge has fallen by 1000 since the last cut with no horizon, the run has dispersed if it is under QUIET
then and is "late" otherwise: it collapses later than the domain reaches, and counts with the black holes.
A second zero within SOON of a half echo is a wiggle and does not count.  Below the border a run disperses quietly, with 2m/r never above the solutions' own 0.08.  Above it there are
black holes, and pockets where a pulse with 2m/r up to 0.75 still disperses, so a dispersal that passed PULSE counts as above.
p goes up from -width in steps to the first such run, and that step is bisected.
"""
import json
import os
import sys
import time

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import numpy as np                      # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import one_strength as OS               # noqa: E402

N = OS.N
CUT = 0.45              # C: puts the past light cone of the end point at x = 0.59 in solution 1 and 0.49 in solution 2
MARGIN = 1.6            # how far past solution 2's light cone the start data reaches
KAPPA = 1.15            # the domain over T - u for a held end time: the margin of the start data over solution 2's cone
SOON = 0.08             # a second zero this soon after the last, in half echoes, does not count
FLAT = 0.05             # the field of a dispersed run is this close to a constant (the solutions swing by 0.5)
LAST = 1e-6             # a run with a held end time T ends at T - u = LAST T
PULSE = 0.2             # a dispersal that passed this 2m/r belongs above the border
BH = 0.8                # 2m/r^(D-3) of a black hole: a passing pulse reaches 0.5 and disperses
BROKE = 0.4             # a run that breaks down from above this has collapsed
GONE = np.log(1e-3)     # the domain's fall since the last cut at which the run has dispersed
LATE = 1                # the side of a run whose edge reaches the center while not quiet: 1 with collapse, -1 with dispersal
BLOWN = None            # the side of a held-end run whose field blows up before T with no horizon found
NEAR = 0.1              # the distance under which a state is on a solution (solutions 1 and 2 are 0.6 apart)
NEAR_Q = 0.035          # and the gap ratio's allowed distance from exp(-Delta/2)
HELD = 3                # half echoes on solution 1 for a run to have reached it
QUIET = 0.01            # largest 2m/r over a half echo under which the run has dispersed (the solutions reach 0.055)
FIRST = 0.1             # the first half echo is longer than this, for data on s = 1
MODES = 20              # the smooth functions of the map's Jacobian
DELTA = {1: 2.3891885536406158, 2: 2.902559228038}      # hp/data/solutions_all_D.csv, D 12
RT_RATES = {1: (2.167,), 2: (2.81089499480221, 2.0489209410602074, 1.3643211435287659)}  # notes/WHICH_SOLUTION.md; rt_modes.csv


def frame(f, C, Fz, lsz, gap):
    """the length of the domain after a zero: C times the time since the last zero (aim_tune_d4.py has its own)"""
    return C * gap


live = None             # or live(f, F, ls): the factor to cut the domain by, asked every 20 steps between zeros (aim_tune_d4.py)


class Flow:
    def __init__(s, J=80, c=0.25):
        G = OS.Grid(J)
        s.J, s.x, s.D, s.A1, s.Aw, s.Ap, s.bw = J, G.x, G.D, G.A1, G.Aw, G.Ap, G.w
        s.D0 = G.D[0].copy()
        s.D20 = (G.D @ G.D)[0].copy()
        s.x2 = 2 * G.x ** 2
        s.dt = c * np.diff(G.x).min() * 4

    def rhs(s, F):
        """d/dtau of phi(x), the edge speed w(1) (ds/du = -w(1), du = s dtau) and 2m/r^(D-3)"""
        Fx = s.D @ F
        e = np.exp(s.x2 * (s.A1 @ (Fx * Fx)))
        w = (N - 1) / 2 * (s.Aw @ e)
        ph = N / 2 * (s.Ap @ (w * Fx))
        b = w[-1]
        return ph + (w - b * s.x) * Fx, b, 1 - 2 * w / e

    def step(s, F, ls, u, h):
        k1, b1, mu = s.rhs(F)
        k2, b2, _ = s.rhs(F + h / 2 * k1)
        k3, b3, _ = s.rhs(F + h / 2 * k2)
        k4, b4, _ = s.rhs(F + h * k3)
        s1 = np.exp(ls)
        s2 = np.exp(ls - h / 2 * b1)
        s3 = np.exp(ls - h / 2 * b2)
        s4 = np.exp(ls - h * b3)
        return (F + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4), ls - h / 6 * (b1 + 2 * b2 + 2 * b3 + b4),
                u + h / 6 * (s1 + 2 * s2 + 2 * s3 + s4), mu)

    def cut(s, F, lam):
        """phi on the inner part x <= lam of the domain"""
        return OS.bary(s.x, s.bw, lam * s.x) @ F

    def cen(s, F):
        """d phi/dx at the center"""
        return s.D0 @ F

    def high(s, F):
        """phi as one array of doubles (or complex doubles)"""
        return F

    def load(s, F0, p):
        """(1 + p) F0"""
        return (1 + float(p)) * F0


class DDFlow(Flow):
    """the field in double-double, a (2, J + 1) array of the two parts, by multidouble and one_strength.py's operators (gmpy2).
    u and ln s stay doubles: they set only where the domain is cut, which changes nothing inside it."""

    def __init__(s, J=80, c=0.25, cache=None):
        super().__init__(J, c)
        import multidouble
        s.md = multidouble
        s.g = OS.ddgrid(J, cache)

    def _F(s, F):
        """d/dtau of phi, w at the edge and 2m/r^(D-3)"""
        md, g = s.md, s.g
        xh, xl = md.dd_matvec(g["Dh"], g["Dl"], F[0], F[1])
        qh, ql = md.mul(xh, xl, xh, xl)
        ah, al = md.dd_matvec(g["A1h"], g["A1l"], qh, ql)
        yh, yl = md.mul(g["x2h"], g["x2l"], ah, al)
        eh, el = OS.ddexp(yh, yl)
        wh, wl = md.dd_matvec(g[f"A{N - 2}h"], g[f"A{N - 2}l"], eh, el)
        wh, wl = md.dd_scale(wh, wl, (N - 1) / 2)
        fh, fl = md.mul(wh, wl, xh, xl)
        ph, pl = md.dd_matvec(g[f"A{N // 2 - 1}h"], g[f"A{N // 2 - 1}l"], fh, fl)
        ph, pl = md.dd_scale(ph, pl, N / 2)
        th, tl = md.mul(g["xh"], g["xl"], np.full_like(wh, wh[-1]), np.full_like(wh, wl[-1]))
        vh, vl = md.sub(wh, wl, th, tl)
        vh, vl = md.mul(vh, vl, xh, xl)
        kh, kl = md.add(ph, pl, vh, vl)
        return np.array([kh, kl]), wh[-1], 1 - 2 * wh / eh

    def rhs(s, F):
        k, b, mu = s._F(F)
        return k, b, mu

    def _axpy(s, a, k, F):
        return np.array(s.md.dd_axpy(a, k[0], k[1], F[0], F[1]))

    def step(s, F, ls, u, h):
        k1, b1, mu = s._F(F)
        k2, b2, _ = s._F(s._axpy(h / 2, k1, F))
        k3, b3, _ = s._F(s._axpy(h / 2, k2, F))
        k4, b4, _ = s._F(s._axpy(h, k3, F))
        md = s.md
        ah, al = md.add(k1[0], k1[1], k4[0], k4[1])
        bh, bl = md.add(k2[0], k2[1], k3[0], k3[1])
        total = md.add(ah, al, 2 * bh, 2 * bl)
        s1, s2, s3, s4 = np.exp(ls), np.exp(ls - h / 2 * b1), np.exp(ls - h / 2 * b2), np.exp(ls - h * b3)
        return (s._axpy(h / 6, total, F), ls - h / 6 * (b1 + 2 * b2 + 2 * b3 + b4),
                u + h / 6 * (s1 + 2 * s2 + 2 * s3 + s4), mu)

    def cut(s, F, lam):
        md, g, n = s.md, s.g, s.J + 1
        z = np.zeros(n)
        th, tl = md.mul(np.full(n, float(lam)), z, g["xh"], g["xl"])
        dh, dl = md.sub(np.repeat(th, n), np.repeat(tl, n), np.tile(g["xh"], n), np.tile(g["xl"], n))
        hit = dh == 0
        dh[hit] = 1.0
        qh, ql = md.div(np.tile(g["w"], n), np.zeros(n * n), dh, dl)
        qh, ql, hit = qh.reshape(n, n), ql.reshape(n, n), hit.reshape(n, n)
        for i in np.nonzero(hit.any(axis=1))[0]:
            qh[i], ql[i] = hit[i], 0.0
        top = md.dd_matvec(qh, ql, F[0], F[1])
        bot = md.dd_matvec(qh, ql, np.ones(n), z)
        return np.array(md.div(top[0], top[1], bot[0], bot[1]))

    def cen(s, F):
        return s.md.dd_dot(s.g["Dh"][0], s.g["Dl"][0], F[0], F[1])[0]

    def high(s, F):
        return F[0]

    def load(s, F0, p):
        from gmpy2 import mpfr
        ph = float(p)
        pl = float(p - mpfr(ph))
        z = np.zeros_like(F0)
        F = s.md.dd_axpy(ph, F0, z, F0, z)
        return np.array(s.md.dd_axpy(pl, F0, z, F[0], F[1]))


_FLOWS = {}


def _flow(J):
    if J not in _FLOWS:
        _FLOWS[J] = Flow(J)
    return _FLOWS[J]


def root(f, F, ls, u, h, c0, c1):
    """the fraction of the step at which the center derivative is zero (secant, on the real parts)"""
    a, ca, b, cb = 0.0, c0, 1.0, c1
    for _ in range(12):
        t = b - cb * (b - a) / (cb - ca)
        t = min(max(t, 0.0), 1.0)
        ct = f.cen(f.step(F, ls, u, t * h)[0]).real
        a, ca, b, cb = b, cb, t, ct
        if abs(b - a) < 1e-13 or cb == ca:
            break
    return b


def evolve(f, F, C=CUT, stop_at=None, bh=BH, cutting=True, always=False, aim=None, sample=0, turned=False):
    """one collapse from phi on x in [0, 1] with s = 1 at u = 0.  Returns a dict: why ("collapse", "disperse", "late", "nan", "steps",
    "zeros" after stop_at of them), zeros, end (u at the end), record (every sample steps: u, phi(0), d phi/du at the center,
    largest 2m/r, s).  Each zero: u, ls (of the domain after the cut), S (the canonical state), gap (u since the last zero), peak
    (largest 2m/r since then).  always: cut also when it widens the domain a little (the map must be smooth).  turned: the horizon
    test with its sign turned.  F may be complex (the complex step): every choice is made on the real parts."""
    F = F.copy()
    ls = u = 0.0
    # u counts from the last zero and base holds that zero's time: a half echo of 1e-9 would keep only 7 digits of a time near 1
    base = 0.0
    ls_cut = 0.0
    k = f.rhs(F)[0]
    u_zero = -f.cen(F) / (f.D0 @ f.high(k))            # the data's own zero, one Newton step from u = 0
    if not abs(u_zero) < 0.05:
        u_zero = 0.0
    sign = 0.0
    zeros, record, peak, n, m, top = [], [], 0.0, 0, 0.0, 0.0
    h = f.dt

    def done(why):
        return dict(why=why, zeros=zeros, end=float(np.real(base + u)), top=top, record=record)
    with np.errstate(all="ignore"):
        while True:
            F1, ls1, u1, mu = f.step(F, ls, u, h)
            m, before = mu.real.max(), m
            if not (np.isfinite(m) and np.isfinite(f.high(F1)).all()):
                # outgoing null coordinates cannot pass a horizon: the field blows up close to one
                return done("collapse" if before > BROKE and not turned else "nan")
            peak, top = max(peak, m), max(top, m)
            if (-m if turned else m) > bh:
                return done("collapse")
            if ((ls1 - ls_cut).real < GONE) if aim is None else aim - (base + u1).real < LAST * aim:
                # the edge is about to reach the center with no horizon: a run that is not quiet collapses later than that
                return done("disperse" if m < QUIET or aim is not None else "late")
            if n > 600_000:
                return done("steps")
            if sample and n % sample == 0:
                record.append(((base + u).real, f.high(F)[0].real, f.cen(F).real * np.exp(-ls.real), m, np.exp(ls.real)))
            c1 = f.cen(F1).real
            if sign and c1 * sign < 0:
                th = root(f, F, ls, u, h, f.cen(F).real, c1)
                Fz, lsz, uz, _ = f.step(F, ls, u, th * h)
                if np.iscomplexobj(F):                      # the zero's own derivative
                    th = th - (f.D0 @ Fz) / (h * (f.D0 @ f.rhs(Fz)[0]))
                    Fz, lsz, uz, _ = f.step(F, ls, u, th * h)
                if not zeros and (uz - u_zero).real < FIRST:     # still the data's own zero
                    sign = -sign
                    u_zero = uz
                    F, ls, u = F1, ls1, u1
                    n += 1
                    continue
                if zeros and (uz - u_zero).real < SOON * zeros[-1]["gap"].real:      # a wiggle, not a half echo
                    sign = -sign
                    F, ls, u = F1, ls1, u1
                    n += 1
                    continue
                if peak < QUIET and np.abs(f.high(F) - f.high(F)[0]).max() < FLAT:
                    return done("disperse")
                dom = frame(f, C, Fz, lsz, uz - u_zero)
                lam = dom / np.exp(lsz)
                if cutting and aim is None and (lam.real < 1 or always):
                    Fz = f.cut(Fz, lam)
                    lsz = lsz + np.log(lam)
                    ls_cut = lsz
                H = f.high(Fz)
                sz = np.sign((f.D20 @ H).real)
                zeros.append(dict(u=base + uz, ls=lsz, S=sz * (H - H[0]), gap=uz - u_zero, peak=peak, dom=dom))
                base, u_zero, peak = base + uz, 0.0, 0.0
                sign = -sign
                n += 1
                if stop_at and len(zeros) >= stop_at:
                    return done("zeros")
                F, ls, u, _ = f.step(Fz, lsz, 0.0, (1 - th.real) * h)
                continue
            if not sign and n > 8:
                sign = np.sign(c1)
            F, ls, u = F1, ls1, u1
            n += 1
            if (aim is not None or (live is not None and cutting)) and n % 20 == 0:
                lam = KAPPA * (aim - (base + u).real) / np.exp(ls.real) if aim is not None else live(f, F, ls)
                if 0 < lam.real < 1:
                    F = f.cut(F, lam)
                    ls = ls + np.log(lam)
                    ls_cut = ls_cut + np.log(lam)       # GONE is for the edge's own approach to the center


def half_map(args):
    """the canonical state one zero later, and the scale ratio exp(-Delta/2) of the half echo"""
    J, C, S = args
    r = evolve(_flow(J), S, C, stop_at=1, always=True)
    if r["why"] != "zeros":
        raise RuntimeError(f"the map's run ended in {r['why']}")
    z = r["zeros"][0]
    return z["S"], z["dom"]


def basis(f, modes=MODES):
    """the smooth functions (J + 1, modes) and the least-squares projection onto them"""
    B = np.polynomial.chebyshev.chebvander(2 * f.x - 1, modes)[:, 1:]
    B = B - B[0]
    return B, np.linalg.pinv(B)


def jacobian(J, C, S, ex, modes=MODES, h=1e-30):
    """P DM B by the complex step: exact to rounding, however large the map's transient gain"""
    B, P = basis(_flow(J), modes)
    jobs = [(J, C, S + 1j * h * B[:, k]) for k in range(B.shape[1])]
    out = list(ex.map(half_map, jobs))
    return np.array([P @ (M.imag / h) for M, _ in out]).T


def data(path, f, s0=1.0):
    """phi of a data file on x in [0, 1] with the edge at s0 times its R1, by 12-point Lagrange"""
    R1 = float(next(l for l in open(path, encoding="utf-8") if l.startswith("# R1")).split()[2])
    B = np.loadtxt(path, comments="#").T
    return OS.at(B, B[1], s0 * R1 * f.x)


def cone_x(f, S, C):
    """where the past light cone of the end point sits in a solution's canonical state: the ray that returns to itself after
    one half echo (secant in its start)"""
    z = evolve(f, S, C, stop_at=1, always=True)["zeros"][0]

    def speed(G, y):
        Fx = f.D @ G
        w = (N - 1) / 2 * (f.Aw @ np.exp(f.x2 * (f.A1 @ (Fx * Fx))))
        return -(OS.bary(f.x, f.bw, np.array([y])) @ w)[0] + w[-1] * y

    def back(x0):
        F, x, ls, u = S.copy(), x0, 0.0, 0.0
        h = f.dt
        while True:
            F1, ls1, u1, _ = f.step(F, ls, u, h)
            k1 = speed(F, x)
            k2 = speed(F1, x + h * k1)
            x1 = x + h / 2 * (k1 + k2)
            if u1 >= z["u"]:
                t = (z["u"] - u) / (u1 - u)
                return (x + t * (x1 - x)) * np.exp(ls + t * (ls1 - ls) - z["ls"]) - x0
            F, x, ls, u = F1, x1, ls1, u1
    a, b = 0.95, 1.0
    fa, fb = back(a), back(b)
    for _ in range(12):
        t = b - fb * (b - a) / (fb - fa)
        a, fa, b, fb = b, fb, t, back(t)
        if abs(b - a) < 1e-8:
            break
    return float(b)


def refs(kw):
    """the states of solutions 1 and 2 at a zero, from their data with the edge on the light cone of their end point"""
    from concurrent.futures import ProcessPoolExecutor
    J = int(kw.get("J", 80))
    f = _flow(J)
    os.makedirs(kw["out"], exist_ok=True)
    out = dict(J=J)
    with ProcessPoolExecutor(int(kw.get("procs", 6))) as ex:
        for k, zi in ((1, 2), (2, 1)):
            F = data(os.path.join(kw["in"], f"s{k}_c_2.txt"), f)
            z = evolve(f, F, stop_at=zi + 1, cutting=False)["zeros"][zi]
            S = z["S"]
            C = float(np.exp(z["ls"]) / z["gap"])
            M, lam = half_map((J, C, S))
            x = cone_x(f, S, C)
            D = -2 * np.log(lam)
            print(f"solution {k}: zero {zi}, C {C:.6f}, light cone at x {x:.5f}, max |M(S) - S| {np.abs(M - S).max():.1e}, "
                  f"Delta {D:.7f} (stored {DELTA[k]:.7f}, off {D - DELTA[k]:+.1e}), largest phi {np.abs(S).max():.5f}", flush=True)
            r = evolve(f, S, C, stop_at=1, always=True, sample=1)
            q = np.exp(-D / 2)
            T = q / (1 - q) / C
            out[f"amp{k}"] = max((T - row[0]) * abs(row[2]) for row in r["record"])
            print(f"  largest (T - u) |d phi/du| at the center {out[f'amp{k}']:.5f}", flush=True)
            for modes in (MODES, MODES + 4):
                A = jacobian(J, C, S, ex, modes)
                w, v = np.linalg.eig(A)
                order = np.argsort(-np.abs(w))
                w, v = w[order], v[:, order]
                print(f"  map on {modes} smooth functions: largest factors "
                      + " ".join(f"{e.real:.4g}" + (f"{e.imag:+.4g}i" if e.imag else "") for e in w[:4])
                      + " | rates " + " ".join(f"{2 * np.log(abs(e)) / DELTA[k]:.4f}" for e in w[:3]), flush=True)
                if modes == MODES:
                    B = basis(f, modes)[0]
                    V = (B @ v[:, :3]).real
                    out[f"mu{k}"] = w
                    out[f"v{k}"] = np.array([V[:, i] / V[np.abs(V[:, i]).argmax(), i] for i in range(3)])
                else:
                    out[f"mu{k}_more"], out[f"vec{k}"] = w, v
            print("  stored rates " + " ".join(f"{r:.4f}" for r in RT_RATES[k]), flush=True)
            out[f"S{k}"], out[f"C{k}"], out[f"x{k}"], out[f"D{k}"] = S, C, x, D
    np.savez(os.path.join(kw["out"], f"refs_J{J}.npz"), **out)
    return 0


def continued(g, S, xr, y, rtol):
    """S at y = x / xr, y = 1 the past light cone, by the rational approximant of its values on the grid (AAA, Nakatsukasa, Sete
    and Trefethen 2018).  The tolerance is loosened until no pole lies near the segment asked for."""
    from scipy.interpolate import AAA
    for tol in (rtol, 10 * rtol, 100 * rtol, 1000 * rtol):
        a = AAA(g.x / xr, S, rtol=tol)
        p = a.poles()
        if not ((np.abs(p.imag) < 0.05) & (p.real > 0) & (p.real < np.max(y))).any():
            return np.real(a(y))
    raise RuntimeError("the continuation has a pole on the segment")


def start(R, f, sol, mode, eps, margin):
    """phi(x) of solution sol plus eps times its growing mode (1 = fastest), eps relative to the largest phi, on a domain that
    passes the past light cone by the factor margin"""
    S, xr = R[f"S{sol}"], float(R[f"x{sol}"])
    g = _flow(int(R["J"]))
    y = f.x * margin
    F = continued(g, S, xr, y, 1e-9)
    if eps:
        F = F + eps * np.abs(S).max() * continued(g, R[f"v{sol}"][mode - 1], xr, y, 1e-7)
    return F - F[0]


def ends(rl, rh, lo, hi):
    """how the two ends of the bracket compare: their zeros, how many states they share, and where each leaves"""
    zl, zh = rl["zeros"], rh["zeros"]
    shared = 0
    for a, b in zip(zl, zh):
        if not np.abs(a["S"] - b["S"]).max() < 0.01:
            break
        shared += 1
    return dict(width=float(hi - lo), lo=str(lo), hi=str(hi), zeros_lo=len(zl), zeros_hi=len(zh), shared=shared,
                end_lo=rl["end"], end_hi=rh["end"], last_shared=float(zl[shared - 1]["u"]) if shared else 0.0)


def border(kw):
    """bisection in p between collapse and dispersal; the zeros of the two ends are kept"""
    R = np.load(kw["refs"])
    J = int(kw.get("J", R["J"]))
    dd = "dd" in kw
    if dd:
        import gmpy2
        from gmpy2 import mpfr as number
        gmpy2.get_context().precision = OS.PREC
        f = DDFlow(J, cache=os.path.join(kw["out"], "cache"))
    else:
        number, f = float, _flow(J)
    sol, mode, eps = int(kw.get("sol", 2)), int(kw.get("mode", 3)), float(kw.get("eps", 1e-3))
    margin, C, bh, tol = float(kw.get("margin", MARGIN)), float(kw.get("cut", CUT)), float(kw.get("bh", BH)), float(kw.get("tol", 1e-24 if dd else 1e-15))
    aim = float(kw["aim"]) if "aim" in kw else None
    turned = kw.get("mutate") == "horizon"
    F0 = start(R, f, sol, mode, eps, margin)
    out = os.path.join(kw["out"], kw["name"])
    os.makedirs(out, exist_ok=True)
    meta = dict(name=kw["name"], sol=sol, mode=mode, eps=eps, J=J, margin=margin, cut=C, bh=bh, aim=aim, mutate=kw.get("mutate", ""),
                mu_start=float(_flow(J).rhs(F0)[2].max()),
                dd=dd)
    t0 = time.time()
    steps = []

    def one(p):
        r = evolve(f, f.load(F0, p), C, bh=bh, aim=aim, turned=turned)
        side = {"collapse": 1, "late": LATE, "disperse": 1 if r["top"] > PULSE and aim is None else -1,
                "nan": BLOWN if aim is not None else None}.get(r["why"])
        if side is None:
            print(f"{kw['name']}: no border: the run at p {p} ended in {r['why']}")
            failed = f"a run ended in {r['why']}"
            json.dump(dict(meta, steps=steps, failed=failed), open(os.path.join(out, "border.json"), "w"))
            raise SystemExit(1)
        steps.append(dict(p=str(p), why=r["why"], zeros=len(r["zeros"]), end=r["end"], top=float(r["top"])))
        return side, r

    if "mid" in kw:                                   # a bracket around a known border, widened until the ends differ
        mid, w = number(kw["mid"]), float(kw.get("width", 1e-8))
        while True:
            (sl, rl), (sh, rh) = one(mid - w), one(mid + w)
            if sl == -1 and sh == 1:
                break
            if w >= 0.01:
                w = None
                break
            w *= 10
        if w is not None:
            lo, hi = mid - w, mid + w
    else:                                             # the smallest strength that does not disperse: up from -width in steps
        w, step = float(kw.get("width", 0.05)), float(kw.get("step", 5e-4))
        lo, hi = None, None
        p = number(-w)
        while p <= w:
            side, r = one(p)
            if side > 0:
                if lo is not None:
                    hi, rh = p, r
                break
            lo, rl = p, r
            p = p + step
        if hi is None:
            w = None
    if w is None:
        print(f"{kw['name']}: no change of side: {[v['why'] for v in steps[-2:]]}")
        json.dump(dict(meta, steps=steps, failed="no change of side"), open(os.path.join(out, "border.json"), "w"))
        return 1
    log = []
    while hi - lo > tol:
        p = (lo + hi) / 2
        if p in (lo, hi):
            break
        side, r = one(p)
        if side < 0:
            lo, rl = p, r
        else:
            hi, rh = p, r
        log.append(ends(rl, rh, lo, hi))
        if len(log) % 5 == 0:
            e = log[-1]
            # a stopped run resumes with --mid=lo --width=hi-lo
            json.dump(dict(lo=str(lo), hi=str(hi)), open(os.path.join(out, "progress.json"), "w"))
            print(f"{kw['name']}: width {hi - lo:.1e} zeros {e['zeros_lo']} {e['zeros_hi']} shared {e['shared']} "
                  f"[{time.time() - t0:.0f} s]", flush=True)
    for tag, p in (("lo", lo), ("hi", hi)):
        r = evolve(f, f.load(F0, p), C, bh=bh, aim=aim, turned=turned, sample=10)
        z = r["zeros"]
        np.savez_compressed(os.path.join(out, f"{tag}.npz"), p=float(p), p_text=str(p), why=r["why"], end=r["end"], record=np.array(r["record"]),
                            u=np.array([q["u"] for q in z]), s=np.exp([q["ls"] for q in z]), gap=np.array([q["gap"] for q in z]),
                            peak=np.array([q["peak"] for q in z]), S=np.array([q["S"] for q in z]), F0=F0)
        print(f"{kw['name']} {tag}: p {p} {r['why']} at u {r['end']:.9f}, {len(z)} zeros")
    json.dump(dict(meta, steps=steps, bracket=log, lo=str(lo), hi=str(hi), seconds=time.time() - t0),
              open(os.path.join(out, "border.json"), "w"))
    return 0


def aligned(refs, k, z):
    """a zero's state in the frame of solution k (domain C_k g, as the reference), its distance inside the light cone relative to
    the reference's largest phi, and the coefficients on the modes of the reference's map.  z is (S, s, gap)."""
    S, dom, gap = z
    g, Sk, C, xr = _flow(len(S) - 1), refs[f"S{k}"], float(refs[f"C{k}"]), float(refs[f"x{k}"])
    gr = _flow(len(Sk) - 1)
    m = C * gap / dom
    if not m <= 1.0000001:
        return np.nan, None
    A = OS.bary(g.x, g.bw, m * gr.x) @ S
    d = A - Sk
    vec = refs[f"vec{k}"]
    coef = np.linalg.solve(vec, basis(gr, len(vec))[1] @ d)
    return np.abs(d[gr.x <= xr]).max() / np.abs(Sk).max(), coef


def load_end(out, name, tag):
    z = np.load(os.path.join(out, name, f"{tag}.npz"))
    return {k: z[k] for k in z.files}


def table(kw):
    """the CSV files from the border runs of --dir"""
    paths = kw["refs"].split(",")
    refs_ = dict(np.load(paths[0]))
    root_, out = kw["dir"], kw.get("out", os.path.join(HERE, "data"))
    os.makedirs(out, exist_ok=True)
    q1, q2 = (np.exp(-DELTA[k] / 2) for k in (1, 2))
    zr = ["run,end,zero,u,T_minus_u,gap_ratio,peak,domain_over_gap,dist_solution1,dist_solution2,"
          "growing_coef_solution1,decaying_coef_solution1,amp_center,lo_hi_difference,change_from_last_zero"]
    br = ["run,step,width,zeros_lo,zeros_hi,zeros_shared,end_lo,end_hi"]
    ru = ["run,sol,mode,eps,J,dd,cut,margin,aim,p_lo,p_hi,why_lo,why_hi,mu_max_lo,mu_max_hi,zeros_lo,zeros_hi,zeros_shared,seconds"]
    fl = ["run,end,u,T_minus_u,phi_center,T_minus_u_dphidu,mu_max"]
    for name in sorted(os.listdir(root_)):
        path = os.path.join(root_, name, "border.json")
        if not os.path.exists(path):
            continue
        j = json.load(open(path, encoding="utf-8"))
        if "failed" in j:
            ru.append(f"{name},{j['sol']},{j['mode']},{j['eps']},{j['J']},{int(j.get('dd', False))},{j['cut']},{j['margin']},"
                      f"{j['aim'] or ''},,,{j['failed']},,,,,,,")
            continue
        E = {t: load_end(root_, name, t) for t in ("lo", "hi")}
        shared = j["bracket"][-1]["shared"]
        top = {v["p"]: v["top"] for v in j["steps"]}      # the largest 2m/r over every step, which the record only samples
        ru.append(f"{name},{j['sol']},{j['mode']},{j['eps']},{j['J']},{int(j.get('dd', False))},{j['cut']},{j['margin']},"
                  f"{j['aim'] or ''},{j['lo']},{j['hi']},{E['lo']['why']},{E['hi']['why']},{top[j['lo']]:.4f},{top[j['hi']]:.4f},{len(E['lo']['u'])},{len(E['hi']['u'])},"
                  f"{shared},{j['seconds']:.0f}")
        for i, b in enumerate(j["bracket"]):
            br.append(f"{name},{i + 1},{b['width']:.3e},{b['zeros_lo']},{b['zeros_hi']},{b['shared']},"
                      f"{b['end_lo']:.12f},{b['end_hi']:.12f}")
        # the end point from the run itself: the last zero on which both ends agree, and the gap ratio there
        n = max(shared - 1, 1)
        T = {}
        for t, e in E.items():
            ratio = min(max(e["gap"][n] / e["gap"][n - 1], 0.15), 0.45) if len(e["u"]) > n else q1
            T[t] = e["u"][n] + e["gap"][n] * ratio / (1 - ratio) if len(e["u"]) > n else float(e["end"])
        for t, e in E.items():
            other = E["hi" if t == "lo" else "lo"]
            rec = e["record"]
            for i in range(len(e["u"])):
                dom, gap = e["s"][i], e["gap"][i]
                d1, c1 = aligned(refs_, 1, (e["S"][i], dom, gap))
                d2, _ = aligned(refs_, 2, (e["S"][i], dom, gap))
                lo_u = e["u"][i - 1] if i else 0.0
                seg = rec[(rec[:, 0] >= lo_u) & (rec[:, 0] <= e["u"][i])]
                amp = (np.abs(seg[:, 2]) * np.maximum(T[t] - seg[:, 0], 0)).max() if len(seg) else np.nan
                diff = np.abs(e["S"][i] - other["S"][i]).max() if i < len(other["u"]) else np.nan
                grow = c1[0].real if c1 is not None else np.nan
                decay = np.linalg.norm(c1[1:3]) if c1 is not None else np.nan
                ratio = f"{gap / e['gap'][i - 1]:.6f}" if i else ""
                # both states are in the frame s = C g of their own half echo, so no reference solution enters
                change = np.abs(e["S"][i] - e["S"][i - 1]).max() if i else np.nan
                zr.append(f"{name},{t},{i + 1},{e['u'][i]:.12f},{T[t] - e['u'][i]:.6e},{ratio},{e['peak'][i]:.6f},"
                          f"{dom / gap:.4f},{d1:.6e},{d2:.6e},{grow:.6e},{decay:.6e},{amp:.5f},{diff:.3e},{change:.4e}")
            if name in kw.get("field", "").split(","):
                for row in rec[::max(len(rec) // 1500, 1)]:
                    left = T[t] - row[0]
                    if left > 0:
                        fl.append(f"{name},{t},{row[0]:.12f},{left:.6e},{row[1]:.6f},{left * row[2]:.6f},{row[3]:.6f}")
    rf = ["solution,J,Delta,Delta_stored,light_cone_x,domain_over_gap,amp_center,from_first_grid,mode,factor_re,factor_im,rate"]
    for path in paths:
        other = dict(np.load(path))
        for k in (1, 2):
            w = other[f"mu{k}_more"]
            g, h = _flow(int(refs_["J"])), _flow(int(other["J"]))
            d = OS.bary(h.x, h.bw, g.x) @ other[f"S{k}"] - refs_[f"S{k}"]
            d = np.abs(d[g.x <= float(refs_[f"x{k}"])]).max() / np.abs(refs_[f"S{k}"]).max()
            for i, e in enumerate(w[:4]):
                rf.append(f"{k},{int(other['J'])},{float(other[f'D{k}']):.9f},{DELTA[k]:.9f},{float(other[f'x{k}']):.6f},"
                          f"{float(other[f'C{k}']):.6f},{float(other[f'amp{k}']):.5f},{d:.2e},{i + 1},{e.real:.6f},{e.imag:.6f},"
                          f"{2 * np.log(abs(e)) / float(other[f'D{k}']):.6f}")
    for stem, rows in (("runs", ru), ("zeros", zr), ("bracket", br), ("field", fl), ("refs", rf)):
        with open(os.path.join(out, f"aim_tune_{stem}.csv"), "w", encoding="utf-8", newline="\n") as h:
            h.write("\n".join(rows) + "\n")
        print(f"aim_tune_{stem}.csv: {len(rows) - 1} rows")
    return 0


def read(data, stem):
    import csv
    return list(csv.DictReader(open(os.path.join(data, f"aim_tune_{stem}.csv"), encoding="utf-8")))


def longest(flags):
    """(length, first index) of the longest stretch of true flags"""
    best, at, n = 0, 0, 0
    for i, f in enumerate(flags):
        n = n + 1 if f else 0
        if n > best:
            best, at = n, i - n + 1
    return best, at


def rate(values):
    """the factor per half echo of a sequence, by a least-squares line in its logarithm, and the largest departure of one
    step's factor from it"""
    y = np.log(values)
    slope = np.polyfit(np.arange(len(y)), y, 1)[0]
    return float(np.exp(slope)), float(np.abs(np.exp(np.diff(y)) - np.exp(slope)).max())


def summary(name, zeros, n):
    """print, from the lower end of one border: the zeros next to solution 2, the approach to solution 1 and the values on it (the
    medians over zeros 9 to 16)"""
    z = [v for v in zeros if v["run"] == name and v["end"] == "lo"][:n]
    d1 = np.array([float(v["dist_solution1"]) for v in z])
    near2 = longest([float(v["dist_solution2"]) < NEAR for v in z])[0]
    m, on = np.median, z[8:16]
    floor = m(d1[8:16])
    b = max(next(i for i, d in enumerate(d1) if d < 2 * floor), 1)
    a = max((i for i in range(b) if d1[i] > NEAR), default=0)
    print(f"      {name}: distance under {NEAR} to solution 2 at {near2} zeros; to solution 1 from {d1[a]:.2g} at zero {a + 1} to "
          f"{d1[b]:.1e} at zero {b + 1}, {(d1[b] / d1[a]) ** (1 / (b - a)):.2f} per half echo; zeros 9 to 16: distance {floor:.1e}, "
          f"gap ratio {m([float(v['gap_ratio']) for v in on]):.4f}, largest 2m/r {m([float(v['peak']) for v in on]):.4f}, "
          f"(T - u) |d phi/du| {m([float(v['amp_center']) for v in on]):.4f}")


def check(kw):
    """exit 1 on a missed bar.  --mutate=swap reads solution 2's distance as solution 1's; --mutate=aim judges the runs with a held
    end point in the place of the tuned ones; --mutate=horizon judges the runs with the horizon test turned; --mutate=rate takes
    solution 1's growing rate 2 % high; --mutate=known adds 1e-4 to every strength of a start on solution 1.  The growth bar is on the runs of J >= 80: J = 60 reads it 2 to 5 % high."""
    data = kw.get("data", os.path.join(HERE, "data"))
    mutate = kw.get("mutate", "")
    runs, zeros = read(data, "runs"), read(data, "zeros")
    kind = {"aim": "aim", "horizon": "turned"}.get(mutate, "tuned")
    chosen = [r for r in runs if r["run"].startswith(("s1_", "s2_")) and (("_T" in r["run"]) == (kind == "aim"))
              and (("turned" in r["run"]) == (kind == "turned"))]
    q1 = np.exp(-DELTA[1] / 2)
    refs_ = read(data, "refs")
    for k in (1, 2):
        r = next(v for v in refs_ if v["solution"] == str(k))      # the first grid
        print(f"      solution {k}: gap ratio {np.exp(-DELTA[k] / 2):.4f}, (T - u) |d phi/du| {r['amp_center']} (homogeneous collapse "
              f"{1 / np.sqrt(22):.4f}), Delta {r['Delta']} on the grid against {r['Delta_stored']} stored")
    grow1 = float(np.exp(RT_RATES[1][0] * (1.02 if mutate == "rate" else 1) * DELTA[1] / 2))
    bad = []

    def bar(ok, text):
        print(("pass  " if ok else "FAIL  ") + text)
        if not ok:
            bad.append(text)
    bar(len(chosen) >= 3, f"{len(chosen)} runs of kind {kind}")
    held = measured = 0
    for r in chosen:
        name = r["run"]
        if not r["zeros_shared"]:
            bar(False, f"{name}: no border ({r['why_lo']})")
            continue
        quiet = r["why_lo"] == "disperse" and float(r["mu_max_lo"]) < PULSE
        above = r["why_hi"] in ("collapse", "late") or (r["why_hi"] == "disperse" and float(r["mu_max_hi"]) > PULSE)
        if not (quiet and above):
            bar(False, f"{name}: no bracket between quiet dispersal and a black hole or a pulse")
        print(f"      {name}: largest 2m/r {r['mu_max_lo']} below ({r['why_lo']}), {r['mu_max_hi']} above ({r['why_hi']})")
        n = int(r["zeros_shared"])
        stretch = []
        for end in ("lo", "hi"):
            z = [v for v in zeros if v["run"] == name and v["end"] == end][:n]
            key = "dist_solution2" if mutate == "swap" else "dist_solution1"
            stretch.append(longest([float(v[key]) < NEAR and v["gap_ratio"] != "" and abs(float(v["gap_ratio"]) - q1) < NEAR_Q
                                    for v in z])[0])
        print(f"      {name}: ends share {n} zeros; longest stretch on solution 1: {stretch[0]} and {stretch[1]} half echoes")
        held += min(stretch) >= HELD
        if min(stretch) >= HELD:
            summary(name, zeros, n)
        z = [v for v in zeros if v["run"] == name and v["end"] == "lo"][:n]
        # solution 1's growing mode is measured on the zeros that are on solution 1
        first, at = longest([float(v["dist_solution1"]) < NEAR for v in z])[::-1]
        d = [float(v["lo_hi_difference"]) for v in z[first:first + at] if 1e-13 < float(v["lo_hi_difference"]) < 1e-2]
        if len(d) >= 4:
            g, off = rate(d)
            text = (f"{name}: the ends separate by {g:.2f} per half echo over {len(d)} zeros on it, one step at most {off:.2f} off "
                    f"(solution 1's growing mode {grow1:.2f}, {g / grow1 - 1:+.2%})")
            if int(r["J"]) >= 80:
                measured += 1
                bar(abs(g / grow1 - 1) < 0.01, text + ", bar 1 %")
            else:
                print("      " + text)
    if kind == "tuned":
        # the known case through the same code: with eps = 0, a start on solution 1 has the strength 0
        known = [r for r in chosen if r["run"].startswith("s1_")]
        bar(len(known) >= 3, f"{len(known)} runs of the known case, starts on and next to solution 1 (bar: 3)")
        for r in known:
            if float(r["eps"]) == 0:
                p = float(r["p_lo"]) + (1e-4 if mutate == "known" else 0)
                bar(abs(p) < 3e-5, f"{r['run']}: the strength of a start on solution 1 is {p:.2e} (bar 3e-5)")
    if kind == "tuned":
        bar(measured >= 4, f"growth measured on {measured} runs of J >= 80 (bar: 4)")
    for r in refs_:
        if r["mode"] == "1" and float(r["from_first_grid"]):
            print(f"      solution {r['solution']}: the reference of J = {r['J']} differs from the first by {r['from_first_grid']} inside the cone")
    starts = {}
    for r in chosen + ([r for r in runs if r["run"].startswith("grid_")] if kind == "tuned" else []):
        if r["zeros_shared"]:
            starts.setdefault((r["sol"], r["mode"], r["eps"]), {})[int(r["J"])] = float(r["p_lo"])
    for key, p in sorted(starts.items()):
        js = sorted(p)
        for a, b in zip(js, js[1:]):
            print(f"      start on solution {key[0]}, mode {key[1]}, eps {key[2]}: p* of J = {a} and J = {b} differ by {abs(p[a] / p[b] - 1):.3%} ({p[a]:.6e}, {p[b]:.6e})")
    rows = read(data, "bracket")
    for r in chosen:
        seq = [v for v in rows if v["run"] == r["run"]]
        at = [next((v for v in seq if float(v["width"]) <= w), None) for w in (1e-9, 1e-13, 1e-17, 1e-22)]
        if all(at):
            print(f"      {r['run']}: p {float(r['p_lo']):.12e}; zeros shared at bracket widths 1e-9, 1e-13, 1e-17, 1e-22: "
                  + " ".join(v["zeros_shared"] for v in at))
    bar(held >= 2, f"solution 1 held for {HELD} half echoes by both ends in {held} runs (bar: 2)")
    print("ok" if not bad else f"{len(bad)} missed")
    return 1 if bad else 0


def main(argv):
    kw, A = OS.args(argv)
    A = [v for v in A if not v.startswith('--')]
    kw.update({v[2:]: '1' for v in argv if v.startswith('--') and '=' not in v})
    known = {'in', 'out', 'J', 'procs', 'refs', 'name', 'sol', 'mode', 'eps', 'cut', 'margin', 'bh', 'tol', 'aim', 'dd', 'mid', 'width', 'step',
             'mutate', 'dir', 'field', 'data', 'check'}
    if set(kw) - known:
        raise SystemExit(f'unknown option: {sorted(set(kw) - known)}')
    if not A or A[0] not in ("refs", "border", "table", "check"):
        print(__doc__)
        return 2
    return {"refs": refs, "border": border, "table": table, "check": check}[A[0]](kw)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
