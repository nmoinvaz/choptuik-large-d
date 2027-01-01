#!/usr/bin/env python3
"""aim_tune.py: strength and aim tuned together for a collapse started next to solution 2 at D = 12 (#1331; notes/AIM_TUNE.md).

    aim_tune.py refs   --in=DIR --out=DIR [--J=80]      (reference states of solutions 1 and 2, their maps and growing modes)
    aim_tune.py border --refs=FILE --name=NAME --out=DIR [--sol=2] [--mode=3] [--eps=1e-3] [--J=80] [--cut=0.356] [--margin=1.25]
                       [--bh=0.5] [--tol=1e-15] [--aim=T] [--mutate=horizon]     (bisection in p between collapse and dispersal)

DIR of --in holds s1_c_2.txt and s2_c_2.txt of raw I1331-cutpick-dh370/in/cone (rows r phi S h, first line # R1 value).
The field and the flow are one_strength.py's grid: phi(x) on an outgoing null cone, x = r/s, and the edge r = s is an ingoing
light ray, so the run is the exact domain of dependence of its data.  The field's equation then holds no s and no u.  u is the
central proper time.

The aim.  At every zero of d phi/du at the center the domain is cut to s = C g, with g the central time since the last zero, the
run's own length.  So the frame follows the run's own end point and no end time is chosen.  Cutting a domain of dependence
changes nothing inside it.  After the last zero the edge is a light ray, which reaches the center a margin later than the end
point: a black hole that forms near it is inside the domain.  --aim=T instead holds an end time: the domain is cut to
s <= KAPPA (T - u) throughout (the control with a wrong end point).

The state at a zero, with phi(0) taken out and the sign set so that d2 phi/dr2 > 0 at the center, is the canonical state S.  The
map from one zero to the next is one half echo.  The echoing solutions are its fixed points, C g is exp(-Delta/2), and the
eigenvalues of its Jacobian are exp(lambda Delta/2), with no mode of the end time.  The Jacobian is taken on the smooth functions
sum of c_k (T_k(2x - 1) - T_k(-1)), k <= MODES, by the complex step (Squire and Trapp 1998): the polynomial grid multiplies a
single grid point's value by up to 1e5 within one half echo (a short wave focusing at the center), so differences do not serve.

The start field reaches past the light cone by the factor margin, by rational continuation.  Nothing out there can reach the
center before the end point, but the grid is spectral and the field there must be smooth: a join or a damped tail sends a short
wave inward, and it forms a black hole of its own.

The one tuned strength p multiplies the start field by 1 + p.  A run is a black hole when 2m/r^(D-3) passes bh and has dispersed
when a half echo's largest stays
under QUIET, or the edge has fallen by 1000 since the last cut with no black hole.  The border is found by bisection in p between the two.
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
CUT = 0.356             # C: puts the past light cone of the end point at x = 0.75 in solution 1 and 0.62 in solution 2
KAPPA = 0.82            # the domain over T - u for a held end time: the same margin
BH = 0.5                # 2m/r^(D-3) of a black hole
GONE = np.log(1e-3)     # the domain's fall since the last cut at which the run has dispersed
QUIET = 0.01            # largest 2m/r over a half echo under which the run has dispersed (the solutions reach 0.055)
FIRST = 0.1             # the first half echo is longer than this, for data on s = 1
MODES = 20              # the smooth functions of the map's Jacobian
DELTA = {1: 2.3891885536406158, 2: 2.902559228038}      # hp/data/solutions_all_D.csv, D 12
RT_RATES = {1: (2.167,), 2: (2.81089499480221, 2.0489209410602074, 1.3643211435287659)}  # notes/WHICH_SOLUTION.md; rt_modes.csv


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
        ct = (f.D0 @ f.step(F, ls, u, t * h)[0]).real
        a, ca, b, cb = b, cb, t, ct
        if abs(b - a) < 1e-13 or cb == ca:
            break
    return b


def evolve(f, F, C=CUT, stop_at=None, bh=BH, cutting=True, always=False, aim=None, sample=0, turned=False):
    """one collapse from phi on x in [0, 1] with s = 1 at u = 0.  Returns a dict: why ("collapse", "disperse", "nan", "steps",
    "zeros" after stop_at of them), zeros, end (u at the end), record (every sample steps: u, phi(0), d phi/du at the center,
    largest 2m/r, s).  Each zero: u, ls (of the domain after the cut), S (the canonical state), gap (u since the last zero), peak
    (largest 2m/r since then).  always: cut also when it widens the domain a little (the map must be smooth).  turned: the horizon
    test with its sign turned.  F may be complex (the complex step): every choice is made on the real parts."""
    F = F.copy()
    ls = u = 0.0
    ls_cut = 0.0
    k = f.rhs(F)[0]
    u_zero = -(f.D0 @ F) / (f.D0 @ k)                  # the data's own zero, one Newton step from u = 0
    if not abs(u_zero) < 0.05:
        u_zero = 0.0
    sign = 0.0
    zeros, record, peak, n = [], [], 0.0, 0
    h = f.dt

    def done(why):
        return dict(why=why, zeros=zeros, end=float(np.real(u)), record=record)
    with np.errstate(all="ignore"):
        while True:
            F1, ls1, u1, mu = f.step(F, ls, u, h)
            m = mu.real.max()
            peak = max(peak, m)
            if not np.isfinite(F1[0]):
                return done("nan")
            if (-m if turned else m) > bh:
                return done("collapse")
            if (ls1 - ls_cut).real < GONE or (aim is not None and aim - u1.real < 1e-4 * aim):
                return done("disperse")
            if n > 600_000:
                return done("steps")
            if sample and n % sample == 0:
                record.append((u.real, F[0].real, (f.D0 @ F).real * np.exp(-ls.real), m, np.exp(ls.real)))
            c1 = (f.D0 @ F1).real
            if sign and c1 * sign < 0:
                th = root(f, F, ls, u, h, (f.D0 @ F).real, c1)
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
                if peak < QUIET:
                    return done("disperse")
                lam = C * (uz - u_zero) / np.exp(lsz)
                if cutting and aim is None and (lam.real < 1 or always):
                    Fz = f.cut(Fz, lam)
                    lsz = lsz + np.log(lam)
                    ls_cut = lsz
                sz = np.sign((f.D20 @ Fz).real)
                zeros.append(dict(u=uz, ls=lsz, S=sz * (Fz - Fz[0]), gap=uz - u_zero, peak=peak))
                u_zero, peak = uz, 0.0
                sign = -sign
                n += 1
                if stop_at and len(zeros) >= stop_at:
                    return done("zeros")
                F, ls, u, _ = f.step(Fz, lsz, uz, (1 - th.real) * h)
                continue
            if not sign and n > 8:
                sign = np.sign(c1)
            F, ls, u = F1, ls1, u1
            n += 1
            if aim is not None and n % 20 == 0:
                lam = KAPPA * (aim - u.real) / np.exp(ls.real)
                if 0 < lam < 1:
                    F = f.cut(F, lam)
                    ls = ls + np.log(lam)


def half_map(args):
    """the canonical state one zero later, and the scale ratio exp(-Delta/2) of the half echo"""
    J, C, S = args
    r = evolve(_flow(J), S, C, stop_at=1, always=True)
    if r["why"] != "zeros":
        raise RuntimeError(f"the map's run ended in {r['why']}")
    z = r["zeros"][0]
    return z["S"], C * z["gap"]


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
                    out[f"mu{k}_more"] = w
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
    return dict(width=hi - lo, lo=lo, hi=hi, zeros_lo=len(zl), zeros_hi=len(zh), shared=shared,
                end_lo=rl["end"], end_hi=rh["end"], last_shared=float(zl[shared - 1]["u"]) if shared else 0.0)


def border(kw):
    """bisection in p between collapse and dispersal; the zeros of the two ends are kept"""
    R = np.load(kw["refs"])
    J = int(kw.get("J", R["J"]))
    f = _flow(J)
    sol, mode, eps = int(kw.get("sol", 2)), int(kw.get("mode", 3)), float(kw.get("eps", 1e-3))
    margin, C, bh, tol = float(kw.get("margin", 1.25)), float(kw.get("cut", CUT)), float(kw.get("bh", BH)), float(kw.get("tol", 1e-15))
    aim = float(kw["aim"]) if "aim" in kw else None
    turned = kw.get("mutate") == "horizon"
    F0 = start(R, f, sol, mode, eps, margin)
    out = os.path.join(kw["out"], kw["name"])
    os.makedirs(out, exist_ok=True)
    meta = dict(name=kw["name"], sol=sol, mode=mode, eps=eps, J=J, margin=margin, cut=C, bh=bh, aim=aim, mutate=kw.get("mutate", ""),
                mu_start=float(f.rhs(F0)[2].max()))
    t0 = time.time()
    steps = []

    def one(p):
        r = evolve(f, (1 + p) * F0, C, bh=bh, aim=aim, turned=turned)
        side = {"collapse": 1, "disperse": -1}.get(r["why"])
        if side is None:
            raise RuntimeError(f"p {p!r}: the run ended in {r['why']}")
        steps.append(dict(p=float(p), why=r["why"], zeros=len(r["zeros"]), end=r["end"]))
        return side, r

    w = float(kw.get("p0", 0.05))
    while True:
        (sl, rl), (sh, rh) = one(-w), one(w)
        if sl == -1 and sh == 1:
            break
        if w >= 0.4:
            print(f"{kw['name']}: no change of side between p = -{w} and {w}: {rl['why']}, {rh['why']}")
            json.dump(dict(meta, steps=steps, failed="no change of side"), open(os.path.join(out, "border.json"), "w"))
            return 1
        w *= 2
    lo, hi = -w, w
    log = []
    while hi - lo > tol:
        p = 0.5 * (lo + hi)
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
            print(f"{kw['name']}: width {hi - lo:.1e} zeros {e['zeros_lo']} {e['zeros_hi']} shared {e['shared']} "
                  f"[{time.time() - t0:.0f} s]", flush=True)
    for tag, p in (("lo", lo), ("hi", hi)):
        r = evolve(f, (1 + p) * F0, C, bh=bh, aim=aim, turned=turned, sample=10)
        z = r["zeros"]
        np.savez_compressed(os.path.join(out, f"{tag}.npz"), p=p, why=r["why"], end=r["end"], record=np.array(r["record"]),
                            u=np.array([q["u"] for q in z]), s=np.exp([q["ls"] for q in z]), gap=np.array([q["gap"] for q in z]),
                            peak=np.array([q["peak"] for q in z]), S=np.array([q["S"] for q in z]), F0=F0)
        print(f"{kw['name']} {tag}: p {p:.17g} {r['why']} at u {r['end']:.9f}, {len(z)} zeros")
    json.dump(dict(meta, steps=steps, bracket=log, lo=lo, hi=hi, seconds=time.time() - t0),
              open(os.path.join(out, "border.json"), "w"))
    return 0


def main(argv):
    kw, A = OS.args(argv)
    if not A or A[0] not in ("refs", "border"):
        print(__doc__)
        return 2
    return {"refs": refs, "border": border}[A[0]](kw)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
