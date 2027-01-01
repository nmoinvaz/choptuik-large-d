#!/usr/bin/env python3
"""restart_harmonics.py: solve solutions 2 and 3 at D = 4 again with a second program, starting from paper/family/anc/solution_harmonics.csv alone (#1326).

The second program is a multiple-shooting solver on outgoing null slices (Christodoulou's equations, y = r/r_cone), in the files cone4d.py, shoot.py, shoot2.py
and null4d.py of the folder --solver names. This script only turns the data file into its starting states.

    y = r/r_cone,  x_c = r_cone/T(u),  tau = u of the data file,  h = d(r phi_s)/dr,  phi_s = sqrt(2) phi of the data file
    on the cone:   gbar = 2 (x_c - x_c'),   mu' = mu (1 + 2 x_c hbar'^2/gbar) - x_c^2 hbar'^2/gbar   (mu = m/T),   g = gbar/(1 - 2 mu/x_c)
                   w = h - hbar:  w' = (g - gbar) w/(2 x_c) - hbar';   h_x' = ((g - gbar)/x_c - 1) h_x + (g w^2 - 3 (g - gbar)) w/(2 x_c^2)
    inside:        surfaces x = X(l, tau), dX/dtau = X - l gbar/2 (l = 1 is the cone), on which dh/dx = 2 (h_tau - (g - gbar) w/(2 x))/((1 - l) gbar)

    restart_harmonics.py data K --solver=DIR                 the data alone: march the center values outward and compare with the radius and the field on the cone
    restart_harmonics.py solve K --solver=DIR --N=64 [--seg=8] [--steps=1.15] [--ymax=1.25] [--order=12] [--M=192] [--l0=1e-5] [--shift=0.999] [--residual=auto|f64|dd] [--cuts=1e-2,..] [--ddcuts=1e-9,..] [--refine=24] [--procs=6] [--state=OUT.npz] [--start=IN.npz] [--csv]
                                                             Newton's method; --shift moves the period of the start only; --csv writes the row to restart_periods.csv
    restart_harmonics.py compare K --solver=DIR --start=STATE.npz [--csv]
                                                             a solved state against the file's center and radius; --csv writes restart_functions.csv
    --mutate=sign|swap|exp  sign: one sine coefficient of the center function turned; swap: the file of solution 2 (functions and period) given as
                         solution K, which solve finds and rejects (data cannot see it: that file agrees with itself);
                         exp: the exponential of the double-double residual cut short
    --data=FILE          the data file (default paper/family/anc/solution_harmonics.csv)
Newton's steps are damped by the natural monotonicity test [1]: a factor a is taken when |J^-1 R(x + a dz)| < (1 - a/4) |dz|, not when |R| falls. With
--residual=auto a second stage in double-double (restart_dd.py, package multidouble) runs when the period's change per unit of residual (multisolver's
weak_directions), times 1e-14, is above 1e-6. --l0 is the first surface of the march that builds the start.
--cuts and --ddcuts put stages before the full Newton steps, in float64 and in double-double, that leave out the directions with singular values below
each entry. A result in such a stage is not a solution: the directions left out keep the start's values, the file's period among them.
--refine=k takes the part of the Jacobian along its k weakest singular directions from central differences of the double-double residual, in --procs
processes. At solution 4 the float64 Jacobian is wrong by far more than its smallest singular values. Solution 4 has not converged with or without --refine.
[1] P. Deuflhard, Newton Methods for Nonlinear Problems, Springer 2004, ch. 3.
data exits 1 when march and cone disagree; compare exits 1 when a function differs by more than --tol (1e-6); solve exits 1 when Newton does not converge or the period differs from the file's by more than --tol (1e-7)."""
import csv
import math
import os
import sys
import time
from pathlib import Path

for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(_v, "4")
import numpy as np

HERE = Path(__file__).resolve().parent; DATA = HERE.parent.parent / "paper/family/anc/solution_harmonics.csv"; OUT = HERE / "restart_periods.csv"; FUNC = HERE / "restart_functions.csv"
KW = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a); ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
FLAGS = {a[2:] for a in sys.argv[1:] if a.startswith("--")}; MUT = KW.get("mutate", "")
HEAD = ["solution", "n", "ymax", "segments", "steps_per_segment", "shift", "start", "march_points", "march_start", "cuts", "dd_cuts", "converged", "period", "minus_file", "residual_in", "residual", "period_per_residual", "rate1", "rate2", "rate3", "rate4", "rate5", "rate6", "rate7"]


def solver():
    if "solver" not in KW: sys.exit("give --solver=DIR, the folder with cone4d.py, shoot.py, shoot2.py and null4d.py")
    sys.path.insert(0, KW["solver"])
    os.environ["YMAX"] = KW.get("ymax", "1.25")
    import cone4d, shoot2
    return cone4d, shoot2


def read(k):
    """the period of solution k and its three functions as (n, cos, sin) arrays"""
    P, R = {}, {}
    for q in csv.DictReader(line for line in open(KW.get("data", DATA), newline="") if not line.startswith("#")):
        P[int(q["solution"])] = float(q["period"]); R.setdefault((int(q["solution"]), q["function"]), []).append((int(q["n"]), float(q["cos_part"]), float(q["sin_part"])))
    j = 2 if MUT == "swap" else k; F = {f: np.array(R[j, f]).T for f in ("center", "cone", "radius")}
    if MUT == "sign": F["center"][2, 1] *= -1
    return P[k], P[j], F


def value(F, th, der=0):
    n, a, b = F; x = np.outer(th, n)
    return np.cos(x) @ a + np.sin(x) @ b if der == 0 else np.cos(x) @ (n * b) - np.sin(x) @ (n * a)


class Cone_data:
    """what the equations give on the cone from the radius and the field there; theta = pi tau/T over half a period"""

    def __init__(s, F, T, M=512):
        deriv = solver()[0].deriv; th, _, odd_inv, Dodd, odd = deriv(M, True); _, _, even_inv, Deven, even = deriv(M, False); d = math.pi / T
        xc = value(F["radius"], th); gb = 2 * (xc - d * value(F["radius"], th, 1)); hb = math.sqrt(2) * value(F["cone"], th); dhb = math.sqrt(2) * d * value(F["cone"], th, 1)
        periodic = lambda D, a, f: np.linalg.solve(d * D - np.diag(a), f)
        mu = periodic(Deven, 1 + 2 * xc * dhb**2 / gb, -xc**2 * dhb**2 / gb); g = gb / (1 - 2 * mu / xc); w = periodic(Dodd, (g - gb) / (2 * xc), -dhb)
        hx = periodic(Dodd, (g - gb) / xc - 1, (g * w**2 - 3 * (g - gb)) * w / (2 * xc**2))
        s.th, s.m, s.inv, s.h, s.hy, s.gbar_min, s.two_m_r = th, odd, odd_inv, hb + w, xc * hx, gb.min(), (1 - gb / g).max()
        s.d, s.Dodd, s.xc, s.hbar, s.g, s.gbar = d, Dodd, xc, hb, g, gb
        s.exponent = np.mean((g - gb) / xc) / np.mean((2 * gb - g) / xc)

    def taylor(s, order):
        """the Taylor coefficients in y - 1 of the solution that is smooth on the cone, h[k] for k <= order.
        Others leave the cone as (y - 1)^p with p = s.exponent, and no start from the cone alone avoids them"""
        h, hb, g, gb, w = [s.h], [s.hbar], [s.g], [s.gbar], [s.h - s.hbar]
        times = lambda a, b, k: sum(a[i] * b[k - i] for i in range(k + 1))
        for k in range(1, order + 1):
            hb.append((h[k - 1] - k * hb[k - 1]) / k); gb.append((g[k - 1] - k * gb[k - 1]) / k)
            g.append((times(g, [times(w, w, j) for j in range(k)], k - 1) - (k - 1) * g[k - 1]) / k)
            A = [0, gb[1] - gb[0], *gb[2:]]; B = [0, A[1]] + [A[i] + A[i - 1] for i in range(2, k + 1)]
            h.append(0 * s.h); w.append(h[k] - hb[k])
            known = (sum(B[i] * (k - i + 1) * h[k - i + 1] for i in range(1, k + 1)) + times([a - b for a, b in zip(g, gb)], w, k)) / (2 * s.xc)
            rate = (k * A[1] + g[0] - gb[0]) / (2 * s.xc)
            h[k] = np.linalg.solve(s.d * s.Dodd - np.diag(rate), known - s.d * (s.Dodd @ h[k - 1])); w[k] = h[k] - hb[k]
        return np.array(h)

    def at(s, th, which):
        c = s.inv @ getattr(s, which); m = s.m
        return np.hstack([np.cos(np.outer(th, m)), np.sin(np.outer(th, m))]) @ c


def march(F, T, M, marks):
    """the equations solved outward from the center values alone, on the surfaces x = X(l, tau), dX/dtau = X - l gbar(X, tau)/2: timelike for l < 1, the cone at l = 1.
    Returns, at every step, l, X, dX/dl, h and dh/dx; None if it blows up"""
    deriv = solver()[0].deriv; th, B, Bi, Dt, m = deriv(M, True); _, Be, Bei, De, me = deriv(M, False); d = math.pi / T
    low = np.diag(np.tile(np.exp(-36 * (m / m.max())**16), 2)); filt = B @ low @ Bi; h0 = math.sqrt(2) * value(F["center"], th); h1 = 2 * d * (Dt @ h0)

    def rhs(l, X, h, a, e, b):
        w = h - a / X; g = np.exp(e); gb = b / X
        Xl = np.linalg.solve(d * De - np.diag(1 - l * (g - gb) / (2 * X)), -gb / 2); hx = 2 * (d * (Dt @ h) - (g - gb) * w / (2 * X)) / ((1 - l) * gb)
        return Xl, hx * Xl, h * Xl, w * w / X * Xl, g * Xl
    l = float(KW.get("l0", 1e-5)); X = np.full(M, l / 2); v = (X, h0 + h1 * X, h0 * X + h1 * X * X / 2, h1**2 * X * X / 8, X + h1**2 * X**3 / 24)
    out = []
    for mark in marks:
        while l < mark - 1e-12:
            k1 = rhs(l, *v); hx = k1[1] / k1[0]; out.append((l, v[0], k1[0], v[1], hx))
            speed = np.max(np.abs(2 * d * k1[0] / ((1 - l) * v[4] / v[0]))) * m.max(); step = min(1.5 / speed, 0.01, 0.5 * l, mark - l)
            k2 = rhs(l + step / 2, *(p + step / 2 * q for p, q in zip(v, k1))); k3 = rhs(l + step / 2, *(p + step / 2 * q for p, q in zip(v, k2))); k4 = rhs(l + step, *(p + step * q for p, q in zip(v, k3)))
            v = tuple(p + step / 6 * (q1 + 2 * q2 + 2 * q3 + q4) for p, q1, q2, q3, q4 in zip(v, k1, k2, k3, k4)); v = (v[0], filt @ v[1], *v[2:]); l += step
            if not all(np.isfinite(p).all() for p in v) or np.abs(v[1]).max() > 1e3 or v[0].max() > 1e3 or v[0].min() <= 0: return None
    k1 = rhs(l, *v); out.append((l, v[0], k1[0], v[1], k1[1] / k1[0]))
    return th, Bei, me, Bi, m, [np.array([o[i] for o in out]) for i in range(5)]


def data_check(k):
    period, used, F = read(k); T = used / 2; c = Cone_data(F, T); M = int(KW.get("M", 192)); marks = (0.9, 0.98, 0.99)
    print(f"solution {k}: period {used:.10f}, from the cone values alone: gbar >= {c.gbar_min:.4f}, largest 2m/r {c.two_m_r:.4f}")
    out = march(F, T, M, marks)
    if out is None: print("FAIL the march from the center values blows up"); sys.exit(1)
    th, _, _, _, _, (ls, Xs, Xls, hs, hxs) = out; xc = value(F["radius"], th); h = c.at(th, "h"); miss = []
    ends = []
    for y in marks:
        i = int(np.argmin(abs(ls - y))); step = 1 - ls[i]; ends.append((Xs[i] + step * Xls[i], hs[i] + step * hxs[i] * Xls[i]))
        r = np.abs(ends[-1][0] - xc).max() / xc.max(); f = np.abs(ends[-1][1] - h).max() / np.abs(h).max(); miss.append((r, f))
        print(f"  surface l = {y}, carried to l = 1 by its slope: cone radius off by {r:.2e} (relative), field on the cone off by {f:.2e}")
    X1, h1 = ((4 * a - b) / 3 for a, b in zip(ends[-1], ends[-2]))
    print(f"  the last two taken together (the miss is quadratic in 1 - l): cone radius off by {np.abs(X1 - xc).max() / xc.max():.2e}, field on the cone by {np.abs(h1 - h).max() / np.abs(h).max():.2e}")
    ok = miss[-1][0] < 3e-3 and miss[-1][1] < 3e-2 and miss[-1][0] < miss[-2][0] and miss[-1][1] < miss[-2][1]
    print(f"{'ok  ' if ok else 'FAIL'} the march from the center values alone meets the radius and the field of the cone"); sys.exit(not ok)


def start(k, F, T, s):
    """the state of the shooting solver at its segment starts, from the data: the march inside, and from l = 0.9 outward the Taylor series at the cone"""
    from scipy.interpolate import CubicHermiteSpline
    c = Cone_data(F, T); co = c.taylor(int(KW.get("order", 12))); M = int(KW.get("M", 192)); out = march(F, T, M, (float(KW.get("upto", 0.99)),))
    if out is None: sys.exit("the march from the center values blows up")
    th, Bei, me, Bi, m, (ls, Xs, Xls, hs, hxs) = out; cX, ch, chx = Xs @ Bei.T, hs @ Bi.T, hxs @ Bi.T; tay = co @ c.inv.T; u = np.zeros((s.K, s.m))
    for j in range(s.K):
        t = math.pi * j / s.K; odd = np.concatenate([np.cos(t * m), np.sin(t * m)]); even = np.concatenate([np.cos(t * me), np.sin(t * me[1:-1])])
        x, h, hx = cX @ even, ch @ odd, chx @ odd; xc = value(F["radius"], [t])[0]; y = s.c.x
        hk = tay @ np.concatenate([np.cos(t * c.m), np.sin(t * c.m)]); series = np.polynomial.polynomial.polyval
        join = 0.9; keep = x < 0.98 * join * xc; x, h, hx = x[keep], h[keep], hx[keep]; dk = hk[1:] * np.arange(1, len(hk))
        spline = CubicHermiteSpline(np.r_[0.0, x, join * xc], np.r_[math.sqrt(2) * value(F["center"], [t])[0], h, series(join - 1, hk)], np.r_[hx[0], hx, series(join - 1, dk) / xc])
        u[j, :s.n] = s.c.Vi @ np.where(y <= join, spline(np.minimum(y, join) * xc), series(y - 1, hk)); u[j, s.n] = math.log(xc)
    return np.append(u.ravel(), T)


def inverse(J, cut):
    """r -> J^-1 r, or with cut > 0 the part of it along the singular directions whose value is above cut"""
    from scipy.linalg import lu_factor, lu_solve
    if not cut: lu = lu_factor(J); return (lambda r: lu_solve(lu, r)), 0
    U, sg, Vt = np.linalg.svd(J); k = int((sg > cut).sum())
    return (lambda r: Vt[:k].T @ ((U[:, :k].T @ r) / sg[:k])), len(sg) - k


def newton(s, z, K, t0, grid=None, low=None, cuts=(0.0,)):
    """Newton's method with the float64 Jacobian, and the residual in float64 (grid None) or double-double. A step of length a is taken when the next step,
    with the same Jacobian, is shorter by 1 - a/4 (Deuflhard's natural monotonicity test). A test on |R| rejects good steps here: a full step
    can raise |R| a hundred times in the stiff directions, which the next step removes. One stage per entry of cuts: a cut above 0 leaves out the singular
    directions below it (truncated SVD), so the stiff part of the residual goes first. Returns the state, its low part, |R| and whether the last stage stalled"""
    if grid is None:
        add = lambda x, v: (x[0] + v, x[1]); res = lambda x: s.F(x[0])
    else:
        import restart_dd
        add = lambda x, v: restart_dd.add(x, (v, 0 * v)); res = lambda x: restart_dd.residual(grid, x, K, s.nst)
    x = (z, 0 * z if low is None else low); R = res(x); J = None; name = "f64" if grid is None else "dd"; stalled = False
    if R is None: return x[0], x[1], math.inf, True
    for cut in cuts:
        inv = None; fresh = False; stalled = True
        for it in range(20 if cut else 40):
            if J is None:
                J = s.F(x[0], jac=True)[1]
                if J is None: return x[0], x[1], np.linalg.norm(R), True
                if grid is not None and not cut and "refine" in KW: J = refined(grid, s, x, K, J, t0); SHARP[:] = [J]
                inv = None; fresh = True
            if inv is None: inv, left = inverse(J, cut)
            dz = -inv(R); size = np.linalg.norm(dz); a = 1.0
            if size == 0: stalled = False; break
            while a > 1e-3:
                xn = add(x, a * dz); Rn = res(xn)
                if Rn is not None:
                    nxt = np.linalg.norm(inv(Rn)) if np.isfinite(Rn).all() else np.inf
                    if nxt < (1 - a / 4) * size: break
                a /= 2
            if a <= 1e-3:
                if fresh: break
                J = None; continue
            floor = cut and size < 1e-7 and np.linalg.norm(Rn) > 0.1 * np.linalg.norm(R)  # a truncated stage needs no better than this
            x, R = xn, Rn; step = abs(2 * a * dz[-1])
            print(f"  {name} {it:2d} period {2 * x[0][-1]:.12f} |R| {np.linalg.norm(R):.2e} period step {step:.1e} next/this {nxt / size:.1e} factor {a:g}"
                  f"{f' without {left} directions below {cut:g}' if cut else ''} {time.time() - t0:.0f}s", flush=True)
            if "state" in KW: np.savez(KW["state"] + ".part.npz", z=x[0], zl=x[1], N=int(KW["N"]), K=K, nst=s.nst)  # a start for --start
            if floor or a == 1 and step < 1e-10 and size < 1e-7: stalled = False; break
            fresh = False
            if a < 1 or nxt > 0.2 * size: J = None
    return x[0], x[1], np.linalg.norm(R), stalled


SHARP = []


def refined(grid, s, x, K, J, t0):
    """J with its part along the --refine weakest singular directions taken from the double-double residual"""
    import multiprocessing, cone4d, restart_dd
    k = int(KW["refine"]); _, sg, Vt = np.linalg.svd(J); V = Vt[-k:].T
    os.environ["OPENBLAS_NUM_THREADS"] = os.environ["OMP_NUM_THREADS"] = "1"  # for the processes started here
    with multiprocessing.get_context("spawn").Pool(int(KW.get("procs", 6)), restart_dd.start, (s.N, float(os.environ["YMAX"]), cone4d.BETA, K, s.nst)) as pool:
        J, off = restart_dd.refine(J, x, V, pool)
    print(f"  the float64 Jacobian along its {k} weakest directions (singular values up to {sg[-k]:.1e}) was off by up to {off:.1e} {time.time() - t0:.0f}s", flush=True)
    return J


def per_residual(J):
    """how far the period 2T moves for a residual of 2-norm 1, from the whole Jacobian and from its three weakest directions in double-double"""
    import multisolver
    e = np.zeros(len(J)); e[-1] = 1
    return 2 * np.linalg.norm(np.linalg.solve(J.T, e)), 2 * multisolver.weak_directions(J, 3).drift(len(J) - 1).most


def double_double(s, z, K, t0):
    """the double-double grid, after checking that its residual is the solver's"""
    import cone4d, restart_dd
    if MUT == "exp": restart_dd.BROKEN.append("exp")
    g = restart_dd.Grid(s.N, float(os.environ["YMAX"]), cone4d.BETA); Rd = restart_dd.residual(g, (z, 0 * z), K, s.nst); R = s.F(z); gap = np.linalg.norm(Rd - R)
    print(f"  residual in double-double {np.linalg.norm(Rd):.2e}, in float64 {np.linalg.norm(R):.2e}, apart {gap:.1e} {time.time() - t0:.0f}s", flush=True)
    if not gap < 1e-9: print("FAIL the double-double residual is not the solver's"); sys.exit(1)
    return g


def solve(k):
    t0 = time.time(); S2 = solver()[1]; period, used, F = read(k); N, K, fac = int(KW["N"]), int(KW.get("seg", 8)), float(KW.get("steps", 1.15)); shift = float(KW.get("shift", 1))
    s = S2.Shoot2(N, K, 0.0)
    source, points, first = "data", KW.get("M", "192"), KW.get("l0", "1e-5")
    if "start" in KW:
        q = np.load(KW["start"]); old = S2.Shoot2(int(q["N"]), int(q["K"]), 0.0); _, z = S2.regrid(old, q["z"], N, K); source, points, first = f"state N {int(q['N'])}", "", ""
    else: z = start(k, F, used / 2, s)
    z[-1] *= shift; s.setsteps(z, fac); print(f"solution {k}: N {N}, {K} segments of {s.nst} RK4 steps, start period {2 * z[-1]:.10f}, built in {time.time() - t0:.0f}s", flush=True)
    cuts = {name: [float(v) for v in KW.get(name, "").split(",") if v] for name in ("cuts", "ddcuts")}
    how = "dd" if cuts["ddcuts"] else KW.get("residual", "auto"); zl = 0 * z; f64_period = None; stalled = False
    if cuts["cuts"] and how == "dd": z, zl, res, stalled = newton(s, z, K, t0, cuts=cuts["cuts"])
    if how != "dd":
        z, zl, res, stalled = newton(s, z, K, t0, cuts=cuts["cuts"] + [0.0]); f64_period = 2 * z[-1]; J = s.F(z, jac=True)[1]
        if J is None: sys.exit(f"FAIL solution {k}: the integration of a segment blows up from this start")
        per, weak = per_residual(J)
        print(f"float64 ends at period {f64_period:.12f}, |R| {res:.2e}{' (stalled)' if stalled else ''}; the period moves {per:.2e} per unit of residual (2-norm), "
              f"{weak:.2e} with multisolver.weak_directions; times 1e-14 that is {per * 1e-14:.1e}")
        if how == "auto": how = "dd" if per * 1e-14 > 1e-6 else "f64"; print(f"the residual is taken in {'double-double' if how == 'dd' else 'float64'}")
    if how == "dd":
        z, zl, res, stalled = newton(s, z, K, t0, double_double(s, z, K, t0), cuts=cuts["ddcuts"] + [0.0]); per = per_residual(SHARP[0] if SHARP else s.F(z, jac=True)[1])[0]
        if f64_period: print(f"double-double ends at period {2 * z[-1]:.12f}, {2 * z[-1] - f64_period:+.1e} from float64")
    la, mu = s.rates(z); info = s.info(z); D = 2 * z[-1]; diff = D - period
    rates = [f"{a:.5f}" + ("c" if abs(b.imag) > 1e-6 * abs(b) else "") for a, b in zip(la[:7], mu[:7])]
    print(f"period {D:.12f}, minus the file's {diff:+.2e}; |R| {res:.2e} in {how}; the period moves {per:.2e} per unit of residual")
    print(f"field at the center {info['hc']:.6f}, largest 2m/r {info['m2']:.6f}; rates ln|mu|/T, largest first (c: a complex pair): {' '.join(rates)}")
    if "state" in KW: np.savez(KW["state"], z=z, zl=zl, N=N, K=K, nst=s.nst)
    ok = not (how == "dd" and stalled) and res < float(KW.get("restol", 1e-6)) and abs(diff) < float(KW.get("tol", 1e-7))
    if "csv" in FLAGS:
        key = [str(k), str(N), os.environ["YMAX"], str(K), str(s.nst), f"{shift:g}", source, points, first, KW.get("cuts", "").replace(",", " "), KW.get("ddcuts", "").replace(",", " ")]; rows = [r for r in csv.reader(open(OUT, newline=""))][1:] if OUT.exists() else []
        rows = [r for r in rows if r[:11] != key] + [key + ["yes" if res < float(KW.get("restol", 1e-6)) else "no", f"{D:.12f}", f"{diff:.2e}", how, f"{res:.2e}", f"{per:.2e}"] + rates]
        with open(OUT, "w", newline="") as f: w = csv.writer(f, lineterminator="\n"); w.writerow(HEAD); w.writerows(sorted(rows, key=lambda r: (int(r[0]), int(r[1]), r[2], int(r[3]), r[5], r[6], r[7], r[8], r[9], r[10])))
    print(f"{'ok  ' if ok else 'FAIL'} solution {k} against the file's period {period:.10f} ({time.time() - t0:.0f}s)"); sys.exit(not ok)


def compare(k):
    """a solved state against the data file at the segment times: field at the center and cone radius / T, with one common time shift fitted"""
    S2 = solver()[1]; _, _, F = read(k); q = np.load(KW["start"]); N, K = int(q["N"]), int(q["K"]); n = S2.Shoot2(N, K, 0.0).n
    u = q["z"][:-1].reshape(K, -1); t = np.pi * np.arange(K) / K
    center = np.polynomial.chebyshev.chebval(-1.0, u[:, :n].T) / math.sqrt(2); radius = np.exp(u[:, n])  # Chebyshev coefficients of h in y, then ln x_c
    miss = lambda d: np.r_[center - value(F["center"], t + d), radius / value(F["radius"], t + d) - 1]; d = 0.0
    for _ in range(20):
        r = miss(d); slope = (miss(d + 1e-7) - r) / 1e-7; d -= float(r @ slope / (slope @ slope))
    r = miss(d); dc, dr = np.abs(r[:K]).max(), np.abs(r[K:]).max(); ok = max(dc, dr) < float(KW.get("tol", 1e-6))
    print(f"{'ok  ' if ok else 'FAIL'} solution {k}, N {N}: field at the center off by {dc:.2e}, cone radius by {dr:.2e} (relative), at {K} times, time shift {d:.1e}")
    if "csv" in FLAGS:
        key = [str(k), str(N), str(K)]; rows = list(csv.reader(open(FUNC, newline="")))[1:] if FUNC.exists() else []
        rows = [r for r in rows if r[:3] != key] + [key + [f"{d:.2e}", f"{dc:.2e}", f"{dr:.2e}"]]
        with open(FUNC, "w", newline="") as f:
            w = csv.writer(f, lineterminator="\n"); w.writerow(["solution", "n", "segments", "time_shift", "center_diff", "radius_rel_diff"]); w.writerows(sorted(rows, key=lambda r: tuple(map(int, r[:3]))))
    sys.exit(not ok)


if __name__ == "__main__":
    run = {"data": data_check, "solve": solve, "compare": compare}
    if len(ARGS) != 2 or ARGS[0] not in run: sys.exit(__doc__)
    run[ARGS[0]](int(ARGS[1]))
