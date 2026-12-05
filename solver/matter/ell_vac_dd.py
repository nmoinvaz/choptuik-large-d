#!/usr/bin/env python3
"""The near-vacuum guard of ell_collapse.py (l = 0) in double-double arithmetic, for #1156 stage 1b.

    python3 ell_vac_dd.py run OUT_PREFIX D DX [--A=1e-10] [--eps=0.5] [--cfl=0.3] [--t_end=7.0] [--width=1.0]
                              [--f64] [--wall=3600]
    python3 ell_vac_dd.py selftest [--n=100000] [--mutate=prod]

At a = alpha = 1 and l = 0, ell_collapse.compute_rhs is linear in (chi, X, Pt):
    chi_t = Pt,   X_t = (Pt_{i+1} - Pt_{i-1}) / (r_{i+1} - r_{i-1}),
    Pt_t  = (N+1) (r_{i+1}^N X_{i+1} - r_{i-1}^N X_{i-1}) / (r_{i+1}^(N+1) - r_{i-1}^(N+1))   (Evans differencing),
with N = D - 2, the centre closure dPt_0 = (N+1) (X_1 r_2^3 - X_2 r_1^3) / (r_1 r_2^3 - r_2 r_1^3), X_0 = 0, the
outgoing condition at r_max (one-sided second-order derivative plus (N/2) u / r), and the Kreiss-Oliger term
eps / (16 h_i) (u_{i+2} - 4 u_{i+1} + 6 u_i - 4 u_{i-1} + u_{i-2}) with parity ghosts at r = 0, on
r = 0.05 sinh(x / 0.05), x = i dx, r_max = 30, RK4 at dt = cfl min(r_{i+1} - r_i). This file evolves that system with
every operation in double-double (about 32 digits): hi/lo pairs of float64 with the error-free sum of Knuth (TAOCP
vol. 2) and the product of Dekker (Numer. Math. 18, 224 (1971)), combined as in Hida, Li and Bailey's QD library
(2001; its accurate addition), compiled by numba. The grid, the differencing coefficients, dt / 2 and dt / 6 and the
initial data (a Gaussian chi = A exp(-((r - 3) / width)^2), X = chi_r, Pt = 0) are computed with Python's decimal at
60 digits and rounded to double-double, so they carry no float64 rounding. --f64 runs the same operations rounded to
float64 (every low part dropped), the must-fail control of #1156 stage 1b.

run writes OUT_PREFIX.json (status: 0 finite to t_end, -1 not finite, 3 wall cap; g = max |d chi(0)/dt| / A over
consecutive steps and its time; steps, points, wall seconds) and OUT_PREFIX_central.npy (t, chi(0) / A, every 10th
step). Exit 0 if status 0.

selftest checks the double-double sum, product and quotient, inside numba's compiled code, against decimal at 60
digits on --n random pairs spread over 600 binary orders of magnitude: the relative error must stay below 1e-30.
--mutate=prod drops the low part of the exact product, which must fail it. Exit 0 on a pass.
"""
import json
import os
import sys
import time
from decimal import Decimal, getcontext

import numpy as np
from numba import njit

F64 = "--f64" in sys.argv
MUT_PROD = "--mutate=prod" in sys.argv
SPLIT = 134217729.0  # 2^27 + 1
getcontext().prec = 60


# ---- double-double scalars (numba reads F64 and MUT_PROD once, when it compiles) ----

@njit(inline="always")
def two_sum(a, b):
    s = a + b
    bb = s - a
    return s, (a - (s - bb)) + (b - bb)


@njit(inline="always")
def quick_two_sum(a, b):
    s = a + b
    return s, b - (s - a)


@njit(inline="always")
def two_prod(a, b):
    p = a * b
    if MUT_PROD:
        return p, 0.0
    t = SPLIT * a
    ah = t - (t - a)
    al = a - ah
    t = SPLIT * b
    bh = t - (t - b)
    bl = b - bh
    return p, ((ah * bh - p) + ah * bl + al * bh) + al * bl


@njit(inline="always")
def add(ah, al, bh, bl):
    if F64:
        return ah + bh, 0.0
    s1, s2 = two_sum(ah, bh)
    t1, t2 = two_sum(al, bl)
    s2 += t1
    s1, s2 = quick_two_sum(s1, s2)
    s2 += t2
    return quick_two_sum(s1, s2)


@njit(inline="always")
def sub(ah, al, bh, bl):
    return add(ah, al, -bh, -bl)


@njit(inline="always")
def mul(ah, al, bh, bl):
    if F64:
        return ah * bh, 0.0
    p1, p2 = two_prod(ah, bh)
    p2 += ah * bl + al * bh
    return quick_two_sum(p1, p2)


@njit(inline="always")
def div(ah, al, bh, bl):
    if F64:
        return ah / bh, 0.0
    q1 = ah / bh
    ph, pl = mul(bh, bl, q1, 0.0)
    rh, rl = sub(ah, al, ph, pl)
    q2 = rh / bh
    ph, pl = mul(bh, bl, q2, 0.0)
    rh, rl = sub(rh, rl, ph, pl)
    q3 = rh / bh
    q1, q2 = quick_two_sum(q1, q2)
    return add(q1, q2, q3, 0.0)


# ---- setup in decimal ----

def dd(x):
    """decimal -> (hi, lo)"""
    h = float(x)
    return h, float(x - Decimal(h))


def dd_array(vals):
    hl = np.array([dd(v) for v in vals])
    return np.ascontiguousarray(hl[:, 0]), np.ascontiguousarray(hl[:, 1])


def dexp(x):
    return x.exp()


def dpow(r, p):  # r^p for r >= 0
    return Decimal(0) if r == 0 else dexp(p * r.ln())


def setup(D, dx, A, eps, cfl, width, Lg=0.05, rmax=30.0):
    """grid size as ell_collapse.make_grid; every coefficient in decimal"""
    nn = int(round(Lg * np.arcsinh(rmax / Lg) / dx))
    Ld, dxd, Ne = Decimal(repr(Lg)), Decimal(repr(dx)), Decimal(repr(D)) - 2
    r = []
    for i in range(nn + 1):
        y = i * dxd / Ld
        r.append(Ld * (dexp(y) - dexp(-y)) / 2)
    N = len(r)
    rN = [dpow(v, Ne) for v in r]
    rN1 = [dpow(v, Ne + 1) for v in r]
    cX = [Decimal(0)] * N
    cPp = [Decimal(0)] * N
    cPm = [Decimal(0)] * N
    for i in range(1, N - 1):
        cX[i] = 1 / (r[i + 1] - r[i - 1])
        den = rN1[i + 1] - rN1[i - 1]
        cPp[i] = (Ne + 1) * rN[i + 1] / den
        cPm[i] = (Ne + 1) * rN[i - 1] / den
    r1, r2 = r[1], r[2]
    den = r1 * r2 ** 3 - r2 * r1 ** 3
    k1, k2 = (Ne + 1) * r2 ** 3 / den, (Ne + 1) * r1 ** 3 / den
    q0, q1, q2 = r[N - 3], r[N - 2], r[N - 1]
    w0 = (q2 - q1) / ((q0 - q1) * (q0 - q2))
    w1 = (q2 - q0) / ((q1 - q0) * (q1 - q2))
    w2 = (2 * q2 - q0 - q1) / ((q2 - q0) * (q2 - q1)) + Ne / 2 / q2
    epsd = Decimal(repr(eps))
    sc = [epsd / (16 * (r[i + 1] - r[i])) for i in range(N - 1)] + [Decimal(0)]
    hmin = min(r[i + 1] - r[i] for i in range(N - 1))
    dt = float(Decimal(repr(cfl)) * hmin)  # a float64 step, used exactly
    Ad, wd = Decimal(repr(A)), Decimal(repr(width))
    chi = [Ad * dexp(-((v - 3) / wd) ** 2) for v in r]
    X = [-2 * (v - 3) / wd ** 2 * c for v, c in zip(r, chi)]
    X[0] = Decimal(0)
    co = dict(cX=dd_array(cX), cPp=dd_array(cPp), cPm=dd_array(cPm), sc=dd_array(sc))
    consts = np.array([*dd(k1), *dd(k2), *dd(w0), *dd(w1), *dd(w2), *dd(Decimal(dt) / 2), *dd(Decimal(dt) / 6)])
    state = np.zeros((6, N))
    state[0], state[1] = dd_array(chi)
    state[2], state[3] = dd_array(X)
    if F64:
        for k in (co["cX"], co["cPp"], co["cPm"], co["sc"]):
            k[1][:] = 0.0
        consts[1::2] = 0.0
        state[1::2] = 0.0
    return dict(N=N, dt=dt, co=co, consts=consts, state=state, r=np.array([float(v) for v in r]))


# ---- evolution ----

@njit
def rhs(s, out, cXh, cXl, cPh, cPl, cMh, cMl, sch, scl, k):
    """out = L s, s and out of shape (6, N): chi (h, l), X (h, l), Pt (h, l)"""
    N = s.shape[1]
    k1h, k1l, k2h, k2l, w0h, w0l, w1h, w1l, w2h, w2l = k[0], k[1], k[2], k[3], k[4], k[5], k[6], k[7], k[8], k[9]
    # centre
    out[0, 0], out[1, 0] = s[4, 0], s[5, 0]
    out[2, 0], out[3, 0] = 0.0, 0.0
    ah, al = mul(k1h, k1l, s[2, 1], s[3, 1])
    bh, bl = mul(k2h, k2l, s[2, 2], s[3, 2])
    out[4, 0], out[5, 0] = sub(ah, al, bh, bl)
    for i in range(1, N - 1):
        out[0, i], out[1, i] = s[4, i], s[5, i]
        dh, dl = sub(s[4, i + 1], s[5, i + 1], s[4, i - 1], s[5, i - 1])
        out[2, i], out[3, i] = mul(dh, dl, cXh[i], cXl[i])
        ah, al = mul(cPh[i], cPl[i], s[2, i + 1], s[3, i + 1])
        bh, bl = mul(cMh[i], cMl[i], s[2, i - 1], s[3, i - 1])
        out[4, i], out[5, i] = sub(ah, al, bh, bl)
    # outgoing condition: -(w0 u_{k-2} + w1 u_{k-1} + (w2 + (N/2)/r) u_k)
    j = N - 1
    for f in range(3):
        ah, al = mul(w0h, w0l, s[2 * f, j - 2], s[2 * f + 1, j - 2])
        bh, bl = mul(w1h, w1l, s[2 * f, j - 1], s[2 * f + 1, j - 1])
        ah, al = add(ah, al, bh, bl)
        bh, bl = mul(w2h, w2l, s[2 * f, j], s[2 * f + 1, j])
        ah, al = add(ah, al, bh, bl)
        out[2 * f, j], out[2 * f + 1, j] = -ah, -al
    # Kreiss-Oliger, parity ghosts: chi, Pt even, X odd
    for i in range(0, N - 2):
        for f in range(3):
            par = -1.0 if f == 1 else 1.0
            uh, ul = s[2 * f], s[2 * f + 1]
            if i >= 2:
                m2h, m2l = uh[i - 2], ul[i - 2]
            else:
                m2h, m2l = par * uh[2 - i], par * ul[2 - i]
            if i >= 1:
                m1h, m1l = uh[i - 1], ul[i - 1]
            else:
                m1h, m1l = par * uh[1], par * ul[1]
            ah, al = add(uh[i + 2], ul[i + 2], m2h, m2l)
            bh, bl = add(uh[i + 1], ul[i + 1], m1h, m1l)
            bh, bl = mul(bh, bl, 4.0, 0.0)
            ah, al = sub(ah, al, bh, bl)
            bh, bl = mul(uh[i], ul[i], 6.0, 0.0)
            ah, al = add(ah, al, bh, bl)
            ah, al = mul(sch[i], scl[i], ah, al)
            out[2 * f, i], out[2 * f + 1, i] = sub(out[2 * f, i], out[2 * f + 1, i], ah, al)
    out[2, 0], out[3, 0] = 0.0, 0.0


@njit
def axpy(y, s, ch, cl, kk):
    """y = s + c kk over the three fields"""
    N = s.shape[1]
    for f in range(3):
        for i in range(N):
            ph, pl = mul(ch, cl, kk[2 * f, i], kk[2 * f + 1, i])
            y[2 * f, i], y[2 * f + 1, i] = add(s[2 * f, i], s[2 * f + 1, i], ph, pl)


@njit
def chunk(s, nsteps, dt, consts, cXh, cXl, cPh, cPl, cMh, cMl, sch, scl, hist, hoff):
    """nsteps RK4 steps; hist[hoff + j] = chi(0) (h, l) after step j"""
    N = s.shape[1]
    k1 = np.empty_like(s); k2 = np.empty_like(s); k3 = np.empty_like(s); k4 = np.empty_like(s)
    tmp = np.empty_like(s)
    k = consts[:10]
    h2h, h2l, h6h, h6l = consts[10], consts[11], consts[12], consts[13]
    for step in range(nsteps):
        rhs(s, k1, cXh, cXl, cPh, cPl, cMh, cMl, sch, scl, k)
        axpy(tmp, s, h2h, h2l, k1)
        tmp[2, 0], tmp[3, 0] = 0.0, 0.0
        rhs(tmp, k2, cXh, cXl, cPh, cPl, cMh, cMl, sch, scl, k)
        axpy(tmp, s, h2h, h2l, k2)
        tmp[2, 0], tmp[3, 0] = 0.0, 0.0
        rhs(tmp, k3, cXh, cXl, cPh, cPl, cMh, cMl, sch, scl, k)
        axpy(tmp, s, dt, 0.0, k3)
        tmp[2, 0], tmp[3, 0] = 0.0, 0.0
        rhs(tmp, k4, cXh, cXl, cPh, cPl, cMh, cMl, sch, scl, k)
        for f in range(3):
            for i in range(N):
                ah, al = add(k2[2 * f, i], k2[2 * f + 1, i], k3[2 * f, i], k3[2 * f + 1, i])
                ah, al = mul(ah, al, 2.0, 0.0)
                ah, al = add(ah, al, k1[2 * f, i], k1[2 * f + 1, i])
                ah, al = add(ah, al, k4[2 * f, i], k4[2 * f + 1, i])
                ah, al = mul(ah, al, h6h, h6l)
                s[2 * f, i], s[2 * f + 1, i] = add(s[2 * f, i], s[2 * f + 1, i], ah, al)
        s[2, 0], s[3, 0] = 0.0, 0.0
        hist[hoff + step, 0] = s[0, 0]
        hist[hoff + step, 1] = s[1, 0]


def opt(name, default):
    return next((a.split("=", 1)[1] for a in sys.argv if a.startswith(f"--{name}=")), default)


def run():
    prefix, D, dx = sys.argv[2], float(sys.argv[3]), float(sys.argv[4])
    A, eps, cfl = float(opt("A", "1e-10")), float(opt("eps", "0.5")), float(opt("cfl", "0.3"))
    t_end, width, wall = float(opt("t_end", "7.0")), float(opt("width", "1.0")), float(opt("wall", "3600"))
    t0 = time.time()
    S = setup(D, dx, A, eps, cfl, width)
    t_setup = time.time() - t0
    s, dt, co, consts = S["state"], S["dt"], S["co"], S["consts"]
    nsteps = int(np.ceil(t_end / dt))
    hist = np.zeros((nsteps + 1, 2))
    hist[0] = s[0, 0], s[1, 0]
    status, done, blk = 0, 0, 500
    while done < nsteps:
        m = min(blk, nsteps - done)
        chunk(s, m, dt, consts, *co["cX"], *co["cPp"], *co["cPm"], *co["sc"], hist, done + 1)
        done += m
        if not np.isfinite(s).all():
            status = -1
            break
        if time.time() - t0 > wall:
            status = 3
            break
    h = hist[:done + 1]
    # d chi(0)/dt per step: the double-double difference, then to float64
    dchi = np.abs((h[1:, 0] - h[:-1, 0]) + (h[1:, 1] - h[:-1, 1])) / dt
    j = int(np.nanargmax(dchi)) if np.isfinite(dchi).any() else 0
    rec = dict(D=D, dx=dx, A=A, eps=eps, cfl=cfl, t_end=t_end, width=width, arithmetic="f64" if F64 else "dd",
               status=status, steps=done, steps_planned=nsteps, t=done * dt, dt=dt, points=S["N"],
               g=float(dchi[j] / A), t_g=float(j * dt), setup_s=round(t_setup, 1),
               wall_s=round(time.time() - t0, 1), code_sha256=_sha())
    tt = np.arange(done + 1) * dt
    np.save(prefix + "_central.npy", np.stack([tt[::10], (h[::10, 0] + h[::10, 1]) / A], axis=1))
    json.dump(rec, open(prefix + ".json", "w"), indent=1)
    print(json.dumps(rec), flush=True)
    return 0 if status == 0 else 1


def _sha():
    import hashlib
    return hashlib.sha256(open(os.path.abspath(__file__), "rb").read()).hexdigest()[:16]


# ---- selftest ----

@njit
def _ops(a, b, out):
    for i in range(a.shape[0]):
        out[i, 0], out[i, 1] = add(a[i, 0], a[i, 1], b[i, 0], b[i, 1])
        out[i, 2], out[i, 3] = mul(a[i, 0], a[i, 1], b[i, 0], b[i, 1])
        out[i, 4], out[i, 5] = div(a[i, 0], a[i, 1], b[i, 0], b[i, 1])


def selftest():
    n = int(opt("n", "100000"))
    rng = np.random.default_rng(1156)

    def draw():
        h = rng.uniform(1, 2, n) * np.exp2(rng.integers(-300, 300, n)) * rng.choice([-1.0, 1.0], n)
        lo = h * rng.uniform(-1, 1, n) * 2.0 ** -54
        s = h + lo
        return np.stack([s, lo - (s - h)], axis=1)  # a valid (hi, lo) pair

    a, b = draw(), draw()
    a[: n // 10, 0] = -b[: n // 10, 0] * (1 + rng.uniform(-1, 1, n // 10) * 2.0 ** -40)  # near-cancelling sums
    a[: n // 10, 1] = 0.0
    out = np.zeros((n, 6))
    _ops(a, b, out)
    worst = {}
    for name, k, f in (("add", 0, lambda x, y: x + y), ("mul", 2, lambda x, y: x * y), ("div", 4, lambda x, y: x / y)):
        w = 0.0
        for i in range(n):
            x = Decimal(a[i, 0]) + Decimal(a[i, 1])
            y = Decimal(b[i, 0]) + Decimal(b[i, 1])
            exact = f(x, y)
            got = Decimal(out[i, k]) + Decimal(out[i, k + 1])
            if exact != 0:
                w = max(w, float(abs(got - exact) / abs(exact)))
        worst[name] = w
    ok = all(v < 1e-30 for v in worst.values())
    print(json.dumps(dict(n=n, mutate="prod" if MUT_PROD else "none", worst_rel=worst, bar=1e-30, passed=ok)))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(selftest() if sys.argv[1] == "selftest" else run())
