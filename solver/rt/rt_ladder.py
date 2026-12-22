"""What makes the RT system's deep directions: the grid, a set of analytic roots, or the horizon branch s^lambda_4
(issue #1023, notes/RT_FORMULATION.md 14.2, which holds the bars).

    python3 solver/rt/rt_ladder.py root START.npz --out ROOT.npz [--N N] [--horizon K]
    python3 solver/rt/rt_ladder.py dirs ROOT.npz --out DIR [--rough 8] [--smooth 2]
    python3 solver/rt/rt_ladder.py read DIR101 DIR121 DIR141 [--second ROOT2.npz] [--out OUT.json]
    python3 solver/rt/rt_ladder.py forecast DIR141 --to 161
    python3 solver/rt/rt_ladder.py exponent DIR141
    python3 solver/rt/rt_ladder.py amplitude DIR141 [--plant [--mutate=shift]]
    python3 solver/rt/rt_ladder.py rows DIR101 DIR101K7
    python3 solver/rt/rt_ladder.py planted CASE [--mutate=lambda2|samegrid|noise]      CASE: branch, family, grid, rows,
                                                                                       exponent
    python3 solver/rt/rt_ladder.py same START.npz

root   Newton in arb at --prec bits (320) from a stored double-double state (resampled exactly in xi with --N). Full
       steps, and a rise of max|F| does not end the run: along the deep directions it is the quadratic term of the step.
dirs   x = J^-1 v at a root for the first --rough right-hand sides of rt_sigma.py and for --smooth analytic ones, each
       kept at full precision in its own file, so a stopped run goes on where it was.
read   the tests T1 to T5 and T7 of 14.2 on a sequence of grids, and T6 with --second.
rows   the gains of pairs 1 and 2 with the horizon's Taylor rows (K > 0) over those without, on one grid.
exponent   Re lambda from the Chebyshev tail of each p_j itself: the value for which |c_m| follows branch_coeff on
       m = 60 .. 3N/4, with the rms of the fit in ln |c_m| (planted: 21.1275 +- 0.5 on the branch, and an rms above 1 or
       a miss by more than 5 on the analytic family). --mutate=lambda2 plants 5.32 and must fail.
amplitude   lambda (real and imaginary part) of pairs 1 to 3 from omega_4 next to xi = -1, against lambda_4 - i k / mu.
       --plant puts copies of a known branch in place of the directions; --mutate=shift plants Re lambda = 18, must fail.
planted   the same readings on operators whose answer is known. For rows: 7 Taylor rows must leave the branch of exponent
       21.13 and must cure an operator that lacks a row next to xi = -1. That of exponent 5.32 is printed beside them.
       --mutate=norows leaves the Taylor rows out.
same   the fast residual and solver against rt_mp's and rt_mpsolve's.

The products are rt_mp.RTmp.residual_m's, with its matrix products done by flint's arb_mat (class Mat); the inner solver is
rt_mpsolve.fgmres's method (Saad, doi:10.1137/0914028) with arb_mat vectors, preconditioned by rt_mpsolve.LUdd. Every
solution's residual is evaluated again with the plain operator.
"""
import os
for _v in ("VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(_v, "2")
import sys
import json
import math
import time
import argparse
import numpy as np
import flint
import mpmath

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rt_model import RT
from rt_mp import RTmp, interp_matrix
import rt_mpsolve as mps

arb, arb_mat = flint.arb, flint.arb_mat
PREC = 320
PAIRS = 3
FINE = 241
BARS = dict(tail_ok=1e-15, tail_grid=1e-6, off_ok=1e-20, off_grid=1e-10, sine_ok=0.1, sine_grid=0.9,
            fall=(0.1, 10.0), fall_set=100.0, smooth_ok=1e-6, smooth_set=0.1, second_ok=1e-30, second_set=1e-20,
            delta_ok=1e-18, delta_set=1e-15, root=1e-75)


# ------------------------------------------------------------------------------------------------ fast products
class Mat(np.ndarray):
    """An object array of arb whose .dot with a matrix is flint's product."""

    def dot(self, b):
        if b.ndim != 2:
            return np.asarray(self).dot(np.asarray(b))
        A, B = _am(self), _am(b)
        out = np.array((A * B).entries(), dtype=object)
        return out.reshape((self.shape[0], b.shape[1])).view(Mat)


def _am(a):
    m = getattr(a, "am", None)
    if m is None:
        m = arb_mat(a.shape[0], a.shape[1], list(np.asarray(a).ravel()))
    return m


def constant(a):
    a = np.array(a, dtype=object).view(Mat)
    a.am = _am(a)
    return a


class RTfast(RTmp):
    def __init__(self, *a, **k):
        super().__init__(*a, **k)
        self.DxT, self.Dper, self.Dant = constant(self.DxT), constant(self.Dper), constant(self.Dant)
        if self.K:
            self.TRmT = constant(self.TRmT)

    def unpack_m(self, z):
        w1, w2, w3, w4, mu = super().unpack_m(np.asarray(z))
        return w1.view(Mat), w2.view(Mat), w3.view(Mat), w4.view(Mat), mu

    def residual_m(self, z):
        F = np.asarray(super().residual_m(z))
        F[-1] = getattr(F[-1], "item", lambda: F[-1])()     # numpy leaves the phase row's sum a 0-d Mat
        return F


def gmres(apply, precond, b, tol=1e-30, max_products=250):
    """rt_mpsolve.fgmres with the vectors as arb_mat columns."""
    L = len(b)
    col = lambda v: arb_mat(L, 1, list(v))
    arr = lambda m: np.array(m.entries(), dtype=object)
    beta = mps.nrm2(b)
    if not float(beta) > 0:
        return b * 0, dict(products=0, rel=0.0, converged=True)
    V, VT, Z, H, cs, sn, g = [col(mps.mids(b / beta))], [], [], [], [], [], [beta]
    VT.append(V[0].transpose())
    rel = 1.0
    for k in range(max_products):
        z = mps.mids(precond(arr(V[k])))
        w = col(apply(z)).mid()
        h = []
        for v, vt in zip(V, VT):
            hij = (vt * w)[0, 0].mid()
            w = (w - v * hij).mid()
            h.append(hij)
        hk1 = (w.transpose() * w)[0, 0].mid().sqrt().mid()
        h.append(hk1)
        Z.append(z)
        for i in range(k):
            t1 = (cs[i] * h[i] + sn[i] * h[i + 1]).mid()
            h[i + 1] = (-sn[i] * h[i] + cs[i] * h[i + 1]).mid()
            h[i] = t1
        d = (h[k] * h[k] + h[k + 1] * h[k + 1]).sqrt().mid()
        cs.append((h[k] / d).mid())
        sn.append((h[k + 1] / d).mid())
        h[k] = d
        g.append((-sn[k] * g[k]).mid())
        g[k] = (cs[k] * g[k]).mid()
        H.append(h)
        rel = abs(float(g[k + 1])) / float(beta)
        if rel <= tol or not float(hk1) > 0:
            break
        V.append((w * (1 / hk1)).mid())
        VT.append(V[-1].transpose())
    m = len(Z)
    y = [arb(0)] * m
    for i in range(m - 1, -1, -1):
        acc = g[i]
        for j in range(i + 1, m):
            acc = acc - H[j][i] * y[j]
        y[i] = (acc / H[i][i]).mid()
    x = b * 0
    for j in range(m):
        x = x + y[j] * Z[j]
    return mps.mids(x), dict(products=m, rel=rel, converged=rel <= tol)


def solve(apply, precond, b, tol, max_products=250, rounds=6):
    """x with |b - A x|_2 <= tol |b|_2, by rounds of gmres to 1e-30 on the residual formed anew."""
    nb = float(mps.nrm2(b))
    x, r, info = b * 0, b, dict(products=0, rounds=0)
    for _ in range(rounds):
        dx, i = gmres(apply, precond, r, tol=max(1e-30, 0.1 * tol * nb / float(mps.nrm2(r))),
                      max_products=max_products)
        x = mps.mids(x + dx)
        r = mps.mids(b - apply(x))
        info["products"] += i["products"]
        info["rounds"] += 1
        info["rel"] = float(mps.nrm2(r)) / nb
        if info["rel"] <= tol:
            break
    return x, info


# ------------------------------------------------------------------------------------------------ exact files
def pack_arb(v):
    """bytes strings 'mantissa:exponent' (hex, decimal) of the midpoints"""
    out = []
    for x in v:
        m, e = x.mid().man_exp()
        out.append(f"{int(m):x}:{int(e)}".encode())
    return np.array(out)


def unpack_arb(s):
    out = np.empty(len(s), dtype=object)
    two = arb(2)
    for i, t in enumerate(s):
        m, e = t.decode().split(":")
        out[i] = arb(int(m, 16)) * two ** int(e)
    return out


def write_npz(path, **arrays):
    tmp = path + ".part.npz"
    np.savez_compressed(tmp, **arrays)
    os.replace(tmp, path)


def utc():
    return time.strftime("%H:%M:%S", time.gmtime())


# ------------------------------------------------------------------------------------------------ the RT system
def exact_dt(rm, coeffs, anti, odd):
    """sum over (a, b) of (p cos(a' t) + q sin(a' t)) xi^b', a' = a (+ 1/2 if anti), b' = b (2 b + 1 if odd), in arb"""
    f = np.full((rm.Nt, rm.N + 1), arb(0), dtype=object)
    for a in range(coeffs.shape[0]):
        w = arb(a) + (arb(1) / 2 if anti else 0)
        for b in range(coeffs.shape[1]):
            e = 2 * b + 1 if odd else b
            tt = [arb(float(coeffs[a, b, 0])) * (w * t).cos() + arb(float(coeffs[a, b, 1])) * (w * t).sin()
                  for t in rm.tm]
            xx = [x ** e for x in rm.xm]
            f = f + np.array([[p * q for q in xx] for p in tt], dtype=object)
    return f


def smooth_v(rm, i, f64=False):
    """the i-th analytic right-hand side: one row block's function each, the same functions on every grid"""
    rng = np.random.default_rng(10230 + i)
    f = [exact_dt(rm, rng.normal(size=(3, 2, 2)), False, True)]
    f += [exact_dt(rm, rng.normal(size=(3, 4, 2)), False, False) for _ in range(2)]
    f += [exact_dt(rm, rng.normal(size=(2, 4, 2)), True, False)]
    v = mps.mids(np.concatenate([f[0][:, rm.pos].ravel(), f[1].ravel(), f[2].ravel(), f[3].ravel(), [arb(0)]]))
    return mps.obj(mps.to_f64(v)) if f64 else v


def rough_vs(L, n, seed=163):
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(n):
        v = mps.obj(rng.normal(size=L))
        out.append(mps.mids(v * arb(1.0 / mps.amax(v))))
    return out


class RTsys:
    """The RT system linearized at a root: products on its own grid and on finer ones, polynomials, interpolation."""

    def __init__(self, path, prec=PREC):
        d = np.load(path)
        self.path, self.D, self.Nt, self.N, self.K = path, float(d["D"]), int(d["Nt"]), int(d["N"]), int(d["horizon"])
        self.rm = RTfast(self.D, self.Nt, self.N, prec=prec, horizon=self.K)
        self.z = unpack_arb(d["z"])
        self.maxF = float(d["maxF"])
        self.cache = {}

    def apply(self, u):
        return mps.jv_central(self.rm.residual_m, self.z, u)

    def precond(self):
        return mps.LUdd(RT(self.D, self.Nt, self.N, horizon=self.K).jacobian(mps.to_f64(self.z)), overwrite=True)

    def fields(self, x):
        w1, w2, w3, w4, mu = self.rm.unpack_m(x)
        return np.concatenate([np.asarray(w) for w in (w1, w2, w3, w4)]), [mu]

    def interp(self, x, N):
        """x as polynomials on Nt x N, packed for a system of that N"""
        if N == self.N:
            return x
        if N not in self.cache:
            rf = RTfast(self.D, self.Nt, N, prec=self.rm.prec)
            self.cache[N] = (rf, constant(interp_matrix(list(self.rm.xm), list(rf.xm), self.N).T.copy()))
        rf, MT = self.cache[N]
        w = [f.dot(MT) for f in self.rm.unpack_m(x)[:4]]
        return np.asarray(rf.pack(*[np.asarray(f) for f in w], self.rm.unpack_m(x)[4]))

    def apply_fine(self, x, N):
        """J x on Nt x N, at this root and this x taken as polynomials"""
        y, z = self.interp(x, N), self.interp(self.z, N)
        rf = self.cache[N][0] if N != self.N else RTfast(self.D, self.Nt, N, prec=self.rm.prec)
        return mps.jv_central(rf.residual_m, z, y)

    def tau(self):
        """the truncation in xi: max|F| of the root, taken as polynomials, on the FINE grid"""
        z = self.interp(self.z, FINE)
        return mps.amax(self.cache[FINE][0].residual_m(z))

    def smooth(self, i, f64=False):
        return smooth_v(self.rm, i, f64)

    def exponent(self):
        """(Re lambda_4, mu) from the root: lambda_4 = -<a_4> / mu, a_4 = -((D - 4) mu + (D - 2) omega_2^+)/2 at
        xi = -1 (13.1), omega_2^+(-1) = -omega_2^-(1)"""
        w2, mu = self.rm.unpack_m(self.z)[1], self.z[-1]
        a4 = -((self.D - 4) * mu - (self.D - 2) * sum(w2[:, 0], arb(0)) / self.Nt) / 2
        return float((-a4 / mu).mid()), float(mu.mid())

    def harmonics(self, x):
        """the share of omega_4 in each |k| = 1/2, 3/2, ..."""
        w4 = mps.to_f64(np.asarray(self.rm.unpack_m(x)[3]).ravel()).reshape(self.Nt, self.N + 1)
        rt = self.rm
        G = np.fft.fft(w4 * np.exp(-0.5j * rt.t)[:, None], axis=0)
        k = np.abs(np.fft.fftfreq(self.Nt, 1.0 / self.Nt) + 0.5)
        p = (np.abs(G) ** 2).sum(axis=1)
        return [float(p[np.abs(k - q - 0.5) < 1e-9].sum() / p.sum()) for q in range(PAIRS + 2)]

    def delta(self):
        return self.rm.delta_m(self.z)[0].mid()


def newton_root(start, out, N=None, K=None, prec=PREC, it_max=10, log=print):
    flint.ctx.prec = prec
    d = np.load(start)
    D, Nt, N0 = float(d["D"]), int(d["Nt"]), int(d["N"])
    K = (int(d["horizon"]) if "horizon" in d else 0) if K is None else K
    N = N or N0
    z = mps.from_dd(d["zh"], d["zl"]) if "zh" in d else unpack_arb(d["z"])
    rm = RTfast(D, Nt, N, prec=prec, horizon=K)
    if N != N0:
        src = RTfast(D, Nt, N0, prec=prec)
        MT = constant(interp_matrix(list(src.xm), list(rm.xm), N0).T.copy())
        w = src.unpack_m(z)
        z = np.asarray(rm.pack(*[np.asarray(f.dot(MT)) for f in w[:4]], w[4]))
    z = mps.mids(z)
    F = rm.residual_m(z)
    r = mps.amax(F)
    log(f"{utc()} root: {start} (32x{N0}) on {Nt}x{N}, D {D}, K {K}, {prec} bits, max|F| {r:.3e}", flush=True)
    t = time.time()
    P = mps.LUdd(RT(D, Nt, N, horizon=K).jacobian(mps.to_f64(z)), overwrite=True)
    log(f"  f64 Jacobian and LU {time.time() - t:.0f} s, pivot ratio {P.pivot_ratio:.1e}", flush=True)
    steps = []
    for it in range(1, it_max + 1):
        if r <= BARS["root"]:
            break
        t = time.time()
        dz, info = gmres(lambda u: mps.jv_central(rm.residual_m, z, u), P, mps.mids(-F))
        z = mps.mids(z + dz)
        F = rm.residual_m(z)
        rn, m = mps.amax(F), mps.amax(dz)
        steps.append((r, rn, m))
        log(f"  {utc()} step {it}: max|F| {r:.3e} -> {rn:.3e}, max|dz| {m:.3e}, {info['products']} products to "
            f"{info['rel']:.1e}, {time.time() - t:.0f} s; Delta {rm.delta_m(z)[0].mid().str(40, radius=False)}", flush=True)
        r = rn
    plain = mps.amax(RTmp(D, Nt, N, prec=prec, horizon=K).residual_m(z))
    ok = plain <= BARS["root"]
    log(f"  max|F| by rt_mp's own residual {plain:.3e}: {'converged' if ok else 'NOT CONVERGED'}")
    write_npz(out, z=pack_arb(z), D=D, Nt=Nt, N=N, horizon=K, prec=prec, maxF=plain, steps=np.array(steps), start=start)
    return ok


def run_dirs(root, out, rough, smooth, prec=PREC, log=print):
    os.makedirs(out, exist_ok=True)
    flint.ctx.prec = prec
    s = RTsys(root, prec)
    todo = [("rough", i) for i in range(rough)] + [("smooth", i) for i in range(smooth)]
    todo = [(k, i) for k, i in todo if not os.path.exists(f"{out}/{k}{i}.npz")]
    log(f"{utc()} dirs: {root} {s.Nt}x{s.N} K {s.K}, max|F| {s.maxF:.2e}, {len(todo)} solves to do", flush=True)
    write_npz(f"{out}/root.npz", **dict(np.load(root)))
    if not todo:
        return True
    P = s.precond()
    vs = rough_vs(s.rm.L, rough)
    ok = True
    for kind, i in todo:
        t = time.time()
        v = vs[i] if kind == "rough" else s.smooth(i)
        tol = 1e-30 if kind == "rough" else 1e-60
        x, info = solve(s.apply, P, v, tol)
        log(f"  {utc()} {kind} {i}: max|x| / max|v| {mps.amax(x) / mps.amax(v):.4e}, residual {info['rel']:.1e}, "
            f"{info['products']} products in {info['rounds']} rounds, {time.time() - t:.0f} s", flush=True)
        ok &= info["rel"] <= tol
        write_npz(f"{out}/{kind}{i}.npz", x=pack_arb(x), v=pack_arb(v), rel=info["rel"])
    return ok


def load_dirs(path, prec=PREC):
    s = RTsys(f"{path}/root.npz", prec)
    get = lambda kind: [np.load(f"{path}/{kind}{i}.npz") for i in range(100) if os.path.exists(f"{path}/{kind}{i}.npz")]
    s.X = [unpack_arb(d["x"]) for d in get("rough")]
    s.V = [unpack_arb(d["v"]) for d in get("rough")]
    s.S = [unpack_arb(d["x"]) for d in get("smooth")]
    return s


# ------------------------------------------------------------------------------------------------ planted operators
class Model:
    """Real 2 x 2 blocks (y1, y2) of polynomials in xi, one block per harmonic k = 1/2, 3/2, 5/2 (and two more).

    branch   s y' - lambda y with s = 1 + xi and lambda = 21.1275 + i k / mu, whose bounded solution s^lambda is only
             finitely smooth;
    family   s y' - (n + c s / (xi - 1.5)) y, n = 3, 4, .., whose solution s^n (1.5 - xi)^c is analytic, and whose
             range misses one analytic v; two copies for each n;
    missing  s y' + 3 y, regular, whose row next to xi = -1 repeats its neighbour to 1e-35;
    grid     s y' + 3 y, regular, with the modes T_(N - 2 i) of block i made null (1e-35, 1e-32, 1e-29) on the grid."""
    LAM, MU = 21.1275, 0.129106

    def __init__(self, case, N, prec=PREC, lam=LAM, K=0):
        flint.ctx.prec = prec
        self.case, self.N, self.prec, self.nb, self.lam, self.K = case, N, prec, PAIRS + 1, lam, K
        rm = RTfast(5.0, 2, N, prec=prec)
        self.xm, self.D1 = rm.xm, np.asarray(rm.DxT).T
        self.L = 2 * (N + 1) * self.nb
        self.A = [self.block(i, self.xm, self.D1, True) for i in range(self.nb)]
        self.cache = {}

    def block(self, i, x, D1, own):
        n = len(x)
        Z = np.full((n, n), arb(0), dtype=object)
        I = np.array([[arb(int(a == b)) for b in range(n)] for a in range(n)], dtype=object)
        s = np.array([1 + v for v in x], dtype=object)[:, None]
        if self.case == "branch":
            om = arb(i + 0.5) / arb(self.MU)
            d, e = s * D1 - arb(self.lam) * I, I.copy()
            if own:
                self.taylor_rows(d, e, D1, self.lam)
            return np.block([[d, om * e], [-om * e, d]])
        if self.case == "missing":
            d, e = s * D1 + 3 * I, I.copy()
            if own:
                d[n - 2] = d[n - 3] + arb("1e-35") * d[n - 2]
                self.taylor_rows(d, e, D1, -3)
            return np.block([[d, Z], [Z, d]])
        if self.case == "family":
            c = arb("0.7") * (i + 1)
            a = np.array([i + 3 + c * (1 + v) / (v - arb("1.5")) for v in x], dtype=object)[:, None]
            d = s * D1 - a * I
            return np.block([[d, Z], [Z, d]])
        d = s * D1 + 3 * I
        if own:
            m = n - 1 - 2 * i
            q = np.array([(arb.pi() * j * m / (n - 1)).cos() for j in range(n)], dtype=object)
            r = d.dot(q) - arb(f"1e{-35 + 3 * i}") * q
            qq = (q * q).sum()
            d = d - np.outer(r, q) / qq
        return np.block([[d, Z], [Z, d]])

    def taylor_rows(self, d, e, D1, lam):
        """the rows next to xi = -1 as in RTmp's horizon rows: orders 1 .. K of s y' - lam y (in d) and of y (in e)"""
        n = len(d)
        r = np.array([arb(0)] * (n - 1) + [arb(1)], dtype=object)
        for k in range(1, self.K + 1):
            r = r.dot(D1) / k
            w = arb(float(n - 1) ** 2 / mps.amax(r))
            d[n - 1 - k], e[n - 1 - k] = w * (k - arb(lam)) * r, w * r

    def solve_all(self, vs):
        n = 2 * (self.N + 1)
        out = [np.empty(self.L, dtype=object) for _ in vs]
        for i, A in enumerate(self.A):
            B = arb_mat(n, len(vs), [v[i * n + r] for r in range(n) for v in vs])
            X = _am(A).solve(B)
            for j in range(len(vs)):
                for r in range(n):
                    out[j][i * n + r] = X[r, j].mid()
        return out

    def _apply(self, blocks, x):
        n = blocks[0].shape[0]
        return mps.mids(np.concatenate([np.array((_am(A) * arb_mat(n, 1, list(x[i * n:(i + 1) * n]))).entries(),
                                                 dtype=object) for i, A in enumerate(blocks)]))

    def apply(self, x):
        return self._apply(self.A, x)

    def fields(self, x):
        return np.asarray(x).reshape(2 * self.nb, self.N + 1), []

    def _fine(self, N):
        if N not in self.cache:
            rm = RTfast(5.0, 2, N, prec=self.prec)
            self.cache[N] = (constant(interp_matrix(list(self.xm), list(rm.xm), self.N).T.copy()),
                             [self.block(i, rm.xm, np.asarray(rm.DxT).T, False) for i in range(self.nb)])
        return self.cache[N]

    def interp(self, x, N):
        if N == self.N:
            return x
        return np.asarray(constant(self.fields(x)[0]).dot(self._fine(N)[0])).ravel()

    def apply_fine(self, x, N):
        if N == self.N:
            return self.apply(x)
        return self._apply(self._fine(N)[1], self.interp(x, N))

    def smooth(self, i, f64=False):
        rng = np.random.default_rng(10230 + i)
        c = rng.normal(size=(2 * self.nb, 4))
        v = np.concatenate([[sum((arb(float(c[r, b])) * x ** b for b in range(4)), arb(0)).mid() for x in self.xm]
                            for r in range(2 * self.nb)])
        return mps.obj(mps.to_f64(v)) if f64 else v

    def exponent(self):
        return self.lam, self.MU

    def harmonics(self, x):
        f = np.abs(mps.to_f64(x)).reshape(self.nb, -1) ** 2
        return [float(v) for v in f.sum(axis=1) / f.sum()]

    def delta(self):
        return None


def build_model(case, N, rough=8, smooth=2, f64=False, **kw):
    s = Model(case, N, **kw)
    s.V = rough_vs(s.L, rough)
    sv = [s.smooth(i, f64) for i in range(smooth)]
    xs = s.solve_all(s.V + sv)
    s.X, s.S = xs[:rough], xs[rough:]
    return s


# ------------------------------------------------------------------------------------------------ readings
def ladder(s):
    """directions p_j (2-norm 1, full precision), rt_xcount's gain estimates g_j, and the products J p_j"""
    n, L = len(s.X), len(s.X[0])
    M = arb_mat(n, L, [v for x in s.X for v in x])
    W = arb_mat(n, L, [v for x in s.V for v in x])
    G = M * M.transpose()
    with mpmath.workprec(flint.ctx.prec):
        mp = mpmath.mp
        to = lambda a: mp.mpf(int(a.mid().man_exp()[0])) * mp.mpf(2) ** int(a.mid().man_exp()[1])
        E, Q = mpmath.eigsy(mpmath.matrix([[to(G[i, j]) for j in range(n)] for i in range(n)]))
        order = sorted(range(n), key=lambda i: -E[i])
        sv = [mpmath.sqrt(abs(E[i])) for i in order]
        C = [[arb(mpmath.nstr(Q[r, i] / sv[k], 100)) for r in range(n)] for k, i in enumerate(order)]
        vf = float(mpmath.sqrt(mpmath.fsum(to((W * W.transpose())[i, i]) for i in range(n))))
        gains = [float(vf / mpmath.sqrt(L) / v) for v in sv]
    C = arb_mat(n, n, [c for row in C for c in row])
    rows = lambda A: np.array((C * A).mid().entries(), dtype=object).reshape(n, L)
    s.p, s.Jp, s.g = rows(M), rows(W), gains
    return s


def branch_coeff(m, k, lam, mu):
    """|Gamma(m - l) / Gamma(m + l + 1)|, l = lam + i k / mu: |c_m| of (1 + xi)^l up to a factor free of m"""
    l = mpmath.mpc(lam, k / mu)
    return abs(mpmath.gammaprod([m - l], [m + l + 1]))


def tail(s, p):
    F, _ = s.fields(p)
    N = s.N
    T = constant([[(arb.pi() * (j * m % (2 * N)) / N).cos() * (arb(1) / 2 if j in (0, N) else 1) * 2 / N
                   for m in range(N + 1)] for j in range(N + 1)])
    C = np.asarray(constant(F).dot(T))
    c = np.array([max(abs(float(v.mid())) for v in C[:, m]) for m in range(N + 1)])
    return float(c[3 * N // 4 + 1:].max() / c.max()), c


def sine(s, p, q_sys, n):
    """the sine of the angle between p, taken to q_sys's grid, and the span of its first n directions"""
    y = s.interp(p, q_sys.N)
    for r in range(n):
        q = q_sys.p[r]
        y = y - mps.dot(q, y) * q
    return float(mps.nrm2(y)) / float(mps.nrm2(s.interp(p, q_sys.N)))


def read(systems, second=None, mutate=None, log=print):
    out, B, J = {"grids": []}, BARS, 2 * PAIRS
    flags = {k: [] for k in ("T1", "T2", "T3", "T4", "T5", "T6", "T7")}
    lab = lambda v, ok, bad: "branch" if v <= ok else "other" if v >= bad else "between"
    for s in systems:
        ladder(s)
        lam, mu = s.exponent()
        rec = dict(N=s.N, starts=len(s.X), lam4=lam, mu=mu, gains=s.g[:min(len(s.g), 10)], tail=[], off=[], own=[],
                   harmonics=[], deep_1e31=int(sum(g <= 1e-31 for g in s.g)),
                   count_rel=int(sum(s.g[0] / g >= 1e-4 for g in s.g)))
        log(f"32 x {s.N}: lambda_4 {lam:.4f}, mu {mu:.6f}, {len(s.X)} rough v; g <= 1e-31: {rec['deep_1e31']}, "
            f"within 1e4 of the first: {rec['count_rel']}")
        log("  gains " + " ".join(f"{g:.2e}" for g in rec["gains"]))
        if hasattr(s, "tau"):
            rec["tau"] = s.tau()
            log(f"  tau, max|F| of the root on {FINE} points {rec['tau']:.2e} (on its own {s.maxF:.1e})")
        fine = s.N if mutate == "samegrid" else FINE
        for j in range(J):
            w, _ = tail(s, s.p[j])
            mp_ = mps.amax(s.p[j])
            own = mps.amax(s.Jp[j]) / mp_
            off = mps.amax(s.apply_fine(s.p[j], fine)) / mp_
            rec["tail"].append(w)
            rec["own"].append(own)
            rec["off"].append(off)
            rec["harmonics"].append(s.harmonics(s.p[j]))
        for j in range(J):
            flags["T1"].append(lab(rec["tail"][j], B["tail_ok"], B["tail_grid"]))
            flags["T2"].append(lab(rec["off"][j], B["off_ok"], B["off_grid"]))
            log(f"  p_{j + 1}: tail {rec['tail'][j]:.1e}; |J p| / |p| on the grid {rec['own'][j]:.1e}, on {fine} points "
                f"{rec['off'][j]:.1e}; share of |k| = 1/2, 3/2, ..: " + " ".join(f"{h:.2f}" for h in rec["harmonics"][j]))
        out["grids"].append(rec)
    out["steps"] = []
    for a, b, ra, rb in zip(systems, systems[1:], out["grids"], out["grids"][1:]):
        lam = 5.32 if mutate == "lambda2" else ra["lam4"]
        st = dict(N=[a.N, b.N], fall=[], predicted=[], sine=[], smooth=[])
        for i in range(PAIRS):
            fall = np.sqrt(a.g[2 * i] * a.g[2 * i + 1] / (b.g[2 * i] * b.g[2 * i + 1]))
            pred = float(branch_coeff(a.N + 1, i + 0.5, lam, ra["mu"]) / branch_coeff(b.N + 1, i + 0.5, lam, ra["mu"]))
            st["fall"].append(float(fall))
            st["predicted"].append(pred)
            q = fall / pred
            flags["T4"].append("branch" if B["fall"][0] <= q <= B["fall"][1] else "other" if q >= B["fall_set"]
                               else "between")
        for j in range(J):
            n = min(2 * (j // 2 + 2), len(b.X))
            v = sine(b, b.p[j], b, n) if mutate == "samegrid" else sine(a, a.p[j], b, n)
            st["sine"].append(v)
            flags["T3"].append(lab(v, B["sine_ok"], B["sine_grid"]))
        for xa, xb in zip(a.S, b.S):
            v = mps.amax(a.interp(xa, b.N) - xb) / mps.amax(xb)
            st["smooth"].append((mps.amax(xa), mps.amax(xb), v))
            flags["T5"].append(lab(v, B["smooth_ok"], B["smooth_set"]))
        log(f"{a.N} -> {b.N}: pair gains fall by " + " ".join(f"{v:.3g}" for v in st["fall"]) + "; predicted "
            + " ".join(f"{v:.3g}" for v in st["predicted"]))
        log("  sines of p_1 .. p_6 to the next grid's span " + " ".join(f"{v:.1e}" for v in st["sine"]))
        for i, (ma, mb, v) in enumerate(st["smooth"]):
            log(f"  analytic v {i}: max|x| {ma:.6e}, {mb:.6e}; difference {v:.1e}")
        out["steps"].append(st)
    if systems[0].delta() is not None:
        ds = [s.delta() for s in systems]
        out["delta"] = [d.str(45, radius=False) for d in ds]
        for s, d in zip(systems, out["delta"]):
            log(f"Delta on 32 x {s.N}: {d}")
        for a, b, da, db in zip(systems, systems[1:], ds, ds[1:]):
            log(f"  |Delta_{a.N} - Delta_{b.N}| {abs(float((da - db).mid())):.3e}")
        by = {s.N: d for s, d in zip(systems, ds)}
        if 121 in by and 141 in by:
            flags["T7"].append(lab(abs(float((by[121] - by[141]).mid())), B["delta_ok"], B["delta_set"]))
        if second:
            t = RTsys(second)
            r = next(s for s in systems if s.N == t.N)
            v = mps.amax(t.z - r.z) / mps.amax(r.z)
            out["second"] = v
            log(f"second root on 32 x {t.N}: max|z - z'| / max|z| {v:.3e}")
            flags["T6"].append(lab(v, B["second_ok"], B["second_set"]))
        for s in systems:
            if s.maxF > B["root"]:
                flags["T7"].append("between")
    out["tests"] = {k: ("branch" if set(v) == {"branch"} else "other" if "other" in v else "between")
                    for k, v in flags.items() if v}
    t = out["tests"]
    rt = "T7" in t
    shape = [t[k] for k in ("T1", "T2", "T3")]
    if shape.count("other") >= 2:
        verdict = "MADE BY THE GRID"
    elif shape == ["branch"] * 3 and all(v == "branch" for v in t.values()) and (not rt or "T6" in t):
        verdict = "HORIZON BRANCH"
    elif shape == ["branch"] * 3 and (set(flags["T4"]) == {"other"}
                                      or (t.get("T5") == "other" and t.get("T7", "other") == "other")):
        verdict = "ANALYTIC SET"
    else:
        verdict = "UNDECIDED"
    out["verdict"] = verdict
    log("tests: " + ", ".join(f"{k} {v}" for k, v in t.items()))
    log(f"reading: {verdict}")
    return out


def controls(s, log=print):
    """a random direction and p_1 rounded to f64 must both fail T2"""
    rng = np.random.default_rng(7)
    ladder(s) if not hasattr(s, "p") else None
    ok = True
    for name, p in (("random direction", mps.obj(rng.normal(size=len(s.p[0])))),
                    ("p_1 rounded to f64", mps.obj(mps.to_f64(s.p[0])))):
        v = mps.amax(s.apply_fine(p, FINE)) / mps.amax(p)
        bad = v > BARS["off_ok"]
        ok &= bad
        log(f"control, {name}: |J p| / |p| on {FINE} points {v:.1e}, fails T2 as it must: {bad}")
    return ok


def forecast(s, to, log=print):
    ladder(s)
    lam, mu = s.exponent()
    out = []
    for i in range(len(s.g) // 2):
        k = i + 0.5
        R = float(branch_coeff(s.N + 1, k, lam, mu) / branch_coeff(to + 1, k, lam, mu))
        out += [s.g[2 * i] / R, s.g[2 * i + 1] / R]
        log(f"  pair {i + 1} (k = {k}): {s.g[2 * i]:.2e} {s.g[2 * i + 1]:.2e} on {s.N}, factor {R:.4g}: "
            f"{out[-2]:.2e} {out[-1]:.2e} on {to}")
    log(f"forecast on 32 x {to}: g <= 1e-31 for {sum(g <= 1e-31 for g in out)} directions; within 1e4 of the first: "
        f"{sum(out[0] / g >= 1e-4 for g in out)}")
    return out


def exponent_fit(s, log=print, m0=60):
    """Re lambda per direction from its own Chebyshev coefficients, and the fit's rms in ln |c_m|"""
    from scipy.optimize import brentq
    ladder(s)
    _, mu = s.exponent()
    m = np.arange(m0, 3 * s.N // 4 + 1)
    out = []
    for j in range(2 * PAIRS):
        y = np.log(tail(s, s.p[j])[1][m])
        shape = lambda lam: np.array([float(mpmath.log(branch_coeff(int(v), j // 2 + 0.5, lam, mu))) for v in m])
        x = np.log(m) - np.log(m).mean()
        slope = lambda f: float((x * (f - f.mean())).sum() / (x * x).sum())
        f = lambda lam: slope(shape(lam)) - slope(y)
        lam = brentq(f, 0.5, 55.0) if f(0.5) * f(55.0) < 0 else float("nan")
        r = y - shape(lam) if lam == lam else y * 0
        rms = float(np.sqrt(((r - r.mean()) ** 2).mean())) if lam == lam else float("inf")
        out.append((lam, rms))
        log(f"  p_{j + 1}: |c_m| from {np.exp(y[0]):.1e} to {np.exp(y[-1]):.1e} on m = {m[0]} .. {m[-1]}, Re lambda "
            f"{lam:.3f}, rms {rms:.2f}")
    return out


def horizon_factor(s):
    """w(t) = exp(-int (a_4 - <a_4>) dt), the periodic factor of the scalar's branch (13.1), f64"""
    w2, mu = s.rm.unpack_m(s.z)[1], float(s.z[-1].mid())
    a = -((s.D - 4) * mu - (s.D - 2) * np.array([float(v.mid()) for v in w2[:, 0]])) / 2
    n = np.fft.fftfreq(s.Nt, 1.0 / s.Nt)
    g = np.fft.fft(a - a.mean())
    g[0] = g[s.Nt // 2] = 0
    g[n != 0] /= 1j * n[n != 0]
    return np.exp(-np.real(np.fft.ifft(g)))


def amplitude(s, plant=False, mutate=None, log=print, lo=0.1, hi=0.35, points=40, order=5):
    lam4, mu = s.exponent()
    w, t = horizon_factor(s), np.asarray(s.rm.t, dtype=float)
    n = 2 * PAIRS
    if plant:
        lam = 18.0 if mutate == "shift" else lam4
        rng = np.random.default_rng(9)
        f = []
        for i in range(PAIRS):
            l = flint.acb(lam, -(i + 0.5) / mu)
            y = np.array([flint.acb(0) if j == s.N else (l * (1 + x).log()).exp() * (3 * x - x * x).exp()
                          for j, x in enumerate(s.rm.xm)], dtype=object)
            for ph in (0.0, 0.5):                                      # two phases: one complex amplitude
                c = [flint.acb(float(np.cos(a)), float(np.sin(a))) * float(v)
                     for a, v in zip((i + 0.5) * t + ph * np.pi, w)]
                f.append(np.array([[(a * b).real for b in y] for a in c], dtype=object))
        F4 = [sum((float(rng.normal()) * 10.0 ** (-6 * abs(j // 2 - k // 2)) * f[k] for k in range(n)),
                  0 * f[0]) for j in range(n)]
    else:
        ladder(s)
        F4 = [np.asarray(s.rm.unpack_m(s.p[j])[3]) for j in range(n)]
    N = s.N
    x = [arb(math.log(lo) + (math.log(hi) - math.log(lo)) * i / (points - 1)).exp() for i in range(points)]
    T = constant([[(arb.pi() * (j * m % (2 * N)) / N).cos() * (arb(1) / 2 if j in (0, N) else 1)
                   * (arb(1) / 2 if m in (0, N) else 1) * 2 / N for m in range(N + 1)] for j in range(N + 1)])
    E = constant([[(m * (v - 1).acos()).cos() for v in x] for m in range(N + 1)])
    TE = T.dot(E)
    ks = [q for i in range(PAIRS) for q in (i + 0.5, -(i + 0.5))]
    A = np.zeros((n, n, points), dtype=complex)                        # direction, harmonic, s
    for j in range(n):
        q = mps.to_f64(np.asarray(constant(F4[j]).dot(TE)).ravel()).reshape(s.Nt, points) / w[:, None]
        for r, k in enumerate(ks):
            A[j, r] = (q * np.exp(-1j * k * t)[:, None]).mean(axis=0)
    sx = np.array([float(v.mid()) for v in x])
    out, ok = [], True
    for i in range(PAIRS):
        M = A[:2 * i + 2, :2 * i + 2, 0].T
        d = 1 / np.abs(M).max(axis=0)
        c = d * np.linalg.solve(M * d, np.eye(2 * i + 2)[2 * i])
        y = np.log(np.abs(c @ A[:2 * i + 2, 2 * i])) + 1j * np.unwrap(np.angle(c @ A[:2 * i + 2, 2 * i]))
        B = [[arb(1), arb(float(v)).log()] + [arb(float(v)) ** e for e in range(1, order + 1)] for v in sx]
        Bm = flint.arb_mat(B)
        BT = Bm.transpose()
        co = [(BT * Bm).solve(BT * flint.arb_mat([[arb(float(v))] for v in part])) for part in (y.real, y.imag)]
        rms = float(np.sqrt(np.mean(np.abs(np.array([complex(float((Bm * co[0])[a, 0].mid()), float((Bm * co[1])[a, 0].mid()))
                                                     for a in range(points)]) - y) ** 2)))
        re, im, want = float(co[0][1, 0].mid()), float(co[1][1, 0].mid()), -(i + 0.5) / mu
        good = abs(re - lam4) <= 0.2 and abs(im - want) <= 0.2
        ok &= good
        out.append((re, im, rms))
        b1 = complex(float(co[0][2, 0].mid()), float(co[1][2, 0].mid()))
        log(f"  k = {i + 0.5}: lambda {re:.4f} {im:+.4f}i, expected {lam4:.4f} {want:+.4f}i, rms {rms:.1e}, b_1 {b1:.2f}, "
            f"|amplitude| {np.exp(y.real[0]):.1e} to {np.exp(y.real[-1]):.1e}: {'OK' if good else 'BAD'}")
    log(f"amplitude{' planted' if plant else ''}{' --mutate=' + mutate if mutate else ''}: {'PASS' if ok else 'FAIL'}")
    return ok


def rows(a, b, log=print):
    """REFUTED: the horizon rows leave pairs 1 and 2 deep, so their absence is not what makes them"""
    ladder(a)
    ladder(b)
    q = []
    for i in range(2):
        ga, gb = (np.sqrt(s.g[2 * i] * s.g[2 * i + 1]) for s in (a, b))
        sn = [sine(b, b.p[2 * i + r], a, 2 * i + 4) for r in (0, 1)]
        q.append(gb / ga)
        log(f"pair {i + 1}: gains {a.g[2 * i]:.2e} {a.g[2 * i + 1]:.2e} with K = {a.K}, {b.g[2 * i]:.2e} "
            f"{b.g[2 * i + 1]:.2e} with K = {b.K}, ratio {q[-1]:.3g}; sines to the first span {sn[0]:.1e} {sn[1]:.1e}")
    r = "REFUTED" if max(q) <= 1e3 else "CONFIRMED" if min(q) >= 1e6 else "UNDECIDED"
    log(f"\"the K = 0 system lacks the horizon rows\": {r}")
    return r


EXPECT = {"branch": "HORIZON BRANCH", "family": "ANALYTIC SET", "grid": "MADE BY THE GRID"}


def planted(case, mutate=None, log=print):
    if case == "exponent":
        lam = 5.32 if mutate == "lambda2" else Model.LAM
        a = exponent_fit(build_model("branch", 141, smooth=0, lam=lam), log)
        b = exponent_fit(build_model("family", 141, smooth=0), log)
        ok = (all(abs(v - Model.LAM) <= 0.5 for v, _ in a)
              and all(r > 1 or abs(v - Model.LAM) > 5 or v != v for v, r in b))
        log(f"planted exponent{' --mutate=' + mutate if mutate else ''}: {'PASS' if ok else 'FAIL'}")
        return ok
    if case == "rows":
        ok = True
        for case, lam, want in (("branch", Model.LAM, "REFUTED"), ("missing", -3, "CONFIRMED"), ("branch", 5.32, None)):
            log(f"{case}, exponent {lam}, expected {want or 'nothing (printed only)'}:")
            r = rows(*(build_model(case, 101, lam=lam, K=0 if mutate == "norows" else K) for K in (0, 7)), log=log)
            ok &= want is None or r == want
        log(f"planted rows{' --mutate=' + mutate if mutate else ''}: {'PASS' if ok else 'FAIL'}")
        return ok
    systems = [build_model(case, N, f64=mutate == "noise") for N in (101, 121, 141)]
    r = read(systems, mutate=mutate, log=log)
    ok = r["verdict"] == EXPECT[case]
    log(f"planted {case}{' --mutate=' + mutate if mutate else ''}: {r['verdict']}, expected {EXPECT[case]}: "
        f"{'PASS' if ok else 'FAIL'}")
    return ok


def same(start, prec=PREC, log=print):
    """the fast residual against rt_mp's, and the inner solver against rt_mpsolve.fgmres on its planted matrix"""
    flint.ctx.prec = prec
    d = np.load(start)
    D, Nt, N = float(d["D"]), int(d["Nt"]), int(d["N"])
    z = mps.from_dd(d["zh"], d["zl"])
    ok = True
    for K in (0, 7):
        a, b = RTfast(D, Nt, N, prec=prec, horizon=K).residual_m(z), RTmp(D, Nt, N, prec=prec, horizon=K).residual_m(z)
        e, m = mps.amax(a - b), mps.amax(b)
        ok &= e <= 1e-80
        log(f"residual, K {K}: max|fast - rt_mp| {e:.1e}, max|F| {m:.2e}")
    rng = np.random.default_rng(2)
    n = 60
    A = rng.normal(size=(n, n))
    Am = constant([[arb(v) for v in r] for r in A.tolist()])
    ap = lambda u: np.asarray(Am.dot(u.reshape(-1, 1))).ravel()
    v = mps.obj(rng.normal(size=n))
    P = mps.LUdd(A.copy())
    x1, i1 = gmres(ap, P, v)
    x2, i2 = mps.fgmres(ap, P, v, max_products=250)
    e = mps.amax(x1 - x2) / mps.amax(x2)
    ok &= e <= 1e-29 and i1["products"] == i2["products"]
    log(f"solver: max|x - x_fgmres| {e:.1e}, products {i1['products']}, {i2['products']}")
    log(f"round trip of the exact files: {mps.amax(unpack_arb(pack_arb(x1)) - x1):.1e}")
    log("PASS" if ok else "FAIL")
    return ok


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("what", choices=["root", "dirs", "read", "forecast", "exponent", "amplitude", "rows", "planted", "same"])
    ap.add_argument("paths", nargs="+")
    ap.add_argument("--out")
    ap.add_argument("--N", type=int)
    ap.add_argument("--horizon", type=int)
    ap.add_argument("--prec", type=int, default=PREC)
    ap.add_argument("--rough", type=int, default=8)
    ap.add_argument("--smooth", type=int, default=2)
    ap.add_argument("--second")
    ap.add_argument("--plant", action="store_true")
    ap.add_argument("--to", type=int, default=161)
    ap.add_argument("--mutate", choices=["lambda2", "samegrid", "noise", "norows", "shift"])
    a = ap.parse_args()
    flint.ctx.prec = a.prec
    if a.what == "root":
        ok = newton_root(a.paths[0], a.out, a.N, a.horizon, a.prec)
    elif a.what == "dirs":
        ok = run_dirs(a.paths[0], a.out, a.rough, a.smooth, a.prec)
    elif a.what == "planted":
        ok = planted(a.paths[0], a.mutate)
    elif a.what == "same":
        ok = same(a.paths[0], a.prec)
    elif a.what == "exponent":
        s = load_dirs(a.paths[0], a.prec)
        print(f"{a.paths[0]}: lambda_4 of the root {s.exponent()[0]:.4f}")
        exponent_fit(s)
        ok = True
    elif a.what == "amplitude":
        ok = amplitude(load_dirs(a.paths[0], a.prec), a.plant, a.mutate)
    elif a.what == "rows":
        ok = rows(*(load_dirs(p, a.prec) for p in a.paths)) != "UNDECIDED"
    elif a.what == "forecast":
        forecast(load_dirs(a.paths[0], a.prec), a.to)
        ok = True
    else:
        systems = [load_dirs(p, a.prec) for p in a.paths]
        r = read(systems, a.second, a.mutate)
        r["controls"] = controls(systems[0])
        ok = r["controls"] and r["verdict"] != "UNDECIDED"
        if a.out:
            with open(a.out, "w") as fh:
                json.dump(r, fh, indent=1)
    print(f"exit {0 if ok else 1}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
