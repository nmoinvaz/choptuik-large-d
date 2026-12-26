"""The RT residual of rt_mp.RTmp in double-double, and from it the Jacobian products J(z) u of rt_mpsolve.newton_mp's
inner solves (issue #394). The product is the same exact central difference as rt_mpsolve.jv_central, (F(z + s u) -
F(z - s u)) / (2 s) for the quadratic residual, with F in double-double instead of arb and s a power of two. Newton's
own residual stays in arb, so the root it converges to is the arb residual's: a small error in the products makes each
Newton step inexact, which costs convergence speed, not accuracy (as in GMRES-based iterative refinement, Carson and
Higham, SIAM J. Sci. Comput. 39 (2017) A2834, doi:10.1137/17M1122918, where the residual is the precise part).

    from rt_dd import Products
    apply = Products(rm)                       # rm: rt_mp.RTmp; apply(z, u) for newton_mp (z, u arb arrays)
    z, ok, info = rt_mpsolve.newton_mp(rm, z, P, apply=apply)

    python3 solver/rt/rt_dd.py --check STATE.npz [--D D] [--grid NtxN] [--horizon K] [--centre Kc]
        [--mutate=dropterm|dxentry] [--out LOG.jsonl]
    python3 solver/rt/rt_dd.py --bench A.npz,B.npz --D D [--reps 2] [--max_products 80] [--grid NtxN]
        [--mutate=same] [--out LOG.jsonl]

The operators are rt_mp.RTmp's arb matrices rounded once to double-double (rt_mpsolve.to_dd's parts, renormalized):
the Chebyshev and Fourier derivative matrices, the points, the phase weights, the Taylor rows and their scales. Every
operation is multidouble's (elementwise dd_op, dd_matmul, dd_dot), so a product is good to about 2^-106 of the sizes of
its terms. Along a weak direction e of J, |J e| is far below |J| |e|, and the product of e carries a relative error of
about 2^-106 kappa: Newton then contracts by about that factor per step instead of quadratically, and the inner solve
fails once kappa nears 2^106. rt_mpsolve.py --selftest --prod dd tests the design on a planted system of kappa 1e20.
On 32 x 101 a dd step differs from the arb step by 1e-8 relative at D = 20.04 and by 0.21 at D = 60.5 (--bench,
notes/RT_FORMULATION.md section 16), so past D of about 50 the arb products (rt_run.py --prod arb) are the safe choice.

--check (the product's test, criteria written before the first run): at the state, resampled in f64 to --grid when
given, with RTmp at 192 bits, (1) the dd residual at z + v for three random v (entries uniform in [-0.1, 0.1]) equals
the arb residual to max|F_dd - F_arb| < 1e-27 max|F_arb|; (2) the dd product of five vectors (three normal random,
the unit vector of mu, and z itself) equals rt_mpsolve.jv_central's to max|J_dd u - J_arb u| < 1e-27 max|J_arb u|.
It prints the seconds of one product each way and exits 1 when a criterion fails. --mutate=dropterm drops the term
-4 p4^2 of Omega_1 from the dd residual, and --mutate=dxentry scales one entry of the dd Chebyshev matrix (row 1, column
0) by 1 + 1e-12; each must fail the check (exit 1). Row N, at xi = -1, would not do: D^+ multiplies it by 1 + xi = 0.
The same mutations are rt_run.py's --mutate=prod_dropterm and prod_dxentry, which change only the products of the inner
solves.

--bench (the speed test): from the linear prediction at D through two states A and B of one grid (increasing D, as
rt_run.py's continuation predicts), with the f64 Jacobian and its LU built there once, one Newton step of newton_mp with
arb products and one with dd products, alternated --reps times on one process, so that both see the same load. It
prints each step's seconds (products, preconditioner, the rest), and the relative difference of the two steps,
max|dz_dd - dz_arb| / max|dz_arb|, the inexactness the dd products add to the step. Exits 1 unless the median dd step
takes at most half the median arb step's seconds (issue #394's criterion, taken as a change on one machine).
--mutate=same runs arb products in both arms and must exit 1. --grid resamples the states in f64 first (for a quick
run of the control on a small grid).
"""
import os
for _v in ("VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(_v, "2")
import sys
import json
import time
import argparse
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rt_mpsolve as mps
from rt_model import horizon_series, centre_series

md = mps.md
_op = md._md.dd_op                                   # op 0 add, 1 mul, 2 div, 3 sub; 1-D arrays of one length


def _parts(x):
    if isinstance(x, DD):
        return x.h, x.l
    a = np.asarray(x, dtype=np.float64)                # an exact double (or array of them)
    return a, np.zeros(a.shape)


def _flat(x, shape):
    if x.shape != shape:
        x = np.broadcast_to(x, shape)
    return np.ascontiguousarray(x).reshape(-1)


class DD:
    """An array of double-doubles h + l, with numpy's broadcasting, indexing and the few array functions the residual
    and rt_model's series functions use (stack, concatenate, cumsum). Arithmetic is multidouble's dd_op."""
    __array_ufunc__ = None                             # ndarray op DD defers to DD's reflected method
    __slots__ = ("h", "l")

    def __init__(self, h, l=None):
        self.h = np.asarray(h, dtype=np.float64)
        self.l = np.zeros(self.h.shape) if l is None else np.asarray(l, dtype=np.float64)

    @staticmethod
    def zeros(shape):
        return DD(np.zeros(shape), np.zeros(shape))

    shape = property(lambda self: self.h.shape)
    dtype = property(lambda self: self.h.dtype)
    ndim = property(lambda self: self.h.ndim)

    def __len__(self):
        return len(self.h)

    def __iter__(self):
        return (self[i] for i in range(len(self.h)))

    def __array__(self, dtype=None, copy=None):
        """The high parts: what a conversion to float64 gets."""
        return np.array(self.h, dtype=dtype or np.float64)

    def __float__(self):
        return float(self.h)

    __lt__ = lambda self, o: (self - o).h < 0
    __gt__ = lambda self, o: (self - o).h > 0
    __le__ = lambda self, o: (self - o).h <= 0
    __ge__ = lambda self, o: (self - o).h >= 0

    T = property(lambda self: DD(self.h.T, self.l.T))
    FAST = False                                       # dot and sum in multidouble's fast sums

    def _bin(self, other, op, rev=False):
        ah, al = self.h, self.l
        bh, bl = _parts(other)
        if rev:
            ah, al, bh, bl = bh, bl, ah, al
        shape = ah.shape if ah.shape == bh.shape else np.broadcast_shapes(ah.shape, bh.shape)
        h, l = _op(op, _flat(ah, shape), _flat(al, shape), _flat(bh, shape), _flat(bl, shape))
        return DD(h.reshape(shape), l.reshape(shape))

    __add__ = lambda self, o: self._bin(o, 0)
    __radd__ = lambda self, o: self._bin(o, 0, True)
    __mul__ = lambda self, o: self._bin(o, 1)
    __rmul__ = lambda self, o: self._bin(o, 1, True)
    __truediv__ = lambda self, o: self._bin(o, 2)
    __rtruediv__ = lambda self, o: self._bin(o, 2, True)
    __sub__ = lambda self, o: self._bin(o, 3)
    __rsub__ = lambda self, o: self._bin(o, 3, True)

    def __neg__(self):
        return DD(-self.h, -self.l)

    def __getitem__(self, k):
        return DD(self.h[k], self.l[k])

    def __setitem__(self, k, v):
        vh, vl = _parts(v)
        self.h[k] = vh
        self.l[k] = vl

    def copy(self):
        return DD(self.h.copy(), self.l.copy())

    def reshape(self, *s):
        return DD(self.h.reshape(*s), self.l.reshape(*s))

    def ravel(self):
        return DD(self.h.ravel(), self.l.ravel())

    def scale2(self, s):
        """self times a power of two s (exact)."""
        return DD(self.h * s, self.l * s)

    def dot(self, other):
        """The matrix product of two 2-D arrays, each entry a dd_dot."""
        oh, ol = _parts(other)
        mine = [np.ascontiguousarray(a) for a in (self.h, self.l)]
        theirs = [np.ascontiguousarray(a) for a in (oh, ol)]
        if oh.ndim == 1:
            return DD(*md.dd_matvec(*mine, *theirs, fast=self.FAST))
        return DD(*md.dd_matmul(*mine, *theirs, fast=self.FAST))

    def sum(self, axis=None):
        if axis is not None:
            assert axis == 0 and self.ndim == 2
            return self.T.dot(np.ones(len(self)))
        return DD(*md._md.dd_dot(_flat(self.h, self.shape), _flat(self.l, self.shape), np.ones(self.h.size),
                                 np.zeros(self.h.size)))

    def __array_function__(self, func, types, args, kwargs):
        if func in (np.stack, np.concatenate):
            seq, axis = args[0], kwargs.get("axis", args[1] if len(args) > 1 else 0)
            ps = [_parts(a) for a in seq]
            return DD(func([p[0] for p in ps], axis=axis), func([p[1] for p in ps], axis=axis))
        if func is np.cumsum:
            a, axis = args[0], kwargs.get("axis", args[1] if len(args) > 1 else None)
            out = a.copy()
            ax = axis % a.ndim
            for k in range(1, a.shape[ax]):
                i, j = [slice(None)] * a.ndim, [slice(None)] * a.ndim
                i[ax], j[ax] = k, k - 1
                out[tuple(i)] = out[tuple(i)] + out[tuple(j)]
            return out
        if func is np.where:
            (ah, al), (bh, bl) = _parts(args[1]), _parts(args[2])
            return DD(np.where(args[0], ah, bh), np.where(args[0], al, bl))
        return NotImplemented


def dd_of_arb(a):
    """The double-double rounding of an arb (or object array of arb): to_dd's parts, renormalized by two_sum."""
    arr = np.asarray(a, dtype=object)
    h, l = mps.to_dd(arr.reshape(-1))
    h, l = md.two_sum(h, l)
    return DD(h.reshape(arr.shape), l.reshape(arr.shape))


class RTdd:
    """rt_mp.RTmp's residual_m in double-double, term by term (the collocation, the horizon rows of --horizon and the
    centre rows of --centre). mutate: None, "dropterm" (no -4 p4^2 in Omega_1) or "dxentry" (one Chebyshev entry
    scaled by 1 + 1e-12), the controls of --check."""

    def __init__(self, rm, mutate=None):
        self.rm, self.mutate = rm, mutate
        c = dd_of_arb
        self.D, self.cm = c(rm.Dm), c(rm.cm)
        x = c(rm.xm)
        self.X = x[None, :]
        self.one_p_X = (1 + x)[None, :]
        self.DxT, self.Dper, self.Dant = c(rm.DxT), c(rm.Dper), c(rm.Dant)
        if mutate == "dxentry":
            self.DxT[0, 1] = self.DxT[0, 1] * (1 + 1e-12)   # Dx[1, 0]
        self.phase_w = c(rm.phase_wm)
        if rm.K:
            self.TRmT = c(rm.TRmT)
            self.tscale = [c(v) for v in rm.tscale_m]
            self.tm = c(rm.tm_m)
        if rm.Kc:
            self.TCmT = c(rm.TCmT)
            self.cscale = [c(v) for v in rm.cscale_m]
            self.cmut = c(rm.cmut_m)
        self.pos1 = list(rm.pos)

    def unpack(self, z):
        rm = self.rm
        Nt, N1, h = rm.Nt, rm.N + 1, len(rm.pos)
        o = 0
        half = z[o:o + rm.n1].reshape(Nt, h)
        o += rm.n1
        w1 = DD.zeros((Nt, N1))
        w1[:, rm.pos] = half
        w1[:, rm.rev[rm.pos]] = -half
        w2 = z[o:o + rm.nf].reshape(Nt, N1); o += rm.nf
        w3 = z[o:o + rm.nf].reshape(Nt, N1); o += rm.nf
        w4 = z[o:o + rm.nf].reshape(Nt, N1); o += rm.nf
        return w1, w2, w3, w4, z[o]

    def residual(self, z):
        """F(z) for a DD z of length L: rt_mp.RTmp.residual_m in double-double."""
        rm = self.rm
        w1, w2, w3, w4, mu = self.unpack(z)
        D, X = self.D, self.X
        P = lambda f: f[:, rm.rev]
        Dp = lambda f, anti=False: (self.Dant if anti else self.Dper).dot(f) + mu * self.one_p_X * f.dot(self.DxT)
        m2, m3, m4 = w2, w3, w4
        p2, p3, p4 = -P(w2), -P(w3), -P(w4)
        q, h = 0.25, 0.5
        t1 = ((D - 3) * (w1 * w1 + p2 * p2 + m2 * m2 - 2 * m2 * (p2 + w1)) - 2 * (D - 1) * w1 * p2
              + 4 * p3 * (w1 + p2 - m2))
        if self.mutate != "dropterm":
            t1 = t1 - 4 * p4 * p4
        O1 = X * (Dp(w1) + mu * w1) + mu * (D - 2) * w1 + X * q * t1
        O2 = (X * (Dp(m2) + mu * m2) + mu * ((D - 3) * w1 + p2 + m2)
              + X * q * ((D - 3) * (w1 * w1 + p2 * p2 + m2 * m2 - 2 * w1 * (p2 + m2)) - 2 * (D - 1) * p2 * m2))
        O3 = (X * (Dp(m3) + mu * m3) - mu * h * (D - 3) * (D - 2) * self.cm * w1
              + X * q * (D - 2) * ((D - 3) * ((p2 + m2) * w1 - h * w1 * w1 - h * (p2 - m2) * (p2 - m2))
                                   - 2 * p4 * m4))
        O4 = (X * (Dp(m4, True) + mu * m4) + mu * h * (D - 2) * (p4 + m4)
              - X * h * (D - 2) * (p4 * m2 + m4 * p2))
        E1 = ((O1 + P(O1)) / X)[:, rm.pos]
        ph = (w4 * self.phase_w).sum()
        E2, E3, E4 = O2 / X, O3 / X, O4 / X
        if rm.K:
            for E, R in zip((E2, E3, E4), self.horizon_rows(w1, w2, w3, w4, mu)):
                for n, j in enumerate(rm.hrows, start=1):
                    E[:, j] = self.tscale[n] * R[:, n]
        if rm.Kc:
            C1, C2, C3, C4 = self.centre_rows(w1, w2, w3, w4, mu)
            for E, R in zip((E2, E3, E4), (C2, C3, C4)):
                for n, j in enumerate(rm.crows):
                    E[:, j] = self.cscale[n] * R[:, n]
            for n, j in zip(rm.corders1, rm.crows1):
                E1[:, self.pos1.index(j)] = self.cscale[n] * C1[:, n]
        return np.concatenate([E1.ravel(), E2.ravel(), E3.ravel(), E4.ravel(), ph.reshape(1)])

    def horizon_rows(self, w1, w2, w3, w4, mu):
        """rt_mp.RTmp.horizon_rows_m in double-double."""
        rm = self.rm
        T = lambda f: f.dot(self.TRmT)
        P = lambda f: f[:, rm.rev]
        nn = np.arange(rm.K + 1, dtype=np.float64)[None, :]
        Dp = lambda S, anti=False: (self.Dant if anti else self.Dper).dot(S) + mu * nn * S
        return horizon_series(T(w2), T(w3), T(w4), T(-P(w2)), T(-P(w4)), T(w1), mu, self.D, self.cm, Dp, self.tm)

    def centre_rows(self, w1, w2, w3, w4, mu):
        """rt_mp.RTmp.centre_rows_m in double-double."""
        T = lambda f: f.dot(self.TCmT)
        Dt = lambda S, anti=False: (self.Dant if anti else self.Dper).dot(S)
        return centre_series(T(w1), T(w2), T(w3), T(w4), mu, self.D, self.cm, Dt, self.cmut)

    def product(self, z, u):
        """J(z) u = (F(z + s u) - F(z - s u)) / (2 s), s the power of two nearest 1 / max|u| (exact scalings)."""
        m = float(np.abs(u.h).max())
        if m == 0:
            return DD.zeros(u.shape)
        s = 2.0 ** -round(np.log2(m))
        su = u.scale2(s)
        return (self.residual(z + su) - self.residual(z - su)).scale2(0.5 / s)


class Products:
    """apply(z, u) for rt_mpsolve.newton_mp: RTdd.product on the dd roundings of the arb arrays z and u, returned as an
    arb array. z is rounded once per inner solve (newton_mp passes the same array for every product of a step)."""

    def __init__(self, rm, mutate=None):
        self.f = RTdd(rm, mutate)
        self._z, self._zd = None, None

    def __call__(self, z, u):
        if z is not self._z:                              # the reference also keeps id(z) from being reused
            self._z, self._zd = z, DD(*mps.to_dd(z))
        w = self.f.product(self._zd, DD(*mps.to_dd(u)))
        return mps.from_dd(w.h, w.l)


# ------------------------------------------------------------------------------------------------ the check
def check(state, D=None, grid=None, horizon=0, centre=0, mutate=None, prec=192, out=None, seed=394):
    import flint
    from rt_model import RT
    from rt_mp import RTmp
    from rt_run import load_state
    zh, zl, Ds, Nt, N = load_state(state)
    D = Ds if D is None else D
    if grid is not None and tuple(grid) != (Nt, N):
        src, dst = RT(Ds, Nt, N), RT(D, *grid)
        zh, zl, (Nt, N) = src.resample_to(zh, dst), src.resample_to(zl, dst), tuple(grid)
    flint.ctx.prec = prec
    rm = RTmp(D, Nt, N, prec=prec, horizon=horizon, centre=centre)
    f = RTdd(rm, mutate)
    z = mps.from_dd(zh, zl)
    zd = DD(*mps.to_dd(z))
    rng = np.random.default_rng(seed)
    worst_r, worst_p = 0.0, 0.0
    for k in range(3):
        v = rng.uniform(-0.1, 0.1, size=rm.L)
        Fa = rm.residual_m(z + mps.obj(v))
        Fd = f.residual(zd + v)
        e = max(abs(float((a - arb_h_l(h, l)).mid())) for a, h, l in zip(Fa, Fd.h, Fd.l)) / mps.amax(Fa)
        worst_r = max(worst_r, e)
        print(f"  residual at z + v{k}: max|F_dd - F_arb| / max|F_arb| = {e:.2e}")
    us = [rng.normal(size=rm.L) for _ in range(3)] + [np.eye(1, rm.L, rm.L - 1)[0]]
    names = ["normal 0", "normal 1", "normal 2", "mu"]
    us_o = [mps.obj(u) for u in us] + [z]
    names.append("z")
    t_a, t_d = [], []
    for name, uo in zip(names, us_o):
        t = time.time()
        wa = mps.jv_central(rm.residual_m, z, uo)
        t_a.append(time.time() - t)
        t = time.time()
        wd = f.product(zd, DD(*mps.to_dd(uo)))
        t_d.append(time.time() - t)
        e = max(abs(float((a - arb_h_l(h, l)).mid())) for a, h, l in zip(wa, wd.h, wd.l)) / mps.amax(wa)
        worst_p = max(worst_p, e)
        print(f"  product along {name}: max|J_dd u - J_arb u| / max|J_arb u| = {e:.2e} (arb {t_a[-1]:.3f} s, "
              f"dd {t_d[-1]:.3f} s)")
    c1, c2 = worst_r < 1e-27, worst_p < 1e-27
    rec = dict(test="rt_dd_check", state=os.path.basename(state), D=D, grid=[Nt, N], L=rm.L, horizon=horizon,
               centre=centre, prec=prec, mutate=mutate, residual_rel=worst_r, product_rel=worst_p,
               t_prod_arb=float(np.median(t_a)), t_prod_dd=float(np.median(t_d)), crit=[bool(c1), bool(c2)])
    print(f"rt_dd check D {D} grid {Nt}x{N} L {rm.L} horizon {horizon} centre {centre} mutate {mutate}: residual "
          f"{worst_r:.2e} (< 1e-27: {c1}), product {worst_p:.2e} (< 1e-27: {c2}); one product: arb "
          f"{np.median(t_a):.3f} s, dd {np.median(t_d):.3f} s")
    if out:
        with open(out, "a") as fo:
            fo.write(json.dumps(rec) + "\n")
    passed = c1 and c2
    print("PASS" if passed else "FAIL")
    return passed


def bench(states, D, reps=2, prec=192, out=None, max_products=80, grid=None, mutate=None):
    import flint
    from rt_model import RT
    from rt_mp import RTmp
    from rt_run import load_state, predict
    hist = []
    for path in states:
        zh, zl, Ds, Nt, N = load_state(path)
        if grid is not None and tuple(grid) != (Nt, N):
            src, dst = RT(Ds, Nt, N), RT(Ds, *grid)
            zh, zl, (Nt, N) = src.resample_to(zh, dst), src.resample_to(zl, dst), tuple(grid)
        hist.append((Ds, (zh, zl)))
    flint.ctx.prec = prec
    zs = [(Ds, mps.from_dd(zh, zl)) for Ds, (zh, zl) in hist]
    z0 = mps.mids(predict(zs, D, 1))
    rt = RT(D, Nt, N)
    t = time.time()
    J = rt.jacobian(mps.to_f64(z0))
    t_jac = time.time() - t
    P = mps.LUdd(J, overwrite=True)
    del J
    rm = RTmp(D, Nt, N, prec=prec)
    t = time.time()
    dd = Products(rm)
    t_setup = time.time() - t
    say = lambda m: print(m, flush=True)
    say(f"bench D {D} grid {Nt}x{N} L {rm.L} from {[os.path.basename(p) for p in states]}: max|F(z0)| "
        f"{mps.amax(rm.residual_m(z0)):.3e}, f64 Jacobian {t_jac:.1f} s, LU {P.secs:.1f} s, dd setup {t_setup:.2f} s")
    runs, steps = [], {}
    for r in range(reps):
        for prod in ("arb", "dd"):
            use_dd = prod == "dd" and mutate != "same"
            z, ok, info = mps.newton_mp(rm, z0, P, it_max=1, max_products=max_products, apply=dd if use_dd else None,
                                        log=say)
            steps[prod] = z
            sec, tp, tq = info["secs"][0], info["t_prod"][0], info["t_prec"][0]
            runs.append(dict(rep=r, prod=prod, secs=sec, t_prod=tp, t_prec=tq, rest=round(sec - tp - tq, 2),
                             products=info["products"][0], res=info["res"]))
            say(f"  rep {r} {prod}: {sec:.2f} s (products {tp:.2f} s, preconditioner {tq:.2f} s, rest "
                f"{sec - tp - tq:.2f} s), {info['products'][0]} products, max|F| {info['res'][0]:.3e} -> "
                f"{info['res'][-1]:.3e}")
    dz_a, dz_d = steps["arb"] - z0, steps["dd"] - z0
    rel = mps.amax(dz_d - dz_a) / mps.amax(dz_a)
    med = {p: float(np.median([x["secs"] for x in runs if x["prod"] == p])) for p in ("arb", "dd")}
    change = 100.0 * (med["dd"] / med["arb"] - 1)
    passed = med["dd"] <= 0.5 * med["arb"]
    say(f"bench: median Newton step arb {med['arb']:.2f} s, dd {med['dd']:.2f} s ({change:+.1f}% of the time; "
        f"<= -50%: {passed}); max|dz_dd - dz_arb| / max|dz_arb| = {rel:.2e}")
    if out:
        with open(out, "a") as fo:
            fo.write(json.dumps(dict(test="rt_dd_bench", states=[os.path.basename(p) for p in states], D=D,
                                     grid=[Nt, N], L=rm.L, prec=prec, mutate=mutate, t_jac=round(t_jac, 2),
                                     t_lu=round(P.secs, 2),
                                     runs=runs, median=med, change_pct=round(change, 1), dz_rel=rel,
                                     passed=bool(passed))) + "\n")
    print("PASS" if passed else "FAIL")
    return passed


def arb_h_l(h, l):
    import flint
    return flint.arb(float(h)) + flint.arb(float(l))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", default=None, help="an rt_run.py state (.npz)")
    ap.add_argument("--D", type=float, default=None, help="D of the residual (default the state's)")
    ap.add_argument("--grid", default=None, help="resample the state to NtxN in f64 first")
    ap.add_argument("--horizon", type=int, default=0)
    ap.add_argument("--centre", type=int, default=0)
    ap.add_argument("--mutate", default=None, choices=["dropterm", "dxentry", "same"])
    ap.add_argument("--bench", default=None, help="two rt_run.py states A.npz,B.npz (increasing D) of one grid")
    ap.add_argument("--reps", type=int, default=2)
    ap.add_argument("--max_products", type=int, default=80, help="--bench: the inner solve's cap")
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    if a.bench:
        if a.D is None:
            ap.error("--bench needs --D")
        grid = tuple(int(v) for v in a.grid.split("x")) if a.grid else None
        sys.exit(0 if bench(a.bench.split(","), a.D, a.reps, out=a.out, max_products=a.max_products, grid=grid,
                            mutate=a.mutate) else 1)
    if a.check:
        if a.mutate == "same":
            ap.error("--mutate=same is --bench's control")
        grid = tuple(int(v) for v in a.grid.split("x")) if a.grid else None
        sys.exit(0 if check(a.check, a.D, grid, a.horizon, a.centre, a.mutate, out=a.out) else 1)
    ap.print_help()


if __name__ == "__main__":
    main()
