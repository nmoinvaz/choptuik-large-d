"""DN of cone_linear.py in double-double (multidouble's Python package), to separate the float64 evaluation noise of the linearized
operator B from everything else. The input state x is a float64 vector and is taken as exact; the collocation operators of the cone
(SA0, A0, A1, Dm, ...), the Chebyshev conversion Cm, the basis's weights and matrices (A_k, S) are float64 arrays of cone_core.py and
cone_linear.py, taken as exact. What runs in double-double is every operation on x: the cone functions (the LU solves), their Chebyshev
coefficients, the cut, the matrices of multiplication and the products of DN.

    python3 cone_dd.py compare --orbit DIR/orbit.npz --float ORBIT.npz --c 275 [--nc 550] [--cut 1e-13] [--times 0.37]
        B at one time in float64 and in double-double, and the weighted norm of their difference (the float64 noise of B)
    python3 cone_dd.py smooth --orbit ... --float ... --c 275 --times 8,14,20 [--cut 1e-13] [--procs 6] --out FILE.json
        B at held-out times against the time interpolation made from `times` nodes, in both arithmetics

`--mutate=dropterm` drops one term of nq in the double-double DN and `--mutate=rounded` rounds the cone functions to float64 before
they are used; `compare` must exit 1 on the first (the two B differ by order 1) and print a difference of about the float64
noise on the second.
"""
import argparse
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import multidouble as md
import cone_matrix as cm

MUT = cm.MUT
FAST = os.environ.get("DD_MODE", "fast") != "default"
BLOCK = 127


def dd_mm(ah, al, bh, bl, fast):
    """dd_matmul; the default mode in blocks of at most 127 columns of B (the ordered sums that the proved bound covers)."""
    if fast or bh.shape[1] <= BLOCK:
        return md.dd_matmul(ah, al, bh, bl, fast)
    parts = [md.dd_matmul(ah, al, bh[:, j:j + BLOCK], bl[:, j:j + BLOCK], fast) for j in range(0, bh.shape[1], BLOCK)]
    return np.hstack([p[0] for p in parts]), np.hstack([p[1] for p in parts])


class D:
    """An array in double-double: hi and lo parts, the value hi + lo."""
    __slots__ = ("h", "l")
    __array_ufunc__ = None

    def __init__(self, h, l=None):
        self.h = np.ascontiguousarray(h, dtype=float)
        self.l = np.zeros_like(self.h) if l is None else np.ascontiguousarray(l, dtype=float)

    def f64(self):
        return self.h + self.l

    @property
    def shape(self):
        return self.h.shape

    def _b(self, o):
        o = o if isinstance(o, D) else D(np.asarray(o, dtype=float))
        a, b = np.broadcast_arrays(self.h, o.h)
        al, bl = np.broadcast_arrays(self.l, o.l)
        return tuple(np.ascontiguousarray(v) for v in (a, al, b, bl))

    def _op(self, fn, o):
        a, al, b, bl = self._b(o)
        h, l = fn(a.ravel(), al.ravel(), b.ravel(), bl.ravel())
        return D(h.reshape(a.shape), l.reshape(a.shape))

    def __add__(self, o):
        return self._op(md.add, o)

    def __sub__(self, o):
        return self._op(md.sub, o)

    def __neg__(self):
        return D(-self.h, -self.l)

    def __mul__(self, o):
        return self._op(md.mul, o)

    def __truediv__(self, o):
        return self._op(md.div, o)

    __radd__ = __add__
    __rmul__ = __mul__

    def __rsub__(self, o):
        return D(np.asarray(o, dtype=float)) - self

    def __rtruediv__(self, o):
        return D(np.asarray(o, dtype=float)) / self

    def scale(self, a):
        """a self for a float64 number a."""
        return D(*md.dd_scale(self.h, self.l, float(a)))

    def __matmul__(self, o):
        o = o if isinstance(o, D) else D(np.asarray(o, dtype=float))
        if o.h.ndim == 1:
            return D(*md.dd_matvec(self.h, self.l, o.h, o.l, FAST))
        return D(*dd_mm(self.h, self.l, o.h, o.l, FAST))

    def __rmatmul__(self, o):
        return D(np.asarray(o, dtype=float)) @ self


def solve(A, b):
    return D(*md.dd_solve(A.h, A.l, b.h, b.l))


def eye(n):
    return D(np.eye(n))


def cone_funcs(C, q, W):
    """The values of Cone.cone_funcs (cone_core.py) in double-double: q and W are D vectors of length n1."""
    k, s, n1 = C.k, C.s, C.n1
    one = D(np.ones(n1))
    I = eye(n1)
    SA0 = D(C.SA0)
    Psi = D(C.A1) @ q
    Psi2 = Psi * Psi
    L1 = I - SA0 * W + (SA0.scale(2.0 / k) * Psi2) @ SA0
    P0 = solve(L1, one)
    a = D(C.A0) @ P0
    da = D(C.Dm) @ a
    chat = da / a
    c = chat * s
    kap = W - chat.scale(2.0)
    chi = solve(I - SA0 * kap, one)
    Ak2 = D(C.Ak2)
    beta = solve(I + (Ak2.scale(k) * c), (Ak2 @ chi).scale(k - 1.0))
    Ah = D(C.Akh)
    bP = beta * Psi
    Z = solve(I + (Ah.scale(k / 2) * c), (Ah @ bP).scale(k / 2))
    Ak = D(C.Akk)
    src = Psi2 * beta / chi
    Mh = solve(I + (Ak.scale(k - 1.0) * c), (Ak @ src).scale(2.0 / k))
    f = dict(W=W, q=q, Psi=Psi, a=a, chat=chat, c=c, chi=chi, beta=beta, Z=Z, M=Mh)
    if MUT == "rounded":
        f = {key: D(v.f64()) for key, v in f.items()}
    return f


class Lin:
    """A linear map of (dq, dW), stored as its two N x N blocks (None for zero)."""
    __slots__ = ("q", "W")

    def __init__(self, q=None, W=None):
        self.q, self.W = q, W

    def left(self, M):
        return Lin(None if self.q is None else M @ self.q, None if self.W is None else M @ self.W)

    def _c(self, o, op):
        def one(x, y):
            if x is None and y is None:
                return None
            if x is None:
                return y if op > 0 else -y
            return x if y is None else (x + y if op > 0 else x - y)
        return Lin(one(self.q, o.q), one(self.W, o.W))

    def __add__(self, o):
        return self._c(o, 1)

    def __sub__(self, o):
        return self._c(o, -1)

    def scale(self, a):
        return Lin(None if self.q is None else self.q.scale(a), None if self.W is None else self.W.scale(a))


def dn(tg, x, cut=None):
    """DN(x) of cone_linear.Tangent in double-double: the N x 2N matrices (nq over nw) as a D, and its float64 rounding."""
    cut = tg.cut if cut is None else cut
    C, b = tg.C, tg.b
    n1, N = C.n1, b.N
    s = C.s
    xq, xW = D(x[:n1]), D(x[n1:])
    f = cone_funcs(C, xq, xW)
    W, q, Psi, ch, c, chi, be, Z, Mh, a = (f[kk] for kk in ("W", "q", "Psi", "chat", "c", "chi", "beta", "Z", "M", "a"))
    c1 = c + 1.0
    kap = W - ch.scale(2.0)
    chih = D(C.A0) @ (kap * chi)
    bh = D(C.A1) @ (chih - (be * ch).scale(2.0))
    bp = chih - bh - (be * ch).scale(2.0)
    cp = W * c1 - (Psi * Psi) * s - ch * c1
    Cm = D(tg.Cm)
    R = b.R

    def m(v):
        co = Cm @ v
        big = max(float(np.abs(co.h).max()), 1.0)
        keep = np.abs(co.h) >= cut * big
        ch_, cl_ = np.where(keep, co.h, 0.0), np.where(keep, co.l, 0.0)
        pad = 2 * N + len(ch_)
        out = []
        for part in (ch_, cl_):
            cc = np.zeros(pad)
            cc[:len(part)] = part
            out.append(cc)
        import scipy.linalg as sla
        Th, Tl = (sla.toeplitz(cc[:N]) for cc in out)
        Hh, Hl = (sla.hankel(cc[:N], cc[N - 1:2 * N - 1]) for cc in out)
        Eh, El = out[0][0] * np.eye(N), out[1][0] * np.eye(N)
        M = (D(Th, Tl) + D(Hh, Hl) + D(Eh, El)).scale(0.5)
        M.h[0], M.l[0] = 0.5 * out[0][:N], 0.5 * out[1][:N]
        M.h[:, 0], M.l[:, 0] = out[0][:N], out[1][:N]
        return M * R

    A0, A1, A2, S = D(b.A[0]), D(b.A[1]), D(b.A[1] if MUT == "ak" else b.A[2]), D(b.S)
    I_N = eye(N)
    dq, dW = Lin(q=I_N), Lin(W=I_N)
    dPsi = Lin(q=A1)
    mPsi, mZ, mch, mbe, mc1, mchi = m(Psi), m(Z), m(ch), m(be), m(c1), m(chi)
    inner = Lin(q=-(m((Psi * s).scale(2.0) / chi) @ A1), W=m(c1 / chi))
    dch = inner.left(A1).left(mchi)
    dchi = (dW - dch.scale(2.0)).left(A0).left(S).left(mchi)
    a2 = a * a
    db = (dchi.left(m(a2)) - dch.left(m((be * a2 * s).scale(2.0)))).left(A0).left(m(1.0 / a2))
    y = db.left(mPsi) + dPsi.left(mbe) - dch.left(m(Z * s))
    dZ = y.left(m(a)).left(A0).left(m(1.0 / a))
    dF = dPsi.left(m((Psi * be / chi).scale(2.0))) + db.left(m(Psi * Psi / chi)) - dchi.left(m(Psi * Psi * be / (chi * chi)))
    dM = (dF.left(m(a)) - dch.left(m(a * Mh * s))).left(A2).left(m(1.0 / a))
    dchih = (dchi.left(m(kap)) + (dW - dch.scale(2.0)).left(mchi)).left(A0)
    two = (db.left(mch) + dch.left(mbe)).scale(2.0)
    dbh = (dchih - two).left(A1)
    dbp = dchih - dbh - two
    dcp = (dW - dch).left(mc1) + dch.left(m((W - ch) * s)) - dPsi.left(m((Psi * s).scale(2.0)))
    nq = (dbp.left(mPsi) + dPsi.left(m(bp)) + dbh.left(m(q - Psi.scale(2.0))) + (dq - dPsi.scale(2.0)).left(m(bh))
          - dcp.left(mZ) - dZ.left(m(cp)) - dch.left(m(be * Psi - c1 * Z)) - (y - dZ.left(mc1)).left(mch))
    if MUT == "dropterm":
        nq = nq + dZ.left(m(cp))
    nw = (dZ.left(mPsi) + dPsi.left(mZ)).scale(-2.0) + (dchi.left(m(Mh)) + dM.left(mchi)).scale(2.0)
    z = D(np.zeros((N, N)))

    def full(L):
        q_, W_ = (z if L.q is None else L.q), (z if L.W is None else L.W)
        return D(np.hstack([q_.h, W_.h]), np.hstack([q_.l, W_.l]))
    top, bot = full(nq), full(nw)
    return D(np.vstack([top.h, bot.h]), np.vstack([top.l, bot.l]))


def weighted_norm(M, N):
    J, rs, km = cm.weights(N)
    return float((np.abs(M) * rs[:, None] / rs[None, :]).sum(0).max())


def _setup(orbit, flt, nc, cut):
    tg = cm.tangent_class()(orbit, flt, 0.22, nc, cut)
    return tg


def cmd_compare(orbit, flt, c, nc, cut, frac):
    tg = _setup(orbit, flt, nc, cut)
    N, w = tg.b.N, tg.T / 280
    x = tg.data(c * w + frac * w)
    t0 = time.time()
    B64 = tg.DN(x)
    t1 = time.time()
    Bd = dn(tg, x)
    t2 = time.time()
    d = weighted_norm(Bd.f64() - B64, N)
    nb = weighted_norm(B64, N)
    print(f"c {c} frac {frac} nc {nc} cut {cut:g}: float64 DN {t1 - t0:.1f} s, double-double DN {t2 - t1:.1f} s; weighted norm of B {nb:.4f}, "
          f"of float64 minus double-double {d:.3e} (relative {d / nb:.2e})")
    if not d > 1e-12:
        cm.fail("the two evaluations agree: the double-double path did not do anything")
    if d > 1e-4 * nb:
        cm.fail("the two evaluations differ by more than 1e-4 of B: the double-double DN does not compute the same operator")
    print("PASS")


def _dn_job(args):
    orbit, flt, nc, cut, t, kind = args
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    tg = _setup(orbit, flt, nc, cut)
    x = tg.data(t)
    return dn(tg, x).f64() if kind == "dd" else tg.DN(x)


def cmd_smooth(orbit, flt, c, nc, cut, times, procs, out):
    import multiprocessing as mp
    import cone_cert_linear as cl
    tg = _setup(orbit, flt, nc, cut)
    N, w = tg.b.N, tg.T / 280
    t0 = c * w
    hold = [-0.93, -0.6, -0.31, 0.12, 0.5, 0.77, 0.95]
    jobs, keys = [], []
    for nodes in times:
        u = np.cos((2 * np.arange(nodes) + 1) * np.pi / (2 * nodes))
        for v in u:
            for kind in ("dd", "f64"):
                jobs.append((orbit, flt, nc, cut, t0 + w / 2 * (1 + v), kind))
                keys.append((nodes, float(v), kind))
    for v in hold:
        for kind in ("dd", "f64"):
            jobs.append((orbit, flt, nc, cut, t0 + w / 2 * (1 + v), kind))
            keys.append((-1, v, kind))
    tt = time.time()
    with mp.get_context("spawn").Pool(procs) as pool:
        res = pool.map(_dn_job, jobs, chunksize=1)
    print(f"{len(jobs)} evaluations in {time.time() - tt:.0f} s", flush=True)
    R = dict(zip(keys, res))
    rec = dict(c=c, nc=nc, cut=cut, nodes={})
    for kind in ("dd", "f64"):
        hold_B = [R[(-1, v, kind)] for v in hold]
        for nodes in times:
            u = np.cos((2 * np.arange(nodes) + 1) * np.pi / (2 * nodes))
            bu = cl.interp_matrix_poly(np.array([R[(nodes, float(v), kind)] for v in u]), u)
            e = [weighted_norm(hold_B[i] - np.polynomial.polynomial.polyval(v, bu), N) for i, v in enumerate(hold)]
            rec["nodes"][f"{kind}_{nodes}"] = dict(max=max(e), each=e)
            print(f"{kind} nodes {nodes}: held-out B against the interpolation, largest {max(e):.2e}", flush=True)
    rec["dd_minus_f64_at_holdout"] = [weighted_norm(R[(-1, v, "dd")] - R[(-1, v, "f64")], N) for v in hold]
    print("double-double minus float64 at the held-out times:", " ".join(f"{e:.1e}" for e in rec["dd_minus_f64_at_holdout"]))
    with open(out, "w") as f:
        json.dump(rec, f, indent=1)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["compare", "smooth"])
    ap.add_argument("--orbit")
    ap.add_argument("--float", dest="flt")
    ap.add_argument("--c", type=int, default=275)
    ap.add_argument("--nc", type=int, default=550)
    ap.add_argument("--cut", type=float, default=1e-13)
    ap.add_argument("--times", default="0.37")
    ap.add_argument("--procs", type=int, default=6)
    ap.add_argument("--out")
    ap.add_argument("--mutate")
    a = ap.parse_args()
    if a.cmd == "compare":
        cmd_compare(a.orbit, a.flt, a.c, a.nc, a.cut, float(a.times))
    else:
        cmd_smooth(a.orbit, a.flt, a.c, a.nc, a.cut, [int(v) for v in a.times.split(",")], a.procs, a.out)
