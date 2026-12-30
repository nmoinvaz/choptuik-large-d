#!/usr/bin/env python3
"""The linear pass of the cone route (proof/EXISTENCE_CONE.md, B11), all columns at once in float64.

On one window [0, w] the linearized flow  v' = (L0 + B(tau)) v  acts on the coordinates d_m of v = sum_m d_m e_m,
e_m = T_m / cosh(m eta_a), degree <= n_c, in each of q and W. B(tau) is a matrix polynomial of order J about the window middle
(Chebyshev interpolation at J + 1 times of the window). The window is cut in NS substeps and the fundamental matrix of each is
a Taylor recurrence of order KT:  (j + 1) Phi_{j+1} = L0 Phi_j + sum_i B_i Phi_{j-i}.

Only float64 products of numpy (scipy-openblas, conventional dgemm, one chain of fused multiply-adds per entry) are used, so
|fl(AB) - AB| <= gamma_p |A||B| entrywise with gamma_p = p u / (1 - p u), u = 2^-53, p the inner dimension. `bound_prod`
returns the product and an entrywise bound of its rounding error. `blas_check` compares dgemm with the exact product of the
same doubles (fmpz) and reports the worst error in units of u |A||B|; `--mutate=nogamma` drops gamma_p from the bound and the
check then exits 1.

From solver/proof:
  python3 cone_cert_linear.py blas [--n=200 --mutate=nogamma]
  python3 cone_cert_linear.py ops --D=4 --nc=400 --out=OPS.npz
  python3 cone_cert_linear.py orbit --ops=OPS.npz --dir=WINDIR --out=LINDIR [--procs=9]
  python3 cone_cert_linear.py closing --ops=OPS.npz --out=LINDIR
  python3 cone_cert_linear.py test --npz=JAC.npz --state=STATE.pkl [--nc=80 --J=20 --KT=36 --NS=8]
"""
import os
import pickle
import sys
import time

import numpy as np
from flint import fmpq, fmpz, fmpz_mat

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "rt"))
from cone_cert_window import arg, fail  # noqa: E402

U53 = 2.0 ** -53
MUT = arg("mutate", None)


def gamma(p):
    return p * U53 / (1.0 - p * U53)


def bound_prod(A, B, absA=None, absB=None):
    """fl(A B) and an entrywise bound of |fl(A B) - A B| (conventional algorithm), times 1 + 1e-12."""
    if absA is None:
        absA = np.abs(A)
    if absB is None:
        absB = np.abs(B)
    g = 0.0 if MUT == "nogamma" else gamma(A.shape[1])
    return A @ B, (g * (absA @ absB)) * (1.0 + 1e-12)


def to_ints(M):
    """M = I 2^-L exactly, I a matrix of Python ints."""
    L = max(max(-int(np.frexp(x)[1]) + 53 for x in row if x != 0) if np.any(row) else 0 for row in M)
    L = max(L, 0)
    return [[int(np.ldexp(x, L)) for x in row] for row in M], L


def blas_check(n=200, seed=1):
    """worst |fl(AB) - AB| over the entries, in units of u (|A||B|), against the exact product of the same doubles."""
    rng = np.random.default_rng(seed)
    A = rng.standard_normal((n, n)) * np.exp(rng.standard_normal((n, n)))
    B = rng.standard_normal((n, n)) * np.exp(rng.standard_normal((n, n)))
    C, bnd = bound_prod(A, B)
    IA, LA = to_ints(A)
    IB, LB = to_ints(B)
    P = fmpz_mat(IA) * fmpz_mat(IB)
    den = fmpz(2) ** (LA + LB)
    err = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            err[i, j] = float(abs(fmpq(P[i, j], den) - fmpq(*float(C[i, j]).as_integer_ratio())))
    unit = U53 * (np.abs(A) @ np.abs(B))
    worst = float((err / unit).max())
    ok = bool(np.all(err <= bnd))
    print(f"blas_check n={n}: worst error {worst:.2f} u|A||B|, allowed {gamma(n) / U53:.1f} u|A||B|, bound holds {ok}")
    return ok


CH = np.polynomial.chebyshev


def mult_matrix(f, m):
    """The m x m matrix of f * (.) on Chebyshev coefficients (f any length): M_ij = (f_|i-j| + f_{i+j}) / 2 + f_0 / 2 on i = j > 0."""
    fp = np.zeros(2 * m)
    fp[: min(len(f), 2 * m)] = f[: 2 * m]
    i = np.arange(m)
    M = 0.5 * (fp[np.abs(i[:, None] - i[None, :])] + fp[i[:, None] + i[None, :]])
    M[i[1:], i[1:]] += 0.5 * fp[0]
    M[0, 1:] *= 0.5
    return M


def deriv_matrix(m):
    """d/dx on Chebyshev coefficients, m x m: T_j' = 2 j sum of T_i over i < j with i + j odd (T_i halved at i = 0)."""
    Dm = np.zeros((m, m))
    for j in range(1, m):
        for i in range(j - 1, -1, -2):
            Dm[i, j] = 2.0 * j * (0.5 if i == 0 else 1.0)
    return Dm


def transport_matrix(m, sc, h):
    """d/ds((1 - s) v) on polynomials of degree < m in the Chebyshev basis on [sa, sb]; the cone's L_g."""
    Mx = mult_matrix(np.array([1.0 - sc, -h]), m)
    return -np.eye(m) + Mx @ deriv_matrix(m) / h


def cmul(a, b):
    return CH.chebmul(a, b)


class Tangent:
    """The linearization B of the cone vector field at one state, in coordinates d_m (weights wt_m = cosh(m eta)), float64.

    ops: dict of the A_p matrices in the Chebyshev basis (float64) for the exponents of the equations, `s` the matrix of the
    multiplication by s, `div` the division by s (None at k = 2). Functions are Chebyshev coefficient vectors."""

    def __init__(self, k, m, sc, h, eta=0.22):
        self.k, self.m, self.sc, self.h = k, m, sc, h
        self.wt = np.cosh(np.arange(m) * eta)
        self.sv = np.array([sc, h])
        self.I = np.eye(m)

    def wmat(self, X):
        return (self.wt[:, None] * X) / self.wt[None, :]

    def set_ops(self, A):
        self.Ac = {key: v for key, v in A.items() if key != "div"}
        self.A = {key: self.wmat(v) for key, v in A.items() if key != "div"}
        if "div" in A:
            self.div = self.wmat(A["div"])

    def Mu(self, f):
        return self.wmat(mult_matrix(f, self.m))

    def build(self, F):
        """F: q, W, P (Psi), ch, chi, beta, Z, Mh. Returns B as (2m x 2m)."""
        k, m, I = self.k, self.m, self.I
        A = self.A
        s = self.sv
        q, W, Ps, ch, chi, beta, Z, Mh = (np.asarray(F[x], dtype=float) for x in ("q", "W", "P", "ch", "chi", "beta", "Z", "Mh"))
        one = np.array([1.0])
        c = cmul(s, ch)
        c1 = CH.chebadd(one, c)
        kap = CH.chebsub(W, 2 * ch)
        skap = cmul(s, kap)
        sPs = cmul(s, Ps)
        sbeta = cmul(s, beta)
        sZ = cmul(s, Z)
        sMh = cmul(s, Mh)
        winv = np.asarray(F["w"], dtype=float)
        Ps2 = cmul(Ps, Ps)
        Ac = self.Ac
        chihat = Ac["0"] @ self.padc(cmul(kap, chi))
        cb = cmul(ch, beta)
        betahat = Ac["k-1"] @ ((k - 1) * chihat - k * self.padc(cb))
        betap = (k - 1) * (chihat - betahat) - k * self.padc(cb)
        cp = CH.chebsub(CH.chebsub(cmul(W, c1), (2 / k) * cmul(s, Ps2)), cmul(ch, c1))
        G = CH.chebsub(cmul(beta, Ps), cmul(c1, Z))
        Mu = self.Mu
        Z0 = np.zeros((m, m))
        dq = np.hstack([I, Z0])
        dW = np.hstack([Z0, I])
        Int = self.wmat(mult_matrix(s, m)) @ A["0"]
        dPs = A["1"] @ dq
        dch = np.linalg.solve(I - A["1"] @ Mu(skap), A["1"] @ (Mu(c1) @ dW - (4 / k) * Mu(sPs) @ dPs))
        dchi = Mu(chi) @ Int @ (dW - 2 * dch)
        dbeta = np.linalg.solve(I + k * A["k-2"] @ Mu(c), A["k-2"] @ ((k - 1) * dchi - k * Mu(sbeta) @ dch))
        y = Mu(Ps) @ dbeta + Mu(beta) @ dPs - Mu(sZ) @ dch
        dZ = np.linalg.solve(I + (k / 2) * A["h"] @ Mu(c), (k / 2) * A["h"] @ y)
        dF = Mu(cmul(cmul(2 * Ps, beta), winv)) @ dPs + Mu(cmul(Ps2, winv)) @ dbeta \
            - Mu(cmul(cmul(Ps2, beta), cmul(winv, winv))) @ dchi
        dM = np.linalg.solve(I + (k - 1) * A["k"] @ Mu(c), A["k"] @ ((2 / k) * dF - (k - 1) * Mu(sMh) @ dch))
        dchihat = A["0"] @ (Mu(kap) @ dchi + Mu(chi) @ (dW - 2 * dch))
        dbetahat = A["k-1"] @ ((k - 1) * dchihat - k * Mu(ch) @ dbeta - k * Mu(beta) @ dch)
        dbetap = (k - 1) * (dchihat - dbetahat) - k * Mu(ch) @ dbeta - k * Mu(beta) @ dch
        dcp = Mu(c1) @ (dW - dch) + Mu(cmul(CH.chebsub(W, ch), s)) @ dch - (4 / k) * Mu(sPs) @ dPs
        dG = y - Mu(c1) @ dZ
        qm2 = CH.chebsub(q, 2 * Ps)
        inner = Mu(Ps) @ dbetap + Mu(betap) @ dPs + Mu(qm2) @ dbetahat + Mu(betahat) @ (dq - 2 * dPs) \
            - Mu(Z) @ dcp - Mu(cp) @ dZ - (k / 2) * (Mu(ch) @ dG + Mu(G) @ dch)
        dNq = (k / 2) * inner
        if abs(k - 2) > 1e-14:
            dNq = dNq + (k / 2 - 1) * (self.div @ ((dq - 2 * dPs) - (k / 2) * dG))
        dNW = -2 * Mu(Ps) @ dZ - 2 * Mu(Z) @ dPs + k * (k - 1) * (Mu(Mh) @ dchi + Mu(chi) @ dM)
        self.dbg = dict(Psi=dPs, chat=dch, chi=dchi, beta=dbeta, Z=dZ, M=dM, Nq=dNq, NW=dNW)
        return np.vstack([dNq, dNW])

    def padc(self, f):
        out = np.zeros(self.m)
        n = min(len(f), self.m)
        out[:n] = np.asarray(f)[:n]
        return out


def make_ops(D, nc, sa, sb, out):
    """The fixed operators A_p (and the division by s) in the Chebyshev basis on [sa, sb], degree nc, computed in ball
    arithmetic and rounded to float64 (midpoints). Saved to `out` (npz) with the exponents they stand for."""
    from cone_cert_window import Space, frac
    S = Space(frac(D), nc, frac(sa), frac(sb))
    k = S.k
    ps = {"0": fmpq(0), "1": fmpq(1), "k-2": k - 2, "h": k / 2 - 1, "k": k, "k-1": k - 1}
    m = nc + 1
    cache, outd = {}, {}
    for key, p in ps.items():
        kk = (p.p, p.q)
        if kk not in cache:
            A = S.A(p)
            cache[kk] = np.array([[float(A[i, j].mid()) for j in range(m)] for i in range(m)])
        outd[key] = cache[kk]
    if k != 2:
        dv = S.divs_mat()
        outd["div"] = np.array([[float(dv[i, j].mid()) for j in range(m)] for i in range(m)])
    np.savez(out, _k=float(k.p) / float(k.q), _sc=float(S.sc.p) / float(S.sc.q), _hw=float(S.h.p) / float(S.h.q), _nc=nc, **outd)


def load_ops(path):
    z = np.load(path)
    return {key: z[key] for key in z.files}


def series_floats(win):
    """The window's series as float64 arrays (K+1, n+1) per function."""
    from cone_cert_orbit import unpack
    out = {}
    for key, vals in win["sw"].items():
        if key == "time":
            continue
        out[key] = np.array([[float(x) for x in unpack(v)] for v in vals])
    return out


def tau_values(Ff, tau):
    """The functions at time tau by Horner in the series (coefficients in rows)."""
    return {key: np.polynomial.polynomial.polyval(tau, v) for key, v in Ff.items()}


class Basis:
    """Coordinates d_m of v = sum_m d_m T_m / cosh(m eta) in q and W (degree nc), with the nodal cone of float64 solves."""

    def __init__(self, D, nc, sa, sb, eta=0.22):
        import cone_core as cc
        self.cone = cc.Cone(D, nc, sa, sb)
        self.nc, self.m1 = nc, nc + 1
        xs = (self.cone.s - 0.5 * (sa + sb)) / (0.5 * (sb - sa))
        self.xs = xs
        V = np.polynomial.chebyshev.chebvander(xs, nc)
        Vi = np.linalg.inv(V)
        w = np.cosh(np.arange(self.m1) * eta)
        Z = np.zeros((self.m1, self.m1))
        self.to = np.block([[w[:, None] * Vi, Z], [Z, w[:, None] * Vi]])
        self.fro = np.block([[V / w[None, :], Z], [Z, V / w[None, :]]])
        self.L0 = self.to @ self.cone.Lg2 @ self.fro
        self.w = np.r_[w, w]

    def nodal(self, cq, cW):
        c = np.polynomial.chebyshev.chebval
        return np.r_[c(self.xs, cq), c(self.xs, cW)]

    def B(self, x):
        """B at the nodal state x as a matrix in the d coordinates."""
        return self.to @ self.cone.DN(x)[1] @ self.fro


def interp_matrix_poly(Bs, u):
    """Bs[k] = B(u_k) at the Chebyshev points u; the power coefficients b_j of the interpolant in u."""
    J = len(u) - 1
    V = np.polynomial.chebyshev.chebvander(u, J)
    ca = np.linalg.solve(V, Bs.reshape(J + 1, -1))
    c2p = np.zeros((J + 1, J + 1))
    for j in range(J + 1):
        r = np.polynomial.chebyshev.cheb2poly(np.eye(J + 1)[j])
        c2p[j, : len(r)] = r
    return (c2p.T @ ca).reshape(Bs.shape)


def shift_poly(b, c):
    """power coefficients of sum_j b_j (t + c)^j in t."""
    from math import comb
    J = b.shape[0] - 1
    out = np.zeros_like(b)
    for i in range(J + 1):
        for j in range(i, J + 1):
            out[i] += comb(j, i) * c ** (j - i) * b[j]
    return out


def substep(L0, Bs, delta, KT):
    """Phi(delta) from the Taylor recurrence; Bs[i] are the power coefficients of B in t, t = 0 at the substep start."""
    N = L0.shape[0]
    J = Bs.shape[0] - 1
    Ps = [np.eye(N)]
    Bd = [Bs[i] * delta ** (i + 1) for i in range(J + 1)]
    Ld = L0 * delta
    for j in range(KT):
        acc = Ld @ Ps[j]
        for i in range(min(j, J) + 1):
            acc += Bd[i] @ Ps[j - i]
        Ps.append(acc / (j + 1))
    return sum(Ps), Ps


def substep_bounded(L0, Bs, delta, KT):
    """Phi(delta) as in `substep`, with entrywise bounds: E_round of the float64 arithmetic (the recurrence on absolute values,
    gamma_p times its sum) and `tail`, a number bounding every entry of the Taylor terms above order KT (the exponential series
    of the column sum norm of delta (|L0| + sum_i |B_i| delta^i))."""
    from math import exp, lgamma, log
    N = L0.shape[0]
    J = Bs.shape[0] - 1
    Bd = [Bs[i] * delta ** (i + 1) for i in range(J + 1)]
    Ld = L0 * delta
    aB = [np.abs(b) for b in Bd]
    aL = np.abs(Ld)
    Ps = [np.eye(N)]
    Ys = [np.eye(N)]
    hs = [np.zeros((N, N))]
    for j in range(KT):
        acc = Ld @ Ps[j]
        accy = aL @ Ys[j]
        for i in range(min(j, J) + 1):
            acc += Bd[i] @ Ps[j - i]
            accy += aB[i] @ Ys[j - i]
        Ps.append(acc / (j + 1))
        hs.append(accy * ((1.0 + 1e-9) / (j + 1)))
        Ys.append(hs[-1] + np.abs(Ps[-1]))
    Phi = sum(Ps)
    gam = gamma(N + J + 30)
    E = gam * sum(hs) + gamma(KT + 2) * sum(np.abs(p_) for p_ in Ps)
    rho = float((aL + sum(aB)).sum(axis=0).max())
    lt = (KT + 1) * log(rho) - lgamma(KT + 2) + rho if rho > 0 else -np.inf
    tail = exp(lt) * (1.0 + 1e-9)
    return Phi, E * (1.0 + 1e-9), tail, rho, Ps


def compose(Psis, Es):
    """P(n, 0) and its D(0) from (56)-(57): D(b) = sum_{a >= b} (|P(n, a+1)| + D(a+1)) E'_a |P(a, b)|, E'_a = E_a + gamma_p |Psi_a|,
    P(a+1, b) = fl(Psi_a P(a, b)). Es entries are matrices or numbers."""
    n = len(Psis)
    N = Psis[0].shape[0]
    g = gamma(N)
    Ep = [np.asarray(Es[a]) + g * np.abs(Psis[a]) for a in range(n)]
    Pn = [None] * (n + 1)
    Dm = [None] * (n + 1)
    Dm[n] = np.zeros((N, N))
    Pn[n] = np.eye(N)
    for b in range(n - 1, -1, -1):
        chain = [np.eye(N)]
        for a in range(b, n):
            chain.append(Psis[a] @ chain[-1])
        Pn[b] = chain[-1]
        D = np.zeros((N, N))
        for a in range(b, n):
            left = (np.abs(Pn[a + 1]) + Dm[a + 1]) @ Ep[a]
            D += left @ np.abs(chain[a - b])
        Dm[b] = D * (1.0 + 4 * gamma(N))
    return Pn[0], Dm[0]


def window_linear(win, ops, J=20, KT=36, NS=8, eta=0.22, quick=False):
    """The propagator of one window in the d coordinates, its rounding bound E (float64 arithmetic of the substeps and the
    composition), the Taylor tail number, and the estimate of the interpolation error of B (not a bound)."""
    m = int(ops["_nc"]) + 1
    T = Tangent(float(ops["_k"]), m, float(ops["_sc"]), float(ops["_hw"]), eta)
    T.set_ops({k_: v for k_, v in ops.items() if not k_.startswith("_")})
    Ff = series_floats(win)
    w = float(win["T"]) / 70
    u = np.cos((2 * np.arange(J + 1) + 1) * np.pi / (2 * (J + 1)))
    t0 = time.time()
    Bs = np.array([T.build(tau_values(Ff, w / 2 * (1 + uk))) for uk in u])
    t_build = time.time() - t0
    b = interp_matrix_poly(Bs, u) * (2.0 / w) ** np.arange(J + 1)[:, None, None]
    bu = interp_matrix_poly(Bs, u)
    dB = np.zeros_like(Bs[0])
    for ux in (-0.93, -0.31, 0.12, 0.77):
        Bx = T.build(tau_values(Ff, w / 2 * (1 + ux)))
        dB = np.maximum(dB, np.abs(Bx - np.polynomial.polynomial.polyval(ux, bu)))
    L0 = T.wmat(transport_matrix(m, T.sv[0], T.sv[1]))
    L0 = np.block([[L0, np.zeros_like(L0)], [np.zeros_like(L0), L0]])
    delta = w / NS
    Psis, Es, tails, rhos = [], [], [], []
    t0 = time.time()
    for k_ in range(NS):
        bs = shift_poly(b, k_ * delta - w / 2)
        Phi, E, tail, rho, _ = substep_bounded(L0, bs, delta, KT)
        Psis.append(Phi)
        Es.append(E + tail)
        tails.append(tail)
        rhos.append(rho)
    t_sub = time.time() - t0
    t0 = time.time()
    U, D = compose(Psis, Es)
    t_comp = time.time() - t0
    return dict(U=U, D=D, dB=dB, tail=max(tails), rho=max(rhos), t_build=t_build, t_sub=t_sub, t_comp=t_comp, w=w)


def window_prop(bas, orbit, tau0, w, J=20, KT=36, NS=8):
    """The propagator over [tau0, tau0 + w] from orbit(tau) -> nodal state."""
    u = np.cos((2 * np.arange(J + 1) + 1) * np.pi / (2 * (J + 1)))
    Bs = np.array([bas.B(orbit(tau0 + w / 2 * (1 + uk))) for uk in u])
    b = interp_matrix_poly(Bs, u)
    b = b * (2.0 / w) ** np.arange(J + 1)[:, None, None]
    delta = w / NS
    U = np.eye(b.shape[1])
    for k in range(NS):
        bs = shift_poly(b, k * delta - w / 2)
        Phi, _ = substep(bas.L0, bs, delta, KT)
        U = Phi @ U
    return U


def sample_orbit(cone, x0, times, h):
    """Nodal states at the given times by Lawson-RK4 from x0 at time 0, one pass over the sorted times."""
    out, t, x = {}, 0.0, x0
    for tt in sorted(times):
        if tt > t:
            x = cone.flow(x, tt - t, h)
            t = tt
        out[tt] = x
    return out


def group_props(bas, x0, w, T_unused, J, KT, NS, h):
    u = np.cos((2 * np.arange(J + 1) + 1) * np.pi / (2 * (J + 1)))
    times = [t0 + w / 2 * (1 + uk) for t0 in (0.0, w) for uk in u]
    st = sample_orbit(bas.cone, x0, times, h)
    return [window_prop(bas, lambda tau: st[tau], t0, w, J, KT, NS) for t0 in (0.0, w)]


def run_group_dev(args):
    bas, x0, w, J, KT, NS, h = args
    U1, U2 = group_props(bas, x0, w, None, J, KT, NS, h)
    return U2 @ U1


def cmd_test(npz, statef, nc, J, KT, NS, procs):
    import multiprocessing as mp
    z = np.load(npz)
    D, sa, sb, T = float(z["D"]), float(z["sa"]), float(z["sb"]), float(z["T"])
    with open(statef, "rb") as f:
        st = pickle.load(f)
    from cone_cert_orbit import unpack
    bas = Basis(D, nc, sa, sb)
    jobs = []
    for i in range(35):
        q0 = np.array([float(x) for x in unpack(st["X"][i][0])][: nc + 1])
        W0 = np.array([float(x) for x in unpack(st["X"][i][1])][: nc + 1])
        jobs.append((bas, bas.nodal(q0, W0), float(st["T"]) / 70, J, KT, NS, 0.0002))
    t0 = time.time()
    with mp.get_context("fork").Pool(procs) as pool:
        Ug = pool.map(run_group_dev, jobs)
    print(f"35 groups {time.time() - t0:.0f} s")
    Uref = [bas.to @ u @ bas.fro for u in z["Us"]]
    print("max group difference to the RK4 monodromies", max(np.abs(a - b).max() for a, b in zip(Ug, Uref)))
    m1 = bas.m1
    U = np.eye(2 * m1)
    for g in Ug:
        U = g @ U
    Jm = np.diag(np.r_[-np.ones(m1), np.ones(m1)])
    ev = np.linalg.eigvals(Jm @ U)
    ev = ev[np.argsort(-abs(ev))]
    print("top eigenvalues of J U:", ev[:4])
    np.savez(os.path.join(os.path.dirname(npz), f"dev_groups_nc{nc}.npz"), Ug=np.array(Ug))


def versions():
    import platform
    import flint
    import numpy
    cfg = ""
    try:
        import threadpoolctl
        cfg = "; ".join(f"{d['internal_api']} {d.get('version')} {d.get('architecture', '')} {d['filepath'].split('/')[-1]}"
                        for d in threadpoolctl.threadpool_info())
    except Exception:
        pass
    if not cfg:
        try:
            b = numpy.show_config(mode="dicts")["Build Dependencies"]["blas"]
            cfg = f"{b['name']} {b['version']} ({b.get('openblas configuration', '')}), conventional kernels, no fast multiplication"
        except Exception:
            pass
    cpu = ""
    try:
        cpu = [x for x in open("/proc/cpuinfo").read().splitlines() if x.startswith("model name")][0].split(":", 1)[1].strip()
    except Exception:
        pass
    return (f"numpy {numpy.__version__}; python-flint {flint.__version__} FLINT {getattr(flint, '__FLINT_VERSION__', '?')}; "
            f"blas [{cfg}]; cpu {cpu}; {platform.machine()}")


def cmd_win(opsf, winf, out, J, KT, NS):
    ops = load_ops(opsf)
    with open(winf, "rb") as f:
        win = pickle.load(f)
    print(versions(), flush=True)
    r = window_linear(win, ops, J, KT, NS)
    m = int(ops["_nc"]) + 1
    wt = np.cosh(np.arange(m) * 0.22)
    Ff = series_floats(win)
    w = r["w"]
    xd0 = np.r_[Ff["q"][1], Ff["W"][1]]
    xd0 = np.r_[xd0, np.zeros(2 * m - len(xd0))] if len(Ff["q"][1]) < m else xd0
    n1 = len(Ff["q"][1])
    def dcoord(qc, Wc):
        a = np.zeros(2 * m)
        a[:n1] = qc * wt[:n1]
        a[m:m + n1] = Wc * wt[:n1]
        return a
    d0 = dcoord(Ff["q"][1], Ff["W"][1])
    iq = np.arange(1, len(Ff["q"]))
    dw = dcoord(iq @ (Ff["q"][1:] * w ** (iq - 1)[:, None]), iq @ (Ff["W"][1:] * w ** (iq - 1)[:, None]))
    got = r["U"] @ d0
    bound = r["D"] @ np.abs(d0)
    print(f"U xdot(0) vs xdot(w): max abs diff {np.abs(got - dw).max():.3e}, scale {np.abs(dw).max():.3e}; "
          f"rounding bound on the product max {bound.max():.3e}")
    print(f"rho {r['rho']:.3f}  Taylor tail {r['tail']:.3e}  max D {r['D'].max():.3e}  interpolation estimate max {r['dB'].max():.3e}")
    print(f"times: B {r['t_build']:.1f} s, substeps {r['t_sub']:.1f} s, compose {r['t_comp']:.1f} s", flush=True)
    np.savez(out, U=r["U"], D=r["D"], dB=r["dB"], tail=r["tail"], rho=r["rho"], w=w)


def _win_job(args):
    opsf, winf, outf, J, KT, NS = args
    os.nice(10)
    if os.path.exists(outf):
        return outf, 0.0
    t0 = time.time()
    ops = load_ops(opsf)
    with open(winf, "rb") as f:
        win = pickle.load(f)
    r = window_linear(win, ops, J, KT, NS)
    if win["i"] == 0:
        m = int(ops["_nc"]) + 1
        Ff = series_floats(win)
        wt = np.cosh(np.arange(m) * 0.22)
        n1 = Ff["q"].shape[1]
        v0 = np.zeros(2 * m)
        v0[:n1] = Ff["q"][1] * wt[:n1]
        v0[m:m + n1] = Ff["W"][1] * wt[:n1]
        np.save(os.path.join(os.path.dirname(outf), "v0.npy"), v0)
    np.savez(outf + ".tmp.npz", U=r["U"], D=r["D"], dB=r["dB"], tail=r["tail"], rho=r["rho"], w=r["w"], i=win["i"])
    os.replace(outf + ".tmp.npz", outf)
    return outf, time.time() - t0


def cmd_orbit(opsf, windir, outdir, J, KT, NS, procs):
    import glob
    import multiprocessing as mp
    os.makedirs(outdir, exist_ok=True)
    wins = sorted(glob.glob(os.path.join(windir, "win_*.pkl")))
    print(versions(), flush=True)
    print(f"{len(wins)} windows, J {J} KT {KT} NS {NS}, {procs} processes", flush=True)
    jobs = [(opsf, wf, os.path.join(outdir, os.path.basename(wf).replace("win_", "lin_").replace(".pkl", ".npz")), J, KT, NS)
            for wf in wins]
    t0 = time.time()
    with mp.get_context("spawn").Pool(procs) as pool:
        for k_, (o, dt) in enumerate(pool.imap_unordered(_win_job, jobs), 1):
            print(f"  {os.path.basename(o)} {dt:7.1f} s ({k_}/{len(jobs)}, {time.time() - t0:.0f} s)", flush=True)


def orbit_monodromy(outdir, nwin=70):
    """U(G, 0) over the half period from the window files, with its entrywise rounding bound, and the Taylor tail maximum."""
    Us, Es = [], []
    for i in range(nwin):
        z = np.load(os.path.join(outdir, f"lin_{i:02d}.npz"))
        Us.append(z["U"])
        Es.append(z["D"])
    return compose(Us, Es)


def cmd_closing(outdir, ops_path, nwin, mutate=None):
    """The condensed system J U(G,0) - I with a phase row and the time column, its inverse A, and the linear-pass part of Z1:
    max column sum of |I - A M| (with the rounding allowance) plus |A| D."""
    ops = load_ops(ops_path)
    m = int(ops["_nc"]) + 1
    U, D = orbit_monodromy(outdir, nwin)
    N = 2 * m
    Jm = np.r_[-np.ones(m), np.ones(m)]
    JU = Jm[:, None] * U
    ev = np.linalg.eigvals(JU)
    ev = ev[np.argsort(-abs(ev))]
    print("top eigenvalues of J U(G,0):", ev[:5])
    z0 = np.load(os.path.join(outdir, "lin_00.npz"))
    v0 = np.load(os.path.join(outdir, "v0.npy"))
    wt = np.r_[np.cosh(np.arange(m) * 0.22), np.cosh(np.arange(m) * 0.22)]
    psi = v0 / (v0 @ v0)
    M = np.zeros((N + 1, N + 1))
    M[:N, :N] = JU - np.eye(N)
    M[:N, N] = v0
    M[N, :N] = psi
    if mutate == "nophase":
        M[N, :N] = 0.0
    cond = np.linalg.cond(M)
    try:
        A = np.linalg.inv(M)
    except np.linalg.LinAlgError:
        print("FAIL closing: the bordered matrix is singular (no phase condition fixes the orbit's shift)")
        return 1
    I_AM, bnd = bound_prod(A, M)
    I_AM = np.eye(N + 1) - I_AM
    DD = np.zeros((N + 1, N + 1))
    DD[:N, :N] = D
    AD = np.abs(A) @ DD * (1 + 1e-9)
    z1 = (np.abs(I_AM) + bnd + AD).sum(axis=0).max()
    print(f"cond M {cond:.3e}; ||A||_1 (max column sum) {np.abs(A).sum(axis=0).max():.4e}; "
          f"max|I-AM| {np.abs(I_AM).max():.3e}; Z1 linear part {z1:.4e}; max D {D.max():.3e}")
    return dict(ev=ev, A=A, z1=z1)


def main():
    cmd = sys.argv[1]
    if cmd == "blas":
        if not blas_check(int(arg("n", "200"))):
            fail("blas", "the rounding bound does not hold against the exact product")
        print("OK")
    elif cmd == "orbit":
        cmd_orbit(arg("ops", ""), arg("dir", ""), arg("out", ""), int(arg("J", "20")), int(arg("KT", "44")), int(arg("NS", "8")),
                  int(arg("procs", "9")))
    elif cmd == "closing":
        r = cmd_closing(arg("out", ""), arg("ops", ""), int(arg("nwin", "70")), arg("mutate", None))
        if r == 1:
            sys.exit(1)
    elif cmd == "win":
        cmd_win(arg("ops", ""), arg("win", ""), arg("out", "win_lin.npz"), int(arg("J", "20")), int(arg("KT", "44")), int(arg("NS", "8")))
    elif cmd == "ops":
        make_ops(arg("D", "4"), int(arg("nc", "400")), float(arg("sa", "-0.25")), float(arg("sb", "1.0")), arg("out", "ops.npz"))
    elif cmd == "test":
        cmd_test(arg("npz", ""), arg("state", ""), int(arg("nc", "80")), int(arg("J", "20")), int(arg("KT", "36")),
                 int(arg("NS", "8")), int(arg("procs", "3")))


if __name__ == "__main__":
    main()
