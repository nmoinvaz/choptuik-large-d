#!/usr/bin/env python3
"""l = 1 eigenvalues by global Chebyshev-Fourier collocation (#1116): an independent check of the shooting path.

The design, the sizes and the pass criteria are in matter/ELL_COLL.md. A perturbation e^{lam tau} v(tau, x) of a DSS
background z of DSSEll (l = 1, harmonics k <= k_c, p, m, psi odd and a, c even, Delta fixed) obeys a linear system in
which lam enters only through d/dtau -> d/dtau + lam in the p and m equations. The discretization is a generalized
eigenproblem A v = lam B v, solved by shift-invert Arnoldi near a shift sigma.

tau: DSSEll's Galerkin truncation (harmonics k <= k_c of each parity, products on its N-point grid, the right-hand
side truncated), with transforms written here (class Tau).

x: E Chebyshev-Lobatto elements of degree P on [0, x_T] with shared interface values, x_T = 1 - u_L, and a horizon
element on [x_T, 1]: the regular Taylor series in u = 1 - x to order K, coefficients scaled by u_L^j.
  - interior rows: the divided form y_x = T f(x, y) of DSSEll.rhs, linearized analytically. p is collocated at each
    element's points 0 .. P-1 (its information comes from the horizon), m, a, c, psi at points 1 .. P;
  - x = 0: the multiplied forms x E_a, x E_p, x E_m (regular singular point; the second solution x^-n is not a
    polynomial); psi's row is the constraint K = psi_tau + (p + m)/2 - c (p - m)/(2x) = 0, which at x = 0 reads
    (p - m)_x(0) = 0 and, K being x-independent, holds everywhere; c has no row at x = 0 (it is a multiple of a's);
  - horizon element: the linearized recursion of the multiplied equations (p at orders 0 .. K, m, a, c, psi at 0 .. K-1,
    delta c_0 = 0 since c(tau, 1) = 1), continuity of the five fields at x_T. Plain collocation at x = 1 fails here:
    the second horizon solution p ~ u^mu, Re mu = (n/2 - 1 - C_1 - lam)/(1 + C_1) > 0, is bounded and polynomials
    approximate it (flat toys, raw I1116-mac/toy/; --mutate=plain is that scheme).
The background enters at the Chebyshev points (physical tau) and as its own horizon Taylor coefficients.

Shared with the shooting path: the equations (ell_equations.py), the state z, and DSSEll's maps that evaluate the
state between its nodes (centre series, RK4 from the nodes, horizon series; bg_from_state). Nothing else.

Commands (from solver/matter):
    python ell_coll.py planted [--n=14.3] [--kc=7] [--mutate=plain|noK] [--E=6 --P=12 --uL=0.2 --K=40]
        the flat background (a = c = 1, p = m = psi = 0); its exact spectrum is lam = -(1 + j) - i k omega, k odd. Exit
        0 if every planted value in the box -5.5 < Re lam < 0.5, |Im lam| < 1.5 omega is found within 1e-8 and nothing
        else lies there; 1 otherwise.
    python ell_coll.py check REC STATE D [--E= --P= --uL= --K=] [--mutate=...]
        the analytic linearization against complex steps of the nonlinear residual (every row family), the
        background's residual in this discretization, and the translation mode's residual. Exit 1 if the
        linearization check exceeds 1e-8 relative.
    python ell_coll.py eig REC STATE D SIGMA [--nev=12] [--E= --P= --uL= --K=] [--out=OUT.jsonl] [--tag=]
                       [--condensed=1] [--zmap=R_m] [--hnewton=1] [--refine0=X0:F] [--left=0|1|all]
        eigenvalues nearest SIGMA, each with its residual, condition number and harmonic spectrum; appended to OUT,
        the eigenvector nearest SIGMA saved beside it (OUT_<tag>_vec.npz). --condensed=1 eliminates the horizon
        element by its recursion (class Condensed; the condition is the reduced problem's); --zmap=R_m puts the horizon
        element in zeta = u / (R_m + sqrt(R_m^2 + u^2)) with the background's series by this code's Newton
        (--hnewton=1 does that in u); --refine0=X0:F puts a fraction F of the elements on [0, X0].
    python ell_coll.py resolve REC STATE D SIGMA [the eig options] [--save=BG.npy]
        Newton on this discretization's own background from the state (unknowns and Delta, the shooting's phase
        condition), then eig on it. Converges at k_c 31, D 10.5; diverges at k_c 55, D 16 (Delta's weak selection).
    python ell_coll.py psmin REC STATE D Z1,Z2,... [the eig options] [--out=]
        sigma_min / sigma_max of the reduced problem at the real points Z (inverse and power iteration).
    python ell_coll.py profile VEC.npz
        where in x a saved eigenvector's harmonic bands live.
REC is a state's record (.jsonl, the line with this D) or a chord state's .map.json; STATE the .npy. Results and
their limits: matter/ELL_COLL.md section 7 (the horizon junction: lambda_1 moves by about the background's mismatch at
x_T over the horizon condition's strength u_L^Re mu).

References: L. N. Trefethen, Spectral Methods in MATLAB (SIAM, 2000), Chebyshev points and differentiation
matrices; R. B. Lehoucq, D. C. Sorensen and C. Yang, ARPACK Users' Guide (SIAM, 1998), shift-invert Arnoldi;
X. S. Li, ACM Trans. Math. Software 31, 302 (2005), SuperLU (unverified).
"""
import os, sys, json, time
import numpy as np
import scipy.sparse as sps
import scipy.sparse.linalg as spl

HERE = os.path.dirname(os.path.abspath(__file__))
MUTATE = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--mutate=")), "")
FIELDS = ("p", "m", "a", "c", "q")
PARF = ("odd", "odd", "even", "even", "odd")


# ------------------------------------------------------------------ tau (Galerkin, DSSEll's grid and truncation)
class Tau:
    """Real Fourier coefficients of one period: odd parity [Re c_k, Im c_k] for odd k <= kc, even parity [c_0, Re c_k,
    Im c_k] for even 0 < k <= kc; f(tau_j) = c_0 + 2 sum Re(c_k e^{2 pi i j k / N}), tau_j = j Delta / N."""

    def __init__(self, kc, N, Delta):
        self.kc, self.N, self.Delta = int(kc), int(N), float(Delta)
        self.om = 2 * np.pi / self.Delta
        self.k = {"odd": np.arange(1, kc + 1, 2), "even": np.arange(2, kc + 1, 2)}
        th = 2 * np.pi * np.arange(N)[:, None] / N
        self.Pm, self.Sm, self.Dm, self.n = {}, {}, {}, {}
        for par in ("odd", "even"):
            k = self.k[par]
            C, Sn = np.cos(th * k[None, :]), np.sin(th * k[None, :])
            P = np.hstack([2 * C, -2 * Sn])                      # coefficients -> physical
            S = np.vstack([C.T, -Sn.T]) / N                      # physical -> coefficients (truncation)
            m = len(k)
            D = np.zeros((2 * m, 2 * m))
            D[:m, m:] = -np.diag(k * self.om); D[m:, :m] = np.diag(k * self.om)
            if par == "even":
                P = np.hstack([np.ones((N, 1)), P]); S = np.vstack([np.ones((1, N)) / N, S])
                D = np.pad(D, ((1, 0), (1, 0)))
            self.Pm[par], self.Sm[par], self.Dm[par], self.n[par] = P, S, D, P.shape[1]
        self.Dm1 = {par: self.Dm[par] / self.om for par in self.Dm}
        self.sizes = [self.n[p] for p in PARF]
        self.off = np.concatenate([[0], np.cumsum(self.sizes)])
        self.b = int(self.off[-1])

    def set_omega(self, om):
        """d/dtau at a new omega, rebuilt from omega = 1 (complex allowed: the complex step in Delta)"""
        for par in ("odd", "even"):
            self.Dm[par] = self.Dm1[par] * om
        self.om = om

    def phys(self, c, par):
        return c @ self.Pm[par].T

    def spec(self, f, par):
        return f @ self.Sm[par].T

    def mult(self, fpar, gpar, h):
        """block S_f diag(h) P_g; h (..., N) -> (..., n_f, n_g)"""
        return np.einsum("kN,...N,Nl->...kl", self.Sm[fpar], h, self.Pm[gpar], optimize=True)


# ------------------------------------------------------------------ x: Chebyshev-Lobatto elements
def cheb01(P):
    """Chebyshev-Lobatto points on [0, 1] (t_0 = 0 ... t_P = 1) and the differentiation matrix (Trefethen 2000, cheb)."""
    j = np.arange(P + 1)
    t = (1 - np.cos(np.pi * j / P)) / 2
    c = np.ones(P + 1); c[0] = c[-1] = 2; c *= (-1.0) ** j
    T = np.tile(t, (P + 1, 1)).T
    dT = T - T.T
    D = np.outer(c, 1 / c) / (dT + np.eye(P + 1))
    D -= np.diag(D.sum(1))
    return t, D


class Mesh:
    def __init__(self, breaks, P):
        self.breaks, self.P, self.E = np.asarray(breaks, float), int(P), len(breaks) - 1
        t, D = cheb01(P)
        self.x = np.concatenate([self.breaks[e] + (self.breaks[e + 1] - self.breaks[e]) * t[(1 if e else 0):]
                                 for e in range(self.E)])
        self.x[0] = 0.0
        self.D = [D / (self.breaks[e + 1] - self.breaks[e]) for e in range(self.E)]
        self.nc = self.E * self.P + 1

    def gidx(self, e, j):
        return e * self.P + j


def phase_breaks(xs_c, cmean, xT, E, x_first=None):
    """element breaks of equal outgoing phase int dx / (x + c_mean(x)) on [0, xT]"""
    xf = np.linspace(0, xT, 4001)
    cf = np.interp(xf, xs_c, cmean)
    ph = np.concatenate([[0], np.cumsum(np.diff(xf) * 0.5 * (1 / (xf[1:] + cf[1:]) + 1 / (xf[:-1] + cf[:-1])))])
    br = np.interp(np.linspace(0, ph[-1], E + 1), ph, xf)
    br[0], br[-1] = 0.0, xT
    return br


# ------------------------------------------------------------------ backgrounds
def load_state(rec, st, D):
    """DSSEll system and state as ell_orth.load rebuilds them (record or a chord state's .map.json)."""
    sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, ".."))
    from dss_ell import DSSEll, NODES_STD
    z = np.load(st)
    if rec.endswith(".map.json"):
        meta = json.load(open(rec))
        S = DSSEll(kc=meta["kc"], nodes=NODES_STD, n=D - 2, ell=1, Delta_ref=z[-1], Ks=meta["Ks"], u0=meta["u0"],
                   rk=meta["rk"])
        S.freeze_from(z, meta["kappa"])
        keys = {str(k): k for k in S.steps_map}
        S.steps_map = {keys[k]: v for k, v in meta["steps_map"].items()}
        Fref = meta["F"]
    else:
        r = [json.loads(l) for l in open(rec) if l.strip() and json.loads(l).get("D") == D][-1]
        S = DSSEll(kc=r["kc"], nodes=NODES_STD, n=D - 2, ell=1, Delta_ref=z[-1], Ks=r["Ks"], u0=r["u0"],
                   rk=r.get("rk", 1))
        S.freeze_from(z, r["kappa"])
        Fref = r["F"]
    with np.errstate(all="ignore"):
        F = float(np.linalg.norm(S.residual(z[None, :])[0]))
    return S, z, dict(F=F, Fref=Fref, steps=int(sum(S.steps_map.values())), same=abs(F - Fref) <= 1e-2 * Fref)


def _rk4(fun, y0, s, t0, t1, steps):
    h = (t1 - t0) / steps
    t = t0
    for _ in range(steps):
        k1 = fun(t, s); k2 = fun(t + h / 2, s + h / 2 * k1); k3 = fun(t + h / 2, s + h / 2 * k2); k4 = fun(t + h, s + h * k3)
        s = s + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4); t += h
    return s


def bg_from_state(S, z, xs, K, refine=4):
    """The state's background at the points xs (DSSEll's centre series, RK4 from the nearest node to the left at
    `refine` times the frozen step density, its horizon series) and its horizon Taylor coefficients to order K.
    Returns vals (5, len(xs), N), taylor (5, K + 1, N) in u = 1 - x, and the node mismatches."""
    f = S.fields(z)
    om = np.array([2 * np.pi / f["Delta"]])
    nodes = list(S.nodes)
    N = S.N
    vals = np.zeros((5, len(xs), N))
    Sc = S.centre_series(f["d"][None], f["c0"][None], om)
    sc0 = S.trunc(np.stack([S.eval_series(s_, S.x0) for s_ in Sc]))
    Ks0 = S.Ks
    S.Ks = K
    Ptay = S.ssh_series(f["mS"][None], f["aS"][None], f["qS"][None], om)
    S.Ks = Ks0
    taylor = np.stack([np.asarray(T_)[:, 0, :] for T_ in Ptay])           # (5, K + 1, N)
    u0 = S.u0
    sh0 = S.trunc(np.stack([S.eval_series(T_, u0) for T_ in Ptay]))
    fx = lambda x, s: S.rhs(x, s, om)
    flog = lambda y, s: np.exp(y) * S.rhs(np.exp(y), s, om)
    fu = lambda y, s: -np.exp(y) * S.rhs(1 - np.exp(y), s, om)
    st = [np.asarray(s_)[:, None, :] for s_ in f["states"]]

    def seg_steps(xa, xb):
        k = S._steps(xa, xb)
        return k if k else S.nseg(xa, xb, om)
    for i, x in enumerate(xs):
        if x == 0.0:
            s = np.stack([0 * f["c0"], 0 * f["c0"], 1 + 0 * f["c0"], f["c0"], 0 * f["c0"]])[:, None, :]
        elif x <= S.x0:
            s = S.trunc(np.stack([S.eval_series(s_, x) for s_ in Sc]))
        elif x < nodes[0]:
            n_ = max(4, int(np.ceil(S.steps_map["log"] * np.log(x / S.x0) / np.log(nodes[0] / S.x0) * refine)))
            s = _rk4(flog, None, sc0, np.log(S.x0), np.log(x), n_)
        elif x < nodes[-1]:
            i0 = max(j for j in range(len(nodes)) if nodes[j] <= x)
            xa, xb = nodes[i0], nodes[i0 + 1]
            frac = (x - xa) / (xb - xa)
            n_ = max(2, int(np.ceil(seg_steps(xa, xb) * frac * refine)))
            if x == xa:
                s = st[i0]
            elif min(xa, xb) >= 0.4:
                s = _rk4(fu, None, st[i0], np.log(1 - xa), np.log(1 - x), n_)
            else:
                s = _rk4(fx, None, st[i0], xa, x, n_)
        else:
            u = 1 - x
            if u <= u0:
                s = S.trunc(np.stack([S.eval_series(T_, u) for T_ in Ptay]))
            else:
                k_ = S._steps(1 - u0, nodes[-1]) or 200
                n_ = max(2, int(np.ceil(k_ * abs(np.log(u / u0)) / abs(np.log((1 - nodes[-1]) / u0)) * refine)))
                s = _rk4(fu, None, sh0, np.log(u0), np.log(u), n_)
        vals[:, i] = np.asarray(s)[:, 0, :]
    # node mismatches of this evaluation (the state's own RK error against refine x its steps)
    mis = []
    for i0 in range(len(nodes) - 1):
        xa, xb = nodes[i0], nodes[i0 + 1]
        n_ = seg_steps(xa, xb) * refine
        s = _rk4(fu, None, st[i0], np.log(1 - xa), np.log(1 - xb), n_) if min(xa, xb) >= 0.4 else \
            _rk4(fx, None, st[i0], xa, xb, n_)
        mis.append(float(np.max(np.abs(s - st[i0 + 1]))))
    return vals, taylor, dict(Delta=f["Delta"], c0=f["c0"], node_mismatch=mis)


def bg_flat(xs, K, N):
    vals = np.zeros((5, len(xs), N)); vals[2] = 1.0; vals[3] = 1.0
    taylor = np.zeros((5, K + 1, N)); taylor[2, 0] = 1.0; taylor[3, 0] = 1.0
    return vals, taylor


# ------------------------------------------------------------------ series helpers (pointwise in tau)
def cprod(X, Y):
    K = len(X) - 1
    out = np.zeros_like(X * Y[:1])
    for j in range(K + 1):
        out[j] = np.einsum("i...,i...->...", X[:j + 1], Y[j::-1])
    return out


def sderiv(X):
    out = np.zeros_like(X)
    out[:-1] = np.arange(1, len(X))[:, None] * X[1:]
    return out


# ------------------------------------------------------------------ the operator
class Coll:
    def __init__(self, tau, n, ell, mesh, vals, taylor, uL, K, plain=False, noK=False, zmap=None):
        self.tau, self.n, self.L = tau, float(n), ell * (ell + float(n) - 1)
        self.mesh, self.vals, self.taylor = mesh, vals, taylor
        self.K, self.plain, self.noK = int(K), plain, noK
        # the horizon element's variable w: u itself, or (zmap = R_m) zeta = u / (R_m + sqrt(R_m^2 + u^2)), the inverse
        # of u = 2 R_m zeta / (1 - zeta^2), which maps the unit disc onto the plane cut along the imaginary axis from
        # +-i R_m (where the background's horizon series has its nearest singularities). self.U is the element's reach
        # in u (x_T = 1 - U); self.uL is its reach in w, the scale of the coefficients; Xs = x(w), Qs = du/dw ^ -1.
        self.U = float(uL)
        self.zmap = zmap
        k = np.arange(self.K + 1)
        if zmap:
            Rm = float(zmap)
            self.uL = self.U / (Rm + np.sqrt(Rm * Rm + self.U * self.U))
            us = np.where(k % 2 == 1, 2 * Rm, 0.0)                         # u(zeta) = 2 R_m (zeta + zeta^3 + ...)
            Xs = -us; Xs[0] += 1.0
            i2 = np.where(k % 2 == 0, (-1.0) ** (k // 2), 0.0)              # 1 / (1 + zeta^2)
            om2 = np.zeros(self.K + 1); om2[0] = 1; om2[2:3] = -2; om2[4:5] = 1   # (1 - zeta^2)^2
            Qs = np.array([np.dot(om2[:j + 1], i2[j::-1]) for j in range(self.K + 1)]) / (2 * Rm)
        else:
            self.uL = self.U
            Xs = np.zeros(self.K + 1); Xs[0] = 1.0; Xs[1:2] = -1.0
            Qs = np.zeros(self.K + 1); Qs[0] = 1.0
        self.Xs, self.Qs = Xs[:, None], Qs[:, None]
        b = tau.b
        self.nC = mesh.nc * b
        self.nT = 0 if plain else (self.K + 1) * b
        self.ntot = self.nC + self.nT

    # ---- local coefficient arrays (physical tau) of the divided form at interior points
    def local_coefs(self, x, bg):
        """coef[f][g] (N,) of delta f_f with respect to delta g (multiplication part), the D coefficient of the p and m
        rows (multiplies (D + lam) delta p, delta m), at one interior point x."""
        n, L = self.n, self.L
        p, m, a, c, q = bg
        Dp = self.tau.phys(self.tau.spec(p, "odd") @ self.tau.Dm["odd"].T, "odd")
        Dmm = self.tau.phys(self.tau.spec(m, "odd") @ self.tau.Dm["odd"].T, "odd")
        a2 = a * a
        F = (n - 1) * (a2 - 1) - 2 * L * a2 * q * q
        dFa = 2 * (n - 1) * a - 4 * L * a * q * q
        dFq = -4 * L * a2 * q
        cx = c * F / x
        gp = -Dp + cx * p - c * p / x + n * c * (p + m) / (2 * x) - L * c * a2 * q / x
        gm = -Dmm - cx * m + c * m / x - n * c * (p + m) / (2 * x) + L * c * a2 * q / x
        fp, fm = gp / (x - c), gm / (x + c)
        ip, im = 1 / (x - c), 1 / (x + c)
        Ga = p * p + m * m + 2 * L * a2 * q * q + (n - 1) * (1 - a2)
        Z = 0 * p
        C = {}
        C["p"] = dict(p=(cx - c / x + n * c / (2 * x)) * ip, m=(n * c / (2 * x)) * ip,
                      a=(dFa * c / x * p - 2 * L * c * a * q / x) * ip,
                      c=((F / x) * p - p / x + n * (p + m) / (2 * x) - L * a2 * q / x + fp) * ip,
                      q=(dFq * c / x * p - L * c * a2 / x) * ip)
        C["m"] = dict(p=(-n * c / (2 * x)) * im, m=(-cx + c / x - n * c / (2 * x)) * im,
                      a=(-dFa * c / x * m + 2 * L * c * a * q / x) * im,
                      c=(-(F / x) * m + m / x - n * (p + m) / (2 * x) + L * a2 * q / x - fm) * im,
                      q=(-dFq * c / x * m + L * c * a2 / x) * im)
        C["a"] = dict(p=a * p / x, m=a * m / x, a=Ga / (2 * x) + a * (4 * L * a * q * q - 2 * (n - 1) * a) / (2 * x),
                      c=Z, q=2 * L * a2 * a * q / x)
        C["c"] = dict(p=Z, m=Z, a=c * dFa / x, c=F / x, q=c * dFq / x)
        C["q"] = dict(p=Z + 1 / (2 * x), m=Z + 1 / (2 * x), a=Z, c=Z, q=Z)
        Dco = dict(p=-ip, m=-im)
        if MUTATE == "lin":                                                 # the check's control
            C["p"]["q"] = C["p"]["q"] * (1 + 1e-6)
        return C, Dco

    def centre_coefs(self, bg):
        """rows at x = 0: the multiplied forms (no x-derivative, no lam); coef[f][g] for f in a, p, m"""
        n, L = self.n, self.L
        p, m, a, c, q = bg
        a2 = a * a
        F = (n - 1) * (a2 - 1) - 2 * L * a2 * q * q
        dFa = 2 * (n - 1) * a - 4 * L * a * q * q
        dFq = -4 * L * a2 * q
        Ga = p * p + m * m + 2 * L * a2 * q * q + (n - 1) * (1 - a2)
        Z = 0 * p
        C = {}
        C["a"] = dict(p=-a * p, m=-a * m, a=-(Ga / 2 + (a / 2) * (4 * L * a * q * q - 2 * (n - 1) * a)), c=Z,
                      q=-(a / 2) * 4 * L * a2 * q)
        C["p"] = dict(p=-c * F + c - n * c / 2, m=Z - n * c / 2, a=-c * dFa * p + 2 * L * c * a * q,
                      c=-F * p + p - (n / 2) * (p + m) + L * a2 * q, q=-c * dFq * p + L * c * a2)
        C["m"] = dict(p=Z + n * c / 2, m=c * F - c + n * c / 2, a=c * dFa * m - 2 * L * c * a * q,
                      c=F * m - m + (n / 2) * (p + m) - L * a2 * q, q=c * dFq * m - L * c * a2)
        C["q"] = dict(p=Z - 0.5, m=Z - 0.5, a=Z, c=Z, q=Z)                  # psi's own row (--mutate=noK)
        return C

    def horizon_point_coefs(self, bg):
        """--mutate=plain: the multiplied p row at x = 1 (c = 1): -g_p linearized, its D part -(D + lam)"""
        n, L = self.n, self.L
        p, m, a, c, q = bg
        a2 = a * a
        F = (n - 1) * (a2 - 1) - 2 * L * a2 * q * q
        dFa = 2 * (n - 1) * a - 4 * L * a * q * q
        dFq = -4 * L * a2 * q
        # (x - c) p_x = g_p at x = 1 -> row = -(delta g_p) - delta c p_x (p_x term dropped: delta c(1) = 0 imposed)
        return dict(p=-(c * F - c + n * c / 2), m=0 * p - n * c / 2, a=-(dFa * c * p - 2 * L * c * a * q),
                    c=-(F * p - p + n * (p + m) / 2 - L * a2 * q), q=-(dFq * c * p - L * c * a2))

    # ---- Taylor element: linearization terms in u-coefficients
    def taylor_terms(self):
        n, L, K = self.n, self.L, self.K
        P, M, A, C, Q = self.taylor
        d0 = np.zeros_like(A); d0[0] = 1.0
        X = self.Xs + 0 * A
        Qd = self.Qs + 0 * A
        A2 = cprod(A, A); Q2 = cprod(Q, Q); G = cprod(A2, Q2); H = cprod(A2, Q)
        F = (n - 1) * (A2 - d0) - 2 * L * G
        Ga = cprod(P, P) + cprod(M, M) + 2 * L * G + (n - 1) * (d0 - A2)
        dFa = 2 * (n - 1) * A - 4 * L * cprod(A, Q2)
        dFq = -4 * L * H
        dHa = 2 * cprod(A, Q); dHq = A2
        XC = X - C                                                          # x - c
        XP = X + C                                                          # x + c
        W = cprod(X, XC); V = cprod(X, XP)
        Pu, Mu = cprod(Qd, sderiv(P)), cprod(Qd, sderiv(M))                 # d/du = Qs d/dw
        CF, CP, CM = cprod(C, F), cprod(C, P), cprod(C, M)
        T = {f: [] for f in FIELDS}                                         # (variable, kind, series)
        T["p"] += [("p", "deriv", -cprod(W, Qd)), ("p", "D", X), ("p", "prod", C - CF - (n / 2) * C), ("m", "prod", -(n / 2) * C),
                   ("a", "prod", -cprod(CP, dFa) + L * cprod(C, dHa)),
                   ("c", "prod", cprod(X, Pu) - cprod(F, P) + P - (n / 2) * (P + M) + L * H),
                   ("q", "prod", -cprod(CP, dFq) + L * cprod(C, dHq))]
        T["m"] += [("m", "deriv", -cprod(V, Qd)), ("m", "D", X), ("m", "prod", CF - C + (n / 2) * C), ("p", "prod", (n / 2) * C),
                   ("a", "prod", cprod(CM, dFa) - L * cprod(C, dHa)),
                   ("c", "prod", -cprod(X, Mu) + cprod(F, M) - M + (n / 2) * (P + M) - L * H),
                   ("q", "prod", cprod(CM, dFq) - L * cprod(C, dHq))]
        T["a"] += [("a", "deriv", -cprod(X, Qd)), ("a", "prod", -Ga / 2 - 0.5 * cprod(A, 4 * L * cprod(A, Q2) - 2 * (n - 1) * A)),
                   ("p", "prod", -cprod(A, P)), ("m", "prod", -cprod(A, M)), ("q", "prod", -2 * L * cprod(A, H))]
        T["c"] += [("c", "deriv", -cprod(X, Qd)), ("c", "prod", -F), ("a", "prod", -cprod(C, dFa)), ("q", "prod", -cprod(C, dFq))]
        T["q"] += [("q", "deriv", -cprod(X, Qd)), ("p", "prod", -0.5 * d0), ("m", "prod", -0.5 * d0)]
        return T

    # ---- assembly
    def assemble(self, log=print, condensed=False):
        tau, mesh, b = self.tau, self.mesh, self.tau.b
        off = tau.off
        fi = {f: i for i, f in enumerate(FIELDS)}
        lists = {"a": ([], [], []), "b": ([], [], [])}                    # rows, cols, values (int32 indices)

        def put(r0, c0, blk, which="a"):
            blk = np.asarray(blk)
            nz = np.nonzero(blk)
            rr, cc, vv = lists[which]
            rr.append((r0 + nz[0]).astype(np.int32)); cc.append((c0 + nz[1]).astype(np.int32)); vv.append(blk[nz])

        def diag(r0, c0, nn, val, which="a"):
            put(r0, c0, val * np.eye(nn), which)
        xs = mesh.x
        nc = mesh.nc
        xT_idx = nc - 1
        t0 = time.time()
        # interior points: local blocks (rows by assignment), D_x couplings
        for e in range(mesh.E):
            De = mesh.D[e]
            for j in range(mesh.P + 1):
                g = mesh.gidx(e, j)
                x = xs[g]
                bg = self.vals[:, g]
                fields_here = []
                if j <= mesh.P - 1 and not (g == 0):
                    fields_here.append("p")
                if j >= 1:
                    fields_here += ["m", "a", "c", "q"]
                if self.plain and g == xT_idx:
                    fields_here = [f for f in fields_here if f != "p"]
                if not fields_here:
                    continue
                C, Dco = self.local_coefs(x, bg)
                for f in fields_here:
                    pf = PARF[fi[f]]
                    r0 = g * b + off[fi[f]]
                    for jj in range(mesh.P + 1):                         # D_x delta y_f
                        if De[j, jj] != 0:
                            diag(r0, mesh.gidx(e, jj) * b + off[fi[f]], tau.n[pf], De[j, jj])
                    for gg in FIELDS:
                        h = C[f][gg]
                        if np.any(h != 0):
                            put(r0, g * b + off[fi[gg]], -tau.mult(pf, PARF[fi[gg]], h))
                    if f in ("p", "m"):
                        Mh = tau.mult(pf, pf, Dco[f])
                        put(r0, g * b + off[fi[f]], -(Mh @ tau.Dm[pf]))            # -(1/(x -+ c)) D
                        put(r0, g * b + off[fi[f]], Mh, "b")                        # row has -lam Mh: B = Mh
        # x = 0 rows
        bg0 = self.vals[:, 0]
        Cz = self.centre_coefs(bg0)
        for f in ("a", "p", "m") + (("q",) if self.noK else ()):
            pf = PARF[fi[f]]
            for gg in FIELDS:
                h = Cz[f][gg]
                if np.any(h != 0):
                    put(off[fi[f]], off[fi[gg]], tau.mult(pf, PARF[fi[gg]], h))
        if not self.noK:                                                    # K row: (p - m)_x(0) = 0 in psi's slot
            D0 = mesh.D[0]
            for jj in range(mesh.P + 1):
                if D0[0, jj] != 0:
                    diag(off[fi["q"]], mesh.gidx(0, jj) * b + off[fi["p"]], tau.n["odd"], D0[0, jj])
                    diag(off[fi["q"]], mesh.gidx(0, jj) * b + off[fi["m"]], tau.n["odd"], -D0[0, jj])
        if self.plain:
            # p's slot at x = 1: the multiplied row there; c's slot at x = 0: delta c(1) = 0
            bgh = self.vals[:, xT_idx]
            Ch = self.horizon_point_coefs(bgh)
            r0 = xT_idx * b + off[0]
            for gg in FIELDS:
                h = Ch[gg]
                if np.any(h != 0):
                    put(r0, xT_idx * b + off[fi[gg]], tau.mult("odd", PARF[fi[gg]], h))
            put(r0, xT_idx * b, tau.Dm["odd"])                                # -(delta g_p) has +(D + lam) delta p
            diag(r0, xT_idx * b, tau.n["odd"], -1.0, "b")                     # so B = -I there
            diag(off[fi["c"]], xT_idx * b + off[fi["c"]], tau.n["even"], 1.0)
        elif condensed:
            # the Chebyshev part only (class HorizonRec): the continuity rows of p (slot nc - 1) and c (slot (0, c))
            # carry +I on x_T; their horizon part is the border of the reduced system
            for f in ("p", "c"):
                r0 = (xT_idx * b + off[0]) if f == "p" else off[fi["c"]]
                diag(r0, xT_idx * b + off[fi[f]], tau.n[PARF[fi[f]]], 1.0)
        else:
            self._assemble_taylor(put, diag, xT_idx, log)
        n = self.nC if condensed else self.ntot

        def build(which):
            rr, cc, vv = lists[which]
            M = sps.coo_matrix((np.concatenate(vv), (np.concatenate(rr), np.concatenate(cc))), shape=(n, n)).tocsr()
            rr.clear(); cc.clear(); vv.clear()
            M.sum_duplicates(); M.eliminate_zeros()
            return M
        A = build("a"); B = build("b")
        log(f"assembled {n} unknowns (Chebyshev {self.nC}, horizon {self.nT}), nnz A {A.nnz}, B {B.nnz}, "
            f"{time.time() - t0:.1f} s")
        # row equilibration (eigenvalues unchanged)
        s = np.asarray(abs(A).max(axis=1).todense()).ravel()
        s[s == 0] = 1.0
        Dr = sps.diags(1 / s)
        self.A, self.B, self.rowscale = (Dr @ A).tocsc(), (Dr @ B).tocsc(), s
        return self.A, self.B

    def _assemble_taylor(self, put, diag, xT_idx, log):
        tau, b, K, uL = self.tau, self.tau.b, self.K, self.uL
        off = tau.off
        fi = {f: i for i, f in enumerate(FIELDS)}
        base = self.nC
        T = self.taylor_terms()

        def tcol(c, g):
            return base + c * b + off[fi[g]]
        for f in FIELDS:
            pf = PARF[fi[f]]
            jmax = K if f == "p" else K - 1
            for j in range(jmax + 1):
                rexp = j if f == "p" else j + 1
                r0 = base + (j if f == "p" else j + 1) * b + off[fi[f]]
                acc = {}                                                    # (c, g) -> physical coefficient array
                for (g, kind, ser) in T[f]:
                    if kind == "prod":
                        for c in range(0, j + 1):
                            acc.setdefault((c, g), 0.0)
                            acc[(c, g)] = acc[(c, g)] + ser[j - c]
                    elif kind == "deriv":
                        for c in range(1, min(j + 1 if f != "p" else j, K) + 1):
                            acc.setdefault((c, g), 0.0)
                            acc[(c, g)] = acc[(c, g)] + ser[j - c + 1] * c
                    elif kind == "D":                                       # x(w) (D + lam): sum_c X_{j-c}
                        pg = PARF[fi[g]]
                        for c in range(j + 1):
                            xv = float(self.Xs[j - c, 0])
                            if xv == 0.0:
                                continue
                            sc = uL ** (rexp - c)
                            put(r0, tcol(c, g), xv * sc * tau.Dm[pg])
                            diag(r0, tcol(c, g), tau.n[pg], -xv * sc, "b")
                for (c, g), h in acc.items():
                    h = np.broadcast_to(h, (tau.N,))
                    if np.any(h != 0):
                        put(r0, tcol(c, g), uL ** (rexp - c) * tau.mult(pf, PARF[fi[g]], np.asarray(h)))
        # c_0 = 0 (c = 1 on the horizon), continuity rows
        diag(base + off[fi["c"]], tcol(0, "c"), tau.n["even"], 1.0)
        for f in FIELDS:
            pf = PARF[fi[f]]
            r0 = (xT_idx * b + off[0]) if f == "p" else (off[fi["c"]] if f == "c" else base + off[fi[f]])
            diag(r0, xT_idx * b + off[fi[f]], tau.n[pf], 1.0)
            for c in range(K + 1):
                diag(r0, tcol(c, f), tau.n[pf], -1.0)

    # ---- the nonlinear residual (lam = 0), complex-safe: the linearization check and the background's consistency
    def bg_vector(self):
        tau, b = self.tau, self.tau.b
        Y = np.zeros(self.ntot)
        for g in range(self.mesh.nc):
            for i in range(5):
                Y[g * b + tau.off[i]: g * b + tau.off[i + 1]] = tau.spec(self.vals[i, g], PARF[i])
        if not self.plain:
            for j in range(self.K + 1):
                for i in range(5):
                    Y[self.nC + j * b + tau.off[i]: self.nC + j * b + tau.off[i + 1]] = \
                        tau.spec(self.taylor[i, j], PARF[i]) * self.uL ** j
        return Y

    def set_from_vector(self, Y):
        """the background (vals, taylor) from a vector in this layout"""
        tau, b = self.tau, self.tau.b
        Yc = Y[:self.nC].reshape(self.mesh.nc, b)
        for i in range(5):
            self.vals[i] = tau.phys(Yc[:, tau.off[i]:tau.off[i + 1]], PARF[i])
        for j in range(self.K + 1):
            G = Y[self.nC + j * b: self.nC + (j + 1) * b]
            for i in range(5):
                self.taylor[i, j] = tau.phys(G[tau.off[i]:tau.off[i + 1]], PARF[i]) / self.uL ** j

    def phase_row(self):
        """Im of harmonic 1 of psi_x at x = 0 (the shooting's phase condition, Im q_1 = 0)"""
        tau, b = self.tau, self.tau.b
        r = np.zeros(self.ntot)
        m1 = len(tau.k["odd"])
        D0 = self.mesh.D[0]
        for j in range(self.mesh.P + 1):
            r[self.mesh.gidx(0, j) * b + tau.off[4] + m1] = D0[0, j]
        return r

    def residual(self, Y):
        """rows in the assembled layout (before equilibration) of the nonlinear equations at the fields Y"""
        tau, mesh, b, n, L = self.tau, self.mesh, self.tau.b, self.n, self.L
        off = tau.off
        fi = {f: i for i, f in enumerate(FIELDS)}
        R = np.zeros(self.ntot, dtype=np.result_type(Y, float))
        Yc = Y[:self.nC].reshape(mesh.nc, b)
        co = [Yc[:, off[i]:off[i + 1]] for i in range(5)]                  # coefficients per field (nc, n_f)
        ph = [tau.phys(co[i], PARF[i]) for i in range(5)]                  # physical (nc, N)
        Dph = [tau.phys(co[i] @ tau.Dm[PARF[i]].T, PARF[i]) for i in (0, 1)]
        p, m, a, c, q = ph
        xs = mesh.x[:, None]
        with np.errstate(divide="ignore", invalid="ignore"):
            a2 = a * a
            F = (n - 1) * (a2 - 1) - 2 * L * a2 * q * q
            cx = c * F / xs
            f = {}
            f["p"] = (-Dph[0] + cx * p - c * p / xs + n * c * (p + m) / (2 * xs) - L * c * a2 * q / xs) / (xs - c)
            f["m"] = (-Dph[1] - cx * m + c * m / xs - n * c * (p + m) / (2 * xs) + L * c * a2 * q / xs) / (xs + c)
            f["a"] = a * (p * p + m * m + 2 * L * a2 * q * q + (n - 1) * (1 - a2)) / (2 * xs)
            f["c"] = cx
            f["q"] = (p + m) / (2 * xs)
        nc = mesh.nc
        for e in range(mesh.E):
            De = mesh.D[e]
            gl = [mesh.gidx(e, j) for j in range(mesh.P + 1)]
            for j in range(mesh.P + 1):
                g = gl[j]
                here = (["p"] if (j <= mesh.P - 1 and g != 0) else []) + (["m", "a", "c", "q"] if j >= 1 else [])
                for f_ in here:
                    i = fi[f_]
                    R[g * b + off[i]: g * b + off[i + 1]] = De[j] @ co[i][gl] - tau.spec(f[f_][g], PARF[i])
        # x = 0
        p0, m0, a0, c0, q0 = [v[0] for v in ph]
        a20 = a0 * a0
        F0 = (n - 1) * (a20 - 1) - 2 * L * a20 * q0 * q0
        Ga0 = p0 * p0 + m0 * m0 + 2 * L * a20 * q0 * q0 + (n - 1) * (1 - a20)
        R[off[2]:off[3]] = tau.spec(-(a0 / 2) * Ga0, "even")
        R[off[0]:off[1]] = tau.spec(-c0 * F0 * p0 + c0 * p0 - (n / 2) * c0 * (p0 + m0) + L * c0 * a20 * q0, "odd")
        R[off[1]:off[2]] = tau.spec(c0 * F0 * m0 - c0 * m0 + (n / 2) * c0 * (p0 + m0) - L * c0 * a20 * q0, "odd")
        gl0 = [mesh.gidx(0, j) for j in range(mesh.P + 1)]
        R[off[4]:off[5]] = tau.spec(-(p0 + m0) / 2, "odd") if self.noK else mesh.D[0][0] @ (co[0][gl0] - co[1][gl0])
        if self.plain:
            raise NotImplementedError("residual: --mutate=plain")
        base, K, uL = self.nC, self.K, self.uL
        G = [Y[base + j * b: base + (j + 1) * b] for j in range(K + 1)]
        E = self.taylor_nl(G)
        for f_ in FIELDS:
            i = fi[f_]
            jmax = K if f_ == "p" else K - 1
            for j in range(jmax + 1):
                slot = j if f_ == "p" else j + 1
                R[base + slot * b + off[i]: base + slot * b + off[i + 1]] = E[f_][j]
        R[base + off[3]: base + off[4]] = G[0][off[3]:off[4]] - tau.spec(np.ones(tau.N), "even")   # c(tau, 1) = 1
        for f_ in FIELDS:
            i = fi[f_]
            r0 = ((nc - 1) * b + off[0]) if f_ == "p" else (off[3] if f_ == "c" else base + off[i])
            R[r0: r0 + tau.sizes[i]] = co[i][nc - 1] - sum(G[j][off[i]:off[i + 1]] for j in range(K + 1))
        return R

    def taylor_nl(self, G):
        """the horizon element's nonlinear rows at the scaled coefficients G[j] (spectral, length b): E[f][j] in
        coefficient space, scaled as the assembled rows (u_L^j for p, u_L^(j+1) otherwise)"""
        tau, b, n, L, K, uL = self.tau, self.tau.b, self.n, self.L, self.K, self.uL
        off = tau.off
        ser = [np.array([tau.phys(G[j][off[i]:off[i + 1]], PARF[i]) / uL ** j for j in range(K + 1)]) for i in range(5)]
        Dser = [np.array([tau.phys((G[j][off[i]:off[i + 1]] @ tau.Dm["odd"].T), "odd") / uL ** j for j in range(K + 1)])
                for i in (0, 1)]
        P_, M_, A_, C_, Q_ = ser
        X = self.Xs + 0 * A_
        Qd = self.Qs + 0 * A_
        d0 = np.zeros_like(A_); d0[0] = 1.0
        A2 = cprod(A_, A_); Q2 = cprod(Q_, Q_); H = cprod(A2, Q_)
        Fs = (n - 1) * (A2 - d0) - 2 * L * cprod(A2, Q2)
        Ga = cprod(P_, P_) + cprod(M_, M_) + 2 * L * cprod(A2, Q2) + (n - 1) * (d0 - A2)
        W = cprod(X, X - C_); V = cprod(X, X + C_)
        CF = cprod(C_, Fs)
        E = {}
        E["p"] = -cprod(cprod(W, Qd), sderiv(P_)) + cprod(X, Dser[0]) - cprod(CF, P_) + cprod(C_, P_) - (n / 2) * cprod(C_, P_ + M_) \
            + L * cprod(C_, H)
        E["m"] = -cprod(cprod(V, Qd), sderiv(M_)) + cprod(X, Dser[1]) + cprod(CF, M_) - cprod(C_, M_) + (n / 2) * cprod(C_, P_ + M_) \
            - L * cprod(C_, H)
        XQ = cprod(X, Qd)
        E["a"] = -cprod(XQ, sderiv(A_)) - 0.5 * cprod(A_, Ga)
        E["c"] = -cprod(XQ, sderiv(C_)) - CF
        E["q"] = -cprod(XQ, sderiv(Q_)) - (P_ + M_) / 2
        out = {}
        for i, f_ in enumerate(FIELDS):
            e = 0 if f_ == "p" else 1
            out[f_] = np.array([tau.spec(E[f_][j], PARF[i]) * uL ** (j + e) for j in range(K + 1)])
        return out

    def taylor_newton(self, log=print, tol=1e-13, maxit=40):
        """the background's horizon series in this element's variable, from its order-0 data (self.taylor[:, 0]): Newton
        on taylor_nl, each step the order-by-order linear solve (HorizonRec at lam = 0) with the free data and c_0 fixed"""
        tau, b, K, uL = self.tau, self.tau.b, self.K, self.uL
        off = tau.off
        G = [np.concatenate([tau.spec(self.taylor[i, j], PARF[i]) * uL ** j for i in range(5)]) for j in range(K + 1)]
        hist = []
        for it in range(maxit):
            E = self.taylor_nl(G)
            rT = {f: np.zeros((K + 1, 1, tau.sizes[i])) for i, f in enumerate(FIELDS)}
            for i, f in enumerate(FIELDS):
                for j in range(K + 1 if f == "p" else K):
                    rT[f][j if f == "p" else j + 1, 0] = -E[f][j]
            nr = max(float(np.max(np.abs(rT[f]))) for f in FIELDS)
            hist.append(nr)
            log(f"   horizon series Newton {it}: max|rows| {nr:.3e}")
            if nr < tol or (it >= 3 and nr > 0.5 * hist[-2] and nr < 1e-9):
                break
            H = HorizonRec(self); H.factor(0.0)
            no, ne = tau.n["odd"], tau.n["even"]
            dX = H.solve(rT, (np.zeros((1, no)), np.zeros((1, ne)), np.zeros((1, no))), np.zeros((1, ne)))
            for j in range(K + 1):
                G[j] = G[j] + np.concatenate([dX[f][j, 0] for f in FIELDS])
            for j in range(K + 1):
                for i in range(5):
                    self.taylor[i, j] = tau.phys(G[j][off[i]:off[i + 1]], PARF[i]) / uL ** j
        return hist

    # ---- vectors
    def translation_vector(self):
        """v = d/dtau of the background (lam = 0 mode), in this layout"""
        tau, b = self.tau, self.tau.b
        v = np.zeros(self.ntot)
        for g in range(self.mesh.nc):
            for i, f in enumerate(FIELDS):
                cf = tau.spec(self.vals[i, g], PARF[i]) @ tau.Dm[PARF[i]].T
                v[g * b + tau.off[i]: g * b + tau.off[i + 1]] = cf
        if not self.plain:
            for j in range(self.K + 1):
                for i, f in enumerate(FIELDS):
                    cf = tau.spec(self.taylor[i, j], PARF[i]) @ tau.Dm[PARF[i]].T * self.uL ** j
                    v[self.nC + j * b + tau.off[i]: self.nC + j * b + tau.off[i + 1]] = cf
        return v

    def harmonic_spectrum(self, v):
        """norm over the Chebyshev points of each harmonic k of each field: (5, kc + 1)"""
        tau, b = self.tau, self.tau.b
        V = np.asarray(v[:self.nC]).reshape(self.mesh.nc, b)
        out = np.zeros((5, tau.kc + 1))
        for i in range(5):
            blk = V[:, tau.off[i]:tau.off[i + 1]]
            ks = tau.k[PARF[i]]
            mk = len(ks)
            if PARF[i] == "even":
                out[i, 0] = np.linalg.norm(blk[:, 0]); blk = blk[:, 1:]
            for t, k in enumerate(ks):
                out[i, k] = np.sqrt(np.linalg.norm(blk[:, t]) ** 2 + np.linalg.norm(blk[:, mk + t]) ** 2)
        return out


# ------------------------------------------------------------------ the horizon element, condensed (k_c 127)
class HorizonRec:
    """The horizon element's rows applied matrix-free and solved order by order (no stored blocks): the same rows as
    Coll._assemble_taylor, with products formed pointwise in tau. Rows: p at orders j = 0 .. K (slot (j, p)), m, a, c,
    psi at j = 0 .. K-1 (slot (j + 1, f)), c_0 = r (slot (0, c)). Free data: the order-0 m, a, psi (slots (0, m),
    (0, a), (0, psi) carry the continuity rows). Arrays X[f]: (K + 1, ncol, n_f), scaled coefficients."""

    def __init__(self, C):
        self.C, self.tau, self.K, self.uL = C, C.tau, C.K, C.uL
        T = C.taylor_terms()
        sc = self.uL ** np.arange(self.K + 1)
        self.terms = {f: [(g, kind, ser * sc[:, None]) for (g, kind, ser) in T[f]] for f in FIELDS}
        self.xt = (C.Xs[:, 0] * sc)                                           # scaled x(w) for the D terms
        self.e = {f: (0 if f == "p" else 1) for f in FIELDS}               # rexp - j
        self.fi = {f: i for i, f in enumerate(FIELDS)}
        self.s0 = {}
        for f in ("m", "a", "c", "q"):
            ser = [t for t in self.terms[f] if t[1] == "deriv" and t[0] == f][0][2]
            assert np.ptp(ser[0]) < 1e-12, "the leading derivative coefficient must be constant in tau"
            self.s0[f] = float(ser[0][0])
        self.Kp = None

    def _phys(self, f, X):
        return self.tau.phys(X, PARF[self.fi[f]])

    def row(self, f, j, X, PH, lam):
        """row (f, j) at the coefficients X (physical PH), (ncol, n_f)"""
        tau, uL, e, K = self.tau, self.uL, self.e[f], self.K
        acc = 0.0
        out = 0.0
        for (g, kind, s) in self.terms[f]:
            if kind == "prod":
                acc = acc + uL ** e * np.einsum("cN,cbN->bN", s[j::-1], PH[g][:j + 1])
            elif kind == "deriv":
                cmax = j if f == "p" else min(j + 1, K)
                if cmax >= 1:
                    cs = np.arange(1, cmax + 1)
                    acc = acc + uL ** (e - 1) * np.einsum("cN,c,cbN->bN", s[j + 1 - cs], cs.astype(float), PH[g][1:cmax + 1])
            elif kind == "D":
                pg = PARF[self.fi[g]]
                Dl = tau.Dm[pg].T
                v = uL ** e * np.einsum("c,cbn->bn", self.xt[j::-1], X[g][:j + 1])
                out = out + v @ Dl + lam * v
        return tau.spec(acc, PARF[self.fi[f]]) + out if not np.isscalar(acc) else out

    def zeros(self, ncol, dtype):
        X = {f: np.zeros((self.K + 1, ncol, self.tau.n[PARF[self.fi[f]]]), dtype) for f in FIELDS}
        PH = {f: np.zeros((self.K + 1, ncol, self.tau.N), dtype) for f in FIELDS}
        return X, PH

    def _setc(self, X, PH, f, j, v):
        X[f][j] = v
        PH[f][j] = self._phys(f, v)

    def factor(self, lam):
        """the p operators K_j (row (p, j) on column (p, j)) at lam"""
        n = self.tau.n["odd"]
        dt = np.result_type(lam, float)
        self.Kp, self.lam = [], lam
        import scipy.linalg as sla
        for j in range(self.K + 1):
            X, PH = self.zeros(n, dt)
            self._setc(X, PH, "p", j, np.eye(n, dtype=dt))
            Kj = self.row("p", j, X, PH, lam).T
            self.Kp.append(sla.lu_factor(Kj))

    def solve(self, rT, h, rbc):
        """the coefficients from the rows' right sides rT[f] ((K + 1, ncol, n_f); for f != p index j + 1 holds row j),
        the free data h = (m_0, a_0, psi_0) ((ncol, n) each) and c_0 = rbc"""
        import scipy.linalg as sla
        lam = self.lam
        ncol = h[0].shape[0]
        dt = np.result_type(lam, h[0], rT["p"], float)
        X, PH = self.zeros(ncol, dt)
        self._setc(X, PH, "m", 0, h[0]); self._setc(X, PH, "a", 0, h[1]); self._setc(X, PH, "q", 0, h[2])
        self._setc(X, PH, "c", 0, rbc)
        for j in range(self.K + 1):
            rest = self.row("p", j, X, PH, lam)
            self._setc(X, PH, "p", j, sla.lu_solve(self.Kp[j], (rT["p"][j] - rest).T).T)
            if j == self.K:
                break
            for f in ("c", "a", "m", "q"):
                rest = self.row(f, j, X, PH, lam)
                self._setc(X, PH, f, j + 1, (rT[f][j + 1] - rest) / (self.s0[f] * (j + 1)))
        return X

    def apply(self, X, lam):
        """all rows (as rT) at X"""
        PH = {f: self._phys(f, X[f]) for f in FIELDS}
        R = {f: np.zeros_like(X[f]) for f in FIELDS}
        for j in range(self.K + 1):
            R["p"][j] = self.row("p", j, X, PH, lam)
            if j < self.K:
                for f in ("c", "a", "m", "q"):
                    R[f][j + 1] = self.row(f, j, X, PH, lam)
        return R


class Condensed:
    """A - sigma B with the horizon element eliminated: the Chebyshev part (sparse) bordered by E Y, E the sum over
    orders at u_L and Y the horizon coefficients of unit free data. Vectors are full (Chebyshev + horizon)."""

    def __init__(self, C, sigma, log=print, factor=True):
        self.C, self.sigma = C, sigma
        tau, b, K = C.tau, C.tau.b, C.K
        t0 = time.time()
        Ac, Bc = C.assemble(log=log, condensed=True)
        self.rs = C.rowscale                                                  # Chebyshev row scale
        self.Ac, self.Bc = Ac, Bc
        self.H = HorizonRec(C)
        self.H.factor(sigma)
        no, ne = tau.n["odd"], tau.n["even"]
        nh = 2 * no + ne
        self.nh = nh
        dt = np.result_type(sigma, float)
        I = np.eye(nh, dtype=dt)
        h = (I[:, :no], I[:, no:no + ne], I[:, no + ne:])
        zr = {f: np.zeros((K + 1, nh, tau.n[PARF[i]]), dt) for i, f in enumerate(FIELDS)}
        self.Y = self.H.solve(zr, h, np.zeros((nh, ne), dt))                    # (K + 1, nh, n_f) per field
        EY = {f: self.Y[f].sum(0) for f in FIELDS}                            # (nh, n_f)
        # reduced matrix: Chebyshev rows (scaled) + 3 continuity rows (m, a, psi); columns x_C, h
        nc = C.mesh.nc
        off = tau.off
        rows_b, extra = [], []
        Bd = np.zeros((C.nC, nh), dt)
        for f in ("p", "c"):
            i = FIELDS.index(f)
            r0 = ((nc - 1) * b + off[0]) if f == "p" else off[3]
            Bd[r0:r0 + tau.sizes[i]] = -EY[f].T
        Bd = Bd / self.rs[:, None]
        Mcc = (Ac - sigma * Bc)
        bot = []
        for f in ("m", "a", "q"):
            i = FIELDS.index(f)
            sel = sps.csr_matrix((np.ones(tau.sizes[i]), (np.arange(tau.sizes[i]),
                                  (nc - 1) * b + off[i] + np.arange(tau.sizes[i]))), shape=(tau.sizes[i], C.nC))
            bot.append((sel, -EY[f].T))
        S_bot = sps.vstack([s_ for s_, _ in bot])
        D_bot = np.vstack([d_ for _, d_ in bot])
        M = sps.bmat([[Mcc, sps.csr_matrix(Bd)], [S_bot, sps.csr_matrix(D_bot)]]).tocsc()
        sr = np.asarray(abs(M).max(axis=1).todense()).ravel(); sr[sr == 0] = 1
        self.sr2 = sr
        self.M = (sps.diags(1 / sr) @ M).tocsc()                             # the row-scaled reduced matrix
        self.lu = spl.splu(self.M, permc_spec="COLAMD") if factor else None
        log(f"condensed: reduced n {M.shape[0]} (Chebyshev {C.nC}, border {nh}), nnz(L + U) "
            f"{(self.lu.L.nnz + self.lu.U.nnz) if self.lu is not None else 0}, horizon map Y {sum(v.nbytes for v in self.Y.values()) / 2**30:.2f} GB, "
            f"{time.time() - t0:.1f} s")

    def split(self, v):
        C, tau, b, K = self.C, self.C.tau, self.C.tau.b, self.C.K
        vC = v[:C.nC]
        T = v[C.nC:].reshape(K + 1, b)
        X = {f: T[:, None, tau.off[i]:tau.off[i + 1]].copy() for i, f in enumerate(FIELDS)}
        return vC, X

    def join(self, vC, X):
        C, b, K = self.C, self.C.tau.b, self.C.K
        T = np.concatenate([X[f][:, 0, :] for f in FIELDS], axis=1)
        return np.concatenate([vC, T.ravel()])

    def Bv(self, v):
        """B v in the full row layout: Chebyshev rows (unscaled) and the horizon rows' lam part"""
        C, uL = self.C, self.C.uL
        vC, X = self.split(v)
        wC = (sps.diags(self.rs) @ self.Bc) @ vC
        W = {f: np.zeros_like(X[f]) for f in FIELDS}
        xt = self.H.xt
        for j in range(C.K + 1):                                            # row (p, j): -sum_c xt_{j-c} x_c
            W["p"][j] = -np.einsum("c,cbn->bn", xt[j::-1], X["p"][:j + 1])
        for j in range(C.K):                                                # row (m, j), slot j + 1
            W["m"][j + 1] = -uL * np.einsum("c,cbn->bn", xt[j::-1], X["m"][:j + 1])
        return wC, W

    def reduce(self, wC, W):
        """the reduced right side (row-scaled as self.M) of (A - sigma B) x = (wC, W), and the horizon's particular
        solution Xp: W in the horizon slot layout (rows), continuity rows of m, a, psi in W[f][0], c_0's row in W[c][0]"""
        C, tau, nc, b = self.C, self.C.tau, self.C.mesh.nc, self.C.tau.b
        off = tau.off
        dt = np.result_type(wC, W["p"], self.sigma)
        rT = {f: W[f] for f in FIELDS}
        no, ne = tau.n["odd"], tau.n["even"]
        z = lambda n_: np.zeros((1, n_), dt)
        Xp = self.H.solve(rT, (z(no), z(ne), z(no)), W["c"][0])
        EXp = {f: Xp[f].sum(0)[0] for f in FIELDS}
        rhsC = wC.astype(dt).copy()
        for f in ("p", "c"):
            i = FIELDS.index(f)
            r0 = ((nc - 1) * b + off[0]) if f == "p" else off[3]
            rhsC[r0:r0 + tau.sizes[i]] += EXp[f]
        rhsC = rhsC / self.rs
        rb = np.concatenate([W[f][0][0] + EXp[f] for f in ("m", "a", "q")])
        return np.concatenate([rhsC, rb]) / self.sr2, Xp

    def recover(self, sol, Xp):
        xC, h = sol[:self.C.nC], sol[self.C.nC:self.C.nC + self.nh]
        X = {f: Xp[f] + np.einsum("jhn,h->jn", self.Y[f], h)[:, None, :] for f in FIELDS}
        return xC, X

    def solve(self, wC, W):
        """(A - sigma B) x = (wC, W)"""
        rhs, Xp = self.reduce(wC, W)
        return self.recover(self.lu.solve(rhs), Xp)

    def rows(self, R):
        """a full row vector (Coll.residual's layout) split as (wC, W) for reduce"""
        C, tau, b, K = self.C, self.C.tau, self.C.tau.b, self.C.K
        T = np.asarray(R[C.nC:]).reshape(K + 1, b)
        return np.asarray(R[:C.nC]), {f: T[:, None, tau.off[i]:tau.off[i + 1]].copy() for i, f in enumerate(FIELDS)}

    def op(self, v):
        wC, W = self.Bv(v)
        xC, X = self.solve(wC, W)
        return self.join(xC, X)

    def residual(self, v, lam):
        """(A - lam B) v in the full row layout, its norm against |A| v-scale"""
        C, tau, nc, b = self.C, self.C.tau, self.C.mesh.nc, self.C.tau.b
        off = tau.off
        vC, X = self.split(v)
        Aun = sps.diags(self.rs) @ self.Ac
        Bun = sps.diags(self.rs) @ self.Bc
        rC = Aun @ vC - lam * (Bun @ vC)
        EX = {f: X[f].sum(0)[0] for f in FIELDS}
        for f in ("p", "c"):
            i = FIELDS.index(f)
            r0 = ((nc - 1) * b + off[0]) if f == "p" else off[3]
            rC[r0:r0 + tau.sizes[i]] -= EX[f]
        R = self.H.apply(X, lam)
        rcont = [vC[(nc - 1) * b + off[FIELDS.index(f)]:(nc - 1) * b + off[FIELDS.index(f) + 1]] - EX[f]
                 for f in ("m", "a", "q")]
        rbc = X["c"][0][0]
        parts = [rC / self.rs] + [R[f][1:].ravel() for f in ("m", "a", "c", "q")] + [R["p"].ravel()] + rcont + [rbc]
        return np.concatenate([np.ravel(p_) for p_ in parts])


def cond_condensed(C, lam, v, log=print, h=1e-20):
    """condition of a real eigenvalue lam of the reduced problem M(lam) u = 0 (the bordered Chebyshev system with the
    horizon element eliminated): |u| |z| / |z^T M'(lam) u|, z the left null vector (transposed SuperLU solves at lam),
    M' by a complex step in lam through the horizon recursion. Not the full pencil's condition (the horizon unknowns
    are eliminated); cond_check compares the two at k_c 31."""
    lam = float(np.real(lam))
    Cd = Condensed(C, lam, log=lambda s_: None)
    tau, nc, b = C.tau, C.mesh.nc, C.tau.b
    vC, X = Cd.split(np.real(v) if np.max(np.abs(np.imag(v))) < 1e-8 * np.max(np.abs(v)) else v)
    u = np.concatenate([vC, X["m"][0][0], X["a"][0][0], X["q"][0][0]])
    z = np.random.default_rng(2).standard_normal(len(u))
    for _ in range(3):
        z = Cd.lu.solve(z, trans="T"); z /= np.linalg.norm(z)
    # M' u: Chebyshev rows -Bc vC (scaled rows), border rows -dEY/dlam h
    Hc = HorizonRec(C); Hc.factor(lam + 1j * h)
    no, ne = tau.n["odd"], tau.n["even"]
    nh = 2 * no + ne
    I = np.eye(nh, dtype=complex)
    zr = {f: np.zeros((C.K + 1, nh, tau.n[PARF[i]]), complex) for i, f in enumerate(FIELDS)}
    Yc = Hc.solve(zr, (I[:, :no], I[:, no:no + ne], I[:, no + ne:]), np.zeros((nh, ne), complex))
    dEY = {f: Yc[f].sum(0).imag / h for f in FIELDS}
    hv = u[C.nC:]
    top = -(Cd.Bc @ vC)
    off = tau.off
    for f in ("p", "c"):
        i = FIELDS.index(f)
        r0 = ((nc - 1) * b + off[0]) if f == "p" else off[3]
        top[r0:r0 + tau.sizes[i]] += -(dEY[f].T @ hv) / Cd.rs[r0:r0 + tau.sizes[i]]
    bot = np.concatenate([-(dEY[f].T @ hv) for f in ("m", "a", "q")])
    Mpu = np.concatenate([top, bot]) / Cd.sr2
    den = abs(z @ Mpu)
    kap = float(np.linalg.norm(u) * np.linalg.norm(z) / den) if den > 0 else np.inf
    log(f"condition (reduced problem) at lam {lam:.12f}: {kap:.2e}")
    return kap


def eig_condensed(C, sigma, nev=6, tol=1e-13, log=print):
    t0 = time.time()
    Cd = Condensed(C, sigma, log=log)
    n = C.ntot
    op = spl.LinearOperator((n, n), matvec=Cd.op, dtype=float)
    mu, V = spl.eigs(op, k=nev, which="LM", tol=tol, maxiter=5000)
    lam = sigma + 1 / mu
    order = np.argsort(np.abs(lam - sigma))
    import resource
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (2 ** 30 if sys.platform == "darwin" else 2 ** 20)
    log(f"Arnoldi (condensed): {nev} eigenvalues, {time.time() - t0:.1f} s; peak RSS so far {rss:.2f} GB")
    out = []
    nA = spl.norm(sps.diags(Cd.rs) @ Cd.Ac, 1)
    for i in order:
        v = V[:, i]
        r = Cd.residual(v, lam[i])
        out.append(dict(lam=complex(lam[i]), res=float(np.linalg.norm(r) / (nA * np.linalg.norm(v))), cond=None, v=v))
    return out, Cd


# ------------------------------------------------------------------ eigen-solve
def eig_near(A, B, sigma, nev=12, tol=1e-13, log=print, left=True, v0=None):
    t0 = time.time()
    Ms = (A - sigma * B).tocsc()
    lu = spl.splu(Ms, permc_spec="COLAMD")
    log(f"LU of A - {sigma} B: n {A.shape[0]}, nnz(L + U) {lu.L.nnz + lu.U.nnz}, {time.time() - t0:.1f} s")
    op = spl.LinearOperator(A.shape, matvec=lambda x: lu.solve(B @ x), dtype=float)
    t0 = time.time()
    mu, V = spl.eigs(op, k=nev, which="LM", tol=tol, v0=v0, maxiter=5000)
    lam = sigma + 1 / mu
    del op, lu, Ms                                                          # free the shift LU before the left solves
    lu = None
    order = np.argsort(np.abs(lam - sigma))
    lam, V = lam[order], V[:, order]
    import resource
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (2 ** 30 if sys.platform == "darwin" else 2 ** 20)
    log(f"Arnoldi: {nev} eigenvalues, {time.time() - t0:.1f} s; peak RSS so far {rss:.2f} GB")
    out = []
    nA = spl.norm(A, 1)
    for i in range(len(lam)):
        v = V[:, i]
        r = A @ v - lam[i] * (B @ v)
        res = float(np.linalg.norm(r) / (nA * np.linalg.norm(v)))
        cond = None
        if left not in (None, False, "0") and (left == "all" or i == 0):
            real = abs(lam[i].imag) == 0.0
            Mt = (A - lam[i].real * B) if real else (A - lam[i] * B).astype(complex)
            luT = spl.splu(Mt.T.tocsc(), permc_spec="COLAMD")
            w = np.random.default_rng(1).standard_normal(A.shape[0]).astype(float if real else complex)
            for _ in range(3):
                w = luT.solve(w); w /= np.linalg.norm(w)
            den = abs(w.conj() @ (B @ v))
            cond = float(np.linalg.norm(w) * np.linalg.norm(v) / den) if den > 0 else np.inf
        out.append(dict(lam=complex(lam[i]), res=res, cond=cond, v=v))
    return out, lu


# ------------------------------------------------------------------ commands
def opts(argv):
    return dict(a[2:].split("=", 1) for a in argv if a.startswith("--") and "=" in a)


def planted(argv):
    o = opts(argv)
    n = float(o.get("n", 14.3)); kc = int(o.get("kc", 7)); Delta = float(o.get("Delta", 1.0))
    # u_L = 0.6 (the flat series converges to u = 1): the strength u_L^(Re mu), Re mu = n/2 - 1 + 5.5 at the box's
    # left edge, is 2e-5 (n 14.3) and 7e-7 (n 21.3); u_L 0.3 leaves the j = 4 values 1.7e-6 off at n 14.3
    E, P, uL, K = int(o.get("E", 8)), int(o.get("P", 12)), float(o.get("uL", 0.6)), int(o.get("K", 120))
    N = int(4 * np.ceil((3 * kc + 2) / 4))
    tau = Tau(kc, N, Delta)
    xT = 1.0 if MUTATE == "plain" else 1 - uL
    mesh = Mesh(np.linspace(0, xT, E + 1), P)
    vals, taylor = bg_flat(mesh.x, K, N)
    zm = float(o["zmap"]) if "zmap" in o else None
    S = Coll(tau, n, 1, mesh, vals, taylor, uL, K, plain=MUTATE == "plain", noK=MUTATE == "noK", zmap=zm)
    A, B = S.assemble()
    om = tau.om
    sigma = -2.7
    res, _ = eig_near(A, B, sigma, nev=int(o.get("nev", 40)), left=False)
    lam = np.array([r["lam"] for r in res])
    planted_ = np.array([-(1 + j) + s * 1j * om for j in range(5) for s in (1, -1)])
    inbox = lambda z: (-5.5 < z.real < 0.5) and abs(z.imag) < 1.5 * om
    found = [z for z in lam if inbox(z)]
    errs = [float(np.min(np.abs(lam - p))) for p in planted_]
    extra = [z for z in found if np.min(np.abs(planted_ - z)) > 1e-6]
    print(f"planted n {n} k_c {kc} omega {om:.4f} mutate {MUTATE or 'none'}: E {E} P {P} uL {uL} K {K} zmap {zm}")
    for p, e in zip(planted_, errs):
        print(f"  planted {p.real:+.1f}{p.imag:+.4f}i: nearest computed at {e:.2e}")
    print(f"  in the box: {len(found)} computed, {len(extra)} not planted {np.round(extra, 6)}")
    # regularity of the pencil: the same assembly at k_c 1, dense SVD of A - lam B at three non-eigenvalues. A
    # singular pencil (a common null vector of A and B, e.g. the K-mode under --mutate=noK) can leave the shift-invert
    # eigenvalues right, so the eigenvalue bar alone does not see it (n 14.3, noK: max error 2e-12).
    tau1 = Tau(1, 8, Delta)
    S1 = Coll(tau1, n, 1, mesh, *bg_flat(mesh.x, K, 8), uL, K, plain=MUTATE == "plain", noK=MUTATE == "noK", zmap=zm)
    A1, B1 = S1.assemble(log=lambda s_: None)
    A1, B1 = A1.toarray(), B1.toarray()
    reg = []
    for z in (-2.5 + 1j, 0.7 - 3j, 1.9 + 6.28j):
        sv = np.linalg.svd(A1 - z * B1, compute_uv=False)
        reg.append(float(sv[-1] / sv[0]))
    print(f"  regularity: sigma_min / sigma_max of A - lam B (k_c 1) at -2.5+1i, 0.7-3i, 1.9+6.28i: "
          + " ".join(f"{v:.1e}" for v in reg))
    ok = max(errs) <= 1e-8 and not extra and min(reg) >= 1e-10
    print(f"planted: {'PASS' if ok else 'FAIL'} (max error {max(errs):.2e}, extra {len(extra)}, "
          f"min regularity {min(reg):.1e})")
    sys.exit(0 if ok else 1)


def build_from_state(rec, st, D, o, log=print):
    S, z, info = load_state(rec, st, D)
    log(f"state {os.path.basename(st)}: |F| {info['F']:.4e} (saved {info['Fref']:.4e}), {info['steps']} steps, "
        f"{'the saved system' if info['same'] else 'NOT the saved system'}")
    E, P = int(o.get("E", 16)), int(o.get("P", 12))
    uL, K = float(o.get("uL", 0.1)), int(o.get("K", 40))
    plain = MUTATE == "plain"
    xT = 1.0 if plain else 1 - uL
    f = S.fields(z)
    xs_c = np.array([0.0] + list(S.nodes) + [1.0])
    cm = np.array([f["c0"].mean()] + [s_[3].mean() for s_ in f["states"]] + [1.0])
    if "refine0" in o:                                                      # a fraction F of the elements on [0, X0]
        X0, Fr = (float(v) for v in o["refine0"].split(":"))
        E0 = max(1, min(E - 1, int(round(E * Fr))))
        xf = np.linspace(X0, xT, 4001)
        cf = np.interp(xf, xs_c, cm)
        ph = np.concatenate([[0], np.cumsum(np.diff(xf) * 0.5 * (1 / (xf[1:] + cf[1:]) + 1 / (xf[:-1] + cf[:-1])))])
        b2 = np.interp(np.linspace(0, ph[-1], E - E0 + 1), ph, xf)       # equal phase on [X0, xT]
        br = np.concatenate([phase_breaks(xs_c, cm, X0, E0), b2[1:]])
        br[-1] = xT
        mesh = Mesh(br, P)
    else:
        mesh = Mesh(phase_breaks(xs_c, cm, xT, E), P)
    t0 = time.time()
    with np.errstate(all="ignore"):
        vals, taylor, binfo = bg_from_state(S, z, mesh.x, K, refine=int(o.get("refine", 4)))
    log(f"background at {mesh.nc} points, horizon series to order {K}: {time.time() - t0:.1f} s; node mismatch of the "
        f"refined steps: max {max(binfo['node_mismatch']):.2e}")
    tau = Tau(S.kc, S.N, f["Delta"])
    # band-limit the background to its parity's harmonics k <= k_c: DSSEll's horizon series forms its products
    # without truncation, and the operator is Galerkin in the background too
    for i in range(5):
        vals[i] = tau.phys(tau.spec(vals[i], PARF[i]), PARF[i])
        taylor[i] = tau.phys(tau.spec(taylor[i], PARF[i]), PARF[i])
    taylor[3, 0] = 1.0                                                      # c(tau, 1) = 1 exactly (W_0 = 0)
    zm = float(o["zmap"]) if "zmap" in o else None
    if zm or o.get("hnewton", "0") == "1":                                  # the horizon series by this code's Newton
        taylor[:, 1:] = 0.0
    C = Coll(tau, D - 2, 1, mesh, vals, taylor, uL, K, plain=plain, noK=MUTATE == "noK", zmap=zm)
    if zm or o.get("hnewton", "0") == "1":
        hist = C.taylor_newton(log=log)
        binfo["hnewton"] = hist
        ser = np.array([sum(C.taylor[i, j] * C.uL ** j for j in range(K + 1)) for i in range(5)])
        binfo["hseries_vs_rk"] = float(np.max(np.abs(ser - vals[:, -1])))
        log(f"horizon series (Newton, {'zeta' if zm else 'u'}) at x_T against the RK background there: "
            f"{binfo['hseries_vs_rk']:.2e}")
    return C, S, z, info, binfo


def row_labels(C):
    lab = []
    for g in range(C.mesh.nc):
        for i, f in enumerate(FIELDS):
            lab += [("x=0 " if g == 0 else ("x_T " if g == C.mesh.nc - 1 else "cheb ")) + f] * C.tau.sizes[i]
    for j in range(C.K + 1 if not C.plain else 0):
        for i, f in enumerate(FIELDS):
            lab += [("hor0 " if j == 0 else "hor ") + f] * C.tau.sizes[i]
    return np.array(lab)


def checkcmd(argv):
    args = [a for a in argv if not a.startswith("--")]
    o = opts(argv)
    rec, st, D = args[0], args[1], float(args[2])
    C, S, z, info, binfo = build_from_state(rec, st, D, o)
    A, B = C.assemble()
    A0 = (sps.diags(C.rowscale) @ A).tocsr()                              # unequilibrated
    Y = C.bg_vector()
    R0 = C.residual(Y)
    lab = row_labels(C)
    rng = np.random.default_rng(3)
    v = rng.standard_normal(C.ntot)
    h = 1e-20
    Jv = C.residual(Y + 1j * h * v).imag / h
    Av = A0 @ v
    worst = 0.0
    print("row family     rows   |R(bg)|max   |Jv - Av|/max|Av| (complex step against the assembled A)")
    for L_ in sorted(set(lab)):
        sel = lab == L_
        den = max(np.max(np.abs(Av[sel])), 1e-300)
        d = float(np.max(np.abs(Jv[sel] - Av[sel])) / den)
        worst = max(worst, d)
        print(f"  {L_:10s} {sel.sum():6d}   {np.max(np.abs(R0[sel])):.2e}    {d:.2e}")
    vt = C.translation_vector()
    rt = np.linalg.norm(A @ vt) / (spl.norm(A, 1) * np.linalg.norm(vt))
    print(f"translation mode (lam = 0): relative residual {rt:.2e}")
    ok = worst <= 1e-8
    print(f"check: {'PASS' if ok else 'FAIL'} (worst relative linearization difference {worst:.2e}, bar 1e-8)")
    sys.exit(0 if ok else 1)


def newton_bg(C, log=print, tol=1e-12, maxit=12):
    """Newton for this discretization's own background: unknowns (Y, Delta), the residual of Coll.residual and the
    phase row; the Jacobian in Y is the assembled operator at lam = 0, in Delta a complex step of the residual."""
    Y = C.bg_vector()
    ph = C.phase_row()
    hist = []
    for it in range(maxit + 1):
        R = C.residual(Y)
        rp = float(ph @ Y)
        nR = float(np.max(np.abs(R)))
        hist.append(dict(it=it, R=nR, phase=rp, Delta=C.tau.Delta))
        log(f"   newton {it}: max|R| {nR:.3e}, phase {rp:.1e}, Delta {C.tau.Delta:.13f}")
        if nR < tol:
            break
        if it >= 2 and nR < 1e-10 and nR > 0.5 * hist[-2]["R"]:            # stalled at the rounding floor
            log(f"   newton: stalled at {nR:.2e}, stop")
            break
        if it == maxit:
            break
        C.set_from_vector(Y)
        A, _ = C.assemble(log=lambda s_: None)
        A0 = (sps.diags(C.rowscale) @ A).tocsr()
        om, h = C.tau.om, 1e-20
        C.tau.set_omega(om * (1 + 1j * h))
        dRdom = C.residual(Y.astype(complex)).imag / (h * om)
        C.tau.set_omega(float(om))
        dRdD = dRdom * (-om / C.tau.Delta)                                   # d omega / d Delta = -omega / Delta
        J = sps.bmat([[A0, sps.csr_matrix(dRdD[:, None])], [sps.csr_matrix(ph[None, :]), None]]).tocsc()
        s_ = np.asarray(abs(J).max(axis=1).todense()).ravel(); s_[s_ == 0] = 1
        dz = spl.splu((sps.diags(1 / s_) @ J).tocsc()).solve(-np.concatenate([R, [rp]]) / s_)
        Y = Y + dz[:-1]
        D_new = C.tau.Delta + dz[-1]
        C.tau.set_omega(2 * np.pi / D_new); C.tau.Delta = D_new
    C.set_from_vector(Y)
    return Y, hist


def newton_bg_condensed(C, log=print, tol=1e-12, maxit=12):
    """newton_bg with the horizon element eliminated (class Condensed at sigma 0): the reduced matrix bordered by the
    reduced dR/dDelta and the phase row; the horizon coefficients recovered from the recursion"""
    Y = C.bg_vector()
    ph = C.phase_row()
    hist = []
    for it in range(maxit + 1):
        R = C.residual(Y)
        rp = float(ph @ Y)
        nR = float(np.max(np.abs(R)))
        hist.append(dict(it=it, R=nR, phase=rp, Delta=C.tau.Delta))
        log(f"   newton (condensed) {it}: max|R| {nR:.3e}, phase {rp:.1e}, Delta {C.tau.Delta:.13f}")
        if nR < tol or it == maxit:
            break
        if it >= 2 and nR < 1e-10 and nR > 0.5 * hist[-2]["R"]:
            log(f"   newton: stalled at {nR:.2e}, stop")
            break
        C.set_from_vector(Y)
        Cd = Condensed(C, 0.0, log=lambda s_: None, factor=False)
        om, h = C.tau.om, 1e-20
        C.tau.set_omega(om * (1 + 1j * h))
        dR = C.residual(Y.astype(complex)).imag / (h * om) * (-om / C.tau.Delta)
        C.tau.set_omega(float(om))
        rhs, Xp = Cd.reduce(*Cd.rows(-R))
        col, Xd = Cd.reduce(*Cd.rows(dR))
        n = Cd.M.shape[0]
        phr = np.zeros(n); phr[:C.nC] = ph[:C.nC]
        Mb = sps.bmat([[Cd.M, sps.csr_matrix(col[:, None])], [sps.csr_matrix(phr[None, :]), None]]).tocsc()
        sol = spl.splu(Mb, permc_spec="COLAMD").solve(np.concatenate([rhs, [-rp]]))
        dD = sol[-1]
        xC, X = Cd.recover(sol[:-1], {f: Xp[f] - dD * Xd[f] for f in FIELDS})
        Y = Y + Cd.join(xC, X)
        D_new = C.tau.Delta + dD
        C.tau.set_omega(2 * np.pi / D_new); C.tau.Delta = D_new
        del Cd, Mb
    C.set_from_vector(Y)
    return Y, hist


def resolvecmd(argv):
    args = [a for a in argv if not a.startswith("--")]
    o = opts(argv)
    rec, st, D, sigma = args[0], args[1], float(args[2]), float(args[3])
    C, S, z, info, binfo = build_from_state(rec, st, D, o)
    D0 = C.tau.Delta
    Y, hist = (newton_bg_condensed(C) if o.get("condensed", "0") == "1" else newton_bg(C))
    print(f"re-solved background: max|R| {hist[-1]['R']:.3e}, Delta {C.tau.Delta:.13f} (state {D0:.13f}, "
          f"difference {C.tau.Delta - D0:+.3e})")
    if o.get("save"):
        np.save(o["save"], np.concatenate([Y, [C.tau.Delta]]))
    o2 = dict(o); o2.setdefault("tag", "resolved")
    if o.get("condensed", "0") == "1":
        res, Cd = eig_condensed(C, sigma, nev=int(o.get("nev", 6)))
        Cd.lu = None
        if o.get("left", "1") != "0" and abs(res[0]["lam"].imag) == 0:
            res[0]["cond"] = cond_condensed(C, res[0]["lam"].real, res[0]["v"])
        vt = C.translation_vector()
        rt = float(np.linalg.norm(Cd.residual(vt, 0.0)) / (spl.norm(sps.diags(Cd.rs) @ Cd.Ac, 1) * np.linalg.norm(vt)))
        print(f"translation mode (lam = 0): relative residual {rt:.2e}")
        report(C, res, o2, D, st, info, binfo, rt, extra=dict(sigma=sigma, resolved=True, newton=hist, Delta_state=D0,
                                                              condensed=True))
        return
    A, B = C.assemble()
    vt = C.translation_vector()
    rt = np.linalg.norm(A @ vt) / (spl.norm(A, 1) * np.linalg.norm(vt))
    print(f"translation mode (lam = 0): relative residual {rt:.2e}")
    res, lu = eig_near(A, B, sigma, nev=int(o.get("nev", 6)), left=o.get("left", "1"))
    report(C, res, o2, D, st, info, binfo, rt, extra=dict(sigma=sigma, resolved=True, newton=hist, Delta_state=D0))


def report(C, res, o, D, st, info, binfo, rt, extra=None):
    out = o.get("out")
    if out and res:                                                         # the eigenvector nearest sigma, with its mesh
        np.savez(os.path.splitext(out)[0] + f"_{o.get('tag', 'run')}_vec.npz", v=res[0]["v"], lam=res[0]["lam"],
                 x=C.mesh.x, sizes=np.array(C.tau.sizes), kc=C.tau.kc, nC=C.nC, K=C.K)
    for r in res:
        hs = C.harmonic_spectrum(np.abs(r["v"]))
        tot = np.sqrt((hs ** 2).sum(0))
        kpk = int(np.argmax(tot[1:]) + 1)
        cs = "-" if r["cond"] is None else f"{r['cond']:.1e}"
        print(f"  lam {r['lam'].real:+.12f} {r['lam'].imag:+.12f}i  res {r['res']:.1e}  cond {cs}  "
              f"harmonics: |v_k| at k = 1, 5, 11, kc: {tot[1]:.1e} {tot[min(5, C.tau.kc)]:.1e} {tot[min(11, C.tau.kc)]:.1e} "
              f"{tot[C.tau.kc]:.1e}, peak k {kpk}")
        if out:
            rec_ = dict(kind="eig", D=D, kc=C.tau.kc, state=os.path.basename(st), E=C.mesh.E, P=C.mesh.P,
                        nc=C.mesh.nc, uL=C.uL, K=C.K, mutate=MUTATE, lam_re=r["lam"].real, lam_im=r["lam"].imag,
                        res=r["res"], cond=r["cond"], harm=tot.tolist(), tag=o.get("tag", ""), Delta=C.tau.Delta,
                        F=info["F"], steps=info["steps"], node_mismatch=binfo["node_mismatch"], trans_res=rt,
                        **(extra or {}))
            open(out, "a").write(json.dumps(rec_) + "\n")


def eigcmd(argv):
    args = [a for a in argv if not a.startswith("--")]
    o = opts(argv)
    rec, st, D, sigma = args[0], args[1], float(args[2]), float(args[3])
    C, S, z, info, binfo = build_from_state(rec, st, D, o)
    if o.get("condensed", "0") == "1":
        res, Cd = eig_condensed(C, sigma, nev=int(o.get("nev", 12)))
        Cd.lu = None                                                        # free the shift LU before cond's LU
        if o.get("left", "1") != "0" and abs(res[0]["lam"].imag) == 0:
            res[0]["cond"] = cond_condensed(C, res[0]["lam"].real, res[0]["v"])
        vt = C.translation_vector()
        rt = float(np.linalg.norm(Cd.residual(vt, 0.0)) / (spl.norm(sps.diags(Cd.rs) @ Cd.Ac, 1) * np.linalg.norm(vt)))
        print(f"translation mode (lam = 0): relative residual {rt:.2e}")
        report(C, res, o, D, st, info, binfo, rt, extra=dict(sigma=sigma, condensed=True))
        return
    A, B = C.assemble()
    vt = C.translation_vector()
    rt = np.linalg.norm(A @ vt) / (spl.norm(A, 1) * np.linalg.norm(vt))
    print(f"translation mode (lam = 0): relative residual {rt:.2e}")
    res, lu = eig_near(A, B, sigma, nev=int(o.get("nev", 12)), left=o.get("left", "1"))
    extra = dict(sigma=sigma)
    if o.get("condred", "0") == "1" and abs(res[0]["lam"].imag) == 0:        # calibration of cond_condensed
        extra["cond_reduced"] = cond_condensed(C, res[0]["lam"].real, res[0]["v"])
    report(C, res, o, D, st, info, binfo, rt, extra=extra)

def psmincmd(argv):
    """pseudospectrum of the reduced problem: sigma_min / sigma_max of M(z) (row-scaled) at the real points z of
    ZLIST, sigma_min by inverse iteration through the LU, sigma_max by power iteration"""
    args = [a for a in argv if not a.startswith("--")]
    o = opts(argv)
    rec, st, D = args[0], args[1], float(args[2])
    zs = [float(v) for v in args[3].split(",")]
    C, S, z, info, binfo = build_from_state(rec, st, D, o)
    out = o.get("out")
    for zz in zs:
        t0 = time.time()
        Cd = Condensed(C, zz, log=lambda s_: None)
        n = Cd.M.shape[0]
        rng = np.random.default_rng(5)
        x = rng.standard_normal(n); x /= np.linalg.norm(x)
        for _ in range(12):                                                  # sigma_min: x <- M^-1 M^-T x
            x = Cd.lu.solve(Cd.lu.solve(x, trans="T")); smin2 = 1 / np.linalg.norm(x); x /= np.linalg.norm(x)
        y = rng.standard_normal(n)
        for _ in range(30):                                                  # sigma_max
            y = Cd.M.T @ (Cd.M @ y); smax2 = np.linalg.norm(y); y /= smax2
        smin, smax = np.sqrt(smin2), np.sqrt(smax2)
        print(f"z {zz:+.6f}: sigma_min {smin:.3e}, sigma_max {smax:.3e}, ratio {smin / smax:.3e} ({time.time() - t0:.0f} s)",
              flush=True)
        if out:
            open(out, "a").write(json.dumps(dict(kind="psmin", D=D, kc=C.tau.kc, state=os.path.basename(st), z=zz,
                                                 nc=C.mesh.nc, E=C.mesh.E, P=C.mesh.P, uL=C.uL, K=C.K, smin=smin,
                                                 smax=smax, tag=o.get("tag", ""))) + "\n")


def profilecmd(argv):
    """where in x an eigenvector's harmonic bands live: |v| per band (k <= 9, 11-29, >= 31) over x bins, and the
    horizon element's share"""
    d = np.load(argv[0])
    v, x, sizes, kc, nC = d["v"], d["x"], d["sizes"], int(d["kc"]), int(d["nC"])
    b = int(sizes.sum()); off = np.concatenate([[0], np.cumsum(sizes)])
    V = np.abs(v[:nC]).reshape(len(x), b)
    T = np.abs(v[nC:])
    print(f"lambda {complex(d['lam']):.12f}; |v| Chebyshev {np.linalg.norm(V):.3e}, horizon element {np.linalg.norm(T):.3e}")
    edges = [0, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.85, 1.0]
    for i, f in enumerate(FIELDS):
        par = PARF[i]
        ks = np.arange(1, kc + 1, 2) if par == "odd" else np.arange(2, kc + 1, 2)
        blk = V[:, off[i]:off[i + 1]]
        if par == "even":
            blk = blk[:, 1:]
        m = len(ks)
        amp = np.sqrt(blk[:, :m] ** 2 + blk[:, m:] ** 2)               # (points, harmonics)
        bands = [(ks <= 9), (ks > 9) & (ks < 31), (ks >= 31)]
        row = []
        for bnd in bands:
            vals = [np.sqrt((amp[(x >= a) & (x < b_)][:, bnd] ** 2).sum()) for a, b_ in zip(edges[:-1], edges[1:])]
            row.append(" ".join(f"{v_:.1e}" for v_ in vals))
        print(f"  {f}: bins x = {edges}")
        for name, r_ in zip(("k<=9 ", "11-29", ">=31 "), row):
            print(f"     {name}: {r_}")


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    if cmd == "planted":
        planted(sys.argv[2:])
    elif cmd == "eig":
        eigcmd(sys.argv[2:])
    elif cmd == "resolve":
        resolvecmd(sys.argv[2:])
    elif cmd == "check":
        checkcmd(sys.argv[2:])
    elif cmd == "psmin":
        psmincmd(sys.argv[2:])
    elif cmd == "profile":
        profilecmd(sys.argv[2:])
    else:
        print(__doc__)
        sys.exit(2)
