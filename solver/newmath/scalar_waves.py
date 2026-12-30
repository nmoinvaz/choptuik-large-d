#!/usr/bin/env python3
"""scalar_waves.py: time-domain waves of scalar type (field and metric together) on the echoing solution 1, D = 3.2 to 6 (#1335, notes/SCALAR_WAVES.md).

The equations are those of solver/inner_pert/scalar_modes_eqs.py (Regge-Wheeler gauge, H0, H1, H2, K, chi, n = D - 2), which this file imports.  The unknowns are
    W = (H0 + H2 - n K) / 2,  Q = H1 / (alpha a),  K,  chi,     with the traceless relation H0 - H2 = (n - 2) K.
The two first-order equations E_t,theta and E_r,theta are the constraints M_a = 2 E_a,theta (coefficient of dY/dtheta) = 0.  The reduced equations
    E_mn - nabla_(m M_n) = 0,     box(delta phi) + M^a d_a phi = 0
(M_theta = 0), with 2 r^c M_c / r also taken from W's equation, give every unknown a wave equation with principal part -alpha^-2 d_t^2 + a^-2 d_r^2 and no other second derivative (`eqs`).
The added term makes the center regular: on flat space W, Q, K, chi go as r^(l+2), r^(l+1), r^l, r^l and couple only downwards.  Without it W and Q couple by -+(2/r) d_t and the grid blows up.
By the contracted Bianchi identity M_a obeys homogeneous wave equations of its own, so a solution that starts on the constraint surface solves all of Einstein's equations; the others are not
physical, and every rate comes with the size of each constraint on its eigenvector.

In xi = ln x, x = r / (-t), tau = -ln(-t), c = alpha / a, u = (W, Q, K, chi), Pi = (u_tau + u_xi) / c:
    u_tau  = -u_xi + c Pi
    Pi_tau = -Pi_xi - (1 + (c_tau + c_xi) / c) Pi + c e^(-2 xi) [u_xi,xi - u_xi + Bx u_xi + C0 u] + c e^(-xi) Bt Pi
with 4 x 4 matrices Bx, C0, Bt of the background.  No condition at x = 1 (nothing comes in).  At x_min the ghost points are those of x^(l+2), x^(l+1), x^l, x^l.  The map over
half an echo ends with chi -> -chi (the background field changes sign); its leading eigenvalues mu = exp(lambda T) come from subspace iteration.  Im lambda is folded into [0, pi / T].
Growth is Re lambda > 0.  The rate is that of the metric perturbation in an orthonormal frame and of delta phi.

    scalar_waves.py eqs [--mutate=chat|coupling|nodamp]      sympy: the reduced equations have the stated principal part and follow from the stored ones; the constraints' own equations
    scalar_waves.py bg BG.npz .. [--mutate=norm]             the background equations of the stored file on the grid, from the derivatives this file uses
    scalar_waves.py mms [--mutate=chat]                      the solver's right-hand side on a manufactured background and field
    scalar_waves.py flat [--mutate=chat|angular]             planted: exact solutions of the stored equations on flat space, rates -l - k, come back over one half echo
    scalar_waves.py rates BG.npz L [--checks=1 --refine=1 --csv=CSV --mutate=coupling|norm|noflip|ends --B= --iters= --xmin= --dxi= --cfl= --diss= --seed= --nkeep=]
    scalar_waves.py scan BGDIR --Ds=.. --ls=.. --csv=CSV [--set=m1|m2 --checks=0]
    scalar_waves.py gauge BG.npz [--csv=CSV --mutate=gauge] the l = 1 gauge equation alone, to set beside `rates BG.npz 1`
    scalar_waves.py plant [BG.npz L] [--eps=0 --mutate=chat] the filter on planted modes that must be kept and dropped
    scalar_waves.py truths CSV .. [--l1=CSV --gauge=CSV]     stored and published rates against the rows; exits 1 on a miss
    scalar_waves.py cross m1=CSV m2=CSV --csv=OUT            the kept rate by D and the sign changes, on two grids and two harmonic counts
The sampled backgrounds BG.npz are made by  light_rays.py sample STATE.npz --out=BGDIR --Nq=N --refine=20  with the N in the file name (SETS names the file of each D), and the states are
hp/data/lowD_states (d4hm, lowDhm, lowDmac15, lowDvh, highm15) and the raw folders I1231 (lift1231).  Below, BG is the folder of samples and W the folder of the parts.

The CSVs and the commands that write them (solver/newmath):
    scalar_waves_rates.csv    the scan, first harmonic count: scalar_waves.py scan BG --set=m1 --Ds=D --ls=l --csv=W/m1_lL_DD.csv for each D and l (side by side), then
                              scalar_waves.py merge W/m1_*.csv --csv=scalar_waves_rates.csv
                              (D = 6, l = 3 with --refine=0: the refined grids take hours and the mode is still dropped.  l = 8 with --refine=0 and --dxi=0.01 at D = 3.5,
                              --dxi=0.0085 --checks=0 at D = 3.55, where 0.01 leaves one constraint of the leading mode just over the bar)
    scalar_waves_m2.csv       the same with --set=m2 and W/m2_*.csv (D = 3.85 with --refine=0: its states break the constraints by just over the bar, which no finer grid mends)
    scalar_waves_m3.csv       scalar_waves.py rates BG/d39b_DD_M48_nq400.npz 2 --checks=0 --refine=0 --csv=W/m3_l2_DD.csv for D = 3.8500, 3.9000, 3.9500, then
                              scalar_waves.py merge W/m3_*.csv --csv=scalar_waves_m3.csv
    scalar_waves_cross.csv    scalar_waves.py cross m1=scalar_waves_rates.csv m2=scalar_waves_m2.csv --csv=scalar_waves_cross.csv
    scalar_waves_planted.csv  scalar_waves.py rates BG/lift1231_D6.0000_M96_nq160.npz 2 --csv=scalar_waves_planted.csv, and the same for lift1231_D5.0000_M96_nq160 and d4hm_D4.0000_M96_nq400
    scalar_waves_control.csv  scalar_waves.py rates BG/lift1231_D6.0000_M96_nq160.npz 2 --checks=0 --refine=0 --mutate=ends --iters=20 --csv=scalar_waves_control.csv
    scalar_waves_gauge.csv    scalar_waves.py gauge BG/lift1231_D5.0000_M96_nq160.npz --csv=scalar_waves_gauge.csv
    scalar_waves_gauge_control.csv  scalar_waves.py gauge BG/lift1231_D5.0000_M96_nq160.npz --mutate=gauge --csv=scalar_waves_gauge_control.csv
    scalar_waves_l1.csv       scalar_waves.py rates BG/lift1231_D5.0000_M96_nq160.npz 1 --checks=0 --csv=scalar_waves_l1.csv
The planted rates are compared by  scalar_waves.py truths scalar_waves_planted.csv scalar_waves_rates.csv --l1=scalar_waves_l1.csv --gauge=scalar_waves_gauge.csv ; it must exit 1 with
scalar_waves_control.csv in place of the first two, and with --gauge=scalar_waves_gauge_control.csv.
Float64 only; no 80-bit longdouble.  Needs numpy, scipy, sympy."""
import csv
import os
import sys
import time

import numpy as np
import scipy.sparse as sparse

HERE = os.path.dirname(os.path.abspath(__file__))
ARGS = [v for v in sys.argv[1:] if not v.startswith("--")]
kw = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[1:] if v.startswith("--"))
MUT = kw.get("mutate")
assert MUT in (None, "chat", "coupling", "angular", "norm", "noflip", "nodamp", "gauge", "ends"), MUT
T0 = time.time()


def say(*v):
    print(f"[{time.time() - T0:6.0f} s]", *v, flush=True)


FIELDS = ("W", "Q", "K", "chi")
CENTER = {"W": 2, "Q": 1, "K": 0, "chi": 0}                              # u ~ x^(l + CENTER) at x = 0
ND = ((0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2))                     # (t order, r order)
BG_NAMES = [f"{f}_{i}{j}" for f in ("al", "a") for i, j in ND] + [f"ph_{i}{j}" for i, j in ND[1:]]


def load_stored():
    """the stored sympy module, which reads sys.argv at import"""
    argv = sys.argv; sys.argv = argv[:1]
    sys.path.insert(0, os.path.join(HERE, "..", "inner_pert"))
    import scalar_modes_eqs as sm
    sys.argv = argv
    return sm


# ------------------------------------------------------------------------------------------------ 1. the equations
_DER = None


def derive(mutate=None):
    """the reduced equations, the constraints and the background equations as coefficient expressions in (x, q = n - 1, L = l (l + n - 1), background derivatives).
    res[name][(field, (i, j))] is the coefficient of d_t^i d_r^j field."""
    sm = load_stored()
    import sympy as sp
    sm.mutate = "coupling" if mutate == "coupling" else None
    t, r, q, L, kap = sm.t, sm.r, sm.q, sm.L, sm.kap
    al, a, ph0, H0, H1, H2, K, chi = sm.al, sm.a, sm.ph0, sm.H0, sm.H1, sm.H2, sm.K, sm.chi
    W, Q = sp.Function("W")(t, r), sp.Function("Q")(t, r)
    c = sm.coeffs()
    sub = {H0: W + q * K, H2: W + K, H1: Q * al * a, kap: 1}                 # (H0 + H2) / 2 = W + (q + 1) K / 2, H0 - H2 = (q - 1) K
    E = {k: c[k].subs(sub, simultaneous=True).doit() for k in ("tt", "tr", "rr", "W", "tth", "rth", "thth", "Gtt")}
    Nt, Nr = 2 * E["tth"], 2 * E["rth"]                                     # M_a = C_a - (terms without derivatives)
    Nt_use, Nr_use = Nt, Nr + (K / r if mutate == "chat" else 0)            # --mutate=chat: a wrong multiple of K in M_r
    g = [-al ** 2, a ** 2]; X = [t, r]; N = [Nt_use, Nr_use]

    def gam(c_, a_, b_):
        gd = lambda i, j: g[i] if i == j else 0
        return (sp.diff(gd(c_, a_), X[b_]) + sp.diff(gd(c_, b_), X[a_]) - sp.diff(gd(a_, b_), X[c_])) / (2 * g[c_])

    def symd(i, j):
        return (sp.diff(N[j], X[i]) + sp.diff(N[i], X[j])) / 2 - sum(gam(c_, i, j) * N[c_] for c_ in range(2))

    ph_t, ph_r = sp.diff(ph0, t), sp.diff(ph0, r)
    Ett, Err, Etr = E["tt"] - symd(0, 0), E["rr"] - symd(1, 1), E["tr"] - symd(0, 1)
    Eth = E["thth"] - r * N[1] / a ** 2
    EW = E["W"] - N[0] * ph_t / al ** 2 + N[1] * ph_r / a ** 2
    half = -sp.Rational(1, 2)
    Ep, Ek = (Ett / al ** 2 + Err / a ** 2) / 2 / half, Eth / r ** 2 / half
    damp = 0 if mutate == "nodamp" else 2
    eqs = {"W": Ep - (q + 1) * Ek / 2 - damp * N[1] / (a ** 2 * r), "Q": Etr / (al * a) / half, "K": Ek, "chi": EW,
           "M_t": Nt, "M_r": Nr, "E_tr": E["tr"], "G_tt": E["Gtt"]}
    psym = {(n, d): sp.Symbol(f"{n}_{d[0]}{d[1]}") for n in FIELDS for d in ND}
    F = {"W": W, "Q": Q, "K": K, "chi": chi}

    def dd(f, i, j):
        e = f
        if i: e = sp.diff(e, t, i)
        if j: e = sp.diff(e, r, j)
        return e

    def symbols_of(e):
        rep = {dd(f, *d): psym[(n, d)] for n, f in F.items() for d in ND[1:]}
        for nm, f in (("al", al), ("a", a), ("ph", ph0)):
            for d in ND[1:]:
                rep[dd(f, *d)] = sp.Symbol(f"{nm}_{d[0]}{d[1]}")
        e = e.xreplace(rep)
        e = e.xreplace({f: psym[(n, (0, 0))] for n, f in F.items()})
        e = e.xreplace({al: sp.Symbol("al_00"), a: sp.Symbol("a_00")})
        assert not e.atoms(sp.Derivative) and not e.atoms(sp.core.function.AppliedUndef), e.atoms(sp.Derivative) | e.atoms(sp.core.function.AppliedUndef)
        return e

    res = {}
    for k, e in eqs.items():
        e2 = symbols_of(e)
        co = {}
        for (n, d), s in psym.items():
            cf = e2.diff(s)
            if sum(d) == 2: cf = sp.simplify(cf)
            if cf != 0: co[(n, d)] = cf
        rest = e2.xreplace({s: 0 for s in psym.values()})
        assert rest == 0, (k, "not linear and homogeneous", rest)
        res[k] = co
    bgres = {}
    ex = sm.lin({k: 0 for k in ("H0", "H1", "H2", "J0", "J1", "K", "G", "chi")}, sm.Yf)
    for k in ("tt", "tr", "rr", "thth", "F", "W"):
        e = ex[k][0].subs(kap, 1).doit()
        if k == "F": e = e / sp.sin(sm.th) ** 2
        e = e.subs(sm.th, sp.pi / 2).doit()                  # the background does not depend on theta
        bgres[k] = symbols_of(e)
    sm.mutate = None
    return res, bgres


def lambdify(expr, q_value=None):
    import sympy as sp
    names = ["r", "q", "L"] + BG_NAMES
    syms = [sp.Symbol(n) for n in names]
    have = {str(s): s for s in expr.free_symbols}
    syms = [have.get(n, sp.Symbol(n)) for n in names]
    missing = set(have) - set(names)
    assert not missing, missing
    return sp.lambdify(syms, expr, modules="numpy", cse=True)


class Coefs:
    """the lambdified coefficients of one derivation"""

    def __init__(s, mutate=None):
        res, bgres = derive(mutate)
        s.res = res
        s.f = {k: {key: lambdify(v) for key, v in co.items()} for k, co in res.items()}
        s.bg = {k: (lambdify(e), [lambdify(term) for term in terms_of(e)]) for k, e in bgres.items()}

    def ev(s, eq, x, q, L, v):
        """{(field, derivative): array (Nt, N)} of equation eq on the background values v"""
        shape = v["al_00"].shape
        args = [np.broadcast_to(x, shape), q, L] + [v.get(n, 0.0) for n in BG_NAMES]
        return {key: np.broadcast_to(np.asarray(f(*args), float), shape) for key, f in s.f[eq].items()}


def terms_of(e):
    import sympy as sp
    return sp.Add.make_args(sp.expand(e))


_COEFS = {}


def coefs(mutate):
    key = mutate if mutate in ("chat", "coupling", "nodamp") else None
    if key not in _COEFS: _COEFS[key] = Coefs(key)
    return _COEFS[key]


# ------------------------------------------------------------------------------------------------ 2. the background
BLOCK, CACHE = 512, 1.6e9                                    # coefficient tables: time points per block, largest table kept whole
XCONE = 0.9                                                  # p_x from the field equation up to here, from the interpolant beyond


def cheb_fit(u, f):
    """Chebyshev coefficients of the interpolant through (u_j, f[j]); f (Nq, ...)"""
    V = np.polynomial.chebyshev.chebvander(u, len(u) - 1)
    return np.linalg.solve(V, f.reshape(len(u), -1)).reshape(f.shape)


class Bg:
    """a stored state sampled by light_rays.py: F (p, m, a, c, g) on the Chebyshev nodes u_j = cos(pi j / Nq), q = x^2 = (1 - u) / 2, at N times of one period Delta = 2 pi / om.
    p - m = x pi(q) and p + m = x^2 sig(q) with pi, sig regular in q (phi_t / c = pi / 2, phi_r = x sig / 2 times sqrt(2 n)); they are fitted without the node q = 0."""

    def __init__(s, path):
        s.path = path; z = np.load(path); F = z["F"]; s.om, s.n = float(z["om"]), float(z["n"]); s.D = s.n + 2; s.Delta = 2 * np.pi / s.om; s.T = np.pi / s.om
        Nq1, s.Nt = F.shape[1], F.shape[2]; u = np.cos(np.pi * np.arange(Nq1) / (Nq1 - 1)); q = (1 - u) / 2
        p, m, a, c = F[0], F[1], F[2], F[3]
        x = np.sqrt(q[1:])[:, None]
        s.Ca, s.Cc = cheb_fit(u, a), cheb_fit(u, c)
        s.Cpi, s.Csg = cheb_fit(u[1:], (p[1:] - m[1:]) / x), cheb_fit(u[1:], (p[1:] + m[1:]) / x ** 2)
        T = s.Nt // 2
        s.half = max(np.abs(a - np.roll(a, T, -1)).max(), np.abs(c - np.roll(c, T, -1)).max(), np.abs(p + np.roll(p, T, -1)).max(), np.abs(m + np.roll(m, T, -1)).max())

    def dtau(s, f):
        k = np.fft.fftfreq(s.Nt, 1 / s.Nt); k[s.Nt // 2] = 0
        return np.fft.ifft(np.fft.fft(f, axis=0) * (1j * s.om * k)[:, None], axis=0).real

    def values(s, x, mutate=None):
        """the background derivatives of the equations (e^tau removed) on x at the Nt times: {name: (Nt, len(x))}, and c, a"""
        C = np.polynomial.chebyshev
        u = 1 - 2 * x ** 2; n = s.n

        def ev(coef):                                            # (Nt, Nx)
            return C.chebval(u, coef)

        def dq(coef):                                            # d/dq = -2 d/du
            return -2 * C.chebder(coef)

        a, c = ev(s.Ca), ev(s.Cc)
        pi, sg = ev(s.Cpi), ev(s.Csg); piq, sgq = ev(dq(s.Cpi)), ev(dq(s.Csg))
        pix, sgx = 2 * x * piq, 2 * x * sgq
        p, m = (x ** 2 * sg + x * pi) / 2, (x ** 2 * sg - x * pi) / 2
        cx = c * (n - 1) * (a * a - 1) / x
        dt = s.dtau; pc = n * c * x * sg / 2                                       # n c (p + m) / (2 x)
        mx = (-dt(m) - cx * m + c * m / x - pc) / (x + c)
        px = (2 * x * sg + x ** 2 * sgx + pi + x * pix) / 2                        # p's own equation is 0 / 0 on the cone x = c
        inner = x <= XCONE
        px[:, inner] = ((-dt(p) + cx * p - c * p / x + pc)[:, inner]) / (x - c)[:, inner]
        sgx = (px + mx - 2 * x * sg) / x ** 2; pix = (px - mx - pi) / x
        Q = p * p + m * m + (n - 1) * (1 - a * a); ax = a * Q / (2 * x); Qx = 2 * p * px + 2 * m * mx - 2 * (n - 1) * a * ax
        axx = ax * Q / (2 * x) + a * Qx / (2 * x) - a * Q / (2 * x * x)
        cxx = (n - 1) * (cx * (a * a - 1) / x + c * 2 * a * ax / x - c * (a * a - 1) / (x * x))
        g = 1.0 if mutate == "norm" else np.sqrt(2 * n)
        v = {}
        al, al1, al2 = c * a, cx * a + c * ax, cxx * a + 2 * cx * ax + c * axx
        a10 = a * c * x ** 2 * pi * sg / 2                                         # a_t from the momentum constraint
        a11 = a10 * (ax / a + cx / c) + a * c * (x * pi * sg + x ** 2 * (pix * sg + pi * sgx) / 2)
        a20 = dt(a10) + x * a11 + a10
        al10 = (dt(c) + x * cx) * a + c * a10
        al11 = (dt(cx) + cx + x * cxx) * a + (dt(c) + x * cx) * ax + cx * a10 + c * a11
        al20 = dt(al10) + x * al11 + al10
        for nm, vals in (("al", (al, al10, al1, al20, al11, al2)), ("a", (a, a10, ax, a20, a11, axx))):
            for (i, j), f in zip(ND, vals):
                v[f"{nm}_{i}{j}"] = f
        pt, pr = g * c * pi / 2, g * x * sg / 2
        ptx = g * (cx * pi + c * pix) / 2; prx = g * (sg + x * sgx) / 2
        v["ph_10"], v["ph_01"], v["ph_02"] = pt, pr, prx
        v["ph_20"] = dt(pt) + x * ptx + pt
        v["ph_11"] = dt(pr) + x * prx + pr
        return v, c, a

    def extras(s, x, mutate=None):
        v, c, a = s.values(x, mutate)
        k = 1 + (s.dtau(c) + x * v["al_01"] / a - x * c * v["a_01"] / a) / c
        return v, c, a, k


class FlatBg:
    """c = a = 1, phi = 0"""

    def __init__(s, n, om=2.0):
        s.n, s.om, s.D, s.Delta, s.T, s.Nt, s.half = n, om, n + 2, 2 * np.pi / om, np.pi / om, 8, 0.0

    def extras(s, x, mutate=None):
        one = np.ones((s.Nt, len(x)))
        v = {nm: np.zeros_like(one) for nm in BG_NAMES}
        v["al_00"] = v["a_00"] = one
        return v, one, one, one

    def dtau(s, f):
        return np.zeros_like(f)


# ------------------------------------------------------------------------------------------------ 3. the grid
def fd_weights(z, xs, m):
    """Fornberg's weights at z for the derivatives 0..m on the points xs"""
    n = len(xs); c = np.zeros((m + 1, n)); c1 = 1.0; c4 = xs[0] - z; c[0, 0] = 1.0
    for i in range(1, n):
        mn = min(i, m); c2 = 1.0; c5 = c4; c4 = xs[i] - z
        for j in range(i):
            c3 = xs[i] - xs[j]; c2 *= c3
            if j == i - 1:
                for k in range(mn, 0, -1): c[k, i] = c1 * (k * c[k - 1, i - 1] - c5 * c[k, i - 1]) / c2
                c[0, i] = -c1 * c5 * c[0, i - 1] / c2
            for k in range(mn, 0, -1): c[k, j] = (c4 * c[k, j] - k * c[k - 1, j]) / c3
            c[0, j] = c4 * c[0, j] / c3
        c1 = c2
    return c


def stencils(N, h, order, power):
    """sparse D1, D2 in xi: centered, ghost points below x_min from x^power, one-sided at x = 1"""
    m = order // 2; out = []
    for d in (1, 2):
        R, C, V = [], [], []
        for i in range(N):
            lo = i - m; hi = i + m
            if hi > N - 1: hi = N - 1; lo = hi - 2 * m
            offs = np.arange(lo, hi + 1) - i; w = fd_weights(0.0, offs.astype(float), d)[d] / h ** d
            for o, wt in zip(offs, w):
                j = i + o
                if j < 0: R.append(i); C.append(0); V.append(wt * np.exp(power * j * h))
                else: R.append(i); C.append(j); V.append(wt)
        out.append(sparse.csr_matrix((V, (R, C)), shape=(N, N)))
    return out


def dissipation(N, ends=8):
    """the rows of G^T G, G the 4th difference, that are a whole 8th difference, and none within `ends` of either end.  The end rows of G^T G are only a 4th difference, and with them
    (ends = 0, the control --mutate=ends) this system's rates move by 0.01 at D = 6 and break the constraints at that level"""
    from math import comb
    m = 4; G = sparse.lil_matrix((N - m, N))
    for i in range(N - m):
        for j in range(m + 1): G[i, i + j] = (-1) ** (m - j) * comb(m, j)
    G = G.tocsr()
    D = (G.T @ G).tolil()
    for i in list(range(ends)) + list(range(N - ends, N)):
        D.rows[i] = []; D.data[i] = []
    return D.tocsr()


class Grid:
    """the semi-discrete system on xi_min <= xi <= 0 for one background and l; the coefficients are kept as harmonics of tau"""

    def __init__(s, bg, l, xmin=0.01, dxi=0.02, order=6, cfl=0.8, diss=5.0, mutate=None, co=None):
        s.bg, s.l, s.mutate = bg, l, mutate
        s.n = bg.n; q = bg.n - 1; s.L = 0.0 if mutate == "angular" else l * (l + q)
        s.N = int(round(-np.log(xmin) / dxi)) + 1; s.h = -np.log(xmin) / (s.N - 1)
        s.xi = -s.h * np.arange(s.N - 1, -1, -1.0); s.x = np.exp(s.xi); x = s.x
        pw = {f: l + k for f, k in CENTER.items()}
        st = {p: stencils(s.N, s.h, order, p) for p in set(pw.values())}
        s.D1 = [st[pw[f]][0] for f in FIELDS]; s.D2 = [st[pw[f]][1] for f in FIELDS]
        s.Dd = dissipation(s.N, 0 if mutate == "ends" else 8) * (diss / 256.0)
        s.co = co or coefs(mutate)
        v, c, a, k = bg.extras(x, mutate)
        s.v = v
        Nt = c.shape[0]
        Bx = np.zeros((4, 4, Nt, s.N)); C0 = np.zeros_like(Bx); Bt = np.zeros_like(Bx)
        for fi, f in enumerate(FIELDS):
            ev = s.co.ev(f, x, q, s.L, v)
            for (g, d), arr in ev.items():
                gi = FIELDS.index(g)
                if d == (0, 0): C0[fi, gi] = a ** 2 * x ** 2 * arr
                elif d == (0, 1): Bx[fi, gi] = a ** 2 * x * arr
                elif d == (1, 0): Bt[fi, gi] = x * a ** 2 * c * arr
                elif d == (2, 0): assert gi == fi and np.allclose(arr * v["al_00"] ** 2, -1), (f, g, "d_t^2")
                elif d == (0, 2): assert gi == fi and np.allclose(arr * v["a_00"] ** 2, 1), (f, g, "d_r^2")
                else: raise AssertionError((f, g, d, "mixed second derivative"))
        stack = np.concatenate([c[None], k[None], Bx.reshape(16, Nt, s.N), C0.reshape(16, Nt, s.N), Bt.reshape(16, Nt, s.N)])      # (50, Nt, N)
        assert np.isfinite(stack).all(), "a coefficient is not finite"
        hat = np.fft.rfft(stack, axis=1) / Nt                                                                                    # (50, Nt/2+1, N)
        hat[:, 1:Nt // 2] *= 2; hat[:, Nt // 2] = hat[:, Nt // 2].real
        size = np.abs(hat).max(axis=(0, 2)); keep = size > 1e-9 * size.max(); keep[0] = True; s.kk = np.nonzero(keep)[0]
        s.tail = float(np.abs(hat[:, -max(4, Nt // 16):]).max() / np.abs(hat).max())      # the highest harmonics against the largest coefficient
        big = np.abs(hat).max(axis=(1, 2)); s.rows = [i for i in range(50) if i < 2 or big[i] > 1e-12 * big.max()]                 # the couplings that are not zero
        s.hat = np.ascontiguousarray(hat[:, s.kk].transpose(1, 0, 2).reshape(len(s.kk), -1))                                    # (nk, 50 N)
        s.hat_rows = np.ascontiguousarray(hat[s.rows][:, s.kk].transpose(1, 0, 2).reshape(len(s.kk), -1))
        s.Bxs = [(f, g, 2 + 4 * f + g) for f in range(4) for g in range(4) if 2 + 4 * f + g in s.rows]
        s.C0s = [(f, g, 18 + 4 * f + g) for f in range(4) for g in range(4) if 18 + 4 * f + g in s.rows]
        s.Bts = [(f, g, 34 + 4 * f + g) for f in range(4) for g in range(4) if 34 + 4 * f + g in s.rows]
        s.A = sparse.block_diag([d + s.Dd for d in s.D1], format="csr"); s.A1 = sparse.block_diag(s.D1, format="csr"); s.A2 = sparse.block_diag(s.D2, format="csr")
        s.table = {}
        s.T = bg.T; ratio = 1.0 + float((c / x[None, :]).max())
        s.dt_max = cfl * 2.83 / (1.6 / s.h + 2.0 * ratio / s.h)
        s.nsteps = int(np.ceil(s.T / s.dt_max)); s.nsteps += s.nsteps % 2; s.dt = s.T / s.nsteps
        s.e1 = np.exp(-s.xi)

    def coeffs(s, taus):
        """(len(taus), 50, N): c, k, Bx, C0, Bt"""
        E = np.exp(1j * s.bg.om * np.outer(taus, s.kk))
        return (E.real @ s.hat.real - E.imag @ s.hat.imag).reshape(len(taus), 50, s.N)

    def rhs(s, co, U, W):
        """U, W = Pi: (4 N, B) or (4, N, B); co indexed by the row numbers of coeffs()"""
        shape = U.shape; N = s.N
        U = U.reshape(4 * N, -1); W = W.reshape(4 * N, -1)
        c = co[0]; k = co[1]; e1 = s.e1; E = c * e1 * e1; Ex = c * e1
        D1U = s.A1 @ U
        dU = -(s.A @ U); dW = -(s.A @ W)
        src = s.A2 @ U
        src -= D1U
        part = [slice(f * N, (f + 1) * N) for f in range(4)]
        for f, g, r in s.Bxs: src[part[f]] += co[r][:, None] * D1U[part[g]]
        for f, g, r in s.C0s: src[part[f]] += co[r][:, None] * U[part[g]]
        for f in range(4): src[part[f]] *= E[:, None]
        for f, g, r in s.Bts: src[part[f]] += (Ex * co[r])[:, None] * W[part[g]]
        for f in range(4):
            dU[part[f]] += c[:, None] * W[part[f]]
            dW[part[f]] += src[part[f]] - k[:, None] * W[part[f]]
        return dU.reshape(shape), dW.reshape(shape)

    def at(s, m):
        """the coefficients at tau = m dt / 2, 0 <= m <= 2 nsteps, made in blocks; all blocks are kept if they fit in CACHE bytes, else the last one"""
        b = m // BLOCK
        if b not in s.table:
            if (2 * s.nsteps + 1) * len(s.rows) * s.N * 8 > CACHE: s.table.clear()
            taus = 0.5 * s.dt * np.arange(b * BLOCK, min((b + 1) * BLOCK, 2 * s.nsteps + 1))
            E = np.exp(1j * s.bg.om * np.outer(taus, s.kk))
            s.table[b] = (E.real @ s.hat_rows.real - E.imag @ s.hat_rows.imag).reshape(len(E), len(s.rows), s.N)
        return dict(zip(s.rows, s.table[b][m - b * BLOCK]))

    def evolve(s, U, W, start=0, steps=None):
        """RK4 over `steps` steps of size dt from tau = start dt (default: one half echo)"""
        h = s.dt; steps = s.nsteps - start if steps is None else steps
        for t in range(start, start + steps):
            c1 = s.at(2 * t + 1)
            a0, b0 = s.rhs(s.at(2 * t), U, W)
            a1, b1 = s.rhs(c1, U + 0.5 * h * a0, W + 0.5 * h * b0)
            a2, b2 = s.rhs(c1, U + 0.5 * h * a1, W + 0.5 * h * b1)
            a3, b3 = s.rhs(s.at(2 * t + 2), U + h * a2, W + h * b2)
            U = U + h / 6 * (a0 + 2 * a1 + 2 * a2 + a3); W = W + h / 6 * (b0 + 2 * b1 + 2 * b2 + b3)
        return U, W

    def half_map(s, Z):
        """Z (8 N, B) after one half echo, chi -> -chi on a background with a field"""
        N = s.N; B = Z.shape[1]
        U = Z[:4 * N].reshape(4, N, B).copy(); W = Z[4 * N:].reshape(4, N, B).copy()
        U, W = s.evolve(U, W)
        if not isinstance(s.bg, FlatBg) and s.mutate != "noflip":
            U[3] *= -1; W[3] *= -1
        return np.vstack([U.reshape(4 * N, B), W.reshape(4 * N, B)])


def fold(z, T):
    w = 2 * np.pi / T; z = z - 1j * w * np.round(z.imag / w)
    return complex(z.real, abs(z.imag))


def start_block(g, B, rng):
    """B smooth random starts that vanish near the cone, each field with its power at the center"""
    kc = min(1.5 * g.l + 3.0, 0.3 * np.pi / g.h); k = np.fft.rfftfreq(g.N, g.h) * 2 * np.pi; filt = np.exp(-(k / kc) ** 2)

    def noise():
        v = np.fft.irfft(np.fft.rfft(rng.standard_normal((B, g.N)), axis=1) * filt, n=g.N, axis=1).T
        return v / np.abs(v).max(0)

    tap = np.clip((0.85 - g.x) / 0.35, 0, 1); tap = (np.sin(0.5 * np.pi * tap) ** 2)[:, None]
    damp = np.minimum(1.0, g.x / 0.1)[:, None] ** min(g.l, 4)
    blocks = [noise() * tap * damp for _ in range(4)] + [noise() * tap * damp * (g.l + 2.0) for _ in range(4)]
    return np.vstack(blocks)


def rates(g, B=16, iters=60, tol=1e-5, seed=1, verbose=True, start=None, ntop=4, minit=8, nkeep=8):
    """leading Floquet exponents of the half map by subspace iteration, rightmost first"""
    rng = np.random.default_rng(seed)
    Z = start if start is not None else start_block(g, B, rng)
    if verbose: say(f"D {g.bg.D:.3f} l {g.l}: N {g.N} h {g.h:.4f} x_min {g.x[0]:.4f} steps {g.nsteps} harmonics {len(g.kk)} coefficient tail {g.tail:.1e} block {Z.shape[1]}")
    prev = None
    for it in range(iters):
        Q, _ = np.linalg.qr(Z); Z = g.half_map(Q); H = Q.T @ Z
        mu, y = np.linalg.eig(H); lam = np.log(mu.astype(complex)) / g.T; o = np.argsort(-lam.real); lam = lam[o]; y = y[:, o]; mu = mu[o]
        res = np.linalg.norm(Z @ y - (Q @ y) * mu, axis=0) / np.linalg.norm(Z @ y, axis=0)
        top = lam[:ntop]
        if verbose: say(f"  iter {it + 1}: " + "  ".join(f"{z.real:+.5f}{z.imag:+.3f}i({r:.0e})" for z, r in zip(lam[:5], res[:5])))
        if prev is not None and np.all(abs(top.real - prev.real) < tol) and it >= minit - 1: break
        prev = top
    V = Q @ y
    out = []; used = []
    for j in range(len(lam)):
        z = fold(lam[j], g.T)
        if any(abs(z - u) < 1e-7 for u in used): continue
        used.append(z); out.append(dict(re=z.real, im=z.imag, res=float(res[j]), vec=V[:, j], lam=complex(lam[j]), iters=it + 1))
        if len(out) >= nkeep: break
    return out, Q


# ------------------------------------------------------------------------------------------------ 4. the constraints on an eigenvector
CONS = ("M_t", "M_r", "E_tr", "G_tt")


def constraint_sizes(g, vec, xlo=0.0, fractions=(0.0, 0.37)):
    """for each constraint: ||sum of its terms|| / ||sum of the sizes of its terms||, l2 over x >= xlo, the largest over times tau = f T on the way through the half echo.
    u_t = e^tau c Pi; u_tr = e^(2 tau) (c Pi)_x.  Each denominator is at least 1e-6 of the largest constraint's.  The equations of M_t, M_r are E_t,theta and E_r,theta; E_tr and G_tt are the stored ones, not used in the evolution."""
    N = g.N; x = g.x; out = {k: 0.0 for k in CONS}
    U = vec[:4 * N].reshape(4, N); W = vec[4 * N:].reshape(4, N)
    U = np.stack([U.real, U.imag], -1); W = np.stack([W.real, W.imag], -1)
    done = 0
    for frac in fractions:
        upto = int(round(frac * g.nsteps))
        U, W = g.evolve(U, W, start=done, steps=upto - done); done = upto
        tau = done * g.dt
        co = g.coeffs(np.array([tau]))[0]; c = co[0]
        v = {nm: interp_tau(g.bg, arr, tau) for nm, arr in g.v.items()}
        u = U[..., 0] + 1j * U[..., 1]; w = W[..., 0] + 1j * W[..., 1]
        der = {}
        for f, name in enumerate(FIELDS):
            d1 = g.D1[f] @ u[f]; d2 = g.D2[f] @ u[f]; ut = c * w[f]
            der[(name, (0, 0))] = u[f]
            der[(name, (1, 0))] = ut
            der[(name, (0, 1))] = d1 / x
            der[(name, (0, 2))] = (d2 - d1) / x ** 2
            der[(name, (1, 1))] = (g.D1[f] @ ut) / x
        sel = x >= xlo; tot = {}; siz = {}
        for eq in CONS:
            ev = g.co.ev(eq, x, g.n - 1, g.L, {k: vv[None, :] for k, vv in v.items()})
            total = np.zeros(N, complex); size = np.zeros(N)
            for key, arr in ev.items():
                assert key[1] != (2, 0), (eq, "has a second time derivative")
                term = arr[0] * der[key]; total += term; size += np.abs(term)
            tot[eq] = np.linalg.norm(total[sel]); siz[eq] = np.linalg.norm(size[sel])
        floor = max(1e-6 * max(siz.values()), 1e-300)                  # a constraint whose terms all vanish is kept, not 0 / 0 of roundoff
        for eq in CONS:
            out[eq] = max(out[eq], float(tot[eq] / max(siz[eq], floor)))
    return out


def interp_tau(bg, arr, tau):
    """a periodic background quantity (Nt, N) at the time tau"""
    Nt = arr.shape[0]
    if isinstance(bg, FlatBg): return arr[0]
    hat = np.fft.rfft(arr, axis=0) / Nt; hat[1:Nt // 2] *= 2
    e = np.exp(1j * bg.om * np.arange(hat.shape[0]) * tau)
    return (e[:, None] * hat).sum(0).real


def profile(g, vec):
    """x of the largest sum over the fields of |u| x^(n/2)"""
    U = np.abs(vec[:4 * g.N].reshape(4, g.N)).sum(0)
    return float(g.x[np.argmax(U * g.x ** (g.n / 2))])


# ------------------------------------------------------------------------------------------------ 5. checks
def cmd_eqs():
    """(a) the second derivatives of the four reduced equations are the diagonal -u_tt/al^2 + u_rr/a^2 and nothing else; (b) each reduced equation is the stored one minus nabla_(m M_n), so where M = 0 it IS the
    stored one (checked by substituting a random jet with M_t = M_r = 0 and its derivatives into both); (c) flat space: center exponents."""
    import sympy as sp
    bad = 0

    def ck(label, ok, info=""):
        nonlocal bad
        bad += not ok; print(f"  [{'ok' if ok else 'FAIL'}] {label} {info}", flush=True)

    co = coefs(MUT); res = co.res
    al00, a00 = sp.Symbol("al_00"), sp.Symbol("a_00")
    for f in FIELDS:
        second = {(g, d): v for (g, d), v in res[f].items() if sum(d) == 2}
        want = {(f, (2, 0)): -1 / al00 ** 2, (f, (0, 2)): 1 / a00 ** 2}
        ok = set(second) == set(want) and all(sp.simplify(second[k] - want[k]) == 0 for k in want)
        ck(f"equation of {f}: the only second derivatives are -{f}_tt / alpha^2 + {f}_rr / a^2", ok, "" if ok else str(sorted(second)))
    r, q, L = sp.Symbol("r", positive=True), sp.Symbol("q"), sp.Symbol("L")
    r_, q_, L_ = (next(s for f in FIELDS for e in res[f].values() for s in e.free_symbols if str(s) == nm) for nm in ("r", "q", "L"))
    flat = {al00: 1, a00: 1}
    for n in BG_NAMES:
        if n not in ("al_00", "a_00"): flat[sp.Symbol(n)] = 0
    s_, l_ = sp.symbols("s l")
    # flat space: who couples to whom, and the powers of each diagonal operator
    n_ = q_ + 1
    couple = {(f, g) for f in FIELDS for (g, d), v in res[f].items() if f != g and sp.simplify(v.xreplace(flat)) != 0}
    want = {("Q", "W"), ("K", "W")}
    ck("flat space: W and chi couple to nothing, Q and K only to W", couple == want, "" if couple == want else str(sorted(couple)))
    roots = {"W": (l_ + 2, 3 - l_ - n_), "Q": (l_ + 1, 2 - l_ - n_), "K": (l_, 1 - l_ - n_), "chi": (l_, 1 - l_ - n_)}
    for f in FIELDS:
        e = sum(res[f].get((f, d), 0).xreplace(flat) * fac * r_ ** (-d[1]) for d, fac in (((0, 0), 1), ((0, 1), s_), ((0, 2), s_ * (s_ - 1))))
        e = sp.factor((e * r_ ** 2).xreplace({L_: l_ * (l_ + q_)}))
        a_, b_ = roots[f]
        ck(f"flat space, static {f} = r^s: s = l + {CENTER[f]} or s = {b_}", sp.simplify(e - (s_ - a_) * (s_ - b_)) == 0, f"({e})")
    # (b) the coefficients against the stored operator on explicit functions
    mms_eqs(ck)
    # (c) the constraints obey equations of their own
    constraint_eqs(ck)
    print("PASS" if not bad else f"{bad} FAILED"); return int(bad > 0)


def manufactured():
    """sympy functions of (tau, x): a background (c, a, phi) that solves nothing and four fields"""
    import sympy as sp
    tau, x = sp.symbols("tau x", positive=True)
    w = 2
    c = sp.exp(x ** 2 * (sp.Rational(3, 10) + sp.cos(w * tau) / 10)) / 2
    a = 1 + x ** 2 * (sp.Rational(1, 5) + sp.sin(w * tau) / 20) - x ** 4 / 17
    ph = sp.sin(w * tau) * (x ** 2 / 3 + x ** 4 / 11) + sp.cos(w * tau) / 5
    return tau, x, c, a, ph


def mms_eqs(ck):
    """the reduced equations against the stored ones on explicit functions of (t, r): E_red + nabla_(m M_n) = stored E with M from the stored first-order equations.  Checked for the field equation and K
    by evaluating the stored operator `lin` of the module itself on the same functions (no coefficient extraction)."""
    import sympy as sp
    sm = load_stored()
    t, r = sm.t, sm.r
    n = sp.Rational(7, 5); q = n - 1; l = 3; L = l * (l + q)
    al = sp.exp(r ** 2 * (sp.Rational(3, 10) + t / 7)) / 2
    a = 1 + r ** 2 * (sp.Rational(1, 5) + t / 11)
    ph = t * r ** 2 / 3 + t ** 2 / 5
    fields = {"W": r ** 5 * (1 + t * r ** 2 / 2), "Q": r ** 4 * (t + r ** 2 / 3), "K": r ** 3 * (t ** 2 + r ** 2 / 5), "chi": r ** 3 * (1 - t + r ** 2 / 7)}
    P = dict(H0=fields["W"] + q * fields["K"], H2=fields["W"] + fields["K"], H1=fields["Q"] * al * a, K=fields["K"], chi=fields["chi"], J0=0, J1=0, G=0)
    pt = {t: sp.Rational(-7, 10), r: sp.Rational(2, 5)}
    Yf = sm.Yf
    out = sm.lin({k: (sp.Function(k + "f")(t, r) if k in ("H0", "H1", "H2", "K", "chi") else 0) for k in ("H0", "H1", "H2", "J0", "J1", "K", "G", "chi")}, Yf)
    rep = {sp.Function("al")(t, r): al, sp.Function("a")(t, r): a, sp.Function("ph0")(t, r): ph, sm.q: q, sm.L: L, sm.kap: 1}
    rep2 = {sp.Function(k + "f")(t, r): P[k] for k in ("H0", "H1", "H2", "K", "chi")}

    def red(name, which):
        e = sm.reduce_sym(out[name][1])
        e = {"Y": e.coeff(sm.sY), "Yp": e.coeff(sm.sYp)}[which]
        e = e.subs(rep2).subs(rep).doit()
        return e

    E = {k: red(k, "Y") for k in ("tt", "tr", "rr", "thth", "W")}
    Nt, Nr = 2 * red("tth", "Yp"), 2 * red("rth", "Yp")
    N = [Nt, Nr]; g = [-al ** 2, a ** 2]; X = [t, r]

    def gam(c_, a_, b_):
        gd = lambda i, j: g[i] if i == j else 0
        return (sp.diff(gd(c_, a_), X[b_]) + sp.diff(gd(c_, b_), X[a_]) - sp.diff(gd(a_, b_), X[c_])) / (2 * g[c_])

    def symd(i, j):
        return (sp.diff(N[j], X[i]) + sp.diff(N[i], X[j])) / 2 - sum(gam(c_, i, j) * N[c_] for c_ in range(2))

    stored = {"Q": -2 * (E["tr"] - symd(0, 1)) / (al * a),
              "K": -2 * (E["thth"] - r * Nr / a ** 2) / r ** 2, "chi": E["W"] - Nt * sp.diff(ph, t) / al ** 2 + Nr * sp.diff(ph, r) / a ** 2}
    stored["W"] = -(E["tt"] - symd(0, 0)) / al ** 2 - (E["rr"] - symd(1, 1)) / a ** 2 - (q + 1) * stored["K"] / 2 - 2 * Nr / (a ** 2 * r)
    co = coefs(MUT)
    bg = {"al": al, "a": a, "ph": ph}
    vals = {"r": pt[r], "q": q, "L": L}
    for nm, f in bg.items():
        for i, j in ND:
            d_ = sp.diff(f, t, i) if i else f
            vals[f"{nm}_{i}{j}"] = sp.diff(d_, r, j) if j else d_
    vals = {k: (sp.N(v.subs(pt), 40) if hasattr(v, "subs") else v) for k, v in vals.items()}
    for eq in FIELDS:
        mine = 0
        for (fld, (i, j)), cf in co.res[eq].items():
            f = fields[fld]
            d = sp.diff(f, t, i) if i else f
            if j: d = sp.diff(d, r, j)
            mine += sp.N(cf.xreplace({s: vals[str(s)] for s in cf.free_symbols}), 40) * sp.N(d.subs(pt), 40)
        want = sp.N(stored[eq].subs(pt).doit(), 40)
        rel = abs(mine - want) / max(abs(want), sp.Float(1e-30))
        ck(f"equation of {eq}: coefficients x derivatives = stored operator minus nabla_(m M_n) on explicit functions (n = 7/5, l = 3)", rel < 1e-25, f"(relative difference {float(rel):.1e})")


def constraint_eqs(ck):
    """on the exact backgrounds flat space and al^2 = 1 / a^2 = 1 - mu / r^q (phi = 0): for arbitrary fields that satisfy the four reduced equations, the constraints M_a = 2 E_a,theta obey the
    contracted Bianchi identity of E = nabla_(m M_n) + E_red, where E_red is what the reduced equations leave: its trace 2 r^c M_c / r and the term added to W.  Second time derivatives are removed
    with the reduced equations."""
    import sympy as sp
    mine = coefs(MUT); true = coefs(None)
    t, r = sp.symbols("t r")
    n_ = sp.Rational(7, 2); q = n_ - 1; l = 3; L = l * (l + q)
    for label, f in (("flat space", sp.Integer(1)), ("alpha^2 = 1 / a^2 = 1 - mu / r^q, mu = 1/3, q = 5/2", 1 - 1 / (3 * r ** q))):
        al, a = sp.sqrt(f), 1 / sp.sqrt(f)
        vals = {"r": r, "q": q, "L": L}
        for nm, e in (("al", al), ("a", a)):
            for i, j in ND:
                vals[f"{nm}_{i}{j}"] = sp.diff(e, r, j) if i == 0 and j else (e if (i, j) == (0, 0) else sp.Integer(0))
        for i, j in ND[1:]:
            vals[f"ph_{i}{j}"] = sp.Integer(0)
        U = {k: sp.Function(k)(t, r) for k in FIELDS}

        def op(co):
            out = 0
            for (g, (i, j)), cf in co.items():
                d = U[g]
                if i: d = sp.diff(d, t, i)
                if j: d = sp.diff(d, r, j)
                out += cf.xreplace({s_: vals[str(s_)] for s_ in cf.free_symbols}) * d
            return out

        # u_tt from the reduced equations: -u_tt / al^2 + u_rr / a^2 + rest = 0
        utt = {k: sp.expand(al ** 2 * (op(mine.res[k]) + sp.diff(U[k], t, 2) / al ** 2)) for k in FIELDS}

        def on_shell(e):
            for _ in range(3):
                reps = {}
                for d in e.atoms(sp.Derivative):
                    k = str(d.expr.func); cnt = dict(d.variable_count)
                    nt = cnt.get(t, 0); nr = cnt.get(r, 0)
                    if k in FIELDS and nt >= 2:
                        x_ = utt[k]
                        if nt > 2: x_ = sp.diff(x_, t, nt - 2)
                        if nr: x_ = sp.diff(x_, r, nr)
                        reps[d] = x_
                if not reps: break
                e = e.xreplace(reps).doit()
            return e

        Mt, Mr = op(true.res["M_t"]), op(true.res["M_r"])
        g = [-al ** 2, a ** 2]; X = [t, r]; M = [Mt, Mr]
        gam = lambda c_, a_, b_: (sp.diff(g[c_] if c_ == a_ else 0, X[b_]) + sp.diff(g[c_] if c_ == b_ else 0, X[a_]) - sp.diff(g[a_] if a_ == b_ else 0, X[c_])) / (2 * g[c_])
        nab = [[sp.diff(M[j], X[i]) - sum(gam(c_, i, j) * M[c_] for c_ in range(2)) for j in range(2)] for i in range(2)]
        gi = [1 / g[0], 1 / g[1]]
        rM = M[1] / a ** 2 / r                                                        # r^c M_c / r
        div = gi[0] * nab[0][0] + gi[1] * nab[1][1]
        S = 0 if MUT == "nodamp" else 2                                            # the term added to W's equation: E_red_tt = 2 g_tt r^c M_c / r, E_red_rr = 0
        Ered = [[0, 0], [0, 0]]
        Ered[0][0], Ered[1][1] = (g[0] * S * rM, g[1] * (2 - S) * rM) if S else (g[0] * rM, g[1] * rM)
        Eab = [[(nab[i][j] + nab[j][i]) / 2 + Ered[i][j] for j in range(2)] for i in range(2)]
        Efib = rM
        trace = gi[0] * Eab[0][0] + gi[1] * Eab[1][1] + n_ * Efib
        G = [[Eab[i][j] - (g[i] if i == j else 0) * trace / 2 for j in range(2)] for i in range(2)]
        Gfib = Efib - trace / 2
        rc = [0, 1 / a ** 2]                                                          # r^c
        ok = True; worst = []
        import random
        rnd = random.Random(3)
        for m_ in range(2):
            total = 0
            for b_ in range(2):                                                       # D^b G_bm
                dG = sp.diff(G[b_][m_], X[b_]) - sum(gam(c_, b_, b_) * G[c_][m_] + gam(c_, b_, m_) * G[b_][c_] for c_ in range(2))
                total += gi[b_] * dG
            total += n_ * sum(rc[b_] * G[b_][m_] for b_ in range(2)) / r                # fibre Christoffels
            total += -L * (M[m_] / 2) / r ** 2                                          # divergence of G_i m = M_m d_i Y / 2 on the sphere
            total += -n_ * (1 if m_ == 1 else 0) * Gfib / r
            total = on_shell(total)
            atoms = sorted({d for d in total.atoms(sp.Derivative)} | set(U.values()), key=str)
            jet = {d: sp.Rational(rnd.randint(1, 30), rnd.randint(1, 7)) for d in atoms}
            val = sp.N(total.xreplace(jet).subs({r: sp.Rational(9, 7), t: sp.Rational(1, 5)}), 40)
            size = sp.N(M[m_].xreplace(jet).subs({r: sp.Rational(9, 7), t: sp.Rational(1, 5)}), 40)
            worst.append(float(abs(val) / max(abs(size), sp.Float(1e-30))))
        ck(f"{label}: M_t and M_r obey their own equations when the four reduced equations hold", max(worst) < 1e-25, f"(residual / M: {worst[0]:.1e}, {worst[1]:.1e})")


def cmd_bg():
    """the background equations R_mn - d phi d phi = 0 and box phi = 0 on the grid points x >= 0.02, with this file's derivatives: residual / sum of the sizes of the terms (l2 over x and tau)"""
    co = coefs(None); bad = 0
    for path in ARGS[1:]:
        bg = Bg(path); x = np.exp(np.linspace(np.log(0.004), 0, 200))
        v, c, a = bg.values(x, MUT)
        worst = {}
        for k, (f, terms) in co.bg.items():
            args = [np.broadcast_to(x, c.shape), bg.n - 1, 0.0] + [v.get(nm, 0.0) for nm in BG_NAMES]
            total = f(*args) * np.ones(c.shape); size = sum(np.abs(t(*args) * np.ones(c.shape)) for t in terms)
            sel = x >= 0.02
            worst[k] = float(np.linalg.norm(total[:, sel]) / max(np.linalg.norm(size[:, sel]), 1e-300))
        ok = max(worst.values()) < 1e-5 and bg.half < 1e-9; bad += not ok
        say(f"  [{'ok' if ok else 'FAIL'}] {os.path.basename(path)}: background equations " + " ".join(f"{k} {v_:.1e}" for k, v_ in worst.items()) + f" (bar 1e-5), half-period defect {bg.half:.1e}")
    say("PASS" if not bad else f"{bad} FAILED"); return int(bad > 0)


class MadeBg:
    """a manufactured background for `mms`: c, a, phi_dss-like functions that solve no equation, on the interface of Bg"""

    def __init__(s, n=1.4):
        import sympy as sp
        tau, x, c, a, ph = manufactured()
        s.n, s.om, s.D, s.Delta, s.Nt, s.half = n, 2.0, n + 2, np.pi, 32, 0.0; s.T = np.pi / 2
        al = c * a
        Dt = lambda f: sp.diff(f, tau) + x * sp.diff(f, x)
        ex = {}
        for nm, f in (("al", al), ("a", a)):
            ex[f"{nm}_00"], ex[f"{nm}_01"], ex[f"{nm}_02"] = f, sp.diff(f, x), sp.diff(f, x, 2)
            ex[f"{nm}_10"] = Dt(f)
            ex[f"{nm}_20"] = Dt(Dt(f)) + Dt(f)
            ex[f"{nm}_11"] = Dt(sp.diff(f, x)) + sp.diff(f, x)
        pt, pr = Dt(ph), sp.diff(ph, x)
        ex["ph_10"], ex["ph_01"], ex["ph_02"] = pt, pr, sp.diff(pr, x)
        ex["ph_20"] = Dt(pt) + pt
        ex["ph_11"] = Dt(pr) + pr
        ex["c"], ex["a"] = c, a
        ex["k"] = 1 + Dt(c) / c
        s.fn = {k: sp.lambdify((tau, x), v, "numpy") for k, v in ex.items()}

    def extras(s, x, mutate=None):
        taus = np.arange(s.Nt) * s.Delta / s.Nt
        T, X = np.meshgrid(taus, x, indexing="ij")
        ev = lambda k: s.fn[k](T, X) * np.ones_like(X)
        v = {k: ev(k) for k in s.fn if "_" in k}
        return v, ev("c"), ev("a"), ev("k")


def cmd_mms():
    """the right-hand side the solver integrates, on a manufactured background and fields u: Pi = D u / c, the source is the operator applied to u (from the coefficient expressions of the stored equations, evaluated
    with analytic derivatives), and the error of d_tau (u, Pi) must fall at the order of the stencils.  With --mutate=chat the solver takes the mutated coefficients and the source the right ones."""
    import sympy as sp
    l = 3; n = 1.4; bg = MadeBg(n); tau, x = manufactured()[:2]
    U = {"W": x ** (l + 2) * (1 + x ** 2 * sp.sin(2 * tau) / 2), "Q": x ** (l + 1) * (sp.cos(2 * tau) + x ** 2 / 3), "K": x ** l * (1 + x ** 4 * sp.cos(tau) / 4) * sp.exp(3 * tau / 10), "chi": x ** l * (sp.sin(tau) + x ** 2 / 5)}
    c = manufactured()[2]
    Dt = lambda f: sp.diff(f, tau) + x * sp.diff(f, x)
    tau0 = 0.4; bad = 0; errs = []
    right = coefs(None); mine = coefs(MUT)
    for dxi in (0.02, 0.01):
        g = Grid(bg, l, 0.05, dxi, diss=0.0, co=mine)
        xs = g.x
        vals = {k: sp.lambdify((tau, x), e, "numpy") for k, e in U.items()}
        Pi = {k: Dt(e) / c for k, e in U.items()}
        d = {}
        for k, e in U.items():
            d[(k, (0, 0))] = e
            d[(k, (1, 0))] = Dt(e)
            d[(k, (0, 1))] = sp.diff(e, x)
            d[(k, (0, 2))] = sp.diff(e, x, 2)
            d[(k, (2, 0))] = Dt(Dt(e)) + Dt(e)
        dn = {k: sp.lambdify((tau, x), e, "numpy")(tau0, xs) * np.ones_like(xs) for k, e in d.items()}
        v = {k: bg.fn[k](tau0, xs) * np.ones_like(xs) for k in bg.fn if "_" in k}
        cn, an = bg.fn["c"](tau0, xs), bg.fn["a"](tau0, xs)
        # exact operator G_f = sum coefficient x derivative = (-D Pi - k Pi + source) / (c a^2), so d_tau Pi(solver) = d_tau Pi(manufactured) + c a^2 G
        Gop = []
        for f in FIELDS:
            ev = right.ev(f, xs, n - 1, l * (l + n - 1), {k: a_[None, :] for k, a_ in v.items()})
            Gop.append(sum(arr[0] * dn[key] for key, arr in ev.items()))
        want_u = np.stack([sp.lambdify((tau, x), sp.diff(U[f], tau), "numpy")(tau0, xs) * np.ones_like(xs) for f in FIELDS])
        want_w = np.stack([sp.lambdify((tau, x), sp.diff(Pi[f], tau), "numpy")(tau0, xs) * np.ones_like(xs) + cn * an ** 2 * Gop[i] for i, f in enumerate(FIELDS)])
        u0 = np.stack([sp.lambdify((tau, x), U[f], "numpy")(tau0, xs) * np.ones_like(xs) for f in FIELDS])[..., None]
        w0 = np.stack([sp.lambdify((tau, x), Pi[f], "numpy")(tau0, xs) * np.ones_like(xs) for f in FIELDS])[..., None]
        dU, dW = g.rhs(g.coeffs(np.array([tau0]))[0], u0, w0)
        keep = (np.arange(g.N) >= 3)                               # the first rows use the ghost points of the pure power
        keep &= xs < 0.95
        eu = np.abs(dU[..., 0] - want_u)[:, keep].max() / np.abs(want_u)[:, keep].max()
        ew = max(np.abs(dW[i, keep, 0] - want_w[i, keep]).max() / max(np.abs(want_w[i, keep]).max(), 1e-300) for i in range(4))
        errs.append((eu, ew)); say(f"  dxi {dxi}: relative error of d_tau u {eu:.2e}, of d_tau Pi (worst field) {ew:.2e}")
    order = np.log2(errs[0][1] / errs[1][1]); ok = errs[1][1] < 1e-6 and order > 3; bad += not ok
    say(f"  [{'ok' if ok else 'FAIL'}] Pi's error falls with order {order:.1f} to {errs[1][1]:.1e} (bar: below 1e-6, order above 3)")
    say("PASS" if not bad else "FAILED"); return int(bad > 0)


def flat_reduced_eqs(fl, t, r, q, L):
    """the four reduced equations on flat space, applied to the fields fl (sympy)"""
    import sympy as sp
    co = coefs(None)
    flat = {n: 0 for n in BG_NAMES}; flat["al_00"] = flat["a_00"] = 1
    out = []
    for eq in FIELDS:
        e = 0
        for (f, (i, j)), cf in co.res[eq].items():
            val = cf.xreplace({s_: {"r": r, "q": q, "L": L}[str(s_)] if str(s_) in ("r", "q", "L") else sp.Integer(flat[str(s_)]) for s_ in cf.free_symbols})
            d = fl[f]
            if i: d = sp.diff(d, t, i)
            if j: d = sp.diff(d, r, j)
            e += val * d
        out.append(e)
    return out


def flat_solutions(n, l, k, reduced=False):
    """exact solutions of ALL stored first-order equations on flat space (reduced=True: of the four reduced equations only, which need not keep the constraints), homogeneous of degree l + k in (t, r), K, H2, chi = sum t^i r^(l+k-i) with parity r^l in r: rate -l - k.
    Returns a list of dicts of coefficient arrays {field: {i: coefficient}} spanning the solution space"""
    import sympy as sp
    sm = load_stored()
    t, r = sm.t, sm.r
    n_ = sp.nsimplify(n); q = n_ - 1; L = l * (l + q); d = l + k
    cf = {}
    fl = {}
    for f, shift in CENTER.items():
        terms = []
        for i in range(0, d + 1):
            p = d - i                                           # power of r
            if p < l + shift or (p - l - shift) % 2: continue
            c = sp.Symbol(f"c_{f}_{i}"); cf[(f, i)] = c; terms.append(c * t ** i * r ** p)
        fl[f] = sum(terms)
    P = dict(H0=fl["W"] + q * fl["K"], H2=fl["W"] + fl["K"], H1=fl["Q"], K=fl["K"], chi=fl["chi"])
    co = sm.coeffs()
    sub = {sm.al: 1, sm.a: 1, sm.ph0: 0, sm.q: q, sm.L: L, sm.kap: 1}
    rep = {sm.H0: P["H0"], sm.H1: P["H1"], sm.H2: P["H2"], sm.K: P["K"], sm.chi: P["chi"]}
    eqs = []
    if reduced:
        for e in flat_reduced_eqs(fl, t, r, q, sp.sympify(L)):
            num = sp.expand(sp.fraction(sp.together(sp.expand(e)))[0])
            if num != 0: eqs += sp.Poly(num, t, r).coeffs()
    for name in () if reduced else ("tt", "tr", "rr", "tth", "rth", "thth", "W"):
        e = co[name].xreplace({sm.al: sp.Integer(1), sm.a: sp.Integer(1), sm.ph0: sp.Integer(0), sm.q: q, sm.L: sp.sympify(L), sm.kap: sp.Integer(1)})
        e = e.subs(rep, simultaneous=True).doit()
        e = sp.expand(sp.together(e))
        num = sp.fraction(sp.together(e))[0]
        num = sp.expand(num)
        if num == 0: continue
        eqs += sp.Poly(num, t, r).coeffs()
    unknowns = list(cf.values())
    M = sp.Matrix([[sp.expand(e).coeff(u) for u in unknowns] for e in eqs]) if eqs else sp.zeros(1, len(unknowns))
    basis = M.nullspace()
    out = []
    for vec in basis:
        sol = {}
        for (f, i), c in cf.items():
            val = float(vec[unknowns.index(c)])
            sol.setdefault(f, {})[i] = val
        out.append(sol)
    return out, d


def flat_state(sol, d, g):
    """u and Pi at tau = 0 (t = -1, r = x) of a homogeneous solution"""
    N = g.N; x = g.x; U = np.zeros((4, N)); W = np.zeros((4, N))
    for fi, f in enumerate(FIELDS):
        for i, val in sol.get(f, {}).items():
            p = d - i
            term = val * (-1.0) ** i * x ** p
            U[fi] += term
            W[fi] += (-d + p) * term                             # Pi = (u_tau + x u_x) / c, u = e^(-d tau) w(x), c = 1
    return U, W


def cmd_flat():
    """planted truth, flat space: every exact solution of the stored equations with rate -l - k, k = 0..3, returns over one half echo as e^(lambda T) times itself; bar 1e-5 of the initial state"""
    bad = 0; count = 0
    xmin = float(kw.get("xmin", 0.01)); dxi = float(kw.get("dxi", 0.01)); diss = float(kw.get("diss", 0.5))
    for n in [float(v) for v in kw.get("n", "1.2,2,3").split(",")]:
        for l in (2, 3):
            bg = FlatBg(n); g = Grid(bg, l, xmin, dxi, diss=diss, mutate=MUT)
            for k in range(4):
                sols, d = flat_solutions(n, l, k)
                if not sols:
                    say(f"  n {n} l {l} k {k}: no exact solution"); continue
                U = np.zeros((4, g.N, len(sols))); W = np.zeros_like(U)
                for j, sol in enumerate(sols):
                    U[..., j], W[..., j] = flat_state(sol, d, g)
                norm0 = np.sqrt((U ** 2).sum(axis=(0, 1)) + (W ** 2).sum(axis=(0, 1)))
                U1, W1 = g.evolve(U.copy(), W.copy())
                f = np.exp(-d * g.T)
                err = np.sqrt(((U1 - f * U) ** 2).sum(axis=(0, 1)) + ((W1 - f * W) ** 2).sum(axis=(0, 1))) / norm0
                ok = err.max() <= 1e-5; bad += not ok; count += len(sols)
                say(f"  [{'ok' if ok else 'FAIL'}] flat n {n} l {l}: {len(sols)} exact solutions of rate {-d}: error at most {err.max():.1e} of the initial state (bar 1e-5)")
    say(("PASS" if not bad else f"{bad} FAILED") + f" ({count} solutions)"); return int(bad > 0 or count == 0)


# ------------------------------------------------------------------------------------------------ the pure-gauge planted truth
class GaugeCo:
    """at l = 1 no field equation gives H0 - H2 = (n - 2) K, so it is a gauge condition, and the gauge changes h = L_xi g that keep it solve the system too.  Keeping h_a,theta = 0 gives
    xi_a = -r^2 d_a sigma, and H0 - H2 - (n - 2) K = 0 becomes
        box2 sigma + (n / r) r^a d_a sigma + (n - 2) sigma / r^2 = 0
    on the background, which uses none of the stored field equations.  Here u = r sigma (regular and even at x = 0) in the slot of K; the other slots are plain waves that stay zero."""

    def __init__(s, mutate=None):
        s.m = 1.0 if mutate == "gauge" else 2.0                            # the control takes n - 1 for n - 2

    def ev(s, eq, x, q, L, v):
        al, a, al1, a1, alt, at = (v[k] for k in ("al_00", "a_00", "al_01", "a_01", "al_10", "a_10"))
        r = np.broadcast_to(x, al.shape); n = q + 1
        out = {(eq, (2, 0)): -1 / al ** 2, (eq, (0, 2)): 1 / a ** 2}
        if eq == "K":
            beta = (al1 / al - a1 / a) / a ** 2
            out[(eq, (1, 0))] = -(at / a - alt / al) / al ** 2
            out[(eq, (0, 1))] = beta + (n - 2) / (a ** 2 * r)
            out[(eq, (0, 0))] = (n - s.m) * (1 - 1 / a ** 2) / r ** 2 - beta / r + (2 - s.m) / (a * r) ** 2
        return out


def cmd_gauge():
    """the leading rates of the gauge equation: they must be rates of the full l = 1 system with both constraints kept"""
    global CENTER
    path = ARGS[1]; bg = Bg(path); keep = dict(CENTER)
    CENTER.update({"W": 0, "Q": 0, "K": -1, "chi": 0})                     # u ~ x^0 at l = 1
    xmin, dxi = float(kw.get("xmin", 0.01)), float(kw.get("dxi", 0.02))
    g = Grid(bg, 1, xmin, dxi, diss=float(kw.get("diss", 5.0)), co=GaugeCo(MUT))
    CENTER.update(keep)
    Z = start_block(g, int(kw.get("B", 16)), np.random.default_rng(int(kw.get("seed", 1))))
    for f in (0, 1, 3, 4, 5, 7):
        Z[f * g.N:(f + 1) * g.N] = 0
    out, _ = rates(g, iters=int(kw.get("iters", 60)), start=Z, B=Z.shape[1], verbose=False, nkeep=6)
    for r in out:
        r["re"] += 1.0                                                      # sigma = u / r = e^tau u / x, and h / g goes as sigma
        say(f"  gauge D {bg.D:.3f}: {r['re']:+.5f} {r['im']:.4f}i  res {r['res']:.1e}")
    if "csv" in kw:
        write_rows([[f"{bg.D:.4g}", j + 1, f"{r['re']:.6f}", f"{r['im']:.6f}", f"{r['res']:.1e}", g.N, f"{g.h:.5f}", f"{g.x[0]:.4f}", os.path.basename(path)[:-4], MUT or ""] for j, r in enumerate(out)],
                   kw["csv"], ["D", "rank", "re", "im_folded", "residual", "N", "dxi", "xmin", "state", "mutate"])
    return 0


# ------------------------------------------------------------------------------------------------ 6. runs
RATE_HEAD = ["D", "l", "rank", "re", "im_folded", "residual", "M_t", "M_r", "E_tr", "G_tt", "physical", "dre_grid", "dre_dt", "dre_xmin", "converged", "x_peak", "iters", "N", "dxi", "xmin", "steps",
             "harmonics", "coef_tail", "diss", "order", "B", "seed", "cfl", "state", "mutate"]
BAR_CONS = 1e-3            # the filter: a mode is kept if it breaks neither constraint, M_t or M_r, by more than this, else dropped (CSV column `physical` 1 or 0)
BAR_CONV = 0.01            # Re lambda moves by no more under each refinement
MARGINAL = 0.1             # a dropped mode this close to the bar asks for a finer grid
REFINE_ABOVE = -0.3        # below D = 4.5, where only the sign of Re lambda is asked for, only for Re lambda above this


def default_xmin(l, D):
    """smaller at low l and low D.  The rates hardly depend on x_min, but the constraint residual of a kept mode does, about as (x_min / X(D))^(2 l + 2) with X shrinking as D falls: at D = 3.8,
    l = 2 it is 1e-2 at x_min = 0.01 and 7e-6 at 0.003, with the same rate, and at D = 3.5 it is 2e-2 at 0.003.  So a coarse x_min would drop physical modes and hide their growth"""
    if D < 3.58:
        return 0.0015 if l <= 2 else 0.003
    if l <= 2 or (l == 3 and D < 3.63):
        return 0.003
    return 0.006 if l == 3 or D < 3.75 else 0.01


def regrid(Q, g, h):
    """a basis on the grid g taken to the grid h"""
    from scipy.interpolate import CubicSpline
    out = []
    pw = [g.l + CENTER[f] for f in FIELDS] * 2
    for f in range(8):
        F = Q[f * g.N:(f + 1) * g.N]
        G = CubicSpline(g.xi, F)(np.maximum(h.xi, g.xi[0])); G *= np.exp(pw[f] * np.minimum(h.xi - g.xi[0], 0.0))[:, None]; out.append(G)
    return np.vstack(out)


def options(bg, l):
    xmin = float(kw["xmin"]) if "xmin" in kw else default_xmin(l, bg.D)
    dxi = float(kw["dxi"]) if "dxi" in kw else min(0.02, 0.38 / max(l, 1))
    return xmin, dxi, int(kw.get("order", 6)), float(kw.get("cfl", 0.8)), float(kw.get("diss", 5.0)), int(kw.get("B", 14)), int(kw.get("seed", 1))


def kept(cons):
    """the filter"""
    return max(cons["M_t"], cons["M_r"]) <= BAR_CONS


def run(path, l, checks=True):
    """one (state, l): the leading rates with their constraint sizes, then from that subspace on a finer grid, with half the time step and with x_min halved.  While a converged mode to the right of
    every kept one breaks the constraints by no more than MARGINAL (more than the bar), the grid is refined (x_min x 0.6, dxi x 0.75), at most twice: the bar stays, only the resolution changes.
    Below D = 4.5 this is done only for a mode with Re lambda > REFINE_ABOVE"""
    bg = Bg(path); xmin, dxi, order, cfl, diss, B, seed = options(bg, l)
    g = Grid(bg, l, xmin, dxi, order, cfl, diss, MUT)
    opt = dict(B=B, iters=int(kw.get("iters", 60)), tol=float(kw.get("tol", 1e-5)), seed=seed, nkeep=int(kw.get("nkeep", 8)))
    out, Q = rates(g, **opt)
    cons = [constraint_sizes(g, r["vec"]) for r in out]
    for again in range(3):
        for r, c in zip(out, cons):
            say(f"  {r['re']:+.5f} {r['im']:.4f}i res {r['res']:.1e}  " + " ".join(f"{k} {v:.1e}" for k, v in c.items()))
        best = max((r["re"] for r, c in zip(out, cons) if kept(c)), default=-np.inf)
        near = [r for r, c in zip(out, cons) if not kept(c) and r["res"] < 1e-4 and r["re"] > max(best, -np.inf if bg.D >= 4.5 else REFINE_ABOVE) and max(c["M_t"], c["M_r"]) < MARGINAL]
        if not near or again == 2 or kw.get("refine", "1") != "1":
            break
        xmin, dxi = 0.6 * xmin, 0.75 * dxi
        say(f"  marginal at {near[0]['re']:+.5f}: again with x_min {xmin:.5f} dxi {dxi:.5f}")
        h = Grid(bg, l, xmin, dxi, order, cfl, diss, MUT)
        out, Q = rates(h, start=regrid(Q, g, h), minit=4, **opt); g = h
        cons = [constraint_sizes(g, r["vec"]) for r in out]
    others = []
    if checks:
        for name, x_, d_, c_ in (("grid", xmin, 0.75 * dxi, cfl), ("dt", xmin, dxi, 0.5 * cfl), ("xmin", 0.5 * xmin, dxi, cfl)):
            h = Grid(bg, l, x_, d_, order, c_, diss, MUT)
            o2, _ = rates(h, start=regrid(Q, g, h), minit=4, verbose=False, **{**opt, "nkeep": B})
            others.append([complex(r["re"], r["im"]) for r in o2])
            say(f"  check {name}: " + "  ".join(f"{z.real:+.5f} {z.imag:.3f}i" for z in others[-1][:4]))
    rows = []
    for j, (r, c) in enumerate(zip(out, cons)):
        z = complex(r["re"], r["im"])
        dre = [f"{min(o, key=lambda u: abs(u - z)).real - z.real:.2e}" for o in others] or ["", "", ""]
        ok = "" if not others else int(all(abs(float(v)) <= BAR_CONV for v in dre))
        phys = int(kept(c))
        rows.append([f"{bg.D:.4g}", l, j + 1, f"{r['re']:.6f}", f"{r['im']:.6f}", f"{r['res']:.1e}", *[f"{c[k]:.1e}" for k in CONS], phys, *dre, ok, f"{profile(g, r['vec']):.4f}", r["iters"], g.N, f"{g.h:.5f}",
                     f"{g.x[0]:.4f}", g.nsteps, len(g.kk), f"{g.tail:.1e}", diss, order, B, seed, cfl, os.path.basename(path)[:-4], MUT or ""])
    return rows


def write_rows(rows, path, head):
    new = not os.path.exists(path)
    with open(path, "a", newline="", encoding="utf-8") as h:
        w = csv.writer(h, lineterminator="\n")
        if new: w.writerow(head)
        w.writerows(rows)


# the states of the two harmonic counts, by D: the sampled backgrounds by light_rays.py (lift1231: raw I1231; d4hm, lowDhm, lowDvh, highm15: hp/data/lowD_states; d39b, d39c: solution 1 walked from D = 4 to 3.95, 3.9, 3.85 by hp, M = 48, 64 and 96).  The constraint residual of a
# kept mode is about 1000 times the background equations' residual, and at D <= 3.65 that is set by the sample: on 240 nodes 1.3e-6 at D = 3.55, on 400 nodes 2.8e-9.  So 400 nodes there
SETS = {"m1": {3.4: "lift1231_D3.4000_M192_nq560", 3.5: "lift1231_D3.5000_M192_nq400", 3.55: "lift1231_D3.5500_M256_nq400", 3.6: "lift1231_D3.6000_M160_nq400", 3.65: "lowDhm_D3.6500_M96_nq400",
               3.7: "highm15_D3.7000_M160_nq240", 3.8: "lift1231_D3.8000_M160_nq240", 3.85: "d39c_D3.8500_M96_nq400", 3.9: "d39c_D3.9000_M96_nq400", 3.95: "d39c_D3.9500_M96_nq400",
               4.0: "d4hm_D4.0000_M96_nq400", 5.0: "lift1231_D5.0000_M96_nq160", 6.0: "lift1231_D6.0000_M96_nq160"},
        "m3": {D: f"d39b_D{D:.4f}_M48_nq400" for D in (3.85, 3.9, 3.95)},          # a coarse state, only for how the constraint residual falls with M
        "m2": {3.4: "lift1231_D3.4000_M256_nq560", 3.5: "lift1231_D3.5000_M256_nq400", 3.55: "lift1231_D3.5500_M192_nq400", 3.6: "lowDvh_D3.6000_M128_nq400", 3.65: "lowDmac15_D3.6500_M128_nq400",
               3.7: "highm15_D3.7000_M192_nq240", 3.8: "lift1231_D3.8000_M128_nq400", 3.85: "d39b_D3.8500_M64_nq400", 3.9: "d39b_D3.9000_M64_nq400", 3.95: "d39b_D3.9500_M64_nq400",
               4.0: "d4hm_p1_D4.0000_M128_nq240", 5.0: "lift1231_D5.0000_M128_nq240"}}


def bg_path(dirs, which, D):
    for d in dirs.split(","):
        p = os.path.join(d, SETS[which][D] + ".npz")
        if os.path.exists(p): return p
    raise SystemExit(f"no background {SETS[which][D]} in {dirs}")


def cmd_merge():
    """the parts that `scan` made with one D and one l each (run side by side) into one CSV, sorted by l, D, rank"""
    rows = []
    for path in ARGS[1:]:
        with open(path, encoding="utf-8") as h:
            rows += list(csv.reader(h))[1:]
    col = {n: i for i, n in enumerate(RATE_HEAD)}
    rows.sort(key=lambda r: (int(r[col["l"]]), float(r[col["D"]]), r[col["state"]], int(r[col["rank"]])))
    if os.path.exists(kw["csv"]): os.remove(kw["csv"])
    write_rows(rows, kw["csv"], RATE_HEAD)
    return 0


def cmd_scan():
    """rates for every D in --Ds and l in --ls (l the outer loop), rows appended to --csv; a (D, l, state) already there is skipped"""
    dirs, path = ARGS[1], kw["csv"]; which = kw.get("set", "m1"); done = set()
    if os.path.exists(path):
        with open(path, encoding="utf-8") as h:
            done = {(float(r["D"]), int(r["l"]), r["state"]) for r in csv.DictReader(h)}
    for l in [int(v) for v in kw["ls"].split(",")]:
        for D in [float(v) for v in kw["Ds"].split(",")]:
            state = SETS[which][D]
            if (D, l, state) in done: continue
            write_rows(run(bg_path(dirs, which, D), l, checks=kw.get("checks", "1") == "1"), path, RATE_HEAD)
    return 0


CROSS_HEAD = ["l", "set", "grid", "D", "re", "im_folded", "M_t", "M_r", "converged", "marginal_to_the_right", "zero_between", "D_zero_linear", "D_zero_quadratic", "D_zero_cubic"]


def cmd_cross():
    """from the rate CSVs (set=path ..), for each l, harmonic count and grid (base; fine: the rate on dxi x 0.75 from dre_grid): the rightmost kept rate at each D, how many marginal rates (dropped,
    but breaking the constraints by less than 0.1, iteration residual below 1e-4) lie to its right, and where Re lambda changes sign between neighboring D: linearly, by the parabola through those two and
    the next D, and by the cubic through the four D that end there.  grid published4: the base points with the D = 4 rate replaced by the published one (TRUTHS).
    A D with a marginal rate to the right of its kept one is undecided: it gets a row but takes no part in the crossings"""
    out = []
    for spec in ARGS[1:]:
        name, path = spec.split("=", 1)
        with open(path, encoding="utf-8") as h:
            rows = [r for r in csv.DictReader(h) if not r["mutate"]]
        for l in sorted({int(r["l"]) for r in rows}):
            for grid in ("base", "fine", "published4"):
                published = [w[0] for w in TRUTHS.get((4.0, l), []) if w[4] == "published"]
                if grid == "published4" and not published: continue
                pts = []
                Ds = sorted({float(r["D"]) for r in rows if int(r["l"]) == l})
                for D in Ds:
                    here = [r for r in rows if int(r["l"]) == l and float(r["D"]) == D]
                    good = [r for r in here if r["physical"] == "1" and float(r["residual"]) < 1e-4]
                    if not good: continue
                    b = max(good, key=lambda r: float(r["re"]))
                    if grid == "fine" and not b["dre_grid"]: continue
                    re_ = float(b["re"]) + (float(b["dre_grid"]) if grid == "fine" else 0.0)
                    if grid == "published4" and D == 4.0: re_ = published[0]
                    pts.append((D, re_, b, sum(r["physical"] != "1" and float(r["re"]) > float(b["re"]) and float(r["residual"]) < 1e-4 and max(float(r["M_t"]), float(r["M_r"])) < MARGINAL for r in here)))
                use = [p_ for p_ in pts if not p_[3]]
                for D, re_, b, nd in pts:
                    zb = zl = zq = zc = ""
                    i_ = next((k for k, p_ in enumerate(use) if p_[0] == D), 0)
                    if i_ and (use[i_ - 1][1] > 0) != (re_ > 0):
                        D0, r0 = use[i_ - 1][:2]; zb = f"{D0:g}..{D:g}"; zl = D0 + (D - D0) * r0 / (r0 - re_)
                        third = use[i_ - 2] if i_ >= 2 else (use[i_ + 1] if i_ + 1 < len(use) else None)
                        if third:
                            c2 = np.polyfit([D0, D, third[0]], [r0, re_, third[1]], 2)
                            zs = [z.real for z in np.roots(c2) if abs(z.imag) < 1e-12 and D0 - 1e-9 <= z.real <= D + 1e-9]
                            zq = f"{zs[0]:.3f}" if len(zs) == 1 else ""
                        zl = f"{zl:.3f}"
                        four = use[max(0, i_ - 3):max(0, i_ - 3) + 4]
                        if len(four) == 4:
                            c3 = np.polyfit([q[0] for q in four], [q[1] for q in four], 3)
                            zs = [z.real for z in np.roots(c3) if abs(z.imag) < 1e-12 and D0 - 1e-9 <= z.real <= D + 1e-9]
                            zc = f"{zs[0]:.3f}" if len(zs) == 1 else ""
                    out.append([l, name, grid, f"{D:g}", f"{re_:.6f}", b["im_folded"], b["M_t"], b["M_r"], b["converged"], nd, zb, zl, zq, zc])
    if os.path.exists(kw["csv"]): os.remove(kw["csv"])
    write_rows(out, kw["csv"], CROSS_HEAD)
    for r in out:
        if r[10]: say(f"  l {r[0]} {r[1]} {r[2]}: Re lambda changes sign between D {r[10]}: {r[11]} (linear), {r[12] or '-'} (parabola), {r[13] or '-'} (cubic)")
    return 0


# (D, l): [(Re lambda, |Im| folded, bar on Re, bar on Im, source)].  D 6 and 5: proof/A_all_modes_scalar_grid.md (another program and gauge; its D 6 pair is real in the odd class, Im = omega here).
# D 4: Table I of Martin-Garcia and Gundlach, arXiv:gr-qc/9809059: (kappa Delta, omega Delta / 2 pi) = (-0.07, 0.3) at l = 2 and (-1.65, 1.6) at l = 3, so Re = kappa Delta / Delta and the
# frequency omega Delta / 2 pi times omega, folded.  Bars set before the runs.
TRUTHS = {(6.0, 2): [(-0.41249, 2.0878, 5e-3, 5e-3, "grid"), (-0.51209, 2.0878, 5e-3, 5e-3, "grid")], (5.0, 2): [(-0.36975, 1.1406, 5e-3, 5e-3, "grid")], (4.0, 2): [(-0.0203, 0.547, 0.02, 0.05, "published")],
          (6.0, 3): [(-1.3561, 0.7223, 1e-2, 1e-2, "grid")], (5.0, 3): [(-1.1333, 0.5366, 1e-2, 1e-2, "grid")], (4.0, 3): [(-0.479, 0.729, 0.03, 0.05, "published")]}


def cmd_truths():
    """the stored and published rates against the rows of the CSVs given (each truth that has rows of its (D, l): the nearest rate, its distance and whether the filter keeps it), and with
    --l1=CSV --gauge=CSV the constraint-keeping l = 1 rates above -0.5 against the gauge equation's, bar 1e-3.  Exits 1 on a miss"""
    rows = []
    for path in ARGS[1:]:
        with open(path, encoding="utf-8") as h:
            rows += [r for r in csv.DictReader(h)]
    bad = 0; seen = 0
    for (D, l), wants in TRUTHS.items():
        here = [r for r in rows if abs(float(r["D"]) - D) < 1e-6 and int(r["l"]) == l and float(r["residual"]) < 1e-3]
        for re_, im, bre, bim, src in wants if here else []:
            r = min(here, key=lambda r: abs(float(r["re"]) - re_) + abs(float(r["im_folded"]) - im))
            d1, d2 = float(r["re"]) - re_, float(r["im_folded"]) - im; ok = abs(d1) <= bre and abs(d2) <= bim; bad += not ok; seen += 1
            say(f"  [{'ok' if ok else 'FAIL'}] D {D:g} l {l}: {float(r['re']):+.5f} {float(r['im_folded']):.4f}i, {src} {re_:+.5f} {im:.4f}i, difference {d1:+.1e} {d2:+.1e} (bars {bre} {bim}); "
                f"M_t {r['M_t']} M_r {r['M_r']}, {'kept' if r['physical'] == '1' else 'dropped'}")
    if "l1" in kw:
        with open(kw["l1"], encoding="utf-8") as h:
            full = [r for r in csv.DictReader(h) if r["physical"] == "1" and float(r["re"]) > -0.5]
        with open(kw["gauge"], encoding="utf-8") as h:
            gauge = [(float(r["re"]), float(r["im_folded"])) for r in csv.DictReader(h)]
        for r in full:
            z = complex(float(r["re"]), float(r["im_folded"])); g = min((complex(*v) for v in gauge), key=lambda w: abs(w - z)); ok = abs(g - z) <= 1e-3
            bad += not ok; seen += 1
            say(f"  [{'ok' if ok else 'FAIL'}] D {float(r['D']):g} l 1: full system {z:.5f}, gauge equation {g:.5f}, difference {abs(g - z):.1e} (bar 1e-3)")
        if not full: bad += 1
    say(("PASS" if not bad and seen else f"{bad} FAILED") + f" ({seen} compared)"); return int(bad > 0 or not seen)


def cmd_plant():
    """the filter on planted modes whose verdict is known.  (a) flat space, n = 2, l = 2, degree l + k: exact solutions of the stored equations must be kept, and solutions of the four reduced equations
    with the stored ones' part taken out, which solve everything the grid evolves and break a constraint, must be dropped.  (b) with BG.npz L: the leading kept mode must be kept, and the same vector with a
    smooth bump of --eps (1e-2) of its size added to K must be dropped.  --eps=0 plants nothing and must fail; --mutate=chat spoils M_r and must fail"""
    bad = 0
    def judge(label, c, want):
        nonlocal bad
        ok = kept(c) == want; bad += not ok
        say(f"  [{'ok' if ok else 'FAIL'}] {label}: " + " ".join(f"{k} {v:.1e}" for k, v in c.items()) + f" -> {'kept' if kept(c) else 'dropped'} (must be {'kept' if want else 'dropped'})")

    n, l = 2.0, 2
    bg = FlatBg(n); g = Grid(bg, l, 0.01, 0.02, diss=0.5, mutate=MUT)
    for k in (1, 2):
        stored, d = flat_solutions(n, l, k); red, _ = flat_solutions(n, l, k, reduced=True)
        vec = lambda sol: np.concatenate([v.ravel() for v in flat_state(sol, d, g)])
        S = np.array([vec(v) for v in stored]).T; R = np.array([vec(v) for v in red]).T
        for j_ in range(S.shape[1]):
            judge(f"flat rate {-d}, exact solution {j_ + 1}", constraint_sizes(g, S[:, j_]), True)
        Q_ = np.linalg.qr(S)[0]; extra = R - Q_ @ (Q_.T @ R)
        u_, sv, _ = np.linalg.svd(extra, full_matrices=False)
        nv = int((sv > 1e-8 * sv[0]).sum()) if len(sv) and sv[0] > 0 else 0
        say(f"  flat rate {-d}: {len(red)} solutions of the reduced equations, {len(stored)} of the stored ones, {nv} that break a constraint")
        if nv == 0: bad += 1
        for j_ in range(min(nv, 2)):
            judge(f"flat rate {-d}, planted violation {j_ + 1}", constraint_sizes(g, u_[:, j_]), False)
    if len(ARGS) > 2:
        bg = Bg(ARGS[1]); l = int(ARGS[2]); xmin, dxi, order, cfl, diss, B, seed = options(bg, l)
        g = Grid(bg, l, xmin, dxi, order, cfl, diss, MUT)
        out, _ = rates(g, B=B, iters=int(kw.get("iters", 20)), seed=seed, verbose=False, nkeep=8)
        for r in out:
            c = constraint_sizes(g, r["vec"])
            if kept(c): break
        else:
            say("  [FAIL] no mode is kept"); return 1
        v = r["vec"].copy(); N = g.N; size = np.abs(v[2 * N:3 * N]).max()
        eps = float(kw.get("eps", 1e-2))
        judge(f"mode {r['re']:+.5f} {r['im']:.4f}i", c, True)
        v[2 * N:3 * N] += eps * size * (g.x / 0.5) ** l * np.exp(-((g.x - 0.5) / 0.2) ** 2)
        judge(f"the same with {eps:g} added to K", constraint_sizes(g, v), False)
    say("PASS" if not bad else f"{bad} FAILED"); return int(bad > 0)


if __name__ == "__main__":
    cmd = ARGS[0]
    if cmd == "eqs": sys.exit(cmd_eqs())
    if cmd == "bg": sys.exit(cmd_bg())
    if cmd == "mms": sys.exit(cmd_mms())
    if cmd == "flat": sys.exit(cmd_flat())
    if cmd == "plant": sys.exit(cmd_plant())
    if cmd == "truths": sys.exit(cmd_truths())
    if cmd == "cross": sys.exit(cmd_cross())
    if cmd == "gauge": sys.exit(cmd_gauge())
    if cmd == "scan": sys.exit(cmd_scan())
    if cmd == "merge": sys.exit(cmd_merge())
    if cmd == "rates":
        rows = run(ARGS[1], int(ARGS[2]), checks=kw.get("checks", "1") == "1")
        if "csv" in kw: write_rows(rows, kw["csv"], RATE_HEAD)
        sys.exit(0)
    raise SystemExit(f"unknown command {cmd}")
