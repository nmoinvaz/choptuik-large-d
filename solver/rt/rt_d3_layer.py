"""The layer at the centre of the branch toward D = 3 (issues #1195, #1328): fields between the nodes of a state, the shape of the
layer against eps, the size of each term of each row in it, and the identity int (s2 - s3) dxi = 2 mu ln(H1 / mu).

    python3 solver/rt/rt_d3_layer.py land STATE.rts ...            integrator against the stored nodes (exit 1 above 1e-8)
    python3 solver/rt/rt_d3_layer.py shape solver/rt/data/rt_d3_layer_shape.csv STATE.rts ...   the shape table (the CSV)
    python3 solver/rt/rt_d3_layer.py exps solver/rt/data/rt_d3_layer_shape.csv                  local exponents between neighbouring eps
    python3 solver/rt/rt_d3_layer.py collapse|terms|reduce|identity|outer|strip STATE.rts ...    the checks of notes/LOW_D_LAYER.md
    python3 solver/rt/rt_d3_layer.py plot solver/rt/data/rt_d3_layer_collapse.svg STATE.rts ...  the figure

The STATE files are the walk's states (M 128, W form, eps 0.0332 to 0.0026, and two in the old form, `D hi lo` with w in the first
field), not in this repository. Each check exits 1 when it fails; `--mutate=` breaks one input of each on purpose and must exit 1:
land: coef (a coefficient of the T_4 row), series (of the series' R_2), tol (a tolerance of 1e-15); collapse: widths (the widths of the
first eps for all); reduce: reduced (the s_2^2 term of the layer's rows dropped); identity: identity (the sign of s_3 flipped); outer: outer
(W = a / xi planted). Needs numpy and scipy; no 80-bit np.longdouble.

A state holds, on M points t_j = 2 pi j / M, d_i(t, 0) (i = 2, 3, 4), then at each node W = eps w, s_2, d_2, s_3, d_3, s_4, d_4, then
omega_2^+, omega_2^-, omega_3^-, omega_4^- at xi = 1, then mu (rt_shoot.py). A file in the old form (`D hi lo`, w in the first field)
is converted (W = eps w, eps = sqrt(D - 3)). The rows are those of solver/rt/shoot/src/eqs.rs in W and eps
(solver/rt/rt_shoot_weqs_check.py); here they are written again in numpy, with the t-derivative spectral (periodic fields:
integer wavenumbers, Nyquist mode dropped; omega_4 antiperiodic: half-integers) and a Runge-Kutta step in xi (scipy DOP853) or
the series at the centre.
"""
import csv
import os
import sys

import numpy as np
from scipy.integrate import solve_ivp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rt_shoot as rs

mut = next((a.split("=")[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
NAMES = ["W", "s2", "d2", "s3", "d3", "s4", "d4"]
LAND_TOL = 1e-8  # fixed before any run: max |integrated - stored| over t, relative to the field's max |.| at that node


def state(path):
    with open(path) as f:
        f.readline()
        old = f.readline().split()
    h, zz = rs.read(path, W=True)
    M, K = h["M"], len(h["nodes"])
    z = zz.sum(axis=0) if zz.ndim > 1 else zz
    if h["wvars"]:
        eps = float(h["eps"])
    else:
        eps = float(np.sqrt((float(old[1]) + float(old[2])) - 3.0))
    F = z[3 * M:3 * M + 7 * M * K].reshape(K, 7, M).copy()
    if not h["wvars"]:
        F[:, 0, :] *= eps
    return dict(eps=eps, mu=float(z[-1]), M=M, nodes=list(h["nodes"]), d0=z[:3 * M].reshape(3, M), F=F, tail=z[3 * M + 7 * M * K:-1].reshape(4, M), path=path)


def dmats(M):
    """t-derivative matrices on t_j = 2 pi j / M: periodic (integer k, Nyquist dropped) and antiperiodic (half-integer k)"""
    t = 2 * np.pi * np.arange(M) / M
    k = np.fft.fftfreq(M, 1.0 / M)
    kp = k.copy()
    kp[M // 2] = 0.0
    E = np.eye(M)
    Dp = np.fft.ifft(1j * kp[:, None] * np.fft.fft(E, axis=0), axis=0).real
    g = E * np.exp(-0.5j * t)[:, None]
    Da = (np.exp(0.5j * t)[:, None] * np.fft.ifft(1j * (k + 0.5)[:, None] * np.fft.fft(g, axis=0), axis=0)).real
    return Dp, Da


class Rows:
    """the rows in W and eps; `m` is the mutation (a coefficient changed by 1e-3 in one row)"""

    def __init__(self, eps, mu, M, m=None):
        self.eps, self.mu, self.M, self.m = eps, mu, M, m
        self.Dp, self.Da = dmats(M)

    def dt(self, y):
        """t-derivative of the stack y (7, M) (fields in the order NAMES) or of a (n, M) stack of periodic / antiperiodic fields"""
        out = np.empty_like(y)
        out[:5] = y[:5] @ self.Dp.T
        out[5:] = y[5:] @ self.Da.T
        return out

    def quad(self, y):
        """R1t, R2, R3, R4 and the sources T2, T3, T4 without the factor xi R / (2 mu) in the xi-dependent part: (R1t, R2, R3, R4)"""
        eps, n2 = self.eps, 1 + self.eps**2
        W, s2, d2, s3, d3, s4, d4 = y
        R1 = 2 * eps * W**2 + 2 * eps**3 * d2**2 - 4 * n2 * W * s2 + 4 * s3 * W + 4 * eps * d3 * d2 - 2 * eps * (s4**2 + d4**2)
        R2 = W**2 - 2 * eps * W * s2 - s2**2 + n2 * d2**2
        R3 = eps * W * s2 - W**2 / 2 - eps**2 * d2**2 / 2 - (s4**2 - d4**2) / 2
        R4 = s4 * s2 - d4 * d2
        return R1, R2, R3, R4

    def terms(self, x, y):
        """every term of every row at xi = x: dict name -> array; the rows are
        xi (1-x^2) s_i' = x^2 Ls_i + x Ld_i - T_i;  d_i' = s_i + x s_i' + s_it/mu;  x W' = -n2 W - x R1t / (8 mu)"""
        eps, mu = self.eps, self.mu
        n2 = 1 + eps**2
        k4 = 1.001 if self.m == "coef" else 1.0
        yt = self.dt(y)
        W, s2, d2, s3, d3, s4, d4 = y
        R1, R2, R3, R4 = self.quad(y)
        T = {
            2: (2 * eps * W, 2 * s2, x * R2 / (2 * mu)),
            3: (-eps * n2 * W, 0 * W, n2 * x * R3 / (2 * mu)),
            4: (0 * W, k4 * n2 * s4, -n2 * x * R4 / (2 * mu)),
        }
        return yt, T, (R1, R2, R3, R4)

    def rhs_reduced(self, x, flat):
        """the rows of the layer: eps = 0, W = 0, the terms x^2 L s and x d (no t-derivative) and the s_i and x s_i' of the rows of d_i
        left out. In X = xi / mu: dX d_i = d_t s_i, X dX s_i = X d_t d_i - (linear) + (quadratic), the same system for every mu and eps.
        `mut` = reduced: also drops the quadratic term s_2^2 (a control)"""
        mu = self.mu
        y = flat.reshape(7, self.M).copy()
        y[0] = 0.0
        yt = self.dt(y)
        W, s2, d2, s3, d3, s4, d4 = y
        q = x / (2 * mu)
        out = np.zeros_like(y)
        k = 0.0 if self.m == "reduced" else 1.0
        out[1] = (x * yt[2] / mu - 2 * s2 - q * (-k * s2**2 + d2**2)) / x
        out[3] = (x * yt[4] / mu - q * (-(s4**2 - d4**2) / 2)) / x
        out[5] = (x * yt[6] / mu - s4 + q * (s4 * s2 - d4 * d2)) / x
        for s_, d_ in ((1, 2), (3, 4), (5, 6)):
            out[d_] = yt[s_] / mu
        return out.ravel()

    def rhs(self, x, flat):
        eps, mu = self.eps, self.mu
        n2 = 1 + eps**2
        y = flat.reshape(7, self.M)
        yt, T, R = self.terms(x, y)
        out = np.empty_like(y)
        out[0] = (-n2 * y[0] - x * R[0] / (8 * mu)) / x
        for i, (s, d) in zip((2, 3, 4), ((1, 2), (3, 4), (5, 6))):
            Ls, Ld = y[s] + yt[s] / mu, y[d] + yt[d] / mu
            Ti = sum(T[i])
            out[s] = (x * x * Ls + x * Ld - Ti) / (x * (1 - x * x))
            out[d] = y[s] + x * out[s] + yt[s] / mu
        return out.ravel()


def series(st, rows, kc=80, mutate=None):
    """the series at xi = 0 from d_i(t, 0): coefficient arrays C[f][n] (n = 0..kc), f in NAMES' order"""
    eps, mu, M = st["eps"], st["mu"], st["M"]
    n2 = 1 + eps**2
    C = np.zeros((7, kc + 1, M))
    C[2, 0], C[4, 0], C[6, 0] = st["d0"]
    Dp, Da = rows.Dp, rows.Da
    dt = lambda a, anti: a @ (Da if anti else Dp).T
    anti = [False] * 5 + [True] * 2

    def quadsum(m):
        """the coefficient m of R1t, R2, R3, R4 (m even), from the series coefficients"""
        P = lambda a, b: sum(C[a, j] * C[b, m - j] for j in range(m + 1))
        W2, Ws2, s22, d22, s3W, d3d2 = P(0, 0), P(0, 1), P(1, 1), P(2, 2), P(3, 0), P(4, 2)
        s42, d42, s4s2, d4d2 = P(5, 5), P(6, 6), P(5, 1), P(6, 2)
        R1 = 2 * eps * W2 + 2 * eps**3 * d22 - 4 * n2 * Ws2 + 4 * s3W + 4 * eps * d3d2 - 2 * eps * (s42 + d42)
        R2 = W2 - 2 * eps * Ws2 - s22 + n2 * d22
        R3 = eps * Ws2 - W2 / 2 - eps**2 * d22 / 2 - (s42 - d42) / 2
        R4 = s4s2 - d4d2
        return R1, R2, R3, R4

    for n in range(1, kc + 1, 2):
        R1, R2, R3, R4 = quadsum(n - 1)
        Wn = -R1 / (8 * mu * (n + n2))
        C[0, n] = Wn
        Ld = lambda f: C[f, n - 1] + dt(C[f, n - 1], anti[f]) / mu
        Ls = lambda f: (C[f, n - 2] + dt(C[f, n - 2], anti[f]) / mu) if n >= 2 else 0.0
        pr = lambda f: (n - 2) * C[f, n - 2] if n >= 2 else 0.0
        C[1, n] = (pr(1) + Ls(1) + Ld(2) - 2 * eps * Wn - (1.001 if mut == "series" else 1.0) * R2 / (2 * mu)) / (n + 2)
        C[3, n] = (pr(3) + Ls(3) + Ld(4) + eps * n2 * Wn - n2 * R3 / (2 * mu)) / n
        C[5, n] = (pr(5) + Ls(5) + Ld(6) + n2 * R4 / (2 * mu)) / (n + n2)
        if n + 1 <= kc:
            for s, d in ((1, 2), (3, 4), (5, 6)):
                C[d, n + 1] = C[s, n] + dt(C[s, n], anti[s]) / ((n + 1) * mu)
    return C


def at(C, x):
    """the fields (7, M) at xi = x from the series C, and the size of the last two terms"""
    p = x ** np.arange(C.shape[1])
    return np.einsum("fnm,n->fm", C, p), np.abs(C[:, -2:, :]).max() * x ** (C.shape[1] - 2)


def integrate(rows, y0, xs, rtol=1e-13, atol=1e-15):
    """the fields at each xi of xs (increasing), from y0 at xs[0]"""
    sol = solve_ivp(rows.rhs, (xs[0], xs[-1]), y0.ravel(), method="DOP853", t_eval=xs, rtol=rtol, atol=atol)
    assert sol.success, sol.message
    return sol.y.T.reshape(len(xs), 7, rows.M)


XS = np.r_[np.linspace(0.0, 0.1, 41)[:-1], np.linspace(0.1, 0.925, 166)]  # the xi grid of the maps; series for xi <= XSER
XSER = 0.03


def fieldmap(st, kc=100, xs=XS, rtol=1e-12):
    """the seven fields on the grid xs (nx, 7, M): the series up to XSER, then Runge-Kutta from there. Also the series (for its radius)"""
    rows = Rows(st["eps"], st["mu"], st["M"])
    C = series(st, rows, kc)
    xa, xb = xs[xs <= XSER], xs[xs > XSER]
    A = np.array([at(C, x)[0] for x in xa])
    y0 = at(C, XSER)[0]
    B = integrate(rows, y0, np.r_[XSER, xb], rtol=rtol, atol=1e-14)[1:]
    return np.concatenate([A, B]), C


TF = 1024  # the t grid of the peak search


def fine(F):
    """the seven fields (nx, 7, M) on the fine t grid: (TF, nx, 7)"""
    tf = 2 * np.pi * np.arange(TF) / TF
    return np.stack([rs.fourier(F[:, i, :].T, tf, i >= 5) for i in range(7)], axis=-1)


def cross(x, g, j, level, step):
    """the coordinate x between j and the first place going in direction step where g falls below level (linear interpolation); None
    when g stays above it to the end of the array"""
    k = j
    while 0 <= k + step < len(g):
        if g[k + step] < level:
            a, b = g[k], g[k + step]
            return x[k] + (x[k + step] - x[k]) * (a - level) / (a - b)
        k += step
    return None


def width_t(g):
    """full width at half height of the periodic profile g (peak at its argmax, level max/2, no baseline); 2 pi if it never falls below"""
    j = int(np.argmax(g))
    r = np.roll(g, len(g) // 2 - j)
    x = 2 * np.pi * np.arange(len(g)) / len(g)
    lo, hi = cross(x, r, len(g) // 2, g[j] / 2, -1), cross(x, r, len(g) // 2, g[j] / 2, +1)
    return 2 * np.pi if lo is None or hi is None else hi - lo


def shape_state(path, xs=XS):
    """the state's Delta, the radius of its series, and for each field the peak of |f| over (t, xi) (xi on the grid xs): t_star, xi_star,
    height, hw_t (half the full width in t at xi*, at half height, no baseline) and hw_out, hw_in (the distances in xi from xi* to
    where f falls below half its peak along t = t*, outward and inward; None if it does not)"""
    st = state(path)
    F, C = fieldmap(st)
    G = fine(F)
    tf = 2 * np.pi * np.arange(TF) / TF
    delta = 4 * np.pi * st["mu"] + 2 * np.pi * st["d0"][1].mean()
    # the series' radius: the median over even orders 40..60 of (largest |coefficient|)^(-1/n)
    rho = float(np.median([np.abs(C[:, n, :]).max() ** (-1.0 / n) for n in range(40, 61, 2)]))
    out = []
    for i, nm in enumerate(NAMES):
        a = np.abs(G[:, :, i])
        jt, ix = np.unravel_index(a.argmax(), a.shape)
        sg = np.sign(G[jt, ix, i])
        gm, g0, gp = (sg * G[(jt + d) % TF, ix, i] for d in (-1, 0, 1))
        tst = tf[jt] + 0.5 * (gm - gp) / (gm - 2 * g0 + gp) * (2 * np.pi / TF)
        gx = sg * G[jt, :, i]
        up, dn = cross(xs, gx, ix, gx[ix] / 2, +1), cross(xs, gx, ix, gx[ix] / 2, -1)
        out.append(dict(field=nm, t_star=tst % (2 * np.pi), xi_star=xs[ix], height=sg * a[jt, ix], hw_t=width_t(sg * G[:, ix, i]) / 2,
                        hw_out=None if up is None else up - xs[ix], hw_in=None if dn is None else xs[ix] - dn,
                        tline=sg * G[:, ix, i], xline=gx))
    return st, delta, rho, out


def row_terms(rows, x, y):
    """every term of every row at xi = x for the fields y (7, M): dict row -> {term name: array}. Rows s_i: the terms of the right side
    of xi (1 - xi^2) s_i' = ..., with the left side 'lhs'; rows d_i: the terms of d_i' = s_i + xi s_i' + s_it / mu; row W: of xi W'"""
    eps, mu = rows.eps, rows.mu
    n2 = 1 + eps**2
    yt = rows.dt(y)
    W, s2, d2, s3, d3, s4, d4 = y
    out = {}
    q = x / (2 * mu)
    out["s2"] = {"x2 s": x * x * s2, "x2 s_t/mu": x * x * yt[1] / mu, "x d": x * d2, "x d_t/mu": x * yt[2] / mu, "-2 eps W": -2 * eps * W, "-2 s2": -2 * s2,
                 "-q W2": -q * W**2, "+q 2 eps W s2": q * 2 * eps * W * s2, "+q s2^2": q * s2**2, "-q n2 d2^2": -q * n2 * d2**2}
    out["s3"] = {"x2 s": x * x * s3, "x2 s_t/mu": x * x * yt[3] / mu, "x d": x * d3, "x d_t/mu": x * yt[4] / mu, "+eps n2 W": eps * n2 * W,
                 "-q n2 eps W s2": -q * n2 * eps * W * s2, "+q n2 W2/2": q * n2 * W**2 / 2, "+q n2 eps2 d2^2/2": q * n2 * eps**2 * d2**2 / 2,
                 "+q n2 s4^2/2": q * n2 * s4**2 / 2, "-q n2 d4^2/2": -q * n2 * d4**2 / 2}
    out["s4"] = {"x2 s": x * x * s4, "x2 s_t/mu": x * x * yt[5] / mu, "x d": x * d4, "x d_t/mu": x * yt[6] / mu, "-n2 s4": -n2 * s4,
                 "+q n2 s4 s2": q * n2 * s4 * s2, "-q n2 d4 d2": -q * n2 * d4 * d2}
    out["W"] = {"-n2 W": -n2 * W, "-x/(8mu) 2 eps W2": -x / (8 * mu) * 2 * eps * W**2, "-x/(8mu) 2 eps3 d2^2": -x / (8 * mu) * 2 * eps**3 * d2**2,
                "+x/(8mu) 4 n2 W s2": x / (8 * mu) * 4 * n2 * W * s2, "-x/(8mu) 4 s3 W": -x / (8 * mu) * 4 * s3 * W,
                "-x/(8mu) 4 eps d3 d2": -x / (8 * mu) * 4 * eps * d3 * d2, "+x/(8mu) 2 eps s4^2": x / (8 * mu) * 2 * eps * s4**2,
                "+x/(8mu) 2 eps d4^2": x / (8 * mu) * 2 * eps * d4**2}
    f = rows.rhs(x, y.ravel()).reshape(7, -1)
    for i, (s, d) in enumerate(((1, 2), (3, 4), (5, 6))):
        out["d" + "234"[i]] = {"s": y[s], "x s'": x * f[s], "s_t/mu": yt[s] / mu}
    return out, f


def layer_window(sh, e, nx=2.0, nt=2.0, xs=XS):
    """the layer's window of d3: xi <= nx hw_out and |t - t*| <= nt hw_t (boolean arrays over xi and over t_j)"""
    o = sh[e]["d3"]
    M = 128
    t = 2 * np.pi * np.arange(M) / M
    dt = np.abs((t - o["t_star"] + np.pi) % (2 * np.pi) - np.pi)
    return xs <= nx * o["hw_out"], dt <= nt * o["hw_t"]


def term_table(path, sh, drop=()):
    """for each row the largest |term| over the layer's window, relative to the largest term of the row there, at one state; and the
    miss of the reduced rows (the terms in `drop` left out of the right sides) in s_i', d_i', W'"""
    st = state(path)
    rows = Rows(st["eps"], st["mu"], st["M"])
    F, _ = fieldmap(st)
    wx, wt = layer_window(sh, st["eps"])
    big, red = {}, {}
    xs = XS
    for ix in np.nonzero(wx & (xs > 0))[0]:
        T, f = row_terms(rows, xs[ix], F[ix])
        for r, d in T.items():
            for k, v in d.items():
                big.setdefault(r, {}).setdefault(k, 0.0)
                big[r][k] = max(big[r][k], np.abs(v[wt]).max())
    return st, big



def reduction(path, sh):
    """the rows of the layer against the full rows on the layer's window: the largest |reduced - full| of each of s_i', d_i' over the
    window, relative to the largest |full| there; and the reduced rows integrated from xi = 0.01 to 0.1 against the full fields (relative
    largest miss per field, to the largest of the field on [0.01, 0.1] and the window of t)"""
    st = state(path)
    eps, M = st["eps"], st["M"]
    rows = Rows(eps, st["mu"], M, "reduced" if mut == "reduced" else None)
    F, _ = fieldmap(st)
    wx, wt = layer_window(sh, eps)
    wx = wx & (XS > 0)
    miss, ref = np.zeros(7), np.zeros(7)
    for ix in np.nonzero(wx)[0]:
        a = rows.rhs(XS[ix], F[ix].ravel()).reshape(7, M)[:, wt]
        b = rows.rhs_reduced(XS[ix], F[ix].ravel()).reshape(7, M)[:, wt]
        miss = np.maximum(miss, np.abs(a - b).max(axis=1))
        ref = np.maximum(ref, np.abs(a).max(axis=1))
    # the integration of the reduced rows: from the full fields at xi = 0.01 to the window's edge
    i0, i1 = int(np.argmin(abs(XS - 0.01))), np.nonzero(wx)[0].max()
    xs = XS[i0:i1 + 1]
    sol = solve_ivp(rows.rhs_reduced, (xs[0], xs[-1]), F[i0].ravel(), method="DOP853", t_eval=xs, rtol=1e-11, atol=1e-13)
    Y = sol.y.T.reshape(len(xs), 7, M)
    e = np.abs(Y - F[i0:i1 + 1])[:, :, wt].max(axis=(0, 2)) / np.abs(F[i0:i1 + 1])[:, :, wt].max(axis=(0, 2))
    return eps, miss / ref, e, xs[-1]


def identity(path, xs=XS):
    """int_0^xi (s2 - s3) dxi' and 2 mu ln(H / mu), H = mu + xi (W / eps - s2) / 2, at each t_j, for every xi of the map: returns the
    cumulative integral L (nx, M) and R (nx, M); `mut` = identity flips the sign of s3 in the integrand"""
    from scipy.integrate import cumulative_simpson
    st = state(path)
    F, _ = fieldmap(st, xs=xs)
    eps, mu = st["eps"], st["mu"]
    sg = -1.0 if mut == "identity" else 1.0
    L = cumulative_simpson(F[:, 1, :] - sg * F[:, 3, :], x=xs, axis=0, initial=0)
    H = mu + xs[:, None] * (F[:, 0, :] / eps - F[:, 1, :]) / 2
    with np.errstate(all="ignore"):
        R = 2 * mu * np.log(H / mu)
    return st, L, R, H


def land(path, kc=80):
    """integrate from the series (the first node) and from each node to the next; the miss at each node"""
    st = state(path)
    eps, M, nodes = st["eps"], st["M"], st["nodes"]
    rows = Rows(eps, st["mu"], M, "coef" if mut == "coef" else None)
    C = series(st, rows, kc)
    y, tail = at(C, nodes[0])
    res = [("series->%.3g" % nodes[0], np.abs(y - st["F"][0]).max(axis=1) / np.abs(st["F"][0]).max(axis=1), tail)]
    for k in range(len(nodes) - 1):
        y0 = st["F"][k]
        out = integrate(rows, y0, np.array([nodes[k], nodes[k + 1]]))[-1]
        res.append(("%.3g->%.3g" % (nodes[k], nodes[k + 1]), np.abs(out - st["F"][k + 1]).max(axis=1) / np.abs(st["F"][k + 1]).max(axis=1), 0.0))
    return st, res


COLS = ["eps", "D_minus_3", "M", "Delta", "mu", "series_radius", "field", "t_star", "xi_star", "height", "hw_t", "hw_xi_out", "hw_xi_in", "source"]


def shape_table(files, out):
    rows = []
    for p in files:
        st, delta, rho, fl = shape_state(p)
        for o in fl:
            f = lambda v: "" if v is None else f"{v:.6g}"
            rows.append([repr(st["eps"]), f"{st['eps'] ** 2:.9g}", st["M"], repr(float(delta)), repr(st["mu"]), f"{rho:.5g}", o["field"], f"{o['t_star']:.5g}",
                         f"{o['xi_star']:.5g}", f"{o['height']:.6g}", f(o["hw_t"]), f(o["hw_out"]), f(o["hw_in"]), os.path.basename(p)])
    rows.sort(key=lambda r: (-float(r[0]), NAMES.index(r[6])))
    with open(out, "w", newline="") as o:
        w = csv.writer(o)
        w.writerow(COLS)
        w.writerows(rows)
    print(f"{len(rows)} rows to {out}")


def read_table(path):
    with open(path) as f:
        return list(csv.DictReader(f))


UG = np.linspace(-3, 3, 121)  # the scaled coordinate of the collapse


def scaled_t(o, w):
    """the t-profile of field o at its xi*, as v = f hw_t(w) against u = (t - t*) / hw_t(w): on UG"""
    tf = 2 * np.pi * np.arange(TF) / TF
    d = (tf - o["t_star"] + np.pi) % (2 * np.pi) - np.pi
    k = np.argsort(d)
    return np.interp(UG, d[k] / w["hw_t"], o["tline"][k] * w["hw_t"])


def scaled_x(o, w, xs=XS):
    """the xi-profile of field o at its t*: v = f hw_out(w) against u = (xi - xi*) / hw_out(w) (xi from 0, so u = xi / hw_out for the
    fields with xi* = 0), on the part of UG the data cover"""
    return np.interp(UG, (xs - o["xi_star"]) / w["hw_out"], o["xline"] * w["hw_out"], left=np.nan, right=np.nan)


def spread(curves, i0):
    """the largest and the rms distance of the curves from their mean over the u where all are defined, relative to the mean at
    the peak (index i0 of UG)"""
    c = np.array(curves)
    ok = ~np.isnan(c).any(axis=0)
    m = c[:, ok].mean(axis=0)
    ref = np.abs(c[:, i0].mean())
    d = np.abs(c[:, ok] - m)
    return d.max() / ref, np.sqrt((d**2).mean()) / ref


def collapse(shapes, sel, field, wfield=None):
    """spread of the t- and xi-profiles of `field` scaled with the widths of `wfield` (default itself), over the eps of sel;
    shapes: eps -> {field: dict}"""
    wfield = wfield or field
    ct = [scaled_t(shapes[e][field], shapes[e][wfield]) for e in sel]
    cx = [scaled_x(shapes[e][field], shapes[e][wfield]) for e in sel]
    return spread(ct, 60), spread(cx, 60)


def pick(eps, n=12, lo=0.0332, hi=0.00247):
    """n of the eps, the ones nearest to a geometric grid from lo to hi"""
    return [min(eps, key=lambda e: abs(np.log(e / t))) for t in np.geomspace(lo, hi, n)]


def table_get(R, e, f, k):
    for r in R:
        if abs(float(r["eps"]) - e) < 1e-15 and r["field"] == f:
            return float(r[k]) if r[k] else float("nan")


def local_exponents(R, sel, f, k):
    """d ln|q| / d ln eps between neighbouring eps of sel (q = quantity k of field f); nan when q is zero"""
    v = np.array([table_get(R, e, f, k) for e in sel])
    with np.errstate(all="ignore"):
        return v, np.log(np.abs(v[1:] / v[:-1])) / np.log(np.array(sel[1:]) / np.array(sel[:-1]))


def exps(path, n=12):
    R = read_table(path)
    sel = pick(sorted({float(r["eps"]) for r in R}, reverse=True), n)
    print("eps", " ".join(f"{e:.5f}" for e in sel))
    for f in NAMES:
        for k in ("height", "hw_t", "hw_xi_out", "xi_star"):
            v, ex = local_exponents(R, sel, f, k)
            print(f"{f:3s} {k:10s} " + " ".join(f"{x:7.3f}" for x in ex) + f"   overall {np.log(abs(v[-1] / v[0])) / np.log(sel[-1] / sel[0]):7.3f}")
    print("d3: height * hw_t and height * hw_xi_out (a scale-invariant layer keeps both constant)")
    for k in ("hw_t", "hw_xi_out"):
        h = np.array([table_get(R, e, "d3", "height") for e in sel])
        w = np.array([table_get(R, e, "d3", k) for e in sel])
        print(f"  {k:10s} " + " ".join(f"{x:7.3f}" for x in h * w))
    sg = [float(next(r["series_radius"] for r in R if abs(float(r["eps"]) - e) < 1e-15)) for e in sel]
    print("series radius in xi " + " ".join(f"{x:7.4f}" for x in sg) + f"   overall exponent {np.log(sg[-1] / sg[0]) / np.log(sel[-1] / sel[0]):.3f}")
    return sel


def shapes_of(files):
    sh = {}
    for p in files:
        st, delta, rho, out = shape_state(p)
        sh[st["eps"]] = {o["field"]: o for o in out}
    return sh


def collapse_check(files, tol=0.2, factor=2.0):
    """the collapse of d3 (the layer's field) over the four eps of the 12-point selection below 0.0055 (`spaced`) and over the four
    lowest eps (`lowest`). Pass: the largest spread over the spaced four is below tol in t and in xi. The control: the widths of W
    and of s2 (fields that differ) give a spread at least `factor` times larger in t. `--mutate=widths` scales every curve with the
    widths of the first eps of its four, which must fail the pass criterion"""
    sh = shapes_of(files)
    eps = sorted(sh, reverse=True)
    sel = pick(eps)
    groups = {"spaced": sel[-4:], "lowest": eps[-4:]}
    bad = 0
    if mut == "widths":
        for g in sel[-4:]:
            sh[g]["d3"] = dict(sh[g]["d3"], hw_t=sh[sel[-4]]["d3"]["hw_t"], hw_out=sh[sel[-4]]["d3"]["hw_out"])
    print("four eps:", {k: [round(e, 5) for e in v] for k, v in groups.items()})
    for gname, S in groups.items():
        for f in ("d3", "W", "s3"):
            (tm, tr), (xm, xr) = collapse(sh, S, f)
            print(f"  {gname:7s} {f:3s} own widths: t max {tm:.3f} rms {tr:.3f}   xi max {xm:.3f} rms {xr:.3f}")
    S = groups["spaced"]
    (tm, tr), (xm, xr) = collapse(sh, S, "d3")
    ok = tm < tol and xm < tol
    print(f"pass (own spread in t and xi below {tol}): {tm:.3f}, {xm:.3f} -> {'ok' if ok else 'FAIL'}")
    bad += not ok
    for w in ("W", "s2", "s3", "s4", "d4"):
        (tw, _), (xw, _) = collapse(sh, S, "d3", w)
        print(f"  control: d3 with the widths of {w:2s}: t max {tw:.3f} ({tw / tm:.2f}x)   xi max {xw:.3f} ({xw / xm:.2f}x)")
        if w in ("W", "s2"):
            bad += tw < factor * tm
    print(f"control (W, s2 widths worse in t by {factor}x): {'ok' if not bad or ok else 'FAIL'}")
    return bad, sh, sel


def reduction_check(files, sh, tol=0.25):
    """the reduced rows (the layer's) against the full rows over the window; pass: every field's miss at the lowest eps is below tol,
    both in the rows and in the integration from xi = 0.01, and d3's miss of the rows at the lowest eps is below its miss at the highest"""
    res = [reduction(p, sh) for p in files]
    res.sort(key=lambda r: -r[0])
    for eps, m, e, xe in res[:1] + res[-1:]:
        print(f"  eps {eps:.5f} (window to xi {xe:.3f}) rows' miss [s2 d2 s3 d3 s4 d4] {np.round(m[1:], 3)}  integrated {np.round(e[1:], 3)}")
    ok = res[-1][1][1:].max() < tol and res[-1][2][1:].max() < tol and res[-1][1][4] < res[0][1][4]
    print(f"pass (largest miss at the lowest eps < {tol}; d3's rows' miss falls): {'ok' if ok else 'FAIL'}")
    return not ok


def identity_check(files, tol=1e-4):
    """int_0^xi (s2 - s3) = 2 mu ln (H / mu) at every t and every xi of the map (xi <= 0.925) for each state; pass: |L - R| < tol.
    Prints the mean over t of L at some xi and, for the lowest and the highest eps, the growth of L by xi interval"""
    out = {}
    worst = 0.0
    for p in files:
        st, Lc, R, H = identity(p)
        worst = max(worst, np.nanmax(np.abs(Lc - R)))
        out[st["eps"]] = Lc.mean(axis=1)
    e = sorted(out, reverse=True)
    cuts = [0, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.925]
    idx = [int(np.argmin(abs(XS - c))) for c in cuts]
    print(f"  max |L - R| over all states, t, xi: {worst:.2e}")
    print("  xi            " + " ".join(f"{c:6.3f}" for c in cuts[1:]))
    for k in (e[0], e[-1]):
        print(f"  eps {k:.5f} L(xi) " + " ".join(f"{out[k][i]:6.3f}" for i in idx[1:]))
    d = np.diff(out[e[-1]][idx] - out[e[0]][idx])
    print("  growth of mean_t L by interval " + " ".join(f"{v:6.3f}" for v in d) + f"   total {d.sum():.3f}")
    ok = worst < tol
    print(f"pass (|L - R| < {tol:g}): {'ok' if ok else 'FAIL'}")
    return not ok


def outer_check(files, band=0.1, run=0.1):
    """whether W = +-a / xi, a = 2 sqrt(2) mu, appears. The leading balance has a t-independent a, so it needs |xi W| / a in
    [1 - band, 1 + band] at every t on an interval of xi in [0.02, 0.925]; pass (no appearance): no such interval reaches `run`.
    Also printed (not tested): the longest interval at one t. `--mutate=outer` plants W = a / xi on xi in [0.3, 0.6] at every t"""
    worst, worst1 = 0.0, 0.0
    for p in files:
        st = state(p)
        F, _ = fieldmap(st)
        a = 2 * np.sqrt(2) * st["mu"]
        W = F[:, 0, :].copy()
        if mut == "outer":
            W[(XS >= 0.3) & (XS <= 0.6)] = a / XS[(XS >= 0.3) & (XS <= 0.6), None]
        r = np.abs(XS[:, None] * W) / a
        good = (r >= 1 - band) & (r <= 1 + band) & (XS[:, None] >= 0.02)

        def longest(g):
            best, start = 0.0, None
            for i in range(len(g)):
                if g[i]:
                    start = XS[i] if start is None else start
                    best = max(best, XS[i] - start)
                else:
                    start = None
            return best

        worst = max(worst, longest(good.all(axis=1)))
        worst1 = max(worst1, max(longest(good[:, j]) for j in range(good.shape[1])))
        if p == files[0] or p == files[-1]:
            lo, hi = r.min(axis=1), r.max(axis=1)
            print(f"  eps {st['eps']:.5f}: a = {a:.4f}; min_t, max_t of |xi W| / a at xi 0.02, 0.1, 0.2, 0.3, 0.5, 0.7, 0.925:")
            print("    " + "  ".join(f"{lo[k]:.2g}-{hi[k]:.3g}" for k in [int(np.argmin(abs(XS - x))) for x in (0.02, 0.1, 0.2, 0.3, 0.5, 0.7, 0.925)]))
    print(f"  longest xi interval with |xi W| / a within {band} of 1 at every t: {worst:.3f}; at some one t, any state: {worst1:.3f}")
    ok = worst < run
    print(f"pass (no appearance: below {run}): {'ok' if ok else 'FAIL'}")
    return not ok


def terms_check(files, sh, tol=0.06):
    """the sizes of the terms of the rows s_2, s_3, s_4 over the layer's window at the lowest eps; the terms the reduced rows drop
    (x^2 s, x^2 s_t, x d, eps W, W^2 and eps-terms) must each be below tol of the row's largest term"""
    st, big = term_table(files[-1], sh)
    drop = ("x2 s", "x2 s_t/mu", "x d", "-2 eps W", "-q W2", "+q 2 eps W s2", "+eps n2 W", "-q n2 eps W s2", "+q n2 W2/2", "+q n2 eps2 d2^2/2")
    bad = 0
    for r in ("s2", "s3", "s4", "W", "d3"):
        m = max(big[r].values())
        print(f"  {r:3s} (largest {m:.3g}): " + "  ".join(f"{k}:{v / m:.2g}" for k, v in big[r].items()))
        for k, v in big[r].items():
            if k in drop and v / m >= tol:
                print(f"    FAIL {r} {k} {v / m:.3g}")
                bad += 1
    print(f"eps {st['eps']:.5f}; pass (each dropped term below {tol} of its row): {'ok' if not bad else 'FAIL'}")
    return bad


def strip(files, kmin=20, kmax=50):
    """the decay of the Fourier coefficients of d3(t, 0): |c_k| ~ exp(-k delta), delta the distance in t from the real axis to the
    nearest singularity (a fit of ln |c_k| over k in [kmin, kmax]); a measurement, with the series' radius in xi (the table's)"""
    out = []
    for p in sorted(files, key=lambda p: -state(p)["eps"]):
        st = state(p)
        c = np.abs(np.fft.fft(st["d0"][1])[1:kmax + 1]) / st["M"]
        k = np.arange(1, kmax + 1)
        m = (k >= kmin) & (c > 0)
        out.append((st["eps"], -np.polyfit(k[m], np.log(c[m]), 1)[0]))
    sel = pick([e for e, _ in out])
    d = dict(out)
    byeps = {state(p)["eps"]: p for p in files}
    print("eps      delta_t   top modes   (delta_t: d3(t, 0), fit over k 20..50; top modes: the largest |c_k| with |k| >= 56 of any")
    print("                               field at any xi of the map, over that field's largest |.|, M = 128)")
    for e in sel:
        F, _ = fieldmap(state(byeps[e]))
        t = 2 * np.pi * np.arange(F.shape[2]) / F.shape[2]
        top = 0.0
        for i in range(7):
            g = F[:, i, :] * (np.exp(-0.5j * t) if i >= 5 else 1)
            c = np.abs(np.fft.fft(g, axis=1)) / g.shape[1]
            kk = np.abs(np.fft.fftfreq(g.shape[1], 1.0 / g.shape[1]) + (0.5 if i >= 5 else 0))
            top = max(top, c[:, kk >= 56].max() / np.abs(F[:, i]).max())
        print(f"{e:.5f}  {d[e]:.4f}    {top:.1e}")
    return out


def plot(out, files):
    """the collapse of d3 over the spaced four eps: the unscaled t-profile, the scaled t-profile and the scaled xi-profile"""
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "hp"))
    from data_graphs import INK, SERIES, Svg, axes, callout, caption, footnote, legend
    sh = shapes_of(files)
    S = pick(sorted(sh, reverse=True))[-4:]
    svg = Svg(1180)
    svg.text(16, 28, "The layer's d3: the profile in t and in xi, raw and scaled with its own half-widths", size=15, fill=INK, weight="bold")
    legend(svg, 1164, 46, [(f"eps {e:.5f}", SERIES[i]) for i, e in enumerate(S)])
    tf = 2 * np.pi * np.arange(TF) / TF
    panels = [("raw d3(t, xi*=0) against t - t*", "no scaling", (-1.5, 1.5), "t - t* (units of t)", "d3"),
              ("scaled: d3 hw_t against (t - t*) / hw_t", "hw_t: half width at half height", (-3, 3), "(t - t*) / hw_t", "d3 hw_t"),
              ("scaled: d3 hw_xi against xi / hw_xi", "hw_xi: outward half width at half height", (0, 3), "xi / hw_xi", "d3 hw_xi")]
    W, h, X0 = 300, 330, 80
    stats = []
    for k, (title, sub, xr, xl, yl) in enumerate(panels):
        x0 = X0 + k * 375
        y = caption(svg, x0, 58, title, sub)
        curves = []
        for i, e in enumerate(S):
            o = sh[e]["d3"]
            if k == 0:
                d = (tf - o["t_star"] + np.pi) % (2 * np.pi) - np.pi
                j = np.argsort(d)
                curves.append((d[j], o["tline"][j]))
            elif k == 1:
                d = (tf - o["t_star"] + np.pi) % (2 * np.pi) - np.pi
                j = np.argsort(d)
                curves.append((d[j] / o["hw_t"], o["tline"][j] * o["hw_t"]))
            else:
                curves.append((XS / o["hw_out"], o["xline"] * o["hw_out"]))
        ys = np.concatenate([c[1][(c[0] >= xr[0]) & (c[0] <= xr[1])] for c in curves])
        lo, hi = float(np.floor(ys.min())), float(np.ceil(ys.max()))
        xm, ym = axes(svg, x0, y, W, h, xr, (lo, hi), xl, yl, xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
        for i, (u, v) in enumerate(curves):
            m = (u >= xr[0]) & (u <= xr[1])
            pts = " ".join(f"{xm(a):.1f},{ym(b):.1f}" for a, b in zip(u[m], v[m]))
            svg.add(f'<polyline points="{pts}" fill="none" stroke="{SERIES[i]}" stroke-width="1.8"/>')
    (tm, tr), (xm_, xr_) = collapse(sh, S, "d3")
    svg.text(80, 58 + 20 + h + 60, f"Spread of the four scaled curves from their mean, relative to the peak: t {tm:.3f} (rms {tr:.3f}), xi {xm_:.3f} (rms {xr_:.3f}); numerical evidence, M = 128.", size=11, fill=INK)
    print(f"d3 collapse over eps {[round(e, 5) for e in S]}: t max {tm:.3f} rms {tr:.3f}; xi max {xm_:.3f} rms {xr_:.3f}")
    height = footnote(svg, ["rt_d3_layer.py (numpy, scipy DOP853 + series)", "states: M = 128, W form, eps 0.0332 to 0.00247"], "", ["fields of the states at M = 128; the constraint is not resolved below eps 0.003 (LOW_D_AT_3.md)"], 58 + 20 + h + 80, repo_url="https://github.com/nmoinvaz/choptuik-large-d")
    with open(out, "w") as fh:
        fh.write(svg.finish(height))
    print("wrote", out)


def main():
    cmd = sys.argv[1]
    files = [a for a in sys.argv[2:] if not a.startswith("--")]
    bad = 0
    if cmd not in ("land", "shape", "exps", "plot", "strip"):
        files.sort(key=lambda p: -state(p)["eps"])  # highest eps first
    if cmd == "land":
        worst = 0.0
        for p in files:
            st, res = land(p)
            print(f"{os.path.basename(p)}  eps {st['eps']:.6g}  mu {st['mu']:.8f}")
            for lab, e, tail in res:
                print(f"  {lab:14s} " + " ".join(f"{v:.1e}" for v in e) + f"   series tail {tail:.1e}")
                worst = max(worst, e.max())
        print(f"worst relative miss {worst:.3e}  (tolerance {LAND_TOL:g})")
        bad = worst >= (1e-15 if mut == "tol" else LAND_TOL)
    elif cmd == "shape":
        shape_table(files[1:], files[0])
    elif cmd == "exps":
        exps(files[0])
    elif cmd == "collapse":
        bad = collapse_check(files)[0]
    elif cmd == "terms":
        bad = terms_check(files, shapes_of(files))
    elif cmd == "reduce":
        bad = reduction_check(files, shapes_of(files))
    elif cmd == "identity":
        bad = identity_check(files)
    elif cmd == "outer":
        bad = outer_check(files)
    elif cmd == "strip":
        strip(files)
    elif cmd == "plot":
        plot(files[0], files[1:])
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
