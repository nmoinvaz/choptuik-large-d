#!/usr/bin/env python3
"""light_rays.py: circling light rays of an echoing solution (#1326, #1335; notes/LIGHT_RAYS.md).

Metric ds^2 = -alpha^2 dt^2 + a^2 dr^2 + r^2 dOmega_n, r = x(-t), tau = -ln(-t).  Null geodesics are conformally invariant, and
g = e^(-2 tau) [-alpha^2 dtau^2 + a^2 (dx - x dtau)^2 + x^2 dOmega_n], so the rays are those of the tau-periodic metric in brackets.
With the angular momentum L conserved and pi = p_x / L, the ray in the (x, pi) plane is the flow of the time-dependent Hamiltonian
    h(tau, x, pi) = sh x pi + alpha sqrt(pi^2 / a^2 + 1 / x^2)      (sh = 1 self-similar, sh = 0 static),
    x' = dh/dpi,  pi' = -dh/dx,  phi' = dh/dL = alpha / (x^2 S),   S = sqrt(pi^2 / a^2 + 1 / x^2).
L drops out (h is homogeneous of degree one) and so does n: a ray circles on a great circle of S^n.  A bounded ray is a fixed point of
the map P over one period T (T = Delta/2 or Delta for the echo period Delta).  Omega = (angle over T) / T, and the Lyapunov exponent
is ln|mu| / T for the larger eigenvalue mu of dP.  Float64 only.

    light_rays.py derive [--mutate=sign|shift|jac]      the ray equations against the geodesic equation of g (sympy), the symbol of the wave equation of
                                                       mode_wave_grid.py, and the Jacobian against finite differences
    light_rays.py flat   [--mutate=shift]               planted: flat space has no bounded ray (e^tau S is conserved, so x >= b e^tau), and the scan says so
    light_rays.py static [--mutate=r]                   planted: Schwarzschild r = 3M, D = 4: Omega and Lyapunov to 1e-8, found by the scan
    light_rays.py planted [--mutate=k]                  planted: a bounded ray with the shift term on (self-similar frame), found by the scan and by the survey
    light_rays.py sample STATE.npz.. --out=DIR [--Nq=40]    the background of a stored state on a grid (the sampler of mode_wave_grid.py)
    light_rays.py table SAMPLE.npz.. --out=CSV [--nhalf=24] one row per state: rays from 7200 starts followed to the light cone, Newton for fixed points of P and P^2
    light_rays.py paths SAMPLE.npz.. --out=CSV              twelve rays per state for the graph
    light_rays.py cone SAMPLE.npz.. --J=cone_law_J.csv [--out=CSV] [--mutate=k]   Lyapunov exponent of the radial ray on the cone against 1 - x
    light_rays.py nullcline SAMPLE.npz.. [--out=CSV]          sign of x'' where x' = 0 (a monotone argument that closes only for D >= 30)
    light_rays.py waves --grid=CSV,.. --out=CSV [--mutate=delta]   the rates of mode_wave_grid2.py `modes --all=1` against -l
    light_rays.py rings SAMPLE.npz.. --out=CSV [--mult=1] [--nsteps=200]   the closed rays: x, y = x pi and turns, and the trace of the return map (between
        -2 and 2: stable); searched on a table of the background, then solved on the background itself
    light_rays.py lookup SAMPLE.npz.. [--mutate=coarse]     the table `rings` searches on, against the background itself between the table's points
    light_rays.py plot --table=CSV --paths=CSV --out=SVG
Files and the commands that write them (from the repository root; S = the folder of the stored states, BG = the folder `sample` writes, RAW = the raw-data folder):
    light_rays.py sample S/*.npz --out=BG --Nq=40            (Nq = 56 for the two states of light_rays_table_nq56.csv; one run is 70 to 250 s per state)
    light_rays.py table BG/*_nq40.npz --nhalf=24 --out=solver/newmath/light_rays_table.csv          (rows in the order of the arguments)
    light_rays.py table BG/d4hm_D4.0000_M96_nq56.npz BG/up_D10.0000_nq56.npz --nhalf=24 --out=solver/newmath/light_rays_table_nq56.csv
    light_rays.py sample S/lift1231_D3*.npz --out=BG --Nq=400 --refine=20     (D = 3.8 and 3.5: Nq = 240; D = 4 to 6: 160)
    light_rays.py rings BG/*_nq160.npz BG/*_nq240.npz BG/*_nq400.npz --out=solver/newmath/light_rays_rings.csv    (D = 4 to 3.2, from the top; one run per state is about 6 s)
    light_rays.py rings BG/lift1231_D3.4000_M192_nq{56,240,400}.npz BG/lift1231_D3.1000_M384_nq400.npz --out=solver/newmath/light_rays_rings_grid.csv    (the same ring on three grids)
    light_rays.py paths BG/d4hm_D4.0000_M96_nq40.npz BG/up_D10.0000_nq40.npz --out=solver/newmath/light_rays_paths.csv
    light_rays.py cone BG/*_nq40.npz --J=solver/newmath/cone_law_J.csv --out=solver/newmath/light_rays_cone.csv
    light_rays.py nullcline BG/*_nq40.npz --out=solver/newmath/light_rays_nullcline.csv
    light_rays.py waves --grid=RAW/D10_all.csv,RAW/D4_vector_all.csv --out=solver/newmath/light_rays_waves.csv
        RAW/D10_all.csv: mode_wave_grid2.py modes TYPE L S/up_D10.0000.npz --Nx=20 --M=12 --beta=0.3 --show=8 --all=1 --stab=1e-2 --csv=RAW/D10_all.csv   (TYPE tensor, vector; L 2 4 8 12 16 24)
        RAW/D4_vector_all.csv: the same for S/d4hm_D4.0000_M96.npz, vector, L = 2, --Nx=28 --M=24 --beta=0.1
    light_rays.py plot --table=solver/newmath/light_rays_table.csv --paths=solver/newmath/light_rays_paths.csv --out=solver/newmath/light_rays.svg
Every command exits 0 and prints its checks, except `waves`, which exits 1 for the vector rates that miss its bar (the note says so); `--mutate=` makes the checks of derive, flat, static, planted, cone and waves fail (exit 1).  Float64 only; no 80-bit longdouble.
Needs numpy, scipy, sympy.
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
kw = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[1:] if v.startswith("--"))
MUT = kw.get("mutate")
assert MUT in (None, "sign", "shift", "jac", "r", "k", "delta", "coarse"), MUT
ARGS = [v for v in sys.argv[1:] if not v.startswith("--")]


# ---------------------------------------------------------------------------------------------- backgrounds
class Bg:
    """a, a_x, a_xx, alpha, alpha_x, alpha_xx at (tau, x), x an array; sh = 1 when the coordinates are self-similar"""
    sh = 1


class Flat(Bg):
    sh = 1

    def eval(self, tau, x):
        o, z = np.ones_like(x), np.zeros_like(x)
        return o, z, z, o, z, z


class FlatStatic(Flat):
    sh = 0


class Schwarzschild(Bg):
    """f = 1 - 2M/x, D = 4, static Schwarzschild time (sh = 0)"""
    sh = 0

    def __init__(s, M=1.0):
        s.M = M

    def eval(s, tau, x):
        M = s.M
        f = 1 - 2 * M / x; f1 = 2 * M / x ** 2; f2 = -4 * M / x ** 3
        al = np.sqrt(f); alx = f1 / (2 * al); alxx = f2 / (2 * al) - f1 ** 2 / (4 * al ** 3)
        a = 1 / al; ax = -alx / al ** 2; axx = -alxx / al ** 2 + 2 * alx ** 2 / al ** 3
        return a, ax, axx, al, alx, alxx


class Planted(Bg):
    """a self-similar-frame background (sh = 1) built to hold a bounded ray at x0: a = 1, c = alpha with alpha(x0) = alpha0, alpha_x(x0) chosen so that
    x' = pi' = 0 there, alpha_xx = k.  Constant in tau; the period is whatever the caller takes."""
    sh = 1
    XLO = 0.002

    def __init__(s, x0=0.6, al0=0.9, k=-3.0):
        s.x0, s.al0, s.k = x0, al0, k; s.n, s.Delta = 0.0, 1.0
        sg = -x0 / al0; y = sg / np.sqrt(1 - sg ** 2); s.pi0 = y / x0; S = np.sqrt(s.pi0 ** 2 + 1 / x0 ** 2)
        s.al1 = (-s.pi0 + al0 / (x0 ** 3 * S)) / S

    def eval(s, tau, x):
        u = x - s.x0; one = np.ones_like(x)
        return one, 0 * one, 0 * one, s.al0 + s.al1 * u + s.k * u ** 2 / 2, s.al1 + s.k * u, s.k * one


class TestBg(Bg):
    """analytic functions with nothing special about them, for the checks of `derive`"""
    sh = 1

    def eval(s, tau, x):
        a = 1 + x ** 2 / 4 + 0.1 * np.sin(tau) * x; ax = x / 2 + 0.1 * np.sin(tau); axx = 0.5 + 0 * x
        al = 0.6 + 0.3 * x ** 2 + 0.05 * np.cos(2 * tau) * x ** 3; alx = 0.6 * x + 0.15 * np.cos(2 * tau) * x ** 2
        alxx = 0.6 + 0.3 * np.cos(2 * tau) * x
        return a, ax, axx, al, alx, alxx


class State(Bg):
    """a and c = alpha / a of a stored echoing state: Chebyshev in u = 1 - 2 x^2 at the nodes of `mode_wave_grid.py sample`, Fourier in tau (period
    Delta = 2 pi / omega, only even harmonics), with c_x and c_xx from the background's own equation x c_x = (n - 1) c (a^2 - 1) and a_x, a_xx
    from the interpolant.  The domain is x in (XLO, 1]: the light cone x = 1 is the edge of what a state holds."""
    sh = 1
    XLO = 0.01

    def __init__(s, path, Nq=None):
        from numpy.polynomial import chebyshev as C
        z = np.load(path); F, om, n = z["F"], float(z["om"]), float(z["n"]); s.om, s.n, s.Delta = om, n, 2 * np.pi / om
        Nq1, N = F.shape[1], F.shape[2]; u = np.cos(np.pi * np.arange(Nq1) / (Nq1 - 1))        # u = 1 - 2 q at the nodes q = (1 - u) / 2
        V = C.chebvander(u, Nq1 - 1)
        s.k = np.arange(N // 2 + 1); s.w = np.where((s.k == 0) | (s.k == N // 2), 1.0, 2.0)
        s.half = float(np.abs(F[2:4] - np.roll(F[2:4], N // 2, axis=-1)).max())                   # period Delta / 2 holds when 0
        fk = np.fft.rfft(F[2:4], axis=-1) / N                                                       # (2, Nq+1, N/2+1)
        s.Ck = np.stack([np.linalg.solve(V, fk[i]) for i in range(2)])                              # (2, Nq+1 coefficients, k)
        keep = (np.abs(s.Ck).max((0, 1)) > 1e-18) & (s.k % 2 == 0); s.keep = keep; s.Ck = s.Ck[:, :, keep]; s.kk = s.k[keep]; s.ww = s.w[keep]
        s.C = C

    def coef(s, tau):
        e = s.ww * np.exp(1j * s.om * s.kk * tau); return np.einsum("imk,k->im", s.Ck, e).real

    def eval(s, tau, x):
        C = s.C; x = np.clip(np.asarray(x, float), 0.5 * s.XLO, 1.0); cf = s.coef(tau); u = 1 - 2 * x ** 2      # the interpolant is only trusted on [0, 1]; a step that overshoots x = 1 sees the edge value
        def dq(c):                                              # d/dq = -2 d/du
            return -2 * C.chebder(c)
        a_, c_ = cf[0], cf[1]
        a = C.chebval(u, a_); aq = C.chebval(u, dq(a_)); aqq = C.chebval(u, dq(dq(a_))); c = C.chebval(u, c_)
        ax = 2 * x * aq; axx = 2 * aq + 4 * x ** 2 * aqq
        k = s.n - 1; cx = c * k * (a ** 2 - 1) / x
        cxx = cx * k * (a ** 2 - 1) / x + c * k * (2 * a * ax / x - (a ** 2 - 1) / x ** 2)
        al = a * c; alx = ax * c + a * cx; alxx = axx * c + 2 * ax * cx + a * cxx
        return a, ax, axx, al, alx, alxx

    def spectral_cx_miss(s, tau, xs):
        """relative miss of the interpolant's x c_x against (n - 1) c (a^2 - 1) at tau"""
        C = s.C; cf = s.coef(tau); u = 1 - 2 * xs ** 2; a = C.chebval(u, cf[0]); c = C.chebval(u, cf[1]); cq = -2 * C.chebval(u, C.chebder(cf[1]))
        lhs = xs * 2 * xs * cq; rhs = (s.n - 1) * c * (a ** 2 - 1); return np.abs(lhs - rhs) / (np.abs(rhs) + 1e-3)


class Table(Bg):
    """the background b, of period T in tau, on a grid in tau and ln x: six-point interpolation in both, for many rays at the same times (`closed_rays`).  Its cost does not grow with b's nodes"""

    def __init__(s, b, T, nt=None, nx=None):
        s.sh, s.T = b.sh, T; s.nx = nx = nx or max(1200, 6 * b.Ck.shape[1]); s.nt = nt or max(384, 4 * len(b.kk)); s.lo = 0.5 * b.XLO; s.u0 = np.log(s.lo); s.du = -s.u0 / (nx - 1); s.lines = {}
        x = np.minimum(np.exp(s.u0 + s.du * np.arange(nx)), 1.0); p = np.stack([x ** 0, x, x * x] * 2); s.tab = np.stack([np.stack(b.eval(i * T / s.nt, x)) * p for i in range(s.nt)], 1)

    @staticmethod
    def weights(d):
        """Lagrange's weights of the nodes 0..5 at d"""
        d = d - np.arange(6.0).reshape((6,) + (1,) * np.ndim(d)); return np.stack([np.prod([d[j] / (i - j) for j in range(6) if j != i], axis=0) for i in range(6)])

    def eval(s, tau, x):
        if tau not in s.lines:
            f = tau / s.T % 1 * s.nt; i = int(f) - 2; s.lines[tau] = np.einsum("i,cix->cx", s.weights(f - i), s.tab[:, (i + np.arange(6)) % s.nt])
        x = np.clip(np.asarray(x, float), s.lo, 1.0); f = (np.log(x) - s.u0) / s.du; j = np.clip(f.astype(int) - 2, 0, s.nx - 6); w = s.weights(f - j)
        a, ax, axx, al, alx, alxx = np.einsum("cjr,jr->cr", s.lines[tau][:, j + np.arange(6)[:, None]], w); return a, ax / x, axx / x ** 2, al, alx / x, alxx / x ** 2


# ---------------------------------------------------------------------------------------------- the flow
def field(bg, tau, x, pi):
    """x', pi', phi' and the 2 x 2 Jacobian d(x', pi')/d(x, pi); arrays of the shape of x (J: 2 x 2 x ...)"""
    a, ax, axx, al, alx, alxx = bg.eval(tau, x); sh = bg.sh
    S = np.sqrt(pi ** 2 / a ** 2 + 1 / x ** 2)
    N = -(pi ** 2 * ax / a ** 3 + 1 / x ** 3)                    # S dS/dx
    Sx, Sp = N / S, pi / (a ** 2 * S)
    shp = 0.0 if MUT == "shift" else sh                          # --mutate=shift drops the shift term of the flow
    X = shp * x + al * Sp                                        # x' = dh/dpi
    P = -(-shp if MUT == "sign" else shp) * pi - alx * S - al * Sx   # pi' = -dh/dx
    Ph = al / (x ** 2 * S)                                       # phi' = dh/dL at L = 1
    Sxp = (-2 * pi * ax / a ** 3) / S - N * Sp / S ** 2          # d2S/dx dpi
    Sxx = -(pi ** 2 * (axx / a ** 3 - 3 * ax ** 2 / a ** 4) - 3 / x ** 4) / S - N * Sx / S ** 2
    Spp = 1 / (a ** 2 * S) - pi ** 2 / (a ** 4 * S ** 3)
    Sp_x = -2 * pi * ax / (a ** 3 * S) - pi * Sx / (a ** 2 * S ** 2)
    J = np.stack([np.stack([shp + alx * Sp + al * Sp_x, al * Spp]),
                  np.stack([-alxx * S - 2 * alx * Sx - al * Sxx, -shp - alx * Sp - al * Sxp])])
    if MUT == "jac": J[1, 0] = J[1, 0] * 1.001
    return X, P, Ph, J


def field_y(bg, tau, x, y):
    """the same flow in (x, y = x pi) = (x, r p_r / L), smooth at the center where pi blows up: x', y', phi' and d(x', y')/d(x, y)"""
    pi = y / x; X, P, Ph, J = field(bg, tau, x, pi)
    Yd = pi * X + x * P
    A = np.stack([np.stack([J[0, 0], J[0, 1]]), np.stack([pi * J[0, 0] + P + x * J[1, 0], X + pi * J[0, 1] + x * J[1, 1]])])
    one, zero = np.ones_like(x), np.zeros_like(x)
    N = np.stack([np.stack([one, zero]), np.stack([-y / x ** 2, 1 / x])])
    return X, Yd, Ph, np.einsum("ijb,jkb->ikb", A, N)


def rk4(bg, tau0, T, z, nsteps, xlim=None, record=0):
    """z (2, B) from tau0 over T in nsteps of RK4 with the variational matrix and the angle.  Returns zT, Phi (2, 2, B), angle, alive, and
    the path z(tau) at `record` equally spaced times when asked.  A ray that leaves xlim = (lo, hi) is frozen at the edge, alive False."""
    B = z.shape[1]; z = z.copy(); Phi = np.zeros((2, 2, B)); Phi[0, 0] = Phi[1, 1] = 1; ang = np.zeros(B); alive = np.ones(B, bool)
    h = T / nsteps; path = []; tp = []; tleave = np.full(B, np.nan); nref = np.zeros(B, int); bad = np.zeros(B, bool)
    def f(t, z, Phi):
        X, P, Ph, J = field_y(bg, t, z[0], z[1]); return np.stack([X, P]), np.einsum("ijb,jkb->ikb", J, Phi), Ph
    for k in range(nsteps):
        if record and k % max(1, nsteps // record) == 0: path.append(z.copy()); tp.append(tau0 + k * h)
        t = tau0 + k * h
        if xlim is not None:
            z[0] = np.clip(z[0], *xlim)
        k1 = f(t, z, Phi); k2 = f(t + h / 2, z + h / 2 * k1[0], Phi + h / 2 * k1[1]); k3 = f(t + h / 2, z + h / 2 * k2[0], Phi + h / 2 * k2[1])
        k4 = f(t + h, z + h * k3[0], Phi + h * k3[1])
        z = z + h / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]); Phi = Phi + h / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        ang += h / 6 * (k1[2] + 2 * k2[2] + 2 * k3[2] + k4[2])
        if xlim is not None:
            wall = (z[0] < xlim[0]) & np.isfinite(z[1]) & alive          # a ray that reaches the center region goes straight through the flat core: s -> -s at x = xlim[0]
            z[0] = np.where(wall, xlim[0], z[0]); z[1] = np.where(wall, np.abs(z[1]), z[1]); nref += wall
            nonfin = ~np.isfinite(z[0]) | ~np.isfinite(z[1]); bad |= nonfin & alive
            out = (z[0] > xlim[1]) | nonfin | (z[0] < xlim[0])
            tleave[out & alive] = t + h; alive &= ~out
            z[0] = np.clip(np.nan_to_num(z[0], nan=xlim[1]), *xlim); z[1] = np.nan_to_num(z[1], nan=0.0)
            z[0] = np.where(alive, z[0], 0.5); z[1] = np.where(alive, z[1], 0.0)          # a ray that has left is parked: what it would do after is not followed
    rk4.nref = nref; rk4.bad = bad
    return z, Phi, ang, alive, ((np.array(tp), np.array(path)) if record else None), tleave


def flow_ivp(bg, tau0, T, z0, rtol=1e-13, atol=1e-14):
    """one ray with DOP853: (z(T), Phi, angle)"""
    from scipy.integrate import solve_ivp
    def f(t, y):
        X, P, Ph, J = field_y(bg, t, y[0:1], y[1:2]); Phi = y[3:].reshape(2, 2); dPhi = J[:, :, 0] @ Phi
        return np.concatenate([X, P, Ph, dPhi.ravel()])
    y0 = np.concatenate([z0, [0.0], np.eye(2).ravel()])
    r = solve_ivp(f, (tau0, tau0 + T), y0, method="DOP853", rtol=rtol, atol=atol)
    y = r.y[:, -1]; return y[:2], y[3:].reshape(2, 2), y[2]


def polish(bg, tau0, T, z0, tol=1e-13, it=30):
    """Newton for P(z) = z with DOP853; returns z, Phi, angle, |residual| or None"""
    z = np.array(z0, float)
    for _ in range(it):
        zT, Phi, ang = flow_ivp(bg, tau0, T, z); r = zT - z
        if np.abs(r).max() < tol * max(1, np.abs(z).max()): return z, Phi, ang, np.abs(r).max()
        z = z - np.linalg.solve(Phi - np.eye(2), r)
    return None


def orbit_numbers(Phi, ang, T):
    """Omega (angle per unit tau), the multipliers, the Lyapunov exponent ln|mu|/T (0 if elliptic) and the trace"""
    tr, det = Phi[0, 0] + Phi[1, 1], np.linalg.det(Phi); mu = np.linalg.eigvals(Phi); m = np.abs(mu).max()
    return dict(Omega=ang / T, trace=tr, det=det, lyap=np.log(m) / T if m > 1 + 1e-9 else 0.0, mu_max=m)


def newton_scan(bg, tau0, T, x_grid, s_grid, nsteps=400, xlim=None, iters=40, mult=1, z0=None):
    """Newton from a grid of starts (x, y = a s / sqrt(1 - s^2)) for P^mult(z) = z, z = (x, y = x pi).  Returns the converged points and the best residual of the others.
    z0 (2, B): these starts in place of the grid's"""
    if z0 is None:
        X, Sg = np.meshgrid(x_grid, s_grid); X, Sg = X.ravel(), Sg.ravel()
        a0 = bg.eval(tau0, X)[0]; z = np.stack([X, a0 * Sg / np.sqrt(1 - Sg ** 2)])
    else:
        z = np.array(z0, float)
    def P(z):
        Phi = None; zz = z; ang = 0; tot = np.eye(2)[:, :, None] * np.ones(z.shape[1])
        al = np.ones(z.shape[1], bool)
        for m in range(mult):
            zz, Ph, an, a_, _, _ = rk4(bg, tau0 + m * T, T, zz, nsteps, xlim); tot = np.einsum("ijb,jkb->ikb", Ph, tot); ang = ang + an; al &= a_
        return zz, tot, ang, al
    zT, Phi, ang, alive = P(z); r = zT - z; nr = np.abs(r).max(0); nr[~alive] = np.inf; go = np.arange(z.shape[1])
    for _ in range(iters):
        w, rw = z[:, go], r[:, go]; A = Phi[:, :, go] - np.eye(2)[:, :, None]; det = A[0, 0] * A[1, 1] - A[0, 1] * A[1, 0]
        det = np.where(np.abs(det) < 1e-14, 1e-14, det)
        dz = np.stack([-(A[1, 1] * rw[0] - A[0, 1] * rw[1]) / det, -(-A[1, 0] * rw[0] + A[0, 0] * rw[1]) / det])
        lim = np.minimum(1.0, 0.25 * (0.2 + np.abs(w)) / np.maximum(np.abs(dz), 1e-300))
        newz = w + lim * dz; newz[0] = np.maximum(newz[0], 1e-3)
        zT2, Phi2, ang2, alive2 = P(newz); r2 = zT2 - newz; nr2 = np.abs(r2).max(0); nr2[~alive2] = np.inf
        ok = nr2 < nr[go]; go = go[ok]                              # a start that gains nothing would take the same step again: it stays as it is
        z[:, go], Phi[:, :, go], ang[go], r[:, go], nr[go] = newz[:, ok], Phi2[:, :, ok], ang2[ok], r2[:, ok], nr2[ok]
        if not go.size or (nr < 1e-12).all(): break
    return z, Phi, ang, nr


def closed_rays(b, x_grid, s_grid, nsteps, xlim, iters=30, mult=1):
    """newton_scan at tau = 0 over b's half echo, on a Table of b; the starts that come within 1e-6 of closing there, one of each group, are then solved on b itself.  Returns those (z, Phi, angle,
    residual on b) and the best residual of the starts that end at no closed ray, on the table or on b"""
    T = b.Delta / 2; z, _, _, nr = newton_scan(Table(b, T), 0.0, T, x_grid, s_grid, nsteps, xlim, iters, mult); near = []
    for j in np.flatnonzero(nr < 1e-6):
        if all(abs(z[0, j] - z[0, i]) > 1e-5 or abs(z[1, j] - z[1, i]) > 1e-4 for i in near): near.append(j)
    z, Phi, ang, nb = newton_scan(b, 0.0, T, None, None, nsteps, xlim, 8, mult, z[:, near]) if near else (np.zeros((2, 0)), np.zeros((2, 2, 0)), np.zeros(0), np.zeros(0))
    rest = np.concatenate([nr[nr >= 1e-6], nb[nb >= 1e-9]]); return z, Phi, ang, nb, float(rest.min()) if rest.size else 0.0


# ---------------------------------------------------------------------------------------------- checks
FAILS = []


def check(name, ok, detail):
    print(("PASS " if ok else "FAIL ") + f"{name}: {detail}"); (None if ok else FAILS.append(name))


def finish():
    print("FAILED: " + ", ".join(FAILS) if FAILS else "all checks passed"); sys.exit(1 if FAILS else 0)


def cmd_derive():
    """the ray equations against the geodesic equation of g, the symbol of the wave equation, and the Jacobian"""
    import sympy as sp
    tau, x, phi, px, L = sp.symbols("tau x phi p_x L", real=True)
    R = sp.Rational
    al = R(3, 5) + R(3, 10) * x ** 2 + R(1, 20) * sp.cos(2 * tau) * x ** 3
    a = 1 + x ** 2 / 4 + R(1, 10) * sp.sin(tau) * x
    gh = sp.Matrix([[-al ** 2 + a ** 2 * x ** 2, -a ** 2 * x, 0], [-a ** 2 * x, a ** 2, 0], [0, 0, x ** 2]])
    g = sp.exp(-2 * tau) * gh; co = (tau, x, phi); gi = g.inv()
    bg = TestBg()
    pts = [(0.3, 0.4, -0.7), (1.1, 0.8, 0.5), (2.9, 1.3, 0.05), (4.0, 0.15, -2.5)]
    # (1) covariant form, dp_mu/dlam = 1/2 d_mu g_ab u^a u^b, and (2) contravariant form with the Christoffel symbols
    Gam = [[[sum(gi[m, s] * (sp.diff(g[s, i], co[j]) + sp.diff(g[s, j], co[i]) - sp.diff(g[i, j], co[s])) for s in range(3)) / 2 for j in range(3)] for i in range(3)] for m in range(3)]
    worst1 = worst2 = 0.0
    for (t0, x0, p0) in pts:
        sub = {tau: sp.Float(t0, 40), x: sp.Float(x0, 40), px: sp.Float(p0, 40) * 1, L: 1}
        pt = sp.symbols("p_t"); null = (gi[0, 0] * pt ** 2 + 2 * gi[0, 1] * pt * px + gi[1, 1] * px ** 2 + gi[2, 2] * L ** 2).subs(sub)
        roots = sp.Poly(null.subs(px, sub[px]), pt).nroots(n=30)
        for r0 in roots:
            pcov = sp.Matrix([r0, sub[px], 1]); u = (gi.subs(sub) * pcov)
            if u[0] <= 0: continue
            dp = [sp.Rational(1, 2) * sum(sp.diff(g[i, j], co[m]).subs(sub) * u[i] * u[j] for i in range(3) for j in range(3)) for m in range(3)]
            xp, pip, php = u[1] / u[0], dp[1] / u[0], u[2] / u[0]
            X, P, Ph, J = field(bg, t0, np.array([x0]), np.array([p0]))
            worst1 = max(worst1, abs(float(xp) - X[0]), abs(float(pip) - P[0]), abs(float(php) - Ph[0]))
            # contravariant: x'' from the geodesic equation against d/dtau of the reduced flow
            acc = [-sum(Gam[m][i][j].subs(sub) * u[i] * u[j] for i in range(3) for j in range(3)) for m in range(3)]
            xpp = (acc[1] * u[0] - u[1] * acc[0]) / u[0] ** 3
            e = 1e-6; Xp, _, _, _ = field(bg, t0 + e, np.array([x0]), np.array([p0])); Xm, _, _, _ = field(bg, t0 - e, np.array([x0]), np.array([p0]))
            mine = (Xp[0] - Xm[0]) / (2 * e) + J[0, 0, 0] * X[0] + J[0, 1, 0] * P[0]
            worst2 = max(worst2, abs(float(xpp) - mine) / (1 + abs(mine)))
    check("geodesic, covariant", worst1 < 1e-10, f"x', pi', phi' of the reduced flow against u^mu and dp_mu/dlambda of g, 4 points x 1 future root: worst {worst1:.2e}")
    check("geodesic, Christoffel", worst2 < 1e-7, f"x'' from -Gamma u u against the flow's d/dtau: worst relative {worst2:.2e}")
    # (3) the symbol of T1 of mode_wave_grid.py: -c k_x^2 + (k_tau + x k_x)^2 / c - c a^2 L^2 / x^2 = -c a^2 g^{mu nu} k_mu k_nu, alpha = c a
    c, A, kt, kx, Lq, X = sp.symbols("c a k_t k_x L x", positive=True)
    gh_i = sp.Matrix([[-1 / (c * A) ** 2, -X / (c * A) ** 2], [-X / (c * A) ** 2, 1 / A ** 2 - X ** 2 / (c * A) ** 2]])
    quad = (sp.Matrix([kt, kx]).T * gh_i * sp.Matrix([kt, kx]))[0] + Lq ** 2 / X ** 2
    T1 = -c * kx ** 2 + (kt + X * kx) ** 2 / c - c * A ** 2 * Lq ** 2 / X ** 2
    d3 = sp.simplify(T1 + c * A ** 2 * quad)
    check("symbol of T1", d3 == 0, f"principal symbol of the tensor/vector wave equation + c a^2 g^(mu nu) k k = {d3}")
    # (4) the Jacobian against central differences, and the symplectic symmetry dX/dx = -dP/dpi
    z = np.array([[0.4, 0.9, 1.2], [-0.6, 0.3, 1.5]]); e = 1e-6; t0 = 0.7
    X, P, Ph, J = field(bg, t0, z[0], z[1]); err = 0.0
    for j, (dx, dp) in enumerate([(e, 0), (0, e)]):
        X2, P2, _, _ = field(bg, t0, z[0] + dx, z[1] + dp); X1, P1, _, _ = field(bg, t0, z[0] - dx, z[1] - dp)
        err = max(err, np.abs((X2 - X1) / (2 * e) - J[0, j]).max(), np.abs((P2 - P1) / (2 * e) - J[1, j]).max())
    Xy, Yy, _, Jy = field_y(bg, t0, z[0], z[1]); erry = 0.0
    for j, (dx, dp) in enumerate([(e, 0), (0, e)]):
        X2, Y2, _, _ = field_y(bg, t0, z[0] + dx, z[1] + dp); X1, Y1, _, _ = field_y(bg, t0, z[0] - dx, z[1] - dp)
        erry = max(erry, np.abs((X2 - X1) / (2 * e) - Jy[0, j]).max(), np.abs((Y2 - Y1) / (2 * e) - Jy[1, j]).max())
    err = max(err, erry)
    sym = np.abs(J[0, 0] + J[1, 1]).max()
    check("Jacobian", err < 1e-7 and sym < 1e-12, f"against central differences {err:.2e}; trace of J (Hamiltonian flow: 0) {sym:.2e}")
    finish()


def exact_schwarzschild(M):
    """r_c, Omega and Lyapunov exponent of the photon sphere of f = 1 - 2M/r, from Cardoso et al. (2009) eq. (11): lambda = sqrt(-(r^2/f)(d^2/dr*^2)(f/r^2)/2)"""
    import sympy as sp
    r = sp.symbols("r", positive=True); Ms = sp.nsimplify(M); f = 1 - 2 * Ms / r
    rc = sp.solve(sp.diff(f / r ** 2, r), r)[0]
    V = f / r ** 2; d2 = f * sp.diff(f * sp.diff(V, r), r)
    lam = sp.sqrt(-(r ** 2 / f) * d2 / 2).subs(r, rc); Om = sp.sqrt(V).subs(r, rc)
    return float(rc), float(Om), float(sp.simplify(lam))


def cmd_static():
    M = 1.0001 if MUT == "r" else 1.0
    rc, Om, lam = exact_schwarzschild(1.0 if MUT == "r" else M)
    bg = Schwarzschild(M); T = 5.0
    z, Phi, ang, nr = newton_scan(bg, 0.0, T, np.geomspace(2.1, 12.0, 12), np.linspace(-0.95, 0.95, 11), nsteps=300)
    good = nr < 1e-11; check("scan finds the planted ray", good.sum() > 0 and np.allclose(z[0, good], rc, atol=1e-6), f"{good.sum()} of {len(nr)} starts converge, all at x = {np.unique(np.round(z[0, good], 6))}, y = {np.abs(z[1, good]).max():.1e}")
    s = polish(bg, 0.0, T, z[:, good][:, 0]); d = orbit_numbers(s[1], s[2], T)
    check("Omega", abs(d["Omega"] - Om) < 1e-8, f"found {d['Omega']:.12f}, 1/(3 sqrt 3 M) from the formula {Om:.12f}, difference {abs(d['Omega'] - Om):.1e}")
    check("Lyapunov exponent", abs(d["lyap"] - lam) < 1e-8, f"found {d['lyap']:.12f}, Cardoso et al. eq. (11) {lam:.12f}, difference {abs(d['lyap'] - lam):.1e}")
    finish()


def cmd_flat():
    bg = Flat()
    # invariant e^tau S: the conserved energy over L, so x >= e^tau / (e^tau S) ... i.e. x >= b e^tau with b = L / E
    z0 = np.array([[0.2, 0.5, 0.9, 0.3], [-0.6, -0.25, 0.9, 0.0]])
    nsteps = 4000; T = 6.0
    zT, Phi, ang, alive, path, _ = rk4(bg, 0.0, T, z0, nsteps, None, record=60)
    ts, path = path
    a = bg.eval(0.0, path[:, 0])[0]
    S = np.sqrt(path[:, 1] ** 2 / a ** 2 + 1) / path[:, 0]; I = np.exp(ts)[:, None] * S
    drift = np.abs(I / I[0] - 1).max()
    check("conserved energy", drift < 1e-9, f"e^tau S = E/L along 4 rays over tau = 0..6: relative drift {drift:.1e}")
    b = 1 / I[0]; lowest = (path[:, 0] / (b * np.exp(ts)[:, None])).min()
    check("x >= b e^tau", lowest >= 1 - 1e-9, f"x / (b e^tau) at its smallest {lowest:.6f} (b = L/E): x grows without bound, so no ray stays at bounded x")
    z, Ph, an, nr = newton_scan(bg, 0.0, 1.0, np.geomspace(0.05, 5, 12), np.linspace(-0.95, 0.95, 11), nsteps=200)
    check("no fixed point of P", (nr < 1e-8).sum() == 0, f"Newton from {len(nr)} starts, T = 1: none converges, best residual {nr.min():.3f}")
    n_pl = None
    sch = Schwarzschild(); z2, _, _, nr2 = newton_scan(sch, 0.0, 5.0, np.geomspace(2.1, 12, 12), np.linspace(-0.95, 0.95, 11), nsteps=200)
    check("control: the same scan finds the planted ray", (nr2 < 1e-10).sum() > 0, f"Schwarzschild, same code: {(nr2 < 1e-10).sum()} of {len(nr2)} starts converge")
    finish()


# ---------------------------------------------------------------------------------------------- the table
def survey(st, nx=60, ns=60, nhalf=40, nsteps=120, phases=(0.0, 0.5), nfix=24):
    """For one state: rays from a grid of (x, s) at several phases of the half period, followed for nhalf half periods through the metric's period
    T = Delta / 2.  A ray that reaches x = 1 does not return (x' = 1 + s >= 0 there) and is counted as gone; one that reaches x = XLO is reflected (s -> -s), as in a flat core.  Also Newton for fixed points
    of P and P^2 (rays of period T and 2T) from a grid of starts."""
    T = st.Delta / 2; xs = np.linspace(0.01, 0.995, nx); ss = np.linspace(-0.995, 0.995, ns)
    out = dict(D=st.n + 2, Delta=st.Delta, T=T)
    X, Sg = np.meshgrid(xs, ss); X, Sg = X.ravel(), Sg.ravel(); gone_at = np.full((len(phases), X.size), np.inf); side = np.zeros((len(phases), X.size)); nrefl = np.zeros(X.size, int); nfail = np.zeros((len(phases), X.size), bool)
    for ip, ph in enumerate(phases):
        t0 = ph * T; a0 = st.eval(t0, X)[0]; z = np.stack([X, a0 * Sg / np.sqrt(1 - Sg ** 2)]); alive = np.ones(X.size, bool)
        for k in range(nhalf):
            zz, _, _, al, _, _ = rk4(st, t0 + k * T, T, z, nsteps, (st.XLO, 1.0)); nrefl += rk4.nref * alive; nfail[ip] |= rk4.bad & alive
            new = alive & ~al; gone_at[ip, new] = k + 1; side[ip, new] = 1; alive &= al; z = zz
            if not alive.any(): break
    gone_at[nfail] = np.nan; out["starts"] = gone_at.size
    for k in (0, 1, 2, 3, 4, 5, 6, 8, 12, 16, 24, 32):
        if k <= nhalf: out[f"alive_{k}"] = int((gone_at > k).sum())
    fin = gone_at[np.isfinite(gone_at)]; out["alive_end"] = int(np.isposinf(gone_at).sum()); out["max_gone"] = float(fin.max()) if fin.size else 0.0
    out["via_cone"] = int((side > 0).sum() - nfail.sum()); out["reflected_rays"] = int((nrefl > 0).sum()); out["failed"] = int(nfail.sum())
    slow = np.unravel_index(np.argmax(np.where(np.isfinite(gone_at), gone_at, -1)), gone_at.shape)
    out["slowest_start_x"] = float(X[slow[1]]); out["slowest_start_s"] = float(Sg[slow[1]])
    xf = np.linspace(0.05, 0.98, nfix); sf = np.linspace(-0.95, 0.95, nfix - 1)
    for mult in (1, 2):
        z, Phi, ang, nr = newton_scan(st, 0.0, T, xf, sf, nsteps=nsteps, xlim=(st.XLO, 1.0), mult=mult); out[f"fixed_P{mult}"] = int((nr < 1e-9).sum()); out[f"best_res_P{mult}"] = float(nr.min())
    return out


def cmd_planted():
    """planted ray in the self-similar frame (shift term on): the scan finds it, and Omega and the Lyapunov exponent agree with the linearization of the flow at the point"""
    bg = Planted(k=(3.0 if MUT == "k" else -3.0)); T = 0.9
    X, P, Ph, J = field(bg, 0.0, np.array([bg.x0]), np.array([bg.pi0])); J = J[:, :, 0]; ev = np.linalg.eigvals(J)
    check("construction", abs(X[0]) < 1e-13 and abs(P[0]) < 1e-13, f"x' = {X[0]:.1e}, pi' = {P[0]:.1e} at (x0, pi0) = ({bg.x0}, {bg.pi0:.6f}); alpha_x = {bg.al1:.6f}")
    lam, Om = float(ev.real.max()), float(Ph[0])
    z, Phi, ang, nr = newton_scan(bg, 0.0, T, np.linspace(0.1, 0.95, 18), np.linspace(-0.95, 0.95, 15), nsteps=200, xlim=(0.002, 1.5))
    good = nr < 1e-10; check("scan finds the ray", good.sum() > 0 and np.allclose(z[0, good], bg.x0, atol=1e-6), f"{good.sum()} of {len(nr)} starts converge, x = {np.unique(np.round(z[0, good], 6))}")
    r = polish(bg, 0.0, T, np.array([bg.x0, bg.pi0 * bg.x0])); d = orbit_numbers(r[1], r[2], T)
    check("Omega", abs(d["Omega"] - Om) < 1e-8, f"found {d['Omega']:.12f}, from phi' at the point {Om:.12f}")
    check("Lyapunov exponent", abs(d["lyap"] - lam) < 1e-8 and lam > 0.01, f"found {d['lyap']:.12f}, largest Re of the eigenvalues of the flow's Jacobian {lam:.12f}")
    st = survey(bg, nx=30, ns=30, nhalf=12, nsteps=80, nfix=12)
    check("survey sees the ray", st["alive_end"] > 0, f"{st['alive_end']} of {st['starts']} starts alive after 12 periods (a planted ray with L > 0 must leave some)")
    finish()


TABLE_COLS = ["state", "D", "Delta", "starts", "alive_0", "alive_1", "alive_2", "alive_3", "alive_4", "alive_5", "alive_6", "alive_8", "alive_12", "alive_16", "alive_24", "max_gone_half_periods",
              "via_cone", "reflected_rays", "failed", "slowest_start_x", "slowest_start_s", "fixed_P1", "best_res_P1", "fixed_P2", "best_res_P2"]


def cmd_table():
    """light_rays.py table STATE.npz ... --out=light_rays_table.csv [--nhalf= --nx= --ns= --nsteps=]: one row per state.  STATE.npz are the samples made by
    `light_rays.py sample STATE --out=DIR`"""
    import csv
    opt = {k: int(v) for k, v in kw.items() if k in ("nx", "ns", "nhalf", "nsteps")}; rows = []
    for f in ARGS[1:]:
        st = State(f); r = survey(st, **opt); r["state"] = os.path.basename(f)[:-4]; r["max_gone_half_periods"] = r["max_gone"]
        rows.append([r.get(c, "") if not isinstance(r.get(c, ""), float) else f"{r[c]:.9g}" for c in TABLE_COLS]); print(r["state"], {c: r.get(c) for c in ("D", "alive_1", "alive_2", "alive_4", "alive_24", "fixed_P1", "fixed_P2")}, flush=True)
    new = not os.path.exists(kw["out"])
    with open(kw["out"], "a", newline="") as h:
        w = csv.writer(h, lineterminator="\n")
        if new: w.writerow(TABLE_COLS)
        w.writerows(rows)


def cmd_sample():
    """light_rays.py sample STATE.npz --out=DIR [--Nq=40] [--refine=1]: the background on Chebyshev nodes in x^2 and equally spaced tau, made with mode_wave_grid.py's sampler (the stored
    states' own series and integrator).  DIR/NAME_nqNN.npz holds F (5, Nq + 1, N) = p, m, a, c, g and omega, n."""
    sys.path.insert(0, os.path.join(HERE, "..", "inner_conv")); sys.argv = sys.argv[:1]
    import mode_wave_grid as W
    nq = int(kw.get("Nq", 40)); os.makedirs(kw["out"], exist_ok=True)
    for f in ARGS[1:]:
        F, om, n = W.sample(f, nq, refine=int(kw.get("refine", 1))); assert np.isfinite(F).all(), "not finite: raise --refine"; np.savez(os.path.join(kw["out"], f"{os.path.basename(f)[:-4]}_nq{nq}.npz"), F=F, om=om, n=n)


def cmd_paths():
    """light_rays.py paths STATE.npz ... --out=light_rays_paths.csv: twelve rays (x0 in 0.2, 0.5, 0.8; s0 in -0.9, -0.5, 0, 0.5) from tau = 0, until they cross x = 1"""
    import csv
    rows = []
    for f in ARGS[1:]:
        st = State(f); name = os.path.basename(f)[:-4]; X, Sg = np.meshgrid([0.2, 0.5, 0.8], [-0.9, -0.5, 0.0, 0.5]); X, Sg = X.ravel(), Sg.ravel()
        a0 = st.eval(0.0, X)[0]; z = np.stack([X, a0 * Sg / np.sqrt(1 - Sg ** 2)]); nst = 600; T = 4 * st.Delta / 2
        _, _, _, alive, (ts, path), tl = rk4(st, 0.0, T, z, nst, (st.XLO, 1.0), record=nst)
        for j in range(X.size):
            keep = [(t, x) for t, x in zip(ts, path[:, 0, j]) if not np.isfinite(tl[j]) or t < tl[j] - 1e-9]
            if np.isfinite(tl[j]): keep.append((tl[j], 1.0))
            for t, x in keep: rows.append([name, st.n + 2, st.Delta, j, f"{X[j]:g}", f"{Sg[j]:g}", f"{t / st.Delta:.6f}", f"{x:.6f}"])
    with open(kw["out"], "w", newline="") as h:
        w = csv.writer(h, lineterminator="\n"); w.writerow(["state", "D", "Delta", "ray", "x0", "s0", "tau_over_Delta", "x"]); w.writerows(rows)


def cmd_plot():
    """light_rays.py plot --table=CSV --paths=CSV --out=SVG: rays in the (x, tau) plane at two D, and how many starts are still inside the light cone"""
    import csv, math
    sys.path.insert(0, os.path.join(HERE, "..", "..", "hp")); import data_graphs as G
    tab = list(csv.DictReader(open(kw["table"]))); pts = list(csv.DictReader(open(kw["paths"])))
    svg = G.Svg(1000, surface="#ffffff"); y = G.caption(svg, 16, 26, "No light ring: rays leave through the light cone", "Twelve rays each in solution 1 at D = 4 and D = 10. Dots on the top line mark the exits, all within one echo.")
    ordered = sorted({(float(r["D"]), r["state"]) for r in tab}); Ds = [d for d, _ in ordered]
    panels = [(4.0, "D = 4"), (10.0, "D = 10")]
    for ip, (D0, label) in enumerate(panels):
        x0 = 70 + ip * 470; X, Y = G.axes(svg, x0, y + 20, 400, 300, (0, 4, "lin"), (0, 1.05, "lin"), "time since the start (echoes)", "x = r / (-t)", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}") if False else G.axes(svg, x0, y + 20, 400, 300, (0, 1), (0, 1.05), "time since the start (echoes)", "x = r / (-t)", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
        svg.text(x0 + 392, Y(0.04), label, size=14, fill=G.INK, weight=700, anchor="end")
        svg.line(x0, Y(1.0), x0 + 400, Y(1.0), G.INK, 1.5); svg.text(x0 + 392, Y(1.0) - 5, "light cone x = 1", size=11, fill=G.INK, anchor="end")
        rs = [r for r in pts if abs(float(r["D"]) - D0) < 0.5]
        for j in sorted({int(r["ray"]) for r in rs}):
            rr = [r for r in rs if int(r["ray"]) == j]; col = G.SERIES[j % 8]
            svg.add(f'<polyline fill="none" stroke="{col}" stroke-width="1.4" stroke-opacity="0.8" points="' + " ".join(f"{X(float(r['tau_over_Delta'])):.1f},{Y(min(float(r['x']), 1.05)):.1f}" for r in rr) + '"/>')
            e = rr[-1]; svg.add(f'<circle cx="{X(float(e["tau_over_Delta"])):.1f}" cy="{Y(min(float(e["x"]), 1.0)):.1f}" r="4.5" fill="{col}" stroke="{G.SURFACE}" stroke-width="1"><title>x0 {e["x0"]}, s0 {e["s0"]}: leaves at {float(e["tau_over_Delta"]):.3f} echoes</title></circle>')
    y2 = y + 380; y2 = G.caption(svg, 16, y2, "How many of the 7200 starts are still inside", "One line per dimension D, 4 to 67.7. Starts: a 60 x 60 grid of places and directions at two times in the echo.")
    ks = [0, 1, 2, 3, 4, 5, 6]; lo = 5e-5; X2, Y2 = G.axes(svg, 70, y2 + 20, 860, 230, (0, 6), (lo, 1.0, "log"), "time since the start (half echoes)", "share still inside (bottom edge: none)", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    rows = sorted((r for r in tab if "M48" not in r["state"]), key=lambda r: float(r["D"]))
    for i, r in enumerate(rows):
        col = G.SERIES[i]; v = [max(int(r[f"alive_{k}"]) / int(r["starts"]), lo) for k in ks]
        svg.add(f'<polyline fill="none" stroke="{col}" stroke-width="1.6" points="' + " ".join(f"{X2(k):.1f},{Y2(a):.1f}" for k, a in zip(ks, v)) + '"/>')
        for k, a in zip(ks, v): svg.add(f'<circle cx="{X2(k):.1f}" cy="{Y2(a):.1f}" r="4" fill="{col}" stroke="{G.SURFACE}" stroke-width="1"><title>D {float(r["D"]):g}: {int(r[f"alive_{k}"])} of {r["starts"]} inside after {k} half echoes</title></circle>')
        if i < 2: svg.text(X2(3) + 9, Y2(v[3]) - 3, f"D = {float(r['D']):g}", size=12, fill=col, weight=700)
    svg.text(X2(3) - 10, Y2(lo) - 8, "D = 6 to 67.7: none", size=12, fill=G.INK, anchor="end")
    h = G.footnote(svg, ["light_rays.py; light_rays_table.csv, light_rays_paths.csv"], None, [], y2 + 310, "https://github.com/nmoinvaz/choptuik-large-d")
    open(kw["out"], "w").write(svg.finish(h)); print("wrote", kw["out"])


def cmd_lookup():
    """The return map over half an echo on the Table against the one on the background itself: 40 rays that stay and 40 that leave on the table, from 3000 starts drawn from the range of `rings`' grid.  Bar:
    the same rays stay, 20 at least, and their end points (x, y) differ by less than 1e-5 of 1 + |dP|.  A first bar, 1e-5 on a, alpha and both derivatives themselves, was missed at D <= 4: the samples'
    own a_xx is noise for x > 0.5 there (up to 90 at D = 3.4, near x = 1), and it enters only Newton's slope"""
    rng = np.random.default_rng(1); X, sg = np.exp(rng.uniform(np.log(0.004), np.log(0.9), 3000)), rng.uniform(-0.96, 0.96, 3000); ns = int(kw.get("nsteps", 200))
    for f in ARGS[1:]:
        b = State(f); T = b.Delta / 2; tb = Table(b, T, *((24, 60) if MUT == "coarse" else ())); z = np.stack([X, b.eval(0.0, X)[0] * sg / np.sqrt(1 - sg ** 2)])
        u, _, _, au = rk4(tb, 0.0, T, z, ns, (b.XLO, 1.0))[:4]; j = np.concatenate([np.flatnonzero(au)[:40], np.flatnonzero(~au)[:40]]); u, au = u[:, j], au[j]
        v, Phi, _, av = rk4(b, 0.0, T, z[:, j], ns, (b.XLO, 1.0))[:4]; on = au & av; other = int((au != av).sum()); miss = (np.abs(u - v).max(0) / (1 + np.abs(Phi).max((0, 1))))[on].max(initial=0.0)
        check(f"{os.path.basename(f)[:-4]}: table of {tb.nt} x {tb.nx}", other == 0 and on.sum() >= 20 and miss < 1e-5, f"{on.sum()} rays stay on both, {other} on one only, their ends off by {miss:.1e}")
    finish()


def cmd_rings():
    """light_rays.py rings STATE.npz ... --out=light_rays_rings.csv: every ray that comes back to the same x and direction after --mult half echoes, found by Newton from a
    grid of starts at tau = 0.  slope_miss: how far the interpolated c breaks x c_x = (n - 1) c (a^2 - 1), x from 0.02 to 0.9.  The return map keeps areas (det = 1), so |trace| < 2 is a stable ring and |trace| > 2 an unstable one"""
    import csv
    mult, rows = int(kw.get("mult", 1)), []
    for f in ARGS[1:]:
        b = State(f); name = os.path.basename(f)[:-4]; found = []
        z, Phi, ang, nr, rest = closed_rays(b, np.geomspace(0.004, 0.9, 26), np.linspace(-0.96, 0.96, 21), int(kw.get("nsteps", 200)), (b.XLO, 1.0), mult=mult)
        for j in np.flatnonzero(nr < 1e-9):
            if all(abs(z[0, j] - o[0]) > 1e-5 or abs(z[1, j] - o[1]) > 1e-4 for o in found):
                P = Phi[:, :, j]; found.append((z[0, j], z[1, j], abs(ang[j]) / 2 / np.pi, P[0, 0] + P[1, 1], P[0, 0] * P[1, 1] - P[0, 1] * P[1, 0]))
        found.sort(); print(f"{name}: {len(found)} closed rays, best residual of the other starts {rest:.1e}", *(f"\n    x {o[0]:.6f} turns {o[2]:.4f} trace {o[3]:+.4f} {'stable' if abs(o[3]) < 2 else 'unstable'}" for o in found))
        miss = max(b.spectral_cx_miss(t, np.array([0.02, 0.04, 0.06, 0.1, 0.2, 0.4, 0.7, 0.9])).max() for t in np.linspace(0, b.Delta / 2, 21)); print(f"    slope of the lapse: worst relative miss {miss:.1e}")
        rows += [[name, f"{b.n + 2:.6g}", mult, *(f"{v:.9g}" for v in o), "stable" if abs(o[3]) < 2 else "unstable", f"{miss:.1e}"] for o in found] or [[name, f"{b.n + 2:.6g}", mult, "", "", "", "", "", "none", f"{miss:.1e}"]]
    if "out" in kw:
        with open(kw["out"], "w", newline="") as h:
            w = csv.writer(h, lineterminator="\n"); w.writerow(["state", "D", "half_echoes", "x", "y", "turns", "trace", "det", "kind", "slope_miss"]); w.writerows(rows)


def cmd_cone():
    """light_rays.py cone STATE.npz ... --J=cone_law_J.csv --out=light_rays_cone.csv: the radial ray that stays on the light cone (s = -1, x = 1) has the linearization
    d(x - 1)/dtau = (1 - c_x)(x - 1), c_x(tau, 1) = (n - 1)(a(tau, 1)^2 - 1) from x c_x = (n - 1) c (a^2 - 1) at c = 1.  Its Lyapunov exponent is the mean of 1 - c_x over an
    echo; the claim to test is that it equals 1 - x of cone_law_J.csv (the surface gravity of Gundlach, Hilditch and Martin-Garcia)."""
    import csv
    J = [r for r in csv.DictReader(open(kw["J"])) if r["solution"] == "1"]; rows = []
    for f in ARGS[1:]:
        z = np.load(f); n = float(z["n"]); acone = z["F"][2, -1, :]; kappa = float(np.mean(1 - (n - 1) * (acone ** 2 - 1))); D = n + 2
        if MUT == "k": kappa += 1e-3
        m = [r for r in J if abs(float(r["D"]) - D) < 2e-3]; ref = 1 - float(m[0]["x"]) if m else float("nan")
        rows.append([os.path.basename(f)[:-4], f"{D:.6g}", f"{kappa:.9f}", "" if not m else f"{ref:.9f}", "" if not m else f"{kappa - ref:.2e}"])
        print(rows[-1], flush=True)
    bad = [r for r in rows if r[3] and abs(float(r[4])) > 5e-5]
    if "out" in kw:
        with open(kw["out"], "w", newline="") as h:
            w = csv.writer(h, lineterminator="\n"); w.writerow(["state", "D", "cone_lyapunov", "one_minus_x", "difference"]); w.writerows(rows)
    check("cone exponent = 1 - x", not bad and any(r[3] for r in rows), f"{sum(1 for r in rows if r[3])} states with a row in cone_law_J.csv, worst difference {max((abs(float(r[4])) for r in rows if r[3]), default=float('nan')):.1e} (bar 5e-5)")
    finish()


def cmd_waves():
    """light_rays.py waves --grid=A.csv,B.csv --out=light_rays_waves.csv: from the `modes` rows of mode_wave_grid2.py (--all=1) every eigenvalue of each (type, D, l), in the order of Re,
    with delta = Re + l (the distance from the flat -l), the change under Nx - 2 and M - 4, and `reproduced` (both changes at most 3e-2).  The bar written before the run: the
    rightmost reproduced rate of every l has |delta| <= 0.5.  Reported by type: a type that misses exits 1."""
    import csv
    rows = [r for f in kw["grid"].split(",") for r in csv.DictReader(open(f))]; out = []; groups = {}
    for r in rows: groups.setdefault((r["type"], r["D"], int(r["l"])), []).append(r)
    right = {}
    for (ty, D, l), g in sorted(groups.items()):
        g = sorted(g, key=lambda r: -float(r["lambda_re"]))
        for k, r in enumerate(g):
            ch = max(float(r["change_Nx"]), float(r["change_M"])); lam = float(r["lambda_re"]) + (0.6 if MUT == "delta" else 0.0); ok = ch <= 3e-2
            out.append([ty, D, l, k, f"{lam:.7f}", r["lambda_im"], f"{lam + l:+.5f}", f"{ch:.2e}", "yes" if ok else "no"])
            if ok and (ty, D, l) not in right: right[(ty, D, l)] = (lam + l, lam, float(r["lambda_im"]))
    with open(kw["out"], "w", newline="") as h:
        w = csv.writer(h, lineterminator="\n"); w.writerow(["type", "D", "l", "rank_by_Re", "lambda_re", "lambda_im", "delta", "change", "reproduced"]); w.writerows(out)
    for (ty, D, l), g in sorted(groups.items()):
        real = sorted((r for r in g if abs(float(r["lambda_im"])) < 1e-3 and max(float(r["change_Nx"]), float(r["change_M"])) <= 3e-2), key=lambda r: -float(r["lambda_re"]))
        if len(real) > 1: print(f"  {ty} D {D} l {l}: steps between reproduced real rates " + ", ".join(f"{float(a['lambda_re']) - float(b['lambda_re']):.4f}" for a, b in zip(real, real[1:])))
    for ty in ("tensor", "vector"):
        for D in sorted({k[1] for k in groups if k[0] == ty}, key=float):
            sel = {k[2]: v for k, v in right.items() if k[0] == ty and k[1] == D}; bad = {l: v[0] for l, v in sel.items() if abs(v[0]) > 0.5}
            print(f"  {ty} D {D}: l computed {sorted({k[2] for k in groups if k[0] == ty and k[1] == D})}; rightmost reproduced Re + l by l: " + (", ".join(f"{l}: {v[0]:+.3f}" for l, v in sorted(sel.items())) or "none"))
            check(f"{ty} D {D}: rightmost reproduced rate within 0.5 of -l", bool(sel) and not bad, f"{len(sel)} of the l values have a reproduced rate" + (f"; missed at l = {sorted(bad)}" if bad else ""))
    finish()


def cmd_nullcline():
    """light_rays.py nullcline STATE.npz ...: x'' at the points where x' = 0 (s = -x/c), over tau in one half echo and 0 < x < 1.  If it were positive everywhere, x would have no maximum, and no
    ray could stay at bounded x.  It is not (this is a negative result: the sign argument does not close, and the scan carries the claim)."""
    rows = []
    for f in ARGS[1:]:
        b = State(f); xs = np.linspace(0.005, 0.999, 300); out = []; d = 1e-5
        for t in np.linspace(0, b.Delta / 2, 25, endpoint=False):
            a, ax, axx, al, alx, alxx = b.eval(t, xs); c = al / a; s_ = -xs / c; y = a * s_ / np.sqrt(1 - s_ ** 2)
            X, Y, Ph, J = field_y(b, t, xs, y)
            ft = (field_y(b, t + d, xs, y)[0] - field_y(b, t - d, xs, y)[0]) / (2 * d)
            out.append(ft + J[0, 1] * Y)
        out = np.array(out); i = np.unravel_index(out.argmin(), out.shape)
        print(f"{os.path.basename(f)[:-4]}: x'' on x' = 0: min {out.min():+.4f} at x = {xs[i[1]]:.3f}, max {out.max():+.3f}")
        rows.append([os.path.basename(f)[:-4], f"{b.n + 2:.6g}", f"{out.min():+.5f}", f"{xs[i[1]]:.3f}", f"{out.max():+.3f}"])
    if "out" in kw:
        import csv
        with open(kw["out"], "w", newline="") as h:
            w = csv.writer(h, lineterminator="\n"); w.writerow(["state", "D", "xdd_min", "x_at_min", "xdd_max"]); w.writerows(rows)


if __name__ == "__main__":
    cmds = {"derive": cmd_derive, "static": cmd_static, "flat": cmd_flat, "planted": cmd_planted, "table": cmd_table, "sample": cmd_sample, "paths": cmd_paths, "rings": cmd_rings, "lookup": cmd_lookup, "cone": cmd_cone, "waves": cmd_waves, "nullcline": cmd_nullcline, "plot": cmd_plot}
    if not ARGS or ARGS[0] not in cmds: sys.exit(__doc__)
    cmds[ARGS[0]]()
