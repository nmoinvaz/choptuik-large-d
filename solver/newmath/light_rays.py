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
    light_rays.py flat   [--mutate=shift]               planted: flat space has no bounded ray (monotone: x' = x - 1 ... see notes), and the scan says so
    light_rays.py static [--mutate=r]                   planted: Schwarzschild r = 3M, D = 4: Omega and Lyapunov to 1e-8, found by the scan
Needs numpy, scipy, sympy.
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
kw = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[1:] if v.startswith("--"))
MUT = kw.get("mutate")
assert MUT in (None, "sign", "shift", "jac", "r"), MUT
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


class TestBg(Bg):
    """analytic functions with nothing special about them, for the checks of `derive`"""
    sh = 1

    def eval(s, tau, x):
        a = 1 + x ** 2 / 4 + 0.1 * np.sin(tau) * x; ax = x / 2 + 0.1 * np.sin(tau); axx = 0.5 + 0 * x
        al = 0.6 + 0.3 * x ** 2 + 0.05 * np.cos(2 * tau) * x ** 3; alx = 0.6 * x + 0.15 * np.cos(2 * tau) * x ** 2
        alxx = 0.6 + 0.3 * np.cos(2 * tau) * x
        return a, ax, axx, al, alx, alxx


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


def rk4(bg, tau0, T, z, nsteps, xlim=None, record=0):
    """z (2, B) from tau0 over T in nsteps of RK4 with the variational matrix and the angle.  Returns zT, Phi (2, 2, B), angle, alive, and
    the path z(tau) at `record` equally spaced times when asked.  A ray that leaves xlim = (lo, hi) is frozen at the edge, alive False."""
    B = z.shape[1]; z = z.copy(); Phi = np.zeros((2, 2, B)); Phi[0, 0] = Phi[1, 1] = 1; ang = np.zeros(B); alive = np.ones(B, bool)
    h = T / nsteps; path = []; tp = []; tleave = np.full(B, np.nan)
    def f(t, z, Phi):
        X, P, Ph, J = field(bg, t, z[0], z[1]); return np.stack([X, P]), np.einsum("ijb,jkb->ikb", J, Phi), Ph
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
            out = (z[0] < xlim[0]) | (z[0] > xlim[1]) | ~np.isfinite(z[0]) | ~np.isfinite(z[1])
            tleave[out & alive] = t + h; alive &= ~out
            z[0] = np.clip(np.nan_to_num(z[0], nan=xlim[1]), *xlim); z[1] = np.nan_to_num(z[1], nan=0.0)
    return z, Phi, ang, alive, ((np.array(tp), np.array(path)) if record else None), tleave


def flow_ivp(bg, tau0, T, z0, rtol=1e-13, atol=1e-14):
    """one ray with DOP853: (z(T), Phi, angle)"""
    from scipy.integrate import solve_ivp
    def f(t, y):
        X, P, Ph, J = field(bg, t, y[0:1], y[1:2]); Phi = y[3:].reshape(2, 2); dPhi = J[:, :, 0] @ Phi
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


def newton_scan(bg, tau0, T, x_grid, s_grid, nsteps=400, xlim=None, iters=40, mult=1):
    """Newton from a grid of starts (x, pi = a s / (x sqrt(1 - s^2))) for P^mult(z) = z.  Returns the converged points and the best residual of the others"""
    X, Sg = np.meshgrid(x_grid, s_grid); X, Sg = X.ravel(), Sg.ravel()
    a0 = bg.eval(tau0, X)[0]; z = np.stack([X, a0 * Sg / (X * np.sqrt(1 - Sg ** 2))])
    def P(z):
        Phi = None; zz = z; ang = 0; tot = np.eye(2)[:, :, None] * np.ones(z.shape[1])
        al = np.ones(z.shape[1], bool)
        for m in range(mult):
            zz, Ph, an, a_, _, _ = rk4(bg, tau0 + m * T, T, zz, nsteps, xlim); tot = np.einsum("ijb,jkb->ikb", Ph, tot); ang = ang + an; al &= a_
        return zz, tot, ang, al
    zT, Phi, ang, alive = P(z); r = zT - z; nr = np.abs(r).max(0); nr[~alive] = np.inf
    for _ in range(iters):
        A = Phi - np.eye(2)[:, :, None]; det = A[0, 0] * A[1, 1] - A[0, 1] * A[1, 0]
        det = np.where(np.abs(det) < 1e-14, 1e-14, det)
        dz = np.stack([-(A[1, 1] * r[0] - A[0, 1] * r[1]) / det, -(-A[1, 0] * r[0] + A[0, 0] * r[1]) / det])
        lim = np.minimum(1.0, 0.25 * (1 + np.abs(z)) / np.maximum(np.abs(dz), 1e-300))
        newz = z + lim * dz; newz[0] = np.maximum(newz[0], 1e-3)
        zT2, Phi2, ang2, alive2 = P(newz); r2 = zT2 - newz; nr2 = np.abs(r2).max(0); nr2[~alive2] = np.inf
        ok = nr2 < nr
        z = np.where(ok, newz, z); zT = np.where(ok, zT2, zT); Phi = np.where(ok, Phi2, Phi); ang = np.where(ok, ang2, ang); r = np.where(ok, r2, r); nr = np.where(ok, nr2, nr)
        if (nr < 1e-12).all(): break
    return z, Phi, ang, nr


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
    good = nr < 1e-11; check("scan finds the planted ray", good.sum() > 0 and np.allclose(z[0, good], rc, atol=1e-6), f"{good.sum()} of {len(nr)} starts converge, all at x = {np.unique(np.round(z[0, good], 6))}, pi = {np.abs(z[1, good]).max():.1e}")
    s = polish(bg, 0.0, T, z[:, good][:, 0]); d = orbit_numbers(s[1], s[2], T)
    check("Omega", abs(d["Omega"] - Om) < 1e-8, f"found {d['Omega']:.12f}, 1/(3 sqrt 3 M) from the formula {Om:.12f}, difference {abs(d['Omega'] - Om):.1e}")
    check("Lyapunov exponent", abs(d["lyap"] - lam) < 1e-8, f"found {d['lyap']:.12f}, Cardoso et al. eq. (11) {lam:.12f}, difference {abs(d['lyap'] - lam):.1e}")
    finish()


def cmd_flat():
    bg = Flat()
    # invariant e^tau S: the conserved energy over L, so x >= e^tau / (e^tau S) ... i.e. x >= b e^tau with b = L / E
    z0 = np.array([[0.2, 0.5, 0.9, 0.3], [-3.0, -0.5, 1.0, 0.0]])
    nsteps = 4000; T = 6.0
    zT, Phi, ang, alive, path, _ = rk4(bg, 0.0, T, z0, nsteps, None, record=60)
    ts, path = path
    a = bg.eval(0.0, path[:, 0])[0]
    S = np.sqrt(path[:, 1] ** 2 / a ** 2 + 1 / path[:, 0] ** 2); I = np.exp(ts)[:, None] * S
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


if __name__ == "__main__":
    cmds = {"derive": cmd_derive, "static": cmd_static, "flat": cmd_flat}
    if not ARGS or ARGS[0] not in cmds: sys.exit(__doc__)
    cmds[ARGS[0]]()
