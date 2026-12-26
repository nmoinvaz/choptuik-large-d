#!/usr/bin/env python3
"""Numerical check of the diagonal part of step 2 (#1329, leandiag; proof/FORMAL.md rows 91 to 93).

Shares with the Lean only the statements: the operator of notes/NO_ECHO_LARGE_D.md, step 2,

    e(w) = - int_0^oo e^(-t) b(a(s(t)), e(s(t))) g(t) dt,   s(t) = w + t c (0 <= t <= tau), then to the right,

c = 1 + i, tau = max(0, min(R - Im w, -R - Re w)), g(t) = c e^(-it) for t <= tau, e^(-i tau) after, and
b(a1, a2, a3, e) = (e - 1) (1/(1 + a1 (e - 1) + a1 (a1 - a3)/4 (e - 1)^2) - 1 + (5 a1 - a2)/2 - a3).

On the set  Om = {-m <= y <= l, y >= R or x - y <= -2R or (0 <= y and x >= R)}  with synthetic coefficients that are
holomorphic, real on the line y = l and at most 1/32 in modulus (a grid of mesh h, the iteration from 0):

  1. contraction: successive sup differences shrink by at most (15/64) sqrt 2, and |e| <= (17/64) sqrt 2 < 1/2;
  2. e is the fixed point (residual of one more step);
  3. e is real on the line y = l;
  4. e is holomorphic (Cauchy-Riemann) and solves e' = e + b: the residuals tend to 0 like h^2 from h to h/2;
  5. path independence: the value at a diagonal point equals the value along the vertical-then-horizontal path;
  6. uniqueness: the iteration from another start in the ball reaches the same function;
  7. the decay estimate |e| <= 200/d, in the constants of the proof (K1 + K2 e^(-u) <= 200/d).

    python3 review/check_leandiag.py                    # exit 0
    python3 review/check_leandiag.py --mutate=NAME      # exit 1; NAME in phase, direction, tau, cr, real, contract,
                                                         #   alt, decay, ode
"""
import sys, math
import numpy as np

MUT = None
for a in sys.argv[1:]:
    if a.startswith("--mutate="):
        MUT = a.split("=", 1)[1]
C = 1 + 1j
SQ2 = math.sqrt(2.0)

R, M_, L_ = 1.0, 3.0, 6.0          # R, m, l
AMP = (0.02, -0.015, 0.018)


def coeffs(w):
    amp = AMP
    if MUT == "contract":
        amp = (0.5, -0.4, 0.45)
    shift = 0.7j if MUT == "real" else 0.0
    d = 1 + ((w - 1j * L_ + shift) ** 2) / 400.0
    return amp[0] / d, amp[1] / d, amp[2] / d


def bfun(a1, a2, a3, e):
    h = e - 1
    return h * (1.0 / (1 + a1 * h + a1 * (a1 - a3) / 4 * h * h) - 1 + (5 * a1 - a2) / 2 - a3)


def in_om(x, y):
    return (-M_ - 1e-9 <= y <= L_ + 1e-9) and (y >= R - 1e-9 or x - y <= -2 * R + 1e-9 or (y >= -1e-9 and x >= R - 1e-9))


def tau_of(x, y):
    t = max(0.0, min(R - y, -R - x))
    if MUT == "tau":
        t = max(0.0, R - y)
    return t


class Grid:
    def __init__(self, h, xmin=-30.0, xmax=12.0):
        self.h = h
        self.nx = int(round((xmax - xmin) / h)) + 1
        self.ny = int(round((L_ + M_) / h)) + 1
        self.x = xmin + h * np.arange(self.nx)
        self.y = -M_ + h * np.arange(self.ny)
        self.mask = np.zeros((self.nx, self.ny), bool)
        for i, x in enumerate(self.x):
            for k, y in enumerate(self.y):
                self.mask[i, k] = in_om(x, y)
        X, Y = np.meshgrid(self.x, self.y, indexing="ij")
        self.W = X + 1j * Y
        self.A = coeffs(self.W)

    def path(self, i, k):
        """index pairs along the path from grid point (i, k): diagonal steps then horizontal"""
        x, y = self.x[i], self.y[k]
        tau = tau_of(x, y)
        n1 = int(round(tau / self.h))
        pts = []
        ii, kk = i, k
        for n in range(n1 + 1):
            pts.append((ii, kk, n * self.h))
            if n < n1:
                ii += 1
                kk += 1
        t = n1 * self.h
        for j in range(i + n1 + 1, self.nx):
            t += self.h
            pts.append((j, kk, t))
        return tau, n1, pts

    def apply(self, e):
        out = np.zeros_like(e)
        h = self.h
        for i in range(self.nx):
            for k in range(self.ny):
                if not self.mask[i, k]:
                    continue
                tau, n1, pts = self.path(i, k)
                ts = np.array([p[2] for p in pts])
                ii = np.array([p[0] for p in pts])
                kk = np.array([p[1] for p in pts])
                b = bfun(self.A[0][ii, kk], self.A[1][ii, kk], self.A[2][ii, kk], e[ii, kk])
                w = np.exp(-ts) * b
                g = np.where(ts <= tau + 1e-12, C * np.exp(-1j * ts), np.exp(-1j * tau))
                if MUT == "phase":
                    g = np.where(ts <= tau + 1e-12, C, 1.0 + 0j)
                if MUT == "direction":
                    g = np.where(ts <= tau + 1e-12, (1 - 1j) * np.exp(-1j * ts), np.exp(-1j * tau))
                f = w * g
                # trapezoid on [0, tau] (points 0..n1) and on [tau, end] (points n1.. end), jump of g at tau
                n_a = n1 + 1
                I1 = 0.0
                if n1 > 0:
                    I1 = h * (f[:n_a].sum() - 0.5 * f[0] - 0.5 * f[n1])
                if len(ts) > n1 + 1:
                    f2 = w[n1:] * np.exp(-1j * tau)
                    I2 = h * (f2.sum() - 0.5 * f2[0] - 0.5 * f2[-1])
                else:
                    I2 = 0.0
                out[i, k] = -(I1 + I2)
        return out


def solve(grid, e0=None, tol=1e-13, maxit=60):
    e = np.zeros((grid.nx, grid.ny), complex) if e0 is None else e0.copy()
    diffs = []
    for it in range(maxit):
        en = grid.apply(e)
        d = np.max(np.abs(en - e)[grid.mask])
        diffs.append(d)
        e = en
        if d < tol:
            break
    return e, diffs


def interior_points(grid, xlo=-20.0, xhi=-6.0):
    pts = []
    for i in range(2, grid.nx - 2):
        for k in range(2, grid.ny - 2):
            x, y = grid.x[i], grid.y[k]
            if xlo <= x <= xhi and grid.mask[i - 1:i + 2, k - 1:k + 2].all() and -M_ + 0.6 < y < L_ - 0.6:
                pts.append((i, k))
    return pts


def residuals(grid, e):
    h = grid.h
    cr, ode = 0.0, 0.0
    for (i, k) in interior_points(grid):
        ex = (e[i + 1, k] - e[i - 1, k]) / (2 * h)
        ey = (e[i, k + 1] - e[i, k - 1]) / (2 * h)
        b = bfun(grid.A[0][i, k], grid.A[1][i, k], grid.A[2][i, k], e[i, k])
        cr = max(cr, abs(ey + 1j * ex) if MUT == "cr" else abs(ey - 1j * ex))
        rhs = e[i, k] + b
        if MUT == "ode":
            rhs = e[i, k] - b
        ode = max(ode, abs(ex - rhs))
    return cr, ode


def alt_path_value(grid, e, i, k):
    """value at a diagonal point from the vertical-then-horizontal path: -int e^(w-s) b ds"""
    h = grid.h
    x, y = grid.x[i], grid.y[k]
    n_up = int(round((R - y) / h))
    # vertical leg from (i, k) to (i, k + n_up): s = w + i t, ds = i dt, weight e^(w - s) = e^(-i t)
    ts = h * np.arange(n_up + 1)
    kk = k + np.arange(n_up + 1)
    b = bfun(grid.A[0][i, kk], grid.A[1][i, kk], grid.A[2][i, kk], e[i, kk])
    f = np.exp(-1j * ts) * 1j * b
    if MUT == "alt":
        f = np.exp(-1j * ts) * b
    I1 = h * (f.sum() - 0.5 * f[0] - 0.5 * f[-1]) if n_up > 0 else 0.0
    # horizontal leg from (i, k + n_up) to the right, weight e^(-i (R - y)) e^(-t)
    kend = k + n_up
    jj = np.arange(i, grid.nx)
    tt = h * np.arange(len(jj))
    b2 = bfun(grid.A[0][jj, kend], grid.A[1][jj, kend], grid.A[2][jj, kend], e[jj, kend])
    f2 = np.exp(-tt) * b2 * np.exp(-1j * (R - y))
    I2 = h * (f2.sum() - 0.5 * f2[0] - 0.5 * f2[-1])
    return -(I1 + I2)


def decay_chain():
    """K1 + K2 e^(-u) <= 200/d with K1 = (17/2) sqrt2 * 4/min(u, D0), K2 = (17/64) sqrt2, u = |x|/2, d = min(|w|, D0)"""
    C_const = 100.0 if MUT == "decay" else 200.0
    rng = np.random.default_rng(1)
    worst = 0.0
    for _ in range(20000):
        x = -(256.0 + 10 ** rng.uniform(0, 6))
        y = rng.uniform(-abs(x), abs(x))
        D0 = 128.0 + 10 ** rng.uniform(0, 6)
        u = -x / 2
        nrm = math.hypot(x, y)
        d = min(nrm, D0)
        K1 = 8.5 * SQ2 * 4.0 / min(u, D0)
        K2 = 17.0 / 64 * SQ2
        worst = max(worst, (K1 + K2 * math.exp(-u)) * d)
    return worst, C_const


def main():
    ok = True
    res = {}
    for h in (0.5, 0.25):
        g = Grid(h)
        e, diffs = solve(g)
        ratios = [diffs[n + 1] / diffs[n] for n in range(len(diffs) - 1) if diffs[n] > 1e-9]
        r = max(ratios)
        supe = np.max(np.abs(e)[g.mask])
        e2 = g.apply(e)
        fix = np.max(np.abs(e2 - e)[g.mask])
        line_k = int(round((L_ + M_) / h))
        real = np.max(np.abs(e[:, line_k].imag))
        cr, ode = residuals(g, e)
        # path independence at some diagonal points
        pi = 0.0
        for (i, k) in interior_points(g, -16.0, -8.0):
            if g.y[k] < R - 2 * h and g.x[i] - g.y[k] <= -2 * R - 2 * h:
                pi = max(pi, abs(alt_path_value(g, e, i, k) - e[i, k]))
        # uniqueness: start from another point of the ball
        rng = np.random.default_rng(3)
        e0 = (rng.uniform(-0.3, 0.3, e.shape) + 1j * rng.uniform(-0.3, 0.3, e.shape)) * 0.7
        e0 = np.where(g.mask, e0, 0)
        ealt, _ = solve(g, e0)
        uni = np.max(np.abs(ealt - e)[g.mask])
        res[h] = dict(ratio=r, sup=supe, fix=fix, real=real, cr=cr, ode=ode, pi=pi, uni=uni, it=len(diffs))
        print(f"h={h}: iterations {len(diffs)}, ratio {r:.4f}, sup|e| {supe:.4f}, fixed-point residual {fix:.1e}, "
              f"imag on line {real:.1e}, CR {cr:.2e}, ODE {ode:.2e}, path {pi:.2e}, other start {uni:.1e}")
    a, b = res[0.5], res[0.25]
    checks = {
        "contraction ratio <= (15/64) sqrt 2": b["ratio"] <= 15 / 64 * SQ2 * (1 + 1e-9),
        "|e| <= (17/64) sqrt 2": b["sup"] <= 17 / 64 * SQ2 + 1e-12,
        "fixed point": b["fix"] < 1e-11,
        "real on the line y = l": b["real"] < 1e-12,
        "Cauchy-Riemann small and second order": b["cr"] < 2e-3 and b["cr"] < a["cr"] / 2.5,
        "ODE small and second order": b["ode"] < 2e-3 and b["ode"] < a["ode"] / 2.5,
        "path independence": b["pi"] < 2e-3 and b["pi"] < a["pi"] / 2.5,
        "uniqueness": b["uni"] < 1e-10,
    }
    w, Cc = decay_chain()
    print(f"decay chain: worst (K1 + K2 e^-u) d = {w:.2f} against C = {Cc}")
    checks["decay constant"] = w <= Cc
    for name, v in checks.items():
        print(("ok   " if v else "FAIL ") + name)
        ok &= bool(v)
    print("exit", 0 if ok else 1)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
