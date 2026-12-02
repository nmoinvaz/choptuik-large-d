"""Track B2 (#1148): the path code, shared by every test of hp/trackb2/PLAN.md.

The centre-regular solution is carried from the centre to a real readout point x0 > 1 through Im x > 0 (sign = +1) or
Im x < 0 (sign = -1), in three legs (notes/LARGE_D_TRACKB2.md section 1):

  leg 1  the centre series (b2lib.centre_series) summed at x_c = rc^(1/2) e^(i sign phi0/2), z_c = rc e^(i sign phi0);
  leg 2  the ray arg x = sign phi0/2 from |x_c| to x0, in steps whose length is eta |x|;
  leg 3  the arc |x| = x0 from arg x = sign phi0/2 to 0, as chords of angle at most eta.

Legs 2 and 3 take Hermite-Obreshkov steps whose stability function is the [k/(k+2)] Pade approximant of e^z, which is
A- and L-stable (Hairer and Wanner, Solving ODEs II, IV.3 and IV.4; LARGE_D_TRACKB2 [^hw]). One step from x_a to
x_b = x_a + h solves, for y_b,

  sum_{j <= k+2} d_j h^j y^(j)(x_b) = sum_{j <= k} n_j h^j y^(j)(x_a),    N(z) = sum n_j z^j, D(z) = sum d_j z^j,

with y^(j) from the Taylor series of the solution through each point. That series is formed by Picard iteration on
acb_series (each pass fixes one more order). The implicit equation is solved by Newton with a forward-difference
Jacobian at relative step 2^(-P/2), and stops when a step cuts max|F| by less than 10x (its floor) or meets tol.

Models (the right-hand sides y' = F(x, y) in x):
  Free(lam, n)     form S with c = B = 1 (G = 0) and omega d/dtheta -> lam, one lane: T1. Then
                   p + m = x f_x and p - m = x (lam f + x f_x) with f = 2F1(lam/2, (lam+1)/2; (n+1)/2; x^2)
                   (checked symbolically, t1_free.py part map).
  FreeT(lam, n)    Free with its lambda-tangent fields carried along: d/dlambda of every value, without differences.
"""
import math

import numpy as np
from flint import acb, acb_mat, acb_series, arb, ctx

import b2lib as L


def mid(v):
    """the midpoint of an acb, radius dropped"""
    return acb(v.real.mid(), v.imag.mid())


def coef(s, j):
    c = s.coeffs()
    return c[j] if j < len(c) else acb(0)


def pade_exp(k):
    """[k/(k+2)] Pade approximant of e^z: (n_j), (d_j) as arb, N(z)/D(z) = e^z + O(z^(2k+3))"""
    F = math.factorial
    p, q = k, k + 2
    nn = [arb(F(p + q - j) * F(p)) / arb(F(p + q) * F(j) * F(p - j)) for j in range(p + 1)]
    dd = [arb((-1) ** j * F(p + q - j) * F(q)) / arb(F(p + q) * F(j) * F(q - j)) for j in range(q + 1)]
    return nn, dd


class Free:
    """T1's model: y = (p, m), one lane"""

    def __init__(self, lam, n):
        self.lam, self.n = acb(lam), arb(n)
        self.size = 2

    def aux0(self, x0, y0):
        return None

    def rhs(self, xs, Y, aux):
        p, m = Y
        nh = self.n / 2
        s = p + m
        px = (-self.lam * xs * p - p + nh * s) / (xs * (xs - 1))
        mx = (-self.lam * xs * m + m - nh * s) / (xs * (xs + 1))
        return [px, mx], None

    def centre(self, K):
        """centre series of (p, m) with p1 = lam/2, so that f(0) = 1"""
        p1 = np.array([self.lam / 2], dtype=object)
        F = L.centre_series(p1, np.array([acb(1)], dtype=object), arb(0), self.n, 1, K,
                            dth=lambda v: self.lam * v, free=True)
        return [F["p"][:, 0], F["m"][:, 0]]

    def readout(self, x, y):
        p, m = y
        return ((p - m) / x - (p + m)) / self.lam


class FreeT(Free):
    """T1's model with its lambda-tangent: y = (p, m, p_lam, m_lam), exact d/dlambda along the whole path"""

    def __init__(self, lam, n):
        super().__init__(lam, n)
        self.size = 4

    def rhs(self, xs, Y, aux):
        p, m, pl, ml = Y
        nh = self.n / 2
        lam = self.lam
        q1, q2 = xs * (xs - 1), xs * (xs + 1)
        px = (-lam * xs * p - p + nh * (p + m)) / q1
        mx = (-lam * xs * m + m - nh * (p + m)) / q2
        plx = (-xs * p - lam * xs * pl - pl + nh * (pl + ml)) / q1
        mlx = (-xs * m - lam * xs * ml + ml - nh * (pl + ml)) / q2
        return [px, mx, plx, mlx], None

    def centre(self, K):
        """the centre series on two lanes (p, p_lam): the free recurrence is linear and lane-blind except for the
        theta operator, which on (v, v_lam) is (lam v, lam v_lam + v)"""
        lam = self.lam
        p1 = np.array([lam / 2, acb(1) / 2], dtype=object)
        F = L.centre_series(p1, np.array([acb(1), acb(1)], dtype=object), arb(0), self.n, 2, K,
                            dth=lambda v: np.array([lam * v[0], lam * v[1] + v[0]], dtype=object), free=True)
        return [F["p"][:, 0], F["m"][:, 0], F["p"][:, 1], F["m"][:, 1]]

    def readout(self, x, y):
        """(f, df/dlambda)"""
        p, m, pl, ml = y
        f = ((p - m) / x - (p + m)) / self.lam
        return f, ((pl - ml) / x - (pl + ml)) / self.lam - f / self.lam


def taylor(model, x0, y0, K):
    """Taylor series of the solution through (x0, y0), to order K: list of acb_series"""
    ctx.cap = K + 1
    xs = acb_series([x0, 1])
    Y = [acb_series([v]) for v in y0]
    aux = model.aux0(x0, y0)
    for _ in range(K):
        dY, aux = model.rhs(xs, Y, aux)
        Y = [acb_series([v]) + d.integral() for v, d in zip(y0, dY)]
    return Y


def weighted(T, w):
    """sum_j w_j T_j for each series in T"""
    return [sum((w[j] * coef(s, j) for j in range(len(w))), acb(0)) for s in T]


def solve(J, r):
    n = len(r)
    A = acb_mat(n, n, [mid(J[i][j]) for i in range(n) for j in range(n)])
    b = acb_mat(n, 1, [mid(v) for v in r])
    x = A.solve(b)
    return [x[i, 0] for i in range(n)]


def ho_step(model, xa, ya, xb, k, tol, stats):
    """one Hermite-Obreshkov [k/(k+2)] step from (xa, ya) to xb; returns y_b"""
    h = xb - xa
    nn, dd = pade_exp(k)
    F = math.factorial
    wn = [nn[j] * F(j) * h ** j for j in range(k + 1)]
    wd = [dd[j] * F(j) * h ** j for j in range(k + 3)]
    rhs = weighted(taylor(model, xa, ya, k), wn)
    stats["series"] += 1

    def G(y):
        stats["series"] += 1
        return [g - r for g, r in zip(weighted(taylor(model, xb, y, k + 2), wd), rhs)]

    y = list(ya)
    g = G(y)
    eps = arb(2) ** (-(ctx.prec // 2))
    J = None
    gn_prev = None
    for it in range(30):
        gn = max(abs(mid(v)).mid() for v in g)
        scale = max(max(abs(mid(v)).mid() for v in rhs), arb(1))
        if gn <= tol * scale:
            break
        if gn_prev is not None and gn > gn_prev / 10:
            if it_since_J > 1:
                J = None  # a Jacobian from an earlier iterate: refresh it before calling this a floor
            else:
                stats["floor"] = max(stats.get("floor", 0.0), float(gn / scale))
                break
        if J is None:
            cols = []
            for i in range(len(y)):
                e = eps * max(abs(mid(y[i])).mid(), arb(1))
                yp = list(y)
                yp[i] = y[i] + e
                gp = G(yp)
                cols.append([(a - b) / e for a, b in zip(gp, g)])
            J = [[cols[j][i] for j in range(len(y))] for i in range(len(y))]
            it_since_J = 0
        dy = solve(J, [-v for v in g])
        y = [mid(a + b) for a, b in zip(y, dy)]
        gn_prev = gn
        g = G(y)
        it_since_J += 1
        stats["newton"] += 1
    return y


def run(model, x0, phi0, sign=1, rc=0.7, eta=0.15, k=20, K0=400, tol=None):
    """carry the centre-regular solution to the real point x0; returns (y(x0), stats)"""
    tol = arb(2) ** (-(ctx.prec - 20)) if tol is None else tol
    stats = dict(series=0, newton=0, steps=0, K0=0)
    # leg 1
    xc = acb(arb(rc).sqrt()) * acb(0, sign * arb(phi0) / 2).exp()
    C = model.centre(K0)
    y = []
    for ser in C:
        v, last = acb(0), 0
        xp = acb(1)
        for kk in range(len(ser)):
            t = ser[kk] * xp
            v += t
            if abs(mid(t)).mid() > 0:
                last = kk
            xp *= xc
        y.append(mid(v))
    tail = max(abs(mid(C[f][kk] * xc ** kk)).mid() for f in range(len(C)) for kk in range(len(C[f]) - 5, len(C[f])))
    stats["leg1_tail"] = float(tail)
    stats["K0"] = len(C[0]) - 1
    # leg 2
    ray = acb(0, sign * arb(phi0) / 2).exp()
    r = abs(xc).mid()
    xa = xc
    while r < x0:
        r = min(r * (1 + arb(eta)), arb(x0))
        xb = acb(r) * ray
        y = ho_step(model, xa, y, xb, k, tol, stats)
        stats["steps"] += 1
        xa = xb
    # leg 3
    nseg = max(1, math.ceil(float(phi0) / 2 / eta))
    for s in range(1, nseg + 1):
        a = arb(phi0) / 2 * (1 - arb(s) / nseg)
        xb = acb(arb(x0)) * acb(0, sign * a).exp() if s < nseg else acb(arb(x0))
        y = ho_step(model, xa, y, xb, k, tol, stats)
        stats["steps"] += 1
        xa = xb
    return y, stats
