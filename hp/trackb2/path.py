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
acb_series (each pass fixes one more order, at the length it needs). The implicit equation is solved by Newton from the
Lagrange extrapolation through the previous points, with a forward-difference Jacobian at relative step 2^(-P/2); it
stops when it meets tol, or when a step cuts max|F| by less than 10x below 10^-20 of the scale (its floor).
With tangent=..., run also carries d y / d(unknowns) through every step, from the per-order Jacobians at the
converged points: an implicit step G(y_b) = sum d_j h^j y^(j)(x_b) - sum n_j h^j y^(j)(x_a) = 0 gives
dy_b = (dG/dy_b)^-1 [(dN/dy_a) dy_a + d(N - D)/dDelta dDelta].

Models (the right-hand sides y' = F(x, y) in x):
  Free(lam, n)     form S with c = B = 1 (G = 0) and omega d/dtheta -> lam, one lane: T1. Then
                   p + m = x f_x and p - m = x (lam f + x f_x) with f = 2F1(lam/2, (lam+1)/2; (n+1)/2; x^2)
                   (checked symbolically, t1_free.py part map).
  FreeT(lam, n)    Free with its lambda-tangent fields carried along: d/dlambda of every value, without differences.
  FormS(n, Delta, M, P, c0, src)
                   form S on M lanes, B slaved by E5 at every order, with optional sources E_i = R_i (T2).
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


class FormS:
    """form S on M lanes (T2, T3): y = (p_1..p_M, m_1..m_M, c_1..c_M), B slaved by E5; data P = n^(1/2) p1, c0, Delta.

    src: optional sources {R1, R3, R4, R5: (x, theta, n) -> value} with E_i = R_i (t2_source.make_source)."""

    def __init__(self, n, Delta, M, P, c0, src=None):
        self.n, self.M = arb(n), M
        self.om = 2 * arb.pi() / Delta
        self.size = 3 * M
        Do, De = L.dmat_odd(M), L.dmat_even(M)
        self.Do_a, self.De_a = Do, De
        self.Do = [[acb(self.om * Do[i, j]) for j in range(M)] for i in range(M)]
        self.De = [[acb(self.om * De[i, j]) for j in range(M)] for i in range(M)]
        self.th = [arb.pi() * i / M for i in range(M)]
        self.P, self.c0 = list(P), list(c0)
        self.src = src

    def sources(self, xs):
        if self.src is None:
            return None
        return {k: [self.src[k](xs, self.th[i], self.n) for i in range(self.M)] for k in ("R1", "R3", "R4", "R5")}

    def aux0(self, x0, y0):
        M, n = self.M, self.n
        p, m, c = y0[:M], y0[M:2 * M], y0[2 * M:]
        q0 = [((x0 - c[i]) * p[i] ** 2 + (x0 + c[i]) * m[i] ** 2) / x0 for i in range(M)]
        A = acb_mat(M, M, [self.De[i][j] - ((n - 1) + q0[i] if i == j else 0) for i in range(M) for j in range(M)])
        Ainv = A.inv()
        Ainv = [[Ainv[i, j] for j in range(M)] for i in range(M)]
        S = self.sources(acb_series([x0, 1]))
        r5 = [(coef(S["R5"][i], 0) if S else acb(0)) - (n - 1) for i in range(M)]
        B = [acb_series([sum((Ainv[i][j] * r5[j] for j in range(M)), acb(0))]) for i in range(M)]
        return dict(q0=q0, Ainv=Ainv, S=S, B=B)

    def rhs(self, xs, Y, aux):
        M, n = self.M, self.n
        nh = n / 2
        p, m, c = Y[:M], Y[M:2 * M], Y[2 * M:]
        S = aux["S"]
        q = [((xs - c[i]) * p[i] * p[i] + (xs + c[i]) * m[i] * m[i]) / xs for i in range(M)]
        # B from the last pass is short; (q - q0) has no constant term, so padding it with zeros is exact here
        Bo = [acb_series(b.coeffs()) for b in aux["B"]]
        rb = [(S["R5"][i] if S else 0) - (n - 1) + (q[i] - aux["q0"][i]) * Bo[i] for i in range(M)]
        Ai = aux["Ainv"]
        B = [sum((Ai[i][j] * rb[j] for j in range(M)), acb_series([0])) for i in range(M)]
        G = [(n - 1) * c[i] * (1 / B[i] - 1) for i in range(M)]
        Dp = [sum((self.Do[i][j] * p[j] for j in range(M)), acb_series([0])) for i in range(M)]
        Dm = [sum((self.Do[i][j] * m[j] for j in range(M)), acb_series([0])) for i in range(M)]
        cx, px, mx = [], [], []
        for i in range(M):
            s1, s3, s4 = (S["R1"][i], S["R3"][i], S["R4"][i]) if S else (0, 0, 0)
            ncs = nh * c[i] * (p[i] + m[i])
            cx.append((G[i] + s1) / xs)
            px.append((s3 - xs * Dp[i] + G[i] * p[i] - c[i] * p[i] + ncs) / (xs * (xs - c[i])))
            mx.append((s4 - xs * Dm[i] - G[i] * m[i] + c[i] * m[i] - ncs) / (xs * (xs + c[i])))
        aux = dict(aux, B=B)
        return px + mx + cx, aux

    def centre(self, K):
        """the centre series of (p, m, c) on the lanes, with the sources' Taylor coefficients at x = 0"""
        M = self.M
        src = None
        if self.src is not None:
            ctx.cap = K + 1
            S = self.sources(acb_series([0, 1]))
            src = {k: np.array([[coef(S[k][i], j) for i in range(M)] for j in range(K + 1)], dtype=object) for k in S}
        p1 = np.array([P / self.n.sqrt() for P in self.P], dtype=object)
        F = L.centre_series(p1, np.array(self.c0, dtype=object), self.om, self.n, M, K, Do=self.Do_a, De=self.De_a,
                            src=src)
        return [F["p"][:, i] for i in range(M)] + [F["m"][:, i] for i in range(M)] + [F["c"][:, i] for i in range(M)]

    def readout(self, x, y):
        """u = p + m on the lanes"""
        M = self.M
        return [y[i] + y[M + i] for i in range(M)]


def taylor(model, x0, y0, K):
    """Taylor series of the solution through (x0, y0), to order K: list of acb_series"""
    ctx.cap = K + 1
    xs = acb_series([x0, 1])
    aux = model.aux0(x0, y0)  # sources at full length
    Y = [acb_series([v]) for v in y0]
    for it in range(K):
        ctx.cap = it + 2  # pass it fixes order it + 1; higher orders are not needed yet
        dY, aux = model.rhs(xs, Y, aux)
        Y = [acb_series([v]) + d.integral() for v, d in zip(y0, dY)]
    ctx.cap = K + 1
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


def matmid(A):
    return acb_mat(A.nrows(), A.ncols(), [mid(A[i, j]) for i in range(A.nrows()) for j in range(A.ncols())])


def lagrange(xs, ys, x):
    """the polynomial through (xs[i], ys[i]) (ys[i] vectors), at x"""
    out = [acb(0)] * len(ys[0])
    for i in range(len(xs)):
        w = acb(1)
        for j in range(len(xs)):
            if j != i:
                w *= (x - xs[j]) / (xs[i] - xs[j])
        out = [o + w * v for o, v in zip(out, ys[i])]
    return [mid(v) for v in out]


def series_jac(model, x, y, K, stats, dmodel=None):
    """Taylor series at (x, y) to order K, and d T_j / d y for every order j (forward differences at relative step
    2^(-P/2)): (T, Jy) with Jy[j] an acb_mat; with dmodel (the model at a shifted parameter) also (T' - T) per order"""
    T = taylor(model, x, y, K)
    stats["series"] += 1
    Ny = len(y)
    eps = arb(2) ** (-(ctx.prec // 2))
    cols = []
    for i in range(Ny):
        e = eps * max(abs(mid(y[i])).mid(), arb(1))
        yp = list(y)
        yp[i] = y[i] + e
        Tp = taylor(model, x, yp, K)
        stats["series"] += 1
        cols.append([[(coef(a, j) - coef(b, j)) / e for a, b in zip(Tp, T)] for j in range(K + 1)])
    Jy = [acb_mat(Ny, Ny, [mid(cols[i][j][r]) for r in range(Ny) for i in range(Ny)]) for j in range(K + 1)]
    Tw = None
    if dmodel is not None:
        Td = taylor(dmodel, x, y, K)
        stats["series"] += 1
        Tw = [[mid(coef(a, j) - coef(b, j)) for a, b in zip(Td, T)] for j in range(K + 1)]
    return T, Jy, Tw


def wsum(w, Jy):
    out = w[0] * Jy[0]
    for j in range(1, len(w)):
        out = out + w[j] * Jy[j]
    return out


def ho_step(model, xa, ya, xb, k, tol, stats, ypred=None, Ta=None):
    """one Hermite-Obreshkov [k/(k+2)] step from (xa, ya) to xb by Newton from ypred (default ya).

    Newton refreshes its Jacobian whenever a step cuts max|G| by less than 10x with a Jacobian from an earlier iterate;
    with a fresh one, such a step below 10^-20 of the scale is the floor and ends the solve. A step that raises max|G|
    is halved up to 8 times. Returns (y_b, weights (wn, wd), the Taylor series at a)."""
    h = xb - xa
    nn, dd = pade_exp(k)
    F = math.factorial
    wn = [nn[j] * F(j) * h ** j for j in range(k + 1)]
    wd = [dd[j] * F(j) * h ** j for j in range(k + 3)]
    if Ta is None:
        Ta = taylor(model, xa, ya, k + 2)
        stats["series"] += 1
    rhs = weighted(Ta, wn)
    scale = max(max(abs(mid(v)).mid() for v in rhs), arb(1))

    def G(y):
        stats["series"] += 1
        return [g - r for g, r in zip(weighted(taylor(model, xb, y, k + 2), wd), rhs)]

    def nrm(g):
        return max(abs(mid(v)).mid() for v in g)

    y = list(ya if ypred is None else ypred)
    g = G(y)
    gn = nrm(g)
    J, age = None, 0
    for it in range(40):
        if gn <= tol * scale:
            break
        if J is None or (it > 0 and gn > gprev / 10 and age > 1):
            _, Jy, _ = series_jac(model, xb, y, k + 2, stats)
            J = wsum(wd, Jy)
            age = 0
        elif it > 0 and gn > gprev / 10 and gn <= arb(10) ** -20 * scale:
            stats["floor"] = max(stats.get("floor", 0.0), float(gn / scale))
            break
        x = matmid(J).solve(acb_mat(len(g), 1, [mid(-v) for v in g]))
        dy = [x[i, 0] for i in range(len(g))]
        for _ in range(9):
            yn = [mid(a + b) for a, b in zip(y, dy)]
            gnew = G(yn)
            if nrm(gnew) < gn:
                break
            dy = [v / 2 for v in dy]
            stats["halvings"] = stats.get("halvings", 0) + 1
        gprev, y, g, gn = gn, yn, gnew, nrm(gnew)
        age += 1
        stats["newton"] += 1
    else:
        stats["unconverged"] = max(stats.get("unconverged", 0.0), float(gn / scale))
    return y, (wn, wd), Ta


def run(model, x0, phi0, sign=1, rc=0.7, eta=0.15, k=20, K0=400, tol=None, npred=6, tangent=None):
    """carry the centre-regular solution to the real point x0; returns (y(x0), stats, extra).

    Steps start Newton from the Lagrange extrapolation through the last npred + 1 points (before x_c, the centre
    series' own values at x_c (1 + eta)^-j). tangent: None, or (C_t, dmodel), with C_t(x) -> acb_mat Ny x Nu the
    derivative of the centre series' value at x by the Nu outer unknowns, and dmodel(model) -> (model at omega + dw, dw
    index in the unknowns, dw); then extra["tangent"] is dy(x0)/d(unknowns), from the per-order Jacobians at each
    converged point (forward differences at 2^(-P/2))."""
    tol = arb(2) ** (-(ctx.prec - 20)) if tol is None else tol
    stats = dict(series=0, newton=0, steps=0, K0=0)
    extra = {}
    # leg 1
    xc = acb(arb(rc).sqrt()) * acb(0, sign * arb(phi0) / 2).exp()
    C = model.centre(K0)
    stats["K0"] = len(C[0]) - 1

    def csum(x):
        out = []
        for ser in C:
            v, xp = acb(0), acb(1)
            for kk in range(len(ser)):
                v += ser[kk] * xp
                xp *= x
            out.append(mid(v))
        return out
    extra["centre"] = C
    tail = max(abs(mid(C[f][kk] * xc ** kk)).mid() for f in range(len(C)) for kk in range(len(C[f]) - 5, len(C[f])))
    stats["leg1_tail"] = float(tail)
    hx = [xc / (1 + arb(eta)) ** j for j in range(npred, -1, -1)]
    hy = [csum(x) for x in hx]
    y = hy[-1]
    pts = []
    ray = acb(0, sign * arb(phi0) / 2).exp()
    r = abs(xc).mid()
    while r < x0:
        r = min(r * (1 + arb(eta)), arb(x0))
        pts.append(acb(r) * ray)
    nseg = max(1, math.ceil(float(phi0) / 2 / eta))
    for s in range(1, nseg + 1):
        a = arb(phi0) / 2 * (1 - arb(s) / nseg)
        pts.append(acb(arb(x0)) * acb(0, sign * a).exp() if s < nseg else acb(arb(x0)))
    if tangent is not None:
        C_t, mk = tangent
        dmod, iw, dw = mk(model)
        Tm = C_t(xc)
        _, Jya, Twa = series_jac(model, xc, y, k + 2, stats, dmod)
    xa = xc
    for xb in pts:
        yp = lagrange(hx[-(npred + 1):], hy[-(npred + 1):], xb)
        y_new, (wn, wd), _ = ho_step(model, xa, y, xb, k, tol, stats, ypred=yp)
        if tangent is not None:
            _, Jyb, Twb = series_jac(model, xb, y_new, k + 2, stats, dmod)
            JD, JN = matmid(wsum(wd, Jyb)), matmid(wsum(wn, Jya[:k + 1]))
            rw = [sum((wn[j] * Twa[j][r] for j in range(k + 1)), acb(0)) - sum((wd[j] * Twb[j][r]
                  for j in range(k + 3)), acb(0)) for r in range(len(y))]
            R = JN * Tm
            for r_ in range(len(y)):
                R[r_, iw] = R[r_, iw] + rw[r_] / dw
            Tm = matmid(JD.solve(matmid(R)))
            Jya, Twa = Jyb, Twb
        stats["steps"] += 1
        hx.append(xb)
        hy.append(y_new)
        xa, y = xb, y_new
    if tangent is not None:
        extra["tangent"] = Tm
    return y, stats, extra
