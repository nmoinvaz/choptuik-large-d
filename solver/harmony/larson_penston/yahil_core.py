"""Yahil self-similar polytropic collapse (P = K rho^g, 1 <= g < 4/3), high precision; lp_core's method for any g.

Variables (yahil_derive.py checks the derivation against the PDEs, and against lp_core at g = 1): y = r/(sqrt(Kt) tau^(2-g)),
R = 2 pi G tau^2 rho, w = (2-g) + U/y (U the scaled velocity), S = g R^(g-1) (the scaled sound speed squared), a = 4 - 3g.
With D = pS*S - y^2 w^2 and N = 2 w^2 + (g-1)(w - g + 2) - 2 w R/a:
  R' = y R N/D,   S' = (g-1) S y N/D,   w' = (a - 3w)/y - y w N/D.
At g = 1: S = 1 and this is lp_core's (GHJ's) system.  pS is a control (1 is right): the pressure coefficient.
Origin: w(0) = 4/3 - g, R(0) = R0, S(0) = g R0^(g-1).  Sonic point (D = N = 0), parametrized by w_s:
  R_s = a (2 w_s^2 + (g-1)(w_s - g + 2)) / (2 w_s),  S_s = g R_s^(g-1),  y_s = sqrt(pS S_s)/w_s.
At g = 1: R_s = w_s = 1/y_s.  The slope L = R'/R at the sonic point solves a quadratic; its two roots are the
Larson-Penston branch (L = -w_s at g = 1) and Hunter's (L = 1 - 3 w_s).  Series by python-flint arb_series (Picard at
regular points, a 3x3 linear solve per order at the sonic point).
"""
from flint import arb, arb_series, ctx
ctx.cap = 256


def mid(x):
    return arb(x.mid())


def ser(coeffs, n):
    return arb_series([mid(c) for c in coeffs], prec=n)


class P:
    """Parameters: g (arb); controls (1, 1, 0 are right): pS the pressure coefficient, gr the gravity coefficient
    (the 2 w R/a term of N), d1 a perturbation of the sonic w-slope."""
    def __init__(self, g, pS=1, d1=0, gr=1):
        self.g = arb(g).mid()                 # exact midpoints only: a ball's radius leaks into series midpoints
        self.a = mid(4 - 3 * self.g)
        self.pS = arb(pS).mid()
        self.d1 = arb(d1).mid()
        self.gr = arb(gr).mid()


def Nfun(R, W, p):
    return 2 * W * W + (p.g - 1) * (W + (2 - p.g)) - 2 * p.gr * W * R / p.a


def rhs(R, S, W, Y, p):
    D = p.pS * S - Y * Y * W * W
    N = Nfun(R, W, p)
    L = Y * N / D
    return R * L, (p.g - 1) * S * L, (p.a - 3 * W) / Y - W * L


def step_series(y0, r0, s0, w0, n, p):
    """Taylor series (R, S, w) about a regular point y0, length n, by Picard iteration."""
    Y = arb_series([y0, 1], prec=n)
    R = arb_series([r0], prec=n); S = arb_series([s0], prec=n); W = arb_series([w0], prec=n)
    for _ in range(n + 1):
        f, s, h = rhs(R, S, W, Y, p)
        R2 = arb_series([r0], prec=n) + f.integral()
        S2 = arb_series([s0], prec=n) + s.integral()
        W2 = arb_series([w0], prec=n) + h.integral()
        R, S, W = ser(R2.coeffs()[:n], n), ser(S2.coeffs()[:n], n), ser(W2.coeffs()[:n], n)
    return R.coeffs(), S.coeffs(), W.coeffs()


def evalpoly(c, h):
    s = arb(0)
    for a_ in reversed(c):
        s = s * h + a_
    return s


def radius_est(cs, n):
    vals = []
    for c in cs:
        for k in range(n // 2, n):
            a_ = abs(float(c[k].mid())) if k < len(c) else 0.0
            if a_ > 0:
                vals.append(a_ ** (-1.0 / k))
    return min(vals) if vals else 1.0


def integrate(y0, r0, s0, w0, y1, p, n=48, tol_digits=None, maxsteps=3000):
    """Taylor-step from y0 to y1 (either direction); returns R, S, w at y1 and the step count."""
    if tol_digits is None:
        tol_digits = 0.30103 * ctx.prec * 0.9
    y, r, s, w = arb(y0), arb(r0), arb(s0), arb(w0)
    y1 = arb(y1)
    sgn = 1 if float(y1.mid()) > float(y.mid()) else -1
    steps = 0
    while True:
        if steps >= maxsteps:                      # a trajectory running into a singularity: steps shrink without end
            raise ValueError('integrate: more than %d Taylor steps (singular trajectory?)' % maxsteps)
        rc, sc, wc = step_series(y, r, s, w, n, p)
        rad = radius_est([rc, sc, wc], n)
        h = rad * 10 ** (-tol_digits / n) * 0.8
        rem = abs(float((y1 - y).mid()))
        last = h >= rem
        hh = (y1 - y) if last else arb(h) * sgn
        r, s, w = mid(evalpoly(rc, hh)), mid(evalpoly(sc, hh)), mid(evalpoly(wc, hh))
        y = y1 if last else mid(y + hh)
        steps += 1
        if last:
            return r, s, w, steps


def origin_series(R0, n, p):
    """Series about y = 0: w(0) = 4/3 - g, R(0) = R0 (the one-parameter regular family); returns R, S, w coefficients."""
    Y = arb_series([0, 1], prec=n)
    S0 = p.g * R0 ** (p.g - 1)
    R = arb_series([R0], prec=n); S = arb_series([S0], prec=n); W = arb_series([p.a / 3], prec=n)
    for _ in range(n + 2):
        D = p.pS * S - Y * Y * W * W
        N = Nfun(R, W, p)
        L = Y * N / D
        f, s = R * L, (p.g - 1) * S * L
        h = -Y * Y * W * N / D                          # y w' + 3 w = a + h
        hc = (p.a + h).coeffs() + [arb(0)] * n
        R = ser((arb_series([R0], prec=n) + f.integral()).coeffs()[:n], n)
        S = ser((arb_series([S0], prec=n) + s.integral()).coeffs()[:n], n)
        W = arb_series([mid(hc[k] / (k + 3)) for k in range(n)], prec=n)
    return R.coeffs(), S.coeffs(), W.coeffs()


def sonic_point(ws, p):
    """(R_s, S_s, y_s) of the sonic point with w = ws."""
    ws = arb(ws).mid()
    Rs = mid(p.a * (2 * ws * ws + (p.g - 1) * (ws + (2 - p.g))) / (2 * p.gr * ws))
    Ss = mid(p.g * Rs ** (p.g - 1))
    ys = mid((p.pS * Ss).sqrt() / ws)
    return Rs, Ss, ys


def _resid(rr, ss, ww, m, ys, p):
    """Coefficient m of the three regularized residuals F, H, G (R, S, w equations) for series coefficient lists."""
    L = m + 2
    def mk(c):
        c = list(c) + [arb(0)] * (L - len(c))
        return arb_series(c[:L], prec=L)
    R, S, W = mk(rr), mk(ss), mk(ww)
    Y = arb_series([ys, 1], prec=L)
    D = p.pS * S - Y * Y * W * W
    N = Nfun(R, W, p)
    F = D * R.derivative() - Y * R * N
    H = D * S.derivative() - (p.g - 1) * S * Y * N
    G = Y * D * W.derivative() - (p.a - 3 * W) * D + Y * Y * W * N
    out = []
    for X in (F, H, G):
        c = X.coeffs() + [arb(0)] * (L + 2)
        out.append(c[m])
    return out


def slope_roots(ws, p):
    """The two real roots of the sonic slope quadratic for L = R'/R (arb), and its discriminant."""
    Rs, Ss, ys = sonic_point(ws, p)
    ws = arb(ws)
    def f1(Lv):
        r = [Rs, Rs * Lv]; s = [Ss, (p.g - 1) * Ss * Lv]; w = [ws, (p.a - 3 * ws) / ys - ws * Lv]
        return _resid(r, s, w, 1, ys, p)[0] / Rs
    f0, fp, fm = f1(arb(0)), f1(arb(1)), f1(arb(-1))
    A = (fp + fm) / 2 - f0; B = (fp - fm) / 2; C = f0
    disc = B * B - 4 * A * C
    if float(disc.mid()) < 0:
        return None, disc
    sq = disc.sqrt()
    return ((-B - sq) / (2 * A), (-B + sq) / (2 * A)), disc


def sonic_series(ws, n, p, Lref):
    """Series of (R, S, w) in x = y - y_s at the sonic point w_s; the slope root nearest Lref (the LP branch).
    Returns coefficient lists, y_s and L."""
    Rs, Ss, ys = sonic_point(ws, p)
    ws = arb(ws).mid()
    roots, disc = slope_roots(ws, p)
    if roots is None:
        raise ValueError('sonic slope discriminant < 0: %s' % disc.str(8))
    Lv = mid(min(roots, key=lambda z: abs(float((z - Lref).mid()))))
    r = [Rs, mid(Rs * Lv)] + [arb(0)] * (n - 2)
    s = [Ss, mid((p.g - 1) * Ss * Lv)] + [arb(0)] * (n - 2)
    w = [ws, mid((p.a - 3 * ws) / ys - ws * Lv + p.d1)] + [arb(0)] * (n - 2)
    for m in range(2, n):
        def res(a1, b1, c1):
            rr = r[:m] + [a1]; ss = s[:m] + [b1]; ww = w[:m] + [c1]
            return _resid(rr, ss, ww, m, ys, p)
        z = arb(0)
        b0 = res(z, z, z)
        cols = [res(arb(1), z, z), res(z, arb(1), z), res(z, z, arb(1))]
        # matrix M[i][j] = d resid_i / d unknown_j
        Mx = [[cols[j][i] - b0[i] for j in range(3)] for i in range(3)]
        x = _solve3(Mx, [-b0[i] for i in range(3)])
        r[m], s[m], w[m] = mid(x[0]), mid(x[1]), mid(x[2])
    return r, s, w, ys, Lv


def _solve3(M, b):
    """Gaussian elimination with partial pivoting on a 3x3 arb system."""
    M = [row[:] + [b[i]] for i, row in enumerate(M)]
    for c in range(3):
        piv = max(range(c, 3), key=lambda i: abs(float(M[i][c].mid())))
        M[c], M[piv] = M[piv], M[c]
        for i in range(c + 1, 3):
            f = M[i][c] / M[c][c]
            for j in range(c, 4):
                M[i][j] = M[i][j] - f * M[c][j]
    x = [arb(0)] * 3
    for i in (2, 1, 0):
        x[i] = (M[i][3] - sum((M[i][j] * x[j] for j in range(i + 1, 3)), arb(0))) / M[i][i]
    return x
