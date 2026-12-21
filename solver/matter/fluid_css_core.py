"""Background of the self-similar perfect fluid p = k rho (equations and notation: fluid_css.py), at high precision.

Variables u = (w, V, z, q); the system is autonomous in l = ln x:  Dt u' = F(u) with the polynomial right sides of
fluid_css.claimed.  Series by python-flint arb_series (the method of larson_penston/yahil_core.py):
  - regular points: Picard iteration of u' = F/Dt;
  - the sonic point (Dt = 0, Nw = 0): the slope u_1 is an eigenvector of the Jacobian J of F, with J u_1 = (grad Dt . u_1) u_1
    (two real roots, of which one is the 'H' and one the 'O' type); higher orders by a 4 x 4 linear solve per order;
  - the centre x = 0 (series in x): w ~ R0 x^2, V ~ V1 x, z ~ x, q = 1 + O(x^2); R0 = 4 pi rho_c s^2 with central
    alpha = 1 (Lambda = R0 for this normalization).
Matching: integrate from the sonic point inward to z = z_a; the regular family (parameter R0) through the same (w, z) is found by a
search on R0, and the defect is d = V_t - V_reg (the mismatch in V). d changes sign at a solution that is regular at the centre
(it is defined only where the trajectory reaches z_a: otherwise it folds back where Dt = 0 or runs to z -> infinity).
"""
import sys
import mpmath as mp
from flint import arb, arb_series, ctx

ctx.prec = 128
ctx.cap = 80
DPS = 40  # set by use_precision(), so that an import leaves the caller's precision alone


def use_precision():
    mp.mp.dps = DPS


def mid(c):
    return arb(c.mid())


def ser(coeffs, n):
    c = [mid(a) for a in coeffs][:n]
    c += [arb(0)] * (n - len(c))
    return arb_series(c, prec=n)


class Par:
    """k = p / rho; the environment variable FLUID_CSS_MUT=Lz makes the z equation wrong on purpose (a control: every
    quoted number must then fail its check)."""
    def __init__(self, k):
        import os
        self.k = arb(k).mid()
        self.sk = self.k.sqrt().mid()
        self.mut = os.environ.get('FLUID_CSS_MUT')


# ---------------------------------------------------------------------------------------------- polynomial forms
def forms(u, p, Dt=None):
    """(Dt, Nw, NVs, Lz, Lq1) as series: Nw / Dt = L w, NVs / (2 (1 + k) Dt) = L V, Lz = L z, and
    Lq1 = (1 - V^2) L q = (1 - V^2) q (1 - q) + 2 q^2 w (1 + k V^2)."""
    k = p.k
    w, V, z, q = u
    one = arb_series([1], prec=w.prec if hasattr(w, 'prec') else 1)
    Vz = V * z
    Dt = k * (one + Vz) * (one + Vz) - (V + z) * (V + z)
    V2 = V * V
    z2 = z * z
    kV2 = k * V2
    a2 = (1 + k) * (kV2 * z2 - V2 - k + z2)
    a1 = (1 + k) * (one - V2) * (one + z2) / 2
    b = kV2 * z2 - 3 * kV2 + V2 * z2 + V2 - 8 * k * Vz - k * z2 - 5 * k - z2 - one
    Nw = q * w * w * a2 - q * w * a1 - w * b / 2
    s1 = kV2 * z2 + V2 + 2 * k * Vz + 2 * Vz + k + z2
    s2 = -kV2 * z - V2 * z + k * V * z2 - k * V - V * z2 + V + k * z + z
    s3 = 3 * kV2 * k * z - 2 * kV2 * z - V2 * z + k * k * V * z2 + 3 * k * k * V + 4 * k * V - V * z2 + V + k * k * z \
        + 6 * k * z + z
    NVs = -2 * V * q * w * (k * k - 1) * s1 - q * (V2 - one) * (k + 1) * s2 + (V2 - one) * s3
    Lz = z * (2 * one - q + ((1 + k) if p.mut == 'Lz' else (1 - k)) * q * w)
    Lq1 = (one - V2) * q * (one - q) + 2 * q * q * w * (one + kV2)
    return Dt, Nw, NVs, Lz, Lq1


def rhs(u, p):
    """(Lw, LV, Lz, Lq) as series, at a point where Dt is not zero."""
    w, V, z, q = u
    one = arb_series([1], prec=w.prec)
    Dt, Nw, NVs, Lz, Lq1 = forms(u, p)
    return Nw / Dt, NVs / (2 * (1 + p.k) * Dt), Lz, Lq1 / (one - V * V)


def step_series(u0, n, p):
    """Taylor series in l - l0 of (w, V, z, q) about a regular point, length n, by Picard iteration."""
    U = [arb_series([c], prec=n) for c in u0]
    for _ in range(n + 1):
        f = rhs(U, p)
        U = [ser((arb_series([u0[i]], prec=n) + f[i].integral()).coeffs()[:n], n) for i in range(4)]
    return [U[i].coeffs() for i in range(4)]


def cf(s, i):
    c = s.coeffs()
    return c[i] if i < len(c) else arb(0)


def evalpoly(c, h):
    s = arb(0)
    for a_ in reversed(c):
        s = s * h + a_
    return s


def radius_est(cs, n):
    vals = []
    for c in cs:
        for j in range(n // 2, n):
            a_ = abs(float(c[j].mid())) if j < len(c) else 0.0
            if a_ > 0:
                vals.append(a_ ** (-1.0 / j))
    return min(vals) if vals else 1.0


# ---------------------------------------------------------------------------------------------- sonic point
def sonic_point(zs, p):
    """(w_s, V_s, z_s, q_s) with Dt = 0 on the branch V + z = +sqrt(k)(1 + V z), and Nw = 0 (closed form)."""
    zs = arb(zs).mid()
    k, sk = p.k, p.sk
    Vs = ((sk - zs) / (1 - sk * zs)).mid()
    G2 = 1 / (1 - Vs * Vs)
    c = G2 * ((1 + k * Vs * Vs) + (1 + k) * Vs / zs)
    V2, z2, kV2 = Vs * Vs, zs * zs, k * Vs * Vs
    a2 = (1 + k) * (kV2 * z2 - V2 - k + z2)
    a1 = (1 + k) * (1 - V2) * (1 + z2) / 2
    b = kV2 * z2 - 3 * kV2 + V2 * z2 + V2 - 8 * k * Vs * zs - k * z2 - 5 * k - z2 - 1
    ws = ((b + 2 * a1) / (2 * (a2 + c * b))).mid()
    qs = (1 / (1 - 2 * ws * c)).mid()
    return ws, Vs, zs, qs


def jac_sonic(us, p):
    """Jacobian J of F = (Nw, NVs/(2(1+k)), Dt Lz, Dt Lq) and grad Dt at the sonic point (mpmath), by the series
    machinery: first-order coefficients of the forms with u = us + eps e_j."""
    ws, Vs, zs, qs = us
    J = [[None] * 4 for _ in range(4)]
    gD = [None] * 4
    base = [ws, Vs, zs, qs]
    for j in range(4):
        u = [arb_series([base[i], 1 if i == j else 0], prec=2) for i in range(4)]
        Dt, Nw, NVs, Lz, Lq1 = forms(u, p)
        one = arb_series([1], prec=2)
        Lq = Lq1 / (one - u[1] * u[1])
        F = [Nw, NVs / (2 * (1 + p.k)), Dt * Lz, Dt * Lq]
        for i in range(4):
            J[i][j] = cf(F[i], 1)
        gD[j] = cf(Dt, 1)
    return J, gD


def to_mp(a):
    return mp.mpf(a.mid().str(38, radius=False))


def slopes(us, p):
    """Real slope vectors u_1 = (w1, V1, z1, q1) of analytic solutions through the sonic point, with their
    eigenvalue lam = grad Dt . u_1 (sorted by lam)."""
    J, gD = jac_sonic(us, p)
    Jm = mp.matrix(4, 4)
    for i in range(4):
        for j in range(4):
            Jm[i, j] = to_mp(J[i][j])
    gDm = [to_mp(g) for g in gD]
    E, ER = mp.eig(Jm)
    out = []
    for i in range(4):
        lam = E[i]
        if abs(mp.im(lam)) > mp.mpf(10) ** -30:
            continue
        lam = mp.re(lam)
        e = [mp.re(ER[j, i]) for j in range(4)]
        gd = sum(gDm[j] * e[j] for j in range(4))
        if abs(lam) < mp.mpf(10) ** -25 or abs(gd) < mp.mpf(10) ** -25 * max(abs(t) for t in e):
            continue
        u1 = [lam * t / gd for t in e]
        out.append((lam, u1))
    return out


def constraint(u, p):
    """C = 1/q - 1 + 2 w [(1 + k V^2) + (1 + k) V / z] / (1 - V^2) (zero on the momentum constraint), arb numbers."""
    w, V, z, q = u
    k = p.k
    return 1 / q - 1 + 2 * w * ((1 + k * V * V) + (1 + k) * V / z) / (1 - V * V)


def _resid(us_coeffs, m, p, centre):
    """Coefficient m of the four regularized residuals Dt (D u) - F(u), where D = d/dl (sonic) or x d/dx (centre)."""
    L = m + 2
    ser_ = []
    for c in us_coeffs:
        c = list(c) + [arb(0)] * (L - len(c))
        ser_.append(arb_series(c[:L], prec=L))
    w, V, z, q = ser_
    Dt, Nw, NVs, Lz, Lq1 = forms(ser_, p)
    if centre:
        X = arb_series([0, 1], prec=L)
        Dw, DV, Dz, Dq = [X * s.derivative() for s in ser_]
    else:
        Dw, DV, Dz, Dq = [s.derivative() for s in ser_]
    one = arb_series([1], prec=L)
    r = [Dt * Dw - Nw, 2 * (1 + p.k) * Dt * DV - NVs, Dt * Dz - Dt * Lz, (one - V * V) * Dt * Dq - Dt * Lq1]
    out = []
    for s in r:
        c = s.coeffs() + [arb(0)] * (L + 2)
        out.append(c[m])
    return out


def _solve(M, b, cols):
    """Solve M[rows][cols] x = b over the 'cols' unknowns using rows chosen greedily (Gauss, partial pivoting, 4 rows)."""
    nr, nc = len(M), len(cols)
    A = [[M[i][j] for j in cols] + [b[i]] for i in range(nr)]
    # least squares via normal equations is too lossy; use Gaussian elimination with full row pivoting on nc rows
    rows = list(range(nr))
    for c in range(nc):
        piv = max(range(c, nr), key=lambda i: abs(float(A[i][c].mid())))
        A[c], A[piv] = A[piv], A[c]
        for i in range(c + 1, nr):
            f = A[i][c] / A[c][c]
            for j in range(c, nc + 1):
                A[i][j] = A[i][j] - f * A[c][j]
    x = [arb(0)] * nc
    for i in reversed(range(nc)):
        x[i] = (A[i][nc] - sum((A[i][j] * x[j] for j in range(i + 1, nc)), arb(0))) / A[i][i]
    resid_rest = [abs(float(A[i][nc].mid())) for i in range(nc, nr)]
    return x, resid_rest


def order_solve(coeffs, m, p, centre, free=()):
    """Set coefficient m of all four series: unknowns are the components not in 'free'; returns a residual size."""
    z0 = arb(0)
    for i in range(4):
        coeffs[i] = list(coeffs[i][:m]) + [z0]
    b0 = _resid(coeffs, m, p, centre)
    M = [[None] * 4 for _ in range(4)]
    for j in range(4):
        cc = [list(c) for c in coeffs]
        cc[j][m] = arb(1)
        rj = _resid(cc, m, p, centre)
        for i in range(4):
            M[i][j] = rj[i] - b0[i]
    cols = [j for j in range(4) if j not in free]
    x, rr = _solve(M, [-t for t in b0], cols)
    for jj, j in enumerate(cols):
        coeffs[j][m] = mid(x[jj])
    return max(rr) if rr else 0.0


def sonic_series(zs, n, p, which=0, return_all=False):
    """Series coefficients in l - l_s (length n) of (w, V, z, q) at the sonic point with parameter z_s, on the slope
    root number 'which' (roots sorted by eigenvalue, ascending)."""
    us = sonic_point(zs, p)
    sl = slopes(us, p)
    sl.sort(key=lambda t: float(t[0]))
    if return_all:
        return us, sl
    lam, u1 = sl[which]
    coeffs = [[us[i], arb(str(u1[i])).mid()] + [arb(0)] * (n - 2) for i in range(4)]
    for m in range(2, n):
        order_solve(coeffs, m, p, False)
    return coeffs, us, lam


def centre_scale(R0, k):
    """x = xt / centre_scale: the natural radius of the centre series is about sqrt(k / R0)."""
    return (arb(R0).mid() / arb(k).mid()).sqrt().mid()


def centre_series(R0, n, p):
    """Series of (w, V, z, q) at the regular centre with central alpha = 1, R0 = 4 pi rho_c s^2, in the scaled variable
    xt = x sqrt(R0 / k) (so that the coefficients are of order one): w = k xt^2 + ..., z = xt / sqrt(R0 / k) + ...
    (x = xt / centre_scale(R0, k)).  The invariant combination w / z^2 at the centre is R0."""
    R0 = arb(R0).mid()
    sc = centre_scale(R0, p.k)
    coeffs = [[arb(0)] for _ in range(4)]
    coeffs[3][0] = arb(1)
    for m in range(1, n):
        free = {1: [2], 2: [0]}.get(m, [])
        for i in range(4):
            coeffs[i] = list(coeffs[i][:m]) + [arb(0)]
        if m == 1:
            coeffs[2][1] = (1 / sc).mid()
        if m == 2:
            coeffs[0][2] = (R0 / (sc * sc)).mid()
        b0 = _resid(coeffs, m, p, True)
        M = [[None] * 4 for _ in range(4)]
        for j in range(4):
            cc = [list(c) for c in coeffs]
            cc[j][m] = coeffs[j][m] + 1
            rj = _resid(cc, m, p, True)
            for i in range(4):
                M[i][j] = rj[i] - b0[i]
        cols = [j for j in range(4) if j not in free]
        rows = [i for i in range(4) if i not in free]
        x, rr = _solve([M[i] for i in rows], [-b0[i] for i in rows], cols)
        for jj, j in enumerate(cols):
            coeffs[j][m] = mid(x[jj])
    return coeffs


def poly_eval_list(coeffs, h):
    return [evalpoly(c, h) for c in coeffs]


if __name__ == '__main__':
    print(__doc__)


# ---------------------------------------------------------------------------------------------- shooting
CN = [18]             # terms of the centre series in the defect
TOL = [24.0]          # digits of accuracy per Taylor step (a scan uses 24, a final refinement 32)


def tol_digits():
    return TOL[0]


HMIN = [float(__import__('os').environ.get('FCS_HMIN', '2e-4'))]      # smallest Taylor step (in l) before 'fold'; the sonic series radius shrinks with the slope ratio near 2


def integrate_to_z(coeffs_s, us, za, p, n=28, maxsteps=400, tol=None, hmin=None, zmax=20.0):
    """From the sonic point (series coefficients in l - l_s) inward until z = za.  Returns (u, dl, steps) with u the
    state (w, V, z, q) at z = za and dl = l - l_s there (negative), or raises ValueError."""
    if tol is None:
        tol = tol_digits()
    if hmin is None:
        hmin = HMIN[0]
    ns = len(coeffs_s[0])
    rad = radius_est(coeffs_s, ns)
    h = rad * 10 ** (-tol / ns) * 0.8
    dl = arb(0)
    cs = coeffs_s
    steps = 0
    while True:
        if steps >= maxsteps:
            return None, mid(dl), steps, 'long'
        ncs = len(cs[0])
        # candidate step (inward: negative direction)
        hh = -arb(h).mid()
        zc = evalpoly(cs[2], hh)
        if float(zc.mid()) <= float(arb(za).mid()):
            # solve z(delta) = za within [hh, 0] by bisection on the series, then Newton
            lo, hi = hh, arb(0)
            for _ in range(80):
                mdp = ((lo + hi) / 2).mid()
                if float(evalpoly(cs[2], mdp).mid()) > float(arb(za).mid()):
                    hi = mdp
                else:
                    lo = mdp
            hd = ((lo + hi) / 2).mid()
            for _ in range(8):
                f = evalpoly(cs[2], hd) - arb(za).mid()
                df = evalpoly([cs[2][j] * j for j in range(1, ncs)], hd)
                hd = (hd - f / df).mid()
            u = [mid(evalpoly(cs[i], hd)) for i in range(4)]
            return u, mid(dl + hd), steps, 'reach'
        u = [mid(evalpoly(cs[i], hh)) for i in range(4)]
        dl = mid(dl + hh)
        steps += 1
        if float(u[2].mid()) > zmax:
            return u, mid(dl), steps, 'zinf'
        cs = step_series(u, n, p)
        rad = radius_est(cs, n)
        h = rad * 10 ** (-tol / n) * 0.8
        if h < hmin:
            return u, mid(dl), steps, 'fold'
        # the regular-point series is in l - l_current: continue from there


def reg_point(R0, za, p, n=18):
    """On the regular family with parameter R0: x with z(x) = za, and (w, V, z, q) there."""
    cs = centre_series(R0, n, p)
    sc = centre_scale(R0, p.k)
    xt = (arb(za).mid() * sc).mid()
    for _ in range(14):
        f = evalpoly(cs[2], xt) - arb(za).mid()
        df = evalpoly([cs[2][j] * j for j in range(1, n)], xt)
        xt = (xt - f / df).mid()
    return (xt / sc).mid(), [evalpoly(cs[i], xt) for i in range(4)]


def defect(w_t, V_t, za, p, R0_guess=None, n=18):
    """Match the trajectory point (w_t, V_t) at z = za to the regular family: R0 from w (w_reg increases with R0),
    then d = V_t - V_reg.  Returns (d, R0, x_a)."""
    zaf = float(arb(za).mid())

    def wreg(R):
        x, uu = reg_point(R, za, p, n)
        return uu[0], x, uu
    wt = float(w_t.mid())
    guess = R0_guess if R0_guess is not None else wt / zaf ** 2
    lo, hi = arb(guess / 2).mid(), arb(guess * 2).mid()
    for _ in range(30):
        if float(wreg(lo)[0].mid()) > wt:
            lo = (lo / 2).mid()
        else:
            break
    for _ in range(30):
        if float(wreg(hi)[0].mid()) < wt:
            hi = (hi * 2).mid()
        else:
            break
    for _ in range(40):
        md = ((lo + hi) / 2).mid()
        if float(wreg(md)[0].mid()) > wt:
            hi = md
        else:
            lo = md
    r0, r1 = lo, hi
    f0 = wreg(r0)[0] - w_t
    f1 = wreg(r1)[0] - w_t
    for _ in range(30):
        if f1 == f0:
            break
        r2 = (r1 - f1 * (r1 - r0) / (f1 - f0)).mid()
        r0, f0 = r1, f1
        r1 = r2
        f1 = wreg(r1)[0] - w_t
        if abs(float(f1.mid())) < 1e-30 * max(1.0, abs(wt)) or r1 == r0:
            break
    wr, xa, uu = wreg(r1)
    return V_t - uu[1], r1, xa


def trajectory_defect(zs, which, za, p, nsonic=28, nstep=28):
    """Defect for the sonic parameter z_s and slope root 'which'. Returns dict."""
    cs, us, lam = sonic_series(zs, nsonic, p, which)
    u, dl, steps, status = integrate_to_z(cs, us, za, p, n=nstep)
    if status != 'reach':
        return dict(zs=zs, which=which, lam=lam, status=status, steps=steps, dl=dl, u=u, us=us, d=None)
    d, R0, xa = defect(u[0], u[1], za, p, n=CN[0])
    return dict(zs=zs, which=which, lam=lam, status='reach', d=d, R0=R0, xa=xa, steps=steps, dl=dl, u=u, us=us)
