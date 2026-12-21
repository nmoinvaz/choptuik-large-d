"""Growing modes of a self-similar perfect-fluid solution p = k rho (background: fluid_css.py, fluid_css_core.py).

Perturbations of the polar-areal PDEs (alpha, a, R = 4 pi s^2 rho, v as functions of tau = -ln s, x = r/s):
    f = f0(x) + eps e^{kappa tau} f1(x),   central alpha(tau, 0) = 1 for every tau (alpha1(0) = 0).
The PDEs are the brute-force residuals of fluid_css.brute() in these variables (G_tt, G_rr, G_tr, div T, solved for
a_x, alpha_x, a_tau, R_tau, V_tau); linearized by sympy.  The mode equations are four first-order ODEs for
y = (R1, V1, a1, alpha1):
    C(x) (R1', V1')^T = kappa (R1, V1)^T - B(x) y     (fluid),    a1' = ...,  alpha1' = ...
plus the momentum constraint  kappa a1 = d(a_tau)[y]  (an algebraic relation, preserved by the flow; its residual is the
check that a mode is not a spurious solution of the four ODEs).  The eigenvalue kappa is found by Chebyshev collocation on
[0, x_s] (x_s the sonic point of the background, where det C = 0, so the sonic regularity comes with the collocation row at
the end node; the centre rows are multiplied by x, and alpha1(0) = 0 replaces the alpha1' row at x = 0).

Exact controls: kappa = 1 is the time translation  (R1, V1, a1, alpha1) = (2 R0 + x R0', x V0', x a0', x alpha0').
"""
import sys
import os
import numpy as np
import sympy as sp

import fluid_css as fcs

_cache = {}


def pde_system():
    """sympy expressions R_tau, V_tau, a_x, A_x, a_tau of (x, R, V, a, A, Rx, Vx, k) from the brute-force residuals."""
    if 'pde' in _cache:
        return _cache['pde']
    from struct_common import t, r
    res, syms = fcs.brute()
    t_, r_, al, a, rho, v = syms
    k = fcs.k
    x = sp.Symbol('x', positive=True)
    A, Aa, R, V = sp.symbols('A Aa R V')
    dA, dAa, dR, dV = sp.symbols('A_x a_x R_x V_x')
    tA, tAa, tR, tV = sp.symbols('A_tau a_tau R_tau V_tau')
    xe = -r / t
    xt, xr = sp.diff(xe, t), sp.diff(xe, r)
    tau_t = -1 / t

    def rules(f, F, dF, tF, scale=1):
        return {sp.Derivative(f, t): (tF * tau_t + dF * xt) * scale + F * sp.diff(scale, t),
                sp.Derivative(f, r): dF * xr * scale}
    dd = {}
    dd.update(rules(al, A, dA, tA))
    dd.update(rules(a, Aa, dAa, tAa))
    dd.update(rules(rho, R, dR, tR, scale=1 / (4 * sp.pi * t ** 2)))
    dd.update(rules(v, V, dV, tV))
    out = {}
    for nm, e in zip(['tt', 'tr', 'rr', 'thth', 'cons_t', 'cons_r'], res):
        if nm == 'thth':
            continue
        e = e.subs(dd).subs({al: A, a: Aa, rho: R / (4 * sp.pi * t ** 2), v: V}).subs(r, -x * t)
        out[nm] = sp.simplify(e)
    sol_ax = sp.solve(out['tt'], dAa)[0]
    sol_Ax = sp.solve(out['rr'], dA)[0]
    sol_at = sp.solve(out['tr'], tAa)[0]
    s3 = {dAa: sol_ax, dA: sol_Ax, tAa: sol_at}
    c1 = sp.simplify(out['cons_t'].subs(s3))
    c2 = sp.simplify(out['cons_r'].subs(s3))
    sol = sp.solve([c1, c2], [tR, tV], dict=True)[0]
    d = dict(x=x, A=A, a=Aa, R=R, V=V, Rx=dR, Vx=dV, k=k,
             ax=sp.simplify(sol_ax), Ax=sp.simplify(sol_Ax), at=sp.simplify(sol_at.subs(dAa, sol_ax)),
             Rt=sp.simplify(sol[tR]), Vt=sp.simplify(sol[tV]))
    _cache['pde'] = d
    return d


def linear_system():
    """Lambdified coefficient arrays at a point: returns f(x, R, V, a, A, Rx, Vx, k) -> dict of numpy arrays:
    Cm (2x2, on (R1', V1')), Bm (2x4, fluid rows, so that Cm y_f' + Bm y = kappa y_f),
    Ga (1x4: a1' = Ga . y), GA (1x4: alpha1' = GA . y), Hm (1x4: the constraint a_tau[y]; kappa a1 = Hm . y)."""
    if 'lin' in _cache:
        return _cache['lin']
    d = pde_system()
    x, A, a, R, V, Rx, Vx, k = d['x'], d['A'], d['a'], d['R'], d['V'], d['Rx'], d['Vx'], d['k']
    f = [d['Rt'], d['Vt']]
    Cm = sp.Matrix([[sp.diff(fi, Rx), sp.diff(fi, Vx)] for fi in f])
    Bm = sp.Matrix([[sp.diff(fi, z) for z in (R, V, a, A)] for fi in f])
    Ga = sp.Matrix([[sp.diff(d['ax'], z) for z in (R, V, a, A)]])
    GA = sp.Matrix([[sp.diff(d['Ax'], z) for z in (R, V, a, A)]])
    Hm = sp.Matrix([[sp.diff(d['at'], z) for z in (R, V, a, A)]])
    args = (x, R, V, a, A, Rx, Vx, k)
    fn = sp.lambdify(args, [Cm, Bm, Ga, GA, Hm], 'numpy')

    def call(*vals):
        C_, B_, G1, G2, H_ = fn(*vals)
        return dict(Cm=np.array(C_, dtype=float), Bm=np.array(B_, dtype=float), Ga=np.array(G1, dtype=float).reshape(4),
                    GA=np.array(G2, dtype=float).reshape(4), Hm=np.array(H_, dtype=float).reshape(4))
    _cache['lin'] = call
    return call


# ------------------------------------------------------------------------------------------------ background
class Background:
    """Piecewise Taylor representation of a solution: sonic series, regular-point pieces inward to the matching point,
    centre series inside.  x is centre-normalized (alpha(centre) = 1), xs the sonic point."""

    def __init__(self, kk, zs, which, R0, xa, dl, za, nsonic=28, nstep=28, ncentre=30, tol=26.0):
        import fluid_css_core as fc
        fc.use_precision()
        from flint import arb
        self.fc = fc
        fc.TOL[0] = tol
        self.p = fc.Par(arb(kk[0]) / kk[1] if isinstance(kk, tuple) else arb(kk))
        p = self.p
        self.k = float(p.k.mid())
        cs, us, lam = fc.sonic_series(zs, nsonic, p, which)
        self.us = us
        rad = fc.radius_est(cs, len(cs[0]))
        self.pieces = []         # (l_center, coeffs, hmax)  with l relative to the sonic point, decreasing
        h = rad * 10 ** (-tol / len(cs[0])) * 0.8
        self.pieces.append((arb(0), cs, h))
        l = arb(0)
        cur = cs
        # integrate inward until l <= dl (the matching point), storing pieces
        while True:
            lnext = (l - arb(h).mid()).mid()
            if float(lnext.mid()) <= float(dl.mid()) - 0.2:
                break
            u = [fc.mid(fc.evalpoly(cur[i], -arb(h).mid())) for i in range(4)]
            l = lnext
            cur = fc.step_series(u, nstep, p)
            rad = fc.radius_est(cur, nstep)
            h = rad * 10 ** (-tol / nstep) * 0.8
            self.pieces.append((l, cur, h))
        self.c = (xa * (-dl).exp()).mid()        # x = c * exp(l)
        self.xs = float(self.c.mid())
        self.centre = fc.centre_series(R0, ncentre, p)
        self.R0 = R0
        self.xa = xa
        self.dl = dl

    def eval(self, x):
        """(w, V, z, q) and their l-derivatives at centre-normalized x (float) -> tuple of 8 floats."""
        fc = self.fc
        from flint import arb
        xx = arb(x).mid()
        if x <= float(self.xa.mid()):
            cs = self.centre
            xt = (xx * fc.centre_scale(self.R0, self.p.k)).mid()
            vals = [fc.evalpoly(cs[i], xt) for i in range(4)]
            # d/dl = x d/dx = xt d/dxt
            ders = [xt * fc.evalpoly([cs[i][j] * j for j in range(1, len(cs[i]))], xt) for i in range(4)]
        else:
            l = (xx / self.c).log()
            if float(l.mid()) > 0:
                l = arb(0)
            lf = float(l.mid())
            # piece: the last piece whose center is >= l and whose reach covers it
            best = None
            for (l0, cs, h) in self.pieces:
                if lf <= float(l0.mid()) + 1e-300 and float(l0.mid()) - lf <= h * 1.0:
                    best = (l0, cs)
                    break
            if best is None:
                # nearest piece centre above l
                cand = [pc for pc in self.pieces if float(pc[0].mid()) >= lf]
                best = (cand[-1][0], cand[-1][1])
            l0, cs = best
            hh = (l - l0).mid()
            vals = [fc.evalpoly(cs[i], hh) for i in range(4)]
            ders = [fc.evalpoly([cs[i][j] * j for j in range(1, len(cs[i]))], hh) for i in range(4)]
        return tuple(float(v.mid()) for v in vals) + tuple(float(d.mid()) for d in ders)


def to_fields(x, ev):
    """(R, V, a, A, Rx, Vx) from (w, V, z, q, Lw, LV, Lz, Lq) at x."""
    w, V, z, q, Lw, LV, Lz, Lq = ev
    R = w / x ** 2
    Rx = (Lw - 2 * w) / x ** 3
    a = np.sqrt(q)
    A = a * x / z
    return R, V, a, A, Rx, LV / x


# ------------------------------------------------------------------------------------------------ collocation
def cheb(N):
    """Chebyshev-Lobatto points on [-1, 1] (x_j = cos(j pi / N)) and the differentiation matrix."""
    j = np.arange(N + 1)
    xg = np.cos(np.pi * j / N)
    c = np.ones(N + 1)
    c[0] = c[-1] = 2
    c = c * (-1.0) ** j
    X = np.tile(xg, (N + 1, 1)).T
    dX = X - X.T
    D = np.outer(c, 1 / c) / (dX + np.eye(N + 1))
    D = D - np.diag(D.sum(axis=1))
    return xg, D


def assemble(bg, N, kk=None, mapping='lin'):
    """Matrices (M0, M1) of the pencil M0 y = kappa M1 y on [0, x_s], unknown y = (R1, V1, a1, alpha1) at the N + 1
    nodes x_j = x_s (1 + cos(j pi / N)) / 2 (j = 0: the sonic point; j = N: the centre).  (A mapping in x^2 was tried and
    gave wrong spectra; it is not offered.)"""
    if mapping != 'lin':
        raise NotImplementedError(mapping)
    lin = linear_system()
    xg, D = cheb(N)
    X = bg.xs
    xn = X * (1 + xg) / 2
    Dx = D * (2 / X)
    n = N + 1
    M0 = np.zeros((4 * n, 4 * n))
    M1 = np.zeros((4 * n, 4 * n))
    kv = bg.k if kk is None else kk
    info = []
    for j in range(n):
        x = xn[j]
        if j == N:
            x = 1e-9 * X       # the centre: evaluate the coefficients just off it (rows are multiplied by x below)
        ev = bg.eval(x)
        R, V, a, A, Rx, Vx = to_fields(x, ev)
        co = lin(x, R, V, a, A, Rx, Vx, kv)
        C_, B_ = co['Cm'], co['Bm']
        info.append((x, R, V, a, A, Rx, Vx))
        # fluid rows i = 0, 1:  C (R1', V1')_i + B y - kappa y_f = 0 ; scaled by x
        for i in range(2):
            row = i * n + j                  # equation block i, node j
            M0[row, 0:n] += x * C_[i, 0] * Dx[j, :]
            M0[row, n:2 * n] += x * C_[i, 1] * Dx[j, :]
            for col in range(4):
                M0[row, col * n + j] += x * B_[i, col]
            M1[row, i * n + j] += x
        # a1 row:  a1' - Ga.y = 0, times x
        row = 2 * n + j
        M0[row, 2 * n:3 * n] += x * Dx[j, :]
        for col in range(4):
            M0[row, col * n + j] -= x * co['Ga'][col]
        # alpha1 row (the Dirichlet condition alpha1 = 0 replaces it at the centre)
        row = 3 * n + j
        if j == N:
            M0[row, 3 * n + j] = 1.0
        else:
            M0[row, 3 * n:4 * n] += Dx[j, :]
            for col in range(4):
                M0[row, col * n + j] -= co['GA'][col]
    return M0, M1, xn, info


def eigenvalues(bg, N, kk=None, mapping='lin'):
    import scipy.linalg as sl
    M0, M1, xn, info = assemble(bg, N, kk, mapping)
    sc = np.maximum(np.abs(M0).max(axis=1), np.abs(M1).max(axis=1))
    sc[sc == 0] = 1.0
    M0, M1 = M0 / sc[:, None], M1 / sc[:, None]       # row equilibration (does not change the eigenvalues)
    w, vr = sl.eig(M0, M1)
    return w, vr, xn, info


def to_Y(y, xn, mapping):
    """Mode vector in the (R1, V1, a1, alpha1) variables from the solver's unknowns."""
    return y


def constraint_residual(bg, y, kappa, xn, info):
    """|kappa a1 - Hm.y| (relative to |y| scale) at the nodes for a mode vector y (blocks R1, V1, a1, alpha1)."""
    lin = linear_system()
    n = len(xn)
    Y = y.reshape(4, n)
    res = []
    for j in range(n):
        x, R, V, a, A, Rx, Vx = info[j]
        co = lin(x, R, V, a, A, Rx, Vx, bg.k)
        res.append(kappa * Y[2, j] - co['Hm'] @ Y[:, j])
    return np.array(res)



def build(solfile, tol=26.0, nsonic=28, nstep=28, ncentre=30, cn=None):
    """Background of a stored solution (a fluid_css_solve / fluid_css_hunter JSON): redo its trajectory for (R0, x_a, l_a)."""
    import fluid_css_core as fc
    fc.use_precision()
    from fluid_css_solve import make_par
    from flint import arb
    sol = __import__('json').load(open(solfile))
    p = make_par(sol['k'])
    fc.CN[0] = cn if cn is not None else sol.get('cn', 18)
    fc.TOL[0] = tol
    zs = arb(sol['zs'])
    r = fc.trajectory_defect(zs, sol['which'], sol['za'], p, nsonic=nsonic, nstep=nstep)
    bg = Background(p.k, zs, sol['which'], r['R0'], r['xa'], r['dl'], sol['za'], nsonic=nsonic, nstep=nstep,
                    ncentre=ncentre, tol=tol)
    return bg, sol, r


def report(bg, N, mapping='lin', kk=None, kmax=40.0, nshow=30):
    w, vr, xn, info = eigenvalues(bg, N, kk, mapping)
    rows = []
    for i, z in enumerate(w):
        if not np.isfinite(z) or abs(z) > kmax:
            continue
        y = to_Y(vr[:, i], xn, mapping)
        if abs(z.imag) < 1e-9 * max(1, abs(z)):
            zz = z.real
            yy = y.real if np.max(np.abs(y.real)) >= np.max(np.abs(y.imag)) else y.imag
        else:
            zz, yy = z, y
        c = constraint_residual(bg, yy, zz, xn, info)
        rows.append((z, np.max(np.abs(c)) / np.max(np.abs(yy))))
    rows.sort(key=lambda t: abs(t[0]))
    return rows[:nshow]


def main():
    import json
    solfile, N = sys.argv[1], int(sys.argv[2])
    mapping = 'lin'
    kfac = 1.0
    for a in sys.argv[3:]:
        if a.startswith('--map='):
            mapping = a.split('=')[1]
        if a.startswith('--kfac='):
            kfac = float(a.split('=')[1])
    bg, sol, r = build(solfile)
    print('background: k = %g, x_s = %.10f, R0 = %s, N = %d, mapping %s' % (bg.k, bg.xs, r['R0'].str(12, radius=False), N, mapping))
    for z, cr in report(bg, N, mapping, bg.k * kfac, kmax=float(os.environ.get('KMAX', 40)), nshow=int(os.environ.get('NSHOW', 30))):
        if os.environ.get('POSONLY') and z.real <= 0:
            continue
        print('kappa = %.10f %+.3gi   constraint residual %.2e' % (z.real, z.imag, cr))


def table(files, N1, N2, out):
    """kappa of the gauge mode (closest to 1) and of the growing modes with a small constraint residual, at two
    resolutions; one CSV row per solution file."""
    import json
    rows = []
    for f in files:
        bg, sol, r = build(f)
        rec = dict(k=sol['k'], file=os.path.basename(f))
        for tag, N in (('a', N1), ('b', N2)):
            if N <= 0:
                continue
            res = report(bg, N, 'lin', bg.k, kmax=200.0, nshow=1000)
            cplx = [(z, c) for z, c in res if abs(z.imag) >= 1e-8 and z.real > 0.3 and c < 1e-5]
            rec['complex_growing_' + tag] = [(z.real, z.imag) for z, c in cplx]
            rec['n_positive_all_' + tag] = sum(1 for z, c in res if z.real > 0.3)
            rec['n_positive_spurious_' + tag] = sum(1 for z, c in res if z.real > 0.3 and c >= 1e-5)
            good = [(z.real, c) for z, c in res if abs(z.imag) < 1e-8 and z.real > 0.5 and c < 1e-5]
            gauge = min(good, key=lambda t: abs(t[0] - 1)) if good else (float('nan'), float('nan'))
            grow = sorted([t for t in good if t[0] > 1.05], key=lambda t: -t[0])
            rec['N_' + tag] = N
            rec['gauge_' + tag] = gauge[0]
            rec['growing_' + tag] = [t[0] for t in grow]
            rec['resid_' + tag] = [t[1] for t in grow]
        rows.append(rec)
        print(json.dumps(rec), flush=True)
    if out:
        json.dump(rows, open(out, 'w'), indent=1)


if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == 'table':
        table(sys.argv[5:], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4])
    else:
        main()
