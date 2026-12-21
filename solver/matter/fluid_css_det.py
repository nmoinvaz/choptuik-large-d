"""Determinant whose zeros are the growing modes of a self-similar perfect-fluid solution p = k rho, and a contour count.

Independent of the collocation of fluid_css_modes.py: the same four mode ODEs y' = A(x, kappa) y for y = (R1, V1, a1, alpha1)
(fluid_css_modes.linear_system), but solved by shooting with Taylor series, in complex kappa.

  centre side   Frobenius series of the solution regular at x = 0 with R1(0) = 1, alpha1(0) = 0 (local exponents of x A: -2, -1,
                0, 0; kappa enters only at order x, so the regular solution is entire in kappa);
  sonic side    series in l = ln(x / x_s) of the solutions analytic at the sonic point: y_0 in ker r(kappa), then
                (m D_1 I - kappa P_0 + R_0f) y_fm = ..., with simple poles at the roots kappa_m of its determinant;
  middle        Taylor steps on the background's own pieces (fluid_css_modes.Background);
  W(kappa)      = det [[ -y_c(x_m), L_s(kappa) ], [ 0, r(kappa) ]] (5 x 5), L_s: y_0 -> y(x_m) on the sonic side.
Zeros of W~ = W prod (kappa - kappa_m) are the modes.  The coefficient matrices' Taylor series come from FFTs on circles in
the complex l (or x) plane of the background's own series (float64).

    python3 fluid_css_det.py zeros  SOL.json [--res R1|R2]        W on a grid, zeros by Newton
Counting, controls: fluid_css_count.py.
"""
import sys
import os
import numpy as np
import sympy as sp

import fluid_css_modes as fm
import fluid_css_core as fc

RES = {'R1': dict(ns=24, nc=24, K=48, nt=20, xm=1.0, lfrac=0.3, tn=1.5, ncentre_bg=30, nsonic_bg=28, nstep_bg=28),
       'R2': dict(ns=36, nc=36, K=96, nt=28, xm=0.9, lfrac=0.4, tn=3.0, ncentre_bg=36, nsonic_bg=36, nstep_bg=32)}

MUTATIONS = ('Bf10', 'Ga0', 'GA0', 'Bf03')      # one sign of one coupling term of the mode equations (control)
if os.environ.get('FLUID_CSS_DET_NT'):               # control: a deliberately short Taylor series in the middle steps of R1 only
    RES['R1']['nt'] = int(os.environ['FLUID_CSS_DET_NT'])

_cache = {}


def lin_flat():
    """Vectorized (complex) coefficient function: (x, R, V, a, A, Rx, Vx, k) arrays -> C (n,2,2), B (n,2,4), Ga (n,4), GA (n,4)."""
    if 'flat' in _cache:
        return _cache['flat']
    d = fm.pde_system()
    x, A, a, R, V, Rx, Vx, k = d['x'], d['A'], d['a'], d['R'], d['V'], d['Rx'], d['Vx'], d['k']
    f = [d['Rt'], d['Vt']]
    Cm = sp.Matrix([[sp.diff(fi, Rx), sp.diff(fi, Vx)] for fi in f])
    Bm = sp.Matrix([[sp.diff(fi, z) for z in (R, V, a, A)] for fi in f])
    Ga = sp.Matrix([[sp.diff(d['ax'], z) for z in (R, V, a, A)]])
    GA = sp.Matrix([[sp.diff(d['Ax'], z) for z in (R, V, a, A)]])
    flat = list(Cm) + list(Bm) + list(Ga) + list(GA)
    fn = sp.lambdify((x, R, V, a, A, Rx, Vx, k), flat, 'numpy')

    def call(xx, RR, VV, aa, AA, RRx, VVx, kk, mutate=None):
        shp = np.shape(xx)
        out = [np.broadcast_to(np.asarray(v, dtype=complex), shp) for v in fn(xx, RR, VV, aa, AA, RRx, VVx, kk)]
        n = int(np.prod(shp)) if shp else 1
        arr = np.stack([o.reshape(-1) for o in out], axis=1)         # (n, 20)
        C = arr[:, 0:4].reshape(-1, 2, 2).copy()
        B = arr[:, 4:12].reshape(-1, 2, 4).copy()
        Gaa = arr[:, 12:16].copy()
        GAA = arr[:, 16:20].copy()
        if mutate == 'Bf10':
            B[:, 1, 0] *= -1
        elif mutate == 'Bf03':
            B[:, 0, 3] *= -1
        elif mutate == 'Ga0':
            Gaa[:, 0] *= -1
        elif mutate == 'GA0':
            GAA[:, 0] *= -1
        return C, B, Gaa, GAA
    _cache['flat'] = call
    return call


def polyval_c(coef, t):
    """Horner, coef[j] t^j (coef: array (m,), t: array (K,)) -> (K,)"""
    s = np.zeros_like(t, dtype=complex) + coef[-1]
    for c in coef[-2::-1]:
        s = s * t + c
    return s


def fcoef(arbs):
    return np.array([float(a.mid()) for a in arbs])


class Model:
    """Float data of a Background (fluid_css_modes.Background) and the Taylor series of the mode equations' coefficients."""

    def __init__(self, bg, res, mutate=None, kmax=8.0):
        self.bg = bg
        self.kmax = kmax
        self.res = res
        self.mutate = mutate
        self.k = bg.k
        self.c = float(bg.c.mid())                          # x_s
        self.xa = float(bg.xa.mid())
        self.dl = float(bg.dl.mid())
        # pieces
        self.pieces = []
        for (l0, cs, h) in bg.pieces:
            self.pieces.append((float(l0.mid()), [fcoef(c) for c in cs], float(h.mid()) if hasattr(h, 'mid') else float(h),
                                fc.radius_est(cs, len(cs[0]))))
        self.centre = [fcoef(c) for c in bg.centre]
        self.sc = float(fc.centre_scale(bg.R0, bg.p.k).mid())
        self.rad_c_xt = fc.radius_est(bg.centre, len(bg.centre[0]))     # in xt = sc x
        self.build_series()

    # ---------------------------------------------------------------- background at complex points
    def fields_piece(self, i, lrel):
        l0, cs, h, rad = self.pieces[i]
        w = polyval_c(cs[0], lrel)
        V = polyval_c(cs[1], lrel)
        z = polyval_c(cs[2], lrel)
        q = polyval_c(cs[3], lrel)
        dcs = [np.array([c[j] * j for j in range(1, len(c))]) for c in cs]
        Lw = polyval_c(dcs[0], lrel)
        LV = polyval_c(dcs[1], lrel)
        x = self.c * np.exp(l0 + lrel)
        return self._to_fields(x, w, V, z, q, Lw, LV)

    def fields_centre(self, x):
        sc = self.sc
        cs = self.centre
        # R = w/x^2 etc. by coefficient shifts (no cancellation)
        wx = np.array([cs[0][j] * sc ** j for j in range(len(cs[0]))])
        Vx_ = np.array([cs[1][j] * sc ** j for j in range(len(cs[1]))])
        zx = np.array([cs[2][j] * sc ** j for j in range(len(cs[2]))])
        qx = np.array([cs[3][j] * sc ** j for j in range(len(cs[3]))])
        R = polyval_c(wx[2:], x)
        Rx = polyval_c(np.array([(j - 2) * wx[j] for j in range(3, len(wx))]), x)
        V = polyval_c(Vx_[1:], x) * x
        Vxd = polyval_c(np.array([(j + 1) * Vx_[j + 1] for j in range(0, len(Vx_) - 1)]), x)
        zoverx = polyval_c(zx[1:], x)
        q = polyval_c(qx, x)
        a = np.sqrt(q)
        A = a / zoverx
        return x, R, V, a, A, Rx, Vxd

    def _to_fields(self, x, w, V, z, q, Lw, LV):
        R = w / x ** 2
        Rx = (Lw - 2 * w) / x ** 3
        a = np.sqrt(q)
        A = a * x / z
        return x, R, V, a, A, Rx, LV / x

    # ---------------------------------------------------------------- matrices
    def matrices(self, fields):
        x, R, V, a, A, Rx, Vx = fields
        C, B, Ga, GA = lin_flat()(x, R, V, a, A, Rx, Vx, self.k, self.mutate)
        det = C[:, 0, 0] * C[:, 1, 1] - C[:, 0, 1] * C[:, 1, 0]
        adj = np.empty_like(C)
        adj[:, 0, 0], adj[:, 1, 1] = C[:, 1, 1], C[:, 0, 0]
        adj[:, 0, 1], adj[:, 1, 0] = -C[:, 0, 1], -C[:, 1, 0]
        return x.reshape(-1), C, B, Ga, GA, det, adj

    def Abar(self, fields):
        """x A split as Ab0 + kappa Ab1 ((n,4,4) each); A = (C^-1 (kappa Pf - B); Ga; GA)."""
        x, C, B, Ga, GA, det, adj = self.matrices(fields)
        Cinv = adj / det[:, None, None]
        n = len(x)
        Ab0 = np.zeros((n, 4, 4), dtype=complex)
        Ab1 = np.zeros((n, 4, 4), dtype=complex)
        Ab0[:, :2, :] = -np.einsum('nij,njk->nik', Cinv, B)
        Ab0[:, 2, :] = Ga
        Ab0[:, 3, :] = GA
        Ab1[:, :2, :2] = Cinv
        Ab0 *= x[:, None, None]
        Ab1 *= x[:, None, None]
        return Ab0, Ab1

    def sonic_mats(self, fields):
        x, C, B, Ga, GA, det, adj = self.matrices(fields)
        P = x[:, None, None] * adj
        Rm = x[:, None, None] * np.einsum('nij,njk->nik', adj, B)
        S = np.zeros((len(x), 2, 4), dtype=complex)
        S[:, 0, :] = Ga
        S[:, 1, :] = GA
        S *= x[:, None, None]
        return P, Rm, S, det

    @staticmethod
    def taylor(vals, rho, n):
        """Taylor coefficients 0..n-1 of f from its values on K points rho e^{i theta_k}; vals (K, ...)."""
        K = vals.shape[0]
        th = 2 * np.pi * np.arange(K) / K
        out = []
        for j in range(n):
            ph = np.exp(-1j * j * th) / rho ** j
            out.append(np.tensordot(ph, vals, axes=(0, 0)) / K)
        return np.array(out)

    def build_series(self):
        r = self.res
        K = r['K']
        th = 2 * np.pi * np.arange(K) / K
        circ = np.exp(1j * th)
        self.diag = {}
        # ---- sonic series (piece 0)
        l0, cs, h0, rad0 = self.pieces[0]
        rho = 0.25 * rad0
        f = self.fields_piece(0, rho * circ)
        P, Rm, S, D = self.sonic_mats(f)
        ns = r['ns']
        self.sP = self.taylor(P, rho, ns).real
        self.sR = self.taylor(Rm, rho, ns).real
        self.sS = self.taylor(S, rho, ns).real
        self.sD = self.taylor(D, rho, ns).real
        self.diag['sonic_rho'] = rho
        # imaginary parts of the first 8 Taylor coefficients (they are zero for a real-analytic function; the higher ones carry the
        # roundoff of the FFT divided by rho^j and are not used where it matters: the terms are weighted by the step^j)
        self.diag['sonic_imag'] = max(np.abs(self.taylor(P, rho, 8).imag).max(), np.abs(self.taylor(D, rho, 8).imag).max())
        # size of the last Taylor term on the circle against the largest, for P, R, S, D (decay check)
        self.diag['sonic_tail'] = max(np.abs(a[ns - 1]).max() * rho ** (ns - 1) / (np.abs(a[j]).max() * rho ** j)
                                      for a in (self.sP, self.sR, self.sS, self.sD) for j in range(1, 4))
        self.h_sonic = h0                                    # the series of piece 1 starts at l = -h0
        # ---- middle: Taylor steps of x A, outward from l_m (x_m = xm x_a) to l_start (inside the sonic disc).  The regular
        # centre solution y_c is carried outward, which is the stable direction: the sonic-singular solution (|l|^sigma, large
        # Re sigma) decays outward, so its roundoff contamination dies.  The analytic solutions are only evaluated by the
        # sonic series at l_start.  A has a pole at l = 0 and the background's singularities (distance rad of its pieces), so a
        # step at l_c uses d = min(|l_c|, rad), a circle of radius 0.25 d and a step of at most 0.12 d.
        nt = r['nt']
        # the sonic series coefficients grow like (kappa |P_0| / D_1)^m / m!
        gs = abs(np.trace(self.sP[0])) / abs(self.sD[1])
        self.l_start = -min(r['lfrac'] * rad0, r['tn'] / (max(self.kmax, 1.0) * gs))
        self.l_m = self.dl + np.log(r['xm'])
        self.steps = []
        lc = self.l_m
        while lc < self.l_start - 1e-15:
            i = self.piece_at(lc)
            rad = self.pieces[i][3]
            d = min(abs(lc), rad)
            rho = 0.25 * d
            f = self.fields_piece(i, (lc - self.pieces[i][0]) + rho * circ)
            Ab0, Ab1 = self.Abar(f)
            # growth rate of the step: largest eigenvalue modulus of x A over the directions of kappa (the 2-norm of x A
            # is far larger near the centre: the matrix is strongly non-normal there)
            sc_ = max(np.abs(np.linalg.eigvals(Ab0[0] + max(self.kmax, 1.0) * np.exp(1j * th_) * Ab1[0])).max()
                      for th_ in (0.0, np.pi / 4, np.pi / 2, 3 * np.pi / 4, np.pi))
            delta = min(0.12 * d, r['tn'] / sc_, self.l_start - lc)
            self.steps.append((lc, delta, self.taylor(Ab0, rho, nt).real, self.taylor(Ab1, rho, nt).real, i))
            lc = lc + delta
        # ---- centre series: x A = sum B_j x^j
        nc = r['nc']
        radx = self.rad_c_xt / self.sc
        rho = 0.25 * radx
        f = self.fields_centre(rho * circ)
        Ab0, Ab1 = self.Abar(f)
        self.cB0 = self.taylor(Ab0, rho, nc).real
        self.cB1 = self.taylor(Ab1, rho, nc).real
        self.diag['centre_rho'] = rho
        self.diag['centre_B0_eigs'] = np.sort(np.linalg.eigvals(self.cB0[0]).real)
        self.diag['centre_B1_0'] = np.abs(self.cB1[0]).max()
        # starting vector: kernel of B_0 with alpha1 = 0, R1 = 1
        U, sv, Vh = np.linalg.svd(self.cB0[0])
        ker = Vh[sv < 1e-8].T                               # (4, 2)
        self.diag['centre_kernel_dim'] = ker.shape[1]
        # combination with 4th component 0 and first component 1
        if ker.shape[1] != 2:
            raise RuntimeError('centre kernel is not 2-dimensional: %s' % sv)
        c = np.array([ker[3, 1], -ker[3, 0]])
        y0 = ker @ c
        self.y0c = y0 / y0[0]
        self.diag['centre_y0'] = self.y0c
        self.radx = radx

    def piece_at(self, l):
        """Index of the background piece whose step range [l_i - h_i, l_i] holds l (the last such piece if none)."""
        for i, (l0, cs, h, rad) in enumerate(self.pieces):
            if l0 - h <= l <= l0 + 1e-14:
                return i
        return len(self.pieces) - 1

    # ---------------------------------------------------------------- the three parts
    def centre_solution(self, kap, xm):
        """y_c(x_m; kappa), kappa array (nk,) -> (nk, 4)."""
        nc = self.res['nc']
        nk = len(kap)
        B = self.cB0[None] + kap[:, None, None, None] * self.cB1[None]          # (nk, nc, 4, 4)
        ys = [np.broadcast_to(self.y0c.astype(complex), (nk, 4)).copy()]
        I4 = np.eye(4)
        B0 = self.cB0[0]
        for m in range(1, nc):
            rhs = np.zeros((nk, 4), dtype=complex)
            for i in range(1, m + 1):
                rhs += np.einsum('nij,nj->ni', B[:, i], ys[m - i])
            Mm = m * I4 - B[:, 0]
            ys.append(np.linalg.solve(Mm, rhs[..., None])[..., 0])
        out = np.zeros((nk, 4), dtype=complex)
        for m in reversed(range(nc)):
            out = out * xm + ys[m]
        return out, ys

    def poles(self, mmax=400):
        """kappa_m, m = 1..mmax: roots of det(m D_1 I - kappa P_0 + R_0f) = 0."""
        D1 = self.sD[1]
        P0, R0 = self.sP[0], self.sR[0]
        out = []
        for m in range(1, mmax + 1):
            A = m * D1 * np.eye(2) + R0[:, :2]
            adjA = np.array([[A[1, 1], -A[0, 1]], [-A[1, 0], A[0, 0]]])
            den = np.trace(adjA @ P0)
            out.append(np.linalg.det(A) / den)
        return np.array(out)

    def sonic_row(self):
        P0, R0 = self.sP[0], self.sR[0]
        i = int(np.argmax([np.abs(P0[j]).sum() + np.abs(R0[j]).sum() for j in range(2)]))
        return i

    def sonic_map(self, kap, lstart):
        """The 4 sonic-side solutions with y_0 = e_j: series at l = lstart (< 0, inside the piece-0 disc) -> (nk, 4, 4)."""
        ns = self.res['ns']
        nk = len(kap)
        D1 = self.sD[1]
        P, R, S, D = self.sP, self.sR, self.sS, self.sD
        I2 = np.eye(2)
        ys = [np.broadcast_to(np.eye(4, dtype=complex), (nk, 4, 4)).copy()]
        for m in range(1, ns):
            yaa = np.zeros((nk, 2, 4), dtype=complex)
            for i in range(0, m):
                yaa += np.einsum('ab,nbj->naj', S[i], ys[m - 1 - i])
            yaa /= m
            rhs = np.zeros((nk, 2, 4), dtype=complex)
            for i in range(2, m + 1):
                rhs -= D[i] * (m + 1 - i) * ys[m + 1 - i][:, :2, :]
            for i in range(1, m + 1):
                rhs += kap[:, None, None] * np.einsum('ab,nbj->naj', P[i], ys[m - i][:, :2, :])
                rhs -= np.einsum('ab,nbj->naj', R[i], ys[m - i])
            rhs -= np.einsum('ab,nbj->naj', R[0][:, 2:], yaa)
            Mm = (m * D1 * I2)[None] - kap[:, None, None] * P[0][None] + R[0][:, :2][None]
            yf = np.linalg.solve(Mm, rhs)
            ym = np.concatenate([yf, yaa], axis=1)
            ys.append(ym)
        out = np.zeros((nk, 4, 4), dtype=complex)
        for m in reversed(range(ns)):
            out = out * lstart + ys[m]
        return out

    def propagate(self, kap, y):
        """Carry y (nk, 4, ncols) from l_m outward to l_start by the planned Taylor steps."""
        nt = self.res['nt']
        for (lc, step, A0, A1, i) in self.steps:
            A = A0[None] + kap[:, None, None, None] * A1[None]                  # (nk, nt, 4, 4)
            ys = [y]
            for m in range(nt - 1):
                acc = np.zeros_like(y)
                for j in range(m + 1):
                    acc += np.einsum('nab,nbc->nac', A[:, j], ys[m - j])
                ys.append(acc / (m + 1))
            out = np.zeros_like(y)
            for m in reversed(range(nt)):
                out = out * step + ys[m]
            y = out
        return y

    def W(self, kap, parts=False):
        """(phase, log|W|) of the bordered determinant at kappa (array, complex)."""
        kap = np.atleast_1d(np.asarray(kap, dtype=complex))
        res = self.res
        xm = self.xa * res['xm']
        yc, _ = self.centre_solution(kap, xm)
        yc = self.propagate(kap, yc[:, :, None])[:, :, 0]
        Y = self.sonic_map(kap, self.l_start)
        nk = len(kap)
        M = np.zeros((nk, 5, 5), dtype=complex)
        M[:, :4, 0] = -yc
        M[:, :4, 1:] = Y
        i = self.sonic_row()
        P0, R0 = self.sP[0], self.sR[0]
        r = np.zeros((nk, 4), dtype=complex)
        r[:, :2] = kap[:, None] * P0[i][None, :] - R0[i, :2][None, :]
        r[:, 2:] = -R0[i, 2:][None, :]
        M[:, 4, 1:] = r
        # column equilibration (positive real scale factors: the phase of W is unchanged)
        cs_ = np.abs(M).max(axis=1)
        cs_[cs_ == 0] = 1.0
        sign, logabs = np.linalg.slogdet(M / cs_[:, None, :])
        logabs = logabs + np.log(cs_).sum(axis=1)
        if parts:
            return sign, logabs, yc, Y, M
        return sign, logabs


def build_model(solfile, res='R1', mutate=None, kmax=8.0, bg=None):
    r = RES[res]
    if bg is None:
        bg, sol, rr = fm.build(solfile, tol=26.0, nsonic=r['nsonic_bg'], nstep=r['nstep_bg'], ncentre=r['ncentre_bg'])
    else:
        sol = __import__('json').load(open(solfile))
    return Model(bg, r, mutate, kmax), sol


def main():
    solfile = sys.argv[1]
    res = 'R1'
    mut = None
    for a in sys.argv[2:]:
        if a.startswith('--res='):
            res = a.split('=')[1]
        if a.startswith('--mutate='):
            mut = a.split('=')[1]
    m, sol = build_model(solfile, res, mut)
    print('k = %g  x_s = %.8f  centre B_0 eigenvalues %s  kernel dim %d  y0 %s' % (m.k, m.c, np.round(m.diag['centre_B0_eigs'], 8),
          m.diag['centre_kernel_dim'], np.round(m.diag['centre_y0'], 8)))
    print('max |kappa-part of B_0| at the centre', m.diag['centre_B1_0'], ' imag parts (sonic FFT)', m.diag['sonic_imag'])
    print('poles kappa_m (first 12):', np.round(m.poles(12), 5))
    ks = np.linspace(0.3, 8.0, 40)
    s, la = m.W(ks)
    for kk, ss, ll in zip(ks, s, la):
        print('%.3f  sign %+.3f%+.3fj  ln|W| %.3f' % (kk, ss.real, ss.imag, ll))


if __name__ == '__main__':
    fc.use_precision()
    main()
