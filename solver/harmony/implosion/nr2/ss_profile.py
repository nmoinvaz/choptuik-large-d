"""Self-similar profile (U(xi), S(xi)) of the gamma = 7/5 implosion at r = r^(n)(7/5), sonic point at xi = 1.

Start data: the analytic slow manifold of the sonic point from shoot_mp.manifold (shared with the table, by design)
carried to (xi, U, S) by an own series for tau = log xi; then an own Taylor integration (mpmath.odefun) of the
profile ODE in xi to the left and to the right.  U = q xi (W+Z)/2, S = q xi (W-Z)/2, W, Z as in shoot_mp.
  ss_profile.py [--n 3|5] [--dps 40] [--mutate=alpha|r|none]      self-checks (A3, C6)
"""
import sys, os, csv, argparse
import mpmath as mp
HERE = os.path.dirname(os.path.abspath(__file__))
IMPL = os.path.dirname(HERE)
_argv = sys.argv; sys.argv = sys.argv[:1]
sys.path.insert(0, IMPL)
import shoot_mp as sm
sys.argv = _argv



def table_r(n, gamma='7/5'):
    with open(os.path.join(IMPL, 'data', 'implosion_rn.csv')) as fh:
        for row in csv.DictReader(fh):
            if row['gamma'] == gamma and int(row['n']) == n:
                return row['r']
    raise KeyError((gamma, n))


class Profile:
    def __init__(self, n=3, dps=40, mutate='', u0_scale=1.0, NT=44, xi_c=mp.mpf('0.0015'), xi_max=mp.mpf('3.4')):
        mp.mp.dps = dps
        self.n, self.dps, self.mutate = n, dps, mutate
        sm.configure('7/5', dps, 24, NT, mutate_alpha=False, set_precision=False)
        r = mp.mpf(table_r(n))
        if mutate == 'r':
            r = r + mp.mpf('1e-6')
        self.r = r
        self.q = 1 / r
        self.al = mp.mpf(1) / 5 * (mp.mpf(2) / 3 if mutate == 'alpha' else 1)   # (gamma - 1)/2 at 7/5
        q, al = self.q, self.al
        a, la, lb = sm.manifold(r)
        self.a = a; self.la = la; self.lb = lb
        # W(u), Z(u) polynomials, N_W, D_W series; dtau/du = sgn W'(u) D_W / N_W
        K = len(a) - 1
        Wc = [c[0] for c in a]; Zc = [c[1] for c in a]
        self.Wc, self.Zc = Wc, Zc
        # sign of the flow: dW/dtau = sgn N_W/D_W, from the profile ODE at the sonic point
        W0, Z0 = Wc[0], Zc[0]
        self.U1 = q * (W0 + Z0) / 2; self.S1 = q * (W0 - Z0) / 2          # at xi = 1
        sgn = self._flow_sign(r)
        self.sgn = sgn

        def mul(x, y):
            return [mp.fsum(x[i] * y[k - i] for i in range(k + 1)) for k in range(K + 1)]
        one = [mp.mpf(1)] + [mp.mpf(0)] * K
        LW = [r * one[k] + sm.aW * Wc[k] + sm.bW * Zc[k] for k in range(K + 1)]
        NW = [-x + sm.al / 2 * y for x, y in zip(mul(LW, Wc), mul(Zc, Zc))]
        DW = [one[k] + sm.cWw * Wc[k] + sm.cWz * Zc[k] for k in range(K + 1)]
        dW = [(k + 1) * Wc[k + 1] for k in range(K)] + [mp.mpf(0)]
        num = mul(dW, DW)
        # series division num / (sgn NW)
        den = [sgn * x for x in NW]
        quo = []
        for k in range(K):
            quo.append((num[k] - mp.fsum(quo[i] * den[k - i] for i in range(k))) / den[0])
        tauc = [mp.mpf(0)] + [quo[k] / (k + 1) for k in range(K - 1)]         # tau(0) = 0 (xi = 1)
        self.tauc = tauc
        # radius of convergence of the series, ratio estimate
        nrm = [abs(c[0]) + abs(c[1]) for c in a]
        self.rad = min((nrm[j] / nrm[K]) ** (mp.mpf(1) / (K - j)) for j in (K // 2, 3 * K // 4))
        self.u0 = self.rad / 12 * u0_scale
        # starting points to the right (u > 0 or < 0 whichever gives larger xi) and to the left
        pu, mu = self.start(self.u0), self.start(-self.u0)
        right, left = (pu, mu) if pu[0] > mu[0] else (mu, pu)
        self.right0, self.left0 = right, left
        self.xi_c, self.xi_max = xi_c, xi_max
        self._Fr = self._Fl = None
        self.v0 = (q - 1) / (3 * al)

    def _build(self):
        if self._Fr is not None:
            return
        dps, right, left = self.dps, self.right0, self.left0
        self._Fr = mp.odefun(self.rhs, right[0], [right[1], right[2]], tol=mp.mpf(10) ** (-dps + 6), degree=30)
        # to the left: x = -xi, d/dx = -d/dxi
        self._Fl = mp.odefun(lambda x, y: [-c for c in self.rhs(-x, y)], -left[0], [left[1], left[2]],
                             tol=mp.mpf(10) ** (-dps + 6), degree=30)

    def _flow_sign(self, r):
        """dW/dtau = sgn N_W/D_W: compare the profile ODE at a nearby point with shoot_mp's N_W, D_W."""
        q, al = self.q, self.al
        xi = mp.mpf('0.7'); W, Z = self.Wc[0] * mp.mpf('0.9'), self.Zc[0] * mp.mpf('1.1')
        U = q * xi * (W + Z) / 2; S = q * xi * (W - Z) / 2
        Up, Sp = self.rhs(xi, [U, S])
        dWdtau = xi * ((Up + Sp) / (q * xi) - (U + S) / (q * xi ** 2))
        NW = -(r + sm.aW * W + sm.bW * Z) * W + sm.al / 2 * Z ** 2
        DW = 1 + sm.cWw * W + sm.cWz * Z
        ratio = dWdtau / (NW / DW)
        s = 1 if ratio > 0 else -1
        assert abs(abs(ratio) - 1) < mp.mpf('1e-20') or self.mutate, ('flow ratio', ratio)
        return s

    def rhs(self, xi, y):
        U, S = y
        q, al = self.q, self.al
        n = al * S; m = q * xi + U
        det = m * m - n * n
        r1 = (q - 1) * U; r2 = (q - 1) * S - 2 * n * U / xi
        return [(m * r1 - n * r2) / det, (m * r2 - n * r1) / det]

    def start(self, u):
        """(xi, U, S) on the manifold at parameter u."""
        q = self.q
        W = mp.polyval(self.Wc[::-1], u); Z = mp.polyval(self.Zc[::-1], u)
        tau = mp.polyval(self.tauc[::-1], u)
        xi = mp.exp(tau)
        return xi, q * xi * (W + Z) / 2, q * xi * (W - Z) / 2

    def at(self, xi):
        """(U, S, U', S') at xi as mp numbers."""
        xi = mp.mpf(xi)
        self._build()
        if xi >= self.right0[0]:
            U, S = self._Fr(xi)
        elif xi <= self.left0[0]:
            U, S = self._Fl(-xi)
        else:
            # between the two start points: manifold series, xi(u) inverted by Newton
            u = mp.findroot(lambda u: mp.exp(mp.polyval(self.tauc[::-1], u)) - xi, (xi - 1) / (self.right0[0] - 1) * self.u0 * (1 if self.right0[0] > self.left0[0] and self.start(self.u0)[0] > 1 else -1))
            _, U, S = self.start(u)
        if abs(xi - 1) < mp.mpf('1e-12') or abs(self.q * xi + U - self.al * S) < mp.mpf(10) ** (-self.dps // 2):
            Up, Sp = self.sonic_slopes()
            if abs(xi - 1) < mp.mpf('1e-12'):
                return self.U1, self.S1, Up, Sp
        Up, Sp = self.rhs(xi, [U, S])
        return U, S, Up, Sp

    def sonic_slopes(self):
        """U'(1), S'(1) from the manifold series: dU/du / dxi/du at u = 0."""
        q = self.q
        dxi = self.tauc[1]                      # xi = exp(tau): dxi/du(0) = tau'(0)
        W0, Z0 = self.Wc[0], self.Zc[0]
        dW, dZ = self.Wc[1], self.Zc[1]
        # U = q xi (W+Z)/2: dU/du = q (dxi (W0+Z0) + (dW+dZ))/2 ; S likewise
        dU = q * (dxi * (W0 + Z0) + (dW + dZ)) / 2
        dS = q * (dxi * (W0 - Z0) + (dW - dZ)) / 2
        return dU / dxi, dS / dxi


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--n', type=int, default=3); ap.add_argument('--dps', type=int, default=40)
    ap.add_argument('--mutate', default='none')
    a = ap.parse_args()
    mut = '' if a.mutate == 'none' else a.mutate
    P = Profile(a.n, a.dps, mut)
    q, al = P.q, P.al
    print(f'n {a.n}: r = {mp.nstr(P.r, 30)}  q = {mp.nstr(q, 30)}  manifold eigenvalues {mp.nstr(P.la, 10)}, {mp.nstr(P.lb, 10)}')
    print(f'series radius {mp.nstr(P.rad, 6)}, start offset u0 {mp.nstr(P.u0, 6)}; xi at starts: left {mp.nstr(P.left0[0], 20)} right {mp.nstr(P.right0[0], 20)}')
    print(f'sonic point: U(1) = {mp.nstr(P.U1, 25)}  S(1) = {mp.nstr(P.S1, 25)}  (q + U - alpha S)(1) = {mp.nstr(q + P.U1 - al * P.S1, 5)}')
    ok = True
    # sonic regularity: N_Z = 0 : (q-1)(U-S) + 2 alpha S U = 0 at xi = 1
    nz = (q - 1) * (P.U1 - P.S1) + 2 * al * P.S1 * P.U1
    print(f'N_Z-type condition (q-1)(U-S)+2 al S U at xi = 1: {mp.nstr(nz, 5)}')
    ok &= abs(nz) < mp.mpf('1e-' + str(a.dps - 8))
    if not ok:
        print('PROFILE CHECK FAILED (sonic-point condition)')
        sys.exit(1)
    Up1, Sp1 = P.sonic_slopes()
    print(f"U'(1) = {mp.nstr(Up1, 20)}  S'(1) = {mp.nstr(Sp1, 20)}")
    # smoothness through the sonic point: the ODE slope at xi = 1 +- 1e-6 from both sides vs the series slope
    for dxi in (mp.mpf('1e-4'), mp.mpf('-1e-4')):
        U, S, Up, Sp = P.at(1 + dxi)
        # linear extrapolation check
        print(f'xi = 1{float(dxi):+.0e}: U {mp.nstr(U, 18)} (lin {mp.nstr(P.U1 + Up1 * dxi, 18)}), U\' {mp.nstr(Up, 15)} (1: {mp.nstr(Up1, 15)})')
    for xi in ('0.0015', '0.01', '0.1', '0.3', '0.5', '0.9', '1.0', '1.1', '1.5', '2', '3'):
        U, S, Up, Sp = P.at(mp.mpf(xi))
        D = q * mp.mpf(xi) + U
        print(f'xi {xi:>7}: U/xi {mp.nstr(U / mp.mpf(xi), 18):>22} S {mp.nstr(S, 18):>22} m-n {mp.nstr(D - al * S, 6):>12} m+n {mp.nstr(D + al * S, 6):>12}')
    v0 = (q - 1) / (3 * al)
    U, S, _, _ = P.at(mp.mpf('0.0015'))
    print(f'centre: U/xi at 0.0015 {mp.nstr(U / mp.mpf("0.0015"), 15)} vs v0 = (q-1)/(3 al) = {mp.nstr(v0, 15)}; diff {mp.nstr(U / mp.mpf("0.0015") - v0, 3)}')
    ok &= abs(U / mp.mpf('0.0015') - v0) < mp.mpf('1e-4')
    print('S0 ~', mp.nstr(S, 18))
    # profile ODE residual by finite differences of the stored solution (independent of rhs): central difference at dps
    for xi in ('0.2', '0.8', '1.3', '2.0'):
        x = mp.mpf(xi); h = mp.mpf('1e-8')
        Um, Sm = P.at(x - h)[:2]; Upp, Spp = P.at(x + h)[:2]
        U, S, Up, Sp = P.at(x)
        fd = ((Upp - Um) / (2 * h), (Spp - Sm) / (2 * h))
        m = q * x + U
        res1 = m * fd[0] + al * S * fd[1] - (q - 1) * U
        res2 = m * fd[1] + al * S * (fd[0] + 2 * U / x) - (q - 1) * S
        print(f'FD residuals of the profile ODE at xi {xi}: {mp.nstr(res1, 3)} {mp.nstr(res2, 3)}')
        ok &= max(abs(res1), abs(res2)) < mp.mpf('1e-12')
    # second integration: start points moved (u0 x 0.4, so the series starts closer to the sonic point)
    P2 = Profile(a.n, a.dps, mut, u0_scale=0.4)
    worst = mp.mpf(0)
    for xi in ('0.003', '0.05', '0.4', '0.9', '0.97', '0.995', '1.0', '1.003', '1.03', '1.2', '2.5', '3.3'):
        x = mp.mpf(xi)
        worst = max(worst, max(abs(u - v) for u, v in zip(P.at(x), P2.at(x))))
    print(f'second integration (start offsets {mp.nstr(P2.left0[0], 6)} / {mp.nstr(P2.right0[0], 6)} against {mp.nstr(P.left0[0], 6)} / {mp.nstr(P.right0[0], 6)}): '
          f'max |U, S, U\', S\'| difference over 12 points {mp.nstr(worst, 3)}')
    ok &= worst < mp.mpf('1e-13')
    print('PROFILE CHECKS PASS' if ok else 'PROFILE CHECK FAILED')
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
