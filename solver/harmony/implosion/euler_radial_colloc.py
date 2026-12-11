"""Chebyshev collocation of the radial linearised system on 0 <= xi <= 1: an eigenvalue solve that shares only the profile
with euler_radial_E.py (no Frobenius series, no Gamma normalisation, no winding). Float64.
  a Pt' = (C11 - lam) Pt + C12 Qt,   b Qt' = C21 Pt + (C22 - lam) Qt   (see euler_radial_E.py)
Unknown values at N + 1 Chebyshev-Lobatto nodes xi_j = (1 - cos(pi j/N))/2. Rows: both equations at j = 1..N (at xi = 1,
b = 0, so the Qt row is the smoothness condition of the sonic point); at xi = 0 two conditions: Pt + Qt = 0 (Ut(0) = 0)
and Ut'(0) = -lam St(0)/(3 al S0) (derived from the St equation at the centre, checked against the centre series).
lam is the generalised eigenvalue of A v = lam B v. Eigenvalues are compared across N; those that move are spurious.
  euler_radial_colloc.py --N 40,60,80 [--n 3|5] [--mutate=coupling|lamshift|sign]
"""
import sys, os, json, argparse
import numpy as np
import scipy.linalg as sla
from flint import arb, acb
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import euler_radial_E as E
import euler_radial_checks as C


def cheb(N):
    x = np.cos(np.pi * np.arange(N + 1) / N)
    c = np.hstack([2, np.ones(N - 1), 2]) * (-1) ** np.arange(N + 1)
    X = np.tile(x, (N + 1, 1)).T
    dX = X - X.T
    D = np.outer(c, 1 / c) / (dX + np.eye(N + 1))
    D = D - np.diag(D.sum(axis=1))
    return D, x


class Profile:
    """P, Q, P', Q' at xi in [0, 1] as floats, from the series and nodes of a Setup."""

    def __init__(self, S):
        self.S = S; M = S.M; self.M = M; K = M.K
        S.center = S.center if hasattr(S, 'center') else S.center_nodes(S.S0)[0]
        self.cP, self.cQ = M.center_profile(S.S0)
        self.cPd = [(m + 1) * self.cP[m + 1] for m in range(K)]; self.cQd = [(m + 1) * self.cQ[m + 1] for m in range(K)]
        self.sP, self.sQ = M.sP, M.sQ
        self.sPd = [(m + 1) * self.sP[m + 1] for m in range(K)]; self.sQd = [(m + 1) * self.sQ[m + 1] for m in range(K)]
        self.cen = S.center                      # ascending xi_c .. xi_m
        self.son = S.sonic_nodes                 # descending 1 - delta .. xi_m

    def at(self, xi):
        S = self.S; K = self.M.K; x = arb(float(xi))
        if xi >= float((1 - S.delta).mid()):
            t = x - 1
            return tuple(float(E.horner_at(c[:K], t).mid()) for c in (self.sP, self.sQ, self.sPd, self.sQd))
        if xi <= float(S.xi_c.mid()):
            return tuple(float(E.horner_at(c[:K], x).mid()) for c in (self.cP, self.cQ, self.cPd, self.cQd))
        xm = float(S.xi_m.mid())
        if xi >= xm:
            nodes = self.son
            for j in range(len(nodes) - 1):          # descending: node j covers [xi_{j+1}, xi_j]
                if float(nodes[j + 1].xi.mid()) <= xi <= float(nodes[j].xi.mid()):
                    nd = nodes[j]; break
        else:
            nodes = self.cen
            for j in range(len(nodes) - 1):          # ascending: node j covers [xi_j, xi_{j+1}]
                if float(nodes[j].xi.mid()) <= xi <= float(nodes[j + 1].xi.mid()):
                    nd = nodes[j]; break
        t = x - nd.xi
        return (float(E.horner_at(nd.P, t).mid()), float(E.horner_at(nd.Q, t).mid()),
                float(E.horner_at(nd.Pd, t).mid()), float(E.horner_at(nd.Qd, t).mid()))


def build(prof, N, al, q, coupling=1.0, shift=0.0):
    D, x = cheb(N)
    # cheb returns x from +1 to -1: reverse so xi_j increases from 0 to 1
    xi = (1 - x) / 2
    D = -2 * D       # d/dxi = -2 d/dx
    n = N + 1
    A = np.zeros((2 * n, 2 * n)); B = np.zeros((2 * n, 2 * n))
    P = np.zeros(n); Q = np.zeros(n); Pd = np.zeros(n); Qd = np.zeros(n)
    for j in range(n):
        P[j], Q[j], Pd[j], Qd[j] = prof.at(xi[j])
    sh = (q - 1) + shift
    for j in range(1, n):
        s = xi[j]
        a = q * s + ((1 + al) * P[j] + (1 - al) * Q[j]) / 2
        b = q * s + ((1 - al) * P[j] + (1 + al) * Q[j]) / 2
        if j == n - 1:
            b = 0.0
        C11 = sh - (1 + al) / 2 * Pd[j] - coupling * al * P[j] / s
        C12 = -(1 - al) / 2 * Pd[j] + coupling * al * Q[j] / s
        C21 = -(1 - al) / 2 * Qd[j] + coupling * al * P[j] / s
        C22 = sh - (1 + al) / 2 * Qd[j] - coupling * al * Q[j] / s
        # rows for Pt (index j) and Qt (index n + j): L v = -lam v
        A[j, :n] = a * D[j]; A[j, j] -= C11; A[j, n + j] -= C12; B[j, j] = -1
        A[n + j, n:] = b * D[j]; A[n + j, n + j] -= C22; A[n + j, j] -= C21; B[n + j, n + j] = -1
    # centre conditions
    A[0, 0] = 1; A[0, n] = 1
    S0 = P[0]
    A[n, :n] = D[0] / 2; A[n, n:] = D[0] / 2
    B[n, 0] = -1 / (6 * al * S0); B[n, n] = 1 / (6 * al * S0)
    return A, B, xi


def eigs(prof, N, al, q, coupling=1.0, shift=0.0):
    A, B, xi = build(prof, N, al, q, coupling, shift)
    w = sla.eig(A, B, right=False)
    return w[np.isfinite(w)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--N', default='40,60,80'); ap.add_argument('--mutate', default='')
    ap.add_argument('--rmax', type=float, default=8.0); ap.add_argument('--n', type=int, default=3)
    ap.add_argument('--json', default='', help='write the eigenvalues stable in N here')
    a = ap.parse_args()
    class Args:
        K = 60; prec = 240; xi_m = '0.5'; xi_c = '0.2'; delta = '0.04'; frac = 0.2; S0_guess = 'auto'; n = a.n
    M, S, R = C.make(Args, a.mutate.replace('--mutate=', ''))
    prof = Profile(S)
    al = float(M.al.mid()); q = float(M.q.mid())
    cp = float(M.coupling.mid()); sh = float(M.qshift.mid())
    Ns = [int(x) for x in a.N.split(',')]
    sets = {}
    for N in Ns:
        w = eigs(prof, N, al, q, cp, sh)
        w = w[np.abs(w) < a.rmax]
        sets[N] = w[np.argsort(-w.real)]
        print('N', N, 'eigenvalues with |lam| <', a.rmax, ': count', len(w))
    # report those that agree between the two largest N to 1e-6
    w1 = sets[Ns[-2]]; w2 = sets[Ns[-1]]
    stable = []
    for z in w2:
        d = np.min(np.abs(w1 - z))
        if d < 1e-6:
            stable.append(z)
    stable = sorted(stable, key=lambda z: -z.real)
    print('stable (|diff| < 1e-6 between N=%d and N=%d), Re lam > -1:' % (Ns[-2], Ns[-1]))
    for z in stable:
        if z.real > -1:
            print('  %.10f %+.10fj' % (z.real, z.imag))
    for N in Ns:
        print('N', N, 'real eigenvalues with Re lam > 0.3:', ' '.join('%.12f' % z.real for z in sets[N] if abs(z.imag) < 1e-9 and z.real > 0.3))
    if a.json:
        with open(a.json, 'w') as fh:
            json.dump([[z.real, z.imag] for z in stable], fh)


if __name__ == '__main__':
    main()
