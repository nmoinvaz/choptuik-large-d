"""Independent check of nlw_ss.py: the spectrum of the same radial problem by Chebyshev collocation (numpy, float64).
Shares with nlw_ss.py only the ODE (G21 (4.1), general d), none of the Frobenius, Heun or winding code.
With z = rho^2, f = rho^l g(z) (regular at 0), nu = lam + l, the equation is
  4 z (1-z) g'' + [2 (d+2l) - (4 nu + 10) z] g' - [(nu+1)(nu+2) - V(z)] g = 0,   V = 24 (d-1)(d-4)/(d-4+3z)^2,
a quadratic eigenproblem in lam on [0, 1]. The equation is collocated at all nodes including z = 0 and z = 1, where it
reduces to the regularity condition. Eigenvalues near the left of the plane (Re lam < -1) and with |lam| > cut are
discretization artifacts and are dropped. Usage: nlw_cheb.py D ELL [M] [--kappa=K]          eigenvalues with Re lam > -0.5, |lam| < 60
       nlw_cheb.py D ELL [M] --scan=LMAX          for l = ELL..LMAX: how many eigenvalues have |lam| < 20 and Re lam > 0.05
       nlw_cheb.py D ELL [M] --count-upper        number of those with Re lam > 0.05, Im lam >= 0, |lam| < 60
"""
import sys
import numpy as np


def cheb(M):
    n = M - 1
    x = np.cos(np.pi * np.arange(M) / n)
    c = np.hstack([2, np.ones(M - 2), 2]) * (-1.0)**np.arange(M)
    X = np.tile(x, (M, 1)).T
    dX = X - X.T
    D = np.outer(c, 1 / c) / (dX + np.eye(M))
    D = D - np.diag(D.sum(axis=1))
    return D, x


def spectrum(d, ell, M=90, kappa=1.0):
    D, x = cheb(M)
    z = (x + 1) / 2; D = 2 * D                      # z in [0, 1], d/dz
    D2 = D @ D
    Z = np.diag(z); I = np.eye(M)
    V = kappa * 24 * (d - 1) * (d - 4) / (d - 4 + 3 * z)**2
    A0 = 4 * Z @ (I - Z) @ D2 + (2 * (d + 2 * ell) * I - (4 * ell + 10) * Z) @ D - (ell + 1) * (ell + 2) * I + np.diag(V)
    A1 = -(4 * Z @ D + (2 * ell + 3) * I)
    # lam^2 g = lam A1 g + A0 g
    Mx = np.block([[np.zeros((M, M)), I], [A0, A1]])
    w = np.linalg.eigvals(Mx)
    return w


def unstable(d, ell, M=90, cut=60.0, re_min=-0.5, kappa=1.0):
    w = spectrum(d, ell, M, kappa)
    w = w[(np.abs(w) < cut) & (w.real > re_min)]
    return w[np.argsort(-w.real)]


if __name__ == '__main__':
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    d = float(args[0]); ell = int(args[1]); M = int(args[2]) if len(args) > 2 else 90
    kappa = 1.0; scan = None
    for a in sys.argv[1:]:
        if a.startswith('--kappa='):
            kappa = float(a.split('=')[1])
        if a.startswith('--scan='):
            scan = int(a.split('=')[1])
    if scan is not None:
        n = 0; mx = None
        for l in range(ell, scan + 1):
            w = unstable(d, l, M, cut=20.0, re_min=0.05, kappa=kappa)
            n += len(w)
            if len(w):
                mx = max(mx if mx is not None else -9, w.real.max())
        print('d=%g M=%d l=%d..%d: eigenvalues with |lam|<20, Re lam>0.05: n=%d, max Re = %s' % (
            d, M, ell, scan, n, 'none' if mx is None else '%.4f' % mx))
    elif '--count-upper' in sys.argv:
        w = unstable(d, ell, M, cut=60.0, re_min=0.05, kappa=kappa)
        print('d=%g l=%d M=%d: n(Re>0.05, Im>=0) = %d' % (d, ell, M, int(np.sum(w.imag >= -1e-9))))
    else:
        for lam in unstable(d, ell, M, kappa=kappa):
            print('%.12f %+.3e' % (lam.real, lam.imag))
