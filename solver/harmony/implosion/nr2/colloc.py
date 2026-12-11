"""Chebyshev collocation of the polar non-radial system (derive.py) for l >= 1, float64.

Unknowns F, G, H at the positive nodes of a symmetric Chebyshev-Lobatto grid on [-xmax, xmax] with N' (odd) intervals
(no node at the centre); f = xi^(l-1) F, g = xi^(l-1) G, h = xi^l H with F, G, H even in xi, so regularity at the centre
is built in (the singular branches have the other parity).  xmax = 1/cos(pi js/N') puts the sonic point xi = 1 on node js
(js = N'/3 gives xmax = 2).  Rows at every positive node: ra = E1 + E3, rb = E1 - E3, rg = E2 (derive.py); at the sonic
node the coefficient of the Q-characteristic, m - alpha S, is set to 0, so that row is the smoothness condition.  The
outer end xi = xmax has no condition: both characteristic speeds are positive there.
  A v = lam B v.   Mutations (controls): sonicshift (b = 0 at the node after the sonic node), coupling (L -> 1.01 L), gh (alpha S H term of E2 x 1.01), uprime (U' term of E1
  x 1.01), lamshift (q -> q + 0.01 in the perturbation operator).
  colloc.py --exact [--n 3] [--N 151,201,251] [--mutate=...]    l = 1: the translation and boost eigenvalues (float64, D1)
"""
import sys, os, argparse, time
import numpy as np
import scipy.linalg as sla
import mpmath as mp
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ss_profile as sp_


def cheb_full(N):
    x = np.cos(np.pi * np.arange(N + 1) / N)
    c = np.hstack([2, np.ones(N - 1), 2]) * (-1.0) ** np.arange(N + 1)
    X = np.tile(x, (N + 1, 1)).T
    dX = X - X.T
    D = np.outer(c, 1 / c) / (dX + np.eye(N + 1))
    D = D - np.diag(D.sum(axis=1))
    return D, x


_PROF = {}


def profile(n, dps=40):
    if (n, dps) not in _PROF:
        _PROF[(n, dps)] = sp_.Profile(n, dps)
    return _PROF[(n, dps)]


_NODE_CACHE = {}


def node_data(n, Np, js):
    """xi, U, S, U', S' at the positive nodes (floats), xmax; the sonic node is exactly xi = 1."""
    key = (n, Np, js)
    if key in _NODE_CACHE:
        return _NODE_CACHE[key]
    P = profile(n)
    mp.mp.dps = 40
    xmax = 1 / mp.cos(mp.pi * js / Np)
    npos = (Np + 1) // 2
    xi = [xmax * mp.cos(mp.pi * j / Np) for j in range(npos)]
    xi[js] = mp.mpf(1)
    vals = [P.at(x) for x in xi]
    out = (np.array([float(x) for x in xi]), np.array([float(v[0]) for v in vals]), np.array([float(v[1]) for v in vals]),
           np.array([float(v[2]) for v in vals]), np.array([float(v[3]) for v in vals]), float(xmax))
    _NODE_CACHE[key] = out
    return out


def build(n, ell, Np, js, mutate='', q=None, al=0.2, form='full'):
    P = profile(n)
    q = float(P.q) if q is None else q
    xi, U, S, Up, Sp, xmax = node_data(n, Np, js)
    npos = len(xi)
    D, _ = cheb_full(Np)
    Dp = D[:npos, :]
    mirror = Np - np.arange(npos)
    Df = (Dp[:, :npos] + Dp[:, mirror]) / xmax            # even functions
    I = np.eye(npos)
    L = ell * (ell + 1.0) * (1.01 if mutate == 'coupling' else 1.0)
    qq = q + (0.01 if mutate == 'lamshift' else 0.0)
    m = q * xi + U
    n_ = al * S
    # scaled derivatives dF = F' + (l-1)F/xi, dG likewise, dH = xi H' + l H
    dF = Df + np.diag((ell - 1) / xi)
    dH = np.diag(xi) @ Df + ell * I
    Z = np.zeros((npos, npos))
    nu = 1.01 if mutate == 'uprime' else 1.0
    ghc = 1.01 if mutate == 'gh' else 1.0
    # lambda-free parts: E1 = m dF + n dH + c1F F + c1H H ; E3 = n dF + m dH + c3F F + c3H H + c3G G ; E2 = m dG + c2G G + c2H H
    c1F = (1 - qq) + nu * Up
    c1H = al * Sp * xi
    c3F = Sp + 2 * n_ / xi
    c3H = (1 - qq) * xi + al * (Up + 2 * U / xi) * xi
    c3G = -n_ * L / xi
    c2G = (1 - qq) + U / xi
    c2H = ghc * n_
    dg = lambda v: np.diag(v)
    # rows: ra, rb, rg ; columns F, G, H
    a_ = m + n_
    b_ = m - n_
    b_ = b_.copy()
    if mutate == 'sonicshift':          # control: the smoothness row is put on the wrong node
        b_[js + 1] = 0.0
    else:
        b_[js] = 0.0
    RA = np.block([[dg(a_) @ (dF + 0) + dg(c1F + c3F), dg(c3G), dg(a_) @ dH + dg(c1H + c3H)]])
    # (m+n)(dF + dH) acts on F and H: dF on F, dH on H
    RA = np.hstack([dg(a_) @ dF + dg(c1F + c3F), dg(c3G), dg(a_) @ dH + dg(c1H + c3H)])
    RB = np.hstack([dg(b_) @ dF + dg(c1F - c3F), -dg(c3G), -dg(b_) @ dH + dg(c1H - c3H)])
    RG = np.hstack([Z + dg(c2H) * 0, dg(m) @ (Df + np.diag((ell - 1) / xi)) + dg(c2G), dg(c2H)])
    # RG: columns (F, G, H) = (0, m dG + c2G G, c2H H)
    RG = np.hstack([Z, dg(m) @ (Df + np.diag((ell - 1) / xi)) + dg(c2G), dg(c2H)])
    if form == 'irr':
        # irrotational subspace: the tangential row is replaced by (xi g)' = f, i.e. xi dG + G - F = 0 (no lambda)
        RG = np.hstack([-I, dg(xi) @ (Df + np.diag((ell - 1) / xi)) + I, Z])
    A = np.vstack([RA, RB, RG])
    # lambda terms of E: lam (F + xi H), lam (F - xi H), lam G   ->  B = -(...)
    Bm = -np.vstack([np.hstack([I, Z, dg(xi)]), np.hstack([I, Z, -dg(xi)]), np.hstack([Z, I if form == 'full' else Z, Z])])
    return A, Bm, xi, xmax


def eigenvalues(n, ell, Np, js, mutate='', **kw):
    A, B, xi, xmax = build(n, ell, Np, js, mutate, **kw)
    sc = 1 / np.abs(A).max(axis=1)              # row scaling: the eigenvalues are unchanged, rounding is smaller
    w = sla.eig(A * sc[:, None], B * sc[:, None], right=False)
    return w[np.isfinite(w)]


def match(ref, w, tol):
    """for each z in ref the distance to the nearest member of w"""
    return np.array([np.min(np.abs(w - z)) for z in ref])


def exact_modes(n, Ns, mutate=''):
    q = float(profile(n).q)
    rows = []
    JS = {101: 15, 151: 23, 201: 31, 251: 38, 301: 46, 351: 53, 401: 61}      # D1: xmax ~ 1.126
    for Np in Ns:
        js = JS.get(Np, int(round(0.152 * Np)))
        w = eigenvalues(n, 1, Np, js, mutate)
        e1 = np.min(np.abs(w - q)); e2 = np.min(np.abs(w - (q - 1)))
        rows.append((Np, e1, e2))
        print(f'n {n} N\' {Np} xmax {node_data(n, Np, js)[5]:.6f}: |lam - q| = {e1:.3e}   |lam - (q-1)| = {e2:.3e}   nearest: '
              f'{w[np.argmin(np.abs(w - q))]:.12f} {w[np.argmin(np.abs(w - (q - 1)))]:.12f}', flush=True)
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--exact', action='store_true'); ap.add_argument('--n', type=int, default=3)
    ap.add_argument('--N', default='151,201,251'); ap.add_argument('--mutate', default='')
    ap.add_argument('--tol', type=float, default=1e-9)
    a = ap.parse_args()
    Ns = [int(x) for x in a.N.split(',')]
    if a.exact:
        rows = exact_modes(a.n, Ns, a.mutate)
        ok = all(r[1] < a.tol and r[2] < a.tol for r in rows[-2:])
        print('EXACT MODES FOUND' if ok else 'EXACT MODES NOT FOUND (control fired)' if a.mutate else 'EXACT MODES NOT FOUND')
        sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
