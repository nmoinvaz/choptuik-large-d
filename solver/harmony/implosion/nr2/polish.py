"""Extended-precision (arb, 192 bits) rebuild of the colloc.py matrices and Newton polishing of an eigenpair.

The float64 eigenvalues of colloc.py are limited by rounding (condition 1e6-1e8 at l >= 4); this removes the rounding
and leaves the truncation error of the grid.  Same equations as colloc.build (form 'full'), entries in arb.
Newton on (v, lam) with v_k = 1: [(A - lam B) with column k replaced by -B v] y = -(A - lam B) v, lam += y_k.
  polish.py --n 5 --ell 5 --Np 151 --js 23 --lam 0.2338239+0.1318691j
"""
import sys, os, argparse, time
import numpy as np
import mpmath as mp
from flint import arb, acb, acb_mat, ctx
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import colloc as C

PREC = 192


def A_(x):
    return arb(mp.nstr(x, 55)) if not isinstance(x, (int, float)) else arb(x)


def build_arb(n, ell, Np, js, mutate='', prec=PREC):
    ctx.prec = prec
    mp.mp.dps = 60
    P = C.profile(n, 40)
    q = P.q
    al = mp.mpf(1) / 5
    xmax = 1 / mp.cos(mp.pi * js / Np)
    npos = (Np + 1) // 2
    xi = [xmax * mp.cos(mp.pi * j / Np) for j in range(npos)]
    xi[js] = mp.mpf(1)
    vals = [P.at(x) for x in xi]
    mp.mp.dps = 60
    # Chebyshev differentiation in mp (nodes cos(pi j/Np)), folded to even functions on the positive nodes
    x = [mp.cos(mp.pi * j / Np) for j in range(Np + 1)]
    c = [2 if j in (0, Np) else 1 for j in range(Np + 1)]
    Df = [[mp.mpf(0)] * npos for _ in range(npos)]
    for i in range(npos):
        diag = mp.mpf(0)
        for j in range(Np + 1):
            if j == i:
                continue
            dij = (mp.mpf(c[i]) / c[j]) * (-1) ** (i + j) / (x[i] - x[j])
            diag -= dij
            jj = j if j < npos else Np - j
            Df[i][jj] += dij / xmax
        Df[i][i] += diag / xmax
    L = ell * (ell + 1) * (mp.mpf('1.01') if mutate == 'coupling' else 1)
    m_ = Np  # unused
    M = 3 * npos
    A = [[mp.mpf(0)] * M for _ in range(M)]
    B = [[mp.mpf(0)] * M for _ in range(M)]
    for i in range(npos):
        xi_i = xi[i]
        U, S, Up, Sp = vals[i]
        m = q * xi_i + U; nn = al * S
        a_ = m + nn; b_ = m - nn
        if i == js:
            b_ = mp.mpf(0)
        c1F = (1 - q) + Up; c1H = al * Sp * xi_i
        c3F = Sp + 2 * nn / xi_i
        c3H = (1 - q) * xi_i + al * (Up + 2 * U / xi_i) * xi_i
        c3G = -nn * L / xi_i
        c2G = (1 - q) + U / xi_i; c2H = nn
        for j in range(npos):
            dFij = Df[i][j] + ((ell - 1) / xi_i if i == j else 0)
            dHij = xi_i * Df[i][j] + (ell if i == j else 0)
            # ra
            A[i][j] += a_ * dFij; A[i][2 * npos + j] += a_ * dHij
            # rb
            A[npos + i][j] += b_ * dFij; A[npos + i][2 * npos + j] += -b_ * dHij
            # rg: m dG
            A[2 * npos + i][npos + j] += m * dFij
        A[i][i] += c1F + c3F; A[i][npos + i] += c3G; A[i][2 * npos + i] += c1H + c3H
        A[npos + i][i] += c1F - c3F; A[npos + i][npos + i] += -c3G; A[npos + i][2 * npos + i] += c1H - c3H
        A[2 * npos + i][npos + i] += c2G; A[2 * npos + i][2 * npos + i] += c2H
        B[i][i] = -1; B[i][2 * npos + i] = -xi_i
        B[npos + i][i] = -1; B[npos + i][2 * npos + i] = xi_i
        B[2 * npos + i][npos + i] = -1
    toarb = lambda Mx: acb_mat([[acb(A_(v)) for v in row] for row in Mx])
    return toarb(A), toarb(B), M


def polish(A, B, M, lam0, v0, iters=5, verbose=False):
    """Newton on the eigenpair; v0 (numpy, float64) fixes the component k of largest modulus to 1."""
    k = int(np.argmax(np.abs(v0)))
    v = [acb(complex(z / v0[k])) for z in v0]
    lam = acb(complex(lam0))
    for it in range(iters):
        R = A - lam * B
        vv = acb_mat([[x] for x in v])
        res = R * vv
        Bv = B * vv
        Mx = R
        # replace column k by -B v
        rows = [[Mx[i, j] for j in range(M)] for i in range(M)]
        for i in range(M):
            rows[i][k] = -Bv[i, 0]
        y = acb_mat(rows).solve(-res)
        dl = y[k, 0]
        for j in range(M):
            if j != k:
                v[j] = v[j] + y[j, 0]
        lam = lam + dl
        if verbose:
            print('   iter', it, 'dlam', dl.abs_upper().str(5, radius=False), flush=True)
        if abs(complex(dl)) < 1e-40:
            break
    return lam


def eigpair_float(n, ell, Np, js, z0, mutate=''):
    import scipy.linalg as sla
    A, B, xi, xmax = C.build(n, ell, Np, js, mutate)
    s = 1 / np.abs(A).max(axis=1)
    w, V = sla.eig(A * s[:, None], B * s[:, None])
    i = int(np.argmin(np.abs(w - z0)))
    return w[i], V[:, i]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--n', type=int, default=5); ap.add_argument('--ell', type=int, default=5)
    ap.add_argument('--Np', type=int, default=151); ap.add_argument('--js', type=int, default=23)
    ap.add_argument('--lam', default='0.2338239+0.1318691j'); ap.add_argument('--mutate', default='')
    a = ap.parse_args()
    z0 = complex(a.lam.replace(' ', ''))
    t = time.time()
    A, B, M = build_arb(a.n, a.ell, a.Np, a.js, a.mutate)
    print('built', M, 'x', M, 'in %.1f s' % (time.time() - t), flush=True)
    zf, v = eigpair_float(a.n, a.ell, a.Np, a.js, z0, a.mutate)
    print('float64:', zf)
    t = time.time()
    lam = polish(A, B, M, zf, v, verbose=True)
    print('polished:', lam.real.str(30, radius=False), lam.imag.str(30, radius=False), '%.1f s' % (time.time() - t))


if __name__ == '__main__':
    main()
