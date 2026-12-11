"""l = 0 limit of the same discretization (control C7): the 2 x 2 radial system (F, H) with f = xi F, h = H, both even in xi,
on the same grid, the same row combinations and the same sonic row as colloc.py.  Compared with the output of the template
code euler_radial_colloc.py (run separately; only its printed numbers are used).
  radial_check.py --n 3 [--mutate=coupling]
"""
import sys, os, argparse
import numpy as np
import scipy.linalg as sla
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import colloc as C


def build_radial(n, Np, js, mutate='', al=0.2):
    P = C.profile(n)
    q = float(P.q)
    xi, U, S, Up, Sp, xmax = C.node_data(n, Np, js)
    npos = len(xi)
    D, _ = C.cheb_full(Np)
    mirror = Np - np.arange(npos)
    Df = (D[:npos, :npos] + D[:npos, mirror]) / xmax
    I = np.eye(npos); Z = np.zeros((npos, npos))
    m = q * xi + U; n_ = al * S
    cp = 1.01 if mutate == 'coupling' else 1.0
    # f = xi F (odd), h = H (even): f' = F + xi F' ; scaled by 1/xi for the f rows is not needed: write E1, E3 directly
    dF = np.diag(xi) @ Df + I          # f'
    dH = Df                            # h'
    # E1 = m f' + (lam - q + 1 + U') f + al S h' + al S' h ;  E3 = m h' + (lam-q+1) h + S' f + al (U' + 2U/xi) h + al S (f' + 2 f/xi)
    c1F = ((1 - q) + Up) * xi; c1H = al * Sp
    c3F = Sp * xi + cp * 2 * n_; c3H = (1 - q) + al * (Up + 2 * U / xi)
    a_ = m + n_; b_ = m - n_
    b_ = b_.copy(); b_[js] = 0.0
    RA = np.hstack([np.diag(a_) @ dF + np.diag(c1F + c3F), np.diag(a_) @ dH + np.diag(c1H + c3H)])
    RB = np.hstack([np.diag(b_) @ dF + np.diag(c1F - c3F), -np.diag(b_) @ dH + np.diag(c1H - c3H)])
    A = np.vstack([RA, RB])
    # lambda terms: E1: lam f = lam xi F ; E3: lam h = lam H
    Bm = -np.vstack([np.hstack([np.diag(xi), I]), np.hstack([np.diag(xi), -I])])
    return A, Bm


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--n', type=int, default=3); ap.add_argument('--mutate', default='')
    a = ap.parse_args()
    for Np, js in ((101, 15), (151, 23), (201, 31), (201, 41)):
        A, B = build_radial(a.n, Np, js, a.mutate)
        sc = 1 / np.abs(A).max(axis=1)
        w = sla.eig(A * sc[:, None], B * sc[:, None], right=False)
        w = w[np.isfinite(w)]; w = w[(np.abs(w) < 6)]
        w = w[np.argsort(-w.real)]
        print(f"n {a.n} N' {Np} js {js}: " + ' '.join('%.10f%+.10fj' % (z.real, z.imag) for z in w[:6]))


if __name__ == '__main__':
    main()
