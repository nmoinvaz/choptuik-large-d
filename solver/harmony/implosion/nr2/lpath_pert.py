"""First-order perturbation theory at L = 0: the slope d lam / d L of each simple eigenvalue of the L = 0 pencil, from its left and right
eigenvectors, against the slope of the arb-polished path leaving that eigenvalue (Richardson from small L).  A simple eigenvalue of a
pencil that depends analytically on L continues uniquely, so each L = 0 eigenvalue has one branch to L > 0, and the slope identifies it.
  lpath_pert.py RAWDIR [--mutate=dcoupling]     exit 0 when both slopes agree to 1e-3 (the mutation, the coupling derivative x 1.5, must fail)
"""
import os, sys, json, argparse
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')
import numpy as np
import scipy.linalg as sla
import mpmath as mp
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import lpath as lp


def slope_pert(n, Np, js, lam0, mutate=''):
    h = 1e-5
    Ap, B, xi = lp.pencil(n, h, Np, js); Am, _, _ = lp.pencil(n, -h, Np, js); A0, B0, _ = lp.pencil(n, 0.0, Np, js)
    dA = (Ap - Am) / (2 * h)
    if mutate == 'dcoupling':
        # the coupling's share of dA/dL (the -alpha S L g / xi term) x 1.5 on top: a wrong derivative of the coupling
        npos = len(xi); S = lp.C.node_data(n, Np, js)[2]
        d = -0.5 * lp.AL * S / xi
        dA[:npos, npos:2 * npos] += np.diag(d); dA[npos:2 * npos, npos:2 * npos] -= np.diag(d)
    sc = 1 / np.abs(A0).max(axis=1)
    w, vl, vr = sla.eig(A0 * sc[:, None], B0 * sc[:, None], left=True, right=True)
    j = int(np.argmin(np.abs(w - lam0)))
    lam = w[j].real
    l, r = vl[:, j], vr[:, j]
    num = np.vdot(l, (dA * sc[:, None] - lam * 0) @ r) - lam * np.vdot(l, np.zeros_like(r))
    den = np.vdot(l, (B0 * sc[:, None]) @ r)
    return float((num / den).real), float(lam)


def slope_path(rows, key='lam'):
    pts = sorted((d['L'], mp.mpf(d['lam'])) for d in rows if 'lam' in d)
    L0, l0 = pts[0]
    assert L0 == 0.0
    s = [(l - l0) / L for L, l in pts[1:] if L in (1e-4, 2e-4)]
    return float(2 * s[0] - s[1])


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('raw'); ap.add_argument('--mutate', default=''); a = ap.parse_args()
    mp.mp.dps = 30
    ok = True
    for name, lam0, fn in (('A (tangential 0.85287)', 0.8528736888, 'path_Asmall_N201.jsonl'), ('B (radial 0.72717)', 0.7271690448, 'path_Bsmall_N201.jsonl')):
        rows = [json.loads(x) for x in open(os.path.join(a.raw, fn))]
        sp, lam = slope_pert(3, 201, 31, lam0, a.mutate)
        sn = slope_path(rows)
        print(f'{name}: perturbation theory d lam/dL = {sp:.6f}; polished path (Richardson 2 s(1e-4) - s(2e-4)) = {sn:.6f}; difference {abs(sp - sn):.2e}')
        ok &= abs(sp - sn) < 1e-3
    q, v0 = lp.consts(3)
    print(f'for comparison the threshold curve lam_th(l) = q - 1 - v0 - (q + v0)(l - 1) has d lam_th/dL = -(q + v0) = {-(q + v0):.6f} at L = 0')
    print('SLOPES AGREE' if ok else ('SLOPES DISAGREE' + (' (control fired)' if a.mutate else '')))
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
