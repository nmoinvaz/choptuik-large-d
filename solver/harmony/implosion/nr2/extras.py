"""Extra diagnostics: (1) eigenvalues with 1 < |Im| < 50 that are consistent across the float runs (the
filter does find high-|Im| eigenvalues; none has Re > 0); (2) vorticity content of eigenvectors: the polar system has the
constraint-violating part W = xi G' + G - F (zero for irrotational flow); (3) full vs irrotational-formulation values."""
import sys, os, json
import numpy as np, scipy.linalg as sla
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import colloc as C, converge as cv
RAW_ROOT = os.environ.get('NR2_RAW', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..', '..', '..', 'choptuik-large-d-raw', 'AC75d-sprite3'))  # raw folder of the runs
RAW = os.path.join(RAW_ROOT, 'main')
print('(1) consistent eigenvalues with 1 < |Im| < 50 (any Re), float runs, tol 1e-5; largest Re per l')
for n in (3, 5):
    runs = cv.load(os.path.join(RAW, f'sweep_n{n}_full.jsonl'))
    for ell in range(1, 11):
        rs = [r for r in runs[(n, ell)] if r['js'] > 0]
        ref = [r for r in rs if (r['Np'], r['js']) == (201, 31)][0]
        zr = np.array([complex(*x) for x in ref['lam']]); zr = zr[(abs(zr.imag) > 1) & (abs(zr.imag) < 50) & (zr.real > -60)]
        good = [z for z in zr if max(np.min(np.abs(np.array([complex(*x) for x in r['lam']]) - z)) for r in rs) < 1e-5]
        if good:
            g = max(good, key=lambda z: z.real)
            print(f'  n {n} l {ell}: {len(good)} consistent with 1<|Im|<50 and Re > -60; largest Re {g.real:+.6f} at Im {g.imag:+.4f}; Im range {min(abs(z.imag) for z in good):.2f}..{max(abs(z.imag) for z in good):.2f}')
        else:
            print(f'  n {n} l {ell}: none with Re > -60')
print('(2) vorticity content W = xi G\' + G - F of float eigenvectors (N\'=201, js=31), relative to max(|F|,|G|)')
for n, ell, z0 in ((5, 5, 0.2338239 + 0.1318691j), (5, 1, 0.8952570), (5, 1, 0.3882), (3, 1, 0.2490), (3, 1, 0.7188231), (3, 2, 0.6807989 + 0.1191924j)):
    A, B, xi, xmax = C.build(n, ell, 201, 31)
    sc = 1 / np.abs(A).max(axis=1)
    w, V = sla.eig(A * sc[:, None], B * sc[:, None])
    i = int(np.argmin(np.abs(w - z0))); v = V[:, i]
    npos = len(xi); F, G, H = v[:npos], v[npos:2 * npos], v[2 * npos:]
    D, _ = C.cheb_full(201); mir = 201 - np.arange(npos)
    Df = (D[:npos, :npos] + D[:npos, mir]) / xmax
    W = xi * (Df @ G + (ell - 1) / xi * G) + G - F
    print(f'  n {n} l {ell} lam {w[i].real:+.6f}{w[i].imag:+.6f}j: max|W| / max(|F|,|G|) = {np.abs(W).max() / max(np.abs(F).max(), np.abs(G).max()):.2e}')
print('(3) full vs irrotational formulation, same runs (201,31): largest |difference| of the Re>0 eigenvalues')
for n in (3, 5):
    for ell in range(1, 7):
        wf = C.eigenvalues(n, ell, 201, 31); wi = C.eigenvalues(n, ell, 201, 31, form='irr')
        wi = wi[np.abs(wi) < 400]
        zs = wf[(wf.real > 0.05) & (abs(wf.imag) < 1)]
        zs = [z for z in zs if np.min(np.abs(wi - z)) < 1e-3]
        d = max(np.min(np.abs(wi - z)) for z in zs) if zs else float('nan')
        print(f'  n {n} l {ell}: {len(zs)} eigenvalues matched, max |full - irr| = {d:.1e}')
