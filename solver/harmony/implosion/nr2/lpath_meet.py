"""What the paths of lpath.py meet: where the centre exponents k_v(lam(L)) and k_s(L) cross on path A, where path B crosses
k_v = 0 (lam = q - 1 - v0), how smooth the polished paths are there (fourth differences), and the crossing of path A with the
spurious eigenvalue curve near L = 0.31.
  lpath_meet.py RAWDIR
"""
import os, sys, json
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')
import numpy as np
import mpmath as mp
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import lpath as lp

raw = sys.argv[1]
mp.mp.dps = 30
q, v0 = lp.consts(3)
thr = q - 1 - v0


def load(fn):
    return {round(json.loads(l)['L'], 9): json.loads(l) for l in open(os.path.join(raw, fn))}


A = load('path_A_N201.jsonl'); B = load('path_B_N201.jsonl')


def eig_near(L, lam_guess, Np=201, js=31):
    Am, Bm, _ = lp.pencil(3, L, Np, js)
    w, _ = lp.eigpairs(Am, Bm)
    w = w[np.abs(w.imag) < 1e-8]
    return float(w[np.argmin(np.abs(w - lam_guess)), ].real)


def interp(rows, L, deg=4):
    Ls = sorted(rows); ks = sorted(Ls, key=lambda x: abs(x - L))[:deg + 1]
    return float(np.polyval(np.polyfit(ks, [float(mp.mpf(rows[k]['lam'])) for k in ks], deg), L))


def bisect(f, lo, hi, it=45):
    flo = f(lo)
    for _ in range(it):
        m = 0.5 * (lo + hi); fm = f(m)
        if (fm > 0) == (flo > 0):
            lo, flo = m, fm
        else:
            hi = m
    return 0.5 * (lo + hi)


# ---- A: k_v(lam_A(L)) = k_s(L)
gA = lambda L: lp.kv_of(eig_near(L, interp(A, L)), q, v0) - (lp.ell_of_L(L) - 1)
Ls = bisect(gA, 0.02, 0.03)
lam_s = eig_near(Ls, interp(A, Ls))
print(f'path A: k_v(lam_A(L)) = k_s(L) at L* = {Ls:.6f}  (l = {lp.ell_of_L(Ls):.6f}), lam_A = {lam_s:.9f}, k_s = k_v = {lp.ell_of_L(Ls) - 1:.6f}; '
      f'lam_A - (2q - 1) = {lam_s - (2 * q - 1):.6f}')
# ---- B: lam_B(L) = q - 1 - v0 (k_v = 0)
gB = lambda L: eig_near(L, interp(B, L)) - thr
Lb = bisect(gB, 1.24, 1.26)
print(f'path B: lam_B(L) = q - 1 - v0 = {thr:.9f} (k_v = 0) at L = {Lb:.6f}  (l = {lp.ell_of_L(Lb):.6f}); k_s there {lp.ell_of_L(Lb) - 1:.5f}, '
      f'k_v - k_s = {lp.kv_of(thr, q, v0) - (lp.ell_of_L(Lb) - 1):.5f} (> 0 on all of path B)')
# ---- smoothness: fourth differences of the polished path on a uniform grid
def d4(rows, Lrange, step):
    Ls = [round(Lrange[0] + step * i, 9) for i in range(int(round((Lrange[1] - Lrange[0]) / step)) + 1)]
    v = np.array([float(mp.mpf(rows[x]['lam'])) for x in Ls])
    d = np.diff(v, 4)
    return Ls[2:-2], d

for nm, rows, rng, step, Lc in (('A', A, (0.0, 0.2), 0.01, Ls), ('B', B, (1.0, 1.6), 0.02, Lb)):
    mids, d = d4(rows, rng, step)
    print(f'path {nm}: fourth differences of lam (step {step}) near the crossing L = {Lc:.4f}:')
    print('   ' + ' '.join(f'{m:.2f}:{x:+.2e}' for m, x in zip(mids, d)))
    print(f'   max |d4| = {np.abs(d).max():.2e}; the crossing is smooth if no value stands out from its neighbours')
# ---- the spurious curve crossing A near L = 0.31 (float, both resolutions)
print('\ncrossing of path A with the spurious eigenvalue curve near L = 0.31:')
for (Np, js, ref) in ((151, 23, (201, 31)), (201, 31, (151, 23))):
    Lscan = np.round(np.arange(0.300, 0.3251, 0.0025), 5)
    rows_ = []
    for L in Lscan:
        Am, Bm, _ = lp.pencil(3, L, Np, js); w, _ = lp.eigpairs(Am, Bm)
        Ar, Br, _ = lp.pencil(3, L, *ref); wr, _ = lp.eigpairs(Ar, Br)
        w = w[(np.abs(w.imag) < 1e-8) & (w.real > 0.76) & (w.real < 0.79)]
        dr = [np.min(np.abs(wr - z)) for z in w]
        rows_.append((L, [(float(z.real), float(d)) for z, d in zip(w, dr)]))
    print(f"  N' = {Np}:  " + '   '.join(f'{L:.4f}: ' + ' '.join(f'{z:.6f}{"" if d < 1e-6 else "*"}' for z, d in zs) for L, zs in rows_))
print('  (* = moves with the resolution: the spurious curve; the unstarred value is path A)')
