# Follow a complex zero of E_l(lam) from l0 to l1 (secant from the linear/quadratic extrapolation of the previous roots).
# usage: euler_nonradial_pair.py --n 3 --res 1 --l0 2 --re0 0.6807988612912122 --im0 0.1191924154258369 --l1 64 --out pair_res1.csv
#   or   euler_nonradial_pair.py --n 3 --res 2 --from_csv pair_res1.csv --l0 2 --l1 20 --out pair_res2.csv   (re-find each root at the other resolution)
import sys, os, json, time, argparse, csv
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import euler_nonradial_checks as C
from flint import arb, acb
ap = argparse.ArgumentParser()
ap.add_argument('--n', type=int, default=3); ap.add_argument('--res', type=int, default=1)
ap.add_argument('--l0', type=int, required=True); ap.add_argument('--l1', type=int, required=True)
ap.add_argument('--re0'); ap.add_argument('--im0'); ap.add_argument('--from_csv'); ap.add_argument('--out', required=True)
ap.add_argument('--step', type=int, default=1)
ap.add_argument('--seed2', default='', help='re,im of the root at l0-1: extrapolate from the start')
a = ap.parse_args()
cfg = {1: dict(K=60, prec=240, xi_m='0.5', xi_c='0.2', delta='0.04', frac=0.2),
       2: dict(K=80, prec=300, xi_m='0.6', xi_c='0.25', delta='0.03', frac=0.15)}[a.res]
ns = argparse.Namespace(S0_guess='auto', n=a.n, **cfg)
M, S = C.make(ns, '')
tol = arb('1e-24')


def secant(E, z0, off=acb('0.003', '0.003')):
    z1 = z0 + off; f0 = E(z0); f1 = E(z1)
    for it in range(80):
        z2 = (z1 - f1 * (z1 - z0) / (f1 - f0)).mid()
        z0, f0 = z1, f1; z1 = z2; f1 = E(z1)
        if abs(z1 - z0) < tol:
            break
    return z1, abs(z1 - z0), it


given = {}
if a.from_csv:
    for r in csv.DictReader(open(a.from_csv)):
        given[int(r['l'])] = acb(arb(r['re']), arb(r['im']))
hist = []
first = True
if a.seed2:
    sre, sim = a.seed2.split(','); hist.append((a.l0 - 1, acb(arb(sre), arb(sim))))
newfile = not os.path.exists(a.out)
fh = open(a.out, 'a'); 
if newfile:
    fh.write('n,res,l,re,im,last_step,iters,zero_test,seconds,start_re,start_im\n'); fh.flush()
for l in range(a.l0, a.l1 + 1, a.step):
    t0 = time.time()
    if a.from_csv:
        if l not in given:
            continue
        g = given[l]
    elif first:
        g = acb(arb(a.re0), arb(a.im0)); first = False
    elif len(hist) == 1:
        g = hist[-1][1]
    elif len(hist) == 2:
        g = 2 * hist[-1][1] - hist[-2][1]
    else:
        g = 3 * hist[-1][1] - 3 * hist[-2][1] + hist[-3][1]       # quadratic extrapolation
    R = C.NE.Polar(S, l, '')
    z, ls, it = secant(R.E, g)
    zt = C.zero_test(R, z.real) if False else None
    # zero test along the real direction of a complex zero: |E(z)| over max |E(z +- 0.05)|
    h = acb('0.05')
    e0 = abs(R.E(z)); e1 = max(abs(R.E(z + h)), abs(R.E(z - h)))
    zt = (e0 / e1).mid()
    fh.write('%d,%d,%d,%s,%s,%s,%d,%s,%.1f,%s,%s\n' % (a.n, a.res, l, z.real.str(22, radius=False), z.imag.str(22, radius=False), ls.str(3, radius=False),
             it, zt.str(3, radius=False), time.time() - t0, g.real.str(8, radius=False), g.imag.str(8, radius=False)))
    fh.flush()
    hist.append((l, z.mid()))
