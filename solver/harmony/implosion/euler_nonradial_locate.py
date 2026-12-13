# Locate every zero of E_l in re0 < Re < re1, 0 <= Im < im1 (upper half plane; real zeros included) for profile n:
# E on a grid (step h, Im nodes at -h/2, h/2, 3h/2, ... so the real axis is inside the first cell; the lower node row is the mirror),
# the winding of each cell from the phase steps around it, then a complex secant from each cell with winding != 0, then the same root
# at resolution 2 (K 80, xi_m 0.6), zero test, and the number of distinct roots against the sum of cell windings.
# usage: euler_nonradial_locate.py N ELL RE0 RE1 IM1 H OUT.jsonl
import sys, os, json, math, cmath, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import euler_nonradial_checks as C
from flint import arb, acb
import argparse
n, l = int(sys.argv[1]), int(sys.argv[2])
re0, re1, im1, h = [float(x) for x in sys.argv[3:7]]
out = open(sys.argv[7], 'a')
def emit(d):
    print(json.dumps(d), flush=True); out.write(json.dumps(d) + '\n'); out.flush()
cfgs = {1: dict(K=60, prec=240, xi_m='0.5', xi_c='0.2', delta='0.04', frac=0.2), 2: dict(K=80, prec=300, xi_m='0.6', xi_c='0.25', delta='0.03', frac=0.15)}
Rs = {}
for r in (1, 2):
    a = argparse.Namespace(S0_guess='auto', n=n, **cfgs[r])
    M, S, P = C.polars(a, '', [l]); Rs[r] = P[l]
R = Rs[1]
t0 = time.time()
nx = int(math.ceil((re1 - re0) / h)); ny = int(math.ceil(im1 / h)) + 1
def Pt(i, j):
    return (re0 + i * h, -h / 2 + j * h)
grid = {}
def gval(i, j):
    if (i, j) in grid: return grid[(i, j)]
    x, y = Pt(i, j)
    if y < 0:
        v = gval(i, 1).conjugate() if False else None
    ym = abs(y)
    e = R.E(acb(arb(repr(round(x, 10))), arb(repr(round(ym, 10)))))
    u = e / abs(e)
    v = complex(float(u.real.mid()), float(u.imag.mid()))
    if y < 0: v = v.conjugate()
    grid[(i, j)] = v
    return v
cells = []; maxstep = 0.0
for i in range(nx):
    for j in range(ny):
        pts = [gval(i, j), gval(i + 1, j), gval(i + 1, j + 1), gval(i, j + 1), gval(i, j)]
        steps = [cmath.phase(pts[k + 1] / pts[k]) for k in range(4)]
        maxstep = max(maxstep, max(abs(s) for s in steps))
        w = sum(steps) / (2 * math.pi)
        if abs(w) > 0.5:
            cells.append((i, j, round(w)))
emit({'n': n, 'l': l, 'what': 'grid', 'h': h, 'box': [re0, re1, im1], 'max_phase_step': round(maxstep, 3), 'sum_cell_winding': sum(c[2] for c in cells),
      'cells': [(round(re0 + i * h, 4), round(-h / 2 + j * h, 4), w) for i, j, w in cells], 'seconds': round(time.time() - t0, 1)})
def secant(E, z0, tol='1e-24'):
    z1 = z0 + acb('0.002', '0.002'); f0 = E(z0); f1 = E(z1)
    for it in range(80):
        z2 = (z1 - f1 * (z1 - z0) / (f1 - f0)).mid()
        z0, f0 = z1, f1; z1 = z2; f1 = E(z1)
        if abs(z1 - z0) < arb(tol): break
    return z1, abs(z1 - z0)
roots = []
class Defl:
    """E divided by the factors (lam - z) of roots already found in this cell (deflation), so a second zero in the same cell is reachable"""
    def __init__(self, Rr, zs): self.Rr = Rr; self.zs = zs
    def E(self, lam):
        e = self.Rr.E(lam)
        for z in self.zs: e = e / (lam - z)
        return e
for i, j, w in cells:
    found = []
    offs = [acb('0', '0'), acb(arb(repr(h * 0.3)), arb(repr(h * 0.3))), acb(arb(repr(-h * 0.3)), arb(repr(h * 0.3))), acb(arb(repr(h * 0.3)), arb(repr(-h * 0.3)))]
    for k in range(abs(w) + 2):
        if len(found) >= abs(w): break
        g = acb(arb(repr(re0 + (i + 0.5) * h)), arb(repr(-h / 2 + (j + 0.5) * h))) + offs[k % 4]
        D1 = Defl(Rs[1], [f for f, _ in found])
        z, st = secant(D1.E, g)
        if any(abs(z - f).mid() < arb('1e-10') for f, _ in found):
            continue
        # a root not inside the (slightly enlarged) cell is not credited to this cell, but is kept (it is checked against the summary below)
        z2, st2 = secant(Defl(Rs[2], [f for f, _ in found]).E, z)
        e0 = abs(Rs[1].E(z)); e1 = max(abs(Rs[1].E(z + acb('0.05'))), abs(Rs[1].E(z - acb('0.05'))))
        zt = (e0 / e1).mid()
        d = abs(z - z2).mid()
        found.append((z, st))
        emit({'n': n, 'l': l, 'what': 'root', 'cell': (round(re0 + i * h, 4), round(-h / 2 + j * h, 4)), 'winding': w, 're': z.real.str(20, radius=False), 'im': z.imag.str(20, radius=False),
              'res1_vs_res2': d.str(3, radius=False), 'zero_test': zt.str(3, radius=False), 'step_last': st.str(3, radius=False)})
        roots.append((z, d, zt, w))
# distinct roots (the secant from two cells may land on one zero) inside the box
distinct = []
for z, d, zt, w in roots:
    if not any(abs(z - y).mid() < arb('1e-12') for y, _, _, _ in distinct):
        distinct.append((z, d, zt, w))
inbox = [(z, d, zt) for z, d, zt, w in distinct if float(z.real.mid()) > re0 and float(z.real.mid()) < re1 and float(z.imag.mid()) > -1e-9 and float(z.imag.mid()) < im1]
nz = 0
for z, d, zt in inbox:
    nz += 1 if abs(float(z.imag.mid())) < 1e-15 else 2          # a complex zero counts with its conjugate
emit({'n': n, 'l': l, 'what': 'summary', 'distinct_roots_in_upper_half_incl_real': len(inbox), 'zeros_counting_conjugates': nz,
      'all_zero_tests_below_1e-12': all(zt < arb('1e-12') for _, _, zt in inbox), 'all_res_agree_1e-12': all(d < arb('1e-12') for _, d, _ in inbox), 'seconds': round(time.time() - t0, 1)})
