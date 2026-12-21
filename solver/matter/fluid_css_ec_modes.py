"""Modes along the EC branch: determinant zeros (R1, R2), contour counts S and Z, collocation kappa, sonic eigenvalues.
usage: ec_modes.py OUT.csv SOL.json ..."""
import os, sys, json, csv, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import fluid_css_modes as fm
import fluid_css_det as fd
from fluid_css_core import use_precision
use_precision()
import fluid_css_count as cnt
import fluid_css_core as fc
import mpmath as mp
from scipy.optimize import brentq

out = sys.argv[1]
for sf in sys.argv[2:]:
    sol = json.load(open(sf))
    rec = dict(k=float(sol['k'][:12]), file=os.path.basename(sf))
    bg, s, r = fm.build(sf)
    rec['d_defect'] = float(r['d'].mid())
    rec['y_s'] = float(sol['ys_z'])
    rec['R0'] = float(sol['R0'])
    rec['x_s'] = bg.xs
    p = bg.p
    us = fc.sonic_point(fc.arb(sol['zs']).mid(), p)
    J, gD = fc.jac_sonic(us, p)
    Jm = mp.matrix(4, 4)
    for i in range(4):
        for j in range(4):
            Jm[i, j] = fc.to_mp(J[i][j])
    E = mp.eig(Jm, left=False, right=False)
    ev = sorted([complex(e) for e in E if abs(e) > 1e-12], key=lambda z: (z.real, z.imag))
    rec.update(w_s=float(us[0].mid()), V_s=float(us[1].mid()), q_s=float(us[3].mid()), lam0=ev[0].real, lam1=ev[1].real, gap2=((ev[1] - ev[0]) ** 2).real,
               sonic_type='node' if abs(ev[0].imag) < 1e-12 and ev[0].real * ev[1].real > 0 else ('focus' if abs(ev[0].imag) > 1e-12 else 'saddle'))
    # collocation
    for N in (100, 160):
        res = fm.report(bg, N, 'lin', bg.k, kmax=60.0, nshow=2000)
        good = [(z.real, c) for z, c in res if abs(z.imag) < 1e-8 and z.real > 0.5 and c < 1e-5]
        gauge = min(good, key=lambda t: abs(t[0] - 1))
        grow = sorted([t for t in good if t[0] > 1.05], key=lambda t: -t[0])
        rec['gauge_N%d' % N] = gauge[0]
        rec['kappa_N%d' % N] = grow[0][0] if grow else float('nan')
        rec['n_growing_N%d' % N] = len(grow)
        rec['n_pos_spurious_N%d' % N] = sum(1 for z, c in res if z.real > 0.3 and c >= 1e-5)
        rec['n_complex_growing_N%d' % N] = sum(1 for z, c in res if abs(z.imag) >= 1e-8 and z.real > 0.3 and c < 1e-5)
    # determinant
    for res_ in ('R1', 'R2'):
        m, _ = fd.build_model(sf, res_, None, 18.0)
        poles = m.poles(400)
        box = cnt.Box(m, 0.02, 14.0, 7.0, poles)
        n = 300
        ks = np.linspace(0.02, 14.0, n)
        u, l, _, _ = box.tilde(ks.astype(complex))
        sg = u.real
        grid = [(ks[i], ks[i + 1]) for i in range(n - 1) if sg[i] * sg[i + 1] < 0]
        zs = []
        for (a, b) in grid:
            m2, _ = fd.build_model(sf, res_, None, 1.4 * b + 3.0, bg=m.bg)
            bx = cnt.Box(m2, a - 1, b + 1, 1.0, poles)
            lref = max(bx.tilde(np.array([a, b], dtype=complex))[1])
            g = lambda x: float(bx.tilde(np.array([x + 0j]))[0][0].real * np.exp(bx.tilde(np.array([x + 0j]))[1][0] - lref))
            zs.append(brentq(g, a, b, xtol=1e-14, rtol=1e-14))
        rc = cnt.count_box(box)
        zb = cnt.Box(m, -0.3, 0.02, 7.0, poles)
        rz = cnt.count_box(zb)
        rec['zeros_%s' % res_] = ';'.join('%.10f' % z for z in zs)
        rec['count_S_%s' % res_] = rc['count']
        rec['count_Z_%s' % res_] = rz['count']
        rec['maxstep_%s' % res_] = round(rc['maxstep'], 3)
    zl = [float(t) for t in rec['zeros_R1'].split(';') if t]
    zl2 = [float(t) for t in rec['zeros_R2'].split(';') if t]
    gz = [z for z in zl if abs(z - 1) < 0.2]
    rec['kappa_det_R1'] = max(zl) if zl else float('nan')
    rec['kappa_det_R2'] = max(zl2) if zl2 else float('nan')
    rec['gauge_det_R1'] = gz[0] if gz else float('nan')
    rec['inv_kappa'] = 1.0 / rec['kappa_det_R1']
    new = not os.path.exists(out)
    with open(out, 'a', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rec.keys()))
        if new:
            w.writeheader()
        w.writerow(rec)
    print(json.dumps({k: (round(v, 10) if isinstance(v, float) else v) for k, v in rec.items()}), flush=True)
