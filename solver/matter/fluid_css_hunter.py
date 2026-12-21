"""Relativistic Hunter-type solutions (regular at the centre, analytic through the sonic point) of the self-similar
fluid p = k rho near a Newtonian sonic parameter y0 = z_s / sqrt(k).

    python3 fluid_css_hunter.py OUTDIR WHICH Y0 HALFWIDTH STEP K1 K2 ...

For each k: coarse scan of the defect d on y = z_s / sqrt(k) in [Y0 - HALFWIDTH, Y0 + HALFWIDTH] (a sign change of d between
two points that reach the centre brackets a solution), then fluid_css_solve.refine; writes OUTDIR/k<k>.json.
Newtonian values (larson_penston, gamma = 1): Hunter A y_s = 0.73907275734887182806408141878, R0_N = 865.2439100132279;
Hunter B y_s = 1.10244220100349576873024481, R0_N = 37908.94846296039.
"""
import sys
import json
import time
import os
from fluid_css_core import *
use_precision()
import fluid_css_core as fc
from fluid_css_solve import make_par, refine, solution_data


def run(outdir, which, y0, hw, step, ks, za_rel=0.01, digits=24, cn=26, nsonic=28, nstep=28):
    os.makedirs(outdir, exist_ok=True)
    for ks_ in ks:
        p = make_par(ks_)
        sk = float(p.sk.mid())
        za = za_rel * y0 * sk
        fc.CN[0] = cn
        fc.TOL[0] = 24.0
        t0 = time.time()
        ys = [y0 - hw + step * i for i in range(int(round(2 * hw / step)) + 1)]
        rows = []
        for y in ys:
            zs = y * sk
            try:
                r = trajectory_defect(zs, which, za, p, nsonic=nsonic, nstep=nstep)
                d = float(r['d'].mid()) if r['status'] == 'reach' else None
                rows.append((y, r['status'], d))
            except Exception as e:
                rows.append((y, 'err', None))
        br = None
        for (ya, sa, da), (yb, sb, db) in zip(rows, rows[1:]):
            if da is not None and db is not None and da * db < 0:
                br = (ya, yb)
                break
        print('k=%s scan: %s' % (ks_, ' '.join('%.4f:%s' % (y, ('%+.1e' % d) if d is not None else s) for y, s, d in rows)),
              flush=True)
        if br is None:
            print('k=%s: no sign change' % ks_, flush=True)
            continue
        fc.TOL[0] = 31.0
        r, x = refine(p, which, br[0] * sk, br[1] * sk, za, digits=digits, nsonic=nsonic, nstep=nstep, log=lambda s: None)
        data = solution_data(r, p, x)
        data.update(which=which, za=za, digits=digits, steps=r['steps'], time=time.time() - t0, prec=ctx.prec, tol=fc.TOL[0],
                    cn=cn, bracket=br)
        json.dump(data, open(os.path.join(outdir, 'k%s.json' % ks_.replace('/', '_')), 'w'), indent=1)
        print('k=%s  y_z = %s  R0 = %s  x_s/sqrt(k) = %s  (%.0f s)' % (ks_, data['ys_z'][:22], data['R0'][:16], data['ys_x'][:16], data['time']),
              flush=True)


if __name__ == '__main__':
    outdir, which, y0, hw, step = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5])
    run(outdir, which, y0, hw, step, sys.argv[6:], za_rel=float(os.environ.get('ZA_REL', 0.01)), cn=int(os.environ.get('CN', 26)))
