"""Scan the defect d(y) of the sonic-analytic trajectory (y = z_s/sqrt k) at one k on both slope roots; jsonl out.
usage: scan_k.py K OUT.jsonl YLO YHI STEP [WHICH ...]"""
import os, sys, json, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fluid_css_core as fc
fc.use_precision()
from fluid_css_solve import make_par
from flint import arb
import mpmath as mp

ks, out, ylo, yhi, step = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5])
whichs = [int(a) for a in sys.argv[6:]] or [0]
p = make_par(ks)
sk = float(p.sk.mid())
fc.CN[0] = 18
fc.TOL[0] = 24.0
n = int(round((yhi - ylo) / step)) + 1
with open(out, 'a') as f:
    for i in range(n):
        y = ylo + i * step
        for which in whichs:
            zs = y * sk
            t0 = time.time()
            rec = dict(k=ks, y=y, which=which)
            try:
                us = fc.sonic_point(zs, p)
                J, gD = fc.jac_sonic(us, p)
                Jm = mp.matrix(4, 4)
                for a in range(4):
                    for b in range(4):
                        Jm[a, b] = fc.to_mp(J[a][b])
                E = mp.eig(Jm, left=False, right=False)
                rec['eigJ'] = sorted([[float(mp.re(e)), float(mp.im(e))] for e in E if abs(e) > 1e-12])
                r = fc.trajectory_defect(zs, which, 0.05, p)
                rec['status'] = r['status']
                rec['lam'] = float(r['lam'])
                rec['steps'] = r['steps']
                if r['status'] == 'reach':
                    rec['d'] = float(r['d'].mid())
                    rec['R0'] = float(r['R0'].mid())
                    rec['xa'] = float(r['xa'].mid())
                else:
                    rec['dl'] = float(r['dl'].mid())
            except Exception as e:
                rec['status'] = 'err'
                rec['err'] = str(e)[:80]
            rec['t'] = time.time() - t0
            f.write(json.dumps(rec) + '\n'); f.flush()
