"""Solutions of the EC branch at given k: Newton in (y, ln R0) at fixed k from the continuation records, then a JSON that
fluid_css_modes.build reads.  usage: fluid_css_ec_fixk.py OUTDIR K1 K2 ...   (continuation records: $FCS_EC_DIR/{pilot075,branch_B,branch_C,branch_D,branch_E}.jsonl, default $FCS_RAW/AC78b-sprite2/ec, FCS_RAW the raw-data clone beside this checkout)"""
import os, sys, json, math, glob, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import fluid_css_ec_cont as ec
from fluid_css_core import use_precision
use_precision()
from flint import arb
import fluid_css_core as fc

recs = []
RAW = os.environ.get('FCS_RAW', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..', 'choptuik-large-d-raw'))
EC_DIR = os.environ.get('FCS_EC_DIR', os.path.join(RAW, 'AC78b-sprite2', 'ec'))
for f in os.environ.get('FCS_EC_FILES', 'pilot075,branch_B,branch_C,branch_D,branch_E,branch_F,branch_G,branch_H').split(','):   # record files (no .jsonl)
    p = os.path.join(EC_DIR, '%s.jsonl' % f)
    if os.path.exists(p):
        for l in open(p):
            d = json.loads(l)
            recs.append((float(arb(d['k']).mid()), float(arb(d['y']).mid()), float(arb(d['lnR0']).mid()), d))
recs.sort(key=lambda t: t[0])
ks = np.array([r[0] for r in recs])
outdir = sys.argv[1]
os.makedirs(outdir, exist_ok=True)
os.environ.setdefault('ECH', '1e-10')
for kstr in sys.argv[2:]:
    kt = float(kstr)
    # nearest 3 records for a quadratic predictor
    idx = np.argsort(np.abs(ks - kt))[:3]
    idx = sorted(idx)
    yy = np.polyfit(ks[idx], [recs[i][1] for i in idx], 2)
    ll = np.polyfit(ks[idx], [recs[i][2] for i in idx], 2)
    y0, l0 = np.polyval(yy, kt), np.polyval(ll, kt)
    u = [arb(kstr), arb(repr(float(y0))), arb(repr(float(l0)))]
    ucon = ([1.0, 0.0, 0.0], u)
    log = lambda s: print(s, flush=True)
    un, f0, info, ok = ec.solve_newton(u, 0.5, ucon, log, tol=1e-18, maxit=30)
    if not ok:
        print('FAILED', kstr); continue
    p = ec.make_p(arb(kstr))
    sk = p.sk
    zs = (un[1] * sk).mid()
    R0 = un[2].exp()
    d = dict(k=kstr if '.' in kstr else str(kstr), zs=zs.str(30, radius=False), ys_z=un[1].str(25, radius=False), R0=R0.str(25, radius=False),
             lnR0=un[2].str(25, radius=False), which=(int(os.environ['ECROOT']) if os.environ.get('ECROOT') else 1 if ((os.environ.get('ECSWITCH') and float(kstr) > float(os.environ['ECSWITCH'])) or (os.environ.get('ECSWITCHY') and float(un[1].mid()) > float(os.environ['ECSWITCHY']))) else 0), za=float(os.environ.get('ECZA', '0.05')), cn=26, F=f0, lam=info['lam'])
    # k as a string with full digits for fm.build
    d['k'] = arb(kstr).str(20, radius=False)
    json.dump(d, open(os.path.join(outdir, 'ec_k%s.json' % kstr), 'w'), indent=1)
    # a solved point becomes a record for the next k (branch_H.jsonl, same fields as the continuation's)
    with open(os.path.join(EC_DIR, 'branch_H.jsonl'), 'a') as fh:
        fh.write(json.dumps(dict(k=d['k'], y=d['ys_z'], lnR0=d['lnR0'], R0=float(R0.mid()), source='fixk')) + '\n')
    print('SOLVED k=%s y=%s R0=%s' % (kstr, d['ys_z'][:16], d['R0'][:12]), flush=True)
