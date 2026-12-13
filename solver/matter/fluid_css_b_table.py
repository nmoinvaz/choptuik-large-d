"""Table of a continued branch with the two sonic slopes: joins fluid_css_ec_cont.py records with the eigenvalues of the sonic Jacobian
(fluid_css_ec_gap.py output) and estimates where the slopes meet.
    python3 fluid_css_b_table.py OUT.csv YSWITCH LEG:RECORDS.jsonl:GAP.csv [LEG:RECORDS.jsonl:GAP.csv ...]
LEG is a label; YSWITCH the y past which the continuation used the other slope root (1).  gap_signed = lam1 - lam0 on root 0 and the
negative of it on root 1, so it passes through zero where the slopes cross (the labels swap there).  The crossing is the root of a
straight line and of a parabola through the signed gaps of the records on each side within 0.0012 in k (spread = difference)."""
import sys
import csv
import json
import numpy as np

out, ysw = sys.argv[1], float(sys.argv[2])
rows = []
for spec in sys.argv[3:]:
    leg, rec, gap = spec.split(':')
    R = [json.loads(l) for l in open(rec)]
    G = list(csv.DictReader(open(gap)))
    assert len(R) == len(G), (len(R), len(G))
    for i, (r, g) in enumerate(zip(R, G)):
        y = float(g['y'])
        which = 1 if (leg != 'leg1' and y > ysw) else 0
        gs = float(g['gap']) * (-1 if which else 1)
        rows.append(dict(leg=leg, i=i, k=float(g['k']), y=y, R0=float(r['R0']), which=which, lam0=float(g['lam0']), lam1=float(g['lam1']),
                         lam1_im=float(g['lam1_im']), gap_signed=gs, t_k=r['t'][0], t_y=r['t'][1], t_lnR0=r['t'][2]))
with open(out, 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)
leg2 = [r for r in rows if r['leg'] != 'leg1']
near = [r for r in leg2 if abs(r['k'] - 0.1061) < 0.0012 and abs(r['y'] - ysw) < 0.01]
if len(near) >= 4:
    k = np.array([r['k'] for r in near])
    g = np.array([r['gap_signed'] for r in near])
    est = []
    for deg in (1, 2):
        c = np.polyfit(k, g, deg)
        rt = [x.real for x in np.roots(c) if abs(x.imag) < 1e-12 and abs(x.real - 0.1061) < 0.002]
        est.append(rt[0] if rt else float('nan'))
        print('signed gap fit of degree %d through %d records (k %.5f to %.5f): crossing at k = %.6f' % (deg, len(near), k.min(), k.max(), est[-1]))
    print('slopes cross at k* = %.5f (spread between the fits %.1e)' % (est[1], abs(est[0] - est[1])))
