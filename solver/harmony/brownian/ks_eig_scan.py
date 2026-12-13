"""Eigenvalues of a Keller-Segel profile with ks_det.py, for the rows of an atD file of ks_arc.py: table (z, A re-solved at
xm = 2 from the row), check (a) lam = 1, real zeros of Delta in (-0.5, 4000), Sturm nodes at -0.2, 0, 0.99, 1.01 and Lam,
winding in (-0.2, Lam) and (0, Lam) and in the strip (-0.2, 0), Lam = max(3, 1.25 x the largest real zero).

    python3 ks_eig_scan.py ATD.jsonl OUTDIR D [D ...] [--prec=BITS] [--X=R] [--Y=12]

One line per D to OUTDIR/eig_runs.jsonl and OUTDIR/ks_eig_D.csv (profile, D, real zeros of Delta in (-0.5, 4), winding count
of Re lam > 0, ...). The windings count every zero in the rectangle, real or not (ks_det.py, notes there)."""
import sys, json, csv, os, time, math
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ks_det as K

args = [a for a in sys.argv[1:] if not a.startswith('--')]
opts = dict(a[2:].split('=', 1) for a in sys.argv[1:] if a.startswith('--') and '=' in a)
atd, outdir, Ds = args[0], args[1], args[2:]
Y = float(opts.get('Y', 12))          # the table is built at the row's second precision and its X (--prec=, --X= override)
rows = {}
for line in open(atd):
    r = json.loads(line)
    rows[r['D']] = r
os.makedirs(outdir, exist_ok=True)
for Dstr in Ds:
    r = rows[Dstr]
    prec, X = int(opts.get('prec', r['precs'][1])), opts.get('X', r['X'][1])
    t0 = time.time()
    # the profile's step error grows by about z^1.7 on its way out of the core (check (d) at D 9.95: 3.0e-8 between tables of
    # step tolerance 2^-62 and 2^-80), so the tolerance is 2^-(62 + 1.7 log2 z)
    steptol = int(opts.get('steptol', 62 + math.ceil(1.7*math.log2(float(r['z'])))))
    T = K.build(Dstr, '2', prec=prec, X=X, xm='2', N=26, steptol=steptol, zA=(r['z'], r['A_full']))
    tab = os.path.join(outdir, 'p2_D%s.json' % Dstr)
    json.dump(T, open(tab, 'w'))
    det = K.Det(T)
    ratio, d1, mx = K.circle_ratio(det)
    zs, _, _, _ = K.real_zeros(det, -0.5, 4000, 1500)
    top = max(zs)
    Lam = max(3.0, 1.25*top)
    lams = [-0.2, 0.0, 0.99, 1.01, Lam]
    nodes = {str(l): int(c) for l, c in zip(lams, det.nodes(np.array(lams)))}
    rec = dict(profile='2', D=Dstr, z=T['z'], A=T['A'], prec=prec, X=X, steptol=steptol, circle_ratio_a=ratio, real_zeros=[float(z) for z in zs],
               nodes=nodes, Lambda=Lam, build_secs=round(time.time() - t0, 1))
    print(json.dumps(rec), flush=True)
    J = os.path.join(outdir, 'eig_runs.jsonl')
    with open(J, 'a') as fh:
        fh.write(json.dumps(rec) + '\n')
    h0 = 0.4 if Lam < 50 else 2.0
    w = {}
    for (a, b, tag, fit) in ((-0.2, Lam, 'full', None), (0.0, Lam, 're_gt_0', None), (-0.2, 0.0, 'strip', (-0.2, Lam))):
        h = 0.2 if tag == 'strip' else h0
        w[tag] = K.wind(tab, a, b, Y, h0=h, tag='D%s_%s' % (Dstr, tag), jsonl=J, fit=fit)
    with open(os.path.join(outdir, 'ks_eig_D.csv'), 'a', newline='') as fh:
        cw = csv.writer(fh)
        cw.writerow(['2', Dstr, ' '.join('%.12g' % z for z in zs if z < 4), w['re_gt_0']['count'], w['full']['count'], w['strip']['count'],
                     '%.3g' % ratio, max(abs(w[k]['winding'] - w[k]['count']) for k in w)])
