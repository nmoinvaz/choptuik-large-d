# counts/*.json + .exit  ->  counts.csv; the zeros column is filled from the located zeros (pair_res1.csv for r3, locate/*.jsonl for r5, step 2's l = 1 roots)
# and compared with the count (zeros_match).
# usage: euler_nonradial_counts_csv.py DIR (DIR holds counts/, locate/, logs/ and the pair CSVs)
import json, glob, os, csv, sys
OUT = sys.argv[1].rstrip('/')
R = {3: '1.0794043933145569197958924', 5: '1.1169976688685912479609151'}
known = {3: {}, 5: {}}          # n -> l -> list of complex (upper half plane incl. real axis)
known[3][1] = [complex(0.7188230980035892, 0), complex(0.9264368444242406, 0)]
for r in csv.DictReader(open(OUT + '/pair_res1.csv')):
    known[3].setdefault(int(r['l']), []).append(complex(float(r['re']), float(r['im'])))
for f in sorted(glob.glob(OUT + '/locate/*.jsonl')):
    seen = {}
    for line in open(f):
        d = json.loads(line)
        if d.get('what') == 'root' and float(d['zero_test']) < 1e-12 and float(d['res1_vs_res2']) < 1e-12:
            z = complex(float(d['re']), float(d['im']))
            if abs(z.imag) < 1e-15: z = complex(z.real, 0)
            L = known[d['n']].setdefault(d['l'], [])
            if not any(abs(z - y) < 1e-9 for y in L):
                L.append(z)
for f5 in ('pair_n5_A_res1.csv', 'pair_n5_B_res1.csv'):
    for r in csv.DictReader(open(OUT + '/' + f5)):
        z = complex(float(r['re']), float(r['im'])); L = known[5].setdefault(int(r['l']), [])
        if not any(abs(z - y) < 1e-9 for y in L): L.append(z)
def inside(z, re0, re1, im0, im1):
    c = 0
    for w in ([z] if z.imag == 0 else [z, z.conjugate()]):
        if re0 < w.real < re1 and im0 < w.imag < im1: c += 1
    return c
rows = []
for jf in sorted(glob.glob(OUT + '/counts/*.json')):
    name = os.path.basename(jf)[:-5]
    if not os.path.getsize(jf): continue
    d = json.loads(open(jf).read().strip().splitlines()[-1])
    ex = open(jf[:-5] + '.exit').read().strip() if os.path.exists(jf[:-5] + '.exit') else ''
    n, l = d['n'], d['ell']
    re0, re1, im = float(d['re0']), float(d['re1']), float(d['im'])
    im0 = float(d['im0']) if d.get('im0') not in (None, '') else -im
    zs = known.get(n, {}).get(l, [])
    inn = [(z, inside(z, re0, re1, im0, im)) for z in zs]
    inn = [(z, c) for z, c in inn if c]
    # planted factors (lam - lam_p) are literal zeros of the planted function: no conjugate is added (the winding code mirrors a real-coefficient function)
    plant = d.get('plant') or ''
    if plant:
        for p in plant.split(';'):
            z = complex(*[float(x) for x in p.split(',')])
            if re0 < z.real < re1 and im0 < z.imag < im: inn.append((z, 1))
    nz = sum(c for _, c in inn)
    zlist = ' ; '.join('%.12g%+.12gi' % (z.real, z.imag) + (' (+conj)' if c == 2 else '') for z, c in inn)
    res = 1 if d['K'] == 60 else 2
    rows.append(dict(run=name, profile='r%d' % n, r=R[n], sector='polar', l=l, contour='[%g,%g]x[%g,%g]' % (re0, re1, im0, im), resolution=res, K=d['K'], xi_m=d['xi_m'],
                     h=d['h'], count=d['count'], zeros=zlist, located_zeros_in_box=nz, zeros_match_count=(nz == d['count']) if (l in known.get(n, {}) or plant) else 'no zeros located (none to match)' if d['count'] == 0 else 'unlocated',
                     planted=plant, ok=d['ok'], max_phase_step=round(d['max_phase_step'], 4), evals=d['evals'], seconds=d['seconds'], exit=ex, winding=d['winding']))

# axial sector: closed form lam = q - 1 - v0 - (l + 2k)(q + v0), v0 = (q - 1)/(3 alpha), alpha = 1/5 (euler_nonradial_checks.py vorticity --n N, logs/D2_vorticity_n*.log, exit 0)
from mpmath import mp, mpf
mp.dps = 25
ax = []
for n in (3, 5):
    q = 1 / mpf(R[n]); al = mpf(1) / 5; v0 = (q - 1) / (3 * al); m1 = q + v0
    ex = open(OUT + '/logs/D2_vorticity_n%d.exit' % n).read().strip() if os.path.exists(OUT + '/logs/D2_vorticity_n%d.exit' % n) else ''
    for l in range(1, 17):
        lam0 = q - 1 - v0 - l * m1
        ax.append(dict(run='D2_vorticity_n%d' % n, profile='r%d' % n, r=R[n], sector='axial', l=l, contour='Re lam > 0 (closed form, all l)', resolution='-', K='-', xi_m='-', h='-', count=0,
                       zeros='none: smooth axial eigenvalues lam = q-1-v0-(l+2k)(q+v0), k = 0, 1, ...; largest for this l = %s' % mp.nstr(lam0, 8), located_zeros_in_box=0, zeros_match_count=True, planted='', ok=True,
                       max_phase_step='-', evals='-', seconds='-', exit=ex, winding='-'))

rows = rows + ax
cols = list(rows[0].keys()) if rows else []
with open(OUT + '/counts.csv', 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=cols); w.writeheader()
    for r in sorted(rows, key=lambda r: (r['profile'], r['sector'], r['l'], r['contour'], r['resolution'], r['run'])): w.writerow(r)
print(len(rows), 'rows')
