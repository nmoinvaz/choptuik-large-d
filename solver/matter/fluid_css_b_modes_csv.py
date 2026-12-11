"""Hunter B along its continued branch: growing-mode counts and real zeros of W, one row per (leg, k).

usage: fluid_css_b_modes_csv.py DIR OUT.csv
DIR is the raw folder of the branch run (counts/partsY/*.csv from fluid_css_counts_run.py --only=Y,
realzeros/*.csv from fluid_css_b_realzeros.py). growing counts the zeros with Re kappa > 0 of the
count (the time translation included). Exits 1 if the two resolutions of a count differ or if
a count is not the number of zeros it lists."""
import csv
import glob
import os
import sys

src, out = sys.argv[1], sys.argv[2]
rows = {}
bad = 0
for f in sorted(glob.glob(os.path.join(src, 'counts', 'partsY', '*.csv'))):
    for r in csv.DictReader(open(f)):
        key = (r['solution'][1:], r['k'])
        e = rows.setdefault(key, {})
        e['count_' + r['res']] = r['count']
        e['zeros_' + r['res']] = r['zeros']
for f in sorted(glob.glob(os.path.join(src, 'realzeros', '*.csv'))):
    for r in csv.DictReader(open(f)):
        e = rows.setdefault((r['label'], r['k']), {})
        e['real_zeros'] = r['zeros']
        e['poles'] = r['poles']
order = {'leg1': 0, 'leg2': 1, 'leg2b': 2, 'leg3': 3}
with open(out, 'w', newline='') as fh:
    w = csv.writer(fh)
    w.writerow(['leg', 'k', 'count_R1', 'count_R2', 'zeros_R1', 'real_zeros_scan', 'poles_scan', 'growing'])
    for (leg, k), e in sorted(rows.items(), key=lambda t: (order.get(t[0][0], 9), -float(t[0][1]) if t[0][0] in ('leg2', 'leg2b') else float(t[0][1]))):
        zs = e.get('zeros_R1') or e.get('real_zeros', '')
        # the scan alone covers -0.3 < kappa < 3 and misses the large mode, so it gives no count
        grow = sum(1 for z in e['zeros_R1'].split(';') if z and float(z) > 0) if e.get('zeros_R1') else ''
        c1, c2 = e.get('count_R1', ''), e.get('count_R2', '')
        if c1 and c2 and c1 != c2:
            print('MISMATCH R1/R2', leg, k, c1, c2); bad += 1
        if c1:
            pos = sum(1 for z in e['zeros_R1'].split(';') if z and float(z) > 0)
            neg = sum(1 for z in e['zeros_R1'].split(';') if z and float(z) <= 0)
            if pos + neg != int(c1):
                print('COUNT != ZEROS', leg, k, c1, e['zeros_R1']); bad += 1
        w.writerow([leg, k, c1, c2, e.get('zeros_R1', ''), e.get('real_zeros', ''), e.get('poles', ''), grow])
        print(leg, k, c1 or '-', c2 or '-', 'growing', grow, '|', zs)
print('%d rows, %d bad' % (len(rows), bad))
sys.exit(1 if bad else 0)
