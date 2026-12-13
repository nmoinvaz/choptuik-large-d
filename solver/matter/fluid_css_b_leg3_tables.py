"""Tables of the relativistic Hunter B leg 3 near the 2:1 sonic resonance, from the raw folder of its run.

usage: fluid_css_b_leg3_tables.py RAWDIR OUTDIR [--mutate=dropzero]
Writes OUTDIR/fluid_css_b_resonance_track.csv (leg 3 on the lam1 slope and the original B branch on the lam0 slope:
k, z_s/sqrt(k), R0, the slope ratio lam0/lam1, eps = 2 lam1 - lam0, N and b of the d^2 ln|d| term; from
fluid_css_b_resonance.py track) and OUTDIR/fluid_css_b_leg3_counts.csv (fluid_css_counts_run.py counts with
contour, resolution, the accuracy check against the partner resolution and the zeros). A count is valid when its
halving check matches, it is not negative and its accuracy check is a number; acc_ok is acc_vs_partner below 1e-6. Exits 1 if a valid count is not the number of zeros it
lists, or if the two resolutions of a valid count differ. --mutate=dropzero drops one zero from one row and must fail."""
import csv
import glob
import os
import sys

raw, out = sys.argv[1], sys.argv[2]
mut = '--mutate=dropzero' in sys.argv
cols = ['k', 'y', 'R0', 'ratio', 'eps', 'N', 'b', 'bw_w', 'bw_V']
with open(os.path.join(out, 'fluid_css_b_resonance_track.csv'), 'w', newline='') as fo:
    w = csv.writer(fo)
    w.writerow(['curve'] + cols)
    for name, f in (('leg3', 'track_leg3_all.csv'), ('B_lam0', 'track_root0a.csv')):
        for r in sorted(csv.DictReader(open(os.path.join(raw, 'stall', f))), key=lambda r: float(r['k'])):
            w.writerow([name] + [r[c] for c in cols])
rows = []
for f in sorted(glob.glob(os.path.join(raw, 'counts', 'parts', 'Bleg3_*.csv'))):
    rows += list(csv.DictReader(open(f)))
if mut:
    rows[0]['zeros'] = ';'.join(rows[0]['zeros'].split(';')[1:])
bad = 0
keep = ['k', 'contour', 'box', 'res', 'count', 'halving_mismatch', 'acc_vs_partner', 'zeros']
counts = {}
with open(os.path.join(out, 'fluid_css_b_leg3_counts.csv'), 'w', newline='') as fo:
    w = csv.writer(fo)
    w.writerow(keep + ['valid', 'acc_ok'])
    for r in sorted(rows, key=lambda r: (float(r['k']), r['contour'], r['res'])):
        acc = float(r['acc_vs_partner'])
        valid = r['halving_mismatch'] == '0' and int(r['count']) >= 0 and acc == acc
        if valid:
            nz = len([z for z in r['zeros'].split(';') if z])
            if int(r['count']) != nz:
                print(f"k {r['k']} {r['contour']} {r['res']}: count {r['count']} but {nz} zeros"); bad += 1
            counts.setdefault((r['k'], r['contour']), {})[r['res']] = r['count']
        w.writerow([r[c] for c in keep] + [int(valid), int(acc == acc and acc < 1e-6)])
for key, c in sorted(counts.items()):
    if len(set(c.values())) > 1:
        print(f"k {key[0]} {key[1]}: resolutions differ {c}"); bad += 1
print(f"{len(rows)} count rows, {sum(len(c) for c in counts.values())} valid; problems: {bad}")
sys.exit(1 if bad else 0)
