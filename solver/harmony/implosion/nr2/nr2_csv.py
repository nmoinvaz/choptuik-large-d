"""The second implementation's unstable non-radial eigenvalues beside the first implementation's values.

usage: nr2_csv.py FINAL.json OUT.csv
FINAL.json is polish/final_eigenvalues.json of the runs (polish_all.py, summarise.py). Each row is one eigenvalue
with Re lam > 0 (the file lists conjugates separately), with the nearest value of data/implosion_nonradial_pair_l.csv
or of the zeros in data/implosion_nonradial_counts_r3r5.csv for the same profile and l. Exits 1 if any |difference| is 1e-8 or more, or if
the number of eigenvalues per (profile, l) differs from the first implementation's polar count."""
import csv
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, '..', 'data')


def first_values():
    vals, counts = {}, {}
    for r in csv.DictReader(open(os.path.join(DATA, 'implosion_nonradial_pair_l.csv'))):
        z = complex(float(r['re_lambda']), float(r['im_lambda']))
        for w in (z, z.conjugate()):
            vals.setdefault((r['profile'], int(r['l'])), []).append(w)
    for r in csv.DictReader(open(os.path.join(DATA, 'implosion_nonradial_counts_r3r5.csv'))):
        if r.get('sector') != 'polar' or r.get('contour') != '[0.003,6]x[-6,6]' or r.get('resolution') != '1':
            continue
        if r.get('planted'):                  # a planted-zero control, not a count
            continue
        key = (r['profile'], int(r['l']))
        counts[key] = int(r['count'])
        for z in (r.get('zeros') or '').split(';'):
            z = z.strip()
            if not z or z.startswith('none'):
                continue
            conj = '(+conj)' in z
            w = complex(z.replace('(+conj)', '').replace(' ', '').replace('i', 'j'))
            vals.setdefault(key, []).extend([w, w.conjugate()] if conj else [w])
    return vals, counts


def main():
    final, out = sys.argv[1], sys.argv[2]
    d = json.load(open(final))
    vals, counts = first_values()
    bad, rows, per = 0, [], {}
    for n, lst in d.items():
        prof = 'r%s' % n
        for e in lst:
            z = complex(float(e['re']), float(e['im']))
            if z.real <= 0:
                continue
            for w in [z]:                  # the file lists conjugates as separate entries
                key = (prof, int(e['ell']))
                per[key] = per.get(key, 0) + 1
                cand = vals.get(key, [])
                near = min(cand, key=lambda c: abs(c - w)) if cand else None
                dif = abs(near - w) if near is not None else None
                if dif is None or dif >= 1e-8:
                    bad += 1
                    print('DISAGREE', key, w, near, dif)
                rows.append([prof, e['ell'], e['re'], e['im'],
                             '%.3e' % e['spread'], e['nruns'], '' if near is None else repr(near.real),
                             '' if near is None else repr(near.imag), '' if dif is None else '%.2e' % dif])
    for key, c in sorted(counts.items()):
        if key in per or c:
            if per.get(key, 0) != c:
                bad += 1
                print('COUNT', key, 'second', per.get(key, 0), 'first', c)
    with open(out, 'w', newline='') as fh:
        w = csv.writer(fh)
        w.writerow(['profile', 'l', 're_lambda', 'im_lambda', 'spread', 'nruns', 're_first', 'im_first', 'abs_diff'])
        w.writerows(rows)
    print('%d eigenvalues with Re > 0, %d (profile, l) counts compared, %d bad' % (len(rows), len(counts), bad))
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    main()
