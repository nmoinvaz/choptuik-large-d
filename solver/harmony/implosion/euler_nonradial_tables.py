"""The non-radial winding counts of euler_nonradial_checks.py as one table, one row per box:

    python3 euler_nonradial_tables.py COUNTS_DIR OUT.csv

COUNTS_DIR holds one NAME.json per `count` run (and its NAME.exit), as in the raw-data folder AC75b-sprite3/counts/.
Exits 1 when a winding is more than 1e-6 from its count or a run did not exit 0."""
import sys, os, json, csv, glob


def main(src, out):
    rows, bad = [], 0
    for f in sorted(glob.glob(os.path.join(src, '*.json'))):
        d = json.load(open(f))
        ex = f[:-5] + '.exit'
        ex = open(ex).read().strip() if os.path.exists(ex) else ''
        bad += abs(d['winding'] - d['count']) > 1e-6 or abs(d['winding_fine'] - d['count']) > 1e-6 or ex != '0'
        rows.append(dict(name=os.path.basename(f)[:-5], ell=d['ell'],
                         box='[%s,%s]x[-%s,%s]' % (d['re0'], d['re1'], d['im'], d['im']), K=d['K'], xi_m=d['xi_m'],
                         count=d['count'], winding=round(d['winding'], 9), winding_fine=round(d['winding_fine'], 9),
                         max_phase_step=round(d['max_phase_step'], 4), evals=d['evals'], seconds=d['seconds'],
                         ok=d['ok'], exit=ex))
    with open(out, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print('%d rows, %d bad' % (len(rows), bad))
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1], sys.argv[2]))
