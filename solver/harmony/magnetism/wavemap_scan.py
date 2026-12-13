"""Scan the threshold wave map's unstable eigenvalue lam_1(d) over a list of dimensions (wavemap_ss.py's solver).

scan:    wavemap_scan.py scan DPS N OUT.jsonl d1,d2,... [--seed=FILE.jsonl] [--only=f1] [--rm=0.5]
         one f_0 record (planted explicit solution) and one f_1 record (profile and lam_1) per d. Starts come from
         the seed file's record at the same d, else from a quadratic extrapolation of the previous d's (a, b, lam)
         in this run, else from the published rows (wavemap_ss.PUBLISHED).
compare: wavemap_scan.py compare A.jsonl B.jsonl [--thresh=1e-50]
         per d, the distance of lam_1, f'(0), f'(1), f(1) between two runs (two precisions) and both controls.
published: wavemap_scan.py published A.jsonl
         the f_1 rows of [BCT00], [BBM17] (d = 3-6) and of the flat-space branch computed by matter/SIGMA.md section 5
         (D = d + 1), each against this run to the digits quoted; passes when the difference is at most half a unit
         of the last quoted digit.
table:   wavemap_scan.py table A.jsonl [--digits=30] > solver/harmony/magnetism/data/wavemap_lambda1.csv
         one CSV row per d of the f_1 records: f'(0), f'(1), f(1) and lam_1 to the given significant digits, and
         lam_1 - (d-3)/2 (notes/HARMONY.md's table of lam_1(d) reads it; A.jsonl is a run's records, kept in the
         raw-data repository).
"""
import sys, json, time
import mpmath as mp
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import wavemap_ss as w

def load(path):
    out = {}
    for line in open(path):
        line = line.strip()
        if not line.startswith('{'): continue
        r = json.loads(line)
        out[(r['d'], r['label'])] = r
    return out

def extrapolate(hist, d):
    # hist: list of (d, a, b, lam) ; quadratic (or linear) extrapolation in d to d
    pts = hist[-3:]
    if len(pts) == 1: return [pts[0][1], pts[0][2], pts[0][3]]
    xs = [p[0] for p in pts]
    return [mp.polyval(w.lagrange(xs, [p[col] for p in pts]), d) for col in (1, 2, 3)]

def scan(dps, n, out, ds, seedfile=None, only=None, rm='0.5'):
    seeds = load(seedfile) if seedfile else {}
    hist = []
    allok = True
    with open(out, 'a') as fo:
        for ds_ in ds:
            t0 = time.time()
            mp.mp.dps = dps
            d = w.parse_d(ds_)
            key = (mp.nstr(d, 8), 'f1')
            seed = None
            if key in seeds:
                s = seeds[key]
                if 'resonant' in s or w.parse_d(ds_) == 5:
                    seed = [mp.mpf(s['a']), mp.mpf(s['c']), mp.mpf(s['g2']), mp.mpf(s['lambda1'])]
                else:
                    seed = [mp.mpf(s['a']), mp.mpf(s['b']), mp.mpf(s['lambda1'])]
            elif hist:
                if d == 5:
                    seed = None   # wavemap_ss solves at d + 1e-4 for the resonant start
                else:
                    seed = extrapolate(hist, d)
            try:
                recs, ok = w.check_d(ds_, dps, n, rm=rm, seed=seed, only=only)
            except Exception as e:
                recs, ok = [{'label': 'error', 'd': ds_, 'error': repr(e)}], False
            for r in recs:
                fo.write(json.dumps(r) + '\n'); fo.flush()
                print(json.dumps(r), flush=True)
            allok &= ok
            for r in recs:
                if r['label'] == 'f1' and 'lambda1' in r:
                    hist.append((d, mp.mpf(r['a']), mp.mpf(r['b']), mp.mpf(r['lambda1'])))
            print('# d =', ds_, 'ok' if ok else 'FAILED', round(time.time() - t0, 1), 's', file=sys.stderr, flush=True)
    return allok

def compare(fa, fb, thresh):
    A = load(fa); B = load(fb)
    mp.mp.dps = 120
    ok = True
    print('%-8s %-10s %-11s %-11s %-11s %-11s %s' % ('d', 'lam_1', '|dlam|', "|da|", "|db|", "|dc|", 'controls'))
    for (d, lab) in sorted(A, key=lambda k: (mp.mpf(k[0]), k[1])):
        if lab != 'f1' or (d, lab) not in B: continue
        a, b = A[(d, lab)], B[(d, lab)]
        diffs = {k: abs(mp.mpf(a[k]) - mp.mpf(b[k])) for k in ('lambda1', 'a', 'b', 'c')}
        ctl = [A[(d, 'f0')].get('control_f0'), B[(d, 'f0')].get('control_f0'), a['control_gauge'], b['control_gauge']] \
            if (d, 'f0') in A and (d, 'f0') in B else [None, None, a['control_gauge'], b['control_gauge']]
        good = all(v < mp.mpf(thresh) for v in diffs.values()) and all(c in (True, None) for c in ctl)
        ok &= good
        print('%-8s %-10s %-11s %-11s %-11s %-11s %s %s' % (d, mp.nstr(mp.mpf(a['lambda1']), 8),
              mp.nstr(diffs['lambda1'], 3), mp.nstr(diffs['a'], 3), mp.nstr(diffs['b'], 3), mp.nstr(diffs['c'], 3),
              ctl, 'ok' if good else 'FAIL'))
    return ok

# (d, quantity, quoted value, source). Rows from matter/SIGMA.md: section 4 table (BCT00, BBM17 and the digits of
# sigma_css.py) and the flat-space table of section 5 (sigma_css.py, an independent solver: shooting with DOP853).
PUBLISHED_ROWS = [
    ('3', 'a', '21.757413', 'BCT00'), ('3', 'b', '-0.305664', 'BCT00'), ('3', 'lambda1', '6.333625', 'BCT00'),
    ('3', 'a', '21.757414', 'sigma_css'), ('3', 'lambda1', '6.3336253', 'sigma_css'),
    ('4', 'a', '10.9953', 'BBM17'), ('4', 'c', '1.60634', 'BBM17'), ('4', 'b', '-0.10654', 'BBM17'),
    ('4', 'lambda1', '3.99883', 'BBM17'),
    ('4', 'a', '10.995299', 'sigma_css'), ('4', 'c', '1.606338', 'sigma_css'), ('4', 'b', '-0.106535', 'sigma_css'),
    ('4', 'lambda1', '3.9988317', 'sigma_css'),
    ('5', 'a', '7.82119', 'BBM17'), ('5', 'lambda1', '3', 'BBM17'), ('5', 'a', '7.821194', 'sigma_css'),
    ('5', 'lambda1', '3.0000002', 'sigma_css'),
    ('6', 'a', '6.71508', 'BBM17'), ('6', 'c', '1.53534', 'BBM17'), ('6', 'b', '0.059052', 'BBM17'),
    ('6', 'lambda1', '2.42624', 'BBM17'),
    ('6', 'a', '6.715075', 'sigma_css'), ('6', 'c', '1.535335', 'sigma_css'), ('6', 'b', '0.059052', 'sigma_css'),
    ('6', 'lambda1', '2.4262393', 'sigma_css'),
    ('6.125', 'a', '6.6900', 'sigma_css'), ('6.125', 'lambda1', '2.36942', 'sigma_css'),
    ('6.25', 'a', '6.7008', 'sigma_css'), ('6.25', 'lambda1', '2.31471', 'sigma_css'),
    ('6.5', 'a', '6.8846', 'sigma_css'), ('6.5', 'lambda1', '2.21026', 'sigma_css'),
    ('6.75', 'a', '7.5709', 'sigma_css'), ('6.75', 'lambda1', '2.10932', 'sigma_css'),
    ('6.875', 'a', '8.6192', 'sigma_css'), ('6.875', 'lambda1', '2.05792', 'sigma_css'),
]

# Known differences, not failures: BCT00 print f_1'(0) = 21.757413 where every other source ends ...414
# (notes/HARMONY.md, "In the literature"); matter/SIGMA.md's d = 5 row is the mean of D = 6 +- 1e-3, off the
# resonance: the mean of this solver's d = 4.999 and 5.001 is a = 7.8211936 and lam_1 = 3.00000019, which are its
# 7.821194 and 3.0000002, while the exact d = 5 solve gives a = 7.8211927 and lam_1 = 3.
KNOWN_NO = {('3', 'a', 'BCT00'), ('5', 'a', 'sigma_css'), ('5', 'lambda1', 'sigma_css')}

def published(path):
    A = load(path)
    mp.mp.dps = 60
    ok = True
    print('%-7s %-8s %-11s %-10s %-11s %s' % ('d', 'quantity', 'quoted', 'source', '|ours-quoted|', 'within half a last digit'))
    for d, q, val, src in PUBLISHED_ROWS:
        key = (mp.nstr(mp.mpf(d), 8), 'f1')
        if key not in A: continue
        ours = mp.mpf(A[key][q])
        dec = len(val.split('.')[1]) if '.' in val else 0
        diff = abs(ours - mp.mpf(val))
        good = diff <= mp.mpf(10)**(-dec)/2 * (1 + mp.mpf('1e-9'))
        known = (d, q, src) in KNOWN_NO
        ok &= good or known
        print('%-7s %-8s %-11s %-10s %-11s %s' % (d, q, val, src, mp.nstr(diff, 3),
              'yes' if good else ('NO (known)' if known else 'NO')))
    return ok

def table(path, digits):
    A = load(path)
    mp.mp.dps = digits + 20
    print('d,f1p0,f1p1,f1_1,lambda1,lambda1_minus_pole')
    for d in sorted({k[0] for k in A if k[1] == 'f1'}, key=lambda s: mp.mpf(s)):
        r = A[(d, 'f1')]
        lam = mp.mpf(r['lambda1'])
        cells = [mp.nstr(mp.mpf(r[q]), digits) for q in ('a', 'b', 'c')] + [mp.nstr(lam, digits)]
        print(','.join([d] + cells + [mp.nstr(lam - w.parse_d(d) / 2 + mp.mpf(3) / 2, digits)]))


if __name__ == '__main__':
    argv = sys.argv[1:]
    opts = {k[2:].split('=')[0]: (k.split('=', 1)[1] if '=' in k else True) for k in argv if k.startswith('--')}
    args = [a for a in argv if not a.startswith('--')]
    if args and args[0] == 'scan':
        ok = scan(int(args[1]), int(args[2]), args[3], args[4].split(','), opts.get('seed'), opts.get('only'),
                  opts.get('rm', '0.5'))
        sys.exit(0 if ok else 1)
    if args and args[0] == 'compare':
        ok = compare(args[1], args[2], opts.get('thresh', '1e-50'))
        sys.exit(0 if ok else 1)
    if args and args[0] == 'published':
        sys.exit(0 if published(args[1]) else 1)
    if args and args[0] == 'table':
        table(args[1], int(opts.get('digits', 30)))
        sys.exit(0)
    print(__doc__); sys.exit(2)
