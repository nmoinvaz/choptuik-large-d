"""Offline controls on a finished scan (points_all.jsonl), no new integration:
  coarse: subsample the grid by k and list which known targets (y_s, root) are still bracketed by a sign change of two
          adjacent usable points of the same root (the scan's blind spot at that spacing);
  bksign: set every `breakdown` sign to +1 and list the candidates again (the mutation: the LP bracket must vanish).
usage: sonic_scan_offline.py points_all.jsonl --targets 'H:0.73907275734887,O:2.3411172805800462,H:1.1025330504558'
       [--ks 1,2,4,10,20,40,100,200] [--csv out.csv]"""
import sys, json, argparse


def load(fn):
    by = {}
    for l in open(fn):
        r = json.loads(l)
        if r['root'] in ('H', 'O'):
            by.setdefault(r['root'], {})[r['i']] = r
    return by


def candidates(by, k=1, flip=False):
    out = []
    for lbl, d in by.items():
        idx = [i for i in sorted(d) if i % k == 0]
        last = None
        for i in idx:
            r = d[i]
            if r['status'] not in ('reached', 'breakdown') or r['resonant'] or (r['status'] == 'breakdown' and r.get('steps', 0) >= 1499):
                continue
            sg = r['sign']
            if flip and r['status'] == 'breakdown':
                sg = 1
            if sg == 0:
                continue
            if last is not None and sg != last[1]:
                out.append((lbl, last[0]['ys'], r['ys']))
            last = (r, sg)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('points'); ap.add_argument('--targets', required=True)
    ap.add_argument('--ks', default='1,2,4,10,20,40,100,200'); ap.add_argument('--csv')
    a = ap.parse_args()
    by = load(a.points)
    tg = [(t.split(':')[0], float(t.split(':')[1])) for t in a.targets.split(',')]
    rows = []
    for k in [int(x) for x in a.ks.split(',')]:
        c = candidates(by, k)
        step = by['H'][1]['ys'] - by['H'][0]['ys'] if 1 in by['H'] else float('nan')
        found = []
        for lbl, y in tg:
            ok = any(l == lbl and lo <= y <= hi for l, lo, hi in c)
            found.append(ok)
        rows.append((k, abs(step) * k, len(c), found))
        print('spacing %.4f: %3d candidates; targets bracketed %s' % (abs(step) * k, len(c), dict(zip(['%s%.4f' % t for t in tg], found))))
    c = candidates(by, 1, flip=True)
    c0 = candidates(by, 1)
    lost = [(l, lo, hi) for (l, lo, hi) in c0 if (l, lo, hi) not in c]
    print('bksign mutation (breakdown sign := +1): %d candidates (was %d); lost brackets: %s' % (len(c), len(c0), [(l, round(lo, 4), round(hi, 4)) for l, lo, hi in lost]))
    tgt_lost = [(lbl, y) for lbl, y in tg if any(l == lbl and lo <= y <= hi for l, lo, hi in lost)]
    print('targets lost by the mutation (the control fires when this lists a known solution):', tgt_lost)
    if a.csv:
        with open(a.csv, 'a') as f:
            for k, sp, n, found in rows:
                f.write('coarse,%d,%.5f,%d,%s\n' % (k, sp, n, ' '.join(str(x) for x in found)))
            f.write('bksign,1,0.005,%d,lost=%s\n' % (len(c), ' '.join('%s%.4f' % t for t in tgt_lost)))
    return 0 if tgt_lost else 1


if __name__ == '__main__':
    sys.exit(main())
