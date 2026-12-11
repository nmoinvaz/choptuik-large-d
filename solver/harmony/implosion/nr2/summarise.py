"""Tables from the polished runs (polish_all.py): per (n, l) the eigenvalues with Re > 0, the value at the reference run
(N' = 201, js = 31, xmax ~ 1.13) and the spread = max |lam_run - lam_ref| over all polished runs (N' = 101, 151, 201 at
xmax ~ 1.13 and N' = 151, 201 at xmax ~ 1.24): a consistency spread over resolutions and two domains, not an enclosure.
  summarise.py [--raw DIR] [--json OUT.json] [--md OUT.md]
"""
import sys, os, json, argparse
import numpy as np
import mpmath as mp
RAW_ROOT = os.environ.get('NR2_RAW', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..', '..', '..', 'choptuik-large-d-raw', 'AC75d-sprite3'))  # raw folder of the runs
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)


def load(raw, n, mutate=''):
    fn = os.path.join(raw, f'polish_n{n}{"_" + mutate if mutate else ""}.jsonl')
    rows = [json.loads(l) for l in open(fn)]
    g = {}
    for r in rows:
        if r.get('lost'):
            g.setdefault((r['ell'], tuple(r['start'])), {})[(r['Np'], r['js'])] = None
        else:
            g.setdefault((r['ell'], tuple(r['start'])), {})[(r['Np'], r['js'])] = mp.mpc(mp.mpf(r['re']), mp.mpf(r['im']))
    return g


def digits(x, spread):
    """x printed to the digits above the spread."""
    if spread == 0:
        return mp.nstr(x, 15)
    d = max(3, int(-mp.log10(spread)) + 1)
    return mp.nstr(x, d)


def table(raw, n, q):
    mp.mp.dps = 40
    g = load(raw, n)
    out = []
    for (ell, start), runs in sorted(g.items(), key=lambda kv: (kv[0][0], -kv[0][1][0], kv[0][1][1])):
        ref = runs.get((201, 31))
        if ref is None:
            continue
        vals = {k: v for k, v in runs.items() if v is not None}
        spread = max(abs(v - ref) for v in vals.values())
        out.append(dict(n=n, ell=ell, re=mp.nstr(ref.real, 20), im=mp.nstr(ref.imag, 20), spread=float(spread),
                        nruns=len(vals), lost=[k for k, v in runs.items() if v is None],
                        byrun={f'{k[0]}:{k[1]}': [mp.nstr(v.real, 18), mp.nstr(v.imag, 18)] for k, v in vals.items()}))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--raw', default=os.path.join(RAW_ROOT, 'polish'))
    ap.add_argument('--json', default=''); ap.add_argument('--md', default='')
    a = ap.parse_args()
    import colloc as C
    allrows = {}
    lines = []
    for n in (3, 5):
        q = C.profile(n).q
        rows = table(a.raw, n, q)
        allrows[n] = rows
        lines.append(f'\n### n = {n}  (r = {mp.nstr(C.profile(n).r, 22)}, q = {mp.nstr(q, 16)})\n')
        lines.append('| l | Re lambda | Im lambda | spread | runs |')
        lines.append('|---|-----------|-----------|--------|------|')
        for r in rows:
            if abs(float(r['im'])) < 1e-12 or float(r['im']) > 0:
                tag = ''
                z = mp.mpc(r['re'], r['im'])
                if r['ell'] == 1 and abs(z - q) < 1e-6: tag = '  (translation, = q)'
                if r['ell'] == 1 and abs(z - (q - 1)) < 1e-6: tag = '  (boost, = q - 1)'
                if abs(float(r['im'])) < 1e-12: im = '0'
                else: im = mp.nstr(mp.mpf(r['im']), 12)
                re = digits(mp.mpf(r['re']), r['spread']) if r['spread'] > 0 else r['re']
                lines.append(f"| {r['ell']} | {mp.nstr(mp.mpf(r['re']), 12)} | {im} | {r['spread']:.1e} | {r['nruns']} |{tag}")
    if a.json:
        json.dump(allrows, open(a.json, 'w'), indent=1)
    txt = '\n'.join(lines)
    if a.md:
        open(a.md, 'w').write(txt + '\n')
    print(txt)


if __name__ == '__main__':
    main()
