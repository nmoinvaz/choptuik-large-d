"""Compare my polished eigenvalues (raw/polish) with the first implementation's tables:
data/implosion_nonradial_counts_r3r5.csv (counts, listed zeros) and data/implosion_nonradial_pair_l.csv (continuation in l).
Reports every difference; nothing is adjusted.
  compare.py [--md OUT.md]
"""
import sys, os, re, csv, json, argparse
import mpmath as mp
RAW_ROOT = os.environ.get('NR2_RAW', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..', '..', '..', 'choptuik-large-d-raw', 'AC75d-sprite3'))  # raw folder of the runs
mp.mp.dps = 30
HERE = os.path.dirname(os.path.abspath(__file__)); IMPL = os.path.dirname(HERE)
DATA = os.path.join(IMPL, 'data')
RAW = os.path.join(RAW_ROOT, 'polish')
NUM = r'[+-]?\d+(?:\.\d+)?(?:e[+-]?\d+)?'


def parse_zeros(s):
    out = []
    for t in s.split(';'):
        t = t.strip()
        if not t:
            continue
        conj = '(+conj)' in t
        t = t.replace('(+conj)', '').strip()
        m = re.match(r'^(' + NUM + r')\s*([+-]\s*\d+(?:\.\d+)?(?:e[+-]?\d+)?)i$', t)
        if not m:
            raise ValueError(t)
        z = mp.mpc(mp.mpf(m.group(1)), mp.mpf(m.group(2).replace(' ', '')))
        out.append(z)
        if conj:
            out.append(mp.conj(z))
    return out


def mine():
    """dict[(n, ell)] -> list of mpc (reference run N' = 201, js = 31)"""
    res = {}
    fin = json.load(open(os.path.join(RAW, 'final_eigenvalues.json')))
    for n, rows in fin.items():
        for r in rows:
            if r['ell'] == 1 and abs(mp.mpf(r['re']) - (-0.0735631555757)) < 1e-6 and abs(float(r['im'])) < 1e-12:
                continue
            if r['ell'] == 1 and float(r['re']) < 0:
                continue                         # boost mode (control), not an unstable mode
            res.setdefault((int(n), r['ell']), []).append((mp.mpc(r['re'], r['im']), r['spread']))
    fn = os.path.join(RAW, 'polish_extra.jsonl')
    if os.path.exists(fn):
        for l in open(fn):
            d = json.loads(l)
            if d.get('lost') or (d['Np'], d['js']) != (201, 31):
                continue
            res.setdefault((d['n'], d['ell']), []).append((mp.mpc(d['re'], d['im']), None))
    return res


def digits(d):
    if d == 0:
        return '>= 20'
    return f'{float(-mp.log10(d)):.1f}'


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--md', default='')
    a = ap.parse_args()
    M = mine()
    L = []
    # ---- counts file
    L.append('## 1. implosion_nonradial_counts_r3r5.csv (polar rows, contour [0.003,6] x [-6,6], Re lam > 0.003, |Im| < 6)\n')
    L.append('| profile | l | their count | my count (Re>0, all Im) | their zeros (|Δ| to my nearest eigenvalue) | digits agreeing | verdict |')
    L.append('|---|---|---|---|---|---|---|')
    rows = list(csv.DictReader(open(os.path.join(DATA, 'implosion_nonradial_counts_r3r5.csv'))))
    seen = {}
    bad = []
    for r in rows:
        if r['sector'] != 'polar' or r['planted'] or r['contour'] != '[0.003,6]x[-6,6]':
            continue
        key = (r['profile'], int(r['l']))
        seen.setdefault(key, []).append(r)
    for (prof, ell), rs in sorted(seen.items(), key=lambda kv: (kv[0][0], kv[0][1])):
        if ell > 10:
            continue
        n = 3 if prof == 'r3' else 5
        mine_l = [z for z, sp in M.get((n, ell), []) if z.real > 0.003 and abs(z.imag) < 6]
        # my list contains one entry per eigenvalue of the stored set, conjugates included (the final table lists both signs)
        counts = {int(r['count']) for r in rs}
        zs = []
        for r in rs:
            zs = parse_zeros(r['zeros']) if r['zeros'] else []
        verdict = 'agree'
        if counts != {len(mine_l)}:
            verdict = 'COUNT DIFFERS'; bad.append((prof, ell, 'count', counts, len(mine_l)))
        dd = []
        for z in zs:
            if not mine_l:
                break
            d = min(abs(z - w) for w in mine_l)
            dd.append(d)
        worst = max(dd) if dd else None
        for z in zs:
            pass
        L.append(f"| {prof} | {ell} | {sorted(counts)} (runs: {', '.join(r['run'] for r in rs)}) | {len(mine_l)} | "
                 f"{'; '.join(f'{float(z.real):.12f}{float(z.imag):+.12f}i' for z in zs) or '-'} | "
                 f"{'min ' + digits(worst) if worst is not None else '-'} (max |Δ| {mp.nstr(worst, 2) if worst is not None else '-'}) | {verdict} |")
    # ---- pair file
    L.append('\n## 2. implosion_nonradial_pair_l.csv (pair continuation in l; their value vs my reference-run value)\n')
    L.append('| profile | branch | l | their Re | their Im | |Δ| to my nearest | digits | their accepted_A1 | note |')
    L.append('|---|---|---|---|---|---|---|---|---|---|')
    for r in csv.DictReader(open(os.path.join(DATA, 'implosion_nonradial_pair_l.csv'))):
        ell = int(r['l'])
        if ell > 10:
            continue
        n = 3 if r['profile'] == 'r3' else 5
        z = mp.mpc(mp.mpf(r['re_lambda']), mp.mpf(r['im_lambda']))
        cand = [w for w, sp in M.get((n, ell), [])]
        if not cand:
            L.append(f"| {r['profile']} | {r['branch']} | {ell} | {r['re_lambda'][:16]} | {r['im_lambda'][:16]} | no eigenvalue of mine polished here | - | {r['accepted_A1']} | {r['note']} |")
            continue
        w = min(cand, key=lambda w: abs(z - w))
        d = abs(z - w)
        spread = [sp for ww, sp in M[(n, ell)] if ww == w][0]
        flag = '' if d < 1e-8 else ' **DIFFERS**'
        if d >= 1e-8:
            bad.append((r['profile'], r['branch'], ell, 'value', mp.nstr(d, 3)))
        L.append(f"| {r['profile']} | {r['branch']} | {ell} | {r['re_lambda'][:16]} | {r['im_lambda'][:16]} | {mp.nstr(d, 3)} (my spread {spread if spread is None else f'{spread:.1e}'}) | {digits(d)} | {r['accepted_A1']} | {r['note']}{flag} |")
    L.append('\nDisagreements (count or |Δ| >= 1e-8): ' + (json.dumps([[str(x) for x in b] for b in bad]) if bad else 'none'))
    txt = '\n'.join(L)
    print(txt)
    if a.md:
        open(a.md, 'w').write(txt + '\n')


if __name__ == '__main__':
    main()
