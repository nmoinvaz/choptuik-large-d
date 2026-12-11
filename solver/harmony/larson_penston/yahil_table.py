"""Tabulate a family file: g, y_s, w_s, R_s, R0 (central density 2 pi G tau^2 rho_c), alpha0 = 2 R0 = 4 pi G tau^2 rho_c,
Q0 = ln(2 R0) (Maeda-Harada's), and the sonic slope L = R'/R.  Digits are as stored (the file's precision), cut to
--digits.  usage: yahil_table.py <family.jsonl> [--digits 12] [--csv out.csv] [--md out.md]"""
import sys, json, argparse
import mpmath as mp

mp.mp.dps = 60


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('inp'); ap.add_argument('--digits', type=int, default=12)
    ap.add_argument('--csv'); ap.add_argument('--md')
    a = ap.parse_args()
    rows = [json.loads(l) for l in open(a.inp)]
    rows = [r for r in rows if r['ok']]
    rows.sort(key=lambda r: r['m'])
    D = a.digits
    head = ['g', 'eps=4/3-g', 'y_s', 'w_s', 'R_s', 'R0', 'alpha0=2R0', 'Q0=ln(2R0)', 'L=R\'/R at y_s']
    out = []
    for r in rows:
        g = mp.mpf(1) + mp.mpf(r['m']) / 2 ** 20
        R0, ws, ys, L = mp.mpf(r['R0']), mp.mpf(r['ws']), mp.mpf(r['ys']), mp.mpf(r['L'])
        a_ = 4 - 3 * g
        Rs = a_ * (2 * ws ** 2 + (g - 1) * (ws - g + 2)) / (2 * ws)
        out.append([g, mp.mpf(4) / 3 - g, ys, ws, Rs, R0, 2 * R0, mp.log(2 * R0), L])
    fmt = lambda v: mp.nstr(v, D)
    if a.csv:
        with open(a.csv, 'w') as f:
            f.write(','.join(head) + '\n')
            for o in out:
                f.write(','.join(mp.nstr(v, 25) for v in o) + '\n')
    lines = ['| ' + ' | '.join(head) + ' |', '|' + '---|' * len(head)]
    for o in out:
        lines.append('| ' + ' | '.join(fmt(v) for v in o) + ' |')
    txt = '\n'.join(lines)
    if a.md:
        open(a.md, 'w').write(txt + '\n')
    else:
        print(txt)


if __name__ == '__main__':
    main()
