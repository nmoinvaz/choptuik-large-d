"""Re-solve the points of a family file (made by yahil_continue.py) at another precision and series order.
Each point starts from the stored (R0, w_s) and runs Newton on its own two-sided shooting, with y_a, y_m, ds chosen
afresh from the radii of convergence (so a different truncation as well as a different precision).  One jsonl record
per point, same fields as yahil_continue.py.
usage: yahil_refine.py <in.jsonl> <out.jsonl> <bits> <n> <digits> [--part i/N] [--ok-only]"""
import sys, os, json, time, argparse
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from flint import arb, ctx
from yahil_core import *
import yahil_continue as yc


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('inp'); ap.add_argument('out'); ap.add_argument('bits', type=int); ap.add_argument('n', type=int)
    ap.add_argument('digits', type=float); ap.add_argument('--part', default='0/1')
    a = ap.parse_args()
    i0, N = (int(v) for v in a.part.split('/'))
    rows = [json.loads(l) for l in open(a.inp)]
    rows = [r for r in rows if r['ok']]
    rows = [r for k, r in enumerate(rows) if k % N == i0]
    out = open(a.out, 'a')
    ctx.prec = a.bits
    for r in rows:
        t0 = time.time()
        ctx.prec = a.bits
        x = [arb(r['R0']).mid(), arb(r['ws']).mid()]
        g = yc.gamma_of(r['m'], a.bits)
        p = P(g)
        cfg = yc.settings_for(x, p, a.bits, a.n, a.digits)
        xn, info, ok = yc.newton_solve(x, p, cfg, arb(r['L']).mid())
        print('m %d g %.9f ok %s F %.2e it %d %.0fs' % (r['m'], float(g.mid()), ok, info['F'], info['it'], time.time() - t0), flush=True)
        ex = dict(src_bits=r['bits'], src_n=r['n'])
        if ok:
            dg = yc.diagnostics(xn[1], p)
            ex['disc'] = float(dg['disc'].mid())
            if 'roots' in dg:
                ex['roots'] = [float(v.mid()) for v in dg['roots']]
                ex['D1'] = [float(v.mid()) for v in dg['D1']]
            ex['Rs'] = dg['Rs'].mid().str(40, radius=False)
        out.write(json.dumps(yc.record(r['m'], a.bits, a.n, cfg, p, xn, info, ok, ex)) + '\n'); out.flush()


if __name__ == '__main__':
    main()
