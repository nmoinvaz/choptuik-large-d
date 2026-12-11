"""Controls of sonic_scan.py (criteria written before the runs).  Each control is a
claim "the scan found a ZERO at y_s = target to tol"; it passes when the refined ZERO nearest the target is that close.
A mutation control passes only when the same claim FAILS on the mutated scan (so the check can fail).
usage: sonic_scan_controls.py check NAME ROOTS.jsonl [ROOTS2.jsonl ...] --target STR --tol 1e-20 [--root H|O|any] [--expect fail]
       sonic_scan_controls.py series          (C6: the scan's LP series against lp_core)
       sonic_scan_controls.py shoot --pS STR --ws STR --R0 STR --ys STR [--tol 1e-18]   (independent two-sided shooting)
Each prints a line and appends a row to --csv; exit 0 when the control holds (or, with --expect fail, fails)."""
import sys, os, json, argparse
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mpmath as mp

mp.mp.dps = 60


def row(csv, name, expected, found, diff, tol, passed, note=''):
    new = not os.path.exists(csv)
    with open(csv, 'a') as f:
        if new:
            f.write('control,expected,found,abs_diff,tol,pass,note\n')
        f.write('%s,%s,%s,%s,%s,%s,%s\n' % (name, expected, found, diff, tol, passed, note.replace(',', ';')))


def cmd_check(a):
    zs = []
    for fn in a.roots:
        if not os.path.exists(fn):                                  # a res run that found no resonance writes nothing
            continue
        for l in open(fn):
            r = json.loads(l)
            if 'zeros' in r:                                     # a res-stage row: one resonant y_s with ZEROs in t
                for z in r['zeros']:
                    if z['cls'] in a.classes.split(',') and a.root in ('any', r['root']) and (a.tmax is None or abs(mp.mpf(z['t'])) <= mp.mpf(a.tmax)):
                        zs.append(dict(ys=r['ys'], root=r['root'], cls='ZERO', t=z['t']))
            elif r.get('cls') in a.classes.split(',') and a.root in ('any', r['root']) and a.tmax is None:
                zs.append(r)
    if a.target.startswith('fried:'):                            # exact y_s of the homogeneous solution w_s = a/3
        from flint import arb, ctx
        from yahil_core import P, sonic_point
        ctx.prec = 256
        g, ps = a.target.split(':')[1:3]
        pp = P(arb(g), pS=arb(ps))
        a.target = sonic_point(pp.a / 3, pp)[2].mid().str(50, radius=False)
    tgt = mp.mpf(a.target)
    if not zs:
        found, diff, held = 'none', 'inf', False
    else:
        best = min(zs, key=lambda r: abs(mp.mpf(r['ys']) - tgt))
        diff = abs(mp.mpf(best['ys']) - tgt)
        found = best['ys'][:34]
        held = diff < mp.mpf(a.tol)
        diff = mp.nstr(diff, 4)
    ok = (not held) if a.expect == 'fail' else held
    print('%-28s target %s found %s |diff| %s tol %s -> %s%s' % (a.name, a.target[:30], found, diff, a.tol,
          'claim holds' if held else 'claim FAILS', ('  (expected to fail: %s)' % ('ok' if ok else 'NOT FAILING')) if a.expect == 'fail' else ''))
    row(a.csv, a.name, a.target[:40], found, diff, a.tol, ok, 'expect=%s root=%s tmax=%s' % (a.expect or 'hold', a.root, a.tmax))
    return 0 if ok else 1


def cmd_series(a):
    from flint import arb, ctx
    ctx.prec = 160
    import yahil_core as yc
    import lp_core as lc
    p = yc.P(1)
    ys = arb('2.3').mid()
    ws = yc.mid(1 / ys)
    roots, disc = yc.slope_roots(ws, p)
    r, s, w, ys2, Lv = yc.sonic_series(ws, 20, p, yc.mid(-ws))
    rl, wl, _ = lc.sonic_series(ys2, 20, 'LP')
    worst = max(max(abs(float((r[k] - rl[k]).mid())) / max(abs(float(rl[k].mid())), 1e-300) for k in range(20)),
                max(abs(float((w[k] - wl[k]).mid())) / max(abs(float(wl[k].mid())), 1e-300) for k in range(20)))
    ok = worst < 1e-30
    print('C6 series: worst relative coefficient difference to order 20 yahil_core (g=1, LP root) vs lp_core: %.3e -> %s' % (worst, 'ok' if ok else 'FAIL'))
    row(a.csv, 'C6_series_vs_lp_core', '0', '%.3e' % worst, '%.3e' % worst, '1e-30', ok)
    return 0 if ok else 1


def cmd_shoot(a):
    from flint import arb, ctx
    from yahil_core import P, mid
    from yahil_shoot import Setup, newton
    bits, n = 256, 48
    cfg = Setup(bits, n, a.ym, a.ya, a.ds)
    ctx.prec = bits
    p = P(arb(a.gamma), pS=arb(a.pS))
    x = [arb(a.R0).mid(), arb(a.ws).mid()]
    Lref = -x[1] if a.root == 'LP' else arb(a.Lref)
    x, info = newton(x, p, cfg, Lref, verbose=False)
    ys = mp.mpf(info['ys'].mid().str(55, radius=False))
    diff = abs(ys - mp.mpf(a.ys))
    ok = diff < mp.mpf(a.tol) and info['F'] < 2.0 ** (-bits + 12)
    print('shoot pS=%s: shooting y_s %s, scan y_s %s, |diff| %s, |F| %.2e -> %s' % (a.pS, mp.nstr(ys, 30), a.ys[:30], mp.nstr(diff, 4), info['F'], 'ok' if ok else 'FAIL'))
    row(a.csv, a.name or 'C4_moved_LP_pS=' + a.pS, mp.nstr(ys, 40), a.ys[:40], mp.nstr(diff, 4), a.tol, ok, 'independent: yahil_shoot two-sided Newton (shares sonic_series, step_series)')
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--csv', default='sonic_scan_controls.csv')
    sub = ap.add_subparsers(dest='cmd', required=True)
    c = sub.add_parser('check'); c.add_argument('name'); c.add_argument('roots', nargs='+')
    c.add_argument('--target', required=True); c.add_argument('--tol', default='1e-20')
    c.add_argument('--root', default='any'); c.add_argument('--expect', default=''); c.add_argument('--tmax', default=None); c.add_argument('--classes', default='ZERO')
    c.set_defaults(f=cmd_check)
    s = sub.add_parser('series'); s.set_defaults(f=cmd_series)
    h = sub.add_parser('shoot'); h.add_argument('--pS', required=True); h.add_argument('--ws', required=True)
    h.add_argument('--R0', required=True); h.add_argument('--ys', required=True); h.add_argument('--tol', default='1e-18')
    h.add_argument('--name', default=''); h.add_argument('--gamma', default='1'); h.add_argument('--ym', default='1.2'); h.add_argument('--ya', default='0.4'); h.add_argument('--ds', default='0.3'); h.add_argument('--root', default='LP'); h.add_argument('--Lref', default='0')
    h.set_defaults(f=cmd_shoot)
    a = ap.parse_args()
    sys.exit(a.f(a))


if __name__ == '__main__':
    main()
