"""Continue the Yahil (Larson-Penston-type) solution in g from the isothermal end, with a tangent predictor.

g = 1 + m / 2^20 (m an integer), so every g is exact at every precision.  Each point is a Newton solve of the two-sided
shooting of yahil_shoot.py (unknowns R0 and w_s).  The predictor is x + h t with t = -J^-1 F_g (finite differences).
A step whose Newton solve fails is halved.  One jsonl record per solved point, written at once.
usage: yahil_continue.py <out.jsonl> <bits> <n> <m_start> <m_end> <dm0> [--start R0,ws] [--dmmax M] [--digits D] [--endfrac F]
  m_start = 0 starts from the pilot's isothermal values (notes/HARMONY.md) unless --start is given."""
import sys, os, json, time, argparse
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from flint import arb, ctx
from yahil_core import *
from yahil_shoot import Setup, residual
import yahil_shoot

PILOT_YS = '2.341117280580046198337387733076470394181338481704335123'
PILOT_R0 = '0.83290805246924694807822742611551348265753074077239511'
DEN = 1 << 20


def gamma_of(m, bits):
    ctx.prec = bits
    return arb(1) + arb(m) / DEN


def settings_for(x, p, bits, n, digits):
    """Pick y_a, y_m and ds from the measured radii of convergence of the origin and sonic series at the predicted x,
    so that each series' truncation error (ratio^n, ratio = distance/radius) is about 10^-digits.  Radii are the
    crude root-test estimates of radius_est, so the ratio gets a safety factor 0.7."""
    ctx.prec = bits
    q = 0.7 * 10 ** (-digits / n)
    rc, sc, wc = origin_series(x[0], n, p)
    r_o = radius_est([rc, sc, wc], n)
    rr, ss, ww, ys, Lv = sonic_series(x[1], n, p, -x[1])
    r_s = radius_est([rr, ss, ww], n)
    ya, ds = q * r_o, q * r_s
    ysf = float(ys.mid())
    ym = 0.5 * (ya + ysf - ds)
    f = lambda v: '%.8g' % v
    cfg = Setup(bits, n, f(ym), f(ya), f(ds))
    cfg.radii = (r_o, r_s)
    return cfg


def newton_solve(x, p, cfg, Lref, maxit=9, tag=''):
    """Newton as yahil_shoot.newton, with a stall exit; returns x, info, ok."""
    ctx.prec = cfg.bits
    bits = cfg.bits
    eps = arb(2) ** (-bits // 2)
    t0 = time.time()
    prev = None
    info = {}
    stalls = 0
    for it in range(maxit):
        try:
            f, ys, Lv = residual(x, p, cfg, Lref)
        except (ValueError, ZeroDivisionError, ArithmeticError) as e:
            return x, dict(err=str(e), F=float('inf'), it=it), False
        nf = max(abs(float(f[0].mid())), abs(float(f[1].mid())))
        info = dict(F=nf, it=it, ys=ys, L=Lv, floor=False, secs=time.time() - t0)
        if nf < 2.0 ** (-bits + 12):
            return x, info, True
        if prev is not None:
            if nf > prev[0] / 10 and prev[1] <= 1e-12:
                info['floor'] = True
                return x, info, nf < 1e-30
            stalls = stalls + 1 if nf > 0.5 * prev[0] else 0
            if stalls >= 2 or nf > 1e3:
                return x, info, False
        J = []
        for j in range(2):
            xp = list(x); xp[j] = x[j] + eps
            fp, _, _ = residual(xp, p, cfg, Lref)
            J.append([(fp[0] - f[0]) / eps, (fp[1] - f[1]) / eps])
        a11, a21 = J[0]; a12, a22 = J[1]
        det = a11 * a22 - a12 * a21
        d0 = (f[0] * a22 - a12 * f[1]) / det
        d1 = (a11 * f[1] - a21 * f[0]) / det
        x = [mid(x[0] - d0), mid(x[1] - d1)]
        prev = (nf, max(abs(float(d0.mid())), abs(float(d1.mid()))))
    return x, info, False


def tangent(x, g, cfg, Lref, mutargs=None):
    """t = dx/dg = -J^-1 F_g at x (finite differences, step 2^(-bits/2))."""
    ctx.prec = cfg.bits
    eps = arb(2) ** (-cfg.bits // 2)
    p = P(g, **(mutargs or {}))
    f, _, _ = residual(x, p, cfg, Lref)
    J = []
    for j in range(2):
        xp = list(x); xp[j] = x[j] + eps
        fp, _, _ = residual(xp, p, cfg, Lref)
        J.append([(fp[0] - f[0]) / eps, (fp[1] - f[1]) / eps])
    fg, _, _ = residual(x, P(g + eps, **(mutargs or {})), cfg, Lref)
    Fg = [(fg[0] - f[0]) / eps, (fg[1] - f[1]) / eps]
    a11, a21 = J[0]; a12, a22 = J[1]
    det = a11 * a22 - a12 * a21
    return [-(Fg[0] * a22 - a12 * Fg[1]) / det, -(a11 * Fg[1] - a21 * Fg[0]) / det]


def diagnostics(ws, p):
    """Sonic-point quantities: both slope roots, discriminant, and the eigenvalue ratio D1(L_other)/D1(L_LP)."""
    Rs, Ss, ys = sonic_point(ws, p)
    ws = arb(ws).mid()
    roots, disc = slope_roots(ws, p)
    out = dict(Rs=Rs, Ss=Ss, ys=ys, disc=disc)
    if roots is None:
        return out
    def D1(Lv):
        return p.pS * (p.g - 1) * Ss * Lv - 2 * ys * ws * ws - 2 * ys * ys * ws * ((p.a - 3 * ws) / ys - ws * Lv)
    out['roots'] = roots
    out['D1'] = (D1(roots[0]), D1(roots[1]))
    return out


def record(m, bits, n, cfg, p, x, info, ok, extra=None):
    ctx.prec = bits
    digs = int(bits * 0.30103) - 6
    S = lambda v: v.mid().str(digs, radius=False)
    ys = info['ys']
    rec = dict(m=m, g=float(arb(1) + arb(m) / DEN), bits=bits, n=n, ym=float(cfg.ym.mid()), ya=float(cfg.ya.mid()),
               ds=float(cfg.ds.mid()), radii=[float(v) for v in getattr(cfg, 'radii', (0, 0))], R0=S(x[0]), ws=S(x[1]), ys=S(ys), L=S(info['L']), F=info['F'], it=info['it'],
               ok=bool(ok), floor=bool(info.get('floor', False)), secs=round(info.get('secs', 0), 2))
    if extra:
        rec.update(extra)
    return rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('out'); ap.add_argument('bits', type=int); ap.add_argument('n', type=int)
    ap.add_argument('m0', type=int); ap.add_argument('m1', type=int); ap.add_argument('dm0', type=int)
    ap.add_argument('--start'); ap.add_argument('--startL', help='sonic slope L = R\'/R of the start point (branch choice); default -w_s, right at g = 1'); ap.add_argument('--dmmax', type=int, default=1 << 14); ap.add_argument('--dmmin', type=int, default=1)
    ap.add_argument('--digits', type=float, default=30.0, help='target truncation digits of each series')
    ap.add_argument('--endfrac', type=float, default=0.3, help='step at most this fraction of the distance to 4/3')
    a = ap.parse_args()
    bits, n = a.bits, a.n
    ctx.prec = bits
    if a.start:
        R0s, wss = a.start.split(',')
        x = [arb(R0s).mid(), arb(wss).mid()]
    else:
        assert a.m0 == 0, 'give --start for m_start > 0'
        x = [arb(PILOT_R0).mid(), mid(1 / arb(PILOT_YS))]
    m, dm = a.m0, a.dm0
    Lref = arb(a.startL).mid() if a.startL else -x[1]
    out = open(a.out, 'a')
    t_start = time.time()
    # solve the start point
    g = gamma_of(m, bits)
    cfg = settings_for(x, P(g), bits, n, a.digits)
    x, info, ok = newton_solve(x, P(g), cfg, Lref)
    print('start m', m, 'g %.9f' % float(g.mid()), 'ok', ok, 'F %.2e' % info['F'], 'it', info['it'], flush=True)
    if not ok:
        sys.exit('start point failed')
    Lref = info['L']
    out.write(json.dumps(record(m, bits, n, cfg, P(g), x, info, ok)) + '\n'); out.flush()
    while m < a.m1:
        dm = min(dm, a.m1 - m, max(a.dmmin, int(a.endfrac * (DEN * 4 / 3 - (m + 0.0)) / 1)))
        dm = max(dm, a.dmmin)
        mn = m + dm
        gn = gamma_of(mn, bits)
        t = tangent(x, g, cfg, Lref)
        h = arb(dm) / DEN
        xp = [mid(x[0] + h * t[0]), mid(x[1] + h * t[1])]
        try:
            cfg_n = settings_for(xp, P(gn), bits, n, a.digits)
            xn, info, ok = newton_solve(xp, P(gn), cfg_n, Lref)
        except Exception as e:                       # a failed sonic series etc.
            xn, info, ok = xp, dict(F=float('inf'), it=-1, err=repr(e)), False
        jump = max(abs(float((xn[0] - xp[0]).mid())), abs(float((xn[1] - xp[1]).mid()))) if ok else None
        print('m %d (+%d) g %.9f ok %s F %.2e it %d jump %s %s' % (mn, dm, float(gn.mid()), ok, info['F'], info['it'],
              '%.2e' % jump if jump is not None else '-', info.get('err', '')), flush=True)
        if not ok or (dm > a.dmmin and jump > 0.2 * max(1e-3, float(abs(h * t[0]).mid()) + float(abs(h * t[1]).mid())) + 1e-6):
            if dm <= a.dmmin:
                print('STOP: step at the minimum dm = %d failed at m = %d (g = %.9f)' % (dm, mn, float(gn.mid())), flush=True)
                json.dump(dict(stop_m=m, stop_g=float(g.mid()), failed_m=mn, last_info={k: str(v) for k, v in info.items()}),
                          open(a.out + '.stop', 'w'))
                break
            dm = max(dm // 2, a.dmmin)
            continue
        x, m, g, cfg = xn, mn, gn, cfg_n
        Lref = info['L']
        ex = dict(jump=jump, dm=dm, wall=round(time.time() - t_start, 1))
        try:
            dg = diagnostics(x[1], P(g))
            ex['disc'] = float(dg['disc'].mid())
            if 'roots' in dg:
                ex['roots'] = [float(r.mid()) for r in dg['roots']]
                ex['D1'] = [float(r.mid()) for r in dg['D1']]
            ex['Rs'] = dg['Rs'].mid().str(30, radius=False)
        except Exception as e:
            ex['diag_err'] = repr(e)
        out.write(json.dumps(record(m, bits, n, cfg, P(g), x, info, ok, ex)) + '\n'); out.flush()
        if info['it'] <= 3 and dm * 2 <= a.dmmax:
            dm *= 2
    out.close()


if __name__ == '__main__':
    main()
