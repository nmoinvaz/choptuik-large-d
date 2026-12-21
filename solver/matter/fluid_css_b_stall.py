"""Why a continuation of the Hunter B branch (fluid_css_ec_cont.py) stalls: where the sonic-side trajectory stops, and which setting moves the stall.
  python3 fluid_css_b_stall.py reach REC.jsonl [--bits=512] [--za=0.003] [--zm=0.5] [--ns=28] [--nstep=28] [--hmin=2e-4] [--s=0,1e-4,..]
      the last record of REC.jsonl and points along its tangent: the sonic-side status, and for a fold the z / z_s, l - l_s and Dt where it stops
  python3 fluid_css_b_stall.py smax REC.jsonl [same options] [--smax0=1.6e-3] [--nbis=10]
      the largest predictor step s along the stored tangent from which Newton (in the continuation's own pseudo-arclength corrector) converges
  python3 fluid_css_b_stall.py reachmax REC.jsonl [same options]
      s_reach: the largest predictor step at which F can be evaluated (the cheap stall measure)
  python3 fluid_css_b_stall.py at K Y R0 ...   the sonic-side status at one point (no tangent)
Options are read as the continuation reads them (the same module-level settings): ECSWITCHY, ECH are environment variables.
Records are of fluid_css_ec_cont.py (k, y, lnR0, t as strings and floats)."""
import os
import sys
import json
import math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fluid_css_ec_cont as ec
from fluid_css_core import use_precision
use_precision()
import fluid_css_core as fc
from flint import arb, ctx


def opts(argv):
    o = dict(bits=512, za=0.003, zm=0.5, ns=28, nstep=28, hmin=2e-4, s=None, smax0=1.6e-3, nbis=10, maxit=12, tol=1e-16)
    rest = []
    for a in argv:
        if a.startswith('--') and '=' in a:
            key, val = a[2:].split('=', 1)
            if key == 's':
                o[key] = [float(t) for t in val.split(',')]
            elif key in ('bits', 'ns', 'nstep', 'nbis', 'maxit'):
                o[key] = int(val)
            else:
                o[key] = float(val)
        else:
            rest.append(a)
    return o, rest


def apply(o):
    ctx.prec = o['bits']
    ec.ZA = o['za']
    ec.NS = o['ns']
    ec.NSTEP = o['nstep']
    ec.HMIN = o['hmin']


def last_record(path):
    lines = [l for l in open(path) if l.strip()]
    d = json.loads(lines[-1])
    return d, [arb(d['k']), arb(d['y']), arb(d['lnR0'])], d['t']


def trace_inward(k, y, o, zlimit=0.05):
    """Sonic side of (k, y): integrate inward as integrate_to_z does and record every Taylor step.  Returns (rows, status, which, lam)."""
    p = ec.make_p(k)
    zs = arb(y) * p.sk
    swy = os.environ.get('ECSWITCHY')
    which = 1 if (swy and float(y.mid()) > float(swy)) else 0
    if os.environ.get('ECROOT'):
        which = int(os.environ['ECROOT'])
    cs, us, lam = fc.sonic_series(zs.mid(), ec.NS, p, which)
    zsf = float(zs.mid())
    ns = len(cs[0])
    rad = fc.radius_est(cs, ns)
    h = rad * 10 ** (-fc.TOL[0] / ns) * 0.8
    cur = cs
    dl = arb(0)
    rows = [(0.0, 1.0, h, 0.0, rad)]
    status = 'reach'
    kk = float(p.k.mid())
    u = None
    for step in range(400):
        hh = -arb(h).mid()
        zc = fc.evalpoly(cur[2], hh)
        if float(zc.mid()) <= o['zm'] * zsf:
            status = 'reach'
            break
        u = [fc.mid(fc.evalpoly(cur[i], hh)) for i in range(4)]
        dl = fc.mid(dl + hh)
        w, V, z, q = [float(t.mid()) for t in u]
        Dt = kk * (1 + V * z) ** 2 - (V + z) ** 2
        cur = fc.step_series(u, ec.NSTEP, p)
        rad = fc.radius_est(cur, ec.NSTEP)
        h = rad * 10 ** (-fc.TOL[0] / ec.NSTEP) * 0.8
        rows.append((float(dl.mid()), z / zsf, h, Dt, rad))
        if h < o['hmin']:
            status = 'fold'
            break
    return rows, status, which, float(lam), cs


def cmd_reach(path, o):
    d, uk, t = last_record(path)
    print('last record k=%s y=%s R0=%.6f t=%s bits=%d za=%g zm=%g ns=%d nstep=%d hmin=%g' % (d['k'][:12], d['y'][:12], d['R0'], [round(x, 4) for x in t], o['bits'], o['za'], o['zm'], o['ns'], o['nstep'], o['hmin']))
    ss = o['s'] or [0.0, 1e-5, 4e-5, 1e-4, 3e-4, 1e-3, 3e-3]
    for s in ss:
        up = [uk[i] + arb(repr(s * t[i])) for i in range(3)]
        rows, status, which, lam, cs = trace_inward(up[0], up[1], o)
        last = rows[-1]
        mn = min(r[2] for r in rows)
        print('s=%9.2e k=%.9f y=%.9f lam=%.6f status=%-5s steps=%3d last: l-l_s=%.5f z/z_s=%.5f h=%.2e Dt=%.3e min h %.2e' % (
            s, float(up[0].mid()), float(up[1].mid()), lam, status, len(rows) - 1, last[0], last[1], last[2], last[3], mn))
    return 0


def cmd_at(k, y, R0, o):
    up = [arb(k), arb(y), arb(repr(math.log(float(R0))))]
    rows, status, which, lam, cs = trace_inward(up[0], up[1], o)
    last = rows[-1]
    print('k=%s y=%s lam=%.6f status=%s steps=%d last l-l_s=%.5f z/z_s=%.5f h=%.2e Dt=%.3e' % (k, y, lam, status, len(rows) - 1, last[0], last[1], last[2], last[3]))
    return 0


def converges(uk, t, s, o):
    up = [uk[i] + arb(repr(s * t[i])) for i in range(3)]
    try:
        un, f1, info, ok = ec.solve_newton(up, o['zm'], (list(t), up), lambda *_: None, tol=o['tol'], maxit=o['maxit'])
    except Exception as e:
        return False, str(e)
    return ok, 'converged' if ok else 'no convergence'


def cmd_smax(path, o):
    d, uk, t = last_record(path)
    lo, hi = 0.0, o['smax0']
    ok, why = converges(uk, t, hi, o)
    log = [(hi, ok, why)]
    if ok:
        print('S_MAX >= %.3e (converged at the first step)' % hi)
        return 0
    for _ in range(o['nbis']):
        mid = 0.5 * (lo + hi)
        ok, why = converges(uk, t, mid, o)
        log.append((mid, ok, why))
        if ok:
            lo = mid
        else:
            hi = mid
    for s, ok, why in log:
        print('   s=%.4e %s' % (s, why))
    print('S_MAX in [%.4e, %.4e] bits=%d za=%g zm=%g ns=%d nstep=%d hmin=%g' % (lo, hi, o['bits'], o['za'], o['zm'], o['ns'], o['nstep'], o['hmin']))
    return 0


def evaluable(uk, t, s, o):
    """True when F can be evaluated at the predictor point (both sides reach z_m); else the reason."""
    up = [uk[i] + arb(repr(s * t[i])) for i in range(3)]
    try:
        f0, info = ec.Fvec(up, o['zm'])
    except Exception as e:
        return False, str(e)
    return True, 'F=(%.2e, %.2e)' % (f0[0], f0[1])


def cmd_reachmax(path, o):
    """s_reach: the largest predictor step s (grid 1e-5 x 10^(i/2), then 6 bisections) for which F can be evaluated at uk + s t."""
    d, uk, t = last_record(path)
    grid = [1e-5 * 10 ** (i / 2) for i in range(8)]
    lo, hi = 0.0, None
    for g in grid:
        ok, why = evaluable(uk, t, g, o)
        print('   s=%.3e %s' % (g, why), flush=True)
        if ok:
            lo = g
        else:
            hi = g
            break
    if hi is not None and lo > 0:
        for _ in range(6):
            mid = 0.5 * (lo + hi)
            ok, why = evaluable(uk, t, mid, o)
            if ok:
                lo = mid
            else:
                hi = mid
    print('S_REACH in [%.4e, %s] bits=%d za=%g zm=%g ns=%d nstep=%d hmin=%g' % (lo, ('%.4e' % hi) if hi else 'none (all grid points evaluate)', o['bits'], o['za'], o['zm'], o['ns'], o['nstep'], o['hmin']))
    return 0


if __name__ == '__main__':
    o, rest = opts(sys.argv[2:])
    apply(o)
    cmd = sys.argv[1]
    if cmd == 'reach':
        sys.exit(cmd_reach(rest[0], o))
    if cmd == 'smax':
        sys.exit(cmd_smax(rest[0], o))
    if cmd == 'reachmax':
        sys.exit(cmd_reachmax(rest[0], o))
    if cmd == 'at':
        sys.exit(cmd_at(rest[0], rest[1], rest[2], o))
    print(__doc__)
    sys.exit(2)
