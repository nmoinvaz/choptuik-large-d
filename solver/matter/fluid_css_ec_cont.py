"""Pseudo-arclength continuation of the Evans-Coleman solution in (k, y = z_s/sqrt k, ln R0) by two-sided matching at z = z_m.
Sonic side: analytic series on slope root 0, integrated inward to z_m.  Centre side: regular family R0 integrated outward from
the centre series to z_m.  Residual F = (w_s - w_c, V_s - V_c) at z = z_m (relative to z_s).  The system is autonomous in l = ln x,
so the two sides need no common l.
usage: ec_cont.py OUT.jsonl K0 Y0 R00 KEND DS [ZMFRAC]
"""
import os, sys, json, time, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fluid_css_core as fc
from flint import arb, ctx

fc.CN[0] = 26
ctx.prec = int(os.environ.get('ECPREC', ctx.prec))      # bits of the arb arithmetic (128 unless set)
fc.TOL[0] = 24.0
NS, NSTEP = 28, 28
ZA = float(os.environ.get('ECZA', '0.03'))     # centre-side start z_a
HMIN = float(os.environ.get('ECHMIN', '2e-4'))  # smallest Taylor step (in l) before the sonic side or the centre side reports a fold


def make_p(k):
    return fc.Par(arb(repr(k)) if not isinstance(k, arb) else k)


def sonic_side(k, y, zmfrac, p=None):
    p = p or make_p(k)
    sk = float(p.sk.mid())
    zs = arb(y) * p.sk
    import os
    sw = os.environ.get('ECSWITCH')
    which = 1 if (sw and float(p.k.mid()) > float(sw)) else 0
    swy = os.environ.get('ECSWITCHY')      # a branch whose k is not monotone: the other slope root past a value of y
    if swy and float(y) > float(swy):
        which = 1
    if os.environ.get('ECROOT'):      # a branch that returns below the y of the slope crossing: the root is fixed by hand
        which = int(os.environ['ECROOT'])
    cs, us, lam = fc.sonic_series(zs.mid(), NS, p, which)
    zm = float(zs.mid()) * zmfrac
    u, dl, steps, status = fc.integrate_to_z(cs, us, zm, p, n=NSTEP, hmin=HMIN)
    if status != 'reach':
        raise ValueError('sonic side: ' + status)
    return u, dl, lam, us


def centre_side(k, R0, zmfrac, zs, p=None):
    p = p or make_p(k)
    R0 = arb(R0).mid()
    x, uu = fc.reg_point(R0, ZA, p, 26)
    u = [fc.mid(t) for t in uu]
    zm = zs * zmfrac
    cur = fc.step_series(u, NSTEP, p)
    rad = fc.radius_est(cur, NSTEP)
    h = rad * 10 ** (-fc.TOL[0] / NSTEP) * 0.8
    steps = 0
    while True:
        zc = fc.evalpoly(cur[2], arb(h).mid())
        if float(zc.mid()) >= zm:
            lo, hi = arb(0), arb(h).mid()
            for _ in range(80):
                md = ((lo + hi) / 2).mid()
                if float(fc.evalpoly(cur[2], md).mid()) < zm:
                    lo = md
                else:
                    hi = md
            hd = ((lo + hi) / 2).mid()
            for _ in range(8):
                f = fc.evalpoly(cur[2], hd) - arb(zm).mid()
                df = fc.evalpoly([cur[2][j] * j for j in range(1, len(cur[2]))], hd)
                hd = (hd - f / df).mid()
            return [fc.mid(fc.evalpoly(cur[i], hd)) for i in range(4)], steps
        u = [fc.mid(fc.evalpoly(cur[i], arb(h).mid())) for i in range(4)]
        steps += 1
        if steps > 400:
            raise ValueError('centre side: too long')
        cur = fc.step_series(u, NSTEP, p)
        rad = fc.radius_est(cur, NSTEP)
        h = rad * 10 ** (-fc.TOL[0] / NSTEP) * 0.8
        if h < HMIN:
            raise ValueError('centre side: fold')


def F(k, y, lnR0, zmfrac):
    p = make_p(k)
    us_, dl, lam, us = sonic_side(k, y, zmfrac, p)
    zs = float(us[2].mid())
    uc, st = centre_side(k, math.exp(lnR0) if not isinstance(lnR0, arb) else lnR0.exp(), zmfrac, zs, p)
    return [us_[0] - uc[0], us_[1] - uc[1]], dict(lam=float(lam), wm=float(us_[0].mid()), Vm=float(us_[1].mid()), qdiff=float((us_[3] - uc[3]).mid()))


def Fvec(u, zmfrac):
    # u = (k, y, lnR0) as arbs
    r, info = F(u[0], u[1], u[2], zmfrac)
    return [float(t.mid()) for t in r], info


def jac(u, zmfrac, f0, hs=None):
    import os
    hh_ = float(os.environ.get("ECH", "1e-7"))
    hs = hs or (hh_, hh_, hh_)
    J = [[0.0] * 3 for _ in range(2)]
    for j in range(3):
        up = list(u)
        up[j] = up[j] + arb(repr(hs[j]))
        fp, _ = Fvec(up, zmfrac)
        for i in range(2):
            J[i][j] = (fp[i] - f0[i]) / hs[j]
    return J


_POOL = [None]


def _enc(x):
    m, e = x.mid().man_exp()
    return int(m), int(e)


def _dec(t):
    return arb(t[0]) * arb(2) ** t[1]


def _work(args):
    u, zmfrac = args
    try:
        f, info = Fvec([_dec(t) for t in u], zmfrac)
        return f, info
    except Exception as e:
        return 'error', str(e)


def fvec_jac(u, zmfrac):
    """F at u and the finite-difference Jacobian.  With ECPAR = n > 0 (3 for four busy processes) the perturbed points run in n
    forked worker processes and u in the calling process (the same numbers as the sequential path: each evaluation is the same function of its argument)."""
    npar = int(os.environ.get('ECPAR', '0'))
    if npar <= 0:
        f0, info = Fvec(u, zmfrac)
        return f0, info, None       # the caller forms J with jac() when it needs it
    import multiprocessing as mp_
    if _POOL[0] is None:
        _POOL[0] = mp_.get_context('fork').Pool(npar)
    hh_ = float(os.environ.get("ECH", "1e-7"))
    pts = [list(u)]
    for j in range(3):
        up = list(u)
        up[j] = up[j] + arb(repr(hh_))
        pts.append(up)
    # ECPAR workers take the perturbed points, the calling process evaluates F at u itself (ECPAR + 1 busy processes in all)
    job = _POOL[0].map_async(_work, [([_enc(t) for t in p_], zmfrac) for p_ in pts[1:]], chunksize=1)
    base = _work(([_enc(t) for t in pts[0]], zmfrac))
    res = [base] + job.get()
    for r in res:
        if r[0] == 'error':
            raise ValueError(r[1])
    f0, info = res[0]
    J = [[(res[j + 1][0][i] - f0[i]) / hh_ for j in range(3)] for i in range(2)]
    return f0, info, J


def solve_newton(u, zmfrac, ucon=None, log=print, tol=1e-16, maxit=24):
    """Newton on F = 0 plus optionally the arclength constraint t.(u - up) = 0."""
    u = list(u)
    for it in range(maxit):
        f0, info, J = fvec_jac(u, zmfrac)
        nf = max(abs(t) for t in f0)
        if ucon is None:
            R = list(f0)
        else:
            t, up = ucon
            R = list(f0) + [sum(t[i] * float((u[i] - up[i]).mid()) for i in range(3))]
        log('   newton it %d |F| = %.3e  k=%s y=%.12f R0=%.8f' % (it, nf, u[0].str(12, radius=False), float(u[1].mid()), math.exp(float(u[2].mid()))))
        if nf < tol and (ucon is None or abs(R[2]) < 1e-12):
            return u, f0, info, True
        if J is None:
            J = jac(u, zmfrac, f0)
        if ucon is not None:
            J.append(list(ucon[0]))
            M = J
        else:
            M = J
        # solve (2x3 with constraint -> 3x3)
        import numpy as np
        if ucon is None:
            raise RuntimeError('need a constraint')
        d = np.linalg.solve(np.array(M), -np.array(R))
        for i in range(3):
            u[i] = u[i] + arb(repr(float(d[i])))
    return u, f0, info, False


def tangent(J, prev=None):
    import numpy as np
    a, b = np.array(J[0]), np.array(J[1])
    t = np.cross(a, b)
    t = t / np.linalg.norm(t)
    if prev is not None and np.dot(t, prev) < 0:
        t = -t
    return t


if __name__ == '__main__':
    fc.use_precision()
    import numpy as np
    out, k0, y0, R00, kend, ds = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]), float(sys.argv[6])
    zmfrac = float(sys.argv[7]) if len(sys.argv) > 7 else 0.5
    log = lambda s: print(s, flush=True)
    u = [arb(k0), arb(repr(y0)), arb(repr(math.log(R00)))]
    # first point: Newton on F at fixed k (constraint: k fixed)
    t_prev = None
    uk = [u[0], u[1], u[2]]
    # fixed-k Newton: use constraint t = (1,0,0)
    ucon = ([1.0, 0.0, 0.0], u)
    uk, f0, info, ok = solve_newton(uk, zmfrac, ucon, log)
    log('start ok %s' % ok)
    tprev = None
    s = ds
    while True:
        f0, info, J = fvec_jac(uk, zmfrac)
        if J is None:
            J = jac(uk, zmfrac, f0)
        t = tangent(J, tprev)
        if tprev is None and (t[0] < 0) == (os.environ.get('ECDIR', '1') == '1'):
            t = -t
        rec = dict(k=uk[0].str(20, radius=False), y=uk[1].str(20, radius=False), R0=math.exp(float(uk[2].mid())), lnR0=uk[2].str(20, radius=False),
                   F=f0, t=list(map(float, t)), zmfrac=zmfrac, lam=info['lam'], s=s, qdiff=info['qdiff'])
        with open(out, 'a') as f:
            f.write(json.dumps(rec) + '\n')
        log('POINT k=%s y=%s R0=%.8f lam=%.5f t=%s' % (rec['k'], rec['y'][:14], rec['R0'], rec['lam'], np.round(t, 4)))
        if (float(uk[0].mid()) >= kend) if os.environ.get('ECDIR', '1') == '1' else (float(uk[0].mid()) <= kend):
            break
        # predictor / corrector with step control
        while True:
            up = [uk[i] + arb(repr(float(s * t[i]))) for i in range(3)]
            try:
                unew, f1, info1, ok = solve_newton(up, zmfrac, (list(t), up), log, maxit=24)
            except Exception as e:
                ok = False
                log('   corrector failed: %s' % e)
            if ok:
                break
            s /= 2
            log('   halve step -> %g' % s)
            if s < 1e-6:
                log('step too small, stop')
                sys.exit(1)
        uk, tprev = unew, t
        s = min(s * 1.5, ds)
