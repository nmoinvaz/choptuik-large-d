"""Refine a regular, sonic-analytic solution of the self-similar fluid p = k rho (fluid_css_core.py): root of the defect
d(z_s) on a slope root, by bisection then the Illinois secant method; prints and stores the solution's data.

    python3 fluid_css_solve.py K WHICH LO HI [ZA] [DIGITS] [OUT.json] [CN]    K may be a fraction, e.g. 1/3;
    a negative LO HI means -y (z_s = y sqrt(k)); CN = terms of the centre series
"""
import sys
import json
import time
from fluid_css_core import *
import fluid_css_core as fc


def make_par(ks):
    if '/' in ks:
        a, b = ks.split('/')
        return Par(arb(int(a)) / int(b))
    return Par(arb(ks))


def dfun(zs, which, za, p, nsonic=28, nstep=28):
    r = trajectory_defect(zs, which, za, p, nsonic=nsonic, nstep=nstep)
    if r['status'] != 'reach':
        raise ValueError('no reach at z_s = %s: %s' % (zs, r['status']))
    return r


def refine(p, which, lo, hi, za, digits=26, nsonic=28, nstep=28, log=print):
    """Root of d(z_s) in [lo, hi] (an arb/float bracket with a sign change)."""
    lo, hi = arb(lo).mid(), arb(hi).mid()
    rl, rh = dfun(lo, which, za, p, nsonic, nstep), dfun(hi, which, za, p, nsonic, nstep)
    fl, fh = rl['d'].mid(), rh['d'].mid()
    if float(fl) * float(fh) > 0:
        raise ValueError('no sign change in the bracket: %s %s' % (fl.str(5), fh.str(5)))
    side = 0
    best = None
    for it in range(200):
        # regula falsi with Illinois modification, bisection when the bracket is wide
        if float((hi - lo).mid()) > 1e-3:
            x = ((lo + hi) / 2).mid()
        else:
            x = ((lo * fh - hi * fl) / (fh - fl)).mid()
        r = dfun(x, which, za, p, nsonic, nstep)
        f = r['d'].mid()
        best = r
        log('  it %3d  z_s = %s  d = %s  width %s' % (it, x.str(digits + 4, radius=False), f.str(5), (hi - lo).mid().str(3)))
        if float(f) == 0.0 or abs(float((hi - lo).mid())) < 10.0 ** (-digits) and it > 3:
            return r, x
        if float(f) * float(fl) > 0:
            lo, fl = x, f
            if side == -1:
                fh = fh / 2
            side = -1
        else:
            hi, fh = x, f
            if side == 1:
                fl = fl / 2
            side = 1
        if abs(float(f)) < 10.0 ** (-digits - 6):
            return r, x
    return best, x


def solution_data(r, p, x):
    """Derived numbers of a solution found by refine."""
    k = p.k
    us = r['us']                         # sonic state (w, V, z, q); the integration started at l = 0 (x_s = 1)
    xa, dl = r['xa'], r['dl']
    xs = (xa * (-dl).exp()).mid()        # x at the sonic point, with alpha(centre) = 1: r_s / tau_c
    ws, Vs, zs, qs = us
    a_s = qs.sqrt()
    alpha_s = a_s * xs / zs
    Rs = ws / (xs * xs)
    R0 = r['R0']
    return dict(k=k.str(20, radius=False), zs=zs.str(30, radius=False), Vs=Vs.str(30, radius=False),
                ws=ws.str(30, radius=False), qs=qs.str(30, radius=False), xs=xs.str(30, radius=False),
                alpha_s=alpha_s.str(30, radius=False), R0=R0.str(30, radius=False), lam=str(r['lam']),
                ys_x=(xs / p.sk).str(30, radius=False), ys_z=(zs / p.sk).str(30, radius=False),
                Rs_sonic=Rs.str(30, radius=False))


if __name__ == '__main__':
    fc.use_precision()
    ks, which, lo, hi = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4])
    za = float(sys.argv[5]) if len(sys.argv) > 5 else 5e-2
    digits = int(sys.argv[6]) if len(sys.argv) > 6 else 26
    out = sys.argv[7] if len(sys.argv) > 7 else None
    fc.CN[0] = int(sys.argv[8]) if len(sys.argv) > 8 else 18
    # a bracket given as y = z_s / sqrt(k) if the value is negative: -y
    p = make_par(ks)
    if lo < 0:
        lo, hi = -lo * float(p.sk.mid()), -hi * float(p.sk.mid())
    fc.TOL[0] = 24.0 if digits <= 22 else 31.0
    t0 = time.time()
    r, x = refine(p, which, lo, hi, za, digits=digits, log=lambda s: print(s, flush=True))
    data = solution_data(r, p, x)
    data.update(which=which, za=za, digits=digits, steps=r['steps'], time=time.time() - t0, prec=ctx.prec, tol=fc.TOL[0])
    print(json.dumps(data, indent=1))
    if out:
        json.dump(data, open(out, 'w'), indent=1)
