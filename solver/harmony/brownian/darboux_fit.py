"""Darboux fit of Taylor coefficients about u = c to the singular part of one conjugate pair of power singularities:
  b_k = 2 Re[ C k^(-e-1) w^(-k) (1 + c1/k + c2/k^2) ],  w = u_s - c  (complex), e the exponent of (1 - u/u_s)^e.
Nonlinear least squares (scipy) on relative residuals over k = kmin..kmax, from several starts; the planted version
(`--planted`, same code path: coefficients of planted_value with the pair at a known place, noise as in the data)
gives the fit's own bias. Prints location u_s = c + w, |u_s|, arg, exponent and the rms relative residual.
Usage: darboux_fit.py b.csv c kmin kmax [--planted=kind:rho:arg_rad]
The fit is a model fit, not an enclosure: its error is read from the planted runs and from the spread over (kmin, kmax)
and the number of 1/k terms (`--nc`).
"""
import sys, csv, math
import numpy as np
import mpmath as mp
from scipy.optimize import least_squares
import sing

mp.mp.dps = 90


def model(p, k, nc):
    wr, wi, e, cr, ci = p[:5]
    w = complex(wr, wi)
    corr = np.ones_like(k, dtype=complex)
    for m in range(nc):
        corr = corr + complex(p[5 + 2*m], p[6 + 2*m])/k**(m + 1)
    return 2*np.real(complex(cr, ci)*k**(-e - 1.0)*w**(-k)*corr)


def fit(b, c, kmin, kmax, nc, starts):
    ks = np.arange(kmin, kmax + 1, dtype=float)
    y = np.array([float(b[int(k)]) for k in ks])
    best = None
    for (wr0, wi0, e0) in starts:
        w0 = complex(wr0, wi0)
        scale = np.array([abs(w0)**k*k**(e0 + 1) for k in ks])
        ys = y*scale
        def res(p):
            m = model(p, ks, nc)
            return (m*scale - ys)/np.maximum(np.abs(ys), np.abs(m*scale)).max()
        for ph in (0.0, 1.0, 2.0, 3.0, 4.0, 5.0):
            p0 = [wr0, wi0, e0, math.cos(ph), math.sin(ph)] + [0.0]*(2*nc)
            try:
                r = least_squares(res, p0, method='lm', xtol=1e-14, ftol=1e-14, max_nfev=4000)
            except Exception:
                continue
            if best is None or r.cost < best[0].cost:
                best = (r, w0)
    return best


def main():
    args = sys.argv[1:]
    fn, c, kmin, kmax = args[0], float(args[1]), int(args[2]), int(args[3])
    opt = lambda n, d: next((x.split('=', 1)[1] for x in args if x.startswith('--%s=' % n)), d)
    nc = int(opt('nc', '2'))
    b = None
    if not opt('planted', None):
        rows = list(csv.reader(open(fn)))[1:]
        b = [mp.mpf(r[1]) for r in rows]
    if opt('planted', None):
        kind, rho, ang = opt('planted', '').split(':')
        s = mp.mpf(rho)*mp.expj(mp.mpf(ang))
        case = dict(kind=kind, s=s, pair=True)
        r = mp.mpf(opt('r', '0.08')); M = int(opt('M', '64'))
        fs = sing.sample_case_center(case, mp.mpf(c), r, M, mp.mpf(opt('sigma', '1e-39')))
        b = sing.cauchy([(r, M, fs)], kmax + 2)[0]
    if c == 0:
        # about the origin the pair sits at |u_s| ~ 0.1, arg 90-120 deg
        starts = [(x, y, e0) for (x, y) in ((0.0, 0.095), (-0.043, 0.085), (-0.07, 0.065), (0.03, 0.09)) for e0 in (-0.5, 0.5, 1.5)]
    else:
        starts = [(-0.145, 0.085, e0) for e0 in (-0.5, 0.5, 1.5, -1.5)] + [(-0.15, 0.08, 0.5), (-0.14, 0.09, 0.0)]
    r, w0 = fit(b, c, kmin, kmax, nc, starts)
    p = r.x
    w = complex(p[0], p[1])
    u = c + w
    print('k %d..%d nc=%d: u_s = %.6f %+.6fi  |u_s| = %.5f  arg = %.2f deg  D_s = %.4f %+.4fi  exponent e = %.4f  rms rel residual %.2e' % (
        kmin, kmax, nc, u.real, u.imag, abs(u), math.degrees(math.atan2(u.imag, u.real)), (1/u).real, (1/u).imag, p[2], math.sqrt(2*r.cost/(kmax - kmin + 1))))


if __name__ == '__main__':
    main()
