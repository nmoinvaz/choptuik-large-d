"""Radius of convergence of the 1/D series  alpha_max(D) - 2 = sum_{k>=1} a_k u^k,  u = 1/D.

Estimators on a coefficient list c_0, c_1, ... (any starting power; the radius is unchanged):
  logd   nearest pole of the [L/M] Pade approximant of f'/f (Hunter-Guerrieri), which turns an algebraic
         branch point of f into a simple pole; L + M + 1 = n - 1 terms, L = M, M - 1, M + 1, after
         dropping spurious pole-zero pairs (a pole with a numerator zero within 1e-3 of it, relative to
         its modulus), poles of residue below 0.05, and poles of residue within 0.25 of +1, +2, ... (a
         zero of f is a pole of f'/f with residue +1; a branch point (u0 - u)^g has residue g);
  pade   the same on f itself (a branch point gives a string of poles starting outside it, so it is
         biased high; kept to show that);
  ds     Domb-Sykes: ratios r_k = c_k / c_{k-1} fitted as r_k = mu (1 + g / k) on the last m ratios,
         radius 1/|mu|. A single real singularity only: refused (None) when the last ratios change sign.
  root   |c_k|^(-1/k) at the last k, a slowly converging upper-biased check (its error is O(log k / k)).

The quoted radius is the median of the `logd` estimates over the last NPADE orders, and the quoted
spread is max - min of those, an estimator range and not an enclosure. `pade`, `ds` and `root` are
shown beside.

Coefficients a_1..a_K come from `lsq`: weighted least squares of a degree-K polynomial over the points
(u = 1/D, alpha_max - 2, error sigma): real D from sweep_D.py files (--real=file:sigma,...), and complex D
from sweep_circle.py files. Weights are 1/sigma, so each precision counts at its own size.

Planted test (run first, same code path; the criterion is fixed per data design before the real fit):
  g(u) = u/2 + 11/16 u^2 + u^3 h(u), h = 3 [(1 - u/s)(1 - u/conj(s))]^(-1/2) + 2/(1 - u/0.9),
  s = rho e^{i theta}, theta = 2.1 (a conjugate pair of square-root branch points, the hard case for
  ratios, with a pair of zeros of g inside the disc at |u| = 0.27), and a second case with the branch
  point at -rho in place of the pair. Known radius rho (--rho).
  g is sampled at the u of the data with noise of the point's own sigma, fitted with the same weights and
  K (--Kplanted), and the quoted radius must be within --tol of rho, in both cases.
  --mutate=radius plants 1.5 rho and keeps comparing with rho: the test must fail.
  Earlier versions, kept as what they showed: the estimator `pade` on 14 exact coefficients gave 5.8 %
  (pair) and 3.1 % (real) against rho = 0.31 and was replaced by `logd`; coefficients from a polynomial fit
  on real D alone (D >= 8, K <= 14, 130-bit data) gave 18 % and 14 %, since that fit resolves only a_1..a_5;
  the residual decay of the fit with K, as a second estimator, read 2.1 times the planted rho (a half-disc
  of data shrinks the residual) and was dropped.
Real data run only if the planted test passes (--force to run anyway). Exit status 1 on any failure.
"""
import sys, json, math
import mpmath as mp

mp.mp.dps = 150
NPADE = 4


def pade_poles(c, L, M):
    """Poles and numerator zeros of the [L/M] approximant of sum c_k u^k."""
    p, q = mp.pade(c[:L + M + 1], L, M)
    # mp.pade gives increasing-order coefficients; polyroots wants decreasing
    def roots(coef):
        coef = list(coef)
        while coef and abs(coef[-1]) < mp.mpf(10)**(-mp.mp.dps + 8)*max(abs(t) for t in coef):
            coef.pop()
        if len(coef) < 2:
            return []
        return mp.polyroots(coef[::-1], maxsteps=400, extraprec=200)
    return roots(q), roots(p)


def residue(p, q, s):
    """Residue of p/q at its simple pole s (q' by the coefficient list, increasing order)."""
    num = sum(p[k]*s**k for k in range(len(p)))
    dq = sum(k*q[k]*s**(k - 1) for k in range(1, len(q)))
    return num/dq


def is_zero_of_f(res):
    """For f'/f: a zero of f of order m is a pole of residue +m; a tiny residue is a doublet."""
    return abs(res) < 0.05 or (res.real >= 0.5 and abs(res - mp.nint(res.real)) < 0.25)


def pade_radius(c, L, M, logd=False):
    """Nearest non-spurious pole of the [L/M] approximant: (modulus, residue) or None.
    With logd the poles of f'/f that are zeros of f (residue near +1, +2, ...) are dropped."""
    p, q = mp.pade(c[:L + M + 1], L, M)
    poles, zeros = pade_poles(c, L, M)
    good = [s for s in poles if not any(abs(s - z) < mp.mpf('1e-3')*abs(s) for z in zeros)]
    if logd:
        good = [s for s in good if not is_zero_of_f(residue(p, q, s))]
    if not good:
        return None
    s = min(good, key=abs)
    return abs(s), residue(p, q, s), s


def logderiv(c):
    """Series of f'/f from the series of f (c_0 != 0): sum_i c_i q_{k-i} = (k+1) c_{k+1}."""
    q = []
    for k in range(len(c) - 1):
        q.append(((k + 1)*c[k + 1] - sum(c[i]*q[k - i] for i in range(1, k + 1)))/c[0])
    return q


def pade_family(c, logd=True):
    """(n, L, M, radius, residue) for the largest NPADE orders n, with L - M in {-1, 0, 1}."""
    if logd:
        c = logderiv(c)
    out = []
    for j in range(NPADE):
        n = len(c) - j
        for dm in (-1, 0, 1):
            # L + M + 1 = n, L = M + dm
            M2 = n - 1 - dm
            if M2 % 2:
                continue
            M = M2//2
            L = M + dm
            if L < 0 or M < 1:
                continue
            r = pade_radius(c, L, M, logd)
            if r is not None:
                out.append((n, L, M, r[0], r[1], r[2]))
    return out


def ds_radius(c, m=5):
    r = [(k, c[k]/c[k - 1]) for k in range(len(c) - m, len(c))]
    if any(rk[1] == 0 for rk in r) or any((r[i][1] > 0) != (r[0][1] > 0) for i in range(len(r))):
        return None
    # r_k = mu + (mu g)/k : linear least squares in 1/k
    A = mp.matrix([[1, mp.mpf(1)/k] for k, _ in r])
    b = mp.matrix([v for _, v in r])
    x = mp.qr_solve(A, b)[0]
    return 1/abs(x[0])


def root_radius(c):
    k = len(c) - 1
    return abs(c[k])**(-mp.mpf(1)/k)


def estimate(c):
    fam = pade_family(c, True)
    rs = sorted(r[3] for r in fam)
    med = rs[len(rs)//2] if rs else None
    fam0 = sorted(r[3] for r in pade_family(c, False))
    return dict(radius=med, spread=(rs[-1] - rs[0]) if rs else None, fam=fam,
                pade=fam0[len(fam0)//2] if fam0 else None, ds=ds_radius(c), root=root_radius(c))


# planted series ---------------------------------------------------------------------------------
def planted_h(u, rho, theta, mode):
    if mode == 'pair':
        s = rho*mp.e**(1j*theta)
        core = ((1 - u/s)*(1 - u/mp.conj(s)))**(-mp.mpf(1)/2)   # real coefficients, analytic in u
    else:  # real branch point at -rho
        core = (1 + u/rho)**(-mp.mpf(1)/2)
    return 3*core + 2/(1 - u/mp.mpf('0.9'))


def planted_g(u, rho, theta, mode):
    return u/2 + mp.mpf(11)/16*u**2 + u**3*planted_h(u, rho, theta, mode)


def planted_coeffs(rho, theta, mode, n):
    """Taylor coefficients c_0.. of g/u (c_0 = 1/2, c_1 = 11/16, c_{k+2} = h_k), from binomial series."""
    bin_ = [mp.binomial(-mp.mpf(1)/2, k) for k in range(n)]
    if mode == 'pair':
        s = rho*mp.e**(1j*theta)
        f1 = [bin_[k]*(-1/s)**k for k in range(n)]
        f2 = [bin_[k]*(-1/mp.conj(s))**k for k in range(n)]
        core = [mp.re(sum(f1[i]*f2[k - i] for i in range(k + 1))) for k in range(n)]
    else:
        core = [bin_[k]*(1/rho)**k for k in range(n)]
    h = [3*core[k] + 2*(1/mp.mpf('0.9'))**k for k in range(n)]
    return ([mp.mpf(1)/2, mp.mpf(11)/16] + h)[:n]


def lsq(pts, K, s=None):
    """a_1..a_K of f(u) = sum_{k>=1} a_k u^k (real a_k) by weighted least squares on points (u, f(u), sigma),
    u complex, rows divided by the point's error sigma (1 when absent). Columns are (u/s)^k, s = max |u|
    unless given, so the scale of the points does not set the conditioning; real and imaginary parts are
    separate rows. Returns (a, rms of the weighted residual)."""
    s = s or max(abs(p[0]) for p in pts)
    rows, rhs = [], []
    for p in pts:
        u, v = p[0], p[1]
        wt = 1/p[2] if len(p) > 2 else 1
        w = [(u/s)**k for k in range(1, K + 1)]
        rows.append([wt*mp.re(t) for t in w]); rhs.append(wt*mp.re(v))
        if abs(mp.im(u)) > 0 or abs(mp.im(v)) > 0:
            rows.append([wt*mp.im(t) for t in w]); rhs.append(wt*mp.im(v))
    A = mp.matrix(rows); b = mp.matrix(rhs)
    x, res = mp.qr_solve(A, b)
    return [x[k]/s**(k + 1) for k in range(K)], res/mp.sqrt(len(rows))


def circle_points(r, M, js):
    """u_j = r e^{-2 pi i j / M} for j in js, with the conjugate points added (f is real on the axis)."""
    out = []
    for j in js:
        u = r*mp.expjpi(-mp.mpf(2*j)/M)
        out.append(u)
        if j % M != 0 and (2*j) % M != 0:
            out.append(mp.conj(u))
    return out


def with_conjugates(pts):
    return pts + [(mp.conj(p[0]), mp.conj(p[1])) + tuple(p[2:]) for p in pts if mp.im(p[0]) != 0]


def run_planted(us, K, mutate, rho=mp.mpf('0.31'), theta=mp.mpf('2.1'), tol=0.03):
    """Plant g (radius rho) on the points us = [(u, sigma)] (the data's u and error, conjugates implied),
    noise of size sigma, weighted fit, estimate."""
    ok = True
    rho_p = rho*mp.mpf('1.5') if mutate else rho
    for mode in ('pair', 'real'):
        pts = [(u, planted_g(u, rho_p, theta, mode) + sg*(mp.sin(7*i + 1) if mp.im(u) == 0 else mp.mpc(mp.sin(7*i + 1), mp.cos(5*i + 2))), sg)
               for i, (u, sg) in enumerate(us)]
        a, res = lsq(with_conjugates(pts), K)
        e = estimate(a)
        err = abs(e['radius']/rho - 1)
        good = err < tol
        print('planted %-4s rho=%s  %d points, K=%d:  a1-1/2 %s a2-11/16 %s rms weighted residual %s' % (
            mode, mp.nstr(rho, 4), len(us), K, mp.nstr(a[0] - mp.mpf(1)/2, 2),
            mp.nstr(a[1] - mp.mpf(11)/16, 2), mp.nstr(res, 2)))
        print('            logd radius %s +- %s  rel err %s %s;  pade %s  ds %s  root %s' % (
            mp.nstr(e['radius'], 5), mp.nstr(e['spread'], 2), mp.nstr(err, 2), '' if good else 'FAIL',
            mp.nstr(e['pade'], 4), mp.nstr(e['ds'], 4) if e['ds'] is not None else 'n/a', mp.nstr(e['root'], 4)))
        ok &= good
    return ok


def load_points(reals, circle_paths, Dmin, csigma):
    """Points (u, alpha_max - 2, sigma): real D >= Dmin from the sweep files [(path, sigma)], and the circle
    points (u = 1/D) with error csigma."""
    pts = []
    for path, sg in reals:
        for l in open(path):
            r = json.loads(l)
            if mp.mpf(r['D']) >= Dmin:
                pts.append((1/mp.mpf(r['D']), mp.mpf(r['alpha_max']) - 2, sg))
    seen = {}
    for p in circle_paths:
        for l in open(p):
            r = json.loads(l)
            seen[(r['r'], r['M'], r['j'])] = r
    for r in seen.values():
        D = mp.mpc(mp.mpf(r['D_re']), mp.mpf(r['D_im']))
        pts.append((1/D, mp.mpc(mp.mpf(r['alpha_re']) - 2, mp.mpf(r['alpha_im'])), csigma))
    return pts


if __name__ == '__main__':
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    opt = lambda name, d: next((a.split('=', 1)[1] for a in sys.argv if a.startswith('--%s=' % name)), d)
    ints = lambda t: [int(x) for x in t.split(',')]
    MUT = '--mutate=radius' in sys.argv
    Dmin = mp.mpf(opt('Dmin', '5'))
    rho = mp.mpf(opt('rho', '0.31'))
    tol = float(opt('tol', '0.03'))
    reals = [(t.rsplit(':', 1)[0], mp.mpf(t.rsplit(':', 1)[1])) for t in opt('real', '').split(',') if t]
    Kp, Kr = ints(opt('Kplanted', '24,30')), ints(opt('Kreal', '16,20,24,28,32'))
    pts = load_points(reals, args, Dmin, mp.mpf(opt('csigma', '1e-34')))
    nrows = len(with_conjugates(pts)) + sum(1 for p in pts if mp.im(p[0]) != 0)
    print('%d points (%d real, %d complex, conjugates not counted), %d rows' % (
        len(pts), sum(1 for p in pts if mp.im(p[0]) == 0), sum(1 for p in pts if mp.im(p[0]) != 0), nrows))
    us = [(p[0], p[2]) for p in pts]
    ok = True
    for K in Kp:
        if K < nrows:
            ok &= run_planted(us, K, MUT, rho=rho, tol=tol)
    print('planted test', 'passes' if ok else 'FAILS')
    if MUT:
        sys.exit(0 if not ok else 1)   # the mutated plant must fail
    if not ok and '--force' not in sys.argv:
        sys.exit(1)
    print('real data:')
    for K in Kr:
        if K < nrows:
            a, res = lsq(with_conjugates(pts), K)
            e = estimate(a)
            print('  K=%2d  logd radius %s +- %s  pade %s  ds %s  root %s   rms weighted res %s  a1-1/2 %s a2-11/16 %s' % (
                K, mp.nstr(e['radius'], 5), mp.nstr(e['spread'], 2), mp.nstr(e['pade'], 4),
                mp.nstr(e['ds'], 4) if e['ds'] is not None else 'n/a', mp.nstr(e['root'], 4), mp.nstr(res, 2),
                mp.nstr(a[0] - mp.mpf(1)/2, 2), mp.nstr(a[1] - mp.mpf(11)/16, 2)))
    Kc = int(opt('Kcoef', Kr[len(Kr)//2]))
    if '--poles' in sys.argv:
        for K in Kr:
            if K < nrows:
                a, res = lsq(with_conjugates(pts), K)
                print('  K=%2d nearest logd poles (n, L/M: u, residue):' % K, '; '.join(
                    '%d,%d/%d: %s %s' % (n, L, M, mp.nstr(sp, 4), mp.nstr(rs, 3)) for n, L, M, _, rs, sp in estimate(a)['fam']))
    a, res = lsq(with_conjugates(pts), Kc)
    print('coefficients at K = %d:' % Kc)
    for k in range(min(Kc, 16)):
        print('    a%-2d %s' % (k + 1, mp.nstr(a[k], 20)))
