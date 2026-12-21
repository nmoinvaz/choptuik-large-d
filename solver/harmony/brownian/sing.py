"""Nearest singularity of a function from its Taylor series, with planted tests on the same code path.

Estimator `da_singularity`: first-order inhomogeneous differential approximants (Guttmann, in Phase Transitions and
Critical Phenomena 13, 1989),  P(u) f'(u) + Q(u) f(u) = R(u),  deg P = L, deg Q = M, deg R = N, with L + M + N + 3
series coefficients. A singularity (1 - u/s)^e of f is a zero s of P with exponent e = -Q(s)/P'(s); e = 0 is a
logarithm (f' = R/P); a pole is e = -1, a square root e = -1/2. Spurious zeros of P move with the degrees, so the
answer is the nearest cluster of zeros that recurs in at least `frac` of all approximants (L = 1..Lmax, M, N, and the
orders n, n-1, n-2): location = the cluster's median, spread = its range (an estimator range, not an enclosure).

Coefficients from circles (`cauchy`): a_k = (1/M) sum_j f(u_j) u_j^-k, u_j = r e^{-2 pi i j / M}, f(conj u) = conj f(u),
the samples j = 0..M/2. Stated error of a_k: sigma r^-k / sqrt(M) (noise of the samples, sigma measured or planted) plus
the aliasing term |a_{k+M}| r^M, estimated from the same circle's a_{k+M} when K + M is resolved, else the larger of
the ratio-rule bound (|a_K| / rho_est^(K) ...) -> reported as 'alias_bound'.

Planted cases (`planted_cases`): g(u) = u/2 + 11/16 u^2 + u^3 (3 core(u) + 2/(1 - u/0.9)), cores pole, sqrt, 3/2 power,
log at real s = +-rho or at a conjugate pair; plus sqrt at -0.10 with a pole at +0.13. `run_planted` samples g on the
circles with noise sigma, runs `cauchy` and `da_singularity`, and checks location (1 %) and exponent (0.15).
"""
import sys, math, random
import mpmath as mp

DPS = 90  # set under the main guard, so that an import leaves the caller's precision alone


# --- coefficients from circles -----------------------------------------------------------------------------
def circle_nodes(r, M):
    """u_j for j = 0..M/2 (the others are conjugates)."""
    return [r*mp.expjpi(-mp.mpf(2*j)/M) for j in range(M//2 + 1)]


def cauchy(samples, K):
    """samples: list of (r, M, [f_j for j = 0..M/2]); returns, per circle, [a_0..a_K] (a_0 should be 0)."""
    out = []
    for r, M, fs in samples:
        us = circle_nodes(r, M)
        a = []
        for k in range(K + 1):
            s = mp.re(fs[0])*r**(-k)
            for j in range(1, M//2):
                s += 2*mp.re(fs[j]*us[j]**(-k))
            s += mp.re(fs[M//2])*(-r)**(-k)
            a.append(s/M)
        out.append(a)
    return out


def combine(samples, per_circle, sigma, rho_guess=0.1):
    """One coefficient list from the circles: for each k the circle with the smallest stated error. Returns
    (a, err, which); err = sigma r^-k/sqrt(M) + (the aliasing bound |a_k| (r/rho_guess)^M)."""
    K = len(per_circle[0]) - 1
    a, err, which = [], [], []
    for k in range(K + 1):
        best = None
        for ci, (r, M, fs) in enumerate(samples):
            e = sigma*r**(-k)/mp.sqrt(M) + abs(per_circle[ci][k])*(r/rho_guess)**M
            if best is None or e < best[0]:
                best = (e, per_circle[ci][k], ci)
        err.append(best[0]); a.append(best[1]); which.append(best[2])
    return a, err, which


# --- differential approximants ---------------------------------------------------------------------------
def da_solve(c, L, M, N):
    """P, Q, R coefficient lists (P(0) = 1) from c_0..c_{L+M+N+2}; the linear solve in python-flint at 320 bits."""
    from flint import arb, arb_mat, ctx
    ctx.prec = 320
    nunk = L + M + N + 2
    ca = [arb(mp.nstr(t, 80, strip_zeros=False)) for t in c[:nunk + 1]]
    A = arb_mat(nunk, nunk)
    b = arb_mat(nunk, 1)
    for k in range(nunk):
        for i in range(1, L + 1):
            if i <= k:
                A[k, i - 1] = (k - i + 1)*ca[k - i + 1]
        for i in range(M + 1):
            if i <= k:
                A[k, L + i] = ca[k - i]
        if k <= N:
            A[k, L + M + 1 + k] = arb(-1)
        b[k, 0] = -(k + 1)*ca[k + 1]
    x = A.solve(b)
    f = lambda i: mp.mpf(x[i, 0].mid().str(70, radius=False))
    P = [mp.mpf(1)] + [f(i) for i in range(L)]
    Q = [f(L + i) for i in range(M + 1)]
    R = [f(L + M + 1 + i) for i in range(N + 1)]
    return P, Q, R


def polyval(p, u):
    s = 0
    for t in reversed(p):
        s = s*u + t
    return s


def polyroots_safe(p):
    p = list(p)
    while len(p) > 1 and abs(p[-1]) < mp.mpf(10)**(-40)*max(abs(t) for t in p):
        p.pop()
    if len(p) < 2:
        return []
    return mp.polyroots(p[::-1], maxsteps=200, extraprec=60)


def da_family(c, Lmax=4, depth=3, rmax=2.5, Lmin=1):
    """All DA singularities (s, e, n, L, M, N) from c (already scaled so that singularities are near |s| ~ 1)."""
    out = []
    n0 = len(c)
    for dn in range(depth):
        n = n0 - dn
        for L in range(Lmin, Lmax + 1):
            rest = n - 3 - L
            if rest < 2:
                continue
            for M in range(1, rest):
                N = rest - M
                if N < 0:
                    continue
                try:
                    P, Q, R = da_solve(c, L, M, N)
                except (ZeroDivisionError, ValueError, FloatingPointError):
                    continue
                dP = [i*P[i] for i in range(1, len(P))]
                for s in polyroots_safe(P):
                    if abs(s) > rmax:
                        continue
                    e = -polyval(Q, s)/polyval(dP, s)
                    out.append((s, e, n, L, M, N))
    return out


def cluster(pts, tol=0.02, frac=0.35, napprox=None, skip=None):
    """Nearest cluster of zeros recurring across approximants. pts: output of da_family. Returns a dict or None."""
    napprox = napprox or len(set((p[2], p[3], p[4]) for p in pts))
    best = None
    for p in sorted(pts, key=lambda t: abs(t[0])):
        if skip is not None and skip(p):
            continue
        mem = {}
        for q in pts:
            if abs(q[0] - p[0]) < tol*abs(p[0]):
                key = (q[2], q[3], q[4])
                if key not in mem or abs(q[0] - p[0]) < abs(mem[key][0] - p[0]):
                    mem[key] = q
        if len(mem) >= frac*napprox:
            ms = list(mem.values())
            return dict(support=len(ms), napprox=napprox, members=ms)
    return best


def da_singularity(c, scale, **kw):
    """c: coefficients c_0.. of f (list of mp numbers); scale: a guess of the radius, only for conditioning.
    Returns dict(s, e, spread_s, spread_e, support, napprox) in the original u, or None. s is the complex location
    (a conjugate pair is reported as the member in the upper half plane, with `pair` True)."""
    cs = [c[k]*mp.mpf(scale)**k for k in range(len(c))]
    pts = da_family(cs, **{k: v for k, v in kw.items() if k in ('Lmax', 'depth', 'rmax', 'Lmin')})
    skip = None
    if kw.get('origin_s') is not None:
        # u = 0 (relative position origin_s) is a regular point (f(0) = 0): zeros of P there with a median exponent at an
        # integer >= 1 are apparent singular points of the approximants and are skipped. A median exponent that is not an
        # integer (or <= 0) is kept: that would be a singularity at u = 0.
        o = mp.mpf(kw['origin_s'])/scale
        near = [p for p in pts if abs(p[0] - o) < 0.03*abs(o)]
        if near:
            es = sorted(mp.re(p[1]) for p in near)
            em = es[len(es)//2]
            if abs(em - mp.nint(em)) < 0.15 and mp.nint(em) >= 1:
                skip = lambda p: abs(p[0] - o) < 0.03*abs(o)
    cl = cluster(pts, tol=kw.get('tol', 0.02), frac=kw.get('frac', 0.35), skip=skip)
    if cl is None:
        return None
    ms = cl['members']
    ss = [m[0]*scale for m in ms]
    es = [m[1] for m in ms]
    ss_sorted = sorted(ss, key=lambda t: (mp.re(t), mp.im(t)))
    med = ss_sorted[len(ss_sorted)//2]
    es_sorted = sorted(es, key=lambda t: mp.re(t))
    emed = es_sorted[len(es_sorted)//2]
    # spread = 10-90 percentile range of the members (an estimator range: the approximants' scatter, not an error bar)
    lo, hi = int(0.1*len(ss_sorted)), max(int(0.9*len(ss_sorted)) - 1, 0)
    spread_s = max(abs(ss_sorted[lo] - med), abs(ss_sorted[hi] - med))
    spread_e = max(abs(es_sorted[lo] - emed), abs(es_sorted[hi] - emed))
    return dict(s=med, e=emed, spread_s=spread_s, spread_e=spread_e, support=cl['support'],
                napprox=cl['napprox'], pair=abs(mp.im(med)) > 1e-6*abs(med))


# --- planted functions -----------------------------------------------------------------------------------------
def core_value(kind, u, s, pair):
    """(1 - u/s)^e type core, real-analytic: for a pair the sum of the factor at s and at conj(s) (half each)."""
    def one(sv):
        z = 1 - u/sv
        if kind == 'pole': return 1/z
        if kind == 'sqrt': return z**(-mp.mpf(1)/2)
        if kind == 'p32': return z**(mp.mpf(3)/2)
        if kind == 'log': return mp.log(z)
    if pair:
        return (one(s) + one(mp.conj(s)))/2
    return one(s)


def planted_value(u, case):
    h = 3*core_value(case['kind'], u, case['s'], case['pair']) + 2/(1 - u/mp.mpf('0.9'))
    if case.get('extra'):
        h += case['extra'](u)
    return u/2 + mp.mpf(11)/16*u**2 + u**3*h


def planted_cases(rho=mp.mpf('0.1')):
    cases = []
    for kind, e in (('pole', -1), ('sqrt', -mp.mpf(1)/2), ('p32', mp.mpf(3)/2), ('log', 0)):
        for name, s, pair in (('-rho', -rho, False), ('+rho', rho, False), ('pair2.1', rho*mp.expj(2.1), True),
                              ('pair2.9', rho*mp.expj(2.9), True)):
            cases.append(dict(name='%s %s' % (kind, name), kind=kind, s=s, pair=pair, e=e, rho=rho))
    for kind, e in (('sqrt', -mp.mpf(1)/2), ('log', 0)):
        s = -mp.mpf('0.13')
        cases.append(dict(name='%s -0.13' % kind, kind=kind, s=s, pair=False, e=e, rho=mp.mpf('0.13')))
    cases.append(dict(name='sqrt -0.10 + pole +0.13', kind='sqrt', s=-rho, pair=False, e=-mp.mpf(1)/2, rho=rho,
                      extra=lambda u: 2/(1 - u/mp.mpf('0.13'))))
    return cases


def sample_case(case, circles, sigma, seed=1, mutate=None):
    """Samples f at the circles' nodes (+ complex noise sigma): the planted data of the real code path."""
    rnd = random.Random(seed)
    c = dict(case)
    if mutate == 'rho':
        c['s'] = case['s']*mp.mpf('1.3')
    elif mutate == 'arg':
        c['s'] = case['s']*mp.expj(0.3) if case['pair'] else case['s']*mp.mpf('1.3')
    out = []
    for r, M in circles:
        fs = []
        for u in circle_nodes(r, M):
            v = planted_value(u, c)
            nz = mp.mpc(rnd.gauss(0, 1), rnd.gauss(0, 1))*sigma/mp.sqrt(2)
            fs.append(v + nz if mp.im(u) != 0 else v + mp.re(nz))
        out.append((r, M, fs))
    return out


def check_case(res, case, tol_s=0.01, tol_e=0.15):
    """res from da_singularity vs the case's claimed s and e (not the mutated plant)."""
    if res is None:
        return False, 'no cluster'
    s0 = case['s']
    cands = [s0, mp.conj(s0)] if case['pair'] else [s0]
    ds = min(abs(res['s'] - t) for t in cands)/abs(s0)
    de = abs(mp.re(res['e']) - case['e'])
    ok = ds <= tol_s and de <= tol_e
    return ok, 'ds/|s| %s  e %s (want %s) +- %s  support %d/%d' % (
        mp.nstr(ds, 3), mp.nstr(mp.re(res['e']), 4), mp.nstr(case['e'], 3), mp.nstr(res['spread_e'], 2),
        res['support'], res['napprox'])


def run_planted(circles, sigma, K, scale, mutate=None, cases=None, verbose=True, tol_s=0.01, tol_e=0.15, **kw):
    """Returns (all_pass, results). Under a mutation the plant is moved while the claim stays."""
    cases = cases or planted_cases()
    allok = True
    results = []
    for case in cases:
        samples = sample_case(case, circles, sigma, mutate=mutate)
        per = cauchy(samples, K)
        a, err, which = combine(samples, per, sigma, rho_guess=float(case['rho']))
        res = da_singularity(a, scale, **kw)
        ok, msg = check_case(res, case, tol_s, tol_e)
        allok &= ok
        results.append((case['name'], ok, msg))
        if verbose:
            print('  %-26s %s  %s' % (case['name'], 'ok  ' if ok else 'FAIL', msg), flush=True)
    return allok, results



def case_ok_for_center(case, c, r, margin=1.5):
    """A planted singularity inside (or within `margin` r of) the circle's disc would make the data non-analytic there."""
    pts = [case['s']] + ([mp.conj(case['s'])] if case['pair'] else [])
    if case.get('extra_pole') is not None:
        pts.append(case['extra_pole'])
    d = sorted(abs(p - c) for p in pts)
    tie = len(d) > 1 and any(abs(d[i + 1] - d[i]) < 0.2*d[i] and abs(pts[0] - pts[-1]) > 1e-9 and not case['pair'] for i in range(len(d) - 1))
    return all(abs(p - c) > margin*r for p in pts) and not tie


def sample_case_center(case, c, r, M, sigma, seed=1, mutate=None):
    """Samples of the planted f at u_j = c + r e^{-2 pi i j/M}, j = 0..M/2, with complex noise sigma (real at j = 0, M/2)."""
    rnd = random.Random(seed)
    cc = dict(case)
    if mutate == 'rho':
        cc['s'] = case['s']*mp.mpf('1.3')
    elif mutate == 'arg':
        cc['s'] = case['s']*mp.expj(0.3) if case['pair'] else case['s']*mp.mpf('1.3')
    fs = []
    for j, w in enumerate(circle_nodes(r, M)):
        v = planted_value(c + w, cc)
        nz = mp.mpc(rnd.gauss(0, 1), rnd.gauss(0, 1))*sigma/mp.sqrt(2)
        fs.append(v + nz if mp.im(w) != 0 else v + mp.re(nz))
    return fs


def check_case_center(res, case, c, tol_s=0.01, tol_e=0.15):
    """res['s'] is relative to the center: u = c + s. Tolerance: |u_est - u_s| <= tol_s |u_s|."""
    if res is None:
        return False, 'no cluster'
    s0 = case['s']
    cands = [s0, mp.conj(s0)] if case['pair'] else [s0]
    ds = min(abs(c + res['s'] - t) for t in cands)/abs(s0)
    de = abs(mp.re(res['e']) - case['e'])
    return ds <= tol_s and de <= tol_e, 'ds/|u_s| %s  e %s (want %s) +- %s  support %d/%d' % (
        mp.nstr(ds, 3), mp.nstr(mp.re(res['e']), 4), mp.nstr(case['e'], 3), mp.nstr(res['spread_e'], 2), res['support'], res['napprox'])


def planted_cases_center(rho=mp.mpf('0.1')):
    """Cases whose singularities lie off the positive real axis and the sampled discs: s = -rho (-0.13), pairs at
    arg 2.1, 2.9, pi/2 (u = +-0.1 i), plus sqrt at -0.10 with a pole at +0.30."""
    cases = []
    for kind, e in (('pole', -1), ('sqrt', -mp.mpf(1)/2), ('p32', mp.mpf(3)/2), ('log', 0)):
        for name, s, pair in (('-rho', -rho, False), ('pair2.1', rho*mp.expj(2.1), True), ('pair2.9', rho*mp.expj(2.9), True),
                              ('pair pi/2', rho*mp.expj(mp.pi/2), True)):
            cases.append(dict(name='%s %s' % (kind, name), kind=kind, s=s, pair=pair, e=e, rho=rho))
    for kind, e in (('sqrt', -mp.mpf(1)/2), ('log', 0)):
        cases.append(dict(name='%s -0.13' % kind, kind=kind, s=-mp.mpf('0.13'), pair=False, e=e, rho=mp.mpf('0.13')))
    cases.append(dict(name='sqrt -0.10 + pole +0.30', kind='sqrt', s=-rho, pair=False, e=-mp.mpf(1)/2, rho=rho,
                      extra=lambda u: 2/(1 - u/mp.mpf('0.3')), extra_pole=mp.mpf('0.3')))
    return cases


def run_planted_center(circles, sigma, K, scale, mutate=None, verbose=True, tol_s=0.01, tol_e=0.15, **kw):
    """circles: [(c, r, M)]. Every case that is analytic on the disc is run on every circle. Returns (npass, ntotal, rows)."""
    npass = ntot = 0
    rows = []
    for (c, r, M) in circles:
        for case in planted_cases_center():
            if not case_ok_for_center(case, c, r):
                continue
            fs = sample_case_center(case, c, r, M, sigma, mutate=mutate)
            b = cauchy([(r, M, fs)], K)[0]
            res = da_singularity(b, scale, origin_s=-c, **kw)
            ok, msg = check_case_center(res, case, c, tol_s, tol_e)
            npass += ok; ntot += 1
            rows.append((c, r, case['name'], ok, msg))
            if verbose:
                print('  c=%s r=%s  %-26s %s  %s' % (mp.nstr(c, 3), mp.nstr(r, 3), case['name'], 'ok  ' if ok else 'FAIL', msg), flush=True)
    return npass, ntot, rows


if __name__ == '__main__':
    mp.mp.dps = DPS
    opt = lambda name, d: next((x.split('=', 1)[1] for x in sys.argv if x.startswith('--%s=' % name)), d)
    if opt('centers', None):
        cl = [(mp.mpf(t.split(':')[0]), mp.mpf(t.split(':')[1]), int(t.split(':')[2])) for t in opt('centers', '').split(',')]
        npass, ntot, _ = run_planted_center(cl, mp.mpf(opt('sigma', '1e-32')), int(opt('K', '40')), float(opt('scale', '0.15')),
                                            mutate=opt('mutate', None), tol_s=float(opt('tol', '0.01')),
                                            Lmax=int(opt('Lmax', '4')), depth=int(opt('depth', '2')),
                                            tol=float(opt('ctol', '0.02')), frac=float(opt('frac', '0.35')))
        if opt('mutate', None):
            print('mutated plant (%s): %d of %d cases passed' % (opt('mutate', None), npass, ntot), '-> control', 'fires' if npass == 0 else 'DOES NOT FIRE')
            sys.exit(0 if npass == 0 else 1)
        print('planted test (centers): %d of %d cases pass' % (npass, ntot), 'passes' if npass == ntot else 'FAILS')
        sys.exit(0 if npass == ntot else 1)
    circles = [(mp.mpf(t.split(':')[0]), int(t.split(':')[1])) for t in opt('circles', '0.04:48,0.06:48').split(',')]
    sigma = mp.mpf(opt('sigma', '1e-32'))
    K = int(opt('K', '36'))
    scale = float(opt('scale', '0.1'))
    mut = opt('mutate', None)
    Lmax, depth = int(opt('Lmax', '4')), int(opt('depth', '2'))
    ok, res = run_planted(circles, sigma, K, scale, mutate=mut, tol_s=float(opt('tol', '0.01')), Lmax=Lmax, depth=depth)
    npass = sum(1 for _, o, _ in res if o)
    if mut:
        # every mutated case must fail
        print('mutated plant (%s): %d of %d cases passed' % (mut, npass, len(res)), '-> control', 'fires' if npass == 0 else 'DOES NOT FIRE')
        sys.exit(0 if npass == 0 else 1)
    print('planted test: %d of %d cases pass' % (npass, len(res)), 'passes' if ok else 'FAILS')
    sys.exit(0 if ok else 1)
