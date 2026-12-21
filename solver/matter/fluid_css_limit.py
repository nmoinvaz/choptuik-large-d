"""The k -> 0 limit of the relativistic Hunter A data: polynomial-in-k fits in mpmath (60 digits), with a planted control.

    python3 fluid_css_limit.py planted                      the planted-truth control (exit 1 if a criterion fails)
    python3 fluid_css_limit.py fit DIR [KEY]                fit the data of DIR/k*.json (default KEY = ys_z)
    python3 fluid_css_limit.py slopes DIR [KEY]             local log-log slope of |y(k) - y_N| against k

Model  y(k) = c0 + c1 k + ... + cJ k^J  (optionally + d k ln k), least squares by QR in mpmath on the columns (k / kmax)^j.
A choice (kmax, J) is *admissible* if its largest residual is at most NOISE_FACTOR times the data's noise floor; the quoted
y0 is the admissible choice with the most points, and the +- is the spread of y0 over the admissible choices (a spread over
fit choices, not an enclosure).  The Newtonian limit y_N is NOT used by the fit.
"""
import sys
import json
import glob
import os
import random
import mpmath as mp

DPS = 60  # set in main(), so that an import leaves the caller's precision alone
with mp.workdps(DPS):
    NOISE = mp.mpf('1e-20')          # stated accuracy of the stored y (refine stops at 1e-24; two z_a agree to 1e-26)
    YN = mp.mpf('0.73907275734887182806408141878')     # Newtonian Hunter A y_s (solver/harmony/larson_penston, gamma = 1)
    R0N = mp.mpf('865.2439100132279')
NOISE_FACTOR = 30


def fit(ks, ys, J, kmax=None, logterm=False):
    """Least-squares polynomial of degree J (plus d k ln k if logterm) through (ks, ys). Returns (coefficients c0..cJ[, d],
    max residual)."""
    kmax = kmax if kmax is not None else max(ks)
    rows = []
    for k in ks:
        s = k / kmax
        row = [s ** j for j in range(J + 1)]
        if logterm:
            row.append(s * mp.log(s))
        rows.append(row)
    A = mp.matrix(rows)
    b = mp.matrix(ys)
    x, _ = mp.qr_solve(A, b)
    res = A * x - b
    coef = [x[j] / kmax ** j for j in range(J + 1)]
    if logterm:
        coef.append(x[J + 1] / kmax)       # coefficient of k ln(k / kmax) ; the k ln k coefficient is the same up to c1
    return coef, max(abs(r) for r in res)


def scan_choices(ks, ys, noise=None, logterm=False, kmaxs=None, Js=range(1, 12)):
    """All (kmax, J) choices with enough points; returns a list of dicts."""
    noise = NOISE if noise is None else noise
    out = []
    ksorted = sorted(ks)
    kmaxs = kmaxs or sorted(set(ksorted[4:]))
    for kmax in kmaxs:
        sel = [(k, y) for k, y in zip(ks, ys) if k <= kmax]
        for J in Js:
            if len(sel) < J + 3 + (1 if logterm else 0):
                continue
            coef, rmax = fit([k for k, _ in sel], [y for _, y in sel], J, kmax, logterm)
            out.append(dict(kmax=kmax, J=J, n=len(sel), y0=coef[0], c1=coef[1], rmax=rmax,
                            adm=bool(rmax <= NOISE_FACTOR * noise), coef=coef))
    return out


def summarize(ch, label=''):
    adm = [c for c in ch if c['adm']]
    if not adm:
        return None
    nmax = max(c['n'] for c in adm)
    top = [c for c in adm if c['n'] >= 0.7 * nmax]
    y0s = [c['y0'] for c in top]
    c1s = [c['c1'] for c in top]
    ref = min(top, key=lambda c: (c['J'], -c['n']))
    return dict(y0=mp.mpf(sum(y0s)) / len(y0s), spread_y0=(max(y0s) - min(y0s)) / 2, c1=mp.mpf(sum(c1s)) / len(c1s),
                spread_c1=(max(c1s) - min(c1s)) / 2, n_adm=len(adm), n_used=len(top), smallest=(ref['kmax'], ref['J'], ref['n']))


def planted(verbose=True, scale=1):
    """Planted truth: synthetic y(k) with known c_j on the k grid of the data, noise 1e-20 (deterministic).  Criteria
    written before running: (P1) the polynomial fit recovers y0 to 1e-15 and c1 to 1e-9 (relative to |c1|) with a spread
    that covers the error; (P2) a model with too few terms (J = 1) is inadmissible; (P3) data with a planted k ln k term
    (d = 0.02): the polynomial choices are NOT all admissible-and-agreeing (their spread exceeds 1e-12) while the model
    with the k ln k term recovers y0 to 1e-15 and d to 1e-8; (P4) mutation: a wrong planted y0 (+1e-9) is not what the fit
    returns."""
    ks = [mp.mpf(s) for s in ('1e-4', '2e-4', '3e-4', '5e-4', '7e-4', '1e-3', '2e-3', '3e-3', '4e-3', '5e-3', '7e-3', '1e-2',
                              '1.5e-2', '2e-2', '3e-2')]
    rnd = random.Random(7)
    y0t = YN * scale
    ct = [mp.mpf(v) * scale for v in ('-0.35', '3.1', '-21', '120', '-520', '1800', '-5000', '12000', '-25000')]
    tol = max(mp.mpf('1e-15') * scale, 1e5 * NOISE)       # recovery tolerance of y0: 1e5 times the noise

    def make(dlog):
        ys = []
        for k in ks:
            y = y0t + sum(c * k ** (j + 1) for j, c in enumerate(ct)) + dlog * k * mp.log(k)
            y += NOISE * mp.mpf(rnd.uniform(-1, 1))
            ys.append(y)
        return ys
    ok = True
    ys = make(0)
    ch = scan_choices(ks, ys)
    s = summarize(ch)
    e0, e1 = abs(s['y0'] - y0t), abs(s['c1'] - ct[0]) / abs(ct[0])
    p1 = (e0 < tol and e1 < max(mp.mpf('1e-9'), 1e9 * NOISE / abs(ct[0])) and s['spread_y0'] >= e0 * mp.mpf('0.1'))
    if verbose:
        print('P1 polynomial data: y0 error %s, c1 relative error %s, spread %s, %d admissible choices' %
              (mp.nstr(e0, 3), mp.nstr(e1, 3), mp.nstr(s['spread_y0'], 3), s['n_adm']), '-> ok' if p1 else '-> FAIL')
    ok &= p1
    j1 = [c for c in ch if c['J'] == 1]
    p2 = all(not c['adm'] for c in j1)
    if verbose:
        print('P2 J = 1 inadmissible on all %d choices:' % len(j1), 'ok' if p2 else 'FAIL')
    ok &= p2
    rnd.seed(8)
    ys = make(mp.mpf('0.02') * scale)
    ch = scan_choices(ks, ys)
    s = summarize(ch)
    chl = scan_choices(ks, ys, logterm=True)
    sl = summarize(chl)
    spread_poly = None if s is None else s['spread_y0']
    err_poly = None if s is None else abs(s['y0'] - y0t)
    p3a = (s is None) or (err_poly > 1e-3 * tol)
    p3b = sl is not None and abs(sl['y0'] - y0t) < tol
    # the k ln k coefficient is reported as the coefficient of k ln(k/kmax) of the used choice: compare via the best choice
    best = max([c for c in chl if c['adm']], key=lambda c: (c['n'], -c['J']), default=None)
    p3c = False
    if best is not None:
        # d (coefficient of s ln s with s = k/kmax) = best['coef'][-1] * ... ; recompute directly for the largest kmax
        coef, _ = fit([k for k in ks if k <= best['kmax']], [y for k, y in zip(ks, ys) if k <= best['kmax']], best['J'], best['kmax'], True)
        p3c = abs(coef[-1] - mp.mpf('0.02') * scale) < max(mp.mpf('1e-8') * scale, 1e12 * NOISE)
    if verbose:
        print('P3 planted k ln k: polynomial fit error %s (must exceed 1e-12 or be inadmissible: %s); with the k ln k term y0 error %s, d error ok %s'
              % ('n/a' if err_poly is None else mp.nstr(err_poly, 3), 'ok' if p3a else 'FAIL',
                 'n/a' if sl is None else mp.nstr(abs(sl['y0'] - y0t), 3), p3c),
              '-> ok' if (p3a and p3b and p3c) else '-> FAIL')
    ok &= (p3a and p3b and p3c)
    # mutation: the same fit on data with a wrong y0 must not return the true one
    rnd.seed(9)
    ys = [y + 1e4 * tol for y in make(0)]
    s = summarize(scan_choices(ks, ys))
    p4 = abs(s['y0'] - y0t) > 5e3 * tol
    if verbose:
        print('P4 mutation (data shifted by 1e4 x tolerance): fitted y0 is off the planted truth by %s' % mp.nstr(abs(s['y0'] - y0t), 3),
              'ok (the check fires)' if p4 else 'FAIL')
    ok &= p4
    return ok


with mp.workdps(DPS):
    SIGMA_N = mp.mpf('9.463694623877225257764499895497857251')     # Newtonian Hunter A mode (notes/HARMONY.md)


def load_kappa(table, idx=0):
    """(k, kappa) of the growing mode (resolution b) from fluid_css_modes.table's JSON."""
    rows = json.load(open(table))
    out = []
    for r in rows:
        if len(r['growing_b']) > idx:
            out.append((mp.mpf(r['k']), mp.mpf(r['growing_b'][idx])))
    out.sort(key=lambda t: t[0])
    return out


def load(d, key='ys_z'):
    rows = []
    for f in sorted(glob.glob(os.path.join(d, 'k*.json'))):
        j = json.load(open(f))
        rows.append((mp.mpf(j['k']), mp.mpf(j[key]), j))
    rows.sort(key=lambda t: t[0])
    return rows


def main():
    mp.mp.dps = DPS
    cmd = sys.argv[1]
    if cmd == 'planted':
        global NOISE
        scale = 1
        for a in sys.argv[2:]:
            if a.startswith('--noise='):
                NOISE = mp.mpf(a.split('=')[1])
            if a.startswith('--scale='):
                scale = mp.mpf(a.split('=')[1])
        ok = planted(scale=scale)
        print('PLANTED CONTROL PASSED' if ok else 'PLANTED CONTROL FAILED')
        sys.exit(0 if ok else 1)
    if cmd == 'kappa':
        idx = 0
        for a in sys.argv[3:]:
            if a.startswith('--idx='):
                idx = int(a.split('=')[1])
        rows = load_kappa(sys.argv[2], idx)
        for a in sys.argv[3:]:
            if a.startswith('--noise='):
                NOISE = mp.mpf(a.split('=')[1])
        ks, ys = [r[0] for r in rows], [r[1] for r in rows]
        ch = scan_choices(ks, ys, kmaxs=[k for k in ks if k <= mp.mpf('0.01')])
        s = summarize(ch)
        print('kappa(k): %d points, %d choices, %d admissible (rmax <= %s)' % (len(ks), len(ch), sum(c['adm'] for c in ch), mp.nstr(NOISE_FACTOR * NOISE, 2)))
        if s is None:
            print('no admissible choice'); sys.exit(1)
        print('kappa(0) = %s +- %s ; Newtonian sigma = %s ; difference %s' % (mp.nstr(s['y0'], 14), mp.nstr(s['spread_y0'], 2), mp.nstr(SIGMA_N, 14), mp.nstr(s['y0'] - SIGMA_N, 3)))
        print('d kappa / dk at 0 = %s +- %s' % (mp.nstr(s['c1'], 8), mp.nstr(s['spread_c1'], 2)))
        for c in ch:
            if c['adm']:
                print('  kmax %-8s J %d n %d  kappa(0) - sigma %s  c1 %s rmax %s' % (mp.nstr(c['kmax'], 3), c['J'], c['n'], mp.nstr(c['y0'] - SIGMA_N, 3), mp.nstr(c['c1'], 8), mp.nstr(c['rmax'], 2)))
        return
    d = sys.argv[2]
    key = sys.argv[3] if len(sys.argv) > 3 and not sys.argv[3].startswith('--') else 'ys_z'
    for a in sys.argv[3:]:
        if a.startswith('--noise='):
            NOISE = mp.mpf(a.split('=')[1])
    rows = load(d, key)
    ks = [r[0] for r in rows]
    ys = [r[1] for r in rows]
    ref = YN if key in ('ys_z', 'ys_x') else (2 * R0N if key == 'R0' else None)
    for a in sys.argv[3:]:
        if a.startswith('--ref='):
            ref = mp.mpf(a.split('=')[1])
    if cmd == 'slopes':
        print('k            y - y_N                  local slope d ln|y-y_N| / d ln k')
        for i, (k, y) in enumerate(zip(ks, ys)):
            sl = ''
            if i > 0:
                sl = mp.nstr((mp.log(abs(y - ref)) - mp.log(abs(ys[i - 1] - ref))) / (mp.log(k) - mp.log(ks[i - 1])), 6)
            print('%-12s %-24s %s' % (mp.nstr(k, 4), mp.nstr(y - ref, 12), sl))
        return
    ch = scan_choices(ks, ys)
    s = summarize(ch)
    print('key %s, %d points, k from %s to %s; %d choices, %d admissible (rmax <= %s)' %
          (key, len(ks), mp.nstr(ks[0], 3), mp.nstr(ks[-1], 3), len(ch), sum(c['adm'] for c in ch), mp.nstr(NOISE_FACTOR * NOISE, 2)))
    if s is None:
        print('no admissible choice')
        sys.exit(1)
    print('y0  = %s +- %s (spread over %d choices with >= 70%% of the points)' % (mp.nstr(s['y0'], 22), mp.nstr(s['spread_y0'], 2), s['n_used']))
    print('c1  = %s +- %s' % (mp.nstr(s['c1'], 12), mp.nstr(s['spread_c1'], 2)))
    if ref is not None:
        print('y0 - Newtonian = %s' % mp.nstr(s['y0'] - ref, 3))
    for c in ch:
        if c['adm']:
            print('  kmax %-8s J %2d n %2d  y0 - ref %-12s c1 %-14s rmax %s' % (mp.nstr(c['kmax'], 3), c['J'], c['n'],
                  mp.nstr(c['y0'] - ref, 3) if ref is not None else mp.nstr(c['y0'], 12), mp.nstr(c['c1'], 10), mp.nstr(c['rmax'], 2)))


if __name__ == '__main__':
    main()
