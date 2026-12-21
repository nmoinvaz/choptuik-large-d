"""The k -> 0 limit of the Hunter A and B growing modes from the zeros of the determinant W(kappa) (fluid_css_det.py), and the fit.

    python3 fluid_css_limit_det.py zeros OUT.csv RES FILE.json [FILE.json ...]   real zeros of W~ with Re kappa in (0.3, 75), one CSV row per file
    python3 fluid_css_limit_det.py fit ZEROS.csv A|B [--logterm]                 fits of the zeros of A (1 mode) or B (2 modes) in k
    python3 fluid_css_limit_det.py planted                                       planted-truth control of the fit (exit 1 if a criterion fails)

The fit is fluid_css_limit.py's (mpmath QR in 60 digits, admissible choices, spread over choices).  The Newtonian values are not used by the fit.
"""
import sys
import csv
import json
import numpy as np
import mpmath as mp
import fluid_css_limit as fl
mp.mp.dps = fl.DPS

SIGMA_A = mp.mpf('9.463694623877225257764499895497857251')
SIGMA_B = (mp.mpf('5.48799'), mp.mpf('57.3887'))        # notes/HARMONY.md (larson_penston/pert.py): 6 and 6 digits


def zeros(out, res, files):
    import fluid_css_det as fd
    import fluid_css_count as cnt
    from fluid_css_core import use_precision
    use_precision()
    from scipy.optimize import brentq
    rows = []
    for f in files:
        sol = json.load(open(f))
        m, _ = fd.build_model(f, res, None, 80.0)
        poles = m.poles(400)
        a, b = 0.3, 75.0
        box = cnt.Box(m, a, b, 1.0, poles, [], [])
        n = 1500
        ks = np.linspace(a, b, n)
        u, l, _, _ = box.tilde(ks.astype(complex))
        lref = max(l)
        sg = u.real * np.exp(l - lref)
        bad = np.abs(u.imag) > 1e-6 * np.abs(u.real).clip(1e-300)
        zs = []
        for i in range(n - 1):
            if not bad[i] and not bad[i + 1] and u.real[i] * u.real[i + 1] < 0:
                def g(x):
                    uu, ll, _, _ = box.tilde(np.array([x + 0j]))
                    return float(uu[0].real * np.exp(ll[0] - lref))
                zs.append(brentq(g, ks[i], ks[i + 1], xtol=1e-14, rtol=1e-14))
        row = dict(k=sol['k'][:12], res=res, nz=len(zs), zeros=';'.join('%.12f' % z for z in zs), file=f.split('/')[-1], npoles_re_pos=int(sum(p > 0.02 for p in poles)))
        print(json.dumps(row), flush=True)
        rows.append(row)
        wh = False
        try:
            open(out).close()
        except FileNotFoundError:
            wh = True
        with open(out, 'a', newline='') as fh:
            w = csv.DictWriter(fh, fieldnames=list(row.keys()))
            if wh:
                w.writeheader()
            w.writerow(row)


def load_zeros(path, which):
    """(k, zero) for the growing modes other than the time translation (zero 1.0): A: the first, B: the first or the second."""
    out = []
    for r in csv.DictReader(open(path)):
        zs = [float(z) for z in r['zeros'].split(';') if z]
        zs = [z for z in zs if abs(z - 1.0) > 1e-6]
        out.append((mp.mpf(r['k']), zs))
    out.sort(key=lambda t: t[0])
    return out


def run_fit(ks, ys, noise, kmaxs=None, logterm=False):
    fl.NOISE = mp.mpf(noise)
    ch = fl.scan_choices(ks, ys, kmaxs=kmaxs, logterm=logterm, Js=range(1, 7))
    return ch, fl.summarize(ch)


def planted():
    """Planted truth (criteria written before running): synthetic kappa(k) = kappa_N + c1 k + ... + c4 k^4 on the k values of the data
    with uniform noise of size NOISE.  P1: the fit returns kappa_N within 3 x the spread and 1e-6 absolute; P2: a polynomial with too
    few terms (J = 1) is inadmissible; P3: with a planted k ln k term (d = 3) the polynomial fit is off by more than its spread (the
    log-term fit recovers kappa_N); P4: data shifted by 1e-3 gives a result off the truth by about 1e-3 (the check fires)."""
    import random
    ks = [mp.mpf(s) for s in ('0.001', '0.002', '0.003', '0.004', '0.005', '0.007', '0.01', '0.015', '0.02')]
    noise = mp.mpf('1e-9')
    rnd = random.Random(11)
    y0 = SIGMA_A
    ct = [mp.mpf(v) for v in ('-20', '180', '-1500', '9000')]

    def make(d, shift=0):
        return [y0 + sum(c * k ** (j + 1) for j, c in enumerate(ct)) + d * k * mp.log(k) + shift + noise * mp.mpf(rnd.uniform(-1, 1)) for k in ks]
    ok = True
    ch, s = run_fit(ks, make(0), noise)
    e = abs(s['y0'] - y0) if s else None
    p1 = s is not None and e < max(3 * s['spread_y0'], mp.mpf('1e-6')) and e < mp.mpf('1e-6')
    print('P1 polynomial data: kappa_N error %s, spread %s, %d admissible choices -> %s' % (mp.nstr(e, 3) if s else 'n/a', mp.nstr(s['spread_y0'], 3) if s else 'n/a', len([c for c in ch if c['adm']]), 'ok' if p1 else 'FAIL'))
    ok &= p1
    j1 = [c for c in ch if c['J'] == 1]
    p2 = all(not c['adm'] for c in j1)
    print('P2 J = 1 inadmissible on all %d choices: %s' % (len(j1), 'ok' if p2 else 'FAIL'))
    ok &= p2
    ys = make(mp.mpf(3))
    ch, s = run_fit(ks, ys, noise)
    chl, sl = run_fit(ks, ys, noise, logterm=True)
    ep = None if s is None else abs(s['y0'] - y0)
    p3 = (s is None or ep > 3 * s['spread_y0']) and sl is not None and abs(sl['y0'] - y0) < mp.mpf('1e-5')
    print('P3 planted k ln k (d = 3): polynomial fit error %s (spread %s); with the log term %s -> %s' % (mp.nstr(ep, 3) if ep is not None else 'no admissible choice', mp.nstr(s['spread_y0'], 3) if s else 'n/a', mp.nstr(abs(sl['y0'] - y0), 3) if sl else 'n/a', 'ok' if p3 else 'FAIL'))
    ok &= p3
    ch, s = run_fit(ks, make(0, shift=mp.mpf('1e-3')), noise)
    p4 = s is not None and abs(abs(s['y0'] - y0) - mp.mpf('1e-3')) < mp.mpf('1e-5')
    print('P4 mutation (data shifted by 1e-3): fitted kappa_N is off by %s -> %s' % (mp.nstr(abs(s['y0'] - y0), 3) if s else 'n/a', 'ok (the check fires)' if p4 else 'FAIL'))
    ok &= p4
    return ok


if __name__ == '__main__':
    cmd = sys.argv[1]
    if cmd == 'planted':
        ok = planted()
        print('PLANTED CONTROL %s' % ('PASSED' if ok else 'FAILED'))
        sys.exit(0 if ok else 1)
    if cmd == 'zeros':
        zeros(sys.argv[2], sys.argv[3], sys.argv[4:])
    elif cmd == 'fit':
        data = load_zeros(sys.argv[2], sys.argv[3])
        logterm = '--logterm' in sys.argv
        noise = '1e-9'
        for a in sys.argv:
            if a.startswith('--noise='):
                noise = a.split('=')[1]
        kmaxs = [mp.mpf(x) for x in [a.split('=')[1] for a in sys.argv if a.startswith('--kmax=')]] or None
        idxs = (0,) if sys.argv[3] == 'A' else (0, 1)
        for idx in idxs:
            ks = [k for k, zs in data if len(zs) > idx]
            ys = [zs[idx] for k, zs in data if len(zs) > idx]
            ref = SIGMA_A if sys.argv[3] == 'A' else SIGMA_B[idx]
            ch, s = run_fit(ks, [mp.mpf(y) for y in ys], noise, kmaxs, logterm)
            print('%s mode %d: %d points, %d choices, %d admissible' % (sys.argv[3], idx, len(ks), len(ch), len([c for c in ch if c['adm']])))
            if s is None:
                print('  no admissible choice'); continue
            print('  kappa(0) = %s +- %s (spread over admissible choices); Newtonian %s; difference %s' % (mp.nstr(s['y0'], 12), mp.nstr(s['spread_y0'], 2), mp.nstr(ref, 10), mp.nstr(s['y0'] - ref, 3)))
            print('  d kappa / dk at 0 = %s +- %s ; smallest choice (kmax, J, n) = %s' % (mp.nstr(s['c1'], 8), mp.nstr(s['spread_c1'], 2), s['smallest']))
    else:
        raise SystemExit('unknown command')
