"""Controls of lpath.py: the path follower on planted 2 x 2 families with a known collision, a known true crossing and a known
avoided crossing of real eigenvalues.  The follower is the real one (lpath.eigpairs, lpath.predict, lpath.select); only the pencil
is planted.  Each check can fail: --mutate=a_shift (the collision moved by 0.01 in the matrix, not in the expectation),
--mutate=c_e (the coupling of the avoided crossing 10% too large), --mutate=nearest0 (the tracker without a predictor follows the nearest
eigenvalue of the last point: it must swap branches at the true crossing), --mutate=overlap_off (a tracker that takes the larger
eigenvalue: it must leave the branch).
  lpath_controls.py [--mutate=...]     exit 0 when every check of the unmutated run passes (and, for a mutation, exit 1 when it fires)
  lpath_controls.py selftest           runs every mutation and exits 0 only if each fires the check it should
"""
import os, sys, json, argparse, subprocess
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import lpath as lp

A0, T0 = 0.5, 0.2371           # family (a): eigenvalues A0 +- sqrt(t - T0), collision at (T0, A0)
E_C = 0.01                     # family (c): coupling, minimum gap 2 E_C at t = 1/4


def fam_a(t, shift=0.0):
    # B^-1 A = [[a, 1], [t - t0, a]] with B = diag(1, 2)
    return np.array([[A0, 1.0], [2.0 * (t - T0 - shift), 2.0 * A0]]), np.diag([1.0, 2.0])


def fam_b(t):
    return np.diag([t, 1.0 - 3.0 * t]), np.eye(2)                 # true crossing at t = 1/4


def fam_c(t, e=E_C):
    return np.array([[t, e], [e, 1.0 - 3.0 * t]]), np.eye(2)      # avoided crossing, lam = ((1-2t) +- sqrt((4t-1)^2 + 4 e^2)) / 2


def follow(fn, ts, lam0, tracking='overlap', window=0.5):
    """the real tracker's selection on a planted pencil.  Returns (points, stop reason or None)."""
    pts = []
    prev_v = None
    hist = []
    for t in ts:
        A, B = fn(t)
        w, V = lp.eigpairs(A, B)
        if prev_v is None:
            j = int(np.argmin(np.abs(w - lam0)))
        else:
            pred = hist[-1][1] if tracking == 'nearest0' else lp.predict(hist, t)
            if tracking == 'larger':
                j = int(np.argmax(w.real))
            else:
                j, ov, jn, why = lp.select(w, V, prev_v, pred, window, tracking)
                if why:
                    return pts, why
        lam = w[j]
        if abs(lam.imag) > 1e-9:
            return pts, f'eigenvalue is complex at t = {t}'
        others = np.delete(w, j)
        pts.append((t, float(lam.real), float(np.abs(others - lam).min())))
        prev_v = V[:, j]
        hist.append((t, float(lam.real)))
    return pts, None


def bisect_collision(fn, t_good, t_bad, n=60):
    """t where the pair of real eigenvalues becomes complex, and the common value there"""
    for _ in range(n):
        tm = 0.5 * (t_good + t_bad)
        w, _ = lp.eigpairs(*fn(tm))
        if np.abs(w.imag).max() < 1e-12:
            t_good = tm
        else:
            t_bad = tm
    w, _ = lp.eigpairs(*fn(t_good))
    return 0.5 * (t_good + t_bad), float(w.real.mean())


def min_gap(fn, lo, hi, branch_upper=True, it=80):
    """golden-section minimum of the gap between the two real eigenvalues on [lo, hi]"""
    g = lambda t: abs(np.diff(np.sort(lp.eigpairs(*fn(t))[0].real))[0])
    r = (np.sqrt(5) - 1) / 2
    a, b = lo, hi
    c, d = b - r * (b - a), a + r * (b - a)
    for _ in range(it):
        if g(c) < g(d):
            b, d = d, c; c = b - r * (b - a)
        else:
            a, c = c, d; d = a + r * (b - a)
    t = 0.5 * (a + b)
    return t, g(t)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('cmd', nargs='?', default='run')
    ap.add_argument('--mutate', default='')
    a = ap.parse_args()
    if a.cmd == 'selftest':
        ok = True
        print('unmutated:', end=' ', flush=True)
        r0 = subprocess.run([sys.executable, os.path.join(HERE, 'lpath_controls.py')], capture_output=True, text=True)
        print('exit', r0.returncode); ok &= r0.returncode == 0
        for mut, want in (('a_shift', 'A1'), ('c_e', 'C1'), ('nearest0', 'B1'), ('larger', 'B1')):
            r = subprocess.run([sys.executable, os.path.join(HERE, 'lpath_controls.py'), f'--mutate={mut}'], capture_output=True, text=True)
            fired = [ln for ln in r.stdout.splitlines() if ln.startswith('FAIL') and want in ln]
            print(f'--mutate={mut}: exit {r.returncode}, fired {len(fired)} x {want}')
            ok &= (r.returncode == 1 and len(fired) > 0)
        print('ALL CONTROLS FIRE AS EXPECTED' if ok else 'A CONTROL DID NOT BEHAVE AS REQUIRED')
        sys.exit(0 if ok else 1)
    res = []

    def chk(name, ok, note):
        res.append(bool(ok))
        print(('PASS ' if ok else 'FAIL ') + name + ': ' + note, flush=True)

    mut = a.mutate
    # ---- (a) branch point: lam = a +- sqrt(t - t0); follow the upper branch from t = 1 down in steps of 0.01
    shift = 0.01 if mut == 'a_shift' else 0.0
    ts = [1.0 - 0.01 * i for i in range(100)]
    pts, why = follow(lambda t: fam_a(t, shift), ts, A0 + np.sqrt(1 - T0 - shift))
    ok_stop = why is not None and 'complex' in why
    t_good = pts[-1][0]
    tb, lb = bisect_collision(lambda t: fam_a(t, shift), t_good, t_good - 0.01)
    chk('A1 collision located', ok_stop and abs(tb - T0) < 1e-6 and abs(lb - A0) < 1e-6,
        f'tracker stopped: {why}; bisected t* = {tb:.10f} (planted {T0}), lam* = {lb:.8f} (planted {A0}); '
        f'|dt| = {abs(tb - T0):.1e}, |dlam| = {abs(lb - A0):.1e}')
    # ---- (b) true crossing at t = 1/4 (decoupled); follow branch 1 (lam = t) from t = 1 down, step 0.0137 (not on the crossing)
    ts = [1.0 - 0.0137 * i for i in range(73)]
    trk = 'nearest0' if mut == 'nearest0' else ('larger' if mut == 'larger' else 'overlap')
    pts, why = follow(fam_b, ts, 1.0, trk)
    dev = max(abs(l - t) for t, l, g in pts) if pts else np.inf
    chk('B1 branch kept through the true crossing', why is None and len(pts) == len(ts) and dev < 1e-12,
        f'tracker {trk}: {len(pts)} points, stop {why}, max |lam - t| = {dev:.1e}; end value {pts[-1][1]:.6f} at t = {pts[-1][0]:.6f} '
        f'(branch 1 {pts[-1][0]:.6f}, branch 2 {1 - 3 * pts[-1][0]:.6f})')
    gmin = min(g for t, l, g in pts)
    chk('B2 gap monitor sees the crossing', gmin < 0.05, f'smallest gap on the grid {gmin:.3e} (the lines meet at t = 1/4)')
    # ---- (c) avoided crossing, gap 2e at t = 1/4; follow the adiabatic (upper) branch
    e = E_C * (1.1 if mut == 'c_e' else 1.0)
    fn = lambda t: fam_c(t, e)
    lam_up = lambda t: ((1 - 2 * t) + np.sqrt((4 * t - 1) ** 2 + 4 * E_C ** 2)) / 2
    ts = [1.0 - 0.0005 * i for i in range(1801)]                  # a step small against the width of the avoided crossing
    pts, why = follow(fn, ts, ((1 - 2.0) + np.sqrt(9 + 4 * e ** 2)) / 2)
    # a coarse step (0.0137) rotates the eigenvector by more than the tracker allows: its own alarm (overlap < 0.9) must fire
    _, why_coarse = follow(fn, [1.0 - 0.0137 * i for i in range(73)], ((1 - 2.0) + np.sqrt(9 + 4 * e ** 2)) / 2)
    chk('C3 coarse step through the avoided crossing raises the overlap alarm', why_coarse is not None and 'overlap' in why_coarse,
        f'step 0.0137: {why_coarse}')
    tm, gm = min_gap(fn, 0.15, 0.35)
    dev = max(abs(l - ((1 - 2 * t) + np.sqrt((4 * t - 1) ** 2 + 4 * e ** 2)) / 2) for t, l, g in pts) if pts else np.inf
    chk('C1 avoided crossing: minimum gap', why is None and abs(gm - 2 * E_C) < 1e-8 and abs(tm - 0.25) < 1e-6,
        f'tracker stop {why}; branch kept to {dev:.1e}; minimum gap {gm:.10f} at t = {tm:.8f} (planted {2 * E_C} at 0.25)')
    chk('C2 avoided crossing: no collision', why is None, 'the tracked eigenvalue stays real through the minimum gap')
    allok = all(res)
    print('PLANTED CONTROLS PASS' if allok else ('PLANTED CONTROL FIRED' if mut else 'PLANTED CONTROLS FAILED'))
    sys.exit(0 if allok else 1)


if __name__ == '__main__':
    main()
