"""Argument-principle count of the zeros of an analytic function f(lam) in a rectangle, and its planted-zero test.

The method of notes/MODE_COUNT.md section 2, for one function: the phase of f is followed around the boundary; every
edge starts on a grid of spacing h0 and an interval is bisected until its wrapped phase step is at most `tol`
(pi/4) and its length times the local scale |d ln f| / h (on the interval and 3 intervals each side) is at most
`alias` (pi/2), so that whole turns cannot hide between samples (the alias rule). A wrapped step is always
below pi, so a winding that comes out an integer proves nothing by itself; the resolution rule does.

    python3 ks_winding.py            planted-zero test (seconds); exit 1 if any case miscounts
    python3 ks_winding.py --controls the test and two mutations: exit 0 only if the test passes and each mutation fails
        --mutate=flat  drops the alias rule (the old rule) and must miscount at least one case
        --mutate=drop  evaluates f without one planted zero and must miscount at least one case

Planted function: f(lam) = prod (lam - z_k) exp(a lam + b lam^2) with known zeros z_k, a growth like the real
determinants', and cases that put zeros close to an edge, in close pairs and in rows along an edge. Pass criterion,
fixed before running: the winding equals the number of planted zeros inside the rectangle, in every case.
"""
import cmath
import math
import random
import sys

TOL = math.pi/4
ALIAS = math.pi/2


def wrap(a):
    return (a + math.pi) % (2*math.pi) - math.pi


def edge_phase(f, p0, p1, h0=0.4, tol=TOL, alias=ALIAS, use_alias=True, maxit=60):
    """Unwrapped phase change of f along the segment p0 -> p1 and the number of evaluations."""
    L = abs(p1 - p0)
    n = max(2, math.ceil(L/h0))
    ts = [i/n for i in range(n + 1)]
    cache = {}

    def val(t):
        if t not in cache:
            cache[t] = f(p0 + (p1 - p0)*t)
        return cache[t]

    for _ in range(maxit):
        if hasattr(f, 'batch'):      # f.batch(points) -> values: evaluates the missing points of a pass in one call
            miss = [t for t in ts if t not in cache]
            for t, x in zip(miss, f.batch([p0 + (p1 - p0)*t for t in miss]) if miss else []):
                cache[t] = x
        v = [val(t) for t in ts]
        lg = [cmath.log(x) if x != 0 else complex(-745, 0) for x in v]
        m = len(ts) - 1
        steps = [wrap(cmath.phase(v[i + 1]) - cmath.phase(v[i])) for i in range(m)]
        dlnf = [abs(complex(lg[i + 1].real - lg[i].real, steps[i])) for i in range(m)]
        hs = [(ts[i + 1] - ts[i])*L for i in range(m)]
        bad = []
        for i in range(m):
            if abs(steps[i]) > tol:
                bad.append(i)
            elif use_alias:
                lo, hi = max(0, i - 3), min(m, i + 4)
                scale = max(dlnf[j]/hs[j] for j in range(lo, hi))
                if hs[i]*scale > alias:
                    bad.append(i)
        if not bad:
            edge_phase.hmin = min(hs)
            return sum(steps), len(cache)
        new = sorted(set(ts + [(ts[i] + ts[i + 1])/2 for i in bad]))
        ts = new
    raise RuntimeError('edge not resolved')


def winding(f, a, b, c, d, **kw):
    """Winding number of f around the rectangle Re in [a, b], Im in [c, d] (counterclockwise)."""
    pts = [complex(a, c), complex(b, c), complex(b, d), complex(a, d), complex(a, c)]
    tot, nev = 0.0, 0
    winding.hmin = float('inf')      # finest edge step of the last call
    for p, q in zip(pts[:-1], pts[1:]):
        ph, ne = edge_phase(f, p, q, **kw)
        tot += ph
        nev += ne
        winding.hmin = min(winding.hmin, edge_phase.hmin)
    return tot/(2*math.pi), nev


def planted(zeros, a=2.0, b=-0.05, drop=None):
    zs = [z for i, z in enumerate(zeros) if i != drop]

    def f(lam):
        v = cmath.exp(a*lam + b*lam*lam)
        for z in zs:
            v *= (lam - z)
        return v
    return f


def cases():
    rng = random.Random(23)
    box = (0.3, 6.2, -2.4, 2.4)
    c = {}
    c['none'] = []
    c['one real'] = [2.0]
    c['conjugate pair'] = [4.0 + 0.4j, 4.0 - 0.4j]
    c['two outside, one inside'] = [2.1, -1.0, 7.5 + 1j]
    c['pair 0.008 apart, 0.01 inside the right edge'] = [6.19 + 1.1j, 6.19 + 1.108j]
    c['pair 0.008 apart, 0.01 inside the top edge'] = [3.0 + 2.39j, 3.008 + 2.39j]
    c['row of 9 along the top edge, 0.02 inside'] = [0.5 + 0.6*k + 2.38j for k in range(9)]
    c['row of 9 along the top edge, 0.02 outside'] = [0.5 + 0.6*k + 2.42j for k in range(9)]
    for k in range(4):
        c['random %d' % k] = [complex(rng.uniform(-1, 7.5), rng.uniform(-3, 3)) for _ in range(rng.randint(1, 9))]
    return box, c


def count_inside(zeros, box):
    a, b, lo, hi = box
    return sum(1 for z in zeros if a < z.real < b and lo < z.imag < hi)


def run(use_alias=True, drop=False, h0=0.6, verbose=True):
    box, cs = cases()
    nbad = 0
    for name, zeros in cs.items():
        zs = [complex(z) for z in zeros]
        f = planted(zs, drop=(0 if (drop and zs) else None))
        w, nev = winding(f, *box, h0=h0, use_alias=use_alias)
        want = count_inside(zs, box)
        ok = abs(w - want) < 1e-6
        nbad += not ok
        if verbose:
            print('%-48s planted inside %d  winding %+.6f  %s  (%d evaluations)' % (name, want, w, 'ok' if ok else 'MISCOUNT', nev))
    return nbad


if __name__ == '__main__':
    mut_flat = '--mutate=flat' in sys.argv
    mut_drop = '--mutate=drop' in sys.argv
    if '--controls' in sys.argv:
        print('== test')
        t = run()
        print('== --mutate=flat (must miscount at least one)')
        fl = run(use_alias=False)
        print('== --mutate=drop (must miscount at least one)')
        dr = run(drop=True)
        ok = (t == 0 and fl > 0 and dr > 0)
        print('test miscounts %d, flat miscounts %d, drop miscounts %d: %s' % (t, fl, dr, 'CONTROLS BEHAVE' if ok else 'CONTROLS FAIL'))
        sys.exit(0 if ok else 1)
    nb = run(use_alias=not mut_flat, drop=mut_drop)
    print('miscounts: %d' % nb)
    sys.exit(1 if nb else 0)
