#!/usr/bin/env python3
"""faulty_copies_361.py CENTRE.json inf J M NAMES [nk_point.py's options]

Runs nk_point's closing computation once at full size, then re-runs `Point.bounds` for each fault in NAMES (comma separated, `none`
for the unmutated run) on the same matrices, the same inverse and the same weighted sums, so a fault costs only what its hook changes (the weighted norms are
memoized by their arguments, as are the enclosures of the exact fields, the matrices, the inverse and the weighted sums).  A fault is a `--mutate=` hook of nk_point.py: land_zero (the landing term dropped), land_sign (M2 + 2 + m for
M2 + 2 - m), land_m (the harmonic M's rows dropped), aw_nowt (the landing weights without X'), wt_one (errV's weights 1 instead of
X''s column sums), gam_drop (errV dropped), C_low (C divided by 100), norm, inverse, nolanding.  Prints, for each, the classes of
columns, Z, C, r, and whether it closes.  Exit 0 when the unmutated run closes; the faults' verdicts are printed, not judged."""
import sys, time, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
names = sys.argv[5].split(","); sys.argv = [sys.argv[0]] + sys.argv[1:5] + sys.argv[6:]
import numpy as np
import nk_point as P

t0 = time.time(); say = lambda *v: print(f"[{time.time() - t0:5.0f} s]", *v, flush=True)
a = [v for v in sys.argv[1:] if not v.startswith("--")]; J, M = int(a[2]), int(a[3]); fr = P.Fraction(P.kw.get("rho", "41/1024"))
import hashlib
say("code " + ", ".join(f"{v} {hashlib.sha256(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), v), 'rb').read()).hexdigest()[:12]}" for v in ("nk_point.py", "nk_fixed.py", "faulty_copies_361.py")) + "; " + " ".join(sys.argv[1:]) + "; faults " + ",".join(names))
cache = {}; orig = P.Matrices


def matrices(*args):
    key = (id(args[0]),) + tuple(args[1:])
    if key not in cache:
        mt = orig(*args); w0 = mt.weighted; memo = {}; mt.key = key
        def weighted(wt): k = np.asarray(wt).tobytes(); memo[k] = memo[k] if k in memo else w0(wt); return memo[k]
        mt.weighted = weighted; cache[key] = mt
    return cache[key]


norms = P.Norms; nmemo = {}


def Norms(mt, sigma=0.0, x=1.0, extra=False, near=None, exact=None):
    k = (id(mt), float(sigma), float(x), extra, near is None, exact is not None)
    if k not in nmemo: nmemo[k] = norms(mt, sigma, x, extra, near, exact)
    return nmemo[k]


exact_cls = P.Exact; ecache = {}
def Exact(st): return ecache.setdefault(id(st), exact_cls(st))


P.Matrices = matrices; P.Norms = Norms; P.Exact = Exact; inv = P.Point.inverse
P.Point.inverse = lambda s, mt: cache["X", mt.key] if ("X", mt.key) in cache else cache.setdefault(("X", mt.key), inv(s, mt))
e = P.arb(0); s = P.Point(e, fr, J, M, say); s.newton(*s.load(a[0]), float(P.kw.get("goal", 1e-14)), int(P.kw.get("its", 60))); s.defect(s.Ya, s.w, s.st.Eh, True)
first = None
for name in names:
    P.mutate = None if name == "none" else name; t1 = time.time(); o = s.bounds(); mt = s.mt; jj, mc = mt.cols; R = o["R"]
    z1, z2 = o["z"][s.inside], o["z"][~s.inside]; Z_ = P.top(z1.max(), z2.max(), o["high"], o["wide"], o["zw"]) * (1 + 1e-12)
    r = 2 * R / max(1e-3, 1 - Z_); C, r2 = s.curvature(r, o["XA"], Norms(mt, extra=True).n, mt.w0, mt.e0); left = R + (Z_ - 1) * r + C * r * r / 2; ok = bool(left < 0 and Z_ + C * r < 1)
    say(f"{name:10s} R {R:.3e} = block part {R - o['out'] - s.st.AG.e * o['Xn']:.2e} + outside {o['out']:.2e} + AG.e {s.st.AG.e:.2e} x |X'| {o['Xn']:.2e}; block {z1.max():.4f} near {z2.max():.4f} high {o['high']:.4f} wide {o['wide']:.4f} land {o['land'](s.M2):.3e} w {o['zw']:.2e} errors {o['err']:.2e} Z {Z_:.4f} C {C:.2e} r {r:.2e} "
        f"Z+Cr {Z_ + C * r:.4f} left {left:.2e} {'CLOSES' if ok else 'DOES NOT CLOSE'} ({time.time() - t1:.0f} s)")
    first = ok if first is None else first
sys.exit(0 if first else 1)
