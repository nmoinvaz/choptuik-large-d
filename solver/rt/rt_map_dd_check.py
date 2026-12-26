"""The double-double map's field step and light-ray step against the MPFR ones from the same data.

    python3 solver/rt/rt_map_dd_check.py STATE.npz [--steps=3] [--mutate=lo]      (exit 1 above 1e-28 relative)

The MPFR map (106 bits) makes the fields at the end of its trimmed centre series. Both arithmetics start from those
values (rounded to double-double), take --steps field steps, then one light-ray step each way over the first of them
(w from the field c, lam 0.5). The values are judged; the series' highest coefficients carry noise the angular derivative
amplifies, and are printed only.
--mutate=lo drops the low part of one factor in the dd conv."""
import json, os, sys, time
import numpy as np
import gmpy2
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rt_shoot_map as R
from rt_dd import DD

args = dict(a[2:].split("=") for a in sys.argv[2:])
steps = int(args.get("steps", 3))


class Stop(Exception):
    pass


def partial(path, dd):
    """A Map with its parameters set and nothing computed."""
    g = R.Map.__new__(R.Map)
    def stop(*a):
        raise Stop
    centre, R.Map.centre = R.Map.centre, stop
    try:
        g.__init__(path, bits=106, dd=dd)
    except Stop:
        pass
    R.Map.centre = centre
    return g


def exact(v):
    """An mpfr object array of a DD or mpfr array, at 200 bits."""
    if isinstance(v, DD):
        f = np.frompyfunc(lambda h, l: gmpy2.mpfr(float(h)) + gmpy2.mpfr(float(l)), 2, 1)
        return np.asarray(f(v.h, v.l), dtype=object)
    return np.asarray(v, dtype=object)


def diff(a, b):
    with gmpy2.context(precision=200):
        a, b = exact(a), exact(b)
        return float(np.abs(a - b).max() / np.abs(b).max())


def split(v):
    """The dd of an mpfr array."""
    with gmpy2.context(precision=200):
        v = exact(v)
        h = v.astype(float)
        lo = (v - np.frompyfunc(gmpy2.mpfr, 1, 1)(h.astype(object))).astype(float)
    return DD(h, lo)


def run(g, y, x):
    name = "dd" if g.A.dd else "mpfr"
    out, els, x1 = {}, [], x
    for i in range(steps):
        t = time.time()
        e = g.step(y, x, g.nodes[1])
        els.append(e)
        x = e.hi
        y = g.at_grid(e, x)
        out[f"field step {i}"], out[f"field step {i} series"] = y, e.f
        print(f"  {name} field step {i} to x = {x!r}: {time.time() - t:.2f} s", flush=True)
    g.fields, g.lam = els, g.A.num(0.5)
    for sgn, a, b in ((-1, els[0].hi, els[0].lo), (1, els[0].lo, els[0].hi)):
        t = time.time()
        rs, w = g.ray(y[3], a, b, sgn)
        out[f"ray sgn {sgn:+d}"], out[f"ray sgn {sgn:+d} series"] = w, rs[0].f
        print(f"  {name} ray sgn {sgn:+d}: {len(rs)} steps {time.time() - t:.2f} s", flush=True)
    return out, x


d = np.load(sys.argv[1], allow_pickle=True)
meta = json.loads(str(d["meta"]))
mp_g = partial(sys.argv[1], False)
A, M = mp_g.A, mp_g.M
z = sum((A.arr(d[p]) for p in ("zl", "z2", "z3") if p in d.files), A.arr(d["zh"]))
t = time.time()
cen = mp_g.centre(z[:M], z[M:2 * M], mp_g.nodes[0], meta["kc"])
mp_g.trim(cen)
x0 = cen.hi
y0 = mp_g.at_grid(cen, x0)
print(f"  mpfr centre to x = {x0!r}: {time.time() - t:.0f} s", flush=True)
mp_out, mp_x = run(mp_g, y0, x0)
if args.get("mutate") == "lo":
    conv = R.conv
    R.conv = lambda a, b, k, j0=0, j1=None: conv(a, DD(b.h) if isinstance(b, DD) else b, k, j0, j1)
dd_g = partial(sys.argv[1], True)
dd_out, dd_x = run(dd_g, split(y0), x0)
worst = 0.0
for k in mp_out:
    e = diff(dd_out[k], mp_out[k])
    if not k.endswith("series"):
        worst = e if np.isnan(e) else max(worst, e)
    print(f"  {k:22s} {e:.1e}{'  (coefficients: not judged)' if k.endswith('series') else ''}")
ok = bool(worst < 1e-28 and dd_x == mp_x)
print(f"worst {worst:.1e}, x {'same' if dd_x == mp_x else 'differ'}: {'ok' if ok else 'FAIL'}")
sys.exit(0 if ok else 1)
