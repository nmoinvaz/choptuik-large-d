"""det_ivp.py [--selftest] [--platform] [--hash FILE...]

DOP853 on Python floats for the double-precision start state of the lemma 6a pilot (#1164).

scipy's solve_ivp on lateral_np.NP.rhs gives other bits on another OpenBLAS kernel (np.dot of the stage sums, np.convolve and
np.linalg.norm reach a dot or gemv kernel, one per CPU family) and on another numpy SIMD dispatch (complex multiply and abs,
fused with FMA under AVX2 and not under SSE4.2, and libm's exp). The pilot's start state, and with it the stored B, depended on
the machine.

This module runs the same method (scipy's coefficients, error estimate, step control and first step) with every operation a
single IEEE +, -, *, / or sqrt on a Python float. A complex product is formed from real ones, so no compiler can fuse it.
sin, cos and x ** y come from la (exact-argument FLINT, nearest float64), which is the same on every platform with the same
python-flint. Gravity-on model of lateral_np.NP only. la.MODE must be flint; numpy mode keeps lateral_np.NP.path as the control.

--selftest   the tables, the right-hand side against lateral_np.NP.rhs, the path against scipy, sin and cos against mpmath,
             each with a planted fault that must make it fail
--platform   the start state of lemma6_jump_M.pilot_state under four BLAS kernels and SIMD levels, in flint and numpy mode,
             and against START_HASH, the value on dh170 (x86-64 Linux, python-flint 0.9.0, FLINT 3.6.0, mpmath 1.3.0)
--hash FILE  the SHA-256 of a pilot's B or result JSON as sorted-key JSON without the "sec" timings, to compare two machines
"""
import math
import os
import subprocess
import sys

from flint import arb, ctx

import detla
import la
from scipy.integrate._ivp import dop853_coefficients as DC

HERE = os.path.dirname(os.path.abspath(__file__))
N = DC.N_STAGES
A = [list(r) for r in DC.A[:N, :N].tolist()]
B = DC.B.tolist()
C = DC.C[:N].tolist()
E3 = DC.E3.tolist()
E5 = DC.E5.tolist()
SAFETY, MIN_FACTOR, MAX_FACTOR = 0.9, 0.2, 10.0
_MUT = None                    # a planted fault for the self-test controls (never set outside it)


def _f64(b):
    lo, hi = float(b.lower()), float(b.upper())
    if not (math.isfinite(lo) and lo == hi):
        raise ValueError("the ball does not round to one float64")
    return lo


def sincos(t):
    """(sin t, cos t) of a float, each the nearest float64 to the exact value"""
    p = ctx.prec
    ctx.prec = detla.WORKPREC
    try:
        x = arb(t)
        s, c = _f64(la.sin(x)), _f64(la.cos(x))
    finally:
        ctx.prec = p
    return (math.nextafter(s, math.inf) if _MUT == "sin_ulp" else s), c


def cm(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def crecip(z):
    d = z[0] * z[0] + z[1] * z[1]
    return (z[0] / d, -z[1] / d)


class Rhs:
    """lateral_np.NP.rhs (gravity on) on (re, im) pairs; Y = [D (odd), S (odd), C (even)]"""

    def __init__(self, M, w):
        self.odd = [mu for mu in range(-M, M + 1) if mu % 2]
        self.even = [nu for nu in range(-(M + 1), M + 2) if nu % 2 == 0]
        self.no = len(self.odd)
        self.q = [float(o) * w for o in self.odd]
        self._pairs = {}

    def pairs(self, ia, ib, iout):
        key = (tuple(ia), tuple(ib), tuple(iout))
        if key not in self._pairs:
            pos = {n: j for j, n in enumerate(ib)}
            self._pairs[key] = [[(i, pos[k - n]) for i, n in enumerate(ia) if k - n in pos] for k in iout]
        return self._pairs[key]

    def mul(self, ia, a, ib, b, iout):
        out = []
        for prs in self.pairs(ia, ib, iout):
            sr = si = 0.0
            for i, j in prs:
                x, y = a[i], b[j]
                sr += x[0] * y[0] - x[1] * y[1]
                si += x[0] * y[1] + x[1] * y[0]
            out.append((sr, si))
        return out

    def __call__(self, xi, Y):
        no, o, e = self.no, self.odd, self.even
        D, S, Cc = Y[:no], Y[no:2 * no], Y[2 * no:]
        ix, ix2 = crecip(xi), crecip(cm(xi, xi))
        sgn = -1.0 if _MUT == "rhs_sign" else 1.0

        def drive(k, Z, num):
            q = self.q[k]
            t = cm((-q * xi[1], q * xi[0]), Z[k])
            return cm((num[k][0] - sgn * t[0], num[k][1] - sgn * t[1]), ix2)

        cs = self.mul(e, Cc, o, S, o)
        dD = [drive(k, D, cs) for k in range(no)]
        E = [(v[0] / 2, v[1] / 2) for v in self.mul(o, D, o, D, e)]
        cE = self.mul(e, Cc, e, E, e)
        a = self.mul(e, Cc, o, [cm(xi, v) for v in dD], o)
        b = self.mul(e, cE, o, D, o)
        c = self.mul(e, Cc, o, D, o)
        r2 = [(a[k][0] + b[k][0] - c[k][0], a[k][1] + b[k][1] - c[k][1]) for k in range(no)]
        dS = [drive(k, S, r2) for k in range(no)]
        dC = [cm(v, ix) for v in cE]
        return dD + dS + dC


def _abs(z):
    return math.sqrt(z[0] * z[0] + z[1] * z[1])


def _rms(v, scale):
    """sqrt(sum |v_k / scale_k|^2) / sqrt(n), summed in index order"""
    s = 0.0
    for z, sc in zip(v, scale):
        r, i = z[0] / sc, z[1] / sc
        s += r * r + i * i
    return math.sqrt(s) / math.sqrt(len(v))


def first_step(f, t0, Y0, t1, f0, direction, rtol, atol):
    scale = [atol + _abs(z) * rtol for z in Y0]
    d0, d1 = _rms(Y0, scale), _rms(f0, scale)
    h0 = 1e-6 if (d0 < 1e-5 or d1 < 1e-5) else 0.01 * d0 / d1
    length = abs(t1 - t0)
    h0 = min(h0, length)
    s = h0 * direction
    Y1 = [(z[0] + s * g[0], z[1] + s * g[1]) for z, g in zip(Y0, f0)]
    f1 = f(t0 + h0 * direction, Y1)
    d2 = _rms([(u[0] - g[0], u[1] - g[1]) for u, g in zip(f1, f0)], scale) / h0
    h1 = max(1e-6, h0 * 1e-3) if (d1 <= 1e-15 and d2 <= 1e-15) else la.fpow(0.01 / max(d1, d2), 1 / 8)
    return min(100 * h0, h1, length)


def rk_step(f, t, Y, f0, h):
    n = len(Y)
    K = [f0]
    for s in range(1, N):
        a = A[s]
        Z = []
        for i in range(n):
            sr = si = 0.0
            for j in range(s):
                if a[j]:
                    sr += K[j][i][0] * a[j]
                    si += K[j][i][1] * a[j]
            Z.append((Y[i][0] + sr * h, Y[i][1] + si * h))
        K.append(f(t + C[s] * h, Z))
    Yn = []
    for i in range(n):
        sr = si = 0.0
        for j in range(N):
            sr += K[j][i][0] * B[j]
            si += K[j][i][1] * B[j]
        Yn.append((Y[i][0] + h * sr, Y[i][1] + h * si))
    fn = f(t + h, Yn)
    K.append(fn)
    return Yn, fn, K


def error_norm(K, h, scale):
    n = len(scale)
    n5 = n3 = 0.0
    for i in range(n):
        e5r = e5i = e3r = e3i = 0.0
        for j in range(N + 1):
            e5r += K[j][i][0] * E5[j]
            e5i += K[j][i][1] * E5[j]
            e3r += K[j][i][0] * E3[j]
            e3i += K[j][i][1] * E3[j]
        a, b, c, d = e5r / scale[i], e5i / scale[i], e3r / scale[i], e3i / scale[i]
        n5 += a * a + b * b
        n3 += c * c + d * d
    if n5 == 0 and n3 == 0:
        return 0.0
    return abs(h) * n5 / math.sqrt((n5 + 0.01 * n3) * n)


def solve(f, t0, t1, Y0, rtol, atol, stats=None):
    """y(t1) from y(t0) = Y0 (a list of (re, im)); f(t, Y) -> list of (re, im). scipy's solve_ivp(method="DOP853")"""
    direction = 1.0 if t1 >= t0 else -1.0
    t, Y = t0, [tuple(z) for z in Y0]
    fcur = f(t, Y)
    h_abs = first_step(f, t0, Y, t1, fcur, direction, rtol, atol)
    steps = 0
    while direction * (t - t1) < 0:
        min_step = 10 * abs(math.nextafter(t, direction * math.inf) - t)
        h_abs = max(h_abs, min_step)
        accepted = rejected = False
        while not accepted:
            if h_abs < min_step:
                raise RuntimeError("Required step size is less than spacing between numbers.")
            h = h_abs * direction
            t_new = t + h
            if direction * (t_new - t1) > 0:
                t_new = t1
            h = t_new - t
            h_abs = abs(h)
            Yn, fn, K = rk_step(f, t, Y, fcur, h)
            scale = [atol + max(_abs(a), _abs(b)) * rtol for a, b in zip(Y, Yn)]
            err = error_norm(K, h, scale)
            if err < 1:
                factor = MAX_FACTOR if err == 0 else min(MAX_FACTOR, SAFETY * la.fpow(err, -1 / 8))
                if rejected:
                    factor = min(1.0, factor)
                h_abs *= factor
                accepted = True
            else:
                h_abs *= max(MIN_FACTOR, SAFETY * la.fpow(err, -1 / 8))
                rejected = True
        t, Y, fcur = t_new, Yn, fn
        steps += 1
    if stats is not None:
        stats.append(steps)
    return Y


def path(M, w, Y0, segs, rtol=1e-12, atol=1e-15, stats=None):
    """lateral_np.NP.path: Y0 complex (a list or an array), segs [("ray", phi, ra, rb), ("arc", r, pa, pb), ("real", xa, xb)];
    returns a list of (re, im) floats"""
    if la.MODE != "flint":
        raise RuntimeError("det_ivp needs la.MODE == flint")
    rhs = Rhs(M, w)
    Y = [(float(v.real), float(v.imag)) for v in Y0]
    for kind, *p in segs:
        if kind == "ray":
            phi, ra, rb = p
            s, c = sincos(phi)
            u = (c, s)
            f = lambda t, Z: [cm(v, u) for v in rhs((t * u[0], t * u[1]), Z)]
            Y = solve(f, ra, rb, Y, rtol, atol, stats)
        elif kind == "arc":
            r, pa, pb = p

            def f(t, Z):
                s, c = sincos(t)
                xi = (r * c, r * s)
                return [cm(v, (-xi[1], xi[0])) for v in rhs(xi, Z)]
            Y = solve(f, pa, pb, Y, rtol, atol, stats)
        else:
            xa, xb = p
            Y = solve(lambda t, Z: rhs((t, 0.0), Z), xa, xb, Y, rtol, atol, stats)
    return Y


def cis(t):
    """e^{it} of a float as (re, im) floats, each the nearest float64"""
    s, c = sincos(t)
    return (c, s)


# ---------------------------------------------------------------------------------------------------------------------

def _check_tables(A_, B_, C_):
    ok = abs(sum(B_) - 1) < 1e-15
    for s in range(N):
        ok = ok and abs(sum(A_[s][:s]) - C_[s]) < 1e-14 and all(v == 0 for v in A_[s][s:])
    return ok


def _start(M=3, xi1=0.2, rho=0.2):
    sys.path.insert(0, HERE)
    import lemma6_jump_M as L
    return L.pilot_start(M, xi1, rho)


def _hash(vals):
    import hashlib
    return hashlib.sha256(b"".join(float(v).hex().encode() for z in vals for v in (z.real, z.imag))).hexdigest()[:16]


START_HASH = "43696caf5e504c68"


def hash_json(path):
    import hashlib
    import json

    def norm(x):
        if isinstance(x, dict):
            return {k: norm(v) for k, v in x.items() if k != "sec"}
        return [norm(v) for v in x] if isinstance(x, list) else x
    return hashlib.sha256(json.dumps(norm(json.load(open(path))), sort_keys=True).encode()).hexdigest()[:16]


def platform():
    """the start state under each of four environments, in flint and numpy mode; 1 if flint mode differs between them or from
    START_HASH"""
    envs = {"default": {}, "Nehalem": {"OPENBLAS_CORETYPE": "Nehalem"}, "Sandybridge": {"OPENBLAS_CORETYPE": "Sandybridge"},
            "no_X86_V3": {"NPY_DISABLE_CPU_FEATURES": "X86_V3"}}
    code = "import det_ivp; print(det_ivp._hash(det_ivp._start()))"
    got = {}
    for mode in ("flint", "numpy"):
        for name, extra in envs.items():
            env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", DETLA_LA=mode)
            env.pop("OPENBLAS_CORETYPE", None)
            env.pop("NPY_DISABLE_CPU_FEATURES", None)
            env.update(extra)
            r = subprocess.run([sys.executable, "-c", code], cwd=HERE, env=env, capture_output=True, text=True)
            got[mode, name] = r.stdout.strip().split("\n")[-1] if r.returncode == 0 else "ERROR " + r.stderr.strip()[-200:]
            print(f"{mode:5s} {name:12s} {got[mode, name]}")
    flint = {v for (m, _), v in got.items() if m == "flint"}
    numpy_ = {v for (m, _), v in got.items() if m == "numpy"}
    print("flint mode:", "same on all four" if len(flint) == 1 else "DIFFERENT")
    print("numpy mode:", f"{len(numpy_)} different values (control {'fires' if len(numpy_) > 1 else 'does not apply: this CPU/BLAS shows no variation'})")
    same = flint == {START_HASH}
    print(f"flint mode {'equals' if same else 'DIFFERS from'} START_HASH {START_HASH} (dh170)")
    return 0 if same else 1


def selftest():
    import random
    import mpmath as mp
    import numpy as np
    sys.path.insert(0, os.path.join(HERE, "..", "inner_stokes"))
    import inner_np
    import lateral_np as LNP
    import fixed_point_M as FPM
    global _MUT
    bad = 0

    def check(name, cond):
        nonlocal bad
        print(("ok   " if cond else "FAIL ") + name)
        bad += not cond

    A2 = [list(r) for r in A]
    A2[3][2] *= 1 + 1e-9
    check("tables: row sums of A are C, sum of B is 1; a planted 1e-9 in A[3][2] fails it", _check_tables(A, B, C) and not _check_tables(A2, B, C))

    M = 3
    x = np.array([float(v) for v in FPM.ZEROS[M]])
    w = LNP.W0 * x[1]
    nm, rhs = LNP.NP(M, w), Rhs(M, w)
    rng = random.Random(7)
    worst = 0.0
    for _ in range(20):
        xi = complex(rng.uniform(-.3, .3), rng.uniform(-.3, .3))
        Y = np.array([complex(rng.gauss(0, 1), rng.gauss(0, 1)) for _ in range(len(nm.odd) * 2 + len(nm.even))])
        want = nm.rhs(xi, Y)
        got = rhs((xi.real, xi.imag), [(v.real, v.imag) for v in Y])
        worst = max(worst, max(abs(complex(*g) - wv) / abs(wv) for g, wv in zip(got, want) if abs(wv) > 1e-8))
    _MUT = "rhs_sign"
    got = rhs((xi.real, xi.imag), [(v.real, v.imag) for v in Y])
    bad_worst = max(abs(complex(*g) - wv) / abs(wv) for g, wv in zip(got, want) if abs(wv) > 1e-8)
    _MUT = None
    check(f"rhs equals lateral_np.NP.rhs at 20 random states (worst relative {worst:.1e}, limit 1e-13); sign planted in the drive "
          f"term gives {bad_worst:.1e}", worst < 1e-13 < bad_worst)

    Fh = inner_np.Fh_from(x, M)
    r0, phi0 = 0.085, 3 * np.pi / 8
    s0, c0 = sincos(phi0)
    Y0, _, _ = LNP.series_data(Fh, w, M, complex(r0 * c0, r0 * s0))
    segs = [("ray", phi0, r0, 0.2), ("arc", 0.2, phi0, 0.0)]
    want = nm.path(Y0, segs, rtol=1e-13, atol=1e-16)
    st = []
    got = path(M, w, Y0, segs, 1e-13, 1e-16, st)
    d = max(abs(complex(*g) - v) for g, v in zip(got, want)) / max(abs(want))
    Y0p = Y0.copy()
    Y0p[0] += 1e-9
    gotp = path(M, w, Y0p, segs, 1e-13, 1e-16)
    dp = max(abs(complex(*g) - v) for g, v in zip(gotp, want)) / max(abs(want))
    check(f"path equals scipy's DOP853 ({sum(st)} steps; max difference {d:.1e} of the largest entry, limit 1e-11); a start moved by "
          f"1e-9 gives {dp:.1e}", d < 1e-11 < dp)

    pts = [rng.uniform(-4, 4) for _ in range(400)] + [0.3, 3 * math.pi / 8, 1e-8, 0.0]
    mp.mp.dps = 60
    want_sc = [(float(mp.sin(mp.mpf(t))), float(mp.cos(mp.mpf(t)))) for t in pts]
    ok = [sincos(t) for t in pts] == want_sc
    _MUT = "sin_ulp"
    bad_sc = [sincos(t) for t in pts] != want_sc
    _MUT = None
    check("sincos is the nearest float64 to sin and cos at 404 points; one ulp planted in sin fails it", ok and bad_sc)
    print("selftest:", "all pass" if not bad else f"{bad} FAILED")
    return 1 if bad else 0


if __name__ == "__main__":
    if "--platform" in sys.argv:
        sys.exit(platform())
    if "--selftest" in sys.argv:
        sys.exit(selftest())
    if "--hash" in sys.argv:
        for f in sys.argv[sys.argv.index("--hash") + 1:]:
            print(hash_json(f), f)
        sys.exit(0)
    print(__doc__)
