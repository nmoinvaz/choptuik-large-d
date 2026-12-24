#!/usr/bin/env python3
"""center_from_state.py: Y(0, theta) and omega of a stored full-solver state, with no kernel (#361, notes/ALL_HARMONICS_MAP.md section 5).

The j = 0 row of center_dd.py (the harmonics D_(0,mu) of y = p - m in xi^1, gauge c(center) = 1, phase D_(0,1) = -i |D_(0,1)|), from the state's
unknowns p1 (the first M) and c0 (the next M) and Delta (the last), summed over the octo-double parts. The series at the center has m_1 = -p_1
(hp/src/model.rs centre_series), so y_1 = 2 p1 in x, and times sqrt(n) in xi. The clock is center_dd.py's: the state's time has c = c0(tau) at
the center, g - g' = c0, tau' = tau - ln g. Rows j >= 1 need the kernel's series and are not made. The output has center_dd.py's layout, so
center_compare.py and conv_mp.py center read it (conv_mp.py takes row 0 only).

    center_from_state.py OUT.json STATE.npz [STATE.npz ...] [--mutate=nogauge|noclock]
    center_from_state.py --selftest                         planted clock and origin of theta (the same solution with its origin moved by 0.37 must give the same row; nogauge: the phase left as it comes, noclock: no clock; both must fail), exit 1 when the recovery is off by more than 1e-20
    nogauge: the phase of D_(0,1) left as it comes        noclock: g = 1 (the conversion left out)
Uses mpmath at 45 digits (no 80-bit longdouble). State files are read with numpy only, so run the script with python -I from another folder."""
import json
import os
import sys

import mpmath as mp
import numpy as np

kw = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--")); mutate = kw.get("mutate")
assert mutate in (None, "nogauge", "noclock")


def parts(path):
    """the state's unknowns as mpf (exact sums of the stored parts, from the smallest up) and its meta"""
    d = np.load(path); names = [k for k in ("zh", "zl", "z2", "z3", "z4", "z5", "z6", "z7") if k in d]
    return [[mp.mpf(float(d[k][i])) for k in names] for i in range(len(d["zh"]))], json.loads(str(d["meta"]))


def row0(v, M, D, mmax, shift=0):
    """D_(0,mu), mu = 1, 3, ..., mmax, and omega: v the unknowns (mpf sums), M the half-grid size, D the dimension"""
    n = D - 2; Delta = v[-1]; w = 2 * mp.pi / Delta; c0 = [v[M + i] for i in range(M)]
    root = [mp.expjpi(mp.mpf(k) / M) for k in range(2 * M)]                                                      # e^(i pi k / M)
    ck = {k: mp.fsum(c0[i] * mp.conj(root[k * i % (2 * M)]) for i in range(M)) / M for k in range(-M + 2, M, 2)}      # even harmonics, period pi
    gk = {k: x / (1 - 1j * k * w) for k, x in ck.items()}; N = 3 * M; th = [mp.pi * i / N for i in range(N)]
    ex = [[mp.expj(k * t) for k in range(-M + 1, M)] for t in th]; at = lambda f, i: mp.fsum(x * ex[i][k + M - 1] for k, x in f.items())
    if mutate == "noclock": g = [mp.mpf(1)] * N; lam = [mp.mpf(0)] * N; wt = [mp.mpf(1) / N] * N
    else:
        g = [mp.re(at(gk, i)) for i in range(N)]; dg = [mp.re(at({k: 1j * k * x for k, x in gk.items()}, i)) for i in range(N)]
        lam = [w * mp.log(x) for x in g]; wt = [(1 - w * b / a) / N for a, b in zip(g, dg)]
    y = [2 * v[i] for i in range(M)]                                                                              # p1 - m1 = 2 p1 in x
    yk = {m: mp.fsum(y[i] * mp.conj(root[m * i % (2 * M)]) for i in range(M)) / M for m in range(-M + 1, M, 2)}; sc = mp.sqrt(n)
    f = [mp.re(at(yk, i)) * g[i] for i in range(N)]; hs = list(range(1, mmax + 1, 2))
    row = [sc * mp.fsum(mp.expj(-m * (t - q + shift)) * x * u for t, q, x, u in zip(th, lam, f, wt)) for m in hs]
    if mutate != "nogauge": ph = row[0] / abs(row[0]) * 1j; row = [a * ph ** -m for a, m in zip(row, hs)]            # D_01 = -i |D_01|
    return hs, row, w


def selftest():
    """a planted state: y(theta') with known harmonics seen through a planted clock must be recovered by row0 from its nodal values"""
    mp.mp.dps = 45; M, D = 24, 1000.0; w = mp.mpf("3.8"); n = D - 2; bad = 0; tol = mp.mpf("1e-20")
    ck = {0: mp.mpf(1), 2: mp.mpf("0.01"), -2: mp.mpf("0.01"), 4: mp.mpf("-0.004"), -4: mp.mpf("-0.004")}          # c0(tau) = sum ck e^(i k theta)
    gk = {k: x / (1 - 1j * k * w) for k, x in ck.items()}; ex = lambda f, t: mp.re(mp.fsum(x * mp.expj(k * t) for k, x in f.items()))
    g = lambda t: ex(gk, t); dg = lambda t: ex({k: 1j * k * x for k, x in gk.items()}, t); lam = lambda t: w * mp.log(g(t))
    Dm = {1: mp.mpc(0, -2.5), 3: mp.mpc("0.4", "-0.3"), 5: mp.mpc("0.01", "0.02")}                               # D_(0,mu) in the new clock theta' = theta - lam
    ph = Dm[1] / abs(Dm[1]) * 1j; want = {m: Dm[m] * ph ** -m for m in Dm}                                       # the gauge D_01 = -i |D_01|
    for s0 in (mp.mpf(0), mp.mpf("0.37")):                                                                       # the same solution with its theta origin moved by s0
        Ds = {m: c * mp.expj(m * s0) for m, c in Dm.items()}
        th = [mp.pi * i / M for i in range(M)]
        y = [mp.re(mp.fsum(c * mp.expj(m * (t - lam(t))) + mp.conj(c) * mp.expj(-m * (t - lam(t))) for m, c in Ds.items())) / g(t) for t in th]
        v = [y[i] / (2 * mp.sqrt(n)) for i in range(M)] + [ex(ck, t) for t in th] + [2 * mp.pi / w]
        hs, row, w2 = row0(v, M, D, 5, shift=0)
        for m, a in zip(hs, row):
            d = abs(a - want[m]); bad += d > tol; print(f"  origin moved by {mp.nstr(s0, 2)}, mu {m}: |recovered - planted| {mp.nstr(d, 3)}")
        d = abs(w2 - w); bad += d > tol; print(f"  omega: {mp.nstr(d, 3)}")
    print("selftest", "FAILED" if bad else "ok"); return int(bool(bad))


def main():
    a = [v for v in sys.argv[1:] if not v.startswith("--")]; mp.mp.dps = 45
    if "--selftest" in sys.argv: return selftest()
    res = json.load(open(a[0])) if os.path.exists(a[0]) else {}
    for path in a[1:]:
        v, meta = parts(path); v = [mp.fsum(p[::-1]) for p in v]; M = int(meta["M"]); D = mp.mpf(meta["D_str"])
        hs, row, w = row0(v, M, D, 2 * M - 1)
        key = os.path.basename(os.path.dirname(os.path.abspath(path))) + "/" + os.path.basename(path)[:-4]
        res[key] = dict(D=str(D), Delta=mp.nstr(v[-1], 40), omega=mp.nstr(w, 40), harmonics=hs, coef=[[[mp.nstr(mp.re(x), 40), mp.nstr(mp.im(x), 40)] for x in row]])
        print(key, "M", M, "D", D, "Delta", mp.nstr(v[-1], 17), "A", mp.nstr(abs(row[0]), 12), "|D_(0,mu)| mu=3,5,7:", [mp.nstr(abs(x), 3) for x in row[1:4]], flush=True)
    json.dump(res, open(a[0], "w")); return 0


if __name__ == "__main__": sys.exit(main())
