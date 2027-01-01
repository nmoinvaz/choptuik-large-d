#!/usr/bin/env python3
"""one_strength_exponent.py fit PSTAR RUN.npz... [--n=10 --J=80 --bar=.01 --x=ushift]: the size s at which a run of one_strength_jump.py leaves
the uniform collapse (#1331; notes/WHICH_SOLUTION.md), against its distance |p - p*| to the threshold.
The field's sign is free (phi -> -phi is a symmetry), so the departure is the smaller of the two against +F_unif and -F_unif.
s_leave is the first s after the run's closest approach to the uniform collapse at which max_x |F(x) - F(0) - F_unif(x)| passes
bar times the uniform field step F(1) - F(0).  The fit is log s_leave on log |p - p*| per side (p below or above p*), with the
spread of the slope over the leave-one-out fits as its error.  PSTAR is a file holding p*.
--x=ushift reads the end point shift stored with each run instead of p, PSTAR holds its threshold, and the runs share one p.
one_strength_exponent.py selftest [--mutate=enter]: planted departures with s_leave = k |p - p*|^1.1 return 1.1; --mutate=enter
reads the size at which the run enters the bar instead, which does not depend on p, and must fail (exit 1)."""
import sys
from decimal import Decimal

import numpy as np

import one_strength as OS
import one_strength_plateau as PL


def leave(s, dev, bar, enter=False):
    """s at which dev, a series in time order, first passes bar after its minimum (enter: s at which it first drops under bar)"""
    k = int(np.argmin(dev))
    if enter:
        j = np.nonzero(dev < bar)[0]
        return s[j[0]] if len(j) else np.nan
    j = np.nonzero(dev[k:] > bar)[0]
    return s[k + j[0]] if len(j) else np.nan


def fitslope(d, sl):
    x, y = np.log(d), np.log(sl)
    m = np.polyfit(x, y, 1)[0]
    loo = [np.polyfit(np.delete(x, i), np.delete(y, i), 1)[0] for i in range(len(x))] if len(x) > 3 else [m]
    return m, (max(loo) - min(loo)) / 2, (x.max() - x.min()) / np.log(10)


def series(G, name, n, step):
    X = np.load(name)
    tr = X["tr"]
    Fp = PL.uniform(n, G.x)[0]
    s, dev = [], []
    for i, k in enumerate(X["dn"]):
        j = int(np.searchsorted(tr[:, 0], k))
        F = X["dFh"][i] + X["dFl"][i]
        s.append(tr[j, 3])
        dev.append(min(np.abs((F - F[0]) - Fp).max(), np.abs((F - F[0]) + Fp).max()))
    return np.array(s), np.array(dev)


def fit(kw, A):
    n = int(kw.get("n", 10))
    G = OS.grid(int(kw.get("J", 80)))
    step = abs(PL.uniform(n, G.x)[0][-1])
    bar = float(kw.get("bar", .01)) * step
    ps = Decimal(open(A[1]).read().strip())
    rows = {-1: [], 1: []}
    print(f"{'run':>28} {'|p - p*|':>10} {'s_leave':>10} {'min dev':>9} {'s at min':>9}")
    for f in A[2:]:
        s, dev = series(G, f, n, step)
        X = np.load(f)
        d = Decimal(str(X["ushift" if kw.get("x") == "ushift" else "p"])) - ps
        sl = leave(s, dev, bar)
        k = int(np.argmin(dev))
        print(f"{f[-28:]:>28} {float(abs(d)):10.3e} {sl:10.3e} {dev[k]:9.2e} {s[k]:9.2e}")
        rows[1 if d > 0 else -1].append((float(abs(d)), sl))
    bad = 0
    for sg, nm in ((-1, "below"), (1, "above")):
        r = np.array([x for x in rows[sg] if np.isfinite(x[1])])
        if len(r) < 3:
            print(f"{nm}: fewer than three runs with a leave size")
            bad = 1
            continue
        m, e, dec = fitslope(r[:, 0], r[:, 1])
        print(f"{nm}: slope {m:.4f} (leave-one-out half range {e:.4f}) over {dec:.2f} decades of |p - p*|, {len(r)} runs")
    return bad


def selftest(kw):
    nu = 1.1
    ds = 10.0 ** -np.arange(11, 16.5, .5)
    s = np.exp(np.linspace(np.log(1e-3), np.log(1e-20), 6000))
    bar = 1.6e-3
    sl, sl_in = [], []
    for d in ds:
        sleave = 3.0 * d ** nu
        dev = 1e-2 * (s / 1e-5) ** 2 + 1e-5 + bar * (sleave / s) ** 2
        sl.append(leave(s, dev, bar))
        sl_in.append(leave(s, dev, bar, enter=kw.get("mutate") == "enter"))
    got = fitslope(ds, np.array(sl_in if kw.get("mutate") == "enter" else sl))[0]
    ok = abs(got - nu) < .02
    print(f"planted {nu}: read {got:.4f} {'PASS' if ok else 'FAIL'}")
    return 0 if ok else 1


def main(argv):
    kw, A = OS.args(argv)
    if A[0] == "fit":
        return fit(kw, A)
    if A[0] == "selftest":
        return selftest(kw)
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
