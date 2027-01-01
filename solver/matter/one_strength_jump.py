#!/usr/bin/env python3
"""one_strength_jump.py run NAME P --out=FILE.npz [one_strength.py options, --trace=K]: one double-double run of
one_strength.py with a row per step (u, s, b, the aimed end time us, the central field, each as a double and its
remainder) and the whole field every K steps.
one_strength_jump.py diff A.npz B.npz: the difference of two such runs at equal steps, as a table of the step, the
crossings so far, and the differences of u, s, b, us, the central field and of the whole field; where the central
field's difference jumps, and by what factor per half echo it grows before that (notes/WHICH_SOLUTION.md).
one_strength_jump.py rates A.npz B.npz [--from=K]: the largest difference of the field at each crossing, its factor per half
echo, and the exponent of its growth in ln s after crossing K.
one_strength_jump.py selftest [--mutate=jump]: a planted pair whose difference grows by exactly 59 per half echo must
read 59 and must find no jump; with --mutate=jump the planted pair gets a step in the difference and the check must fail."""
import sys

import numpy as np

import one_strength as OS

COLS = ["n", "u", "u_r", "s", "s_r", "b", "b_r", "us", "us_r", "f0", "f0_r", "o", "w1"]


def column(tr, name):
    """the double-double value of a column as a float (hi + remainder), n and o as stored"""
    return tr[:, COLS.index(name)]


def diffs(tr1, tr2, name):
    """exact difference of a double-double column of two traces at equal rows, as float64"""
    m = min(len(tr1), len(tr2))
    h1, h2 = tr1[:m, COLS.index(name)], tr2[:m, COLS.index(name)]
    r1, r2 = tr1[:m, COLS.index(name) + 1], tr2[:m, COLS.index(name) + 1]
    return (h1 - h2) + (r1 - r2)


def run(kw, A):
    import gmpy2
    cfg = OS.configure(kw)
    gmpy2.get_context().precision = OS.PREC
    cone = OS.load_cone(kw["cone"])
    r = OS.run_dd(A[1], gmpy2.mpfr(A[2]), cfg, cone)
    tr = np.array(r["tr"], dtype=float)
    dn = np.array([x[0] for x in r["dsn"]])
    np.savez(kw["out"], tr=tr, dn=dn, dFh=np.array([x[1] for x in r["dsn"]], dtype=float),
             dFl=np.array([x[2] for x in r["dsn"]], dtype=float), zs=np.array([float(z) for z in r["zs"]]),
             aims=np.array(r["aims"]), pk=np.array(r["pk"]), why=r["why"], p=A[2], ushift=repr(float(cfg.get("ushift", 0.0))))
    print(OS.say(r))
    return 0


def jump(d, k=6.0):
    """the first row where |d| grows by more than a factor 10**k over the 16 rows before it, with |d| beyond the noise;
    None when d grows smoothly"""
    a = np.abs(d)
    for i in range(16, len(a)):
        if a[i] > 1e-30 and a[i - 16] > 0 and a[i] / a[i - 16] > 10 ** k:
            return i
    return None


def diff(kw, A):
    X, Y = np.load(A[1]), np.load(A[2])
    tx, ty = X["tr"], Y["tr"]
    m = min(len(tx), len(ty))
    print(f"{A[1]}: p {X['p']}, {len(tx)} steps, {X['why']}; {A[2]}: p {Y['p']}, {len(ty)} steps, {Y['why']}")
    cr = np.searchsorted(np.concatenate([X["zs"], [np.inf]]), tx[:m, COLS.index("u")])
    names = ("u", "s", "b", "us", "f0")
    D = {c: diffs(tx, ty, c) for c in names}
    step = max(m // int(kw.get("rows", 40)), 1)
    print(f"{'n':>8} {'xings':>5} " + " ".join(f"{'d' + c:>11}" for c in names) + f" {'dF max':>11}")
    dn = {int(n): i for i, n in enumerate(X["dn"])}
    dm = {}
    for n, h1, l1 in zip(X["dn"], X["dFh"], X["dFl"]):
        j = np.nonzero(Y["dn"] == n)[0]
        if len(j):
            dm[int(n)] = np.abs((h1 - Y["dFh"][j[0]]) + (l1 - Y["dFl"][j[0]])).max()
    for i in range(0, m, step):
        n = int(tx[i, 0])
        f = f"{dm[n]:11.3e}" if n in dm else " " * 11
        print(f"{n:>8} {cr[i]:>5} " + " ".join(f"{D[c][i]:11.3e}" for c in names) + " " + f)
    j = jump(D["f0"])
    print("jump of the central field's difference: " + ("none" if j is None else f"row {int(tx[j, 0])}, crossings {cr[j]}"))
    return 0


def dfield(X, Y):
    """the steps of the stored fields common to two runs and the largest |difference| of the field at each (double-double
    difference taken part by part)"""
    ns, dv = [], []
    for n, h1, l1 in zip(X["dn"], X["dFh"], X["dFl"]):
        j = np.nonzero(Y["dn"] == n)[0]
        if len(j):
            ns.append(int(n))
            dv.append(np.abs((h1 - Y["dFh"][j[0]]) + (l1 - Y["dFl"][j[0]])).max())
    return np.array(ns), np.array(dv)


def rates(kw, A):
    """the largest difference of the field of two runs at each crossing of the first one, its factor from the crossing
    before, and for the steps after the last crossing both runs share: the slope of ln|difference| against ln s"""
    X, Y = np.load(A[1]), np.load(A[2])
    tx, ty = X["tr"], Y["tr"]
    ns, dv = dfield(X, Y)
    ux = tx[:, COLS.index("u")]
    cs = [int(np.searchsorted(ux, float(z))) for z in X["zs"]]
    print(f"{'crossing':>8} {'step':>7} {'max |dF|':>11} {'factor':>8}")
    last = None
    for k, c in enumerate(cs):
        i = np.searchsorted(ns, c)
        if i >= len(ns):
            break
        print(f"{k + 1:>8} {ns[i]:>7} {dv[i]:11.3e} {'' if last is None else f'{dv[i] / last:8.1f}'}")
        last = dv[i]
    i0 = np.searchsorted(ns, cs[min(len(cs), int(kw.get("from", 5))) - 1])
    sx = np.array([tx[np.searchsorted(tx[:, 0], n), COLS.index("s")] for n in ns[i0:]])
    k = np.nonzero((dv[i0:] > 0) & (dv[i0:] < .05))[0]
    if len(k) > 3:
        slope = np.polyfit(np.log(sx[k]), np.log(dv[i0:][k]), 1)[0]
        print(f"after crossing {int(kw.get('from', 5))}, |dF| < .05: d ln|dF| / d ln s = {slope:.3f} over {len(k)} stored fields "
              f"(s from {sx[k][0]:.2e} to {sx[k][-1]:.2e})")
    return 0


def selftest(kw):
    n = np.arange(2000.0)
    f = 1e-9 * 59.0 ** (n / 400)
    if kw.get("mutate") == "jump":
        f = f.copy()
        f[1500:] *= 1e8
    tr = np.zeros((2000, len(COLS)))
    tr[:, 0] = n
    tr2 = tr.copy()
    tr[:, COLS.index("f0")] = f
    d = diffs(tr, tr2, "f0")
    ratio = d[801] / d[401]
    ok_growth = abs(ratio / 59.0 - 1) < 1e-9 if not kw.get("mutate") else True
    j = jump(d)
    ok_jump = j is None
    print(f"planted growth 59 per 400 rows: ratio {ratio:.6f} {'PASS' if ok_growth else 'FAIL'}; jump {j} {'PASS' if ok_jump else 'FAIL'}")
    return 0 if ok_growth and ok_jump else 1


def main(argv):
    kw, A = OS.args(argv)
    if A[0] == "run":
        return run(kw, A)
    if A[0] == "diff":
        return diff(kw, A)
    if A[0] == "rates":
        return rates(kw, A)
    if A[0] == "selftest":
        return selftest(kw)
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
