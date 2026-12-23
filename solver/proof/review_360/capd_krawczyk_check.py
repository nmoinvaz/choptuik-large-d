#!/usr/bin/env python3
"""A second implementation of the Krawczyk test of capd_flow's box path (#360, item 3). It reads the two logs with its own
reader and does the arithmetic in mpmath intervals (iv), with the decimals parsed outward; box_test.py uses exact
fractions. Shares nothing with capd_flow/ (no import).

    python3 capd_krawczyk_check.py <box_point.log> <box_c1.log> <tag> <c1.txt> [--ref=<zero.txt>]
            [--mutate=shift|loose|perm|tag] [--y17=0] [--sets=<out_box/sets>]

The jump is J_nu = P_nu - conj(P_-nu) at real xi, nu = 1, 3, ..., M: 8 real conditions at M = 7. The state is
(P_-7 ... P_7, V_-7 ... V_7, c_-8 ... c_8, w) as (Re, Im) pairs, so Re P_mu is component mu + M. The parameter box X' is
read from the start file's r0 lines, not from chart.json. Y is the inverse of the midpoints at 60 digits, rounded to a double and written with 17 digits as box_test.py's
(--y17=0 keeps the 60 digits, which only makes the derivatives' share smaller); K = -Y J(0) +
(1 - Y J') X' must lie in the interior of X' in every row. With --ref the 16 shares are compared with a zero.txt.
--mutate: shift (J(0) + 2 X'_0 dJ/dx_0: the zero lies 2 half-widths away), loose (the largest derivative widened by its
own size), perm (columns 0 and 2 of J' exchanged), tag (J(0) from the stop before). Each must exit 3. --mutate=zeroJ sets J(0) = 0
and passes: the test cannot see what J(0) is, only that it is small (a probe, not a control).
--sets reads the state and the columns from the saved exact sets' hulls (capd_readback_check.py's reader) instead of the logs.
Exit 0 if the test passes (and the shares agree with --ref), 3 otherwise.
"""
import re
import sys

import mpmath as mp

iv = mp.iv
iv.dps = 60
mp.mp.dps = 60


def opt(k, d=None):
    for a in sys.argv[1:]:
        if a.startswith(f"--{k}="):
            return a.split("=", 1)[1]
    return d


def read(log):
    box, jac = {}, {}
    for ln in open(log):
        t = ln.split()
        if not t:
            continue
        if t[0] == "BOX" and len(t) == 5:
            box.setdefault(t[1], {})[int(t[2])] = iv.mpf([t[3], t[4]])
        elif t[0] == "JAC" and len(t) == 6:
            jac.setdefault(t[1], {})[int(t[2]), int(t[3])] = iv.mpf([t[4], t[5]])
    return box, jac


def from_sets(sets, tag):
    """the state and the columns as the hulls of the saved exact sets (the base-8 files of the last stop), widened outward
    by 1e-55 relative; only the last stop is saved, so tag must be that stop"""
    sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
    import capd_readback_check as rb

    def ball(lo, hi):
        w = max(abs(lo), abs(hi)) * rb.Fraction(1, 10 ** 55)
        return iv.mpf([mp.mpf((lo - w).numerator) / (lo - w).denominator, mp.mpf((hi + w).numerator) / (hi + w).denominator])
    sc, vec, mat = rb.read_set(f"{sets}/box_point.set")
    box = {i: ball(*h) for i, h in enumerate(rb.hull_state(vec, mat, sc))}
    sc, vec, mat = rb.read_set(f"{sets}/box_c1.set")
    jac = {k: ball(*h) for k, h in rb.hull_jac(vec, mat, sc, 8).items()}
    return {tag: box}, {tag: jac}


def read_r0(fn):
    r = {}
    for ln in open(fn):
        t = ln.split()
        if t and t[0] == "r0":
            lo, hi = iv.mpf(t[2]), iv.mpf(t[3])
            r[int(t[1])] = iv.mpf(max(abs(lo.a), abs(lo.b), abs(hi.a), abs(hi.b)))
    return [r[i] for i in range(len(r))]


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    point, c1, tag, start = args
    mut = opt("mutate", "none")
    if opt("sets"):
        boxes, jacs = from_sets(opt("sets"), tag)
    else:
        boxes, _ = read(point)
        _, jacs = read(c1)
    X = read_r0(start)
    m = len(X)
    M = m - 1
    y, jac = boxes[tag], jacs[tag]
    J0src = boxes["arc7"] if mut == "tag" else y

    def jump(get):
        out = []
        for nu in range(1, M + 1, 2):
            a, b = nu + M, M - nu
            out += [get(a) - get(b), get(a + 1) + get(b + 1)]
        return out
    J0 = jump(lambda i: J0src[i])
    D = [[None] * m for _ in range(m)]
    for k in range(m):
        col = jump(lambda i, k=k: jac[i, k])
        for i in range(m):
            D[i][k] = col[i]
    if mut == "perm":
        for i in range(m):
            D[i][0], D[i][2] = D[i][2], D[i][0]
    if mut == "shift":
        J0 = [J0[i] + 2 * X[0] * D[i][0] for i in range(m)]
    if mut == "zeroJ":
        J0 = [iv.mpf(0) for _ in range(m)]
    if mut == "loose":
        i, k = max(((i, k) for i in range(m) for k in range(m)), key=lambda q: abs(D[q[0]][q[1]].mid))
        e = abs(D[i][k].mid)
        D[i][k] = D[i][k] + iv.mpf([-e, e])
    Ym = mp.matrix(m, m)
    for i in range(m):
        for k in range(m):
            Ym[i, k] = mp.mpf(D[i][k].mid)
    Yi = Ym ** -1
    if opt("y17", "1") == "1":
        Y = [[iv.mpf(f"{float(Yi[i, k]):.17e}") for k in range(m)] for i in range(m)]
    else:
        Y = [[iv.mpf(Yi[i, k]) for k in range(m)] for i in range(m)]
    ok, rows = True, []
    for i in range(m):
        yj = sum((Y[i][j] * J0[j] for j in range(m)), iv.mpf(0))
        K = -yj
        slope = iv.mpf(0)
        for k in range(m):
            e = iv.mpf(int(i == k)) - sum((Y[i][j] * D[j][k] for j in range(m)), iv.mpf(0))
            K = K + e * iv.mpf([-X[k].b, X[k].b])
            slope = slope + iv.mpf(max(abs(e.a), abs(e.b))) * X[k]
        centre = iv.mpf(max(abs(yj.a), abs(yj.b)))
        good = bool(K.a > -X[i].b and K.b < X[i].a)
        ok = ok and good
        rows.append((float((centre / X[i]).b), float((slope / X[i]).b)))
        print(f"  x_{i}: half-width {float(X[i].b):.2e}, |Y J(0)| / width {rows[-1][0]:.3e}, "
              f"|1 - Y J'| X' / width {rows[-1][1]:.3e}: {'inside' if good else 'NOT inside'}")
    print(f"KRAWCZYK ({tag}, mpmath iv, 60 digits){'' if mut == 'none' else ' [mutation ' + mut + ']'}: "
          f"{'PASS' if ok else 'FAIL'}")
    agree = True
    if opt("ref"):
        ref = []
        for ln in open(opt("ref")):
            g = re.match(r"\s*x_(\d+): .*?width ([\d.e+-]+), \|1 - Y J'\| X' / width ([\d.e+-]+): (inside|NOT)", ln)
            if g:
                ref.append((float(g.group(2)), float(g.group(3))))
        worst = max(max(abs(a - c) / c, abs(b - d) / d) for (a, b), (c, d) in zip(rows, ref)) if len(ref) == m else 1
        agree = len(ref) == m and worst < 2e-3
        print(f"the 16 shares against {opt('ref')}: largest relative difference {worst:.2e} "
              f"({'agree' if agree else 'DIFFER'}; the file prints 4 digits)")
    return 0 if ok and agree else 3


if __name__ == "__main__":
    sys.exit(main())
