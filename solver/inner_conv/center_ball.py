#!/usr/bin/env python3
"""center_ball.py: the first row of a stored full-solver solution against a certified center, in the certificate's norm (#361, notes/ALL_HARMONICS_MAP.md section 5).

The certificate's norm is |Y| = sum |Y_(j,mu)| rho^j over every power j and every odd harmonic mu (both signs), plus |omega|. A stored state gives Y_(0, mu)
and omega (center_from_state.py: its j = 0 row), so this measures the j = 0 part of |solver - center|: 2 sum_(mu > 0) |dY_(0,mu)| + |d omega|. That is a lower
bound of the distance in the full norm. The rows j >= 1 of the solver's solution are not data: the forward recursion makes them from Y_(0, .) and omega with
an error that grows faster than any power, so nothing here bounds them.

    center_ball.py SOLVER.json KEY CENTER --r=R [--box=data/nk_box1.json] [--mutate=shift] [--rows=J --M=27 --rho=41/1024 --splice=19]
        CENTER: nk_point.py's --save file (D, omega, Y as [j, mu, re, im, re_low, im_low]) at the same D, or a conv.py state (.npz)
        --r: the radius the center's certificate gives; the j = 0 distance must be at most R (exit 1 otherwise)
        --box: nk_box.py's file; omega of the box polynomial at this D must be within its radius of the solver's omega (the part that does not need the center)
        --rows=J: also the rows j = 1 to J that the first row and omega make by conv.py's forward recursion, against the center's own rows;
          --splice=K: with the solver's harmonics above K taken from the center (what the stored digits below K alone give)
        --mutate=shift: omega of the center moved by 1e-9, must exit 1
Exit 1 when a distance is above its radius. Uses mpmath at 45 digits (no 80-bit longdouble)."""
import json
import sys
from fractions import Fraction

import mpmath as mp

kw = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--")); a = [v for v in sys.argv[1:] if not v.startswith("--")]
mp.mp.dps = 45


def solver_row(path, key):
    o = json.load(open(path))[key]; hs = o["harmonics"]
    return mp.mpf(o["D"]), mp.mpf(o["omega"]), {m: mp.mpc(mp.mpf(x), mp.mpf(y)) for m, (x, y) in zip(hs, o["coef"][0])}


def center_row(path):
    """(D, omega, {mu: Y_(0,mu)} for mu > 0) of an nk_point.py centre or a conv.py state"""
    if path.endswith(".npz"):
        import conv                                                    # the repository's own code; start from solver/inner_conv
        s, x = conv.load(path); D, w = s.unpack(x)
        return 1 / mp.mpf(s.e) + 2, mp.mpf(float(w)), {m: mp.mpc(float(D[0, s.L + m].real), float(D[0, s.L + m].imag)) for m in range(1, s.M + 1, 2)}
    o = json.load(open(path)); row = {}
    for v in o["Y"]:
        if v[0] == 0 and v[1] > 0: row[v[1]] = mp.mpc(mp.mpf(v[2]) + mp.mpf(v[4]), mp.mpf(v[3]) + mp.mpf(v[5]))
    return mp.mpf(o["D"]), mp.mpf(o["omega"]), row


def forward_rows(row, w, e, rho, M, J):
    """D_(j, mu) rho^j, j <= J, odd mu <= M, by conv.py's forward recursion from the row j = 0 and omega (float64; the recursion amplifies an error like a factorial)"""
    import numpy as np
    import conv
    s = conv.Conv(M, 0, rho, e); P = np.zeros((J + 1, s.K), complex)
    for k in range(s.K): P[0, k] = complex(row.get(2 * k + 1, 0))
    for j in range(J):
        t = conv.Conv(M, j, rho, e); f = t.res(t.pack(P[:j + 1], float(w))); z = (f[:t.n:2] + 1j * f[1:t.n:2]).reshape(j + 1, -1)[j]; m = t.mu[t.o[t.p]]
        P[j + 1] = z * (2 * j + 1 + 1j * m * float(w)) * (2 * j + 2 + 1j * m * float(w)) * rho / (2 * (j + 1))
    return P


def center_rows(path, J, M, rho):
    """the center's own D_(j, mu) rho^j (nk_point.py's file), as an array like forward_rows'"""
    import numpy as np
    o = json.load(open(path)); P = np.zeros((J + 1, (M + 1) // 2), complex)
    for v in o["Y"]:
        if v[0] <= J and 0 < v[1] <= M: P[v[0], (v[1] - 1) // 2] = complex(v[2] + v[4], v[3] + v[5])
    return P


def main():
    Ds, ws, ys = solver_row(a[0], a[1]); Dc, wc, yc = center_row(a[2]); r = mp.mpf(kw["r"]); bad = 0
    if kw.get("mutate") == "shift": wc += mp.mpf("1e-9")
    print(f"solver D {mp.nstr(Ds, 8)}, center D {mp.nstr(Dc, 8)}: Delta solver {mp.nstr(2 * mp.pi / ws, 17)}, center {mp.nstr(2 * mp.pi / wc, 17)}")
    d = {m: abs(ys.get(m, 0) - yc.get(m, 0)) for m in sorted(set(ys) | set(yc))}; d0 = 2 * mp.fsum(d.values()); dw = abs(ws - wc); dist = d0 + dw
    cum = lambda k: 2 * mp.fsum(v for m, v in d.items() if m <= k); tail = lambda k: 2 * mp.fsum(abs(v) for m, v in yc.items() if m > k)
    print(f"j = 0 row: 2 sum |dY_(0,mu)| = {mp.nstr(d0, 3)} over mu = 1 to {max(ys)}, |d omega| = {mp.nstr(dw, 3)}; the same sum up to mu = " + ", ".join(f"{k}: {mp.nstr(cum(k), 2)}" for k in (9, 15, 19, 21, 25, 31)))
    print(f"  the center's own mass above mu = 19, 25: {mp.nstr(tail(19), 2)}, {mp.nstr(tail(25), 2)} (the solver's p1 has no harmonic above its freeze, so the sum above it is the solver's cut)")
    ok = dist <= r; bad += not ok; print(f"  j = 0 distance {mp.nstr(dist, 3)} against the radius {mp.nstr(r, 3)}: {'inside' if ok else 'OUTSIDE'}")
    if "rows" in kw:                                           # the rows j >= 1 that the first row and omega make, against the center's own
        import numpy as np
        J, M = int(kw["rows"]), int(kw.get("M", 27)); rho = float(Fraction(kw.get("rho", "41/1024"))); e = float(1 / (Fraction(str(Ds)) - 2))
        if "splice" in kw: ys = {m: (v if m <= int(kw["splice"]) else yc.get(m, 0)) for m, v in ys.items()}           # the solver's harmonics above the freeze replaced by the center's
        Ps = forward_rows(ys, ws, e, rho, M, J); Pc = forward_rows(yc, wc, e, rho, M, J); Pn = center_rows(a[2], J, M, rho) if not a[2].endswith(".npz") else Pc
        print("  rows from the first row (float64 recursion), sum over mu of |difference| times rho^j; the center's own rows as the reference:\n  j | solver - center | center's recursion - its rows | |row| of the center")
        for j in range(0, J + 1, max(1, J // 12)): print(f"  {j:3d} | {2 * np.abs(Ps[j] - Pc[j]).sum():.2e} | {2 * np.abs(Pc[j] - Pn[j]).sum():.2e} | {2 * np.abs(Pn[j]).sum():.2e}")
    if "box" in kw:
        o = json.load(open(kw["box"])); lo, hi = map(Fraction, o["box"]); e = 1 / (Fraction(str(Ds)) - 2); s = (lambda f: mp.mpf(f.numerator) / f.denominator)((e - (lo + hi) / 2) / ((hi - lo) / 2)); t = [mp.mpf(1), s]
        while len(t) < len(o["w"]): t.append(2 * s * t[-1] - t[-2])
        wb = mp.fsum(mp.mpf(x) * y for x, y in zip(o["w"], t)); rb = mp.mpf(o["radius"]); dd = abs(ws - wb); ok = dd <= rb; bad += not ok
        print(f"  omega of the box polynomial at this D: {mp.nstr(wb, 17)}, |solver - box| = {mp.nstr(dd, 3)} against the box radius {mp.nstr(rb, 3)}: {'inside' if ok else 'OUTSIDE'}")
    return int(bad > 0)


if __name__ == "__main__": sys.exit(main())
