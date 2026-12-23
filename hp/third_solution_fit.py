#!/usr/bin/env python3
"""Do the third and fourth solutions' finite-D points reach their own D = infinity values? (#1326)

Delta and A at three D are fitted by a quadratic in 1/(D - 2) (at four D by a cubic), with no D = infinity value used, and taken
to 1/(D - 2) = 0. The second solution's stored points at the same D set the bar: three times their miss from its own D = infinity
values (hp/data/second_solution_limit.csv: limit, and limit_A). The third and fourth are compared with Delta* and A of the zeros Z1
and Z2 of the M = 7 selection rule (solver/inner_stokes/data/third_zero_zeros.csv; Delta* = the known solution's limit / (w/w_inf)).
PASS: both misses within the bar. UNDECIDED: not that, but within 1e-3 in Delta and 3e-3 in A (add the next D). Otherwise ANOTHER
SOLUTION.

    python3 third_solution_fit.py data/second_solution.csv data/third_solution.csv --D=1291,896,747 [--mutate=target]

Exit 0 when every solution found passes, 2 when one is undecided, 1 when one is another solution or none has a row at each D (the
second's bar is printed all the same). --mutate=target gives each solution the next zero's values and must exit 1.
"""
import csv
import sys

import mpmath as mp

KNOWN_LIMIT = "1.643893745125"
W = {"third": "1.1855918358", "fourth": "1.2669262207"}
A_ZERO = {"third": "4.3591215184", "fourth": "4.9352174078"}
SECOND = ("1.496022781", "3.668511273")
UNDECIDED = ("1e-3", "3e-3")


def points(path, solution, Ds):
    """[(1/(D - 2), Delta, A)] at each D, from the row with the most harmonics released"""
    out = []
    rows = [r for r in csv.DictReader(open(path)) if r["solution"] == solution]
    for D in Ds:
        at = [r for r in rows if r["D"] == D]
        if not at:
            return None
        r = max(at, key=lambda r: int(r["released"]))
        out.append((1 / (mp.mpf(D) - 2), mp.mpf(r["Delta"]), mp.mpf(r["A"])))
    return out


def at_zero(pts, i):
    """the polynomial through the points, at 1/(D - 2) = 0"""
    return mp.fsum(p[i] * mp.fprod(q[0] / (q[0] - p[0]) for q in pts if q is not p) for p in pts)


def main():
    pos = [a for a in sys.argv[1:] if not a.startswith("--")]
    opt = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
    if len(pos) != 2 or "D" not in opt:
        sys.exit(__doc__)
    mp.mp.dps = 40
    Ds = opt["D"].split(",")
    if len(Ds) not in (3, 4):
        sys.exit("--D takes three or four values")
    target = {s: (mp.mpf(KNOWN_LIMIT) / mp.mpf(W[s]), mp.mpf(A_ZERO[s])) for s in W}
    if opt.get("mutate") == "target":
        target = {"third": target["fourth"], "fourth": tuple(map(mp.mpf, SECOND))}
    second = points(pos[0], "second", Ds)
    if second is None:
        sys.exit("the second solution has no row at one of the D")
    bar = [3 * abs(at_zero(second, i) - mp.mpf(SECOND[i - 1])) for i in (1, 2)]
    wide = [mp.mpf(x) for x in UNDECIDED]
    print(f"D {', '.join(Ds)}")
    print(f"second  Delta {mp.nstr(at_zero(second, 1), 10)}  A {mp.nstr(at_zero(second, 2), 10)}  "
          f"bar (3 x miss): Delta {mp.nstr(bar[0], 3)}  A {mp.nstr(bar[1], 3)}")
    verdicts = []
    for sol in ("third", "fourth"):
        pts = points(pos[1], sol, Ds)
        if pts is None:
            print(f"{sol:6s}  no row at one of the D")
            continue
        got = [at_zero(pts, i) for i in (1, 2)]
        miss = [abs(g - t) for g, t in zip(got, target[sol])]
        if all(m <= b for m, b in zip(miss, bar)):
            verdicts.append("PASS")
        elif all(m <= w for m, w in zip(miss, wide)):
            verdicts.append("UNDECIDED")
        else:
            verdicts.append("ANOTHER SOLUTION")
        print(f"{sol:6s}  Delta {mp.nstr(got[0], 10)}  target {mp.nstr(target[sol][0], 7)}  miss {mp.nstr(miss[0], 3)}  "
              f"A {mp.nstr(got[1], 10)}  miss {mp.nstr(miss[1], 3)}  {verdicts[-1]}")
    sys.exit(1 if "ANOTHER SOLUTION" in verdicts or not verdicts else 2 if "UNDECIDED" in verdicts else 0)


if __name__ == "__main__":
    main()
