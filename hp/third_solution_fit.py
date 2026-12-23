#!/usr/bin/env python3
"""Do the third and fourth solutions' finite-D points reach their own D = infinity values? (#1326)

Delta and A at three D are fitted by a quadratic in 1/(D - 2), with no D = infinity value used, and taken to 1/(D - 2) = 0.
The second solution's stored points at the same D set the bar: three times their miss from 1.4960 and 3.66851. The third and
fourth then pass where their own extrapolation is that close to Delta* and A of the zeros Z1 and Z2 of the M = 7 selection rule.

    python3 third_solution_fit.py data/second_solution.csv data/third_solution.csv --D=1291,896,747 [--mutate=target]

Exit 1 when a solution fails or has no row at one of the D (the second's bar is printed all the same). --mutate=target
gives each solution the next zero's values and must fail.
"""
import csv
import sys

import mpmath as mp

TARGET = {"second": ("1.4960", "3.66851"), "third": ("1.386560", "4.359122"), "fourth": ("1.297545", "4.935217")}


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
    """the quadratic through the three points, at 1/(D - 2) = 0"""
    return mp.fsum(p[i] * mp.fprod(q[0] / (q[0] - p[0]) for q in pts if q is not p) for p in pts)


def main():
    pos = [a for a in sys.argv[1:] if not a.startswith("--")]
    opt = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
    if len(pos) != 2 or "D" not in opt:
        sys.exit(__doc__)
    mp.mp.dps = 40
    Ds = opt["D"].split(",")
    if len(Ds) != 3:
        sys.exit("--D takes three values")
    target = dict(TARGET)
    if opt.get("mutate") == "target":
        target["third"], target["fourth"] = TARGET["fourth"], TARGET["second"]
    second = points(pos[0], "second", Ds)
    if second is None:
        sys.exit("the second solution has no row at one of the D")
    bar = [3 * abs(at_zero(second, i) - mp.mpf(TARGET["second"][i - 1])) for i in (1, 2)]
    print(f"D {', '.join(Ds)}")
    print(f"second  Delta {mp.nstr(at_zero(second, 1), 8)}  A {mp.nstr(at_zero(second, 2), 8)}  "
          f"bar (3 x miss): Delta {mp.nstr(bar[0], 3)}  A {mp.nstr(bar[1], 3)}")
    bad, seen = 0, 0
    for sol in ("third", "fourth"):
        pts = points(pos[1], sol, Ds)
        if pts is None:
            print(f"{sol:6s}  no row at one of the D")
            continue
        seen += 1
        got = [at_zero(pts, i) for i in (1, 2)]
        miss = [abs(g - mp.mpf(t)) for g, t in zip(got, target[sol])]
        ok = all(m <= b for m, b in zip(miss, bar))
        bad += not ok
        print(f"{sol:6s}  Delta {mp.nstr(got[0], 8)}  miss {mp.nstr(miss[0], 3)}  A {mp.nstr(got[1], 8)}  "
              f"miss {mp.nstr(miss[1], 3)}  {'PASS' if ok else 'FAIL'}")
    sys.exit(1 if bad or not seen else 0)


if __name__ == "__main__":
    main()
