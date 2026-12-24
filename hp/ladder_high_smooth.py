#!/usr/bin/env python3
"""Smoothness of a walked solution in D (#1326): at each D the value is compared with the polynomial in t = 1/(D - 2)
through its five nearest neighbors, which finds a point off its curve that no residual shows. A point with neighbors on one
side only is an extrapolation, marked "end" and not judged. The rows are those ladder_high_limit.py fits, or with --known
the held rows (released 11) of solution 3 in third_solution.csv (on wip/i1326-third-solve), from D --from, which give the
size of the curve's own error on rows already checked.

    python3 ladder_high_smooth.py [--known=third_solution.csv] [--from=82] [--bar=1e-7] [--mutate=point]

On solution 3's held rows the judged points from D 100 are within 6e-8 of their curves, and from D 200 to 896 within 1e-9.
Exit 1 when Delta at a judged point is off its curve by more than --bar. --mutate=point moves Delta at the middle D of each
solution by 1e-5 and must fail.
"""
import csv
import sys

import mpmath as mp

from ladder_high_limit import walked_rows
from second_solution_limit import value

NEIGHBORS = 5


def main():
    opt = dict((a[2:].split("=", 1) + [""])[:2] for a in sys.argv[1:] if a.startswith("--"))
    mp.mp.dps = 40
    if "known" in opt:
        with open(opt["known"], newline="") as f:
            walked = {"third": {f"{float(r['D']):g}": (mp.mpf(r["Delta"]), mp.mpf(r["A"])) for r in csv.DictReader(f)
                                if r["solution"] == "third" and r["released"] == "11"}}
    else:
        walked = walked_rows()
    bar, bad, judged = mp.mpf(opt.get("bar", "1e-7")), [], 0
    for name, points in walked.items():
        ds = sorted((d for d in points if float(d) >= float(opt.get("from", "82"))), key=float)
        if len(ds) <= NEIGHBORS:
            print(f"{name}: fewer than {NEIGHBORS + 1} points, not judged")
            continue
        delta = {d: points[d][0] for d in ds}
        amp = {d: points[d][1] for d in ds}
        if opt.get("mutate") == "point":
            delta[ds[len(ds) // 2]] += mp.mpf("1e-5")
        t = {d: 1 / (mp.mpf(d) - 2) for d in ds}
        for d in ds:
            near = sorted(sorted((x for x in ds if x != d), key=lambda x: abs(t[x] - t[d]))[:NEIGHBORS], key=float)
            off = [value(y, near, t[d])[0] - y[d] for y in (delta, amp)]
            end = not min(t[x] for x in near) < t[d] < max(t[x] for x in near)
            fail = not end and abs(off[0]) > bar
            judged += not end
            bad += [f"{name} D {d}"] * fail
            print(f"{name:7s} D {d:>6s}: Delta off {mp.nstr(off[0], 3):>10s}, A off {mp.nstr(off[1], 3):>10s}"
                  f"{'  end' if end else ''}{'  FAIL' if fail else ''}")
    if not judged:
        sys.exit("FAIL: no point judged")
    print(f"FAIL: {', '.join(bad)}" if bad else f"PASS: every judged point within {mp.nstr(bar, 1)} of its curve")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
