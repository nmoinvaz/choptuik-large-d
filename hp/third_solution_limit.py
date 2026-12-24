#!/usr/bin/env python3
"""The D = infinity limit of the third echoing solution from its solves at finite D, with no D = infinity number put in (#1326).

As second_solution_limit.py, whose functions these are: Delta(D), and the amplitude A, are interpolated by the polynomial in
t = 1/(D - 2) through the K points of largest D and read at t = 0. The third's points are the rows of data/third_solution.csv
with harmonic 13 free. omega/omega_inf = Delta_known(inf) / Delta(inf). The two controls use the same D, K and code: the known
solution (data/delta_all.csv), whose limit is known to 24 digits, and the second (data/second_solution.csv), whose limit from
all its points is SECOND (notes/SECOND_SOLUTION.md section 2). Their errors are the size to expect of the third's at that D
set. The quoted spread is max - min over K = 4 to 7 (degrees 3 to 6); it is not a bound.

    python3 third_solution_limit.py [--rows=held] [--csv=data/third_solution_limit.csv] [--mutate=point]

--rows=held takes each D's row with harmonic 13 held instead, to size what freeing it changes. The table's released column
says which rows a line used. data/third_solution_limit.csv is from --rows=held: the harmonic 13 free rows fail the left-out test
(at D 58, 80, 250, 300 and 896), so they write no table. Exit 1 when a control's limit is
off by more than CONTROL, or a left-out point of the third is off by more than LEFT_OUT. --mutate=point moves Delta at D 519 of
the third and of the second by 1e-6 and must fail.
"""
import csv
import sys

import mpmath as mp

import dd_parts
from second_solution_limit import data, value

SECOND = "1.4960227810"
CONTROL = "1e-7"
LEFT_OUT = "1e-9"
KS = (4, 5, 6, 7)  # points used: degrees 3 to 6


def main():
    opt = dict((a[2:].split("=", 1) + [""])[:2] for a in sys.argv[1:] if a.startswith("--"))
    mp.mp.dps = 40
    released = "11" if opt.get("rows") == "held" else "13"
    third, amp = {}, {}
    for r in data("third_solution.csv"):
        if r["solution"] == "third" and r["released"] == released:
            third[r["D"]], amp[r["D"]] = mp.mpf(r["Delta"]), mp.mpf(r["A"])
    second = {r["D"]: mp.mpf(r["Delta"]) for r in data("second_solution.csv")
              if r["solution"] == "second" and r["M"] == "32" and r["released"] == "13" and r["D"] in third}
    known = {}
    for r in data("delta_all.csv"):
        d = f"{float(r['D']):g}"
        if d in third and d not in known:
            known[d] = dd_parts.total(r)
    if opt.get("mutate") == "point":
        third["519"] += mp.mpf("1e-6")
        second["519"] += mp.mpf("1e-6")
    limit = next(mp.mpf(r["value"]) for r in data("formula_cut_lowD_reader.csv") if r["quantity"] == "dinf_solves_reader")
    rows, bad = [], []
    fits = (("third", "Delta", third, None), ("third", "A", amp, None), ("known", "Delta", known, limit),
            ("second", "Delta", second, mp.mpf(SECOND)))
    for name, what, y, truth in fits:
        ds = sorted(y, key=float)
        got = []
        for k in KS:
            if k > len(ds):
                break
            v, w = value(y, ds[-k:])
            got.append(v)
            rows.append([name, "limit_" + what, str(len(ds)), str(k), ds[-k], "", mp.nstr(v, 14),
                         "" if truth is None else mp.nstr(v - truth, 3), mp.nstr(w, 3),
                         mp.nstr(limit / v, 10) if what == "Delta" else ""])
        if not got:
            sys.exit(f"{name}: fewer than {KS[0]} points")
        mid = (max(got) + min(got)) / 2
        rows.append([name, "range_" + what, str(len(ds)), str(len(got)), "", "", mp.nstr(mid, 14), mp.nstr(max(got) - min(got), 3),
                     "", mp.nstr(limit / mid, 10) if what == "Delta" else ""])
        if truth is not None and max(abs(v - truth) for v in got) > mp.mpf(CONTROL):
            bad.append(f"control {name}: the limit is off by {mp.nstr(max(abs(v - truth) for v in got), 3)}")
    for d in sorted(third, key=float)[1:-1]:
        near = sorted((x for x in third if x != d), key=lambda x: abs(1 / (mp.mpf(x) - 2) - 1 / (mp.mpf(d) - 2)))[:7]
        v, w = value(third, sorted(near, key=float), 1 / (mp.mpf(d) - 2))
        rows.append(["third", "left_out", str(len(third)), str(len(near)), "", d, mp.nstr(v, 16), mp.nstr(v - third[d], 3),
                     mp.nstr(w, 3), ""])
        if abs(v - third[d]) > mp.mpf(LEFT_OUT):
            bad.append(f"third: D {d} left out is off by {mp.nstr(v - third[d], 3)}")
    head = ["solution", "kind", "points", "used", "lowest_D", "D", "value", "error", "largest_weight", "w_over_winf", "released"]
    rows = [r + [released] for r in rows]
    for r in [head] + rows:
        print("  ".join(f"{x:>10s}" for x in r))
    print("\n".join(f"FAIL {b}" for b in bad) or "PASS: the two controls and the third's left-out points")
    if "csv" in opt and not bad:
        with open(opt["csv"], "w", newline="") as f:
            csv.writer(f, lineterminator="\n").writerows([head] + rows)
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
