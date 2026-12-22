#!/usr/bin/env python3
"""Delta of a negn_march.py branch at e > 0 against hp's table (#1107, notes/NEG_N.md 2).

For each record of OUT/<tag>.jsonl with e > 0 (march points, or the fixed-e solves of negn_march.py hp), hp's Delta at that e is interpolated (Lagrange in e through the k
table rows nearest in e, mpmath) from hp/data/delta_all.csv, and compared. The interpolation's own error is
estimated as the change between k - 1 and k rows; a record is judged only where that is below --interp_max and the
nearest row is within --gap in e. Exit 1 when any judged |diff| exceeds --bar (or no record is judged).

    python3 negn_poscheck.py OUT [--tag pos|hp] [--bar 1e-9] [--csv ../data/delta_all.csv] [--write CMP.csv]
    python3 negn_poscheck.py OUT --mutate 1e-8     # control: every Delta shifted by 1e-8 must FAIL
"""
import argparse
import csv
import json
import os
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
import dd_parts  # noqa: E402  (D_mp: a row's D as its solve read it)

mp.mp.dps = 40


def table(path):
    rows = {}
    for r in csv.DictReader(open(path)):
        D = dd_parts.D_mp(r)
        e = 1 / (D - 2)
        rows[r["D"]] = (e, mp.mpf(r["Delta"]))
    return sorted(rows.values())


def interp(tab, e, k):
    near = sorted(tab, key=lambda r: abs(r[0] - e))[:k]

    def lag(pts):
        s = mp.mpf(0)
        for i, (ei, yi) in enumerate(pts):
            L = mp.mpf(1)
            for j, (ej, _) in enumerate(pts):
                if j != i:
                    L *= (e - ej) / (ei - ej)
            s += L * yi
        return s
    v = lag(near)
    return v, abs(v - lag(near[:-1])), abs(near[0][0] - e)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--tag", default="pos")
    ap.add_argument("--csv", default=os.path.join(HERE, "..", "data", "delta_all.csv"))
    ap.add_argument("--k", type=int, default=6)
    ap.add_argument("--bar", type=float, default=1e-9)
    ap.add_argument("--interp_max", type=float, default=1e-11)
    ap.add_argument("--gap", type=float, default=2e-3)
    ap.add_argument("--mutate", type=float, default=0.0)
    ap.add_argument("--write", default=None)
    a = ap.parse_args()
    tab = table(a.csv)
    recs = [json.loads(line) for line in open(os.path.join(a.out, a.tag + ".jsonl"))
            if line.startswith('{"step"') or line.startswith('{"hp_done"')]  # march points or fixed-e solves
    recs = [r for r in recs if "Delta" in r and float(mp.mpf(r["e"])) > 0]
    lines = ["e,D,Delta,Delta_hp,diff,interp_err,gap,judged"]
    worst, n = 0.0, 0
    for r in recs:
        e = mp.mpf(r["e"])
        Dl = mp.mpf(r["Delta"]) + a.mutate
        v, ie, gap = interp(tab, e, a.k)
        judged = ie < a.interp_max and gap < a.gap
        d = float(Dl - v)
        if judged:
            n += 1
            worst = max(worst, abs(d))
        lines.append("%s,%s,%s,%s,%.3e,%.1e,%.1e,%d" % (mp.nstr(e, 17), mp.nstr(1 / e + 2, 12), mp.nstr(Dl, 20),
                                                       mp.nstr(v, 20), d, float(ie), float(gap), judged))
    print("\n".join(lines))
    if a.write:
        with open(a.write, "w") as fh:
            fh.write("\n".join(lines) + "\n")
    ok = n > 0 and worst < a.bar
    print("judged %d of %d records, max |diff| %.3e, bar %.0e: %s" % (n, len(recs), worst, a.bar,
                                                                     "PASS" if ok else "FAIL"))
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
