#!/usr/bin/env python3
"""The D = infinity limits of the walked echoing solutions from data/ladder_high_D.csv, with no D = infinity number put in
(#1326). As third_solution_limit.py, whose method this is: Delta, 2 pi / Delta and the amplitude A are interpolated by the
polynomial in t = 1/(D - 2) through the K points of largest D and read at t = 0. A solution's points are the rows at M 32
of its own run folder (fourth, fifth; not fourth_plain and the like), at each D the one with the most harmonics free, or
with --kf=N the one with N. w_over_winf = Delta_known(inf) / Delta(inf). The two controls use the same code and K, on the walked
D that each has: the
known solution (data/delta_all.csv), whose limit is known to 24 digits, and the second (data/second_solution.csv), whose
limit from all its points is SECOND (notes/SECOND_SOLUTION.md section 2). The quoted range is max - min over K = 4 to 7
(degrees 3 to 6); it is not a bound.

Solution 4 belongs to the zero Z2 when every limit of Delta over K is within 5e-3 of 1.297545, every limit of A within 1%
of 4.935217, and every left-out point of Delta is within LEFT_OUT.

    python3 ladder_high_limit.py [--kf=5] [--side=kf9] [--csv=data/ladder_high_D_limit.csv] [--mutate=point]

The table is written when both controls pass. Exit 1 when a control's limit is off by more than CONTROL or a solution's
left-out point by more than LEFT_OUT. --mutate=point moves Delta at D 519 of the walked and the second solutions by 1e-6 and
must fail.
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
Z2 = dict(Delta="1.297545", A="4.935217")
WINDOW = dict(Delta="5e-3", A="1e-2")  # Delta absolute, A relative


def walked_rows(kf=0, side=""):
    """{solution: {D: (Delta, A)}}: M 32 rows of each solution's own run folder, the most free harmonics, or kf of them. side adds the rows of
    the folders NAME_side, which then stand for their D if they have more harmonics free"""
    walked = {}
    for r in sorted(data("ladder_high_D.csv"), key=lambda r: int(r["kf"])):
        folders = [r["solution"], r["solution"] + "_77"] + ([f"{r['solution']}_{side}"] if side else [])
        own = r["state"].split("/")[0] in folders
        if r["solution"] in ("fourth", "fifth") and own and r["M"] == "32" and (not kf or int(r["kf"]) == kf):
            walked.setdefault(r["solution"], {})[f"{float(r['D']):g}"] = (mp.mpf(r["Delta"]), mp.mpf(r["A"]))
    if not walked:
        sys.exit("no rows of solutions 4 or 5")
    return walked


def main():
    opt = dict((a[2:].split("=", 1) + [""])[:2] for a in sys.argv[1:] if a.startswith("--"))
    mp.mp.dps = 40
    walked = walked_rows(int(opt.get("kf", "0")), opt.get("side", ""))
    every = {d for v in walked.values() for d in v}
    second = {r["D"]: mp.mpf(r["Delta"]) for r in data("second_solution.csv")
              if r["solution"] == "second" and r["M"] == "32" and r["released"] == "13" and r["D"] in every}
    known = {}
    for r in data("delta_all.csv"):
        d = f"{float(r['D']):g}"
        if d in every and d not in known:
            known[d] = dd_parts.total(r)
    if opt.get("mutate") == "point":
        for v in walked.values():
            if "519" in v:
                v["519"] = (v["519"][0] + mp.mpf("1e-6"), v["519"][1])
        second["519"] += mp.mpf("1e-6")
    limit = next(mp.mpf(r["value"]) for r in data("formula_cut_lowD_reader.csv") if r["quantity"] == "dinf_solves_reader")

    head = ["solution", "kind", "points", "used", "lowest_D", "D", "value", "error", "largest_weight", "w_over_winf"]
    rows, control_bad, bad = [], [], []

    def fit(name, what, y, truth):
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
        rows.append([name, "range_" + what, str(len(ds)), str(len(got)), "", "", mp.nstr(mid, 14),
                     mp.nstr(max(got) - min(got), 3), "", mp.nstr(limit / mid, 10) if what == "Delta" else ""])
        return got

    for name, y, truth in (("known", known, limit), ("second", second, mp.mpf(SECOND))):
        off = max(abs(v - truth) for v in fit(name, "Delta", y, truth))
        if off > mp.mpf(CONTROL):
            control_bad.append(f"control {name}: the limit is off by {mp.nstr(off, 3)}")
    for name, points in walked.items():
        if len(points) < KS[-1]:
            print(f"{name}: fewer than {KS[-1]} points, not fitted")
            continue
        delta = {d: p[0] for d, p in points.items()}
        got = dict(Delta=fit(name, "Delta", delta, None), freq=fit(name, "freq", {d: 2 * mp.pi / v for d, v in delta.items()}, None),
                   A=fit(name, "A", {d: p[1] for d, p in points.items()}, None))
        worst = mp.mpf(0)
        for d in sorted(delta, key=float)[1:-1]:
            near = sorted((x for x in delta if x != d), key=lambda x: abs(1 / (mp.mpf(x) - 2) - 1 / (mp.mpf(d) - 2)))[:7]
            v, w = value(delta, sorted(near, key=float), 1 / (mp.mpf(d) - 2))
            rows.append([name, "left_out", str(len(delta)), str(len(near)), "", d, mp.nstr(v, 16), mp.nstr(v - delta[d], 3),
                         mp.nstr(w, 3), ""])
            worst = max(worst, abs(v - delta[d]))
        if worst > mp.mpf(LEFT_OUT):
            bad.append(f"{name}: the worst left-out point is off by {mp.nstr(worst, 3)}")
        if name == "fourth":
            off = dict(Delta=max(abs(v - mp.mpf(Z2["Delta"])) for v in got["Delta"]),
                       A=max(abs(v / mp.mpf(Z2["A"]) - 1) for v in got["A"]))
            for what, v in off.items():
                ok = v <= mp.mpf(WINDOW[what])
                rows.append([name, "Z2_" + what, str(len(delta)), "", "", "", "in" if ok else "out", mp.nstr(v, 3), "", ""])
    for r in [head] + rows:
        print("  ".join(f"{x:>10s}" for x in r))
    print("\n".join(f"FAIL {b}" for b in control_bad + bad) or "PASS: the two controls and the left-out points")
    if "csv" in opt and not control_bad:
        with open(opt["csv"], "w", newline="") as f:
            csv.writer(f, lineterminator="\n").writerows([head] + rows)
    sys.exit(1 if control_bad or bad else 0)


if __name__ == "__main__":
    main()
