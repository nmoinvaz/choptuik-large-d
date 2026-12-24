#!/usr/bin/env python3
"""The D = infinity limits of the walked echoing solutions from data/ladder_high_D.csv, with no D = infinity number put in
(#1326). As third_solution_limit.py, whose method this is: Delta, 2 pi / Delta and the amplitude A are interpolated by the
polynomial in t = 1/(D - 2) through the K points of largest D and read at t = 0. A solution's points are the rows at M 32
whose harmonic 9 comes from the solution itself (folder fourth_q9, tied; fifth_kf9, free), at
each D the one with the most harmonics free, or with --kf=N the one with N. w_over_winf = Delta_known(inf) / Delta(inf).

K, the number of points, is the one of 4 to 7 (degrees 3 to 6) whose worst left-out miss on the solution's own rows is
smallest: each D but the lowest and highest is predicted from the K nearest others. The two controls use the same code at
that K, on the D used for the solution fitted that each has: the known solution (data/delta_all.csv), whose limit is known
to 24 digits, and the second (data/second_solution.csv), whose limit from all its points is SECOND
(notes/SECOND_SOLUTION.md section 2). The second is also given D 519 when the solution skips it. Where it lacks one of the
K largest D of the fit, or has fewer than K of its D, it is weak: that is reported and does not fail the fit. The estimate is the middle of the range
over K = 4 to 7 and the spread its width; neither is a bound.

--max_D leaves out the rows at larger D and --skip the rows at the D named, whose distance from the curve of the others is
printed.

Solution 4 belongs to the zero Z2 when every limit of Delta over K is within 5e-3 of 1.297545, every limit of A within 1%
of 4.935217, and every left-out point of Delta is within LEFT_OUT.

    python3 ladder_high_limit.py [--kf=5] [--side=kf9] [--max_D=519] [--skip=519,747] [--csv=data/ladder_high_D_limit.csv] [--mutate=point]

The table has one row for each solution. Delta_inf, the value at K, is filled only when the controls and the left-out points
pass, and control says which control failed or is weak. Exit 1 when a control's limit is off
by more than CONTROL or a solution's left-out point by more than LEFT_OUT. --mutate=point moves Delta at D 170 of the walked
and the second solutions by 1e-6 and every solution's left-out test must then miss by more. The stored table is made with

    python3 ladder_high_limit.py --skip=519 --csv=data/ladder_high_D_limit.csv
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


def walked_rows(kf=0, side="", max_d=float("inf")):
    """{solution: {D: (Delta, A)}}: M 32 rows of each solution's folders with its own tie, the most free harmonics, or kf of them. side adds the
    rows of the folder NAME_side, which then stand for their D if they have more harmonics free"""
    walked = {}
    for r in sorted(data("ladder_high_D.csv"), key=lambda r: int(r["kf"])):
        folders = [{"fourth": "fourth_q9", "fifth": "fifth_kf9"}.get(r["solution"])] + ([f"{r['solution']}_{side}"] if side else [])
        own = r["state"].split("/")[0] in folders
        own = own and (r["solution"] != "fifth" or int(r["kf"]) >= 9)  # fifth_kf9 also holds the stages on the way up
        if r["solution"] in ("fourth", "fifth") and own and r["M"] == "32" and float(r["D"]) <= max_d and (not kf or int(r["kf"]) == kf):
            walked.setdefault(r["solution"], {})[f"{float(r['D']):g}"] = (mp.mpf(r["Delta"]), mp.mpf(r["A"]))
    if not walked:
        sys.exit("no rows of solutions 4 or 5")
    return walked


def main():
    opt = dict((a[2:].split("=", 1) + [""])[:2] for a in sys.argv[1:] if a.startswith("--"))
    mp.mp.dps = 40
    walked = walked_rows(int(opt.get("kf", "0")), opt.get("side", ""), float(opt.get("max_D", "inf")))
    mutated = "170"
    second = {r["D"]: mp.mpf(r["Delta"]) for r in data("second_solution.csv")
              if r["solution"] == "second" and r["M"] == "32" and r["released"] == "13"}
    known = {}
    for r in data("delta_all.csv"):
        known.setdefault(f"{float(r['D']):g}", dd_parts.total(r))
    if opt.get("mutate") == "point":
        for v in walked.values():
            if mutated in v:
                v[mutated] = (v[mutated][0] + mp.mpf("1e-6"), v[mutated][1])
        if mutated in second:
            second[mutated] += mp.mpf("1e-6")
    limit = next(mp.mpf(r["value"]) for r in data("formula_cut_lowD_reader.csv") if r["quantity"] == "dinf_solves_reader")

    head = ["solution", "points", "lowest_D", "highest_D", "left_out_D", "K", "Delta_inf", "estimate", "spread_over_K",
            "w_over_winf", "freq_estimate", "freq_spread_over_K", "A_estimate", "A_spread_over_K", "worst_left_out", "control"]
    table, bad = [], []

    def fit(name, what, y, truth):
        ds = sorted(y, key=float)
        got = []
        for k in KS:
            if k > len(ds):
                break
            v, w = value(y, ds[-k:])
            got.append(v)
            print(f"{name} limit_{what} K {k} from D {ds[-k]}: {mp.nstr(v, 14)}, largest weight {mp.nstr(w, 3)}"
                  + ("" if truth is None else f", off by {mp.nstr(v - truth, 3)}"))
        return got

    def middle(got):
        return (max(got) + min(got)) / 2, max(got) - min(got)

    def predicted(y, d, k):
        near = sorted((x for x in y if x != d), key=lambda x: abs(1 / (mp.mpf(x) - 2) - 1 / (mp.mpf(d) - 2)))[:k]
        return value(y, sorted(near, key=float), 1 / (mp.mpf(d) - 2))[0]

    for name, points in walked.items():
        out = {d: points.pop(d) for d in opt.get("skip", "").split(",") if d in points}
        if len(points) < KS[-1]:
            print(f"{name}: fewer than {KS[-1]} points, not fitted")
            continue
        delta = {d: p[0] for d, p in points.items()}
        ds = sorted(delta, key=float)
        missed = {k: {d: predicted(delta, d, k) - delta[d] for d in ds[1:-1]} for k in KS}
        for k, m in missed.items():
            for d, off in m.items():
                print(f"{name} left_out K {k} D {d}: off by {mp.nstr(off, 3)}")
        best = min(KS, key=lambda k: max(abs(v) for v in missed[k].values()))
        worst = max(abs(v) for v in missed[best].values())
        print(f"{name} K {best}: the smallest worst left-out miss, {mp.nstr(worst, 3)}")
        same = {d: known[d] for d in ds if d in known}
        if len(same) > best + 1:
            off = max(abs(predicted(same, d, best) - same[d]) for d in sorted(same, key=float)[1:-1])
            print(f"{name} known solution left out at the same K, on the {len(same)} of these D it has: worst {mp.nstr(off, 3)}")
        failed, weak = [], []
        for control, have, truth in (("known", known, limit), ("second", second, mp.mpf(SECOND))):
            y = {d: have[d] for d in [*ds, *(["519"] if control == "second" and "519" in out else [])] if d in have}
            thin = control == "second" and not set(ds[-best:]) <= set(y)
            got = fit(f"{name} control {control}", "Delta", y, truth)
            if len(got) <= KS.index(best):
                (weak if control == "second" else failed).append(f"{control}{' weak,' if control == 'second' else ''} has fewer than {best} points")
                continue
            off = abs(got[KS.index(best)] - truth)
            said = f"off {mp.nstr(off, 2)} against {CONTROL}"
            if thin:
                weak.append(f"{control} weak (lacks some of the fit's D), {said}")
            elif off > mp.mpf(CONTROL):
                failed.append(f"{control} fails, {said}")
        got = dict(Delta=fit(name, "Delta", delta, None), freq=fit(name, "freq", {d: 2 * mp.pi / v for d, v in delta.items()}, None),
                   A=fit(name, "A", {d: p[1] for d, p in points.items()}, None))
        note = []
        for d, p in out.items():
            miss = p[0] - predicted(delta, d, best)
            note.append(f"{d} (off {mp.nstr(miss, 2)})")
            print(f"{name} skipped D {d}: its Delta minus the curve of the points used {mp.nstr(miss, 3)}")
        if worst > mp.mpf(LEFT_OUT):
            bad.append(f"{name}: the worst left-out point is off by {mp.nstr(worst, 3)} at K {best}")
        bad += [f"{name} control {f}" for f in failed]
        mid, spread = middle(got["Delta"])
        fm, fs = middle(got["freq"])
        am, asp = middle(got["A"])
        quoted = not failed and worst <= mp.mpf(LEFT_OUT)
        at_best = got["Delta"][KS.index(best)]
        table.append([name, str(len(ds)), ds[0], ds[-1], "; ".join(note), str(best), mp.nstr(at_best, 14) if quoted else "", mp.nstr(mid, 14),
                      mp.nstr(spread, 3), mp.nstr(limit / mid, 10), mp.nstr(fm, 14), mp.nstr(fs, 3), mp.nstr(am, 12), mp.nstr(asp, 3),
                      mp.nstr(worst, 3), "; ".join(failed + weak) or "pass"])
        if name == "fourth":
            off = dict(Delta=max(abs(v - mp.mpf(Z2["Delta"])) for v in got["Delta"]),
                       A=max(abs(v / mp.mpf(Z2["A"]) - 1) for v in got["A"]))
            for what, v in off.items():
                print(f"{name} Z2 {what}: {'in' if v <= mp.mpf(WINDOW[what]) else 'out'}, {mp.nstr(v, 3)} against {WINDOW[what]}")
    for r in [head] + table:
        print(",".join(r))
    print("\n".join(f"FAIL {b}" for b in bad) or "PASS: the two controls and the left-out points")
    if "csv" in opt:
        with open(opt["csv"], "w", newline="") as f:
            csv.writer(f, lineterminator="\n").writerows([head] + table)
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
