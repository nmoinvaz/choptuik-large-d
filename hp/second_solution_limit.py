#!/usr/bin/env python3
"""The D = infinity limit of the second echoing solution's Delta from its solves at finite D, against the zero of S_1 that the inner problem gives (#1326).

Delta(D) is interpolated by the polynomial in t = 1/(D - 2) through the K points of largest D and read at t = 0. No D = infinity
number enters. The control is the known solution at the D that both have (hp/data/delta_all.csv), whose limit is known to 24 digits
(hp/data/formula_cut_lowD_reader.csv): its error there is the size to expect of the second's. omega/omega_inf = Delta_known(inf) / Delta(inf). The amplitude A (second_solution.csv) is read at t = 0 the same
way; S_1's zero has A = 3.66853 +- 1e-4 (#203, second_seed.py's ZERO). The rows `forecast` are the polynomial through ten
of the points at a D that was not solved then: `error` is the spread over 7 to 10 points, `miss` the solve (below D 240
from second_solution_low.csv) minus the forecast,
and the rows `slope` its derivative at t = 0, Delta_1; the control is the known solution's 10.37528 (notes/FIRST_ORDER.md section 6).

    python3 second_solution_limit.py [--csv=data/second_solution_limit.csv] [--mutate=point]

Exit 1 when the control's limit is off by more than 1e-6 or its slope by more than 5e-5, a left-out point of the second is off by more than 1e-9, or the second's omega/omega_inf or A lies outside
the range of S_1's zero (solver/inner_stokes/data/second_zero_by_M.csv, M = inf; +-1e-4 for A). --mutate=point moves one Delta by 1e-6 and must fail.
"""
import csv
import os
import sys

import mpmath as mp

import dd_parts

HERE = os.path.dirname(os.path.abspath(__file__))
A_ZERO, A_WIDTH = "3.66853", "1e-4"
SLOPE_KNOWN = "10.37528"
TEN = ("240", "250", "262", "275", "300", "360", "519", "747", "896", "1291")  # solved when the first forecasts were written
FORECAST = (("220", TEN), ("200", TEN), ("170", TEN), ("140", TEN), ("2000", TEN), ("8000", TEN), ("8000", (*TEN, "2000")))

def data(name):
    with open(os.path.join(HERE, "data", name), newline="") as f:
        return list(csv.DictReader(f))


def weights(ds, at):
    """Lagrange weights of the points ds in t = 1/(D - 2), at t = at"""
    t = {d: 1 / (mp.mpf(d) - 2) for d in ds}
    return {a: mp.fprod((at - t[b]) / (t[a] - t[b]) for b in ds if b != a) for a in ds}


def value(delta, ds, at=0):
    w = weights(ds, mp.mpf(at))
    return mp.fsum(w[d] * delta[d] for d in ds), max(abs(x) for x in w.values())


def slope(delta, ds):
    """d Delta / dt at t = 0 of the polynomial through the points ds"""
    t = {d: 1 / (mp.mpf(d) - 2) for d in ds}
    return mp.fsum(delta[a] * mp.fsum(mp.fprod(-t[c] for c in ds if c not in (a, b)) for b in ds if b != a) / mp.fprod(t[a] - t[b] for b in ds if b != a) for a in ds)


def main():
    opt = dict((a[2:].split("=", 1) + [""])[:2] for a in sys.argv[1:] if a.startswith("--"))
    mp.mp.dps = 40
    second, amp = {}, {}
    for r in data("second_solution.csv"):
        if r["solution"] == "second" and r["M"] == "32" and int(r["released"]) == 13:
            second[r["D"]], amp[r["D"]] = mp.mpf(r["Delta"]), mp.mpf(r["A"])
    solved = dict({r["D"]: mp.mpf(r["Delta"]) for r in data("second_solution_low.csv")}, **second)
    known = {}
    for r in data("delta_all.csv"):
        d = f"{float(r['D']):g}"
        if d in second and d not in known:
            known[d] = dd_parts.total(r)
    if opt.get("mutate") == "point":
        second["519"] += mp.mpf("1e-6")
    limit = next(mp.mpf(r["value"]) for r in data("formula_cut_lowD_reader.csv") if r["quantity"] == "dinf_solves_reader")
    with open(os.path.join(HERE, "..", "solver", "inner_stokes", "data", "second_zero_by_M.csv"), newline="") as f:
        lo, hi = map(mp.mpf, next(r for r in csv.DictReader(f) if r["zero"] == "second" and r["M"] == "inf")["cell_w"].split("-"))
    rows, bad = [], []
    shared = sorted(known, key=float)
    for name, delta, ds in (("known", known, shared), ("second", second, shared), ("second", second, sorted(second, key=float))):
        for k in range(4, len(ds) + 1):
            v, w = value(delta, ds[-k:])
            rows.append([name, "limit", str(len(ds)), str(k), ds[-k], "", mp.nstr(v, 16), mp.nstr(v - limit, 3) if name == "known" else "", mp.nstr(w, 3), mp.nstr(limit / v, 10)])
        if name == "known" and abs(v - limit) > mp.mpf("1e-6"):
            bad.append(f"control: the limit is off by {mp.nstr(v - limit, 3)}")
        if name == "second" and not lo <= limit / v <= hi:
            bad.append(f"second: omega/omega_inf {mp.nstr(limit / v, 9)} is outside {lo} to {hi}")
    for name, delta in (("known", known), ("second", second)):
        ds = sorted(delta, key=float)
        for k in range(4, len(ds) + 1):
            v = slope(delta, ds[-k:])
            rows.append([name, "slope", str(len(ds)), str(k), ds[-k], "", mp.nstr(v, 12), mp.nstr(v - mp.mpf(SLOPE_KNOWN), 3) if name == "known" else "", "", ""])
        if name == "known" and abs(v - mp.mpf(SLOPE_KNOWN)) > mp.mpf("5e-5"):
            bad.append(f"control: the slope {mp.nstr(v, 10)} is not {SLOPE_KNOWN}")
    ds = sorted(amp, key=float)
    for k in range(4, len(ds) + 1):
        v, w = value(amp, ds[-k:])
        rows.append(["second", "limit_A", str(len(ds)), str(k), ds[-k], "", mp.nstr(v, 12), mp.nstr(v - mp.mpf(A_ZERO), 3), mp.nstr(w, 3), ""])
    if abs(v - mp.mpf(A_ZERO)) > mp.mpf(A_WIDTH):
        bad.append(f"second: A tends to {mp.nstr(v, 9)}, not to {A_ZERO} +- {A_WIDTH}")
    for d, ds in FORECAST:
        ds = sorted(ds, key=float)
        got = [value(second, ds[-k:], 1 / (mp.mpf(d) - 2)) for k in (7, 8, 9, 10)]
        rows.append(["second", "forecast", str(len(ds)), "10", "", d, mp.nstr(got[-1][0], 13),
                     mp.nstr(max(x for x, _ in got) - min(x for x, _ in got), 3), mp.nstr(got[-1][1], 3), "",
                     mp.nstr(solved[d] - got[-1][0], 3) if d in solved else ""])
    for name, delta in (("known", known), ("second", second)):
        for d in sorted(delta, key=float):
            v, w = value(delta, [x for x in delta if x != d], 1 / (mp.mpf(d) - 2))
            rows.append([name, "left_out", str(len(delta)), str(len(delta) - 1), "", d, mp.nstr(v, 16), mp.nstr(v - delta[d], 3), mp.nstr(w, 3), ""])
            if name == "second" and abs(v - delta[d]) > mp.mpf("1e-9"):
                bad.append(f"second: D {d} left out is off by {mp.nstr(v - delta[d], 3)}")
    rows = [r + [""] * (11 - len(r)) for r in rows]
    for r in rows:
        print("  ".join(f"{x:>10s}" for x in r))
    print("\n".join(f"FAIL {b}" for b in bad) or f"PASS: second's omega/omega_inf in {lo} to {hi}")
    if "csv" in opt and not bad:
        with open(opt["csv"], "w", newline="") as f:
            csv.writer(f, lineterminator="\n").writerows([["solution", "kind", "points", "used", "lowest_D", "D", "Delta", "error", "largest_weight", "w_over_winf", "miss"]] + rows)
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
