#!/usr/bin/env python3
"""The slopes Delta_1 of the third and fourth zeros of the M = 7 selection rule (Z1, Z2) and the range each gives for Delta at D = 1291 (#1326).

The records are those of solver/inner_pert/first_order_mp.py point at each zero after full Newton steps (folder I1326-mm5/third of the
raw-data repository, git clone https://github.com/nmoinvaz/choptuik-large-d-raw). Delta* = Delta_inf / (w/w_inf), and the range is
Delta* + Delta_1 / 1289 with w/w_inf from the M = 7 value to 0.3 of the M 5 to 7 shift back. No 1/n^2 term. The row `second` is the
control: the second solution's slope again, against its stored record.

    python3 third_solution_slopes.py ../../choptuik-large-d-raw/I1326-mm5/third [--csv=data/third_solution_slopes.csv] [--mutate=radius]

Exit 1 when a slope's g_max is above 1e-32, when the radii 0.10 and 0.09 differ by more than 1e-6 in Delta_1, or when the second
solution's slope differs from the stored one by more than 1e-12. --mutate=radius moves one Delta_1 by 1e-5 and must fail.
"""
import csv
import json
import os
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
DINF, N = "1.6438937454", 1289
W5 = {"z1": "1.1955292", "z2": "1.281204291"}  # w/w_inf of the zero at M = 5 (notes/HARMONY.md)


def main():
    opt = dict((a[2:].split("=", 1) + [""])[:2] for a in sys.argv[1:] if a.startswith("--"))
    raw = [a for a in sys.argv[1:] if not a.startswith("--")]
    if len(raw) != 1:
        sys.exit(__doc__)
    mp.mp.dps = 40

    def record(path):
        with open(os.path.join(raw[0], path)) as f:
            return json.load(f)

    rows, fail = [], []
    for z in ("z1", "z2"):
        d1 = {}
        for rho in ("0.09", "0.10"):
            j = record(f"slopes/tuned_{z}_r{rho}.json")
            d1[rho] = mp.mpf(j["delta1"])
            if opt.get("mutate") == "radius" and (z, rho) == ("z1", "0.10"):
                d1[rho] += mp.mpf("1e-5")
            a, w7 = mp.mpf(j["p"][0]), mp.mpf(j["p"][1])
            ends = sorted(mp.mpf(DINF) / w + d1[rho] / N for w in (w7, w7 - mp.mpf("0.3") * (w7 - mp.mpf(W5[z]))))
            rows.append([z, 7, rho, mp.nstr(a, 20), mp.nstr(w7, 20), mp.nstr(mp.mpf(DINF) / w7, 11), mp.nstr(d1[rho], 20), "%.2g" % j["g_max"],
                         "%.3g" % j["K_max"], mp.nstr(ends[0], 7), mp.nstr(ends[1], 7)])
            if j["g_max"] > 1e-32:
                fail.append(f"{z} R {rho}: g_max {j['g_max']:.2g}")
        if abs(d1["0.09"] - d1["0.10"]) > mp.mpf("1e-6"):
            fail.append(f"{z}: the radii differ by {mp.nstr(d1['0.09'] - d1['0.10'], 3)} in Delta_1")
    stored, again = record("inputs/slope7_second_r0.10.json"), record("slopes/slope7_second_r0.10.json")
    d1 = mp.mpf(again["delta1"])
    w7 = mp.mpf(again["p"][1])
    rows.append(["second", 7, "0.10", mp.nstr(mp.mpf(again["p"][0]), 20), mp.nstr(w7, 20), mp.nstr(mp.mpf(DINF) / w7, 11), mp.nstr(d1, 20),
                 "%.2g" % again["g_max"], "%.3g" % again["K_max"], "", ""])
    if abs(d1 - mp.mpf(stored["delta1"])) > mp.mpf("1e-12"):
        fail.append(f"second: Delta_1 differs from the stored one by {mp.nstr(d1 - mp.mpf(stored['delta1']), 3)}")
    for f in fail:
        print("FAIL", f)
    if fail:
        sys.exit(1)
    out = opt.get("csv") or os.path.join(HERE, "data", "third_solution_slopes.csv")
    with open(out, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow("zero,M,radius,A,w_over_winf,Delta_star,Delta_1,g_max,K_max,Delta_1291_lo,Delta_1291_hi".split(","))
        w.writerows(rows)
    print(f"PASS: {len(rows)} rows -> {out}")


if __name__ == "__main__":
    main()
