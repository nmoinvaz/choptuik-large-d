#!/usr/bin/env python3
"""wall_growth.py [--out=CSV] [--check] [--mutate=rate] DIR RATES K:D:GRID...: what a flow state asks of the walk (#1326)

DIR holds the states sK_D_GRID.txt. RATES is midcount_rates.csv of the growing-mode task, whose rows marked agreed are the
growing rates every grid has (per unit of -ln R); a line one grid lacks is a false mode of the grid and does not count.
Per state: the half period h, the series order k of the cone, k / (D - 2), the largest growing rate, its growth over a
half period exp(rate h), the sum of the growing rates times h, and the size of the series coefficients (worst over the
pieces): their growth per term between j = 20 and j = k - 1, and the last over the first. --check compares the rows with
the CSV and exits 1 on a difference; --mutate=rate halves the top rate, so that --check must exit 1.
wall_growth.csv is, from the root of choptuik-large-d-raw2:
`python3 <code>/solver/newmath/wall_growth.py --out=<code>/solver/newmath/wall_growth.csv I1326-wall-dh170/oldwalls
<code>/solver/newmath/midcount_rates.csv 2:18.895:G4 3:16:G1 4:11:G1 5:9.375:G1`
"""
import csv
import math
import os
import sys

KW = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
HEAD = "solution,D,grid,h,k,k_over_D_minus_2,top_rate,top_rate_h,growth_half_period,sum_rate_h,coef_growth_per_term,coef_last_over_first"


def load(path):
    t = open(path).read().split()
    dim, h, S = float(t[2]), float(t[4]), int(float(t[6]))
    i = 7
    sp = [float(x) for x in t[i:i + 9]]
    i += 9
    k = int(sp[8])
    worst = [0.0] * k
    for _ in range(S):
        mm = int(t[i + 1])
        i += 2
        v = [float(t[i + 2 * q]) for q in range(mm)]
        i += 2 * mm
        for q, x in enumerate(v[mm - k:]):
            worst[q] = max(worst[q], abs(x))
    return dim + 2, h, k, worst


def row(d, key):
    sol, dd, g = key.split(":")
    D, h, k, w = load(os.path.join(d, f"s{sol}_{dd}_{g}.txt"))
    rates = [float(r["rate"]) for r in RATES if (r["solution"], r["D"], r["grid"], r["agreed"]) == (sol, dd, g, "1")]
    top = max(rates) * (0.5 if KW.get("mutate") == "rate" else 1)
    grow = (w[k - 1] / w[20]) ** (1 / (k - 21))
    return f"{sol},{D:g},{g},{h:.6f},{k},{k / (D - 2):.3f},{top:.4f},{top * h:.3f},{math.exp(top * h):.3g},{sum(rates) * h:.2f},{grow:.3f},{w[k - 1] / w[0]:.2e}"


def main():
    global RATES
    RATES = list(csv.DictReader(open(ARGS[1])))
    t = "\n".join([HEAD] + [row(ARGS[0], a) for a in ARGS[2:]]) + "\n"
    if "check" in KW:
        cur = open(KW["out"]).read() if os.path.exists(KW.get("out", "")) else None
        print("CSV is current" if cur == t else "CSV DIFFERS")
        return cur == t
    if "out" in KW:
        open(KW["out"], "w").write(t)
    print(t, end="")
    return True


sys.exit(not main())
