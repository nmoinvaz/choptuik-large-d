"""Markdown tables of the #361 second-implementation runs, from the csv files that series_second.py wrote.

    python3 series_second_tables.py RUNDIR [--mutate]

RUNDIR holds jtable.csv (series_second.py jtable), build46.csv (build), finite_hi.csv and finite_down.csv (finite),
Dstored.csv (D, Delta of hp/data/delta_all.csv at the D used) and basin_M*.csv (basin). Writes the tables to stdout.
Reference values: DELTA_INF = 1.643893745125357 (README); D = 1000, 250, 100 from hp/data/delta_all.csv (read here, not typed).
--mutate shifts the reference Delta_inf by 1e-9: the 'M = 21' difference must then be 1e-9, and the script exits 1.
"""
import csv
import os
import sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
DELTA_INF = 1.643893745125357
MUT = "--mutate" in sys.argv
if MUT:
    DELTA_INF += 1e-9


def stored(D):
    with open(os.path.join(HERE, "..", "..", "hp", "data", "delta_all.csv")) as f:
        for r in csv.DictReader(f):
            try:
                if float(r["D"]) == D:
                    return float(r["Delta"][:22])
            except ValueError:
                pass
    raise KeyError(D)


def main(d):
    # ---- D = infinity: Delta(M, J) - Delta_inf
    rows = list(csv.DictReader(open(os.path.join(d, "jtable.csv"))))
    Ms = sorted({int(r["M"]) for r in rows})
    Js = sorted({int(r["J"]) for r in rows})
    tab = {(int(r["M"]), int(r["J"])): float(r["Delta"]) for r in rows}
    print("Delta(M, J) - Delta_inf at D = infinity (Delta_inf = %.15f); blank = Newton did not return to the zero" % DELTA_INF)
    print()
    print("| M | " + " | ".join(f"J={J}" for J in Js) + " |")
    print("|---|" + "---|" * len(Js))
    for M in Ms:
        cells = []
        for J in Js:
            v = tab.get((M, J))
            cells.append("" if v is None else "%.1e" % (v - DELTA_INF))
        print(f"| {M} | " + " | ".join(cells) + " |")
    bad = 0
    # ---- finite D
    hi = list(csv.reader(open(os.path.join(d, "finite_hi.csv"))))[1:]
    ref = {D: stored(D) for D in (1000.0, 250.0, 100.0)}
    t2 = defaultdict(dict)
    for r in hi:
        D = float(r[0])
        if D in ref:
            t2[(int(r[1]), int(r[2]))][D] = float(r[3]) - ref[D]
    print()
    print("Delta(D; M, J) - stored Delta(D) (hp/data/delta_all.csv, direct rows)")
    print()
    print("| M | J | D=1000 | D=250 | D=100 |")
    print("|---|---|---|---|---|")
    for (M, J), v in sorted(t2.items()):
        print(f"| {M} | {J} | " + " | ".join("%.1e" % v[D] if D in v else "" for D in (1000.0, 250.0, 100.0)) + " |")
    print("\nM = 21 difference at D = infinity: %.2e" % (tab[(21, max(J for (M, J) in tab if M == 21))] - DELTA_INF))
    if MUT:
        bad = 1
    return bad


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
