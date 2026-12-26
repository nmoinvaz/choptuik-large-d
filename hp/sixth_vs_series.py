#!/usr/bin/env python3
"""The sixth solution's grid rows against the center series' polynomial in 1/(D - 2) (#1326).

    git show origin/wip/i1326-six:solver/inner_conv/data/nodes_six.csv > NODES.csv
    python3 sixth_vs_series.py NODES.csv [--points=data/points_1326s6.csv] [--misses=data/points_1326s6_series.csv]
                               [--mutate=node]

The polynomial goes through the 20 node rows of NODES.csv, at their D as written there, D from 46 up. It must give
back the file's held rows to 1e-12, or the script exits 1, as --mutate=node (one node moved by 1e-5) must. It prints each
grid row, the series' value and the difference. At a D with a direct series solve that solve is the value. From 45
to 46 without one, the polynomial is carried down and the line says so. Below 45 it diverges and no value is given.
--misses writes the differences, which fourth_solution_low.py table --misses takes into the error column.
"""
import csv
import os
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    mp.mp.dps = 40
    opt = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--"))
    files = [a for a in sys.argv[1:] if not a.startswith("--")]
    if len(files) != 1:
        raise SystemExit(__doc__)
    with open(files[0]) as f:
        series = [r for r in csv.DictReader(f) if r["solution"] == "6"]
    x_of = lambda D: 0 if D == "inf" else 1 / (mp.mpf(D) - 2)          # noqa: E731
    nodes = [[x_of(r["D"]), mp.mpf(r["Delta"])] for r in series if r["kind"] == "node"]
    if len(nodes) != 20:
        raise SystemExit(f"{files[0]}: {len(nodes)} nodes, not 20")
    if opt.get("mutate") == "node":
        nodes[3][1] += mp.mpf("1e-5")

    def poly(D):
        x = x_of(D)
        return mp.fsum(v * mp.fprod((x - xk) / (xj - xk) for xk, _ in nodes if xk != xj) for xj, v in nodes)

    held = max(abs(poly(r["D"]) - mp.mpf(r["Delta"])) for r in series if r["kind"] == "held")
    print(f"held rows met to {mp.nstr(held, 2)}: {'PASS' if held <= mp.mpf('1e-12') else 'FAIL'}")
    direct = {mp.mpf(r["D"]): mp.mpf(r["Delta"]) for r in series if r["kind"] in ("direct", "low")}
    misses = [["D", "M", "grid", "series", "miss", "from"]]
    with open(opt.get("points", os.path.join(HERE, "data", "points_1326s6.csv"))) as f:
        for r in sorted(csv.DictReader(f), key=lambda r: float(r["D"])):
            D = mp.mpf(r["D"])
            if D < 45 and D not in direct:          # the polynomial is worth nothing that far down
                print(f"D {r['D']:>10}: no series value")
                continue
            value, how = (direct[D], "solve") if D in direct else (poly(D), "carried below 46" if D < 46 else "polynomial")
            print(f"D {r['D']:>10} M {r['M']}: grid {mp.nstr(mp.mpf(r['Delta']), 11):>13}  series {mp.nstr(value, 11):>13}"
                  f"  grid - series {float(mp.mpf(r['Delta']) - value):+.1e}  error column {r['error']}  ({how})")
            misses.append([r["D"], r["M"], r["Delta"], mp.nstr(value, 14), f"{float(mp.mpf(r['Delta']) - value):+.1e}", how])
    if "misses" in opt and held <= mp.mpf("1e-12"):
        with open(opt["misses"], "w", newline="") as f:
            csv.writer(f, lineterminator="\n").writerows(misses)
    return 0 if held <= mp.mpf("1e-12") else 1


if __name__ == "__main__":
    sys.exit(main())
