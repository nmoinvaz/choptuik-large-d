#!/usr/bin/env python3
"""Delta of the sixth solution at D 74 tied to its own ratios, by extrapolation from the two marches on M 48 (#1326).

    python3 ladder_8up_march74.py [--table=data/ladder_8up_march.csv] [--at=74] [--mutate=delta]

The march with the D 59 state's ties (rows "first") reaches D 74; the march tied to its own ratios (rows "own") stops short of
it. Their difference in Delta is small and smooth, so it alone is extrapolated: a polynomial in D through own rows spread from D 63
to the last one, added to the first march's Delta at --at. The spread is over degrees 4 to 7. It is an extrapolation and not a
solve.

The test, which exits 1 when it fails: the same rule from the own rows one unit or more below the last one predicts the last one
within 1e-8. --mutate=delta adds 1e-6 to one own row that the test fits.
"""
import csv
import os
import sys

import mpmath as mp

mp.mp.dps = 40
HERE = os.path.dirname(os.path.abspath(__file__))


def lagrange(nodes, x):
    return mp.fsum(v * mp.fprod((x - b) / (a - b) for b, _ in nodes if b != a) for a, v in nodes)


def spread_nodes(rows, degree):
    """degree + 1 of rows, evenly spread from the first to the last"""
    low, high = rows[0][0], rows[-1][0]
    picked = []
    for i in range(degree + 1):
        want = low + (high - low) * i / degree
        picked.append(min((r for r in rows if r not in picked), key=lambda r: abs(r[0] - want)))
    return picked


def main(argv):
    o = dict(table=os.path.join(HERE, "data", "ladder_8up_march.csv"), at="74", mutate="")
    o.update(a[2:].split("=", 1) for a in argv if a.startswith("--"))
    table = list(csv.DictReader(open(o["table"])))
    first = sorted((mp.mpf(r["D"]), mp.mpf(r["Delta"])) for r in table if r["ties"] == "first")
    own = sorted((mp.mpf(r["D"]), mp.mpf(r["Delta"])) for r in table if r["ties"] == "own")

    def first_at(D):
        return lagrange(sorted(first, key=lambda r: abs(r[0] - D))[:8], D)

    apart = []
    for D, v in own:
        if D >= 63 and (not apart or D - apart[-1][0] >= mp.mpf("0.1")):
            apart.append((D, v - first_at(D)))
    last = apart[-1]
    below = [r for r in apart if r[0] <= last[0] - 1]
    if o["mutate"] == "delta":
        hit = spread_nodes(below, 4)[2]
        below[below.index(hit)] = (hit[0], hit[1] + mp.mpf("1e-6"))
        apart[apart.index(hit)] = (hit[0], hit[1] + mp.mpf("1e-6"))
    degrees = range(4, 8)
    missed = [abs(lagrange(spread_nodes(below, k), last[0]) - last[1]) for k in degrees]
    at = mp.mpf(o["at"])
    values = [first_at(at) + lagrange(spread_nodes(apart, k), at) for k in degrees]
    mid = (max(values) + min(values)) / 2
    print(f"own rows from D {mp.nstr(apart[0][0], 8)} to {mp.nstr(last[0], 8)}; own minus first there {mp.nstr(last[1], 8)}")
    print(f"test: D {mp.nstr(last[0], 8)} predicted from rows up to {mp.nstr(below[-1][0], 8)}, degrees 4 to 7, misses by "
          + " ".join(mp.nstr(v, 2) for v in missed))
    print(f"Delta at D {o['at']}: {mp.nstr(mid, 14)} +- {mp.nstr((max(values) - min(values)) / 2, 2)} (half the range of degrees 4 to 7); "
          f"by degree " + " ".join(mp.nstr(v, 14) for v in values))
    ok = min(missed) <= mp.mpf("1e-8") and max(missed) <= mp.mpf("1e-7")
    print("ok" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
