"""Checks the points of an rtshoot walk against stored values and against the walk's own polynomial (#1326).

    python3 solver/rt/rt_walk_compare.py WALK.csv [--series=CSV] [--solution=3] [--tol=1e-6] [--order=4] [--ptol=1e-3]
        [--var=eps|D] [--mutate=shift]

WALK.csv is the walk.csv of rtshoot (columns D, M, Delta, constraint, ...), in the order of the walk. Exit 1 when a check fails.

(a) A point whose D is in --series (default hp/data/points_series_low.csv, rows of --solution) must agree with the series value to
    --tol, absolute. The series state has its own error (column error) and a walk at M 32 has its grid's: the bar is for the pair.
(b) Each point from the --order+1 th on is compared with the polynomial of degree order-1 through the previous --order points, in
    sqrt(D - 3) (--var=eps) or D. The polynomial is exact interpolation, not a fit. The difference is relative to Delta and is
    a measure of the step, not an error bar: a smooth walk gives it falling with the step, a jump gives one large entry.

--mutate=shift adds 1e-3 Delta to the middle point; both checks must then fail (where (a) has a row).
"""
import csv
import os
import sys

from mpmath import mp, mpf

mp.dps = 40
HERE = os.path.dirname(os.path.abspath(__file__))
SERIES = os.path.join(HERE, "..", "..", "hp", "data", "points_series_low.csv")


def read(path):
    with open(path) as f:
        return [dict(r) for r in csv.DictReader(f)]


def interp(xs, ys, x):
    """Lagrange form of the polynomial through (xs, ys), at x"""
    t = mpf(0)
    for i, (xi, yi) in enumerate(zip(xs, ys)):
        w = mpf(1)
        for j, xj in enumerate(xs):
            if j != i:
                w *= (x - xj) / (xi - xj)
        t += w * yi
    return t


def main(argv):
    kw = dict(a[2:].split("=", 1) for a in argv if a.startswith("--") and "=" in a)
    pos = [a for a in argv if not a.startswith("--")]
    mutate = kw.get("mutate")
    assert len(pos) == 1 and mutate in (None, "shift"), __doc__
    tol, ptol, order = float(kw.get("tol", 1e-6)), float(kw.get("ptol", 1e-3)), int(kw.get("order", 4))
    var, solution = kw.get("var", "eps"), kw.get("solution", "3")
    rows = read(pos[0])
    D = [mpf(r["D"]) for r in rows]
    Z = [mpf(r["Delta"]) for r in rows]
    if mutate == "shift":
        Z[len(Z) // 2] *= 1 + mpf("1e-3")
    series = {mpf(r["D"]): (mpf(r["Delta"]), r["error"]) for r in read(kw.get("series", SERIES)) if r["solution"] == solution}
    bad, matched = 0, 0
    print(f"{pos[0]}: {len(rows)} points, solution {solution}")
    for d, z, r in zip(D, Z, rows):
        for dd, (s, err) in series.items():
            if abs(dd - d) < mpf("1e-9"):
                matched += 1
                diff = z - s
                ok = abs(diff) < tol
                bad += not ok
                print(f"  a D {float(d):.6f} M {r['M']}: Delta - series {float(diff):+.2e} (series error {err}) {'ok' if ok else 'ABOVE'} {tol:g}")
    if not matched:
        print("  a: no point has a series row at its D")
    x = [mp.sqrt(d - 3) if var == "eps" else d for d in D]
    worst = mpf(0)
    for i in range(order, len(D)):
        p = interp(x[i - order:i], Z[i - order:i], x[i])
        rel = abs(p - Z[i]) / abs(Z[i])
        worst = max(worst, rel)
        ok = rel < ptol
        bad += not ok
        print(f"  b D {float(D[i]):.8f} M {rows[i]['M']}: polynomial of {order} points minus Delta, relative {float(rel):.2e} {'ok' if ok else 'ABOVE'} {ptol:g}")
    print(f"worst polynomial difference {float(worst):.2e}; {bad} entries above their bar")
    return int(bad > 0)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
