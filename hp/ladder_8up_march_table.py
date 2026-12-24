#!/usr/bin/env python3
"""The states of a march in D (ladder_8up_march.py) as a table, and a check that their Delta lies on one smooth curve (#1326).

    python3 ladder_8up_march_table.py STATES SOLUTION [OWN.npz ...] [--out=data/ladder_8up_march.csv]
    python3 ladder_8up_march_table.py --check [--in=data/ladder_8up_march.csv] [--mutate=delta]

STATES holds the march's D<D>.npz files. With STATES the folder I1326-win2-ladder/states/boot6 of the raw-data repository,

    python3 ladder_8up_march_table.py STATES 6 STATES/../own63b/at_ties.npz STATES/../own_march/D*.npz

writes data/ladder_8up_march.csv. The tail of each state is tied by the ratios of the march's first state (column ties is
"first"), or, for the OWN files, by ties that meet the ratios ladder_reduce.py's rule takes from their own harmonics ("own",
from ladder_8up_ties.py and ladder_8up_retie.py --to).

--check predicts each inner D's Delta from the polynomial through up to three rows on each side of it, among the rows tied the
same way, and exits 1 where one is off by more than 1e-6. It skips a row within 1e-4 of the one before. --mutate=delta adds 1e-5
to the middle row and must fail.
"""
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402

from octo_corrector import load_o  # noqa: E402

HEAD = ["solution", "D", "M", "kf", "ties", "Delta", "A", "h3/h1", "|F|", "state"]
mp.mp.dps = 60


def row(path, solution, ties):
    z, m = load_o(path)
    M = int(m["M"])
    Delta = mp.fsum(mp.mpf(float(p[-1])) for p in z)
    p1 = sum(np.asarray(p)[:M] for p in z[::-1])
    th = np.pi * np.arange(M) / M
    h = [abs(2.0 / M * complex(p1 @ np.cos(n * th), p1 @ np.sin(n * th))) for n in (1, 3)]
    A = h[0] * float(mp.sqrt(mp.mpf(m["D_str"]) - 2))
    return [solution, m["D_str"], M, int(m.get("kfreeze", 5)), ties, mp.nstr(Delta, 30), f"{A:.7f}", f"{h[1] / h[0]:.5f}",
            f"{float(m['F']):.1e}", "/".join(os.path.normpath(path).split(os.sep)[-2:])]


def check(path, mutate):
    table = list(csv.DictReader(open(path)))
    status = 0
    for ties in ("first", "own"):
        rows = sorted(((mp.mpf(r["D"]), mp.mpf(r["Delta"])) for r in table if r["ties"] == ties), key=lambda r: r[0])
        kept = rows[:1]
        for r in rows[1:]:
            if r[0] - kept[-1][0] >= mp.mpf("1e-4"):
                kept.append(r)
        if len(kept) < 4:
            print(f"{ties}: {len(kept)} rows apart, not checked")
            continue
        if mutate == "delta":
            i = len(kept) // 2
            kept[i] = (kept[i][0], kept[i][1] + mp.mpf("1e-5"))
        worst = mp.mpf(0)
        for i in range(1, len(kept) - 1):
            near = kept[max(0, i - 3):i] + kept[i + 1:i + 4]
            D = kept[i][0]
            v = mp.fsum(d * mp.fprod((D - b) / (a - b) for b, _ in near if b != a) for a, d in near)
            worst = max(worst, abs(v - kept[i][1]))
        ok = worst <= mp.mpf("1e-6")
        print(f"{ties}: {len(kept)} rows, each inner Delta within {mp.nstr(worst, 3)} of its neighbors' polynomial: {'ok' if ok else 'FAIL'}")
        status |= not ok
    return int(status)


def main(argv):
    o = dict(a[2:].split("=", 1) for a in argv if a.startswith("--") and "=" in a)
    out = o.get("out", os.path.join(HERE, "data", "ladder_8up_march.csv"))
    if "--check" in argv:
        return check(o.get("in", out), o.get("mutate", ""))
    states, solution, *own = [a for a in argv if not a.startswith("--")]
    rows = [row(os.path.join(states, n), int(solution), "first") for n in os.listdir(states) if n.startswith("D") and n.endswith(".npz")]
    rows += [row(p, int(solution), "own") for p in own]
    rows.sort(key=lambda r: (float(r[1]), r[4]))
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(HEAD)
        w.writerows(rows)
    print(f"{len(rows)} states written to {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
