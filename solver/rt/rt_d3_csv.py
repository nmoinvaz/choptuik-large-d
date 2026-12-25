"""solver/rt/data/rt_d3.csv from the logs of the solves in W = eps w and eps (issue #1195, #1328).

    python3 solver/rt/rt_d3_csv.py OUT.csv --walk=DIR/walk.csv[:NODE1] [--walk=...] --newton=LOG:STATE.rts[:NODE1] [--newton=...]

The table solver/rt/data/rt_d3.csv is made by

    python3 solver/rt/rt_d3_csv.py solver/rt/data/rt_d3.csv --walk=RAW/walk_eps/walk.csv:0.05 --walk=RAW/walk_eps2/walk.csv:0.05 \\
        --walk=RAW/walk_eps3/walk.csv:0.02 --newton=RAW/LOG:RAW/STATE.rts:NODE1 ...

from the walks of `rtshoot walk` in W and eps (96 and 128 points in t, at the nodes 0.05 and then 0.02 first) and the Newton solves
that check them (M 96 and 128 at the same eps, and the solves at eps = 0.01 and 0.02). Columns: eps, D (= 3 + eps^2, 12 digits), M, Delta, mu, constraint (eps times the constraint C of the old variables, the
constraint rtshoot checks in W and eps), top (the largest top-quarter harmonic of a field, relative), seconds, source.
A walk's rows come from its walk.csv (seconds are the time between its points); a solve's from its log (the SOLVED line,
the sum of the Newton times in it) and its state (mu, from the last unknown).
NODE1 (default 0.05) is the first node of the states; with kc and the series' last terms (centre) it gives the centre series' radius.
Each --newton gives one row, the log's last SOLVED or NOT SOLVED line (the column `solved` says which).
"""
import csv
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rt_shoot as rs

HEAD = ["eps", "D", "M", "Delta", "mu", "constraint", "top", "seconds", "solved", "source", "kc", "centre", "node1"]


def d_of(eps):
    return f"{3 + float(eps) ** 2:.12f}"


def walk_rows(path, node1):
    rows, last = [], 0.0
    with open(path) as f:
        for r in csv.DictReader(f):
            t = float(r["seconds"])
            rows.append([r["eps"], d_of(r["eps"]), r["M"], r["Delta"], r["mu"], r["constraint"], r["top"], f"{t - last:.0f}", "yes", os.path.basename(os.path.dirname(os.path.abspath(path))), r["kc"], r["centre"], node1])
            last = t
    return rows


def newton_row(log, state, node1="0.05"):
    text = open(log).read()
    m = re.findall(r"(NOT SOLVED|SOLVED) eps (\S+) Delta (\S+) M (\d+); constraint (\S+), top quarter of harmonics (\S+),", text)
    if not m:
        sys.exit(f"{log}: no SOLVED line")
    verdict, eps, delta, M, con, top = m[-1]
    secs = sum(float(s) for s in re.findall(r"unknowns, ([0-9.]+) s", text))
    h, z = rs.read(state, W=True)
    mu = repr(float(z.sum(axis=0)[-1]))
    return [eps, d_of(eps), M, delta, mu, con, top, f"{secs:.0f}", "yes" if verdict == "SOLVED" else "no", os.path.basename(log), "", "", node1]


def main():
    walks = [a.split("=", 1)[1] for a in sys.argv[2:] if a.startswith("--walk=")]
    newts = [a.split("=", 1)[1] for a in sys.argv[2:] if a.startswith("--newton=")]
    rows = [r for w in walks for r in walk_rows(*(w.split(":") + ["0.05"])[:2])] + [newton_row(*n.split(":")) for n in newts]
    rows.sort(key=lambda r: (float(r[0]), r[2]))
    with open(sys.argv[1], "w", newline="") as o:
        wr = csv.writer(o)
        wr.writerow(HEAD)
        wr.writerows(rows)
    print(f"{len(rows)} rows to {sys.argv[1]}")


if __name__ == "__main__":
    main()
