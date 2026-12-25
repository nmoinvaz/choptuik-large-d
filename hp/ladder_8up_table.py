#!/usr/bin/env python3
"""The echoing solutions from the seventh up at M 32 as a table, and the checks that a new one is new (#1326).

    python3 ladder_8up_table.py STATES [--known=STATES.csv] [--out=data/ladder_8up.csv]
    python3 ladder_8up_table.py --check [--in=data/ladder_8up.csv] [--known=STATES.csv] [--mutate=repeat|h3|delta]

STATES holds s<N>/D<D>.npz, solution N's states at D from ladder_reduce.py, with their _h<kf> stages and .jsonl records.
data/ladder_8up.csv has one row per stage. STATES.csv is I1326-ladder/states/states.csv of the raw-data repository: the
solutions 1 to 5 that the new ones are held against (their rows are not written here).

--check takes each solution's row with the most harmonics free at each D, from 6 up: A above the solution before by
0.55 to 0.80, h3/h1 above it and below 0.30, and Delta's difference from the one before larger than the last by 0 to
0.008. Exit 1 on any failure. --mutate replaces the top solution's row by the one below (repeat), raises its h3/h1 to 0.31
(h3) or its Delta by 0.02 (delta), and must fail.
"""
import csv
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
HEAD = ["solution", "D", "M", "kf", "kc", "ks", "Delta", "A", "h3/h1", "gain", "|F|", "state"]


def rows(states):
    import numpy as np
    out = []
    for sub in os.listdir(states):
        m = re.fullmatch(r"s(\d+)", sub)
        if not m:
            continue
        for name in os.listdir(os.path.join(states, sub)):
            if not re.fullmatch(r"D[0-9.]+(_h\d+)?\.npz", name):
                continue
            path = os.path.join(states, sub, name)
            rec = json.loads(open(path + ".jsonl").read().splitlines()[-1])
            kc = json.loads(str(np.load(path)["meta"]))["kc"]
            out.append([int(m[1]), rec["D"], rec["M"], rec["kf"], kc, rec["ks"], rec["Delta"], f"{rec['A']:.7f}", f"{rec['h']['3'] / rec['h']['1']:.5f}",
                        f"{rec['gain']:.2e}", f"{rec['F']:.1e}", f"{sub}/{name}"])
    return sorted(out, key=lambda r: (r[0], float(r[1]), r[3]))


def known(path):
    """{(solution, D): (Delta, A None, h3/h1 None)} from the raw folder's states.csv, which has no A"""
    if not path:
        return {}
    return {(int(r["solution"]), float(r["D"])): float(r["Delta"]) for r in csv.DictReader(open(path))}


def check(o):
    best = {}
    for r in csv.DictReader(open(o["in"])):
        key = (int(r["solution"]), float(r["D"]))
        if key not in best or int(r["kf"]) > int(best[key]["kf"]):
            best[key] = r
    old = known(o["known"])
    top = max(best)
    if o["mutate"] == "repeat":
        best[top] = best[(top[0] - 1, top[1])]
    elif o["mutate"] == "h3":
        best[top] = dict(best[top], **{"h3/h1": "0.31"})
    elif o["mutate"] == "delta":
        best[top] = dict(best[top], Delta=str(float(best[top]["Delta"]) + 0.02))
    bad = done = 0
    delta = lambda n, D: float(best[n, D]["Delta"]) if (n, D) in best else old.get((n, D))      # noqa: E731
    for n, D in sorted(best):
        if (n - 1, D) not in best:
            continue
        a, b = best[n - 1, D], best[n, D]
        dA = float(b["A"]) - float(a["A"])
        h0, h1 = float(a["h3/h1"]), float(b["h3/h1"])
        ok = 0.55 <= dA <= 0.80 and h0 < h1 < 0.30
        said = f"solution {n} at D {D:g}: A above {n - 1}'s by {dA:.4f}, h3/h1 {h1:.4f} above {h0:.4f}"
        if delta(n - 2, D) is not None:
            second = (delta(n, D) - delta(n - 1, D)) - (delta(n - 1, D) - delta(n - 2, D))
            ok = ok and 0.0 <= second <= 0.008
            said += f", Delta's second difference {second:+.5f}"
        print(f"{said}: {'ok' if ok else 'FAIL'}")
        bad += not ok
        done += 1
    print(f"{done} checked, {bad} failed")
    return int(bad > 0 or done == 0)


def main(argv):
    o = dict(out=os.path.join(HERE, "data", "ladder_8up.csv"), known="", mutate="", **{"in": os.path.join(HERE, "data", "ladder_8up.csv")})
    pos = []
    for a in argv:
        if a == "--check":
            o["check"] = True
        elif a.startswith("--"):
            k, v = a[2:].split("=", 1)
            if k not in o:
                raise SystemExit(f"unknown option --{k}")
            o[k] = v
        else:
            pos.append(a)
    if o.get("check"):
        return check(o)
    with open(o["out"], "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(HEAD)
        got = rows(pos[0])
        w.writerows(got)
    print(f"{len(got)} rows in {o['out']}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
