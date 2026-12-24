#!/usr/bin/env python3
"""The solutions walked up to large D, one row per solved stage, from the runs' json lines (#1326).

    python3 ladder_high_table.py RAW/I1326-ladder/high -o data/ladder_high_D.csv
    python3 ladder_high_table.py RAW/I1326-ladder/high --known=third_solution.csv [--mutate=row]

The run folders are named third, fourth or fifth, with a suffix after "_" for a side run (third_kf13, fourth_plain). kf is
the number of the last free harmonic of p1, h3_h1 the ratio of its harmonics 3 and 1, gain what turns |F| into Delta's
error, and change this stage's Delta minus the one before it of the same solution, D, M and tail or none. state is relative
to the folder given, and empty when a later stage of the same kf wrote over the file.

A folder named NAME_77 holds a repeat of NAME's runs with a second kf 7 stage. ladder_reduce.py ties the harmonics above a
stage's last free one by ratios that start from those the stage before it solved, so the first kf 7 stage takes h9/h7 from
the interpolated quotient table and the repeat from the row's own h7. A folder named NAME_q9 repeats them again with
quotient 9 taken from NAME's own states with harmonic 9 free (ladder_high_q9.py). At each D only the latest of NAME, NAME_77
and NAME_q9 is kept. The note column says where a row's tie of harmonic 9 comes from: with quotient 9 from the data at
D 47 and 74, solution 4's Delta is off by 2e-8 to 6e-8 at D 250 to 360, as its kf 9 runs show.

tail is ladder_reduce.py's --tail: the start's harmonics trusted, those above kf tied to the last free one by their ratios;
or none, when those are held at predicted values. kf 7 - kf 5 does not see the harmonics held or tied: solution 4's plain
walk is off its tail walk by 3.2e-6 at D 519, where its own kf 7 - kf 5 is 3e-9.

Solution 4's rows at D 747, 896 and 1291 have harmonics to 5 free: at kf 7 the slope's refinement in ladder_reduce.py does
not converge at D 747, and they were not pushed further. Their h9/h7 is therefore from the interpolated quotient table.

--known compares solution 3's row with the most harmonics free (9 or more) at each D with the held rows (released 11) of
hp/data/third_solution.csv (on wip/i1326-third-solve) and exits 1 when one is off by more than 1e-7, or none is
compared. --mutate=row moves each of our Delta by 1e-6, and the comparison must fail.
"""
import csv
import glob
import json
import os
import sys
from decimal import Decimal, getcontext

getcontext().prec = 50
NAMES = ["third", "fourth", "fifth"]
BAR = Decimal("1e-7")


def note(r, root):
    """where the tie of harmonic 9 comes from, for a row that does not solve it"""
    if r["kf"] >= 9:
        return ""
    if r["tail"] == "none":
        return "harmonics above kf held at predicted values"
    if r["folder"].endswith("_q9"):
        name = f"quot_D{float(r['D']):g}.json"
        path = os.path.join(root, r["folder"], "quot", name)
        with open(path if os.path.exists(path) else os.path.join(root, r["folder"], name)) as fh:
            table = json.load(fh)
        if "q9_extrapolated" in table:
            beyond = table["q9_extrapolated"]
        else:  # written by ladder_high_walk.py
            used = table["from_D"]["9"]
            beyond = not min(used) <= float(r["D"]) <= max(used)
        note = "quotient 9 " + ("extrapolated" if beyond else "interpolated") + " from the solution's own states"
        if r["solution"] == "fourth" and float(r["D"]) == 519:
            note += "; left out of the limit fit (Delta 2.5e-9 off the curve of D up to 425.1, 1.6e-10 off the curve of the fit)"
        return note
    old = "quotient 9 from D 47 and 74"
    return old + ": Delta off by 2e-8 to 6e-8 at D 250 to 360" if r["solution"] == "fourth" else old


def rows(root):
    out = []
    for path in glob.glob(os.path.join(root, "*", "D*.npz.jsonl")):
        folder = os.path.basename(os.path.dirname(path))
        name = folder.split("_")[0]
        if name not in NAMES:
            continue
        with open(path) as fh:
            lines = [r for r in map(json.loads, fh.read().splitlines()) if r["mutate"] == "none"]
        for i, r in enumerate(lines):
            state = os.path.relpath(path[:-6], root) if i == len(lines) - 1 else ""  # a later stage overwrote the file
            out.append(dict(solution=name, folder=folder, stage=i, D=r["D"], M=r["M"], kf=r["kf"], Delta=r["Delta"],
                            A=repr(r["A"]), h3_h1=f"{r['h']['3'] / r['h']['1']:.8f}", gain=f"{r['gain']:.3e}",
                            F=f"{r['F']:.3e}", tail=r["tail"] or "none", ks=r["ks"], utc=r["utc"], state=state))
    # solution 4 above D 519 with quotient 9 from D 47 and 74 is off by 4e-8 or more: not a result
    out = [r for r in out if not (r["folder"] in ("fourth", "fourth_77") and float(r["D"]) > 519)]
    rank = lambda r: {"": 0, "_77": 1, "_q9": 2}.get(r["folder"][len(r["solution"]):])  # side runs have none
    best = {}
    for r in out:
        r["note"] = note(r, root)
        if rank(r) is not None:
            key = (r["solution"], float(r["D"]))
            best[key] = max(best.get(key, 0), rank(r))
    out = [r for r in out if rank(r) is None or rank(r) == best[r["solution"], float(r["D"])]]
    out.sort(key=lambda r: (NAMES.index(r["solution"]), Decimal(r["D"]), r["M"], str(r["tail"]), r["kf"], r["folder"],
                            r["stage"]))
    last = {}
    for r in out:
        key = (r["solution"], r["D"], r["M"], r["tail"] == "none")
        r["change"] = f"{Decimal(r['Delta']) - last[key]:.3e}" if key in last else ""
        last[key] = Decimal(r["Delta"])
    return out


def known(table, path, mutate):
    with open(path) as fh:
        held = {Decimal(r["D"]): Decimal(r["Delta"]) for r in csv.DictReader(fh)
                if r["released"] == "11" and r["solution"] in ("third", "3")}
    n, bad, best = 0, 0, {}
    for r in table:
        if r["solution"] == "third" and r["kf"] >= 9 and r["M"] == 32 and Decimal(r["D"]) in held:
            best[Decimal(r["D"])] = r  # the rows come in order of kf
    for r in best.values():
        d = Decimal(r["Delta"]) + (Decimal("1e-6") if mutate == "row" else 0) - held[Decimal(r["D"])]
        ok = abs(d) <= BAR
        print(f"D {r['D']} kf {r['kf']} ({r['folder']}): ours minus the held row {d:.3e}: {'ok' if ok else 'FAIL'}")
        n, bad = n + 1, bad + (not ok)
    print(f"{n} rows compared, {bad} off by more than {BAR}")
    return 0 if n and not bad else 1


def main(argv):
    o = dict(o="", known="", mutate="none")
    pos = []
    i = 0
    while i < len(argv):
        a = argv[i]
        if a == "-o":
            o["o"], i = argv[i + 1], i + 1
        elif a.startswith("--"):
            key, v = a[2:].split("=", 1)
            if key not in o:
                raise SystemExit(f"unknown option --{key}")
            o[key] = v
        else:
            pos.append(a)
        i += 1
    table = rows(pos[0])
    if o["known"]:
        return known(table, o["known"], o["mutate"])
    cols = ["solution", "D", "M", "kf", "tail", "Delta", "A", "h3_h1", "gain", "F", "change", "ks", "utc", "state", "note"]
    with open(o["o"], "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        w.writerows(table)
    print(f"{o['o']}: {len(table)} rows")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
