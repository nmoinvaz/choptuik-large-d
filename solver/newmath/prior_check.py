#!/usr/bin/env python3
"""Which stored periods of the solutions 2, 3 and 4 solved by rtshoot rest on the solver's prior alone? (#1326)

    python3 solver/newmath/prior_check.py list TREE ... --out=POINTS.csv

TREE is a folder holding raw folders of the two raw-data repositories (I1328-rt-logs, I1326-third-dh610, I1326-lowd-mm5, I1326-third96-mm5,
I1326-low4-mm5, I1326-fourth-checks-mm5, I1326-s4low-win2), as `git archive` writes them. list finds for each point of hp/data/solutions_all_D.csv with
method RT, best 1 and grade solved the log of its solve, and from the log's lines which of rtshoot's three Newton paths made it:
noise (--noise, the weak directions fit with a prior), cut (--cut, the weak directions left at the start's values) and plain. Only the first has a prior.
"""
import csv
import glob
import json
import os
import re
import sys
from decimal import Decimal

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
TABLE = os.path.join(ROOT, "hp", "data", "solutions_all_D.csv")
SOLUTIONS = "234"
SOLVED = re.compile(r"^(?:\[ *[\d.]+ s\] )?SOLVED.*? D ([\d.]+) Delta ([\d.]+)(?: M (\d+))?")
NEWTON = re.compile(r"Newton .*; (\d+) unknowns")
AT = re.compile(r"^\[ *[\d.]+ s\] D \S+ M (\d+) kc")      # rtshoot walk names its M here
SAME = Decimal("2e-12")


def read(path):
    with open(path, newline="") as f: return list(csv.DictReader(f))


def stored():
    return [r for r in read(TABLE) if r["solution"] in SOLUTIONS and r["method"] == "RT" and r["best"] == "1" and r["grade"] == "solved"]


def mode_of(lines):
    """the Newton path of one solve, from what it printed"""
    text = "\n".join(lines)
    if re.search(r"^ +noise \S+: strong", text, re.M): return "noise"
    if re.search(r"^ +cut \S+ step", text, re.M): return "cut"
    if re.search(r"^ +Newton \|F\|", text, re.M): return "plain"
    return "unknown"


def command_of(lines):
    return next((s.strip() for s in lines if " newton " in s and "--" in s), "")


def solves(tree):
    """each SOLVED line of each log under tree, with the lines of its own solve"""
    for path in sorted(glob.glob(os.path.join(tree, "**", "*.log"), recursive=True)):
        with open(path, errors="replace") as f: lines = f.read().splitlines()
        first, size, walked = 0, None, 0
        for i, line in enumerate(lines):
            m = NEWTON.search(line)
            if m: size = int(m[1])
            m = AT.match(line)
            if m: walked = int(m[1])
            m = SOLVED.match(line)
            if not m: continue
            own = lines[first:i + 1]
            # without an M on its line: the walk's, or from 7 fields at each of 8 nodes, 3 at the center, 4 at the light cone, and mu
            M = int(m[3]) if m[3] else walked or ((size - 1) // 63 if size else 0)
            yield dict(D=Decimal(m[1]), Delta=Decimal(m[2]), M=M, log=os.path.relpath(path, tree), mode=mode_of(own), command=command_of(own), tree=tree)
            first = i + 1


def state_of(solve):
    base = os.path.join(solve["tree"], solve["log"][:-4])
    names = solve["command"].split(" newton ")[-1].split()
    return next((os.path.relpath(p, solve["tree"]) for p in [base + ".rts"] if os.path.exists(p)), os.path.basename(names[1]).removesuffix(".new") if len(names) > 1 else "")


def list_points(trees, out):
    found = [s for t in trees for s in solves(t)]
    rows, missing = [], 0
    for p in stored():
        D, Delta, M = Decimal(p["D"]), Decimal(p["Delta"]), int(p["M"])
        tol = max(SAME, Decimal(1).scaleb(Delta.as_tuple().exponent))
        hit = [s for s in found if abs(s["D"] - D) < Decimal("1e-11") and abs(s["Delta"] - Delta) <= tol and s["M"] == M]
        best = min(hit, key=lambda s: (abs(s["Delta"] - Delta), not s["command"], s["log"]), default=None)
        missing += best is None
        rows.append(dict(solution=p["solution"], D=p["D"], M=p["M"], Delta=p["Delta"], error=p["error"], table=os.path.basename(p["source"]),
                         mode=best["mode"] if best else "", log=best["log"] if best else "", command=best["command"] if best else ""))
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    count = {}
    for r in rows: count[r["solution"], r["table"], r["mode"]] = count.get((r["solution"], r["table"], r["mode"]), 0) + 1
    for k, n in sorted(count.items()): print(f"solution {k[0]} {k[1]} mode {k[2] or '-'}: {n}")
    print(f"{len(rows)} points, {missing} without a log")
    return 0


def main():
    args = [v for v in sys.argv[1:] if not v.startswith("--")]
    kw = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
    if args[:1] == ["list"] and len(args) > 1 and "out" in kw: return list_points(args[1:], kw["out"])
    sys.exit(__doc__)


if __name__ == "__main__":
    sys.exit(main())
