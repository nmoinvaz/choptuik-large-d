#!/usr/bin/env python3
"""polar_period.csv, the periods of polar_period, from the logs of runs.py, and the checks on it; and polar_probe.csv,
the probe of the Newton step, from logs of polar_period with POLAR_PROBE=1.

    python3 table.py collect LOGDIR... [--out polar_period.csv]
    python3 table.py probe SOLUTION=LOG[,DRIFTLOG]... [--out polar_probe.csv]
    python3 table.py check [--solutions 1,2] [--mutate grid|moved|other|shift]

check exits 1 unless, for each solution asked for, three grids or more converged, the two finest agree to TOL_GRID,
both moved starts return to their grid's period to TOL_MOVED, the finest grid agrees with the flow program
(notes/FLOW_PERIOD.md) to TOL_OTHER, and no state's own residual moves its period by more than TOL_OTHER (the shift of
runs.py --drift; without one the solution fails). The mutations shift one number and must make it exit 1. Solutions 1
and 2 pass. Solution 3 fails: no run of it converged.
"""
import argparse
import csv
import glob
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
CSV = os.path.join(HERE, "polar_period.csv")
PROBE = os.path.join(HERE, "polar_probe.csv")
FIELDS = ["run", "solution", "M", "S", "map", "steps", "refine", "move", "status", "period", "residual", "momentum",
          "tail", "seconds", "drift", "shift"]
# solver/newmath/flow_period, notes/FLOW_PERIOD.md section 2
OTHER = {1: 3.445452402227821, 2: 7.6963085225141584, 3: 11.324972345442421}
TOL_GRID = {1: 1e-11, 2: 1e-8, 3: 1e-5}
TOL_MOVED = {1: 1e-11, 2: 1e-8, 3: 1e-5}
TOL_OTHER = {1: 1e-11, 2: 1e-8, 3: 1e-5}


def read(path):
    lines = open(path).read().rstrip().split("\n")
    head = re.match(r"M (\d+) S (\d+) map (\S+) steps (\d+) refine (\S+) .* move (\S+) scale", lines[0])
    last = re.match(r"(converged|NOT converged) period (\S+) \S+ max\|res\| (\S+) momentum (\S+) tail (\S+) "
                    r".* seconds (\S+)", lines[-1])
    name = os.path.basename(path)[:-4]
    sol = re.match(r"s(\d)_M\d+(_plus|_minus)?$", name)  # first stages (_a) are left out
    if not (head and last and sol):
        return None
    row = dict(zip(FIELDS, [name, sol[1], *head.groups(), *last.groups()]))
    log = path[:-4] + "_drift.log"  # of runs.py --drift
    drift = os.path.exists(log) and re.search(r"^drift: period moves (\S+) .* moves it by (\S+); solve \S+ agrees$", open(log).read(), re.M)
    # drift: period per unit of residual at worst; shift: where the state's own residual would put the period
    row["drift"], row["shift"] = drift.groups() if drift else ("", "")
    if sol[2]:  # the move may belong to a first stage
        row["move"] = "0.001" if sol[2] == "_plus" else "-0.001"
    return row


def collect(dirs, out):
    rows = [r for d in dirs for p in sorted(glob.glob(os.path.join(d, "s*.log"))) if (r := read(p))]
    rows.sort(key=lambda r: (int(r["solution"]), float(r["move"]) != 0, int(r["M"]), float(r["move"])))
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, FIELDS, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print("%d runs written to %s" % (len(rows), out))


def probe(logs, out):
    """one row per step length e: the largest residual r at the state, and of r(z + e dz) - (1 - e) r"""
    rows = []
    for item in logs:
        sol, paths = item.split("=", 1)
        path, _, log = paths.partition(",")
        drift = ("", "")  # of the same state, from polar_period with POLAR_DRIFT=1
        if log:
            drift = re.search(r"^drift: period moves (\S+) .* moves it by (\S+); solve \S+ agrees$", open(log).read(),
                              re.M).groups()
        text = open(path).read()
        M = re.match(r"M (\d+) ", text)[1]
        size = re.search(r"^probe: max\|r\| (\S+), step", text, re.M)[1]
        if "the step is Newton's" not in text:
            sys.exit(path + ": the probe failed")
        rows += [(sol, M, e, size, off, *drift) for e, off in
                 re.findall(r"^probe: e (\S+): max\|r\(z \+ e dz\) - \(1 - e\) r\| (\S+)", text, re.M)]
    with open(out, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["solution", "M", "e", "residual", "rest", "drift", "shift"])
        w.writerows(rows)
    print("%d rows written to %s" % (len(rows), out))


def check(mutate, solutions):
    rows = list(csv.DictReader(open(CSV)))
    bad = []
    for sol in solutions or sorted(OTHER):
        mine = [r for r in rows if int(r["solution"]) == sol and r["status"] == "converged"]
        grids = sorted((int(r["M"]), float(r["period"])) for r in mine if float(r["move"]) == 0)
        moved = [(int(r["M"]), float(r["move"]), float(r["period"])) for r in mine if float(r["move"]) != 0]
        if len(grids) < 3:
            bad.append("solution %d: %d grids" % (sol, len(grids)))
        if not grids:
            bad.append("solution %d: nothing converged" % sol)
            continue
        shifts = [abs(float(r["shift"])) + (10 * TOL_OTHER[sol] if mutate == "shift" else 0) for r in mine if r["shift"]]
        if not shifts:
            bad.append("solution %d: no drift was measured" % sol)
        else:
            print("solution %d: drift at most %.1e, own residual moves the period by %.1e"
                  % (sol, max(float(r["drift"]) for r in mine if r["drift"]), max(shifts)))
            if not max(shifts) <= TOL_OTHER[sol]:
                bad.append("solution %d: the residual does not fix the period" % sol)
        at = dict(grids)
        finest = grids[-1][1]
        if mutate == "grid":
            finest += 10 * TOL_GRID[sol]
        step = abs(finest - grids[-2][1]) if len(grids) > 1 else float("nan")
        other = OTHER[sol] * (1 + (1e-5 if mutate == "other" else 0))
        print("solution %d: period %.13f on %d grids, last change %.1e, from the flow program %+.1e"
              % (sol, finest, len(grids), step, finest - other))
        if not step <= TOL_GRID[sol]:
            bad.append("solution %d: grids differ" % sol)
        if not abs(finest - other) <= TOL_OTHER[sol]:
            bad.append("solution %d: differs from the flow program" % sol)
        if sorted(s > 0 for _, s, _ in moved) != [False, True]:
            bad.append("solution %d: moved starts on both sides are missing" % sol)
        for M, s, p in moved:
            d = p + (10 * TOL_MOVED[sol] if mutate == "moved" else 0) - at.get(M, float("nan"))
            print("    M %d, start moved by %+g: %+.1e" % (M, s, d))
            if not abs(d) <= TOL_MOVED[sol]:
                bad.append("solution %d: moved start %+g does not return" % (sol, s))
    for b in bad:
        print("FAIL", b)
    if not bad:
        print("all checks pass")
    sys.exit(1 if bad else 0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("what", choices=["collect", "check", "probe"])
    ap.add_argument("dirs", nargs="*")
    ap.add_argument("--out")
    ap.add_argument("--solutions", type=lambda s: [int(k) for k in s.split(",")], help="for check; default all")
    ap.add_argument("--mutate", default="none", choices=["none", "grid", "moved", "other", "shift"])
    a = ap.parse_args()
    if a.what == "collect":
        collect(a.dirs, a.out or CSV)
    elif a.what == "probe":
        probe(a.dirs, a.out or PROBE)
    else:
        check(a.mutate, a.solutions)


if __name__ == "__main__":
    main()
