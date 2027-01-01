#!/usr/bin/env python3
"""Counts the growing rates of flow states between D = 8 and D = 20 (#1326).

The rates are the output of `flow_period rates STATE count=26` (multipliers of the closed orbit, multishoot babe110), one file
sK_D_GRID.out per state and grid, with the state sK_D_GRID.txt beside it or in STATES. The grids differ in the points next to the
center (G1 20, G2 26, G3 28 in the innermost domain), so a rate that sits on the first nodes moves when the grid changes.

  midcount_count.py table DIR... [--states=DIR] [--write]   midcount_rates.csv: every settled line above the cone's rate of every
                        output, with whether each other grid has the same line; prints the counts per solution and D
  midcount_count.py check [--mutate=drop|shift|cone|phase]   exits 1 unless, at every state with two grids, the lines above the
                        cone agree within 1e-3 in rate and phase, the cone's rate is within 5 % of 2 artanh(1/sqrt(D-1)) / h,
                        and the count of lines is 2k - 1. A line one grid lacks is printed as a candidate false mode.
The rates come out per unit of -ln R, the clock of solver/rt/data/rt_modes.csv, and for solution 1 equal 1/gamma.
"""
import csv
import glob
import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
KW = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
MUT = KW.get("mutate")
LINE = re.compile(r"\s+rate (\S+) phase (\S+) residual (\S+) change (\S+)")
NAME = re.compile(r"s(\d+)_([0-9.]+)_(G\d)\.out$")
N0 = {"G1": 20, "G2": 26, "G3": 28}
SETTLED = 1e-10
TOL = 1e-3
FIELDS = ["solution", "D", "grid", "n0", "kind", "rate", "phase", "residual", "change", "agreed", "cone"]
CSV = os.path.join(HERE, "midcount_rates.csv")


def half_period(state):
    with open(state) as f:
        f.readline()
        f.readline()
        return float(f.readline().split()[0])


def read(out, D, h):
    """(cone, lines) of one output: lines are (rate, phase, residual, change) above the cone, settled and not"""
    L = [tuple(map(float, m.groups())) for m in map(LINE.match, open(out)) if m]
    w = 2 * math.atanh(1 / math.sqrt(D - 1)) * (1.1 if MUT == "cone" else 1)
    real = [v for v in L if abs(v[1]) < 1e-6 and v[0] > 1e-7]
    cone = min(real, key=lambda v: abs(v[0] * h / w - 1), default=None)
    if cone is None or abs(cone[0] * h / w - 1) > 5e-2:
        return None, []
    return cone, [v for v in L if v[0] > cone[0] * (1 + 1e-9)]


def kind(phase):
    if abs(phase) < 1e-6:
        return "real"
    if abs(abs(phase) - math.pi) < 1e-5:
        return "negative"
    return "complex"


def same(a, b):
    dphase = abs(abs(a[1]) - abs(b[1])) + (MUT == "phase") * 0.01
    return kind(a[1]) == kind(b[1]) and abs(a[0] - b[0]) < TOL and dphase < TOL


def collect(dirs):
    states = KW.get("states")
    found = {}
    for d in dirs:
        for p in glob.glob(os.path.join(d, "s*_*_G*.out")):
            m = NAME.search(p)
            if m and os.path.getsize(p):
                found[int(m[1]), m[2], m[3]] = p
    by = {}
    for (k, D, g), p in sorted(found.items(), key=lambda x: (x[0][0], float(x[0][1]), x[0][2])):
        st = None
        for base in [os.path.dirname(p)] + ([states] if states else []):
            q = os.path.join(base, f"s{k}_{D}_{g}.txt")
            if os.path.exists(q):
                st = q
                break
        if st is None:
            print(f"no state for {p}", file=sys.stderr)
            continue
        cone, lines = read(p, float(D), half_period(st))
        lines = [v for v in lines if max(v[2], v[3]) < SETTLED]
        if MUT == "drop" and g == "G2" and lines:
            lines = lines[1:]
        if MUT == "shift" and g == "G2" and lines:
            lines[0] = (lines[0][0] + 0.01, *lines[0][1:])
        by.setdefault((k, D), {})[g] = (cone, lines)
    return by


def rows(by):
    out, ok = [], True
    for (k, D), G in sorted(by.items(), key=lambda x: (x[0][0], float(x[0][1]))):
        for g, (cone, lines) in G.items():
            for v in lines:
                others = [o for o in G if o != g]
                agreed = "" if not others else "".join(str(int(any(same(v, w) for w in G[o][1]))) for o in others)
                out.append([k, D, g, N0[g], kind(v[1]), f"{v[0]:.9f}", f"{v[1]:.6f}", f"{v[2]:.0e}", f"{v[3]:.0e}", agreed, f"{cone[0]:.9f}" if cone else ""])
    return out


def table():
    by = collect(ARGS[1:])
    R = rows(by)
    for (k, D), G in sorted(by.items(), key=lambda x: (x[0][0], float(x[0][1]))):
        for g, (cone, lines) in G.items():
            pairs = sum(kind(v[1]) == "complex" for v in lines) // 2
            print(f"s{k} D {D} {g}: cone {cone[0] if cone else None}, {len(lines)} lines, {pairs} complex pairs: " + " ".join(f"{v[0]:.4f}{'' if kind(v[1]) == 'real' else '@%.3f' % abs(v[1])}" for v in lines))
    if "write" in KW:
        with open(CSV, "w", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(FIELDS)
            w.writerows(R)
    return True


def check():
    by = collect([a for a in ARGS[1:]])
    ok = True
    for (k, D), G in sorted(by.items(), key=lambda x: (x[0][0], float(x[0][1]))):
        for g, (cone, lines) in G.items():
            if cone is None:
                print(f"FAIL s{k} D {D} {g}: no line at the cone's rate")
                ok = False
            elif len(lines) != 2 * k - 1:
                print(f"FAIL s{k} D {D} {g}: {len(lines)} lines above the cone, not {2 * k - 1}")
                ok = False
        if len(G) > 1:
            for g, (_, lines) in G.items():
                for o in G:
                    if o != g:
                        for v in lines:
                            if not any(same(v, w) for w in G[o][1]):
                                print(f"FAIL s{k} D {D}: line {v[0]:.6f} phase {v[1]:.4f} of {g} has no partner in {o} (candidate false mode)")
                                ok = False
    print(f"{len(by)} states, {sum(len(G) > 1 for G in by.values())} with two grids")
    print("PASS" if ok else "FAIL")
    return ok


if __name__ == "__main__":
    sys.exit(not {"table": table, "check": check}[ARGS[0]]())
