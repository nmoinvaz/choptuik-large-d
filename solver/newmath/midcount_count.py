#!/usr/bin/env python3
"""Counts the growing rates of flow states between D = 8 and D = 20 (#1326).

The rates are the output of `flow_period rates STATE count=26` (multipliers of the closed orbit, multishoot babe110), one
file sK_D_GRID.out per state and grid, with the state sK_D_GRID.txt beside it or in STATES. The grids differ in the points
next to the center (innermost domain: G1 20, G2 and G4 26, G3 28, G5 32; G4 and G5 keep the outer grid of G1; G6, G7, G8, G9
change only nn (G6 30, G9 26), nf or k of G1), so a rate that sits on the first nodes moves when the grid changes.

  midcount_count.py table DIR... [--states=DIR] [--write]
      midcount_rates.csv: every settled line above the cone's rate of every output, and whether every other grid has the
      same line. Prints the lines kept and the lines of one grid only. The command that writes the file is
      `FLOW_BIN=... python3 solver/newmath/midcount_count.py table DIR... --write`.
  midcount_count.py check [--mutate=drop|shift|cone|phase|solved]
      exits 1 unless every state has three grids, a settled real line at the cone's rate kappa / h within 1e-3 (`track` of
      the state; FLOW_BIN names the program), and 2k - 1 lines above it that every grid has within 1e-3 in rate and phase.
      A line one grid lacks is a false mode of the grid and is printed, not counted.
The rates come out per unit of -ln R, the clock of solver/rt/data/rt_modes.csv, and for solution 1 equal 1/gamma.
"""
import csv
import glob
import math
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
KW = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
MUT = KW.get("mutate")
ITER = re.compile(r"\s+it (\d+) residual (\S+)")
FLOOR = 1e-22
LINE = re.compile(r"\s+rate (\S+) phase (\S+) residual (\S+) change (\S+)")
NAME = re.compile(r"s(\d+)_([0-9.]+)_(G\d+)\.out$")
N0 = {"G1": 20, "G2": 26, "G3": 28, "G4": 26, "G5": 32, "G6": 20, "G7": 20, "G8": 20, "G9": 20}
SETTLED = 1e-10
TOL = 1e-3
FIELDS = ["solution", "D", "grid", "n0", "kind", "rate", "phase", "im", "residual", "change", "agreed", "cone", "h"]
CSV = os.path.join(HERE, "midcount_rates.csv")
BIN = os.path.expanduser(os.environ.get("FLOW_BIN", os.path.join(HERE, "flow_period", "target", "release", "flow_period")))


def head(state):
    with open(state) as f:
        f.readline()
        f.readline()
        return float(f.readline().split()[0])


def cone_rate(state):
    """kappa / h, kappa = int (1 - q^2) ds over the half period on the cone (flow_period.py cone)"""
    out = subprocess.run([BIN, "track", state], capture_output=True, text=True, check=True).stdout
    t = [list(map(float, r.split())) for r in out.split("\n") if r.strip()]
    h = head(state)
    s, q = [r[0] for r in t] + [h], [r[3] for r in t] + [t[0][3]]
    kappa = sum(((1 - q[i + 1]) + (1 - q[i])) * (s[i + 1] - s[i]) / 2 for i in range(len(t)))
    return kappa / h * (1.1 if MUT == "cone" else 1)


def read(out, state):
    """(cone, lines) of one output: the line at the cone's rate and the settled lines above it"""
    L = [tuple(map(float, m.groups())) for m in map(LINE.match, open(out)) if m]
    kr = cone_rate(state)
    real = [v for v in L if abs(v[1]) < 1e-6 and v[0] > 0.05 and max(v[2], v[3]) < SETTLED]
    cone = min(real, key=lambda v: abs(v[0] / kr - 1), default=None)
    if cone is None or abs(cone[0] / kr - 1) > 1e-3:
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
        log = p[:-4] + ".solve"
        if os.path.exists(log) and not solved(log):
            print(f"not solved, skipped: {p}", file=sys.stderr)
            continue
        cone, lines = read(p, st)
        lines = [v for v in lines if max(v[2], v[3]) < SETTLED]
        if MUT == "drop" and g == "G4" and lines:
            lines = lines[1:]
        if MUT == "shift" and g == "G4" and lines:
            lines[0] = (lines[0][0] + 0.01, *lines[0][1:])
        by.setdefault((k, D), {})[g] = (cone, lines, head(st))
    return by


def solved(log):
    """the solve printed SOLVED, or stopped at the floor of the arithmetic (a residual under 1e-22)"""
    lines = open(log).read().split("\n")
    res = [float(m[2]) for m in map(ITER.match, lines) if m]
    return MUT != "solved" and (any(r.startswith("SOLVED") for r in lines) or bool(res) and min(res) < FLOOR)


def split(G):
    """per grid: the lines every other grid has too, and the lines one of them lacks"""
    out = {}
    for g, (cone, lines, _) in G.items():
        keep = [v for v in lines if all(any(same(v, w) for w in G[o][1]) for o in G if o != g)]
        out[g] = (keep, [v for v in lines if v not in keep])
    return out


def show(v):
    return f"{v[0]:.4f}" + ("" if kind(v[1]) == "real" else f"@{abs(v[1]):.3f}")


def rows(by):
    out = []
    for (k, D), G in sorted(by.items(), key=lambda x: (x[0][0], float(x[0][1]))):
        sp = split(G)
        for g, (cone, lines, h) in G.items():
            for v in lines:
                out.append([k, D, g, N0[g], kind(v[1]), f"{v[0]:.9f}", f"{v[1]:.6f}", f"{v[1] / h:.6f}", f"{v[2]:.0e}", f"{v[3]:.0e}", int(v in sp[g][0]) if len(G) > 1 else "", f"{cone[0]:.9f}", f"{h:.12f}"])
    return out


def table():
    by = collect(ARGS[1:])
    for (k, D), G in sorted(by.items(), key=lambda x: (x[0][0], float(x[0][1]))):
        sp = split(G)
        for g, (cone, _, _) in G.items():
            keep, drop = sp[g]
            pairs = sum(kind(v[1]) == "complex" for v in keep) // 2
            print(f"s{k} D {D} {g}: cone {cone[0] if cone else None}, {len(keep)} in every grid ({pairs} complex pairs): " + " ".join(map(show, keep)) + (" | in one grid only: " + " ".join(map(show, drop)) if drop else ""))
    if "write" in KW:
        with open(CSV, "w", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(FIELDS)
            w.writerows(rows(by))
    return True


def selftest_solved():
    """solved() accepts a SOLVED log and a floor log, and refuses a log whose residual grows"""
    import tempfile
    logs = {
        "converged": ("  it 0 residual 1.0e-3 (x)\n  it 1 residual 2.0e-9 (x)\nSOLVED D 19 period 1\n", True),
        "floor": ("  it 0 residual 1.0e-3 (x)\n  it 5 residual 5.0e-26 (x)\nNOT SOLVED D 19 period 1\n", True),
        "growing": ("  it 0 residual 6.8e-11 (x)\n  it 1 residual 4.1e-5 (x)\nNOT SOLVED D 19 period 1\n", False),
    }
    ok = True
    with tempfile.TemporaryDirectory() as d:
        for name, (text, want) in logs.items():
            path = os.path.join(d, name + ".solve")
            with open(path, "w") as f:
                f.write(text)
            if solved(path) != want:
                print(f"FAIL solved() on the {name} log: wanted {want}")
                ok = False
    return ok


def check():
    ok = selftest_solved()
    by = collect(ARGS[1:])
    for (k, D), G in sorted(by.items(), key=lambda x: (x[0][0], float(x[0][1]))):
        if len(G) < 3:
            print(f"FAIL s{k} D {D}: {len(G)} grids, fewer than 3")
            ok = False
        for g, (cone, _, _) in G.items():
            if cone is None:
                print(f"FAIL s{k} D {D} {g}: no line at the cone's rate")
                ok = False
        for g, (keep, drop) in split(G).items():
            if len(keep) != 2 * k - 1:
                print(f"FAIL s{k} D {D} {g}: {len(keep)} lines in every grid above the cone, not {2 * k - 1}")
                ok = False
            if drop:
                print(f"  s{k} D {D} {g}: not counted, in one grid only: " + " ".join(map(show, drop)))
    print(f"{len(by)} states, {sum(len(G) > 2 for G in by.values())} with three grids")
    print("PASS" if ok else "FAIL")
    return ok


if __name__ == "__main__":
    sys.exit(not {"table": table, "check": check}[ARGS[0]]())
