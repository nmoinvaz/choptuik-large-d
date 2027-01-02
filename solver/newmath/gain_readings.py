#!/usr/bin/env python3
"""The gain of the loop of story_oscillator.py read from each state's own center, at each depth z and for each cut of the rest (#1326).

story_oscillator.gain_of is taken as it is: |L| and the turn of L from one depth z and the shares x of a rest up to the cut. The center's path, and with it
v = ln(time left) + sqrt(D - 1) A - h / 2 at the start of a rest, comes from the stored state itself, not from tabulated courses. Solutions 3 to 7, D 3.5
to 5; solution 7 is stored at D 4.69, 4.7668 and 5 only. The gain so defined leaves out the ends of the integral.

  python3 solver/newmath/gain_readings.py write DIR                 gain_readings.csv
  python3 solver/newmath/gain_readings.py check DIR [--mutate=s]    the CSV calculated again and held against story_oscillator.csv; exit 1 on a miss.
                                                                    s: v (v moved by +0.02), cut (the wrong cut), period, mass, sign, factor

DIR holds the raw folders that rest_gain.py lists; the flow states need flow_period built, or FLOW_PERIOD_BIN. Float64, mpmath for the Bessel functions.
--procs=N (1) runs N states at once, --cache=DIR keeps states taken out of git."""
import csv
import math
import os
import sys
from multiprocessing import get_context

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
CSV = os.path.join(HERE, "gain_readings.csv")
KW = dict(a[2:].partition("=")[::2] for a in sys.argv[1:] if a.startswith("--"))
MUT = KW.get("mutate")
FIELDS = ["table", "D", "solution", "z", "cut", "v", "size", "turns"]
DEPTHS = [round(0.4 + 0.05 * i, 2) for i in range(16)]
CUTS = [round(0.55 + 0.05 * i, 2) for i in range(6)]
CUT = 0.7
SOLUTIONS = (3, 4, 5, 6, 7)
AGAIN = 1e-5        # most difference from the CSV, in L
AGREE = 0.005       # most difference from story_oscillator.csv at D 4, in L: its course is from solution_harmonics.csv, not from the state


def modules():
    argv, sys.argv = sys.argv, sys.argv[:1]
    sys.path.insert(0, HERE)
    import rest_gain as rg
    import rest_wave as rw
    import story_oscillator as so
    sys.argv = argv
    return rg, rw, so


def states():
    """one stored state for each (solution, D)"""
    rg, _, _ = modules()
    more = [(5, 5.0, rg.FL + "s5_5_G2.txt"), (6, 5.0, rg.FL6 + "sol/s6_5_G2.txt")]
    more += [(7, D, f"raw2:I1326-flow7-mm5/sol/s7_{D:g}_G2_up.txt") for D in (4.69, 4.7668, 5.0)]
    out = {}
    for k, D, path in rg.STATES + rg.FLOWSTATES + more:
        if k in SOLUTIONS and 3.5 <= D <= 5:
            out.setdefault((D, k), path)
    return [(D, k, path) for (D, k), path in sorted(out.items())]


def read(directory, cache, D, k, path):
    """the center during a rest, as story_oscillator.rest_of gives it, but up to any cut"""
    rg, rw, _ = modules()
    full = rg.resolve(directory, path, cache)
    R = rg.FlowRest(full) if full.endswith(".txt") else rw.Rest(directory, (k, D), full)
    assert abs(R.D - D) < 1e-4, (R.D, D)
    f, L, F = R.path
    A, share = float(f[-1]), (L[0] - L) / (L[0] - L[-1])
    v = float(L[0] + R.s * A - R.h / 2) + (0.02 if MUT == "v" else 0.0)

    def up_to(cut):
        x = np.linspace(0.04, cut, 160)
        return dict(D=D, h=R.h, A=A, x=x, g=np.interp(x, share, f) / A, G=np.interp(x, share, F) * R.h / A, v=v)
    return up_to, v


def gains(job):
    directory, cache, D, k, path = job
    _, _, so = modules()
    so.MUT = MUT
    up_to, v = read(directory, cache, D, k, path)
    rows = []
    for cut in CUTS:
        c = up_to(cut - 0.1 if MUT == "cut" else cut)
        for z in DEPTHS:
            L = so.gain_of(c, depths=(z,))
            rows.append(dict(table="grid", D=D, solution=k, z=z, cut=cut, v=v, size=abs(L), turns=float(np.angle(L) / 2 / math.pi)))
    return rows


def summary(grid):
    """least: the lowest |L| over z at each cut; spread: its largest minus smallest over solutions 4 to 6 at one D; cross: the D where it is 1, linear in D"""
    least = {}
    for r in grid:
        key = (r["D"], r["solution"], r["cut"])
        if key not in least or r["size"] < least[key]["size"]:
            least[key] = dict(r, table="least")
    out = [least[key] for key in sorted(least)]
    for D in sorted({r["D"] for r in grid}):
        for cut in CUTS:
            v = [least[D, k, cut]["size"] for k in (4, 5, 6) if (D, k, cut) in least]
            if len(v) == 3:
                out.append(dict(table="spread", D=D, solution="", z="", cut=cut, v="", size=max(v) - min(v), turns=""))
    for k in SOLUTIONS:
        for cut in CUTS:
            line = sorted((D, r["size"] - 1) for (D, j, c), r in least.items() if j == k and c == cut)
            for (a, fa), (b, fb) in zip(line, line[1:]):
                if fa * fb < 0:
                    out.append(dict(table="cross", D=a - fa * (b - a) / (fb - fa), solution=k, z="", cut=cut, v="", size=1.0, turns=""))
    return out


def grid_rows(directory):
    cache = KW.get("cache", "/tmp/gain_readings_states")
    jobs = [(directory, cache, D, k, path) for D, k, path in states()]
    out = []
    with get_context("spawn").Pool(int(KW.get("procs", 1))) as pool:
        for rows in pool.imap(gains, jobs, chunksize=1):
            r = next(r for r in rows if r["cut"] == CUT and r["z"] == min(DEPTHS))
            low = min((r for r in rows if r["cut"] == CUT), key=lambda r: r["size"])
            print(f"D {r['D']:g}, solution {r['solution']}: v {r['v']:.4f}, lowest |L| {low['size']:.4f} at z {low['z']:g}", flush=True)
            out += rows
    return out


def text(r):
    return {k: (f"{v:.6g}" if isinstance(v, float) else str(v)) for k, v in r.items()}


def write(directory):
    grid = grid_rows(directory)
    with open(CSV, "w", newline="") as f:
        w = csv.DictWriter(f, FIELDS, lineterminator="\n")
        w.writeheader()
        w.writerows(text(r) for r in grid + summary(grid))
    return report(grid)


def report(grid):
    S = summary(grid)
    for r in S:
        if r["table"] == "spread" and r["cut"] == CUT:
            print(f"D {r['D']:g}: lowest |L| of solutions 4 to 6 spreads over {r['size']:.4f}")
    for r in S:
        if r["table"] == "cross" and r["cut"] == CUT:
            print(f"solution {r['solution']}: lowest |L| is 1 at D {r['D']:.3f}")
    return 0


def check(directory):
    grid = grid_rows(directory)
    report(grid)
    old = {(r["D"], r["solution"], r["z"], r["cut"]): r for r in csv.DictReader(open(CSV)) if r["table"] == "grid"}
    L = lambda r: float(r["size"]) * np.exp(2j * math.pi * float(r["turns"]))  # noqa: E731
    new = {(t["D"], t["solution"], t["z"], t["cut"]): t for t in map(text, grid)}
    again = max(abs(L(new[k]) - L(old[k])) for k in new) if set(new) == set(old) else math.inf
    ok = again < AGAIN
    print(("pass: " if ok else "FAIL: ") + f"{len(new)} gains against the CSV, largest difference {again:.1e}")
    other = []
    for r in csv.DictReader(open(os.path.join(HERE, "story_oscillator.csv"))):
        if r["table"] != "reading" or int(r["solution"]) not in SOLUTIONS:
            continue
        kind, val = r["name"].split("_")
        size, turn = map(float, r["value"].split())
        val = f"{float(val):g}"
        keys = [("4", r["solution"], val, "0.7")] if kind == "depth" else [("4", r["solution"], z, val) for z in ("0.6", "1")]
        if all(k in new for k in keys):     # the end_ rows are the mean of z 0.6 and 1
            other.append((abs(sum(L(new[k]) for k in keys) / len(keys) - size * np.exp(2j * math.pi * turn)), (int(r["solution"]), kind, val)))
    worst = max(other, default=(math.inf, None), key=lambda q: q[0])
    good = len(other) >= 20 and worst[0] < AGREE
    print(("pass: " if good else "FAIL: ") + f"{len(other)} gains at D 4 against story_oscillator.csv, largest difference {worst[0]:.4f} at {worst[1]}, bar {AGREE}")
    return 0 if ok and good else 1


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    if len(args) != 2 or args[0] not in ("write", "check"):
        sys.exit(__doc__)
    if args[0] == "write" and MUT:
        sys.exit("write takes no --mutate=")
    sys.exit({"write": write, "check": check}[args[0]](args[1]))
