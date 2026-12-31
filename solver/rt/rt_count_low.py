"""The states and the counts of the growing ways of solutions 1 to 3 at low D (notes/GROWING_WAYS_LOW_D.md).

    python3 solver/rt/rt_count_low.py echo SOLUTION STATE ... [--bar=1e-8] [--mutate=delta]
    python3 solver/rt/rt_count_low.py table [--boxes=solver/rt/data/rt_boxes.csv] [--csv=solver/rt/data/rt_modes.csv]
    python3 solver/rt/rt_count_low.py plot [--out=solver/rt/data/rt_growing_ways_low.csv]

echo compares the period Delta of each state (4 pi mu + 2 pi times the mean of the t-derivative of its first field, as
rt_shoot.py info prints it) with the rows of hp/data/solutions_all_D.csv at the same D and solution, whatever their method.
It exits 1 for a state with no row at its D or with a relative difference above --bar from every row at that D, which
means the state is another solution or another D. --mutate=delta scales the state's Delta by 1 + 10 bar and must fail.

table prints, per solution and D, the physical rows of the modes table at the largest M that has any, with the winding
box of that D and M when there is one, and exits 1 for a D whose physical rates differ by more than their constraint
allows between the largest two M.

plot writes the CSV of the picture, one row per growing rate at the largest M that has it at its solution and D (solution, D, M, rate in
RT's t, lambda per our tau, basis) from the modes table, which plot_growing_ways_low.py draws.
"""
import csv
import os
import sys
from decimal import Decimal

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import rt_shoot  # noqa: E402

ALL_D = os.path.join(HERE, "..", "..", "hp", "data", "solutions_all_D.csv")
MODES = os.path.join(HERE, "data", "rt_modes.csv")
BOXES = os.path.join(HERE, "data", "rt_boxes.csv")
OUT = os.path.join(HERE, "data", "rt_growing_ways_low.csv")


def state_delta(path):
    h, z = rt_shoot.read(path, W=False)
    s = z.sum(axis=0)
    M = h["M"]
    return h["D"] + h["D_lo"], 4 * np.pi * s[-1] + 2 * np.pi * s[M:2 * M].mean()


def echo(solution, paths, bar, mutate):
    rows = [r for r in csv.DictReader(open(ALL_D)) if r["solution"] == solution]
    bad = 0
    for p in paths:
        D, delta = state_delta(p)
        if mutate == "delta":
            delta *= 1 + 10 * bar
        near = [r for r in rows if abs(float(Decimal(r["D"])) - D) < 1e-9]
        if not near:
            print(f"FAIL {p}: D {D!r}, solution {solution}: no row of solutions_all_D.csv at that D")
            bad += 1
            continue
        best = min(near, key=lambda r: abs(delta / float(Decimal(r["Delta"])) - 1))
        rel = abs(delta / float(Decimal(best["Delta"])) - 1)
        ok = rel <= bar
        bad += not ok
        print(f"{'ok  ' if ok else 'FAIL'} {os.path.basename(p)}: D {D!r} Delta {delta:.15g} against {best['method']} M {best['M']} "
              f"{float(Decimal(best['Delta'])):.15g}, relative {rel:.1e} (bar {bar:g}, {len(near)} rows at that D)")
    return 1 if bad else 0


def physical(rows):
    return [r for r in rows if r["kind"] == "physical" and float(r["rate"]) > 0]


def table(modes, boxes):
    mrows = list(csv.DictReader(open(modes)))
    brows = list(csv.DictReader(open(boxes)))
    keys = sorted({(r["solution"], float(r["D"])) for r in mrows})
    bad = 0
    print("solution,D,M,count,rates,box_winding")
    for sol, D in keys:
        rr = [r for r in mrows if r["solution"] == sol and float(r["D"]) == D]
        Ms = sorted({int(r["M"]) for r in rr if physical([r])})
        if not Ms:
            print(f"{sol},{D:.10g},,0,,")
            continue
        M = Ms[-1]
        ph = physical([r for r in rr if int(r["M"]) == M])
        rates = sorted(float(r["rate"]) for r in ph if float(r["rate_im"]) == 0)
        box = [b["winding"] for b in brows if b["solution"] == sol and float(b["D"]) == D and int(b["M"]) == M]
        if len(Ms) > 1:
            lo = sorted(float(r["rate"]) for r in physical([r for r in rr if int(r["M"]) == Ms[-2]]) if float(r["rate_im"]) == 0)
            if len(lo) == len(rates) and max(abs(a - b) for a, b in zip(lo, rates)) > 1e-3:
                print(f"FAIL solution {sol} D {D}: rates at M {Ms[-2]} and {M} differ by more than 1e-3")
                bad += 1
        print(f"{sol},{D:.10g},{M},{len(ph)},{' '.join(f'{x:.6f}' for x in rates)},{';'.join(box)}")
    return 1 if bad else 0


def growing(modes):
    """the growing rates of each solution and D, each at the largest M that has it: (solution, D, M, rate, lambda, basis), sorted"""
    rows = [r for r in csv.DictReader(open(modes)) if r["kind"] == "physical" and float(r["rate"]) > 0]
    kept = []
    for r in sorted(rows, key=lambda r: -int(r["M"])):
        if not any(k["solution"] == r["solution"] and float(k["D"]) == float(r["D"]) and abs(float(k["rate"]) - float(r["rate"])) < 1e-3
                   for k in kept):
            kept.append(r)
    return sorted((r["solution"], float(r["D"]), int(r["M"]), float(r["rate"]), float(r["lambda"]), r["basis"]) for r in kept)


def write_plot_csv(modes, out):
    with open(out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["solution", "D", "M", "rate", "lambda", "basis"])
        for sol, D, M, a, la, basis in growing(modes):
            w.writerow([sol, repr(D), M, repr(a), repr(la), basis])
    print(f"wrote {out}")
    return 0


def main():
    pos = [a for a in sys.argv[1:] if not a.startswith("--")]
    kw = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--"))
    if not pos:
        sys.exit(__doc__)
    if pos[0] == "echo":
        sys.exit(echo(pos[1], pos[2:], float(kw.get("bar", 1e-8)), kw.get("mutate")))
    if pos[0] == "table":
        sys.exit(table(kw.get("csv", MODES), kw.get("boxes", BOXES)))
    if pos[0] == "plot":
        sys.exit(write_plot_csv(kw.get("csv", MODES), kw.get("out", OUT)))
    sys.exit(__doc__)


if __name__ == "__main__":
    main()
