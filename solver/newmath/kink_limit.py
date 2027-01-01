#!/usr/bin/env python3
"""kink_limit.py: how smooth a perturbation must be at the past light cone before its growth is that of a mode (notes/KINK_RATE.md, section on the limit; #1326).

    kink_limit.py [--check] [--mutate=area|step|ray]   S = (D-2)/(2a) for each state of flow_period_cone.csv, a = kappa/h the rate at which light rays leave the cone, against the formula
                                                       S = (D-2) Delta/(8 arcoth sqrt(D-1)), which is exact when a half period holds one exact reversal.  --check: solutions 3 and up within
                                                       0.15 % from D 4 to 5.5, the steps of S at D = 6 within 0.01 of 2, at D = 4 within 0.02 of 1.40; exit 1 on a miss"""
import csv
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent; MUT = next((a[9:] for a in sys.argv if a.startswith("--mutate=")), "")


def rows():
    h = {(r["solution"], r["D"]): float(r["period"]) / 2 for r in csv.DictReader(open(HERE / "flow_period.csv"))}
    for r in csv.DictReader(open(HERE / "flow_period_cone.csv")):
        if (r["solution"], r["D"]) not in h: continue
        D, t = float(r["D"]), h[r["solution"], r["D"]]; w = 2 * math.atanh(1 / math.sqrt(D - (1.5 if MUT == "area" else 1)))
        yield int(r["solution"]), D, (D - 2) * t / (2 * float(r["kappa"]) * (1.01 if MUT == "ray" and r["solution"] == "5" else 1)), (D - 2) * t / (2 * w)


def main():
    R = {(k, D): (s, f) for k, D, s, f in rows()}; bad = 0
    for D in sorted({D for _, D in R}):
        q = {k: R[k, D] for k in range(1, 12) if (k, D) in R}; print(f"D {D:g}:", "  ".join(f"{k}: {s:.3f} ({100 * (s / f - 1):+.2f} %)" for k, (s, f) in q.items()), "| steps", " ".join(f"{q[k + 1][0] - q[k][0]:.3f}" for k in q if k + 1 in q))
    if "--check" not in sys.argv: return 0
    far = max(abs(s / f - 1) for (k, D), (s, f) in R.items() if k >= 3 and D <= 5.5); six = [R[k + 1, 6.0][0] - R[k, 6.0][0] + (.02 if MUT == "step" else 0) for k in (4, 5)]; four = [R[k + 1, 4.0][0] - R[k, 4.0][0] for k in (3, 4, 5)]
    for name, ok in ((f"formula, solutions 3 and up, D 4 to 5.5: {100 * far:.2f} % at most", far < .0015), (f"steps at D = 6: {six}", all(abs(v - 2) < .01 for v in six)), (f"steps at D = 4: {four}", all(abs(v - 1.4) < .02 for v in four))):
        bad += not ok; print("ok  " if ok else "FAIL", name)
    print("PASS" if not bad else "FAIL"); return bool(bad)


if __name__ == "__main__":
    sys.exit(main())
