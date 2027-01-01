#!/usr/bin/env python3
"""The step of the echoing period from solution k to k + 1 at low D, from the closure formulas and one conjectured constant (notes/PERIOD_CLOSURE.md section 5, #1326).

With n = D - 2, w = 2 artanh(1/sqrt(D - 1)), m^2 = 2 - n/4 and mu = n/(2 w) the step of a long rest is 4 pi/[sqrt(z^2 - mu^2) + mu (pi - arccos(mu/z))] with z = m s
while z > mu, and 8 w/n otherwise. s, the distance of the center over half the period, is not derived. Conjecture: sinh(c n w) = sqrt(n)/(w s) with one c below D = 6,
taken from the second form at D = 6, where m = 1: c = arsinh(1)/(4 w(6)) = 0.228947.

  period_step.py table [--write]                 period_step.csv: every step whose two periods are solved at one D (hp/data/solutions_all_D.csv, and
                                                 for a solution it lacks the period of flow_period.csv)
  period_step.py check [--mutate=constant|swap]  exits 1 unless all steps from solution 3 on are met within 1.5 % from D 3.5 to 5.5 (except
                                                 the step 4 to 5 below D 3.6, which is missed by more than 1.5 %), and unless the rule fails
                                                 below D 3.3 by more than 2 % (its known limit)
"""
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..")
MUT = next((a[9:] for a in sys.argv if a.startswith("--mutate=")), "")
W = lambda D: 2 * math.atanh(1 / math.sqrt(D - 1))
C = math.asinh(1) / (4 * W(6)) * (1.05 if MUT == "constant" else 1)


def rule(D):
    n, w = D - 2, W(D)
    mu, z = n / (2 * w), math.sqrt(max(2 - n / 4, 0)) * math.sqrt(n) / (w * math.sinh(C * n * w))
    return 8 * w / n if D >= 6 or z <= mu else 4 * math.pi / (math.sqrt(z * z - mu * mu) + mu * (math.pi - math.acos(mu / z)))


def table():
    P = {}
    for r in csv.DictReader(open(os.path.join(ROOT, "hp", "data", "solutions_all_D.csv"))):
        if r["grade"] == "solved" and r["best"] == "1" and r["D"] != "inf" and 3.1 <= float(r["D"]) <= 14:
            P.setdefault(r["D"], {})[int(r["solution"])] = float(r["Delta"])
    for r in csv.DictReader(open(os.path.join(HERE, "flow_period.csv"))):
        if 3.1 <= float(r["D"]) <= 14:
            P.setdefault(r["D"], {}).setdefault(int(r["solution"]), float(r["period"]))
    rows = [(k, D, f"{q[k + 1] - q[k]:.8f}", f"{rule(float(D)):.6f}", f"{100 * (rule(float(D)) / (q[k + 1] - q[k]) - 1):+.2f}")
            for D, q in sorted(P.items(), key=lambda x: float(x[0])) for k in sorted(q) if k > 1 and k + 1 in q]
    if "--write" in sys.argv:
        with open(os.path.join(HERE, "period_step.csv"), "w", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(["solution", "D", "step", "rule", "miss_percent"])
            w.writerows(rows)
    print(len(rows), "steps")
    return True


def check():
    R = [(int(r["solution"]), float(r["D"]), float(r["step"])) for r in csv.DictReader(open(os.path.join(HERE, "period_step.csv")))]
    miss = {}
    for k, D, s in R:
        if k == 4 and D < 3.6:
            band = "4 to 5 below 3.6"
        elif k >= 3:
            band = "3.1 to 3.3" if D < 3.3 else "3.3 to 3.5" if D < 3.5 else "3.5 to 5.5" if D <= 5.5 else "5.5 to 14"
        else:
            continue
        miss.setdefault(band, []).append(100 * (rule(D + (0.1 if MUT == "swap" else 0)) / s - 1))
    for b, v in miss.items():
        print(f"D {b}: {len(v)} steps, miss {min(v):+.2f} to {max(v):+.2f} %")
    ok = max(map(abs, miss["3.5 to 5.5"])) < 1.5 and max(map(abs, miss["3.1 to 3.3"])) > 2 and max(map(abs, miss["4 to 5 below 3.6"])) > 1.5
    print("PASS" if ok else "FAIL")
    return ok


if __name__ == "__main__":
    do = {"table": table, "check": check}
    if len(sys.argv) < 2 or sys.argv[1] not in do:
        sys.exit(__doc__)
    sys.exit(0 if do[sys.argv[1]]() else 1)
