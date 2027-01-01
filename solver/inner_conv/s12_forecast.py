#!/usr/bin/env python3
"""s12_forecast.py: forecasts of the period of solution 12 at finite D, made before any solve of it there (#1326).

limit_next.py's law with its own phase b(omega), and with the phase's three numbers of notes/PHASE_LEFT.md, fitted at D 14 and 20 to solutions 4 to 11
from data/phase_split.csv.  Neither uses a solved point of solution 12 at finite D.

    s12_forecast.py write                    data/s12_forecast.csv
    s12_forecast.py check [--mutate=shift]   the stored table against a new run, to 1e-9; shift moves one stored value by 1e-6 and must fail
Needs numpy and scipy.  About a minute."""
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [HERE, HERE + "/../../hp"]
MUT = next((a.split("=")[1] for a in sys.argv if a.startswith("--mutate=")), "")
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
sys.argv = sys.argv[:1]
import limit_next as N  # noqa: E402
import phase_split as P  # noqa: E402

TABLE = HERE + "/data/s12_forecast.csv"
DS = [1000, 300, 100, 60, 45, 36, 30, 27, 25, 24, 22, 21, 20]


def numbers():
    rows = list(csv.DictReader(open(P.TABLE))); return P.fit([(int(r["k"]), int(r["D"]), float(r["phase_left"])) for r in rows if int(r["D"]) in P.FIT])


def make():
    c = numbers(); out = []
    for D in DS:
        law = N.periods(12, [float(D)]).get(float(D), float("nan"))
        three = N.periods(12, [float(D)], phase=lambda w, D=D: P.formula(c, 12, D)).get(float(D), float("nan"))
        out.append([str(D), f"{law:.9f}", f"{three:.9f}"])
    return out


if __name__ == "__main__":
    got = make(); head = ["D", "period_law", "period_law_three_numbers"]
    if ARGS[:1] == ["write"]:
        with open(TABLE, "w", newline="") as f: w = csv.writer(f, lineterminator="\n"); w.writerow(head); w.writerows(got)
        print(*(" ".join(r) for r in got), sep="\n")
        sys.exit(0)
    with open(TABLE) as f: old = list(csv.reader(f))[1:]
    if MUT == "shift": old[3][2] = f"{float(old[3][2]) + 1e-6:.9f}"
    worst = max(max(abs(float(a[1]) - float(b[1])), abs(float(a[2]) - float(b[2]))) for a, b in zip(old, got))
    ok = len(old) == len(got) and worst < 1e-9
    print(("PASS" if ok else "FAIL") + f": stored and new forecasts differ by {worst:.1e} at most")
    sys.exit(0 if ok else 1)
