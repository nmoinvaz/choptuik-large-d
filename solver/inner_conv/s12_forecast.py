#!/usr/bin/env python3
"""s12_forecast.py: forecasts of the period of solution 12 at finite D, made before any solve of it there (#1326).

limit_next.py's law with its own phase b(omega), and with the phase's three numbers of notes/PHASE_LEFT.md, fitted at D 14 and 20 to solutions 4 to 11
from data/phase_split.csv.  Neither uses a solved point of solution 12 at finite D.

    s12_forecast.py write                    data/s12_forecast.csv
    s12_forecast.py check [--mutate=shift]   the stored table against a new run, to 1e-9; shift moves one stored value by 1e-6 and must fail
    s12_forecast.py score [--write | --mutate=shift]
                                             data/s12_score.csv: the stored forecasts against the solved periods of hp/data/points_series_s12.csv and
                                             data/s12_low.csv (at a D with several solves the one with the most harmonics, then powers), the miss as
                                             (solved - forecast) / solved in percent; at D 20 also the miss of the forecast written before any run,
                                             and the step from solution 11 times (D - 2)^1.5, solution 11 from hp/data/points_log_s6_s11.csv.
                                             Without --write the stored table is compared; shift moves one solved period by 1e-6 and must fail.
Needs numpy and scipy.  About a minute, score a second."""
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [HERE, HERE + "/../../hp"]
MUT = next((a.split("=")[1] for a in sys.argv if a.startswith("--mutate=")), "")
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
FLAGS = sys.argv[1:]
sys.argv = sys.argv[:1]
import limit_next as N  # noqa: E402
import phase_split as P  # noqa: E402

TABLE = HERE + "/data/s12_forecast.csv"
DS = [1000, 300, 100, 60, 45, 36, 30, 27, 25, 24, 22, 21, 20]
SCORE = HERE + "/data/s12_score.csv"
WRITTEN = HERE + "/data/step_dip_forecast.csv"


def numbers():
    rows = list(csv.DictReader(open(P.TABLE))); return P.fit([(int(r["k"]), int(r["D"]), float(r["phase_left"])) for r in rows if int(r["D"]) in P.FIT])


def make():
    c = numbers(); out = []
    for D in DS:
        law = N.periods(12, [float(D)]).get(float(D), float("nan"))
        three = N.periods(12, [float(D)], phase=lambda w, D=D: P.formula(c, 12, D)).get(float(D), float("nan"))
        out.append([str(D), f"{law:.9f}", f"{three:.9f}"])
    return out


def score():
    def read(path):
        with open(path, encoding="utf-8") as f: return list(csv.DictReader(f))
    best = {}
    for r in read(HERE + "/../../hp/data/points_series_s12.csv") + read(HERE + "/data/s12_low.csv"):
        if r["solution"] == "12" and not r.get("start_moved_by") and (r["D"] not in best or (int(r["M"]), int(r["J"])) > (int(best[r["D"]]["M"]), int(best[r["D"]]["J"]))):
            best[r["D"]] = r
    eleven = next(float(r["Delta"]) for r in read(HERE + "/../../hp/data/points_log_s6_s11.csv") if r["solution"] == "11" and float(r["D"]) == 20)
    written = next(float(r["Delta"]) for r in read(WRITTEN) if r["solution"] == "12" and r["D"] == "20")
    out = [["D", "period_solved", "M", "J", "miss_law_percent", "miss_three_numbers_percent", "miss_written_forecast_percent", "step_times_n15"]]
    for r in read(TABLE):
        q = best.get(r["D"])
        if q is None: continue
        v = float(q["Delta"]) + 1e-6 * (MUT == "shift" and len(out) == 1)
        miss = lambda f: f"{100 * (v - f) / v:+.4f}"
        low = r["D"] == "20"
        out.append([r["D"], f"{v:.9f}", q["M"], q["J"], miss(float(r["period_law"])), miss(float(r["period_law_three_numbers"])),
                    miss(written) if low else "", f"{(v - eleven) * 18 ** 1.5:.3f}" if low else ""])
    return out


if __name__ == "__main__":
    if ARGS[:1] == ["score"]:
        got = score()
        if "--write" in FLAGS and not MUT:
            with open(SCORE, "w", newline="") as f: csv.writer(f, lineterminator="\n").writerows(got)
            print(*(",".join(r) for r in got), sep="\n")
            sys.exit(0)
        with open(SCORE) as f: old = list(csv.reader(f))
        bad = [(a, b) for a, b in zip(old, got) if a != b]
        ok = not bad and len(old) == len(got)
        print(("PASS" if ok else "FAIL") + f": {len(got) - 1} rows made, {len(old) - 1} stored, {len(bad)} differ")
        sys.exit(0 if ok else 1)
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
