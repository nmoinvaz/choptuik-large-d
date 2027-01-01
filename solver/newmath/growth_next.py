#!/usr/bin/env python3
"""growth_next.py: the growing rates of solution 7 at D = 5 and 6 from those of solutions 4 to 6 (notes/GROWTH_LOW_D.md, section 11; #1326).

    growth_next.py [--write]                          growth_next.csv: forecast, solved rate and miss of each mode; and the control, solution 6 from 4 and 5
    growth_next.py --check [--mutate=size|shift|next]    the table is current and every miss is below the bar written before the rates were read: 0.5 % at D = 5, 1.5 % at D = 6. Exits 1 on a miss.
                                                      size: the center of solution 7 swings 2 % wider; shift: every mode one place up; next: its period is solution 6's

The lag of a mode behind the solution's own wave, in half turns (growth_low_d.Wave), is its number plus a small part that is read off as a function of the rate at the same D: a quadratic for odd
modes, one for even modes, a line for the fastest. Rates from growth_flow.csv, else growth_low_d.csv, as far as two grids agree within 1e-3; solved rates of solution 7 from flow_seven_modes.csv."""
import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent; OUT = HERE / "growth_next.csv"; ARGV = sys.argv[1:]; MUT = next((a[9:] for a in ARGV if a.startswith("--mutate=")), ""); BAR = {5.0: 0.5, 6.0: 1.5}
sys.path.insert(0, str(HERE)); sys.argv = sys.argv[:1]
import growth_low_d as g  # noqa: E402


def rows(name): return list(csv.DictReader(l for l in open(HERE / name) if l[0] != "#"))


def size(k, D):
    """period, and the largest sqrt2 phi at the center: half the mean rate times half the period"""
    for r in rows("rest_least.csv"):
        if r["solution"] == str(k) and float(r["D"]) == D: return 2 * float(r["half_period"]), float(r["mean_rate"]) * float(r["half_period"]) / 2
    r = next(r for r in rows("growth_low_d_path.csv") if r["solution"] == str(k) and float(r["D"]) == D); return float(r["period"]), float(r["size"])


def solved(k, D):
    """mode number -> rate; mode 2k - 1 is the fastest"""
    for name, key in (("growth_flow.csv", "state"), ("growth_low_d.csv", "grid")):
        runs = {}
        for r in rows(name):
            if r["solution"] == str(k) and float(r["D"]) == D and abs(float(r["phase"])) < 1e-6: runs.setdefault(r[key], []).append(float(r["rate"]))
        if len(runs) > 1: break
    a, b = (sorted(runs[q], reverse=True) for q in sorted(runs)[-2:]); out = {}
    for i, (u, v) in enumerate(zip(a, b)):
        if i == 2 * k - 1 or abs(u / v - 1) > 1e-3: break
        out[2 * k - 1 - i] = v
    return out


def rates(k, D, known, P, S):
    lag = []
    for m in known: w = g.Wave(D, *size(m, D)); lag += [(m, j, v, w.turns(v) - j) for j, v in solved(m, D).items()]
    fit = lambda keep, n: np.polyfit(*zip(*[(v, q) for m, j, v, q in lag if keep(m, j)]), n)
    odd, even, top = fit(lambda m, j: j % 2 and j < 2 * m - 1, 2), fit(lambda m, j: not j % 2, 2), fit(lambda m, j: j == 2 * m - 1, 1); w = g.Wave(D, P, S); up = MUT == "shift" and k == 7
    return [w.rate(lambda v: j + up + np.polyval(top if j == 2 * k - 1 else odd if j % 2 else even, v)) for j in range(1, 2 * k)]


def main():
    out, bad = ["D,mode,forecast,solved,miss_percent"], 0
    for D in (5.0, 6.0):
        s = solved(6, D); f = rates(6, D, (4, 5), *size(6, D)); print(f"D {D:g}, control, solution 6 from 4 and 5: within {max(abs(f[j - 1] / v - 1) for j, v in s.items()) * 100:.2f} %")
        P, S = size(7, D); S *= 1.02 if MUT == "size" else 1; P = size(6, D)[0] if MUT == "next" else P; f = rates(7, D, (4, 5, 6), P, S)
        s = sorted(sorted((float(r["rate"]) for r in rows("flow_seven_modes.csv") if float(r["D"]) == D and r["grid"] == "G3" and abs(float(r["phase"])) < 1e-6), reverse=True)[:13]); miss = [100 * (a / b - 1) for a, b in zip(f, s)]
        ok = len(f) == len(s) == 13 and np.abs(miss).max() < BAR[D]; bad += not ok; print("ok  " if ok else "FAIL", f"D {D:g}, solution 7 from 4 to 6: thirteen rates within {np.abs(miss).max():.2f} % (bar {BAR[D]} %)"); out += [f"{D:g},{j},{a:.4f},{b:.4f},{m:.2f}" for j, (a, b, m) in enumerate(zip(f, s, miss), 1)]
    text = "\n".join(out) + "\n"
    if "--write" in ARGV: OUT.write_text(text)
    if "--check" in ARGV: ok = OUT.read_text() == text; bad += not ok; print("ok  " if ok else "FAIL", "growth_next.csv is current")
    print("PASS" if not bad else "FAIL"); return bool(bad)


if __name__ == "__main__":
    sys.exit(main())
