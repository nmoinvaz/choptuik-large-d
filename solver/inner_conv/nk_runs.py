#!/usr/bin/env python3
"""data/nk_runs.csv: the verdicts of nk_point.py read from its logs, one row per run (#361, proof/A_all.md section 6).

    python3 nk_runs.py LOG... [--out=data/nk_runs.csv]

near, high_powers, high_harmonics, omega: the bounds of the four kinds of columns of 1 - X'F'; Z is the largest and must be below 1. radius: of the ball of the one solution; Delta +- Delta_err holds for that solution.
"""
import csv
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
NAMES = ["D", "rho", "J", "M", "Jc", "Mc", "M2", "near", "high_powers", "high_harmonics", "omega", "Z", "C", "radius", "Delta", "Delta_err", "closes"]


def row(path):
    t = open(path).read(); f = r"([-+.\de]+)"
    a = re.search(rf"D (\S+) rho \S+ J (\d+) M (\d+), centre (\d+), (\d+)", t); b = re.search(rf"block {f} at .*?next to it {f} at .*?j > \d+: {f}; \|mu\| > (\d+): {f}; w: {f}\s+Z = {f}", t); c = re.search(rf"\|X' F''\| <= {f}", t)
    d = re.search(rf"^(CLOSES|DOES NOT CLOSE): .*? rho (\S+): one solution within {f} of the centre; Delta = \[{f} \+/- {f}\]", t, re.M); near = max(b.group(1), b.group(2), key=float)
    return [a.group(1), d.group(2), *a.group(2, 3, 4, 5), b.group(4), near, b.group(3), b.group(5), b.group(6), b.group(7), c.group(1), d.group(3), d.group(4), d.group(5), "yes" if d.group(1) == "CLOSES" else "no"]


def main():
    logs = [v for v in sys.argv[1:] if not v.startswith("--")]; out = next((v[6:] for v in sys.argv[1:] if v.startswith("--out=")), os.path.join(HERE, "data", "nk_runs.csv"))
    rows = sorted((row(p) for p in logs), key=lambda r: -float(r[0]))
    with open(out, "w", newline="") as f: csv.writer(f, lineterminator="\n").writerows([NAMES, *rows])
    print(f"{len(rows)} runs written to {out}")


if __name__ == "__main__": main()
