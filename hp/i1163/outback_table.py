#!/usr/bin/env python3
"""Markdown table of outback.py's distinct ladder runs and the far points' reference pairs.

    python3 -I outback_table.py OUTBACK.csv OUTBACK_ref.csv > table.md
"""
import csv
import sys


def row(name, f0, fn0, dh0, dh1, dd0, dd1, fl, a, b, c):
    y = lambda s: "yes" if s in (True, "True") else "no"  # noqa: E731
    return (f"| {name} | {float(f0):.2e} | {float(fn0):.1e} | {float(dh0):.3e} | {float(dh1) / float(dh0):.6f} | "
            f"{float(dd0):+.3e} | {float(dd1) / float(dd0):+.2e} | {y(fl)} | {y(a)} | {y(b)} | {y(c)} |")


def main():
    rows = [r for r in csv.DictReader(open(sys.argv[1])) if r["distinct"] == "True"]
    ref = list(csv.DictReader(open(sys.argv[2])))
    print("| D | F at start | F after outer 0 | dh₀ | dh₁/dh₀ | dDelta₀ | dDelta₁/dDelta₀ | floor at outer 0 | S2a | S2b | S2c |")
    print("|---|---|---|---|---|---|---|---|---|---|---|")
    for r in sorted(rows, key=lambda r: int(r["D"])):
        print(row(r["D"], r["F0"], r["Fnew0"], r["dh0"], r["dh1"], r["dDelta0"], r["dDelta1"], r["inner_floor0"],
                  r["S2a"], r["S2b"], r["S2c"]))
    for r in ref:
        print(row(r["pair"], r["F0"], r["Fnew0"], r["dh0"], r["dh1"], r["dDelta0"], r["dDelta1"], r["inner_floor0"],
                  r["S2a"], r["S2b"], r["S2c"]))


if __name__ == "__main__":
    main()
