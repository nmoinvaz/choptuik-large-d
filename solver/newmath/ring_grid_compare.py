#!/usr/bin/env python3
"""ring_grid_compare.py: the rings of one flow solution on two grids, ring by ring.

    ring_grid_compare.py A.csv B.csv [--solution=5] [--tx=1e-4] [--tp=1e-4] [--tt=1e-3] [--mutate=shift|drop]

A.csv and B.csv are ring_count.py tables (columns solution, D, x, y, trace, ...). Each ring of A is matched to the ring of B
at the same D with the nearest x, and the relative differences of x, y (the period P) and trace are printed. Exit 1 when a
ring of either table has no partner, or when a difference is above its bar: --tx and --tp for x and y, --tt for the trace.
--mutate=shift moves every x of B by 10^-3 relative and --mutate=drop removes one ring of B; both must exit 1."""
import csv
import sys

ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
KW = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
MUT = KW.get("mutate", "")


def read(path):
    return [dict(D=float(r["D"]), x=float(r["x"]), y=float(r["y"]), trace=float(r["trace"]), pair=r["pair"], solution=r["solution"])
            for r in csv.DictReader(open(path)) if r["solution"] == KW.get("solution", r["solution"])]


def main():
    a, b = read(ARGS[0]), read(ARGS[1])
    tx, tp, tt = (float(KW.get(k, v)) for k, v in (("tx", 1e-4), ("tp", 1e-4), ("tt", 1e-3)))
    if MUT == "shift":
        b = [dict(r, x=r["x"] * 1.001) for r in b]
    if MUT == "drop" and b:
        b = b[1:]
    bad = 0
    used = set()
    print("   D     pair      x_A          x_B      dx/x     dP/P    dtrace/trace")
    for r in sorted(a, key=lambda r: (r["D"], r["x"])):
        near = [(abs(q["x"] / r["x"] - 1), i) for i, q in enumerate(b) if abs(q["D"] - r["D"]) < 1e-9 and i not in used]
        if not near:
            print(f"{r['D']:>7g} {r['pair']:>4}  {r['x']:.8f}  no ring on the second grid")
            bad += 1
            continue
        _, i = min(near)
        used.add(i)
        q = b[i]
        dx, dp, dt = q["x"] / r["x"] - 1, q["y"] / r["y"] - 1, q["trace"] / r["trace"] - 1
        flag = abs(dx) > tx or abs(dp) > tp or abs(dt) > tt
        bad += flag
        print(f"{r['D']:>7g} {r['pair']:>4}  {r['x']:.8f}  {q['x']:.8f}  {dx:+.1e}  {dp:+.1e}  {dt:+.1e}" + ("  FAIL" if flag else ""))
    for i, q in enumerate(b):
        if i not in used and any(abs(q["D"] - r["D"]) < 1e-9 for r in a):
            print(f"{q['D']:>7g} {q['pair']:>4}  {q['x']:.8f}  a ring of the second grid with no partner on the first")
            bad += 1
    print("PASS" if not bad else f"FAIL: {bad}")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
