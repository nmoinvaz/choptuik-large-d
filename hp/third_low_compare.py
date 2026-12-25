#!/usr/bin/env python3
"""Delta of the third solution in RT and in form S at the same D, from the raw folder of #1328.

    python3 third_low_compare.py RAW/I1326-third-dh610 [--D=25.1407,22.1407,...]

Prints one line per D that has an RT row and a form S row: the RT value at each M (M 64 is a regrid of the M 48 solution,
cut 1e-2), form S's value at each M and kf (`full` is every harmonic freed; at M 32 it is the walk's kf 13 state), and
RT minus S. The D 14.2032 and D 28.1407 rows of form S at M 48 are the grid checks of #1328. Exit 1 when no D has both.
"""
import sys

import mpmath as mp

import third_low_csv as t


def main():
    a = sys.argv[1:]
    if not a or a[0].startswith("-"):
        raise SystemExit(__doc__)
    want = [x for o in a[1:] if o.startswith("--D=") for x in o[4:].split(",")]
    rows = t.build(a[0]) + [dict(solution=3, D=r["D"], Delta=r["Delta"], form="S full", M=r["M"], error="", constraint="", seconds="")
                            for r in t.rows_s(a[0], full32=True) if r["kf"] == 0 and r["M"] == 32]
    byd = {}
    for r in rows:
        byd.setdefault(float(r["D"]), {})[(r["form"], r["M"])] = mp.mpf(r["Delta"])
    n = 0
    print("D, then Delta of each (form, M), then RT minus S at the largest M of each")
    for d in sorted(byd, reverse=True):
        v = byd[d]
        rt = {k: x for k, x in v.items() if k[0] == "RT"}
        s = {k: x for k, x in v.items() if k[0] != "RT"}
        if not rt or not s or (want and not any(abs(float(w) - d) < 1e-9 for w in want)):
            continue
        n += 1
        top = lambda dd: dd[max(dd, key=lambda k: k[1])]
        print(f"{d:.4f}  " + "  ".join(f"{k[0]} M{k[1]} {mp.nstr(x, 15)}" for k, x in sorted(v.items(), key=lambda kv: (kv[0][0] == "RT", kv[0][1])))
              + f"  RT-S {mp.nstr(top(rt) - top(s), 3)}")
    return 0 if n else 1


if __name__ == "__main__":
    sys.exit(main())
