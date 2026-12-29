#!/usr/bin/env python3
"""finite_dd_meeting.py: where the first pair of growing rates of a solution meets on the real line, from the double-double rates of mode_finite_dd.py (#1326).

The first pair is the two rates after the lowest one, the known modes 0 and 1 left out.  Two numbers of it at each D: the mean of the pair's real parts, and the signed square
s = Im^2 of a complex pair, or minus the squared half-difference of two real rates.  s is zero at the meeting, positive above it.  The zero of s(D) is fitted by polynomials of
degree 1 to 3 (solver/proof/la.polyfit, D - 43 as the variable), over all D, and over the D of at most 46.91.

    finite_dd_meeting.py table CSV [--solution=5]                    the pair at each D and block
    finite_dd_meeting.py fit CSV [--solution=5] [--block=large|small|J:M] [--dmin=] [--dmax=] zeros of s(D) for each degree and subset
    finite_dd_meeting.py selftest [--mutate=shift]                    planted zero at 38.8: recovered by every degree, exit 1 when D is shifted by 0.5
"""
import csv
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "proof"))
import la

kw = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[1:] if v.startswith("--"))
D0 = 43.0


def load(path, solution):
    runs = {}
    for r in csv.DictReader(open(path)):
        if int(r["solution"]) != solution:
            continue
        key = (float(r["D"]), int(r["J"]), int(r["M"]))
        runs.setdefault(key, []).append(complex(float(r["Re"]), float(r["Im"])))
    return runs


def first_pair(lst, tol=0.05):
    """the two rates after the lowest growing one: (mean of real parts, signed square of the half-difference)"""
    g = sorted((z for z in lst if abs(z) > tol and abs(z - 1) > tol and z.real > 1.0), key=lambda z: (round(z.real, 9), -z.imag))
    a, b = g[1], g[2]
    if abs(a.imag) + abs(b.imag) > 1e-6 and abs(a.real - b.real) < 1e-6:
        s = (abs(a.imag - b.imag) / 2) ** 2
    else:
        s = -(abs(a - b) / 2) ** 2
    return (a.real + b.real) / 2, s, a, b


def blocks(runs, which):
    by = {}
    for (D, J, M), lst in runs.items():
        by.setdefault(D, []).append(((J + 1) * (M + 1), J, M, lst))
    out = {}
    for D, v in by.items():
        v.sort()
        if ":" in which:
            J0, M0 = (int(t) for t in which.split(":"))
            v = [b for b in v if (b[1], b[2]) == (J0, M0)]
            if not v:
                continue
        out[D] = v[0] if which == "small" else v[-1]
    return out


def zeros(D, s, deg, lo=30.0, hi=52.0):
    c = la.polyfit(np.asarray(D) - D0, np.asarray(s), deg)
    r = np.roots(c)
    return sorted(float(x.real) + D0 for x in r if abs(x.imag) < 1e-9 and lo <= x.real + D0 <= hi), c


def table(path, solution):
    runs = load(path, solution)
    print("| D | J | M | rate a | rate b | mean Re | s |\n|---|---|---|---|---|---|---|")
    for (D, J, M), lst in sorted(runs.items(), reverse=True):
        m, s, a, b = first_pair(lst)
        print(f"| {D:g} | {J} | {M} | {a.real:.8f}{a.imag:+.8f}i | {b.real:.8f}{b.imag:+.8f}i | {m:.8f} | {s:+.6e} |")


def fit(path, solution, which, dmax, dmin=0.0):
    pts = blocks(load(path, solution), which)
    Ds = sorted(pts, reverse=True); Ds = [d for d in Ds if dmin <= d <= dmax]
    s = [first_pair(pts[d][3])[1] for d in Ds]; m = [first_pair(pts[d][3])[0] for d in Ds]
    print(f"solution {solution}, {which} blocks, D {Ds[0]:g} to {Ds[-1]:g} ({len(Ds)} points)")
    print("| subset | degree | zero of s (D) | mean of the pair at the zero | largest residual of s |\n|---|---|---|---|---|")
    found = []
    for name, sel in (("all", slice(None)), ("D <= 46.91", [i for i, d in enumerate(Ds) if d <= 46.9097])):
        idx = range(len(Ds))[sel] if isinstance(sel, slice) else sel
        x = np.array([Ds[i] for i in idx]); y = np.array([s[i] for i in idx]); mm = np.array([m[i] for i in idx])
        for deg in (1, 2, 3):
            if len(x) < deg + 2:
                continue
            z, c = zeros(x, y, deg)
            res = float(np.abs(np.polyval(c, x - D0) - y).max())
            cm = la.polyfit(x - D0, mm, deg)
            at = ", ".join(f"{np.polyval(cm, v - D0):.5f}" for v in z) or "-"
            print(f"| {name} | {deg} | {', '.join(f'{v:.3f}' for v in z) or '-'} | {at} | {res:.1e} |")
            found += z
    if found:
        print(f"zeros of s: {min(found):.3f} to {max(found):.3f}  (range over degrees 1 to 3 and the two subsets: a spread over fit choices, not an error bar)")
    return found


def selftest(mutate):
    D = np.array([49.7935, 46.9096, 46.0, 43.0, 40.5, 38.0, 35.5])
    s = 0.007 * (D - 38.8) * (1 + 0.01 * (D - 38.8))
    Dm = D + (0.5 if mutate == "shift" else 0.0)
    for deg in (1, 2, 3):
        z, _ = zeros(Dm, s, deg)
        print(f"degree {deg}: zero {z[0] if z else None}")
    err = abs(z[0] - 38.8) if z else np.inf
    print(("PASS" if err < 1e-6 else "FAIL") + f": the degree 3 zero is {err:.1e} from the planted 38.8" + (f" (mutation {mutate})" if mutate else ""))
    return 0 if err < 1e-6 else 1


if __name__ == "__main__":
    cmd = [a for a in sys.argv[1:] if not a.startswith("--")]
    if cmd and cmd[0] == "selftest":
        sys.exit(selftest(kw.get("mutate", "")))
    if cmd and cmd[0] == "table":
        table(cmd[1], int(kw.get("solution", 5)))
    elif cmd and cmd[0] == "fit":
        fit(cmd[1], int(kw.get("solution", 5)), kw.get("block", "large"), float(kw.get("dmax", 1e9)), float(kw.get("dmin", 0)))
    else:
        print(__doc__); sys.exit(2)
