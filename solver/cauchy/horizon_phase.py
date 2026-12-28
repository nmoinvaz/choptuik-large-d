#!/usr/bin/env python3
"""The wave on the Cauchy horizon as a complex number, against the wave on the past light cone: does it change sign where it nearly vanishes? (notes/CAUCHY_HORIZON.md, #1332)

On the horizon p is a function of ln r alone, nearly the pure tone Re(A e^{-i w ln r}), w = 2 pi/Delta. A is p's first harmonic in tau at a late s, times
e^{i w s} since ln r = s - tau, with the angle of m's first harmonic on the past light cone taken off, so that no choice of the origin of tau enters.

usage: horizon_phase.py run D:M:SOLUTION ... [--csv=FILE] [--send=16] [--points=N]    outer_patch.py's run from data/cone_data.csv, about 1 to 15 min a case
       horizon_phase.py table FILE ...       puts the rows of --csv files together as data/horizon_phase.csv
       horizon_phase.py check [--mutate=still|grid]    the stored rows: A at two values of s and on two grids agrees, and |A| is the wave of data/cauchy_horizon.csv
Mutations: still, A without the factor e^{i w s}; grid, the finer grid's A turned by 2 degrees."""
import csv
import math
import os
import sys

import numpy as np

import outer_patch as op

HERE = os.path.dirname(os.path.abspath(__file__))
HEAD = ["solution", "D", "M", "s", "re", "im", "size", "angle", "omega"]


def tone(f):
    M = len(f)
    return np.exp(-1j * np.pi * np.arange(M) / M) @ np.array([float(v) for v in f]) * 2 / M


def run(name, send, points=0):
    D, M, sol = name.split(":")
    far = float(D) >= 44
    o = op.Outer(name, 400 if far else 320, None, points)
    w, c, seen, eps = 2 * math.pi / float(o.Delta), tone(o.m0), [], o.eps
    o.eps = lambda b, p: seen.append(tone(p)) or eps(b, p)
    s = []
    o.run(60, 200 if far else 180, 0.14, send, 1e-60, lambda t: s.append(float(t.split()[1])) if t.strip().startswith("s ") else None)
    rows = []
    for at, a in list(zip(s, seen))[-2:]:
        A = a * np.exp(1j * w * at) * abs(c) / c
        rows.append([sol, D, points or M, f"{at:.2f}", f"{A.real:.6e}", f"{A.imag:.6e}", f"{abs(A):.6e}", f"{math.degrees(np.angle(A)):.2f}", f"{w:.9f}"])
    return rows


def write(path, rows):
    with open(path, "w", newline="") as f:
        csv.writer(f, lineterminator="\n").writerows([HEAD, *rows])


def check(mutate):
    wave = {}
    for r in csv.DictReader(open(os.path.join(HERE, "data", "cauchy_horizon.csv"))):
        wave.setdefault((r["solution"], round(float(r["D"]), 4)), math.sqrt(float(r["two_p2"])))
    rows = list(csv.DictReader(open(os.path.join(HERE, "data", "horizon_phase.csv"))))
    ok, grids = len(rows) > 0, {}
    for a, b in zip(rows[::2], rows[1::2]):
        x, y = (complex(float(r["re"]), float(r["im"])) * (np.exp(-1j * float(r["omega"]) * float(r["s"])) if mutate == "still" else 1) for r in (a, b))
        turn, size = abs(math.degrees(np.angle(y / x))), abs(abs(y) / wave[b["solution"], round(float(b["D"]), 4)] - 1)
        good = turn < 1 and size < 2e-3
        ok &= good
        grids.setdefault((b["solution"], b["D"]), []).append((int(b["M"]), y))
        print(f"{'ok  ' if good else 'FAIL'} solution {b['solution']}, D {float(b['D']):g}: size {abs(y):.4e}, angle {float(b['angle']):7.2f}, "
              f"turned by {turn:.2g} from s {a['s']} to {b['s']}, size off by {size:.1e}")
    for (k, D), v in grids.items():
        (_, x), (_, y) = v[0], v[-1]
        y = y * np.exp(1j * math.radians(2)) if mutate == "grid" else y
        turn, size = abs(math.degrees(np.angle(y / x))), abs(abs(y / x) - 1)
        good = len(v) > 1 and turn < 1 and size < 1e-3
        ok &= good
        print(f"{'ok  ' if good else 'FAIL'} solution {k}, D {float(D):g}: grids {', '.join(str(m) for m, _ in v)}: {turn:.1e} degrees and {size:.1e} of the size apart")
    return ok


if __name__ == "__main__":
    a = [v for v in sys.argv[1:] if not v.startswith("--")]
    kw = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
    if a[:1] == ["run"] and len(a) > 1:
        got = [r for name in a[1:] for r in run(name, float(kw.get("send", 16)), int(kw.get("points", 0)))]
        for r in got:
            print(*r, flush=True)
        if "csv" in kw:
            write(kw["csv"], got)
    elif a[:1] == ["table"] and len(a) > 1:
        write(os.path.join(HERE, "data", "horizon_phase.csv"), sorted((r for p in a[1:] for r in list(csv.reader(open(p)))[1:]), key=lambda r: (int(r[0]), float(r[1]), int(r[2]), float(r[3]))))
    elif a == ["check"] and kw.get("mutate") in (None, "still", "grid"):
        sys.exit(0 if check(kw.get("mutate")) else 1)
    else:
        sys.exit(__doc__)
