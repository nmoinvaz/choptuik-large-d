#!/usr/bin/env python3
"""chain_finite.py: the growing rates of echoing solutions 2 to 5 at finite D, as one chain (#1326; notes/CHAIN_FINITE_D.md).

    python3 solver/newmath/chain_finite.py table RAWDIR        writes chain_finite_rates.csv from RAWDIR/sol*/*.json (RAWDIR = I1326-finite-modes of
                                                               choptuik-large-d-raw2: git clone git@github.com:nmoinvaz/choptuik-large-d-raw2, then
                                                               git archive origin/main I1326-finite-modes | tar -x -C SOMEWHERE), solver/inner_conv/data/
                                                               mode_finite.csv (rates) and mode_field.csv (D = infinity)

A rate L is one mode of the list of mode_finite.py, with L and 2 i omega + conj(L) one rate (the mirror Im L = omega).  Each solution at each D gives the
real rate (m = 0) and k - 1 dots (m = 1 to k - 1) in the order of Im L, folded to Im L in [0, omega].  change is the largest difference of the dot between
blocks A and B (mode_finite.csv), or the column `change` of mode_field.csv at D = infinity: the size of the error, as the task says; it is no bound.
A rate whose change exceeds 1e-3 is flagged keep = 0.  --mutate=swap exchanges two dots of one row's order and must make `check` exit 1.
"""
import csv
import glob
import json
import math
import os
import sys
from collections import defaultdict

import numpy as np

OPT = dict((a[2:].split("=", 1) + [""])[:2] for a in sys.argv[1:] if a.startswith("--"))
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
MUT = OPT.get("mutate", "")
HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "inner_conv", "data")
RATES = os.path.join(HERE, "chain_finite_rates.csv")
HEAD = ["solution", "D", "n", "omega", "m", "Re", "Im", "Im_over_omega", "change", "keep", "source"]
BAR = 1e-3


def fold(im, w):
    y = abs(im) % (2 * w)
    return min(y, 2 * w - y)


def omegas(raw):
    """(solution, D string as in mode_finite.csv) -> omega, from the JSON of block A"""
    out = {}
    for f in sorted(glob.glob(os.path.join(raw, "sol*", "*.json"))):
        d = json.load(open(f))
        if d.get("mutate") or d["tag"] != "A":
            continue
        D = "inf" if d["D"] is None else d["D"]
        out[(int(d["solution"]), D)] = d["omega"]
    return out


def table(raw):
    om = omegas(raw)
    blocks = defaultdict(lambda: defaultdict(list))
    for r in csv.DictReader(open(os.path.join(DATA, "mode_finite.csv"))):
        if r["role"] != "growing" or r["block"] not in ("A", "B") or r["D"] == "inf":
            continue
        blocks[(int(r["solution"]), r["D"])][r["block"]].append((float(r["rate_re"]), float(r["rate_im"])))
    out = []
    for (k, Ds), bl in blocks.items():
        D = float(Ds); w = om[(k, D if D != math.inf else "inf")] if (k, D) in om else om[(k, float(Ds))]
        lists = {b: sorted(([(a, fold(i, w)) for a, i in v]), key=lambda t: (t[1] > 1e-3, t[1])) for b, v in bl.items()}
        A, B = lists["A"], lists["B"]
        if not len(A) == len(B) == k:
            print(f"skipped solution {k} D {Ds}: blocks list {len(A)} and {len(B)} rates, not {k} (not counted)")
            continue
        for m, (a, b) in enumerate(zip(A, B)):
            ch = max(abs(a[0] - b[0]), abs(a[1] - b[1]))
            out.append([k, Ds, D - 2, w, m, a[0], a[1], a[1] / w, ch, int(ch <= BAR), "mode_finite.csv"])
    for k in range(2, 6):
        rows = [r for r in csv.DictReader(open(os.path.join(DATA, "mode_field.csv"))) if r["solution"] == str(k)]
        w = [float(r["rate_im"]) for r in rows if r["role"] == "test_only"][0]
        w = abs(w)
        sph = [(float(r["rate_re"]), float(r["rate_im"]), float(r["change"])) for r in rows if r["role"] == "spherical" and float(r["rate_im"]) >= -1e-9]
        sph = [s for s in sph if s[0] > 1.5 or s[1] > 1e-3]
        sph = sorted(sph, key=lambda t: (t[1] > 1e-3, t[1]))
        assert len(sph) == k, (k, sph)
        for m, (a, i, ch) in enumerate(sph):
            out.append([k, "inf", math.inf, w, m, a, fold(i, w), fold(i, w) / w, ch, int(ch <= BAR), "mode_field.csv"])
    out.sort(key=lambda r: (r[0], r[2], r[4]))
    with open(RATES, "w", newline="") as f:
        wr = csv.writer(f); wr.writerow(HEAD)
        for r in out:
            wr.writerow([r[0], r[1], r[2] if r[2] != math.inf else "inf", f"{r[3]:.10f}", r[4], f"{r[5]:.9f}", f"{r[6]:.9f}", f"{r[7]:.9f}", f"{r[8]:.2e}", r[9], r[10]])
    print(f"wrote {len(out)} rates of {len({(r[0], r[1]) for r in out})} cases to {RATES}; flagged keep = 0: {sum(1 - r[9] for r in out)}")
    return 0


def load():
    rows = []
    for r in csv.DictReader(open(RATES)):
        rows.append(dict(solution=int(r["solution"]), D=r["D"], n=float(r["n"]), omega=float(r["omega"]), m=int(r["m"]), Re=float(r["Re"]), Im=float(r["Im"]),
                         change=float(r["change"]), keep=int(r["keep"])))
    return rows



# ---- item 2: which unit puts the finite-D chain on the infinite-D one ------------------------------------------------------------------------
# THE RULE, fixed before any candidate was scored (committed ahead of `compare`):
#   Data: the dots of chain_finite_rates.csv (solutions 2 to 5; D = infinity included as a row with x = 0, 1/n = 0).  Each dot is one number m of one solution k.
#   A model gives L_m(k, D) = (Re, Im) for one dot number m from variables of the case, one linear least-squares fit per m and per component (la.lstsq, equal
#   weights, at least as many training rows as parameters, else the dot is not scored).  Candidates, with parameters per m and component:
#     M0 null      L = L_inf(k, m), the same solution's D = infinity dot                                           0
#     M1 omega     1, omega, omega^2                                                                                 3
#     M2 omega,x   1, omega, x      (x = J/(J + n/2), the cone average, from cone_law_J.csv: see jx())              3
#     M3 N         1, 1/N           (N = n/(2 (1 - x)) = J + n/2, the exponent's denominator at fixed lambda: z = (n/2 - lambda)/(1 - x))   2
#     M4 1/n       L_inf(k, m) + c_m/n                                                                               1
#     M5 k/n       L_inf(k, m) + c_m k/n      (added after the table of item 1 showed (Re L - 2) n of the real rate growing with k)   1
#   z itself holds the dot's own lambda, so it is not a variable one can predict with: N is its lambda-free part.
#   Splits: A fits solutions 2 to 4 (all D, and D = infinity) and scores solution 5 at D below infinity, dots m = 0 to 3 (m = 4 has no training dot);
#           B fits D above 300 (and infinity), all four solutions, and scores D = 300 and below.
#   Score: miss = |L_model - L_solved| in percent of one step S = 1.18 (|0.538 + 1.051i|, the step of the stored chains at D = infinity); the worst over the
#   scored dots of a split.  A candidate HOLDS when its worst is at most 5% in both splits.  The best is the lowest of the larger of the two worst misses; a tie
#   (within 10% of it) goes to the one with fewer parameters.  Planted truth: `plant` builds data from each candidate with known coefficients on the real design
#   (same k, D, omega, x) and noise 1e-4; `compare` is run on it and must name the planted candidate and hold; --mutate=labels shuffles the dot numbers.
STEP = 1.18
BARPCT = 5.0
NAMES = ["M0 null", "M1 omega", "M2 omega,x", "M3 N", "M4 1/n", "M5 k/n"]
NPAR = [0, 3, 3, 2, 1, 1]

if __name__ == "__main__":
    cmd = ARGS[0] if ARGS else ""
    if cmd == "table":
        sys.exit(table(ARGS[1]))
    print(__doc__)
    sys.exit(2)
