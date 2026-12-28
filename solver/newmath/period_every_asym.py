#!/usr/bin/env python3
"""Large-k form at fixed D: Delta(k, D) = s k + a + b/k, from the solved points (#1326, notes/PERIOD_EVERY.md section 3).

    python3 solver/newmath/period_every_asym.py OUT.csv [OUT_INTERP.csv]     # writes the table: D, window of k, s n^1.5, a, b, spreads; the second file: the miss of the average of the two neighbours (period_every_asym_interp.csv)
    python3 solver/newmath/period_every_asym.py OUT.csv --mutate=labels    # every k label doubled: the check must fail (exit 1)

n = D - 2.  The period of each solution k is interpolated in ln n by a cubic spline of ln Delta (hp/data/solutions_all_D.csv, best = 1, solved,
limit_miss_table.csv rows not suspect, period_all_unseen.csv), and only inside its solved range.  At each D the numbers use the solutions k >= 2
that have a value there.  s and a come from the last 3 (or 4) of them, b from the last 5 or more; the spread is the largest change between those
choices.  It is a spread over fit choices and window choices, not an enclosure.  Fits go through la.lstsq.  Needs scipy and the python-flint-free
numpy of the repository; no longdouble."""
import csv, collections, math, os, sys
import numpy as np
from scipy.interpolate import CubicSpline
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
sys.path[:0] = [os.path.join(ROOT, "solver", "proof")]
import la  # noqa: E402

MUT = "--mutate=labels" in sys.argv
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]


def rows():
    r, src = {}, lambda p: csv.DictReader(open(os.path.join(ROOT, p)))
    for q in src("hp/data/solutions_all_D.csv"):
        if q["best"] == "1" and q["grade"] == "solved" and q["D"] not in ("inf", ""):
            r[(int(q["solution"]), float(q["D"]))] = float(q["Delta"])
    for q in src("solver/inner_conv/data/limit_miss_table.csv"):
        if q["suspect"] != "1":
            r.setdefault((int(q["solution"]), float(q["D"])), float(q["Delta_solved"]))
    for q in src("solver/newmath/period_all_unseen.csv"):
        r[(int(q["solution"]), float(q["D"]))] = float(q["Delta_solved"])
    return r


def splines(r):
    by = collections.defaultdict(list)
    for (k, D), d in r.items():
        if D < 1e5 and D > 3.0:
            by[k].append((D, d))
    out = {}
    for k, a in by.items():
        a = np.array(sorted(a))
        if len(a) >= 6:
            out[k] = (CubicSpline(np.log(a[:, 0] - 2), np.log(a[:, 1])), a[0, 0], a[-1, 0])
    return out


def fit(ks, vals, terms):
    A = np.array([[k if t == "s" else 1.0 if t == "a" else 1.0 / k for t in terms] for k in ks])
    return la.lstsq(A, np.array(vals), cov=False).x


def table(sp):
    out = []
    for D in (3.01, 3.03, 3.05, 3.1, 3.5, 4, 4.5, 5, 6, 7, 8, 9, 10, 12, 14, 16, 18, 20):
        n = D - 2
        ks = [k for k in sorted(sp) if k >= 2 and sp[k][1] <= D <= sp[k][2]]
        ks = [k for k in ks if all(j in ks for j in range(2, k + 1))]
        vals = [math.exp(float(sp[k][0](math.log(n)))) for k in ks]
        if MUT:
            ks = [2 * k for k in ks]
        if len(ks) < 2:
            continue
        sa = {}
        for m in (2, 3, 4):
            if len(ks) >= m:
                x = fit(ks[-m:], vals[-m:], "sa"); sa[m] = (x[0] * n ** 1.5, x[1])
        sab = {}
        for m in (5, 6, 7):
            if len(ks) >= m:
                x = fit(ks[-m:], vals[-m:], "sab"); sab[m] = (x[0] * n ** 1.5, x[1], x[2])
        row = [D, ks[0], ks[-1]]
        m = max(sa) if sa else None
        s0, a0 = sa[m]
        row += [f"{s0:.4f}", f"{a0:.4f}", f"{max(abs(v[0] - s0) for v in sa.values()):.4f}", f"{max(abs(v[1] - a0) for v in sa.values()):.4f}"]
        if sab:
            m2 = min(sab); b = sab[m2]
            row += [f"{b[0]:.4f}", f"{b[1]:.4f}", f"{b[2]:.4f}", f"{max(abs(v[0] - b[0]) for v in sab.values()):.4f}", f"{max(abs(v[1] - b[1]) for v in sab.values()):.4f}"]
        else:
            row += ["", "", "", "", ""]
        out.append(row)
    return out


def interp_table(sp, path):
    """no fit at all: Delta_k from the average of its two neighbours at the same D, over the D of the solved rows of k + 1 and k - 1 (spline values), worst miss in %"""
    out = []
    for k in range(2, 11):
        if k - 1 not in sp or k + 1 not in sp or k not in sp:
            continue
        lo = max(sp[q][1] for q in (k - 1, k, k + 1)); hi = min(sp[q][2] for q in (k - 1, k, k + 1))
        if lo >= hi:
            continue
        Ds = np.geomspace(max(lo, 3.2) - 2, hi - 2, 200) + 2
        f = lambda q: np.exp(sp[q][0](np.log(Ds - 2)))
        miss = 100 * ((f(k - 1) + f(k + 1)) / 2 / f(k) - 1)
        i = int(np.argmax(abs(miss)))
        out.append([k, f"{lo:g}", f"{hi:g}", f"{abs(miss).max():.4f}", f"{Ds[i]:.3f}", f"{abs(miss[Ds >= max(lo, 5.1)]).max():.4f}" if (Ds >= max(lo, 5.1)).any() else ""])
    f = open(path, "w", newline=""); c = csv.writer(f, lineterminator="\n")
    c.writerow(["k", "D_from", "D_to", "worst_miss_pct", "D_of_worst", "worst_miss_pct_from_D5.1"]); c.writerows(out); f.close()


def main():
    sp = splines(rows())
    if len(ARGS) > 1:
        interp_table(sp, ARGS[1])
    t = table(sp)
    head = ["D", "k_first", "k_last", "s_n15_sa", "a_sa", "spread_s_n15", "spread_a", "s_n15_sab", "a_sab", "b_sab", "spread_s_n15_sab", "spread_a_sab"]
    f = open(ARGS[0], "w", newline="") if ARGS else sys.stdout
    c = csv.writer(f, lineterminator="\n"); c.writerow(head); c.writerows(t)
    if ARGS:
        f.close()
    # check: s n^1.5 between D 8 and 20 must be 14 to 16 (STEP_FIXED_D.md: 15.02 at D 11, 14.43 at D 20) and a(D) smooth: |a(D) - a(next D)| < 0.5
    bad = []
    for r in t:
        if 8 <= r[0] <= 20 and not (13.5 <= float(r[3]) <= 16.5):
            bad.append(("s_n15", r[0], r[3]))
    ats = [(r[0], float(r[4])) for r in t if r[0] >= 6]
    for (d0, a0), (d1, a1) in zip(ats, ats[1:]):
        if abs(a1 - a0) > 0.5:
            bad.append(("a jumps", d0, d1))
    print("FAIL" if bad else "PASS", bad)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
