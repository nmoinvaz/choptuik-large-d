#!/usr/bin/env python3
"""Why solution 1 leaves the line of solutions 2 and 3 below D 6 (#1326, notes/PERIOD_EVERY.md section 4).

    python3 solver/newmath/period_every_why1.py OUT.csv [OUT_EK.csv [OUT_PEAKS.csv]] [--mutate=swap]     # the second file: e_k(D) of solutions 1 to 6, each against the line of the next two

For each quantity q of solutions 1, 2, 3 that the repository holds (Delta; x and J of the light cone, solver/newmath/cone_law_J.csv; the least d and the
width of the plateau, solver/cauchy/data/plateau.csv), e_q(D) = (q1 - (2 q2 - q3)) / (q3 - q2): how far solution 1 stands off the straight line through
2 and 3, in steps.  q(D) is a monotone cubic (PCHIP) of the solved rows in ln(D - 2), inside each solution's solved range.

Hypothesis H_q ("the departure of the period is carried by q") holds when, on the D grid 3.3 to 8 (step 0.1) where all three solutions have q,
e_q and e_Delta (a) have the same sign at 80% of the grid points where |e_Delta| > 0.05, (b) their sign changes lie within 0.3 in D of each other
(or neither changes sign) and (c) their Pearson correlation over the grid is at least 0.9.  It fails otherwise.  (a) and (b) with 0.5 were the first
version's rule; its first run let H_width hold at r well below 0.9, so (b) was tightened to 0.3 and (c) added after seeing that run.  Controls: q = Delta itself must hold; q = k (exactly on the line, e = 0)
must fail; --mutate=swap swaps the rows of solutions 2 and 3 in the first control, which must then fail (exit 1).
Prints the table and the verdicts; exit 1 if a control misbehaves.
Writes, with the command python3 solver/newmath/period_every_why1.py solver/newmath/period_every_why1.csv solver/newmath/period_every_why1_ek.csv solver/newmath/period_every_why1_peaks.csv:
period_every_why1.csv (e_q(D)), period_every_why1_ek.csv (e_k(D), k = 1 to 6) and period_every_why1_peaks.csv (D of the maxima)."""
import csv, math, os, sys
import numpy as np
from scipy.interpolate import PchipInterpolator
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
MUT = "--mutate=swap" in sys.argv
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]


def rd(p):
    return list(csv.DictReader(open(os.path.join(ROOT, p))))


def series():
    S = {}
    main = {}
    for r in rd("hp/data/solutions_all_D.csv"):
        if r["best"] == "1" and r["grade"] == "solved" and r["D"] not in ("inf", "") and int(r["solution"]) in (1, 2, 3):
            main[(int(r["solution"]), float(r["D"]))] = float(r["Delta"])
    for k in (1, 2, 3):
        a = sorted((D, d) for (kk, D), d in main.items() if kk == k and 3.0 < D < 12)
        S.setdefault("Delta", {})[k] = a
    for q in ("x", "J"):
        for r in rd("solver/newmath/cone_law_J.csv"):
            if r["D"] not in ("inf", "") and int(r["solution"]) in (1, 2, 3):
                S.setdefault(q, {}).setdefault(int(r["solution"]), []).append((float(r["D"]), float(r[q])))
    for q, col in (("least_d", "dmin"), ("width", "twidth")):
        for r in rd("solver/cauchy/data/plateau.csv"):
            if int(r["solution"]) in (1, 2, 3) and r[col]:
                S.setdefault(q, {}).setdefault(int(r["solution"]), []).append((float(r["D"]), float(r[col])))
    S["k"] = {k: [(D, float(k)) for D in (3.05, 4, 8, 12)] for k in (1, 2, 3)}
    return S


def curve(rows):
    a = np.array(sorted(set(rows)))
    return PchipInterpolator(np.log(a[:, 0] - 2), a[:, 1]), a[0, 0], a[-1, 0]


def e_of(S, q, grid, swap=False):
    c = {k: curve(S[q][k]) for k in (1, 2, 3)}
    if swap:
        c[2], c[3] = c[3], c[2]
    out = []
    for D in grid:
        if all(c[k][1] <= D <= c[k][2] for k in c):
            v = [float(c[k][0](math.log(D - 2))) for k in (1, 2, 3)]
            out.append(((v[0] - (2 * v[1] - v[2])) / (v[2] - v[1])))
        else:
            out.append(float("nan"))
    return np.array(out)


def crossings(grid, e):
    z = []
    for i in range(len(e) - 1):
        if np.isfinite(e[i]) and np.isfinite(e[i + 1]) and e[i] * e[i + 1] < 0:
            z.append(grid[i] + (grid[i + 1] - grid[i]) * e[i] / (e[i] - e[i + 1]))
    return z


def holds(grid, e, eD):
    m = np.isfinite(e) & np.isfinite(eD) & (abs(eD) > 0.05)
    if m.sum() < 5:
        return False, "fewer than 5 grid points"
    same = float((np.sign(e[m]) == np.sign(eD[m])).mean())
    zq, zD = crossings(grid, e), crossings(grid, eD)
    near = (not zq and not zD) or (zq and zD and min(abs(a - b) for a in zq for b in zD) <= 0.3)
    r = float(np.corrcoef(e[np.isfinite(e) & np.isfinite(eD)], eD[np.isfinite(e) & np.isfinite(eD)])[0, 1]) if np.nanstd(e) > 0 else float('nan')
    return bool(same >= 0.8 and near and r >= 0.9), f"same sign at {100 * same:.0f}% of {int(m.sum())} points; crossings {np.round(zq, 2).tolist()} against {np.round(zD, 2).tolist()}, r = {r:+.2f}"


def ek_table(path):
    """e_k(D) for k = 1 to 6: how far solution k stands off the line through k + 1 and k + 2, in steps; Delta from a spline of ln Delta in ln(D - 2)"""
    from scipy.interpolate import CubicSpline
    main = {}
    for r in rd("hp/data/solutions_all_D.csv"):
        if r["best"] == "1" and r["grade"] == "solved" and r["D"] not in ("inf", "") and int(r["solution"]) <= 8:
            main[(int(r["solution"]), float(r["D"]))] = float(r["Delta"])
    sp = {}
    for k in range(1, 9):
        a = np.array(sorted((D, d) for (kk, D), d in main.items() if kk == k and D > 3.0))
        if len(a) > 5:
            sp[k] = (CubicSpline(np.log(a[:, 0] - 2), np.log(a[:, 1])), a[0, 0], a[-1, 0])
    val = lambda k, D: math.exp(float(sp[k][0](math.log(D - 2)))) if k in sp and sp[k][1] <= D <= sp[k][2] else None
    rows = []
    for D in (4, 4.5, 5, 5.5, 6, 7, 8, 10, 12, 15, 20):
        row = [f"{D:g}"]
        for k in range(1, 7):
            v = [val(k + i, D) for i in range(3)]
            row.append("" if None in v else f"{(v[0] - (2 * v[1] - v[2])) / (v[2] - v[1]):+.4f}")
        rows.append(row)
    f = open(path, "w", newline=""); c = csv.writer(f, lineterminator="\n")
    c.writerow(["D"] + [f"e_{k}" for k in range(1, 7)]); c.writerows(rows); f.close()


def peaks(path):
    """D of the maximum of Delta(D) and of the light-cone x(D) for solutions 1, 2, 3 (PCHIP in ln(D - 2), on a grid of 20000 values inside the solved range)"""
    S = series(); rows = []
    for q in ("Delta", "x"):
        for k in (1, 2, 3):
            f, a, b = curve(S[q][k]); g = np.linspace(math.log(max(a, 3.0005) - 2), math.log(min(b, 12) - 2), 20000); v = f(g); i = int(np.argmax(v))
            rows.append([q, k, f"{2 + math.exp(g[i]):.4f}", f"{v[i]:.5f}", "interior" if 0 < i < len(g) - 1 else "at the edge of the solved range"])
    f = open(path, "w", newline=""); c = csv.writer(f, lineterminator="\n")
    c.writerow(["quantity", "solution", "D_at_max", "max", "where"]); c.writerows(rows); f.close()


def main():
    if len(ARGS) > 2:
        peaks(ARGS[2])
    if len(ARGS) > 1:
        ek_table(ARGS[1])
    S = series(); grid = np.round(np.arange(3.3, 8.0001, 0.1), 3)
    eD = e_of(S, "Delta", grid)
    rows = [[f"{D:g}"] + [f"{e_of(S, q, grid)[i]:+.4f}" if np.isfinite(e_of(S, q, grid)[i]) else "" for q in ("Delta", "x", "J", "least_d", "width")] for i, D in enumerate(grid)]
    f = open(ARGS[0], "w", newline="") if ARGS else sys.stdout
    w = csv.writer(f, lineterminator="\n"); w.writerow(["D", "e_Delta", "e_x", "e_J", "e_least_d", "e_width"]); w.writerows(rows)
    if ARGS:
        f.close()
    bad = 0
    for q in ("x", "J", "least_d", "width"):
        ok, why = holds(grid, e_of(S, q, grid), eD); print(f"H_{q}: {'HOLDS' if ok else 'FAILS'}: {why}")
    ok1, why1 = holds(grid, e_of(S, "Delta", grid, swap=MUT), eD); ok2, why2 = holds(grid, e_of(S, "k", grid), eD)
    print(f"control q = Delta (must hold): {'holds' if ok1 else 'FAILS'}: {why1}"); print(f"control q = k (must fail): {'holds' if ok2 else 'fails'}: {why2}")
    bad = (not ok1) + ok2
    print("controls ok" if not bad else "CONTROL MISBEHAVES")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
