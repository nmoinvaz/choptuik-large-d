#!/usr/bin/env python3
"""The least rate of a rest and the angle a rest turns (notes/CENTER_RINGING.md, #1326).

The least rate is F_least of center_course_table.csv, used rows: the least |F| between the first and last peaks of |F| over half a
period, F = sqrt2 |d phi/d ln T| at the center. A crossing of solutions k and k + 1 is a D, in the range of D both have, where their
least rates are equal, each solution a monotone cubic (pchip) through its own D. Its ± is the distance to the crossing of the two
linear interpolations, a spread over interpolations.

    center_least.py cross [--mutate=middle|coarse]   crossings for k = 2 to 10, beside the period steps and the ends of the rests
    center_least.py limit [--mutate=log]      the least rate of solutions 7 to 11 at D 20, carried on in k; planted limits first
    center_least.py angle [--mutate=half|steep|log]
                              the slope b h of arcoth F per share against w0 = 2 arcoth sqrt(D - 1), the angle of one
                              exact reversal, over several windows of shares; the angle itself; the limit in the number
    center_least.py check                     all three; `check --mutate=X` is that command's control
    center_least.py write                     center_least.csv

A command exits 1 when a bar is missed, and each --mutate= must exit 1. Numpy and scipy, float64, seconds."""
import csv
import math
import os
import sys

import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq, least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import center_size as CS  # noqa: E402
ROOT = os.path.dirname(os.path.dirname(HERE))
TABLE = os.path.join(HERE, "center_course_table.csv")
OUT = os.path.join(HERE, "center_least.csv")
PERIODS = os.path.join(ROOT, "hp", "data", "solutions_all_D.csv")
ENDS = os.path.join(HERE, "cone_number.csv")


def verdict(ok, line):
    print(("ok   " if ok else "FAIL ") + line)
    return bool(ok)


def least(path=None, mutate=""):
    """{(solution, D): (least rate, its share of the half period, h)} of the rows the table uses, without its weak states
    (center_size.weak). mutate coarse: a point's unused second row of the used program, a coarser grid, replaces the
    used one"""
    R = {}
    rows = list(csv.DictReader(open(path or TABLE)))
    first = {(r["solution"], r["D"]): r["program"] for r in rows if r["used"] == "1"}
    for r in rows:
        second = mutate == "coarse" and first.get((r["solution"], r["D"])) == r["program"]
        if r["used"] != "1" and mutate != "unused" and not second or not r["F_least"] or CS.weak(r):
            continue
        F = r["rate_500"] if mutate == "middle" else r["F_least"]
        R[int(r["solution"]), round(float(r["D"]), 4)] = (float(F), float(r["share_least"]), float(r["half_period"]))
    return R


def sign_changes(D, y):
    """D at y = 0, linear, for y sampled at D"""
    return [D[i] + (D[i + 1] - D[i]) * y[i] / (y[i] - y[i + 1]) for i in range(len(D) - 1) if y[i] == 0 or y[i] * y[i + 1] < 0]


def crossings(R, k):
    """[{D, err, F, share of k, share of k+1, gap}] of solutions k and k + 1, and the D at which one of them is solved in the range of both"""
    own = [sorted(D for j, D in R if j == i) for i in (k, k + 1)]
    if min(map(len, own)) < 2 or max(d[0] for d in own) > min(d[-1] for d in own):
        return [], []
    Ds = sorted(D for D in set(own[0]) | set(own[1]) if max(d[0] for d in own) <= D <= min(d[-1] for d in own))
    col = lambda i, n: [R[k + i, D][n] for D in own[i]]
    curve = [PchipInterpolator(own[i], col(i, 0)) for i in (0, 1)]
    y = lambda D: curve[0](D) - curve[1](D)
    straight = lambda D: np.interp(D, own[0], col(0, 0)) - np.interp(D, own[1], col(1, 0))
    out = []
    for a, b in zip(Ds, Ds[1:]):
        if y(a) * y(b) < 0:
            x = brentq(y, a, b, xtol=1e-9)
            other = sign_changes([a, b], [straight(a), straight(b)])
            gap = max(min(D for D in d if D >= x) - max(D for D in d if D <= x) for d in own)
            out.append({"D": x, "err": abs(x - other[0]) if other else math.nan, "F": float(curve[0](x)), "gap": gap,
                        "share": float(np.interp(x, own[0], col(0, 1))), "share_next": float(np.interp(x, own[1], col(1, 1)))})
    return out, Ds


def periods():
    """{solution: {D: period}}"""
    P = {}
    for r in csv.DictReader(open(PERIODS)):
        if r["best"] == "1" and r["D"] != "inf":
            P.setdefault(int(r["solution"]), {})[round(float(r["D"]), 8)] = float(r["Delta"])
    return P


def same_step(P, k):
    """the D where Delta(k+1) - Delta(k) = Delta(k+2) - Delta(k+1), and the D the three share"""
    Ds = sorted(set(P.get(k, {})) & set(P.get(k + 1, {})) & set(P.get(k + 2, {})))
    return sign_changes(Ds, [2 * P[k + 1][D] - P[k][D] - P[k + 2][D] for D in Ds]), Ds


def rest_ends():
    return {int(r["solution"]): float(r["value"]) for r in csv.DictReader(open(ENDS)) if r["table"] == "ends" and r["name"] == "end"}


def cross_rows():
    R, P = least(mutate=MUT), periods()
    return {k: crossings(R, k) for k in range(2, 11)}, {k: same_step(P, k) for k in range(2, 11)}


def span(Ds):
    return f"{min(Ds):g} to {max(Ds):g}" if Ds else "none"


def cross():
    C, S = cross_rows()
    ends = rest_ends()
    print("  k-k+1   D of both          crossings: D (±, widest D step)       rate    share k, k+1     end of rest k   same step at D")
    for k in C:
        found, Ds = C[k]
        text = "; ".join(f"{c['D']:.3f} ({c['err']:.3f}, {c['gap']:.2g}) {c['F']:.4f}  {c['share']:.3f} {c['share_next']:.3f}" for c in found) or "none"
        step = " ".join(f"{x:.2f}" for x in S[k][0]) or "none"
        print(f"  {k}-{k + 1:<4d} {span(Ds):<18} {text:<58} {ends.get(k, math.nan):8.2f}   {step}  (D {span(S[k][1])})")
    main = {k: C[k][0][-1] for k in C if C[k][0]}
    print("    order at D 20, least rate of solutions 4 to 11 rises with k: " + str(all(np.diff([least(mutate=MUT)[k, 20.0][0] for k in range(4, 12)]) > 0)))
    print("    rise of the crossing D from one pair to the next: " + " ".join(f"{v:.2f}" for v in np.diff([main[k]["D"] for k in sorted(main)])))
    share = [main[k][n] for k in main for n in ("share", "share_next")]
    print(f"    shares at all crossings {min(share):.3f} to {max(share):.3f}")
    return main


def check_cross():
    main = cross()
    ok = verdict(sorted(main) == [2, 3, 4, 5, 6, 7] and all(len(cross_rows()[0][k][0]) == 1 for k in main),
                 f"one crossing each for k = {' '.join(map(str, sorted(main)))} (2 to 7), none readable for 8 to 10")
    for k, D, F in QUOTED:
        c = main.get(k)
        ok &= verdict(c is not None and abs(c["D"] - D) <= 0.01 and abs(c["F"] - F) <= 0.001,
                      f"{k}-{k + 1}: D {c['D'] if c else math.nan:.2f} rate {c['F'] if c else math.nan:.3f} (quoted {D} {F})")
    return ok


def fit(k, F, form):
    """the limit in k of F, and the fitted power or ratio"""
    k, F = np.asarray(k, float), np.asarray(F, float)
    if form == "inverse":
        return np.linalg.lstsq(np.c_[k ** 0, 1 / k, 1 / k ** 2], F, rcond=None)[0][0], math.nan
    shape = (lambda p: k ** -p) if form == "power" else (lambda r: r ** (k - k[0]))
    miss = lambda p: p[0] - p[1] * shape(p[2]) - F
    got = [least_squares(miss, (F[-1] + 0.01, c, s), xtol=1e-14, ftol=1e-14)
           for c in (0.1, 1, 10) for s in ((1, 3) if form == "power" else (0.5, 0.8))]
    best = min(got, key=lambda g: g.cost)
    return best.x[0], best.x[2]


FORMS = ("power", "ratio", "inverse")


def limits(k, F):
    return {f: fit(k, F, f) for f in FORMS}


def settles(k, F):
    """a limit is read when the three forms decay and agree within 0.01"""
    got = limits(k, F)
    L = [v[0] for v in got.values()]
    return max(L) - min(L) <= 0.01 and got["power"][1] > 0.2 and 0 < got["ratio"][1] < 0.98, L


def limit():
    k = np.arange(7, 12)
    ok = True
    for name, F, L in (("power 2.5", 1.262 - 3 * k ** -2.5, 1.262), ("ratio 0.7", 1.262 - 0.03 * 0.7 ** (k - 7), 1.262)):
        got = limits(k, F)
        ok &= verdict(min(abs(v[0] - L) for v in got.values()) < 1e-6 and settles(k, F)[0],
                      f"planted {name}, limit {L}: " + ", ".join(f"{f} {got[f][0]:.5f}" for f in FORMS))
    ok &= verdict(not settles(k, 1.1 + 0.07 * np.log(k))[0], "planted 1.1 + 0.07 ln k, no limit: "
                  + ", ".join(f"{f} {v[0]:.4g}" for f, v in limits(k, 1.1 + 0.07 * np.log(k)).items()))
    R = least()
    F = [R[j, 20.0][0] for j in k]
    if MUT == "log":
        F = 1.1 + 0.07 * np.log(k)
    good, L = settles(k, F)
    mid, half = (max(L) + min(L)) / 2, (max(L) - min(L)) / 2
    print("    D 20, solutions 7 to 11: " + " ".join(f"{v:.4f}" for v in F))
    ok &= verdict(good and abs(mid - QUOTED_LIMIT[0]) <= 0.001 and half <= QUOTED_LIMIT[1],
                  "limit in k at D 20: " + ", ".join(f"{f} {v:.4f}" for f, v in zip(FORMS, L)) + f"; {mid:.4f} ± {half:.4f} over the three forms")
    for lo in (4, 8):
        _, other = settles(np.arange(lo, 12), [R[j, 20.0][0] for j in range(lo, 12)])
        print(f"    the same from solutions {lo} to 11: " + ", ".join(f"{f} {v:.4f}" for f, v in zip(FORMS, other)))
    for j in k:
        two = sorted(D for i, D in R if i == j)[-2:]
        if len(two) < 2:
            print(f"    solution {j}: one D only, no slope")
            continue
        slope = (R[j, two[1]][0] - R[j, two[0]][0]) / (two[1] - two[0])
        ok &= verdict(slope < 0, f"solution {j} still falls with D at D {two[1]:g}: {slope:+.4f} per unit of D")
    return ok


SHARES = [n / 1000 for n in range(50, 951, 25)]  # the shares of the table's rate_ columns
# the first is the table's line_slope
WINDOWS = ((0.15, 0.6), (0.2, 0.6), (0.15, 0.7), (0.1, 0.5), (0.15, 0.5), (0.2, 0.5))
PEAKED = range(2, 8)  # the solutions solved on both sides of their largest share


def w0(D):
    """the angle of one exact reversal"""
    return (1 if MUT == "half" else 2) * math.atanh(1 / math.sqrt(D - 1))


def used_rows(path=None):
    return [r for r in csv.DictReader(open(path or TABLE)) if r["used"] == "1"]


def fitted(r, window):
    """(the slope per share of the line in arcoth F over the window, its largest miss over the rise of arcoth F there),
    None where F is not above 1"""
    x = [v for v in SHARES if window[0] - 1e-9 <= v <= window[1] + 1e-9]
    F = np.array([float(r[f"rate_{round(1000 * v):03d}"]) for v in x])
    if not (F > 1).all():
        return None
    y = np.arctanh(1 / F)
    p = np.polyfit(x, y, 1)
    return float(p[0]) * (1.06 if MUT == "steep" else 1), float(np.abs(y - np.polyval(p, x)).max() / np.ptp(y))


def slope(r, window):
    got = fitted(r, window)
    return got[0] if got else None


def turned(r):
    """the largest arcoth F of a rest less arcoth F at share 0.15"""
    F, start = float(r["F_least"] or 0), float(r["rate_150"])
    return math.atanh(1 / F) - math.atanh(1 / start) if F > 1 and start > 1 else None


def parts(rows, value):
    """{(solution, D): (value / w0, weak)}"""
    got = ((int(r["solution"]), round(float(r["D"]), 4), value(r), r) for r in rows)
    return {(k, D): (v / w0(D), CS.weak(r)) for k, D, v, r in got if v is not None}


def largest(S, k):
    """(the largest part of solution k, its D, whether k is solved on both sides of it)"""
    Ds = sorted(D for j, D in S if j == k)
    v, D = max((S[k, D][0], D) for D in Ds)
    return v, D, Ds[0] < D < Ds[-1]


def at(S, k, D):
    """solution k's part at D, a monotone cubic through its sound points; None outside them"""
    own = sorted(x for j, x in S if j == k and not S[j, x][1])
    return float(PchipInterpolator(own, [S[k, x][0] for x in own])(D)) if own and own[0] <= D <= own[-1] else None


def carried(k, F):
    """the three limits as text, their middle and half their spread"""
    L = [v[0] for v in limits(k, F).values()]
    return ", ".join(f"{f} {v:.3f}" for f, v in zip(FORMS, L)), (max(L) + min(L)) / 2, (max(L) - min(L)) / 2


def forecast(S, D):
    """solution 8 at D from solutions 4 to 7: the last step in k times the last ratio of the steps"""
    m = [at(S, k, D) for k in range(4, 8)]
    a, b = np.diff(m)[-2:]
    return float(m[-1] + b * b / a)


def angle():
    rows = used_rows()
    off = max(abs(slope(r, WINDOWS[0]) - float(r["line_slope"])) for r in rows if r["line_slope"])
    ok = verdict(off < 2e-5, f"the slope from the rate_ columns is the table's line_slope: largest difference {off:.1e}")
    print(f"b h = slope of arcoth F per share, w0 = 2 arcoth sqrt(D - 1). Largest b h / w0 of {len(rows)} used points,"
          " by solution;")
    print("miss: the median over solutions 4 up at D 6 to 10 of the line's largest miss over the rise of arcoth F")
    print("  window      points (sound)  over w0 (sound)   miss " + " ".join(f"{k:>6d}" for k in range(2, 12)))
    for w, quoted in zip(WINDOWS, QUOTED_OVER):
        S = parts(rows, lambda r: slope(r, w))
        sound = [v for v, weak in S.values() if not weak]
        over = sum(v >= 1 for v, _ in S.values())
        mid = [fitted(r, w) for r in rows if int(r["solution"]) >= 4 and 6 <= float(r["D"]) <= 10]
        miss = np.median([got[1] for got in mid if got])
        print(f"  {w[0]:.2f}-{w[1]:.2f}   {len(S):4d} ({len(sound):3d})   {over:4d} ({sum(v >= 1 for v in sound):3d})       {miss:.3f} "
              + " ".join(f"{largest(S, k)[0]:6.3f}" for k in range(2, 12)))
        ok &= verdict(over == quoted, f"window {w[0]:g} to {w[1]:g}: {over} points with b h >= w0 (quoted {quoted})")
    S = parts(rows, lambda r: slope(r, WINDOWS[0]))
    ok &= verdict(len(S) == 404, f"{len(S)} used points have a line, {len(rows) - len(S)} have F <= 1 in the window and none")
    print(f"    b h below -w0 (F rising) at {sum(v <= -1 for v, _ in S.values())} points: the bound is on the signed b h")
    ends = {k: "" if largest(S, k)[2] else " (end of range)" for k in range(2, 12)}
    print("    D of the largest: " + " ".join(f"{k}:{largest(S, k)[1]:g}{ends[k]}" for k in ends))
    for k, v, D in zip(PEAKED, QUOTED_PARTS, QUOTED_AT):
        got = largest(S, k)
        ok &= verdict(abs(got[0] - v) <= 0.001 and (D is None or abs(got[1] - D) <= 0.05) and got[2],
                      f"solution {k}: largest {got[0]:.3f} at D {got[1]:g}, inside its range (quoted {v})")

    T = parts(rows, turned)
    top = max(T, key=lambda x: T[x][0])
    print("the angle itself, (largest arcoth F of the rest - arcoth F at share 0.15) / w0; largest by solution:")
    print("    " + " ".join(f"{k}:{largest(T, k)[0]:.3f} (D {largest(T, k)[1]:g})" for k in range(2, 12)))
    ok &= verdict(abs(T[top][0] - QUOTED_TURNED) <= 0.001 and T[top][0] < 1,
                  f"{len(T)} points, largest {T[top][0]:.3f} at solution {top[0]}, D {top[1]:g} (quoted {QUOTED_TURNED})")

    print("limit in k of the largest part, window 0.15 to 0.6; planted first")
    k = np.arange(2, 8)
    for name, F in (("1 - k^-2", 1 - k ** -2.0), ("1 - 0.5 * 0.7^(k-2)", 1 - 0.5 * 0.7 ** (k - 2.0))):
        got = [v[0] for v in limits(k, F).values()]
        ok &= verdict(min(abs(v - 1) for v in got) < 1e-6, f"planted {name}: " + carried(k, F)[0])
    m = np.array([largest(S, j)[0] for j in k])
    if MUT == "log":
        m = 0.3 + 0.33 * np.log(k)
    steps = np.diff(m)
    print("    largest parts " + " ".join(f"{v:.4f}" for v in m) + ", steps " + " ".join(f"{v:.3f}" for v in steps))
    L = []
    for lo in (2, 3, 4):
        text, mid, half = carried(k[lo - 2:], m[lo - 2:])
        print(f"    solutions {lo} to 7: {text}; {mid:.3f} ± {half:.3f}")
        L += [v[0] for v in limits(k[lo - 2:], m[lo - 2:]).values()]
    ok &= verdict(abs(min(L) - QUOTED_TOP[0]) <= 0.005 and abs(max(L) - QUOTED_TOP[1]) <= 0.005,
                  f"the nine limits run from {min(L):.3f} to {max(L):.3f}: none is 1 or below")
    on = m[-1] + np.cumsum(steps[-1] * (steps[-1] / steps[-2]) ** np.arange(1, 4))
    print("    the last step times the last ratio, again and again: "
          + " ".join(f"solution {j} {v:.3f}" for j, v in zip((8, 9, 10), on)))

    print("the same at fixed D, from solution 3 up (pchip in D through each solution's sound points)")
    for D in (4, 5, 6, 7, 8):
        v = {j: at(S, j, D) for j in range(3, 8)}
        ks = [j for j in v if v[j] is not None]
        text, mid, half = carried(ks, [v[j] for j in ks])
        rises = all(np.diff([v[j] for j in ks]) > 0)
        print(f"  D {D}: solutions {ks[0]} to {ks[-1]}: " + " ".join(f"{v[j]:.3f}" for j in ks)
              + (f"; {text}; {mid:.3f} ± {half:.3f}" if rises else "; falls with k, no limit read"))
        quoted = QUOTED_FIXED.get(D)
        ok &= verdict(not rises if quoted is None else rises and abs(mid - quoted) <= 0.005,
                      f"D {D}: " + ("the values turn down" if quoted is None else f"middle {mid:.3f} (quoted {quoted})"))
    print(f"forecast of solution 8 from solutions 4 to 7: D 11.6 {forecast(S, 11.6):.4f} (table {S[8, 11.6][0]:.4f}),"
          f" D 9 {forecast(S, 9):.4f}")
    for D in (D for j, D in S if j == 8 and abs(D - 9) <= 0.25):
        print(f"    solution 8 is in the table at D {D:g}: b h / w0 = {S[8, D][0]:.4f}, forecast at 9 was 0.984 ± 0.006")
    return ok


def write():
    C, S = cross_rows()
    rows = []
    for k in C:
        for c in C[k][0]:
            rows += [("crossing", k, q, f"{c[q]:.6g}") for q in ("D", "err", "F", "share", "share_next", "gap")]
        rows += [("same_step", k, "D", f"{x:.6g}") for x in S[k][0]]
    R = least()
    rows += [("D20", j, "F", f"{R[j, 20.0][0]:.6g}") for j in range(4, 12)]
    rows += [("limit_D20", 0, f, f"{v[0]:.6g}") for f, v in limits(np.arange(7, 12), [R[j, 20.0][0] for j in range(7, 12)]).items()]
    with open(OUT, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(("table", "solution", "quantity", "value"))
        w.writerows(rows)
    print(f"{len(rows)} rows in {os.path.basename(OUT)}")
    return True


MUT = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), "")
QUOTED = [(2, 10.09, 1.350), (3, 11.42, 1.316), (4, 12.49, 1.297), (5, 13.45, 1.286), (6, 14.33, 1.277), (7, 15.28, 1.271)]  # k, D, rate
QUOTED_LIMIT = (1.259, 0.004)  # the middle of the three forms and half their spread
QUOTED_PARTS = (0.578, 0.715, 0.802, 0.866, 0.915, 0.952)  # largest b h / w0 of solutions 2 to 7
QUOTED_AT = (None, None, 6.5, 7.25, 7.8, 8.35)
QUOTED_TOP = (1.032, 1.769)  # the least and largest limit of the three forms, from solutions 2, 3 and 4 up
QUOTED_OVER = (0, 0, 0, 93, 73, 49)  # points with b h >= w0 in each of WINDOWS
QUOTED_TURNED = 0.472  # the largest angle itself over w0
QUOTED_FIXED = {4: 0.795, 5: None, 6: None, 7: 0.951, 8: 1.069}  # the middle of the three limits at fixed D

if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    todo = {"cross": check_cross, "limit": limit, "angle": angle, "write": write,
            "check": lambda: check_cross() & limit() & angle()}.get(args[0] if args else "")
    sys.exit(not todo()) if todo else sys.exit(__doc__)
