#!/usr/bin/env python3
"""The course of the center's rate around a reversal, in the length of the reversal (notes/CENTER_RINGING.md, #1326).

F = sqrt2 |d phi/d ln T| at the center, T the proper time left, tau = -ln T, tau = 0 at a reversal, h half a period.
l is the length of a reversal: the slope of F there is l^-2, so the time left at the reversal is 1/l in units of l.
Inputs are stored tables only: solution_harmonics.csv (D 4) and center_data_harmonics.csv (D 3.4 to 7), read with
center_data.solved(), and for statement 5 the table of the center's course, named center_course_table.csv here.

    center_ringing.py course [--mutate=unit]   1. around a reversal the rate in units of l is one curve for solutions 3 to 6
    center_ringing.py left [--mutate=rate]     2. the time left at a reversal over l is L(D) - a e^(-h/2); one course after every reversal
    center_ringing.py part [--mutate=beta]     3. neighbors part like C e^(alpha x - beta h); a planted fit first
    center_ringing.py ring [--mutate=sign]     4. d artanh(1/F)/dtau after a reversal rings in even beats and dies, D 3.8 to 5
    center_ringing.py rate [--mutate=unused|middle]  5. the least rate in a rest, solutions 4 to 11, against D (--table=PATH)
    center_ringing.py beat [--mutate=fm]       after 4: the turns' spacing against a wave of frequency sqrt(n(8 - n)(F^2 - 1)), and the damping
    center_ringing.py check                    the five commands and the planted fit; `check --mutate=X` is that command's control
    center_ringing.py write                    center_ringing.csv (every number of the notes, and the graph's curves)
    center_ringing.py plot [--check]           center_ringing.svg, from center_ringing.csv

A command exits 1 when a bar is missed and 2 when an input is missing; each --mutate= must exit 1. Numpy and scipy,
float64, seconds. A bar is the number quoted for the statement, to one unit of its last digit unless the bar says more.
The ± of a fit here is a spread over fit choices, never a statistical error, and the fits are not enclosures."""
import csv
import math
import os
import sys

import numpy as np
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(HERE)), "hp"))
import center_data as CD  # noqa: E402
import center_least as CL  # noqa: E402
import data_graphs as G  # noqa: E402
from solution_colors import ramp  # noqa: E402

OUT, SVG = os.path.join(HERE, "center_ringing.csv"), os.path.join(HERE, "center_ringing.svg")
MUT = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), "")
TABLE = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--table=")), os.path.join(HERE, "center_course_table.csv"))
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
S = CD.solved()
DS = (4.0, 4.5, 5.0, 6.0, 7.0)
COURSE_X = np.round(np.arange(0, 9.001, 0.05), 2)
COMMON_END = {4.0: 6.884, 5.0: 4.494, 6.0: 3.815, 7.0: 3.546}  # where the courses of statements 2 and 3 are counted to, chosen by hand near L
verdict = CD.verdict


def near(text, got, want, tol, cause=None):
    """one line for a list of numbers against the quoted ones; cause = (text, held): a miss with a cause found is a DIFF that
    stands when the cause's own bar holds"""
    got, want = np.asarray(got, float), np.asarray(want, float)
    miss = ~(np.abs(got - want) <= tol)
    shown = " ".join(f"{g:.4g}" + ("!" if m else "") for g, m in zip(got, miss))
    line = f"{text}: {shown} (quoted {' '.join(f'{w:g}' for w in want)}, bar {tol:g})"
    if miss.any() and cause:
        print(("ok   DIFF " if cause[1] else "FAIL DIFF ") + line + "\n                 cause: " + cause[0])
        return bool(cause[1])
    return verdict(not miss.any(), line)


def start(R):
    """the reversal next to tau = 0 and its length l, the slope of F there being l^-2"""
    z = 0.0
    for _ in range(8):
        z -= R(z)[0] / R(z, 1)[0]
    slope = R(z, 1)[0]
    assert slope > 0
    return z, slope ** -0.5 * (1.1 if MUT == "unit" else 1)


def in_l(R, u):
    """|F|/T times l at u lengths of l after the reversal (before it for u < 0), T = 1 - u l the time left over the time left at it"""
    z, l = start(R)
    T = 1 - np.asarray(u, float) * l
    return np.abs(R(z - np.log(T))) / T * l


def solutions(D, low=2):
    return sorted(k for d, k in S if d == D and k >= low)


# 1. one curve in units of l

U = np.round(np.arange(-4, 4.001, 0.05), 2)


def course_curves():
    q = {k: in_l(S[4.0, k], U) for k in solutions(4.0)}
    left = {k: 1 / start(S[4.0, k])[1] for k in q}
    spread = {u: 100 * (max(q[k][i] for k in q if k >= 3) / min(q[k][i] for k in q if k >= 3) - 1) for i, u in enumerate(U) if u != 0}
    return q, left, spread


def course():
    q, left, spread = course_curves()
    ok = near("1. time left at the reversal over l, D 4, solutions 2 to 6", [left[k] for k in sorted(left)], [5.635, 6.194, 6.601, 6.771, 6.836], 0.001)
    us = (-4, -2, -1, 1, 2, 3, 4)
    ok &= near("   spread of solutions 3 to 6 in %, at u = " + " ".join(map(str, us)), [spread[u] for u in us], [2.8, 1.9, 1.3, 1.6, 2.6, 3.9, 5.9], 0.1)
    ok &= verdict(max(spread.values()) <= 6, f"   one curve: largest spread over u = -4 to 4 is {max(spread.values()):.1f} % (bar 6)")
    return ok


# 2. time left at a reversal, and the course after it

def lengths(D):
    """[(solution, h, time left over l)]"""
    return [(k, S[D, k].h, 1 / start(S[D, k])[1]) for k in solutions(D)]


def limit(D):
    """L of T/l = L - a e^(-rate h), rate 1/2: from solutions 4 up (lstsq) and from solutions 4 and 5 alone (two); and the miss of the
    two-number forecast for solutions 6 and 7"""
    rate = 0.6 if MUT == "rate" else 0.5
    P = [p for p in lengths(D) if p[0] >= 4]
    h, x = np.array([p[1] for p in P]), np.array([p[2] for p in P])
    L, a = np.linalg.lstsq(np.c_[np.ones_like(h), -np.exp(-rate * h)], x, rcond=None)[0]
    e = lambda hk: math.exp(-rate * hk)
    a2 = (P[1][2] - P[0][2]) / (e(P[0][1]) - e(P[1][1]))
    L2 = P[1][2] + a2 * e(P[1][1])
    return L, a, L2, {k: L2 - a2 * e(hk) - t for k, hk, t in lengths(D) if k in (6, 7)}


def free_rate(D):
    """the rate c of T/l = L - a e^(-c (h - h0)) from solutions 3 up, three numbers"""
    P = [p for p in lengths(D) if p[0] >= 3]
    if len(P) < 3:
        return None
    h, x = np.array([p[1] for p in P]), np.array([p[2] for p in P])
    fit = least_squares(lambda p: p[0] - p[1] * np.exp(-p[2] * (h - h[0])) - x, (x[-1] + 0.05, x[-1] - x[0] + 0.05, 0.5), xtol=1e-14, ftol=1e-14)
    return fit.x[2]


def after_course(D, L):
    """{solution: (h, C(x))}: the rate in units of l times L - u, u = L (1 - e^-x), the common end L lengths of l after the reversal"""
    out = {}
    for k in solutions(D, 3):
        R = S[D, k]
        z, l = start(R)
        u = L * (1 - np.exp(-COURSE_X))
        T = np.where(u < (1 - math.exp(-0.97 * R.h)) / l, 1 - u * l, np.nan)
        out[k] = (R.h, np.abs(R(z - np.log(T))) / T * l * (L - u))
    return out


def apart(a, b, level=0.10, x0=0.5, coarse=False):
    """the first x after x0 at which two courses differ by level, linear between grid points; coarse: between x = 0.2 0.5 1 1.5 ... 5 only"""
    r = np.abs(b / a - 1)
    x = COURSE_X
    if coarse:
        x = np.array([0.2, 0.5] + [0.5 * i for i in range(2, 11)])
        r = np.interp(x, COURSE_X, r)
    for i in range(len(r) - 1):
        if x[i] >= x0 and r[i] < level <= r[i + 1]:
            return float(x[i] + (x[i + 1] - x[i]) * (level - r[i]) / (r[i + 1] - r[i]))
    return float("nan")


def left():
    L = {D: limit(D) for D in DS}
    Ds = " ".join(f"{D:g}" for D in DS)
    quoted = [6.88, 5.27, 4.49, 3.81, 3.55]
    two = np.array([L[D][2] for D in DS])
    ok = near("2. limit L at D " + Ds + ", solutions 4 up", [L[D][0] for D in DS], quoted, 0.005,
              ("the quoted L is one of two estimators: from solutions 4 and 5 alone " + " ".join(f"{v:.4f}" for v in two)
               + ", within 0.01 of the quoted", bool(np.all(np.abs(two - quoted) <= 0.01))))
    c = {D: free_rate(D) for D in DS}
    ok &= near("   free rate c at D " + Ds, [c[D] for D in DS], [0.486, 0.447, 0.478, 0.479, 0.483], 0.001)
    for D in DS:
        miss, bar = L[D][3], (0.02 if D == 4.5 else 0.005)
        ok &= verdict(max(abs(v) for v in miss.values()) <= bar, f"   D {D:g}: solutions {' '.join(map(str, miss))} from 4 and 5, rate 1/2 held, miss by "
                      + " ".join(f"{v:+.4f}" for v in miss.values()) + f" (bar {bar})")
    want = {4.0: [2.1, 3.0], 5.0: [1.95, 2.5, 3.35], 6.0: [1.6, 2.1, 2.55], 7.0: [1.45, 1.8, 2.15]}
    for D, w in want.items():
        C = after_course(D, COMMON_END[D])
        ks = [k for k in C if k >= 4 and k + 1 in C]
        coarse = [apart(C[k][1], C[k + 1][1], coarse=True) for k in ks]
        ok &= near(f"   D {D:g}: time at which solutions {' '.join(f'{k}-{k + 1}' for k in ks)} are 10 % apart",
                   [apart(C[k][1], C[k + 1][1]) for k in ks], w, 0.05,
                   ("read off the values at x = 0.2 0.5 1 1.5 ... 5 by linear interpolation, as the quoted numbers were: " + " ".join(f"{v:.3f}" for v in coarse),
                    bool(np.all(np.abs(np.array(coarse) - w) <= 0.05))))
    at = [max(abs(C[k + 1][1][10] / C[k][1][10] - 1) for k in C if k >= 4 and k + 1 in C) for C in (after_course(D, COMMON_END[D]) for D in (4.0, 5.0, 6.0, 7.0))]
    ok &= verdict(max(at) <= 0.03, f"   one course: neighbors from solution 4 up differ by at most {100 * max(at):.2f} % at x = 0.5 (bar 3)")
    return ok


# 3. neighbors part

def fit_parting(rows, beta=True):
    """log d = c + alpha x - beta h from rows (x, h, log d)"""
    R = np.array(rows)
    cols = [np.ones(len(R)), R[:, 0]] + ([-R[:, 1]] if beta else [])
    q = np.linalg.lstsq(np.c_[tuple(cols)], R[:, 2], rcond=None)[0]
    return q[0], q[1], q[2] if beta else 0.0


def parting_rows(D, window=None, end=None):
    C = after_course(D, end or COMMON_END[D])
    rows = []
    for k in (4, 5, 6):
        if k + 1 in C:
            d = np.log(C[k][1] / C[k + 1][1])
            lo, hi = window or (0.06 if D == 4 else 0.03, 0.5)
            m = (COURSE_X > 0.8) & (d > lo) & (d < hi)
            rows += [(x, C[k][0], math.log(v), k) for x, v in zip(COURSE_X[m], d[m])]
    return rows


def part():
    ok = True
    rng = [(x, h, 0.3 + 2 * x - h) for x in np.arange(1, 3, 0.1) for h in (3.0, 4.0, 5.5)]
    c, a, b = fit_parting(rng)
    ok &= verdict(max(abs(c - 0.3), abs(a - 2), abs(b - 1)) < 1e-9, f"3. planted c 0.3, alpha 2, beta 1 comes back as {c:.10f} {a:.10f} {b:.10f} (bar 1e-9)")
    fits = {D: fit_parting([r[:3] for r in parting_rows(D)], MUT != "beta") for D in (4.0, 5.0, 6.0, 7.0)}
    al, be = [fits[D][1] for D in fits], [fits[D][2] for D in fits]
    ok &= near("   alpha at D 4 5 6 7", al, [2.47, 2.06, 1.96, 2.10], 0.01)
    ok &= near("   beta at D 4 5 6 7", be, [1.20, 1.11, 0.94, 1.04], 0.01)
    ok &= near("   beta/alpha at D 4 5 6 7", np.array(be) / np.array(al), [0.488, 0.542, 0.479, 0.497], 0.005)
    ok &= verdict(all(abs(b / a - 0.5) <= 0.05 for a, b in zip(al, be)), "   beta/alpha within 0.05 of 1/2 at D 4 5 6 7")
    for D in fits:
        e = [np.array(fit_parting([r[:3] for r in parting_rows(D, end=x)])[1:]) for x in (COMMON_END[D], limit(D)[0], limit(D)[2])]
        print(f"    D {D:g}: alpha {e[0][0]:.3f} beta/alpha {e[0][1] / e[0][0]:.3f} with the common end {COMMON_END[D]}; alpha {e[1][0]:.3f} beta/alpha {e[1][1] / e[1][0]:.3f} with L from solutions 4 up"
              f" ({limit(D)[0]:.4f}); alpha {e[2][0]:.3f} beta/alpha {e[2][1] / e[2][0]:.3f} with L from 4 and 5 ({limit(D)[2]:.4f})")
    for D in fits:
        w = [np.array(fit_parting([r[:3] for r in parting_rows(D, win)])[1:]) for win in ((0.06, 0.5), (0.03, 0.5), (0.03, 0.3), (0.06, 0.3))]
        print(f"    D {D:g}: beta/alpha over four d windows {min(q[1] / q[0] for q in w):.3f} to {max(q[1] / q[0] for q in w):.3f} (a spread over fit choices)")
    return ok


# 4. ringing after a reversal

def turns(R, lo=0.3):
    """taus in lo to 0.62 h after the reversal where eta' = -F'/(F^2 - 1) stops rising or falling, and eta' there"""
    z = start(R)[0]
    t = np.arange(lo, 0.62 * R.h, 0.002)
    f, g, g2 = (R(z + t, d) for d in (0, 1, 2))
    N = g2 * (f * f - 1) - 2 * f * g * g
    out = []
    for i in np.flatnonzero(np.sign(N[:-1]) * np.sign(N[1:]) < 0):
        a, b = t[i], t[i + 1]
        for _ in range(50):
            m = (a + b) / 2
            fm, gm, g2m = (R(z + m, d)[0] for d in (0, 1, 2))
            a, b = (m, b) if (g2m * (fm * fm - 1) - 2 * fm * gm * gm) * N[i] > 0 else (a, m)
        m = (a + b) / 2
        fm, gm = R(z + m)[0], R(z + m, 1)[0]
        out.append((m, (1 if MUT == "sign" else -1) * gm / (fm * fm - 1)))
    return out


def ring():
    ok, want = True, {(4.0, 6): ([0.36, 1.11, 1.84, 2.58], [-0.211, 0.070, -0.013]), (4.0, 5): ([0.37, 1.16, 1.99, 3.07], [-0.200, 0.065, -0.014, 0.003]),
                      (3.8, 6): ([0.31, 0.93, 1.53, 2.18], [-0.222, 0.089, -0.020, 0.008])}
    for (D, k), (t, s) in want.items():
        T = turns(S[D, k])
        ok &= near(f"4. D {D:g} solution {k}: turns", [a for a, _ in T][:len(t)], t, 0.012)
        ok &= near("   swings", np.diff([b for _, b in T])[:len(s)], s, 0.002)
    for D, beat in ((4.5, 1.1), (5.0, 1.36)):
        top = sorted(k for d, k in S if d == D)[-2:]
        first = [np.diff([a for a, _ in turns(S[D, k])])[0] for k in top]
        ok &= verdict(min(abs(f - beat) for f in first) <= 0.02, f"   D {D:g} solutions {top[0]} and {top[1]}: time between the first two turns {first[0]:.3f} {first[1]:.3f} (quoted beat {beat}, one of them within 0.02)")
    for D in (6.0, 7.0):
        n = [len(turns(S[D, k])) for k in sorted(k for d, k in S if d == D)[-2:]]
        ok &= verdict(max(n) <= 1, f"   D {D:g}, top two solutions: {n[0]} and {n[1]} turns after 0.3 (bar 1: no second turn, so no beat)")
    return ok


# 5. least rate in a rest

def rate():
    if not os.path.exists(TABLE):
        print(f"5. {TABLE} is not there: the table of the center's course is not tracked yet (--table=PATH)")
        sys.exit(2)
    R, ok = CL.least(TABLE, MUT), True
    of = lambda k, lo=3.3, hi=20: {D: v for (j, D), v in R.items() if j == k and lo <= D <= hi}
    n, mid = len(R), sum(len(of(k, 0)) for k in (4, 5, 6, 7))
    ok &= verdict(n == 389 and mid == 258, f"5. {n} points with a least rate, {mid} of solutions 4 to 7 (bar 389 and 258)")
    for k, q in ((4, {3.4: 1.402, 3.5: 1.408, 4.0: 1.423, 4.5: 1.419, 5.0: 1.404, 6.0: 1.367, 7.0: 1.360}),):
        ok &= near(f"   solution {k} at D " + " ".join(f"{D:g}" for D in q), [R[k, D][0] for D in q], list(q.values()), 0.002)
    wide = lambda v: 100 * (max(x[0] for x in v) / min(x[0] for x in v) - 1)
    ks = (4, 5, 6, 7)
    ok &= near("   largest over smallest least rate - 1 in %, solutions 4 to 7, D 3.3 to 9", [wide(of(k, hi=9).values()) for k in ks], [5.6, 3.6, 2.9, 2.4], 0.1)
    for k in ks:
        v = of(k, hi=9)
        print(f"    solution {k}: D {min(v):g} to {max(v):g}, h {v[min(v)][2]:.2f} to {v[max(v)][2]:.2f}, ratio {v[max(v)][2] / v[min(v)][2]:.2f}")
    ok &= near("   the same, D 3.3 to 20", [wide(of(k).values()) for k in ks], [22.5, 15.0, 10.2, 6.9], 0.1)
    ok &= near("   at D 20, solutions 4 to 11", [R[k, 20.0][0] for k in range(4, 12)], [1.162, 1.193, 1.213, 1.227, 1.237, 1.243, 1.248, 1.251], 0.001)
    order = lambda lo, hi, up: [all((R[k + 1, D][0] > R[k, D][0]) == up for k in (4, 5, 6) if (k, D) in R and (k + 1, D) in R)
                                for D in sorted({D for _, D in R}) if lo <= D <= hi]
    low, high = order(3.3, 9, False), order(15, 20, True)
    ok &= verdict(all(low) and all(high), f"   the higher solution is the slower at every D from 3.3 to 9 ({sum(low)} of {len(low)}) and the faster"
                  f" from 15 to 20 ({sum(high)} of {len(high)}), solutions 4 to 7")
    found = [CL.crossings(R, k)[0] for k in (4, 5, 6)]
    ok &= verdict(all(len(c) == 1 for c in found), "   neighbors 4-5, 5-6, 6-7 cross once each: " + " ".join(str(len(c)) for c in found))
    ok &= near("   at D", [c[0]["D"] for c in found if c], [12.49, 13.45, 14.33], 0.01)
    ok &= near("   at the least rate", [c[0]["F"] for c in found if c], [1.297, 1.286, 1.277], 0.001)
    return ok


# the numbers of the notes, and the graph

# 6. beat and damping against D

BEAT_N = (7, 12, 15, 16)  # n(8 - n) for n = 1, 2, 3, 4


def qpair(s, Fm):
    """(pi/s)^2/(Fm^2 - 1): the square of the frequency of a wave whose half period is s, over F^2 - 1, F taken at the middle of the pair"""
    return (math.pi / s) ** 2 / ((1 + (Fm - 1) / 2 if MUT == "fm" else Fm) ** 2 - 1)


def pairs(R, floor=0.002):
    """[(spacing, F in the middle, swing after, swing before)] of neighboring turns, until a swing is under floor"""
    z, T = start(R)[0], turns(R)
    t, e = [T[0][0]], [T[0][1]]
    for a, b in T[1:]:
        if abs(b - e[-1]) < floor:
            break
        t.append(a)
        e.append(b)
    sw = np.diff(e)
    return [(t[i + 1] - t[i], abs(R(z + (t[i] + t[i + 1]) / 2)[0]), abs(sw[i + 1] / sw[i]) if i + 1 < len(sw) else None, sw[i]) for i in range(len(t) - 1)]


def beat():
    ok, rows = True, {(D, k): pairs(S[D, k]) for D, k in sorted(S) if D <= 5.01 and k >= 3}
    rows = {key: v for key, v in rows.items() if len(v) >= 2}
    q = {key: [qpair(s, f) for s, f, _, _ in v] for key, v in rows.items()}
    allq = np.array([x for v in q.values() for x in v])
    plant = [qpair(math.pi / math.sqrt(12 * (f * f - 1)), f) for f in (1.3, 2.0, 3.0)]
    ok &= near("6. planted: a wave of n(8 - n) = 12 gives q", plant, [12, 12, 12], 1e-9)
    print("   D    solution  spacings                  q = (pi/s)^2/(Fm^2 - 1)     swing ratios")
    for (D, k), v in rows.items():
        print(f"   {D:<4g} {k:<8d}  {' '.join(f'{s:.3f}' for s, _, _, _ in v):<25} {' '.join(f'{x:.2f}' for x in q[D, k]):<27} {' '.join(f'{r:.3f}' for _, _, r, _ in v if r is not None)}")
    near_n = np.mean([min(abs(x / n - 1) for n in BEAT_N) <= 0.05 for x in allq])
    ok &= verdict(near_n < 0.8, f"   H1 q within 5 % of n(8 - n) = 7, 12, 15 or 16 for {100 * near_n:.0f} % of {len(allq)} pairs (bar: under 80 %, forecast: refuted)")
    spread = allq.max() / allq.min() - 1
    ok &= verdict(spread > 0.15, f"   H2 q from {allq.min():.2f} to {allq.max():.2f}, spread {100 * spread:.0f} % (bar: over 15 %, forecast: refuted)")
    want = {3.8: 0.35, 4.0: 0.35, 4.5: 0.2, 5.0: 0.15, 3.4: 0.35}
    top = {D: max(k for d, k in rows if d == D) for D in want}
    got = [rows[D, top[D]][0][2] for D in want]
    ok &= near("   H3 first damping ratio of the top solution at D " + " ".join(f"{D:g}" for D in want), got, list(want.values()), 0.07)
    for D in (4.0, 4.5, 5.0):
        two = sorted(k for d, k in rows if d == D)[-2:]
        a, b = (rows[D, k][0][0] for k in two)
        ok &= verdict(abs(a / b - 1) <= 0.05, f"   H4 D {D:g} first spacing of solutions {two[0]} and {two[1]}: {a:.3f} {b:.3f}, {100 * (a / b - 1):+.1f} % (bar 5 %)")
    first = {D: [q[D, k][0] for d, k in q if d == D] for D in sorted({d for d, _ in q})}
    print("   first pair's q by D (after the fact, not forecast): " + "; ".join(f"{D:g}: {min(v):.2f} to {max(v):.2f}" for D, v in first.items()))
    print("   the same over 8/(10 - D), the light-ring threshold (after the fact): " + "; ".join(f"{D:g}: {min(v) * (10 - D) / 8:.2f} to {max(v) * (10 - D) / 8:.2f}" for D, v in first.items()))
    return ok


def table():
    """rows (statement, quantity, D, solution, x, value) of every number and curve the notes and the graph use"""
    out = []
    add = lambda st, q, D, k, x, v: out.append((st, q, f"{D:g}", k, "" if x is None else f"{x:.6g}", f"{v:.6g}"))
    for k, c in course_curves()[0].items():
        if k >= 3:
            for u, v in zip(U[::2], c[::2]):
                add(1, "rate_in_l", 4, k, u, v)
    for D in DS:
        Lfit, a, L2, _ = limit(D)
        add(2, "L", D, "", None, Lfit)
        add(2, "a", D, "", None, a)
        add(2, "L_from_4_and_5", D, "", None, L2)
        add(2, "free_rate", D, "", None, free_rate(D))
        for k, h, t in lengths(D):
            add(2, "time_left_over_l", D, k, h, t)
    for D in (4.0, 5.0, 6.0, 7.0):
        rows = parting_rows(D)
        c, al, be = fit_parting([r[:3] for r in rows])
        add(3, "offset", D, "", None, c)
        add(3, "alpha", D, "", None, al)
        add(3, "beta", D, "", None, be)
        add(3, "beta_over_alpha", D, "", None, be / al)
        for x, h, v, k in rows:
            add(3, "log_parting", D, k, x, v)
            add(3, "wait_of_lower", D, k, x, h)
    for D, k in ((4.0, 6), (4.5, 6), (5.0, 7), (6.0, 7)):
        R = S[D, k]
        z = start(R)[0]
        t = np.arange(0.1, 0.62 * R.h, 0.05)
        t = t[R(z + t) > 1.05]
        for x, v in zip(t, R.angle(z + t)[1]):
            add(4, "eta_rate", D, k, x, v)
        for x, v in turns(R):
            add(4, "turn", D, k, x, v)
    for D, k in sorted(S):
        if D <= 5.01 and k >= 3 and len(pairs(S[D, k])) >= 2:
            for i, (s_, f, r, _) in enumerate(pairs(S[D, k])):
                add(6, "spacing", D, k, i, s_)
                add(6, "q", D, k, i, qpair(s_, f))
                if r is not None:
                    add(6, "swing_ratio", D, k, i, r)
    if os.path.exists(TABLE):
        R = CL.least(TABLE)
        for (k, D), (v, sh, h) in sorted(R.items()):
            if k >= 4:
                add(5, "least_rate", D, k, h, v)
        for k in (4, 5, 6):
            for c in CL.crossings(R, k)[0]:
                add(5, "crossing", c["D"], k, None, c["F"])
    return out


HEADER = ("statement", "quantity", "D", "solution", "x", "value")


def write():
    if not os.path.exists(TABLE):
        print(f"{TABLE} is not there (--table=PATH)")
        sys.exit(2)
    rows = table()
    with open(OUT, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(HEADER)
        w.writerows(rows)
    print(f"{len(rows)} rows in {os.path.basename(OUT)}")


def read():
    return [(int(r["statement"]), r["quantity"], float(r["D"]), r["solution"], r["x"], float(r["value"])) for r in csv.DictReader(open(OUT))]


def pick(rows, st, q, D=None, k=None):
    sel = [r for r in rows if r[0] == st and r[1] == q and (D is None or r[2] == D) and (k is None or r[3] == str(k))]
    return np.array([float(r[4]) if r[4] else np.nan for r in sel]), np.array([r[5] for r in sel])


def picture(rows):
    color, dcol = ramp(range(1, 8)), {4.0: G.SERIES[0], 4.5: G.SERIES[4], 5.0: G.SERIES[1], 6.0: G.SERIES[2], 7.0: G.SERIES[3]}
    svg = G.Svg(860)
    top = G.caption(svg, 16, 26, "Around a reversal the center's rate, in units of the reversal's length l, follows one curve; neighbors part and ring in steps",
                    "D 4 to 7, panel 5 D 3.2 to 20. Each panel is one statement of notes/CENTER_RINGING.md; the numbers are in center_ringing.csv.") + 6

    def panel(x, y, xr, yr, xn, yn, title, items):
        svg.text(x - 50 if x < 400 else x - 50, y + 4, title, size=11, fill=G.INK)
        G.legend(svg, x + 330, y + 22, items)
        return CD.frame(svg, x, y + 34, 330, 180, xr, yr, xn, yn)

    def dot(X, Y, x, y, c, r=2.6):
        for a, b in zip(x, y):
            if X.lo <= a <= X.hi and Y.lo <= b <= Y.hi:
                svg.add(f'<circle cx="{X(a):.1f}" cy="{Y(b):.1f}" r="{r}" fill="{c}" fill-opacity="0.85"/>')

    Ds = [(f"D {D:g}", dcol[D]) for D in (4.0, 5.0, 6.0, 7.0)]
    X, Y = panel(66, top, (-4, 4), (0, 1.2), "time since the reversal, in l (negative: before)", "rate in units of l", "1. D 4, solutions 3 to 6 drawn on one another; largest spread 5.9 %",
                 [(f"sol. {k}", color[k]) for k in (3, 4, 5, 6)])
    for k in (3, 4, 5, 6):
        CD.curve(svg, X, Y, *pick(rows, 1, "rate_in_l", 4.0, k), color[k])

    X, Y = panel(490, top, (0, 12), (3, 7), "half period h of the solution", "time left at the reversal over l", "2. dots: solutions; lines: L - a e^(-h/2)", Ds)
    hs = np.linspace(0, 12, 120)
    for D in (4.0, 5.0, 6.0, 7.0):
        Lf, a = pick(rows, 2, "L", D)[1][0], pick(rows, 2, "a", D)[1][0]
        CD.curve(svg, X, Y, hs, Lf - a * np.exp(-hs / 2), dcol[D], 1.5)
        dot(X, Y, *pick(rows, 2, "time_left_over_l", D), dcol[D], 4)

    y0 = top + 290
    X, Y = panel(66, y0, (0, 5), (0, 8), "time after the reversal, in l", "ln(part) + beta h - offset", "3. after removing the wait: a line of slope alpha", Ds)
    for D in (4.0, 5.0, 6.0, 7.0):
        (x, v), (_, h) = pick(rows, 3, "log_parting", D), pick(rows, 3, "wait_of_lower", D)
        c, al, be = (pick(rows, 3, q, D)[1][0] for q in ("offset", "alpha", "beta"))
        dot(X, Y, x, v + be * h - c, dcol[D], 2)
        xs = np.linspace(0, 5, 50)
        CD.curve(svg, X, Y, xs, al * xs, dcol[D], 1)

    X, Y = panel(490, y0, (0, 6), (-0.3, 0.2), "time after the reversal, in l", "d artanh(1/F) / d(-ln T)", "4. the slowing rings in beats, then dies (top solution)", [(f"D {D:g}", dcol[D]) for D in (4.0, 4.5, 5.0, 6.0, 7.0)])
    for D, k in ((4.0, 6), (4.5, 6), (5.0, 7), (6.0, 7)):
        CD.curve(svg, X, Y, *pick(rows, 4, "eta_rate", D, k), dcol[D], 1.8)

    y1 = y0 + 290
    X, Y = panel(66, y1, (3, 20), (1.15, 1.45), "dimension D", "least rate in a rest", "5. least rate: nearly flat to D 9, then falls",
                 [(f"sol. {k}", color[k]) for k in (4, 5, 6, 7)] + [("8 to 11", G.SERIES[-1])])
    for k in range(11, 3, -1):
        sel = [r for r in rows if r[0] == 5 and r[1] == "least_rate" and r[3] == str(k)]
        dot(X, Y, [r[2] for r in sel], [r[5] for r in sel], color.get(k, G.SERIES[-1]), 1.8)
    for r in rows:
        if r[0] == 5 and r[1] == "crossing":
            svg.add(f'<circle cx="{X(r[2]):.1f}" cy="{Y(r[5]):.1f}" r="6" fill="none" stroke="{G.INK}" stroke-width="1.2"><title>'
                    f'solutions {r[3]} and {int(r[3]) + 1} cross at D {r[2]:g}, least rate {r[5]:.3f}</title></circle>')
    svg.text(490, y1 + 90, "Rings: neighbors cross (4-5, 5-6, 6-7).", size=11, fill=G.INK)
    svg.text(490, y1 + 108, "Left of them the higher solution is the slower,", size=11, fill=G.INK)
    svg.text(490, y1 + 126, "right of them the faster.", size=11, fill=G.INK)
    return svg.finish(G.footnote(svg, ["solution_harmonics.csv, center_data_harmonics.csv, center_course_table.csv; notes/CENTER_RINGING.md"], None, [], y1 + 262))


def plot():
    text = picture(read())
    if "--check" in sys.argv:
        return verdict(open(SVG, encoding="utf-8").read() == text, "center_ringing.svg is that of center_ringing.csv")
    open(SVG, "w", encoding="utf-8").write(text)


def main_check():
    ok = True
    for f in (course, left, part, ring, rate):
        ok &= f()
    return ok


if __name__ == "__main__":
    todo = {"course": course, "left": left, "part": part, "ring": ring, "rate": rate, "beat": beat, "check": main_check, "write": write, "plot": plot}.get(ARGS[0] if ARGS else "")
    good = todo() if todo else sys.exit(__doc__)
    sys.exit(good is not None and not good)
