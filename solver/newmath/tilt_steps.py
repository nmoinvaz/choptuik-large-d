#!/usr/bin/env python3
"""The step of h from one solution to the next when the center slows during a rest (notes/PERIOD_TILT.md, #1326).

During a rest arcoth F = y + b h (x - 1/2), x the share of the rest and F the center's rate. exponent() of period_tilt.py gives the exponent of I_0/T_0 per unit of h, and S(b h) is the size of its imaginary part where
its real part is zero. One more turn of the phase from one solution to the next, h' S' - h S = 2 pi, gives step = (2 pi + h (S - S'))/S'. What the exponent leaves out, the ends' part E = -h S mod 2 pi, is read on the
roots of period_tilt.csv, where I_0 = T_0 holds: a step misses by (E' - E)/(S' d), d the step.

    python3 solver/newmath/tilt_steps.py CMD [--table=center_course_table.csv]    from the repository's root; exits 1 when a bar is missed

  steps [--mutate=wrongbh|halfturn]       h and b h of the solved rests, b h read over each of five parts of the rest, against a constant rate. wrongbh: each b h goes to the other of the two solutions.
                                          halfturn: pi in place of 2 pi
  ends [--mutate=wrongbh|sign]            E on the calculated roots, its change from one solution to the next and the miss that follows from it; first that exponent() is the alpha of the closed constant rate.
                                          sign: period_from_ends.py's own, alpha turned round
  calculated [--mutate=wrongbh|halfturn]  the same step with h and b h of period_tilt.csv: nothing solved goes in
  low [--mutate=rate|noshift]             D 4.5 to 7: the miss, the share of the rest below F = sqrt(8/(10 - D)), where the two roots of the center's wave meet, and the share of the rest at which the lowest power
                                          reads the center, 2 w/(R h) before the exponent's place (period_tilt.place). rate: that rate doubled. noshift: the exponent's own place
  write [--check]                         tilt_steps.csv, a row for each step

Float64, one process, about a minute for each command; ends takes some minutes more, for the core's table at D 5."""
import cmath
import csv
import functools
import io
import math
import os
import sys
import types

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import period_tilt as pt  # noqa: E402

pe, verdict, OPT, MUT = pt.pe, pt.verdict, pt.OPT, pt.MUT
CSV = os.path.join(HERE, "tilt_steps.csv")
# exponent() is nested in limit(); it takes no variable from there
EXPONENT = types.FunctionType(next(c for c in pt.limit.__code__.co_consts if isinstance(c, types.CodeType) and c.co_name == "exponent"), vars(pt))
WINDOWS, MAIN = pt.WINDOWS, (0.15, 0.6)
RANGES = ((3.15, 3.55), (3.55, 4.15), (4.15, 4.95), (4.95, 5.71))
TURN = math.pi if MUT == "halfturn" else 2 * math.pi


def rms(v):
    return math.sqrt(np.mean(np.square(v)))


def wrap(a):
    return (a + math.pi) % (2 * math.pi) - math.pi


@functools.lru_cache(maxsize=None)
def phase(D, bh):
    """S, the rate at the middle of the rest and the share of the rest at which the exponent reads it, by continuation in b h from a constant rate. None without a root"""
    from scipy.optimize import brentq
    F, x = 3 / math.sqrt(D - 1), 0.5 + 0j
    try:
        for B in np.arange(0, bh + 0.0199, 0.02):
            B = min(B, bh)
            w = next(w for w in (0.005, 0.01, 0.02, 0.04, 0.08) if EXPONENT(D, F - w, B, x)[0].real * EXPONENT(D, F + w, B, x)[0].real < 0)
            F = brentq(lambda v: EXPONENT(D, v, B, x)[0].real, F - w, F + w, xtol=1e-11)
            S, x = EXPONENT(D, F, B, x)
    except (StopIteration, ValueError, ZeroDivisionError, OverflowError):
        return None
    return abs(S.imag), F, x


@functools.lru_cache(maxsize=None)
def solved():
    """{(D, solution): row of the table that is used} with h, the rates at their shares of h and b h over each window"""
    out = {}
    with open(OPT.get("table", os.path.join(HERE, "center_course_table.csv")), newline="") as f:
        for r in csv.DictReader(f):
            if r["used"] != "1" or not r["line_slope"]:
                continue
            share, F = np.array([(int(c[5:]) / 1000, abs(float(r[c]))) for c in r if c.startswith("rate_") and r[c]]).T
            bh = {}
            for lo, hi in WINDOWS:
                on = (share >= lo) & (share <= hi) & (F > 1)
                bh[lo, hi] = float(np.polyfit(share[on], np.arctanh(1 / F[on]), 1)[0])
            out[round(float(r["D"]), 4), int(r["solution"])] = types.SimpleNamespace(h=float(r["half_period"]), bh=bh, share=share, F=F)
    return out


@functools.lru_cache(maxsize=None)
def roots():
    """{(D, solution): (h, b h, solved h) of period_tilt.csv}"""
    return {(D, k): (float(u[0]), float(u[0] * u[1]), v) for D, k, _, u, _, _, v in pt.stored()}


def pairs(S, lo=3.2):
    return [(D, k) for D, k in sorted(S) if k >= 3 and (D, k + 1) in S and lo <= D <= 5.7]


def step(D, h, bh, bh1):
    """(2 pi + h (S - S'))/S'. None without a root"""
    if MUT == "wrongbh":
        bh, bh1 = bh1, bh
    a, b = phase(D, bh), phase(D, bh1)
    return None if a is None or b is None else (TURN + h * (a[0] - b[0])) / b[0]


def slowing(window):
    """rows of (D, solution, step, miss of a constant rate in %, miss with the slowing in %)"""
    S, out = solved(), []
    for D, k in pairs(S):
        a, b = S[D, k], S[D, k + 1]
        d, s = b.h - a.h, step(D, a.h, a.bh[window], b.bh[window])
        out.append((D, k, d, 100 * (pe.step_of(D - 2) / d - 1), math.nan if s is None else 100 * (s / d - 1)))
    return out


def told(name, R, cols):
    """rms, mean and range of the columns cols = ((index, name),) for the rows R"""
    text = []
    for i, what in cols:
        v = np.array([r[i] for r in R])
        v = v[np.isfinite(v)]
        text.append(f"{what} rms {rms(v):.2f}, mean {v.mean():+.2f}, {v.min():+.2f} to {v.max():+.2f} %" + (f" ({len(R) - len(v)} without a root)" if len(v) < len(R) else ""))
    print(f"{name}: {len(R)} steps; " + "; ".join(text))


def steps():
    ok, head = True, []
    for w in WINDOWS:
        R = slowing(w)
        print(f"b h read from {w[0]} to {w[1]} of the rest")
        for lo, hi in RANGES:
            told(f"  D {lo} to {hi}", [r for r in R if lo <= r[0] < hi], ((3, "constant rate"), (4, "with the slowing")))
        q = [r for r in R if r[0] < 4.95]
        told("  D 3.2 to 4.95", q, ((3, "constant rate"), (4, "with the slowing")))
        c, s = rms([r[3] for r in q]), rms([r[4] for r in q])
        ok &= s < 1 and s < c / 2
        head.append(s)
    return verdict(ok, f"D 3.2 to 4.95: on every window the slowing leaves an rms under 1 % and under half of that of a constant rate ({min(head):.2f} to {max(head):.2f} %)")


def leftover(D, h, bh):
    """E, the ends' part of the phase"""
    return wrap(-h * phase(D, bh)[0])


def ends_rows():
    """{(D, solution): (E, E', miss that follows in %)} for the steps of period_tilt.csv"""
    T, out = roots(), {}
    for D, k in pairs(T, 3.15):
        (h, bh, v), (h1, bh1, v1) = T[D, k], T[D, k + 1]
        if MUT == "wrongbh":
            bh, bh1 = bh1, bh
        E, E1 = leftover(D, h, bh), leftover(D, h1, bh1)
        out[D, k] = (E, E1, 100 * wrap(E1 - E) / phase(D, bh1)[0] / (v1 - v))
    return out


def ends():
    far = 0
    for D in (5.0,):
        F0 = 3 / math.sqrt(D - 1)
        pt.tools(D)
        far = max(far, max(abs(EXPONENT(D, F, 0, 0.5 + 0j)[0] - pe.closed(D, F)[0]) for F in (F0, 1.05 * F0, 1.2 * F0)))
    planted = verdict(far < 1e-8, f"exponent() at b h 0 is the alpha of the closed constant rate, within {far:.0e}")
    R, S = ends_rows(), dict(((D, k), m) for D, k, _, _, m in slowing(MAIN))
    for lo, hi in RANGES:
        q = [R[s] for s in sorted(R) if lo <= s[0] < hi]
        E = np.array([v for a in q for v in a[:2]])
        d = np.array([wrap(a[1] - a[0]) for a in q])
        print(f"D {lo} to {hi}: {len(q)} steps; E {E.min():+.3f} to {E.max():+.3f} rad; E' - E mean {d.mean():+.3f}, {d.min():+.3f} to {d.max():+.3f} rad")
    every = np.array([m for s, m in S.items() if s[0] < 4.95])
    print(f"D 3.2 to 4.95, b h of the solved rests: mean miss {every.mean():+.2f} % on {len(every)} steps")
    for lo, hi in ((3.2, 4.15), (4.15, 4.95)):
        both = [s for s in sorted(R) if s in S and lo <= s[0] < hi and math.isfinite(S[s])]
        a, b = np.array([S[s] for s in both]), np.array([R[s][2] for s in both])
        print(f"D {lo} to {hi}, the {len(both)} that period_tilt.csv has: miss {a.mean():+.2f} % in the mean; E alone gives {b.mean():+.2f} %, {b.min():+.2f} to {b.max():+.2f}")
    d = np.array([wrap(a[1] - a[0]) for s, a in R.items() if s[0] < 4.15])
    sign = verdict(bool(np.all(d < 0)) and every.mean() > 0, f"D up to 4.15: E falls at each of {len(d)} steps, by {-d.max():.3f} to {-d.min():.3f} rad, which alone makes the step short; the mean miss to explain is long")
    return planted and sign


def calculated_rows():
    """{(D, solution): (miss of the step with h and b h of period_tilt.csv, miss of the difference of its two h), both in % of the solved step}"""
    T, out = roots(), {}
    for D, k in pairs(T, 3.15):
        (h, bh, v), (h1, bh1, v1) = T[D, k], T[D, k + 1]
        s = step(D, h, bh, bh1)
        out[D, k] = (math.nan if s is None else 100 * (s / (v1 - v) - 1), 100 * ((h1 - h) / (v1 - v) - 1))
    return out


def calculated():
    R = [(D, k, *v, 100 * (pe.step_of(D - 2) / (roots()[D, k + 1][2] - roots()[D, k][2]) - 1)) for (D, k), v in sorted(calculated_rows().items())]
    M = {(D, k): m for D, k, _, _, m in slowing(MAIN)}
    R = [(*r, M.get(r[:2], math.nan)) for r in R]
    cols = ((2, "formula"), (3, "difference of the calculated h"), (4, "constant rate"), (5, "formula with b h of the solved rests"))
    for lo, hi in RANGES:
        told(f"D {lo} to {hi}", [r for r in R if lo <= r[0] < hi], cols)
    for k in sorted({r[1] for r in R}):
        told(f"from solution {k}", [r for r in R if r[1] == k], cols)
    q = [r for r in R if r[0] < 4.95]
    told("D up to 4.9", q, cols)
    told("all", R, cols)
    a, c = rms([r[2] for r in q]), rms([r[4] for r in q])
    return verdict(a < 1 and a < c / 2, f"D up to 4.9: {len(q)} steps with nothing solved, rms {a:.2f} % against {c:.2f} % for a constant rate (bar: under 1 % and under half); each within {max(abs(r[2]) for r in q):.1f} %")


def below(D, row):
    """share of the half period with F under sqrt(8/(10 - D)), from the table's even shares"""
    least = pt.least(D) * (2 if MUT == "rate" else 1)
    share = np.linspace(0, 1, 2001)
    return float(np.mean(np.interp(share, row.share, row.F) < least))


def read_share(D, row):
    """share of the rest at which the lowest power reads the center: the exponent's place less period_tilt.place. nan where there is none"""
    p = phase(D, row.bh[MAIN]) if D - 2 < 64 / 17 else None
    if p is None:
        return math.nan
    return p[2].real - (0 if MUT == "noshift" else pt.place(D, 0) / row.h)


def low_rows():
    """{(D, solution): (share below for both solutions, read share of the first, miss in %)}, D 4.5 to 7. The miss is that with the slowing up to D 5.7, above it that of the constant rate"""
    S, M = solved(), {(D, k): m for D, k, _, _, m in slowing(MAIN)}
    out = {}
    for D, k in sorted(S):
        if not (4.5 <= D <= 7 and k >= 3 and (D, k + 1) in S):
            continue
        a, b = S[D, k], S[D, k + 1]
        m = M[D, k] if (D, k) in M else 100 * (pe.step_of(D - 2) / (b.h - a.h) - 1)
        out[D, k] = (below(D, a), below(D, b), read_share(D, a), m)
    return out


def low():
    R, S = low_rows(), solved()
    for D in sorted({D for D, _ in R}):
        print(f"D {D:g}: sqrt(8/(10 - D)) {pt.least(D):.3f}; " + "; ".join(
            f"{k} to {k + 1}: miss {m:+.2f} %, below {100 * a:.0f} and {100 * b:.0f} % of the rest, least F {S[D, k + 1].F.min():.3f}" + (f", read at share {x:+.2f}" if math.isfinite(x) else "")
            for (d, k), (a, b, x, m) in sorted(R.items()) if d == D))
    high = [v for (D, _), v in R.items() if 5.55 <= D <= 5.7]
    worst = max(high, key=lambda v: v[3])
    ok = verdict(worst[0] == 0 and worst[3] > 2, f"D 5.6: the step that misses most, {worst[3]:+.2f} %, has {100 * worst[0]:.0f} % of its rest below the rate at which the two roots meet")
    fall = [all(R[D, k + 1][3] < R[D, k][3] and R[D, k + 1][0] >= R[D, k][0] for D, k in R if D == d and (D, k + 1) in R) for d in (5.6, 6.0)]
    ok &= verdict(all(fall), "D 5.6 and 6: from one solution to the next the share below grows or stays and the miss falls")
    v = np.array([(x, m) for (D, _), (_, _, x, m) in R.items() if 4.95 <= D <= 5.7])
    c = np.corrcoef(v[:, 0], v[:, 1])[0, 1]
    return ok & verdict(c < -0.8, f"D 5 to 5.6, {len(v)} steps: correlation of the miss with the share at which the lowest power reads the center {c:+.2f}; the share is under 0 for {int((v[:, 0] < 0).sum())} of them")


def write():
    S, T = solved(), roots()
    A = {w: {(D, k): m for D, k, _, _, m in slowing(w)} for w in WINDOWS}
    E, C, L = ends_rows(), calculated_rows(), low_rows()
    name = [f"miss_{round(100 * lo):03d}_{round(100 * hi):03d}" for lo, hi in WINDOWS]
    out = io.StringIO()
    w = csv.writer(out, lineterminator="\n")
    w.writerow(["D", "solution", "step", "bh", "bh_next", "miss_constant", *name, "ends", "ends_next", "miss_from_ends", "miss_calculated", "miss_calculated_h", "below", "below_next", "read_share"])
    text = lambda v, f="%.3f": "" if v is None or not math.isfinite(v) else f % v  # noqa: E731
    for D, k in sorted(set(pairs(S)) | set(C) | set(L)):
        on = (D, k) in S and (D, k + 1) in S
        d = S[D, k + 1].h - S[D, k].h if on else T[D, k + 1][2] - T[D, k][2]
        w.writerow([f"{D:g}", k, f"{d:.6f}", text(S[D, k].bh[MAIN] if on else None, "%.4f"), text(S[D, k + 1].bh[MAIN] if on else None, "%.4f"), text(100 * (pe.step_of(D - 2) / d - 1)),
                    *(text(A[v].get((D, k))) for v in WINDOWS), *(text(v, "%.4f") for v in E.get((D, k), (None, None))[:2]), text(E.get((D, k), (None,) * 3)[2]),
                    *(text(v) for v in C.get((D, k), (None, None))), *(text(v) for v in L.get((D, k), (None,) * 4)[:3])])
    if "check" in OPT:
        return verdict(open(CSV, encoding="utf-8").read() == out.getvalue(), "tilt_steps.csv is what write gives")
    open(CSV, "w", encoding="utf-8").write(out.getvalue())
    return True


if __name__ == "__main__":
    todo = {"steps": steps, "ends": ends, "calculated": calculated, "low": low, "write": write}.get(pe.ARGS[0] if len(pe.ARGS) == 1 else "")
    sys.exit(__doc__ if not todo else 0 if todo() else 1)
