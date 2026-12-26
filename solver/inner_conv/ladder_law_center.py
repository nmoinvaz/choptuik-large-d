#!/usr/bin/env python3
"""Two tests of the derivation in notes/LADDER_LAW.md on the solved centers at D = infinity.

Step 1 assumes that the center moves like the closed form with the same L2/omega^2.  The solver's c is the length
density of the curve, ln c = int Y^2/4 du at fixed t, so a solved state gives the true C(S) = <c>, S = omega^2 u/2.
Steps 5 and 6 leave a remainder that should change slowly: its slope in ln omega should settle.

    along DIR ...           omega^2 times the change of the action int C^2/(4 S^2) dS when the closed form is replaced
        by the solved center, in three ranges of S, from DIR/nN.txt (or .gz): data/ladder_law_along.csv
    slopes [--step=5]       slopes of the remainder in ln omega with the zigzag at S1, the tail, or the sum over all
        zigzags S_m = -S0 + i pi m/(2 B) with signs (-1)^m as the partner: data/ladder_law_slopes.csv
    cause [--write]         what could refute that the amplitude at -S0 makes the remainders drift: the size remainder
        of solutions 30 to 50 as a cubic in l = ln(2 omega/artanh k), as a power of l in ln K would need, and as 1,
        ln omega and omega, a missing term of order omega; at 75 and 100: data/ladder_law_cause_forecast.csv
    check [--mutate=wrong_k|period]
        the actions to S_m against ladder_law.action (m = 1) and the tail's Re E (m = 4000), and the changes of `along`
        below 1 at every omega; exit 1 when one fails.  wrong_k moves k by 2%, period puts the zigzags 1% too far apart
"""

import csv
import gzip
import os
import sys

import numpy as np
from scipy.special import ellipkm1

import ladder_law as law
import ladder_law_tail as T

HERE, OPT = T.HERE, T.OPT
MUT = OPT.get("mutate")
ALONG = f"{HERE}/data/ladder_law_along.csv"
X, WX = np.polynomial.legendre.leggauss(80)


def closed(y, B):
    """C^2 at S = -S0 + y by the closed form, y > 0"""
    a = B / np.tanh(2 * B * y)
    return (4 * ellipkm1(2 * B / (a + B)) / np.sqrt(a + B) / (2 * np.pi)) ** 2


def along(n, path):
    """omega^2 int (C^2 - closed)/(4 S^2) dS from -0.75 S0 to 0, 0 to S0, S0 to the end; and that end"""
    t = (gzip.open(path, "rt") if path.endswith(".gz") else open(path)).read().split()
    M, J, a, w = int(t[0]), int(t[1]), float(t[2]), float(t[3])
    x = np.array(t[4:], float).reshape(J + 1, 2, (M + 1) // 2, 2)[:, 0]
    Y = x[..., 0] + 1j * x[..., 1]
    k = law.brentq(lambda k: law.power(k) - float((abs(Y[0]) ** 2).sum() / 2) / w**2, 1e-4, 0.8)
    a0, B = map(float, law.shape(k * 1.02 if MUT == "wrong_k" else k))
    S0 = np.arctanh(B / a0) / (2 * B)
    wave = np.exp(1j * np.outer(2 * np.arange(Y.shape[1]) + 1, 2 * np.pi * np.arange(192) / 192))
    keep, out = J - 45, []  # the last powers belong to the closure Y_(J+1) = 0
    for end in (-0.93, 0.985):
        v = np.linspace(0, end, 1601)
        y = 2 * (np.vander(v, keep, increasing=True) @ Y[:keep] @ wave).real
        f = y**2 / 4 * (a / (1 - v) ** 2)[:, None]
        lnc = np.vstack([0 * f[:1], np.cumsum((v[1] - v[0]) / 3 * (f[:-2:2] + 4 * f[1:-1:2] + f[2::2]), 0)])
        S = w * w * a * v[::2] / (1 - v[::2]) / 2
        S, C2 = S[4:], np.exp(lnc).mean(1)[4:] ** 2  # C^2 and the closed form share 1 + 4 L2 S/omega^2
        g = w * w * (C2 - closed(S + S0, B)) / (4 * S**2)
        cut = (S > -0.75 * S0) & (S < 0) if end < 0 else None
        for q in [cut] if end < 0 else [S < S0, S >= S0]:
            out.append(abs(np.trapezoid(g[q], S[q])) * np.sign(g[q].sum()))
    return [n, f"{w:.6f}", f"{k:.6f}"] + [f"{x:.4f}" for x in out] + [f"{S[-1]:.1f}"]


def write_along(dirs):
    rows = []
    for n in [*range(5, 50, 5), *range(50, 101, 5)]:
        p = next((q for d in dirs for q in (f"{d}/n{n}.txt", f"{d}/n{n}.txt.gz") if os.path.exists(q)), None)
        if p:
            rows.append(along(n, p))
            print(*rows[-1], flush=True)
    if not MUT:
        head = "solution omega k below_0 0_to_S0 above_S0 last_S".split()
        with open(ALONG, "w", newline="") as f:
            csv.writer(f, lineterminator="\n").writerows([head] + rows)
    return np.array(rows, float)


def agm_k(m):
    """K(m) for complex m off the cut m > 1"""
    a, b = np.ones_like(m), np.sqrt(1 - m)
    for _ in range(40):
        g = np.sqrt(a * b)
        a, b = (a + b) / 2, np.where((g * np.conj(a + b)).real < 0, -g, g)
    return np.pi / (2 * a)


def actions(k, w, m):
    """A_1..A_m: -omega^2 int C^2/(4 S^2) dS from -S0 up to S_m, less i omega ln(S_m/(-S0)); and S_m"""
    a, B = map(float, law.shape(k))
    S0, h = np.arctanh(B / a) / (2 * B), np.pi / (2 * B)

    def c2(y):
        a = B / np.tanh(2 * B * y)
        return (4 * agm_k((a - B) / (a + B)) / np.sqrt(a + B) / (2 * np.pi)) ** 2

    t = (X + 1) / 2
    g, dg = t**3 * (10 - 15 * t + 6 * t * t), 30 * t * t * (1 - t) ** 2 * WX / 2  # soften y ln^2 y at the zigzags
    first = 0
    for lo, hi in ((0, 0.02), (0.02, 0.1), (0.1, 0.3), (0.3, 1)):  # S changes on the scale S0 there
        y = 1j * (lo + (hi - lo) * g) * h
        first += 1j * (c2(y) / (4 * (y - S0) ** 2) * dg).sum() * (hi - lo) * h
    y = 1j * g * h
    if MUT == "period":
        h *= 1.01
    S = -S0 + y[:, None] + 1j * h * np.arange(1, m)
    P = first + np.concatenate([[0], np.cumsum(1j * h * ((c2(y) * dg)[:, None] / (4 * S * S)).sum(0))])
    Sm = -S0 + 1j * h * np.arange(1, m + 1)
    return -w * w * P - 1j * w * (np.log(Sm / -S0 + 0j)), Sm


def together(k, w, m=300):
    """ln of the sum of (-1)^(m-1) e^(A_m), the slowly changing end by repeated means of the partial sums"""
    A = actions(k, w, m)[0]
    t = (-1.0) ** np.arange(m) * np.exp(A - A[0])
    c = np.cumsum(t[m // 3 :])
    while len(c) > 1:
        c = (c[1:] + c[:-1]) / 2
    return A[0] + np.log(t[: m // 3].sum() + c[0])


KINDS = {
    "zigzag at S1": lambda k, w: complex(*T.zigzag(k, w)),
    "tail": lambda k, w: complex(-T.conditions(k, w)[1], np.pi * T.conditions(k, w)[0]),
    "all zigzags": together,
}


def slopes():
    D, step = T.states(), int(OPT.get("step", 5))
    ns = [n for n in sorted(D) if n >= 10 and n % step == 0]
    rows = [[a, b, f"{(D[a]['w'] + D[b]['w']) / 2:.4f}"] for a, b in zip(ns, ns[1:])]
    for f in KINDS.values():
        R = []
        for n in ns:
            r = f(D[n]["k"], D[n]["w"]) - 2j * np.pi * n
            R.append(r - 2j * np.pi * round((r - R[-1]).imag / 2 / np.pi) if R else r)
        for row, a, b, x, y in zip(rows, ns, ns[1:], R, R[1:]):
            d = (y - x) / np.log(D[b]["w"] / D[a]["w"])
            row += [f"{d.real:.4f}", f"{d.imag:.4f}"]
    head = ["from", "to", "omega"] + [f"{q}_{k.replace(' ', '_')}" for k in KINDS for q in ("size", "phase")]
    with open(f"{HERE}/data/ladder_law_slopes.csv", "w", newline="") as f:
        csv.writer(f, lineterminator="\n").writerows([head] + rows)
    print(*head)
    for r in rows:
        print(*r)
    V = np.array(rows, float)
    for i, k in enumerate(KINDS):
        p = np.polyfit(V[:, 2], V[:, 3 + 2 * i], 1)
        print(f"{k}: the slope of the size changes by {p[0]:+.3f} per unit of omega")


BASES = {
    "cubic in l": lambda l, w: [1, l, l * l, l**3],
    "with omega": lambda l, w: [1, np.log(w), w],
}
SIZES = {"zigzag": lambda k, w: T.zigzag(k, w)[0], "tail": lambda k, w: -T.conditions(k, w)[1]}


def cause():
    D, path = T.states(), f"{HERE}/data/ladder_law_cause_forecast.csv"
    if "write" in OPT and not os.path.exists(path):
        ns, rows = range(30, 51), []
        for f, size in SIZES.items():
            for name, b in BASES.items():
                U = np.array([b(T.ell(D[n]["k"], D[n]["w"]), D[n]["w"]) for n in ns])
                y = np.array([size(D[n]["k"], D[n]["w"]) for n in ns])
                c = np.linalg.lstsq(U / abs(U).max(0), y, rcond=None)[0] / abs(U).max(0)
                rows.append([f, name, f"{np.sqrt(np.mean((U @ c - y) ** 2)):.1e}", " ".join(f"{x:.12g}" for x in c)])
        with open(path, "w", newline="") as f:
            csv.writer(f, lineterminator="\n").writerows([["form", "remainder", "rms_30_to_50", "constants"]] + rows)
    F = {(r["form"], r["remainder"]): np.array(r["constants"].split(), float) for r in csv.DictReader(open(path))}
    next_ = {
        int(r["solution"]): (float(r["k"]), float(r["omega"]))
        for r in csv.DictReader(open(f"{HERE}/data/ladder_law_next_forecast_15_50.csv"))
        if r["form_and_free_constants_fitted_to_15_to_50"] == "zigzag 8"
    }
    print("n  form  cubic in l  with omega  halfway  solved")
    for n in (75, 100):
        k, w = (D[n]["k"], D[n]["w"]) if n in D else next_[n]
        for f, size in SIZES.items():
            p, q = (float(np.dot(b(T.ell(k, w), w), F[f, name])) for name, b in BASES.items())
            print(n, f, f"{p:.4f} {q:.4f} {(p + q) / 2:.4f}", f"{size(k, w):.4f}" if n in D else "not solved")


def check():
    bad = 0

    def ok(name, v, lim):
        nonlocal bad
        bad += not v < lim
        print("ok  " if v < lim else "FAIL", f"{name}: {v:.2e} (limit {lim:g})")

    for k in (0.03, 0.05):
        A, _ = actions(k, 1.0, 4000)
        P, lr, th = law.action(k)
        ok(f"A_1 against the zigzag form's, k {k}", abs(A[0] - complex(P.real - th, P.imag - lr)), 1e-7)
        ok(f"Re A_4000 against the tail's, k {k}", abs(A[-1].real + T.reE(k) + np.pi / 2), 1e-3)
    dirs = sys.argv[2:] and [a for a in sys.argv[2:] if not a.startswith("--")]
    V = write_along(dirs) if dirs else np.array([list(r.values()) for r in csv.DictReader(open(ALONG))], float)
    ok("largest change of the action by the true center", abs(V[:, 3:6]).max(), 1)
    print("PASS" if not bad else f"{bad} FAILED")
    sys.exit(bad > 0)


if __name__ == "__main__":
    v = [a for a in sys.argv[1:] if not a.startswith("--")]
    if v[:1] == ["along"]:
        write_along(v[1:])
    elif v == ["slopes"]:
        slopes()
    elif v == ["cause"]:
        cause()
    elif v[:1] == ["check"]:
        check()
    else:
        print(__doc__)
