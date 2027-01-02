#!/usr/bin/env python3
"""Half periods h of the DSS solutions above five dimensions: the condition on the past light cone read at the center's reversal (notes/PERIOD_ABOVE_FIVE.md, #1326).

n = D - 2, s = sqrt(D-1), w = 2 arcoth s, m^2 = 2 - n/4, mu = n h/(2 w), lam_j = mu + i pi (2j+1)/w, A the largest sqrt2 |phi| at the center, F = 2A/h its mean rate. The center
reverses at the distance (n h/2) sqrt(F^2-1) and the rapidity artanh(1/F) + w/2 from the fixed point of the boost. There the weight is phi_j = e^(lam eta) J_(-lam)(m rho) times P_j,
the passages of the earlier reversals. K_j = T_j/(phi_j P_j r^(n/2)), T_j the tails of the later reversals: the amplitude that the center's reversal needs.

    python3 solver/newmath/period_above_five.py CMD      from the repository's root; exits 1 when a bar is missed

  forecast [--write]         h and F of solutions 4 to 8 at D 6 and 7, trained on D 6.5 alone"""
import csv
import functools
import math
import os
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
OPT = dict(a[2:].partition("=")[::2] for a in sys.argv[1:] if a.startswith("--"))
ARGS, MUT = [a for a in sys.argv[1:] if not a.startswith("--")], OPT.get("mutate", "")
CSV, PICTURE = (os.path.join(HERE, "period_above_five." + e) for e in ("csv", "svg"))
COLUMNS = "kind D solution h F low high note".split()
mp.mp.dps = 25


def verdict(ok, text):
    print(("PASS " if ok else "FAIL ") + text, flush=True)
    return bool(ok)


def geometry(D):
    n = mp.mpf(D) - 2
    s = mp.sqrt(n + 1)
    return n, s, 2 * mp.atanh(1 / s), mp.mpf(2) if MUT == "mass" else 2 - n / 4


def passes(k):
    """what e^(k chi) is multiplied by on its way through a reversal (CORE_FORMULAS.md, formula 10)"""
    test = mp.gamma(k) * mp.gamma(k + 1) / mp.gamma(k + mp.mpf(1) / 2)**2
    return test if MUT == "passage" else test * (k - 1.5) / (k + 1.5)


def product(M, m2, w, first):
    """the passages at the lines first, first + 1, ... of a wave with M = m e^q"""
    out = mp.mpc(1)
    for i in range(first, 90):
        k = (M * mp.exp(i * w) + m2 / M * mp.exp(-i * w)) / 2
        if abs(k) > 1e8:
            break
        out *= passes(k)
    return out


def amplitude(D, h, F, j=0):
    """K_j, and the rapidity of the weight at the reversal less that of the tail of the next one, over w"""
    n, s, w, m2 = geometry(D)
    h, F = mp.mpf(h), mp.mpf(F)
    d, lam = n * h / 2, n * h / 2 / w + 1j * mp.pi * (2 * j + 1) / w
    b, a = d * mp.sqrt(F * F - 1), mp.atanh(1 / F)
    weight = mp.hyp0f1(1 - lam, -m2 * b * b / 4) * mp.rgamma(1 - lam) * mp.exp(lam * (a + w / 2 - mp.log(b)) - n * h / 4 * (s * F + 1))
    tail = (3 + s) / 2                                                          # m e^theta, tanh theta = s/3
    tails = 8 / abs(product(tail, m2, w, 1)) * mp.exp(-2 * d + lam * (w / 2 + mp.log(tail / 2)))
    wave = (lam + mp.sqrt(lam * lam - m2 * b * b)) / b * mp.exp(a)              # m e^q, q counted from the line of the reversal
    return tails / weight / product(wave, m2, w, 0), mp.log(wave / tail) / w


def turns(z):
    return float(mp.arg(z) / 2 / mp.pi)


@functools.lru_cache(None)
def solved():
    """{(D, solution): (h, mean rate)} from the stored courses of the center"""
    R = csv.DictReader(open(os.path.join(HERE, "center_course_table.csv"), encoding="utf-8"))
    return {(float(r["D"]), int(r["solution"])): (float(r["half_period"]), 2 * float(r["A"]) / float(r["half_period"])) for r in R if r["used"] == "1"}


# the forecast: size of K_0 and phase of K_1 from D 6.5

@functools.lru_cache(None)
def trained():
    """ln|K_0| = a + b ln mu through solutions 4 to 6 at D 6.5, and the phase of K_1 as u + v/k through the same"""
    import numpy as np
    n, _, w, _ = geometry(6.5)
    X = [(k, *solved()[6.5, k]) for k in (4, 5, 6)]
    size = [float(mp.log(abs(amplitude(6.5, h, F)[0]))) for _, h, F in X]
    turn = [turns(amplitude(6.5, h, F, 1)[0]) % 1 for _, h, F in X]
    b, a = np.polyfit([float(mp.log(n * h / 2 / w)) for _, h, _ in X], size, 1)
    v, u = np.polyfit([1 / k for k, _, _ in X], turn, 1)
    return float(a), float(b), float(u), float(v)


def root(D, size, turn, h, F, j=1):
    """(h, F) with ln|K_0| = size(ln mu) and the phase of K_j at `turn`, by Newton's method"""
    n, _, w, _ = geometry(D)

    def off(h, F):
        t = turns(amplitude(D, h, F, j)[0]) - turn
        return float(mp.log(abs(amplitude(D, h, F)[0])) - size(mp.log(n * h / 2 / w))), t - round(t)
    x, e = [float(h), float(F)], 1e-5
    for _ in range(40):
        g, p, q = off(*x), off(x[0] + e, x[1]), off(x[0], x[1] + e)
        (A, C), (B, E) = ((p[i] - g[i]) / e for i in (0, 1)), ((q[i] - g[i]) / e for i in (0, 1))
        det = A * E - B * C
        dx = (B * g[1] - E * g[0]) / det, (C * g[0] - A * g[1]) / det
        f = min(1, 0.1 / max(abs(dx[0]), 1e-12), 0.03 / max(abs(dx[1]), 1e-12))
        x = [x[0] + f * dx[0], x[1] + f * dx[1]]
        if max(map(abs, dx)) < 1e-8:
            return x
    return [math.nan, math.nan]


def followed(D, k, more=0.0, j=1, turn=None):
    """the root that belongs to solution k, followed from D 6.5 in steps of 0.05. more: added to ln|K_0|"""
    a, b, u, v = trained()
    h, F = solved()[6.5, min(k, 6)]
    h += (k - min(k, 6)) * 4 * float(geometry(6.5)[2]) / 4.5
    N = max(1, round(abs(D - 6.5) / 0.05))
    for i in range(N + 1):
        h, F = root(6.5 + (D - 6.5) * i / N, lambda x: a + more * i / N + b * x, u + v / k if turn is None else turn, h, F, j)  # noqa: B023
    return h, F


def forecast():
    rows = []
    for D in (6.0, 7.0):
        step = 4 * float(geometry(D)[2]) / (D - 2)
        for k in (4, 5, 6, 7, 8):
            h, F = followed(D, k)
            turn = trained()[2] + trained()[3] / k
            far = [abs(followed(D, k, v)[0] - h) for v in (0.5, -0.5)], [abs(followed(D, k, turn=turn + v)[0] - h) for v in (0.04, -0.04)]
            bar = math.hypot(*map(max, far))
            only, _ = followed(D, k, j=0, turn=turns(amplitude(6.5, *solved()[6.5, 5])[0]))
            print(f"D {D:g}, solution {k}: h {h:.4f} +- {bar:.4f} ({bar / step:.3f} of a step), F {F:.4f}; with the first power alone h {only:.4f} +- {step / 4:.4f}", flush=True)
            rows += [dict(kind="forecast", D=f"{D:g}", solution=k, h=f"{h:.5f}", F=f"{F:.5f}", low=f"{h - bar:.5f}", high=f"{h + bar:.5f}", note="size of K_0 and phase of K_1 from D 6.5"),
                     dict(kind="first power", D=f"{D:g}", solution=k, h=f"{only:.5f}", F="", low=f"{only - step / 4:.5f}", high=f"{only + step / 4:.5f}", note="K_0 from D 6.5")]
    save(("forecast", "first power"), rows)
    return True


def save(kinds, rows):
    if "write" not in OPT or MUT:
        return
    old = [r for r in csv.DictReader(open(CSV, encoding="utf-8")) if r["kind"] not in kinds] if os.path.exists(CSV) else []
    with open(CSV, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, COLUMNS, lineterminator="\n")
        w.writeheader()
        w.writerows(old + rows)


if __name__ == "__main__":
    todo = {"forecast": forecast}.get(ARGS[0] if len(ARGS) == 1 else "")
    sys.exit(__doc__ if not todo else 0 if todo() else 1)
