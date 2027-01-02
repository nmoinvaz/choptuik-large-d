#!/usr/bin/env python3
"""What sets the length of a rest: three candidates against the solved solutions (notes/REST_LENGTH.md, #1326).

n = D - 2, s = sqrt(D-1), w0 = 2 arcoth s, h half the period, d = n h/2, m^2 = 2 - n/4. The core is at the distance b from the boost's fixed point at its
reversal (reversal_chain.py), and f = 2 dA/dh is the rate that one further solution adds at the center, A the largest |sqrt2 phi| there.

Run from the repository's root as `python3 solver/newmath/rest_length.py CMD`. A CMD exits 1 when a bar is missed, and each --mutate= must exit 1.

  index [--mutate=index]   turns added by one solution, with the real index n h/(2 w0) and with the index of a wave that changes sign at each reversal
  power [--mutate=boost]   G as a power of the core's size: from the two slopes of the states, and from the geometry of the chain
  pair                     the tails of the later reversals against the core's wave

--held reads also what was kept unused until the end. Float64, mpmath for the Hankel functions."""
import csv
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
KW = dict(a[2:].partition("=")[::2] for a in sys.argv[1:] if a.startswith("--"))
MUT = KW.get("mutate")
HELD = {4.5, 5.6, 6.5, 7.5}
SHOWN = (3.4, 3.5, 3.6, 3.7, 3.8, 3.9, 4.0, 4.3, 4.8, 5.0, 5.4, 6.0, 7.0)

argv, sys.argv = sys.argv, sys.argv[:1]
sys.path.insert(0, HERE)
import period_closure as pc  # noqa: E402
import reversal_chain as chain  # noqa: E402
sys.argv = argv


def verdict(ok, text):
    print(("PASS " if ok else "FAIL ") + text)
    return bool(ok)


def solved():
    """(D, solution): half period and size at the center, without the states kept back"""
    S = {}
    for r in csv.DictReader(open(os.path.join(HERE, "center_size.csv"))):
        if r["D"] != "inf" and float(r["miss"] or 0) < 1e-7 and float(r["tail"] or 0) < 1e-7:
            S[float(r["D"]), int(r["solution"])] = float(r["h"]), float(r["A"])
    for r in csv.DictReader(open(os.path.join(HERE, "rest_least.csv"))):
        S.setdefault((float(r["D"]), int(r["solution"])), (float(r["half_period"]), float(r["half_period"]) * float(r["mean_rate"]) / 2))
    if "held" not in KW:
        S = {k: v for k, v in S.items() if k[0] not in HELD and k[1] < 7}
    return S


def complex_turns(D, h, A):
    """turns from the light cone to the core for a wave with the index mu + i nu, nu = pi/w0: half the phase of T_0 of REST_RETURN.md, unwrapped from the real index"""
    import mpmath as mp
    mp.mp.dps = 40
    n, s, w0, m2 = pc.patch(D)
    mu, z, nu = n * h / 2 / w0, mp.mpf(math.sqrt(m2) * chain.distance(A, 2 * h, D)), math.pi / w0 * (1.1 if MUT == "index" else 1)
    a = pc.argument(mu, float(z))
    up = dn = a
    for t in np.linspace(0, nu, 25)[1:]:
        for sign in (1, -1):
            v = float(mp.arg(mp.hankel1(mp.mpc(mu, sign * t), z)))
            old = up if sign == 1 else dn
            v += 2 * math.pi * round((old - v) / 2 / math.pi)
            if sign == 1:
                up = v
            else:
                dn = v
    return ((up + dn) / 2 + math.pi * mu) / 2 / math.pi


def index():
    S, ok, worst = solved(), True, {}
    print("   D  pair  real index  complex index")
    for D in sorted({d for d, _ in S}):
        ks = sorted(k for d, k in S if d == D)
        if D not in SHOWN and "held" not in KW:
            continue
        for k in ks:
            if k >= 2 and k + 1 in ks:
                a = pc.turns(D, *S[D, k + 1]) - pc.turns(D, *S[D, k])
                c = complex_turns(D, *S[D, k + 1]) - complex_turns(D, *S[D, k])
                worst[D, k] = c - 1
                print(f"{D:6g}  {k}-{k + 1}   {a:.4f}      {c:.4f}")
    at4 = [abs(v) for (D, k), v in worst.items() if D == 4 and k >= 4]
    ok &= verdict(at4 and max(at4) < 0.005, f"D 4, solutions 4 to 6: one turn within {max(at4):.4f} with the complex index (bar 0.005)")
    rest = [abs(v) for (D, k), v in worst.items() if 4.5 <= D <= 7 and k >= 4]
    ok &= verdict(max(rest) < 0.01, f"D 4.5 to 7, solutions 4 and up: within {max(rest):.4f} (bar 0.01)")
    return 0 if ok else 1


def power():
    """ln G = -2(s-1) h + const on the exact reversal, ln X_c = -h (f-1)(s+1)/4 + const on the chain: the power is 8 (s-1)/((s+1)(f-1))"""
    S, X = solved(), {}
    for r in csv.DictReader(open(os.path.join(HERE, "flow_shell_states.csv"))):
        D, k = float(r["D"]), int(r["solution"])
        if D not in HELD or "held" in KW:
            X[D, k] = float(r["h"]), math.log(float(r["X_core"]))
    ok, far = True, []
    print("   D  pair  core / cone  power, states  rate f  power, geometry   off")
    for D, k in sorted(X):
        if (D, k + 1) in X and (D, k) in S and (D, k + 1) in S:
            s = math.sqrt(D - 1) * (1.05 if MUT == "boost" else 1)
            solved_power = 2 * (math.sqrt(D - 1) - 1) * (X[D, k + 1][0] - X[D, k][0]) / (X[D, k][1] - X[D, k + 1][1])
            f = 2 * (S[D, k + 1][1] - S[D, k][1]) / (S[D, k + 1][0] - S[D, k][0])
            p = 8 * (s - 1) / (s + 1) / (f - 1)
            off = p / solved_power - 1
            far.append((D, off))
            print(f"{D:5g}  {k}-{k + 1}   {math.exp(X[D, k + 1][1]):.4f}      {solved_power:7.3f}       {f:.4f}    {p:7.3f}        {100 * off:+.1f} %")
    low = max(abs(o) for D, o in far if D <= 6)
    ok &= verdict(low < 0.04, f"up to D 6 the power is that of the geometry within {100 * low:.1f} % (bar 4 %)")
    high = [abs(o) for D, o in far if D >= 7]
    ok &= verdict(high and min(high) > 0.2, f"at D 7, where the core fills the cone, it is not: off by {100 * min(high):.0f} % or more (bar 20 %)")
    return 0 if ok else 1


def pair():
    """(1) ln of the size of the later reversals' tails over that of the core's wave, both as parts that are not smooth at the light cone (by hand, leading order):
    s sqrt(b^2+d^2)/2 - 3 d/2 - (d/w0)(artanh(d/sqrt(b^2+d^2)) - artanh(s/3)). One number per D would be a second relation. (2) equal sizes for long rests are f = 3/s"""
    S, ok, rise, over = solved(), True, [], []
    print("   D  pair   ln(tails/core)   rise    rate f   3/s")
    for D in sorted({d for d, _ in S}):
        n, s, w0, _ = pc.patch(D)
        if (D not in SHOWN and "held" not in KW) or s >= 3:
            continue
        E = {}
        for k in sorted(k for d, k in S if d == D and k >= 2):
            h, A = S[D, k]
            d = n * h / 2
            x = math.hypot(chain.distance(A, 2 * h, D), d)
            E[k] = s * x / 2 - 1.5 * d - d / w0 * (math.atanh(d / x) - math.atanh(s / 3))
        for k in E:
            if k + 1 in E:
                f = 2 * (S[D, k + 1][1] - S[D, k][1]) / (S[D, k + 1][0] - S[D, k][0])
                over.append((D, k, f - 3 / s))
                if k >= 3:
                    rise.append(E[k + 1] - E[k])
                print(f"{D:5g}  {k}-{k + 1}  {E[k]:6.2f} {E[k + 1]:6.2f}   {E[k + 1] - E[k]:+.3f}   {f:.4f}  {3 / s:.4f}")
    ok &= verdict(max(abs(r) for r in rise) < 0.3, f"the ratio is one number per D: it moves by {min(rise):+.2f} to {max(rise):+.2f} per solution (bar 0.3)")
    ok &= verdict(min(v for _, _, v in over) > 0, f"every rate lies above 3/s, the nearest by {min(v for _, _, v in over):.3f}")
    fall = all(b < a for (D, k, a), (E_, j, b) in zip(over, over[1:]) if D == E_ and j == k + 1)
    ok &= verdict(fall, "and it falls toward it with the solution's number at every D")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit({"index": index, "power": power, "pair": pair}[sys.argv[1]]())
