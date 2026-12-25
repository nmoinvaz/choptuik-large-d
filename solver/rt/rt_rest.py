#!/usr/bin/env python3
"""Whether the RT solution spends the period it gains as D falls to 3 near one place, from stored states.

    python3 solver/rt/rt_rest.py OUT.csv STATE...     states of rtshoot (`rtshoot 1`) of one solution
    python3 solver/rt/rt_rest.py --selftest           planted cycles: two that come to rest, one slower everywhere alike

The speed is |dZ/dtau| over tau = Delta t / (2 pi), of W = eps omega_1 (eps = sqrt(D - 3)) and the other six fields at the
nodes that all states have and of the fields at the center and the light cone. The period is split into the time in which
the speed is below v0 and the rest, with one v0 for all states: twice the smallest speed of the state of largest eps. A
cycle that nears a steady solution, or a pair of them about to appear, gains its period in the slow part, and its smallest
speed falls to 0. (A bound of twice each state's own smallest speed does not show it: near one steady solution that time
stays at ln 2 over the growth rate.)
"""
import csv
import sys

import numpy as np

from rt_turn import load

UP = 16
COLS = ["set", "eps", "D", "Delta", "v0", "slow", "rest", "smallest", "at_t", "median"]
FIELDS = "W s2 d2 s3 d3 s4 d4".split()
SETS = {"all": lambda x, f: True, "center": lambda x, f: x == 0, "xi 0.4 to 0.6": lambda x, f: 0.4 <= x <= 0.6,
        "light cone": lambda x, f: x >= 0.9, "scalar field": lambda x, f: f in ("s4", "d4")}


def speed(rows, period):
    """|d/dtau| at UP points per grid point, of rows (values over one period, whether the row changes sign over it)"""
    out = 0
    for r, half in rows:
        m = len(r)
        k = np.arange(-(m // 2), m - m // 2)
        c = np.fft.fft(r * np.exp(-1j * np.pi * np.arange(m) / m) if half else r)[k % m] / m
        if not half:
            c[0] = 0
        p = np.zeros(UP * m, complex)
        p[k % (UP * m)] = c * 1j * (k + 0.5 * half)
        out = out + np.abs(np.fft.ifft(p) * UP * m) ** 2
    return np.sqrt(out) * 2 * np.pi / period


def split(sp, period, v0):
    slow = (sp < v0).mean() * period
    return dict(Delta=period, v0=v0, slow=slow, rest=period - slow, smallest=sp.min(), at_t=sp.argmin() / len(sp), median=np.median(sp))


def rows(state, common):
    eps, _, m, nodes, z = state
    out = [(0.0, f, z[i * m:(i + 1) * m]) for i, f in enumerate(["d2", "d3", "d4"])]
    for x in common:
        b = z[m * (3 + 7 * nodes.index(x)):][:7 * m].reshape(7, m)
        out += [(x, f, r * (eps if f == "W" else 1)) for f, r in zip(FIELDS, b)]
    b = z[m * (3 + 7 * len(nodes)):-1].reshape(4, m)
    return out + [(1.0, f, r) for f, r in zip(["w2", "w2", "w3", "d4"], b)]


def table(paths):
    S = sorted((load(p) for p in paths), key=lambda s: -s[0])
    common = sorted(set.intersection(*[set(s[3]) for s in S]))
    out = []
    for name, keep in SETS.items():
        v0 = None
        for s in S:
            m, z = s[2], s[4]
            period = 2 * np.pi * (2 * z[-1] + z[m:2 * m].mean())
            sp = speed([(r, f in ("s4", "d4")) for x, f, r in rows(s, common) if keep(x, f)], period)
            v0 = v0 or 2 * sp.min()
            out.append(dict(set=name, eps=s[0], D=s[1], **split(sp, period, v0)))
    return out


def selftest():
    m, ok = 256, True
    t = np.arange(m) / m
    cases = {"a pair of steady solutions about to appear": [], "one steady solution": [], "slower everywhere alike": []}
    for a in (0.6, 0.45, 0.35, 0.28):  # th' = 1 + a - cos th
        w = np.sqrt((1 + a) ** 2 - 1)
        th = 2 * np.arctan2(np.sin(np.pi * t) * a, np.cos(np.pi * t) * w)
        cases["a pair of steady solutions about to appear"].append((2 * np.pi / w, speed([(f, False) for f in (np.cos(th), np.sin(th))], 2 * np.pi / w)))
    for a in (0.05, 0.03, 0.02, 0.012):  # x' = x from a to 1, then a way back of fixed length
        s = np.log(1 / a)
        period = s + 1.5
        tau = np.linspace(0, period, 4000, endpoint=False)
        cases["one steady solution"].append((period, np.where(tau < s, a * np.exp(np.minimum(tau, s)), 4.0)))
    for period in (1.9, 2.05, 2.2, 2.3):
        cases["slower everywhere alike"].append((period, speed([(np.cos(2 * np.pi * t), False), (np.sin(2 * np.pi * t) + 0.3 * np.cos(4 * np.pi * t), False)], period)))
    for name, c in cases.items():
        q = [split(sp, p, 2 * c[0][1].min()) for p, sp in c]
        gain = (q[-1]["slow"] - q[0]["slow"]) / (q[-1]["Delta"] - q[0]["Delta"])
        falls = q[-1]["smallest"] / q[0]["smallest"]
        good = abs(falls * c[-1][0] / c[0][0] - 1) < 0.01 if name.startswith("slower") else gain > 0.8 and falls < 0.6
        ok &= good
        print(f"{name}: period {c[0][0]:.3f} to {c[-1][0]:.3f}, share of the gain in the slow part {gain:.2f}, smallest speed times {falls:.2f}: {'as planted' if good else 'WRONG'}")
    return ok


if __name__ == "__main__":
    if sys.argv[1:] == ["--selftest"]:
        sys.exit(0 if selftest() else 1)
    R = table(sys.argv[2:])
    with open(sys.argv[1], "w", newline="") as f:
        w = csv.DictWriter(f, COLS, lineterminator="\n")
        w.writeheader()
        w.writerows([{k: v if k == "set" else f"{v:.16g}" if k in ("eps", "D") else f"{v:.7g}" for k, v in r.items()} for r in R])
    for r in R:
        print(f"{r['set']:>14} {r['eps']:.6f} Delta {r['Delta']:.5f} slower than {r['v0']:.2f}: {r['slow']:.4f} rest {r['rest']:.4f} smallest {r['smallest']:.3f} at {r['at_t']:.3f} median {r['median']:.3f}")
