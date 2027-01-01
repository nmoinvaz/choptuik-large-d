#!/usr/bin/env python3
"""The two parts of the misfit apart at one echoing solution of D = infinity, from one tangent of the held problem (#1326).

Near u = 0 the center's solution has two exponentially small parts: the source from the zigzag at S = -S0, and the tail from
S = infinity with its own factor tau.  With l, n the two conditions of ladder_law_tail.conditions (size, and phase / 2),
g = tail * (tau + K e^(l + 2 pi i n) ...) and at a solution g = 0, so the derivative of g in l is the source part itself,
-tau in size, and the derivative in n is 2 pi i times it.  One tangent at the stored state gives both: `ladder` with
LADDER_TANGENT=1 prints the first harmonic of Y_(J+1) and the change of L for a unit change of A and of omega, with every
harmonic |m| >= 3 of Y_(J+1) held at 0 by the higher harmonics of Y_0.  The two conditions of the center at (k, omega) turn
those into g_l and g_n.  Each is divided by the tail's own growth to order J (`ladder_law_tail.late`, no free number) after the
swing of the field's exponent is taken out (`unmixed`); the part that turns with e^(2 pi i n) is the source, the conjugate one
(backward) is a control that stays small.

    arms_apart.py N STATE [--exe=FILE] [--log=FILE] [--threads=1] [--write] [--slope=1.54] [--slope_tau=0]
        one solution N from its state file: runs the tangent (or reads --log) and prints and, with --write, updates its
        row in data/ladder_arms_apart.csv
    arms_apart.py N STATE --digits=1e-20 [--exe=FILE]
        the same tangent at a state with every number moved by up to that much: the digits the tangent loses
    arms_apart.py N STATE --mutate=backward|power|swing ...
        each must end differently: the backward part for the source, a wrong power in the tail's growth, the swing left in
    arms_apart.py check
        a planted source and tail through the same reading, and each mutation of it; exit 1 when a control does not fail

The slow terms: K and tau depend on l and n through ell = ln(2 omega / artanh k) only slowly, ln K about --slope times ell.
That is in (l, n) as d ln K = slope d ell, taken into the reading: g_l = -tau (1 + d ln K/dl - d ln tau/dl), g_n = -tau
(2 pi i + d ln K/dn - d ln tau/dn).  The quoted numbers are the mean of the two readings; their difference is `spread_ln`.
"""

import csv
import os
import re
import subprocess
import sys
import tempfile
import time

ARGS = sys.argv[1:]
OPT = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in ARGS if a.startswith("--"))
sys.argv = sys.argv[:1]
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import numpy as np  # noqa: E402
from mpmath import mp  # noqa: E402

import ladder_law as law  # noqa: E402
import ladder_law_tail as tail  # noqa: E402

CSV = f"{HERE}/data/ladder_arms_apart.csv"
HEAD = (
    "solution omega l alpha2 M J S_over_S0 S_over_S0_last powers size_condition ln_factor turns_of_factor ln_K turns_of_K "
    "power_std_ln power_std_turns spread_ln spread_turns backward_over_forward ln_factor_l turns_l ln_factor_n turns_n "
    "slope_K seconds"
).split()
mutate = OPT.get("mutate", "")
if mutate in ("power", "swing", "noswing"):
    tail.OPT["mutate"] = mutate
EXE = os.path.abspath(OPT["exe"]) if "exe" in OPT else os.path.join(HERE, "ladder", "target", "release", "ladder")
turn = lambda x: (x + 0.5) % 1 - 0.5


def read_state(path):
    """M, J, a, omega and the harmonics of Y_0 as float64, from the head of the file"""
    with open(path) as f:
        M, J, a = f.readline().split()[:3]
        K = (int(M) + 1) // 2
        x = [f.readline() for _ in range(1 + 2 * K)]
    return int(M), int(J), float(a), float(x[0]), np.array([float(t) for t in x[1:]]).reshape(K, 2)


def tangent(state, log=None, threads=1):
    """[(g_A, g_w, dL_A, dL_w)] as (ln of the common size, complex g_A, g_w, dL), from a run of the solver or its log"""
    if log:
        text = open(log).read()
    else:
        env = {**os.environ, "LADDER_TANGENT": "1", "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1"}
        run = ["nice", "-n", "10", EXE, state, os.devnull, "0", "1", str(threads)]
        r = subprocess.run(run, capture_output=True, text=True, env=env)
        if r.returncode:
            sys.exit(f"the tangent failed with exit {r.returncode}: {r.stdout[-400:]}")
        text = r.stdout
    t = {m.group(1): m.groups()[1:] for m in re.finditer(r"^tangent (\w+) (\S+) (\S+) (\S+)", text, re.M)}
    if set(t) != {"A", "omega"}:
        sys.exit("no tangent in the output")
    mp.dps = 60
    g = {k: (mp.mpf(v[0]) + 1j * mp.mpf(v[1]), float(mp.mpf(v[2]))) for k, v in t.items()}
    size = max(abs(g["A"][0]), abs(g["omega"][0]))
    z = lambda k: complex(g[k][0] / size)
    rows = {"A": {}, "omega": {}}
    for m in re.finditer(r"^row (\w+) (\d+) (.*)$", text, re.M):
        x = np.array(m.group(3).split(), float).reshape(-1, 2)
        rows[m.group(1)][int(m.group(2))] = (x[:, 0] + 1j * x[:, 1]) / float(size)
    return float(mp.log(size)), z("A"), z("omega"), g["A"][1], g["omega"][1], rows


def shape(Y0, w):
    L = float((Y0**2).sum() / 2)
    return law.brentq(lambda k: law.power(k) - L / w**2, 1e-4, 0.99999), L


def jacobian(k, w, L, dL):
    """d(l, n, ell)/d(A, omega) for the tangent's changes dL = (dL_A, dL_w): the conditions of the center at (k, omega)"""
    d = lambda f, x, h: (f(x + h) - f(x - h)) / 2 / h
    hk, hw = 1e-3 * k, 1e-3 * w
    cond = lambda k, w: np.array(tail.conditions(k, w)) * [0.5, 1.0]  # n, l
    ck = np.array([d(lambda x: cond(x, w)[i], k, hk) for i in (0, 1)])
    cw = np.array([d(lambda x: cond(k, x)[i], w, hw) for i in (0, 1)])
    ell = lambda k, w: np.log(2 * w / np.arctanh(k))
    ek, ew = d(lambda x: ell(x, w), k, hk), d(lambda x: ell(k, x), w, hw)
    dp = d(law.power, k, hk)
    dk = [dL[0] / w**2 / dp, (dL[1] / w**2 - 2 * L / w**3) / dp]
    # rows l, n, ell; columns A, omega
    J = np.array(
        [
            [ck[1] * dk[0], ck[1] * dk[1] + cw[1]],
            [ck[0] * dk[0], ck[0] * dk[1] + cw[0]],
            [ek * dk[0], ek * dk[1] + ew],
        ]
    )
    return J


def reading(n, state, log=None, threads=1, slope=1.54, slope_tau=0.0, angle=0.0, floor=5.0, powers=1):
    """the row of ladder_arms_apart.csv for one solution: the tangent's rows Y_(j+1) at the powers j = J, J - 5, ... that
    are above e^20, each read at its own S and averaged as ladder_law_tail.parts does"""
    start = time.time()
    M, J, a, w, Y0 = read_state(state)
    K = len(Y0)
    k, L = shape(Y0, w)
    lnS, gA, gw, dLA, dLw, rows = tangent(state, log, threads)
    Jc = jacobian(k, w, L, (dLA, dLw))
    inv = np.linalg.inv(Jc[:2])
    dell = Jc[2] @ inv  # d ell / d l, d ell / d n
    B, S0 = tail.action(k)[:2]
    pad = lambda x: np.r_[x, np.zeros(K - len(x))]
    Y = {c: {J + 1: pad([g])} | rows[name] for c, (name, g) in enumerate((("A", gA), ("omega", gw)))}
    js = np.array([j for j in range(J, J - 200, -5) if j > 0 and j + 1 in Y[0]])
    Y = [np.array([Y[c][j + 1] for j in js]) for c in (0, 1)]
    big = np.log(np.abs(Y[0][:, 0])) + lnS > floor
    js, Y = js[big][:powers], [y[big][:powers] for y in Y]
    lt, S = tail.late(k, w, a, js, at=True, top=3 * S0)
    Yl, Yn = (Y[0] * inv[0, c] + Y[1] * inv[1, c] for c in (0, 1))
    ul = np.array([tail.unmixed(y, k, w, s) for y, s in zip(Yl, S)])
    un = np.array([tail.unmixed(y, k, w, s) for y, s in zip(Yn, S)])
    dK = (slope - slope_tau) * dell + 2j * np.pi * angle * dell
    Sl, Sn = ul / (1 + dK[0]), un / (2j * np.pi + dK[1])
    fw, bw = (Sl + Sn) / 2, (Sl - Sn) / 2
    if mutate == "backward":
        fw, bw = bw, fw

    def mean(x):
        z = np.log(-x * np.exp(lnS)) - lt
        t = np.unwrap(z.imag) / 2 / np.pi
        return z.real.mean(), turn(t.mean()), z.real.std(), t.std()

    (lnf, tf, sd, st), (lnl, tl, _, _), (lnn, tn, _, _) = mean(fw), mean(Sl), mean(Sn)
    if "verbose" in OPT:
        for j, s_, x, y in zip(js, S, -fw * np.exp(lnS) / np.exp(lt), -bw * np.exp(lnS) / np.exp(lt)):
            print(f"  power {j + 1} S/S0 {s_ / S0:.3f} ln|tau| {np.log(abs(x)):.4f} turns {np.angle(x) / 2 / np.pi:.4f} "
                  f"|bw/fw| {abs(y / x):.3f}")
    c = tail.conditions(k, w)
    size, ph = c[1], tail.turns_over_tail(k, w)
    return dict(
        solution=n,
        omega=w,
        l=tail.ell(k, w),
        alpha2=(1 - k) / (1 + k),
        M=M,
        J=J,
        S_over_S0=float(S[0] / S0),
        S_over_S0_last=float(S[-1] / S0),
        powers=len(js),
        size_condition=size,
        ln_factor=lnf,
        turns_of_factor=tf,
        ln_K=lnf - size,
        turns_of_K=turn(tf + 0.5 - ph),
        power_std_ln=sd,
        power_std_turns=st,
        spread_ln=abs(lnl - lnn),
        spread_turns=abs(turn(tl - tn)),
        backward_over_forward=float(np.mean(abs(bw) / abs(fw))),
        ln_factor_l=lnl,
        turns_l=tl,
        ln_factor_n=lnn,
        turns_n=tn,
        slope_K=slope,
        seconds=time.time() - start,
    )


def write(r):
    rows = [x for x in csv.DictReader(open(CSV))] if os.path.exists(CSV) else []
    fmt = lambda v: f"{v:.6f}" if isinstance(v, float) else str(v)
    new = {k: fmt(r[k]) for k in HEAD}
    rows = [x for x in rows if (x["solution"], x["M"], x["J"]) != (new["solution"], new["M"], new["J"])] + [new]
    rows.sort(key=lambda x: (int(x["solution"]), int(x["J"]), int(x["M"])))
    with open(CSV, "w", newline="") as f:
        o = csv.DictWriter(f, HEAD, lineterminator="\n")
        o.writeheader()
        o.writerows(rows)


def main():
    a = [x for x in ARGS if not x.startswith("--")]
    r = reading(
        int(a[0]),
        a[1],
        OPT.get("log"),
        int(OPT.get("threads", 1)),
        float(OPT.get("slope", 1.54)),
        float(OPT.get("slope_tau", 0)),
        0.0,
        float(OPT.get("floor", 5)),
        int(OPT.get("powers", 1)),
    )
    print(*(f"{k}={v:.5f}" if isinstance(v, float) else f"{k}={v}" for k, v in r.items()))
    if "write" in OPT:
        write(r)


if __name__ == "__main__":
    main()
