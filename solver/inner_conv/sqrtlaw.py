#!/usr/bin/env python3
"""The two laws read off the far and near parts of the echoing solutions at D = infinity, against what can be derived (#1326).

mode N STATE [--readings=CSV] [--log=FILE] [--points=181]
    the derived mode factor A(S) of a disturbance on the exact center of the state, A(0) = 0, at the S/S0 of each reading of
    ln_factor at solution N: data/sqrtlaw_mode.csv.  CSV is data/ladder_arms_apart.csv of notes/ARMS_APART.md, FILE the
    printed rows of arms_apart.py
power --zero=CSV --apart=CSV --state=STATE
    ln|K| - ln omega - ln Phi - size_added at the solutions, Phi = sqrt(h) e^(2h) S0^(-3/2), h = atanh(k)/2:
    data/sqrtlaw_power.csv.  The CSVs are data/ladder_arms_zero.csv and data/ladder_arms_apart.csv, size_added is from
    data/ladder_law_source.csv.  ln_K_mode takes the reading of the largest J less A(S) of the state (one solution's A for
    all, see data/sqrtlaw_mode.csv), where ln_K takes off 0.9055 sqrt(S/S0)
check [--mutate=length|factor|power|added]
    A(S) takes solution 8's readings to one number, and what is left of ln|K| after omega, Phi and size_added is one number;
    exit 1 when one fails, and each mutation must fail
"""

import csv
import math
import os
import sys

ARGS = sys.argv[1:]
OPT = dict(a[2:].partition("=")[::2] for a in ARGS if a.startswith("--"))
V = [a for a in ARGS if not a.startswith("--")]
sys.argv = sys.argv[:1]
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import numpy as np  # noqa: E402

import ladder_law as law  # noqa: E402

MODE, POWER = (f"{HERE}/data/{n}" for n in ("sqrtlaw_mode.csv", "sqrtlaw_power.csv"))
SOURCE = f"{HERE}/data/ladder_law_source.csv"
N = 256
TH, MU = 2 * np.pi * np.arange(N) / N, np.fft.fftfreq(N, 1 / N)
INV = np.where(MU == 0, 0, 1 / (1j * np.where(MU == 0, 1, MU)))
PARTS = ("two_ln_C", "ln_curvature", "minus_I", "minus_m1", "C2")
SPREAD_MODE, SPREAD_POWER = 0.025, 0.05


def rows(path):
    with open(path) as f:
        return list(csv.DictReader(f))


def save(path, head, out):
    with open(path, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(head)
        w.writerows(out)


def series(path):
    """the powers in v = s/(s + a) of c = d(theta)/d(phi) of a state, from its powers of Y"""
    t = open(path).read().split()
    M, J, a, w = int(t[0]), int(t[1]), float(t[2]), float(t[3])
    K = (M + 1) // 2
    x = np.array(t[4 : 4 + 4 * K * (J + 1)], float).reshape(J + 1, 2, K, 2)
    Y = 2 * ((x[:, 0, :, 0] + 1j * x[:, 0, :, 1]) @ np.exp(1j * np.outer(TH, 2 * np.arange(K) + 1)).T).real
    keep = np.abs(MU) <= M + 1
    c, E = np.zeros((J + 1, N)), np.zeros((J + 1, N))
    c[0] = 1
    for k in range(J):
        E[k] = np.fft.ifft(np.fft.fft(sum(Y[i] * Y[k - i] for i in range(k + 1))) * keep).real / 2
        cE = np.fft.ifft(np.fft.fft(sum(c[i] * E[k - i] for i in range(k + 1))) * keep).real
        c[k + 1] = (a * cE / 2 + 2 * k * c[k] - (k - 1) * (c[k - 1] if k else 0)) / (k + 1)
    return a, w, Y, c


def closed_length(k):
    """the mean of c over a period on the closed form's center, as a function of S at omega = 1"""
    from scipy.special import ellipj, ellipk

    m = (1 - k) / (1 + k)
    Om = 2 * ellipk(m) / np.pi
    B = (1 - m) * Om**2 / 2
    sn, _, dn, _ = ellipj(Om * TH, m)

    def mean(S):
        e = np.exp(-4 * B * S)
        return (dn * np.sqrt((1 - m * e) / ((1 - m) * (1 - m * e * sn**2)))).mean()

    return mean, -np.log(m) / 2 / (2 * B)


def mode_factor(path, points):
    """S/S0 and the parts of A(S): 2 ln C, ln |mean of the curvature of the path integral|, -int Re I, -int m1 and the
    length's own change omega^2 int (C^2 - C0^2)/(4 S^2)"""
    from scipy.integrate import cumulative_simpson
    from scipy.optimize import brentq

    import ladder_law_tail as tail

    a, w, Y, c = series(path)
    k = brentq(lambda k: law.power(k) - (Y[0] ** 2).mean() / 4 / w**2, 1e-4, 0.99)
    C0, S0 = closed_length(k)
    flip = lambda f: f[(-np.arange(N)) % N]  # the solver's angle is -omega ln|t|
    integ = lambda f: np.fft.ifft(INV * np.fft.fft(f))

    def exact(S):
        u = 2 * S / w**2
        return flip((u / (u + a)) ** np.arange(len(c)) @ c)

    d = S0 * 1e-3
    D = lambda F, S: (-F(S + 2 * d) + 8 * F(S + d) - 8 * F(S - d) + F(S - 2 * d)) / (12 * d)
    length = lambda S: exact(S).mean()
    g = lambda S: integ(exact(S) - length(S)).real
    m1 = lambda S: ((exact(S) - length(S)) * D(g, S)).mean() / (2 * S)
    rg = lambda S: length(S) / (2 * S) * g(S)
    v1 = lambda S: D(rg, S) + m1(S) - 1j / S
    t = lambda S: -v1(S) * S / length(S)
    h = lambda S: integ(exact(S) * t(S) + 2 * S * v1(S) + 1j)
    S = np.linspace(0.008, 1.45, points) * S0
    q = {n: [] for n in ("C", "C0", "fac", "I", "m1")}
    for s in S:
        C, hs = length(s), h(s)
        swing = tail.swing(k, w, s)
        q["C"].append(C)
        q["C0"].append(C0(s))
        q["fac"].append(np.exp(-w * flip(rg(s)) - swing - flip(hs)).mean())
        q["I"].append(((exact(s) * t(s) ** 2).mean() + (exact(s) * D(h, s)).mean()) / C)
        q["m1"].append(m1(s))
    q = {n: np.array(v) for n, v in q.items()}
    cum = lambda f: cumulative_simpson(f, x=S, initial=0) + f[0] * S[0]
    parts = (
        2 * np.log(q["C"]),
        np.log(np.abs(q["fac"])),
        -cum(q["I"].real),
        -w * cum(q["m1"]),
        w**2 * cum((q["C"] ** 2 - q["C0"] ** 2) / (4 * S**2)),
    )
    return S / S0, parts, np.unwrap(np.angle(q["fac"])) - cum(q["I"].imag)


def readings(n):
    out = {}
    if "readings" in OPT:
        for r in rows(OPT["readings"]):
            if int(r["solution"]) == n:
                out[int(r["J"])] = (float(r["S_over_S0"]), float(r["ln_factor"]), "arms_apart")
    if "log" in OPT:
        with open(OPT["log"]) as f:
            for line in f:
                if line.startswith("solution="):
                    r = dict(x.split("=", 1) for x in line.split())
                    if int(r["solution"]) == n and math.isfinite(float(r["ln_factor"])):
                        out[int(r["J"])] = (float(r["S_over_S0"]), float(r["ln_factor"]), "here")
    return out


def mode(n, state):
    s, parts = mode_factor(state, int(OPT.get("points", 181)))
    old = [list(r.values()) for r in rows(MODE) if int(r["solution"]) != n] if os.path.exists(MODE) else []
    new = []
    for J, (x, lnf, who) in sorted(readings(n).items()):
        p = [float(np.interp(x, s, v)) for v in parts]
        new.append([n, J, who, f"{x:.6f}", f"{lnf:.5f}"] + [f"{v:.5f}" for v in p] + [f"{lnf - sum(p):.5f}"])
        print(f"{n} J={J} S/S0={x:.4f} ln_factor={lnf:.4f} A={sum(p):.4f} left={lnf - sum(p):.4f}")
    save(MODE, ["solution", "J", "read_by", "S_over_S0", "ln_factor", *PARTS, "left"], old + new)


def phi(k):
    a, B = law.shape(k)
    h = math.atanh(k) / 2
    return h, math.sqrt(h) * math.exp(2 * h) * (h / float(B)) ** -1.5


def power():
    src = rows(SOURCE)
    w_ = np.array([float(r["omega"]) for r in src])
    add = np.array([float(r["size_added"]) for r in src])
    turn = np.array([float(r["phase_added"]) for r in src])
    ks = {int(r["solution"]): float(r["k"]) for r in rows(f"{HERE}/data/ladder_law_solutions.csv") if r["k"]}
    sA, parts, _ = mode_factor(OPT["state"], int(OPT.get("points", 181)))
    A = sum(parts)
    last = {}
    for r in sorted(rows(OPT["apart"]), key=lambda r: int(r["J"])):
        last[int(r["solution"])] = r
    out = []
    for r in rows(OPT["zero"]):
        n, w, lnK = int(r["solution"]), float(r["omega"]), float(r["ln_K_0"])
        k = ks.get(n) or math.tanh(2 * w * math.exp(-float(r["ell"])))
        if f"{2 * w / math.atanh(k):.4g}" != f"{math.exp(float(r['ell'])):.4g}":
            k = math.tanh(2 * w * math.exp(-float(r["ell"])))
        h, p = phi(k)
        inside = w >= w_[1] - 1e-3
        d = f"{np.interp(w, w_, add):.4f}" if inside else ""
        q = f"{np.interp(w, w_, turn):.4f}" if inside else ""
        rest = f"{lnK - math.log(w) - math.log(p) - float(d):.4f}" if inside else ""
        t = last[n]
        x = float(t["S_over_S0"])
        beyond = x - sA[-1]
        a = float(np.interp(x, sA, A)) + max(beyond, 0) * (A[-1] - A[-2]) / (sA[-1] - sA[-2])
        lnKm = float(t["ln_factor"]) - a - float(t["size_condition"])
        restm = f"{lnKm - math.log(w) - math.log(p) - float(d):.4f}" if inside else ""
        out.append([n, f"{w:.6f}", f"{k:.6f}", f"{h:.6f}", f"{lnK:.4f}", r["turns_K"], f"{math.log(p):.4f}", d, q, rest,
                    f"{x:.4f}", f"{lnKm:.4f}", restm])
        print(*out[-1])
    save(POWER, "solution,omega,k,h,ln_K,turns_K,ln_Phi,size_added,phase_added,ln_rest,S_over_S0,ln_K_mode,ln_rest_mode".split(","), out)
    for k in (1e-2, 1e-3, 1e-4):
        print(f"ln Phi at k = {k:g}: {math.log(phi(k)[1]):.4f}")
    rest = [float(r[9]) for r in out if r[9]]
    C = float(np.mean(rest))
    m = [float(r[-1]) for r in out if r[-1]]
    print(f"ln_rest: mean {C:.4f} sd {np.std(rest):.4f}; ln_rest_mode: mean {np.mean(m):.4f} sd {np.std(m):.4f}")
    print(f"ln_K_mode - ln_K: {min(float(r[-2]) - float(r[4]) for r in out):.4f} to {max(float(r[-2]) - float(r[4]) for r in out):.4f}")
    for n in (90, 100):
        r = next((x for x in src if int(x["solution"]) == n), None)
        if r:
            w, k = float(r["omega"]), float(r["k"])
            lnK = C + math.log(w) + math.log(phi(k)[1]) + float(r["size_added"])
            print(f"forecast solution {n}: omega {w:.4f} ln|K| {lnK:.4f}")


def check():
    mut = OPT.get("mutate")
    ok = True
    use = [p for p in PARTS if p != {"length": "C2", "factor": "two_ln_C"}.get(mut)]
    left = [float(r["ln_factor"]) - sum(float(r[p]) for p in use) for r in rows(MODE) if r["solution"] == "8"]
    span = max(left) - min(left)
    print(f"mode: {len(left)} readings of solution 8 less A(S): max - min {span:.4f} (bound {SPREAD_MODE})")
    ok &= len(left) >= 5 and span < SPREAD_MODE
    rest = []
    for r in rows(POWER):
        if r["ln_rest"]:
            w = math.log(float(r["omega"]))
            d = float(r["size_added"])
            x = float(r["ln_K"]) - (2 if mut == "power" else 1) * w - float(r["ln_Phi"])
            rest.append(x - (float(np.mean([float(s["size_added"]) for s in rows(SOURCE)])) if mut == "added" else d))
    sd = float(np.std(rest))
    print(f"power: {len(rest)} solutions, mean {np.mean(rest):.4f} sd {sd:.4f} (bound {SPREAD_POWER})")
    ok &= len(rest) >= 4 and sd < SPREAD_POWER
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    if V[:1] == ["mode"] and len(V) == 3:
        mode(int(V[1]), V[2])
    elif V == ["power"] and {"zero", "apart", "state"} <= OPT.keys():
        power()
    elif V == ["check"] and OPT.get("mutate", "power") in ("length", "factor", "power", "added"):
        check()
    else:
        print(__doc__)
        sys.exit(2)
