#!/usr/bin/env python3
"""The two laws read off the far and near parts of the echoing solutions at D = infinity, against what can be derived (#1326).

mode N STATE [--readings=CSV] [--log=FILE] [--points=181]
    the derived mode factor A(S) of a disturbance on the exact center of the state, A(0) = 0, at the S/S0 of each reading of
    ln_factor at solution N: data/sqrtlaw_mode.csv, with left = ln_factor - A, left_sqrt = ln_factor - 0.9055 sqrt(S/S0)
    and coefficient = the change of A over that of sqrt(S/S0) from the row before.  CSV is data/ladder_arms_apart.csv of notes/ARMS_APART.md, FILE the
    printed rows of arms_apart.py
power --zero=CSV --apart=CSV --state=STATE
    ln|K| - ln omega - size_added at the solutions: data/sqrtlaw_power.csv.  The CSVs are data/ladder_arms_zero.csv and
    data/ladder_arms_apart.csv, size_added is from data/ladder_law_source.csv.  ln_K takes 0.9055 sqrt(S/S0) off the
    readings; ln_K_mode takes the reading of the largest J less A(S) of the state (one solution's A for all)
table STATE... --readings=CSV --zero=CSV [--log=FILE] [--points=181]
    ln_factor less A(S) of each state's own center, over the readings at its omega: data/sqrtlaw_table.csv.  shift is
    that less ln_tau_0 of data/ladder_arms_zero.csv, which takes 0.9055 sqrt(S/S0) off
turn [--points=400]
    the slope of the mode factor's terms in ln(S + S0), near S = -S0, on the closed form's center: data/sqrtlaw_turn.csv
check [--mutate=length|factor|power|added|place]
    A(S) takes solution 8's readings to one number, what is left of ln|K| after omega and size_added is one number, and
    the shift from the square root is the same at solutions 12 and up (place takes solution 8's A for all of them);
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
sys.path.insert(0, os.path.join(HERE, "..", "proof"))

import numpy as np  # noqa: E402

import la  # noqa: E402
import ladder_law as law  # noqa: E402

MODE, POWER, TURN, TABLE = (f"{HERE}/data/sqrtlaw_{n}.csv" for n in ("mode", "power", "turn", "table"))
SOURCE = f"{HERE}/data/ladder_law_source.csv"
N = 256
TH, MU = 2 * np.pi * np.arange(N) / N, np.fft.fftfreq(N, 1 / N)
INV = np.where(MU == 0, 0, 1 / (1j * np.where(MU == 0, 1, MU)))
PARTS = ("two_ln_C", "ln_curvature", "minus_I", "minus_m1", "C2")
SPREAD_MODE, SPREAD_POWER, SPREAD_SHIFT = 0.025, 0.05, 0.025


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


def closed(k):
    """c at the angles TH on the closed form's center, as a function of S at omega = 1, and S0"""
    from scipy.special import ellipj, ellipk

    m = (1 - k) / (1 + k)
    Om = 2 * ellipk(m) / np.pi
    B = (1 - m) * Om**2 / 2
    sn, _, dn, _ = ellipj(Om * TH, m)

    def c(S):
        e = np.exp(-4 * B * S)
        return dn * np.sqrt((1 - m * e) / ((1 - m) * (1 - m * e * sn**2)))

    return c, -np.log(m) / 2 / (2 * B)


def transport(exact, d):
    """for c(S) at the angles: its mean, the path integral's first term rg, m1, t and h, with S-derivatives of step d"""
    integ = lambda f: np.fft.ifft(INV * np.fft.fft(f))
    D = lambda F, S: (-F(S + 2 * d) + 8 * F(S + d) - 8 * F(S - d) + F(S - 2 * d)) / (12 * d)
    length = lambda S: exact(S).mean()
    g = lambda S: integ(exact(S) - length(S)).real
    m1 = lambda S: ((exact(S) - length(S)) * D(g, S)).mean() / (2 * S)
    rg = lambda S: length(S) / (2 * S) * g(S)
    v1 = lambda S: D(rg, S) + m1(S) - 1j / S
    t = lambda S: -v1(S) * S / length(S)
    h = lambda S: integ(exact(S) * t(S) + 2 * S * v1(S) + 1j)
    I = lambda S: ((exact(S) * t(S) ** 2).mean() + (exact(S) * D(h, S)).mean()) / length(S)
    return length, rg, m1, h, I


def mode_factor(path, points):
    """S/S0 and the parts of A(S): 2 ln C, ln |mean of the curvature of the path integral|, -int Re I, -int m1 and the
    length's own change omega^2 int (C^2 - C0^2)/(4 S^2)"""
    from scipy.integrate import cumulative_simpson
    from scipy.optimize import brentq

    import ladder_law_tail as tail

    a, w, Y, c = series(path)
    k = brentq(lambda k: law.power(k) - (Y[0] ** 2).mean() / 4 / w**2, 1e-4, 0.99)
    C0, S0 = closed(k)
    flip = lambda f: f[(-np.arange(N)) % N]  # the solver's angle is -omega ln|t|

    def exact(S):
        u = 2 * S / w**2
        return flip((u / (u + a)) ** np.arange(len(c)) @ c)

    length, rg, m1, h, I = transport(exact, S0 * 1e-3)
    S = np.linspace(0.008, 1.45, points) * S0
    q = {n: [] for n in ("C", "C0", "fac", "I", "m1")}
    for s in S:
        C, hs = length(s), h(s)
        swing = tail.swing(k, w, s)
        q["C"].append(C)
        q["C0"].append(C0(s).mean())
        q["fac"].append(np.exp(-w * flip(rg(s)) - swing - flip(hs)).mean())
        q["I"].append(I(s))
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


def readings(n=None, omega=0.0):
    """the readings of ln_factor at solution n, or at omega, by J: the last one given of each J counts"""
    found = rows(OPT["readings"]) if "readings" in OPT else []
    for r in found:
        r["read_by"] = "arms_apart"
    if "log" in OPT:
        with open(OPT["log"]) as f:
            for line in f:
                if line.startswith("solution="):
                    r = dict(x.split("=", 1) for x in line.split())
                    found.append(r | {"read_by": "here"})
    near = lambda r: int(r["solution"]) == n if n else abs(float(r["omega"]) - omega) < 1e-3
    return {int(r["J"]): r for r in found if near(r) and math.isfinite(float(r["ln_factor"]))}


def mode(n, state):
    s, parts, _ = mode_factor(state, int(OPT.get("points", 181)))
    old = [list(r.values()) for r in rows(MODE) if int(r["solution"]) != n] if os.path.exists(MODE) else []
    new, last = [], None
    for J, r in sorted(readings(n).items()):
        x, lnf, who = float(r["S_over_S0"]), float(r["ln_factor"]), r["read_by"]
        p = [float(np.interp(x, s, v)) for v in parts]
        A, root = sum(p), math.sqrt(x)
        coefficient = f"{(A - last[0]) / (root - last[1]):.4f}" if last else ""
        last = A, root
        new.append([n, J, who, f"{x:.6f}", f"{lnf:.5f}"] + [f"{v:.5f}" for v in p])
        new[-1] += [f"{lnf - A:.5f}", f"{lnf - 0.9055 * root:.5f}", coefficient]
        print(f"{n} J={J} S/S0={x:.4f} ln_factor={lnf:.4f} A={A:.4f} left={lnf - A:.4f} dA/dsqrt={coefficient}")
    save(MODE, ["solution", "J", "read_by", "S_over_S0", "ln_factor", *PARTS, "left", "left_sqrt", "coefficient"], old + new)


def omega_alone(ws, y):
    """ln|K| as a form in omega alone with two constants, at two leading powers"""
    for lead, power_ in ((1.5, 1), (2.0, 2)):
        x = np.array([np.ones_like(ws), ws**-power_]).T
        c = np.array(la.lstsq(x, y - lead * np.log(ws))[0])
        res = x @ c - y + lead * np.log(ws)
        print(f"omega alone: ln_K = {lead} ln omega + {c[0]:.4f} + ({c[1]:.3f})/omega^{power_}, "
              f"rms {np.sqrt(np.mean(res**2)):.4f} over {len(ws)}, largest {abs(res).max():.4f}")


def table(states):
    """each state's readings less the mode factor of its own center: ln|tau|, ln|K| and the angle of K at S to 0"""
    out, old = [], {int(r["solution"]): float(r["ln_tau_0"]) for r in rows(OPT["zero"])}
    for path in states:
        with open(path) as f:
            w = float(f.read().split()[3])
        got = [r for _, r in sorted(readings(omega=w).items())]
        if not got:
            sys.exit(f"{path}: no reading at omega {w}")
        s, parts, phase = mode_factor(path, int(OPT.get("points", 181)))
        x, lnf, size, turns = (
            np.array([float(r[c]) for r in got]) for c in ("S_over_S0", "ln_factor", "size_condition", "turns_of_K")
        )
        if x.max() > s[-1]:
            sys.exit(f"{path}: a reading at S/S0 {x.max()} is beyond {s[-1]}")
        A, ph = np.interp(x, s, sum(parts)), np.interp(x, s, phase) / 2 / np.pi
        tau = lnf - A
        spread = np.ptp(tau) if len(got) > 1 else float(got[0]["spread_ln"])
        row = [int(got[0]["solution"]), f"{w:.6f}", f"{float(got[0]['l']):.6f}", path.rsplit("/", 1)[-1], len(got)]
        row += [f"{v:.4f}" for v in (x.min(), x.max(), A[0], tau.mean(), spread, (tau - size).mean())]
        row += [f"{(turns - ph).mean():.5f}", f"{ph[np.argmax(abs(ph))]:.5f}"]
        n = int(got[0]["solution"])
        row += [f"{old[n]:.4f}", f"{tau.mean() - old[n]:.4f}"] if n in old else ["", ""]
        out.append(row)
        print(*row)
    head = "solution,omega,l,state,readings,S_over_S0_min,S_over_S0_max,A,ln_tau_0,spread,ln_K_0,turns_K_0,turns_mode,ln_tau_0_sqrt,shift"
    out.sort(key=lambda r: r[0])
    save(TABLE, head.split(","), out)
    for name, i in (("shift", 14), ("turns_K_0", 11)):
        v = [float(r[i]) for r in out if r[i]]
        print(f"{name}: {min(v):.4f} to {max(v):.4f}")
    omega_alone(*(np.array([float(r[i]) for r in out]) for i in (1, 10)))


def power():
    src = rows(SOURCE)
    w_ = np.array([float(r["omega"]) for r in src])
    add = np.array([float(r["size_added"]) for r in src])
    sA, parts, _ = mode_factor(OPT["state"], int(OPT.get("points", 181)))
    A = sum(parts)
    last = {}
    for r in sorted(rows(OPT["apart"]), key=lambda r: int(r["J"])):
        last[int(r["solution"])] = r
    out = []
    for r in rows(OPT["zero"]):
        n, w, lnK = int(r["solution"]), float(r["omega"]), float(r["ln_K_0"])
        t = last[n]
        x = float(t["S_over_S0"])
        a = float(np.interp(x, sA, A)) + max(x - sA[-1], 0) * (A[-1] - A[-2]) / (sA[-1] - sA[-2])
        lnKm = float(t["ln_factor"]) - a - float(t["size_condition"])
        d, rest, restm = "", "", ""
        if w >= w_[1] - 1e-3:
            added = float(np.interp(w, w_, add))
            d, rest, restm = (f"{v:.4f}" for v in (added, lnK - math.log(w) - added, lnKm - math.log(w) - added))
        out.append([n, f"{w:.6f}", f"{lnK:.4f}", r["turns_K"], d, rest, f"{x:.4f}", f"{lnKm:.4f}", restm])
        print(*out[-1])
    save(POWER, "solution,omega,ln_K,turns_K,size_added,ln_rest,S_over_S0,ln_K_mode,ln_rest_mode".split(","), out)
    C = float(np.mean([float(r[5]) for r in out if r[5]]))
    for name, i in (("ln_rest", 5), ("ln_rest_mode", 8)):
        v = [float(r[i]) for r in out if r[i]]
        print(f"{name}: mean {np.mean(v):.4f} sd {np.std(v):.4f} over {len(v)} solutions")
    omega_alone(*(np.array([float(r[i]) for r in out if r[5]]) for i in (1, 2)))
    shift = [float(r[7]) - float(r[2]) for r in out]
    print(f"ln_K_mode - ln_K: {min(shift):.4f} to {max(shift):.4f}")
    for n in (90, 100):
        r = next((x for x in src if int(x["solution"]) == n), None)
        if r:
            w = float(r["omega"])
            print(f"forecast solution {n}: omega {w:.4f} ln|K| {C + math.log(w) + float(r['size_added']):.4f}")


def turn():
    from scipy.integrate import cumulative_trapezoid

    points, out = int(OPT.get("points", 400)), []
    for n in (8, 50):
        r = next(x for x in rows(f"{HERE}/data/ladder_law_solutions.csv") if int(x["solution"]) == n)
        c, S0 = closed(float(r["k"]))
        y = S0 * np.exp(np.linspace(np.log(0.008), np.log(0.995), points))
        t, terms = np.log(y), {"two_ln_C": [], "ln_curvature": [], "I": []}
        for yy in y:
            S, d = yy - S0, min(yy, S0) * 2e-3
            S = 5 * d if abs(S) < 5 * d else S  # 1/S in m1 and t
            length, _, _, h, I = transport(c, d)
            terms["two_ln_C"].append(2 * np.log(length(S)))
            terms["ln_curvature"].append(np.log(abs(np.exp(-h(S)).mean())))
            terms["I"].append(I(S).real)
        cum = cumulative_trapezoid(np.array(terms.pop("I")) * y, t, initial=0)
        terms["minus_I"] = cum[-1] - cum
        for q in (0.5, 0.2, 0.1, 0.05, 0.025, 0.012):
            at = np.log(q * S0) + np.array([-1, 1]) * np.log(1.15)
            slope = [float(np.diff(np.interp(at, t, v))[0] / np.diff(at)[0]) for v in terms.values()]
            out.append([n, q] + [f"{v:.3f}" for v in slope] + [f"{sum(slope):.3f}"])
            print(*out[-1])
    save(TURN, ["solution", "y_over_S0", *terms, "sum"], out)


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
            x = float(r["ln_K"]) - (2 if mut == "power" else 1) * w
            rest.append(x - (float(np.mean([float(s["size_added"]) for s in rows(SOURCE)])) if mut == "added" else d))
    sd = float(np.std(rest))
    print(f"power: {len(rest)} solutions, mean {np.mean(rest):.4f} sd {sd:.4f} (bound {SPREAD_POWER})")
    ok &= len(rest) >= 4 and sd < SPREAD_POWER
    t = rows(TABLE)
    one = float(t[0]["A"])
    shift = [float(r["shift"]) + (float(r["A"]) - one if mut == "place" else 0) for r in t[1:] if r["shift"]]
    print(f"table: {len(shift)} solutions, shift {min(shift):.4f} to {max(shift):.4f} (bound {SPREAD_SHIFT})")
    ok &= len(shift) >= 6 and max(shift) - min(shift) < SPREAD_SHIFT
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    if V[:1] == ["mode"] and len(V) == 3:
        mode(int(V[1]), V[2])
    elif V[:1] == ["table"] and len(V) > 1:
        table(V[1:])
    elif V == ["power"] and {"zero", "apart", "state"} <= OPT.keys():
        power()
    elif V == ["turn"]:
        turn()
    elif V == ["check"] and OPT.get("mutate", "power") in ("length", "factor", "power", "added", "place"):
        check()
    else:
        print(__doc__)
        sys.exit(2)
