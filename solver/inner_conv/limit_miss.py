#!/usr/bin/env python3
"""limit_miss.py: what limit_next.py's period law still misses, as a function of k/n and omega, and which term it is (#1326, notes/LIMIT_CURVE_MISS.md).

n = D - 2, x = k/n, omega = 2 pi/Delta, nu = omega^2/n.  The law's two conditions are limit_next.balance: size Re L = a_k and phase Im L/2pi = k + b(omega).  Put a solved omega in them: the phase
condition fixes theta_0 (one root near the law's), and what is left of the size condition there is the size gap.  Where a stored state gives the solution's own theta_0 (L2 of its
center, limit_meas.py's reading), both gaps at that theta_0 are recorded (turns for the phase).  Nothing of limit_next.py or its tables is changed.

    limit_miss.py inputs --refined=refined.csv [--csv=data/limit_miss_inputs.csv]     solved periods of solutions 3 to 11 (hp/data/solutions_all_D.csv) and 15 to 50 (refined.csv) with errors
    limit_miss.py table [--states=DIR] [--csv=data/limit_miss_table.csv]               item 1: one row per period, x from 0.02 to 0.5
    limit_miss.py order [--csv=data/limit_miss_order.csv]                              item 2: fits at fixed x, after the planted test
    limit_miss.py collapse [--csv=data/limit_miss_collapse.csv]                        item 3
    limit_miss.py split --states=DIR [--csv=data/limit_miss_split.csv]                 item 4: the size integral over the state's own C^2(S), S < 0 and S >= 0 apart
    limit_miss.py forecast [--csv=data/limit_miss_forecast.csv]                        item 5
    limit_miss.py check [--mutate=NAME]                                                controls; each NAME exits 1

Data in data/, made by:
    limit_miss_inputs.csv    inputs --refined=<refined.csv of the task> --csv=data/limit_miss_inputs.csv
    limit_miss_table.csv     table --states=<folder of the text states> --csv=data/limit_miss_table.csv
    limit_miss_order.csv     order --csv=data/limit_miss_order.csv
    limit_miss_collapse.csv  collapse --csv=data/limit_miss_collapse.csv
    limit_miss_split.csv     split --states=<folder of the text states> --csv=data/limit_miss_split.csv
    limit_miss_forecast.csv  forecast --csv=data/limit_miss_forecast.csv
Needs numpy, scipy and (for split) limit_center.py's State.  No long double.
"""
import csv
import glob
import math
import os
import re
import sys

import numpy as np
from scipy.optimize import brentq

import limit_next as N

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
MUT = next((a.split("=")[1] for a in sys.argv if a.startswith("--mutate=")), "")
KW = {a[2:].split("=", 1)[0]: a.split("=", 1)[1] for a in sys.argv if a.startswith("--") and "=" in a}
XLO, XHI = 0.02, 0.5
REL_ERR = {15: 1e-5, 20: 2e-5, 30: 3e-5, 40: 4e-5, 50: 6e-5}


def _f(s):
    try: return float(s)
    except ValueError: return None


def inputs(refined, out):
    """solved periods with their own error (absolute, in Delta): the hp table's error column for solutions 3 to 11; for refined.csv the change with more harmonics where there is one (at least 1e-6), else
    REL_ERR[solution] of Delta (the task's 1e-5 to 6e-5, by solution)"""
    rows = []
    for r in csv.DictReader(open(HERE + "../../hp/data/solutions_all_D.csv")):
        k = int(r["solution"])
        if 3 <= k <= 11 and r["best"] == "1" and r["grade"] == "solved" and r["D"] != "inf":
            D, d, e = float(r["D"]), float(r["Delta"]), _f(r["error"])
            if e is not None and XLO <= k / (D - 2) <= XHI: rows.append([k, r["D"], r["Delta"], f"{e:.3g}", "hp/data/solutions_all_D.csv", r["method"]])
    for r in csv.DictReader(open(refined)):
        k = int(r["solution"]); D, d = float(r["D"]), float(r["Delta"]); ch = _f(r["change_with_more_harmonics"])
        if XLO <= k / (D - 2) <= XHI: rows.append([k, r["D"], r["Delta"], f"{max(abs(ch), 1e-6) if ch is not None else REL_ERR[k] * d:.3g}", "refined.csv", f"M{r['M']}" + (" two M" if ch is not None else " one M")])
    f = open(out, "w", newline="") if out else sys.stdout; c = csv.writer(f, lineterminator="\n"); c.writerow(["solution", "D", "Delta", "error", "source", "method"]); c.writerows(rows)
    if out: f.close()


def load_inputs(path=None):
    return [dict(solution=int(r["solution"]), D=float(r["D"]), Delta=float(r["Delta"]), error=float(r["error"]), source=r["source"], method=r["method"]) for r in csv.DictReader(open(path or HERE + "data/limit_miss_inputs.csv"))]


def law_points(rows):
    """{(k, D): (omega_law, theta0_law, Delta_law)} for the rows' periods, by limit_next.periods (D = infinity followed down); rows where the walk ends early are absent"""
    out = {}
    for k in sorted({r["solution"] for r in rows}):
        Ds = sorted({r["D"] for r in rows if r["solution"] == k}); T = N.periods(k, Ds)
        for D in Ds:
            if D in T: out[(k, D)] = T[D]
    return out


YS = np.linspace(-9.0, -0.3, 90)


def scan(w, n, k):
    """balance on the theta_0 grid: (size left, phase left in turns) arrays"""
    v = [N.balance(w, n, math.exp(y)) for y in YS]; return np.array([z.real for z in v]), np.array([z.imag / 2 / math.pi - k for z in v])


def roots(f, y, v, target=0.0):
    out = []
    for lo, hi, a, b in zip(y, y[1:], v, v[1:]):
        if (a - target) * (b - target) < 0: out.append(brentq(f, lo, hi, xtol=1e-12))
    return out


def theta_phase(w, n, k, near=None):
    """theta_0 of the phase condition at omega: the root nearest (in ln theta_0) to `near`, else the one with the least size gap"""
    sz, ph = scan(w, n, k); pl = N.phase_left(w); f = lambda y: N.balance(w, n, math.exp(y)).imag / 2 / math.pi - k - pl; r = roots(f, YS, ph - pl)
    if not r: return None
    if near is None: return math.exp(min(r, key=lambda y: abs(N.balance(w, n, math.exp(y)).real - N.SIZE[k])))
    return math.exp(min(r, key=lambda y: abs(y - math.log(near))))


def gaps(w, n, k, th):
    l = N.balance(w, n, th); return l.real - N.SIZE[k], l.imag / 2 / math.pi - k - N.phase_left(w)


def read_states(folder):
    """{(k, D): path} of the text states in folder, the largest M and J of each; theta_0 and omega by limit_meas.py's reading"""
    best = {}
    for p in glob.glob(folder + "/s*_D*.txt"):
        m = re.match(r"s(\d+)_D([\d.]+)_M(\d+)(?:_J(\d+))?", os.path.basename(p))
        if m:
            k, D, M, J = int(m[1]), float(m[2]), int(m[3]), int(m[4] or 0)
            if (k, D) not in best or (M, J) > best[(k, D)][0]: best[(k, D)] = ((M, J), p)
    return {key: v[1] for key, v in best.items()}


def state_light(path):
    """(omega, theta_0): theta_0 from <y^2> = G'(theta_0), as in limit_meas.py"""
    t = open(path).read(60000).split(); M = int(t[0]); w = float(t[3]); s = sum(float(v) ** 2 for v in t[4:4 + 2 * ((M + 1) // 2)])
    slope = lambda x, h=1e-5: float((N.G(x * (1 + h)) - N.G(x * (1 - h))).real / (2 * x * h))
    return w, brentq(lambda x: slope(x) - 2 * s / w ** 2, 1e-7, 3)


def table(out, states=None):
    rows = load_inputs(KW.get("inputs")); law = law_points(rows); st = read_states(states) if states else {}; lines = []; dropped = 0
    for r in sorted(rows, key=lambda r: (r["solution"], -r["D"])):
        k, D, d = r["solution"], r["D"], r["Delta"]
        if (k, D) not in law: dropped += 1; continue
        n = D - 2; w = 2 * math.pi / d; wl = 2 * math.pi / law[(k, D)]; th_l = theta_phase(wl, n, k); th = theta_phase(w, n, k, th_l)
        if th is None: dropped += 1; continue
        miss = 100 * (law[(k, D)] / d - 1); gs, gp = gaps(w, n, k, th); row = [k, f"{D:g}", f"{k / n:.5f}", f"{d:.10f}", f"{w:.6f}", f"{w * w / n:.5f}", f"{th:.6f}", f"{miss:+.4f}", f"{gs:+.4f}", f"{100 * r['error'] / d:.2g}"]
        s = st.get((k, D))
        if s:
            ws, ts = state_light(s); a, b = gaps(ws, n, k, ts); row += [f"{ts:.6f}", f"{a:+.4f}", f"{b:+.5f}", f"{abs(ws - w) / w:.1e}"]
        else: row += ["", "", "", ""]
        lines.append(row + [r["source"]])
    head = ["solution", "D", "x", "Delta_solved", "omega", "nu", "theta0", "miss_percent", "size_gap", "error_percent", "theta0_state", "size_gap_state", "phase_gap_state_turns", "omega_state_vs_solved", "source"]
    keep = [r for r in lines if float(r[9]) <= 0.1 * abs(float(r[7]))]
    for path, ls in ((out, keep), (out.replace(".csv", "_all.csv") if out else "", lines)):
        f = open(path, "w", newline="") if path else sys.stdout; c = csv.writer(f, lineterminator="\n"); c.writerow(head); c.writerows(ls)
        if path: f.close()
    print(f"{len(lines)} rows, {len(keep)} with the solve's error within a tenth of the miss, {dropped} without a law point (the walk ends early or no phase root)", file=sys.stderr)


if __name__ == "__main__":
    a = [v for v in sys.argv[1:] if not v.startswith("--")]
    if a[:1] == ["inputs"]: inputs(KW["refined"], KW.get("csv", ""))
    elif a[:1] == ["table"]: table(KW.get("csv", ""), KW.get("states"))
    else: sys.exit(__doc__)
