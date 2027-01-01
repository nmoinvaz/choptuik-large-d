#!/usr/bin/env python3
"""flow_shell.py: the reversal as a shell that runs inward, at other D, read from the metric of a flow solution (notes/REVERSAL_FORMULA.md
section 5; flip_shell.py is the same test at D = 4 on stored states; #1326).

    flow_shell.py row TABLE.npz --k=SOLUTION --grid=G2 [--dc=0.02] [--frac=0.2]    TABLE.npz from `flow_rings.py table SOL.txt TABLE.npz`.  Prints one line S (the state) and the lines R (the rays):
                                                             on each outgoing ray (a step s of the flow, clock = s - s0 since the least C = 2m/r^(D-3) = 1 - gb/G on the cone X = 1)
                                                             the place X = r/R of the least C, for the local minima below 1/n^2 + 0.2 (1/n - 1/n^2), n = D - 2 (0.3 at D = 4, flip_shell.py's cut) and X above 0.3 times the place
                                                             of the largest C of the state; the clock runs to the time of that largest C.  The claim is the rays at 1.5 of those core sizes and more
    flow_shell.py table ROWS.txt ... [--out=DIR]                       flow_shell.csv (the rays) and flow_shell_states.csv (one line per state, with the distances from the exact shell, the
                                                             power far inside and the delay)
    flow_shell.py --check [--mutate=speed|clock|data|planted|n]   the power (s+1)/(s-1) of the exact shell, the reader on a planted shell, solution 5 at D = 4 against flip_shell.csv,
                                                             the delays and distances of the D = 4 states; exit 1 on a miss

The exact shell is flip_shell.curve (ln X against the clock).  A distance is ln X of a ray less ln X of the shell at the ray's clock."""
import csv
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "proof")]
import la  # noqa: E402
import flip_shell as fs  # noqa: E402
import flow_rings as fr  # noqa: E402

RAYS, STATES = HERE / "flow_shell.csv", HERE / "flow_shell_states.csv"
RCOLS = ["solution", "D", "grid", "clock", "X", "least_2m_over_r"]
SCOLS = ["solution", "D", "grid", "h", "delay", "X_core", "core_seen", "C_peak", "C_cone_min", "rays", "rays_all", "X_first", "X_last", "median", "max", "break_over_core", "slope", "slope_shell",
         "slope_asym", "lag"]
KW = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
NX = 2500
LX = XX = DL = None


def setgrid(w0):
    global LX, XX, DL
    LX = np.linspace(w0, 0.0, NX)
    XX = np.exp(LX)
    DL = LX[1] - LX[0]


setgrid(fr.W0)
CORES = 1.5
INSIDE = 0.3
TOL = 0.02
FAR = 0.3
MUT = KW.get("mutate", "")


def cut(n):
    return 1 / n**2 + float(KW.get("frac", 0.2)) * (1 / n - 1 / n**2)


def cfun(M):
    def f(s, X):
        G, _, gb, _, _ = M.at(s, X)
        return 1 - gb / G
    return f


def minima(c):
    """interior local minima of c on LX: (ln X, value) with the parabola through three points"""
    i = np.where((c[1:-1] < c[:-2]) & (c[1:-1] <= c[2:]))[0] + 1
    a, b, d = c[i - 1], c[i + 1], c[i]
    den = a - 2 * d + b
    ok = den > 0
    off = np.where(ok, (a - b) / (2 * np.where(ok, den, 1)), 0.0)
    return LX[i] + off * DL, d - np.where(ok, (a - b)**2 / (8 * np.where(ok, den, 1)), 0.0)


def extreme(f, lo, hi, sign):
    """the s in [lo, hi] at which sign * f is least, and f there (bounded Brent)"""
    from scipy.optimize import minimize_scalar
    r = minimize_scalar(lambda s: sign * f(s), bounds=(lo, hi), method="bounded", options=dict(xatol=1e-10))
    return r.x, f(r.x)


def state(path):
    """(D, h, s0, C_cone_min, s_peak, X_core, C_peak, Cfun) of a table: the least C on the cone and the largest C inside it"""
    M = fr.Metric(path)
    setgrid(M.w0)
    C = cfun(M)
    h = M.h
    ss = np.linspace(0, h, 721, endpoint=False)
    dss = h / 720
    cone = np.array([C(s, np.array([1.0]))[0] for s in ss])
    i = int(cone.argmin())
    s0, cmin = extreme(lambda s: C(s, np.array([1.0]))[0], ss[i] - dss, ss[i] + dss, 1)
    top = np.array([C(s, XX).max() for s in ss])
    j = int(top.argmax())
    sp, _ = extreme(lambda s: C(s, XX).max(), ss[j] - dss, ss[j] + dss, -1)
    c = C(sp, XX)
    k = int(c.argmax())
    if 0 < k < NX - 1:
        a, b, d = c[k - 1], c[k], c[k + 1]
        off = (a - d) / (2 * (a - 2 * b + d))
        xcore, cpeak = math.exp(LX[k] + off * DL), b - (a - d)**2 / (8 * (a - 2 * b + d))
    else:
        xcore, cpeak = float(XX[k]), float(c[k])
    return dict(D=M.D, h=h, s0=s0, cmin=cmin, sp=sp, xcore=xcore, cpeak=cpeak, C=C, edge=k in (0, NX - 1))


def rays(C, n, s0, delay, xcore, dc=0.02, thr=None):
    """(clock, X, least C, candidates) of the least C on each outgoing ray from the cone's reversal to the delay"""
    thr = cut(n) if thr is None else thr
    out = []
    for j in range(int(delay / dc) + 1):
        t = j * dc
        lx, v = minima(C(s0 + t, XX))
        ok = (v < thr) & (np.exp(lx) > INSIDE * xcore)
        if ok.any():
            q = int(np.flatnonzero(ok)[v[ok].argmin()])
            out.append((t, math.exp(lx[q]), float(v[q]), int(ok.sum())))
    return out


def row():
    st = state(ARGS[1])
    n = st["D"] - 2
    delay = (st["sp"] - st["s0"]) % st["h"]
    R = rays(st["C"], n, st["s0"], delay, st["xcore"], float(KW.get("dc", 0.02)))
    k, g = KW["k"], KW.get("grid", "G?")
    print(f"S,{k},{st['D']:.10g},{g},{st['h']:.12f},{delay:.6f},{st['xcore']:.6e},{int(not st['edge'])},{st['cpeak']:.8f},{st['cmin']:.8f}")
    for t, x, v, m in R:
        print(f"R,{k},{st['D']:.10g},{g},{t:.5f},{x:.8f},{v:.6f},{m}")


def shell_clock(lnx, n):
    """the clock at which the exact shell is at ln X = lnx (lnx <= 0)"""
    lo, hi = 0.0, 200.0
    for _ in range(90):
        m = (lo + hi) / 2
        lo, hi = (m, hi) if fs.curve(m, n) > lnx else (lo, m)
    return (lo + hi) / 2


def summary(R, S, mut=MUT):
    """the distances of the rays from the exact shell: those at 1.5 core sizes and more (the claim) and where the miss first passes TOL, in core sizes, and the slopes of ln X in the clock
    of the claim's rays with X <= FAR, the data and the exact shell over the same clocks, and the lag of the largest C behind the shell"""
    n = float(S["D"]) - 2 + (1.0 if mut == "n" else 0.0)
    xc = float(S["X_core"])
    s = None if mut != "speed" else 1.9
    sh = lambda t: fs.curve(t + (0.05 if mut == "clock" else 0.0), n, s)
    t = np.array([r[0] for r in R])
    x = np.array([r[1] for r in R]) * (1.05 if mut == "data" else 1.0)
    miss = np.log(x) - np.array([sh(a) for a in t])
    claim = x >= CORES * xc
    far = claim & (x <= FAR)
    sl = slsh = float("nan")
    if far.sum() >= 6:
        sl = -float(la.polyfit(t[far], np.log(x[far]), 1)[0])
        slsh = -float(la.polyfit(t[far], np.array([sh(a) for a in t[far]]), 1)[0])
    q = math.sqrt(n + 1)
    over = np.flatnonzero(np.abs(miss) > TOL)
    lag = float(S["delay"]) - shell_clock(math.log(xc), n) if int(S.get("core_seen", 1)) else float("nan")
    out = dict(rays=int(claim.sum()), all=len(R), brk=float(x[over[0]] / xc) if len(over) else float("nan"), slope=sl, slope_shell=slsh, asym=(q + 1) / (q - 1), lag=lag, miss=miss)
    if claim.any():
        out.update(X_first=float(x[claim][0]), X_last=float(x[claim][-1]), median=float(np.median(np.abs(miss[claim]))), max=float(np.abs(miss[claim]).max()))
    else:
        out.update(X_first=float("nan"), X_last=float("nan"), median=float("nan"), max=float("nan"))
    return out


def table():
    R, S = {}, {}
    for f in ARGS[1:]:
        for line in open(f):
            p = line.strip().split(",")
            if p[0] == "R":
                R.setdefault(tuple(p[1:4]), []).append(p[4:7])
            elif p[0] == "S":
                S[tuple(p[1:4])] = p[4:]
    order = sorted(S, key=lambda k: (int(k[0]), float(k[1]), k[2]))
    f4 = lambda v: "" if v != v else f"{v:.4f}"
    f5 = lambda v: "" if v != v else f"{v:.5f}"
    out = Path(KW.get("out", HERE))
    with open(out / RAYS.name, "w", newline="") as fr_, open(out / STATES.name, "w", newline="") as fs_:
        wr, ws = csv.writer(fr_, lineterminator="\n"), csv.writer(fs_, lineterminator="\n")
        wr.writerow(RCOLS)
        ws.writerow(SCOLS)
        for key in order:
            h, delay, xcore, seen, cpeak, cmin = S[key]
            rows = [(float(a), float(b), float(c)) for a, b, c in R.get(key, [])]
            for a, b, c in rows:
                wr.writerow([*key, f"{a:.5f}", f"{b:.8f}", f"{c:.6f}"])
            m = summary(rows, dict(D=key[1], delay=delay, X_core=xcore, core_seen=seen))
            ws.writerow([*key, h, delay, xcore, seen, cpeak, cmin, m["rays"], m["all"], f4(m["X_first"]), f5(m["X_last"]), f5(m["median"]), f5(m["max"]), f4(m["brk"]),
                         f4(m["slope"]), f4(m["slope_shell"]), f4(m["asym"]), f4(m["lag"])])
    print(f"{len(order)} states, {sum(len(v) for v in R.values())} rays")


def check():
    import statistics as st
    bad = 0

    def say(name, ok, text):
        nonlocal bad
        bad += not ok
        print("ok  " if ok else "FAIL", name + ":", text)

    for D in (3.5, 4, 5, 6, 7):
        q = math.sqrt(D - 1)
        p = -(fs.curve(9, D - 2) - fs.curve(8, D - 2, 1.9 if MUT == "speed" else None))
        say(f"power at D = {D}", abs(p / ((q + 1) / (q - 1)) - 1) < 1e-5, f"{p:.5f}, (s+1)/(s-1) = {(q + 1) / (q - 1):.5f}")
    for D in (3.5, 4, 7):
        n = D - 2
        sh = lambda t: fs.curve(t, n, 1.9 if MUT == "planted" else None)
        C = lambda s, X: 1 / n - (1 / n - 1 / n**2) * np.exp(-(np.log(X) - sh(s))**2 / (2 * 0.3**2))
        R = rays(C, n, 0.0, 2.0, 1e-4)
        m = max(abs(math.log(x) - fs.curve(t, n)) for t, x, _, _ in R)
        say(f"planted shell at D = {D}", m < 1e-3, f"{len(R)} rays, largest miss in ln X {m:.1e}")
    ref = [(float(r["clock"]), float(r["X"])) for r in csv.DictReader(open(HERE / "flip_shell.csv")) if r["solution"] == "5"]
    mine = [(float(r["clock"]), float(r["X"]) * (1.05 if MUT == "data" else 1)) for r in csv.DictReader(open(RAYS)) if (r["solution"], r["D"]) == ("5", "4") and r["grid"] == "G3"]
    t, x = np.array([a for a, _ in mine]), np.log([b for _, b in mine])
    off = [abs(math.log(b) - float(np.interp(a, t + (0.05 if MUT == "clock" else 0), x))) for a, b in ref if len(t) and t[0] < a < t[-1]]
    say("stage 1, solution 5 at D 4 against flip_shell.csv", len(off) > 20 and max(off) < 1e-3, f"{len(off)} rows, largest miss in ln X {max(off, default=float('nan')):.1e}")
    S = {(r["solution"], r["D"], r["grid"]): r for r in csv.DictReader(open(STATES))}
    for k, d in (("3", 2.405), ("4", 2.735), ("5", 3.054), ("6", 3.368)):
        r = [v for (a, b, _), v in S.items() if (a, b) == (k, "4")][0]
        say(f"delay of solution {k} at D 4", abs(float(r["delay"]) - d + (0.02 if MUT == "clock" else 0)) < 1e-2, f"{float(r['delay']):.4f}, noted {d}")
    R = {}
    for x in csv.DictReader(open(RAYS)):
        R.setdefault((x["solution"], x["D"], x["grid"]), []).append((float(x["clock"]), float(x["X"])))
    for key, r in S.items():
        if key[1] != "4" or not R.get(key):
            continue
        m = summary(R[key], r)
        say(f"solution {key[0]} at D 4 ({key[2]}) within 2 %", m["max"] < 0.02, f"{m['rays']} rays, median {m['median']:.4f}, largest {m['max']:.4f}")
    print("PASS" if not bad else f"FAIL: {bad}")
    return bad


if __name__ == "__main__":
    sys.exit(check() if "--check" in sys.argv else {"row": row, "table": table}.get(ARGS[0] if ARGS else "", lambda: print(__doc__))())
