#!/usr/bin/env python3
"""The delay of the strongest gravity in the core, three leads tried with nothing fitted (notes/DELAY_FORMULA.md, #1326).

The strongest gravity in the core (largest C = 2m/r^(D-3)) comes a lag after the shell of the reversal has reached the core
radius: lag = delay - shell_clock(ln X_core) (flow_shell.py, relation R238). The lag is 1.29, 1.29, 1.23, 1.25 at D 3.5, 4, 5, 6.

  family  [--mutate=n]            C_max of the regular self-similar solution of rate k, against k, at D 3.5, 4, 5, 6 (reversal_core.orbit)
  events  --tab=DIR [--mutate=]   per state: F of the center (flat-core relation, F = T/r_c) at the shell's arrival, at the peak and at
                                  its maximum; C_max of the self-similar family at those F; the time from F's maximum to the peak
  ray     --tab=DIR [--mutate=sign]  lead 3: the ingoing light ray from the shell's place at arrival to the center, in clock
  iso     [--mutate=]             lead 2: center_flip's isolated bounce (core of rate s meets the exact reversal at ln r = L), its turnaround
  score                           each lead against the lag table, bar 0.05 (forecast in the report), prints the table
  check   [--tab=DIR] [--mutate=n|sign|scale]  planted truth for family, ray and F (and F against reversal_core.csv with --tab)

`events`, `ray`, `iso` and `family` write their rows into delay_core.csv (columns table,D,solution,label,name,value) and keep the others.
DIR holds the metric tables s<solution>_<D>_<grid>.npz of flow_shell_states.csv. Rebuild them with tables.sh of the raw folder:
  git -C ../choptuik-large-d-raw2 archive <commit> I1326-shellD-dh370 | tar -x -C DIR0   (then run DIR0/I1326-shellD-dh370/tables.sh)
Float64. Needs numpy, scipy.
"""
import csv
import math
import os
import sys

import numpy as np
from scipy.integrate import solve_ivp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, "..", "proof")]
import center_flip as cf  # noqa: E402
import center_flow as cfl  # noqa: E402
import flip_shell as fs  # noqa: E402
import flow_rings as fr  # noqa: E402
import flow_shell as fsh  # noqa: E402
import reversal_core as rc  # noqa: E402

KW = {}
for a in sys.argv[1:]:
    if a.startswith("--"):
        k, _, v = a[2:].partition("=")
        KW[k] = v
MUT = KW.get("mutate")
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
OUT = os.path.join(HERE, "delay_core.csv")
BAR = 0.05
XFLAT = 0.0008
FLOOR = 2.5e-3


def save(table, rows):
    keep = list(csv.reader(open(OUT))) if os.path.exists(OUT) else [["table", "D", "solution", "label", "name", "value"]]
    keep = [r for r in keep if r and (r[0] != table or r[0] == "table")]
    keep += [[table] + [f"{v:.9g}" if isinstance(v, float) else str(v) for v in r] for r in rows]
    with open(OUT, "w", newline="") as fh:
        csv.writer(fh, lineterminator="\n").writerows(keep)


def rows_of(table):
    return [r for r in csv.DictReader(open(OUT)) if r["table"] == table]


def verdict(ok, text):
    print(("PASS " if ok else "FAIL ") + text)
    return bool(ok)


# ---------------------------------------------------------------------------------------------------- the self-similar family

def cfam(n, k):
    """largest C of the regular self-similar solution of rate k, and ln(r/T_u) where it is"""
    _, s, q1, q2 = rc.member(n, k)
    y = k * (q1 + q2) - q1 * q2
    C = y / (n - 1 + y)
    j = int(np.argmax(C))
    return float(C[j]), float(s[j]), float(C[-1])


def family():
    rows = []
    for D in (3.5, 4.0, 5.0, 6.0):
        n = D - 2
        nn = n + 0.1 if MUT == "n" else n
        for k in (1.2, 1.6, 2.0, 3.0, 4.5, 6.0, 10.0, 20.0, 40.0, 80.0):
            c, at, end = cfam(nn, k)
            rows.append((D, "", "", f"k={k}", c))
            print(f"D {D} n {n:.2f} 1/n {1 / n:.5f} rate {k:5.2f} C_max {c:.5f} at ln(r/T) {at:.3f}  C at the far end {end:.5f}")
    if MUT is None:
        save("family", rows)


# ---------------------------------------------------------------------------------------------------- the states

def states(tab):
    """(label, row of flow_shell_states.csv) for the states with a lag, each (solution, D) once"""
    seen, out = set(), []
    for r in csv.DictReader(open(os.path.join(HERE, "flow_shell_states.csv"))):
        key = (r["solution"], r["D"])
        lab = f"s{r['solution']}_{r['D']}_{r['grid']}"
        if not r["lag"] or int(r["core_seen"]) != 1 or key in seen or not os.path.exists(os.path.join(tab, lab + ".npz")):
            continue
        seen.add(key)
        out.append((lab, r))
    return out


def center_rate(M, C, s0, h, ns=720):
    """F = T/r_c at the clock s0 + t, t on a grid: r_c from the flat core C = (r/(s r_c))^2, T from the periodic g1 (notes/DELAY_FORMULA.md 2)"""
    n = M.n
    sq = math.sqrt(n + 1)
    ds = h / ns
    ff = np.arange(0, 2 * h, ds)
    g1 = np.array([float(np.ravel(M.at(x % h, np.array([1.0]))[4])[0]) for x in ff])
    f = 2 * np.exp(-ff) / g1
    Tn = np.array([np.trapezoid(f[i:i + ns + 1], dx=ds) / (1 - math.exp(-h)) for i in range(ns)])
    ts = np.arange(0, h, ds)
    xs = np.array([XFLAT])
    F = np.empty(ts.size)
    for k, t in enumerate(ts):
        s = s0 + t
        Tv = Tn[int(round((s % h) / ds)) % ns] * math.exp(-(s - (s % h)))
        F[k] = Tv * sq * math.sqrt(max(float(np.ravel(C(s, xs))[0]), 1e-30)) / (XFLAT * math.exp(-s))
    return ts, F


def events(tab):
    rows = []
    for lab, r in states(tab):
        path = os.path.join(tab, lab + ".npz")
        M = fr.Metric(path)
        fsh.setgrid(M.w0)
        C = fsh.cfun(M)
        st = fsh.state(path)
        D, h, n = float(r["D"]), M.h, M.n
        lag, delay = float(r["lag"]), float(r["delay"])
        arr = delay - lag
        ts, F = center_rate(M, C, st["s0"], h)
        if MUT == "scale":
            F = F * 1.05
        w = (ts >= arr) & (ts < min(delay + 1.0, h - 0.05))
        j = np.where(w)[0][int(np.argmax(F[w]))]
        edge = int(j == np.where(w)[0][-1])
        Fa, Fp, Fm = (float(np.interp(t, ts, F)) for t in (arr, delay, ts[j]))
        cp = float(r["C_peak"])
        ca, cb = cfam(n, round(Fp, 3))[0], cfam(n, round(Fm, 3))[0]
        for name, v in (("lag", lag), ("arrival", arr), ("peak", delay), ("F_arrival", Fa), ("F_peak", Fp), ("F_max", Fm), ("t_Fmax", float(ts[j])),
                        ("Fmax_at_window_edge", edge), ("C_peak", cp), ("Cfam_Fpeak", ca), ("Cfam_Fmax", cb), ("X_core", float(r["X_core"])), ("h", h)):
            rows.append((D, r["solution"], lab, name, v))
        print(f"{lab:14s} D {D:<4} lag {lag:.4f} arrival {arr:.3f} peak {delay:.3f}  F {Fa:.2f} -> {Fp:.2f} (max {Fm:.2f} at {ts[j]:.3f}{'*' if edge else ''})"
              f"  peak - t(F max) {delay - ts[j]:+.3f}  C_peak {cp:.5f} vs family at F(peak) {ca:.5f}, at F max {cb:.5f}", flush=True)
    if MUT is None:
        save("events", rows)


# ---------------------------------------------------------------------------------------------------- lead 3: the ray

def ray_time(ratio, x0, s0, smax=6.0):
    """clock from (s0, x0) to the center along the ingoing ray dX/ds = X - gb/g1; ratio(s, X) = gb/g1. Ends on the floor with gb/g1 held
    at its floor value below it (it is flat there: the center's G/g1). nan when the floor is not reached within smax."""
    sign = -1.0 if MUT == "sign" else 1.0

    def rhs(s, y):
        return [y[0] - sign * ratio(s, max(y[0], FLOOR))]

    hit = lambda s, y: y[0] - FLOOR
    hit.terminal = True
    sol = solve_ivp(rhs, (s0, s0 + smax), [x0], events=hit, rtol=1e-9, atol=1e-12, max_step=0.02)
    if sol.status != 1:
        return float("nan")
    se, xe = sol.t[-1], sol.y[0][-1]
    tail = ratio(se, FLOOR)
    return se - s0 + math.log(tail / (tail - xe))


def ray(tab):
    rows = []
    for lab, r in states(tab):
        path = os.path.join(tab, lab + ".npz")
        M = fr.Metric(path)
        fsh.setgrid(M.w0)
        st = fsh.state(path)
        h = M.h
        lag, delay = float(r["lag"]), float(r["delay"])
        sa = st["s0"] + delay - lag
        xc = float(st["xcore"])
        if xc < 1.1 * FLOOR:
            print(f"{lab}: X_core {xc:.4f} is under the table's floor, skipped")
            continue

        def ratio(s, X):
            _, _, gb, _, g1 = M.at(s % h, np.array([X]))
            return float(np.ravel(gb)[0] / np.ravel(g1)[0])

        ds = ray_time(ratio, xc, sa)
        print(f"{lab:14s} D {r['D']:<4} lag {lag:.4f} X_core {xc:.4f} ray to the center {ds:.4f}  ratio {ds / lag:.3f}", flush=True)
        for name, v in (("lag", lag), ("X_core", xc), ("ray_clock", ds)):
            rows.append((float(r["D"]), r["solution"], lab, name, v))
    if MUT is None:
        save("ray", rows)


# ---------------------------------------------------------------------------------------------------- lead 2: the isolated bounce

def clock(lnx, n):
    lo, hi = 0.0, 300.0
    for _ in range(100):
        m = (lo + hi) / 2
        lo, hi = (m, hi) if fs.curve(m, n) > lnx else (lo, m)
    return (lo + hi) / 2


def isolated(D, L, k=None):
    n, s = D - 2, math.sqrt(D - 1)
    k = k or s
    q = cf.core_table(n, k, L + 2)
    H, R = cf.from_q(n, lambda x: q(x) + 1 + cf.reversal_q(n, x - L), L + 2.0)
    e = cfl.Evolution(n, H, R, N=20, rtol=1e-12)
    R0 = e.R
    shell_x = -(math.log(s / math.sqrt(n)) - s * math.atanh(1 / s)) / n
    l0 = clock(L + shell_x - math.log(R0), n)
    out = []
    while True:
        r = e.run(e.u + 0.05 / max(abs(e.omega()), 1e-9))
        _, G, Gb = e.g.terms(e.H)
        Cc = 1 - Gb / G
        X = e.g.X
        m = X < 0.9
        j = int(np.where(m, Cc, -1).argmax())
        out.append((l0 + math.log(R0 / e.R), e.omega(), Cc[j], X[j]))
        if r != "done" or len(out) > 4000 or (e.omega() < 0 and out[-1][0] > l0 + 5):
            break
    a = np.array(out)
    j = int(a[:, 1].argmax())
    return n, a[j, 1], a[j, 0], a[j, 2], a[j, 3], a[j, 0] - clock(math.log(a[j, 3]), n)


def iso():
    rows = []
    for D in (3.5, 4.0, 5.0, 6.0):
        for L in (0.8, 1.15, 1.5, 2.0):
            _, om, cl, Cc, X, lag = isolated(D, L)
            if Cc < 0.01 or lag > 10:
                print(f"D {D} L {L}: the run left the grid (rate max {om:.3g}, core C {Cc:.3g}), no row", flush=True)
                continue
            print(f"D {D} L {L}: rate max {om:.3f} at clock {cl:.4f}, core C {Cc:.5f} at X {X:.4f}, lag {lag:.4f}", flush=True)
            for name, v in (("omega_max", om), ("clock", cl), ("C_core", Cc), ("X_core", X), ("lag", lag)):
                rows.append((D, "", f"L={L}", name, v))
    if MUT is None:
        save("iso", rows)


# ---------------------------------------------------------------------------------------------------- score

def score():
    by = {}
    for r in rows_of("events"):
        by.setdefault((float(r["D"]), r["solution"], r["label"]), {})[r["name"]] = float(r["value"])
    Ds = (3.5, 4.0, 5.0, 6.0)

    def lags(D):
        v = [d["lag"] for (dd, sol, _), d in by.items() if dd == D and sol in "3456"]
        return float(np.mean(v)), float(np.ptp(v))

    print(f"bar {BAR} in clock; lag = mean over solutions 3 to 6 (spread is the range over solutions)")
    print("D     lag mean  spread   ray (lead 3)  iso lag L=0.8/1.15/1.5/2 (lead 2)   F-max time minus arrival (lead 1)")
    ok = {1: True, 2: True, 3: True}
    for D in Ds:
        lm, sp = lags(D)
        ry = [float(r["value"]) for r in rows_of("ray") if float(r["D"]) == D and r["name"] == "ray_clock"]
        il = [float(r["value"]) for r in rows_of("iso") if float(r["D"]) == D and r["name"] == "lag"]
        t1 = [d["t_Fmax"] - d["arrival"] for (dd, _, _), d in by.items() if dd == D and not d["Fmax_at_window_edge"]]
        ok[3] &= bool(ry) and abs(float(np.mean(ry)) - lm) < BAR
        ok[2] &= bool(il) and all(abs(v - lm) < BAR for v in il)
        ok[1] &= bool(t1) and abs(float(np.mean(t1)) - lm) < BAR
        f = lambda v: "/".join(f"{x:.2f}" for x in v) if v else "-"
        print(f"{D:<5} {lm:.4f}   {sp:.4f}   {f(ry):12s}  {f(il):30s}  {f(t1)}")
    print("\nwhat varies with the solution at one D (range over solutions 3 to 6, relative to the mean; F markers where F max is inside the window):")
    print("D     n   lag      C_peak   F max    F max - arrival   h")
    for D in Ds:
        sel = [d for (dd, sol, _), d in by.items() if dd == D and sol in "3456"]
        rel = lambda v: f"{100 * np.ptp(v) / np.mean(v):5.1f}%" if len(v) > 1 else "  -  "
        good = [d for d in sel if not d["Fmax_at_window_edge"]]
        print(f"{D:<5} {len(sel)}   {rel([d['lag'] for d in sel])}   {rel([d['C_peak'] for d in sel])}   {rel([d['F_max'] for d in good])}   "
              f"{rel([d['t_Fmax'] - d['arrival'] for d in good])}            {rel([d['h'] for d in sel])}")
    print("\nthe lag as a shell radius: r_shell(peak)/r_core = exp(-lag e^w), e^w = (s+1)/(s-1), the far-inside shell r ~ R^(1+e^w)")
    for D in Ds:
        sq = math.sqrt(D - 1)
        ew, lm = (sq + 1) / (sq - 1), lags(D)[0]
        print(f"{D:<5} e^w {ew:.4f}  lag e^w {lm * ew:.3f}  ratio {math.exp(-lm * ew):.4f} = 1/{math.exp(lm * ew):.0f}")
    print("\nlead 4, constants of the exact reversal against the mean lag (miss = constant - lag):")
    print("D     lag     w       1/n     ln2/n   clock at d=w   2 x clock   ln s")
    for D in Ds:
        n, sq = D - 2, math.sqrt(D - 1)
        w = 2 * math.atanh(1 / sq)
        cw = sq * w / (2 * n) - math.log(math.cosh(w / 2)) / n
        lm = lags(D)[0]
        cand = [w, 1 / n, math.log(2) / n, cw, 2 * cw, math.log(sq)]
        print(f"{D:<5} {lm:.4f}  " + "  ".join(f"{v:.4f}" for v in cand) + "   misses " + " ".join(f"{v - lm:+.3f}" for v in cand))
    for k, t in ((1, "lead 1, F turns round: time from arrival to F max"), (2, "lead 2, the isolated bounce"), (3, "lead 3, the light ray")):
        print(("passes the bar at D 3.5, 4, 5, 6: " if ok[k] else "misses the bar: ") + t)
    return 0


# ---------------------------------------------------------------------------------------------------- check

def check():
    allok = True
    for D in (3.5, 4.0, 5.0, 6.0):
        n = D - 2
        nn = n + 0.1 if MUT == "n" else n
        c, _, end = cfam(nn, 1.2)
        allok &= verdict(abs(end - 1 / n) < 1e-4 and c >= 1 / n - 1e-9, f"D {D}: self-similar core of rate 1.2 ends on the static value 1/n = {1 / n:.5f} (got {end:.5f}), its C_max {c:.5f} is above it")
    c0 = 0.4
    x0, s0 = 0.02, 0.5
    want = math.log(c0 / (c0 - x0))
    got = ray_time(lambda s, X: c0, x0, s0)
    allok &= verdict(abs(got - want) < 1e-6, f"planted ray in a constant gb/g1 = {c0}: {got:.7f}, exact ln(c/(c - X0)) = {want:.7f}")
    if "tab" in KW:
        rows = [r for r in csv.DictReader(open(os.path.join(HERE, "reversal_core.csv"))) if r["table"] == "rate" and r["name"] == "max_after"]
        have = {(float(r["D"]), r["solution"]): float(r["value"]) for r in rows}
        for lab in ("s4_4_G2", "s3_4_G3", "s4_5_G2", "s5_6_G2"):
            path = os.path.join(KW["tab"], lab + ".npz")
            if not os.path.exists(path):
                continue
            M = fr.Metric(path)
            fsh.setgrid(M.w0)
            st = fsh.state(path)
            srow = [r for r in csv.DictReader(open(os.path.join(HERE, "flow_shell_states.csv"))) if f"s{r['solution']}_{r['D']}_{r['grid']}" == lab][0]
            ts, F = center_rate(M, fsh.cfun(M), st["s0"], M.h)
            delay = float(srow["delay"])
            w = (ts > delay - 1.0) & (ts < delay + 1.0)
            fm = float(F[w].max()) * (1.05 if MUT == "scale" else 1.0)
            ref_v = have[(float(srow["D"]), srow["solution"])]
            allok &= verdict(abs(fm / ref_v - 1) < 0.03, f"{lab}: F max after the reversal {fm:.3f} against reversal_core.csv max_after {ref_v:.3f} ({100 * (fm / ref_v - 1):+.1f}%, bar 3%)")
    print("delay_core check:", "passed" if allok else "FAILED")
    return 0 if allok else 1


def main():
    cmd = ARGS[0] if ARGS else ""
    tab = KW.get("tab")
    if cmd == "family":
        family()
    elif cmd == "events" and tab:
        events(tab)
    elif cmd == "ray" and tab:
        ray(tab)
    elif cmd == "iso":
        iso()
    elif cmd == "score":
        return score()
    elif cmd == "check":
        return check()
    else:
        print(__doc__)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
