#!/usr/bin/env python3
"""reversal.py: the reversal of the scalar on the past light cone of the higher echoing solutions, against one closed
formula (#1326; notes/REVERSAL_FORMULA.md).

On the cone g = sqrt 2 dphi/dln r (phi with Ric = 2 n dphi dphi, n = D - 2), tau = -ln r inward, s = sqrt(n + 1).  The
formula tested is, for the rising reversal,

    dg/dtau = (1 - g^2)(s + g),    so  w = int (1 - g^2) dtau = ln[(s + 1)/(s - 1)],

and its mirror image for the falling one (g(tau + Delta/2) = -g(tau)).  For a state, w = (1 - x) Delta/2 with x the mean
of g^2 over half an echo, and the curve difference is the largest |g - formula| within a quarter echo of the rising zero.
The states are the RT states of the raw-data repositories and solver/cauchy/data/cone_data.csv (hp's polar gauge).

    reversal.py states DIR... [--out=CSV]
        one row a state: every .rts under DIR that is an accepted point (hp/data/points_rt_*.csv, a "taken" line of a
        walk.jsonl under DIR, or a file named s<k>_D<D>_*.rts), and every solution of cone_data.csv.
    reversal.py limit [--mutate=s_n|s_n2|reverse]
        at each D of a fixed list, the three highest consecutive solutions with data there (each interpolated in D inside
        its own range), Aitken's limit and the spread |limit - value of the highest|.  A D passes if the limits of
        w - formula and of the curve difference are zero within spread + interpolation error.  Exit 1 if a D from 3.2 to 8
        fails.  Without --mutate the rows are written to the CSV.  s_n, s_n2: the formula with s = sqrt n or
        sqrt(n + 2).  reverse: the curve against the time-reversed data.
    reversal.py planted [--mutate=s_n|offset]
        a curve made from the formula comes back through the code that reads the states (w and curve difference), and a
        planted sequence w_k comes back through the limit.  Fields made from the exact solution at a node also come back
        through the code of "inside".  s_n: plant the curve and the fields with s = sqrt n.  offset: plant a
        sequence that ends 0.01 from the formula.  Either must exit 1.
    reversal.py center DIR... [--mutate=planted|planted_off]
        whether the center of the solutions runs as a flat uniform collapse: s sqrt2 dphi/dln T there.  Adds rows to
        reversal.csv.  Exits 0 only if at D 4, 5 and 6 it is within 0.05 of 1 for more than half of the echo, more in
        each higher solution (it does not: exit 1).  planted: a uniform collapse in place of the data, must exit 0;
        planted_off: the same 1.2 times too fast, must exit 1.
    reversal.py midwait DIR... [--mutate=planted|shift|sign]
        s sqrt2 dphi/dln T at the center when solutions 2 to 5 are at the middle of their wait on the cone (D = 3.5, 4, 5,
        6), at the same similarity time and at t - ln 2/mu, from where an outgoing ray reaches the cone there; checked
        against quiet_interval.center_rt.  Adds rows to reversal.csv.  Exits 1 when it falls with the wait faster than
        e^(-0.3 L) (a static core would make it fall like an exponential), when abs(g) there is 0.1 or more from 1, or
        when the two readings of the center differ.  planted: e^(-L) in place of the data.  shift: a quarter echo off
        the middle.  sign: center_rt with its time function inverted.  Each must exit 1.
    reversal.py family [--mutate=s_n|const|frw|brady|horizon]
        every self-similar solution with the static solution's scaling of the field (s^2 = n + 1): one ODE with one
        constant c, checked against the field equations; which c gives the reversal, the static solution and the flat
        uniform collapse; which has a regular center.  Exits 1 on any failure.  s_n: s^2 = n in the solution.  const:
        1/(n - 1) scaled in f.  frw: the uniform collapse's metric doubled.  brady: 4 pi kappa^2
        = 1/2 in Brady's equations.  horizon: c of the other sign in the apparent-horizon check.
    reversal.py exact [--mutate=s_n|law|coef|shift]
        sympy and a shooting run.  (a) ds^2 = r^2 [(dtheta^2 - dchi^2)/(n - 1) + dOmega_n^2], r^n = cosh chi e^(s theta),
        phi = -(theta + s ln cosh chi)/(sqrt 2 n) solves Ric = 2 n dphi dphi (n = 2, 3, 4 from the Ricci tensor; any n from the
        equations of the sphere reduction).  (b) On its ingoing null rays g obeys the formula, and y = (n - 1)(P - 1),
        q = sqrt 2 r phi_v/r_v are algebraic in g.  In the time -chi, d(-chi) = (s + g) dtau, the reversal is the curve
        g = -tanh(chi + w/2): for any n, and from r and phi in numbers at D = 4, 5 and 7.  (c) The ODEs of y and q on a
        null surface follow from the field equations.  (d) Among solutions that keep the static solution's scaling with s free, the one leaving the static
        solution returns to its time reverse only at s^2 = n + 1 (if it stays in |a| < 1, a = d ln r^n / d chi).
        s_n: s^2 = n in (a), (b).  law: s - g in the formula.  coef: 1 % errors in the q formula, the wave equation of (c)
        and the flow of (d).  shift: w/2 left out of the tanh.  Each must exit 1.

    reversal.py line [--mutate=k|flow]
        sympy, D = 4.  Christodoulou's system (1.1) of Ann. Math. 140, 607 (1994), in alpha and theta = r dphi/dr at constant u:
        the straight line through his critical points P_-1 and P_1 is an orbit only at k^2 = 1/3 (his Theorem 3.1), and
        there dtheta/ds = -(1 - theta^2)(sqrt 3 + theta), the formula above with tau = -s.  His closed interior solution
        at k^2 = 1/3, the uniform collapse, solves the system.  k: k^2 = 1/4.  flow: 1 % error in (1.1b).  Each must exit 1.

    reversal.py speed DIR... [--mutate=s_n|reverse]
        dg/dtau itself through the rising reversal against (1 - g^2)(s + g), abs(g) < 0.999, at D 3.5, 4, 5 and 6: the largest
        difference and the largest speed, one row a solution in reversal_speed.csv, and 17 points of each curve of solutions 2
        to 5 in reversal_speed_points.csv.  `reversal.py speed` without DIR draws both, reversal_speed.svg.  Exits 1 unless at each D the
        difference falls from solution 2 on and is below 1 % of the largest speed in the highest one.  s_n: s = sqrt n.
        reverse: time turned around.  A mutation writes nothing; each must exit 1.
    reversal.py inside DIR... [--mutate=s_n|s_n2|swap]
        off the cone: at each node xi of an RT state, g = omega4^- / D^- ln r, q = omega4^+ / D^+ ln r and 2m/r^(n-1).  The
        exact solution of "exact" requires at every point, with no free number, |g + q| = u (1 + g q), u = 2s/(s^2 + 1),
        and 2m/r^(n-1) = 1/n - (n-1)/n (1 - g^2)/(s + sigma g)^2, sigma = -sign(g + q).  The largest misses over an echo go
        to the CSV (kind inside).  s_n, s_n2: s = sqrt n, sqrt(n + 2).  swap: q from omega4^-.  A mutation writes nothing;
        it exits 1 when, at the node nearest xi = 0.8 and D = 4 and 6, its miss of the highest solution is over 3 times the
        unmutated one.

    reversal.py cone DIR... [--mutate=eq|s_n]
        on the cone, from each RT state: the residual of dy/dtau = (n - 1 + y)(y - g^2), y = (n - 1)(P - 1), relative to the
        largest dy/dtau, and the largest misses of y = n (s + sigma g)^2/(s^2 + 1 + 2 s sigma g) - (n - 1) and of
        q = -(2 s sigma + (s^2 + 1) g)/(s^2 + 1 + 2 s sigma g), sigma = sign dg/dtau.  The states hold no outgoing field at
        xi = 1, so q there is the periodic solution of dq/dtau = (n/2) g + q (y + n/2 - 1).  Kind cone; exits 1 when a
        residual passes 1e-3.  The residual is the state's own error: up to 1e-4 in superseded states, 2e-9 or less in the
        highest solutions at D = 4 and 6.  eq: n + y in place of n - 1 + y.  s_n: s = sqrt n.  A mutation writes nothing and exits 1
        when it is seen.

    reversal.py rates
        the guess that the curve difference of solution k falls like exp(-2(s - 1) L), L its wait: the rate
        ln(curve_k / curve_{k+1}) / (L_{k+1} - L_k) of each pair of the CSV (kind rate).  Exits 1 when fewer than half of the
        rates are within a tenth of 2(s - 1).  "planted" puts waits and curves of that law through the same code.

    reversal.py collapse [--mutate=planted|planted_k]
        whether w - formula of solutions 2 to 6 (3.2 <= D <= 9.5) is one curve in the wait L, or, scaled by the static
        solution's perturbation pair -n/2 +- i sqrt(2n - n^2/4), one curve in the phase.  Nothing is fitted.  One curve
        means two solutions agree in sign and within a factor 2 at 90 % of their common points.  Also each solution's
        sign changes, and the values at equal waits.  Exit 1 unless both collapse.  planted: put one curve in place of
        the data (must exit 0).  planted_k: a curve whose size grows with k (must exit 1).
    reversal.py agree DIR... [--mutate=M]
        w = 2 pi mu of the same point at two or more harmonic numbers, and against hp's polar-gauge values.  Exits 1 when
        solution 4 at D 3.5 to 5.5 differs by 2e-5 between harmonic numbers (its misses there are 1e-4 to 7e-4).  M: shift
        the lowest harmonic number's w by 1e-4.
    reversal.py counts [--mutate=s_n]
        J = (n/2)(Delta/(2 w) - 1) of each state of the CSV, its step from the solution below, and half period - wait -
        reversal, where the wait is the part of a half period with |g| > 0.9 and "reversal" is the formula's time from
        g = -0.9 to 0.9 (kind count).  Exits 1 when that miss of the highest solution passes 0.015 at D = 3.5, 4, 5 or 6.

    reversal.py plot [--check] [--mutate=move]
        solver/newmath/reversal.svg from the CSV.  --check writes nothing and exits 1 when the file differs from the CSV's
        picture; move shifts one plotted value, so --check must then fail.

The commands that write solver/newmath/reversal.csv, in order, from the repository root.  R = the seven state folders
    RAW2/I1326-quiet-mm5 RAW2/I1326-low4-mm5 RAW2/I1326-s4low-win2 RAW2/I1326-low5-mm5 RAW2/I1326-third96-mm5
    RAW/I1326-lowd-mm5 RAW2/I1326-whole-d-dh170
with RAW and RAW2 clones of the raw-data repositories choptuik-large-d-raw and choptuik-large-d-raw2:
    python3 solver/newmath/reversal.py states R
    python3 solver/newmath/reversal.py inside R
    python3 solver/newmath/reversal.py cone R
    python3 solver/newmath/reversal.py center R          (exits 1: not a uniform collapse)
    python3 solver/newmath/reversal.py midwait R
    python3 solver/newmath/reversal.py limit             (exits 1: the bar is not met)
    python3 solver/newmath/reversal.py rates             (exits 1: the guess fails)
    python3 solver/newmath/reversal.py counts
Float64 only; no 80-bit longdouble.  Needs numpy, and sympy for exact.
"""
import csv
import glob
import itertools
import json
import math
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
TABLE = os.path.join(HERE, "reversal.csv")
NQ = 1024          # points of half an echo; the states hold at most 384 harmonics
FIELDS = ("kind", "solution", "D", "M", "source", "Delta", "w", "w_formula", "miss", "curve", "curve_reversed", "curve_s_n",
          "curve_s_n2", "wait", "used", "ratio", "limit", "spread", "interp_err", "curve_limit", "curve_spread", "pass", "xi", "law_miss",
          "mass_miss", "rate", "rate_guess", "tau", "g",
          "ode_res", "y_miss", "q_miss",
          "J", "J_step", "wait_miss", "center_max", "center_mean", "center_share",
          "mid_g", "center_mid", "center_ray")
DS = (3.05, 3.1, 3.15, 3.2, 3.3, 3.4, 3.5, 3.6, 3.7, 3.8, 4.0, 4.2, 4.5, 4.8, 5.0, 5.3, 5.5, 6.0, 6.5, 7.0, 7.5, 8.0, 9.0, 10.0,
      11.0, 12.0, 14.0, 16.0, 19.0, 23.0, 28.0, 34.0, 46.0, 55.0, 64.0, 74.0, 79.0, 96.0)
BAR = (3.2, 8.0)

kw = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[1:] if v.startswith("--"))
MUT = kw.get("mutate")
ARGS = [v for v in sys.argv[1:] if not v.startswith("--")]


def s_of(D, shift=0):
    """sqrt(n + 1), or sqrt(n + 1 + shift) for the controls"""
    return math.sqrt(D - 1 + shift)


def w_formula(D, shift=0):
    s = s_of(D, shift)
    return math.log((s + 1) / (s - 1))


def rising(s, tau):
    """the solution of g' = (1 - g^2)(s + g), g(0) = 0: its inverse is
    tau = -ln(1 - g)/(2 (s + 1)) + ln(1 + g)/(2 (s - 1)) - ln(1 + g/s)/(s^2 - 1); bisection in y = atanh g"""
    lo, hi = np.full(tau.shape, -60.0), np.full(tau.shape, 60.0)
    for _ in range(60):
        y = (lo + hi) / 2
        down, up = math.log(2) - np.logaddexp(0, 2 * y), math.log(2) - np.logaddexp(0, -2 * y)    # ln(1 - g), ln(1 + g)
        t = -down / (2 * (s + 1)) + up / (2 * (s - 1)) - np.log1p(np.tanh(y) / s) / (s * s - 1)
        lo, hi = np.where(t < tau, y, lo), np.where(t < tau, hi, y)
    return np.tanh((lo + hi) / 2)


class State:
    """g on the cone as a function of tau, antiperiodic with half period H; x = mean g^2"""

    def __init__(c, g, H, x):
        c.g, c.H, c.x = g, H, x
        t = 2 * H * np.arange(2 * NQ) / (2 * NQ)
        v = g(t)
        i = np.where((v < 0) & (np.roll(v, -1) >= 0))[0]
        assert len(i) == 1, f"{len(i)} rising zeros in an echo"
        lo, hi = t[i[0]], t[i[0]] + H / NQ
        for _ in range(40):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if g(np.array([mid]))[0] < 0 else (lo, mid)
        c.tau0 = lo
        c.off = np.linspace(-c.H / 2, c.H / 2, 2001)
        c.v = g(c.tau0 + c.off)
        c.wait = H * np.mean(np.abs(np.abs(g(t[:NQ])) - 1) < 0.1)

    def w(c):
        return (1 - c.x) * c.H

    def curve(c, D, shift=0, reverse=False):
        v = -c.g(c.tau0 - c.off) if reverse else c.v
        return float(np.abs(v - rising(s_of(D, shift), c.off)).max())


def from_samples(Q, m, Delta):
    """g = sqrt 2 m from m = dphi/dln r at tau = k Delta/(2 M), k < M"""
    g = lambda t: math.sqrt(2) * Q.trig(m, np.asarray(t, float), Delta / 2, anti=True)
    fine = g(Delta / 2 * np.arange(NQ) / NQ)
    return State(g, Delta / 2, float(np.mean(fine * fine)))


def from_rt(Q, st):
    c = Q.cone_rt(st)
    g = lambda t: math.sqrt(2) * c.at(-np.asarray(t, float))       # tau = -u = -ln r
    return State(g, st["Delta"] / 2, float(np.mean(2 * c.V ** 2 * c.w) / np.mean(c.w)))


def row(kind, solution, D, M, source, Delta, S):
    w, wf = S.w(), w_formula(D)
    return dict(kind=kind, solution=solution, D=f"{D:.10g}", M=M, source=source, Delta=f"{Delta:.12f}", w=f"{w:.10f}",
                w_formula=f"{wf:.10f}", miss=f"{w - wf:.3e}", curve=f"{S.curve(D):.3e}", curve_reversed=f"{S.curve(D, reverse=True):.3e}",
                curve_s_n=f"{S.curve(D, -1):.3e}", curve_s_n2=f"{S.curve(D, 1):.3e}", wait=f"{S.wait:.4f}")


def accepted(dirs):
    """[(solution, D, Delta)] of the accepted points"""
    out = []
    for f in glob.glob(os.path.join(ROOT, "hp", "data", "points_rt_*.csv")):
        out += [(int(r["solution"]), float(r["D"]), float(r["Delta"])) for r in csv.DictReader(open(f))]
    for d in dirs:
        for f in glob.glob(os.path.join(d, "**", "walk.jsonl"), recursive=True):
            for line in open(f):
                r = json.loads(line)
                if r.get("taken") and r.get("Delta"):
                    out.append((int(r["solution"]), float(r["D"]), float(r["Delta"])))
    return out


def accepted_states(d, acc, rt_limit):
    """((solution, D), state, path) of every accepted RT state under d"""
    base = os.path.dirname(os.path.abspath(d))
    for path in sorted(glob.glob(os.path.join(d, "**", "*.rts"), recursive=True)):
        if os.path.basename(path).startswith("start"):
            continue
        try:
            st = rt_limit.load_state(path)
        except (AssertionError, ValueError, IndexError, KeyError):
            continue
        named = re.match(r"s(\d+)_D[\d.]+_", os.path.basename(path))
        ks = [int(named[1])] if named else [k for k, D, De in acc if abs(D - st["D"]) < 1e-9 and abs(De - st["Delta"]) < 1e-5]
        if ks:
            yield (ks[0], round(st["D"], 9)), st, os.path.relpath(path, base)


def agree(dirs):
    """the numbers that say the sign changes are the solutions' own: w = 2 pi mu across harmonics, and against hp"""
    assert MUT in (None, "M"), MUT
    _, _, _ = best_states([])
    import rt_limit
    by = {}
    for d in dirs:
        for key, st, _ in accepted_states(d, accepted(dirs), rt_limit):
            by.setdefault(key, {})[st["M"]] = 2 * math.pi * st["mu"]
    if MUT:
        for v in by.values():
            v[min(v)] += 1e-4
    spread = {key: max(v.values()) - min(v.values()) for key, v in by.items() if len(v) > 1}
    s4 = {key: x for key, x in spread.items() if key[0] == 4 and 3.5 <= key[1] <= 5.5}
    print(f"{len(spread)} points at two or more harmonic numbers: w differs by at most {max(spread.values()):.1e}; "
          f"solution 4 at D 3.5 to 5.5: {len(s4)} points, at most {max(s4.values()):.1e}")
    polar = {(int(r["solution"]), round(float(r["D"]), 9)): float(r["w"]) for r in csv.DictReader(open(TABLE)) if r["kind"] == "polar"}
    both = [abs(max(v.items())[1] - polar[key]) for key, v in by.items() if key in polar]
    print(f"{len(both)} points also in solver/cauchy/data/cone_data.csv (hp's polar gauge): w differs by at most {max(both):.1e}")
    return 0 if max(s4.values()) < 2e-5 else 1


def best_states(dirs):
    """{(solution, D): (state, path)}: the accepted RT states under DIR at the largest M, and the modules that read them"""
    sys.path[:0] = [HERE, os.path.join(ROOT, "solver", "rt"), os.path.join(ROOT, "solver", "rt", "shoot"), os.path.join(ROOT, "hp")]
    argv, sys.argv = sys.argv, sys.argv[:1]
    import cone_law
    import quiet_interval as Q
    import rt_limit
    sys.argv = argv
    Q.NQ = NQ
    best = {}
    for d in dirs:
        for key, st, src in accepted_states(d, accepted(dirs), rt_limit):
            if key not in best or st["M"] > best[key][0]["M"]:
                best[key] = st, src
        print(d, len(best), flush=True)
    return best, cone_law, Q


def speed(dirs):
    assert MUT in (None, "s_n", "reverse"), MUT
    best, _, Q = best_states(dirs)
    rows, points, ok = [], [], True
    for D in (3.5, 4, 5, 6):
        s, seen = s_of(D, -1 if MUT == "s_n" else 0), []
        for (k, D_), (st, src) in sorted(best.items()):
            if abs(D_ - D) > 1e-9:
                continue
            S, e = from_rt(Q, st), 1e-4
            t = S.tau0 + S.off
            v, d = S.v, (S.g(t - 2 * e) - 8 * S.g(t - e) + 8 * S.g(t + e) - S.g(t + 2 * e)) / (12 * e)
            if MUT == "reverse":
                v = -v
            use = (np.abs(v) < 0.999) & (d > 0)
            miss = float(np.abs(d - (1 - v * v) * (s + v))[use].max())
            x = np.linspace(-1, 1, 200001)
            top = float(((1 - x * x) * (s + x)).max())
            rows.append(dict(D=f"{D:g}", solution=k, M=st["M"], half_period=f"{S.H:.6f}", miss=f"{miss:.4f}", largest_speed=f"{top:.4f}", source=src))
            print(f"D {D:g} solution {k}: largest difference {miss:.4f}, largest speed {top:.4f}")
            if k > 1:
                seen.append(miss)
                near = np.where(d > 0, 0.02 * np.abs(t), 9)
                for w in np.linspace(-.96, .96, 17) + .03 * (k - 3.5):
                    j = int(np.argmin(np.abs(v - w) + near))
                    if abs(v[j] - w) < 0.01:
                        points.append([f"{D:g}", k, f"{v[j]:.4f}", f"{d[j]:.4f}"])
        ok &= len(seen) > 1 and all(b < a for a, b in zip(seen, seen[1:])) and seen[-1] < 0.01 * top
    if MUT is None:
        with open(os.path.join(HERE, "reversal_speed.csv"), "w", newline="") as h:
            out = csv.DictWriter(h, list(rows[0]), lineterminator="\n")
            out.writeheader()
            out.writerows(rows)
        with open(os.path.join(HERE, "reversal_speed_points.csv"), "w", newline="") as h:
            csv.writer(h, lineterminator="\n").writerows([["D", "solution", "g", "dg_dtau"], *points])
    print("PASS" if ok else "FAIL", "the difference falls from solution to solution and ends below 1 % of the largest speed")
    return 0 if ok else 1


def plot_speed():
    sys.path[:0] = [os.path.join(ROOT, "hp")]
    from data_graphs import INK, SURFACE, Svg, axes, caption, footnote
    from solution_colors import ramp
    read = lambda name: list(csv.DictReader(open(os.path.join(HERE, name))))
    points, miss, color = read("reversal_speed_points.csv"), read("reversal_speed.csv"), ramp([1, 2, 3, 4, 5])
    svg = Svg(1000)
    y0 = caption(svg, 16, 26, "One formula gives the reversal of the field in the higher DSS solutions",
                 "Rate of g on the past light cone against g = \u221a2 d\u03c6/d ln r. White line: dg/d\u03c4 = (1 \u2212 g\u00b2)(\u221a(D \u2212 1) + g), nothing fitted.")
    x = 22
    svg.line(x, y0 + 16, x + 26, y0 + 16, INK, 3)
    svg.text(x + 34, y0 + 21, "exact solution", size=13.5, fill=INK)
    x += 160
    for k in range(2, 6):
        svg.add(f'<circle cx="{x + 6}" cy="{y0 + 16}" r="6.5" fill="{color[k]}"/>')
        svg.text(x + 18, y0 + 21, f"solution {k}", size=13.5, fill=INK)
        x += 108
    top, high = y0 + 62, 230
    for a, D in enumerate(("3.5", "4", "5", "6")):
        px, py, s = 72 + 500 * (a % 2), top + (a // 2) * (high + 88), math.sqrt(float(D) - 1)
        svg.text(px, py - 12, f"D = {D}", size=14.5, fill=INK, weight=700)
        X, Y = axes(svg, px, py, 400, high, (-1.05, 1.05), (0, 2.8), "g", "dg/d\u03c4", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
        line = " L".join(f"{X(g):.1f},{Y((1 - g * g) * (s + g)):.1f}" for g in np.linspace(-1, 1, 161))
        svg.add(f'<path d="M{line}" fill="none" stroke="{INK}" stroke-width="2.6"/>')
        for r in points:
            if r["D"] == D:
                svg.add(f'<circle cx="{X(float(r["g"])):.1f}" cy="{Y(float(r["dg_dtau"])):.1f}" r="5" fill="{color[int(r["solution"])]}" stroke="{SURFACE}" stroke-width="1.1">'
                        f'<title>solution {r["solution"]}: g {r["g"]}, rate {r["dg_dtau"]}</title></circle>')
        svg.text(X(-1.0), Y(2.5), "largest miss, solution " + ", ".join(f"{r['solution']}: {float(r['miss']):.3f}" for r in miss if r["D"] == D and r["solution"] != "1"), size=12.5, fill=INK)
    h = footnote(svg, ["reversal_speed_points.csv, reversal_speed.csv (reversal.py speed)"], None,
                 ["dots: numerical evidence; the line is proved for the exact solution, not that the DSS solutions tend to it"], top + 2 * (high + 88) + 8, "https://github.com/nmoinvaz/choptuik-large-d")
    with open(os.path.join(HERE, "reversal_speed.svg"), "w") as f:
        f.write(svg.finish(h))
    return 0


def states(dirs):
    best, cone_law, Q = best_states(dirs)
    rows = []
    for (k, D), (st, src) in sorted(best.items()):
        rows.append(row("rt", k, st["D"], st["M"], src, st["Delta"], from_rt(Q, st)))
        mu = 2 * math.pi * st["mu"]
        assert abs(float(rows[-1]["w"]) - mu) < 1e-6, (src, rows[-1]["w"], mu)    # w = 2 pi mu of RT's equations
        if abs(D - 4) < 1e-9 and k <= 4:
            S = from_rt(Q, st)
            rows += [dict(kind="curve", solution=k, D="4", M=st["M"], source=src, tau=f"{a:.4f}", g=f"{b:.5f}")
                     for a, b in zip(S.off[::10], S.v[::10]) if abs(a) <= 4]
    for (k, D), found in sorted(cone_law.cone_rows().items(), key=lambda a: (a[0][0], float(a[0][1]))):
        M, Delta, m = found[0]
        rows.append(row("polar", k, float(D), M, "solver/cauchy/data/cone_data.csv", Delta, from_samples(Q, m, Delta)))
    write(rows, kw.get("out", TABLE))
    print(f"{sum(r['kind'] != 'curve' for r in rows)} states")
    return 0


def interior(st, xi, shift=0, swap=False):
    """(largest law miss, largest mass miss) over an echo at the node xi"""
    import rt_shoot as rs
    tg = 2 * np.pi * np.arange(4096) / 4096
    n, mu, x = st["D"] - 2, st["mu"], xi
    s = s_of(st["D"], shift)
    at = lambda name, anti=False: rs.fourier(st["f"][name][x], tg, anti)
    s2, d2, w = at("s2"), at("d2"), at("w")
    s4, d4 = at("s4", True), at("d4", True)
    plus, minus = mu - x * (s2 + d2) / 2, mu - x * (s2 - d2) / 2          # xi D^+ ln r, xi D^- ln r
    g = x * (s4 - d4) / 2 / minus
    q = g if swap else x * (s4 + d4) / 2 / plus
    mass = 1 - plus * minus / (mu + x * (w - s2) / 2) ** 2
    law = np.abs(g + q) - 2 * s / (s * s + 1) * (1 + g * q)
    sg = -np.sign(g + q)
    return float(np.abs(law).max()), float(np.abs(mass - (1 / n - (n - 1) / n * (1 - g * g) / (s + sg * g) ** 2)).max())


def inside(dirs):
    assert MUT in (None, "s_n", "s_n2", "swap"), MUT
    best = best_states(dirs)[0]
    shift = {"s_n": -1, "s_n2": 1}.get(MUT, 0)
    rows, checked = [], []
    for (k, D), (st, src) in sorted(best.items()):
        for xi in st["nodes"]:
            law, mass = interior(st, xi, shift, MUT == "swap")
            rows.append(dict(kind="inside", solution=k, D=f"{st['D']:.10g}", M=st["M"], source=src, xi=f"{xi:g}",
                             law_miss=f"{law:.3e}", mass_miss=f"{mass:.3e}"))
    for D in (4.0, 6.0):
        k, st = max(((k, st) for (k, d), (st, _) in best.items() if abs(d - D) < 1e-9), key=lambda a: a[0])
        xi = min(st["nodes"], key=lambda x: abs(x - 0.8))
        got, ref = interior(st, xi, shift, MUT == "swap"), interior(st, xi)
        checked.append(MUT is not None and got[0] > 3 * ref[0])
        print(f"D {D:g} solution {k} xi {xi:.3f}: law miss {got[0]:.3e}, mass miss {got[1]:.3e} (formula's own: {ref[0]:.3e}, {ref[1]:.3e})")
    if not MUT:
        old = [r for r in csv.DictReader(open(TABLE)) if r["kind"] != "inside"]
        write(old + rows, TABLE)
    print(f"{len(rows)} rows")
    return 1 if MUT and all(checked) else 0


def decay(rows):
    """[(solution k + 1, D, wait gained, curve ratio, rate, 2(s - 1))] of the pairs of solutions k, k + 1 at one D"""
    by = {}
    for r in rows:
        by.setdefault(float(r["D"]), {}).setdefault(int(r["solution"]), r)      # RT rows come before the polar ones
    out = []
    for D, have in sorted(by.items()):
        for k in sorted(have):
            if k + 1 not in have:
                continue
            a, b = have[k], have[k + 1]
            La, Lb = float(a["wait"]), float(b["wait"])
            if La > 0 and Lb - La > 0.05:
                c = float(b["curve"]) / float(a["curve"])
                out.append((k + 1, D, Lb - La, c, -math.log(c) / (Lb - La), 2 * (s_of(D) - 1)))
    return out


def rates():
    everything = list(csv.DictReader(open(TABLE)))
    got = decay([r for r in everything if r["kind"] in ("rt", "polar")])
    out = [dict(kind="rate", solution=k, D=f"{D:.10g}", wait=f"{dL:.4f}", ratio=f"{c:.4f}", rate=f"{rate:.4f}",
                rate_guess=f"{guess:.4f}") for k, D, dL, c, rate, guess in got]
    write([r for r in everything if r["kind"] != "rate"] + out, TABLE)
    near = sum(abs(rate / guess - 1) < 0.1 for *_, rate, guess in got)
    for low, high in ((3.5, 5), (5.3, 8), (8.5, 14)):
        v = [rate for _, D, _, _, rate, _ in got if low <= D <= high]
        q = [c for _, D, _, c, _, _ in got if low <= D <= high]
        print(f"D {low:g} to {high:g}: rate {min(v):.2f} to {max(v):.2f}, curve ratio per solution {min(q):.2f} to {max(q):.2f}")
    print(f"{near} of {len(got)} rates within a tenth of 2(s - 1)")
    return 0 if 2 * near >= len(got) else 1


def by_wait(rows):
    """{solution k: (D, wait, w - formula) sorted by D} of the states at 3.2 <= D <= 9.5, one a (k, D), RT first"""
    have = {}
    for r in sorted(rows, key=lambda r: r["kind"] != "rt"):
        k, D = int(r["solution"]), round(float(r["D"]), 9)
        if r["kind"] in ("rt", "polar") and 2 <= k <= 6 and 3.2 <= D <= 9.5:
            have.setdefault((k, D), (float(r["wait"]), float(r["miss"])))
    return {k: np.array([(D, *have[j, D]) for j, D in sorted(have) if j == k]).T for k in sorted({j for j, _ in have})}


def one_curve(curves):
    """the share of points, over every pair of solutions on their common range of x, where the two y agree in sign and
    within a factor 2; curves: {k: (x, y)}"""
    good = total = 0
    for a, b in itertools.combinations(sorted(curves), 2):
        (xa, ya), (xb, yb) = (curves[k][:, np.argsort(curves[k][0])] for k in (a, b))
        lo, hi = max(xa[0], xb[0]), min(xa[-1], xb[-1])
        if hi <= lo:
            continue
        x = np.linspace(lo, hi, 101)
        u, v = np.interp(x, xa, ya), np.interp(x, xb, yb)
        good += int(np.sum((u * v > 0) & (np.abs(u) < 2 * np.abs(v)) & (np.abs(v) < 2 * np.abs(u))))
        total += len(x)
    return good / total, total


def collapse():
    assert MUT in (None, "planted", "planted_k"), MUT
    data = by_wait(list(csv.DictReader(open(TABLE))))
    pair = {k: np.sqrt(np.maximum(2 * (D - 2) - (D - 2) ** 2 / 4, 0)) for k, (D, _, _) in data.items()}
    shares = []
    for name, coordinate in (("w - formula against the wait L", lambda k, D, L, m: (L, m)),
                             ("(w - formula) e^(n L/2) against L sqrt(2n - n^2/4)",
                              lambda k, D, L, m: (pair[k] * L, m * np.exp((D - 2) * L / 2)))):
        curves = {k: np.array(coordinate(k, *v)) for k, v in data.items()}
        if MUT:
            for k, c in curves.items():
                c[1] = np.exp(-c[0] / 3) * np.cos(c[0]) * (k / 3 if MUT == "planted_k" else 1)
        share, total = one_curve(curves)
        shares.append(share)
        print(f"{name}: two solutions agree at {100 * share:.1f}% of {total} common points")
    if not MUT:
        for k, (D, L, m) in data.items():
            zeros = [(D[i] + (D[i + 1] - D[i]) * m[i] / (m[i] - m[i + 1]), L[i] + (L[i + 1] - L[i]) * m[i] / (m[i] - m[i + 1]))
                     for i in range(len(D) - 1) if m[i] * m[i + 1] < 0]
            low = (D >= 3.4) & (D <= 5.2)
            print(f"solution {k}: w - formula changes sign at " + (", ".join(f"D {a:.2f} (L {b:.2f})" for a, b in zeros) or "no D")
                  + (f"; largest |w - formula| at D 3.4 to 5.2: {np.abs(m[low]).max():.2e}" if low.sum() > 2 else ""))
        for at in (2.0, 2.8, 3.8):
            got = [(k, np.interp(at, L[::-1], m[::-1]), np.interp(at, L[::-1], D[::-1])) for k, (D, L, m) in data.items()
                   if L.min() <= at <= L.max()]
            print(f"wait {at:g}: " + ", ".join(f"solution {k} {m:+.2e} (D {D:.2f})" for k, m, D in got))
        at4 = [(k, float(L[np.abs(D - 4) < 1e-9][0]), float(m[np.abs(D - 4) < 1e-9][0])) for k, (D, L, m) in data.items()
               if np.any(np.abs(D - 4) < 1e-9)]
        steps = [math.sqrt(3) * (b[1] - a[1]) / math.pi for a, b in zip(at4, at4[1:])]
        print("D 4: w - formula " + " ".join(f"{k}:{m:+.2e}" for k, _, m in at4)
              + "; phase gained per solution / pi " + " ".join(f"{v:.3f}" for v in steps))
    ok = min(shares) >= 0.9
    print("one curve" if ok else "not one curve")
    return 0 if ok else 1


def reversal_time(s):
    """the formula's time from g = -0.9 to g = 0.9, the part of a half period that is not wait"""
    t = lambda g: -math.log(1 - g) / (2 * (s + 1)) + math.log(1 + g) / (2 * (s - 1)) - math.log(1 + g / s) / (s * s - 1)
    return t(0.9) - t(-0.9)


def mid_wait(c):
    """(t at the middle, in tau, of the longest wait abs(abs(g) - 1) < 0.1 on the cone, that wait's length in tau)"""
    g = math.sqrt(2) * c.V
    N, h = len(g), c.Delta / 2
    near = np.abs(np.abs(g) - 1) < 0.1                      # abs(g) repeats each half echo
    assert near.any() and not near.all()
    first = int(np.argmin(near))
    best = (0, 0, 0)
    i = first
    while i < first + N:
        j = i
        while near[j % N]:
            j += 1
        best = max(best, (j - i, i, j - 1))
        i = j + 1
    _, a, b = best
    u = lambda i: c.u[i % N] - h * (i // N)
    mid = (u(a) + u(b)) / 2
    i = a
    while u(i + 1) > mid:
        i += 1
    frac = (u(i) - mid) / (u(i) - u(i + 1))
    return c.L * (i + frac) / N, u(a) - u(b)


def midwait(dirs):
    """s sqrt2 dphi/dln T at the center when the cone is at the middle of its wait, at the same similarity time t and at
    t - ln 2/mu, where the outgoing ray leaves that reaches the cone there"""
    assert MUT in (None, "planted", "shift", "sign"), MUT
    best, _, Q = best_states(dirs)
    out, apart, off = [], 0.0, 0.0
    for (k, D), (st, src) in sorted(best.items()):
        if D not in (3.5, 4.0, 5.0, 6.0) or k < 2:
            continue
        cone_, mid_ = Q.cone_rt(st), Q.center_rt(st, "sign" if MUT == "sign" else None)
        t, L = mid_wait(cone_)
        if MUT == "shift":
            t += cone_.L / 4
        s, s_w = s_of(D), math.sqrt(2) * s_of(D)
        q = center_rate(st)[0]
        apart = max(apart, float(np.abs(s_w * mid_.V[::1] - q[::len(q) // NQ]).max() / np.abs(q).max()))
        # V(t + 2 pi) = -V(t)
        value = lambda c, t: float(Q.trig(c.V, np.array([t % c.L]), c.L, anti=True)[0]) * (-1) ** int(t // c.L)
        g = abs(math.sqrt(2) * value(cone_, t))
        off = max(off, abs(g - 1))
        same, ray = (abs(s_w * value(mid_, x)) for x in (t, t - math.log(2) / st["mu"]))
        if MUT == "planted":
            same = ray = 3 * math.exp(-L)
        out.append(dict(kind="midwait", solution=k, D=f"{D:.10g}", M=st["M"], source=src, wait=f"{L:.4f}", mid_g=f"{g:.4f}",
                        center_mid=f"{same:.4f}", center_ray=f"{ray:.4f}"))
    falls = []
    for D in ("3.5", "4", "5", "6"):
        rows = sorted((r for r in out if r["D"] == D), key=lambda r: r["solution"])
        print(f"D {D}: " + "; ".join(f"solution {r['solution']}: wait {r['wait']}, abs(g) {r['mid_g']}, center {r['center_mid']}"
                                      f" (ray {r['center_ray']})" for r in rows))
        a, b = rows[0], rows[-1]
        for name in ("center_mid", "center_ray"):
            slope = math.log(float(b[name]) / float(a[name])) / (float(b["wait"]) - float(a["wait"]))
            falls.append(slope)
    print("d ln(center)/d wait, lowest to highest solution, same t and ray, D 3.5 4 5 6: " + " ".join(f"{v:+.3f}" for v in falls))
    print(f"cone abs(g) at mid-wait within {off:.3f} of 1; center against quiet_interval.center_rt: {apart:.1e}")
    # a static core would make the center's value fall like the exponential of the wait
    level = min(falls) > -0.3
    print("no exponential fall" if level else "falls with the wait")
    if not MUT:
        write([r for r in csv.DictReader(open(TABLE)) if r["kind"] != "midwait"] + out, TABLE)
    return 0 if level and off < 0.1 and apart < 1e-6 else 1


def counts():
    assert MUT in (None, "s_n"), MUT
    everything = list(csv.DictReader(open(TABLE)))
    have = {}
    for r in everything:
        if r["kind"] in ("rt", "polar"):
            have.setdefault((float(r["D"]), int(r["solution"])), r)         # RT rows come before the polar ones
    out, J = [], {}
    for (D, k), r in sorted(have.items()):
        H = float(r["Delta"]) / 2
        J[D, k] = (D - 2) / 2 * (H / float(r["w"]) - 1)
        miss = H - float(r["wait"]) - reversal_time(s_of(D, -1 if MUT else 0))
        out.append(dict(kind="count", solution=k, D=f"{D:.10g}", J=f"{J[D, k]:.4f}", wait=r["wait"],
                        J_step=f"{J[D, k] - J[D, k - 1]:.4f}" if (D, k - 1) in J else "",
                        wait_miss=f"{miss:.4f}" if float(r["wait"]) > 0 else ""))
    last = []
    for D in (3.5, 4.0, 5.0, 6.0, 8.0):
        rows = [r for r in out if float(r["D"]) == D]
        print(f"D {D:g}: J " + " ".join(f"{r['solution']}:{r['J']}" for r in rows)
              + " | wait miss " + " ".join(r["wait_miss"] or "-" for r in rows))
        last.append(abs(float(rows[-1]["wait_miss"])))
    ok = max(last[:4]) < 0.015
    print(f"highest solution, D 3.5 to 6: |half period - wait - reversal| at most {max(last[:4]):.4f}; D 8: {last[4]:.4f}")
    if not MUT:
        write([r for r in everything if r["kind"] != "count"] + out, TABLE)
    return 0 if ok else 1


def picture(rows):
    """the six panels of reversal.svg"""
    sys.path.insert(0, os.path.join(ROOT, "hp"))
    from data_graphs import INK, INK_SOFT, SERIES, Svg, axes, caption, footnote, legend, marker

    def path(svg, X, Y, pts, color, width=2, dash=None):
        d = f' stroke-dasharray="{dash}"' if dash else ""
        svg.add(f'<polyline fill="none" stroke="{color}" stroke-width="{width}"{d} points="'
                + " ".join(f"{X(a):.1f},{Y(b):.1f}" for a, b in pts) + '"/>')

    states = [r for r in rows if r["kind"] in ("rt", "polar")]
    svg = Svg(1060)
    svg.text(16, 24, "The reversal of the echoing solutions on the past light cone, against g' = (1 - g²)(s + g), s = √(D - 1)",
             size=15, fill=INK)
    svg.text(16, 42, "g = √2 dφ/dln r, τ = -ln r.  k counts the solutions (echoes on the way to the center).  "
             "Dashed black is the formula; it has no fitted number.", size=11)
    left, right, top, low, w, h = 80, 600, 116, 496, 420, 270

    caption(svg, 24, 70, "D = 4: one reversal, shifted so that g = 0 at τ = 0", "the higher the solution, the closer to the formula")
    X, Y = axes(svg, left, top, w, h, (-4, 4), (-1.2, 1.2), "τ - τ0", "g", lambda v: f"{v:g}", lambda v: f"{v:g}")
    for k in (1, 2, 3, 4):
        path(svg, X, Y, [(float(r["tau"]), float(r["g"])) for r in rows if r["kind"] == "curve" and int(r["solution"]) == k],
             SERIES[k - 1])
    tau = np.linspace(-4, 4, 161)
    path(svg, X, Y, list(zip(tau, rising(s_of(4), tau))), INK, 2, "6 4")
    legend(svg, left + w - 8, top + h - 12, [(f"k = {k}", SERIES[k - 1]) for k in (1, 2, 3, 4)])

    caption(svg, 544, 70, "Its area w = ∫(1 - g²)dτ over one reversal, every state",
            "formula: ln[(s + 1)/(s - 1)].  At large D the computed k are still far from it")
    X, Y = axes(svg, right, top, w, h, (1, 100, "log"), (0.15, 4, "log"), "D - 2", "w", lambda v: f"{v:g}", lambda v: f"{v:g}")
    groups = (("1", (1,)), ("2", (2,)), ("3", (3,)), ("4 to 5", (4, 5)), ("6 to 11", range(6, 12)))
    for i, (name, ks) in enumerate(groups):
        for r in states:
            if int(r["solution"]) in ks:
                marker(svg, "circle", X(float(r["D"]) - 2), Y(float(r["w"])), SERIES[i],
                       f"k = {r['solution']}, D = {r['D']}: w = {float(r['w']):.5f}")
    n = np.geomspace(1.0, 98, 200)
    path(svg, X, Y, [(v, w_formula(v + 2)) for v in n], INK, 2, "6 4")
    legend(svg, right + w - 4, top + 14, [(f"k = {name}", SERIES[i]) for i, (name, _) in enumerate(groups)])

    Ds = ("3.5", "4", "6", "8", "14")
    top2 = low + 46
    caption(svg, 24, low, "Largest difference from the formula's curve, on the cone", "falls by a nearly constant factor per solution")
    X, Y = axes(svg, left, top2, w, h, (1, 11), (1e-3, 0.5, "log"), "solution k", "max |g - formula|  (lower is better)",
                lambda v: f"{v:g}", lambda v: f"{v:g}")
    for i, D in enumerate(Ds):
        pts = {}
        for r in states:
            if r["D"] == D:
                pts.setdefault(int(r["solution"]), float(r["curve"]))
        path(svg, X, Y, [(k, pts[k]) for k in sorted(pts)], SERIES[i])
        for k in sorted(pts):
            marker(svg, "circle", X(k), Y(pts[k]), SERIES[i], f"D = {D}, k = {k}: {pts[k]:.2e}")
    legend(svg, left + w - 4, top2 + 14, [(f"D = {D}", SERIES[i]) for i, D in enumerate(Ds)])

    caption(svg, 544, low, "D = 4, inside the cone: the exact solution's relation between g and q",
            "largest of ||g + q| - u(1 + gq)| over an echo, u = 2s/(s² + 1), q the outgoing g")
    X, Y = axes(svg, right, top2, w, h, (0, 1), (5e-4, 1, "log"), "ξ (0 the center, 1 the light cone)",
                "largest miss  (lower is better)", lambda v: f"{v:g}", lambda v: f"{v:g}")
    for k in (2, 3, 4):
        pts = sorted((float(r["xi"]), float(r["law_miss"])) for r in rows
                     if r["kind"] == "inside" and r["D"] == "4" and int(r["solution"]) == k)
        path(svg, X, Y, pts, SERIES[k - 1])
        for a, b in pts:
            marker(svg, "circle", X(a), Y(b), SERIES[k - 1], f"k = {k}, ξ = {a:.3f}: {b:.2e}")
    legend(svg, right + w - 4, top2 + 14, [(f"k = {k}", SERIES[k - 1]) for k in (2, 3, 4)])

    low3 = top2 + h + 62
    top3 = low3 + 46
    data = by_wait(rows)
    for x0, left3, title, sub, column, xaxis, xlabel in (
            (24, left, "w - formula against the length of the wait L", "one decaying wave would put every k on one curve; it does not",
             1, (0.5, 7), "wait L (part of a half echo with |g| > 0.9, in τ)"),
            (544, right, "The same against D: solution 4 changes sign three times", "solutions 2 and 3 once each, near D = 5.1 to 5.4",
             0, (3, 6), "D")):
        caption(svg, x0, low3, title, sub)
        X, Y = axes(svg, left3, top3, w, h, xaxis, (-2.5, 2.5), xlabel, "(w - formula) × 1000, only |.| < 2.5 shown",
                    lambda v: f"{v:g}", lambda v: f"{v:g}")
        svg.line(left3, Y(0), left3 + w, Y(0), INK, 1)
        for k in (2, 3, 4):
            run = []
            for a, b in list(zip(data[k][column], 1000 * data[k][2])) + [(math.inf, 0)]:
                if xaxis[0] <= a <= xaxis[1] and abs(b) <= 2.5:
                    run.append((a, b))
                    marker(svg, "circle", X(a), Y(b), SERIES[k - 1], f"k = {k}, {a:.3f}: {b:+.3f}e-3")
                    continue
                if len(run) > 1:
                    path(svg, X, Y, run, SERIES[k - 1])
                run = []
        legend(svg, left3 + w - 4, top3 + 14, [(f"k = {k}", SERIES[k - 1]) for k in (2, 3, 4)])

    body = top3 + h + 40
    return svg.finish(footnote(svg, ["solver/newmath/reversal.csv, drawn by solver/newmath/reversal.py plot"], "", [], body))


def plot():
    rows = list(csv.DictReader(open(TABLE)))
    if MUT == "move":
        r = next(r for r in rows if r["kind"] == "rt" and r["D"] == "4")
        r["w"] = f"{float(r['w']) * 1.05:.10f}"
    out, path = picture(rows), os.path.join(HERE, "reversal.svg")
    if "check" in kw:
        same = os.path.exists(path) and open(path).read() == out
        print("reversal.svg matches the CSV" if same else "FAIL reversal.svg differs from the CSV's picture")
        return 0 if same else 1
    with open(path, "w", newline="\n") as f:
        f.write(out)
    print(path)
    return 0


def on_cone(st, shift=0, extra=0):
    """(relative residual of the mass equation, largest miss of y, of q) on xi = 1"""
    import rt_shoot as rs
    n, s, N = st["D"] - 2, s_of(st["D"], shift), 1024
    t = 2 * np.pi * np.arange(N) / N                        # half an echo: g and q change sign, the rest repeats
    per = lambda f, anti=False: rs.fourier(f, t, anti)
    k = np.fft.fftfreq(N, 1.0 / N)
    ddt = lambda f: np.fft.ifft(1j * k * np.fft.fft(f)).real
    turn = np.exp(0.5j * t)
    danti = lambda f: turn * np.fft.ifft(1j * (k + 0.5) * np.fft.fft(f / turn))     # along the last axis
    mu, p, m, w1 = st["mu"], per(st["p"]), per(st["m"]), per(st["w1"])
    rho = mu + (w1 - p - m) / 2
    w = mu - per(st["o3m"]) + ddt(np.log(rho))                                  # dtau/dt
    g = per(st["o4m"], True) / w
    y = (n - 1) * (rho * rho / ((mu - p) * (mu - m)) - 1)
    dy = ddt(y) / w
    res = np.abs(dy - (n - 1 + extra + y) * (y - g * g)).max() / np.abs(dy).max()
    sg = np.sign(danti(g.astype(complex)).real * w)
    den = s * s + 1 + 2 * s * sg * g
    Dt = danti(np.eye(N)).T.real
    assert np.abs(Dt @ g - danti(g).real).max() < 1e-8
    q = np.linalg.solve(Dt - np.diag(w * (y + n / 2 - 1)), w * n / 2 * g)
    return (float(res), float(np.abs(y - (n * (s + sg * g) ** 2 / den - (n - 1))).max()),
            float(np.abs(q + (2 * s * sg + (s * s + 1) * g) / den).max()))


def cone(dirs):
    assert MUT in (None, "eq", "s_n"), MUT
    best = best_states(dirs)[0]
    rows, seen, worst = [], [], 0.0
    for (k, D), (st, src) in sorted(best.items()):
        res, ym, qm = on_cone(st, -1 if MUT == "s_n" else 0, 1 if MUT == "eq" else 0)
        worst = max(worst, res)
        rows.append(dict(kind="cone", solution=k, D=f"{st['D']:.10g}", M=st["M"], source=src, ode_res=f"{res:.3e}",
                         y_miss=f"{ym:.3e}", q_miss=f"{qm:.3e}"))
        if D in (4.0, 6.0) and k >= 4:
            ref = on_cone(st)
            seen.append(MUT is not None and (res > 1e-3 if MUT == "eq" else ym > 3 * ref[1] and qm > 3 * ref[2]))
            print(f"D {D:g} solution {k}: residual {res:.1e}, y miss {ym:.3e}, q miss {qm:.3e}")
    print(f"{len(rows)} states, largest residual {worst:.1e}")
    if MUT:
        return 1 if seen and all(seen) else 0
    write([r for r in csv.DictReader(open(TABLE)) if r["kind"] != "cone"] + rows, TABLE)
    return 0 if worst < 1e-3 else 1


def write(rows, path):
    with open(path, "w", newline="") as f:
        o = csv.DictWriter(f, FIELDS, lineterminator="\n")
        o.writeheader()
        o.writerows(rows)


def interpolate(pts, D):
    """(value, error) at D of [(D_i, v_i)]: the cubic through the four nearest, error its distance from the quadratic;
    None outside the data or in a gap wider than a quarter of n"""
    xs = np.array([p[0] for p in pts])
    hit = np.where(np.abs(xs - D) < 1e-9)[0]
    if len(hit):
        return pts[hit[0]][1], 0.0
    if not len(pts) >= 4 or not xs[0] < D < xs[-1]:
        return None
    i = np.searchsorted(xs, D)
    if xs[i] - xs[i - 1] > 0.25 * (D - 2):
        return None

    def lagrange(q):
        near = sorted(sorted(range(len(xs)), key=lambda j: abs(xs[j] - D))[:q])
        return sum(pts[j][1] * np.prod([(D - xs[l]) / (xs[j] - xs[l]) for l in near if l != j]) for j in near)

    return float(lagrange(4)), float(abs(lagrange(4) - lagrange(3)))


def aitken(v):
    """(limit, spread, ratio of the last two steps) of the last two or three terms"""
    d2 = v[-1] - v[-2]
    if len(v) < 3:
        return v[-1], abs(d2), None
    d1 = v[-2] - v[-3]
    r = d2 / d1 if d1 else None
    if r is None or not 0 < r < 1:
        return v[-1], abs(d2), r
    lim = v[-1] + d2 * r / (1 - r)
    return lim, abs(lim - v[-1]), r


def verdict(miss, curve, err):
    """miss, curve: the terms of w - formula and of the curve difference, lowest solution first"""
    lim, spread, ratio = aitken(miss)
    clim, cspread, _ = aitken(curve)
    ok = abs(lim) <= spread + err[0] + 1e-6 and abs(clim) <= cspread + err[1] + 1e-6
    return lim, spread, ratio, clim, cspread, ok


def limit():
    everything = list(csv.DictReader(open(TABLE)))
    all_rows = [r for r in everything if r["kind"] in ("rt", "polar")]
    shift = {"s_n": -1, "s_n2": 1}.get(MUT, 0)
    column = {"s_n": "curve_s_n", "s_n2": "curve_s_n2", "reverse": "curve_reversed"}.get(MUT, "curve")
    assert MUT in (None, "s_n", "s_n2", "reverse"), MUT
    data = {}
    for r in sorted(all_rows, key=lambda r: r["kind"] != "rt"):          # RT first where both programs have a D
        d = data.setdefault(int(r["solution"]), {})
        d.setdefault(round(float(r["D"]), 9), (float(r["w"]), float(r[column])))
    out, failed = [], []
    for D in DS:
        at = {}
        for k, d in data.items():
            if k < 2:
                continue
            w = interpolate([(x, d[x][0] - w_formula(x, shift)) for x in sorted(d)], D)
            c = interpolate([(x, d[x][1]) for x in sorted(d)], D)
            if w and c:
                at[k] = w, c
        runs = [[j for j in (k - 2, k - 1, k) if j in at] for k in sorted(at, reverse=True) if k - 1 in at]
        if not runs:
            print(f"D {D:g}: fewer than two consecutive solutions (have {sorted(at)})")
            continue
        use = next((u for u in runs if len(u) == 3), runs[0])
        err = at[use[-1]][0][1], at[use[-1]][1][1]
        lim, spread, ratio, clim, cspread, ok = verdict([at[k][0][0] for k in use], [at[k][1][0] for k in use], err)
        miss, curve = at[use[-1]][0][0], at[use[-1]][1][0]
        in_bar = BAR[0] <= D <= BAR[1]
        if not ok and in_bar:
            failed.append(D)
        print(f"D {D:g}: solutions {use}  miss " + " ".join(f"{at[k][0][0]:+.2e}" for k in use) + f"  limit {lim:+.2e} +- {spread:.1e}"
              + "  curve " + " ".join(f"{at[k][1][0]:.2e}" for k in use) + f"  limit {clim:+.2e} +- {cspread:.1e}  {'pass' if ok else 'FAIL'}")
        out.append(dict(kind="limit", solution=use[-1], D=f"{D:.10g}", miss=f"{miss:.3e}", curve=f"{curve:.3e}", used=" ".join(map(str, use)),
                        ratio="" if ratio is None else f"{ratio:.3f}", limit=f"{lim:.3e}", spread=f"{spread:.2e}", interp_err=f"{err[0]:.1e}",
                        curve_limit=f"{clim:.3e}", curve_spread=f"{cspread:.2e}", **{"pass": "yes" if ok else "no"}))
    if not MUT:
        write([r for r in everything if r["kind"] != "limit"] + out, TABLE)
    tried = [r for r in out if BAR[0] <= float(r["D"]) <= BAR[1]]
    print(f"D {BAR[0]:g} to {BAR[1]:g}: {len(tried) - len(failed)} of {len(tried)} pass; fail at {failed}")
    return 1 if failed or not tried else 0


def planted():
    sys.path[:0] = [HERE]
    argv, sys.argv = sys.argv, sys.argv[:1]
    import quiet_interval as Q
    sys.argv = argv
    bad = 0

    def say(ok, text):
        print(("ok   " if ok else "FAIL ") + text)
        return not ok

    M, H, tau0 = 512, 40.0, 13.3
    for D in (3.2, 4.0, 8.0):
        t = H * np.arange(M) / M
        j = np.round((t - tau0) / H)
        g = (-1.0) ** j * rising(s_of(D, -1 if MUT == "s_n" else 0), t - tau0 - j * H)
        S = from_samples(Q, g / math.sqrt(2), 2 * H)
        miss, curve, wrong, back = S.w() - w_formula(D), S.curve(D), min(S.curve(D, -1), S.curve(D, 1)), S.curve(D, reverse=True)
        bad += say(abs(miss) < 1e-5 and curve < 1e-5, f"D {D:g}: planted curve comes back, w - formula {miss:+.1e}, curve {curve:.1e} (bar 1e-5)")
        bad += say(wrong > 1e-2 and back > 1e-2, f"D {D:g}: s = sqrt(n), sqrt(n + 2) miss it by {wrong:.2e} or more, reversed by {back:.2e} (bar 1e-2)")
    sys.path[:0] = [os.path.join(ROOT, "solver", "rt")]
    t = 2 * np.pi * np.arange(256) / 256
    T = np.tanh(-6 * np.cos(t / 2))                                   # chi from -6 to 6 in half an echo
    x, mu, plus, minus = 0.7, 0.2, 0.3 + 0.1 * np.cos(t), 0.35 + 0.05 * np.sin(t)
    for D in (4.0, 8.0):
        n, s = D - 2, s_of(D, -1 if MUT == "s_n" else 0)
        g, q = (1 - s * T) / (T - s), -(1 + s * T) / (s + T)
        mass = 1 / n - (n - 1) / n * (1 - g * g) / (s - np.sign(g + q) * g) ** 2
        s2 = (2 * mu - plus - minus) / x
        f = dict(s2=s2, d2=(minus - plus) / x, w=s2 + 2 * (np.sqrt(plus * minus / (1 - mass)) - mu) / x,
                 s4=(q * plus + g * minus) / x, d4=(q * plus - g * minus) / x)
        law, m = interior(dict(D=D, mu=mu, f={k: {x: v} for k, v in f.items()}), x)
        bad += say(law < 1e-3 and m < 1e-3, f"D {D:g}: planted fields come back off the cone, misses {law:.1e} and {m:.1e} (bar 1e-3)")
    made = []
    for D in (4.0, 8.0):
        true = 2 * (s_of(D, -1 if MUT == "s_n" else 0) - 1)
        made += [dict(D=D, solution=k, wait=L, curve=0.3 * math.exp(-true * L)) for k, L in ((3, 1.0), (4, 1.7), (5, 2.5))]
    got = decay(made)
    far = max(abs(rate / guess - 1) for *_, rate, guess in got)
    bad += say(len(got) == 4 and far < 1e-9, f"planted waits and curves give the rate 2(s - 1) back, off by {far:.1e} (bar 1e-9)")
    off = 0.01 if MUT == "offset" else 0.0
    miss = [off + 0.02 * 0.15 ** k for k in (1, 2, 3)]
    lim, spread, ratio, clim, cspread, ok = verdict(miss, [0.05 * 0.2 ** k for k in (1, 2, 3)], (0.0, 0.0))
    bad += say(ok and abs(lim) < 1e-12, f"planted geometric sequence: limit {lim:+.1e} +- {spread:.1e}, ratio {ratio:.3f}")
    return 1 if bad else 0


def ricci(g, X):
    """Ricci components of the diagonal metric g in the coordinates X"""
    from sympy import diff
    N = len(X)
    G = [[[((diff(g[a], X[c]) if a == b else 0) + (diff(g[a], X[b]) if a == c else 0) - (diff(g[b], X[a]) if b == c else 0)) / (2 * g[a])
           for c in range(N)] for b in range(N)] for a in range(N)]
    return lambda b, d: sum(diff(G[a][b][d], X[a]) - diff(G[a][b][a], X[d])
                            + sum(G[a][a][e] * G[e][b][d] - G[a][d][e] * G[e][b][a] for e in range(N)) for a in range(N))


def shoot(s, n, h=2e-3):
    """the orbit of the self-similar system that leaves the static solution (a, p) = (-1, -s): p where a = 0, or None if a
    drops below -1 first"""
    def f(z):
        a, p = z
        M = ((n - 1) * s * s + 1 + p * p - 2 * p * a / s - (n - 1) * a * a) / n ** 2
        return np.array([s * s - n * M - a * a, s - a * p])

    k = 2 * (s * s - 1) / (n * s)
    lam = (1 + math.sqrt(1 + 4 * k * s)) / 2                       # unstable eigenvalue, direction (k, lam)
    z = np.array([-1.0, -s]) + 1e-7 * np.array([k, lam]) / math.hypot(k, lam)
    for _ in range(200000):
        k1 = f(z)
        k2 = f(z + h / 2 * k1)
        k3 = f(z + h / 2 * k2)
        zn = z + h / 6 * (k1 + 2 * k2 + 2 * k3 + f(z + h * k3))
        if zn[0] >= 0:
            return float(z[1] - z[0] * (zn[1] - z[1]) / (zn[0] - z[0]))
        if zn[0] < -1.0001:
            return None
        z = zn
    return None


def center_rate(st, planted=None):
    """q = s sqrt2 dphi/dln T at the center over half an echo, and each sample's share of ln T.  A flat uniform
    collapse, phi = ln T/sqrt(2 (n + 1)), has q = 1 or -1.  T: the center's proper time left to the singular point."""
    import rt_shoot as rs
    tg = 2 * np.pi * np.arange(4096) / 4096
    zt = st["mu"] + rs.fourier(st["f"]["d3"][0.0], tg, False) / 2              # d zeta/dt, dT = -e^(-zeta) dt
    lam = zt.mean()
    assert abs(lam - st["Delta"] / 4 / math.pi) < 1e-9 * lam
    k = np.fft.fftfreq(len(tg), 1.0 / len(tg))
    F = np.fft.fft(zt - lam)
    F[1:] /= 1j * k[1:]
    F[0] = 0
    per = np.fft.ifft(F).real                                                  # zeta = lam t + per
    h = np.exp(per) * np.fft.ifft(np.fft.fft(np.exp(-per)) / (lam - 1j * k)).real       # h = T e^zeta
    s = s_of(st["D"])
    if planted is None:
        q = -s * rs.fourier(st["f"]["d4"][0.0], tg, True) / 2 * h
    else:
        q = planted(tg)
    share = 1 / h
    return q, share / share.sum()


def center(dirs):
    assert MUT in (None, "planted", "planted_off"), MUT
    best, _, _ = best_states(dirs)
    out = []
    for (k, D), (st, src) in sorted(best.items()):
        plant = None
        if MUT:
            size = 1.2 if MUT == "planted_off" else 1.0
            plant = lambda t, k=k: size * np.tanh(8 * k * np.cos(t / 2))
        q, w = center_rate(st, plant)
        a = np.abs(q)
        out.append(dict(kind="center", solution=k, D=f"{D:.10g}", M=st["M"], source=src, center_max=f"{a.max():.4f}",
                        center_mean=f"{(w * a).sum():.4f}", center_share=f"{w[np.abs(a - 1) < 0.05].sum():.4f}"))
    ok = True
    for D in ("4", "5", "6"):
        rows = sorted((r for r in out if r["D"] == D), key=lambda r: r["solution"])
        share = [float(r["center_share"]) for r in rows]
        print(f"D {D}: " + "; ".join(f"solution {r['solution']}: |q| mean {r['center_mean']}, largest {r['center_max']}, "
                                      f"share within 0.05 of 1 {r['center_share']}" for r in rows))
        ok = ok and share[-1] > 0.5 and all(b > a for a, b in zip(share, share[1:]))
    mean, share = [float(r["center_mean"]) for r in out], [float(r["center_share"]) for r in out]
    print(f"{len(out)} states: mean |q| {min(mean):.2f} to {max(mean):.2f}, share within 0.05 of 1 at most {max(share):.3f}")
    print("the center is a uniform collapse for most of the echo" if ok else "the center is not a uniform collapse")
    if not MUT:
        write([r for r in csv.DictReader(open(TABLE)) if r["kind"] != "center"] + out, TABLE)
    return 0 if ok else 1


def family():
    """every self-similar solution with the static solution's scaling of the field, s^2 = n + 1"""
    import sympy as sp
    assert MUT in (None, "s_n", "const", "frw", "brady", "horizon"), MUT
    bad = []

    def say(residuals, text):
        ok = all(sp.simplify(e) == 0 for e in residuals)
        print(("ok   " if ok else "FAIL ") + text, flush=True)
        if not ok:
            bad.append(text)

    y, v, W, th, n, c = sp.symbols("y v W theta n c")                  # v = y', W = y^(1-n)
    s2 = n if MUT == "s_n" else n + 1
    s = sp.sqrt(s2)
    f = y ** 2 / (n + 1) - 1 / (n - 1 + (sp.Rational(1, 100) if MUT == "const" else 0)) - c * W
    dWdy = (1 - n) * W / y
    half = (sp.diff(f, y) + sp.diff(f, W) * dWdy) / 2                  # y''
    dchi = lambda e: v * (sp.diff(e, y) + sp.diff(e, W) * dWdy) + half * sp.diff(e, v)
    du = lambda e: (dchi(e) - sp.diff(e, th)) / 2
    dv = lambda e: (dchi(e) + sp.diff(e, th)) / 2

    def reduce(e):                                                     # with y'^2 = f(y)
        num, _ = sp.fraction(sp.together(e))
        return sp.together(sp.rem(sp.Poly(sp.expand(num), v), sp.Poly(v ** 2 - f, v)).as_expr())

    lr = sp.log(y) + sp.log(v) / n + s * th / n                        # ln r
    sig = lr - sp.log(y) - sp.log(n - 1) / 2                           # e^(2 sigma) = r^2/((n - 1) y^2)
    phi = -(th + s * sp.log(v)) / (sp.sqrt(2) * n)
    e2s_r2 = 1 / ((n - 1) * y ** 2)                                    # e^(2 sigma)/r^2
    rr = lambda a: du(a) + a * du(lr)                                  # derivative of a r, divided by r
    rv = lambda a: dv(a) + a * dv(lr)
    ru, rw = du(lr), dv(lr)                                            # r_u/r, r_v/r
    say([reduce(e) for e in (
        rr(ru) - 2 * du(sig) * ru + 2 * du(phi) ** 2,
        rv(rw) - 2 * dv(sig) * rw + 2 * dv(phi) ** 2,
        rv(ru) + (n - 1) * ru * rw + (n - 1) * e2s_r2 / 4,
        2 * du(dv(phi)) + n * (ru * dv(phi) + rw * du(phi)))],
        "any n, any c: both constraints, the sphere equation and the wave equation")

    cs = -2 / ((n - 1) * (n + 1))
    at1 = lambda e: e.subs(W, y ** (1 - n)).subs({y: 1, c: cs})
    say([at1(f), at1(2 * half)], "c = -2/((n-1)(n+1)): f and f' vanish at y = 1 (the static solution, its reverse, the reversal)")

    # c = 0 outside its cone is the flat uniform collapse: eta = rho sinh(al), x = rho cosh(al), chi = s al, theta = s ln rho
    al, rho = sp.symbols("alpha rho", positive=True)
    S = sp.sqrt(n + 1)
    A = sp.sqrt((n + 1) / (n - 1))
    yy = A * sp.cosh(al)
    dy = A * sp.sinh(al) / S
    eta, x = rho * sp.sinh(al), rho * sp.cosh(al)
    lr0 = sp.log(eta) / n + sp.log(x)                                  # flat slicing, a = eta^(1/n)
    theta = S * sp.log(rho)
    say([dy ** 2 - f.subs(W, yy ** (1 - n)).subs({y: yy, c: 0})], "c = 0: y = sqrt((n+1)/(n-1)) cosh(chi/s)")
    say([sp.expand_log(n * (lr0 - (sp.log(yy) + sp.log(dy) / n + S * theta / n)), force=True).diff(z) for z in (al, rho)]
        + [sp.exp(2 * lr0) / x ** 2 * rho ** 2 - sp.exp(2 * lr0) / ((n - 1) * yy ** 2) * S ** 2 * (2 if MUT == "frw" else 1)]
        + [sp.expand_log(-(theta + S * sp.log(dy)) / (sp.sqrt(2) * n) + S * sp.log(eta) / (sp.sqrt(2) * n), force=True).diff(z) for z in (al, rho)],
        "c = 0 is ds^2 = eta^(2/n) (-d eta^2 + dx^2 + x^2 dOmega^2), phi = -(s/(sqrt 2 n)) ln eta")

    # the two variables a = d ln r^n/d chi and w = -n s y'/y
    a, w = sp.symbols("a w")
    N = sp.symbols("n_", positive=True)
    S = sp.sqrt(N + 1)
    fa, fw = 1 - a ** 2 - 2 * a * w / S - w ** 2 / N, a * w + S * w ** 2 / N
    J = sp.Matrix([fa, fw]).jacobian([a, w])
    for pt, ev, text in (((-1, 0), (2, -1), "static solution: a saddle, rates 2 and -1"),
                         ((S, -N), (-2 / S, -S), "similarity horizon y -> infinity: a node, rates -2/s and -s")):
        at = {a: pt[0], w: pt[1]}
        say([fa.subs(at), fw.subs(at)] + [(J.subs(at) - e * sp.eye(2)).det() for e in ev], text)

    # a regular center needs |grad r|^2 -> 1 as y = i z -> 0: z'^2 = z^2/s^2 + 1/(n-1) + c z^(1-n)
    z = sp.symbols("z", positive=True)
    for d in (2, 3, 4, 7):
        for ci in (0, 1):
            G = z ** 2 / (d + 1) + sp.Rational(1, d - 1) + ci * z ** (1 - d)
            grad2 = (d - 1) * ((2 * d * G + z * sp.diff(G, z)) ** 2 / (4 * G) - (d + 1) * z ** 2) / d ** 2
            lim = sp.limit(grad2, z, 0, "+")
            ok = lim == 1 if ci == 0 else lim == sp.oo
            print(("ok   " if ok else "FAIL ") + f"n {d}, inner c = {ci}: |grad r|^2 at the center -> {lim}")
            if not ok:
                bad.append("center")

    # c = 0 at its similarity horizon.  At n = 2, Christodoulou's solutions of parameter k have 2m/r = k^2/(1 + k^2)
    # there (quoted by Singh, arXiv:2210.11325, Theorem 3), and k = sqrt 2 kappa = 1/sqrt 3 here
    for d in (2, 3, 4, 7):
        f0 = f.subs(c, 0).subs(n, d)
        grad2 = (d - 1) * ((d + 1) * y ** 2 - (2 * d * f0 + y * sp.diff(f0, y)) ** 2 / (4 * f0)) / d ** 2
        say([sp.limit(sp.together(grad2), y, sp.oo) - 1 + sp.Rational(1, d ** 2)]
            + ([sp.Rational(1, d ** 2) - sp.Rational(1, 3) / (1 + sp.Rational(1, 3))] if d == 2 else []),
            f"n {d}, c = 0: |grad r|^2 -> 1 - 1/n^2 at the similarity horizon")

    # along a null ray theta = chi + const: g = -(1 + s a + w)/(s + a), tau = -ln r
    S = sp.sqrt(N + 1)
    g = -(1 + S * a + w) / (S + a)
    dg = -(sp.diff(g, a) * fa + sp.diff(g, w) * fw) * N / (S + a)
    G = sp.symbols("g")
    say([sp.together((dg - (1 - g ** 2) * (S + g)).subs(w, 0))], "w = 0: dg/dtau = (1 - g^2)(s + g)")
    T = sp.symbols("T")                                                # tanh(chi/s) on c = 0
    orbit = {a: N * T / S + 1 / (S * T), w: -N * T}
    say([sp.together(fa.subs(orbit) - (1 - T ** 2) / S * sp.diff(orbit[a], T)),
         sp.factor((dg.subs(orbit) + (g * (S + g) * (S * g + 1) / S).subs(orbit)).subs(N, sp.Symbol("t", positive=True) ** 2 - 1))],
        "c = 0, the uniform collapse: dg/dtau = -g (s + g)(s g + 1)/s, a different law")
    # c below -2/((n-1)(n+1)) is above that f everywhere, which has its one minimum, zero, at y = 1: y falls from the
    # horizon through 1, where it lingers near the static solution, reverses and goes on to y = 0
    say([2 * half.subs(W, y ** (1 - n)).subs(c, cs) - 2 * (y - y ** (-n)) / (n + 1)],
        "f' = 2 (y - y^(-n))/(n + 1) at c = -2/((n-1)(n+1)), so f >= 0 there and f > 0 for every smaller c")

    # for c below -2/((n-1)(n+1)), |grad r|^2 < 0 before y reaches 0: an apparent horizon
    for d in (2, 3, 4, 7):
        f1 = f.subs(c, (-2 if MUT == "horizon" else 2) * cs).subs(W, y ** (1 - n)).subs(n, d)
        grad2 = (d - 1) * ((d + 1) * y ** 2 - (2 * d * f1 + y * sp.diff(f1, y)) ** 2 / (4 * f1)) / d ** 2
        lim = sp.limit(sp.together(grad2), y, 0, "+")
        print(("ok   " if lim == -sp.oo else "FAIL ") + f"n {d}, c = twice the critical value: |grad r|^2 at y -> 0 -> {lim}")
        if lim != -sp.oo:
            bad.append("horizon")

    # Brady, Phys. Rev. D 51, 4168 (1995), eqs. (2.18)-(2.20) at n = 2: y = |grad r|^2, z = r/(|u| gbar),
    # gamma = r d psi/dr at fixed u, psi = h(r/|u|) - kappa ln|u|, dot = d/d ln(r/|u|)
    T = sp.symbols("T")
    S = sp.sqrt(3)
    kap = 1 / (2 * sp.sqrt(sp.pi) * (sp.sqrt(2) if MUT == "brady" else S))
    zb, yb = S / (S - T), (3 - T ** 2) / 4
    gam = -(1 + S * T) / (2 * sp.sqrt(sp.pi) * (S + T))
    dot = lambda e: sp.diff(e, T) * (1 - T ** 2) / ((T + S) / 2)       # T = tanh chi, d ln x/d chi = (s + T)/2
    say([dot(zb) - zb * (2 - 1 / yb), dot(yb) - (1 - (4 * sp.pi * gam ** 2 + 1) * yb),
         (1 - 2 * zb) * dot(gam) - (2 * kap * zb - gam * (1 / yb - 2 * zb))],
        "Brady's eqs. (2.18)-(2.20) at 4 pi kappa^2 = 1/3: z = s/(s - T), y = (3 - T^2)/4 is an orbit")
    say([(1 / (1 + sp.sqrt(4 * sp.pi) * e * kap) - zb.subs(T, -e)) for e in (1, -1)]
        + [gam.subs(T, -e) - e / sp.sqrt(4 * sp.pi) for e in (1, -1)] + [yb.subs(T, 1) - sp.Rational(1, 2)],
        "its ends T = -1, 1 are Brady's two stationary points (2.24)")
    print(f"{len(bad)} failed")
    return 1 if bad else 0


def exact():
    import sympy as sp
    assert MUT in (None, "s_n", "law", "coef", "shift"), MUT
    bad, off = [], sp.Rational(101 if MUT == "coef" else 100, 100)

    def say(residuals, text):
        ok = all(sp.simplify(e) == 0 for e in residuals)
        print(("ok   " if ok else "FAIL ") + text, flush=True)
        if not ok:
            bad.append(text)

    c, th, x1, x2, x3, x4 = sp.symbols("chi theta x1 x2 x3 x4", real=True)
    n, s, T, g = sp.symbols("n s T g")
    for d in (2, 3, 4):
        sd = sp.sqrt(d + (0 if MUT == "s_n" else 1))
        r2 = (sp.cosh(c) * sp.exp(sd * th)) ** sp.Rational(2, d)
        sphere = [1, sp.sin(x1) ** 2, sp.sin(x1) ** 2 * sp.sin(x2) ** 2, sp.sin(x1) ** 2 * sp.sin(x2) ** 2 * sp.sin(x3) ** 2]
        metric = [-r2 / (d - 1), r2 / (d - 1)] + [r2 * f for f in sphere[:d]]
        X = [c, th, x1, x2, x3, x4][:d + 2]
        phi = -(th + sd * sp.log(sp.cosh(c))) / (sp.sqrt(2) * d)
        R = ricci(metric, X)
        say([R(a, b) - 2 * d * sp.diff(phi, X[a]) * sp.diff(phi, X[b]) for a in range(d + 2) for b in range(a, d + 2)],
            f"n = {d}: every component of Ric - 2 n dphi dphi vanishes")

    # any n: null coordinates u = chi - theta, v = chi + theta, e^(2 sigma) = r^2/(n - 1)
    S2 = n + (0 if MUT == "s_n" else 1)
    ss = sp.sqrt(S2)
    lr = (sp.log(sp.cosh(c)) + ss * th) / n
    phi = -(th + ss * sp.log(sp.cosh(c))) / (sp.sqrt(2) * n)
    du = lambda f: (sp.diff(f, c) - sp.diff(f, th)) / 2
    dv = lambda f: (sp.diff(f, c) + sp.diff(f, th)) / 2
    r = sp.exp(lr)
    sig = lr - sp.log(n - 1) / 2
    say([(du(du(r)) - 2 * du(sig) * du(r) + 2 * r * du(phi) ** 2) / r,
         (dv(dv(r)) - 2 * dv(sig) * dv(r) + 2 * r * dv(phi) ** 2) / r,
         (r * du(dv(r)) + (n - 1) * du(r) * dv(r) + (n - 1) * sp.exp(2 * sig) / 4) / r ** 2,
         (2 * r * du(dv(phi)) + n * (du(r) * dv(phi) + dv(r) * du(phi))) / r], "any n: both constraints, the sphere equation and the wave equation")

    # on a null ray theta = chi + const: T = tanh chi
    ss = sp.sqrt(n + (0 if MUT == "s_n" else 1))
    gT = -(1 + s * T) / (s + T)
    dlnr = (T + s) / n                                               # d ln r / d chi along the ray
    dg = sp.diff(gT, T) * (1 - T ** 2) / (-dlnr)                     # dg/dtau, tau = -ln r
    law = (1 - gT ** 2) * (s + (-gT if MUT == "law" else gT))
    say([(dg - law).subs(s, ss)], "any n: on the null ray, dg/dtau = (1 - g^2)(s + g)")
    ew = (s + 1) / (s - 1)
    half = 0 if MUT == "shift" else (ew - 1) / (ew + 1)              # tanh(w/2)
    say([gT + (T + half) / (1 + half * T)], "any n: on the null ray, g = -tanh(chi + w/2)")
    say([(1 / dlnr - (s + gT)).subs(s, ss), -sp.diff(gT, T) * (1 - T ** 2) - (1 - gT ** 2)],
        "any n: d(-chi) = (s + g) dtau, so dg/d(-chi) = 1 - g^2")
    for D in (4, 5, 7):
        d = D - 2
        sd, h = math.sqrt(d + (0 if MUT == "s_n" else 1)), 1e-30
        z = np.linspace(-6, 6, 241) + 1j * h                         # theta = chi; the imaginary part gives d/d chi
        rate = np.imag(np.log(np.cosh(z)) + sd * z) / h / d          # d ln r / d chi
        gn = -np.imag(z + sd * np.log(np.cosh(z))) / h / d / rate    # sqrt 2 dphi / d ln r
        w = math.log((sd + 1) / (sd - 1))
        miss = [np.abs(gn + np.tanh(z.real + (0 if MUT == "shift" else w / 2))).max(), np.abs(1 / rate - sd - gn).max()]
        ok = max(miss) < 1e-12
        print(("ok   " if ok else "FAIL ") + f"D = {D}, from r and phi: largest miss of the tanh {miss[0]:.0e}, of the time {miss[1]:.0e}")
        if not ok:
            bad.append("tanh")
    root = {s: ss}
    q = -(2 * off * s + (s * s + 1) * g) / (s * s + 1 + 2 * s * g)
    qT = (1 - s * T) / (T - s)                                       # sqrt 2 r phi_v / r_v on the same point
    say([(q.subs(g, gT) - qT).subs(root)], "any n: q = -(2 s + (s^2 + 1) g)/(s^2 + 1 + 2 s g)")
    grad2 = (n - 1) * (s * s - T * T) / n ** 2                        # |grad r|^2 = 1 - 2m/r^(n-1)
    y = n * (s + g) ** 2 / (s * s + 1 + 2 * s * g) - (n - 1)
    say([(y.subs(g, gT) - (n - 1) * (1 / grad2 - 1)).subs(root),
         (1 - grad2 - (1 / n - (n - 1) / n * (1 - gT ** 2) / (s + gT) ** 2)).subs(root)],
        "any n: y = n (s + g)^2/(s^2 + 1 + 2 s g) - (n - 1) and 2m/r^(n-1) = 1/n - (n-1)/n (1 - g^2)/(s + g)^2")

    # the ODEs on a null surface u = var from the field equations
    u, v = sp.symbols("u v")
    R, Sg, F = sp.Function("r")(u, v), sp.Function("sigma")(u, v), sp.Function("phi")(u, v)
    e2s = sp.exp(2 * Sg)
    rules = {R.diff(u, 2): 2 * Sg.diff(u) * R.diff(u) - 2 * R * F.diff(u) ** 2,
             R.diff(u, v): -(n - 1) * (e2s / 4 + R.diff(u) * R.diff(v)) / R,
             F.diff(u, v): -off * n * (R.diff(u) * F.diff(v) + R.diff(v) * F.diff(u)) / (2 * R)}
    P = -e2s / (4 * R.diff(u) * R.diff(v))
    Y = (n - 1) * (P - 1)
    G = sp.sqrt(2) * R * F.diff(u) / R.diff(u)
    Q = sp.sqrt(2) * R * F.diff(v) / R.diff(v)
    dtau = lambda f: -(R / R.diff(u)) * f.diff(u).subs(rules, simultaneous=True)     # tau = -ln r
    say([dtau(Y) - (n - 1 + Y) * (Y - G ** 2), dtau(Q) - (Q * (Y + n / 2 - 1) + n / 2 * G)],
        "field equations give dy/dtau = (n-1+y)(y - g^2) and dq/dtau = (n/2) g + q (y + n/2 - 1)")

    # self-similar solutions with the static solution's scaling, s free: a = d ln r^n / d chi
    a, p = sp.symbols("a p")
    M = ((n - 1) * s * s + 1 + p * p - 2 * p * a / s - (n - 1) * a * a) / n ** 2
    fa, fp = s * s - n * M - a * a, s - off * a * p
    say([sp.diff(M, a) * fa + sp.diff(M, p) * fp - M * (2 * p - 2 * s * a) / (s * n)], "the constraint is carried by the flow")
    say([x.subs({a: e, p: e * s}) for e in (1, -1) for x in (fa, fp)], "(a, p) = (-1, -s) and (1, s), the static solution and its reverse, rest for every s")
    say([(fp - s * fa).subs(p, s * a) - s / n * (s * s - n - 1) * (a * a - 1)],
        "on p = s a: (p - s a)' = (s/n)(s^2 - n - 1)(a^2 - 1), one sign inside |a| < 1")
    J = sp.Matrix([fa, fp]).jacobian([a, p]).subs({a: -1, p: -s})
    lam = sp.symbols("lam")
    say([(J - lam * sp.eye(2)).det() - (lam ** 2 - lam - 2 * (s * s - 1) / n)],
        "eigenvalues at the static solution: lam^2 - lam - 2 (s^2 - 1)/n = 0, one positive for s > 1")
    for d in (1.2, 2, 3, 6, 20):
        s0 = math.sqrt(d + 1)
        got = [(f, shoot(f * s0 * float(off), d)) for f in (0.9, 0.99, 1.0, 1.01, 1.1, 2.0, 5.0, 20.0)]
        ok = all(x is not None and abs(x) < 1e-5 if f == 1 else x is None or (x > 0) == (f < 1) for f, x in got)
        print(("ok   " if ok else "FAIL ") + f"n {d:g}: p at a = 0 for s/sqrt(n+1) = " + " ".join(f"{f:g}: " + ("leaves |a| < 1" if x is None else f"{x:+.3g}") for f, x in got))
        if not ok:
            bad.append("shoot")
    print(f"{len(bad)} failed")
    return 1 if bad else 0


def line():
    import sympy as sp
    assert MUT in (None, "k", "flow"), MUT
    k, th, y = sp.symbols("k theta y", positive=True); al = sp.Symbol("alpha")
    wrong = sp.Rational(101, 100) if MUT == "flow" else 1
    f_al = al * ((th + k) ** 2 + (1 - k ** 2) * (1 - al))
    f_th = wrong * (k * al * (k * th - 1) + th * ((th + k) ** 2 - (1 + k ** 2)))
    k0 = sp.Rational(1, 2) if MUT == "k" else 1 / sp.sqrt(3)
    L = 2 * (1 + k * th) / (1 - k ** 2)          # through (2/(1 - k), 1) and (2/(1 + k), -1)
    off = sp.factor(sp.simplify((f_al - sp.diff(L, th) * f_th).subs(al, L)))
    law = sp.simplify((f_th.subs(al, L) + (1 - th ** 2) * (sp.sqrt(3) + th)).subs(k, k0))
    inner = {th: sp.sqrt(3) * (1 - y ** 2) / (3 * y ** 2 - 1), al: 1 / (1 - (1 + y ** 2) / (6 * y ** 2 * (1 - y ** 2)))}
    dy = 1 / sp.diff(sp.log(y * (1 - y ** 2)), y)          # 3 y (1 - y^2)/2 = e^s
    miss = [sp.simplify(sp.diff(inner[v], y) * dy - f.subs(k, k0).subs(inner)) for v, f in ((th, f_th), (al, f_al))]
    ends = [sp.simplify(L.subs(th, v) - w) for v, w in ((1, 2 / (1 - k)), (-1, 2 / (1 + k)))]
    checks = [("the line passes through P_1 and P_-1", ends == [0, 0]), ("it is an orbit at this k", sp.simplify(off.subs(k, k0)) == 0),
              ("k^2 = 1/3 is the only root", sp.solve(sp.numer(off) / ((th - 1) * (th + 1)), k) == [sp.sqrt(3) / 3]),
              ("on it the formula at D = 4 holds", law == 0), ("his interior solution solves the system", miss == [0, 0])]
    for name, ok in checks:
        print("PASS" if ok else "FAIL", name)
    return 0 if all(ok for _, ok in checks) else 1


if __name__ == "__main__":
    if ARGS[:1] == ["states"] and len(ARGS) > 1:
        sys.exit(states(ARGS[1:]))
    if ARGS == ["speed"]:
        sys.exit(plot_speed())
    if ARGS[:1] == ["speed"] and len(ARGS) > 1:
        sys.exit(speed(ARGS[1:]))
    if ARGS[:1] == ["inside"] and len(ARGS) > 1:
        sys.exit(inside(ARGS[1:]))
    if ARGS[:1] == ["cone"] and len(ARGS) > 1:
        sys.exit(cone(ARGS[1:]))
    if ARGS[:1] == ["agree"] and len(ARGS) > 1:
        sys.exit(agree(ARGS[1:]))
    if ARGS == ["collapse"]:
        sys.exit(collapse())
    if ARGS == ["counts"]:
        sys.exit(counts())
    if ARGS == ["rates"]:
        sys.exit(rates())
    if ARGS == ["plot"]:
        sys.exit(plot())
    if ARGS == ["limit"]:
        sys.exit(limit())
    if ARGS == ["planted"]:
        sys.exit(planted())
    if ARGS[:1] == ["center"] and len(ARGS) > 1:
        sys.exit(center(ARGS[1:]))
    if ARGS[:1] == ["midwait"] and len(ARGS) > 1:
        sys.exit(midwait(ARGS[1:]))
    if ARGS == ["family"]:
        sys.exit(family())
    if ARGS == ["exact"]:
        sys.exit(exact())
    if ARGS == ["line"]:
        sys.exit(line())
    sys.exit(__doc__)
