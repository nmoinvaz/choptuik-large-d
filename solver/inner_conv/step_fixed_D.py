#!/usr/bin/env python3
"""step_fixed_D.py: the step between neighboring periods at one D, and its limit for k -> infinity (#1326, notes/STEP_FIXED_D.md)

    python3 solver/inner_conv/step_fixed_D.py table [--out=FILE]   data/step_fixed_D.csv: at each D the steps t_j = (P_{j+1} - P_j) n^1.5,
                                                n = D - 2, from cubic splines of hp/data/solutions_all_D.csv in ln n, and their limit
    python3 solver/inner_conv/step_fixed_D.py planted [--mutate=refuse|truth]   known limits through the same code, and lists with none
    python3 solver/inner_conv/step_fixed_D.py guess                step(j) - s against the least d of the plateau (data/plateau.csv)
                                                against a plain power of 1/k: rms of each fit (data/step_fixed_D_guess.csv)
    python3 solver/inner_conv/step_fixed_D.py turn [--out=FILE] [--mutate=turn]   steps between solutions solved at the same D, no
                                                spline: do they fall or rise with k (data/step_fixed_D_turn.csv)
Exit 1 when a check fails.  Needs numpy and scipy only (float64).

The limit.  Steps t_j for j >= KMIN, at k = j + 1/2.  Two ways, both on the last four steps:
  power  t = s + a k^-p, p on a grid 0.25 .. 4, (s, a) by least squares at each p, the p of least residual.  The value is its s.
  geo    Aitken delta-squared on the last three steps (a geometric approach).
Stated error = the larger of |s_power(all) - s_power(last step dropped)| and |s_power - s_geo|.  It is a spread over fit choices,
not an enclosure.  A limit is refused (the cell stays empty) when there are fewer than five steps, when the fitted p is below
1/2 (the steps then change like 1/k or slower, which has no finite limit), when the last differences do not shrink, or when the
stated error is above 1% of s.  These bars were fixed before the first run.
The interpolation error is the change of the spline when the knot nearest to D is left out; a cell with a gap above 0.35 in
ln n between knots around D is not used."""
import csv
import math
import os
import sys

import numpy as np
from scipy.interpolate import CubicSpline

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE))
CSV_ALL = f"{ROOT}/hp/data/solutions_all_D.csv"; CSV_PLATEAU = f"{ROOT}/solver/cauchy/data/plateau.csv"
OUT = f"{HERE}/data/step_fixed_D.csv"; OUT_GUESS = f"{HERE}/data/step_fixed_D_guess.csv"
DS = (6.5, 7, 8, 9, 10, 11, 12, 14, 16, 18, 20, 24, 28, 34, 40, 50, 60)
KMIN, BAR, PMIN, GAP = 2, 0.01, 0.5, 0.35
FIELDS = ["D", "n", "ks", "steps_times_n15", "interp_err", "limit", "err", "p", "limit_drop", "limit_geo", "verdict"]
mutate = next((a[9:] for a in sys.argv[1:] if a.startswith("--mutate=")), None)


def knots(path=CSV_ALL, col="Delta", log=False):
    R = {}
    for r in csv.DictReader(open(path)):
        if (path == CSV_PLATEAU or (r["best"] == "1" and r["D"] != "inf" and r["grade"] == "solved")) and float(r["D"]) > 5: R.setdefault(int(r["solution"]), {})[float(r["D"])] = float(r[col])
    out = {}
    for k, d in R.items():
        keep = []
        for D in sorted(d):
            if not keep or math.log((D - 2) / (keep[-1] - 2)) > 0.02: keep.append(D)
        out[k] = (np.log(np.array(keep) - 2), np.array([d[D] for D in keep]))
    if log: out = {k: (x, np.log(y)) for k, (x, y) in out.items()}
    return out


def value(K, k, D, gap=GAP):
    """(value, interpolation error) of solution k at D, or None when D is outside its knots or the gap is above GAP"""
    x, y = K[k]; t = math.log(D - 2)
    if t < x[0] - 1e-12 or t > x[-1] + 1e-12: return None
    i = int(np.searchsorted(x, t)); lo, hi = x[max(i - 1, 0)], x[min(i, len(x) - 1)]
    if hi - lo > gap: return None
    v = float(CubicSpline(x, y)(t)); j = int(np.argmin(abs(x - t))); keep = np.arange(len(x)) != j
    return v, abs(v - float(CubicSpline(x[keep], y[keep])(t)))


def steps_at(K, D):
    """list of (j, step times n^1.5, interpolation error of the step times n^1.5) for the run of solutions found at D"""
    n = D - 2; P = {k: value(K, k, D) for k in K}; out = []
    for j in range(KMIN, max(K)):
        if P.get(j) is None or P.get(j + 1) is None: continue
        out.append((j, (P[j + 1][0] - P[j][0]) * n ** 1.5, (P[j + 1][1] + P[j][1]) * n ** 1.5))
    return out


def power_fit(k, t):
    """(s, a, p) of t = s + a k^-p, p on the grid; the least residual"""
    best = None
    for p in np.arange(0.25, 4.0001, 0.05):
        A = np.column_stack([np.ones_like(k), k ** -p]); c, *_ = np.linalg.lstsq(A, t, rcond=None); r = float(np.sum((A @ c - t) ** 2))
        if best is None or r < best[0]: best = (r, c[0], c[1], p)
    return best[1:]


def aitken(t):
    a, b, c = t[-3:]; den = (c - b) - (b - a)
    return float(c - (c - b) ** 2 / den) if abs(den) > 1e-14 else float("nan")


def limit(k, t):
    """(verdict, s, err, p, s_drop, s_geo).  k, t: increasing k and the steps at them"""
    k = np.asarray(k, float); t = np.asarray(t, float)
    if len(t) < 5: return "few steps", *(float("nan"),) * 5
    s, a, p = power_fit(k[-4:], t[-4:]); s_drop = power_fit(k[-5:-1], t[-5:-1])[0]; s_geo = aitken(t)
    err = max(abs(s - s_drop), abs(s - s_geo) if s_geo == s_geo else float("inf"))
    d = np.diff(t[-4:])
    if mutate == "refuse": return "ok", s, err, p, s_drop, s_geo
    if p < PMIN: v = "p below 1/2"
    elif not (abs(d[-1]) < abs(d[-2]) and d[-1] * d[-2] > 0): v = "differences do not shrink"
    elif err > BAR * abs(s): v = "error above 1%"
    else: v = "ok"
    return v, s, err, p, s_drop, s_geo


def table(out):
    K = knots(); rows = []
    for D in DS:
        st = steps_at(K, D); ks = [j + 0.5 for j, *_ in st]; t = [x for _, x, _ in st]; ie = max([e for *_, e in st], default=float("nan"))
        v, s, err, p, sd, sg = limit(ks, t) if len(st) else ("no steps", *(float("nan"),) * 5)
        keep = v == "ok"; f = lambda x: f"{x:.4f}" if x == x else ""  # noqa: E731
        rows.append({"D": D, "n": D - 2, "ks": " ".join(str(j) for j, *_ in st), "steps_times_n15": " ".join(f"{x:.4f}" for x in t), "interp_err": f"{ie:.1e}" if ie == ie else "",
                     "limit": f(s) if keep else "", "err": f(err) if keep else "", "p": f"{p:.2f}" if p == p else "", "limit_drop": f(sd), "limit_geo": f(sg), "verdict": v})
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, FIELDS); w.writeheader(); w.writerows(rows)
    for r in rows: print(f"D {r['D']:5}  j {r['ks']:22}  limit {r['limit'] or '-':>8} ± {r['err'] or '-':>6}  p {r['p']:>5}  {r['verdict']}   steps {r['steps_times_n15']}")
    print("wrote", out)


def planted():
    """known limits and lists with none, through limit()"""
    ks = np.arange(2, 12) + 0.5; bad = 0
    cases = [("limit 14.5, correction 3 k^-1.5", 14.5 + 3 * ks ** -1.5, 14.5, True), ("limit 15.2, correction -4 k^-2", 15.2 - 4 * ks ** -2.0, 15.2, True),
             ("limit 14.0, correction 2 k^-1", 14.0 + 2 / ks, 14.0, True), ("limit 15.0 geometric 0.6^k", 15.0 + 2 * 0.6 ** ks, 15.0, True),
             ("linear growth 15 + 0.3 k", 15 + 0.3 * ks, None, False), ("log growth 15 + 0.5 ln k", 15 + 0.5 * np.log(ks), None, False),
             ("oscillation 15 + 0.5 sin k", 15 + 0.5 * np.sin(ks), None, False), ("rise then fall", 15 + 0.4 * ks * np.exp(-ks / 6), None, False)]
    for name, t, truth, ok in cases:
        v, s, err, p, *_ = limit(ks, t); accepted = v == "ok"
        good = accepted == ok and (not ok or abs(s - truth) <= max(err * (1 + 1e-9), 1e-9))
        if mutate == "truth" and ok: good = abs(s - truth - 0.2) <= max(err * (1 + 1e-9), 1e-9)
        bad += not good
        print(f"{'ok  ' if good else 'FAIL'} {name:34} verdict {v:26} s {s:8.4f} ± {err:.4f} p {p:.2f}" + (f"  truth {truth}" if truth else ""))
    print("planted:", "all pass" if not bad else f"{bad} fail"); return bad


def guess():
    """t_j - s against the least d of solution j + 1 (and of j), against a plain power of 1/k, at each D with a limit-free comparison:
    each model is fitted to the last five steps (four where only four exist), two parameters (s, a) for d and for k^-1 and k^-2,
    three for k^-p (a reference with one more parameter).  The d_min of solution j is interpolated in ln n and ln d_min"""
    K, Kd = knots(), knots(CSV_PLATEAU, "dmin", log=True); rows = []
    for D in DS:
        if D > 30: continue
        st = [x for x in steps_at(K, D) if x[0] >= 3]
        if len(st) < 4: continue
        st = st[-5:]; kk = np.array([j + 0.5 for j, *_ in st]); t = np.array([x for _, x, _ in st])
        dm = {j: value(Kd, j, D, 1.0) for j in range(2, 14) if j in Kd}; dm = {j: (math.exp(v[0]),) for j, v in dm.items() if v}
        if any(j not in dm or j + 1 not in dm for j, *_ in st): continue
        res = {}
        for name, x in (("d_upper", np.array([dm[j + 1][0] for j, *_ in st])), ("d_lower", np.array([dm[j][0] for j, *_ in st])), ("1/k", 1 / kk), ("1/k^2", kk ** -2.0)):
            A = np.column_stack([np.ones_like(x), x]); c, *_ = np.linalg.lstsq(A, t, rcond=None); res[name] = (float(np.sqrt(np.mean((A @ c - t) ** 2))), float(c[0]))
        s, a, p = power_fit(kk, t); A = np.column_stack([np.ones_like(kk), kk ** -p]); res["k^-p"] = (float(np.sqrt(np.mean((A @ [s, a] - t) ** 2))), float(s))
        rows.append({"D": D, "j_last": st[-1][0], **{f"rms_{m}": f"{v[0]:.2e}" for m, v in res.items()}, **{f"s_{m}": f"{v[1]:.4f}" for m, v in res.items()}})
        print(f"D {D:5} steps {t.round(3)}  rms: " + "  ".join(f"{m} {v[0]:.1e}" for m, v in res.items()) + "   s: " + " ".join(f"{m} {v[1]:.3f}" for m, v in res.items()))
    if rows:
        with open(OUT_GUESS, "w", newline="") as fh:
            w = csv.DictWriter(fh, list(rows[0])); w.writeheader(); w.writerows(rows)
        print("wrote", OUT_GUESS)
    return rows


def ratios():
    """at a D where solutions_all_D.csv and plateau.csv both have rows for four neighboring solutions j .. j + 3 at that very D (no interpolation): the guess
    step_i = s + a d_(i+1) gives (t_(j+2) - t_(j+1)) / (t_(j+1) - t_j) = (d_(j+3) - d_(j+2)) / (d_(j+2) - d_(j+1)) with no s and no a; print both sides, and the
    1/k^p value for p = 1 and 2"""
    P = {}; Dd = {}
    for r in csv.DictReader(open(CSV_ALL)):
        if r["best"] == "1" and r["D"] != "inf" and r["grade"] == "solved": P[(int(r["solution"]), float(r["D"]))] = float(r["Delta"])
    for r in csv.DictReader(open(CSV_PLATEAU)): Dd[(int(r["solution"]), float(r["D"]))] = float(r["dmin"])
    out = []
    for D in sorted({d for _, d in Dd}):
        ks = sorted(k for k in range(2, 20) if (k, D) in P and (k, D) in Dd)
        run = [k for k in ks if all(q in ks for q in range(k, k + 4))]
        for j in run[:1]:
            n = D - 2; t = {q: (P[(q + 1, D)] - P[(q, D)]) * n ** 1.5 for q in range(j, j + 3)}; d = {q: Dd[(q, D)] for q in range(j, j + 4)}
            lhs = (t[j + 2] - t[j + 1]) / (t[j + 1] - t[j]); rhs = (d[j + 3] - d[j + 2]) / (d[j + 2] - d[j + 1])
            pw = [((j + 2.5) / (j + 1.5)) ** -(p + 1) for p in (1, 2)]
            out.append((D, j, lhs, rhs, *pw))
            print(f"D {D:g}, solutions {j}..{j + 3}: ratio of step differences {lhs:+.3f}; the guess's {rhs:+.3f}; 1/k: {pw[0]:.3f}, 1/k^2: {pw[1]:.3f}")
    if not out: print("no D with four neighboring solutions in both tables at one D")
    return out


def trend(t, e):
    """falls, rises, turns (falls, then rises) or unclear, for steps t with errors e; a change inside its error is unclear"""
    s = [0 if abs(b - a) <= ea + eb else (1 if b > a else -1) for a, b, ea, eb in zip(t, t[1:], e, e[1:])]
    if 0 in s or s != sorted(s): return "unclear"
    return "falls" if s[-1] < 0 else "rises" if s[0] > 0 else "turns"


def turn(out):
    known = [([3, 2, 1.5, 1.2], "falls"), ([1, 2, 2.5, 2.7], "rises"), ([3, 2, 1.9, 2.1], "turns"), ([3, 2, 2.0005, 2.1], "unclear"), ([1, 2, 1.5, 1.7], "unclear")]
    if mutate == "turn": known[0][0][3] = 1.7
    bad = [k for k, v in known if trend(k, [1e-3] * 4) != v]
    print("planted lists: " + (f"FAIL {bad}" if bad else f"all {len(known)} read as planted"))
    P = {}
    for r in csv.DictReader(open(CSV_ALL)):
        if r["best"] == "1" and r["D"] != "inf" and r["grade"] == "solved" and 10 <= float(r["D"]) <= 32: P.setdefault(float(r["D"]), {})[int(r["solution"])] = (float(r["Delta"]), float(r["error"] or 0))
    rows = []
    for D in sorted(P):
        ks = sorted(P[D]); run = [ks[-1]]
        while run[0] - 1 in P[D] and run[0] > KMIN: run.insert(0, run[0] - 1)
        if len(run) < 4: continue
        c = (D - 2) ** 1.5; t = [(P[D][b][0] - P[D][a][0]) * c for a, b in zip(run, run[1:])]; e = [(P[D][b][1] + P[D][a][1]) * c for a, b in zip(run, run[1:])]
        v = trend(t, e); i = int(np.argmin(t))
        rows.append([f"{D:g}", run[0], run[-1], " ".join(f"{x:.5f}" for x in t), f"{max(e):.1e}", f"{run[i]}-{run[i + 1]}" if v == "turns" else "", v])
        print(f"D {D:<6g} solutions {run[0]}-{run[-1]}: " + " ".join(f"{x:.4f}" for x in t) + f"  (error {max(e):.0e})  {v}" + (f", least at {run[i]}-{run[i + 1]}" if v == "turns" else ""))
    if out and not mutate:
        with open(out, "w", newline="") as fh: w = csv.writer(fh, lineterminator="\n"); w.writerow(["D", "first", "last", "steps_times_n15", "largest_error", "least_step", "trend"]); w.writerows(rows)
    return bool(bad)


if __name__ == "__main__":
    o = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
    if "turn" in sys.argv: sys.exit(1 if turn(o.get("out", f"{HERE}/data/step_fixed_D_turn.csv")) else 0)
    if "planted" in sys.argv: sys.exit(1 if planted() else 0)
    if "guess" in sys.argv: guess(); sys.exit(0)
    if "ratios" in sys.argv: ratios(); sys.exit(0)
    if "table" in sys.argv: table(o.get("out", OUT)); sys.exit(0)
    print(__doc__); sys.exit(2)
