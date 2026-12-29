#!/usr/bin/env python3
"""miss_shapes.py: does the shape of a rule's misses help the other calculations? (#1326, notes/MISS_SHAPES.md)

The method of plot_chain_forecast.py: a table with two indices (a row k, a place s); subtract the rule in use; look at each
row's misses as a curve over the scaled place; carry the curve on in k from the three rows before.  Here it is run on every
table where a rule predicts a number that was solved later.

    miss_shapes.py list [--csv=FILE]                  the entries, their rule, table, rows, and whether the test can run
    miss_shapes.py test [--csv=FILE] [--summary=FILE] each left-out value with the rule's miss, the carried-on bend's, and the plain polynomial's; one summary row per entry
    miss_shapes.py plant [--csv=FILE]                 controls: a planted bend must help, planted scatter must not, shuffled row labels must not
    miss_shapes.py directions [--csv=FILE]            the ellipse of the misses of two numbers guessed together
    miss_shapes.py forecast [--csv=FILE]              the values not solved yet, beside the rule in use
    miss_shapes.py svg [--out=FILE]                   one row per entry: the worst miss now and with the bend
    miss_shapes.py blind [--csv=FILE]                 the ten blind tests of notes/EVEN_SPACING.md 7 with the bend
    miss_shapes.py second                             a second implementation of entry a (plain lists, linear interpolation); exit 1 when it disagrees
    miss_shapes.py check [--mutate=NAME]              all controls, exit 1 on a failure.  NAME: sign (the bend's sign flipped), nobend (the planted
                                                      bend left out), scatter (the scatter plant given a bend), labels (real labels kept in the shuffle)

Rows, places and the left-out values (all from stored tables; no value is solved here):
  a  the period law at finite D (limit_next.py): rows are solutions, place ln(k/n); y = ln Delta; the rule is the law's Delta
  b  Delta at D = infinity, solutions to 100: rows are windows of the fit omega^2 = STEP k + b sqrt(k) + c fitted to solutions B/2..B
     (plot_ladder_inf.py beyond), place ln(k/B)/ln 2 over the solutions B < k <= 2B
  c  the polynomial in 1/(D - 2) of one solution (delta_nodes.py): the lowest 30% of a solution's solved D are left out, the
     polynomial of degree 6 is fitted by la.polyfit to the rest; place (1/(D-2) - z_cut)/z_cut below the lowest kept D
  d  the step between solutions at one D (step_fixed_D.py): rows are D, place the step's number j; the rule t = s + a/j^2 from the first two steps
  e  the walk's grid and start at low D (hp/data/points_log_*.csv: cone_max, cone_min, u0): rows are solutions; the rule is a line in ln q against
     ln(D - 3) through the four highest D; place ln((D4 - 3)/(D - 3)) below the fourth
  f  the exponent at the Cauchy horizon (solver/cauchy/data/cauchy_horizon.csv): rows are solutions, place ln D; the rule is (D - 4)/2, y = epsilon

For each left-out value at place s of row k (the three rows immediately below k, all of whose places must cover s; --cover=nearest takes
the three nearest rows that cover s instead, which at k = 15 and up reaches back to solutions 5 to 7):
  rule   the rule's miss r - y
  bend   rule's miss minus the Lagrange extrapolation, in the key of the row, of those three rows' misses at s
  rival  the Lagrange extrapolation of the same three rows' y at s, with no rule
A HELP, written before the test: at least MIN_VALUES left-out values, the worst |bend| at most HALVE times the worst |rule|,
the median |bend| no larger than the median |rule|, and the gain in the worst (rule - bend) larger than the largest stored error of
those values.  A help over the rival is the worst |bend| below the worst |rival|.  Error bars here are neither fits nor
enclosures: they are the worst and the median over the left-out values, and the stored errors are the tables' own estimates."""

import csv
import math
import os
import sys

import numpy as np
from scipy.interpolate import CubicSpline

OPT = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
CMD = [a for a in sys.argv[1:] if not a.startswith("--")][:1]
sys.argv = sys.argv[:1]
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..")
sys.path[:0] = [os.path.join(ROOT, "solver", "proof"), os.path.join(ROOT, "hp")]
import la  # noqa: E402
import data_graphs as G  # noqa: E402

HALVE = 0.5
MIN_VALUES = 3
STEP = 1.89506
MUT = OPT.get("mutate", "")


def rd(path):
    return list(csv.DictReader(open(os.path.join(ROOT, path))))


def f(x, d=0.0):
    try:
        return float(x)
    except (TypeError, ValueError):
        return d


class Row:
    def __init__(self, key, s, y, r, e, tol=0.0):
        o = np.argsort(s)
        self.id, self.tol = key, tol
        self.key, self.s, self.y, self.r, self.e = key, *(np.asarray(v, float)[o] for v in (s, y, r, e))
        keep = [0]
        for i in range(1, len(self.s)):
            if self.s[i] - self.s[keep[-1]] > max(tol, 1e-12):
                keep.append(i)
        k = np.array(keep)
        self.lo, self.hi = self.s[0], self.s[-1]
        self.ok = len(k) >= 3
        if self.ok:
            self.cm = CubicSpline(self.s[k], (self.r - self.y)[k])
            self.cy = CubicSpline(self.s[k], self.y[k])
            self.lo, self.hi = self.s[k[0]], self.s[k[-1]]


class Entry:
    def __init__(self, name, what, rule, table, rows, scale=100.0, unit="%", var="k", groups=None):
        self.name, self.what, self.rule, self.table = name, what, rule, table
        self.groups = groups or [(name, lambda k: True)]
        self.rows = sorted(rows, key=lambda r: r.key)
        self.scale, self.unit, self.var = scale, unit, var


def lagrange(vs, v):
    return np.array([np.prod([(v - vj) / (vi - vj) for j, vj in enumerate(vs) if j != i]) for i, vi in enumerate(vs)])


LAG = int(OPT.get("lag", 0))
VAR = OPT.get("var", "k")
VARS = ("k", "inv", "sqrt")


def tr(entry, key, var):
    if entry.var == "ln B":
        return key
    return {"k": key, "inv": 1 / key, "sqrt": key ** -0.5}[var]


def values(entry, keys=None, var=None):
    var = var or VAR
    if var == "auto":
        return values_auto(entry, keys)
    return values_fixed(entry, keys, var)


def values_auto(entry, keys=None):
    runs = {v: values_fixed(entry, keys, v) for v in VARS}
    ids = [r.id for r in sorted(entry.rows, key=lambda r: r.key)]
    out = []
    for ti, rid in enumerate(ids):
        if ti == 0:
            continue
        prev = ids[ti - 1]
        score = {v: max((abs(x[3]) for x in runs[v] if x[0] == prev), default=math.inf) for v in VARS}
        if min(score.values()) == math.inf:
            continue
        best = min(VARS, key=lambda v: score[v])
        out += [x for x in runs[best] if x[0] == rid]
    return out


def values_fixed(entry, keys=None, var="k"):
    rows = entry.rows
    if keys is not None:
        order = sorted(rows, key=lambda r: r.id)
        for r, k in zip(order, keys):
            r.key = k
        rows = sorted(order, key=lambda r: r.key)
    out = []
    for t in rows:
        before = [r for r in rows if r.key < t.key and r.ok]
        for i, s in enumerate(t.s):
            if OPT.get("cover") == "nearest":
                cover = [r for r in before if r.lo <= s <= r.hi][-3:]
            else:
                if len(before) < 3 + LAG:
                    continue
                cover = before[len(before) - 3 - LAG: len(before) - LAG]
                if any(not r.lo <= s <= r.hi for r in cover):
                    continue
            if len(cover) < 3:
                continue
            w = lagrange([tr(entry, r.key, var) for r in cover], tr(entry, t.key, var))
            m = sum(wi * r.cm(s) for wi, r in zip(w, cover))
            y = sum(wi * r.cy(s) for wi, r in zip(w, cover))
            m0 = t.r[i] - t.y[i]
            sg = -1.0 if MUT == "sign" else 1.0
            out.append((t.id, s, m0, m0 - sg * m, y - t.y[i], t.e[i], [r.id for r in cover]))
    return out


def verdict(vals, scale=100.0):
    if not vals:
        return dict(n=0, helps=False, over_rival=False, worst_rule=math.nan, worst_bend=math.nan, worst_rival=math.nan, med_rule=math.nan, med_bend=math.nan, med_rival=math.nan, gain=math.nan, err=math.nan, rows=0, rows_better=0, rms_rule=math.nan, rms_bend=math.nan, rms_rival=math.nan)
    a = np.array([[abs(v[2]), abs(v[3]), abs(v[4])] for v in vals]) * scale
    err = max(v[5] for v in vals) * scale
    w, m = a.max(0), np.median(a, 0)
    rms = np.sqrt((a**2).mean(0))
    rows = sorted({v[0] for v in vals})
    better = sum(max(abs(v[3]) for v in vals if v[0] == k) < max(abs(v[2]) for v in vals if v[0] == k) for k in rows)
    helps = len(vals) >= MIN_VALUES and w[1] <= HALVE * w[0] and m[1] <= m[0] and (w[0] - w[1]) > err
    return dict(n=len(vals), helps=bool(helps), over_rival=bool(w[1] < w[2]), worst_rule=w[0], worst_bend=w[1], worst_rival=w[2], med_rule=m[0], med_bend=m[1], med_rival=m[2], gain=w[0] - w[1], err=err, rows=len(rows), rows_better=better, rms_rule=rms[0], rms_bend=rms[1], rms_rival=rms[2])


def build_a():
    by = {}
    for r in rd("solver/inner_conv/data/limit_miss_table.csv"):
        if r["suspect"] == "1":
            continue
        by.setdefault(int(r["solution"]), []).append(r)
    rows = [Row(k, [math.log(f(r["x"])) for r in v], [math.log(f(r["Delta_solved"])) for r in v], [math.log(f(r["Delta_law"])) for r in v], [f(r["error_percent"]) / 100 for r in v], 0.01) for k, v in by.items()]
    return Entry("a", "period law at finite D", "limit_next.py law", "limit_miss_table.csv", rows, groups=[("a6-11", lambda k: k <= 11), ("a15-50", lambda k: k >= 15)])


def ladder_inf():
    S = {int(r["solution"]): f(r["Delta"]) for r in rd("solver/inner_conv/data/ladder_law_states.csv")}
    E = {}
    for r in rd("solver/inner_conv/data/ladder_law_solutions.csv"):
        k = int(r["solution"])
        E[k] = max(abs(f(r["Delta_change_at_last_M"])), abs(f(r["Delta_change_at_higher_J"]))) / S[k]
    return S, E


def fit_b(S, lo, hi):
    ks = [k for k in sorted(S) if lo <= k <= hi]
    A = np.array([[math.sqrt(k), 1.0] for k in ks])
    yv = np.array([(2 * math.pi / S[k]) ** 2 - STEP * k for k in ks])
    return la.lstsq(A, yv, cov=False).x


def law_b(bc, k):
    return math.log(2 * math.pi / math.sqrt(STEP * k + bc[0] * math.sqrt(k) + bc[1]))


def build_b():
    S, E = ladder_inf()
    rows = []
    for i in range(10):
        B = 50 * 0.8**i
        lo, hi = math.ceil(B / 2), math.floor(B)
        if hi - lo < 2:
            continue
        bc = fit_b(S, lo, hi)
        ks = [k for k in sorted(S) if B < k <= 2 * B]
        if len(ks) < 3:
            continue
        rows.append(Row(math.log(B), [math.log(k / B) / math.log(2) for k in ks], [math.log(S[k]) for k in ks], [law_b(bc, k) for k in ks], [E[k] for k in ks]))
    return Entry("b", "Delta at D = infinity, solutions to 100", "omega^2 = STEP k + b sqrt k + c", "ladder_law_states.csv", rows, var="ln B")


def build_c(frac=0.3, deg=6, name="c"):
    by = {}
    for r in rd("hp/data/solutions_all_D.csv"):
        if r["best"] == "1" and r["grade"] == "solved" and r["D"] != "inf" and 3 <= int(r["solution"]) <= 11:
            by.setdefault(int(r["solution"]), {})[float(r["D"])] = (f(r["Delta"]), f(r["error"], 1e-12))
    rows = []
    for k, d in by.items():
        Ds = sorted(d, reverse=True)
        n = len(Ds)
        cut = n - max(1, int(frac * n))
        keep, hid = Ds[:cut], Ds[cut:]
        z = lambda D: 1 / (D - 2)
        zc = z(keep[-1])
        c = la.polyfit([z(D) / zc for D in keep], [math.log(d[D][0]) for D in keep], deg)
        rows.append(Row(k, [z(D) / zc - 1 for D in hid], [math.log(d[D][0]) for D in hid], [float(np.polyval(c, z(D) / zc)) for D in hid], [d[D][1] / d[D][0] for D in hid], 0.02))
    return Entry(name, f"period against D, lowest {int(frac * 100)}% left out", f"polynomial of degree {deg} in 1/(D - 2)", "solutions_all_D.csv", rows)


def build_c3(m=8):
    by = {}
    for r in rd("hp/data/solutions_all_D.csv"):
        if r["best"] == "1" and r["grade"] == "solved" and r["D"] != "inf" and 3 <= int(r["solution"]) <= 11:
            by.setdefault(int(r["solution"]), {})[float(r["D"])] = (f(r["Delta"]), f(r["error"], 1e-12))
    rows = []
    for k, d in by.items():
        Ds = sorted(d, reverse=True)
        zs = [1 / (D - 2) for D in Ds]
        lo, hi = zs[0], zs[-1]
        want = [lo + (hi - lo) * (1 - math.cos(math.pi * i / (m - 1))) / 2 for i in range(m)]
        keep = sorted({min(range(len(zs)), key=lambda j: abs(zs[j] - w)) for w in want})
        if len(keep) < m:
            continue
        sc = lambda z: 2 * (z - lo) / (hi - lo) - 1
        c = la.polyfit([sc(zs[j]) for j in keep], [math.log(d[Ds[j]][0]) for j in keep], m - 1)
        hid = [j for j in range(len(zs)) if j not in keep]
        rows.append(Row(k, [(zs[j] - lo) / (hi - lo) for j in hid], [math.log(d[Ds[j]][0]) for j in hid], [float(np.polyval(c, sc(zs[j]))) for j in hid], [d[Ds[j]][1] / d[Ds[j]][0] for j in hid], 0.005))
    return Entry("c3", f"period against D from {m} solves at Chebyshev nodes", f"polynomial of degree {m - 1} in 1/(D - 2) through {m} points", "solutions_all_D.csv", rows)


def build_d():
    rows = []
    for r in rd("solver/inner_conv/data/step_fixed_D.csv"):
        D = f(r["D"])
        ks = [int(q) for q in r["ks"].split()]
        t = [f(q) for q in r["steps_times_n15"].split()]
        if D < 11 or D > 20 or len(t) < 5:
            continue
        A = np.array([[1.0, 1.0 / j**2] for j in ks[:2]])
        c = la.lstsq(A, np.array(t[:2]), cov=False).x
        j = ks[2:]
        rows.append(Row(D, j, [math.log(q) for q in t[2:]], [math.log(c[0] + c[1] / q**2) for q in j], [f(r["interp_err"]) / q for q in t[2:]]))
    return Entry("d", "step between solutions at one D", "t = s + a/j^2 from the first two steps", "step_fixed_D.csv", rows, var="D")


def points_rows():
    R = []
    for n in ("s4", "s5", "s6_s11"):
        R += rd(f"hp/data/points_log_{n}.csv")
    by = {}
    for r in R:
        by.setdefault(int(r["solution"]), []).append(r)
    return by


def build_e(q, name):
    rows = []
    for k, v in sorted(points_rows().items()):
        v = sorted(v, key=lambda r: -f(r["D"]))
        if len(v) < 7:
            continue
        x = [math.log(f(r["D"]) - 3) for r in v]
        yy = [math.log(f(r[q])) for r in v]
        c = la.polyfit(x[:4], yy[:4], 1)
        hid = range(4, len(v))
        rows.append(Row(k, [x[3] - x[i] for i in hid], [yy[i] for i in hid], [float(np.polyval(c, x[i])) for i in hid], [0.0 for _ in hid]))
    return Entry(name, f"walk's {q} at low D", "line in ln q against ln(D - 3) through four points", "points_log_*.csv", rows)


def build_f():
    top = {}
    for r in rd("solver/cauchy/data/cauchy_horizon.csv"):
        if r["harmonics"] == "" and 4 <= int(r["solution"]) <= 11:
            key = (int(r["solution"]), f(r["D"]))
            if key not in top or f(r["M"]) > f(top[key]["M"]):
                top[key] = r
    by = {}
    for (k, _), r in top.items():
        by.setdefault(k, []).append(r)
    rows = []
    for k, v in by.items():
        D = [f(r["D"]) for r in v]
        rows.append(Row(k, [math.log(d) for d in D], [math.log(f(r["eps"])) for r in v], [math.log((d - 4) / 2) for d in D], [1e-6 / f(r["eps"]) for r in v], 0.02))
    return Entry("f", "exponent at the Cauchy horizon", "epsilon = (D - 4)/2", "cauchy_horizon.csv", rows)


def entries():
    return [build_a(), build_b(), build_c(), build_c(0.1, 4, "c2"), build_c3(), build_d(), build_e("cone_max", "e1"), build_e("cone_min", "e2"), build_e("u0", "e3"), build_f()]


SKIPPED = [
    ("g1", "critical exponent gamma(D), low D", "gamma_all.csv has one index (D)", "solution 1 at one index: nothing to carry on in k"),
    ("g2", "growing modes at finite D", "mode_finite.csv", "solutions 2 to 5 with unequal D lists"),
    ("g3", "growing rates at D = infinity", "mode_field.csv, cone_law_echo.csv", "task chainbend; the chain's own test is plot_chain_forecast.py"),
]


def modes_by_D():
    by = {}
    for r in rd("solver/inner_conv/data/mode_finite.csv"):
        if r["D"] != "inf":
            by.setdefault(int(r["solution"]), set()).add(float(r["D"]))
    return by


def pick(vals, pred):
    return [v for v in vals if pred(v[0])]


def cmd_list(out=None):
    rows = []
    for e in entries():
        v = values(e)
        rows.append([e.name, e.what, e.rule, e.table, len(e.rows), ",".join(str(round(r.id, 3)) for r in e.rows), len(v), "yes" if len(v) >= MIN_VALUES else "no: fewer than 3 testable values"])
    m = modes_by_D()
    g = len(rd("hp/data/gamma_all.csv"))
    for n, w, t, why in SKIPPED:
        extra = {"g1": f"{g} rows, one index", "g2": "values of D per solution: " + "; ".join(f"{k}:{len(v)}" for k, v in sorted(m.items())), "g3": "7 solutions"}[n]
        rows.append([n, w, "none stored", t, 0, "", 0, f"no: {why} ({extra})"])
    write(out, ["entry", "what", "rule_in_use", "table", "rows", "keys", "testable_values", "can_run"], rows)
    for r in rows:
        print(" | ".join(map(str, r)))


def write(path, head, rows):
    if path:
        with open(path, "w", newline="") as fh:
            c = csv.writer(fh, lineterminator="\n")
            c.writerow(head)
            c.writerows(rows)


def variables():
    return [OPT["var"]] if "var" in OPT else ["k", "auto"]


def cmd_test(out=None, summ=None):
    lines, srows = [], []
    for var, e in ((v, e) for v in variables() for e in entries()):
        vals = values(e, var=var)
        for key, s, m0, mb, mr, err, cov in vals:
            lines.append([e.name, var, f"{key:.5g}", f"{s:.5f}", f"{m0 * e.scale:+.5f}", f"{mb * e.scale:+.5f}", f"{mr * e.scale:+.5f}", f"{err * e.scale:.2g}", " ".join(f"{c:.4g}" for c in cov)])
        for gname, pred in e.groups:
            v = verdict(pick(vals, pred), e.scale)
            srows.append([gname, var, e.unit, v["n"], v["rows"], v["rows_better"], f"{v['worst_rule']:.4g}", f"{v['worst_bend']:.4g}", f"{v['worst_rival']:.4g}", f"{v['med_rule']:.4g}", f"{v['med_bend']:.4g}", f"{v['med_rival']:.4g}", f"{v['err']:.2g}", f"{v['rms_rule']:.4g}", f"{v['rms_bend']:.4g}", f"{v['rms_rival']:.4g}", int(v["helps"]), int(v["over_rival"])])
            print(f"{gname:7s} {var:4s} n={v['n']:3d} rows={v['rows']:2d} better={v['rows_better']:2d}  worst rule {v['worst_rule']:.4g} bend {v['worst_bend']:.4g} rival {v['worst_rival']:.4g} {e.unit}; median {v['med_rule']:.4g} {v['med_bend']:.4g} {v['med_rival']:.4g}; stored err {v['err']:.2g}; helps {v['helps']} over rival {v['over_rival']}")
    write(out, ["entry", "variable", "row", "place", "rule_miss", "bend_miss", "rival_miss", "stored_error", "rows_used"], lines)
    write(summ, ["entry", "variable", "unit", "values", "rows", "rows_better", "worst_rule", "worst_bend", "worst_rival", "median_rule", "median_bend", "median_rival", "stored_error", "rms_rule", "rms_bend", "rms_rival", "helps", "bend_beats_rival"], srows)
    return srows


def plant(e, kind, rng):
    import copy
    e2 = copy.deepcopy(e)
    allm = np.concatenate([r.r - r.y for r in e.rows])
    amp = float(np.sqrt(np.mean(allm**2)))
    keys = [r.id for r in e.rows]
    k0, k1 = min(keys), max(keys)
    s0, s1 = min(r.s.min() for r in e.rows), max(r.s.max() for r in e.rows)
    for r in e2.rows:
        n = len(r.s)
        t = (r.s - s0) / ((s1 - s0) or 1)
        psi = math.exp(-(r.id - k0) / ((k1 - k0) or 1))
        shape = amp * 1.5 * psi * (np.cos(2.5 * t) * 0.6 + 0.4 * t)
        if kind == "bend":
            m = shape * (0 if MUT == "nobend" else 1)
        else:
            m = rng.normal(0, amp, n) if MUT != "scatter" else shape
        y = r.r - m + rng.normal(0, 1, n) * r.e
        rr = Row(r.id, r.s, y, r.r, r.e, r.tol)
        r.y, r.cm, r.cy, r.ok, r.lo, r.hi = rr.y, rr.cm if rr.ok else None, rr.cy if rr.ok else None, rr.ok, rr.lo, rr.hi
    return e2


def cmd_plant(out=None, seeds=20):
    rows = []
    for var, e in ((v, e) for v in variables() for e in entries()):
        for gname, pred in e.groups:
            real = verdict(pick(values(e, var=var), pred), e.scale)
            res = {}
            for kind in ("bend", "scatter"):
                h, ratio = [], []
                for sd in range(seeds):
                    v = verdict(pick(values(plant(e, kind, np.random.default_rng(1000 + sd)), var=var), pred), e.scale)
                    h.append(v["helps"])
                    ratio.append(v["worst_bend"] / v["worst_rule"] if v["n"] else math.nan)
                res[kind] = (float(np.mean(h)), float(np.nanmedian(ratio)))
            rows.append([gname, var, real["n"], f"{res['bend'][0]:.2f}", f"{res['bend'][1]:.3f}", f"{res['scatter'][0]:.2f}", f"{res['scatter'][1]:.3f}"])
            print(f"{gname:7s} {var:4s} values {real['n']:3d}  planted bend helps in {res['bend'][0]:.2f} of {seeds} seeds (median worst ratio {res['bend'][1]:.3f}); planted scatter helps in {res['scatter'][0]:.2f} (ratio {res['scatter'][1]:.3f})")
    write(out, ["entry", "variable", "values", "bend_plant_help_fraction", "bend_plant_median_ratio", "scatter_plant_help_fraction", "scatter_plant_median_ratio"], rows)
    return rows


def shuffled(e, pred, var, n=200):
    import copy
    rng = np.random.default_rng(7)
    h, ratio = [], []
    keys = [r.id for r in e.rows]
    for _ in range(n):
        e2 = copy.deepcopy(e)
        v = verdict(pick(values(e2, rng.permutation(keys) if MUT != "labels" else keys, var=var), pred), e.scale)
        h.append(v["helps"])
        ratio.append(v["worst_bend"] / v["worst_rule"] if v["n"] else math.nan)
    return float(np.mean(h)), float(np.nanmedian(ratio))


def cmd_shuffle(out=None):
    rows = []
    for var, e in ((v, e) for v in variables() for e in entries()):
        for gname, pred in e.groups:
            real = verdict(pick(values(e, var=var), pred), e.scale)
            fh, med = shuffled(e, pred, var)
            rows.append([gname, var, real["n"], int(real["helps"]), f"{real['worst_bend'] / real['worst_rule']:.3f}" if real["n"] else "", f"{fh:.3f}", f"{med:.3f}"])
            print(f"{gname:7s} {var:4s} real helps {real['helps']}, ratio {rows[-1][4]}; labels shuffled: helps in {fh:.3f} of 200, median ratio {med:.3f}")
    write(out, ["entry", "variable", "values", "real_helps", "real_worst_ratio", "shuffle_help_fraction", "shuffle_median_ratio"], rows)
    return rows


def ellipse(vecs):
    M = np.array(vecs, float)
    C = (M.T @ M) / len(M)
    e = la.eigh(C)
    w, v = e.w, e.v
    ang = math.degrees(math.atan2(v[1, 1], v[0, 1])) % 180
    return M.mean(0), math.sqrt(max(w[1], 0)), math.sqrt(max(w[0], 0)), ang, float(w[1] / (w[0] + w[1]))


def quad(xs, ys, x):
    return float(np.dot(lagrange(xs, x), ys))


def climb_misses():
    S = {int(r["solution"]): (f(r["omega"]), f(r["A"])) for r in rd("solver/inner_conv/data/ladder_law_states.csv")}
    ks = sorted(S)
    rows = []
    for n in ks:
        prev = [m for m in ks if m < n][-3:]
        if len(prev) < 3 or n < 4:
            continue
        P = [math.sqrt(quad([math.sqrt(m + 1) for m in prev], [S[m][c] ** 2 for m in prev], math.sqrt(n + 1))) for c in (0, 1)]
        last = S[prev[-1]]
        a = [S[n][0] - P[0], S[n][1] - P[1]]
        step = [P[0] - last[0], P[1] - last[1]]
        rows.append(dict(n=n, prev=prev, a=a, off=[a[0] / step[0], a[1] / step[1]], step=step))
    for i, r in enumerate(rows):
        pr = [q for q in rows[:i] if q["n"] in range(r["prev"][0], r["n"] + 1)][-3:]
        r["bend"] = None
        if len(pr) == 3:
            ext = [quad([q["n"] for q in pr], [q["a"][c] for q in pr], r["n"]) for c in (0, 1)]
            r["bend"] = [(r["a"][c] - ext[c]) / r["step"][c] for c in (0, 1)]
    return rows


def lowd_misses(q2):
    out = []
    for k, v in sorted(points_rows().items()):
        v = sorted(v, key=lambda r: -f(r["D"]))
        t = [math.log(f(r["D"]) - 3) for r in v]
        Y = [[math.log(f(r["Delta"])) for r in v], [math.log(f(r[q2])) for r in v]]
        rows = []
        for i in range(3, len(v)):
            pi = [i - 3, i - 2, i - 1]
            P = [quad([t[j] for j in pi], [Y[c][j] for j in pi], t[i]) for c in (0, 1)]
            a = [Y[c][i] - P[c] for c in (0, 1)]
            step = [P[c] - Y[c][i - 1] for c in (0, 1)]
            rows.append(dict(n=k, i=i, a=a, off=[a[c] / step[c] for c in (0, 1)], step=step, t=t[i], bend=None))
        for j, r in enumerate(rows):
            if j >= 3:
                pr = rows[j - 3:j]
                ext = [quad([q["t"] for q in pr], [q["a"][c] for q in pr], r["t"]) for c in (0, 1)]
                r["bend"] = [(r["a"][c] - ext[c]) / r["step"][c] for c in (0, 1)]
        out += rows
    return out


def cmd_directions(out=None):
    res = []

    def add(pair, block, rows):
        for ver, key in (("rule", "off"), ("bend", "bend")):
            vec = [r[key] for r in rows if r[key] is not None]
            if len(vec) < 3:
                continue
            m, L, S_, ang, share = ellipse(vec)
            res.append([pair, block, ver, len(vec), f"{m[0]:+.3e}", f"{m[1]:+.3e}", f"{L:.3e}", f"{S_:.3e}", f"{L / max(S_, 1e-300):.2f}", f"{ang:.1f}", f"{share:.3f}"])
            print(f"{pair:22s} {block:10s} {ver:5s} n={len(vec):3d} mean ({m[0]:+.1e}, {m[1]:+.1e}) long {L:.2e} short {S_:.2e} axis ratio {L / max(S_, 1e-300):6.2f} angle {ang:6.1f} deg  share {share:.3f}")
    R = climb_misses()
    for lo, hi in ((4, 10), (11, 20), (21, 35), (36, 50), (55, 100), (4, 50)):
        add("omega,A at D=inf", f"{lo}-{hi}", [r for r in R if lo <= r["n"] <= hi])
    for q2, name in (("cone_max", "Delta,cone_max low D"), ("cone_min", "Delta,cone_min low D")):
        L_ = lowd_misses(q2)
        for lo, hi in ((4, 6), (7, 11), (4, 11)):
            add(name, f"{lo}-{hi}", [r for r in L_ if lo <= r["n"] <= hi])
    write(out, ["pair", "block", "version", "n", "mean_x", "mean_y", "long_semi_axis", "short_semi_axis", "axis_ratio", "angle_deg", "share_of_long_axis"], res)
    t = rd("solver/inner_conv/data/ladder_law_times.csv")
    st = sorted(int(r["steps"]) for r in t)
    sec = sorted(f(r["seconds"]) for r in t)
    print(f"D=inf solves (ladder_law_times.csv): {len(t)} solves, steps median {st[len(st) // 2]} (min {st[0]}, max {st[-1]}), seconds median {sec[len(sec) // 2]:.0f} (max {sec[-1]:.0f}), total {sum(sec) / 3600:.2f} h")
    P = [r for rs in points_rows().values() for r in rs]
    tot = sum(f(r["seconds_all"]) for r in P)
    one = sum(f(r["seconds"]) for r in P)
    print(f"low-D points (points_log_*.csv): {len(P)} points, total seconds_all {tot / 3600:.2f} h, of which the last solves {one / 3600:.2f} h; the rest, {(tot - one) / 3600:.2f} h ({100 * (tot - one) / tot:.0f}%), is earlier attempts")
    return res


def prev_id(e, tid):
    ids = sorted(r.id for r in e.rows)
    return max(i for i in ids if i < tid)


def extend(e, tid, s, var, slack=0.0):
    rows = sorted(e.rows, key=lambda r: r.key)
    before = [r for r in rows if r.id < tid and r.ok]
    cover = [r for r in before[-3:]]
    note = "the three rows below"
    if any(not r.lo - slack <= s <= r.hi + slack for r in cover):
        cover = [r for r in before if r.lo - slack <= s <= r.hi + slack][-3:]
        note = "nearest rows that reach the place"
    if slack and any(not r.lo <= s <= r.hi for r in cover):
        note += f" (spline extended by at most {max(max(s - r.hi, r.lo - s) for r in cover):.2f})"
    if len(cover) < 3:
        return None
    w = lagrange([tr(e, r.key, var) for r in cover], tr(e, tid, var))
    return sum(wi * r.cm(s) for wi, r in zip(w, cover)), sum(wi * r.cy(s) for wi, r in zip(w, cover)), [r.id for r in cover], note


def best_var(e, tid):
    p = prev_id(e, tid)
    if e.var == "ln B":
        return "k"
    sc = {v: max((abs(x[3]) for x in values_fixed(e, None, v) if x[0] == p), default=math.inf) for v in VARS}
    return min(VARS, key=lambda v: sc[v]) if min(sc.values()) < math.inf else "k"


def cmd_forecast(out=None):
    rows = []
    E = {e.name: e for e in entries()}
    a = E["a"]
    for r in rd("solver/inner_conv/data/limit_miss_forecast.csv"):
        k, D, x, law = int(r["solution"]), f(r["D"]), f(r["x"]), f(r["Delta_law"])
        s = math.log(x)
        bv = best_var(a, k)
        res = {v: extend(a, k, s, v) for v in VARS}
        m, yv, ids, note = res[bv]
        rows.append(["a", k, f"{D:g}", f"x={x:.4f}", f"{law:.5f}", f"{law * math.exp(-m):.5f}", f"{law * math.exp(-res['k'][0]):.5f}", f"{math.exp(res[bv][1]):.5f}", f"{f(r['Delta_c1_c2_c3']):.5f}", bv, " ".join(map(str, ids)), note])
    S, _ = ladder_inf()
    bc = fit_b(S, 50, 100)
    b = E["b"]
    B = 100.0
    for k in (110, 125, 150, 175, 200):
        s = math.log(k / B) / math.log(2)
        m, yv, ids, note = extend(b, math.log(B), s, "k", 0.1)
        law = math.exp(law_b(bc, k))
        rows.append(["b", k, "inf", f"s={s:.3f}", f"{law:.6f}", f"{law * math.exp(-m):.6f}", f"{law * math.exp(-m):.6f}", f"{math.exp(yv):.6f}", "", "ln B", " ".join(f"{math.exp(i):.1f}" for i in ids), "windows B (fit to B/2..B)"])
    beyond = {int(r["solution"]): f(r["Delta"]) for r in rd("solver/inner_conv/data/ladder_inf_beyond.csv")}
    for r in rows:
        if r[0] == "b":
            r.append(f"{beyond[int(r[1])]:.6f}")
        else:
            r.append("")
    by = {}
    for r in rd("hp/data/solutions_all_D.csv"):
        if r["best"] == "1" and r["grade"] == "solved" and r["D"] != "inf" and 4 <= int(r["solution"]) <= 11:
            by.setdefault(int(r["solution"]), {})[float(r["D"])] = f(r["Delta"])
    for k in sorted(by):
        Ds = sorted(by[k])
        rows.append(["c", k, f"{3 + 0.9 * (Ds[0] - 3):.3f}", f"below {Ds[0]:g}", "", "", "", "", "", "", "", "not given: the polynomial's extrapolation missed by 2% to 960% in the test (c, c2) and the bend did not help", ""])
    head = ["entry", "solution", "D", "place", "rule_forecast", "bend_forecast", "bend_forecast_v_k", "plain_polynomial", "stored_fit_forecast", "variable", "rows_used", "note", "stored_beyond_table"]
    rows = [r + [""] * (len(head) - len(r)) for r in rows]
    write(out, head, rows)
    for r in rows:
        print(" | ".join(map(str, r)))
    return rows


def cmd_verdict(out=None, seeds=20, shuffles=200):
    rows = {}
    for e in entries():
        for g, pred in e.groups:
            k_, a_ = (verdict(pick(values(e, var=v), pred), e.scale) for v in ("k", "auto"))
            pl = np.mean([verdict(pick(values(plant(e, "bend", np.random.default_rng(1000 + sd)), var="auto"), pred), e.scale)["helps"] for sd in range(seeds)])
            sc = np.mean([verdict(pick(values(plant(e, "scatter", np.random.default_rng(1000 + sd)), var="auto"), pred), e.scale)["helps"] for sd in range(seeds)])
            fh, _ = shuffled(e, pred, "auto", shuffles)
            rows[g] = dict(e=e, k=k_, a=a_, plant=pl, scatter=sc, shuffle=fh, est=bool(a_["helps"] and pl >= 0.8 and sc <= 0.05 and fh <= 0.05))
    order = sorted(rows, key=lambda g: -(rows[g]["a"]["worst_rule"] / max(rows[g]["a"]["worst_bend"], 1e-300)))
    table = [[g, f"{rows[g]['a']['worst_rule']:.4g}", f"{rows[g]['k']['worst_bend']:.4g}", f"{rows[g]['a']['worst_bend']:.4g}", f"{rows[g]['a']['worst_rival']:.4g}", f"{rows[g]['a']['worst_rule'] / max(rows[g]['a']['worst_bend'], 1e-300):.3g}", int(rows[g]["k"]["helps"]), int(rows[g]["a"]["helps"]), f"{rows[g]['plant']:.2f}", f"{rows[g]['scatter']:.2f}", f"{rows[g]['shuffle']:.3f}", int(rows[g]["est"])] for g in order]
    for t in table:
        print(" | ".join(map(str, t)))
    write(out, ["entry", "worst_rule_pct", "worst_bend_v_k_pct", "worst_bend_chosen_variable_pct", "worst_rival_pct", "gain_factor", "helps_v_k", "helps_chosen_variable", "planted_bend_found", "planted_scatter_helps", "shuffle_helps", "established"], table)
    return rows, order


def cmd_svg(out):
    rows, order = cmd_verdict(None, 10, 100)
    svg = G.Svg(860)
    y0 = G.caption(svg, 16, 26, "Does the shape of the misses help? Where a rule is smooth in k, yes", "Worst miss on left-out values, in % of the quantity, log axis. Orange: the rule in use. Blue: with the bend carried on from three rows. * not shown to help.") + 14
    h = 24 * len(order) + 20
    xm, ym = G.axes(svg, 300, y0, 520, h, (1e-3, 1e4, "log"), (0, 1), "worst miss on left-out values (%)", "entry", xfmt=lambda v: f"{v:g}", yfmt=lambda v: "")
    names = {"a6-11": "a  period law, solutions 6 to 11", "a15-50": "a  period law, solutions 15 to 50", "b": "b  Delta at D = inf, to 100", "c": "c  polynomial in D, 30% out", "c2": "c2 polynomial in D, 10% out", "c3": "c3 8 solves per solution", "d": "d  step between solutions", "e1": "e1 walk's cone_max", "e2": "e2 walk's cone_min", "e3": "e3 walk's u0", "f": "f  Cauchy exponent"}
    for i, g in enumerate(order):
        y = y0 + 20 + 24 * i
        r = rows[g]
        a, b = r["a"], r["k"]
        svg.text(16, y + 4, names[g] + ("" if r["est"] else " *"), size=12, weight="bold" if r["est"] else "normal")
        lo = lambda v: xm(max(v, 1e-3))
        svg.line(lo(a["worst_bend"]), y, lo(a["worst_rule"]), y, G.GRID, 3)
        svg.add(f'<circle cx="{lo(a["worst_rule"]):.1f}" cy="{y:.1f}" r="5" fill="{G.SERIES[1]}"><title>{g}: rule {a["worst_rule"]:.3g}%</title></circle>')
        svg.add(f'<circle cx="{lo(b["worst_bend"]):.1f}" cy="{y:.1f}" r="4" fill="none" stroke="{G.SERIES[0]}" stroke-width="2"><title>{g}: bend, v = k: {b["worst_bend"]:.3g}%</title></circle>')
        svg.add(f'<circle cx="{lo(a["worst_bend"]):.1f}" cy="{y:.1f}" r="5" fill="{G.SERIES[0]}"><title>{g}: bend, variable chosen from earlier rows: {a["worst_bend"]:.3g}%</title></circle>')
    hh = G.footnote(svg, ["solver/newmath/miss_shapes.py; filled blue: carry-on variable chosen from the rows before; ring: k"], None, [], y0 + h + 60, "https://github.com/nmoinvaz/choptuik-large-d")
    open(out, "w").write(svg.finish(hh))


def cmd_check():
    bad = 0

    def say(ok, text):
        nonlocal bad
        bad += not ok
        print(("ok   " if ok else "FAIL ") + text, flush=True)
    E = entries()
    for e in E:
        for g, pred in e.groups:
            if g not in ("a6-11", "a15-50", "b", "f"):
                continue
            h = np.mean([verdict(pick(values(plant(e, "bend", np.random.default_rng(1000 + sd)), var="auto"), pred), e.scale)["helps"] for sd in range(10)])
            sc = np.mean([verdict(pick(values(plant(e, "scatter", np.random.default_rng(1000 + sd)), var="auto"), pred), e.scale)["helps"] for sd in range(10)])
            say(h >= 0.8, f"{g}: a planted bend of the data's size helps in {h:.2f} of 10 seeds (bar 0.8)")
            say(sc <= 0.05, f"{g}: planted scatter helps in {sc:.2f} of 10 seeds (bar 0.05)")
    for g in ("a6-11", "a15-50", "b"):
        e = next(e for e in E if any(n == g for n, _ in e.groups))
        pred = dict(e.groups)[g]
        v = verdict(pick(values(e, var="auto"), pred), e.scale)
        fh, _ = shuffled(e, pred, "auto", 100)
        say(v["helps"], f"{g}: the real table helps ({v['worst_rule']:.3g}% to {v['worst_bend']:.3g}%)")
        say(fh <= 0.05, f"{g}: with row labels shuffled it helps in {fh:.3f} of 100 shuffles (bar 0.05)")
    say(not cmd_second(), "the second implementation of entry a agrees")
    print("PASS" if not bad else f"{bad} FAILED")
    return bad


def cmd_second():
    """a second implementation for entry a with v = 1/k: plain lists, linear interpolation in ln x, its own Lagrange weights; shares only limit_miss_table.csv"""
    rows = {}
    for r in csv.DictReader(open(os.path.join(ROOT, "solver/inner_conv/data/limit_miss_table.csv"))):
        if r["suspect"] != "1":
            rows.setdefault(int(r["solution"]), []).append((math.log(float(r["x"])), math.log(float(r["Delta_law"]) / float(r["Delta_solved"]))))
    for k in rows:
        rows[k].sort()
    ks = sorted(rows)
    worst = {"rule": 0.0, "bend": 0.0}
    n = 0
    for t in range(3, len(ks)):
        k = ks[t]
        if k > 11:
            break
        prev = ks[t - 3:t]
        for lx, m0 in rows[k]:
            if any(not rows[j][0][0] <= lx <= rows[j][-1][0] for j in prev):
                continue
            v = [1 / j for j in prev]
            w = [(1 / k - v[b]) * (1 / k - v[c]) / ((v[a] - v[b]) * (v[a] - v[c])) for a, b, c in ((0, 1, 2), (1, 0, 2), (2, 0, 1))]
            ext = sum(wi * float(np.interp(lx, [p[0] for p in rows[j]], [p[1] for p in rows[j]])) for wi, j in zip(w, prev))
            ext *= -1 if MUT == "sign" else 1
            worst["rule"] = max(worst["rule"], abs(m0))
            worst["bend"] = max(worst["bend"], abs(m0 - ext))
            n += 1
    a, b = worst["rule"] * 100, worst["bend"] * 100
    e = next(e for e in entries() if e.name == "a")
    first = verdict(pick(values(e, var="inv"), dict(e.groups)["a6-11"]), 100.0)
    print(f"second implementation, a6-11, v = 1/k, {n} values: worst rule {a:.4g}%, worst bend {b:.4g}%; the first: rule {first['worst_rule']:.4g}%, bend {first['worst_bend']:.4g}%")
    ok = b <= 0.5 * a and abs(a - first["worst_rule"]) < 1e-9 * max(a, 1) + 1e-6 and first["worst_bend"] / 3 <= b <= first["worst_bend"] * 3
    print("ok" if ok else "FAIL", "(bar: the bend at most half the rule, the rule equal to the first's, the bend within a factor 3 of the first's)")
    return not ok


def blind_set():
    d = os.path.join(ROOT, "solver/inner_conv/data")
    fc = set()
    for n in ("limit_curve_forecast.csv", "limit_curve_forecast2.csv", "limit_curve_forecast3.csv"):
        fc |= {(int(r["solution"]), float(r["D"])) for r in csv.DictReader(open(os.path.join(d, n))) if r.get("two_orders")}
    return {(int(r["solution"]), float(r["D"])) for r in csv.DictReader(open(os.path.join(d, "limit_walk_points.csv")))} & fc


def cmd_blind(out=None):
    want = {}
    for r in rd("solver/inner_conv/data/limit_miss_table.csv"):
        if (int(r["solution"]), float(r["D"])) in blind_set() and r["suspect"] != "1":
            want[(int(r["solution"]), round(math.log(f(r["x"])), 6))] = f(r["D"])
    a = next(e for e in entries() if e.name == "a")
    rows, cols = [], {}
    for var in ("k", "auto"):
        for key, s, m0, mb, mr, err, cov in values(a, var=var):
            if (key, round(s, 6)) in want:
                cols.setdefault((key, want[(key, round(s, 6))]), {})[var] = (m0 * 100, mb * 100, mr * 100)
    for (k, D), c in sorted(cols.items()):
        rows.append([k, f"{D:g}", f"{c['k'][0]:+.4f}", f"{c['k'][1]:+.4f}", f"{c['auto'][1]:+.5f}" if "auto" in c else "", f"{c['k'][2]:+.4f}"])
    r0 = np.array([float(r[2]) for r in rows])
    rk = np.array([float(r[3]) for r in rows])
    ra = np.array([float(r[4]) for r in rows if r[4]])
    print(f"{len(rows)} blind tests (stored forecasts scored by limit_next.py scores): rms of the law {np.sqrt(np.mean(r0**2)):.3f}%, with the bend (k) {np.sqrt(np.mean(rk**2)):.3f}%, "
          f"chosen variable {np.sqrt(np.mean(ra**2)):.4f}% over {len(ra)}; worst {abs(r0).max():.3f}%, {abs(rk).max():.3f}%, {abs(ra).max():.4f}%")
    write(out, ["solution", "D", "law_miss_pct", "bend_k_pct", "bend_chosen_pct", "plain_polynomial_pct"], rows)


def main():
    c = CMD[0] if CMD else ""
    if c == "list":
        cmd_list(OPT.get("csv"))
    elif c == "test":
        cmd_test(OPT.get("csv"), OPT.get("summary"))
    elif c == "plant":
        cmd_plant(OPT.get("csv"))
    elif c == "shuffle":
        cmd_shuffle(OPT.get("csv"))
    elif c == "directions":
        cmd_directions(OPT.get("csv"))
    elif c == "forecast":
        cmd_forecast(OPT.get("csv"))
    elif c == "verdict":
        cmd_verdict(OPT.get("csv"))
    elif c == "svg":
        cmd_svg(OPT["out"])
    elif c == "blind":
        cmd_blind(OPT.get("csv"))
    elif c == "second":
        sys.exit(1 if cmd_second() else 0)
    elif c == "check":
        sys.exit(1 if cmd_check() else 0)
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
