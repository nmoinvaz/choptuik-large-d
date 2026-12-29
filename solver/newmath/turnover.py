#!/usr/bin/env python3
"""How steep the curve Delta(D) of each echoing solution gets, and where it leaves the common curve (#1326; notes/TURNOVER.md).

    python3 solver/newmath/turnover.py table [--out=DIR]       turnover_steepness.csv (every row) and turnover_summary.csv (every solution)
    python3 solver/newmath/turnover.py planted [--mutate=...]  a made-up family with a known peel-off and top, through the same code
    python3 solver/newmath/turnover.py law [--out=FILE]        turnover_law.csv: s of the calculated law and its large-x form
    python3 solver/newmath/turnover.py tail [--out=FILE]       turnover_tail.csv: F - 16 x - 4 of the law against its derived size
    python3 solver/newmath/turnover.py tests [--out=DIR]       the peel-off rules of notes/TURNOVER.md section 3 (rules in turnover_rules.md)
    python3 solver/newmath/turnover.py forecast [--out=FILE]   turnover_forecast.csv: stored before anyone solves solutions 4 to 6 lower
    python3 solver/newmath/turnover.py end [--out=FILE]        turnover_end.csv: how fast Delta rises toward D = 3, solutions 1 to 3\n    python3 solver/newmath/turnover.py graph [--out=FILE]      turnover.svg

Definitions.  n = D - 2, x = k/n, s = -d ln Delta / d ln n.  s comes from the derivative of the cubic spline of ln Delta against ln n through all
best solved rows of a solution (hp/data/solutions_all_D.csv, and solver/inner_conv/data/limit_walk_points.csv above solution 14).
Two errors: s_rows is the propagation of the rows' own errors through the spline (a row with a blank or "open" error gets FLOOR times Delta);
s_nodes is the change of s when the row's own node is left out (an upper estimate of the interpolation error: the spacing doubles there).
The common curve of solution k is the mean of s over the solutions 6 to 11 other than k at the same x; its spread is the standard deviation.
The planted family is the exact curve whose s is the law's s minus a known bump; --mutate=shift moves the planted peel-off by 20%, --mutate=sign flips s,
--mutate=floor sets the error floor to 1e-3; each must exit 1.  Needs numpy, scipy."""
import csv
import math
import os
import sys

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, "..", "..")
FLOOR = 1e-9; GAP = 2e-3; THRESH = (0.02, 0.05); REF = tuple(range(6, 12)); MUTATE = ""
ALL = os.path.join(ROOT, "hp/data/solutions_all_D.csv"); WALK = os.path.join(ROOT, "solver/inner_conv/data/limit_walk_points.csv")
CURVE = os.path.join(ROOT, "solver/inner_conv/data/limit_curve.csv")


def thin(D):
    """rows to keep: from the lowest D up, a row is dropped when both ln(D - 2) is within GAP and ln(D - 3) within 0.02 of the last kept row (near-duplicate D)"""
    keep = np.zeros(len(D), bool); last = last3 = -99.0
    for i, d in enumerate(D):
        if math.log(d - 2) - last >= GAP or math.log(d - 3) - last3 >= 0.02: keep[i] = True; last = math.log(d - 2); last3 = math.log(d - 3)
    return keep


def load():
    """{solution: (D, Delta, sigma)} sorted by D, best solved rows with finite D above 3"""
    S = {}
    for r in csv.DictReader(open(ALL, newline="")):
        if r["best"] == "1" and r["grade"] == "solved" and r["D"] != "inf" and float(r["D"]) > 3:
            try: e = float(r["error"])
            except ValueError: e = 0.0
            S.setdefault(int(r["solution"]), {})[float(r["D"])] = (float(r["Delta"]), abs(e))
    for r in csv.DictReader(open(WALK, newline="")): S.setdefault(int(r["solution"]), {}).setdefault(float(r["D"]), (float(r["Delta"]), 0.0))
    out = {}
    for k, d in S.items():
        D = np.array(sorted(d)); v = np.array([d[x][0] for x in D]); e = np.array([d[x][1] for x in D])
        e = np.maximum(e, (1e-3 if MUTATE == "floor" else FLOOR) * v); keep = thin(D); out[k] = (D[keep], v[keep], e[keep])
    return out


class Curve:
    """ln Delta against ln n for one solution: s at any point, its error at a row"""
    def __init__(self, D, v, e):
        o = np.argsort(D); self.D, self.v, self.e = D[o], v[o], e[o]; self.ln = np.log(self.D - 2); self.y = np.log(self.v)
        self.cs = CubicSpline(self.ln, self.y); self.ds = self.cs.derivative(); self.N = len(D)
        if self.N >= 5:
            eye = CubicSpline(self.ln, np.eye(self.N)).derivative()(self.ln)
            self.s_rows = np.sqrt(((eye * (self.e / self.v)[None, :]) ** 2).sum(1))
            self.s_nodes = np.array([abs(self.s_without(i) - self.s(self.ln[i])) for i in range(self.N)])
        else: self.s_rows = self.s_nodes = np.full(self.N, np.nan)

    def s(self, ln): return -self.ds(ln)

    def s_without(self, i):
        keep = np.arange(self.N) != i; return -CubicSpline(self.ln[keep], self.y[keep]).derivative()(self.ln[i])

    def inside(self, ln): return self.ln[0] <= ln <= self.ln[-1]


def curves(T=None): T = T or load(); return {k: Curve(*T[k]) for k in sorted(T) if len(T[k][0]) >= 6}


def common(C, k, x):
    """(mean, spread, members) of s over the reference solutions other than k at x; None when none is solved there"""
    v = [(j, C[j].s(math.log(j / x))) for j in REF if j != k and j in C and C[j].inside(math.log(j / x)) and j / x > 0]
    if not v: return None
    a = np.array([t for _, t in v]); return float(a.mean()), float(a.std()) if len(a) > 1 else 0.0, len(a)


def crossing(xs, dev, thr):
    """largest x at which dev (negative when the solution has left) first falls to -thr scanning down in D; (x, lo, hi) by the neighbors, None if it never does"""
    for i in range(len(xs) - 1):
        a, b = dev[i], dev[i + 1]
        if a > -thr >= b: t = (a + thr) / (a - b); return xs[i] + t * (xs[i + 1] - xs[i]), xs[i], xs[i + 1]
    return None


def zeros(c):
    """every zero of s between rows: (kind, D, Delta, D error), kind "top" where Delta(D) has a maximum, "bottom" a minimum; the error is the change of the zero
    when either neighbor row is left out"""
    s = c.s(c.ln); out = []
    for i in range(len(s) - 1):
        if s[i] * s[i + 1] > 0 or not (abs(s[i]) < 1e3 and abs(s[i + 1]) < 1e3): continue
        l = brentq(lambda t: c.s(t), c.ln[i], c.ln[i + 1]); errs = []
        for drop in (i, i + 1):
            keep = np.arange(c.N) != drop; ds = CubicSpline(c.ln[keep], c.y[keep]).derivative()
            try: errs.append(abs(brentq(lambda t: ds(t), c.ln[i], c.ln[i + 1]) - l))
            except ValueError: pass
        out.append(("top" if s[i] < 0 else "bottom", math.exp(l) + 2, float(math.exp(c.cs(l))), max(errs + [0.0]) * math.exp(l)))
    return out


def top(c):
    """the top of Delta(D) at the largest D: (D, Delta, D error), None when s has no such sign change"""
    z = [q for q in zeros(c) if q[0] == "top"]
    return max(z, key=lambda q: q[1])[1:] if z else None


def summary(C, k):
    """one row of the per-solution summary"""
    c = C[k]; m = (c.D > 3.15) & (c.s(c.ln) == c.s(c.ln)); s = c.s(c.ln); i = int(np.argmax(np.where(m, s, -9)))
    row = {"solution": k, "rows": c.N, "s_max": s[i], "D_at_s_max": c.D[i], "x_at_s_max": k / (c.D[i] - 2), "s_max_err_rows": c.s_rows[i], "s_max_err_nodes": c.s_nodes[i], "s_max_at_lowest_D": "yes" if np.flatnonzero(m)[:2].tolist().count(i) else "no", "D_lowest": c.D[0]}
    t = top(c); row.update(D_top=t[0] if t else "", Delta_top=t[1] if t else "", D_top_err=t[2] if t else "")
    z = [q for q in zeros(c) if q[0] == "bottom"]; row.update(D_bottom=z[0][1] if z else "", Delta_bottom=z[0][2] if z else "", D_bottom_err=z[0][3] if z else "")
    xs = k / (c.D - 2); o = np.argsort(xs); xs = xs[o]; dev = []
    for j in o:
        r = common(C, k, k / (c.D[j] - 2)); dev.append(np.nan if r is None else s[j] - r[0])
    dev = np.array(dev); good = np.isfinite(dev); ok = good & (xs > 0.01)
    for thr in THRESH:
        r = crossing(xs[ok], dev[ok], thr) if ok.sum() > 2 and 2 <= k <= 6 else None
        row[f"x_leave_{thr:g}"] = r[0] if r else ""; row[f"x_leave_{thr:g}_lo"] = r[1] if r else ""; row[f"x_leave_{thr:g}_hi"] = r[2] if r else ""
        row[f"D_leave_{thr:g}"] = k / r[0] + 2 if r else ""
    row["dev_x_max"] = xs[ok].max() if ok.any() else ""; row["dev_at_x_max"] = dev[ok][np.argmax(xs[ok])] if ok.any() else ""
    return row


def table(out):
    C = curves(); rows = []; summ = []
    for k, c in C.items():
        s = c.s(c.ln)
        for i in range(c.N):
            r = common(C, k, k / (c.D[i] - 2)); rows.append([k, f"{c.D[i]:.10g}", f"{c.D[i] - 2:.10g}", f"{k / (c.D[i] - 2):.6g}", f"{c.v[i]:.12g}", f"{s[i]:.5g}", f"{c.s_rows[i]:.2g}", f"{c.s_nodes[i]:.2g}", "" if r is None else f"{r[0]:.5g}", "" if r is None else f"{r[1]:.2g}"])
        summ.append(summary(C, k))
    with open(os.path.join(out, "turnover_steepness.csv"), "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n"); w.writerow(["solution", "D", "n", "x", "Delta", "s", "s_err_rows", "s_err_nodes", "s_common", "s_common_spread"]); w.writerows(rows)
    keys = list(summ[0].keys())
    with open(os.path.join(out, "turnover_summary.csv"), "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n"); w.writerow(keys)
        for r in summ: w.writerow([("%.6g" % r[k] if isinstance(r[k], (float, np.floating)) else r[k]) for k in keys])
    print(f"{len(rows)} rows, {len(summ)} solutions in {out}")
    for r in summ[:12]: print({k: (round(float(v), 4) if isinstance(v, (float, np.floating)) else v) for k, v in r.items() if k in ("solution", "s_max", "D_at_s_max", "D_top", "D_top_err", "D_leave_0.02", "D_leave_0.05", "x_leave_0.02", "x_leave_0.05", "D_lowest")})
    return C, summ


def law_s():
    P = [(float(r["k_over_n"]), float(r["F"])) for r in csv.DictReader(open(CURVE))]
    sp = CubicSpline(np.log([p[0] for p in P]), np.log([p[1] for p in P])); return P, sp


def planted():
    """a family with the law's s minus a known logistic bump in ln x, on the rows' own D grids; the code must return the known peel-off and top"""
    P, sp = law_s(); T = load(); bad = 0; shift = 1.2 if MUTATE == "shift" else 1.0; sign = -1 if MUTATE == "sign" else 1
    xp = {3: 0.9, 4: 0.7, 5: 0.8}; A = 1.4; W = 0.15
    law_at = lambda x: 0.5 + float(sp(math.log(min(max(x, P[0][0]), P[-1][0])), 1))
    bump = lambda k, x: A / (1 + math.exp(-math.log(x / (xp[k] * shift)) / W))
    out = {}; clean = {}
    for k in sorted(set(REF) | set(xp)):
        D = T[k][0][T[k][0] > 3.4]; ln = np.log(D - 2); lf = np.linspace(ln[0] - 0.5, ln[-1] + 0.5, 6000)
        sv = np.array([sign * law_at(k / math.exp(l)) - (bump(k, k / math.exp(l)) if k in xp else 0) for l in lf])
        y = -np.concatenate([[0], np.cumsum((sv[1:] + sv[:-1]) / 2 * np.diff(lf))]); v = np.exp(CubicSpline(lf, y)(ln) + math.log(5.0)); sig = v * 1e-7; w = v * (1 + sig / v * np.random.default_rng(k).standard_normal(len(v))); out[k] = (D, w, np.maximum(sig, (1e-3 if MUTATE == "floor" else FLOOR) * v)); clean[k] = (D, v, v * 1e-12)
    C = curves(out); C0 = curves(clean)
    for k in xp:
        row = summary(C, k)
        z = (C[k].s(C[k].ln) - C0[k].s(C0[k].ln))[2:-2] / C[k].s_rows[2:-2]; rms = float(np.sqrt((z ** 2).mean())); good = 0.4 < rms < 2.5; bad += not good
        print(f"{'ok  ' if good else 'FAIL'} solution {k} s error from the rows' errors: rms of (noisy s - true s) / s_err_rows = {rms:.2f}, bar 0.4 to 2.5")
        for thr in THRESH:
            g = thr / A; xt = xp[k] * math.exp(W * math.log(g / (1 - g))); r = row[f"x_leave_{thr:g}"]
            err = abs(r - xt) / xt if r != "" else 9.9; good = err < 0.03; bad += not good
            print(f"{'ok  ' if good else 'FAIL'} solution {k} peel-off at {thr:g}: found x {r if r == '' else round(r, 4)}, planted {xt:.4f}, off {100 * err:.1f}% (bar 3%)")
        t = top(C[k])
        f = lambda l: law_at(k / math.exp(l)) - bump(k, k / math.exp(l)); g = np.linspace(math.log(k / 0.3), math.log(k / 8), 400); v = [f(l) for l in g]
        j = next((i for i in range(len(g) - 1) if v[i] > 0 >= v[i + 1]), None); nt = None if j is None else math.exp(brentq(f, g[j], g[j + 1]))
        good = t is not None and nt is not None and abs(t[0] - 2 - nt) < max(3 * t[2], 0.01 * nt); bad += not good
        print(f"{'ok  ' if good else 'FAIL'} solution {k} top: found D {None if t is None else round(t[0], 4)} +- {None if t is None else '%.1g' % t[2]}, planted {None if nt is None else round(nt + 2, 4)}")
    print("PASS" if not bad else f"FAIL: {bad} checks"); return 1 if bad else 0


def law(out):
    P, sp = law_s(); x = np.array([p[0] for p in P]); F = np.array([p[1] for p in P]); rows = []
    fp = lambda xi: float(math.exp(sp(math.log(xi))) / xi * sp(math.log(xi), 1))
    for xi, Fi in zip(x, F):
        s = 0.5 + sp(math.log(xi), 1); big = 1.5 - 4 / (16 * xi + 4); rows.append([f"{xi:.6g}", f"{Fi:.6f}", f"{s:.5f}", f"{big:.5f}", f"{16 * xi + 4:.5f}", f"{fp(xi):.4f}"])
    with open(out, "w", newline="") as fh: w = csv.writer(fh, lineterminator="\n"); w.writerow(["k_over_n", "F", "s_law", "s_large_x", "F_large_x", "step_times_n_1_5"]); w.writerows(rows)
    sl = [float(r[2]) for r in rows]; i = int(np.argmax(sl))
    print(f"{len(rows)} rows in {out}; largest s_law {sl[i]:.4f} at x {x[i]:.3g}; s_law rises at every row above x = 0.3: {all(b > a for a, b in zip(sl, sl[1:]) if True) or [r[0] for a, b, r in zip(sl, sl[1:], rows) if b <= a]}")
    for target in (15.02, 14.71, 14.43):
        lo = [xi for xi in x if fp(xi) <= target]; hi = [xi for xi in x if fp(xi) > target]
        print(f"step times n^1.5 = {target}: the law's F' reaches it at x = {brentq(lambda v: fp(v) - target, 0.3, 30):.3f}")


def tail(out):
    """F - 16 x - 4 of the law at large F against its derived size (F^2/4) exp(-(V-1) F/2 - c), V = coth V, c = -ln(V^2-1)/V^2; exits 1 when a bar fails"""
    sys.path.insert(0, os.path.join(ROOT, "solver/inner_conv")); import limit_curve as L
    V = brentq(lambda v: v - 1 / math.tanh(v), 1.1, 1.3) * (1.02 if MUTATE == "V" else 1); c = 0.0 if MUTATE == "c" else -math.log(V * V - 1) / V ** 2; rows = []; bad = 0
    for F in (30, 40, 50, 60, 84.166, 100, 120, 150, 200, 300):
        x, Fv, y0, yc = L.roots((2 * math.pi / F) ** 2)[0]; L0 = math.log(8) - y0; Lc = math.log(8) - yc; eps = Fv - 16 * x - 4; z = math.exp(Lc - L0)
        pred = F * F / 4 * math.exp(-(V - 1) * F / 2 - c); rows.append([f"{x:.6f}", f"{Fv:.6f}", f"{L0 - V * F / 2:.5f}", f"{eps:.4e}", f"{F * F / 4 * z:.4e}", f"{pred:.4e}"])
        if 150 <= F <= 200: good = abs(pred / eps - 1) < 0.2; bad += not good; print(f"{'ok  ' if good else 'FAIL'} F {F}: F - 16x - 4 = {eps:.3e}, derived {pred:.3e} ({100 * (pred / eps - 1):+.0f}%, bar 20%)")
        if F == 300: good = abs(L0 - V * F / 2 - c) < 0.1; bad += not good; print(f"{'ok  ' if good else 'FAIL'} F 300: ln(8/theta0) - V F/2 = {L0 - V * F / 2:.4f}, derived c = {c:.4f} (bar 0.1)")
    with open(out, "w", newline="") as fh: w = csv.writer(fh, lineterminator="\n"); w.writerow(["k_over_n", "F", "L0_minus_VF_over_2", "F_minus_16x_minus_4", "F2_over_4_z", "derived_size"]); w.writerows(rows)
    print(f"V = {V:.10f}, c = -ln(V^2-1)/V^2 = {c:.6f}"); print("PASS" if not bad else f"FAIL: {bad} checks"); return 1 if bad else 0


def interp_cone(k, D):
    """cone_min and cone_max of the stored state of solution k at D, log-linear between the two states around D (hp/data/points_log_*.csv); None outside"""
    P = []
    for f in ("s4", "s5", "s6_s11"):
        for r in csv.DictReader(open(os.path.join(ROOT, f"hp/data/points_log_{f}.csv"), newline="")):
            if int(r["solution"]) == k: P.append((float(r["D"]), float(r["cone_min"]), float(r["cone_max"])))
    P.sort()
    for a, b in zip(P, P[1:]):
        if a[0] <= D <= b[0]:
            w = (math.log(D - 2) - math.log(a[0] - 2)) / (math.log(b[0] - 2) - math.log(a[0] - 2)); return tuple(math.exp((1 - w) * math.log(u) + w * math.log(v)) for u, v in ((a[1], b[1]), (a[2], b[2])))
    return None


def leaves(C, ks=(2, 3, 4, 5)):
    out = {}
    for k in ks: r = summary(C, k); out[k] = {thr: (r[f"x_leave_{thr:g}"], r[f"D_leave_{thr:g}"]) for thr in THRESH}
    return out


def tests(out):
    global REF
    C = curves(); L = leaves(C); rows = []; ok = {}
    def put(rule, thr, passes, text): rows.append([rule, thr, passes, text]); print(f"{rule} thr {thr}: {passes}: {text}")
    for thr in THRESH:
        have = {k: L[k][thr] for k in L if L[k][thr][0] != ""}; ks = [k for k in (2, 3, 4) if k in have]
        if len(ks) < 3: put("R1", thr, "undetermined", f"leaving points only for solutions {ks}"); continue
        n = [float(have[k][1]) - 2 for k in ks]; x = [float(have[k][0]) for k in ks]
        put("R1", thr, "fails" if max(n) / min(n) > 1.05 else "passes", "n at the leaving point of solutions 2, 3, 4: " + ", ".join(f"{v:.3g}" for v in n))
        put("R2", thr, "fails" if max(x) / min(x) > 1.05 else "passes", "x at the leaving point of solutions 2, 3, 4: " + ", ".join(f"{v:.3g}" for v in x))
        b = math.log(n[1] / n[0]) / math.log(3 / 2); pred = n[1] * (4 / 3) ** b
        put("R3", thr, "fails" if abs(pred / n[2] - 1) > 0.05 else "passes", f"n_leave = A k^({b:.3f}) from solutions 2, 3 gives {pred:.3g} for solution 4, solved {n[2]:.3g} ({100 * (pred / n[2] - 1):+.0f}%)")
        c = {k: interp_cone(k, float(have[k][1])) for k in (4, 5) if k in have}
        if 5 in have and all(c.values()):
            d = max(abs(c[4][i] / c[5][i] - 1) for i in (0, 1)); put("R4", thr, "fails" if d > 0.1 else "passes", f"cone_min, cone_max {c[4]} against {c[5]}")
        else: put("R4", thr, "undetermined", "solution 5 has no leaving point in its solved range; solution 4 at " + (f"cone_min {c[4][0]:.3g}, cone_max {c[4][1]:.3g}" if 4 in c and c[4] else "no stored state"))
    REF = (8, 9, 10, 11); import numpy as np
    for x in (0.4, 0.5, 0.6):
        r = common(C, 99, x); b = {k: -(C[k].s(math.log(k / x)) - r[0]) / x for k in (3, 4, 5, 6)}; q = math.sqrt(b[5] / b[3]); pred = b[5] * q
        put("R5", f"x {x}", "passes" if abs(pred / b[6] - 1) <= 0.1 else "fails", f"b_3..b_6 = " + ", ".join(f"{b[k]:.4f}" for k in (3, 4, 5, 6)) + f"; r = {q:.3f} from 3 to 5 predicts b_6 {pred:.4f}, measured {b[6]:.4f} ({100 * (pred / b[6] - 1):+.1f}%)")
    with open(os.path.join(out, "turnover_tests.csv"), "w", newline="") as fh: w = csv.writer(fh, lineterminator="\n"); w.writerow(["rule", "threshold", "verdict", "numbers"]); w.writerows(rows)
    REF = tuple(range(6, 12))
    return 0


def line(C, k, D):
    """(Delta, dDelta/dD) of solution k at D from the line through solutions 2 and 3 at that D"""
    l = math.log(D - 2); v = [(float(math.exp(C[j].cs(l))), float(-C[j].s(l) * math.exp(C[j].cs(l)) / (D - 2))) for j in (2, 3)]
    return tuple(v[0][i] + (k - 2) * (v[1][i] - v[0][i]) for i in (0, 1))


def line_via(C, k, j, D):
    """the line through solutions 2 and j at D, read at solution k: (Delta, dDelta/dD)"""
    l = math.log(D - 2); v = [(float(math.exp(C[m].cs(l))), float(-C[m].s(l) * math.exp(C[m].cs(l)) / (D - 2))) for m in (2, j)]
    return tuple(v[0][i] + (k - 2) / (j - 2) * (v[1][i] - v[0][i]) for i in (0, 1))


def forecast(out):
    C = curves(); rows = []; miss = []
    for D in (5.2, 6, 7, 8, 9, 10, 12):
        for j in (4, 5):
            if not (C[j].inside(math.log(D - 2)) and C[2].inside(math.log(D - 2))): continue
            a, da = line_via(C, 3, j, D); l = math.log(D - 2); b = float(math.exp(C[3].cs(l))); sb = float(C[3].s(l)); miss.append((D, j, 100 * (a / b - 1), -(D - 2) * da / a - sb))
    err_s = max(abs(m[3]) / (m[1] - 3) for m in miss); err_d = max(abs(m[2]) / (m[1] - 3) for m in miss)
    print(f"leave solution 3 out: line through 2 and j predicts 3 at {len(miss)} (D, j); a departure c (k - 2)(k - j) from the line gives c = {err_s:.4f} in s and {err_d:.3f}% in Delta")
    for k in (4, 5, 6):
        for D in (4.6, 4.3, 4.0):
            a, da = line(C, k, D); s = -(D - 2) * da / a; sc = err_s * (k - 2) * (k - 3)
            rows.append([k, D, f"{a:.4f}", f"{s:.4f}", f"{sc:.4f}", f"forecast; Delta +-{err_d * (k - 2) * (k - 3):.2f}%"])
    for k in (4, 5, 6):
        g = lambda D, k=k: line(C, k, D)[1]; Ds = np.linspace(3.003, 3.3, 600); v = [g(D) for D in Ds]; hit = [i for i in range(len(Ds) - 1) if v[i] * v[i + 1] <= 0]
        if hit:
            i = hit[-1]; Dt = brentq(g, Ds[i], Ds[i + 1]); a, _ = line(C, k, Dt); h = 1e-4; slope = (-(Dt + h - 2) * line(C, k, Dt + h)[1] / line(C, k, Dt + h)[0] + (Dt - h - 2) * line(C, k, Dt - h)[1] / line(C, k, Dt - h)[0]) / (2 * h)
            e = err_s * (k - 2) * (k - 3) / abs(slope); rows.append([k, f"{Dt:.5f}", f"{a:.4f}", "top", f"{e:.5f}", "forecast"]); print(f"top of solution {k}: D {Dt:.5f} +- {e:.4f}, Delta {a:.4f}")
        else: rows.append([k, "", "", "top", "", "no zero of dDelta/dD in D 3.003 to 3.3"])
    for k in (2, 3):
        t = top(C[k]); rows.append([k, f"{t[0]:.5f}", f"{t[1]:.4f}", "top", f"{t[2]:.5f}", "solved"])
    with open(os.path.join(out, "turnover_forecast.csv"), "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n"); w.writerow(["solution", "D", "Delta", "s_or_top", "error_in_s_or_D", "kind"]); w.writerows(rows)
    with open(os.path.join(out, "turnover_forecast_leave3out.csv"), "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n"); w.writerow(["D", "line_through", "Delta3_miss_percent", "s3_miss"]); w.writerows([[m[0], f"2 and {m[1]}", f"{m[2]:+.4f}", f"{m[3]:+.4f}"] for m in miss])
    for r in rows: print(r)
    return 0


def end(out):
    """-d ln Delta / d ln (D - 3) between neighboring stored rows of solutions 1 to 3 at the lowest D (raw rows, no thinning): how fast Delta rises toward D = 3"""
    T = load(); rows = []
    for k in (1, 2, 3):
        D, v, e = T[k]; keep = np.ones(len(D), bool)
        for i in range(0, min(len(D) - 1, 60)):
            a, b = i, i + 1
            if D[b] - D[a] < 1e-3 * (D[a] - 3) or D[a] - 3 > 2e-3: continue
            q = -(math.log(v[b]) - math.log(v[a])) / (math.log(D[b] - 3) - math.log(D[a] - 3)); rows.append([k, f"{math.sqrt((D[a] - 3) * (D[b] - 3)):.6g}", f"{v[a]:.6f}", f"{v[b]:.6f}", f"{q:.3f}", f"{abs(v[b] - v[a]) / (D[b] - D[a]):.4g}"])
    with open(out, "w", newline="") as fh: w = csv.writer(fh, lineterminator="\n"); w.writerow(["solution", "D_minus_3", "Delta_low", "Delta_high", "minus_dlnDelta_dln_D_minus_3", "abs_dDelta_dD"]); w.writerows(rows)
    for r in rows[:14]: print(r)
    print(f"{len(rows)} rows in {out}")


def graph(out):
    sys.path[:0] = [os.path.join(ROOT, "hp"), HERE]
    import data_graphs as G
    from plot_period_all import ramp
    C = curves(); col = ramp([1, 2, 3, 4, 5, 6, 8, 11]); P, sp = law_s(); svg = G.Svg(1000, surface="#ffffff")
    y = G.caption(svg, 16, 26, "Each solution's curve climbs the common curve, then falls away from it", "Steepness s of Delta against D, for solutions 1 to 6, against x = solution number / (D \u2212 2). Low D is on the right. s = 0 is the top of a curve.")
    sx, sy = G.axes(svg, 80, 72, 870, 480, (0.05, 30, "log"), (-0.6, 1.8), "solution number divided by (D \u2212 2): low D is on the right", "steepness s", lambda v: f"{v:g}", lambda v: f"{v:.1f}")
    y15 = sy(1.5); svg.add(f'<path d="M80 {y15:.1f} H950" fill="none" stroke="{G.SERIES[7]}" stroke-width="2" stroke-dasharray="7 5"/>'); svg.text(92, y15 - 9, "1.5, the limit of the period law", size=14, fill=G.INK, weight="600")
    y0 = sy(0); svg.line(80, y0, 950, y0, G.INK, 1); svg.text(92, y0 + 34, "s = 0 is the top of a curve; below the line", size=12, fill=G.INK_SOFT); svg.text(92, y0 + 50, "the curve comes down again toward D = 3", size=12, fill=G.INK_SOFT)
    xs = [p[0] for p in P if p[0] > 0.05]; svg.add('<path d="M' + ' L'.join(f"{sx(v):.1f} {sy(0.5 + float(sp(math.log(v), 1))):.1f}" for v in xs) + f'" fill="none" stroke="{G.INK_SOFT}" stroke-width="2.5"/>')
    svg.text(sx(2.2), sy(1.36), "period law (high solutions)", size=13, fill=G.INK, anchor="end")
    for k in (1, 2, 3, 4, 5, 6, 8, 11):
        c = C[k]; s = c.s(c.ln); last = -9
        for i in range(c.N):
            x = k / (c.D[i] - 2)
            if not (0.05 < x < 30) or not (-0.6 < s[i] < 1.8) or c.D[i] < 3.002 or abs(math.log(x) - last) < 0.07: continue
            last = math.log(x); G.marker(svg, "circle", sx(x), sy(s[i]), col[k], f"solution {k} at D {c.D[i]:.4g}: s = {s[i]:.2f}")
    for r in csv.DictReader(open(os.path.join(HERE, "turnover_forecast.csv"))):
        k = int(r["solution"])
        if r["kind"].startswith("forecast") and r["s_or_top"] == "top": G.marker(svg, "triangle", sx(k / (float(r["D"]) - 2)), sy(0), col[k], f"forecast: top of solution {k} at D {float(r['D']):.4f}")
        elif r["kind"].startswith("forecast"): G.marker(svg, "diamond", sx(k / (float(r["D"]) - 2)), sy(float(r["s_or_top"])), col[k], f"forecast: solution {k} at D {r['D']}: s = {float(r['s_or_top']):.2f}")
        elif r["kind"] == "solved": G.marker(svg, "square", sx(k / (float(r["D"]) - 2)), sy(0), col[k], f"solved: top of solution {k} at D {float(r['D']):.4f}")
    x = 100
    for k in (1, 2, 3, 4, 5, 6, 8, 11): G.marker(svg, "circle", x, 610, col[k], f"solution {k}"); svg.text(x + 11, 614, f"{k}", size=13, fill=G.INK); x += 52
    svg.text(x + 4, 614, "solution number", size=13, fill=G.INK_SOFT); svg.text(92, 638, "Round dots: solved. Squares: solved tops. Diamonds and triangles: forecasts, not solved yet.", size=13, fill=G.INK_SOFT)
    G.footnote(svg, ["turnover_steepness.csv, turnover_forecast.csv, limit_curve.csv"], None, [], 658, "https://github.com/nmoinvaz/choptuik-large-d")
    open(out, "w").write(svg.finish(720)); print("wrote", out)


if __name__ == "__main__":
    kw = dict((a[2:].split("=") + [""])[:2] for a in sys.argv[1:] if a.startswith("--")); a = [a for a in sys.argv[1:] if not a.startswith("--")]; MUTATE = kw.get("mutate", "")
    if a == ["table"]: table(kw.get("out", HERE))
    elif a == ["planted"] and MUTATE in ("", "shift", "sign", "floor"): sys.exit(planted())
    elif a == ["tests"]: sys.exit(tests(kw.get("out", HERE)))
    elif a == ["forecast"]: sys.exit(forecast(kw.get("out", HERE)))
    elif a == ["end"]: end(kw.get("out", os.path.join(HERE, "turnover_end.csv")))
    elif a == ["graph"]: graph(kw.get("out", os.path.join(HERE, "turnover.svg")))
    elif a == ["law"]: law(kw.get("out", os.path.join(HERE, "turnover_law.csv")))
    elif a == ["tail"] and MUTATE in ("", "c", "V"): sys.exit(tail(kw.get("out", os.path.join(HERE, "turnover_tail.csv"))))
    else: sys.exit(__doc__)
