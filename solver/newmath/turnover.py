#!/usr/bin/env python3
"""How steep the curve Delta(D) of each echoing solution gets, and where it leaves the common curve (#1326; notes/TURNOVER.md).

    python3 solver/newmath/turnover.py table [--out=DIR]       turnover_steepness.csv (every row) and turnover_summary.csv (every solution)
    python3 solver/newmath/turnover.py planted [--mutate=...]  a made-up family with a known peel-off and top, through the same code
    python3 solver/newmath/turnover.py law [--out=FILE]        turnover_law.csv: s of the calculated law and its large-x form
    python3 solver/newmath/turnover.py tail [--out=FILE]       turnover_tail.csv: F - 16 x - 4 of the law against its derived size
    python3 solver/newmath/turnover.py tests [--out=DIR]       the peel-off rules of notes/TURNOVER.md section 3 (rules in turnover_rules.md)
    python3 solver/newmath/turnover.py forecast [--out=FILE]   turnover_forecast.csv: stored before anyone solves solutions 4 to 6 lower
    python3 solver/newmath/turnover.py scalar [--out=FILE]     turnover_cone.csv: the stored cone x at the peel-off of solutions 4 and 5
    python3 solver/newmath/turnover.py graph [--out=FILE]      turnover.svg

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
    """rows to keep: from the lowest D up, a row is dropped when ln(D - 2) is within GAP of the last kept row (near-duplicate D, and the packed rows next to D = 3)"""
    keep = np.zeros(len(D), bool); last = -9.0
    for i, d in enumerate(D):
        if math.log(d - 2) - last >= GAP: keep[i] = True; last = math.log(d - 2)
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


def top(c):
    """D, Delta and s_nodes-based error of the top (s = 0) of one curve, None if s does not change sign"""
    s = c.s(c.ln); j = [i for i in range(len(s) - 1) if s[i] > 0 >= s[i + 1] or s[i] < 0 <= s[i + 1]]
    if not j: return None
    i = j[-1] if len(j) == 1 else max(j, key=lambda i: abs(s[i] - s[i + 1]))
    l = brentq(lambda t: c.s(t), c.ln[i], c.ln[i + 1]); out = []
    for drop in (i, i + 1):
        keep = np.arange(c.N) != drop; cs = CubicSpline(c.ln[keep], c.y[keep]).derivative(); a, b = c.ln[max(i - 1, 0)], c.ln[min(i + 2, c.N - 1)]
        try: out.append(brentq(lambda t: cs(t), a, b))
        except ValueError: pass
    err = max([abs(o - l) for o in out] + [0.0])
    return math.exp(l) + 2, float(math.exp(c.cs(l))), err * math.exp(l)


def summary(C, k):
    """one row of the per-solution summary"""
    c = C[k]; m = (c.D > 3.15) & (c.s(c.ln) == c.s(c.ln)); s = c.s(c.ln); i = int(np.argmax(np.where(m, s, -9)))
    row = {"solution": k, "rows": c.N, "s_max": s[i], "D_at_s_max": c.D[i], "x_at_s_max": k / (c.D[i] - 2), "s_max_err_rows": c.s_rows[i], "s_max_err_nodes": c.s_nodes[i], "D_lowest": c.D[0]}
    t = top(c); row.update(D_top=t[0] if t else "", Delta_top=t[1] if t else "", D_top_err=t[2] if t else "")
    xs = k / (c.D - 2); o = np.argsort(xs); xs = xs[o]; dev = []
    for j in o:
        r = common(C, k, k / (c.D[j] - 2)); dev.append(np.nan if r is None else s[j] - r[0])
    dev = np.array(dev); good = np.isfinite(dev); ok = good & (xs > 0.01)
    for thr in THRESH:
        r = crossing(xs[ok], dev[ok], thr) if ok.sum() > 2 and k >= 2 else None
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
    for xi, Fi in zip(x, F):
        s = 0.5 + sp(math.log(xi), 1); big = 1.5 - 4 / (16 * xi + 4); rows.append([f"{xi:.6g}", f"{Fi:.6f}", f"{s:.5f}", f"{big:.5f}", f"{16 * xi + 4:.5f}"])
    with open(out, "w", newline="") as fh: w = csv.writer(fh, lineterminator="\n"); w.writerow(["k_over_n", "F", "s_law", "s_large_x", "F_large_x"]); w.writerows(rows)
    print(f"{len(rows)} rows in {out}; largest s_law {max(float(r[2]) for r in rows):.4f} at x {x[int(np.argmax([float(r[2]) for r in rows]))]:.3g}")


def tail(out):
    sys.path.insert(0, os.path.join(ROOT, "solver/inner_conv")); import limit_curve as L
    V = brentq(lambda v: v - 1 / math.tanh(v), 1.1, 1.3); c = -math.log(V * V - 1) / V ** 2; rows = []
    for F in (30, 40, 50, 60, 84.166, 100, 120, 150, 200):
        x, Fv, y0, yc = L.roots((2 * math.pi / F) ** 2)[0]; L0 = math.log(8) - y0; Lc = math.log(8) - yc; eps = Fv - 16 * x - 4; z = math.exp(Lc - L0)
        pred = F * F / 4 * math.exp(-(V - 1) * F / 2 - c); rows.append([f"{x:.6f}", f"{Fv:.6f}", f"{L0 - V * F / 2:.5f}", f"{eps:.4e}", f"{F * F / 4 * z:.4e}", f"{pred:.4e}"])
        print(rows[-1])
    with open(out, "w", newline="") as fh: w = csv.writer(fh, lineterminator="\n"); w.writerow(["k_over_n", "F", "L0_minus_VF_over_2", "F_minus_16x_minus_4", "F2_over_4_z", "derived_size"]); w.writerows(rows)
    print(f"V = {V:.10f}, c = -ln(V^2-1)/V^2 = {c:.6f}")


if __name__ == "__main__":
    kw = dict((a[2:].split("=") + [""])[:2] for a in sys.argv[1:] if a.startswith("--")); a = [a for a in sys.argv[1:] if not a.startswith("--")]; MUTATE = kw.get("mutate", "")
    if a == ["table"]: table(kw.get("out", HERE))
    elif a == ["planted"] and MUTATE in ("", "shift", "sign", "floor"): sys.exit(planted())
    elif a == ["law"]: law(kw.get("out", os.path.join(HERE, "turnover_law.csv")))
    elif a == ["tail"]: tail(kw.get("out", os.path.join(HERE, "turnover_tail.csv")))
    else: sys.exit(__doc__)
