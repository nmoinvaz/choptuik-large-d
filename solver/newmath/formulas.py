#!/usr/bin/env python3
"""Evaluates the labeled formulas of notes/FORMULAS.md against stored values.

    python3 solver/newmath/formulas.py                  every label; writes solver/newmath/formulas.csv
    python3 solver/newmath/formulas.py --only=P1,C1     some labels; writes no file
    python3 solver/newmath/formulas.py --mutate=P1      moves one coefficient of P1 by 1 %; P1 must fail (exit 1)
    python3 solver/newmath/formulas.py --mutations      every label's mutation; exits 1 if a mutated label still passes
    --out=FILE   another file than formulas.csv

A stated figure is met when the difference is at most the figure plus half a unit of its last printed digit. Where the
page states no figure, the bar column says what the bar is. Exit 1 if any row misses its bar. A formula's own script is
imported; nothing is fitted here. A label whose script is not merged is read from the commit named below, so its branch
must have been fetched.
"""
import contextlib
import csv
import importlib
import io
import json
import math
import os
import re
import subprocess
import sys
import tempfile
import time
import types
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
for d in ("solver", "solver/newmath", "solver/inner_conv", "solver/proof", "solver/cauchy", "hp"):
    sys.path.insert(0, os.path.join(ROOT, d))
ARGS = sys.argv[1:]
OUT = os.path.join(HERE, "formulas.csv")
RINGS, MODERULE = "73fc41383", "b8c1e0006"
HEAD = ["label", "point", "formula", "stored", "difference", "allowed", "kind", "bar", "ok"]
CHECKS, SKIPPED = {}, {}


def mod(name):
    """a repository script as a module; several read sys.argv when imported"""
    keep, sys.argv = sys.argv, [name]
    try:
        return importlib.import_module(name)
    finally:
        sys.argv = keep


def rows(path):
    with open(os.path.join(ROOT, path), newline="") as fh:
        return list(csv.DictReader(line for line in fh if not line.startswith("#")))


def branch(commit, path):
    """the text of a file that may not be in this checkout: the checkout's copy if it has one, else the named commit's"""
    p = os.path.join(ROOT, path)
    if os.path.exists(p):
        with open(p) as fh:
            return fh.read()
    return subprocess.run(["git", "-C", ROOT, "show", f"{commit}:{path}"], capture_output=True, text=True, check=True).stdout


def branch_rows(commit, path):
    return list(csv.DictReader(io.StringIO(branch(commit, path))))


def branch_mod(commit, path):
    m = types.ModuleType(os.path.basename(path)[:-3])
    m.__file__ = os.path.join(ROOT, path)
    keep, sys.argv = sys.argv, [m.__name__]
    try:
        exec(compile(branch(commit, path), m.__file__, "exec"), m.__dict__)
    finally:
        sys.argv = keep
    return m


def said(f):
    """what a script's function printed"""
    with contextlib.redirect_stdout(io.StringIO()) as out:
        f()
    return out.getvalue()


def check(label):
    def add(f):
        CHECKS[label] = f
        return f
    return add


def row(point, value, stored, allowed, bar, rel=False):
    """value and stored may be floats, mpf or decimal strings; the difference is taken at 50 digits"""
    from mpmath import mp, mpf, nstr
    with mp.workdps(50):
        v, s = mpf(value), mpf(stored)
        d = abs(v / s - 1) if rel else abs(v - s)
        return [point, nstr(v, 17), nstr(s, 17), f"{float(d):.3e}", f"{float(allowed):.3e}",
                "relative" if rel else "absolute", bar, "yes" if d <= allowed else "NO"]


_SOL = None


def solved(k, D):
    """(Delta, error) of the best stored solve of solution k at the D written as the string D"""
    global _SOL
    if _SOL is None:
        _SOL = {(r["solution"], r["D"]): r for r in rows("hp/data/solutions_all_D.csv") if r["best"] == "1"}
    r = _SOL[(str(k), D)]
    return r["Delta"], r["error"]


_GAM = None


def gamma_stored(D):
    """gamma of the highest M stored at D"""
    global _GAM
    if _GAM is None:
        _GAM = {}
        for r in rows("hp/data/gamma_all.csv"):
            if float(r["D"]) not in _GAM or int(r["M"]) > int(_GAM[float(r["D"])]["M"]):
                _GAM[float(r["D"])] = r
    return _GAM[float(D)]["gamma"]


# ---- echo period, solution 1

@check("P1")
def p1(m):
    f = mod("formula_all")
    if m:
        c = {k: v.copy() for k, v in f.coefficients()[0].items()}
        c["a"][1] *= 1.01
        f._C = c
    try:
        return [row(f"D {D}", float(f.delta(float(D))), solved(1, D)[0], a, "stated")
                for D, a in (("5", 4.35e-9), ("12", 4.35e-9), ("25.07972", 1.05e-8), ("44.090299", 5.85e-8))]
    finally:
        f._C = None


@check("P2")
def p2(m):
    s = mod("formula_cut_score")
    J, ns, c = s.load_formula(56, None)
    if m:
        c = list(c)
        c[1] *= s.arb("1.01")
    out = []
    for D in ("100", "200", "10000"):
        v = s.value(c, s.cheb_at(s.d_decimal(D), ns, 56))
        out.append(row(f"D {D}", v.mid().str(45, radius=False), solved(1, D)[0], 1.55e-23, "stated, direct solves"))
    table = subprocess.run(["git", "-C", ROOT, "show", J["data_commit"] + ":hp/data/delta_all.csv"], check=True,
                           capture_output=True, text=True).stdout
    for r in csv.DictReader(table.splitlines()):
        if r["D"] in ("5.0", "12.0"):
            v = s.value(c, s.cheb_at(s.d_float(r["D"]), ns, 56))
            out.append(row(f"D {r['D']}, the row the fit used", v.mid().str(45, radius=False), r["Delta"],
                           1.15 * float(r["err"]), "stated: 1.15 errors of the fitted rows"))
    return out


def series_table():
    s = mod("series_digits")
    with open(os.path.join(ROOT, "notes", "FORMULA_FORMS.md"), encoding="utf-8") as fh:
        cells = s.read_cells(fh.read().split("\n"))
    return s, {n: [Fraction(1, 2) if cells[n][k] is None else cells[n][k][0] for k in range(len(cells[n]))] for n in cells}


def series_rows(name, column, allowed, m):
    """the series of FORMULA_FORMS.md at the points its fit used, the D nearest 10, 15, 20 and 30"""
    s, c = series_table()
    c = list(c[name])
    if m:
        c[1] *= Fraction(101, 100)
    delta, gamma, _ = mod("formula").table_inputs()
    x, y = (delta if column == "Delta" else gamma)[:2]
    out = []
    for near in (10, 15, 20, 30):
        i = min(range(len(x)), key=lambda i: abs(1 / float(x[i]) - near))
        v = s.series(c, Fraction(float(x[i])))
        out.append(row(f"D {1 / float(x[i]):.8g}, fitted point", str(v.numerator / v.denominator), repr(float(y[i])), allowed,
                       "stated"))
    return out


@check("P3")
def p3(m):
    return series_rows("Delta", "Delta", 1.65e-8, m)


@check("C3")
def c3(m):
    return series_rows("gamma", "gamma", 2.35e-9, m)


@check("P4")
def p4(m):
    d0, d1, d2 = 1.6438937451, 10.37528 * (1.01 if m else 1), -49.1685
    out = []
    for D in ("1000", "10000", "100000"):
        n = float(D) - 2
        out.append(row(f"D {D}", d0 + d1 / n + d2 / n ** 2, solved(1, D)[0], abs(d2) / n ** 2,
                       "no figure stated; the last term kept"))
    return out


@check("P5")
def p5(m):
    P = mod("large_d_period")
    w = [dict(r) for r in csv.DictReader(open(os.path.join(P.DATA, "large_d_series.csv")))]
    if m:
        for r in w:
            if r["solution"] == "1" and r["order"] == "1":
                r["w"] = str(P.mpf(r["w"]) * P.mpf("1.01"))
    f = P.Period(1, rows=w)
    return [row(f"solution 1, D {D}", f(D)[0].real, solved(1, D)[0], a, "stated", rel=True)
            for D, a in (("4", 4.5e-9), ("5", 3.5e-12), ("10", 3.5e-22))]


@check("P6")
def p6(m):
    b = 4.1174 * (1.01 if m else 1)
    f = lambda k: 2 * math.pi / math.sqrt(1.89506 * k + b * math.sqrt(k) + 6.9355)
    stored = {r["solution"]: r["Delta"] for r in rows("solver/inner_conv/data/ladder_inf_beyond.csv")}
    out = [row(f"forecast, k {k}", f(int(k)), stored[k], 1.5e-6, "no figure stated; 6 stored decimals and 5 digits of the"
               " constants") for k in ("100", "110")]
    states = {r["solution"]: r for r in rows("solver/inner_conv/data/ladder_law_states.csv")}
    out += [row(f"solved, k {k}", f(int(k)), states[k]["Delta"], 2e-4, "no figure stated; plot_ladder_inf.py's bar")
            for k in ("80", "100")]
    return out


# ---- echo period, many solutions

def high(k, i):
    """(D as written, Delta) of the i-th row of solution k in the table of the limit law's misses, for solutions past 11"""
    r = [r for r in rows("solver/inner_conv/data/limit_miss_table.csv") if r["solution"] == str(k)][i]
    return r["D"], r["Delta_solved"]

def near(point, value, k, D, allowed, bar, rel=True):
    return row(f"{point}solution {k}, D {D}", value, solved(k, D)[0], allowed, bar, rel)


@check("P8")
def p8(m):
    f = mod("period_all")
    coefs = f.load_coef()
    if m:
        st, tm, c = coefs["A"]
        c = c.copy()
        c[0] *= 1.01
        coefs["A"] = (st, tm, c)
    out = [near("", f.period(k, float(D), coefs)["A"], k, D, a, "stated")
           for k, D, a in ((4, "10", 5.65e-5), (8, "34", 5.65e-5), (3, "10", 7.15e-5))]
    for k in (15, 30):
        D, s = high(k, 0)
        out.append(row(f"solution {k}, D {D}", f.period(k, float(D), coefs)["A"], s, 8.65e-5, "stated", rel=True))
    return out


@check("P9")
def p9(m):
    f = mod("period_every")
    forms, coefs = f.load_forms()
    if m:
        for name in ("E010", "E100", "E030"):
            tm, c = coefs[name]
            c = c.copy()
            c[abs(c).argmax()] *= 1.01
            coefs[name] = (tm, c)
    return [near(f"{name}, ", f.value(k, float(D), name, forms, coefs), k, D, a, "stated")
            for name, a in (("E010", 9.05e-5), ("E100", 6.535e-4), ("E030", 2.865e-4))
            for k, D in ((4, "10"), (5, "30.5"))]


@check("P10")
def p10(m):
    b = [1.8997355, 4.0317523, 7.3376883, -0.5345004, 3.5309948, -1.6570319]
    if m:
        b[1] *= 1.01
    states = {r["solution"]: r for r in rows("solver/inner_conv/data/ladder_law_states.csv")}
    out = []
    for k in ("5", "20", "100"):
        w = math.sqrt(sum(c * int(k) ** p for c, p in zip(b, (1, .5, 0, -.5, -1, -1.5))))
        out.append(row(f"omega at D = infinity, solution {k}", w, states[k]["omega"], 5.45e-5, "stated", rel=True))
    return out


@check("P11")
def p11(m):
    f = mod("period_every")
    forms, coefs = f.load_forms()
    if m:
        for name in ("L35", "L31", "L303"):
            tm, c = coefs[name]
            c = c.copy()
            c[abs(c).argmax()] *= 1.01
            coefs[name] = (tm, c)
    return [near(f"{name}, ", f.value(k, float(D), name, forms, coefs), k, D, a, "stated")
            for name, a in (("L35", 3.65e-4), ("L31", 5.35e-4), ("L303", 2.15e-3))
            for k, D in ((1, "3.5"), (3, "3.5"))]


@check("P12")
def p12(m):
    c = [1.752403, 2.486429, 8.257623, -29.245836, 44.944706, -45.106964, 30.660868, -12.653060, 2.349289]
    if m:
        c[1] *= 1.01
    return [near("", sum(a * math.sqrt(float(D) - 3) ** i for i, a in enumerate(c)), 1, D, 1.95e-5, "stated", rel=False)
            for D in ("3.04315", "3.05", "3.5", "4")]


@check("P13")
def p13(m):
    power = 1.5 * (1.01 if m else 1)
    out = []
    for D in ("4", "6", "10"):
        d2, d3 = (float(solved(k, D)[0]) for k in (2, 3))
        out.append(near("line through solutions 2 and 3, ", d2 + 2 * (d3 - d2), 4, D, 1.45e-2, "stated: 1.4 %"))
    for D, k in (("7", 2), ("8.5", 2), ("8.5", 5)):
        step = float(solved(k + 1, D)[0]) - float(solved(k, D)[0])
        out.append(row(f"step {k} to {k + 1}, D {D}, C = 15.3", 15.3 * (float(D) - 2) ** -power, step, 1.45e-2,
                       "stated: 1.4 %", rel=True))
    return out


@check("P15")
def p15(m):
    """the worst stored row of each of the three ranges of k"""
    f = mod("limit_next")
    table = rows("solver/inner_conv/data/limit_miss_table.csv")
    out = []
    for lo, hi, a in ((3, 3, 7.05e-2), (4, 11, 5.65e-2), (12, 50, 5.75e-3)):
        r = max((r for r in table if lo <= int(r["solution"]) <= hi), key=lambda r: abs(float(r["miss_percent"])))
        k, D = int(r["solution"]), float(r["D"])
        size = f.SIZE[k] * (0.99 if m else 1)
        out.append(row(f"solution {k}, D {r['D']}", f.periods(k, [D], size=size)[D], r["Delta_solved"], a,
                       "stated: worst of the stored rows", rel=True))
    return out


# ---- critical exponent

@check("C1")
def c1(m):
    f = mod("formula_all")
    if m:
        c = {k: v.copy() for k, v in f.coefficients()[0].items()}
        c["e"][1] *= 1.01
        f._C = c
    try:
        return [row(f"D {D}", float(f.gamma(float(D))), gamma_stored(D), a, "stated")
                for D, a in (("5", 3.35e-8), ("12", 3.35e-8), ("25.07972", 2.35e-9), ("33.032742", 5.5e-7))]
    finally:
        f._C = None


@check("C2")
def c2(m):
    a, b, c = 3.0324521676 * (1.01 if m else 1), -34.381300, 525.829
    stored = {r["D"]: r["gamma"] for r in rows("hp/data/gamma_form_s.csv")}
    out = []
    for D in ("200", "1000", "10000"):
        n = float(D) - 2
        out.append(row(f"D {D}", 1 / (2 + a / n + b / n ** 2 + c / n ** 3), stored[D], c / n ** 3 / 4,
                       "no figure stated; the last term over 4"))
    return out


# ---- solutions without an echo

@check("N1")
def n1(m):
    f = mod("no_echo_phase")
    stored = {r["number"]: r["r2"] for r in rows("solver/newmath/no_echo_list_infinity.csv")}
    keep, f.ctx.prec = f.ctx.prec, 300
    try:
        B = f.betas()
        if m:
            B = [str(f.arb(B[0]) * f.arb("1.01"))] + B[1:]
        out = []
        for j, n, a in (("3", 1, 4.5e-3), ("3", 4, 2.5e-6), ("3", 7, 9.5e-10), ("100", 1, 7.5e-7)):
            r = f.formula(int(j), B[:n]).sqrt().mid()
            s = f.arb(stored[j]).sqrt().mid()
            out.append(row(f"r of number {j}, to beta_{2 * n - 1}", r.str(40, radius=False), s.str(40, radius=False), a,
                           "stated", rel=True))
        return out
    finally:
        f.ctx.prec = keep


@check("N3")
def n3(m):
    b = 0.9102722 * (1.01 if m else 1)
    table = rows("solver/newmath/no_echo_rule.csv")
    out = []
    for r in (table[0], table[len(table) // 2], table[-1]):
        n, mm, N, Q, r2 = (float(r[k]) for k in ("n", "m", "N", "Q", "r2"))
        rest = (N - n / 2 - mm - 0.75 - b * (1 - Q / 2) / math.sqrt(r2)) * r2
        out.append(row(f"(theta - rule) r^2, n {r['n']}, m {r['m']}", rest, r["rest_times_r2"], 1.5e-4,
                       "the stored column, 4 decimals"))
    return out


# ---- growing modes, light rings

@check("G1")
def g1(m):
    table = rows("solver/inner_conv/data/modes_by_solution.csv")
    out = []
    for k in "12345":
        mine = [r for r in table if r["solution"] == k]
        top = max((r["precision"] == "dd", int(r["n"])) for r in mine)
        count = sum(r["role"] == "above" and (r["precision"] == "dd", int(r["n"])) == top
                    and not any(abs(complex(float(r["re"]), float(r["im"])) - gauge) < 1e-6 for gauge in (0, 1)) for r in mine)
        out.append(row(f"solution {k}", (2.02 if m else 2) * int(k) - 1, count, 0, "stated: an integer"))
    return out


@check("L5")
def l5(m):
    out = []
    for r in rows("solver/newmath/ring_threshold_hod.csv"):
        if float(r["D"]) in (3, 3.4, 3.5):
            D = float(r["D"])
            out.append(row(f"D {r['D']}", (2.02 if m else 2) * (D - 1) / (2 * D - 3) ** 2, r["C_max"], 1e-11,
                           "the stored digits"))
    return out


# ---- stored values only: the states these need are in the raw-data repository

@check("C4")
def c4(m):
    table = {r["item"]: r for r in rows("hp/data/gamma_cut_refit.csv") if r["part"] in ("score", "frontier-score")}
    out = []
    for item, a in (("gamma(3.1)", 1.25e-5), ("gamma(3.00646875)", 1.85e-9)):
        v = float(table[item]["value"]) * (1.01 if m else 1)
        out.append(row(f"{item}, stored prediction", v, table[item]["reference"], a, "stated: largest miss; not refitted here"))
    return out


@check("G2")
def g2(m):
    table = rows("solver/newmath/mode_tones_table.csv")
    z = lambda r, kind, f=1: complex(f * float(r[f"growth_{kind}"]), float(r[f"freq_{kind}"]))
    out = []
    for kind, stated, a in (("averaged", 0.15, 0.005), ("corrected", 0.064, 0.0005)):
        worst = max(table, key=lambda r: float(r[f"miss_{kind}"]))
        miss = abs(z(worst, kind, 1.01 if m else 1) - z(worst, "solved"))
        point = f"solution {worst['solution']}, dot {worst['dot']}, {kind}"
        out.append(row(f"{point}: miss from the stored rates", miss, worst[f"miss_{kind}"], 2e-6, "the stored column, 6 decimals"))
        out.append(row(f"{point}: largest miss of {len(table)}", max(miss, float(worst[f"miss_{kind}"])), 0, stated + a,
                       "stated: the upper end"))
    return out


@check("G4")
def g4(m):
    table = [r for r in rows("solver/newmath/dot_slope_compare.csv") if int(r["solution"]) <= 6]
    within, off = 0, []
    for r in table:
        a1, fit = float(r["a1"]) * (1.01 if m else 1), float(r["fit"])
        if abs(a1 - fit) <= max(1e-3 * abs(a1), float(r["fit_spread"])):
            within += 1
        else:
            off.append((r, a1))
    out = [row(f"slopes within dot_slope.py's bar, of {len(table)}", within, 38, 0, "stated: 38 of 40; stored slopes")]
    out += [row(f"solution {r['solution']}, rate {r['m']}, {r['part']}", a1, r["fit"], 1.5e-2, "stated: about 1 %", rel=True)
            for r, a1 in off[:2]]
    return out


# ---- growing modes

@check("G5")
def g5(m):
    L = mod("large_d_rates")
    L.resum()
    w = [r for r in rows("solver/inner_conv/data/large_d_rates.csv") if r["solution"] == "1"]
    from mpmath import mp, mpf
    with mp.workdps(60):
        c = list(L.coefficients(w, "front")[:60])
        if m:
            c[1] *= mpf("1.01")
        rate = L.Rate(c, -1 / mpf(w[0]["sing"]))
        return [row(f"gamma, D {D}", 1 / rate(mpf(D))[0].real, gamma_stored(D), a, "stated", rel=True)
                for D, a in (("5", 3.5e-10), ("10", 1.55e-13), ("12", 1.55e-13))]


@check("G6")
def g6(m):
    from mpmath import mp, mpf, pi
    table = {float(r["D"]): r for r in rows("hp/data/lam_gauge.csv") if r["role"] == "backbone"}
    out = []
    with mp.workdps(50):
        for D in (4, 101):
            r = table[D]
            out.append(row(f"D {r['D']}, 4 pi mu / Delta", 4 * pi * mpf(r["mu"]) / mpf(r["Delta"]), r["lam_g"], 1e-15,
                           "identity; no figure stated"))
        for D in (202, 209):
            n = mpf(D) - 2
            v = 1 - mpf("7.4165644") * (mpf("1.01") if m else 1) / n + mpf("107.5086") / n**2 - 1530 / n**3
            out.append(row(f"D {D}, series in 1/n", v, table[D]["lam_g"], 1530 / n**3, "no figure stated; the last term kept"))
    return out


# ---- light rings

@check("L1")
def l1(m):
    R = mod("ring_end")
    table = rows("solver/newmath/ring_end_pairs.csv")
    D, xs, xu, ts, tu = (mod("numpy").array([float(r[k]) for r in table])
                         for k in ("D", "x_stable", "x_unstable", "trace_stable", "trace_unstable"))
    ends = R.analytic_ends(D, xs, xu * (1.01 if m else 1), ts, tu)
    return [row(f"D_end from {name}", float(v), 3.46265, 2e-4, "stated range 3.46246 to 3.46284")
            for name, v in ends.items() if math.isfinite(v)]


@check("L2")
def l2(m):
    R = mod("ring_map")
    beyond = {r["D"]: r for r in rows("solver/newmath/ring_map_beyond.csv")}
    out = []
    for r in rows("solver/newmath/ring_map_rates.csv"):
        D, l = r["D"], int(r["l"])
        key = next((k for k in beyond if float(k) == float(D)), None)
        if float(D) != 3.475 or l not in (2, 3):
            continue
        b = beyond[key]
        turns, trace = (complex(float(b[f"{n}_re"]), float(b[f"{n}_im"])) for n in ("turns", "trace"))
        v = R.ring_rate(float(D), l, float(solved(1, "3.475")[0]), turns * (1.01 if m else 1), trace)
        out.append(row(f"rate, D {D}, l {l}", complex(v).real, r["ring"], 2e-6, "the stored column, 6 decimals"))
    for r in rows("solver/newmath/ring_map_growth.csv"):
        a = {8: 0.00665, 128: 0.00015}.get(int(r["l"]))
        if a:
            out.append(row(f"end of growth, l {r['l']}, stored", r["D_end_ring"], r["D_end_solved"], a, "stated"))
    return out


@check("L3")
def l3(m):
    W = mod("ring_end_waves")
    np = mod("numpy")
    from scipy.interpolate import CubicSpline
    here = os.path.join(ROOT, "solver", "newmath")
    got = [x for x in W.read_rings([os.path.join(here, "ring_end_rings.csv")], [here]) if 3.39 <= x[0] <= 9]
    D, Ss, Su, ts, tu = (np.array([x[i] for x in got]) for i in range(5))
    merger = W.merger_from(D, Ss, Su, ts, tu, 2)
    end = (merger["tr_diff"] + merger["tr_sum"]) / 2
    keep = D < end - 1e-4
    model = W.Model(D[keep], Ss[keep], Su[keep], ts[keep], tu[keep], end, deg=(2, 2, 2))
    if m:
        model.Q = model.Q.copy()
        model.Q[-1] *= 1.01
    near_end = sorted((float(x[0]), float(solved(1, x[0])[0])) for x in
                      [(r["D"],) for r in rows("hp/data/solutions_all_D.csv") if r["solution"] == "1" and r["best"] == "1"]
                      if 3.39 <= float(x[0]) <= 3.66)
    curve = CubicSpline(*zip(*near_end))
    out = []
    stored = rows("solver/newmath/ring_end_waves.csv")
    for l in (8, 64):
        for Dw in (3.475, 3.5):
            r = next((r for r in stored if int(r["l"]) == l and float(r["D"]) == Dw), None)
            if r:
                out.append(row(f"rate, D {Dw}, l {l}", float(np.real(W.predict_curve(model, curve, Dw, l))), r["formula_re"], 3e-4,
                               "no figure stated; the table's period fit is not stored, the solved period stands in"))
    for r in rows("solver/newmath/ring_end_waves_ends.csv"):
        l = int(r["l"])
        if l not in (8, 128):
            continue
        z = float(W.zero_of(model, curve, l, "half"))
        out.append(row(f"D where l {l} stops growing", z, r["D_zero_formula"], 1e-4, "no figure stated; the stored column"))
        width = float(r["D_zero_table"]) - float(r["D_end_merger"])
        out.append(row(f"stored miss over the distance from the end, l {l}",
                       abs(float(r["D_zero_formula"]) - float(r["D_zero_table"])) / width, 0, {8: 0.13450, 128: 0.0215}[l], "stated"))
    return out


@check("L4")
def l4(m):
    out = []
    for r in rows("solver/newmath/ring_waves_rates.csv"):
        if int(r["l"]) == 64 and int(r["rank"]) == 1 and r["converged"] == "1":
            D = float(r["D"])
            out.append(row(f"D {r['D']}, l 64", D / 2 * (1.01 if m else 1) - 1, r["re"], 3.5e-3, "stated: 0.003"))
    return out


# ---- solutions without an echo

@check("N2")
def n2(m):
    N = mod("no_echo_phase_D")
    import shutil
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        for name in ("no_echo_gamma_poly.csv", "no_echo_list_by_D.csv", "no_echo_rule.csv"):
            shutil.copy(os.path.join(N.base.HERE, name), tmp)
        if m:
            path = os.path.join(tmp, "no_echo_gamma_poly.csv")
            with open(path) as fh:
                table = list(csv.reader(fh))
            table[1][2] = repr(float(table[1][2]) * 1.01)
            with open(path, "w", newline="") as fh:
                csv.writer(fh).writerows(table)
        keep, N.base.HERE = N.base.HERE, tmp
        N.kw["csv"] = os.path.join(tmp, "out.csv")
        try:
            status = N.list_D()
            if status:
                return [row("no_echo_phase_D.py list", status, 0, 0, "the script's own limit")]
            with open(N.kw["csv"]) as fh:
                got = {(float(r["D"]), int(r["number"])): r for r in csv.DictReader(fh)}
        finally:
            N.base.HERE = keep
            del N.kw["csv"]
    stated = {3: (3.5e-3, 9.5e-3, 1.5e-2), 4: (4.5e-4, 1.5e-3, 2.5e-3), 6: (2.5e-5, 9.5e-5, 2.5e-4), 8: (3.5e-6, 1.5e-5, 3.5e-5)}
    return [row(f"D {D}, number {j}: |r formula / r solved - 1|", got[D, j]["error_to_g7"], 0, a, "stated, terms to g_7")
            for j, figures in stated.items() for D, a in zip((4.0, 12.0, 102.0), figures)]


@check("N4")
def n4(m):
    C = mod("cone_law_rates")
    stored = {(float(r["re_lambda_over_1_minus_Q"]), float(r["im"])): r for r in rows("solver/newmath/cone_law_converge.csv")
              if r["Q"] == "0.3" and float(r["r"]) > 21}
    keep = C.B0
    C.B0 = keep * (1.01 if m else 1)
    try:
        out = []
        for l, figure, a in ((1.3, 0.0023, 5e-5), (-1.6, 0.030, 5e-4)):
            r = stored[l, 0.0]
            miss = C.compare(0.3, float(r["J"]), l, 12.0)[2]
            out.append(row(f"Q 0.3, r 21.2, rate {l}: miss against the table", miss, r["miss_over_size"], 1e-4,
                           "the stored digits", rel=True))
            out.append(row(f"Q 0.3, r 21.2, rate {l}: miss", miss, figure, a, "stated: 0.0023 to 0.030"))
        return out
    finally:
        C.B0 = keep


# ---- echo period, more

@check("P7")
def p7(m):
    from mpmath import coth, exp, findroot, log, mpf
    V = findroot(lambda v: v - coth(v), mpf("1.2")) * (mpf("1.01") if m else 1)
    c = -log(V * V - 1) / V**2
    out = []
    for r in rows("solver/newmath/turnover_tail.csv"):
        F = float(r["F"])
        if F in (150, 200):
            v = F * F / 4 * exp(-(V - 1) * F / 2 - c)
            out.append(row(f"F {F:g}, derived size", v, r["derived_size"], 1e-4, "the stored digits", rel=True))
            out.append(row(f"F {F:g}, F - 16x - 4", v, r["F_minus_16x_minus_4"], 0.2, "turnover.py's bar, 20 %", rel=True))
    return out


@check("P14")
def p14(m):
    pair = mod("pair_pull")
    keep = pair.P6
    pair.P6 = [x * (1.01 if m else 1) for x in keep]
    try:
        out = []
        for r in rows("solver/newmath/pair_pull.csv"):
            if r["on_test_list"] == "1" and r["counts"] == "1":
                v, meas = pair.pull(int(r["solution"]), float(r["h"])), float(r["pull"])
                point = f"solution {r['solution']}, D {r['D']}"
                out.append(row(f"{point}: rule - measured", v - meas, r["rule_minus_pull"], 2e-4, "the stored digits"))
                out.append(row(f"{point}: rule", v, meas, 5.35e-3, "stated"))
        return out
    finally:
        pair.P6 = keep


# ---- nonspherical modes

def spherical(k):
    """the spherical rates of solution k at D = infinity, from the best stored run"""
    mine = [r for r in rows("solver/inner_conv/data/modes_by_solution.csv") if r["solution"] == str(k)]
    top = max((r["precision"] == "dd", int(r["n"])) for r in mine)
    return [complex(float(r["re"]), float(r["im"])) for r in mine if (r["precision"] == "dd", int(r["n"])) == top]


def tied(name, shift, m):
    """the table's rate against a spherical rate minus shift - l, taken modulo i omega and conjugation"""
    omega = {r["solution"]: float(r["omega"]) for r in rows("solver/inner_conv/data/ladder_law_states.csv")}
    out = []
    for r in rows(f"solver/inner_conv/data/{name}"):
        if r["D"] != "inf" or r["sign"] != "any" or r["l"] not in ("2", "3"):
            continue
        k = {"first": 1, "second": 2}[r["solution"]]
        stored = complex(float(r["lambda_re"]), float(r["lambda_im"]))
        drop = shift * (1.01 if m else 1) + int(r["l"])
        same = (complex(z.real, z.imag + omega[str(k)] * round((stored.imag - z.imag) / omega[str(k)]))
                for s in spherical(k) for z in (s - drop, s.conjugate() - drop))
        v = min(same, key=lambda z: abs(z - stored))
        allowed = max(1e-7, float(r["change_J"]), float(r["change_M"]))
        for part, a, b in (("Re", v.real, stored.real), ("Im", v.imag, stored.imag)):
            out.append(row(f"solution {k}, l {r['l']}, {r['class']}, {part}", a, b, allowed,
                           "no figure stated; 1e-7 or the row's change with J or M"))
    return out


@check("S1")
def s1(m):
    return tied("mode_tensor.csv", 2, m)


@check("S4")
def s4(m):
    return tied("mode_vector.csv", 1, m)


@check("S2")
def s2(m):
    a1, out = 3.0324521676, []
    for r in rows("solver/inner_conv/data/mode_scalar.csv"):
        if r["solution"] == "first" and r["D"] == "10000" and r["class"] == "even" and r["rank"] == "1":
            l = int(r["l"])
            drop = a1 * (l - 1) / (10000 - 2)
            out.append(row(f"D 10000, l {l}", 2 * (1.01 if m else 1) - l - drop, r["lambda_re"], 0.03 * drop,
                           "no figure stated; 3 % of the 1/(D - 2) term"))
    Z = mod("mode_scalar_zero")
    if m:
        Z.A1 = {**Z.A1, 2: Z.A1[2] * 1.01}
    for l, line, want in re.findall(r"l = (\d): .*?, ([-\d.]+) at 1/n = 0 by a line; predicted ([-\d.]+)", said(Z.read)):
        out.append(row(f"solution 2, l {l}, n to infinity", want, line, 0.00075, "stated 0.4720 against 0.4727"))
    return out


# ---- other

@check("X1")
def x1(m):
    out = []
    for r in rows("solver/cauchy/data/horizon_check.csv"):
        if r["eps_ref"] and r["x_B"]:
            eps = (float(r["D"]) - 2) * (1.01 if m else 1) / (2 * (1 - float(r["x_B"]))) - 1
            out.append(row(f"solution {r['solution']}, D {r['D']}", eps, r["eps_ref"], 1e-7,
                           "exact; the two columns are measured apart"))
    return out


@check("X2")
def x2(m):
    H = mod("horizon_wave")
    out = []
    for D in ("5", "20.043653"):
        r = next(r for r in rows("solver/cauchy/data/horizon_wave.csv") if r["solution"] == "1" and r["D"] == D)
        v = H.closed(float(D) - 2, r["omega"]) * float(r["m1"])
        out.append(row(f"free wave, D {D}", v, r["free"], 1e-6, "exact; the stored column", rel=True))
    best = {}
    for r in rows("solver/cauchy/data/cauchy_horizon.csv"):
        key = (r["solution"], float(r["D"]))
        if r["p1"] and (key not in best or int(r["M"]) > int(best[key]["M"])):
            best[key] = r
    power = 2 * math.pi**2 * (1.01 if m else 1)
    off = [float(r["p1"]) / (0.437 * math.exp(-power / float(r["Delta"]))) - 1 for (k, D), r in best.items()
           if float(r["Delta"]) > 2.5 and not (k == "1" and D < 4)]
    out.append(row(f"size rule, lowest of {len(off)} rows", min(off), -0.23, 5e-3, "stated"))
    out.append(row(f"size rule, highest of {len(off)} rows", max(off), 0.15, 5e-3, "stated"))
    return out




# ---- formulas not merged

@check("L6")
def l6(m):
    out, stated = [], {"2second": 0.25, "3third": 0.32, "3second": 0.21}
    for r in branch_rows(RINGS, "solver/newmath/ring_resonance_drive.csv"):
        if r["family"] != "ham" or r["name"] not in stated:
            continue
        delta = 3 * (float(r["kappa"]) * float(r["F"]) ** 2 / 4) ** (1 / 3) * (1.01 if m else 1)
        out.append(row(f"{r['name']}, delta", delta, r["delta"], 1e-9, "the stored delta; reproduction"))
        out.append(row(f"{r['name']}, delta above n - m", delta / float(r["miss"]) - 1, stated[r["name"]], 0.005, "stated"))
        out.append(row(f"{r['name']}, end in D, predicted minus true", r["D_predicted_minus_true"], -0.042, 0.0065,
                       "stated low by 0.036 to 0.048"))
    return out


@check("G3")
def g3(m):
    M = branch_mod(MODERULE, "solver/newmath/mode_rule.py")
    pred = branch_rows(MODERULE, "solver/newmath/mode_rule_predict.csv")
    out = []
    for k in (6, 10):
        C = M.Closed(k)
        chain = M.Chain(C, 1j * C.w)
        for r in sorted((r for r in pred if r["solution"] == str(k)), key=lambda r: -int(r["m"])):
            nu = chain.nu(complex(float(r["lam_re"]), float(r["lam_im"])))
            if int(r["m"]) in (0, k - 1):
                out.append(row(f"solution {k}, m {r['m']}, |nu + m + 1/2|", abs(nu + (int(r["m"]) + 0.5) * (1.01 if m else 1)), 0,
                               1e-6, "no figure stated; the stored tone has 9 digits"))
    score = branch_rows(MODERULE, "solver/newmath/mode_rule_score.csv")
    for k, stated in ((6, 1.35), (10, 1.11), (20, 0.83), (50, 0.25)):
        miss = max(float(r["miss_rel"]) for r in score if r["solution"] == str(k) and r["against"] == "closed-form list")
        out.append(row(f"solution {k}, largest position miss, %", 100 * miss, stated, 0.005, "stated"))
    const = branch_rows(MODERULE, "solver/newmath/mode_rule_constant.csv")
    gap = [int(r["solution"]) + float(r["minus_re_nu"]) * -1 for r in const]
    for end, v in (("largest", max(gap)), ("smallest", min(gap))):
        out.append(row(f"k + Re nu(i omega), {end} over k 2..125", v, 1.155, 0.12, "stated between 1.04 and 1.27"))
    exact = branch_rows(MODERULE, "solver/newmath/mode_rule_exact.csv")
    for k, stated in ((6, 0.067), (10, 0.066), (20, 0.064)):
        miss = max(float(r["miss"]) for r in exact if r["solution"] == str(k))
        out.append(row(f"solution {k}, largest distance of the rule from the zeros of S", miss, stated, 0.0005, "stated"))
    return out


@check("G7")
def g7(m):
    from mpmath import mp
    r = next(x for x in rows("solver/inner_conv/data/ladder_law_states.csv") if x["solution"] == "1")
    w, th, J = float(r["omega"]), math.atanh(float(r["k"])), float(r["half_mean_F2"])
    E = (w * math.log(2 * th / w ** 2) + float(mp.im(mp.loggamma(mp.mpc(1, w))))) / math.pi * (1.01 if m else 1)
    out = [row("k 1: 2k - 1 - (J + E)", 1 - (J + E), 0.70, 0.005, "stated as the lower end")]
    const = branch_rows(MODERULE, "solver/newmath/mode_rule_constant.csv")
    diff = [2 * float(x["r"]) * (1.01 if m else 1) - 1 for x in const]          # r = k - Phi/2 pi
    out.append(row("k 2..125: largest 2k - 1 - (J + E)", max(diff), 1.86, 0.005, "stated as the upper end"))
    out.append(row("k 2..125: smallest, above the value at k 1 by at least", min(min(diff) - (1 - (J + E)), 0), 0, 0, "stated"))
    return out


@check("K1")
def k1(m):
    P = branch_mod("HEAD", "solver/newmath/locked_pairs.py")
    keep = P.square
    if m:
        P.square = lambda t, d, T, eps: keep(t, d, T, eps) * 1.01
    try:
        text, data = said(P.check), said(P.data)
    finally:
        P.square = keep
    worst = re.search(r"largest difference from the eigenvalues (\S+)", text).group(1)
    out = [row("random real blocks, lambda against m +- sqrt(Q)", worst, 0, 5.5e-14, "stated 5e-14")]
    planted = re.search(r"largest error ([\d.]+) % of the peak", text).group(1)
    out.append(row("planted lock at q 0.25, inside from outside, %", planted, 2.0, 0.05, "stated"))
    miss = re.findall(r"largest miss ([\d.]+) %", data)
    for i, (got, stated) in enumerate(zip(miss, (2.2, 4.3, 2.5)), 1):
        out.append(row(f"lock {i} of solution 1, l = 2: split from outside, % miss", got, stated, 0.05, "stated"))
    return out


@check("K2")
def k2(m):
    P = branch_mod("HEAD", "solver/newmath/locked_pairs.py")
    g, out = 0.05, []
    for q, stated in ((0.02, 2.3), (0.04, 4.6), (0.08, 9.5)):
        kappa, worst = q / 2 * (1.01 if m else 1), 0.0
        for f in (-1.5, -0.6, 0.0, 0.6, 1.5):
            w = 1 + f * q / 2                                   # w = sqrt(a - g^2), so delta = w - 1
            M = P.monodromy(w * w + g * g, q, g)
            Q = P.square(M.trace(), M[0, 0] * M[1, 1] - M[0, 1] * M[1, 0], math.pi, -1)
            worst = max(worst, abs(Q - (kappa ** 2 - (w - 1) ** 2)) / (q / 2) ** 2)
        out.append(row(f"pulsed oscillator, q {q}: Q against kappa^2 - delta^2, % of kappa^2", 100 * worst, stated, 0.05, "stated"))
    return out


SKIPPED.update({
    "U1": "not merged (wip/i1331-cutpick): the run it was compared with is in raw data",
    "S3": "no stored table of test-field rates; mode_shift_check.py works from the states",
    "X3": "no stored table beside it; the checks are named in LARGE_D.md",
    "X4": "no stored table beside it",
    "X5": "a one-pole model; its misses are not stored as a table",
    "X6": "an exact quadratic; no stored solves beside it",
})


# ---- run

def run(labels, mutated):
    got = {}
    for label in labels:
        t = time.time()
        try:
            with contextlib.redirect_stdout(io.StringIO()):
                got[label] = CHECKS[label](label in mutated)
        except Exception as e:
            got[label] = [["error", "", "", "", "", "", f"{type(e).__name__}: {e}"[:200], "NO"]]
        print_label(label, got[label], time.time() - t)
    return got


def print_label(label, out, seconds):
    bad = sum(r[-1] != "yes" for r in out)
    print(f"{'ok  ' if not bad else 'FAIL'} {label}: {len(out) - bad} of {len(out)} within the bar ({seconds:.1f} s)")
    for p, v, s, d, a, kind, bar, ok in out:
        print(f"       {p}: formula {v}, stored {s}, {kind} difference {d}, allowed {a} ({bar})"
              + ("" if ok == "yes" else "  <-- misses"))


def main():
    kw = dict((a[2:].split("=", 1) + ["1"])[:2] for a in ARGS if a.startswith("--"))
    unknown = [a for a in ARGS if not a.startswith("--")] + [k for k in kw if k not in ("only", "mutate", "mutations", "out")]
    if unknown:
        sys.exit(f"unknown arguments {unknown}")
    labels = kw["only"].split(",") if "only" in kw else list(CHECKS)
    missing = [x for x in labels + ([kw["mutate"]] if "mutate" in kw else []) if x not in CHECKS]
    if missing:
        sys.exit(f"no check for {missing}; {[(x, SKIPPED.get(x, 'unknown label')) for x in missing]}")
    if "mutations" in kw:
        passed = []
        for label in labels:
            got = run([label], {label})[label]
            if all(r[-1] == "yes" for r in got) or any(r[0] == "error" for r in got):
                passed.append(label)
        print(f"{len(labels)} mutations, {len(passed)} not caught{': ' + ', '.join(passed) if passed else ''}")
        return 1 if passed else 0
    mutated = {kw["mutate"]} if "mutate" in kw else set()
    if mutated and "only" not in kw:
        labels = [kw["mutate"]]
    t = time.time()
    got = run(labels, mutated)
    bad = [x for x, out in got.items() if any(r[-1] != "yes" for r in out)]
    n = sum(len(v) for v in got.values())
    print(f"{len(got)} labels, {n} comparisons, {len(bad)} labels miss{': ' + ', '.join(bad) if bad else ''}"
          f" ({time.time() - t:.0f} s)")
    if "only" not in kw and not mutated:
        for label, why in SKIPPED.items():
            print(f"skipped {label}: {why}")
        with open(kw.get("out", OUT), "w", newline="") as fh:
            w = csv.writer(fh, lineterminator="\n")
            w.writerow(HEAD)
            w.writerows([x] + r for x, out in got.items() for r in out)
            w.writerows([x, "skipped", "", "", "", "", "", why, ""] for x, why in SKIPPED.items())
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
