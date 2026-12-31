#!/usr/bin/env python3
"""Evaluates the labeled formulas of notes/FORMULAS.md against stored values.

    python3 solver/newmath/formulas.py                  every label; writes solver/newmath/formulas.csv
    python3 solver/newmath/formulas.py --only=P1,C1     some labels; writes no file
    python3 solver/newmath/formulas.py --mutate=P1      moves one coefficient of P1 by 1 %; P1 must fail (exit 1)
    python3 solver/newmath/formulas.py --mutations      every label's mutation; exits 1 if a mutated label still passes
    --out=FILE   another file than formulas.csv

A stated figure is met when the difference is at most the figure plus half a unit of its last printed digit. Where the
page states no figure, the bar column says what the bar is. Exit 1 if any row misses its bar. A formula's own script is
imported; nothing is fitted here.
"""
import contextlib
import csv
import importlib
import io
import json
import math
import os
import subprocess
import sys
import time
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
for d in ("solver", "solver/newmath", "solver/inner_conv", "solver/proof", "solver/cauchy", "hp"):
    sys.path.insert(0, os.path.join(ROOT, d))
ARGS = sys.argv[1:]
OUT = os.path.join(HERE, "formulas.csv")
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
