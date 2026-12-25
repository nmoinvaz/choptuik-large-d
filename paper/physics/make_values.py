#!/usr/bin/env python3
"""values.tex: the tables and the numbers of main.tex that change when a solution is solved again, from hp/data (solutions_all_D.csv, gamma_all.csv, rows marked best).
A value is cut to the decimals its error allows (half a unit of the last digit at least), at most 12.   python3 make_values.py [--check]"""
import csv
import math
import sys
from decimal import Decimal as D
from fractions import Fraction as Fr
from pathlib import Path

HERE = Path(__file__).resolve().parent; ROOT = HERE.parents[1]
rows = lambda f: list(csv.DictReader(open(ROOT / f, newline="", encoding="utf-8")))
best = [r for r in rows("hp/data/solutions_all_D.csv") if r["best"] == "1"]; sol = {}
for r in best: sol.setdefault(r["solution"], {})[r["D"]] = r
for s in sol.values():
    assert len({float(d) for d in s}) == len(s), "two best rows at one D"


def cut(value, err, top=12):
    k = min(top, math.floor(-math.log10(2 * err) + 1e-12)); return str(D(value).quantize(D(1).scaleb(-k)))


# errors of rows whose error column is empty: the change to the next grid or cut, with its source
OWN = {("1", "3.00000558527"): 3.5e-8, ("1", "3.001"): 1e-15, ("1", "3.003"): 1e-9, ("1", "3.01"): 1e-9, ("3", "74"): 1e-9, ("4", "74"): 4e-7, ("6", "74"): 1.2e-4, ("2", "inf"): 5.3e-16, ("1", "inf"): 8.7e-19,
       ("3", "inf"): 1.3e-7, ("4", "inf"): 8.7e-6, ("5", "inf"): 1.9e-6, ("6", "inf"): 1e-4, ("7", "inf"): 1e-4}
# 3.00000558527: 128 against 192 points (RT_LOW_END.md). 3.001: 128 against 192 points (rt_values.csv). 3.01: the tilted solver's rows, 3.5e-10 at most. Solutions 3 to 7: ECHO_LADDER.md 3, 6 and solutions_newest.csv


def val(s, d, top=12):
    r = sol[s][d]; e = r["error"]
    try: e = abs(float(e))
    except ValueError: e = 0
    return cut(r["Delta"], max(e, OWN.get((s, d), 0)) or 1 / 0, top)


gam = {}
for r in rows("hp/data/gamma_all.csv"):
    if r["kind"] != "f64": gam.setdefault(Fr(r["D"]), []).append(r["gamma"])
GDIG = {"3.003": 8, "3.1": 9, "100": 9, "3.01": 6, "3.5": 7, "4": 7, "5": 9, "6": 9, "8": 9, "10": 10}


rt = max((r for r in rows("solver/rt/data/rt_modes.csv") if r["solution"] == "1" and r["kind"] == "physical" and r["D"].startswith("3.0030000")), key=lambda r: int(r["M"])); gam[Fr("3.003")] = [rt["gamma"]]
gam[Fr("3.1")] = [r["reference"] for r in rows("hp/data/gamma_cut_refit.csv") if r["item"] == "gamma(3.1)" and r["part"] == "score"]
assert "| known | 100 | 0.9340982832 | 2.0278459364 |" in (ROOT / "notes/MODE_COUNT.md").read_text(encoding="utf-8"); gam[Fr(100)] = [str(1 / D("2.0278459364"))]


def gval(d, dig=12):
    g = gam[Fr(d)]; k = GDIG.get(d, dig); return str(D(g[-1]).quantize(D(1).scaleb(-k)))


out = ["% written by make_values.py; do not edit"]; mac = lambda n, v: out.append(f"\\newcommand{{\\{n}}}{{{v}}}")
WORDS = "zero one two three four five six seven eight nine ten eleven twelve".split(); N = max(int(s) for s in sol); mac("Nsol", WORDS[N]); mac("Nmore", WORDS[N - 1])
fin = {s: sorted((float(d), d) for d in v if d != "inf") for s, v in sol.items()}
mac("Npoints", f"{len(fin['1'])}")
short = lambda d: (f"{float(d):.10f}".rstrip("0") if float(d) < 3.001 else f"{float(d):.3f}" if float(d) < 3.01 else f"{float(d):.2f}".rstrip("0")).rstrip(".")
big = lambda d: "10^5" if d == "100000" else short(d)
# Table I
TD = ["3.00000558527", "3.001", "3.003", "3.01", "3.1", "3.5", "4", "5", "6", "10", "100", "1000", "10000", "100000"]
lines = []
for d in TD:
    g = gval(d) if Fr(d) in gam and Fr(d) != Fr("3.00000558527") else "--"
    lines.append(f"${big(d) if d != '10000' else '10^4'}$ & ${val('1', d)}$ & " + (f"${g}$" if g != "--" else "--") + r" \\")
lines.append(r"$\infty$ & $1.643893745125$ & $1/2$ \\"); mac("tabvalues", "%\n" + "\n".join(lines))
# Table II
def interp(s, d0, k=8):
    """the polynomial in 1/(D - 2) through the k solved points nearest to d0"""
    p = sorted(fin[s], key=lambda t: abs(1 / (t[0] - 2) - 1 / (d0 - 2)))[:k]; x = [Fr(1) / (Fr(d) - 2) for _, d in p]; y = [Fr(sol[s][d]["Delta"]) for _, d in p]; x0 = Fr(1) / (Fr(d0) - 2); t = Fr(0)
    for i in range(len(p)):
        w = y[i]
        for j in range(len(p)):
            if j != i: w *= (x0 - x[j]) / (x[i] - x[j])
        t += w
    return float(t)


a, b = interp("2", 74), interp("2", 74, 7); assert abs(a - b) < 2e-7, (a, b)
MODES = {"1": "1", "2": "3", "3": "5"}; lines = []
for s in map(str, range(1, N + 1)):
    lo, hi = fin[s][0][1], fin[s][-1][1]; span = f"${short(lo)}$ to ${big(hi)}$" if lo != hi else f"${short(lo)}$ only"
    at74 = f"{a:.6f}" if "74" not in sol[s] else val(s, "74", 6); star = r"\footnotemark[1]" if "74" not in sol[s] else ""
    lines.append(f"{s} & {span} & ${at74}${star} & " + (f"${val(s, 'inf', 9)}$" if "inf" in sol[s] else "--") + f" & {MODES.get(s, '--')}" + r" \\")
mac("tabsolutions", "%\n" + "\n".join(lines))
import json
c = json.load(open(ROOT / "solver/data/formula_coefficients.json")); r8 = lambda v: str(D(v).quantize(D(1).scaleb(D(v).adjusted() - 7)))
mac("tabformula", "%\n" + "\n".join(f"{k} & ${r8(c['a'][k])}$ & " + ("$1/2$" if k == 0 else f"${r8(c['e'][k])}$" if k < 8 else "") + r" \\" for k in range(9)))
for name, v in zip(("bone", "btwo", "fone", "ftwo"), c["b"] + c["f"]): mac(name, r8(v))
text = "\n".join(out) + "\n"
if "--check" in sys.argv:
    ok = (HERE / "values.tex").read_text(encoding="utf-8") == text; print("values.tex is", "up to date" if ok else "OUT OF DATE"); sys.exit(not ok)
(HERE / "values.tex").write_text(text, encoding="utf-8"); print(text)
