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
best = [r for r in rows("hp/data/solutions_all_D.csv") if r["best"] == "1" and r["grade"] != "not resolved" and (r["solution"], r["D"]) != ("2", "6.5")]; sol = {}
for r in best: sol.setdefault(r["solution"], {})[r["D"]] = r
for s in sol.values():
    assert len({float(d) for d in s}) == len(s), "two best rows at one D"


def cut(value, err, top=12):
    k = min(top, math.floor(-math.log10(2 * err) + 1e-12)); return str(D(value).quantize(D(1).scaleb(-k)))


# errors of rows whose error column is empty: the change to the next grid or cut, and the start of the row's source, so that a new row needs its own
RT, WIN = "solver/rt/data/rt_values.csv", "raw I1326-win2-ladder/states/"
OWN = {("1", "3.00000558527"): (3.5e-8, RT), ("1", "3.001"): (1e-15, RT), ("1", "3.003"): (1e-9, RT), ("1", "3.01"): (1e-9, RT), ("3", "74"): (1e-9, WIN + "s3r"), ("4", "74"): (4e-7, WIN + "s4k9"), ("6", "74"): (1.2e-4, "own-tail solves"),
       ("2", "inf"): (5.3e-16, "nk_point.py"), ("1", "inf"): (8.7e-19, "proof/A_all.md")}
# 3.00000558527: 128 against 192 points (RT_LOW_END.md). 3.001: 128 against 192 points (rt_values.csv). 3.01: the tilted solver's rows, 3.5e-10 at most. Solutions 3 to 7: ECHO_LADDER.md 3, 6 and solutions_newest.csv


def val(s, d, top=12):
    r = sol[s][d]; e = r["error"]
    try: e = abs(float(e))
    except ValueError: e = 0
    if not e:
        e, source = OWN.get((s, d), (0, ""))
        if not e or not r["source"].startswith(source): sys.exit(f"solution {s} at D {d} has a new row without an error ({r['source']}): put its error into OWN")
    return cut(r["Delta"], e, top)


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
fin = {s: sorted((float(d), d) for d in v if d != "inf") for s, v in sol.items()}  # finite D only: a solve at D = infinity is no solve at finite D
fitted = sum(r["method"] == "fit" for r in sol["1"].values()); mac("Npoints", f"{len(fin['1']) - fitted}"); mac("Nfit", f"{fitted}")
short = lambda d: (f"{float(d):.10f}".rstrip("0") if float(d) < 3.001 else f"{float(d):.4f}".rstrip("0") if float(d) < 3.1 else f"{float(d):.2f}".rstrip("0")).rstrip(".")
big = lambda d: "10^5" if d == "100000" else short(d)
# Table I
TD = ["3.00000558527", "3.001", "3.003", "3.01", "3.1", "3.5", "4", "5", "6", "10", "100", "1000", "10000", "100000"]
lines = []
for d in TD:
    g = gval(d) if Fr(d) in gam and Fr(d) != Fr("3.00000558527") else "--"
    lines.append(f"${big(d) if d != '10000' else '10^4'}$ & ${val('1', d)}$ & " + (f"${g}$" if g != "--" else "--") + r" \\")
lines.append(r"$\infty$ & $1.643893745125$ & $1/2$ \\"); mac("tabvalues", "%\n" + "\n".join(lines))
import json
c = json.load(open(ROOT / "solver/data/formula_coefficients.json")); r8 = lambda v: str(D(v).quantize(D(1).scaleb(D(v).adjusted() - 7)))
mac("tabformula", "%\n" + "\n".join(f"{k} & ${r8(c['a'][k])}$ & " + ("$1/2$" if k == 0 else f"${r8(c['e'][k])}$" if k < 8 else "") + r" \\" for k in range(9)))
for name, v in zip(("bone", "btwo", "fone", "ftwo"), c["b"] + c["f"]): mac(name, r8(v))
text = "\n".join(out) + "\n"
if "--check" in sys.argv:
    ok = (HERE / "values.tex").read_text(encoding="utf-8") == text; print("values.tex is", "up to date" if ok else "OUT OF DATE"); sys.exit(not ok)
(HERE / "values.tex").write_text(text, encoding="utf-8"); print(text)
