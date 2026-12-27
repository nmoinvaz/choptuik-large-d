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
WORDS = "zero one two three four five six seven eight nine ten eleven twelve".split(); N = max(int(s) for s in sol); mac("Nsol", WORDS[N])
fin = {s: sorted((float(d), d) for d in v if d != "inf") for s, v in sol.items()}  # finite D only: a solve at D = infinity is no solve at finite D
fitted = sum(r["method"] == "fit" for r in sol["1"].values()); mac("Npoints", f"{len(fin['1']) - fitted}"); mac("Nfit", f"{fitted}")
firm = [s for s in sol if s != "1" and any(sol[s][k]["grade"] == "solved" for _, k in fin[s])]; mac("Nfirm", WORDS[len(firm)])
assert all(sol[s]["inf"]["grade"] == "solved" for s in sol), "a solution without a solve at D = infinity"; mac("Ninf", WORDS[len(sol) - 1])
short = lambda d: (f"{float(d):.10f}".rstrip("0") if float(d) < 3.001 else f"{float(d):.4f}".rstrip("0") if float(d) < 3.1 else f"{float(d):.2f}".rstrip("0")).rstrip(".")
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
def near(s, x, step, k=6):
    """the period at x, from the polynomial in 1/(D - 2) through k of the nearest rows, every step-th"""
    p = sorted(((1 / (d - 2), float(sol[s][t]["Delta"])) for d, t in fin[s]), key=lambda q: abs(q[0] - 1 / (x - 2)))[::step][:k]; u = 1 / (x - 2)
    return sum(y * math.prod((u - v) / (w - v) for v, _ in p if v != w) for w, y in p)


lo, hi = 40.0, 50.0; gap = lambda x: near("2", x, 1) - near("1", x, 10); assert gap(lo) > 0 > gap(hi)
while hi - lo > 1e-6: m = (lo + hi) / 2; lo, hi = (m, hi) if gap(m) > 0 else (lo, m)
mac("Dcross", f"{lo:.2f}")
t = [(d, float(sol["2"][k]["Delta"])) for d, k in fin["2"]]; i = max(range(len(t)), key=lambda i: t[i][1]); (a0, b0), (a1, b1), (a2, b2) = t[i - 1:i + 2]
q = ((b2 - b1) / (a2 - a1) - (b1 - b0) / (a1 - a0)) / (a2 - a0); top2 = (a0 + a1) / 2 - (b1 - b0) / (a1 - a0) / (2 * q); mac("Dpeak", f"{top2:.2f}"); mac("Deltapeak", f"{b1 - q * (top2 - a1) ** 2:.2f}")
mac("Dtwolow", f"{t[0][0]:.5f}"); mac("Deltatwolow", f"{t[0][1]:.3f}")
COUNTED = [str(s) for s in range(1, 11)]                 # 1 to 5 from modes_by_solution.csv, 6 to 10 from mode_field.csv; 8 to 10 from the linear equation only
def growing():
    """solution -> growing modes at D = infinity, from its finest run, without the two at 0 and 1 that only change the coordinates"""
    run = {}
    for r in rows("solver/inner_conv/data/modes_by_solution.csv"):
        if r["role"] == "above" and r["solution"] in COUNTED[:5]: run.setdefault(r["solution"], {}).setdefault((int(r["J"]), int(r["M"]), r["precision"] == "dd"), []).append((float(r["re"]), float(r["im"])))
    for r in rows("solver/inner_conv/data/mode_field.csv"):
        if r["role"] == "spherical" and r["solution"] in COUNTED[5:]: run.setdefault(r["solution"], {}).setdefault((int(r["J"]), int(r["M"]), False), []).append((float(r["rate_re"]), float(r["rate_im"])))
    count = {}
    for s, v in run.items():
        z = v[max(v)]; assert all(sum(abs(a - g) + abs(b) < (1e-6 if s in COUNTED[:5] else 1e-5) for a, b in z) == 1 for g in (0, 1)), (s, z); count[s] = str(len(z) - 2)
    assert sorted(count, key=int) == COUNTED, sorted(count); return count


MODES = growing(); lines = []
sys.path.insert(0, str(ROOT / "hp")); import delta_nodes  # noqa: E702,E402
NODES = delta_nodes.rows()
CURVE = {}                                                # solutions with one polynomial through solves up to D = infinity: its lowest dimension
for r in rows("hp/data/all_D_nodes.csv"):
    if r["kind"] == "node" and r["D"] != "inf": CURVE[r["solution"]] = min(CURVE.get(r["solution"], 1e9), float(r["D"]))
LOWS = sorted(CURVE.items(), key=lambda t: int(t[0])); assert sorted(map(int, CURVE)) == list(range(2, 2 + len(CURVE))); mac("curves", f"2 to {1 + len(CURVE)}"); mac("curvelows", ", ".join(f"${'' if k else 'D='}{v:g}$" for k, (_, v) in enumerate(LOWS[:-1])) + f" and ${LOWS[-1][1]:g}$")
grade = lambda s, d: "" if sol[s][d]["grade"] == "solved" else r"\footnotemark[2]"
listed = lambda v: v[0] if len(v) == 1 else ", ".join(v[:-1]) + " and " + v[-1]
allsol = [str(s) for s in range(1, N + 1)]; plain = [s for s in allsol if fin[s] and s != "1" and s not in firm]; one = [s for s in allsol if len(fin[s]) == 1]; none = [s for s in allsol if not fin[s]]
assert not none and not plain and not one and firm == allsol[1:], "the classes of solutions at finite D have changed: change the text, Table II and the caption of Figure 2"
span = lambda v: f"{v[0]} to {v[-1]}" if len(v) > 2 else listed(v)
mac("firmsols", span(firm))
number = lambda v: v.replace(".", "", 1).replace("-", "", 1).isdigit()
both = [abs(float(r["Gundlach"]) - float(r["other"])) for r in rows("hp/data/solutions_by_method.csv") if r["solution"] == "7" and number(r["Gundlach"]) and number(r["other"])]
e = math.floor(math.log10(max(both))); mac("sevendiff", f"{math.ceil(max(both) / 10 ** e)}\\times10^{{{e}}}"); mac("sevencount", WORDS[len(both)])
mac("uncounted", "first second third fourth fifth sixth seventh eighth ninth tenth eleventh".split()[len(MODES)])
for s in allsol:
    row = ["--", "--"]
    if fin[s]:
        lo, hi = fin[s][0][1], fin[s][-1][1]; row[0] = f"${short(lo)}${grade(s, lo)} to " + (r"$\infty$" if s in CURVE else f"${big(hi)}${grade(s, hi)}") if lo != hi else f"${short(lo)}${grade(s, lo)} only"
        row[1] = f"${a if s == '2' else delta_nodes.period(NODES[s]['node'], '74'):.6f}$" + r"\footnotemark[1]" if "74" not in sol[s] else f"${val(s, '74', 6)}${grade(s, '74')}"
    lines.append(f"{s} & ${val(s, 'inf', 9)}$ & {row[0]} & {row[1]} & {MODES.get(s, '--')}" + (r"\footnotemark[3]" if s in COUNTED[7:] else "") + r" \\")
mac("tabsolutions", "%\n" + "\n".join(lines))
import json
c = json.load(open(ROOT / "solver/data/formula_coefficients.json")); r8 = lambda v: str(D(v).quantize(D(1).scaleb(D(v).adjusted() - 7)))
mac("tabformula", "%\n" + "\n".join(f"{k} & ${r8(c['a'][k])}$ & " + ("$1/2$" if k == 0 else f"${r8(c['e'][k])}$" if k < 8 else "") + r" \\" for k in range(9)))
for name, v in zip(("bone", "btwo", "fone", "ftwo"), c["b"] + c["f"]): mac(name, r8(v))
text = "\n".join(out) + "\n"
if "--check" in sys.argv:
    ok = (HERE / "values.tex").read_text(encoding="utf-8") == text; print("values.tex is", "up to date" if ok else "OUT OF DATE"); sys.exit(not ok)
(HERE / "values.tex").write_text(text, encoding="utf-8"); print(text)
