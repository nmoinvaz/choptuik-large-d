#!/usr/bin/env python3
"""values.tex: every number and table of main.tex that comes from a file of the repository.

    python3 make_values.py [--check]     write values.tex, or exit 1 when it is not what the files give"""
import csv
import math
import re
import sys
from decimal import Decimal as D
from pathlib import Path

HERE = Path(__file__).resolve().parent; ROOT = HERE.parents[1]
rows = lambda f: list(csv.DictReader(x for x in open(ROOT / f, newline="", encoding="utf-8") if x[0] != "#"))
out = ["% written by make_values.py; do not edit"]; mac = lambda n, v: out.append(f"\\newcommand{{\\{n}}}{{{v}}}")
def sci(v, p=1):
    e = math.floor(math.log10(v)); m = round(v / 10 ** e, p - 1)
    if m >= 10: m, e = m / 10, e + 1
    return f"{m:.{p - 1}f}\\times10^{{{e}}}"
cut = lambda x, k: str(D(x).quantize(D(1).scaleb(-k)))
short = lambda d: (f"{float(d):.7f}" if float(d) < 3.00005 else f"{float(d):.5f}").rstrip("0").rstrip(".")

every = [r for r in rows("hp/data/solutions_all_D.csv") if r["grade"] == "solved" and r["D"] != "inf" and r["method"] != "fit"]; sol = {}
for r in every:
    if r["best"] == "1": sol.setdefault(int(r["solution"]), []).append((float(r["D"]), r))
for v in sol.values(): v.sort(key=lambda t: t[0])
one = [t for t in sol[1] if t[0] <= 4]; mac("Nbelow", sum(t[0] < 4 for t in one)); mac("Nother", sum(t[0] < 4 and t[1]["method"] != "RT" for t in one)); mac("NbyRT", sum(t[0] < 4 and t[1]["method"] == "RT" for t in one)); mac("LowestOther", short(min(t[0] for t in one if t[1]["method"] != "RT")))
assert all(t[1]["method"] == "RT" for k in (2, 3) for t in sol[k] if t[0] < 4), "a solve of solution 2 or 3 below D = 4 by another method"; mac("Nnew", sum(t[0] < 3.02 for t in one)); mac("Lowest", short(one[0][0])); mac("DeltaLowest", cut(one[0][1]["Delta"], 4))
top = {}
for k in (2, 3):  # the polynomial through the five solved points nearest to the highest one
    h = max(sol[k], key=lambda t: float(t[1]["Delta"]))[0]; near = [(d, float(r["Delta"])) for d, r in sorted(sol[k], key=lambda t: abs(t[0] - h))[:5]]; f = lambda x: sum(v * math.prod((x - b) / (a - b) for j, (b, _) in enumerate(near) if j != i) for i, (a, v) in enumerate(near)); x = max((h + 1e-5 * i for i in range(-3000, 3001)), key=f); top[k] = (f(x), x)
for name, k in (("Two", 2), ("Three", 3)): mac("Peak" + name, f"{top[k][0]:.3f}"); mac("PeakD" + name, f"{top[k][1]:.2f}"); mac("Low" + name, short(sol[k][0][0])); mac("DeltaLow" + name, cut(sol[k][0][1]["Delta"], 3))
low = min(one, key=lambda t: float(t[1]["Delta"]))
def lagrange(pts, x):
    return sum(v * math.prod((x - b) / (a - b) for j, (b, _) in enumerate(pts) if j != i) for i, (a, v) in enumerate(pts))
found = []
for k in (6, 7, 8, 9):  # polynomials through the k nearest points in sqrt(D - 3)
    pts = [(math.sqrt(d - 3), float(r["Delta"])) for d, r in sorted(one, key=lambda t: abs(math.sqrt(t[0] - 3) - math.sqrt(low[0] - 3)))[:k]]; e = min((math.sqrt(low[0] - 3) + 1e-6 * i for i in range(-3000, 3001)), key=lambda e: lagrange(pts, e)); found.append((3 + e * e, lagrange(pts, e)))
xm = found[-1][0]; assert max(a for a, _ in found) - min(a for a, _ in found) < 4e-6, found; mac("MinD", f"{xm:.5f}"); mac("MinDelta", f"{found[-1][1]:.3f}")

g = {}
for r in rows("hp/data/gamma_all.csv"): g[round(float(r["D"]), 9)] = (r["gamma"], 0)
g[3.1] = (next(r["reference"] for r in rows("hp/data/gamma_cut_refit.csv") if r["item"] == "gamma(3.1)" and r["part"] == "score"), 0)
for r in sorted((r for r in rows("solver/rt/data/rt_modes.csv") if r["solution"] == "1" and r["kind"] == "physical" and abs(float(r["lambda_im"])) < 1e-9 and float(r["lambda"]) > 0), key=lambda r: int(r["M"])):
    g[round(float(r["D"]), 9)] = (r["gamma"], int(r["M"]))
lowg = min((float(v[0]), d) for d, v in g.items()); c = sorted((d, float(v[0])) for d, v in g.items() if d < 3.00002); i = min(range(len(c)), key=lambda i: c[i][1]); mac("GammaMin", f"{lowg[0]:.4f}"); mac("GammaMinD", f"{lowg[1]:.6f}"); mac("GammaLast", f"{c[0][1]:.4f}"); mac("GammaLowest", f"{c[0][0]:.7f}"); mac("Ngamma", sum(d < 4 for d in g))
w = [(math.log(d - 3), v) for d, v in c if d < 3.0000147]; sl = [(b[1] - a[1]) / (b[0] - a[0]) for a, b in zip(w, w[1:])]; assert all(x < y for x, y in zip(sl, sl[1:])) and sl[0] < 0 < sl[1], sl; mac("Nslope", {5: "five", 6: "six", 7: "seven"}[len(w)])
T = [3.00000558527, 3.00000974848, 3.00009355253, 3.00125, 3.003, 3.01, 3.02, 3.05, 3.1, 3.15, 3.3, 3.5, 4.0]
DIG = {3.003: 6, 3.05: 6, 3.02: 6, 4.0: 6, 3.5: 6, 3.3: 6}
lines = []
for d in T:
    r = min(one, key=lambda t: abs(t[0] - d)); assert abs(r[0] - d) < 1e-9, d
    gd = min(g, key=lambda t: abs(t - d)); lines.append(f"${r[1]['D'].rstrip('0').rstrip('.') if d < 3.0005 else short(d)}$ & ${cut(r[1]['Delta'], 8)}$ & " + (f"${cut(g[gd][0], 5)}$" if abs(gd - d) < 2e-9 * max(1, 1) or abs(gd - d) < 1e-7 and d < 3.0001 else "--") + r" \\")
mac("tabvalues", "%\n" + "\n".join(lines))

# two programs
two = {}
for r in every:
    if r["solution"] == "1" and float(r["D"]) < 4: two.setdefault(float(r["D"]), {})[r["method"]] = float(r["Delta"])
pair = [(abs(v["RT"] / v[m] - 1), d) for d, v in two.items() if "RT" in v for m in v if m != "RT"]; mac("Ntwo", len(pair)); mac("WorstTwo", sci(max(pair)[0], 2)); mac("NtwoTilted", sum(d < 3.0432 for _, d in pair)); mac("LowTwoPrograms", f"{min(d for _, d in pair):.4f}")
mine = {round(float(r["D"]), 9): float(r["Delta"]) for r in every if r["solution"] == "1" and r["best"] == "1"}; rate = {round(float(r["D"]), 9): float(r["gamma"]) for r in rows("hp/data/gamma_all.csv")} | {round(d, 9): float(v[0]) for d, v in g.items() if d != 3.1}
gon = rows("hp/data/published_goncalves_d5.csv"); a = [abs(mine[round(float(r["D"]), 9)] - float(r["Delta"])) for r in gon if float(r["D"]) < 4 and round(float(r["D"]), 9) in mine]; b = [abs(rate[round(float(r["D"]), 9)] - float(r["gamma"])) for r in gon if float(r["D"]) < 4 and round(float(r["D"]), 9) in rate]; assert len(gon) == 28
W4 = {3: "three", 4: "four"}; assert len(a) == sum(float(r["D"]) < 4 for r in gon); mac("NgonD", W4[len(a)]); mac("NgonG", W4[len(b)]); mac("WorstGonD", sci(max(a))); mac("WorstGonG", sci(max(b), 2))
prof = rows("solver/rt/data/rt_d3_profile.csv"); mac("NWcone", len({r["eps"] for r in prof})); prof.sort(key=lambda r: -float(r["eps"])); mac("WconeFirst", f"{float(prof[0]['W1_max']):.2f}"); mac("WconeLast", f"{float(prof[-1]['W1_max']):.2f}"); h = max(prof, key=lambda r: float(r["W1_min"])); mac("WconeLowTop", f"{float(h['W1_min']):.2f}"); mac("WconeLowTopAt", sci(float(h["eps"]) ** 2, 2)); mac("WconeLowLast", f"{float(prof[-1]['W1_min']):.2f}"); W_ = [float(r["W1_max"]) for r in prof]; assert all(a <= b for a, b in zip(W_, W_[1:])), W_
grid = {}
for r in rows("solver/rt/data/rt_values.csv"):
    if float(r["D"]) < 4: grid.setdefault((r["solution"], float(r["D"])), set()).add(r["M"])
twice = {k: sorted(d for (s, d), m in grid.items() if s == k and len(m) > 1) for k in "23"}; assert 3.0004 < twice["2"][0] < 3.00045; mac("TwoGridTwo", len(twice["2"])); mac("TwoGridThree", len(twice["3"]))
low4 = [r for r in rows("hp/data/solutions_all_D.csv") if float(r["D"]) < 4 and r["method"] not in ("fit", "flow")]; assert all(r["seconds"] for r in low4) and {r["method"] for r in low4} == {"RT", "Choptuik", "Choptuik tilted"}
hc = sum(float(r["seconds"]) for r in low4 if r["method"] != "RT") / 3600; hr = sum(float(r["seconds"]) for r in rows("solver/rt/data/rt_values.csv") if float(r["D"]) < 4) / 3600  # every grid
assert round(hc) + round(hr) == round(hc + hr); mac("HoursAll", round(hc + hr)); mac("HoursChoptuik", round(hc)); mac("HoursRT", round(hr)); secs = {}
for r in low4:
    if r["solution"] == "1" and r["grade"] == "solved": q = secs.setdefault(round(float(r["D"]), 8), {}); k = r["method"] == "RT"; q[k] = min(q.get(k, 1e99), float(r["seconds"]))
both = [q for q in secs.values() if len(q) == 2]; assert len(both) == len(pair), (len(both), len(pair)); mac("TimeSaved", round(100 * (1 - sum(q[True] for q in both) / sum(q[False] for q in both))))
# published
def with_error(value, err):
    """2.083 and 0.024 as 2.083(24)"""
    k = len(value.split(".")[1]); return f"{value}({round(float(err) * 10 ** k)})"
B_ = {(q["D"], q["quantity"]): q for q in rows("hp/data/published_lowD_table.csv") if q["source"].startswith("Bland")}; E_ = {q["D"]: q for q in rows("hp/data/published_lowD_table.csv") if q["source"].startswith("EEGJ") and q["quantity"] == "gamma" and "GammaList" in q["locator"]}
P_ = {float(q["D"]): q for q in rows("hp/data/gamma_published_compare.csv") if q["quantity"] == "gamma" and "Bland" in q["published_ref"] and "2005" in q["published_ref"] and q["published_lo"]}
here = lambda d: (cut(next(q["Delta"] for t, q in one if abs(t - d) < 1e-9), 4), cut(next(x[0] for t, x in g.items() if abs(t - d) < 1e-9), 4))
tab = [f"{d} & \\cite{{Bland2007}} & ${with_error(B_[d, 'Delta']['value'], B_[d, 'Delta']['err'])}$ & ${here(float(d))[0]}$ & ${with_error(B_[d, 'gamma']['value'], B_[d, 'gamma']['err'])}$ & ${here(float(d))[1]}$ \\\\" for d in ("3.02", "3.05", "3.1")]
tab.append(f"3.1 & \\cite{{EckerEtAl2026}} & ${cut(next(q['Delta'] for q in rows('hp/data/published_table3_eegj.csv') if float(q['D']) == 3.1), 4)}$ & ${here(3.1)[0]}$ & ${cut(E_['3.1']['value'], 4)}$ & ${here(3.1)[1]}$ \\\\")
tab.append(f"3.5 & \\cite{{BlandEtAl2005}} & -- & ${here(3.5)[0]}$ & ${with_error(P_[3.5]['published_lo'], P_[3.5]['published_unc'].strip('+-±'))}$ & ${here(3.5)[1]}$ \\\\"); mac("tabpublished", "%\n" + "\n".join(tab))
ours = [(d, float(r["Delta"])) for d, r in one]
E = [(float(r["D"]), float(r["Delta"])) for r in rows("hp/data/published_table3_eegj.csv")]; mac("Neegj", sum(d < 4 for d, _ in E)); mac("EEGJlow", next(r["D"] for r in rows("hp/data/published_lowD_table.csv") if "EEGJ" in r["source"] and r["quantity"] == "Delta"))
law = lambda d: 3.88 * (d - 3) ** 0.15; mac("LawAtLowest", f"{law(one[0][0]):.2f}"); mac("LawAtTurn", f"{law(xm):.2f}")
# the lowest points
R = sorted((float(r["eps"]) ** 2, float(r["Delta"]), int(r["M"])) for r in rows("solver/rt/rt_low_end.csv"))
L = [t for t in R if t[2] == 192 and t[0] < 7.3e-6]; mac("RiseFrom", f"{L[-1][1]:.2f}"); mac("RiseTo", f"{L[0][1]:.2f}"); mac("RiseFall", f"{100 * (1 - L[0][0] / L[-1][0]):.0f}")
# the modes of solutions 2 and 3
M2 = sorted({round(float(r["lambda"]), 3) for r in rows("solver/rt/data/rt_modes.csv") if r["solution"] == "2" and r["kind"] == "physical" and r["D"].startswith("4.13")}); assert len(M2) == 3, M2
M3 = sorted({round(float(r["lambda"]), 3) for r in rows("solver/rt/data/rt_modes.csv") if r["solution"] == "3" and r["kind"] == "physical" and float(r["D"]) == 4}); assert len(M3) == 5, M3
listed = lambda V: "$" + "$, $".join(f"{x:.3f}" for x in V[:-1]) + f"$ and ${V[-1]:.3f}$"; mac("RatesTwo", listed(M2)); mac("RatesThree", listed(M3))
main = (HERE / "main.tex").read_text(encoding="utf-8"); out = [o for o in out if not (g := re.match(r"\\newcommand\{(\\\w+)\}", o)) or re.search(re.escape(g[1]) + r"(?![A-Za-z])", main)]  # only what the text uses
text = "\n".join(out) + "\n"; f = HERE / "values.tex"
if "--check" in sys.argv: sys.exit(print("values.tex is current") if (sys.stdin.read() if "-" in sys.argv else f.read_text(encoding="utf-8")) == text else "values.tex is not what the files give")
f.write_text(text, encoding="utf-8"); print(text)
