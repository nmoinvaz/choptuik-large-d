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
WORDS = "zero one two three four five six seven eight nine ten eleven twelve".split()
sci = lambda v, p=1: "%s\\times10^{%d}" % (f"{v / 10 ** math.floor(math.log10(v)):.{p - 1}f}", math.floor(math.log10(v))) if round(v / 10 ** math.floor(math.log10(v)), p - 1) < 10 else "1\\times10^{%d}" % (math.floor(math.log10(v)) + 1)
cut = lambda x, k: str(D(x).quantize(D(1).scaleb(-k)))
short = lambda d: (f"{float(d):.7f}" if float(d) < 3.0001 else f"{float(d):.4f}").rstrip("0").rstrip(".")

# D = infinity
inf = {int(r["solution"]): (r["Delta"], float(r["omega"]), float(r["A"]), int(r["decimals_that_stand"])) for r in rows("solver/inner_conv/data/ladder_law_solutions.csv")}
for r in rows("solver/inner_conv/data/ladder_inf_high.csv"): inf[int(r["solution"])] = (r["Delta"], float(r["omega"]), float(r["A"]), min(7, math.floor(-math.log10(2 * float(r["Delta_step_in_M"])))))
allto = 0
while allto + 1 in inf: allto += 1
top = max(inf); mac("Ninf", len(inf)); mac("Nallto", allto); mac("NaboveAll", WORDS[len(inf) - allto]); mac("Ntop", top); mac("DeltaTop", cut(inf[top][0], 4)); mac("DeltaOne", cut(inf[1][0], 4))
step = lambda a, b: (inf[b][1] ** 2 - inf[a][1] ** 2) / (b - a)
ks = sorted(inf); mac("StepLow", f"{step(1, 2):.2f}"); mac("StepMid", f"{step(45, 50):.2f}"); mac("StepHigh", f"{step(ks[-2], ks[-1]):.2f}"); mac("StepHighFrom", ks[-2])

# finite D
best = [r for r in rows("hp/data/solutions_all_D.csv") if r["best"] == "1" and r["grade"] == "solved" and r["D"] != "inf" and r["method"] != "fit"]
fin = {}
for r in best: fin.setdefault(int(r["solution"]), []).append((float(r["D"]), r))
for v in fin.values(): v.sort(key=lambda t: t[0])
mac("Nfin", WORDS[len(fin)]); n = len(best); mac("Npoints", n); mac("NpointsOne", len(fin[1]))
mac("LowOneLong", fin[1][0][1]["D"].rstrip("0"))
for name, k in (("LowTwo", 2), ("LowThree", 3), ("LowFour", 4), ("LowFive", 5), ("LowEleven", 11)): mac(name, short(fin[k][0][0]))
modes = {}
R = rows("solver/inner_conv/data/mode_field.csv")
for r in R:
    if r["role"] == "spherical" and float(r["rate_re"]) > 1e-3 and abs(complex(float(r["rate_re"]), float(r["rate_im"])) - 1) > 1e-3: modes.setdefault(int(r["solution"]), []).append((float(r["rate_re"]), float(r["rate_im"])))
assert all(len(v) == 2 * k - 1 for k, v in modes.items()) and sorted(modes) == list(range(1, 12)), {k: len(v) for k, v in modes.items()}
mac("Nmodes", max(modes)); mac("MaxModes", len(modes[max(modes)]))
line = lambda k: f"{k} & ${cut(inf[k][0], min(9, inf[k][3]))}$ & ${inf[k][2]:.3f}$ & {len(modes[k])} & ${fin[k][0][1]['D'].rstrip('0').rstrip('.') if k == 1 else short(fin[k][0][0])}$ & ${cut(fin[k][0][1]['Delta'], 4)}$ \\\\"
mac("tabfamily", "%\n" + "\n".join(line(k) for k in sorted(fin)))
whole = {(k, d): r["Delta"] for k in fin for d, r in fin[k]}; cell = lambda k, d: f"${cut(whole[k, d], 6)}$" if (k, d) in whole else "--"
exponent = {d: max((int(r["M"]), r["gamma"]) for r in rows("hp/data/gamma_all.csv") if float(r["D"]) == d)[1] for d in (4, 5, 6, 7, 10, 12)}
mac("tabwhole", "%\n" + "\n".join(f"{d} & " + " & ".join(cell(k, float(d)) for k in range(1, 7)) + f" & ${cut(exponent[d], 5)}$ \\\\" for d in (4, 5, 6, 7, 10, 12)) + "\n$\\infty$ & " + " & ".join(f"${cut(inf[k][0], 6)}$" for k in range(1, 7)) + " & $1/2$ \\\\")
five = [float(whole[k, 5.0]) for k in (2, 3, 4)]; mac("StepsFive", f"{five[1] - five[0]:.3f}$ and ${five[2] - five[1]:.3f}"); four = [float(whole[k, 4.0]) for k in (1, 2, 3)]; mac("LineFour", f"{100 * (1 - four[0] / (2 * four[1] - four[2])):.0f}")
four = [float(whole[k, 4.0]) for k in (1, 2, 3, 4, 5, 6)]; step = [b - a for a, b in zip(four, four[1:])]; assert all(abs(v / step[1] - 1) < 0.025 for v in step[1:]); mac("StepsFour", f"{step[1]:.3f}$, ${step[2]:.3f}$ and ${step[3]:.3f}"); mac("FourPeriods", ", ".join(f"${v:.4f}$" for v in four[:5]) + f" and ${four[5]:.4f}$")
peak = {}
for k in (1, 2, 3):  # the polynomial through the five solved points nearest to the highest one
    h = max(fin[k], key=lambda t: float(t[1]["Delta"]))[0]; near = [(d, float(r["Delta"])) for d, r in sorted(fin[k], key=lambda t: abs(t[0] - h))[:5]]; f = lambda x: sum(v * math.prod((x - b) / (a - b) for j, (b, _) in enumerate(near) if j != i) for i, (a, v) in enumerate(near)); x = max((h + 1e-5 * i for i in range(-3000, 3001)), key=f); peak[k] = (f(x), x)
for name, k in (("One", 1), ("Two", 2), ("Three", 3)): mac("Peak" + name, f"{peak[k][0]:.2f}"); mac("PeakD" + name, f"{peak[k][1]:.2f}")
four = {k: next(r["Delta"] for d, r in fin[k] if d == 4) for k in (1, 3)}

# two programs at one point
two = {}
for r in rows("hp/data/solutions_all_D.csv"):
    if r["grade"] == "solved" and r["D"] != "inf" and r["method"] != "fit": two.setdefault((r["solution"], float(r["D"])), {})[r["method"]] = float(r["Delta"])
gap = {first: [abs(a / b - 1) for (s, _), v in two.items() if (s == "1") == first for x, a in v.items() for y, b in v.items() if x < y] for first in (True, False)}
own = [d for (s, d), v in two.items() if s == "1" and "RT" in v and len(v) > 1]; forms = [d for (s, d), v in two.items() if s == "1" and {"Choptuik", "Gundlach"} <= set(v)];
assert max(gap[True]) < 1e-8; mac("NtwoPrograms", len(own)); mac("NtwoForms", len(forms)); mac("NtwoOther", len(gap[False])); mac("NfarOther", sum(g >= 1e-8 for g in gap[False])); mac("WorstTwo", sci(max(gap[False])))

# the law
F = sorted((math.log(float(r["x"])), float(r["F"])) for r in rows("solver/inner_conv/data/limit_second.csv")); i = min(range(len(F)), key=lambda i: F[i][1]); (x0, y0), (x1, y1), (x2, y2) = F[i - 1:i + 2]
q = ((y2 - y1) / (x2 - x1) - (y1 - y0) / (x1 - x0)) / (x2 - x0); s = (y1 - y0) / (x1 - x0) - q * (x1 - x0); xm = x0 - s / (2 * q)  # the parabola through the three lowest points
mac("FminX", f"{math.exp(xm):.2f}"); mac("FminF", f"{y0 + s * (xm - x0) + q * (xm - x0) ** 2:.2f}")
def between(pts, x):
    """log-log interpolation"""
    pts = sorted(pts); j = next(i for i in range(1, len(pts)) if pts[i][0] >= x); (a, u), (b, v) = pts[j - 1], pts[j]; w = (math.log(x) - math.log(a)) / (math.log(b) - math.log(a)); return math.exp((1 - w) * math.log(u) + w * math.log(v))
below = [1 - between([(k / (d - 2), float(r["Delta"]) * math.sqrt(d - 2)) for d, r in fin[k]], x) / between([(math.exp(a), b) for a, b in F], x) for k in range(3, 12) for x in (0.05, 0.075, 0.1, 0.15, 0.2)]
mac("FbelowLow", f"{100 * min(below):.0f}"); mac("FbelowHigh", f"{100 * max(below):.0f}")
stored = rows("solver/inner_conv/data/limit_curve_forecast2.csv"); mac("Nstored", {20: "twenty"}[len(stored)])
test = [("15", "302"), ("15", "152"), ("15", "77"), ("20", "402"), ("20", "202"), ("20", "102"), ("30", "602"), ("30", "302"), ("40", "802"), ("50", "1002")]
note = (ROOT / "notes/EVEN_SPACING.md").read_text(encoding="utf-8").split("**A blind test.**")[1].split("Neither wins")[0]
walk = {(r["solution"], f"{float(r['D']):g}"): r["Delta"] for r in rows("solver/inner_conv/data/limit_walk_points.csv")}
tab, worst, same = [], 0, []
over = [between([(math.exp(a), b) for a, b in F], int(k) / (int(d) - 2)) / (float(walk[k, d]) * math.sqrt(int(d) - 2)) - 1 for k, d in test]; mac("FoverLow", f"{100 * min(over):.0f}"); mac("FoverHigh", f"{100 * max(over):.0f}")
for k, d in test:
    c = next(x for x in note.splitlines() if x.startswith(f"| {k} | {d} |")).split("|"); m = float(c[3].replace("−", "-")); worst = max(worst, abs(m)); assert (k, d) in walk and any(r["solution"] == k and r["D"] == d for r in stored), (k, d); assert int(k) / (int(d) - 2) < 0.201
    if round(int(k) / (int(d) - 2), 3) == 0.05: same.append((int(k), m))
    tab.append(f"{k} & {d} & ${int(k) / (int(d) - 2):.2f}$ & ${cut(walk[k, d], 5)}$ & ${m:+.2f}$ \\\\")
mac("tabblind", "%\n" + "\n".join(tab)); S_ = [f"${m:+.2f}" for _, m in sorted(same)]; mac("MissSame", "$, ".join(S_[:-1]) + "$ and " + S_[-1] + r"\%$"); mac("Nblind", WORDS[len(test)]); mac("WorstBlind", f"{worst:.2f}")

# the derived function
T = {}; fitted = {(r["solution"], float(r["D"])) for r in rows("hp/data/solutions_all_D.csv") if r["method"] == "fit"}  # rows filled in between solves are no solves
for r in rows("solver/inner_conv/data/large_d_period_test.csv"):
    if (r["solution"], float(r["D"])) not in fitted: T.setdefault(int(r["solution"]), []).append((float(r["D"]), float(r["off"]), r["within"]))
last = max(T); mac("Nderived", WORDS[last]); mac("Ntested", sum(map(len, T.values()))); mac("Nopen", WORDS[sum(w == "no" for v in T.values() for _, _, w in v)])
near = lambda k, d: min(T[k], key=lambda t: abs(t[0] - d))
mac("OffFour", sci(near(1, 4)[1])); mac("OffTen", sci(near(1, 10)[1])); mac("NtestedOne", len(T[1]))
for name, k in (("One", 1), ("Two", 2), ("Three", 3), ("Four", 4), ("Five", 5)): d = min(t[0] for t in T[k]); mac("DerivedLow" + name, short(d) if k != 2 else f"{d:.2f}")
ten = [float(next(r["Delta"] for d, r in fin[k] if d == 10)) for k in range(2, 8) if any(d == 10 for d, _ in fin[k])]; st = [b - a for a, b in zip(ten, ten[1:])]; assert len(st) >= 4; mac("StepsTen", f"{min(st):.2f}$ to ${max(st):.2f}")
G = {k: max(float(r["agree"]) for r in rows("solver/inner_conv/data/large_d_series.csv") if r["solution"] == str(k)) for k in range(1, 5)}
mac("AgreeOne", sci(G[1])); assert max(G[k] for k in G if k > 1) <= 1.05e-6, G
S = {int(r["solution"]): float(r["sing"]) + 2 for r in rows("solver/inner_conv/data/large_d_series.csv")}; mac("SingOne", f"{S[1]:.2f}"); mac("SingFour", f"{S[4]:.1f}"); mac("SingSeven", f"{S[7]:.1f}"); N_ = {int(r["solution"]): int(r["terms"]) for r in rows("solver/inner_conv/data/large_d_series.csv")}; mac("TermsFive", N_[5]); mac("TermsSix", N_[6]); mac("TermsSeven", N_[7]); assert max(float(r["agree"]) for r in rows("solver/inner_conv/data/large_d_series.csv") if r["solution"] in "567" and int(r["order"]) < N_[int(r["solution"])]) < 1e-6 and min(t[0] for t in T[7]) == fin[7][0][0]; mac("DerivedLowSix", short(min(t[0] for t in T[6]))); mac("DerivedLowSeven", short(min(t[0] for t in T[7])))

# growing rates derived from infinite D: the exponent of solution 1 and the meetings
off = [(float(r["D"]), float(r["miss"])) for r in rows("solver/inner_conv/data/large_d_rates_gamma_test.csv") if r["terms"] == "60"]
mac("GamTen", sci(max(m for d, m in off if d >= 10), 2)); mac("GamFour", sci(max(m for d, m in off if 4 <= d <= 5), 2))
meet = {int(r["solution"]): (float(r["meeting_D"]), float(r["fraction_range"])) for r in rows("solver/inner_conv/data/large_d_rates_meet.csv")}

low = {}
for r in rows("solver/newmath/chain_finite_counts_new.csv") + rows("solver/inner_conv/data/mode_finite_counts.csv"):
    k = int(r["solution"])
    if r["D"] == "inf" or float(r.get("known_modes_off_by") or 0) > 2e-3: continue  # a block that misses the two known modes is too small
    assert int(r["growing_modes"]) == 2 * k - 1, r; low[k] = min(low.get(k, 9e9), float(r["D"]))
dd = [r for r in rows("solver/inner_conv/data/mode_finite_dd.csv") if r["solution"] == "5"]; low[5] = min([low[5]] + [float(r["D"]) for r in dd])
mac("tabfinite", "%\n" + "\n".join(f"{k} & {f'${low[k]:.1f}$' if k < 6 else '--'} & ${meet[k][0]:.{3 if meet[k][1] < 1e-3 else 1}f}$ & ${k / (meet[k][0] - 2):.3f}$ \\\\" for k in range(2, 7)))
for name, x in (("One", four[1]), ("Three", four[3]), ("PeakThree", peak[3][0])): f = math.exp(float(x)); mac("Factor" + name, f"{f:.0f}" if f < 100 else sci(f, 2))

# growing modes near four dimensions, from the shooting program
B = [r for r in rows("solver/rt/data/rt_modes.csv") if r["kind"] == "physical"]
listed = lambda v: "$" + "$, $".join(f"{x:.2f}" for x in v[:-1]) + f"$ and ${v[-1]:.2f}$"
for name, s, d in (("TwoFour", "2", "4.13"), ("TwoEight", "2", "8")):
    v = sorted({round(float(r["lambda"]), 3) for r in B if r["solution"] == s and r["D"].startswith(d) and (d != "8" or r["D"] == "8")}); assert len(v) == 3 and any(r["basis"] == "winding" for r in B if r["solution"] == s and r["D"].startswith(d)), v
v = sorted({round(float(r["lambda"]), 3) for r in B if r["solution"] == "3" and float(r["D"]) == 4}); assert len(v) == 5
v = sorted({round(float(r["lambda"]), 3) for r in B if r["solution"] == "4" and float(r["D"]) == 4}); assert len(v) == 7
five = {g: sorted(float(r["rate"]) for r in rows("solver/newmath/growth_low_d.csv") if (r["solution"], r["D"], r["grid"]) == ("5", "4", g) and abs(float(r["phase"])) < 1e-6 and float(r["rate"]) > 0.2) for g in "ae"}
eleven = sorted(float(r["rate"]) for r in rows("solver/newmath/growth_flow.csv") if r["state"] == "s6_4_G3" and abs(float(r["phase"])) < 1e-6 and float(r["rate"]) > 1e-7)[1:]; assert len(eleven) == 11, eleven
nine = five["a"]; assert len(nine) == 9 and all(abs(x - y) < 1e-4 for x, y in zip(nine, five["e"], strict=True)), five
low_ = lambda s, d: sorted({round(float(r["lambda"]), 3) for r in B if r["solution"] == s and abs(float(r["D"]) - d) < 1e-6})
one = sorted({round(float(r["lambda"]), 3) for r in B if r["solution"] == "1" and abs(float(r["D"]) - 4) < 1e-6 and float(r["lambda"]) > 0}); two = sorted(float(r["rate"]) for r in rows("solver/newmath/growth_low_d.csv") if (r["solution"], r["D"], r["grid"]) == ("2", "4", "c") and abs(float(r["phase"])) < 1e-6 and float(r["rate"]) > 0.5); assert len(two) == 3 and len(one) == 1, (one, two)
mac("tabrates", "%\n1 & $" + f"{one[0]:.2f}$ \\\\\n2 & $" + "$, $".join(f"{x:.2f}" for x in two) + "$ \\\\\n" + "\n".join(f"{s} & $" + "$, $".join(f"{x:.2f}" for x in low_(s, d)) + "$ \\\\" for s, d in (("3", 4), ("4", 4)))
    + "\n5 & $" + "$, $".join(f"{x:.2f}" for x in nine[:5]) + "$, \\\\\n & $" + "$, $".join(f"{x:.2f}" for x in nine[5:]) + "$ \\\\\n6 & $" + "$, $".join(f"{x:.2f}" for x in eleven[:6]) + "$, \\\\\n & $" + "$, $".join(f"{x:.2f}" for x in eleven[6:]) + "$ \\\\")

# light rings
P = {}
for r in rows("solver/newmath/ring_map_pairs.csv"):
    if float(r["D"]) == 3.05: P[int(r["solution"])] = P.get(int(r["solution"]), 0) + 1
assert P == {2: 4, 3: 6}, P
E = {}
# the six solutions in four dimensions
solve, gravity, rate, mapped = {}, {}, {}, {}
for r in rows("solver/newmath/flow_period_solves.csv"):                  # the three grids, by the points of the innermost domain; the other rows of a grid are moved starts and a smaller time step
    if float(r["D"]) == 4 and r["start"] in ("G1_state", "G1_walk", "G2", "G3"): solve.setdefault(int(r["solution"]), {})[{"20": 1, "26": 2, "28": 3}[r["n0"]]] = (D(r["period"]), float(r["residual"]))
for r in rows("solver/newmath/largest_gravity.csv"): gravity.setdefault(int(r["solution"]), []).append(float(r["largest_2m_over_r"]))
for r in rows("solver/newmath/growth_flow.csv"):                         # after the 2k - 1 modes comes the rate a at which light rays leave the cone
    if float(r["D"]) == 4 and abs(float(r["phase"])) < 1e-6: rate.setdefault(int(r["solution"]), {}).setdefault(r["state"], []).append(float(r["rate"]))
for r in rows("solver/newmath/flow_period_cone.csv"):
    if r["D"] == "4": mapped[int(r["solution"])] = 1 + float(r["exponent"])
six = []


def power(v): return "--" if v is None else "$<10^{-15}$" if abs(v) < 1e-15 else "${}\\times10^{{{}}}$".format(*(int(x) for x in f"{v:.0e}".split("e")))


for k, grid in sorted(solve.items()):
    last = max(grid); best = grid[last][0]; off = {g: float(grid[g][0] - best) for g in grid if g < last}; a = [sorted(v, reverse=True)[2 * k - 1] for v in rate[k].values()]
    assert last == (2 if k == 4 else 3) and all(r < 1e-13 for _, r in grid.values()) and abs(off[max(off)]) < 5e-11 and max(gravity[k]) - min(gravity[k]) < 2e-6 and all(abs(v * mapped[k] - 1) < 4e-3 for v in a), (k, off, a)
    six.append(f"{k} & ${best:.10f}$ & {power(off.get(1))} & {power(off.get(2))} & ${max(gravity[k]):.3f}$ & ${1 / a[0]:.2f}$ \\\\")
assert sorted(solve) == [1, 2, 3, 4, 5, 6]; mac("tabsix", "%\n" + "\n".join(six))
main = (HERE / "main.tex").read_text(encoding="utf-8"); out = [o for o in out if not (g := re.match(r"\\newcommand\{(\\\w+)\}", o)) or re.search(re.escape(g[1]) + r"(?![A-Za-z])", main)]  # only what the text uses
text = "\n".join(out) + "\n"; f = HERE / "values.tex"
if "--check" in sys.argv: sys.exit(print("values.tex is current") if (sys.stdin.read() if "-" in sys.argv else f.read_text(encoding="utf-8")) == text else "values.tex is not what the files give")
f.write_text(text, encoding="utf-8"); print(text)
