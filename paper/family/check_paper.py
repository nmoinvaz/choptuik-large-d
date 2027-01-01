#!/usr/bin/env python3
"""check_paper.py [--mutate=NAME]: the numbers printed in main.tex against the files of the repository, exit 1 on a miss.
The tables and most numbers come from values.tex (make_values.py --check) and the figures from plot_figures.py --check. Every other decimal number, and every whole one of two or more digits, must be covered by a check here or stand in FREE with its reason.
What it does not see: a coefficient in a formula, words, an exchange of two macros. The formulas of App. A are computed again below.
Mutations, each must fail: digit (a number of the text changed), steps (the largest step at D = 4 1% larger), waves (the maxima of Fig. 4 1% larger), eleven (the forecast for solution 6 1% larger), extra (an uncovered number), values (a macro of values.tex changed), limit (the calculated step), blind (one forecast's miss), modes (one mode left out), meet (the derived meetings moved by 0.01), map (one zero of the phase map left out), cite (an unused reference)"""
import cmath
import csv
import math
import re
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent; ROOT = HERE.parents[1]
mut = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), "")
src = (HERE / "main.tex").read_text(encoding="utf-8"); body, bib = src.split("\\begin{document}")[1].split("\\begin{thebibliography}")
tex = " ".join(re.sub(r"(?<!\\)%.*", "", body).split())
if mut == "digit": assert "1.89506" in tex; tex = tex.replace("1.89506", "1.89605")
if mut == "extra": tex += " and $0.12345$"
left, bad = tex, 0
rows = lambda f: list(csv.DictReader((x for x in open(ROOT / f, newline="", encoding="utf-8") if not x.startswith("#"))))
note = lambda f: " ".join((ROOT / "notes" / f).read_text(encoding="utf-8").split())


def say(ok, text):
    global bad
    bad += not ok; print(("ok    " if ok else "FAIL  ") + text)


def has(label, *texts, ok=True):
    """every text stands in the paper; it is then covered"""
    global left
    miss = [t for t in texts if t not in tex]; say(bool(ok) and not miss, label + (f"  not in the text: {miss}" if miss else ""))
    for t in texts: left = left.replace(t, " @ ")


run = lambda *a: subprocess.run([sys.executable, "-B", *a], capture_output=True, text=True, cwd=HERE)
val = (HERE / "values.tex").read_text(encoding="utf-8")
given = val if mut != "values" else val.replace("{0.27}", "{0.17}")  # make_values.py compares standard input when it is told to
current = subprocess.run([sys.executable, "-B", "make_values.py", "--check", "-"], input=given, capture_output=True, text=True, cwd=HERE).returncode == 0
say(current, "values.tex is what make_values.py writes")
say(run("plot_figures.py", "--check").returncode == 0, "the figures are what plot_figures.py draws")
used = set(re.findall(r"\\([A-Z][A-Za-z]+|tab[a-z]+)\b", src.split("\\input{values.tex}")[1])); made = set(re.findall(r"\\newcommand\{\\(\w+)\}", val)); say(not made - used, f"every macro of values.tex is used {sorted(made - used) or ''}"); say(len(made) > 40, f"{len(made)} macros in values.tex")

# the law
R = rows("solver/inner_conv/data/limit_second.csv"); x, F, b0, m, S = (float(R[0][k]) for k in ("x", "F", "b0", "m", "Sstar"))
sys.argv = ["x"]; sys.path.insert(0, str(ROOT / "solver/inner_conv"))
from mpmath import ellipk, exp, mpf, pi  # noqa: E402


def c2(b0):
    """C^2 of App. A with C(0) = 1, and its derivative at S = 0"""
    f = lambda S, B: 2 / (pi ** 2 * B) * ellipk(-1 / (exp(4 * B * (S + mpf(b0) / (2 * B))) - 1)) ** 2
    B = f(0, mpf(1)); return (lambda S: f(S, B)), B


C, B = c2(b0); h = mpf(10) ** -6; dC = lambda s: (C(s + h) - C(s - h)) / (2 * h)
say(abs(C(S) * m - S) < 1e-6 and abs(m / 4 * dC(S) / (1 - m * dC(S)) - x) < 1e-5 and abs(2 * math.pi / math.sqrt(2 * m) - F) < 1e-4, f"App. A's curve, cone and half turns reproduce the first row of limit_second.csv (k/n {x}, F {F:.3f})")
g = 1.89506 if mut != "limit" else 1.93; t = note("LIMIT_CURVE_SECOND.md"); say(abs(8 / 4.2214 - g) < 1e-4 and "8/(C²)′(0) = 1.89506" in t and "4.564" in t, "the limit step 8/(C^2)'(0)")
C, B = c2(0.0275233); say(abs(dC(mpf(0)) - 4.2214) < 2e-3, f"(C^2)'(0) = {float(dC(mpf(0))):.4f} at the limit shape")
spd = {(r["D"], int(r["solution"])): (float(r["miss"]), float(r["largest_speed"])) for r in rows("solver/newmath/reversal_speed.csv")}
falls = all(m[k] > m[k + 1] for d in ("3.5", "4", "5", "6") for m in [{k: v[0] for (D, k), v in spd.items() if D == d and k > 1}] for k in m if k + 1 in m)
has("reversals", "At $D=3.5$, 4, 5 and 6 the reversals of solutions 3 to 5 follow one formula, more closely the higher the solution", "is 0.002, at a maximum of 1.86", ok=falls and spd["4", 4] == (0.0019, 1.8585) and {k for _, k in spd} >= {3, 4, 5} and spd["4", 1][0] > 0.5)
has("limit step in the text", "\\to1.895", "8/(C^2)'(0)=1.89506"); has("limits of F", "\\frac{4.564}{\\sqrt x}", "F\\to16x+4", ok="F − 16x → 4" in t and abs(math.pi * math.sqrt(4.2214 / 2) - 4.564) < 5e-4)
last = R[-1]; say(abs(float(last["F"]) - 16 * float(last["x"]) - 4) < 0.5, f"F - 16x - 4 at x = {last['x']}")
has("agreement of the two programs", "$1.3\\times10^{-5}$ at 20 arguments", ok="1.3×10⁻⁵ in F at 20 values" in t)
e = note("EVEN_SPACING.md"); has("range of k/n where F is compared", "solutions 3 to 11 by $\\FbelowLow\\%$ to $\\FbelowHigh\\%$"); has("crossings", "between $D=44.4$ and $92.6$", ok="ten crossings lie at D 44.4 to 92.6" in e)
has("the fit and the law", "performs equally well", "computed periods of solutions 3 to 11", "solutions 15 to 50 before any", ok="0.14% for the law and 0.11% for the fit" in e and "periods of solutions 3 to 11" in e)
miss = [float(v.replace("−", "-")) for v in re.findall(r"\| \d+ \| \d+ \| ([−+][\d.]+) \| [−+]", e.split("**A blind test.**")[1].split("Neither wins")[0])]
if mut == "blind": miss[0] = 0.4
say(len(miss) == 10 and f"{math.sqrt(sum(v * v for v in miss) / 10):.2f}" == "0.14" and max(map(abs, miss)) == 0.27, f"root mean square of the ten misses {math.sqrt(sum(v * v for v in miss) / len(miss)):.3f}%")
has("where the law fails", "by $12\\%$ for solution 5 at $k/n=1$", "at $k/n\\le0.2$", "At larger $k/n$ we expect larger deviations", ok="solution 11 is off by 2.0% at k/n = 0.5, solution 5 by 12% at k/n = 1" in e)

# the derived periods
d = note("DERIVED_PERIOD.md"); has("orders", "42 to 60 orders for solutions 1 to 7"); L = rows("solver/inner_conv/data/large_d_series.csv"); top = {k: max(int(r["order"]) for r in L if r["solution"] == k) for k in "1234567"}; say(top == {"1": 60, "7": 42} | {k: 45 for k in "23456"}, f"orders {top}")
has("the second branch", "There a second branch of solutions, which we followed numerically, joins solution 1", "consistent with a square root", ok="Solution 1 merges with its own second branch" in note("SECOND_BRANCH.md")); has("residual", "$n^{-5.7}$ to $n^{-5.8}$, where $n^{-6}$ is", ok="as e^5.69 and e^5.83 for solution 1" in d); has("open rows", "deviate by at most $1.1\\times10^{-6}$", ok="off by 3×10⁻¹² and 5×10⁻¹²" in d and "off by 1.1×10⁻⁶" in d)
has("singular point", "$D-2=-18.2932$", ok=L[0]["sing"] == "-18.2932"); has("parts in 10^9", "the error is $4$ parts in $10^9$", ok="\\OffFour}{4\\times10^{-9}}" in val)

# the modes and the list
M = [r for r in rows("solver/inner_conv/data/mode_field.csv") if r["role"] == "spherical" and float(r["rate_re"]) > 1e-3 and abs(complex(float(r["rate_re"]), float(r["rate_im"])) - 1) > 1e-3]
if mut == "modes": M = M[:-1]
n = {k: sum(int(r["solution"]) == k for r in M) for k in range(1, 12)}; say(all(v == 2 * k - 1 for k, v in n.items()), f"growing modes {list(n.values())}")
say(all(any(int(r["solution"]) == k and abs(float(r["rate_re"]) - 2) < 1e-6 and abs(float(r["rate_im"])) < 1e-6 for r in M) for k in n), "the rate 2 in every solution"); say(all(abs(float(r["rate_im"])) > 1 or abs(float(r["rate_re"]) - 2) < 1e-6 for r in M), "all other modes swing")
import limit_next as LN  # noqa: E402
turn = [(LN.LEFT[k + 1] - LN.LEFT[k]).imag / (2 * math.pi) for k in range(1, 50)]; has(f"turns from solution to solution {min(turn):.3f} to {max(turn):.3f}", "by about one turn from each", ok=0.955 <= min(turn) and max(turn) < 1.005); o = note("OTHER_ZEROS.md"); has("search off the list", "$14\\%$ of its area", ok="None is confirmed" in o and "The rest, 14.3%, is not resolved" in o)
P_ = {}
for r in rows("solver/inner_conv/data/large_d_period_test.csv"): P_.setdefault(int(r["solution"]), []).append(float(r["D"]))
F_ = {r["id"]: " ".join(r["finding"].split()) for r in rows("findings.csv")}
has("the periods of the abstract", "we compute six, with echoing periods from 3.45 to 22.39", ok=[f"{float(next(r['Delta'] for r in csv.DictReader(open(ROOT / 'hp/data/solutions_all_D.csv')) if (r['solution'], r['D'], r['best']) == (k, '4', '1'))):.2f}" for k in "16"] == ["3.45", "22.39"])
has("growing modes at D = 4", "solutions 2 to 6 have three, five, seven, nine and eleven growing modes there", "The same equations in arithmetic of 32 digits give these rates again, and eleven for solution 6. There two grids agree to $10^{-9}$", "At $D=4$ it gives three, five, seven and nine growing modes for solutions 2 to 5. All have real rates and change sign after half a period, and two grids agree on each to $10^{-5}$", "It gives $2k-1$ modes for solutions 2 to 4, all with real rates", ok="Solution 2 has three growing spherical modes at D = 4.13125" in F_["F1158"] and "at least seven growing spherical modes at D = 4" in F_["F1331"] and "Solution 3 at D = 4 has at least five growing spherical modes" in F_["F1176"] and "So solutions 2 to 5 have 3, 5, 7 and 9 growing modes at D 4" in F_["F1408"])
has("even steps", "dimension from $D=4$ to 20 the periods are nearly equally spaced", "Below about $D=6$ solution 1 departs", ok="go in even steps to 1.4%: 3.629 at D 4, 1.848 at 6, 0.685 at 10" in F_["F1243"] and "-15% at 4" in F_["F1243"])
has("literature", "We found no second DSS solution of these equations in the literature", ok=F_["F1114"].startswith("Of 782 works citing 26 papers") and "none reports a second echoing solution" in F_["F1114"])
low = [q for q in csv.DictReader((ROOT / "hp/data/solutions_all_D.csv").open(encoding="utf-8")) if q["solution"] in ("1", "2", "3", "4") and q["grade"] == "solved" and q["method"] != "fit"]
has("the light-ray coordinates at low D", "All results for solutions 2 and 3 below $D=4$ and the lowest points of solutions 1 to 4",
    ok=all(q["method"] == "RT" for q in low if q["solution"] in "23" and float(q["D"]) < 4) and all(min((q for q in low if q["solution"] == k), key=lambda q: float(q["D"]))["method"] == ("RT" if mut != "low" else "series") for k in "1234"))
has("known rates", "to $2\\times10^{-3}$, since smaller")
m_ = {int(r["solution"]): float(r["meeting_D"]) + (0.01 if mut == "meet" else 0) for r in rows("solver/inner_conv/data/large_d_rates_meet.csv")}; k_ = [k / (d - 2) for k, d in m_.items()]
has("meetings", "the merging happens at nearly the same value of $k/(D-2)$", ok=round(min(k_), 3) == 0.116 and max(k_) <= 0.138)
d_ = rows("solver/inner_conv/data/large_d_rates_direct.csv"); has("solves next to the meetings", "Numerical solutions close to the first two values confirm them", ok={r["solution"] for r in d_} == {"2", "3"} and all(abs(float(r["miss"])) < 1e-6 and (float(r["sq"]) > 0) == (float(r["D"]) > m_[int(r["solution"])]) for r in d_))
g_ = [(float(r["D"]), float(r["miss"])) for r in rows("solver/inner_conv/data/large_d_rates_gamma_test.csv") if r["terms"] == "60"]
has("derived exponent", "between $D=4$ and $5$, and more closely at higher $D$", "Below $D=3.3$ it fails", ok=max(m for d, m in g_ if d > 5) < max(m for d, m in g_ if 4 <= d <= 5) and max(m for d, m in g_ if 3.3 <= d < 4) < 1e-4 and max(m for d, m in g_ if d < 3.3) > 1e-2)
has("collapses at D = 12", "at $D=12$ support", "within $0.6\\%$", ok="met within 0.6 %" in F_["F1157"] and "five periods within 0.1%" in F_["F1174"]); has("nonspherical perturbations", "below $D=3.973$", "At large $D$ some grow on solution 2 and on solutions 6 to 11", ok=[k for k in range(1, 12) if max(float(r["rate_re"]) for r in M if int(r["solution"]) == k) > 4] == list(range(6, 12)) and "below D 3.973" in F_["F1310"] and "+0.2067" in F_["F1205"] and "Tensor-type gravitational waves grow from solution 6 on" in note("MODES_6_7.md"))
has("no climbing solutions", "We found none that branches off solutions 1 to 10", ok="solutions 1 to 7" in F_["F1202"] and "solutions 8, 9 or 10" in F_["F1227"])
l = note("LADDER_LAW.md"); has("counts of the list", "none is missing between 1 and 9", "some higher ones, up to number", ok="none is missing between 1 and 9" in l)
T = sorted(int(r["solution"]) for r in rows("solver/inner_conv/data/ladder_law_solutions.csv")); say(T == list(range(1, 51)) + list(range(55, 101, 5)), "1 to 50 and every fifth to 100 are in the table"); H = rows("solver/inner_conv/data/ladder_inf_high.csv"); say(all(abs(float(r["number"]) - int(r["solution"])) < 0.01 for r in H), "the phase numbers of 110 and 125")
has("the second program", "solutions 1 to 11 again")
has("why the higher solutions differ", "for solutions 1 to 6 at $D=4$, one period of each", "comes close to $\\pm1/\\sqrt2$", ok="metric function n/(n-1), scalar field linear in time" in F_["F1199"])
c_ = {}
for r in rows("solver/inner_conv/data/center_coefs.csv"): c_[r["case"], int(r["power"])] = max(c_.get((r["case"], int(r["power"])), 0), float(r["size"]))
grow = {q: next(j for j in range(0, 41, 2) if c_[q, j] > 10 * c_["solved", j]) for q in ("1e-6", "1e-3")}
has("terms of the series", "the power series at $u=0.05$", "a period longer by one part in $10^6$ and in $10^3$", "The smaller the error, the later the terms start to grow", ok=grow["1e-3"] < grow["1e-6"] and c_["solved", 40] < c_["solved", 20] < c_["solved", 10] and "0.05" in (ROOT / "solver/inner_conv/coef_table.py").read_text(encoding="utf-8"))
g_ = {(float(r["ln_size"]), float(r["number"])): complex(float(r["g_re"]), float(r["g_im"])) for r in rows("solver/inner_conv/data/miss_map.csv")}; y_, x_ = (sorted({k[i] for k in g_}) for i in (0, 1)); zero = []
for a, b in zip(y_, y_[1:]):
    for u, v in zip(x_, x_[1:]):
        ring = [g_[a, u], g_[a, v], g_[b, v], g_[b, u]]; turn = sum(cmath.phase(q / w) for w, q in zip(ring, ring[1:] + ring[:1])) / 2 / math.pi
        if round(turn): zero.append((u + v) / 2)
has("the map of the phase", "Each color is a range of $60^\\circ$. Where all six meet, the coefficient is zero: solutions 1 to 5", ok=len(zero) == (4 if mut == "map" else 5) and all(abs(z - k) < 0.05 for k, z in enumerate(sorted(zero), 1)))
has("the count at finite D", "one periodic function at the center, $Y(0,\\theta)$, two at the cone", ok="three free periodic functions and one number" in F_["F1303"]); has("false roots", "a residual at the level of rounding", ok="two roots at the floor were false" in F_["F1024"])
has("the second program's start", "from $A$ and $\\omega$ rounded to four or five decimals for 2 to 11", ok="four decimals (five for 8 to 11). The omega of solution 1 is not" in note("SECOND_PROGRAM.md")); has("the law's limit is open", "vanish as $k\\to\\infty$ is open", ok="is not decided by solutions up to 50" in F_["F1232"])
has("forecast of modes", "solutions 9 to 11", "All pairs of solution 12 were found, and all but one of solution 15", "the pairs of solutions 12 and 15", "all but one of solution 15, which has two separate rates in its place", ok="gives the 11 pairs of solution 12" in F_["F1245"] and "the 14 of solution 15" in F_["F1245"] and "in place of one pair" in F_["F1246"]); has("cause of the meeting", "Without it the pair stays complex", ok="stay apart at D 18 to 28.5 when the outward-summed response of the metric is left out" in F_["F1286"])
has("forecast tops", "reach their maximum only below $D=3.03$", ok="tops of 4, 5 and 6 at D 3.027, 3.013 and 3.008" in F_["F1254"])
sys.path.insert(0, str(ROOT / "hp")); import delta_nodes  # noqa: E702,E402
n_ = {k: v["node"] for k, v in delta_nodes.rows().items()}; l_ = {k: min(float(r["D"]) for r in v if r["D"] != "inf") for k, v in n_.items()}
w_ = [(d, k) for r in rows("hp/data/solutions_all_D.csv") if (k := r["solution"]) in n_ and r["method"] == "Gundlach" and r["grade"] != "not resolved" and r["D"] != "inf" and float(r["D"]) >= l_[k] and (d := abs(float(r["Delta"]) - delta_nodes.period(n_[k], r["D"]))) > 1e-6]
all5 = {(r["D"], r["method"]): r for r in rows("hp/data/solutions_all_D.csv") if r["solution"] == "5"}
off5 = {D: abs(float(r["Delta"]) - float(all5[D, "flow"]["Delta"])) for (D, m), r in all5.items() if m == "RT" and r["grade"] == "preliminary" and (D, "flow") in all5}
has("withdrawn solves", "We leave out 68 solutions with too few harmonics or points in time. They deviate from converged ones by up to $1.6\\times10^{-3}$", ok=len(w_) + len(off5) == 68 and 1.5e-3 < max(w_)[0] < 1.6e-3 and max(off5.values()) < 1.05e-4)
CW = {}
for q in rows("solver/newmath/cone_waves.csv"):
    if q["source"] == "flow": CW.setdefault(q["solution"], []).append(abs(float(q["rate"])))
tops = [max(CW[k]) * (1.01 if mut == "waves" else 1) for k in "123456"]; has("the waves of Fig. 4", "The maxima are $0.578$, $0.688$, $0.7058$, $0.7068$, $0.7071$ and $0.7071$", ok=[f"{t:.{n}f}" for t, n in zip(tops, (3, 3, 4, 4, 4, 4))] == ["0.578", "0.688", "0.7058", "0.7068", "0.7071", "0.7071"])
GF = [r for r in rows("solver/newmath/growth_flow.csv") if r["solution"] == "6" and r["D"] == "4" and abs(float(r["phase"])) < 1e-6 and float(r["rate"]) > 1e-7]; G6 = {s: sorted(float(r["rate"]) for r in GF if r["state"] == s)[1:] for s in ("s6_4_G2", "s6_4_G3")}; FC = [float(r["forecast"]) * (1.01 if mut == "eleven" else 1) for r in rows("solver/newmath/growth_flow_forecast.csv")]
has("the eleven modes of solution 6", "we predicted the eleven rates of solution 6 at $D=4$ before it was computed there. The largest error was $0.4\\%$", "lie on two curves, one for odd and one for even modes", ok=all(len(v) == 11 for v in G6.values()) and max(abs(a - b) for a, b in zip(*G6.values())) < 1.1e-9 and 0.0035 < max(abs(a / b - 1) for a, b in zip(FC, G6["s6_4_G3"], strict=True)) < 0.0045)
has("why a pair is added", "for CSS solutions 1 to 21 and, for an oscillating field whose metric does not pulse, for the first 16", "should have 3, 7, 11, 15 and 19 growing modes", "none of 148 such evolutions does", ok="counted for 0 to 20" in F_["F1413"] and "(0 to 15)" in F_["F1413"] and "3, 7, 11, 15, 19" in F_["F1415"] and "None of 148 runs" in F_["F1411"])
best = {(int(r["solution"]), r["D"]): float(r["Delta"]) for r in csv.DictReader(open(ROOT / "hp/data/solutions_all_D.csv")) if r["best"] == "1" and r["D"] in ("4", "6")}
step = {D: [best[k + 1, D] - best[k, D] for k in range(2, 6)] for D in ("4", "6")}; static = {n: 2 * math.pi / math.sqrt(2 * n - n * n / 4) for n in (2, 4)}; big = lambda n: 16 / n**1.5
has("the steps and the static solution's perturbation", "At $D=4$ the steps, $3.63$ to $3.70$, are close to $2\\pi/\\sqrt3=3.63$", "at $D=6$ that perturbation has the period $3.14$, and the steps are $1.85$ to $1.91$", ok=f"{min(step['4']):.2f} {max(step['4']):.2f} {static[2]:.2f} {static[4]:.2f} {min(step['6']):.2f} {max(step['6']):.2f}" == "3.63 3.70 3.63 3.14 1.85 1.91")
has("the scaling law at low D", "$16/n^{3/2}$ apart. The computed step from solution 4 to 5 is smaller than this by $5\\%$ at $D=6$ and by $35\\%$ at $D=4$", "where solutions 2 to 6 have $k/n=1$ to $3$: for solution 5 the leading order gives $32.7$ instead of $18.7$", "lie outside the plot, at $k/(D-2)=1$ to $3$", ok=f"{1 - step['6'][2] / big(4):.2f} {1 - step['4'][2] / big(2):.2f}" == "0.05 0.35" and "18.69, 32.72" in note("FAMILY_REFEREE.md") and f"{best[5, '4']:.1f}" == "18.7")
has("half turns", "between $D=3.4$ and $5$", "With two constants fitted at $D=4$ this rule gives the rates of all modes but the fastest within $3\\%$", "the largest error was $0.7\\%$", "finds all rates above about $0.2$ at once", ok="within 3 %" in note("GROWTH_LOW_D.md") and "gives each within 0.7 %" in F_["F1408"])
M_ = {}
for r in csv.DictReader(open(ROOT / "hp/data/solutions_all_D.csv")):
    if r["grade"] == "solved" and r["D"] != "inf": M_.setdefault((("polar" if r["method"] in ("Choptuik", "Choptuik tilted", "Gundlach") else r["method"]), r["solution"] == "1"), []).append((float(r["D"]), int(r["solution"])))
span = {k: (min(v)[0], max(v)[0], min(q[1] for q in v), max(q[1] for q in v)) for k, v in M_.items()}
say(all(a <= span[k][0] * 1.008 and span[k][1] <= b * 1.006 and (c, d) == span[k][2:] for k, (a, b, c, d) in {("polar", True): (3.006, 1e5, 1, 1), ("polar", False): (6.2, 8000, 2, 6), ("RT", True): (3.000006, 140, 1, 1), ("RT", False): (3.00009, 25, 2, 5), ("series", False): (7.6, 6454, 2, 11), ("pieces", False): (4.5, 25, 3, 11), ("flow", True): (4, 7.5, 1, 1), ("flow", False): (4, 8, 2, 6)}.items()), "the table of programs against solutions_all_D.csv")
left = re.sub(r"program & \$k\$ & \$D\$.*?\\end\{tabular\}", " ", left)
flow4 = {r["solution"]: r for r in rows("solver/newmath/flow_period.csv") if r["D"] == "4"}; both = lambda r: "+" in r["moved_starts"] and "-" in r["moved_starts"].replace("e-", "e")
has("the six at D = 4", "Solutions 5 and 6 come from one of them, on two grids or more", "from $D=4$ to 7.5 and solution 6 at $D=4$, 4.5, 5, 6 and 7, on two or three grids and from starts moved to both sides", "returns the periods of solutions 1 to 4, within $2\\times10^{-11}$",
    ok=sorted(flow4) == list("123456") and all(int(r["grids"]) >= 2 and both(r) for r in flow4.values()) and max(abs(float(flow4[k]["new_minus_stored"])) for k in "1234") < 2e-11 and not flow4["5"]["stored"] and flow4["5"]["grids"] == "3" and not flow4["6"]["stored"] and flow4["6"]["grids"] == "2")
P4 = {int(r["solution"]): float(r["Delta"]) for r in csv.DictReader(open(ROOT / "hp/data/solutions_all_D.csv", newline="", encoding="utf-8")) if r["D"] == "4" and r["best"] == "1" and int(r["solution"]) < 7}; st4 = [P4[k + 1] - P4[k] for k in range(2, 6)]
has("the repetition and the steps at D = 4", "so each repetition is 31 times smaller", "by nearly the same amount, $3.63$ to $3.70$", ok=round(math.exp(P4[1])) == 31 and f"{min(st4):.2f}" == "3.63" and f"{max(st4) * (1.01 if mut == 'steps' else 1):.2f}" == "3.70")
has("one wrong period", "a period that is wrong by one part in $10^6$ already makes the terms grow", ok=grow["1e-6"] > 0)
has("published period", "\\Delta=3.445452402(3)")
# in the text for another reason than a result
FREE = {"$k/(D-2)\\le0.2$": "the range of tabblind, asserted by make_values.py", "to $10^{-6}$ or better for the others": "asserted by make_values.py", "$1.6439$, by extrapolation from $D\\le200$": "arXiv:2611.07007, abstract", "$D-2=1000$": "the end of Fig. 1", "one part in $10^8$": "the bar of the comparison, counted by make_values.py", "for 8 to 10 and by one for 11": "MODES_6_7.md", "$1\\%$": "the limit of the spread, large_d_period.py", "solutions 1 to 11 at $D=\\infty$": "the count checked above"}
for t in FREE: say(t in tex, f"in the text: {t}"); left = left.replace(t, " @ ")
left = re.sub(r"\\(cite|ref|eqref|label|file|includegraphics|begin|end|input)(\[[^]]*\])?\{[^}]*\}", " ", left); left = re.sub(r"\d+\\columnwidth|\\\\\[[^]]*\]", " ", left)
num = [x for x in re.findall(r"(?<![A-Za-z_\\{])\d[\d.,]*\d|\d\.\d+", left)]; say(not num, f"every number of two digits or more is covered {num or ''}")
cites = set(k.strip() for c in re.findall(r"\\cite\{([^}]*)\}", body) for k in c.split(",")); items = re.findall(r"\\bibitem\{([^}]*)\}", bib) + (["Unused2026"] if mut == "cite" else [])
say(cites == set(items) and len(items) == len(set(items)), f"every reference is cited and defined {sorted(cites ^ set(items)) or ''}")
print("PASS" if not bad else f"FAIL: {bad}"); sys.exit(bool(bad))
