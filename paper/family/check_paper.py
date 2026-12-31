#!/usr/bin/env python3
"""check_paper.py [--mutate=NAME]: the numbers printed in main.tex against the files of the repository, exit 1 on a miss.
The tables and most numbers come from values.tex (make_values.py --check) and the figures from plot_figures.py --check. Every other decimal number, and every whole one of two or more digits, must be covered by a check here or stand in FREE with its reason.
What it does not see: a coefficient in a formula, words, an exchange of two macros. The formulas of App. A are computed again below.
Mutations, each must fail: digit (a number of the text changed), extra (an uncovered number), values (a macro of values.tex changed), limit (the calculated step), blind (one forecast's miss), modes (one mode left out), meet (the derived meetings moved by 0.01), cite (an unused reference)"""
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
used = set(re.findall(r"\\([A-Z][A-Za-z]+|tab[a-z]+)\b", src.split("\\input{values.tex}")[1])); made = set(re.findall(r"\\newcommand\{\\(\w+)\}", val)); say(not made - used, f"every macro of values.tex is used {sorted(made - used) or ''}")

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
has("limit step in the text", "\\to1.895", "8/(C^2)'(0)=1.89506"); has("limits of F", "\\frac{4.564}{\\sqrt x}", "F\\to16x+4", ok="F − 16x → 4" in t and abs(math.pi * math.sqrt(4.2214 / 2) - 4.564) < 5e-4)
last = R[-1]; say(abs(float(last["F"]) - 16 * float(last["x"]) - 4) < 0.5, f"F - 16x - 4 at x = {last['x']}")
has("agreement of the two programs", "$1.3\\times10^{-5}$ at 20 arguments", ok="1.3×10⁻⁵ in F at 20 values" in t)
e = note("EVEN_SPACING.md"); has("range of k/n where F is compared", "from $0.05$ to $0.2$", "solutions 3 to 11 the computed"); has("crossings", "$D=44.4$", "$92.6$, for 10 and 11", ok="ten crossings lie at D 44.4 to 92.6" in e)
has("the fit and the law", "$0.11\\%$ against $0.14\\%$", "computed periods of solutions 3 to 11", "solutions 15 to 50", ok="0.14% for the law and 0.11% for the fit" in e and "periods of solutions 3 to 11" in e)
miss = [float(v.replace("−", "-")) for v in re.findall(r"\| \d+ \| \d+ \| ([−+][\d.]+) \| [−+]", e.split("**A blind test.**")[1].split("Neither wins")[0])]
if mut == "blind": miss[0] = 0.4
say(len(miss) == 10 and f"{math.sqrt(sum(v * v for v in miss) / 10):.2f}" == "0.14" and max(map(abs, miss)) == 0.27, f"root mean square of the ten misses {math.sqrt(sum(v * v for v in miss) / len(miss)):.3f}%")
has("where the law fails", "deviates by $2.0\\%$ for solution 11 at $k/n=0.5$", "by $12\\%$ for solution 5 at", "at $k/n\\le0.2$", "at $k/n=0.4$", "At $k/n=0.05$ the deviations", "15, 20, 30, 40 and 50", ok="solution 11 is off by 2.0% at k/n = 0.5, solution 5 by 12% at k/n = 1" in e)

# the derived periods
d = note("DERIVED_PERIOD.md"); has("orders", "42 to 60 orders for solutions 1 to 7"); L = rows("solver/inner_conv/data/large_d_series.csv"); top = {k: max(int(r["order"]) for r in L if r["solution"] == k) for k in "1234567"}; say(top == {"1": 60, "7": 42} | {k: 45 for k in "23456"}, f"orders {top}")
has("the second branch", "consistent with a square root there, and a second branch that we followed numerically joins the solution at this point. Where we could follow it, the second branch does not meet solutions 2 to 4", ok="Solution 1 merges with its own second branch" in note("SECOND_BRANCH.md") and "it does not meet solutions 2 to 4 anywhere the second branch is resolved" in note("SECOND_BRANCH.md")); has("residual", "$n^{-5.7}$ to $n^{-5.8}$, where $n^{-6}$ is", ok="as e^5.69 and e^5.83 for solution 1" in d); has("open rows", "$5\\times10^{-12}$, $3\\times10^{-12}$ and $1.1\\times10^{-6}$", ok="off by 3×10⁻¹² and 5×10⁻¹²" in d and "off by 1.1×10⁻⁶" in d)
has("singular point", "$D-2=-18.2932$", ok=L[0]["sing"] == "-18.2932"); has("arithmetic", "600-bit", ok="600-bit" in d); has("parts in 10^9", "the error is $4$ parts in $10^9$", ok="\\OffFour}{4\\times10^{-9}}" in val)

# the modes and the list
M = [r for r in rows("solver/inner_conv/data/mode_field.csv") if r["role"] == "spherical" and float(r["rate_re"]) > 1e-3 and abs(complex(float(r["rate_re"]), float(r["rate_im"])) - 1) > 1e-3]
if mut == "modes": M = M[:-1]
n = {k: sum(int(r["solution"]) == k for r in M) for k in range(1, 12)}; say(all(v == 2 * k - 1 for k, v in n.items()), f"growing modes {list(n.values())}")
say(all(any(int(r["solution"]) == k and abs(float(r["rate_re"]) - 2) < 1e-6 and abs(float(r["rate_im"])) < 1e-6 for r in M) for k in n), "the rate 2 in every solution"); say(all(abs(float(r["rate_im"])) > 1 or abs(float(r["rate_re"]) - 2) < 1e-6 for r in M), "all other modes swing")
import limit_next as LN  # noqa: E402
turn = [(LN.LEFT[k + 1] - LN.LEFT[k]).imag / (2 * math.pi) for k in range(1, 50)]; has(f"turns from solution to solution {min(turn):.3f} to {max(turn):.3f}", "$0.96$ to $1.00$ turns", ok=0.955 <= min(turn) and max(turn) < 1.005); o = note("OTHER_ZEROS.md"); has("search off the list", "$14\\%$ of its area", ok="None is confirmed" in o and "The rest, 14.3%, is not resolved" in o)
P_ = {}
for r in rows("solver/inner_conv/data/large_d_period_test.csv"): P_.setdefault(int(r["solution"]), []).append(float(r["D"]))
off_ = {(k, d): n for k in range(1, 8) for d in (4, 5, 6, 7, 8, 10, 12) for n in [min(P_[k], key=lambda t: abs(t - d))] if 1e-9 < abs(n - d) <= 0.13}
F_ = {r["id"]: " ".join(r["finding"].split()) for r in rows("findings.csv")}
has("the periods of the abstract", "with echoing periods from 3.45 to 15.01", ok=[f"{float(next(r['Delta'] for r in csv.DictReader(open(ROOT / 'hp/data/solutions_all_D.csv')) if (r['solution'], r['D'], r['best']) == (k, '4', '1'))):.2f}" for k in "14"] == ["3.45", "15.01"])
has("growing modes at D = 4", "Near $D=4$ we found three growing modes of solution 2, five of solution 3 and seven of solution 4", ok="Solution 2 has three growing spherical modes at D = 4.13125" in F_["F1158"] and "at least seven growing spherical modes at D = 4" in F_["F1331"] and "Solution 3 at D = 4 has at least five growing spherical modes" in F_["F1176"])
has("even steps", "for $D$ from 4 to 20", "is $\\LineFour\\%$ below", ok="go in even steps to 1.4%: 3.629 at D 4, 1.848 at 6, 0.685 at 10" in F_["F1243"] and "-15% at 4" in F_["F1243"])
has("literature", "A search of 782 works", ok=F_["F1114"].startswith("Of 782 works citing 26 papers") and "none reports a second echoing solution" in F_["F1114"])
low = [q for q in csv.DictReader((ROOT / "hp/data/solutions_all_D.csv").open(encoding="utf-8")) if q["solution"] in ("1", "2", "3", "4") and q["grade"] == "solved" and q["method"] != "fit"]
has("the light-ray coordinates at low D", "All results for solutions 2 and 3 below $D=4$ and the lowest points of solutions 1 to 4",
    ok=all(q["method"] == "RT" for q in low if q["solution"] in "23" and float(q["D"]) < 4) and all(min((q for q in low if q["solution"] == k), key=lambda q: float(q["D"]))["method"] == ("RT" if mut != "low" else "series") for k in "1234"))
has("averaged echo", "$0.07$ to $0.15$", "off by $2.6\\%$ to $3.3\\%$ for solutions 6 and 10 and by $0.4\\%$ for solution 20", "$5\\%$ to $14\\%$ too large", ok="to 0.07 to 0.15" in F_["F1265"] and "to 0.4% at solution 20 and 2.6 to 3.3%" in F_["F1266"] and "5 to 14% too large" in F_["F1266"]); has("known rates", "to $2\\times10^{-3}$, since smaller")
m_ = {int(r["solution"]): float(r["meeting_D"]) + (0.01 if mut == "meet" else 0) for r in rows("solver/inner_conv/data/large_d_rates_meet.csv")}; k_ = [k / (d - 2) for k, d in m_.items()]
has("meetings", "at $k/(D-2)$ between $0.116$ and $0.138$", ok=round(min(k_), 3) == 0.116 and max(k_) <= 0.138)
d_ = rows("solver/inner_conv/data/large_d_rates_direct.csv"); has("solves next to the meetings", "Numerical solutions close to the first two values confirm them", ok={r["solution"] for r in d_} == {"2", "3"} and all(abs(float(r["miss"])) < 1e-6 and (float(r["sq"]) > 0) == (float(r["D"]) > m_[int(r["solution"])]) for r in d_))
g_ = [(float(r["D"]), float(r["miss"])) for r in rows("solver/inner_conv/data/large_d_rates_gamma_test.csv") if r["terms"] == "60"]
has("derived exponent", "from $D=10$ up", "between $D=4$ and $5$", "Below $D=3.3$ it fails", ok=max(m for d, m in g_ if 3.3 <= d < 4) < 1e-4 and max(m for d, m in g_ if d < 3.3) > 1e-2)
has("collapses at D = 12", "at $D=12$ support", "within $0.6\\%$", ok="met within 0.6 %" in F_["F1157"] and "five periods within 0.1%" in F_["F1174"]); has("nonspherical perturbations", "at $D=10\\,000$ a scalar-type one", "below $D=3.973$", "on each of solutions 6 to 11", ok=[k for k in range(1, 12) if max(float(r["rate_re"]) for r in M if int(r["solution"]) == k) > 4] == list(range(6, 12)) and "below D 3.973" in F_["F1310"] and "+0.2067" in F_["F1205"] and "Tensor-type gravitational waves grow from solution 6 on" in note("MODES_6_7.md"))
has("no climbing solutions", "None branches off solutions 1 to 10", ok="solutions 1 to 7" in F_["F1202"] and "solutions 8, 9 or 10" in F_["F1227"])
l = note("LADDER_LAW.md"); has("counts of the list", "with harmonics to 13", "between 1 and 9 in", "every fifth from 55 to 100, 110 and", ok="none is missing between 1 and 9" in l)
T = sorted(int(r["solution"]) for r in rows("solver/inner_conv/data/ladder_law_solutions.csv")); say(T == list(range(1, 51)) + list(range(55, 101, 5)), "1 to 50 and every fifth to 100 are in the table"); H = rows("solver/inner_conv/data/ladder_inf_high.csv"); say(all(abs(float(r["number"]) - int(r["solution"])) < 0.01 for r in H), "the phase numbers of 110 and 125")
has("the second program", "solutions 1 to 11 again")
has("why the higher solutions differ", "drawn at $D=4.13$", "comes close to $\\pm1/\\sqrt2$", ok="metric function n/(n-1), scalar field linear in time" in F_["F1199"]); has("where the table takes a neighbor", "$k=3$ at $7.9$ in the row $D=8$ and $k=7$ at $10.1$ in the row $D=10$", ok=off_ == {(3, 8): 7.9, (7, 10): 10.1})
has("the count at finite D", "three periodic functions at the center and on the cone", ok="three free periodic functions and one number" in F_["F1303"]); has("false roots", "a residual at the level of rounding", ok="two roots at the floor were false" in F_["F1024"])
has("the second program's start", "found solutions 2 to 11 from $A$ and $\\omega$ rounded to four or five decimals", ok="four decimals (five for 8 to 11). The omega of solution 1 is not" in note("SECOND_PROGRAM.md")); has("the law's limit is open", "vanish as $k\\to\\infty$ is open", ok="is not decided by solutions up to 50" in F_["F1232"])
has("forecast of modes", "solutions 9 to 11", "gave the 11 pairs of solution 12 and 13 of the 14 pairs of solution 15", "two rates on the line", ok="gives the 11 pairs of solution 12" in F_["F1245"] and "the 14 of solution 15" in F_["F1245"] and "in place of one pair" in F_["F1246"]); has("cause of the meeting", "Without it the pair stays complex", ok="stay apart at D 18 to 28.5 when the outward-summed response of the metric is left out" in F_["F1286"])
has("forecast tops", "near $D=3.027$, $3.013$ and $3.008$", ok="tops of 4, 5 and 6 at D 3.027, 3.013 and 3.008" in F_["F1254"])
sys.path.insert(0, str(ROOT / "hp")); import delta_nodes  # noqa: E702,E402
n_ = {k: v["node"] for k, v in delta_nodes.rows().items()}; l_ = {k: min(float(r["D"]) for r in v if r["D"] != "inf") for k, v in n_.items()}
w_ = [(d, k) for r in rows("hp/data/solutions_all_D.csv") if (k := r["solution"]) in n_ and r["method"] == "Gundlach" and r["grade"] != "not resolved" and r["D"] != "inf" and float(r["D"]) >= l_[k] and (d := abs(float(r["Delta"]) - delta_nodes.period(n_[k], r["D"]))) > 1e-6]
has("withdrawn solves", "64 solutions of the first program for $k=4$ to 6", "up to $1.6\\times10^{-3}$, for", ok=len(w_) == 64 and {k for _, k in w_} == {"4", "5", "6"} and 1.5e-3 < max(w_)[0] < 1.6e-3)
has("published period", "\\Delta=3.445452402(3)")
# in the text for another reason than a result
FREE = {"$k/(D-2)\\le0.2$": "the range of tabblind, asserted by make_values.py", "from $\\LowEleven$ up for solution 11": "make_values.py", "up to $D=12$": "the last row of tabwhole", "remaining pair solution 15 has": "the count checked above", "where two truncations agree to $10^{-6}$": "asserted by make_values.py", "to $10^{-6}$ for 5 to 7": "the same", "at $D=10$ they are": "computed by make_values.py", "$D-2=1000$": "the end of Fig. 1", "one part in $10^8$": "the bar of the comparison, counted by make_values.py", "$\\OffTen$ at $D=10$": "tabderived has the row", "at $D=4.13$": "rt_modes.csv, D 4.13125, checked by make_values.py", "for 8 to 10 and by one for 11": "MODES_6_7.md", "$1\\%$": "the limit of the spread, large_d_period.py", "near number 50": "StepMid is the step from 45 to 50", "solutions 1 to 11 at $D=\\infty$": "the count checked above"}
for t in FREE: say(t in tex, f"in the text: {t}"); left = left.replace(t, " @ ")
left = re.sub(r"\\(cite|ref|eqref|label|file|includegraphics|begin|end|input)(\[[^]]*\])?\{[^}]*\}", " ", left); left = re.sub(r"\d+\\columnwidth|\\\\\[[^]]*\]", " ", left)
num = [x for x in re.findall(r"(?<![A-Za-z_\\{])\d[\d.,]*\d|\d\.\d+", left)]; say(not num, f"every number of two digits or more is covered {num or ''}")
cites = set(k.strip() for c in re.findall(r"\\cite\{([^}]*)\}", body) for k in c.split(",")); items = re.findall(r"\\bibitem\{([^}]*)\}", bib) + (["Unused2026"] if mut == "cite" else [])
say(cites == set(items) and len(items) == len(set(items)), f"every reference is cited and defined {sorted(cites ^ set(items)) or ''}")
print("PASS" if not bad else f"FAIL: {bad}"); sys.exit(bool(bad))
