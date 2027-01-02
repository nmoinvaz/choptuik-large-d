#!/usr/bin/env python3
"""check_paper.py [--mutate=NAME | --selftest]: the numbers printed in main.tex against the files of the repository, exit 1 on a miss.
--selftest runs the checks and then every mutation, and exits 1 if the checks fail or a mutation passes (two minutes). Any other option is an error.
The tables and most numbers come from values.tex (make_values.py --check) and the figures from plot_figures.py --check. Every other decimal number, and every whole one of two or more digits, must be covered by a check here or stand in FREE with its reason.
What it does not see: a coefficient in a formula, words, an exchange of two macros. The formulas of App. A are computed again below.
Mutations, each must fail: digit (a number of the text changed), steps (the largest step at D = 4 1% larger), waves (the fields of Fig. 1 with the wrong symmetry), eleven (the forecast for solution 6 1% larger), extra (an uncovered number), values (a macro of values.tex changed), limit (the calculated step), blind (one forecast's miss), modes (one mode left out), meet (the derived meetings moved by 0.01), map (one zero of the phase map left out), gaps (the gaps between the zeros at D = 4 10% larger), start (the run on the finest grid at D = 4 left out), copies (the two copies of Fig. 3 exchanged), pair (the sign of solution 5's leading complex pair on the finer grid turned), cite (an unused reference), edge (the misfit of Fig. 5 mirrored above number 4.5), lowest (the lowest pairs of Fig. 7 raised), below (the periods of Fig. 8 2% longer), threads (the third harmonic of the curves of Fig. 9 left out), bend (their frequencies 1% larger), partner (the shape for the zigzag at S_1 1% off), fold (one determinant of the map turned), held (the misfit at held period and shape turns three times as far), spiral (one computed frequency missing from the spiral), given (the forecast for solution 10 moved by 0.02 of a step), outside (the line of the spiral exchanged with the computed values), coarse (the misses of the line in place of those of the first values), terms (the series of resonances at a shape where its terms fall), slow (the slowest pairs of a test field raised by 0.03), steep (the scaling law steeper by a power 0.1), again (the misses of the seventh program doubled), walk6 (the periods between the accepted ones of solution 6 1% longer), cone (the test at the cone ten times larger for solution 6), return (the misses after a start with another period doubled), powers (another grid in place of fewer powers)"""
import cmath
import csv
import math
import re
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent; ROOT = HERE.parents[1]
MUTATIONS = ("digit", "steps", "waves", "eleven", "extra", "values", "limit", "blind", "modes", "meet", "map", "gaps", "start", "copies", "pair", "polar", "cite", "edge", "lowest", "below", "threads", "bend", "partner", "fold", "held", "spiral", "given", "outside", "coarse", "terms", "slow", "steep", "again", "walk6", "cone", "return", "powers")
if [a for a in sys.argv[1:] if a != "--selftest" and a not in [f"--mutate={m}" for m in MUTATIONS]] or len(sys.argv) > 2: sys.exit(f"usage: check_paper.py [--selftest | --mutate={'|'.join(MUTATIONS)}]")
if sys.argv[1:] == ["--selftest"]:
    miss = []
    for m in ("",) + MUTATIONS:
        run = subprocess.run([sys.executable, "-B", __file__] + ([f"--mutate={m}"] if m else []), capture_output=True, text=True); named = [l[6:60] for l in run.stdout.splitlines() if l.startswith("FAIL  ")]
        good = run.returncode == 1 and bool(named) if m else run.returncode == 0  # a crash also exits 1, but names no check
        miss += [] if good else [m or "the checks"]; print("ok   " if good else "FAIL ", f"{m} fails at: {'; '.join(named)}" if m else f"the checks, {'all pass' if good else named}", flush=True)
    sys.exit(print(f"{len(MUTATIONS)} mutations, {f'not as they should be: {miss}' if miss else 'each fails as it should: PASS'}") or bool(miss))
mut = next((a.split("=", 1)[1] for a in sys.argv[1:]), "")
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
used = set(re.findall(r"\\([A-Z][A-Za-z]+|tab[a-z]+)\b", src.split("\\input{values.tex}")[1])); made = set(re.findall(r"\\newcommand\{\\(\w+)\}", val)); say(not made - used, f"every macro of values.tex is used {sorted(made - used) or ''}"); say(len(made) > 30, f"{len(made)} macros in values.tex")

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
top_ = sorted((int(r["solution"]), float(r["omega"]) ** 2) for f in ("ladder_law_solutions.csv", "ladder_inf_high.csv") for r in rows(f"solver/inner_conv/data/{f}")); st_ = [(b - a) / (k - j) for (j, a), (k, b) in zip(top_, top_[1:])]
has("the last computed step of omega^2", "The last step is still $10\\%$ above it", "The steps of $\\omega^2$ shrink slowly", ok=f"{st_[-1] / g - 1:.2f}" == "0.10" and all(a > b for a, b in zip(st_, st_[1:])))
import ladder_law as ZZ  # noqa: E402
from scipy.optimize import brentq  # noqa: E402
k_ = brentq(lambda q: ZZ.action(q)[0].real, 0.0265, 0.0285, xtol=1e-9) * (1.01 if mut == "partner" else 1); far_zigzag = 2 * math.pi / abs(ZZ.action(k_)[0].imag)
has("the step if the zigzag at S_1 sends a perturbation", "at large $k$ it would outweigh the second and make the limit $1.932$", "the step of $\\omega^2$ at $D=\\infty$ would be $1.932$", ok=abs(ZZ.action(k_)[0].real) < 1e-6 and f"{far_zigzag:.3f}" == "1.932")
held_ = [(abs(float(r["turns_of_g_over_tail"])) * (3 if mut == "held" else 1), abs(float(r["turns_of_zigzag_over_tail"])), float(r["k"])) for r in rows("solver/inner_conv/data/ladder_law_partner.csv") if float(r["from_omega"]) >= 8 and float(r["to_omega"]) <= 16]
has("no perturbation from S_1 with period and shape held: the misfit turns by at most 0.19, with one from there by at least 0.38", "Computations at given period and shape show no sign of it, for $\\omega$ from 8 to 16 and shapes outside the range of the solutions", ok=len(held_) == 17 and max(q[0] for q in held_) < 0.19 and min(q[1] for q in held_) > 0.38 and min(q[2] for q in held_) > max(float(r["k"]) for r in rows("solver/inner_conv/data/ladder_law_states.csv")))
fold_ = [r["det"] for f in ("map", "grid") for r in rows(f"solver/inner_conv/data/miss_fold_{f}.csv") if f == "map" or 2.5 <= float(r["omega"]) <= 6]; fold_[0] = "-1" if mut == "fold" else fold_[0]; other_ = rows("solver/inner_conv/data/miss_fold_tongues.csv")
has("the other choices of the higher harmonics", "we found no fold of it, at which a second choice would branch off", "has $A=0$ and the frequency $\\omega_k/3$, and another branch starts there (computed for solutions 1 to 3)", ok=len(fold_) > 2000 and set(fold_) == {"1"} and {r["solution"] for r in other_ if r["m"] == "3"} == set("123"))
has("limit step in the text", "\\to1.895", "8/(C^2)'(0)=1.89506"); has("limits of F", "\\frac{4.564}{\\sqrt x}", "F\\to16x+4", ok="F − 16x → 4" in t and abs(math.pi * math.sqrt(4.2214 / 2) - 4.564) < 5e-4)
last = R[-1]; say(abs(float(last["F"]) - 16 * float(last["x"]) - 4) < 0.5, f"F - 16x - 4 at x = {last['x']}")
has("agreement of the two programs", "$1.3\\times10^{-5}$ at 20 arguments", ok="1.3×10⁻⁵ in F at 20 values" in t)
e = note("EVEN_SPACING.md"); has("range of k/n where F is compared", "Solutions 3 to 11 lie below $F$ by $\\FbelowLow\\%$ to $\\FbelowHigh\\%$"); has("crossings", "Between $D=44$ and $93$ the periods of neighboring solutions cross", "For the first \\Nfin{} this happens between $D=44$ and $93$", ok="ten crossings lie at D 44.4 to 92.6" in e)
has("the fit and the law", "performs equally well", "computed periods of solutions 3 to 11", "A fit in the same variables to solutions 3 to 11 predicts them equally well", ok="0.14% for the law and 0.11% for the fit" in e and "periods of solutions 3 to 11" in e)
miss = [float(v.replace("−", "-")) for v in re.findall(r"\| \d+ \| \d+ \| ([−+][\d.]+) \| [−+]", e.split("**A blind test.**")[1].split("Neither wins")[0])]
if mut == "blind": miss[0] = 0.4
say(len(miss) == 10 and f"{math.sqrt(sum(v * v for v in miss) / 10):.2f}" == "0.14" and max(map(abs, miss)) == 0.27, f"root mean square of the ten misses {math.sqrt(sum(v * v for v in miss) / len(miss)):.3f}%")
has("where the law fails", "to $12\\%$ for solution 5 at $k/n=1$", "all at $k/(D-2)\\le0.2$", ok="solution 11 is off by 2.0% at k/n = 0.5, solution 5 by 12% at k/n = 1" in e)

# the derived periods
d = note("DERIVED_PERIOD.md"); has("orders", "42 to 60 orders for solutions 1 to 7"); L = rows("solver/inner_conv/data/large_d_series.csv"); top = {k: max(int(r["order"]) for r in L if r["solution"] == k) for k in "1234567"}; say(top == {"1": 60, "7": 42} | {k: 45 for k in "23456"}, f"orders {top}")
has("the second branch", "where two solutions of the equations meet. We followed the second one numerically", "consistent with a square root", ok="Solution 1 merges with its own second branch" in note("SECOND_BRANCH.md")); has("residual", "$n^{-5.7}$ to $n^{-5.8}$, where $n^{-6}$ is", ok="as e^5.69 and e^5.83 for solution 1" in d); has("open rows", "deviate by at most $1.1\\times10^{-6}$", ok="off by 3×10⁻¹² and 5×10⁻¹²" in d and "off by 1.1×10⁻⁶" in d)
has("singular point", "$D-2=-18.2932$", ok=L[0]["sing"] == "-18.2932")

# the modes and the list
M = [r for r in rows("solver/inner_conv/data/mode_field.csv") if r["role"] == "spherical" and float(r["rate_re"]) > 1e-3 and abs(complex(float(r["rate_re"]), float(r["rate_im"])) - 1) > 1e-3]
if mut == "modes": M = M[:-1]
n = {k: sum(int(r["solution"]) == k for r in M) for k in range(1, 12)}; say(all(v == 2 * k - 1 for k, v in n.items()), f"growing modes {list(n.values())}"); pair_ = {k: min(float(r["rate_re"]) for r in M if int(r["solution"]) == k and abs(float(r["rate_im"])) > 1e-6) * (1.1 if mut == "lowest" else 1) - 2 for k in range(2, 12)}
has("the lowest pairs of Fig. 7", "The lowest pairs lie just above zero, from $0.21$ for solution 2 to $0.05$ for solution~\\Nmodes", ok=f"{pair_[2]:.2f} {pair_[11]:.2f}" == "0.21 0.05" and all(pair_[k] > pair_[k + 1] > 0 for k in range(2, 11)))
say(all(any(int(r["solution"]) == k and abs(float(r["rate_re"]) - 2) < 1e-6 and abs(float(r["rate_im"])) < 1e-6 for r in M) for k in n), "the rate 2 in every solution"); say(all(abs(float(r["rate_im"])) > 1 or abs(float(r["rate_re"]) - 2) < 1e-6 for r in M), "all other modes swing")
import limit_next as LN  # noqa: E402
turn = [(LN.LEFT[k + 1] - LN.LEFT[k]).imag / (2 * math.pi) for k in range(1, 50)]; has(f"turns from solution to solution {min(turn):.3f} to {max(turn):.3f}", "by about one turn from each", ok=0.955 <= min(turn) and max(turn) < 1.005); high = [(int(r["solution"]), float(r["number"])) for f in ("ladder_law_numbers", "ladder_inf_high") for r in rows(f"solver/inner_conv/data/{f}.csv") if int(r["solution"]) > 50]; has("numbers above 50", "Up to $k=\\Nallto$ we found no other solution between them", "Up to $k=\\Nallto$ we found no solution between the computed ones", "From the same phase their numbers are integers within $0.004$", ok=len(high) == 12 and 0.003 < max(abs(k - v) for k, v in high) < 0.004); o = note("OTHER_ZEROS.md"); has("search off the list", "$14\\%$ of its area", ok="None is confirmed" in o and "The rest, 14.3%, is not resolved" in o)
P_ = {}
for r in rows("solver/inner_conv/data/large_d_period_test.csv"): P_.setdefault(int(r["solution"]), []).append(float(r["D"]))
F_ = {r["id"]: " ".join(r["finding"].split()) for r in rows("findings.csv")}
has("six solutions at D = 4 and how many at D = infinity", "six members in four dimensions and \\Ninf{} in infinite dimension", "We found six solutions in four dimensions", "shows the field at the center of the six DSS solutions that we computed in four dimensions", ok=len({r["solution"] for r in csv.DictReader(open(ROOT / "paper/family/solutions_all_D.csv")) if (r["D"], r["best"], r["grade"]) == ("4", "1", "solved")}) == 6 and [f"{float(next(r['Delta'] for r in csv.DictReader(open(ROOT / 'paper/family/solutions_all_D.csv')) if (r['solution'], r['D'], r['best']) == (k, '4', '1'))):.2f}" for k in "16"] == ["3.45", "22.39"])
has("growing modes at D = 4", "In four dimensions solution 2 has three, solution 3 has five, and each further solution has two more", "For solution 6 at $D=4$ two grids agree to $10^{-9}$", "Program 2 gives the same rates for solutions 2 to 4", "In four dimensions all growing rates of solutions 2 to 6 are real", ok="Solution 2 has three growing spherical modes at D = 4.13125" in F_["F1158"] and "at least seven growing spherical modes at D = 4" in F_["F1331"] and "Solution 3 at D = 4 has at least five growing spherical modes" in F_["F1176"] and "So solutions 2 to 5 have 3, 5, 7 and 9 growing modes at D 4" in F_["F1408"])
one_ = sorted((float(r["D"]), float(r["Delta"])) for r in csv.DictReader(open(ROOT / "paper/family/solutions_all_D.csv")) if (r["solution"], r["best"], r["grade"]) == ("1", "1", "solved") and r["method"] != "fit" and r["D"] != "inf" and float(r["D"]) < 3.01); has("toward three dimensions", "computed Choptuik's solution for dimensions from 3.05 to 5.5", "whose data end at $D=3.05$", "We see no sign of this down to $D=3.0000056$. The period passes a minimum of $1.917$ near $D=3.001$ and rises again, to $2.97$ at the lowest $D$", ok=f"{min(v for _, v in one_):.3f} {min(one_, key=lambda t: t[1])[0]:.3f} {one_[0][1]:.2f} {one_[0][0]:.7f}" == "1.917 3.001 2.97 3.0000056"); has("solution 1 near D = 3", "Not shown: $D>1000$, and $D<3.01$, where the period of solution 1 passes a minimum and rises again", ok=sum(r["D"] != "inf" and float(r["D"]) > 1002 for r in csv.DictReader(open(ROOT / "paper/family/solutions_all_D.csv"))) > 10 and one_[0][1] > 1.5 * min(v for _, v in one_) < 1.5 * one_[-1][1] and "3.01 <= d <= 1002" in (HERE / "plot_figures.py").read_text(encoding="utf-8"))
far_ = sorted((3 / (float(r["D"]) - 2), float(r["Delta"]) * math.sqrt(float(r["D"]) - 2)) for r in csv.DictReader(open(ROOT / "paper/family/solutions_all_D.csv")) if (r["solution"], r["best"], r["grade"]) == ("3", "1", "solved") and r["method"] != "fit" and r["D"] != "inf" and 3 / (float(r["D"]) - 2) > 1.1); top_3 = max(far_, key=lambda q: q[1])
def below(k, x0=0.3):
    """(every computed period of solution k at k/(D-2) >= x0 lies more than 1% below its line of Fig. 8, percent below at the last dot)"""
    q = {float(r["D"]): float(r["Delta"]) * (1.02 if mut == "below" else 1) for r in csv.DictReader(open(ROOT / "paper/family/solutions_all_D.csv")) if (r["solution"], r["best"], r["grade"]) == (str(k), "1", "solved") and r["method"] != "fit" and r["D"] != "inf" and float(r["D"]) > 2 and 0.018 <= k / (float(r["D"]) - 2) <= 1.2}
    L = LN.periods(k, sorted(q)); off = sorted((k / (d - 2), 100 * (v / L[d] - 1)) for d, v in q.items())
    return all(o < -1 for x, o in off if x >= x0), round(-off[-1][1])


has("where solutions 3 and 5 leave their lines in Fig. 8 (solution 10 must fail the same test)", "From $k/(D-2)=0.3$ on, the periods of solutions 3 and 5 lie more than $1\\%$ below their lines, at the right end $28\\%$ and $13\\%$", ok=below(3) == (True, 28) and below(5) == (True, 13) and not below(10)[0])
has("the periods left out of the figure of the scaling law", "Further right, not shown, the height of solution 3 levels off and falls while $F$ rises", ok=1.5 < top_3[0] < far_[-1][0] and far_[-1][1] < 0.9 * top_3[1])
has("even steps", "At a fixed $D$ between 4 and 20 the periods from solution 2 on are nearly equally spaced", ok="go in even steps to 1.4%: 3.629 at D 4, 1.848 at 6, 0.685 at 10" in F_["F1243"])
has("literature", "In the literature we found only the first", ok=F_["F1114"].startswith("Of 782 works citing 26 papers") and "none reports a second echoing solution" in F_["F1114"])
has("known rates", "reproduces the two known rates 0 and 1 (Appendix~\\ref{app:tables}) to $2\\times10^{-3}$")
m_ = {int(r["solution"]): float(r["meeting_D"]) + (0.01 if mut == "meet" else 0) for r in rows("solver/inner_conv/data/large_d_rates_meet.csv")}; k_ = [k / (d - 2) for k, d in m_.items()]
has("meetings", "In between we followed the slowest pair. It meets on the real axis and splits, and the count stays the same", ok=all(re.search(rf"{k} & [^&]* & \${d:.{3 if k < 6 else 1}f}\$", val) for k, d in m_.items() if k < 7) and round(min(k_), 3) == 0.116 and max(k_) <= 0.138)
has("collapses at D = 12", "In twelve dimensions each of the three growing modes of solution 2, excited alone, has the predicted amplitude after half a period, within $0.6\\%$", ok="met within 0.6 %" in F_["F1157"] and "five periods within 0.1%" in F_["F1174"])
has("no climbing solutions", "We found none that branches off solutions 1 to 10", ok="solutions 1 to 7" in F_["F1202"] and "solutions 8, 9 or 10" in F_["F1227"])
l = note("LADDER_LAW.md"); has("counts of the list", "none is missing between 1 and 9", "the first \\Nallto{} and some up to \\Ntop{}", ok="none is missing between 1 and 9" in l)
T = sorted(int(r["solution"]) for r in rows("solver/inner_conv/data/ladder_law_solutions.csv")); say(T == list(range(1, 51)) + list(range(55, 101, 5)), "1 to 50 and every fifth to 100 are in the table"); H = rows("solver/inner_conv/data/ladder_inf_high.csv"); say(all(abs(float(r["number"]) - int(r["solution"])) < 0.01 for r in H), "the phase numbers of 110 and 125")
has("the second program", "solutions 1 to 11 again")
g_ = {(float(r["ln_size"]), float(r["number"])): complex(float(r["g_re"]), float(r["g_im"])) for r in rows("solver/inner_conv/data/miss_map.csv")}; y_, x_ = (sorted({k[i] for k in g_}) for i in (0, 1))
around = lambda a, b, u, v: round(sum(cmath.phase(q / w) for w, q in zip([g_[a, u], g_[a, v], g_[b, v], g_[b, u]], [g_[a, v], g_[b, v], g_[b, u], g_[a, u]])) / 2 / math.pi); cells = [(a, b, u, v) for a, b in zip(y_, y_[1:]) for u, v in zip(x_, x_[1:])]
zero = [(u + v) / 2 for a, b, u, v in cells if around(a, b, u, v)]
if mut == "edge": g_ = {k: v.conjugate() if k[1] > 4.5 else v for k, v in g_.items()}
sense = {around(*q) for q in cells} - {0}
edge_ = [g_[a, x_[0]] for a in y_] + [g_[y_[-1], u] for u in x_[1:]] + [g_[a, x_[-1]] for a in y_[-2::-1]] + [g_[y_[0], u] for u in x_[-2:0:-1]]; far_zero = [u for u in x_ if all(abs(u - k) > 0.2 for k in range(1, 6))]; size_ = {u: sorted(abs(g_[a, u]) for a in y_) for u in x_}
say(round(abs(sum(cmath.phase(q / w) for w, q in zip(edge_, edge_[1:] + edge_[:1])) / 2 / math.pi)) == 5, "the misfit turns five times along the edge of the map")
has("the least misfit farther than 0.2 from the five solutions", "Away from the five solutions of Fig.~\\ref{fig:separate} the misfit stays above $0.3$ of its median size", ok=0.3 < min(size_[u][0] / size_[u][len(y_) // 2] for u in far_zero) < 0.4)
has("the misfit", "Around each of them the arrow turns once, always in the same sense", "Its turns along the edge of the computed part count the solutions inside: five, solutions 1 to 5", ok=len(zero) == (4 if mut == "map" else 5) and len(sense) == 1 and all(abs(z - k) < 0.05 for k, z in enumerate(sorted(zero), 1)))
has("the count at finite D", "fixed by one periodic function, $Y$ at the center. Near the light cone it is fixed by two", ok="three free periodic functions and one number" in F_["F1303"]); has("false roots", "a residual at rounding level", ok="two roots at the floor were false" in F_["F1024"])
has("the second program's start", "from $A$ and $\\omega$ rounded to four or five decimals for 2 to 11", ok="four decimals (five for 8 to 11). The omega of solution 1 is not" in note("SECOND_PROGRAM.md")); has("the law's limit is open", "vanish as $k\\to\\infty$ is open", ok="is not decided by solutions up to 50" in F_["F1232"])
sys.path.insert(0, str(ROOT / "hp")); import delta_nodes  # noqa: E702,E402
n_ = {k: v["node"] for k, v in delta_nodes.rows().items()}; l_ = {k: min(float(r["D"]) for r in v if r["D"] != "inf") for k, v in n_.items()}
w_ = [(d, k) for r in rows("paper/family/solutions_all_D.csv") if (k := r["solution"]) in n_ and r["method"] == "Gundlach" and r["grade"] != "not resolved" and r["D"] != "inf" and float(r["D"]) >= l_[k] and (d := abs(float(r["Delta"]) - delta_nodes.period(n_[k], r["D"]))) > 1e-6]
all5 = {(r["D"], r["method"]): r for r in rows("paper/family/solutions_all_D.csv") if r["solution"] == "5"}
off5 = {D: abs(float(r["Delta"]) - float(all5[D, "flow"]["Delta"])) for (D, m), r in all5.items() if m == "RT" and r["grade"] == "preliminary" and (D, "flow") in all5}
has("withdrawn solves", "We leave out 68 further computations with too few harmonics or points in time. All of these pairs have a converged solution as well; the 68 deviate from it by up to $1.6\\times10^{-3}$", ok=len(w_) + len(off5) == 68 and 1.5e-3 < max(w_)[0] < 1.6e-3 and max(off5.values()) < 1.05e-4)
CW = {}
for q in rows("solver/newmath/cone_waves.csv"):
    if q["source"] == "flow": CW.setdefault(q["solution"], []).append(abs(float(q["rate"])))
FF = subprocess.run([sys.executable, "-B", str(ROOT / "solver/newmath/family_fields.py"), "--check"] + (["--mutate=sign"] if mut == "waves" else []), capture_output=True); has("the six fields of Fig. 2", "In the second half it does the same with the opposite sign", "Higher solutions have longer periods, and their field reaches larger values", ok=FF.returncode == 0)
GF = [r for r in rows("solver/newmath/growth_flow.csv") if r["solution"] == "6" and r["D"] == "4" and abs(float(r["phase"])) < 1e-6 and float(r["rate"]) > 1e-7]; G6 = {s: sorted(float(r["rate"]) for r in GF if r["state"] == s)[1:] for s in ("s6_4_G2", "s6_4_G3")}; FC = [float(r["forecast"]) * (1.01 if mut == "eleven" else 1) for r in rows("solver/newmath/growth_flow_forecast.csv")]
CO, T1 = {}, next(float(r["Delta"]) for r in rows("paper/family/solutions_all_D.csv") if r["solution"] == "1" and r["D"] == "4" and r["best"] == "1")   # the three runs of Fig. 3, top: time in periods, field at the center, largest 2m/r
for r in rows("solver/newmath/threshold_copies.csv"): CO.setdefault({"more": "less", "less": "more"}.get(r["copy"], r["copy"]) if mut == "copies" else r["copy"], []).append((float(r["tau"]) / T1, float(r["center"]), float(r["gravity"])))
hump = [b[0] for a, b, c in zip(CO["solution"], CO["solution"][1:], CO["solution"][2:]) if a[2] < b[2] >= c[2]]; cross = lambda p, v: [a + (v - x) / (y - x) * (b - a) for (a, x), (b, y) in zip(p, p[1:]) if (x - v) * (y - v) < 0][:2]
wide = [b - a for a, b in (cross(p, 0.9 * max(v for _, v in p)) for p in ([(t, v) for t, v, _ in CO["solution"] if t < 0.5], [(float(r["time"]) / T1, float(r["field"])) for r in rows("solver/newmath/family_fields.csv") if r["solution"] == "1" and float(r["time"]) < T1 / 2]))]
has("the two copies that leave solution 1", "with a little more field gravity grows until a black hole forms, with a little less the field disperses and gravity fades", "with one hump for each half period", "with rounder peaks than in Fig.~\\ref{fig:six}", ok=CO["more"][-1][2] > 0.8 and CO["less"][-1][2] < 1e-3 and abs(CO["less"][-1][1]) < 0.1 and len(hump) == 3 and all(abs(b - a - 0.5) < 0.03 for a, b in zip(hump, hump[1:])) and wide[0] > 1.3 * wide[1])
has("the eleven modes of solution 6", "Before we computed the eleven rates of solution 6, a rule read off from solutions 3 to 5 gave them within $0.4\\%$", ok=all(len(v) == 11 for v in G6.values()) and max(abs(a - b) for a, b in zip(*G6.values())) < 1.1e-9 and 0.0035 < max(abs(a / b - 1) for a, b in zip(FC, G6["s6_4_G3"], strict=True)) < 0.0045)
LC = {r["state"]: float(r["rate"]) for r in rows("solver/newmath/growth_flow.csv") if r["D"] == "4" and int(r["rank"]) >= 2 * int(r["solution"]) and float(r["rate"]) > 0.005 and abs(float(r["phase"])) < 1e-6}; PAIR = {(r["state"], round(float(r["rate"]), 4)) for r in rows("solver/newmath/growth_flow.csv") if r["D"] == "4" and r["solution"] in "56" and float(r["rate"]) > 0.005 and float(r["phase"]) > 1e-6}
q_ = note("FAMILY_REFEREE.md"); fall_ = [[float(a) * 10.0 ** -int(b.translate(str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹", "0123456789"))) for a, b in re.findall(r"([\d.]+)×10⁻([⁰¹²³⁴⁵⁶⁷⁸⁹]+)", m)] for m in [l for l in (ROOT / "notes/FAMILY_REFEREE.md").read_text(encoding="utf-8").split("**Closing at D = 4.**")[1].splitlines() if re.match(r"\| [1-6] \|", l)][:6]]; has("the six solutions evolved by a separate program", "The seventh also evolves the six solutions piece by piece over half a period", "On finer grids the median miss falls for all six, for solution 6 from $1.3\\times10^{-6}$ to $1.0\\times10^{-11}$, and its largest miss from $2.1\\times10^{-3}$ to $7.4\\times10^{-7}$. If the half period is made $10^{-3}$ too long, its median stays at $4.6\\times10^{-5}$", "and the seventh for 1 to 5", ok="| 6 | 1.3×10⁻⁶ | 1.6×10⁻⁸ | 1.3×10⁻¹⁰ | 1.0×10⁻¹¹ |" in q_ and len(fall_) == 6 and all(len(v) > 1 and v == sorted(v, reverse=True) for v in fall_) and "for solution 6 from 2.1×10⁻³ at N = 12 to 7.4×10⁻⁷ at N = 24" in q_ and "half period 10⁻³ too long the median of solution 6 stays at 6.4×10⁻⁵ and 4.6×10⁻⁵ on every grid" in q_ and "gives the growth rates of Table V to all printed digits" in q_)
aim = " ".join((ROOT / "notes/AIM_TUNE.md").read_text(encoding="utf-8").split()) if (ROOT / "notes/AIM_TUNE.md").exists() else ""; has("collapses that go from solution 2 to solution 1", "four such collapses leave it within two half periods and follow Choptuik's for more than ten", "Four collapses that start near solution 2, with only one parameter tuned, follow solution 1 for 11 to 15 half periods. The difference between two runs, one on each side of the threshold, then grows by a factor of $13.3$ in each half period", ok="| 0 to 2 half echoes |" in aim and "| half echoes on it before the bracket runs out, J ≥ 80 | 11 to 15 | |" in aim and "| 13.32 to 13.36 | 13.31 |" in aim and "It does so for all four starts" in aim)
fr_ = lambda k, x: [(float(r["growth"]), abs(float(r["im"]))) for f in ("mode_rule_family.csv", "mode_rule_family_1.csv") for r in rows(f"solver/newmath/{f}") if r["solution"] == str(k) and float(r["s"]) == x]
has("the slowly decaying pair that ends on 0 and -1", "the two rates become real, and one ends at 0, the other at $-1$, as we computed for solutions 1 to 6", "The rates 0 and $-1$ hold for every solution; that they come from one pair was computed for 1 to 6", ok=all(any(1.6 < g < 1.85 and 0.01 < i < 0.1 for g, i in fr_(k, 0)) and all(any(abs(g - v) < 0.01 and i < 0.01 for g, i in fr_(k, 1)) for v in (1, 2)) for k in range(1, 7)))
has("the boundary on the light cone", "holds the past light cone fixed at its boundary. The shift of time then does not appear", ok="none of the three maps has one" in note("CASCADE.md") and "a shift of t* moves the light cone" in note("MODE_COUNT.md")); big = {(int(r["solution"]), r["N"]): float(r["largest_2m_over_r"]) for r in rows("solver/newmath/largest_gravity.csv")}; has("largest 2m/r", "a trapped surface inside the past light cone: $2m/r$ is at most $0.550$ there", ok=sorted({k for k, _ in big}) == [1, 2, 3, 4, 5, 6] and all(f"{v:.3f}" == "0.533" for (k, _), v in big.items() if k == 1) and all(0.5465 < v < 0.5505 for (k, _), v in big.items() if k > 1))
ray = {r["solution"]: 1 + float(r["exponent"]) for r in rows("solver/newmath/flow_period_cone.csv") if r["D"] == "4"}; lead_ = {st: max(float(r["rate"]) for r in rows("solver/newmath/growth_flow.csv") if r["state"] == st and 0.01 < abs(float(r["phase"])) < 3.14) * (-1 if mut == "pair" and st == "s5_4_G3" else 1) for st in ("s5_4_G2", "s6_4_G2", "s5_4_G3", "s6_4_G3")}; cut_ = {st: f"{(1 - v) * ray[st[1]]:.1f}" for st, v in lead_.items()}
has("rough perturbations", "for $s$ up to $1/a$: $1.63$, $2.95$, $4.30$, $5.70$, $7.10$ and $8.50$ for solutions 1 to 6", "On the finer grid that of solution 5 no longer grows", "for both solutions they follow the formula with $s=6.5$ on one grid and $7.1$ on a finer one", ok=[v > 0 for v in lead_.values()] == [True, True, False, True] and [f"{ray[k]:.2f}" for k in "123456"] == ["1.63", "2.95", "4.30", "5.70", "7.10", "8.50"] and list(ray.values()) == sorted(ray.values()) and all(abs(ray[k] * LC[st] - 1) < 2e-3 for k, st in (("1", "s1_4"), ("6", "s6_4_G3"))) and list(cut_.values()) == ["6.5", "6.5", "7.1", "7.1"])
gam = {float(r["D"]): (abs(float(r["diff"])), float(r["unc_abs"]), float(r["ours"])) for r in rows("hp/data/gamma_published_compare.csv") if r["published_ref"] == "Bland2005" and r["quantity"] == "gamma"}
has("earlier exponents", "within their errors of about $1\\%$", ok=all(gam[d][0] <= gam[d][1] and 0.005 < gam[d][1] / gam[d][2] < 0.0115 and f"& ${gam[d][2]:.5f}$ " in val for d in (4, 5, 6, 7, 10, 12)))
SL = subprocess.run([sys.executable, "-B", str(ROOT / "solver/inner_conv/step_limit.py"), "--check"], capture_output=True, text=True); med = [f"{float(x):.2f}" for x in re.findall(r"median (\d\.\d+), mean", SL.stdout)]
has("the step extrapolated without its limit", "extrapolates the computed steps to $1.97$. We tested it on two artificial sequences with the limit $1.895$: it gives $1.97$ and $2.02$", "A fit to the computed steps alone is compatible with the limit", ok=SL.returncode == 0 and med[-1] == "1.97" and sorted(med[-3:-1]) == ["1.97", "2.02"])
five_ = [[float(x.replace("−", "-")) for x in re.findall(r"^\| ([\d.]+) \| ([\d.]+) \| ([\d.]+) \| [−+]", l)[0]] for l in (ROOT / "notes/FLOW_PERIOD.md").read_text(encoding="utf-8").split("**Independent periods.**")[1].split("**A smooth curve.**")[0].splitlines() if re.match(r"\| [\d.]+ \|", l)]; six_ = [(float(r["D"]), abs(float(r["new_minus_stored"]))) for r in rows("solver/newmath/flow67_periods.csv") if r["solution"] == "6" and r["stored_method"] == "pieces" and float(r["D"]) <= 8]
steps_ = [float(v) for v in re.search(r"^STEPS = \(([^)]*)\)", (HERE / "plot_figures.py").read_text(encoding="utf-8"), re.M)[1].split(",")]
has("the steps of Fig. 1", "inside the past light cone, in steps of 0.25", ok=all(abs(b - a - 0.25) < 1e-12 for a, b in zip(steps_, steps_[1:])))
CU, OM = {}, {int(r["solution"]): (float(r["omega"]), float(r["A"])) for r in rows("solver/inner_conv/data/ladder_law_solutions.csv") if int(r["solution"]) < 12}   # the curves of Fig. 9: harmonics at the center, omega and A
for r in rows("solver/inner_conv/data/ladder_law_shapes.csv"):
    if int(r["solution"]) < 12: CU.setdefault(int(r["solution"]), {})[int(r["harmonic"])] = float(r["kappa_t_over_omega_cosine_coefficient"])
unit_ = max(abs(CU[k][1] * w / (math.sqrt(2) * a) - 1) for k, (w, a) in OM.items())
if mut == "threads": [CU[k].pop(3) for k in CU]
if mut == "bend": OM = {k: (1.01 * w, a) for k, (w, a) in OM.items()}


def rest(k, v, n=200):
    """the coordinates of the curve's end seen from the phase v, along and across: half a period by Simpson's rule, the others by similarity"""
    w = OM[k][0]; h = math.pi / w / n; q = math.exp(-math.pi / w); f = [(math.exp(-i * h), -sum(c * math.sin(m * (v + w * i * h)) / m for m, c in CU[k].items())) for i in range(n + 1)]
    return tuple(h / 3 * sum((1 if i in (0, n) else 4 if i % 2 else 2) * t * g(p) for i, (t, p) in enumerate(f)) / (1 + sign * q) for g, sign in ((math.cosh, -1), (math.sinh, 1)))


def apart(p, line_): return min(math.hypot(p[0] - a - s * (c - a), p[1] - b - s * (d - b)) for (a, b), (c, d) in zip(line_, line_[1:]) for s in [min(1, max(0, ((p[0] - a) * (c - a) + (p[1] - b) * (d - b)) / ((c - a) ** 2 + (d - b) ** 2)))])


pic = (HERE / "curves.svg").read_text(encoding="utf-8"); threads = dict(zip(range(11, 0, -1), [[tuple(map(float, q.split(","))) for q in t.split()] for t in re.findall(r'<polyline[^>]* points="([^"]*)"', pic)], strict=True)); cx_, cy_ = map(float, re.search(r'<circle cx="([\d.]+)" cy="([\d.]+)" r="3.4"', pic).groups()); tall = float(re.search(r"^STRETCH = ([\d.]+)", (HERE / "plot_figures.py").read_text(encoding="utf-8"), re.M)[1]); far_ = 0
for k, t in threads.items():
    wide_ = (cx_ - t[0][0]) / rest(k, -0.44 * math.pi)[0]
    for j in range(13): v = (j / 4 - 0.44) * math.pi; a, b = rest(k, v); s_ = wide_ * math.exp(-j * math.pi / 4 / OM[k][0]); far_ = max(far_, apart((cx_ - s_ * a, cy_ - tall * s_ * b), t))
turn_ = {k: [b[1] for a, b, c in zip(threads[k], threads[k][1:], threads[k][2:]) if (b[1] - a[1]) * (c[1] - b[1]) < 0][:3] for k in (1, 11)}; bend_ = {k: f"{abs((a - b) / (b - c)):.2f} {math.exp(math.pi / OM[k][0]):.2f}" for k, (a, b, c) in turn_.items()}   # the height from one turning point to the next, two in a row
say(far_ < 0.1, f"the curves of Fig. 9 are those of the stored harmonics, within {far_:.3f} of a pixel")
has("from bend to bend of Fig. 9", "$e^{\\Delta/2}$ times smaller than the last ($2.27$ for solution 1, $1.63$ for 11)", ok=bend_ == {1: "2.27 2.27", 11: "1.63 1.63"})
has("which solutions Fig. 9 shows", "shows solutions 1 to 11 as such curves at $r=0$", ok=sorted(threads) == list(range(1, 12)))
pic = (HERE / "spiral.svg").read_text(encoding="utf-8"); mark = [(float(x), float(y), r == "4.4") for x, y, r in re.findall(r'<circle cx="([\d.]+)" cy="([\d.]+)" r="(3.9|4.4)"', pic) if float(x) < 230]; hub = re.search(r'<circle cx="([\d.]+)" cy="([\d.]+)" r="([\d.]+)" fill="none"', pic); hx, hy, px = (float(v) for v in hub.groups()); px /= 20; TA = rows("solver/inner_conv/data/tail_resonances.csv"); TR = [r for r in TA if float(r["omega"]) <= 28]
if mut == "spiral": mark = mark[:-3] + mark[-2:]
way = [tuple(map(float, q.split(","))) for q in max(re.findall(r'<polyline[^>]* points="([^"]*)"', pic), key=len).split()]; spot = lambda r, s: (hx + px * float(r["re_" + s]), hy - px * float(r["im_" + s]))
say(len(mark) == len(TR) and all(any(math.dist(spot(r, "computed"), m[:2]) < 0.15 and m[2] == (r["derived_first"] == "yes") for m in mark) and apart(spot(r, "derived"), way) < 0.1 for r in TR) and all(float(r["miss"]) < float(r["error_derived"]) for r in TR) and all(float(r["miss"]) < float(r["error_derived"]) + math.hypot(float(r["error_computed_S"]), float(r["error_computed_radius"])) for r in TA), f"the spiral: all {len(TR)} computed frequencies up to 28 are drawn, those derived first as dots, the line passes through the derived values, each miss is within the error of the line, and above 28 within both errors")
plane = lambda r, s: complex(float(r["re_" + s]), float(r["im_" + s])); out_ = [(abs(plane(r, "computed")) - abs(plane(r, "derived"))) * (-1 if mut == "outside" else 1) for r in TR]
has("the spiral: the computed values lie outside the line", "Circles: computed, farther out by $1.0$ to $1.6$", ok=f"{min(out_):.1f} {max(out_):.1f}" == "1.0 1.6")
first_ = [float(r["miss"]) if mut == "coarse" else abs(complex(r["value_derived_first"].replace("i", "j")) - plane(r, "computed")) for r in TR if r["derived_first"] == "yes"]
has("the spiral: the values written down before the computation", "For the filled ones a coarser integral, done before, missed by $0.6$ and $1.2$", ok=[f"{v:.1f}" for v in first_] == ["0.6", "1.2"])
IN = {int(r["solution"]): (float(r["omega"]), float(r["k"])) for r in rows("solver/inner_conv/data/ladder_law_states.csv")}; PLACED = [{int(r["number"]): float(r["omega_" + e]) for r in rows(f"solver/inner_conv/data/near_part_{f}.csv")} for f in ("forecast", "balance") for e in ("from", "to")]; FITS = {r["fits"] for f in ("forecast", "balance") for r in rows(f"solver/inner_conv/data/near_part_{f}.csv")}
if mut == "given": PLACED[0][10] -= 0.02 * (IN[11][0] - IN[9][0]) / 2
miss_ = [abs(f[n] - IN[n][0]) / ((IN[n + 1][0] - IN[n - 1][0]) / 2) for f in PLACED for n in PLACED[0]]; HELD = rows("solver/inner_conv/data/near_part_held.csv"); NEARP = [float(r["turns_K"]) for r in rows("solver/inner_conv/data/near_part_solutions.csv")]
has("App. C: 14 solutions from the two perturbations, which were computed off the solutions (the shape number of the nearest computation is 9 % away)", "$\\eta_0$ is only computed: it depends on $\\omega$ and shape, its phase is near $-\\pi/2$. Five fits to both off the solutions each give 14 of them (6 to 33) within $0.02$ of a step",
    ok=len(PLACED[0]) == 14 and (min(PLACED[0]), max(PLACED[0])) == (6, 33) and max(miss_) < 0.02 and FITS == {"5"} and all(abs(math.log(float(r["k"]) / k)) > 0.09 for r in HELD for w, k in IN.values() if abs(float(r["omega"]) - w) < 0.02) and all(-0.27 < v < -0.22 for v in NEARP))
GROW = [abs(complex(float(r["re_T_computed_at_7.96"]), float(r["im_T_computed_at_7.96"]))) for r in rows("solver/inner_conv/data/tail_resonances_growth.csv") if r["re_T_computed_at_7.96"]]; flat_ = 0.3 if mut == "terms" else round((1 - IN[20][1]) / (1 + IN[20][1]), 2); TERM = [v * flat_ ** (m + 1) for m, v in enumerate(GROW)]
has("App. C: the first four terms of the series of resonances at solution 20", "at solution 20 ($\\alpha^2=0.91$) the first four terms grow", ok=flat_ == 0.91 and len(TERM) == 4 and TERM == sorted(TERM))
pic = (HERE / "family.svg").read_text(encoding="utf-8"); tick = lambda at_, i: {float(t): (float(x), float(y))[i] for x, y, t in re.findall(rf'<text x="([\d.]+)" y="([\d.]+)" font-size="11.5"[^>]*text-anchor="{at_}"[^>]*>([\d.]+)</text>', pic)}; tx, ty = tick("middle", 0), tick("end", 1); px4 = lambda D: tx[4] + (tx[100] - tx[4]) * math.log((D - 2) / 2) / math.log(49); py4 = lambda v: ty[1] - 4 + (ty[10] - ty[1]) * math.log10(v)
W6 = {float(r["D"]): float(r["period"]) * (1.01 if mut == "walk6" else 1) for r in rows("solver/newmath/flow_period_walk6.csv") if r["solution"] == "6"}; A6 = {float(r["D"]): float(r["Delta"]) for r in rows("paper/family/solutions_all_D.csv") if r["solution"] == "6" and r["best"] == "1" and r["grade"] == "solved" and r["D"] != "inf" and r["method"] != "fit"}; L4 = [[tuple(map(float, q.split(","))) for q in t.split()] for t in re.findall(r'<polyline[^>]* points="([^"]*)"', pic)]
say(max(abs(W6[d] - A6[d]) for d in W6.keys() & A6.keys()) < 2e-6 and min(max(apart((px4(d), py4(v)), q) for d, v in W6.items()) for q in L4) < 0.4, f"Fig. 4: the line of solution 6 runs through the {len(W6)} periods of its walk, which agree with the accepted ones within 2e-6")
say(not any("<style" in f.read_text(encoding="utf-8") for f in HERE.glob("*.svg")), "no figure has colors of its own for a dark browser")
has("what Fig. 9 shows of the field", "the rapidity of the tangent is $\\sqrt{2(D-2)}\\,\\phi$", f"Heights are stretched by {tall:g}", ok=unit_ < 1e-9)   # Y = 2 sqrt(n) |t| phi_t / c has the first harmonic 2 A, and kappa t / omega has sqrt(2) A / omega
polar = {int(r["solution"]): float(r["period"]) for r in csv.DictReader(open(ROOT / "solver/newmath/polar_period/polar_period.csv")) if (r["solution"], r["M"]) in (("1", "128"), ("2", "288"))}; flow_ = {int(r["solution"]): float(r["period"]) for r in csv.DictReader(open(ROOT / "solver/newmath/flow_period.csv")) if float(r["D"]) == 4}
if mut == "polar": polar[2] += 1e-12
has("solutions 1 and 2 by the program in polar slices", "A sixth program, which uses polar slices, agrees with program 5 on solutions 1 and 2 within $10^{-13}$", ok=sorted(polar) == [1, 2] and all(abs(v - flow_[k]) < 1e-13 for k, v in polar.items()))
PASSED = {(int(r["solution"]), float(r["D"])): float(r["period"]) for r in rows("paper/reversal/past_cone.csv") if float(r["cone_ratio"]) * (10 if mut == "cone" and r["solution"] == "6" else 1) < 1 and int(r["solution"]) > 4}; LOG6 = {float(r["D"]) for r in rows("hp/data/points_log_s6_s11.csv") if r["solution"] == "6" and float(r["D"]) <= 8 and float(r["tail_ratio"]) < 1}
has("solutions 5 and 6 by a grid past the cone, where its test there passes", "At higher $D$ program 4, whose grid reaches past the light cone, agrees with program 5 where its points at the cone suffice to fix the period: for solution 5 within $2.2\\times10^{-10}$ at $D=7$ and $7.5$, and for solution 6 within $10^{-12}$ at $D=8$", ok=sorted(PASSED) == [(5, 7), (5, 7.5), (6, 8)] and LOG6 == {8} and all(b == PASSED[5, d] for d, _, b in five_ if (5, d) in PASSED) and 2.1e-10 < max(abs(a - b) for d, a, b in five_ if (5, d) in PASSED) < 2.25e-10 and max(m for d, m in six_ if (6, d) in PASSED) < 1e-12)
BACK = [(int(r["solution"]), float(r["start_period"]) / flow_[int(r["solution"])] - 1, abs(float(r["period"]) - flow_[int(r["solution"])]) * (2 if mut == "return" else 1)) for r in rows("solver/newmath/flow_period_solves.csv") if float(r["D"]) == 4 and "_h" in r["start"]]
WALK6 = next(float(r["period"]) for r in rows("solver/newmath/flow_period_walk6.csv") if (r["D"], r["grid"]) == ("4", "20/24/18"))
POWERS = {k: {r["k"]: float(r["period"]) for r in rows("solver/newmath/flow_period_solves.csv") if (r["solution"], float(r["D"])) == (str(k), 4) and r["start"] in ("G1_state", "G1_walk", "G2")} for k in range(1, 7)}; POWERS[6]["50"] = WALK6
MORE = {r["k"]: float(r["period"]) for r in rows("solver/newmath/flow_period_n0.csv") if (r["solution"], r["D"], r["n0"], r["nn"], r["nf"], r["rtol"], r["cfl"]) == ("5", "3.5", "20", "24", "26" if mut == "powers" and r["k"] == "50" else "22", "1e-14", "5")}
has("more powers at the cone", "With 60 powers in place of 50, on a finer grid, the periods change by at most $2.2\\times10^{-8}$ (Table~\\ref{tab:six}); with the powers alone raised, tried for solution 5 at $D=3.5$, by less than $10^{-14}$", ok=all(sorted(v) == ["50", "60"] for v in POWERS.values()) and f"{max(abs(v['50'] - v['60']) for v in POWERS.values()):.1e}" == "2.2e-08" and sorted(MORE) == ["50", "60"] and abs(MORE["50"] - MORE["60"]) < 1e-14)
has("starts with another period at D = 4", "from starts $0.05\\%$ to $0.1\\%$ too short or too long program 5 returns to the same period for each of the six", ok=sorted((k, s > 0) for k, s, _ in BACK) == [(k, up) for k in range(1, 7) for up in (False, True)] and all(0.0005 < abs(s) < 0.00105 and e < 1e-9 for _, s, e in BACK))
SH = subprocess.run([sys.executable, "-B", str(ROOT / "solver/newmath/solution_harmonics.py"), "--check"], capture_output=True); SIX = [r for r in rows("solver/newmath/flow_period_solves.csv") if float(r["D"]) == 4 and r["start"] in ("G1_state", "G1_walk", "G2", "G3")]; has("the grids of the table of six (not read here: solution 6 on grid 1, whose residual 3.07e-13 stands only in raw I1326-flow6-mm5/walk/s6_4.log)", "have 20, 20 and 24 pieces in half a period and up to 24, 30 and 36 points in each domain", "Residuals are below $10^{-12}$", ok={(r["n0"], r["pieces"], r["nn"]) for r in SIX} == {("20", "20", "24"), ("26", "20", "30"), ("28", "24", "36")} and all(float(r["residual"]) < 1e-13 for r in SIX)); has("the data file", "holds data to start a second computation", ok=SH.returncode == 0)
has("powers at the light cone", "Programs 2 and 5 keep at least 50 powers at the cone", ok="--ks=320" in note("SIXTH_SOLUTION_RT.md") and "--ks=320" in note("FOURTH_SOLUTION_RT.md"))
has("rates that are no modes", "that grows at the rate $a$ at which light rays leave the cone. This is not a mode", ok=f"{LC['s1_4']:.2f} {LC['s6_4_G2']:.2f} {LC['s6_4_G3']:.2f}" == "0.61 0.12 0.12" and len(PAIR) == 3 and len({v for _, v in PAIR}) == 3)
has("why a pair is added", "On solution 4 the test field has five growing modes, not six", ok="solution 4 has five at D 4, on three grids, against six" in F_["F1416"])
best = {(int(r["solution"]), r["D"]): float(r["Delta"]) for r in csv.DictReader(open(ROOT / "paper/family/solutions_all_D.csv")) if r["best"] == "1" and r["D"] in ("4", "6")}
step = {D: [best[k + 1, D] - best[k, D] for k in range(2, 6)] for D in ("4", "6")}; static = {n: 2 * math.pi / math.sqrt(2 * n - n * n / 4) for n in (2, 4)}; big = lambda n: 16 / n**1.5
has("the scaling law at low D", "$16/n^{3/2}$ apart", "The computed step from solution 4 to 5 is $5\\%$ smaller at $D=6$ and $35\\%$ at $D=4$", "for solution 5 the leading order gives $32.7$ instead of $18.7$", "in four dimensions they are too large by about half", ok=f"{1 - step['6'][2] / big(4):.2f} {1 - step['4'][2] / big(2):.2f}" == "0.05 0.35" and "18.69, 32.72" in note("FAMILY_REFEREE.md") and f"{best[5, '4']:.1f}" == "18.7")
has("the third program", "gives all rates above about $0.2$ at once")
M_ = {}
for r in csv.DictReader(open(ROOT / "paper/family/solutions_all_D.csv")):
    if r["grade"] == "solved" and r["D"] != "inf": M_.setdefault((("polar" if r["method"] in ("Choptuik", "Choptuik tilted", "Gundlach") else r["method"]), r["solution"] == "1"), []).append((float(r["D"]), int(r["solution"])))
span = {k: (min(v)[0], max(v)[0], min(q[1] for q in v), max(q[1] for q in v)) for k, v in M_.items()}
say(all(a <= span[k][0] * 1.008 and span[k][1] <= b * 1.006 and (c, d) == span[k][2:] for k, (a, b, c, d) in {("polar", True): (3.006, 1e5, 1, 1), ("polar", False): (6.2, 8000, 2, 6), ("RT", True): (3.000006, 140, 1, 1), ("RT", False): (3.00009, 25, 2, 5), ("series", False): (7.6, 6454, 2, 11), ("pieces", False): (4.5, 25, 3, 11), ("flow", True): (4, 7.5, 1, 1), ("flow", False): (3.5, 8, 2, 6)}.items()), "the table of programs against solutions_all_D.csv")
left = re.sub(r"program & \$k\$ & \$D\$.*?\\end\{tabular\}", " ", left)
flow4 = {r["solution"]: r for r in rows("solver/newmath/flow_period.csv") if r["D"] == "4"}; both = lambda r: "+" in r["moved_starts"] and "-" in r["moved_starts"].replace("e-", "e")
has("the six at D = 4", "So solution 6 rests here on program 5 alone", "Solution 6 rests on one program, the others on two or more", "program 5 all six (Table~\\ref{tab:six}). For the first four the two programs agree within $2\\times10^{-11}$",
    ok=sorted(flow4) == list("123456") and all(int(r["grids"]) >= 2 and both(r) for r in flow4.values()) and max(abs(float(flow4[k]["new_minus_stored"])) for k in "1234") < 2e-11 and not flow4["5"]["stored"] and flow4["5"]["grids"] == "3" and not flow4["6"]["stored"] and flow4["6"]["grids"] == "2")
P4 = {int(r["solution"]): float(r["Delta"]) for r in csv.DictReader(open(ROOT / "paper/family/solutions_all_D.csv", newline="", encoding="utf-8")) if r["D"] == "4" and r["best"] == "1" and int(r["solution"]) < 7}; st4 = [P4[k + 1] - P4[k] for k in range(2, 6)]
has("the repetition and the steps at D = 4", "the scale is 31 times smaller, in space and in time", "From solution 2 on the periods are nearly equally spaced, about $3.7$ apart", "Choptuik's solution shrinks by a factor of 31, solution 2 by about 2200 and solution 3 by about 83\\,000", ok=round(math.exp(P4[1])) == 31 and round(math.exp(P4[2]), -2) == 2200 and round(math.exp(P4[3]), -3) == 83000 and f"{min(st4):.2f}" == "3.63" and f"{max(st4) * (1.01 if mut == 'steps' else 1):.2f}" == "3.70")
half_ = (P4[1] / 2, next(float(r["rate"]) for r in rows("solver/newmath/growth_flow.csv") if (r["solution"], r["D"], r["rank"]) == ("1", "4", "1")))

def four(note_, runs_, zeros_):
    """the starts next to solution 2 at D = 4 that pass the bars, from the zeros themselves: gap ratio within 0.01 of solution 1's for three half periods in a row, ends apart at its rate within 2 %; the starts that pass on J = 320 only; for how many half periods each start keeps the gap ratio of solution 2; and what the note's table says"""
    import statistics
    want, two, grow, good, stay, Z = math.exp(-half_[0]), math.exp(-P4[2] / 2), math.exp(half_[0] * half_[1]), {}, {}, {}
    if mut == "gaps": zeros_ = [dict(r, gap_ratio=str(1.1 * float(r["gap_ratio"] or "nan"))) for r in zeros_]
    for r in zeros_:
        if r["end"] == "lo": Z.setdefault(r["run"], []).append(r)
    if mut == "start": Z.pop("p_m2_J320")
    starts = {(r["mode"], r["eps"]) for r in runs_ if r["sol"] == "2"}
    for r in runs_:
        if r["sol"] != "2" or r["aim"] or r["run"] not in Z: continue
        best = now = []; near = [abs(float(z["gap_ratio"] or "nan") - two) < 0.005 for z in Z[r["run"]]][1:]
        for z in Z[r["run"]]:
            now = now + [z] if abs(float(z["gap_ratio"] or "nan") - want) < 0.01 and float(z["dist_solution1"]) < 0.1 else []
            best = max(best, now, key=len)
        d = [float(z["lo_hi_difference"]) for z in best]; g = [b / a for a, b in zip(d, d[1:]) if a > 1e-12 and b < 0.1]
        if len(best) >= 3 and len(g) >= 3 and abs(statistics.median(g) / grow - 1) < 0.02: good.setdefault((r["mode"], r["eps"]), set()).add(r["J"]); stay.setdefault(float(r["eps"]) != 0, set()).add(near.index(False))
    table = [l.split("|")[3:6] for l in note_.splitlines() if l.startswith(("| mode", "| no mode")) and l.count("|") == 6]
    on1 = [t for t in table if t[0].strip().isdigit()]; span = lambda i, form: tuple(format(f([float(t[i]) for t in on1]), form) for f in (min, max))
    return len(good), len(starts), sum(j == {"320"} for j in good.values()), max(stay.get(True, {9})), stay.get(False), {int(t[0]) for t in on1}, span(1, ".3f"), span(2, ".0f")


d4 = ROOT / "solver/matter/data/aim_tune_d4_runs.csv"; d4 = four((ROOT / "notes/AIM_TUNE_D4.md").read_text(encoding="utf-8"), rows("solver/matter/data/aim_tune_d4_runs.csv"), rows("solver/matter/data/aim_tune_d4_zeros.csv")) if d4.exists() else None
has("collapses at D = 4 that go from solution 2 to solution 1", "we started seven collapses near solution 2", "Six, with a growing mode added, leave it within one half period; the seventh, with none, after about three. All then follow Choptuik's solution for three to seven half periods", "all seven such starts pass our tests", "Three of them pass on the finest grid only", "shrink by a factor of $0.178$ to $0.180$, and the difference between the two runs grows by a factor of $100$ to $101$ per half period, both as on solution 1", ok=f"{math.exp(-half_[0]):.3f} {math.exp(half_[0] * half_[1]):.0f}" == "0.179 100" and d4 == (7, 7, 3, 1, {3}, {3, 4, 6, 7}, ("0.178", "0.180"), ("100", "101")))
LOW = {int(r["solution"]): float(r["lam"]) + (0.03 if mut == "slow" else 0) for r in rows("solver/newmath/low_pair.csv") if r["source"] == "solved"}; TURN = rows("solver/newmath/low_pair_count.csv")
has("the slowest pair of a test field from solution 22 on", "On solutions 22 to 30 the slowest pair of the test field decays; with the shift by 2 it still grows", ok=all(k in LOW and -2 < LOW[k] < 0 for k in range(22, 31)) and LOW[21] > 0 and {(r["solution"], r["growing_pairs"], r["solution_less_1"]) for r in TURN} == {("23", "21", "22")})
CURVE = sorted((float(r["k_over_n"]), float(r["F"]) * float(r["k_over_n"]) ** (0.1 if mut == "steep" else 0)) for r in rows("solver/inner_conv/data/limit_curve.csv")); slope = [0.5 + math.log(b[1] / a[1]) / math.log(b[0] / a[0]) for a, b in zip(CURVE, CURVE[1:])]
has("no period of the scaling law grows faster than its second limit", "In the scaling law no period grows faster than $n^{-3/2}$ as $D$ falls", ok=slope == sorted(slope) and 1.48 < slope[-1] < 1.5)
AGAIN = [r for r in rows("solver/newmath/family_referee_solve.csv") if r["solution"] == r["asked"] and not r["control"] and r["status"] in ("converged", "floor", "settled") and abs(float(r["from_move"] or r["h_moved"])) == 0.001]; fine_ = {}
for r in AGAIN:
    if (r["N"], r["Nc"]) == ("36", "40"): fine_.setdefault(r["solution"], {})[float(r["from_move"] or r["h_moved"]) > 0] = abs(float(r["miss"])) * (2 if mut == "again" else 1)
has("solutions 1 to 5 at D = 4 by a seventh program", "A seventh, separately written, solves the equation of program 5 on other grids. Started from that program's solutions, with the period changed by $0.1\\%$, it returns on its finer grid to the periods of 1 to 5 within $2\\times10^{-10}$, to that of 5 by way of the coarser grid; for 6 it does not converge", ok=sorted(fine_) == list("12345") and all(r["guess"] != "stored" for r in AGAIN if (r["solution"], r["N"]) == ("5", "36")) and all(len(v) == 2 and max(v.values()) < 2e-10 for v in fine_.values()) and not [r for r in AGAIN if r["solution"] == "6"])
has("growth of Choptuik's mode in one period", "has the rate $\\lambda=2.674$. In one period it makes a deviation about $10^4$ times larger", "$\\gamma=1/\\lambda=0.374$", ok="2.674 0.374" == (lambda v: f"{v:.3f} {1 / v:.3f}")(next(float(r["rate"]) for r in rows("solver/newmath/growth_flow.csv") if (r["solution"], r["D"], r["rank"]) == ("1", "4", "1"))) and 9000 < math.exp(next(float(r["rate"]) for r in rows("solver/newmath/growth_flow.csv") if (r["solution"], r["D"], r["rank"]) == ("1", "4", "1")) * P4[1]) < 11000)
has("published period", "$\\Delta=3.445$")
# in the text for another reason than a result
FREE = {"January 2027": "the month of the submission", "for $k=20$ and 40 read from the lines": "the circles on the scaling law, drawn by plot_figures.py from the same rows", "larger or smaller by about one part in $10^5$": "the change of the two copies of Fig. 3, plot_figures.py", "$k=1,2,3,\\dots$": "the numbering", "to $10^{-6}$ or better for the others": "asserted by make_values.py", "this limit is $1.6439$, as Ecker, Ecker and Grumiller had found by extrapolation from $D\\le200$": "arXiv:2611.07007, abstract", "one part in $10^8$": "the bar of the comparison, counted by make_values.py", "by two programs for 8 to 10": "MODES_6_7.md", "$1\\%$": "the limit of the spread, large_d_period.py"}
for t in FREE: say(t in tex, f"in the text: {t}"); left = left.replace(t, " @ ")
left = re.sub(r"\\(cite|ref|eqref|label|file|includegraphics|begin|end|input)(\[[^]]*\])?\{[^}]*\}", " ", left); left = re.sub(r"\d+\\columnwidth|\\\\\[[^]]*\]", " ", left)
num = [x for x in re.findall(r"(?<![A-Za-z_\\{])\d[\d.,]*\d|\d\.\d+", left)]; say(not num, f"every number of two digits or more is covered {num or ''}")
cites = set(k.strip() for c in re.findall(r"\\cite\{([^}]*)\}", body) for k in c.split(",")); items = re.findall(r"\\bibitem\{([^}]*)\}", bib) + (["Unused2026"] if mut == "cite" else [])
say(cites == set(items) and len(items) == len(set(items)), f"every reference is cited and defined {sorted(cites ^ set(items)) or ''}")
print("PASS" if not bad else f"FAIL: {bad}"); sys.exit(bool(bad))
