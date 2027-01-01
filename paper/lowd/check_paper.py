#!/usr/bin/env python3
"""check_paper.py [--mutate=NAME]: the numbers printed in main.tex against the files of the repository, exit 1 on a miss.
The table and many numbers come from values.tex (make_values.py --check) and the figures from plot_figures.py --check. What it does not see: a coefficient in a formula, words, an exchange of two macros. Every other decimal number, and every whole one of two or more digits, must be covered by a check here or stand in FREE with its reason.
Mutations, each must fail: digit (a number of the text changed), scale (the period at D = 4 a tenth too long), pole (the 0.134 of the pole's distance a tenth too large), extra (an uncovered number), values (a macro changed), rise (the lowest points shuffled), gamma (the exponent's minimum removed), cite (an unused reference), cone (W on the light cone a tenth lower), eqs (a coefficient of the appendix scaled by 1.001), speed (the speed of light at the center at D = 4 scaled by 1.1)"""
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
if mut == "digit": assert "3.46677169" in tex; tex = tex.replace("3.46677169", "3.46677196")
if mut == "extra": tex += " and $0.12345$"
left, bad = tex, 0
rows = lambda f: list(csv.DictReader((x for x in open(ROOT / f, newline="", encoding="utf-8") if not x.startswith("#"))))
note = lambda f: " ".join((ROOT / f).read_text(encoding="utf-8").split())


def say(ok, text):
    global bad
    bad += not ok; print(("ok    " if ok else "FAIL  ") + text)


def has(label, *texts, ok=True):
    """every text stands in the paper; it is then covered"""
    global left
    miss = [t for t in texts if t not in tex]; say(bool(ok) and not miss, label + (f"  not in the text: {miss}" if miss else ""))
    for t in texts: left = left.replace(t, " @ ")


def free_wave():
    """the free wave equation in three dimensions: the solution regular at the center and its term at the light cone, at s = 2.3 i"""
    import mpmath as mp
    mp.mp.dps = 30; s = mp.mpc(0, 2.3); a, b, F = s / 2, (s + 1) / 2, mp.hyp2f1; f = lambda T, r: (-T) ** -s * F(a, b, 1, (r / T) ** 2); at, d = (mp.mpf(-1), mp.mpf("0.4")), mp.diff
    wave = abs(d(f, at, (2, 0)) - d(f, at, (0, 2)) - d(f, at, (0, 1)) / at[1]); z = 1 - mp.mpf("0.97") ** 2; C = mp.gamma(s - 0.5) / mp.gamma(a) / mp.gamma(b) * (1.01 if mut == "wave" else 1)
    return max(wave, abs(F(a, b, 1, 1 - z) - mp.gamma(0.5 - s) / mp.gamma(1 - a) / mp.gamma(1 - b) * F(a, b, a + b, z) - C * z ** (0.5 - s) * F(1 - a, 1 - b, 2 - a - b, z)))


run = lambda *a: subprocess.run([sys.executable, "-B", *a], capture_output=True, text=True, cwd=HERE)
val = (HERE / "values.tex").read_text(encoding="utf-8")
given = val if mut != "values" else val.replace("{2.9658}", "{2.9568}")
say(subprocess.run([sys.executable, "-B", "make_values.py", "--check", "-"], input=given, capture_output=True, text=True, cwd=HERE).returncode == 0, "values.tex is what make_values.py writes")
say(run("plot_figures.py", "--check").returncode == 0, "the figures are what plot_figures.py draws")
used = set(re.findall(r"\\([A-Z][A-Za-z]+|tab[a-z]+)\b", src.split("\\input{values.tex}")[1])); made = set(re.findall(r"\\newcommand\{\\(\w+)\}", val)); say(not made - used, f"every macro of values.tex is used {sorted(made - used) or ''}")

A = [r for r in rows("hp/data/solutions_all_D.csv") if r["solution"] == "1" and r["best"] == "1" and r["grade"] == "solved" and r["D"] != "inf" and r["method"] != "fit"]; one = sorted((float(r["D"]), float(r["Delta"])) for r in A if float(r["D"]) <= 4)
readme, lim, end, gam, below = note("README.md"), note("notes/LOW_D_LIMIT.md"), note("notes/RT_LOW_END.md"), note("GAMMA.md"), note("notes/LOW_D_BELOW.md")
has("longest echo", "$3.46677169$ at $D=3.755725$", ok="| 3.755725 | 3.46677169 |" in readme and max(v for _, v in one) < 3.46677169 + 1e-8); has("longest echo in print", "near $D=3.76$")
E = {float(r["D"]): float(r["Delta"]) for r in rows("hp/data/published_table3_eegj.csv") if float(r["D"]) <= 4}; near = [min(abs(v - w) for d, w in one if abs(d - D) < 1e-9) for D, v in E.items() if any(abs(d - D) < 1e-9 for d, _ in one)]
has("published periods", "$2.6\\times10^{-6}$", ok="| 3.05 to 4 | 130 | 2.6e-6 |" in note("notes/PAPER_PHYSICS_REVIEW.md") and (not near or max(near) < 2.7e-6)); print(f"      {len(near)} of {len(E)} compared here, largest {max(near):.1e}")
at = lambda D: min(one, key=lambda t: abs(t[0] - D))[1]; has("Bland", "agree with ours within about two error bars, except for the period at $D=3.02$, where ours is five error bars higher", "below $3.02$", "down to $D=3.02$", ok=f"{at(3.02):.4f}" == "2.2033" and "Δ = 2.083 ± 0.024" in below and "5.0 of his error bars" in below and "at most 1.7 of his error" in below)
has("statements about the limit in print", "$0.15$ as a lower bound", "$\\Delta(3)=1.5\\pm0.6$", ok="call 0.15 a lower bound" in note("notes/LIT_REVIEW.md") and "finite Δ(3) = 1.5 ± 0.6" in below); has("three dimensions with a cosmological constant", "near $1.2$", ok="γ = 1.2 ± 0.05" in below)
has("the slow rise", "the period grows, at first slowly", ok=f"{at(3.00000974848):.2f}" == "2.19")
L = sorted((float(r["eps"]) ** 2, float(r["Delta"])) for r in rows("solver/rt/rt_low_end.csv") if r["M"] == "192" and float(r["eps"]) ** 2 < 7.3e-6)
if mut == "rise": L[3] = (L[3][0], L[3][1] - 0.5)
say(all(a[1] > b[1] for a, b in zip(L, L[1:])), "the period rises at every one of the lowest points"); s = max(((a[1] - b[1]) / (b[0] - a[0]), (a[1] + b[1]) / 2) for a, b in zip(L, L[1:])); has(f"steepest near {s[1]:.3f}", "It rises down to the last point", ok=abs(s[1] - 2.73) < 0.02)
say(min(one, key=lambda t: t[1])[0] > 3.0009 and all(b[1] > a[1] for a, b in zip([t for t in one if 3.0013 < t[0] < 3.7], [t for t in one if 3.0013 < t[0] < 3.7][1:])), "one minimum: the period rises from it to D = 3.7"); has("the lowest D", "$D-3=5.6\\times10^{-6}$", ok=f"{one[0][0] - 3:.1e}" == "5.6e-06")
has("withdrawn limit", "above $D=3.003$", "about $1.94$", ok="The first estimate, 1.94 (1.89–1.99), is withdrawn" in lim)
sys.path.insert(0, str(ROOT / "hp")); import numpy as np  # noqa: E402
c0 = np.load(ROOT / "hp/data/lowD_states/d4hm_p1_D4.0000_M128.npz")["zh"][128:256] * (1.1 if mut == "speed" else 1); has("the speed of light at the center at D = 4", "At $D=4$ it moves toward smaller $x$ everywhere inside the cone", ok=(f"{c0.min():.2f}", f"{c0.max():.2f}") == ("0.11", "0.46")); has("Ecker et al.'s law", "3.88\\,(D-3)^{0.15}", ok="Δ ≈ 3.88 (D − 3)^0.15" in lim); has("closing", "below about $D=3.0431$ there is a small region", "below $D=3.0431$", ok="D* ≈ 3.04312 is the sonic closing" in below)
# the exponent
g = {}
for r in rows("solver/rt/data/rt_modes.csv"):
    if r["solution"] == "1" and r["kind"] == "physical" and abs(float(r["lambda_im"])) < 1e-9 and float(r["lambda"]) > 0 and float(r["D"]) < 3.00002: g.setdefault(float(r["D"]), {})[int(r["M"])] = float(r["gamma"])
c = sorted((d, v[max(v)]) for d, v in g.items())
if mut == "gamma": c = [(d, v) for d, v in c if d > 3.0000105]
lo = min(c, key=lambda t: t[1]); rise = c[0][1] - lo[1]; step = max(abs(v[64] - v[96]) for v in g.values() if 64 in v and 96 in v and max(g) > 0); PG = {(r["D"], r["source"][:5]): r["value"] for r in rows("hp/data/published_lowD_table.csv") if r["quantity"] == "gamma"}; GA = {}
for q in rows("hp/data/gamma_all.csv"): GA[float(q["D"])] = float(q["gamma"])
for q in rows("solver/rt/data/rt_modes.csv"):
    if q["solution"] == "1" and q["kind"] == "physical" and abs(float(q["lambda_im"])) < 1e-9 and float(q["lambda"]) > 0: GA[float(q["D"])] = float(q["gamma"])
has("published exponents", "at $D=3.5$ disagrees strongly with ours", ok=f"{float(PG['3.1', 'EEGJ ']):.4f}" == "0.2006" and PG["3.1", "Bland"] == "0.1989" and PG["3.05", "Bland"] == "0.1628" and PG["3.02", "Bland"] == "0.1379" and f"{GA[3.05]:.4f}" == "0.1633" and f"{GA[3.02]:.4f}" == "0.1293" and 1.95 < (0.1379 - GA[3.02]) / 0.0042 < 2.1 and f"{GA[3.5]:.9f}" == "0.322385583" and "0.200465" in (ROOT / "hp/data/gamma_cut_refit.csv").read_text(encoding="utf-8"))
has("where the count was made", "Counts at $D=4$, $3.8$, $3.5$ and $3.003$ give one", "$D=4$, $3.8$, $3.5$ and $3.003$ only", ok=all(sum(q["solution"] == "1" and q["kind"] == "physical" and abs(float(q["D"]) - d) < 1e-9 and q["M"] == max((z["M"] for z in rows("solver/rt/data/rt_modes.csv") if z["solution"] == "1" and z["kind"] == "physical" and abs(float(z["D"]) - d) < 1e-9), key=int) for q in rows("solver/rt/data/rt_modes.csv")) == 1 and any(q["solution"] == "1" and abs(float(q["D"]) - d) < 1e-9 for q in rows("solver/rt/data/rt_boxes.csv") + rows("solver/rt/data/rt_rings.csv")) for d in (4, 3.8, 3.5, 3.003))); gon = {q["D"]: q for q in rows("hp/data/published_goncalves_d5.csv")}; has("the independent calculation", "The periods and the exponents agree with ours to $\\WorstGonG$ or better", ok=len(gon) == 28 and gon["3.5"]["gamma"] == "0.322385583" and min(map(float, gon)) == 3.5 and max(map(float, gon)) == 12); has("not spherical", "below $D=3.973$", ok="below D 3.973" in note("FINDINGS.md"))
has(f"the exponent's rise {rise:.1e}, change with the grid {step:.1e}", "$7\\times10^{-5}$. But it is more than a thousand times the numerical error", ok=f"{rise:.0e}" == "7e-05" and rise > 1000 * step)
has("tuning per echo", "$10^4$ at $D=4$ and $10^{14}$", ok=round(at(4) / 0.373960716 / math.log(10)) == 4 and round(at(c[0][0]) / c[0][1] / math.log(10)) == 14); has("exponent at 4", "from $0.374$ at $D=4$"); has("the solve that failed", "$D=3.0000072$", ok="At D 3.0000072 the solve for the rate did not converge" in gam)
has("second program for the exponent", "at $D=3.02$ agrees with a second program to $2.4\\times10^{-8}$", ok="2.4e-8" in note("FINDINGS.md"))
# the second and third solution, the limit
has("dimension of the second's count", "close to $D=4$ the second has three and the third five", ok="4.13125" in note("FINDINGS.md") and "3, 5, 7 and 9 growing modes at D 4" in note("FINDINGS.md")); W = note("notes/LOW_D_LIMIT.md"); PR = rows("solver/rt/data/rt_d3_profile.csv"); e2 = [float(q["eps"]) ** 2 for q in PR]; cone = min(float(q["W1_min"]) for q in PR) * (0.9 if mut == "cone" else 1)
has("W at the cone", "Its largest value during a period rises throughout, from $\\WconeFirst$ to $\\WconeLast$", ok=abs(max(e2) - 3.5e-3) < 1e-6 and f"{min(e2):.1e}" == "6.9e-06" and cone > 0.17 and max(float(q["W1_max"]) for q in PR if abs(float(q["eps"]) ** 2 - max(e2)) < 1e-9) * (0.9 if mut == "cone" else 1) > 0.295)
fnd = note("FINDINGS.md"); has("W falls at the lowest D", "rises too, but falls again at the lowest of these dimensions", ok=(q := sorted((float(z["eps"]) ** 2, float(z["W1_min"])) for z in PR))[0][1] < q[4][1] < max(w for _, w in q) and 1.1e-5 < max(q, key=lambda t: t[1])[0] < 1.3e-5)
has("the steep rise", "the fields hardly change in size", ok="from Δ 2.48 to 2.63 the largest values change by 4% or less" in end)
has("the free wave at D = 3", "{}_2F_1(\\frac s2,\\frac{1+s}2;1;x^2)", "$(1-x^2)^{1/2-s}$", ok=free_wave() < 1e-25); has("CSS solutions near D = 3", "approach the exact solutions that Garfinkle found there", ok="is 2.0005, 3.00004 and 4.00001 at D 3.02, against 2, 3 and 4" in fnd)
has("a simulation of our own", "was not accurate enough to settle the difference", ok="at D 3.02 it gives only two valid echo triples" in fnd and "misses by 0.067" in fnd)
has("no single real mode", "down to $D=3.00003$ we", ok="crosses rate 0 between D 3.003 and 3.0000327" in fnd); has("grids of the second", "none of them below $D=3.0004$")


def eqs():
    """the appendix's N_1 to N_4 and evolution equations, typed here from main.tex, against solver/rt/rt_shoot_check.py (typed from the source's own form and tested on solved states), at random values"""
    sys.path.insert(0, str(ROOT / "solver/rt")); from rt_shoot_check import Eqs
    g = np.random.default_rng(1); D, mu, x = 3.37, 0.41, 0.63; E = Eqs(D, mu, 16); y = g.normal(size=(7, 16)); w1, p2, m2, p3, m3, p4, m4 = y; n = D - 2; s = p2 + m2; S = w1**2 + p2**2 + m2**2; f = 1.001 if mut == "eqs" else 1
    N1 = lambda a2, b2, a3, a4: mu * n * w1 + x / 4 * ((n - 1) * (S - 2 * b2 * (a2 + w1)) - 2 * (n + 1) * w1 * a2 + 4 * a3 * (w1 + a2 - b2) - 4 * a4**2)
    N2 = mu * ((n - 1) * w1 + s) + x / 4 * ((n - 1) * (S - 2 * w1 * s) - 2 * (n + 1) * p2 * m2)
    N3 = -mu / 2 * n * (n - 1) * w1 * f + x * n / 4 * ((n - 1) * (w1 * s - w1**2 / 2 - (p2 - m2) ** 2 / 2) - 2 * p4 * m4)
    N4 = n / 2 * (mu * (p4 + m4) - x * (p4 * m2 + m4 * p2)); a, b = N1(p2, m2, p3, p4), N1(m2, p2, m3, m4)
    mine = [-(a + b) / (2 * mu * x)]
    for i, N in ((1, N2), (3, N3), (5, N4)): u, v = y[i], y[i + 1]; mine += [(E.dt(u, i == 5) + mu * u - N / x) / (mu * (1 - x)), (-E.dt(v, i == 5) - mu * v - N / x) / (mu * (1 + x))]
    other = E.rhs(x, y.ravel()).reshape(7, 16); c = 2 * x * (E.dt(w1) + mu * x * mine[0] + mu * w1) + a - b
    return max(np.abs(np.array(mine) - other).max(), abs(np.abs(c).max() - E.others(x, y.ravel())[0]))


gap = eqs(); say(gap < 1e-11, f"the appendix's equations and the solver's checker differ by {gap:.0e} at random values")
flat = src.replace(" ", "").replace("\n", "").replace("\\\\&\\quad", ""); say(all(q in flat for q in ("(n-1)\\bigl(S-2\\omega_2^\\mp(\\omega_2^\\pm+\\omega_1)\\bigr)-2(n+1)\\omega_1\\omega_2^\\pm", "\\mu\\bigl[(n-1)\\omega_1+s\\bigr]+\\tfrac{\\xi}{4}\\bigl[(n-1)(S-2\\omega_1s)-2(n+1)\\omega_2^+\\omega_2^-\\bigr]", "-\\tfrac{\\mu}{2}n(n-1)\\omega_1", "\\tfracn2\\bigl[\\mu(\\omega_4^++\\omega_4^-)-\\xi(\\omega_4^+\\omega_2^-+\\omega_4^-\\omega_2^+)\\bigr]")), "the appendix prints the forms tested")
has("the peak of W", "Inside the cone the maximum of $W$ grows as well", ok="| W | 3.586 | 0.4 |" in W and "9.8 at 0.5 (eps 0.00247)" in note("notes/LOW_D_LAYER.md")); has("the spot", "This maximum grows toward $D=3$", ok="Its height rises 4.2 → 11.8" in note("notes/LOW_D_LAYER.md") and abs(0.0332 ** 2 - 1.1e-3) < 5e-5 and abs(0.00247 ** 2 - 6.1e-6) < 5e-8)
has("grids", "below $3.0101$", "$1.3\\times10^{-12}$", ok="at all 162 D below 3.0101: Delta moves by at most 1.3e-12" in note("FINDINGS.md")); has("constraint", "From 192 to 256 points it falls by factors of 160 to 6500", "the factors are 42 and 25", ok="falls 160 to 6500 times between them, except at Δ 2.7173 (42 times) and 2.9658 (25 times)" in end); has("Ecker, Ecker and Grumiller's range of D", "from $D=4$ up to 200", ok="with a linear predictor from 4 to 200" in note("notes/RT_FORMULATION.md").replace("\n", " ")); has("points in time", "64 to 256 points", "32-digit", "16-digit"); sl_ = [(a[1] - b[1]) / (b[0] - a[0]) for a, b in zip(L, L[1:])]; has(f"slope at the lowest D {min(sl_[:3]):.1e} to {max(sl_):.1e}", "by $10^6$ to $10^7$ per unit", ok=1e6 < min(sl_[:3]) and 5e6 < max(sl_) < 1e7)
PO = sorted((float(q["D"]), float(q["delta"])) for q in rows("solver/newmath/center_pole.csv") if q["solution"] == "1" and q["delta"]); fac = 0.134 * (1.1 if mut == "pole" else 1); mid = [v / math.sqrt(d - 3) / fac - 1 for d, v in PO if 3.0002 <= d <= 3.01]
has("the pole at the center", "Between $D=3.01$ and $3.0002$ it is $0.134\\sqrt{D-3}$ within $2\\%$", "$4.9\\times10^{-4}$ against $3.2\\times10^{-4}$", "Dashed: $0.134\\sqrt{D-3}$", ok=len(mid) > 20 and max(map(abs, mid)) < 0.02 and f"{PO[0][1]:.1e}" == "4.9e-04" and f"{fac * math.sqrt(PO[0][0] - 3):.1e}" == "3.2e-04")
CW = {}
for q in rows("solver/newmath/cone_waves.csv"):
    if q["solution"] == "1": CW.setdefault(float(q["D"]), []).append(float(q["rate"]))
tops = {d: sum(v[i - 1] < v[i] >= v[(i + 1) % len(v)] and v[i] > 0.1 for i in range(1, len(v))) for d, v in CW.items()}
has("one maximum or two", "has one maximum in each half period", "Below $D=3.20$ it has two", ok=tops[4.0] == 1 and all(n == 2 for d, n in tops.items() if d < 3.2) and len(tops) == 4 and "above D 3.20 and two below" in note("relations.csv"))
has("published values", "\\Delta=3.445452402(3)", "\\gamma\\simeq0.374")
FREE = {"of them below $3.02$, the lowest published value": "the published table, checked above", "^{0.15}": "the published law, checked above", "$D=4$": "a dimension", "$i=2,3,4$": "an index"}
for t in FREE: left = left.replace(t, " @ ")
one = next(float(r["Delta"]) for r in csv.DictReader(open(ROOT / "hp/data/solutions_all_D.csv", newline="", encoding="utf-8")) if r["solution"] == "1" and r["D"] == "4" and r["best"] == "1"); has("one repetition at D = 4", "so each repetition is 31 times smaller", ok=round(math.exp(one * (1.1 if mut == "scale" else 1))) == 31)
left = re.sub(r"\\(cite|ref|eqref|label|file|includegraphics|begin|end|input)(\[[^]]*\])?\{[^}]*\}", " ", left); left = re.sub(r"\d+\\columnwidth|\\\\\[[^]]*\]", " ", left)
num = [x for x in re.findall(r"(?<![A-Za-z_\\{])\d[\d.,]*\d|\d\.\d+", left)]; say(not num, f"every number of two digits or more is covered {num or ''}")
cites = set(k.strip() for c in re.findall(r"\\cite\{([^}]*)\}", body) for k in c.split(",")); items = re.findall(r"\\bibitem\{([^}]*)\}", bib) + (["Unused2026"] if mut == "cite" else [])
say(cites == set(items) and len(items) == len(set(items)), f"every reference is cited and defined {sorted(cites ^ set(items)) or ''}")
print("PASS" if not bad else f"FAIL: {bad}"); sys.exit(bool(bad))
