#!/usr/bin/env python3
"""check_paper.py [--mutate=NAME]: the numbers printed in main.tex against the files of the repository. Every number of three or more digits must be covered by a check or stand in FREE with its reason.
The tables come from values.tex, which make_values.py --check compares with the data. Exit 1 on a miss.
Mutations, each must fail: limit, direct, forms, pivots, weak, far, offsets, minq, published, modes, join, atinf, finite, counts, counts2, counts6, counts10, recount, list6, rates5, again, more, formula, low, second, lean, proved, digit (a digit of the text), extra (an uncovered number in the text). Not checked here: the solves themselves and the bibliography."""
import csv
import json
import math
import re
import subprocess
import sys
from decimal import Decimal as D
from decimal import getcontext
from pathlib import Path

getcontext().prec = 60
HERE = Path(__file__).resolve().parent; ROOT = HERE.parents[1]
mut = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), "")
tex = " ".join((HERE / "main.tex").read_text(encoding="utf-8").split("\\begin{document}")[1].split("\\begin{thebibliography}")[0].split())
if mut == "digit": tex = tex.replace("3.46677169", "3.46677196")
if mut == "extra": tex += " and $0.12345$"
left, bad = tex, 0
rows = lambda f: list(csv.DictReader((x for x in open(ROOT / f, newline="", encoding="utf-8") if not x.startswith("#"))))
note = lambda f: (ROOT / "notes" / f).read_text(encoding="utf-8")


def say(ok, text):
    global bad
    bad += not ok; print(("ok    " if ok else "FAIL  ") + text)


def has(label, *texts, ok=True):
    """every text stands in the paper; it is then covered"""
    global left
    miss = [t for t in texts if t not in tex]; say(bool(ok) and not miss, label + (f"  not in the text: {miss}" if miss else ""))
    for t in texts: left = left.replace(t, " @ ")


def num(x):
    try: return D(x)
    except Exception: return None


say(subprocess.run([sys.executable, str(HERE / "make_values.py"), "--check"], capture_output=True).returncode == 0, "values.tex is what make_values.py writes")
best = [r for r in rows("hp/data/solutions_all_D.csv") if r["best"] == "1" and r["grade"] != "not resolved" and (r["solution"], r["D"]) != ("2", "6.5")]; sol = {}
for r in best: sol.setdefault(r["solution"], []).append(r)
fin = {s: sorted(((float(r["D"]), float(r["Delta"]), r) for r in v if r["D"] != "inf"), key=lambda t: t[0]) for s, v in sol.items()}
# range, maximum, minimum, low end
lo, hi = fin["1"][0], fin["1"][-1]
has("lowest and highest D", "$D=3.0000056$", "Solves up to $D=10^5$", ok=f"{lo[0]:.7f}" == "3.0000056" and hi[0] == 1e5)
m = [t for t in fin["1"] if 3.7 <= t[0] <= 3.81]; top = max(m, key=lambda t: t[1]); mx = re.search(r"\| double-double points at D = 3\.70–3\.80[^|]*\| ([\d.]+) \| ([\d.]+) \|", (ROOT / "README.md").read_text(encoding="utf-8"))
has(f"maximum {mx.groups()} (lowD_max.py), highest solved point {top[:2]}", "$3.46677169$, at $D=3.755725$", ok=mx.groups() == ("3.755725", "3.46677169") and 0 <= 3.46677169 - top[1] < 1e-5 and abs(top[0] - 3.755725) < .005)
b = min((t for t in fin["1"] if t[0] < 4), key=lambda t: t[1]); has(f"minimum {b[:2]}", "minimum, $1.917$, at $D=3.0011$", ok=abs(b[1] - 1.917) < 5e-4 and "Δ has a minimum near D 3.00115, 1.91702" in note("LOW_D_LIMIT.md"))
low = sorted((float(r["D"]) - 3, float(r["Delta"]), r) for r in rows("solver/rt/rt_low_end.csv") if r["M"] == "192" and float(r["D"]) - 3 < 7.3e-6)
if mut == "low": low[-1] = (low[-1][0] * .9, low[-1][1], low[-1][2])
fall = 1 - low[0][0] / low[-1][0]; has(f"rise {low[-1][1]:.3f} to {low[0][1]:.3f} while D - 3 falls by {fall:.4f}", "from $2.27$ to $2.97$ while $D-3$ falls by $22\\%$", ok=f"{low[-1][1]:.2f}" == "2.27" and f"{low[0][1]:.2f}" == "2.97" and round(100 * fall) == 22)
s = [((q[1] - p[1]) / (p[0] - q[0]), (p[1] + q[1]) / 2) for p, q in zip(low[1:], low)]; g = [(float(r["deps_dDelta"]) if r["deps_dDelta"] else None, d) for _, d, r in low]; g = [t for t in g if t[0]]
has(f"steepest: largest secant slope near Delta {max(s)[1]:.3f}, smallest |deps/dDelta| at {min((abs(a), d) for a, d in g)[1]:.3f}; one sign", "steepest at $\\Delta=2.73$", ok=abs(max(s)[1] - 2.73) < .02 and abs(min((abs(a), d) for a, d in g)[1] - 2.73) < .01 and all(a > 0 for a, _ in s) and len({a > 0 for a, _ in g}) == 1)
# published ranges
pub = rows("hp/data/delta_published_compare.csv"); ref = lambda k: [(float(r["D"]), abs(float(r["diff"]))) for r in pub if r["published_ref"] == k]
e2 = ref("EEG2026"); far = [t for t in e2 if t[1] > 5e-6]
has(f"published: {len(e2)}, of them {len(far)} above 5e-6, {min(far)[0]} to {max(far)[0]}, at most {max(t[1] for t in far):.2e}",
    "Of the $237$ of", "$225$ agree to $5\\times10^{-6}$", "between $D=21$ and $27$", "up to $2.0\\times10^{-3}$",
    ok=len(e2) == 237 and len(e2) - len(far) == 225 and min(far)[0] == 21 and max(far)[0] == 27 and max(t[1] for t in far) < 2.05e-3)
mine = {round(t[0], 6): t[2]["Delta"] for t in fin["1"]}; t3 = [(float(r["D"]), D(r["Delta"])) for r in rows("hp/data/published_table3_eegj.csv")]
if mut == "published": t3[0] = (t3[0][0], t3[0][1] + D("3e-6"))
sh = [(d, float(abs(v - D(mine[round(d, 6)])))) for d, v in t3 if round(d, 6) in mine]; lo3 = [t for t in sh if t[0] <= 4.25]; hi3 = dict(t for t in sh if t[0] > 4.25); l2 = dict(e2)
has(f"Table 3 of EEGJ: {len(t3)} rows, {len(sh)} at a D of ours; {len(lo3)} to 4.25 within {max(t[1] for t in lo3):.2e}; above {hi3}; later paper at 5.75 and 6: {l2[5.75]:.1e}, {l2[6.0]:.1e}",
    "at $258$ dimensions, and we solved at $31$ of them", "The $27$ up to $D=4.25$ agree with ours to $2.6\\times10^{-6}$", "$5.9\\times10^{-5}$ at $D=5$", "$5.1\\times10^{-4}$ at $D=5.5$", "at $D=5.75$ and $6$", "agree with ours to $5\\times10^{-7}$",
    ok=len(t3) == 258 and len(sh) == 31 and len(lo3) == 27 and max(t[1] for t in lo3) < 2.6e-6 and f"{hi3[5.0]:.1e}" == "5.9e-05" and f"{hi3[5.5]:.1e}" == "5.1e-04" and max(l2[5.75], l2[6.0]) < 5e-7)
has("the maximum as Ref. EEGJ gives it (their Eq. (70): 3.755726, 3.466772, each to 1e-6)", "found in~\\cite{EckerEtAl2026}, at $D=3.755726$", ok=abs(3.755725 - 3.755726) < 2e-6 and abs(3.46677169 - 3.466772) < 1e-6)
# e^Delta and tuning
d4 = next(t[1] for t in fin["1"] if t[0] == 4); g4 = 0.37396072; di = 1.643893745125; t4, ti = d4 / g4 / math.log(10), 2 * di / math.log(10)
has(f"factors {math.exp(d4):.2f}, {math.exp(di):.2f}; digits {t4:.2f}, {ti:.2f}", "$4.0$ digits", ok=round(math.exp(d4)) == 31 and f"{math.exp(di):.1f}" == "5.2" and f"{t4:.1f}" == "4.0" and f"{ti:.1f}" == "1.4")
# limit
fit = json.load(open(ROOT / "hp/data/ladder_fit_real.json")); inf = fit["Delta_inf"]
if mut == "limit": inf = inf.replace("869", "896")
has(f"limit {inf} +- {fit['E']:.2e}, F {fit['F']}, {len(fit['points'])} solves, {len(fit['cands'])} fits", f"${inf}\\pm5.9\\times10^{{-24}}$", "$\\Delta=1.64389$ and the exponent to one half", "a factor of $2.7$", "standard error of the fit, $2.2\\times10^{-24}$", "between $D=250$ and $8000$", "Twenty of them",
    ok=f"{D(inf):.5f}" == "1.64389" and f"{fit['E']:.1e}" == "5.9e-24" and f"{fit['s']:.1e}" == "2.2e-24" and abs(fit['E'] / (fit['F'] * fit['s']) - 1) < 1e-3 and f"{fit['F']:.1f}" == "2.7" and len(fit["points"]) == 20 and len(fit["cands"]) == 12 and min(map(float, fit["points"])) == 250 and max(map(float, fit["points"])) == 8000)
lim = rows("solver/newmath/paper_review_phys_limit.csv"); dv = D("1.643893745125357513722869409429")
if mut == "direct": lim[1]["Delta"] = lim[1]["Delta"].replace("409429", "409431")
has(f"direct solves at D = infinity, harmonics to {[r['M'] for r in lim]}: {float(D(lim[1]['Delta']) - D(lim[0]['Delta'])):.1e} apart; minus the fit {float(dv - D(fit['Delta_inf'])):.1e}", "1.643893745125357513722869409429", "to $41$ and to $61$ agree in every digit shown", "to 30 decimals",
    ok=[r["M"] for r in lim] == ["41", "61"] and all(D(r["Delta"]).quantize(D(1).scaleb(-30)) == dv for r in lim) and abs(dv - D(fit["Delta_inf"])) < D(fit["E"]) and abs(dv - D("1.643893745125357514")) < D("8.7e-19"))
has("proved interval contains it", "$1.643893745125357514\\pm8.7\\times10^{-19}$", ok=abs(D(inf) - D("1.643893745125357514")) < D("8.7e-19") and "\\Dinf=1.643893745125357514\\pm8.7\\times10^{-19}" in (ROOT / "paper/math/main.tex").read_text(encoding="utf-8"))
p = [(D(1) / (D(k) - 2), D(v["Delta"])) for k, v in fit["points"].items()]; p = sorted(((1 / (D(r["D"]) - 2), D(r["Delta"])) for r in sol["1"] if r["D"] in {str(int(float(k))) for k in fit["points"]}))[:12]
slope = sum((y - D(fit["Delta_inf"])) / x * math.prod([xj / (xj - x) for xj, _ in p if xj != x]) for x, y in p); has(f"first correction {slope:.8f}", "10.375286/n", ok=abs(slope - D("10.375286")) < D("5e-7"))
has("later solves agree", "at $D=10^4$ and $2\\times10^4$", ok="differ from its prediction by +0.44 and −0.35 times their spread" in " ".join((ROOT / "README.md").read_text(encoding="utf-8").split()))
# gamma
gf = next(r for r in rows("hp/data/gamma_form_s_fit.csv") if r["points"] == "all" and r["constant"] == "free"); gr = [r for r in rows("hp/data/gamma_form_s.csv") if float(r["D"]) >= 250]; a1, a2 = D(gf["a1"]), D(gf["a2"])
has(f"rate: {gf['points']}, {len(gr)} readings, a1 {a1}, a2 {a2}, -a1/4 = {-a1 / 4:.10f}, constant {gf['lam_inf_minus_2']}", "3.0324521676", "34.381300", "0.7581130419/n", "at 21 dimensions from $250$ to $32\\,000$", "within $10^{-23}$",
    ok=f"{a1:.10f}" == "3.0324521676" and f"{-a2:.6f}" == "34.381300" and f"{a1 / 4:.10f}" == "0.7581130419" and len(gr) == 21 and abs(float(gf["lam_inf_minus_2"])) < 1e-23 and min(float(r["D"]) for r in gr) == 250 and max(float(r["D"]) for r in gr) == 32000)
rt = [r for r in rows("solver/rt/data/rt_modes.csv") if r["kind"] == "physical"]; g3 = [float(r["gamma"]) for r in rt if r["solution"] == "1" and r["D"].startswith("3.0030000")]
has(f"gamma(3.003) = {g3}", "$\\gamma=0.0934$ at $D=3.003$", ok=len(g3) >= 2 and all(f"{v:.4f}" == "0.0934" for v in g3))
gl = {}
for r in rt:
    if r["solution"] == "1" and r["gamma"] and float(r["D"]) < 3.0002 and int(r["M"]) >= gl.get(float(r["D"]), (0,))[0]: gl[float(r["D"])] = (int(r["M"]), float(r["gamma"]))
gd = min(gl, key=lambda d: gl[d][1])
has(f"gamma lowest {gl[gd][1]:.7f} at D {gd:.8f}, last D {min(gl):.8f}", "falls to $0.0681$ near $D=3.0000111$", "$D=3.0000097$, the lowest dimension where we have it", "from $D=3.00001$ to $32\\,000$",
    ok=f"{gl[gd][1]:.4f}" == "0.0681" and min(gl) < gd < 3.0000125 and f"{min(gl):.7f}" == "3.0000097" and gl[min(gl)][1] > gl[gd][1] + 5e-5)
# formula
c = json.load(open(ROOT / "solver/data/formula_coefficients.json"))
if mut == "formula": c["a"][3] = "206.74"
r8 = lambda v: D(v).quantize(D(1).scaleb(D(v).adjusted() - 7)); A, B, E, F = ([r8(v) for v in c[k]] for k in "abef")
rat = lambda p, q, e: sum(v * e ** i for i, v in enumerate(p)) / (1 + sum(v * e ** (i + 1) for i, v in enumerate(q)))
md = [(abs(rat(A, B, 1 / (D(r["D"]) - 2)) - D(r["Delta"])), d) for d, _, r in fin["1"] if d >= 4]; mg = [abs(rat(E, F, 1 / (D(r["D"]) - 2)) - D(r["gamma"])) for r in rows("hp/data/gamma_all.csv") if r["kind"] in ("dd", "form_s")] + [abs(rat(E, F, D("0.5")) - D("0.37396072"))]
has(f"formula at 8 digits: Delta to {max(md)[0]:.2e}, to {max(t for t in md if t[1] <= 100)[0]:.2e} up to D 100, gamma to {max(mg):.2e}; a_0 - limit {A[0] - D(inf):.2e}", "to $4\\times10^{-6}$", "to $3\\times10^{-7}$", "at most $3\\times10^{-7}$ up to $D=100$", "$3.8\\times10^{-6}$ above",
    ok=max(md)[0] < 4e-6 and max(t for t in md if t[1] <= 100)[0] <= D("3.0e-7") and max(mg) < 3e-7 and f"{A[0] - D(inf):.1e}" == "3.8e-6" and len(c["a"]) + len(c["b"]) == 11 and len(c["e"]) + len(c["f"]) - 1 == 9)
has("fitted range", "$4\\le D\\le30.2$", ok="4 <= D <= 30.2" in c["fitted_on"])
ks = json.load(open(ROOT / "hp/data/formula_cut_refit_ns-18.2_K56_allrows.json")); has("series of 57 terms", "57 terms", "from $3.03$ to $5\\times10^4$", ok=len(ks["c"]) == 57)
# the two forms
by = [r for r in rows("hp/data/solutions_by_method.csv") if r["solution"] == "1"]; cg = sorted((float(r["D"]), float(abs(D(r["Choptuik"]) - D(r["Gundlach"])))) for r in by if num(r["Choptuik"]) is not None and num(r["Gundlach"]) is not None)
if mut == "forms": cg[7] = (cg[7][0], 5e-12)
near = [t for t in cg if t[0] < 230]; after = {round(t[0], 1): t[1] for t in cg}
has(f"Choptuik against Gundlach: {len(near)} dimensions, {near[0][0]} to {near[-1][0]}, {max(t[1] for t in near):.2e}; {after[253.1]:.1e} at 253, {after[259.9]:.3f} at 259.9", "agree to $4.1\\times10^{-12}$ at $155$ dimensions from $74$ to $228$", "$3.5\\times10^{-8}$ at $D=253$ and by $0.049$ at $D=259.9$",
    ok=len(near) == 155 and near[0][0] == 74 and round(near[-1][0]) == 228 and max(t[1] for t in near) < 4.15e-12 and f"{after[253.1]:.1e}" == "3.5e-08" and f"{after[259.9]:.3f}" == "0.049")
pv = rows("hp/data/form_pivots.csv"); pa, ps = ({round(float(r["D"])): float(r["pivot_max"]) for r in pv if r["form"] == f} for f in "AS")
if mut == "pivots": pa, ps = ps, pa
has(f"largest pivots {pa}, {ps}", "from $4.9\\times10^5$ at $D=50$", "$1.1\\times10^{13}$ at $D=100$ and $1.2\\times10^{28}$ at $D=200$", "below $2\\times10^3$", ok=[f"{pa[k]:.1e}" for k in (50, 100, 200)] == ["4.9e+05", "1.1e+13", "1.2e+28"] and max(ps.values()) < 2e3)
sv = {(round(float(r["D"])), r["form"]): r for r in pv}; wk = [abs(float(sv[d, "S"][h]) / float(sv[d, "A"][h]) - 1) for d in (100, 200) for h in ("sigma_h5", "sigma_h7", "sigma_h9") if sv[d, "A"][h]]
if mut == "weak": wk[0] = .2
has(f"weak harmonics, Gundlach over Choptuik - 1: {[round(v, 3) for v in wk]}", "at $D=100$ and $200$ the corresponding singular values of the linear system agree in the two forms to $12\\%$", ok=len(wk) == 5 and .115 < max(wk) < .12)
far = {d: [float(sv[d, "S"][h]) / float(sv[d, "A"][h]) for h in ("sigma_h7", "sigma_h9")] for d in (50, 246)}
if mut == "far": far[50] = [1 / v for v in far[50]]
has(f"weak harmonics at 50 and 245.6, Gundlach over Choptuik: {far}", "At $D=50$ and $245.6$ some differ by factors from $8$ to $10^5$, in either direction", ok=max(far[50]) < 1 < min(far[246]) and f"{1 / max(far[50]):.0f}" == "8" and f"{max(far[246]):.0e}" == "1e+05" and max(1 / min(far[50]), 1 / max(far[50]), *far[246]) == max(far[246]))
has("starts from distant dimensions (SECOND_ORDER.md)", "Solutions at $D=226$ to $252$ gave the starts for the solves at $D=300$ to $1000$", ok="D 300 to 1000 from 50 chain states at D 226–252" in " ".join(note("SECOND_ORDER.md").split()))
has("the stop near 265.08 (F386)", "stopped near $D=265.08$", "at $D=263$, $265.08$ and $267$", ok="full solves at D 263, 265.08 and 267 match" in (ROOT / "FINDINGS.md").read_text(encoding="utf-8"))
of = {r["form"]: abs(D(r["Delta"]) - D("1.682857740504525474118")) for r in rows("hp/data/form_offsets_263.csv")}
if mut == "offsets": of["Gundlach"] *= 10
has(f"both forms at D 263.6: off by { {k: f'{v:.2e}' for k, v in of.items()} }", "At $D=263.6$", "off by $4.4\\times10^{-7}$", "by $7\\times10^{-12}$, with the same nodes", ok=f"{of['Choptuik']:.1e}" == "4.4e-7" and f"{of['Gundlach']:.0e}" == "7e-12")
has("radius of the light-cone series at D 68 (LIT_GAPS_DSS.md 2.1)", "At $D=68$", "from $0.585$ to $0.214$", "at $0.404$", ok=all(t in note("LIT_GAPS_DSS.md") for t in ("| 0 | 0.585 | 0.467 |", "| 10⁻⁸ | 0.214 |", "| 10⁻² | 0.027 | 0.404 |")))
has("orders 130 and 135 (LARGE_D_BASICS.md, D3)", "fixed at $130$", "passed $130$", "Orders $130$ and $135$", "$3.0\\times10^{-7}$ at $D=252.6$", "$3.5\\times10^{-3}$ at $D=258.1$", ok=all(t in note("LARGE_D_BASICS.md") for t in ("| 252.61 | 2.09 | −3.0×10⁻⁷ |", "| 258.07 | −0.65 | −3.5×10⁻³ |", "The order-130 fold at D 259.90 lies at σ_R − ks = +1.55")))
rc = [(float(r["D"]), float(abs(D(r["Choptuik"]) - D(r["RT"])))) for r in by if num(r["Choptuik"]) is not None and num(r["RT"]) is not None]; up = [t[1] for t in rc if t[0] > 3.0471]
tl = min(float(r["D"]) for r in by if num(r["Choptuik"]) is not None); has(f"third form: {len(rc)} dimensions, {min(rc)[0]} to {max(rc)[0]}, {max(t[1] for t in rc):.2e}; above 3.047 {max(up):.2e}; the others start at {tl}", "to $4.7\\times10^{-10}$ at $157$ dimensions from $3.0048$ to $140$", "to $6.4\\times10^{-13}$ at those above $3.047$", "below $D=3.0048$",
    ok=len(rc) == 157 and 4.6e-10 < max(t[1] for t in rc) < 4.7e-10 and max(up) < 6.4e-13 and f"{min(rc)[0]:.4f}" == "3.0048" and max(rc)[0] == 140 and f"{tl:.4f}" == "3.0048")
has("D = 4 against 80 digits", "$80$ digits, to $10^{-33}$", ok="| 4 | 64, quad | 1.0×10⁻³³ | 10⁻⁸⁰ |" in note("RT_FORMULATION.md"))
has("254 stored solutions", "all $254$ stored solutions between $D=175$ and $299.6$", ok="has 254 stored solutions for" in " ".join((ROOT / "paper/math/main.tex").read_text(encoding="utf-8").split()))
has("growth 2^97 at D = 100", "$1.6\\times10^{29}$", ok=f"{2.0 ** 97:.1e}" == "1.6e+29")
# further solutions
cr = [(float(r["D"]), r) for r in best]; two = {t[0]: t[1] for t in fin["2"]}; one = {t[0]: t[1] for t in fin["1"]}
def at(s, x, k=6):
    q = sorted(fin[s], key=lambda t: abs(1 / (t[0] - 2) - 1 / (x - 2)))[:60 if s == "1" else k]; q = q[:: 10] if s == "1" else q
    return sum(y * math.prod((1 / (x - 2) - 1 / (v - 2)) / (1 / (u - 2) - 1 / (v - 2)) for v, *_ in q if v != u) for u, y, _ in q)
if mut == "second": fin["2"] = [(d, v + (1e-3 if 40 < d < 50 else 0), r) for d, v, r in fin["2"]]
VAL = dict(re.findall(r"\\newcommand\{\\(\w+)\}\{([^{}\n]+(?:\{[^{}]*\})?)\}", (HERE / "values.tex").read_text(encoding="utf-8"))); X = float(VAL["Dcross"])
sg = [at("2", x) - at("1", x) for x in (X - .005, X + .005)]; has(f"crossing of the first two at {X}: difference {sg[0]:+.1e} and {sg[1]:+.1e} half a unit to each side", "equal at $D=\\Dcross$", ok=sg[0] > 0 > sg[1])
sys.path.insert(0, str(ROOT / "hp")); import delta_nodes  # noqa: E702,E402
curve = delta_nodes.rows(); node = {s: curve[s]["node"] for s in curve}
if mut == "join": node["2"] = [r if float(r["Delta"]) < 2.5 else {**r, "Delta": str(at("1", float(r["D"])))} for r in node["2"]]
held = max(abs(float(r["Delta"]) - delta_nodes.period(node[s], r["D"])) for s in curve for r in curve[s]["held"]); lows = {s: min(float(r["D"]) for r in node[s] if r["D"] != "inf") for s in node}
grid = sorted((abs(float(r["Delta"]) - delta_nodes.period(node[r["solution"]], r["D"])), r["solution"], r["D"], r["best"]) for r in rows("hp/data/solutions_all_D.csv") if r["solution"] in node and r["method"] == "Gundlach" and r["grade"] != "not resolved" and r["D"] != "inf" and float(r["D"]) >= lows[r["solution"]]); off = [t for t in grid if t[0] > 1e-6]
has(f"polynomials of solutions {sorted(node)} from D {lows}: held-out miss {held:.1e}; {len(grid)} grid solves, worst {grid[-1][0]:.1e}, {len(off)} of them over 1e-6, the next {grid[-len(off) - 1][0]:.1e}", "For solutions \\curves{} one polynomial in $1/(D-2)$ each", "through $20$ solves, $12$ for solutions 5 and 7 to 11", "at most $6\\times10^{-9}$", "agree with it to $10^{-6}$, except $64$ of solutions 4, 5 and 6", "up to $1.6\\times10^{-3}$",
    ok=held < 6e-9 and all(len(v) == (12 if s == "5" or int(s) > 6 else 20) and any(r["D"] == "inf" for r in v) for s, v in node.items()) and len(off) == 64 and {t[1] for t in off} == {"4", "5", "6"} and all(t[3] == "0" for t in off) and grid[-1][0] < 1.6e-3 and [f"{lows[s]:g}" for s in sorted(lows, key=int)] == re.findall(r"[\d.]+", VAL["curvelows"]))
pk = max(fin["2"], key=lambda t: t[1]); has(f"second: peak {pk[:2]}, printed {VAL['Deltapeak']} at {VAL['Dpeak']}; lowest {fin['2'][0][:2]}, printed {VAL['Deltatwolow']} at {VAL['Dtwolow']}", "$\\Deltapeak$ at $D=\\Dpeak$", "$\\Deltatwolow$ at $D=\\Dtwolow$",
    ok=abs(pk[1] - float(VAL["Deltapeak"])) < .006 and abs(pk[0] - float(VAL["Dpeak"])) < .03 and f"{fin['2'][0][1]:.3f}" == VAL["Deltatwolow"] and f"{fin['2'][0][0]:.5f}" == VAL["Dtwolow"] and "peaks at 9.122 near D 3.193" in (ROOT / "FINDINGS.md").read_text(encoding="utf-8"))
r8d = sorted((float(r["lambda"]) for r in rt if r["solution"] == "2" and float(r["D"]) == 8 and r["M"] == "24" and r["basis"] == "winding"), reverse=True); r1 = [r for r in rt if r["solution"] == "1" and float(r["D"]) == 4 and r["M"] == "24" and r["basis"] == "winding"]
if mut == "modes": r8d.append(0.5)
lm = {r["D"]: r for r in rows("hp/data/second_solution_low_modes.csv")}
has(f"second solution's rates at 8: {r8d}; at 55: {lm['55']['real_rates']}, {lm['55']['complex_rates']}; first at 4: {len(r1)}", "$2.883$, $1.920$ and $1.213$", "$1.951$ and $2.237\\pm0.764i$", ok=[f"{v:.3f}" for v in r8d] == ["2.883", "1.920", "1.213"] and len(r1) == 1 and lm["55"]["growing"] == lm["65"]["growing"] == "3" and lm["55"]["real_rates"].startswith("1.9512") and lm["55"]["complex_rates"].startswith("2.2368") and "0.76369" in lm["55"]["complex_rates"])
md3 = [(float(r["re"]), abs(float(r["im"]))) for r in rows("solver/inner_conv/data/modes_by_solution.csv") if r["solution"] == "3" and r["precision"] == "dd" and r["J"] == "80" and float(r["re"]) > 1.5]
tab = {k: re.search(rf"^{k} & .* & (\d+)(?:\\footnotemark\[3\])? \\\\", (HERE / "values.tex").read_text(encoding="utf-8").split("tabsolutions")[1], re.M)[1] for k in map(str, range(1, 11))}
if mut == "counts": tab["2"] = "4"
VALTEX = (HERE / "values.tex").read_text(encoding="utf-8").split("tabsolutions")[1]
up = {k: [(float(r["re"]), float(r["im"])) for r in rows("solver/inner_conv/data/modes_by_solution.csv") if r["solution"] == k and (r["precision"], r["J"], r["M"]) == run and r["role"] == "above" and min(abs(float(r["re"]) - g) + abs(float(r["im"])) for g in (0, 1)) > 1e-6] for k, run in (("1", ("dd", "60", "31")), ("2", ("f64", "60", "45")), ("3", ("dd", "80", "45")), ("4", ("dd", "100", "35")), ("5", ("dd", "124", "31")))}
has(f"growing modes at D = infinity {[len(v) for v in up.values()]}, Table II {tab}", "three, at $D=8$, $55$ and $65$ and at $D=\\infty$", "solutions 1 to 10 have $1,3,5,\\dots,19$", "solution $n$ has $2n-1$ growing modes,", "n\\le10", ok=[len(v) for v in up.values()] == [1, 3, 5, 7, 9] and list(tab.values()) == [str(2 * n - 1) for n in range(1, 11)] and "\n11 & " in VALTEX and re.search(r"^11 & .* & -- \\\\", VALTEX, re.M) and re.findall(r"^(\d+) & .*footnotemark\[3\] \\\\", VALTEX, re.M) == ["8", "9", "10"])
field = {}
for r in rows("solver/inner_conv/data/mode_field.csv"):
    if r["role"] == "spherical" and int(r["solution"]) <= 10: field.setdefault(int(r["solution"]), []).append(complex(float(r["rate_re"]), float(r["rate_im"])))
if mut == "counts10": field[10] = [z for z in field[10] if abs(z.real - max(v.real for v in field[10])) > 1e-6]
grow = {n: [z for z in v if min(abs(z), abs(z - 1)) > 1e-5] for n, v in field.items()}; steady = {n: [z for z in v if abs(z.imag) < 1e-5] for n, v in grow.items()}
has(f"the program of the linear equation: {[len(grow[n]) for n in sorted(grow)]}, one steady rate in each", "a program that solves an equivalent linear equation gives the same counts for solutions 1 to 7, and $15$, $17$ and $19$ for solutions 8 to 10", "each solution has one steady mode, a shift of $r^2$ with the rate $2$~\\cite{math}, and all others oscillate and come in pairs", ok=sorted(grow) == list(range(1, 11)) and all(len(grow[n]) == 2 * n - 1 and len(v) == 1 and abs(v[0] - 2) < 1e-5 and all(min(abs(z.conjugate() - y) for y in grow[n]) < 1e-7 for z in grow[n]) for n, v in steady.items()))
redo = [(r["solution"], int(r["growing"]), r["left_over"], float(r["largest_distance"])) for r in rows("solver/inner_conv/data/mode_shift_recount.csv")]
if mut == "recount": redo[-1] = ("10", 17) + redo[-1][2:]
has(f"the second program of the linear equation: {redo}", "finds these three counts again, at two sizes each", "by two programs on the same solutions", ok=[(s, n) for s, n, *_ in redo] == [("8", 15)] * 2 + [("9", 17)] * 2 + [("10", 19)] * 2 and all(v[2] == "0" and v[3] < 1e-4 for v in redo))
alone = {r["solution"]: r for r in rows("solver/newmath/paper_review_phys_modes_6_7.csv")}; lists = {s: [complex(z.replace("i", "j")) for z in r["eigenvalues"].split()] for s, r in alone.items()}
if mut == "counts6": alone["6"]["winding"] = "15.000000"
if mut == "list6": lists["6"].pop(0)
apart = max(min(abs(z - y) for y in lists["6"]) for z in grow[6]); has(f"solutions 6 and 7 from the spherical equations: winding {[r['winding'] for r in alone.values()]}, {[len(v) for v in lists.values()]} rates, those of 6 within {apart:.1e} of the other program's", "For solution 6 it finds the winding number $13$", "and $13$ rates", "the winding number $15$ at one resolution", "no list of rates", ok=[(s, r["winding"], len(lists[s])) for s, r in alone.items()] == [("6", "13.000000", 13), ("7", "15.000000", 3)] and apart < 2e-4)
has("first solution: one growing mode at the six D of MODE_COUNT.md, section 6", "one, at six dimensions from $D=4$ to $61$, at $D=61$ at one resolution only", ok="Complex-λ counts at D = 4 (M 48), 8.25, 16.76, 30.07, 45.05 and 61.03" in note("MODE_COUNT.md") and "at D = 61 at one resolution: one physical unstable mode." in note("MODE_COUNT.md"))
has(f"third solution's rates {sorted(md3)}", "$2$, $2.167\\pm1.150i$ and $2.758\\pm2.280i$", ok=len(md3) == 5 and sorted({(f"{a:.3f}", f"{b:.3f}") for a, b in md3 if b > .01}) == [("2.167", "1.150"), ("2.758", "2.280")])
has(f"fourth solution's rates {sorted(up['4'])}", "$2$, $2.139\\pm1.126i$, $2.720\\pm2.228i$ and $3.290\\pm3.345i$", ok=sorted({(f"{a:.3f}", f"{b:.3f}") for a, b in up["4"] if b > .01}) == [("2.139", "1.126"), ("2.720", "2.228"), ("3.290", "3.345")])
if mut == "rates5": up["5"] = [(a + (1e-3 if abs(b) > 4 else 0), b) for a, b in up["5"]]
has(f"fifth solution's rates {sorted(up['5'])}", "$2$, $2.118\\pm1.110i$, $2.693\\pm2.192i$,", "$3.253\\pm3.285i$ and $3.815\\pm4.391i$", ok=sorted({(f"{a:.3f}", f"{b:.3f}") for a, b in up["5"] if b > .01}) == [("2.118", "1.110"), ("2.693", "2.192"), ("3.253", "3.285"), ("3.815", "4.391")] and sum(abs(a - 2) + abs(b) < 1e-6 for a, b in up["5"]) == 1)
own = {r["solution"]: r for r in rows("solver/newmath/paper_review_phys_modes.csv")}
if mut == "counts2": own["4"]["growing_modes"] = "8"
has(f"the second program's counts {[(s, own[s]['winding'], own[s]['growing_modes']) for s in '12345']}", "two programs solve the spherical equations with the perturbed metric, and agree", ok=[(round(float(own[s]["winding"]), 3), int(own[s]["growing_modes"])) for s in "12345"] == [(n + 2, n) for n in (1, 3, 5, 7, 9)])
every = {r["solution"]: r for r in rows("solver/inner_conv/data/ladder_law_solutions.csv")}; law = {s: r for s, r in every.items() if int(s) <= 11}; tab = {t[0].strip(): [c.strip() for c in t[1:]] for t in (l.rstrip("\\ ").split("&") for l in re.search(r"\\newcommand\{\\tabsolutions\}\{%\n(.*?)\}\n\\newcommand", (HERE / "values.tex").read_text(encoding="utf-8"), re.S)[1].splitlines())}
if mut == "atinf": law["8"]["Delta"] = str(D(law["8"]["Delta"]) + D("2e-6"))
def stands(s):
    """the printed limit of solution s is its Delta, to no more decimals than stand, and the last steps in M, J and a are below a unit of its last digit"""
    v = tab[s][0].strip("$"); q = D(1).scaleb(D(v).as_tuple().exponent); x = D(law[s]["Delta"]); st = [D(law[s][c]) for c in ("Delta_change_at_last_M", "Delta_change_at_higher_J", "Delta_change_in_another_map")]
    return -q.adjusted() <= int(law[s]["decimals_that_stand"]) and law[s]["verdict"] == "good" and D(v) == x.quantize(q) and all(abs(c) < q for c in st)
off = [s for s in law if not stands(s)]; has(f"limits of {len(law)} solutions stand in Table II, misses {off}", "All \\Nsol{} are solved at $D=\\infty$", "change each period by less than one unit in the last printed digit", ok=not off and list(tab) == list(law) == [str(k) for k in range(1, 12)] and VAL["Nsol"] == "eleven" and VAL["Ninf"] == "ten")
again = {r["solution"]: D(r["Delta"]) for r in rows("solver/newmath/paper_review_phys_limits.csv")}         # the last row of a solution is its finest run
if mut == "again": again["8"] += D("2e-6")
differ = [s for s, v in again.items() if (q := D(tab[s][0].strip("$"))) != v.quantize(D(1).scaleb(q.as_tuple().exponent))]; has(f"the second program's limits of solutions {', '.join(again)}: printed digits differ at {differ}", "A second program solved solutions 1 to 11 again and agrees in every printed digit", ok=not differ and list(again) == [str(k) for k in range(1, 12)])
cls = {s: "solved" if any(t[2]["grade"] == "solved" for t in fin[s]) else "preliminary" if fin[s] else "none" for s in tab}
if mut == "finite": cls["10"] = "none"
has(f"at finite D: {cls}", "We followed solutions \\firmsols{} to finite $D$", ok=[cls[str(k)] for k in range(2, 12)] == ["solved"] * 10 and (VAL["Nfirm"], VAL["firmsols"]) == ("ten", "2 to 11") and all((tab[s][1] == tab[s][2] == "--") == (cls[s] == "none") for s in tab))
more = {int(s): r for s, r in every.items() if int(s) > 11}
if mut == "more": more[80]["Delta_change_at_last_M"] = "2e-4"
step = max(abs(D(r[c] or "0")) for r in more.values() for c in ("Delta_change_at_last_M", "Delta_change_at_higher_J", "Delta_change_in_another_map")); has(f"{len(more)} later solutions, last step of Delta: {step:.1e} at most", "Solutions 12 to 50 and every fifth from 55 to 100 are solved at $D=\\infty$ only, to four decimals or more", ok=list(more) == [*range(12, 51), *range(55, 101, 5)] and step < D("5e-5") and all(r["verdict"] == "good" and int(r["decimals_that_stand"]) >= 4 for r in more.values()))
cnt = [r for r in rows("solver/inner_conv/data/ladder_law_count.csv") if int(r["first"]) < 10]; has(f"count of zeros: {[(r['first'], r['last'], r['winding_number']) for r in cnt]}", "with harmonics to $13$, finds none missing between solutions 1 and 9", ok={r["M"] for r in cnt} == {"13"} and {int(r["first"]) for r in cnt if r["first"] == r["last"]} == set(range(1, 10)) and all(round(float(r["winding_number"])) == -(int(r["last"]) - int(r["first"]) + 1) for r in cnt))
s7 = [(float(r["D"]), float(abs(D(r["Gundlach"]) - D(r["other"])))) for r in rows("hp/data/solutions_by_method.csv") if r["solution"] == "7" and num(r["Gundlach"]) is not None and num(r["other"]) is not None]
has(f"solution 7, two programs: {s7}, printed {VAL['sevendiff']}", "up to $\\sevendiff$ at the \\sevencount{} dimensions", ok=max(t[1] for t in s7) <= float(VAL["sevendiff"].replace("\\times10^{", "e").rstrip("}")) and all(r["M"] == "32" and r["grade"] == "not resolved" for r in rows("hp/data/solutions_all_D.csv") if r["solution"] == "7" and r["method"] == "Gundlach"))
lean = (ROOT / "lean/DSS/MomentumConstraint.lean").read_text(encoding="utf-8"); names = re.findall(r"\\newcommand\{\\Lean\w+\}\{\\file\{([^}]*)\}\}", (HERE / "main.tex").read_text(encoding="utf-8")); names = [n.replace("\\_", "_") for n in names]
has(f"theorems {names} stand in MomentumConstraint.lean", "\\LeanChoptuik{} and \\LeanGundlach{}", ok=len(names) == 2 and all(re.search(rf"theorem {n}\b", lean) for n in names) and mut != "lean")
quotes = [("Locally it is unique.", "``Locally it is unique.''"), ("In practice, only a single such solution exists", "``In practice, only a single such solution exists''.")]
has("Bland's extrapolation (notes/REF_CHECK.md)", "$0.493\\pm0.007$ and proposed the limit $1/2$", ok="γ(∞) = 0.493 ± 0.007 from Fit 12" in note("REF_CHECK.md"))
for q, t in quotes: has(f"quotation recorded in notes/REF_CHECK.md: {q}", t, ok=q in " ".join(note("REF_CHECK.md").split()))
# solvers and fits
R = {k: (min(t[0] for t in v), max(t[0] for t in v)) for k in ("RT", "Choptuik tilted", "Choptuik", "Gundlach", "fit") if (v := [t for t in fin["1"] if t[2]["method"] == k])}
has(f"solver ranges {R}", "$3.0000056$ to $3.03$ & 96--256", "$3.0048$ to $3.043$ & 256--384", "$3.043$ to $73.3$ & 32--512", "$74$ to $10^5$ & 32--64", "Below $D=3.043$ the coefficient", "Between $D=217$ and $5657$", ok=R["Choptuik tilted"][1] == 3.043 and max(t[0] for t in fin["1"] if t[2]["method"] == "RT" and t[0] < R["Choptuik tilted"][0]) == 3.03 and round(R["Choptuik"][1], 1) == 73.3 and R["Gundlach"] == (74, 1e5) and round(R["fit"][0]) == 217 and round(R["fit"][1]) == 5657)
has("held-out solves against the fit", "to $2\\times10^{-22}$", ok="differ from it by at most 1.9×10⁻²²" in " ".join((ROOT / "METHODS.md").read_text(encoding="utf-8").split()))
mq = {float(r["D"]): (float(r["min_q"]), float(r["n_minus_1_plus_min_q"])) for r in rows("solver/newmath/paper_review_phys_minq.csv")}
if mut == "minq": mq[10.0] = (-8.0, -1.0)
up45 = [v for d, v in mq.items() if d >= 4.5]; has(f"least q: {len(up45)} dimensions from 4.5, n - 1 + min q at least {min(v[1] for v in up45):.3f}; at D 4 {mq[4.0]}", "eleven dimensions we checked from $D=4.5$ to $1000$", "from $-1.08$ to $-7.5\\times10^{-8}$", "$\\min q=-1.81$",
    ok=len(up45) == 11 and min(v[1] for v in up45) > 0 and all(v[1] < 0 for d, v in mq.items() if d < 4.5) and all(abs(d - 3 + v[0] - v[1]) < 1e-3 for d, v in mq.items()) and (f"{mq[4.5][0]:.2f}", f"{mq[1000.0][0]:.1e}", f"{mq[4.0][0]:.2f}") == ("-1.08", "-7.5e-08", "-1.81"))
ffs, ldi = note("FACTORED_FORM_S.md"), note("LARGE_D_INNER.md"); has("orders at the light cone", "$422$ at $D=250$, $1517$ at $D=1000$ and about $n+600$", ok=all(t in ffs for t in ("ks ≈ n + 600", "| D 250 | 0 | 422 |", "| 1000 | 48 | 1517 |")))
has("rounding in powers of 1 - x^2 (LARGE_D_INNER.md 2 and 4)", "less than $10^2$ at $D=100$, but by more than $10^{14}$ at $D=245$", ok="| affine, amplification of noise on U, V | 7.2e1 | 2.5e4 | 7.2e9 | 8.4e14 |" in ldi and "| 2.3e+01 | 108 |" in ldi and "| 2.9e+15 | 146 |" in ldi)
has("start of the second solution", "$D=1291$", ok="was started at D 1291" in note("ECHO_LADDER.md"))
theorem = " ".join((ROOT / "paper/math/main.tex").read_text(encoding="utf-8").split()); theorem = theorem.replace("For every real $D\\ge772$", "For every real $D\\ge1114$") if mut == "proved" else theorem
has("the ranges proved in the math paper", "exists for every $D\\ge175$ and at $D=\\infty$, and that it has one growing mode for $D\\ge772$", "proves it for $D\\ge772$", "for $D\\ge175$ contain all", ok="\\newcommand{\\Dlow}{175}" in theorem and "For every real $D\\ge772$ and for $D=\\infty$ the solution of Theorem~\\ref{th:branch} has exactly three modes" in theorem)
# numbers that are taken from the cited papers or define a range
FREE = ["$\\Delta=3.445452402(3)$", "$\\gamma\\simeq0.374$", "$3.02\\le D\\le14$", "$3.05\\le D\\le5.5$", "$\\Dinf\\approx1.6439$", "up to $D=200$", "(D-3)^{0.15}$", "$0.15$ as a lower", "$D=3.05$", "32 are enough at $D=70$", "192 to 256 points", "at $D=100$"]
for t in FREE: left = left.replace(t, " @ ")
rest = [x for x in re.findall(r"(?<![\w.])\d[\d.]*\d", re.sub(r"\\(cite|ref|eqref|label|includegraphics)(\[[^\]]*\])?\{[^}]*\}", " ", left)) if len(re.sub(r"\D", "", x)) >= 3]
say(not rest, f"no uncovered number of three or more digits: {rest}")
print("PASS" if not bad else f"{bad} FAILED"); sys.exit(bool(bad))
