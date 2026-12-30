#!/usr/bin/env python3
"""check_paper.py [--mutate=NAME]: the numbers printed in main.tex against the files of the repository. Every number of three or more digits must be covered by a check or stand in FREE with its reason.
The tables come from values.tex, which make_values.py --check compares with the data. Exit 1 on a miss.
Mutations, each must fail: limit, direct, forms, pivots, weak, far, offsets, minq, published, lean, proved, kind (a solution taken from the count at D >= 175), points (the points in time at D 70), digit (a digit of the text), extra (an uncovered number in the text). Not checked here: the solves themselves and the bibliography."""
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
best = [r for r in rows("hp/data/solutions_all_D.csv") if r["best"] == "1" and r["grade"] == "solved" and (r["solution"], r["D"]) != ("2", "6.5")]; sol = {}
for r in best: sol.setdefault(r["solution"], []).append(r)
fin = {s: sorted(((float(r["D"]), float(r["Delta"]), r) for r in v if r["D"] != "inf"), key=lambda t: t[0]) for s, v in sol.items()}
# range, maximum, minimum, low end
lo, hi = fin["1"][0], fin["1"][-1]
has("lowest and highest D", "$D=3.0000056$", "Solutions up to $D=10^5$", ok=f"{lo[0]:.7f}" == "3.0000056" and hi[0] == 1e5)
m = [t for t in fin["1"] if 3.7 <= t[0] <= 3.81]; top = max(m, key=lambda t: t[1]); mx = re.search(r"\| double-double points at D = 3\.70–3\.80[^|]*\| ([\d.]+) \| ([\d.]+) \|", (ROOT / "README.md").read_text(encoding="utf-8"))
has(f"maximum {mx.groups()} (lowD_max.py), highest solved point {top[:2]}", "$3.46677169$, at $D=3.755725$", ok=mx.groups() == ("3.755725", "3.46677169") and 0 <= 3.46677169 - top[1] < 1e-5 and abs(top[0] - 3.755725) < .005)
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
    "at $258$ dimensions, and we have computed values at $31$ of them", "The $27$ up to $D=4.25$ agree with ours to $2.6\\times10^{-6}$", "$5.9\\times10^{-5}$ at $D=5$", "$5.1\\times10^{-4}$ at $D=5.5$", "at $D=5.75$ and $6$", "agree with ours to $5\\times10^{-7}$",
    ok=len(t3) == 258 and len(sh) == 31 and len(lo3) == 27 and max(t[1] for t in lo3) < 2.6e-6 and f"{hi3[5.0]:.1e}" == "5.9e-05" and f"{hi3[5.5]:.1e}" == "5.1e-04" and max(l2[5.75], l2[6.0]) < 5e-7)
has("the maximum as Ref. EEGJ gives it (their Eq. (70): 3.755726, 3.466772, each to 1e-6)", "found in Ref.~\\cite{EckerEtAl2026}, at $D=3.755726$", ok=abs(3.755725 - 3.755726) < 2e-6 and abs(3.46677169 - 3.466772) < 1e-6)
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
rt = [r for r in rows("solver/rt/data/rt_modes.csv") if r["kind"] == "physical"]
gl = {}
for r in rt:
    if r["solution"] == "1" and r["gamma"] and float(r["D"]) < 3.0002 and int(r["M"]) >= gl.get(float(r["D"]), (0,))[0]: gl[float(r["D"])] = (int(r["M"]), float(r["gamma"]))
has(f"lowest D with an exponent {min(gl):.8f}", "from $D=3.00001$ to $32\\,000$", ok=f"{min(gl):.7f}" == "3.0000097")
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
has("starts from distant dimensions (SECOND_ORDER.md)", "Solutions at $D=226$ to $252$ gave the starts for the solutions at $D=300$ to $1000$", ok="D 300 to 1000 from 50 chain states at D 226–252" in " ".join(note("SECOND_ORDER.md").split()))
of = {r["form"]: abs(D(r["Delta"]) - D("1.682857740504525474118")) for r in rows("hp/data/form_offsets_263.csv")}
if mut == "offsets": of["Gundlach"] *= 10
has(f"both forms at D 263.6: off by { {k: f'{v:.2e}' for k, v in of.items()} }", "At $D=263.6$, with the same nodes", "an error of $4.4\\times10^{-7}$", "one of $7\\times10^{-12}$", ok=f"{of['Choptuik']:.1e}" == "4.4e-7" and f"{of['Gundlach']:.0e}" == "7e-12")
has("radius of the light-cone series at D 68 (LIT_GAPS_DSS.md 2.1)", "At $D=68$", "from $0.585$ to $0.214$", "at $0.404$", ok=all(t in note("LIT_GAPS_DSS.md") for t in ("| 0 | 0.585 | 0.467 |", "| 10⁻⁸ | 0.214 |", "| 10⁻² | 0.027 | 0.404 |")))
has("orders 130 and 135 (LARGE_D_BASICS.md, D3)", "fixed at $130$", "passed $130$", "Orders $130$ and $135$", "$3.0\\times10^{-7}$ at $D=252.6$", "$3.5\\times10^{-3}$ at $D=258.1$", ok=all(t in note("LARGE_D_BASICS.md") for t in ("| 252.61 | 2.09 | −3.0×10⁻⁷ |", "| 258.07 | −0.65 | −3.5×10⁻³ |", "The order-130 fold at D 259.90 lies at σ_R − ks = +1.55")))
rough = {r["D"] for r in rows("hp/data/solutions_all_D.csv") if r["solution"] == "1" and r["method"].startswith("Choptuik") and r["grade"] != "solved"}
rc = [(float(r["D"]), float(abs(D(r["Choptuik"]) - D(r["RT"])))) for r in by if num(r["Choptuik"]) is not None and num(r["RT"]) is not None and r["D"] not in rough]; up = [t[1] for t in rc if t[0] > 3.0471]
tl = min(float(r["D"]) for r in by if num(r["Choptuik"]) is not None and r["D"] not in rough); has(f"third form: {len(rc)} dimensions, {min(rc)[0]} to {max(rc)[0]}, {max(t[1] for t in rc):.2e}; above 3.047 {max(up):.2e}; the others start at {tl}", "to $4.7\\times10^{-10}$ at $134$ dimensions from $3.0062$ to $140$", "to $6.4\\times10^{-13}$ at those above $3.047$", "Below $D=3.0062$ all values",
    ok=len(rc) == 134 and 4.6e-10 < max(t[1] for t in rc) < 4.7e-10 and max(up) < 6.4e-13 and f"{min(rc)[0]:.4f}" == "3.0062" and max(rc)[0] == 140 and f"{tl:.4f}" == "3.0062")
has("D = 4 against 80 digits", "$80$ digits, to $10^{-33}$", ok="| 4 | 64, quad | 1.0×10⁻³³ | 10⁻⁸⁰ |" in note("RT_FORMULATION.md"))
near = {k: [float(r["D"]) for r in rows("hp/data/solutions_all_D.csv") if r["solution"] == "1" and r["best"] == "1" and r["D"] != "inf" and 175 <= float(r["D"]) <= 299.6 and (r["method"] == "fit") == (k == "ladder_fit")] for k in ("direct", "ladder_fit")}; near["direct"] = near["direct"][1:] if mut == "kind" else near["direct"]

has("solutions and values of the fit inside the enclosures", "all $68$ stored solutions between $D=175$ and $267$, and $186$ values, up to $D=290$, of the fit", ok=[(len(v), max(v)) for v in near.values()] == [(68, 267.0), (186, 290.0)] and "has 68 stored solutions for" in " ".join((ROOT / "paper/math/main.tex").read_text(encoding="utf-8").split()))
one = [r for r in rows("hp/data/solutions_all_D.csv") if r["solution"] == "1" and r["grade"] == "solved" and r["best"] == "1" and r["D"] != "inf"]
span = lambda m, lo, hi: {int(r["M"]) for r in one if r["method"] == m and lo <= float(r["D"]) <= hi and r["M"] not in ("", "0")}
has("points in time", "192 to 256 per period of the field at the lowest $D$, where 32 are enough at $D=70$", "$3.0000056$ to $3.03$ & 96--256", "$3.0425$ to $3.043$ & 384", "$3.043$ to $73.3$ & 32--512", "$74$ to $10^5$ & 32--64", ok=span("RT", 3, 3.0002) <= {192, 256} and span("Choptuik", 69, 71) == {48 if mut == "points" else 32} and span("Choptuik tilted", 3, 4) == {384} and all((min(s), max(s)) == t for s, t in ((span("RT", 3, 3.0425), (96, 256)), (span("Choptuik", 3, 80), (32, 512)), (span("Gundlach", 74, 1e5), (32, 64)))))
has("the exponent's range", "black-hole size to $32\\,000$", "at 21 dimensions from $250$ to $32\\,000$", ok=max(float(r["D"]) for r in rows("hp/data/gamma_all.csv") if r["D"] != "inf") == 32000)
has("growth 2^97 at D = 100", "$1.6\\times10^{29}$", ok=f"{2.0 ** 97:.1e}" == "1.6e+29")
lean = (ROOT / "lean/DSS/MomentumConstraint.lean").read_text(encoding="utf-8"); names = re.findall(r"\\newcommand\{\\Lean\w+\}\{\\file\{([^}]*)\}\}", (HERE / "main.tex").read_text(encoding="utf-8")); names = [n.replace("\\_", "_") for n in names]
has(f"theorems {names} stand in MomentumConstraint.lean", "\\LeanChoptuik{} and \\LeanGundlach{}", ok=len(names) == 2 and all(re.search(rf"theorem {n}\b", lean) for n in names) and mut != "lean")
has("Bland's extrapolation (notes/REF_CHECK.md)", "$0.493\\pm0.007$ and proposed the limit $1/2$", ok="γ(∞) = 0.493 ± 0.007 from Fit 12" in note("REF_CHECK.md"))
# solvers and fits
R = {k: (min(t[0] for t in v), max(t[0] for t in v)) for k in ("RT", "Choptuik tilted", "Choptuik", "Gundlach", "fit") if (v := [t for t in fin["1"] if t[2]["method"] == k])}
has(f"solver ranges {R}", "$3.0000056$ to $3.03$ & 96--256", "$3.0425$ to $3.043$ & 384", "Ten further values, at $D$ from $3.525$ to $3.9$ and from $34.4$ to $60.9$", "$3.043$ to $73.3$ & 32--512", "$74$ to $10^5$ & 32--64", "Below $D=3.043$ the coefficient", "Between $D=217$ and $5657$", ok=R["Choptuik tilted"] == (3.0425, 3.043) and (more := [t[0] for t in fin["1"] if t[2]["method"] == "RT" and t[0] > 3.1]) and len(more) == 10 and [round(q, 3) for q in (more[0], more[5])] == [3.525, 3.9] and [round(q, 1) for q in (more[6], more[9])] == [34.4, 60.9] and max(t[0] for t in fin["1"] if t[2]["method"] == "RT" and t[0] < R["Choptuik tilted"][0]) == 3.03 and round(R["Choptuik"][1], 1) == 73.3 and R["Gundlach"] == (74, 1e5) and round(R["fit"][0]) == 217 and round(R["fit"][1]) == 5657)
has("held-out solves against the fit", "to $2\\times10^{-22}$", ok="differ from it by at most 1.9×10⁻²²" in " ".join((ROOT / "METHODS.md").read_text(encoding="utf-8").split()))
mq = {float(r["D"]): (float(r["min_q"]), float(r["n_minus_1_plus_min_q"])) for r in rows("solver/newmath/paper_review_phys_minq.csv")}
if mut == "minq": mq[10.0] = (-8.0, -1.0)
up45 = [v for d, v in mq.items() if d >= 4.5]; has(f"least q: {len(up45)} dimensions from 4.5, n - 1 + min q at least {min(v[1] for v in up45):.3f}; at D 4 {mq[4.0]}", "eleven dimensions we checked from $D=4.5$ to $1000$", "from $-1.08$ to $-7.5\\times10^{-8}$", "$\\min q=-1.81$",
    ok=len(up45) == 11 and min(v[1] for v in up45) > 0 and all(v[1] < 0 for d, v in mq.items() if d < 4.5) and all(abs(d - 3 + v[0] - v[1]) < 1e-3 for d, v in mq.items()) and (f"{mq[4.5][0]:.2f}", f"{mq[1000.0][0]:.1e}", f"{mq[4.0][0]:.2f}") == ("-1.08", "-7.5e-08", "-1.81"))
ffs, ldi = note("FACTORED_FORM_S.md"), note("LARGE_D_INNER.md"); has("orders at the light cone", "$422$ at $D=250$, $1517$ at $D=1000$ and about $n+600$", ok=all(t in ffs for t in ("ks ≈ n + 600", "| D 250 | 0 | 422 |", "| 1000 | 48 | 1517 |")))
has("rounding in powers of 1 - x^2 (LARGE_D_INNER.md 2 and 4)", "less than $10^2$ at $D=100$, but by more than $10^{14}$ at $D=245$", ok="| affine, amplification of noise on U, V | 7.2e1 | 2.5e4 | 7.2e9 | 8.4e14 |" in ldi and "| 2.3e+01 | 108 |" in ldi and "| 2.9e+15 | 146 |" in ldi)
theorem = " ".join((ROOT / "paper/math/main.tex").read_text(encoding="utf-8").split()); theorem = theorem.replace("For every real $D\\ge772$", "For every real $D\\ge1114$") if mut == "proved" else theorem
has("the ranges proved in the math paper", "exists for every $D\\ge175$ and at $D=\\infty$, and that it has one growing mode for $D\\ge772$", "for $D\\ge175$ contain all", ok="\\newcommand{\\Dlow}{175}" in theorem and "For every real $D\\ge772$ and for $D=\\infty$ the solution of Theorem~\\ref{th:branch} has exactly three modes" in theorem)
# numbers that are taken from the cited papers or define a range
FREE = ["$\\Delta=3.445452402(3)$", "$\\gamma\\simeq0.374$", "$3.02\\le D\\le14$", "$3.046\\le D\\le5.5$", "$\\Dinf\\approx1.6439$", "up to $D=200$",  "at $D=100$"]
for t in FREE: left = left.replace(t, " @ ")
rest = [x for x in re.findall(r"(?<![\w.])\d[\d.]*\d", re.sub(r"\\(cite|ref|eqref|label|includegraphics)(\[[^\]]*\])?\{[^}]*\}", " ", left)) if len(re.sub(r"\D", "", x)) >= 3]
say(not rest, f"no uncovered number of three or more digits: {rest}")
print("PASS" if not bad else f"{bad} FAILED"); sys.exit(bool(bad))
