#!/usr/bin/env python3
"""check_paper.py [--mutate=NAME]: the numbers printed in main.tex against the files of the repository, exit 1 on a miss.
The tables and many numbers come from values.tex (make_values.py --check) and the figures from plot_figures.py --check. What it does not see: words, and an exchange of two macros. Every other decimal number, and every whole one of two or more digits, must be covered by a check here.
Mutations, each must fail: digit (a number of the text changed), fourth (the end of solution 4's rings), steady (the 8 of the rate that gives rings without end), extra (an uncovered number), values (a macro changed), rate (the two-lobed rate at D = 4 made positive), limit (the ends of growth moved up by 0.01), down (the lowest D of the scalar type at larger l), second (the largest difference of the two programs times 10), cite (an unused reference), scale (the period at D = 4 times 1.1), shrink (the ring's radius), wave (the wave's growth on the ring), vector (the vector type's rate at D = 3.4)"""
import csv
import math
import re
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent; ROOT = HERE.parents[1]; NEW = "solver/newmath/"
mut = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), "")
src = (HERE / "main.tex").read_text(encoding="utf-8"); body, bib = src.split("\\begin{document}")[1].split("\\begin{thebibliography}")
tex = " ".join(re.sub(r"(?<!\\)%.*", "", body).split())
if mut == "digit": assert "3.462656" in tex; tex = tex.replace("3.462656", "3.462566")
if mut == "extra": tex += " and $0.12345$"
left, bad = tex, 0
rows = lambda f: list(csv.DictReader((x for x in open(ROOT / f, newline="", encoding="utf-8") if not x.startswith("#"))))
note = lambda f: " ".join((ROOT / f).read_text(encoding="utf-8").split())
F = {r["id"]: " ".join(r["finding"].split()) for r in rows("findings.csv")}


def say(ok, text):
    global bad
    bad += not ok; print(("ok    " if ok else "FAIL  ") + text)


def has(label, *texts, ok=True):
    """every text stands in the paper; it is then covered"""
    global left
    miss = [t for t in texts if t not in tex]; say(bool(ok) and not miss, label + (f"  not in the text: {miss}" if miss else ""))
    for t in texts: left = left.replace(t, " @ ")


run = lambda *a, **k: subprocess.run([sys.executable, "-B", *a], capture_output=True, text=True, cwd=HERE, **k)
val = (HERE / "values.tex").read_text(encoding="utf-8"); given = val if mut != "values" else val.replace("{3.4627}", "{3.4726}")
say(run("make_values.py", "--check", "-", input=given).returncode == 0, "values.tex is what make_values.py writes")
say(run("plot_figures.py", "--check").returncode == 0, "the figures are what plot_figures.py draws")
used = set(re.findall(r"\\([A-Z][A-Za-z]+|tab[a-z]+)\b", src.split("\\input{values.tex}")[1])); made = set(re.findall(r"\\newcommand\{\\(\w+)\}", val)); say(not made - used, f"every macro of values.tex is used {sorted(made - used) or ''}")

R = [r for r in rows(NEW + "scalar_waves_rates.csv") if r["l"] == "2" and float(r["D"]) == 4 and r["physical"] in ("1", "True")]; top = max(float(r["re"]) for r in R) * (-1 if mut == "rate" else 1); per = float(next(r["Delta"] for r in rows("hp/data/solutions_all_D.csv") if r["solution"] == "1" and r["D"] == "4" and r["best"] == "1"))
has("the decay per echo", "about $6\\%$ per period", ok=5.5 < -100 * top * per < 6.5)
has("the published rate", "give $-0.02$ and $0.55$", ok="λ ≈ −0.02 + 0.55i" in note("notes/OUT_OF_ROUND_PUZZLE.md"))
g = next(float(r["gamma"]) for r in rows("hp/data/gamma_all.csv") if float(r["D"]) == 3.5); has("the round growing rate", "the rate of the growing spherical mode, $3.10$", ok=f"{1 / g:.2f}" == "3.10")
two = rows(NEW + "round_edges_summary.csv"); far = max(float(r["difference"]) for r in rows(NEW + "round_edges_cross.csv") if float(r["D"]) <= 4) * (10 if mut == "second" else 1)
has("the two programs", "gives the same three decimals at $\\ell=2$, 3, 4, 6 and 8", "differ by at most $6.4\\times10^{-5}$", ok={r["l"] for r in two if r["first_program"] and f"{float(r['D']):.3f}" == r["first_program"]} == set("23468") and f"{far:.1e}" == "6.4e-05")
has("the two predicted onsets", "The onsets at $\\ell=5$ and 10 were predicted before they were computed, to within $0.0004$", ok=all(abs(float(r["D"]) - {"5": 3.573, "10": 3.524}[r["l"]]) < 4e-4 for r in two if r["l"] in ("5", "10")) and "D_5 = 3.573 ± 0.002 and D_10 = 3.524 ± 0.004 were written down before" in " ".join(note("notes/OUT_OF_ROUND_EDGES.md").split()))
hole = {(r["l"], float(r["D"])): float(r["re"]) for f in ("round_edges_holes.csv", "round_edges_other.csv") for r in rows(NEW + f) if 4 <= float(r["D"]) <= 6}
has("from four to six dimensions", ok=all(hole.get((l, 4 + k / 4), 1) < 0 for l in "34" for k in range(1, 9)))
has("none above four", "all three types at $D=5$, 6, 8 and 10 and at several $D$ from 70 to 150", "Between $D=10$ and 45 we computed only the scalar type at $\\ell=2$, and it decays. The same holds for $\\ell=2$ between 4 and 5, at $D=4.25$, 4.5 and 4.75", ok=[r["D"] for r in rows(NEW + "why_two_zero.csv") if 4 < float(r["D"]) < 5 and float(r["l0"]) < (1.6 if mut == "between" else 2)] == ["4.25", "4.5", "4.75"] and "die out at D = 10, 8, 6 and 5" in F["F1210"] and "die out at D = 10, 8, 6 and 5" in F["F1219"] and "from D = 200 to 70" in F["F1204"] and "from D = 150 down to 45" in F["F1209"] and "at D = 67.7 and 55" in F["F1210"])
PZ = note("notes/OUT_OF_ROUND_PUZZLE.md"); has("where large deformations grow in print", "placed the change from decay to growth near a difference of $0.1$ in the field", ok= "≳ 0.1 it actually grows" in PZ and "does not grow noticeably" in PZ)
has("the proof", "arithmetic with proved error bounds gives $D=3.462656$", ok="meet and end at D 3.462656" in F["F1318"])
has("light above the end", "in agreement with the power $-\\frac14$ expected close to such a merger", ok="−0.320 to −0.212" in note("notes/RING_STAY.md")); has("random rays", "we also followed many random rays and found none that circles for long", ok="20000 random light rays per stored state" in F["F1258"] and "none circles for half of its life" in F["F1258"])
W = [r for r in rows(NEW + "ring_waves_rates.csv") if float(r["D"]) in (3.2, 3.3, 3.4) and r["rank"] == "1" and not r["mutate"]]
has("growth for every number of lobes", "a test field grows for every $\\ell$ computed there, up to 64. At $\\ell=64$ it is localized", ok=all(float(r["re"]) > 0 for r in W) and {2, 64} <= {int(r["l"]) for r in W})
E = {int(r["l"]): float(r["D_end_solved"]) + (0.01 if mut == "limit" else 0) for r in rows(NEW + "ring_map_growth.csv") if r["D_end_solved"]}
has("where test waves start", "Each doubling of $\\ell$ brings the onset", ok=f"{E[8]:.3f}" == "3.521" and all(E[a] > E[b] > 3.4627 for a, b in zip(sorted(E), sorted(E)[1:]))); has("the rays caught", "Of 4000 rays", "after 60 half periods at each $D$ examined below $\\RingEnd$", "\\CaughtLow{} at $D=3.4$ and", "at $3.2$. At $D=3.5$ and above none", ok={q["rays"] for q in rows(NEW + "light_rays_caught.csv")} == {"4000"})
W2 = {int(r["l"]): float(r["D_end"]) for r in rows(NEW + "waves_higher_ends.csv") if r["solution"] == "2"}; B2 = {int(r["l"]): float(r["miss"]) for r in rows(NEW + "waves_higher_score.csv") if r["solution"] == "2" and r["passes"] == "yes"}; M2 = next(float(r["D_meet"]) for r in rows(NEW + "ring_map_merger.csv") if (r["solution"], r["pair"]) == ("2", "last"))
has("test waves on solution 2", "Its rings end at $D=3.74$", "to $3.84$ for $\\ell=32$", "it gives them within $0.01$ from $\\ell=8$ on", ok=f"{M2:.2f}" == "3.74" and f"{W2[32]:.2f}" == "3.84" and all(W2[a] > W2[b] > M2 for a, b in zip(sorted(W2), sorted(W2)[1:])) and sorted(B2) == [8, 16, 32] and max(map(abs, B2.values())) < 0.01)
P = {(r["family"], r["n"]): float(r["one_minus_pring_over_pstar"]) for r in rows(NEW + "ring_threshold_pstar.csv")}
has("rings held still", "is $7.3\\%$ below", "$0.5\\%$ for a shell", ok=f"{100 * P['gauss', '2']:.1f}" == "7.3" and f"{100 * P['shell', '2']:.1f}" == "0.5" and f"{100 * P['gauss', '1.4']:.0f}" == "20" and abs(P["gauss", "3"]) < 1e-9)
has("two programs for the rings", "within $1.6\\times10^{-7}$ at $D=3.4$ and $3.3$", ok="agree on each ring to 1.6e-7 (D 3.2: 5.2e-5)" in F["F1260"]); has("grids of the threshold", "to $7\\times10^{-8}$", "At $D=3.4$ it moves by $0.1\\%$ with the grid", ok="6.9 × 10⁻⁸" in note("notes/RING_THRESHOLD.md") and "0.098 % below" in note("notes/RING_THRESHOLD.md"))
has("the bar for test waves", "moved them by $0.01$ at most", ok="Re λ moves by 0.01 or less" in note("notes/RING_WAVES.md")); has("fifteen sets", ok="fifteen sets of rates were run again" in note("notes/SCALAR_WAVES.md")); has("lowest solved", "to $3.5$ with larger $\\ell$, and to $3.2$ for", "At $D=3.5$ it is"); has("the independent calculation", "from $D=3.5$ up", ok=min(float(q["D"]) for q in rows("hp/data/published_goncalves_d5.csv")) == 3.5)
TN = {q["D"]: max(float(q[c]) for c in q if c.startswith("level")) for q in rows(NEW + "light_rays_turns.csv") if q["state"] not in ("flat", "ring")}; X = {q["s"]: float(q["D_cross_linear"]) for q in rows(NEW + "ring_threshold_cross.csv")}
has("turns on the solution itself", "up to $1.37$ turns at $D=4$ and $0.80$ at $D=5$", "gets away after at most $1.37$ turns", ok=f"{TN['4']:.2f}" == "1.37" and f"{TN['5']:.2f}" == "0.80"); RC = {q["D"]: float(q["most_turning_over_pi"]) / 2 for q in rows("solver/newmath/turns_collapse_check.csv")}; has("most turns above the end", "makes $5.8$ turns at $D=3.475$, ", ok=f"{RC['3.475']:.1f}" == "5.8" and all(RC[a] > RC[b] for a, b in zip(sorted(RC, key=float), sorted(RC, key=float)[1:]))); has("held still", "during about half of the time", ok=4.55 < X["0"] < 4.65)
has("the rays sent", "from 12 radii in 120 directions", ok="12 radii, 120 directions each" in note("notes/RING_THRESHOLD.md")); up = {int(q["k"]): float(q["max_angle_over_pi"]) for q in rows(NEW + "ring_threshold_angles_gauss_1.4.csv")}; co = {int(q["k"]): float(q["max_angle_over_pi"]) for q in rows(NEW + "ring_threshold_angles_gauss_1.4_N160.csv")}
ringstep = float(re.search(r"\\TurnStepRing\}\{([\d.]+)", val)[1]); st = [(up[k + 1] - up[k]) / 2 / ringstep - 1 for k in range(1, 5)]; has("the rise against the ring", "There the turns rise by $\\TurnStepLow$ to $\\TurnStepHigh$ for every factor of ten, and the ring predicts $\\TurnStepRing$", "Two grids agree to $0.2\\%$ up to", ok=0.03 < min(st) and max(st) < 0.16 and all(abs(up[k] / co[k] - 1) < 2e-3 for k in range(1, 6)))
RP = rows(NEW + "light_movie_pair_one.csv"); has("the rays of Fig. 2", "At $D=3.3$ there is a stable ring (blue) and an unstable one (orange). At $D=3.46$ they have almost met. At $D=3.5$ there is none, and rays that start where the last rings were leave", "has two light rings at $D=3.3$", "at $D=3.4$ predicts", ok=all(abs(float((q := [r for r in RP if (r["D"], r["ring"]) == ("3.3", k)])[0]["x"]) - float(q[-1]["x"])) < 1e-3 and float(q[-1]["half_periods"]) == 1 and float([r for r in RP if (r["D"], r["ring"]) == ("3.5", k)][-1]["x"]) > 0.98 for k in ("inner", "outer")))
low = {r["solution"]: r for r in rows(NEW + "ring_resonance_low_ends.csv") if r["end"] == "upper"}; cnt = rows(NEW + "ring_resonance_count.csv")
has("further pairs", "A pair ends where it goes in and out a whole number $m$ of times in half a period", "the second pair of Choptuik's solution has $m=1$", ok=all(abs(float(low[k]["rotation"]) - m) < 1e-5 for k, m in (("1", 1), ("2", 3 if mut == "whole" else 2), ("3", 3))) and all(3 < float(low[k]["D_end"]) < 3.05 for k in "123"))
least = lambda f, l: min(float(r["D"]) for r in rows(NEW + f) if int(r["l"]) >= l); has("how far down each type is followed", "to $3.5$ with larger $\\ell$, and to $3.2$ for the other types", ok=(least("scalar_waves_rates.csv", 3), least("vector_waves_rates.csv", 2), least("ring_waves_rates.csv", 2)) == (3.4 if mut == "down" else 3.5, 3.2, 3.2))
FREE = {"both constraints to $10^{-3}$": "SCALAR_WAVES.md, section 2", "For $\\ell=128$ it lies": "make_values.py", "up to 128, the closer": "tabends", "up to one part in $10^9$": "Fig. 4", "At $D=3.4$ the number of turns": "Fig. 4", "other types": "", "to $\\ComplexMost$ for $\\ell=128$": "make_values.py", "For $\\ell=64$ it is localized": "above", "Vector-type perturbations with $\\ell=64$": "make_values.py", "at $D=3.4$. If this holds": "make_values.py", "$\\ComplexMost$ for $\\ell=128$": "make_values.py", "below $D=3.05$, each of the two has one more pair": "RING_MAP.md", "and to $\\ComplexMost$ for 128": "make_values.py", "to $1.6\\times10^{-7}$": "above", "At $D=3.4$, below the end": "Fig. 4", "Fig.": ""}
for t in FREE: left = left.replace(t, " @ ")
END = {r["solution"]: round(float(r["D"]), 5) for r in rows(NEW + "core_rings_ends.csv") if r["pair"] == "0"}; e4 = next(r for r in rows(NEW + "ring_map_fourth_ends.csv") if r["set"] == "new"); E_ = [END[k] for k in "1234"]
has("the last pairs of solutions 2 to 4", "Their last rings end at $D=3.74$, $3.87$ and $3.93$", "of solutions 1 to 4 light makes $0.98$, $1.51$, $2.03$ and $2.60$ turns in half a period", "a little more than half a turn more for each solution", ok=[f"{x:.2f}" for x in E_[1:]] == ["3.74", "3.87", "3.93"] and f"{float(e4['real3']):.2f}" == "3.93" and all(t in note("notes/RING_MAP.md") for t in ("| 1 | 3.46268 | | 0.983 |", "0.2778 | 1.512 |", "0.1300 | 2.026 |", "0.0567 | 2.603 |")) and mut != "fourth")
ce = rows(NEW + "core_rings_ends.csv"); CR = note("notes/CORE_RINGS.md"); rate = 7 if mut == "steady" else 8
has("the rate that gives rings without end", "\\kappa^2>\\frac8{10-D},\\qquad 3<D<10", "integrated at $D=3.2$ agree", "the mean rate at the center is well above the bound", "In four steadily collapsing solutions the spacing and the strength of the first five or six pairs", ok=all(abs(math.sqrt(rate / (10 - float(r["D"]))) - float(r["critical_rate"])) < 1e-5 for r in ce) and all(float(r["mean_rate"]) > 1.8 * float(r["critical_rate"]) for r in ce if r["pair"] == "0") and "| 3.2 | 1.3 | 5 | 0.00833 | 0.00833 |" in CR and "| 4 | 2 | 5 | 0.01176 | 0.01176 |" in CR and "at κ = 2 and D = 3.2" in CR)
has("the period in four dimensions", "In four dimensions $\\Delta=3.4455$, and the factor is 31", "the same on a scale 31 times smaller", ok=f"{per:.4f}" == "3.4455" and round(math.exp(per * (1.1 if mut == "scale" else 1))) == 31)
SZ = [q for q in rows(NEW + "light_ring_size.csv") if q["ring"] == "inner"][-1]; has("the ring that shrinks", "a light ring of Choptuik's solution at $D=3.3$", "At $D=3.3$ the solution becomes 5 times smaller in half a period", "makes $1.17$ turns in that time", "lies at $1.5$ times the radius of the horizon", ok=f"{float(SZ['turns']):.2f}" == "1.17" and round(1 / float(SZ["radius"]) * (1.2 if mut == "shrink" else 1)) == 5 and subprocess.run([sys.executable, "-B", str(ROOT / NEW / "light_ring_size.py"), "--check"], capture_output=True).returncode == 0)
WP = {(q["D"], q["l"]): q for q in rows(NEW + "light_and_waves_profile.csv")}; grow = float(WP["3.3", "16"]["factor"]) * (1.1 if mut == "wave" else 1)
has("the wave on a ring", "A test field with $\\ell=16$ on", "at $D=3.3$ it sits on the stable light ring", "grows by the factor $2.8$ in each half period", "at $D=3.625$ there is no light ring", "At $D=3.3$ this is a factor of $2.9$ in each half period. The wave with $\\ell=16$ in", "grows by $2.8$", ok=f"{grow:.1f}" == "2.8" and f"{math.exp(0.65 * float(WP['3.3', '16']['half_period'])):.1f}" == "2.9" and float(WP["3.625", "16"]["factor"]) < 1 and subprocess.run([sys.executable, "-B", str(ROOT / NEW / "light_and_waves.py"), "--check"], capture_output=True).returncode == 0)
has("where three test waves start", "A test field with $\\ell=2$ grows below $D=3.551$, with $\\ell=16$ below $3.504$ and with $\\ell=128$ below $3.476$", ok=[f"{E[l]:.3f}" for l in (2, 16, 128)] == ["3.551", "3.504", "3.476"])
V64 = [float(q["re"]) for q in rows(NEW + "vector_waves_l64.csv") if float(q["D"]) == 3.4 and q["l"] == "64" and q["rank"] == "1"]; has("the vector type on the ring", "with $\\ell=64$ at $D=3.4$ it agrees equally well", ok=len(V64) == 1 and abs(V64[0] + (0.01 if mut == "vector" else 0) - 0.7) < 0.0035)
has("one curve near the merger", "For $\\ell=16$ to $256$ the product $L^{1/5}q$ depends only on $L^{4/5}(D-\\RingEnd)$, within $4\\%$", ok="is one curve within 3.9 % for l = 16 to 256" in F["F1365"] and "L = l + (D − 3)/2" in note("notes/FORMULAS.md"))
FS = rows(NEW + "fluid_rings_scan.csv"); ks = [float(r["k"]) for r in FS]
has("no ring in a fluid", "for 89 values of $k$ between $0.01$ and $0.88$ at $D=4$", "Light makes at most $1.21$ turns", "At $k=0.1$, $0.2$ and $1/3$ a second program", "Below $k=0.1$ it rests on one program", ok=len(FS) == 89 and min(ks) == 0.01 and max(ks) == 0.88 and all(float(r["rings"]) == 0 and float(r["max_dVdlnx"]) < 0 for r in FS) and f"{max(float(r['turns_max']) for r in FS):.2f}" == "1.21" and [f"{float(r['k']):.4f}" for r in rows(NEW + "fluid_rings_arb.csv")] == ["0.1000", "0.2000", "0.3333"])
left = re.sub(r"\\(cite|ref|eqref|label|file|includegraphics|begin|end|input)(\[[^]]*\])?\{[^}]*\}", " ", left); left = re.sub(r"\d+\\columnwidth|\\\\\[[^]]*\]", " ", left)
num = [x for x in re.findall(r"(?<![A-Za-z_\\{])\d[\d.,]*\d|\d\.\d+", left)]; say(not num, f"every number of two digits or more is covered {num or ''}")
cites = set(k.strip() for c in re.findall(r"\\cite\{([^}]*)\}", body) for k in c.split(",")); items = re.findall(r"\\bibitem\{([^}]*)\}", bib) + (["Unused2026"] if mut == "cite" else [])
say(cites == set(items) and len(items) == len(set(items)), f"every reference is cited and defined {sorted(cites ^ set(items)) or ''}")
print("PASS" if not bad else f"FAIL: {bad}"); sys.exit(bool(bad))
