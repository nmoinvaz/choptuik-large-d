#!/usr/bin/env python3
"""check_paper.py [--mutate=NAME]: the numbers printed in main.tex against the files of the repository, exit 1 on a miss.
Every decimal number, and every whole one of two or more digits, must be covered by a check here.  What it does not see: words.
Mutations, each must fail: digit, extra, cite, period (solution 6), rest (the bound of a rest, 0.8 for 0.9), area (the exact area with D in place of D - 1), miss (solution 6's area), residue (1/sqrt(D - 2)), delta (solution 6's distance),
path (the way inward with D - 2), scaled (one curve 5 % higher), program (the two programs' distances), plane (the continuation to complex time), sign (the field of Fig. 1 upside down), spots (the singularities of Fig. 5 one tenth farther from real time), mirror (time in Fig. 5 to the left), dark (a style block), growth (the growing part with D - 2), rings (the period of solution 5 one percent longer), push (a weaker change at the first of the three trials), turn (one solution's turn off by 0.02), step (the step of the period with D in place of D - 1), tail (the two rates within a rest with D in place of D - 1), span (the time of a reversal with D in place of D - 1), wave (the relation with m = sqrt 2), kol (Kol's solution with D - 2); rest also reaches the shaded rests and the rings, path and residue Figs. 4 and 6"""
import csv
import importlib.util
import math
import re
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent; ROOT = HERE.parents[1]; NEW = ROOT / "solver/newmath"; mut = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), "")
src = (HERE / "main.tex").read_text(encoding="utf-8"); body, bib = src.split("\\begin{document}")[1].split("\\begin{thebibliography}"); tex = " ".join(re.sub(r"(?<!\\)%.*", "", body).split())
if mut == "digit": assert "0.2177424" in tex; tex = tex.replace("0.2177424", "0.2177442")
if mut == "extra": tex += " and $0.12345$"
left, bad = tex, 0
rows = lambda f: list(csv.DictReader(x for x in open(ROOT / f, newline="", encoding="utf-8") if not x.startswith("#"))); note = lambda f: " ".join((ROOT / f).read_text(encoding="utf-8").split())


def say(ok, text):
    global bad
    bad += not ok; print(("ok    " if ok else "FAIL  ") + text)


def has(label, *texts, ok=True):
    global left
    miss = [t for t in texts if t not in tex]; say(bool(ok) and not miss, label + (f"  not in the text: {miss}" if miss else ""))
    for t in texts: left = left.replace(t, " @ ")


say(subprocess.run([sys.executable, "-B", "plot_figures.py", "--check"], capture_output=True, cwd=HERE).returncode == 0, "the figures are what plot_figures.py draws")
shape = lambda f, tag: [[tuple(map(float, q.split(","))) for q in t.split()] for t in re.findall(rf'<{tag}[^>]* points="([^"]*)"', (HERE / f).read_text(encoding="utf-8"))]
at = lambda p, x: next(b + (x - a) / (c - a) * (d - b) for (a, b), (c, d) in zip(p, p[1:]) if a <= x < c)
field, speed_ = shape("rest.svg", "polyline"); field = [(x, -y if mut == "sign" else y) for x, y in field]; zero = (max(y for _, y in speed_) + min(y for _, y in speed_)) / 2; unit = zero - min(y for _, y in speed_)
slopes = [((at(field, x + 2) - at(field, x - 2)) / 4, (zero - at(speed_, x)) / unit) for x in range(50, 314, 3)]; big = max(abs(a) for a, _ in slopes)      # y runs down: a falling field has a positive slope
say(max(abs(a / big - b) for a, b in slopes) < 0.06, "Fig. 1: the field changes at the rate drawn below it, and falls where the rate is positive")
run = subprocess.run([sys.executable, "-B", str(NEW / "reversal_plane.py"), "--check"] + (["--mutate=data"] if mut == "plane" else []), capture_output=True); has("the continuation to complex time", "at the distance $\\delta=0.169$", ok=run.returncode == 0)
S = rows("hp/data/solutions_all_D.csv"); per = {int(r["solution"]): float(r["Delta"]) for r in S if float(r["D"]) == 4 and r["best"] == "1" and int(r["solution"]) < 7}
if mut == "period": per[6] += 0.02
gap = [per[k + 1] - per[k] for k in range(2, 6)]
has("the periods in four dimensions", "each repetition is 31 times smaller", "from the second solution on the periods are nearly equally spaced", ok=round(math.exp(per[1])) == 31 and max(gap) - min(gap) < 0.09)
WAVE, top, SH = defaultdict(list), 0.8 if mut == "rest" else 0.9, {}
for r in rows("solver/newmath/cone_waves.csv"):
    if r["D"] == "4": WAVE[int(r["solution"])].append((float(r["s"]), abs(math.sqrt(2) * float(r["rate"])), 2 * float(r["half_period"])))
for k, q in WAVE.items():
    q.sort(); q.append((q[0][0] + q[0][2] / (1 if q[-1][0] - q[0][0] > 0.75 * q[0][2] else 2), q[0][1], 0)); SH[k] = sum((c - a) * (1 if min(b, d) > top else 0 if max(b, d) <= top else (max(b, d) - top) / abs(d - b)) for (a, b, _), (c, d, _) in zip(q, q[1:])) / (q[-1][0] - q[0][0])
three = sorted((float(r["D"]), float(r["share_at_rest"])) for r in rows("solver/newmath/reversal_switch_swing.csv") if r["solution"] == "3")
has("the rests", "We say that they rest while $|g|>0.9$", "(shaded: $|g|>0.9$)", "Solution 2 rests for $49\\%$ of the time and solution 6 for $82\\%$", "from $D=3.0017$, the lowest dimension in which we computed it, to $D=7$",
    ok=SH[1] == 0 and [f"{100 * SH[k]:.0f}" for k in (2, 4, 6)] == ["49", "74", "82"] and f"{three[0][0]:.4f}" == "3.0017" and min(v for D, v in three if D <= 7) > 0.5 and max(v for D, v in three if D > 7.5) < 0.5)
wide = [tuple(map(float, q)) for q in re.findall(r'<rect x="([\d.]+)" y="18" width="([\d.]+)"[^>]*fill="#ece8dd"', (HERE / "rest.svg").read_text(encoding="utf-8"))]; say(len(wide) == 4 and abs((wide[1][1] + wide[2][1]) / (wide[3][0] - wide[1][0]) - SH[4]) < 0.004, "Fig. 1: the shaded part of a period is solution 4's share of rest")


def lasts(g, s):
    """the time of Eq. (5) from 0 to g, in closed form"""
    return -math.log(1 - g) / 2 / (s + 1) + math.log(1 + g) / 2 / (s - 1) - math.log((s + g) / s) / (s * s - 1)


def outside(k, top_=0.9):
    """period and time per period with |g| below the bound of solution k at D = 4; the crossings by interpolation in artanh g"""
    Q = sorted((float(r["s"]), math.sqrt(2) * float(r["rate"]), float(r["half_period"])) for r in rows("solver/newmath/cone_waves.csv") if r["D"] == "4" and r["solution"] == str(k)); h = Q[0][2]; full = sorted({round(a + h * i, 7): b * (-1) ** i for i in range(-3, 4) for a, b, _ in Q}.items())
    if max(abs(b) for _, b in full) < top_: return 2 * h, 2 * h
    cross = lambda v: [a + (math.atanh(v) - math.atanh(b)) * (c - a) / (math.atanh(d) - math.atanh(b)) for (a, b), (c, d) in zip(full, full[1:]) if b < v <= d]; up_ = min(cross(-top_), key=abs)
    return 2 * h, 2 * (min(x for x in cross(top_) if x > up_) - up_)


one_ = (lambda s: lasts(0.9, s) - lasts(-0.9, s))(math.sqrt(4 if mut == "span" else 3)); OUT = {k: outside(k) for k in range(1, 7)}
other = {v: [outside(k, v)[1] for k in range(2, 7)] for v in (0.8, 0.95)}
has("the time outside the rests", "rests, the time with $|g|>0.9$", "against the dimension, down to $D=3.2$", "the periods of solutions 2 to 6 grow from $7.7$ to $22.4$", "Almost only the rests grow, by $3.6$ to $3.7$ from one solution to the next", "two such reversals take the time $3.95$, and those of solutions 2 to 6 take $3.91$ to $3.96$", "take nearly the same time, $3.91$ to $3.96$ per period, and two exact reversals take $3.95$", "leads from $g=-0.9$ to $0.9$ in the time $1.974$. Two reversals take $3.95$", "It depends on the bound $0.9$. With $0.8$ or $0.95$ it is another time",
    ok=f"{one_:.3f} {2 * one_:.2f}" == "1.974 3.95" and [f"{f(OUT[k][1] for k in range(2, 7)):.2f}" for f in (min, max)] == ["3.91", "3.96"] and f"{OUT[2][0]:.1f} {OUT[6][0]:.1f}" == "7.7 22.4" and OUT[1][0] < 2 * one_ and all(max(v) / min(v) < 1.04 for v in other.values()) and {f"{OUT[k + 1][0] - OUT[k + 1][1] - OUT[k][0] + OUT[k][1]:.1f}" for k in range(2, 6)} == {"3.6", "3.7"})
exact = lambda D: 2 * math.atanh(1 / math.sqrt(D - (0 if mut == "area" else 1))); AR = {}
for r in rows("solver/newmath/reversal.csv"):
    if r["kind"] == "rt" and r["w"] and r["solution"] != "1": AR[int(r["solution"]), round(float(r["D"]), 4)] = float(r["w"])
for r in rows("solver/newmath/reversal.csv"):
    if r["kind"] == "polar" and r["w"] and r["solution"] != "1": AR.setdefault((int(r["solution"]), round(float(r["D"]), 4)), float(r["w"]))
SIX = rows("solver/newmath/center_pole_sixth.csv"); AR |= {(int(r["solution"]), round(float(r["D"]), 4)): float(r["area"]) * (1.0001 if mut == "miss" and r["solution"] == "6" else 1) for r in SIX}
m = [abs(AR[k, 4.0] - exact(4)) for k in range(2, 7)]; ratio = [a / b for a, b in zip(m, m[1:])]
has("the area in the introduction", "the second solution misses the exact area by about $1\\%$, the sixth by less than a thousandth of a percent", "Solution 2 misses the exact area by about $1\\%$", "Each further solution comes five to nine times closer", ok=5 <= min(ratio) + 0.05 and max(ratio) < 9 and round(100 * m[0] / exact(4)) == 1 and m[4] / exact(4) < 1e-5)
pct = lambda v, D: f"${v:.{(3 if abs(v) >= 0.1 else 4) if D == 4 else 2 if abs(v) >= 0.07 else 3}f}$"; table = [" & ".join([f"{D:g}", f"{exact(D):.4f}"] + [pct(100 * (AR[k, float(D)] / exact(D) - 1), D) if (k, float(D)) in AR else "--" for k in range(2, 7)]) + "\\\\" for D in (4, 4.5, 5, 6, 7)]
has("the table of the areas", *table)
rel = lambda k, D: abs(AR[k, D] / exact(D) - 1); low = [rel(k, D) for k, D in AR if k >= 3 and 3.2 <= D <= 5.4]; LIM = [r for r in rows("solver/newmath/reversal.csv") if r["kind"] == "limit" and 3.4 <= float(r["D"]) <= 5]; a4, a5, a6 = (AR[k, 4.0] - exact(4) for k in (4, 5, 6)); aitken = a6 - (a6 - a5) ** 2 / (a6 - 2 * a5 + a4)
has("the area at other dimensions", "From $D=3.2$ to $5.4$ solutions 3 and higher stay within $0.3\\%$", "Above $D=5.4$ the solutions leave the exact reversal", "Below $D=3.2$ we have only solution 3 of these, and toward $D=3$ it misses by up to $1\\%$", "at $D=7$ even the sixth misses it by $1.1\\%$", "at all ten dimensions that we tested from $3.4$ to $5$", "In four dimensions this also holds for solutions 4 to 6", "A higher solution is not always closer there, as the second row shows",
    ok=max(low) < 0.003 and {k for k, D in AR if k >= 3 and D < 3.2} == {3} and f"{100 * max(rel(3, D) for k, D in AR if k == 3 and D < 3.2):.0f}" == "1" and f"{100 * rel(6, 7.0):.1f}" == "1.1" and len(LIM) == 10 and all(r["pass"] == "no" and r["used"] == "2 3 4" for r in LIM) and abs(aitken) > abs(aitken - a6) and rel(6, 4.5) > rel(5, 4.5))
sys.path.insert(0, str(NEW)); import flip_shell  # noqa: E402
off_path = defaultdict(list); [off_path[r["solution"]].append(abs(math.log(float(r["X"])) - flip_shell.curve(float(r["clock"]), s=math.sqrt(2 if mut == "path" else 3)))) for r in rows("solver/newmath/flip_shell.csv")]
SS = [r for r in rows("solver/newmath/flow_shell_states.csv") if r["rays"] != "0"]; most = lambda lo, hi: max(float(r["max"]) for r in SS if lo <= float(r["D"]) <= hi and r["solution"] in "456"); gap = (lambda s, N=20000: sum(1 / ((1 - g * g) * (s + g)) for g in (-(i + 0.5) / N / s for i in range(N))) / N / s)(math.sqrt(3))
has("the path inward", "in solutions 3 to 6 within $2\\%$ in radius, from the light cone to $1.5$ times the radius of the core", "Solution 2 misses the path by up to $3.5\\%$", "from $D=4.5$ to $6$. At $D=3.5$ and $3.7$ it fails near the core, by about $11\\%$ and $5\\%$. At $D=7$ the core is so large that no ray is left to test", "Shallow minima, above $0.3$, are left out", "its zero follows later by $0.47$ in $\\tau$", "The dots end at $1.5$ times the radius of the core",
    ok=max(max(off_path[k]) for k in "3456") < 0.02 and f"{100 * max(off_path['2']):.1f}" == "3.5" and most(4.5, 6) < 0.02 and {float(r["D"]) for r in rows("solver/newmath/flow_shell_states.csv") if r["rays"] == "0"} == {7.0} and "Least values above 0.3 are" in flip_shell.__doc__ and f"{most(3.5, 3.5):.2f}" == "0.11" and f"{most(3.7, 3.7):.2f}" == "0.05" and f"{gap:.2f}" == "0.47")


def scales(f, log=False):
    """value of a pixel along and across, from the tick labels of a drawn figure"""
    T = [(float(x), float(y), at_, float(s.replace("−", "-"))) for x, y, at_, s in re.findall(r'<text x="([\d.]+)" y="([\d.]+)" font-size="11.5" fill="[^"]*" text-anchor="(middle|end)">([−\d.]+)</text>', (HERE / f).read_text(encoding="utf-8"))]
    X_, Y_ = sorted((x, v) for x, _, a, v in T if a == "middle"), sorted((y - 4, math.log(v) if log else v) for _, y, a, v in T if a == "end"); go = lambda p: lambda q: p[0][1] + (q - p[0][0]) * (p[-1][1] - p[0][1]) / (p[-1][0] - p[0][0]); return go(X_), go(Y_)


spec = importlib.util.spec_from_file_location("figures", HERE / "plot_figures.py"); FIG = importlib.util.module_from_spec(spec); spec.loader.exec_module(FIG); WHO = {v: k for k, v in FIG.P.COL.items()}
circles = lambda f: [(float(x), float(y), float(r), WHO[c]) for x, y, r, c in re.findall(r'<circle cx="([\d.]+)" cy="([\d.]+)" r="([\d.]+)" fill="(#\w+)"', (HERE / f).read_text(encoding="utf-8")) if c in WHO]
go, up = scales("path.svg"); lg = lambda p: (lambda a, b: lambda x: a + (b - a) * (x - p[0]) / (p[1] - p[0]))(math.log(go(p[0])), math.log(go(p[1]))); ticks4 = sorted(float(x) for x in re.findall(r'<text x="([\d.]+)" y="[\d.]+" font-size="11.5" fill="[^"]*" text-anchor="middle">', (HERE / "path.svg").read_text(encoding="utf-8"))); go4 = lg((ticks4[0], ticks4[-1])); drawn_ = [(up(y), go4(x), r, k) for x, y, r, k in circles("path.svg")]; way = [(up(y), go4(x)) for x, y in max(shape("path.svg", "polyline"), key=len)]; formula = lambda v: flip_shell.curve(v, s=math.sqrt(2 if mut == "path" else 3)); SHELL = defaultdict(list); [SHELL[int(r["solution"])].append((float(r["clock"]), math.log(float(r["X"])))) for r in rows("solver/newmath/flip_shell.csv")]
say(len(drawn_) > 15 and {k for *_, k in drawn_} == {3, 4, 5, 6} and all(min(math.hypot(a - u, b - v) for u, v in SHELL[k]) < 0.02 for a, b, _, k in drawn_) and all(abs(formula(a) - b) < 0.03 for a, b in way if a > 0) and sorted(k for *_, r, k in drawn_ if r > 4) == [3, 4, 5, 6] and all(abs(b - min(v for _, v in SHELL[k])) < 0.02 for _, b, r, k in drawn_ if r > 4), f"Fig. 4: {len(drawn_)} dots from the file, the large ones farthest in, and the line of the exact path")
import numpy as np  # noqa: E402
look = FIG.P.pixels(FIG.P.PICTURE.findall((HERE / "plane.svg").read_text(encoding="utf-8"))[0]).astype(int).sum(2); half_ = look.shape[0] // 2; low = [np.argwhere(q == q.min()).mean(0) for q in (look[:half_], look[half_:])]; apart = (low[1][0] + half_ - low[0][0]) * 1.2 / look.shape[1] / 2; dist_ = next(float(r["delta"]) for r in rows("solver/newmath/center_pole.csv") if r["solution"] == "4" and float(r["D"]) == 4) * (1.1 if mut == "spots" else 1)
say(abs(apart - dist_) < 0.004 and abs(low[0][1] - low[1][1]) < 2, f"Fig. 5: the two darkest places lie {apart:.3f} from real time, one above the other")
line5 = shape("plane.svg", "polyline")[0]; line5 = [(-x if mut == "mirror" else x, y) for x, y in line5]; go, up = scales("plane.svg"); zero5 = float(re.search(r'<circle cx="([\d.]+)"', (HERE / "plane.svg").read_text(encoding="utf-8"))[1]) * (-1 if mut == "mirror" else 1); tall5 = [float(v) for v in re.findall(r'<text x="[\d.]+" y="([\d.]+)" font-size="11.5" fill="[^"]*" text-anchor="end">(?:−?4|0)<', (HERE / "plane.svg").read_text(encoding="utf-8"))][:3]; unit5 = (max(tall5) - min(tall5)) / 8; mid5 = sorted(tall5)[1] - 4
side = lambda s: max(abs(y - mid5) for x, y in line5 if (x - zero5) * s > 0) / unit5; r4 = next(r for r in rows("solver/newmath/center_pole.csv") if r["solution"] == "4" and float(r["D"]) == 4)
say(abs(side(1) - float(r4["rate_after"])) < 0.05 and abs(side(-1) - float(r4["rate_before"])) < 0.05, f"Fig. 5: time runs to the right, the largest rates are {side(-1):.2f} before and {side(1):.2f} after the reversal")
pic2 = (HERE / "periods.svg").read_text(encoding="utf-8"); go, up = scales("periods.svg"); unit2 = 1 / abs(up(1) - up(0)); hoop = [(float(r) / unit2, c_) for r, c_ in re.findall(r'<circle cx="[\d.]+" cy="[\d.]+" r="([\d.]+)" fill="none" stroke="(#\w+)"', pic2)]; ends = {k: [up(y) for x, y, r, c_ in circles("periods.svg") if r == 7.5 and c_ == k] for k in range(1, 7)}; arcs2 = defaultdict(list)
for x1, y1, r, x2, y2, c_ in re.findall(r'<path d="M([\d.]+) ([\d.]+)A([\d.]+) [\d.]+ 0 0 1 ([\d.]+) ([\d.]+)" fill="none" stroke="(#\w+)"', pic2): arcs2[WHO[c_]].append((float(r) / unit2, 2 * math.asin(math.dist((float(x1), float(y1)), (float(x2), float(y2))) / 2 / float(r))))
say([c_ for _, c_ in hoop] == [FIG.P.COL[1]] + [FIG.SHADE] * 5 and all(abs(v - per[k] * (1.01 if mut == "rings" and k == 5 else 1)) < 0.02 and abs(ends[k][0] - per[k]) < 0.02 for k, (v, _) in enumerate(hoop, 1)) and all(len(arcs2[k]) == 2 and abs(sum(a for _, a in arcs2[k]) / 2 / math.pi * per[k] - (1 - SH[k]) * per[k]) < 0.03 and all(abs(r - per[k]) < 0.02 for r, _ in arcs2[k]) for k in range(2, 7)), "Fig. 2: each ring as large as its period and as its dot on the curve, the colored arcs as long as the time with |g| < 0.9")
say(not any("<style" in (HERE / f"{f}.svg").read_text(encoding="utf-8") + ("<style" if mut == "dark" else "") for f in ("periods", "rest", "same", "path", "plane", "residue", "growth")), "no figure has colors of its own for a dark browser")
go, up = scales("same.svg"); gap2 = [(float(x), float(w)) for x, w in re.findall(r'<rect x="([\d.]+)" y="10" width="([\d.]+)"[^>]*fill="#ece8dd"', (HERE / "same.svg").read_text(encoding="utf-8"))]; law2 = lambda lim, N=20000: sum(1 / ((1 - g * g) * (math.sqrt(3) + g)) for g in (lim * (2 * (i + 0.5) / N - 1) for i in range(N))) * 2 * lim / N; between = go(gap2[1][0]) - go(gap2[0][0] + gap2[0][1])
has("Fig. 3: the gap between the rests", "Between its rests it needs the time $1.97$", ok=len(gap2) == 2 and abs(between - law2(top)) < 0.01 and f"{law2(top):.2f}" == "1.97" and ">1.97<" in (HERE / "same.svg").read_text(encoding="utf-8") and all(abs((1 - SH[k]) * per[k] / 2 - law2(0.9)) < 0.03 for k in range(2, 7)))
go, up = scales("growth.svg"); begin = {k: FIG.growing(k) for k in range(2, 7)}; fast = 2 * (math.sqrt(2 if mut == "growth" else 3) - 1); front = 1e-9 * math.exp(fast * FIG.ahead(1e-9)); dots7 = {k: y for x, y, r, k in circles("growth.svg") if r > 4}; order7 = [dots7[k] for k in range(2, 7)]
say(all(abs(begin[k] / (front * math.exp(-fast * per[k] / 2)) - 1) < 0.03 for k in begin) and all(13 < begin[k] / begin[k + 1] < 15.5 for k in range(2, 6)) and max(abs((order7[i + 1] - order7[i]) / (order7[4] - order7[0]) * math.log(begin[2] / begin[6]) - math.log(begin[i + 2] / begin[i + 3])) for i in range(4)) < 0.02, "the growing part within a rest: sizes read from the solved rate agree with the half periods, 13 to 15.5 times smaller from one solution to the next, and the dots show them")
go, up = scales("residue.svg"); seen = [(go(x), up(y), k) for x, y, _, k in circles("residue.svg") if y > 50 or x < 150]; say(len(seen) > 20 and {k for *_, k in seen} == set(range(1, 7)) and all(abs(b * math.sqrt(a - (2 if mut == "residue" else 1)) - 1) < 0.035 for a, b, _ in seen), "Fig. 6: every dot within 3.5 % of 1/sqrt(D - 1), all six solutions")
P = [r for r in rows("solver/newmath/center_pole.csv")]; clean = [r for r in P if float(r["reach"]) >= 14 and float(r["strength_error"]) < 0.01]; to = lambda r: math.sqrt((float(r["D"]) - 1) / (float(r["D"]) - 2)) if mut == "residue" else 1; off = sorted(abs(float(r["strength"]) * to(r) - 1) for r in clean); med = off[len(off) // 2]
has("the residue", "in $250$ of $296$ computed cases, from $D=3.000006$ to $11$", "The median difference from Eq.~\\eqref{eq:residue} is $0.005\\%$ and the largest $3\\%$", "The other $46$ cases", "It agrees within $1.3\\%$", ok=len(clean) == 250 and len(P) == 296 and f"{100 * med:.3f}" == "0.005" and f"{100 * off[-1]:.0f}" == "3" and f"{100 * max(abs(float(r['strength_fraction']) - 1) for r in clean):.1f}" == "1.3" and min(float(r["D"]) for r in clean) < 3.0000065 and max(float(r["D"]) for r in clean) == 11)
best = {}
for r in SIX:
    if r["solution"] == "6": best[r["D"]] = float(r["strength"])
has("solution 6's residue", "Solution 6 agrees within $0.13\\%$ at five dimensions from $4$ to $7$", ok=len(best) == 5 and max(abs(v - 1) for v in best.values()) < 0.00135)
D4 = {r["solution"]: float(r["delta"]) for r in P + SIX if float(r["D"]) == 4}
if mut == "delta": D4["6"] *= 1.01
has("the distance in four dimensions", "falls from $0.218$ in Choptuik's solution to $0.163$ in solution 6", ok=f"{D4['1']:.3f}" == "0.218" and f"{D4['6']:.3f}" == "0.163" and all(D4[a] > D4[b] for a, b in zip("12345", "23456")))
CUR = defaultdict(list); [CUR[r["solution"]].append((float(r["x"]), float(r["y"]) * (1.05 if mut == "scaled" and r["solution"] == "4" else 1))) for r in rows("solver/newmath/center_pole_shape.csv") if r["kind"] == "scaled" and r["D"] == "4.0"]; [q.sort() for q in CUR.values()]
near = [[at(CUR[k], i / 50) for k in "1234"] for i in range(-50, 50)]; highest = [max(abs(y) for _, y in CUR[k]) for k in "1234"]; spread = max(max(v) - min(v) for v in near); alone = max(abs(y - 2 * x / (1 + x * x)) for x, v in zip((i / 50 for i in range(-50, 50)), near) for y in v)
has("the reversals in units of the distance", "up to one $\\delta$ from the reversal they differ by less than a tenth of the largest rate", "They miss the largest rate by up to a quarter", ok=spread < 0.1 * min(highest) and 0.2 < alone / max(highest) < 0.25)
both = defaultdict(lambda: ([], [])); [both[r["solution"], round(float(r["D"]), 4)][i].append(float(r["delta"]) * (1.0001 if mut == "program" and i else 1)) for i, q in enumerate((P, SIX)) for r in q]; miss = {k: max(abs(a / b - 1) for a in v[0] for b in v[1]) for k, v in both.items() if v[0] and v[1]}
has("two programs", "In four cases that both programs have, the distance $\\delta$ agrees within $2.2\\times10^{-5}$ of its value", "solution 5 at $D=6$, the first program has only a coarse grid, and they differ by $7\\times10^{-4}$", ok=len(miss) == 5 and max(v for k, v in miss.items() if k != ("5", 6.0)) < 2.25e-5 and f"{miss['5', 6.0]:.0e}" == "7e-04")
has("grids and a third program", "within $1.4\\times10^{-6}$ of each other", "$\\delta=0.2177424$ to $10^{-7}$", ok="within 1.4×10⁻⁶ of each other" in note("notes/REVERSAL_FORMULA.md") and "gives the same δ = 0.2177424 to 10⁻⁷" in note("notes/CENTER_POLE.md") and f"{D4['1']:.7f}"[:8] == "0.217742")
run = subprocess.run([sys.executable, "-B", str(NEW / "center_pole.py"), "planted"], capture_output=True, text=True); raw = [float(v) for v in re.findall(r"no cut in the fit ([\d.]+)\)", run.stdout)]
has("the cut left out", "by up to $1.4\\%$ on functions with a known residue", ok=run.returncode == 0 and len(raw) == 12 and min(raw) > 1 and f"{100 * (max(raw) - 1):.1f}" == "1.4")
ALL = [r for r in rows("solver/newmath/reversal.csv") if r["kind"] == "limit" and 3.2 <= float(r["D"]) <= 8]
near_ = lambda D, k: abs(float(D["limit"]) + 2 * math.atanh(1 / math.sqrt(float(D["D"]) - 1)) - 2 * math.atanh(1 / math.sqrt(float(D["D"]) - 1 + k))) <= float(D["spread"]) + float(D["interp_err"] or 0)
back_ = subprocess.run([sys.executable, "-B", str(NEW / "reversal.py"), "limit", "--mutate=reverse"], capture_output=True, text=True).stdout
has("the extrapolation", "at $19$ dimensions from $3.2$ to $8$", "At the ten dimensions from $3.4$ to $5$ the result misses the exact value by more than the last step, which is at most $0.024\\%$ of $w$ there. At the other nine it does not, but there the last step is $0.1$ to $4\\%$", "in place of $\\sqrt{D-1}$ it misses at all $19$", "with the data reversed in time they fail the same test at all $19$", ok=len(ALL) == 19 and {float(r["D"]) for r in ALL if not near_(r, 0)} == {float(r["D"]) for r in LIM} and f"{max(100 * float(r['spread']) / exact(float(r['D'])) for r in LIM):.3f}" == "0.024" and [f"{f(100 * float(r['spread']) / exact(float(r['D'])) for r in ALL if near_(r, 0)):.{n}f}" for f, n in ((min, 1), (max, 0))] == ["0.1", "4"] and [sum(near_(r, k) for r in ALL) for k in (0, -1, 1)] == [9, 0, 0] and "0 of 19 pass" in back_ and len(re.findall(r"^D .*FAIL", back_, re.M)) >= 19)
FLIP = rows("solver/newmath/center_flip.csv"); sharp = [abs(float(r["value"])) for r in FLIP if r["table"] == "sharp"]; sharp[0] *= 0.5 if mut == "push" else 1; B = defaultdict(dict); [B[r["D"], r["at"]].__setitem__(r["name"], float(r["value"])) for r in FLIP if r["table"] == "bounce" and r["name"] in ("beta_in", "beta_out")]
back = [abs(v["beta_in"] - v["beta_out"]) for (D, _), v in B.items() if 4 <= float(D) <= 7 and len(v) == 2]
has("the length of a rest", "longer by $0.02$ than that of solution 3", "it became about ten thousand times smaller", "From $D=4$ to $7$ the center shrinks before the reversal and grows after it at nearly the same rate", "In four dimensions there is one, within $2\\%$, for every period that we tried",
    ok=len(sharp) == 3 and 0.8e4 < sharp[0] / sharp[-1] < 1.3e4 and sharp == sorted(sharp, reverse=True) and len(back) >= 5 and max(back) < 0.07 and "with misfits of 0.8 % to 1.4 %" in note("notes/REST_WAVE.md") and "half period 0.02 above solution 3's a field repeats" in note("notes/CENTER_FLIP.md"))
TURN = {(float(r["D"]), int(r["solution"])): float(r["value"]) - (0.02 if mut == "turn" and r["solution"] == "6" else 0) for r in rows("solver/newmath/period_closure.csv") if r["table"] == "beyond" and r["name"] == "one_solution_adds"}; off_ = lambda a, b: max(abs(v - 1) for (D, _), v in TURN.items() if a <= D <= b)
has("the relation on solutions 5 to 7", "At $D=4$, $4.5$ and $5$ the rule then held for solutions 5 and 6, and at $D=5$ for solution 7, within $0.017$ of a turn", "At $D=6$ and $7$ the steps are off by up to $0.044$, those of the lower solutions included", ok={k for k in TURN if k[0] <= 5} == {(4.0, 5), (4.0, 6), (4.5, 5), (4.5, 6), (5.0, 5), (5.0, 6), (5.0, 7)} and f"{off_(4, 5):.3f}" == "0.017" and off_(6, 7) < 0.0335 and abs(TURN[4.0, 5] - 1) > 0.005 < abs(TURN[4.0, 6] - 1))
PER = {(float(r["D"]), int(r["solution"])): float(r["Delta"]) for r in S if r["best"] == "1"}; law = lambda D: 16 * math.atanh(1 / math.sqrt(D - (0 if mut == "step" else 1))) / (D - 2); less = lambda D, k: 100 * (1 - (PER[D, k + 1] - PER[D, k]) / law(D)); BEY = {(r["D"], r["solution"]): 100 * float(r["value"]) / law(float(r["D"])) for r in rows("solver/newmath/period_closure.csv") if r["table"] == "beyond" and r["name"] == "step_below_formula"}
has("the step of the period", "comes within $1\\%$ of the amount by which the period grows from the fifth solution to the sixth", "From solution 6 to 7 they are $0.4\\%$ below it at $D=6$ and $0.5\\%$ at $D=7$", "the steps are about $30\\%$ and $10\\%$ below the formula. From $D=8.5$ to $10$ it is constant, and there the relation itself is off, by $1$ to $3\\%$. Above $D=10$ $m^2$ is negative", "From $D=10$ on the steps move away from the formula as the number grows, and at $D=20$, where the rests are short, they settle $9\\%$ below it",
    ok=all(0 < less(D, 5) < 1 and less(D, 2) > less(D, 3) > less(D, 5) for D in (6.0, 7.0)) and f"{BEY['6', '7']:.1f} {BEY['7', '7']:.1f}" == "0.4 0.5" and all(abs(less(4.0, k) - 30) < 1.2 for k in (2, 3, 4, 5)) and {round(less(5.0, k)) for k in (2, 3, 4, 5)} == {9, 10} and all(1 < less(D, k) < 3.1 for D in (8.5, 10.0) for k in (2, 3, 4, 5)) and all(a < b for D in {d for d, _ in PER if 10 <= d < 20} for v in [[less(D, k) for k in range(2, 11) if (D, k) in PER and (D, k + 1) in PER]] for a, b in zip(v, v[1:])) and all(round(less(20.0, k)) == 9 for k in range(5, 11)))


def tails(k):
    """the rates at which 1 - |g| falls after a reversal and rises before the next, in solution k at D = 4: straight lines through its logarithm where it is between 0.003 and 0.05.
    Then 1 - |g| over the sum of the two parts, each from Eq. (5) with nothing fitted, at 0.25, 0.6, 0.7 and 0.8 of the half period"""
    Q = sorted((float(r["s"]), math.sqrt(2) * float(r["rate"]), float(r["half_period"])) for r in rows("solver/newmath/cone_waves.csv") if r["D"] == "4" and r["solution"] == str(k)); h = Q[0][2]; full = sorted({round(a + h * i, 7): b * (-1) ** i for i in range(-3, 4) for a, b, _ in Q}.items())
    z0 = min((a - b * (c - a) / (d - b) for (a, b), (c, d) in zip(full, full[1:]) if b < 0 <= d), key=abs); inside = [(a - z0, 1 - b) for a, b in full if 0.3 < a - z0 < h - 0.3]; low_ = min(inside, key=lambda v: v[1])[0]
    fit = lambda p: np.polyfit([x for x, _ in p], [math.log(y) for _, y in p], 1)[0]
    A, B_, C_ = math.log(2) / 2 / (root + 1), math.log(2) / 2 / (root - 1), -1 / (root ** 2 - 1); old = lambda x: math.exp(-2 * (root + 1) * (x - B_ - C_ * math.log(1 + 1 / root))); new = lambda x: math.exp(2 * (root - 1) * (x + A - C_ * math.log(1 - 1 / root)))
    over = [v[1] / (old(v[0]) + new(v[0] - h)) for part in (0.25, 0.6, 0.7, 0.8) for v in [min(inside, key=lambda q: abs(q[0] - part * h))]]
    return -fit([v for v in inside if 0.003 < v[1] < 0.05 and v[0] < low_]), fit([v for v in inside if 0.003 < v[1] < 0.05 and v[0] > low_]), over


root = math.sqrt(4 if mut == "tail" else 3); two = [tails(k) for k in (3, 4, 5, 6)]
alone_ = [abs(np.polyfit([lasts(side * (1 - v), root) for v in E_], [math.log(v) for v in E_], 1, w=[math.sqrt(1 / abs((2 - v) * (root + side * (1 - v)))) for v in E_])[0]) for side in (1, -1) for E_ in [[0.003 * (0.05 / 0.003) ** (i / 400) for i in range(401)]]]      # evenly spaced in time
has("the two parts within a rest", "In four dimensions they are $5.46$ and $1.46$ for very small differences. Between $0.003$ and $0.05$, where we can read them, the exact reversal itself has $5.39$ and $1.48$. Solutions 5 and 6 have the same two values, and solutions 3 and 4 come within $7\\%$ of them", "Where both parts are smallest, a small wave is seen besides them", ok=f"{2 * (root + 1):.2f} {2 * (root - 1):.2f}" == "5.46 1.46" and [f"{v:.2f}" for v in alone_] == ["5.39", "1.48"] and all(f"{two[i][0]:.2f} {two[i][1]:.2f}" == "5.39 1.48" for i in (2, 3)) and all(abs(two[i][j] / alone_[j] - 1) < 0.07 for i in (0, 1) for j in (0, 1)) and all(abs(q[0] - 1) > 0.2 and max(abs(v - 1) for v in q[1:]) < 0.08 for _, _, q in two[1:]))


def grown(k):
    """the growing part of a rest in solution k at D = 4, carried back to the last reversal along Eq. (5): read where 1 - |g| is between 0.05 and 0.3 in the second half of the rest"""
    Q = sorted((float(r["s"]), math.sqrt(2) * float(r["rate"]), float(r["half_period"])) for r in rows("solver/newmath/cone_waves.csv") if r["D"] == "4" and r["solution"] == str(k)); h = Q[0][2]; full = sorted({round(a + h * i, 7): b * (-1) ** i for i in range(-3, 4) for a, b, _ in Q}.items())
    z0 = min((a - b * (c - a) / (d - b) for (a, b), (c, d) in zip(full, full[1:]) if b < 0 <= d), key=abs); G_ = 2 * (root - 1); front = math.exp(G_ * (math.log(2) / 2 / (root + 1) + math.log(1 - 1 / root) / (root ** 2 - 1)))
    return sorted(front * math.exp(G_ * (lasts(-b, root) - (a - z0))) for a, b in full if h / 2 < a - z0 < h and 0.05 < 1 - b < 0.3)[::-1]


CORE4 = {r["solution"]: float(r["radius_over_cone"]) for r in rows("solver/newmath/largest_gravity.csv") if float(r["D"]) == 4}; over_one = max(math.sqrt(2) * abs(float(r["rate"])) for r in rows("solver/newmath/cone_waves.csv") if r["D"] == "4" and r["solution"] == "6") - 1
part = [v[len(v) // 2] for v in (grown(k) for k in range(2, 7))]; CORE_ = {r["solution"]: float(r["X_core"]) for r in rows("solver/newmath/flow_shell_states.csv") if r["D"] == "7"}; H7 = {k: PER[7.0, k] / 2 for k in (4, 5, 6)}
has("the size of the growing part", "There it is about $2\\times10^{-3}$ in solution 2, and about 15 times smaller in each further solution, down to $5\\times10^{-8}$ in solution 6", "becomes only $1.0$ to $1.1$ times smaller, and the growing part $7$ times", "Both shrink by nearly constant factors, about $3$ and $15$", "in solution 6 $|g|$ exceeds $1$ there, by $1.4\\times10^{-6}$",
    ok=f"{part[0]:.1e} {part[-1]:.0e}" == "2.2e-03 5e-08" and {round(a / b) for a, b in zip(part, part[1:])} == {14, 15} and [f"{CORE_[a] / CORE_[b]:.1f}" for a, b in ("45", "56")] == ["1.0", "1.1"] and all(3.0 < CORE4[a] / CORE4[b] < 3.35 for a, b in ("23", "34", "45", "56")) and f"{over_one:.1e}" == "1.4e-06" and all(round(math.exp(2 * (math.sqrt(6) - 1) * (H7[k + 1] - H7[k]))) == 7 for k in (4, 5)))


def relation(D, period, A):
    """the turns of Eq. (10) less those at mb -> 0, by the formulas of Appendix C alone: b by bisection, the phase followed from small arguments"""
    from scipy.special import jv, yv
    n, s, d = D - 2, math.sqrt(D - 1), (D - 2) * period / 4; mu, w_ = d / exact(D), lambda b: d / math.hypot(b, d); field_ = lambda b: (math.hypot(b, d) - s * math.log(2) + w_(b) * math.atanh(w_(b) / s) + s / 2 * math.log(1 - (w_(b) / s) ** 2)) / n; lo, hi = 0.0, 50 * period
    for _ in range(100): mid_ = (lo + hi) / 2; lo, hi = (mid_, hi) if field_(mid_) < A else (lo, mid_)
    x = np.linspace(0, math.sqrt(2 if mut == "wave" else 2 - n / 4) * lo, 4001)[1:]; j, y = jv(mu, x), yv(mu, x); fine = np.isfinite(y) & (np.abs(y) < 1e250); first = np.unwrap(np.arctan2(y[fine], j[fine]))[-1]
    return first / 2 / math.pi, mu / 2


SIZE = {(float(r["D"]), int(r["solution"])): (float(r["Delta"]), float(r["A"])) for r in rows("solver/newmath/center_size.csv") if r["D"] != "inf" and float(r["miss"] or 0) < 1e-7 and float(r["tail"] or 0) < 1e-7}
for r in rows("solver/newmath/rest_least.csv"): SIZE.setdefault((float(r["D"]), int(r["solution"])), (2 * float(r["half_period"]), float(r["half_period"]) * float(r["mean_rate"]) / 2))
PH = {k: relation(k[0], *SIZE[k]) for k in SIZE if k[0] in (4, 5, 6, 7) and 2 <= k[1] <= 7}; grows = {(D, k): (PH[D, k][0] - PH[D, k - 1][0], sum(PH[D, k]) - sum(PH[D, k - 1])) for D, k in PH if (D, k - 1) in PH}
has("the relation by a second program", "$m^2=2-(D-2)/4$", "There the first term changes by more than a quarter of a turn from one solution to the next", "There the first term of Eq.~\\eqref{eq:relation} hardly changes from one solution to the next", "in four dimensions from $0.33$ to $0.28$", "are each about $2\\%$ of a turn, and they nearly cancel",
    ok=all(abs(grows[k][1] - v) < 2e-4 for k, v in TURN.items() if k[0] != 4.5 and not (mut == "turn" and k[1] == 6)) and min(abs(v[0]) for (D, _), v in grows.items() if D == 4) > 0.25 and max(abs(v[0]) for (D, _), v in grows.items() if D > 5) < 0.03 and f"{max(abs(v[1] - 1) for (D, _), v in grows.items() if D > 5):.3f}" == "0.044" and [f"{sum(PH[4.0, k]) - k:.2f}" for k in (2, 6)] == ["0.33", "0.28"] and all(0.01 < 1 - grows[k][1] < 0.03 and -0.03 < grows[k][0] < -0.01 for k in ((6.0, 6), (6.0, 7), (7.0, 6))))


def kol(d, c, th):
    """Eq. (3) over Kol's Eq. (3.10) at one point, t = chi and rho = exp(theta/s): the ratios of the parts of the metric, and the difference of the fields"""
    n, s = d - 2, math.sqrt(d - 1); k = math.sqrt(d - 2) if mut == "kol" else s; rho, r2 = math.exp(th / k), (math.cosh(c) * math.exp(s * th)) ** (2 / n); f = (rho ** 2 * math.cosh(c) ** 2 / (d - 1)) ** (1 / n)
    return f * (rho / k) ** 2 * (n - 1) / r2, f * rho ** 2 / (d - 1) * (n - 1) / r2, f * rho ** 2 / (d - 1) * (d - 3) / r2, math.sqrt(2 * (d - 1) / n) * (math.log(rho * math.cosh(c)) - 0.5 * math.log(d - 1)) - math.sqrt(2) * (th + s * math.log(math.cosh(c))) / math.sqrt(n)


same = [[kol(d, c, th) for c, th in ((-1.3, 0.4), (0.2, -0.9), (1.7, 1.1))] for d in (4, 5, 7)]
has("Kol's solution", "compared with Eq.~(3.10) of Ref.~\\cite{Kol2006} at $D=4$, $5$ and $7$: up to a constant factor they are the same", ok=all(max(max(q[:3]) for q in v) / min(min(q[:3]) for q in v) - 1 < 1e-12 and max(q[3] for q in v) - min(q[3] for q in v) < 1e-12 for v in same))
left = re.sub(r"\\(cite|ref|eqref|label|file|includegraphics|begin|end|input)(\[[^]]*\])?\{[^}]*\}", " ", left); num = [x for x in re.findall(r"(?<![A-Za-z_\\{])\d[\d.,]*\d|\d\.\d+", left)]; say(not num, f"every number of two digits or more is covered {num or ''}")
cites = {k.strip() for c in re.findall(r"\\cite\{([^}]*)\}", body) for k in c.split(",")}; items = re.findall(r"\\bibitem\{([^}]*)\}", bib) + (["Unused2026"] if mut == "cite" else []); say(cites == set(items) and len(items) == len(set(items)), f"every reference is cited and defined {sorted(cites ^ set(items)) or ''}")
print("PASS" if not bad else f"FAIL: {bad}"); sys.exit(bool(bad))
