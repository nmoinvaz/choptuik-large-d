#!/usr/bin/env python3
"""check_paper.py [--mutate=NAME]: the numbers printed in main.tex against the files of the repository, exit 1 on a miss.
Every decimal number, and every whole one of two or more digits, must be covered by a check here.  What it does not see: words.
Mutations, each must fail: digit, extra, cite, period (solution 6), rest (the bound of a rest, 0.8 for 0.9), area (the exact area with D in place of D - 1), miss (solution 6's area), residue (1/sqrt(D - 2)), delta (solution 6's distance),
path (the way inward with D - 2), scaled (one curve 5 % higher), program (the two programs' distances), plane (the continuation to complex time), sign (the field of rest.svg upside down), spots (the singularities of plane.svg one tenth farther from real time), mirror (time in plane.svg to the left), dark (a style block), growth (the growing part with D - 2), rings (the period of solution 5 one percent longer), axis (D in periods.svg to the left), push (a weaker change at the first of the three trials), power (the power at the cone with W off by 1 %), pairs (the area of solution 5 with the other sign), free (the fitted constant 0.5 % higher), count (solution 2 without its second program), further (the further program's period of solution 1 longer by 1e-8), wide (its area of solution 2 at D 6 larger by 0.02 %), phase (the push at the cone with one sign for all widths), series (the series at the cone twice as long in ln X), ratio (the third program's test at the cone failed for solution 6), powers (solution 6 with 50 powers at the cone another 1e-8 away), held (solution 3's residual ten times larger with the period held off), joint (solution 4's pieces join a hundred times better with the period held), calm (gravity on the cone in solution 3 two percent lower), turn (the largest rate of solution 1 ten percent higher), onefact (the growing rate within a rest ten percent higher), arrive (solution 4's reversal at the center one unit of time later), second (the second solver's period of solution 5 off by 1e-9), room (Choptuik's period longer by 0.6, so that two exact reversals would cross at the rate of a rest), still (solution 6 with a rest at the highest D), wait (the growing part of solution 4 ten percent larger), tail (the two rates within a rest with D in place of D - 1), span (the time of a reversal with D in place of D - 1), kol (Kol's solution with D - 2); rest also reaches the shaded rests and the rings, path and residue the drawings of these names"""
import csv
import importlib.util
import math
import re
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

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
say(max(abs(a / big - b) for a, b in slopes) < 0.06, "rest.svg: the field changes at the rate drawn below it, and falls where the rate is positive")
run = subprocess.run([sys.executable, "-B", str(NEW / "reversal_plane.py"), "--check"] + (["--mutate=data"] if mut == "plane" else []), capture_output=True); has("the continuation to complex time", "at the distance $\\delta=0.169$", ok=run.returncode == 0)
S = rows("hp/data/solutions_all_D.csv"); per = {int(r["solution"]): float(r["Delta"]) for r in S if float(r["D"]) == 4 and r["best"] == "1" and int(r["solution"]) < 7}
if mut == "period": per[6] += 0.02
gap = [per[k + 1] - per[k] for k in range(2, 6)]
has("the periods in four dimensions", "each repetition is 31 times smaller", "From the second solution on the periods are nearly equally spaced in four dimensions", ok=round(math.exp(per[1])) == 31 and max(gap) - min(gap) < 0.09)
WAVE, top, SH = defaultdict(list), 0.8 if mut == "rest" else 0.9, {}
for r in rows("solver/newmath/cone_waves.csv"):
    if r["D"] == "4": WAVE[int(r["solution"])].append((float(r["s"]), abs(math.sqrt(2) * float(r["rate"])), 2 * float(r["half_period"])))
for k, q in WAVE.items():
    q.sort(); q.append((q[0][0] + q[0][2] / (1 if q[-1][0] - q[0][0] > 0.75 * q[0][2] else 2), q[0][1], 0)); SH[k] = sum((c - a) * (1 if min(b, d) > top else 0 if max(b, d) <= top else (max(b, d) - top) / abs(d - b)) for (a, b, _), (c, d, _) in zip(q, q[1:])) / (q[-1][0] - q[0][0])
CALM = {int(r["solution"]): float(r["largest_C"]) * (0.98 if mut == "calm" and r["solution"] == "3" else 1) for r in rows("solver/newmath/cone_gravity.csv") if r["D"] == "4"}; HIGH = {k: max(b for _, b, _ in q) * (1.1 if mut == "turn" and k == 1 else 1) for k, q in WAVE.items()}
HIGH_D = {k: sorted({(float(r["D"]), float(r["wait"])) for r in rows("solver/newmath/reversal.csv") if r["wait"] and r["kind"] == "polar" and r["solution"] == str(k) and float(r["D"]) > 7.4}) for k in range(2, 7)}
has("gravity at rest, and the exception", "it is $1/2$ in the static solution, and on the cone it comes up to $0.48$ in solution 2 and to $0.498$ or more from solution 3 on", "At higher $D$ the other rests become shorter and end", ok=all(next(w for _, w in reversed(HIGH_D[k])) + (1 if mut == "still" and k == 6 else 0) == 0 and HIGH_D[k] == sorted(HIGH_D[k], key=lambda q: -q[1]) for k in range(2, 7)) and f"{CALM[2]:.2f} {CALM[3]:.3f}" == "0.48 0.498" and 0.4978 < min(CALM[k] for k in (3, 4, 5, 6)) and max(CALM.values()) < 0.5 and min(HIGH[k] for k in range(2, 7)) > 0.95)
has("the rests", "in four dimensions it never rests, and its reversal is not the exact one", "We say that they rest while $|g|>0.9$", "(shaded: $|g|>0.9$)", "In four dimensions solution 2 rests for $49\\%$ of the time and solution 6 for $82\\%$",
    ok=SH[1] == 0 and [f"{100 * SH[k]:.0f}" for k in (2, 4, 6)] == ["49", "74", "82"])
wide = [tuple(map(float, q)) for q in re.findall(r'<rect x="([\d.]+)" y="18" width="([\d.]+)"[^>]*fill="#ece8dd"', (HERE / "rest.svg").read_text(encoding="utf-8"))]; say(len(wide) == 4 and abs((wide[1][1] + wide[2][1]) / (wide[3][0] - wide[1][0]) - SH[4]) < 0.004, "rest.svg: the shaded part of a period is solution 4's share of rest")


def lasts(g, s):
    """the time of Eq. (5) from 0 to g, in closed form"""
    return -math.log(1 - g) / 2 / (s + 1) + math.log(1 + g) / 2 / (s - 1) - math.log((s + g) / s) / (s * s - 1)


def outside(k, top_=0.9):
    """period and time per period with |g| below the bound of solution k at D = 4; the crossings by interpolation in artanh g"""
    Q = sorted((float(r["s"]), math.sqrt(2) * float(r["rate"]), float(r["half_period"])) for r in rows("solver/newmath/cone_waves.csv") if r["D"] == "4" and r["solution"] == str(k)); h = Q[0][2]; full = sorted({round(a + h * i, 7): b * (-1) ** i for i in range(-3, 4) for a, b, _ in Q}.items())
    if max(abs(b) for _, b in full) < top_: return 2 * h, 2 * h
    cross = lambda v: [a + (math.atanh(v) - math.atanh(b)) * (c - a) / (math.atanh(d) - math.atanh(b)) for (a, b), (c, d) in zip(full, full[1:]) if b < v <= d]; up_ = min(cross(-top_), key=abs)
    return 2 * h, 2 * (min(x for x in cross(top_) if x > up_) - up_)


def centered(k):
    """half a period of solution k at D = 4, its rate against the time from the rising zero"""
    Q = sorted((float(r["s"]), math.sqrt(2) * float(r["rate"]), float(r["half_period"])) for r in rows("solver/newmath/cone_waves.csv") if r["D"] == "4" and r["solution"] == str(k)); h = Q[0][2]; full = sorted({round(a + h * i, 7): b * (-1) ** i for i in range(-3, 4) for a, b, _ in Q}.items())
    z0 = min((a - math.atanh(b) * (c - a) / (math.atanh(d) - math.atanh(b)) for (a, b), (c, d) in zip(full, full[1:]) if b < 0 <= d and -1 < b and d < 1), key=abs); return h, [(a - z0, b) for a, b in full if abs(a - z0) <= h / 2]


def curve_(t, s):
    """g of Eq. (5) with the constant s at the times t from its zero"""
    g = np.r_[-1 + np.logspace(-12, -2, 900), np.linspace(-0.99, 0.99, 3000), 1 - np.logspace(-2, -12, 900)[1:]]; return np.interp(t, [lasts(v, s) for v in g], g)


def widest(k): h, q = centered(k); return float(np.max(np.abs(np.array([b for _, b in q]) - curve_([a for a, _ in q], math.sqrt(3)))))


def freed(k):
    """the constant of Eq. (5) fitted to solution k between g = -0.9 and 0.9, the zero free as well"""
    q = [(a, b) for a, b in centered(k)[1] if abs(b) < 0.9]; t, g = np.array(q).T; s, z = math.sqrt(3), 0.0
    for _ in range(12): r0 = g - curve_(t - z, s); J = np.c_[(curve_(t - z, s + 1e-3) - curve_(t - z, s - 1e-3)) / 2e-3, (curve_(t - z - 1e-3, s) - curve_(t - z + 1e-3, s)) / 2e-3]; ds, dz = np.linalg.lstsq(J, r0, rcond=None)[0]; s, z = s + ds, z + dz
    return s


one_ = (lambda s: lasts(0.9, s) - lasts(-0.9, s))(math.sqrt(4 if mut == "span" else 3)); OUT = {k: outside(k) for k in range(1, 7)}
other = {v: [outside(k, v)[1] for k in range(2, 7)] for v in (0.8, 0.95)}
has("the time outside the rests", "the periods of solutions 2 to 6 grow from $7.7$ to $22.4$", "Almost only the rests grow, by $3.6$ to $3.7$ from one solution to the next", "leads from $g=-0.9$ to $0.9$ in the time $1.974$. Two reversals take $3.95$", "take nearly the same time from the second solution on, $3.91$ to $3.96$",
    ok=f"{one_:.3f} {2 * one_:.2f}" == "1.974 3.95" and [f"{f(OUT[k][1] for k in range(2, 7)):.2f}" for f in (min, max)] == ["3.91", "3.96"] and f"{OUT[2][0]:.1f} {OUT[6][0]:.1f}" == "7.7 22.4" and all(max(v) / min(v) < 1.04 for v in other.values()) and {f"{OUT[k + 1][0] - OUT[k + 1][1] - OUT[k][0] + OUT[k][1]:.1f}" for k in range(2, 6)} == {"3.6", "3.7"})


def crossing(k):
    """the rate at which an exact reversal and its mirror image half a period of solution k later cross at D = 4"""
    h, lo, hi = (per[k] + (0.6 if mut == "room" and k == 1 else 0)) / 2, 0.0, 1 - 1e-12
    for _ in range(60): c = (lo + hi) / 2; lo, hi = (c, hi) if lasts(c, math.sqrt(3)) - lasts(-c, math.sqrt(3)) < h else (lo, c)
    return lo


MEET = {(r["name"], int(r["solution"])): float(r["value"]) for r in rows("solver/newmath/cone_number.csv") if r["table"] == "meet" and r["D"] == "4"}; MINE = {k: crossing(k) for k in range(1, 7)}
has("why solution 1 has no rest", "Choptuik's solution is the exception there: its reversals follow each other too soon for a rest", "cross at the rate $0.989$ with the period of solution 2, but at $0.865$ with Choptuik's", "it turns back at $0.817$",
    ok=f"{MINE[2]:.3f} {MINE[1]:.3f} {HIGH[1]:.3f}" == "0.989 0.865 0.817" and all(abs(MINE[k] - MEET["exact_reversals_cross_at", k]) < 1e-6 and abs(HIGH[k] - MEET["largest_rate", k]) < 1e-5 for k in MINE) and HIGH[1] < MINE[1] < 0.9 < 0.98 < min(MINE[k] for k in range(2, 7)))
exact = lambda D: 2 * math.atanh(1 / math.sqrt(D - (0 if mut == "area" else 1))); AR = {}
for r in rows("solver/newmath/reversal.csv"):
    if r["kind"] == "rt" and r["w"] and r["solution"] != "1": AR[int(r["solution"]), round(float(r["D"]), 4)] = float(r["w"])
for r in rows("solver/newmath/reversal.csv"):
    if r["kind"] == "polar" and r["w"] and r["solution"] != "1": AR.setdefault((int(r["solution"]), round(float(r["D"]), 4)), float(r["w"]))
SIX = rows("solver/newmath/center_pole_sixth.csv"); AR |= {(int(r["solution"]), round(float(r["D"]), 4)): float(r["area"]) * (1.0001 if mut == "miss" and r["solution"] == "6" else 1) for r in SIX}
m = [abs(AR[k, 4.0] - exact(4)) for k in range(2, 7)]; ratio = [a / b for a, b in zip(m, m[1:])]
has("the area in the introduction", "misses the exact one by about $1\\%$ in the second solution and by less than a thousandth of a percent in the sixth", "Solution 2 misses the exact area by about $1\\%$. Each further solution comes five to nine times closer in the area", ok=5 <= min(ratio) + 0.05 and max(ratio) < 9 and round(100 * m[0] / exact(4)) == 1 and m[4] / exact(4) < 1e-5)
for r in rows("solver/newmath/reversal.csv"):
    if r["kind"] in ("rt", "polar") and r["w"] and r["solution"] == "1": AR.setdefault((1, round(float(r["D"]), 4)), float(r["w"]))
for r in csv.DictReader(x for x in open(HERE / "extra_areas.csv", encoding="utf-8") if x[0] != "#"): AR.setdefault((int(r["solution"]), float(r["D"])), float(r["area"]))
if mut == "pairs": AR[5, 4.0] = 2 * exact(4) - AR[5, 4.0]
CURVE = {(int(r["solution"]), round(float(r["D"]), 4)): float(r["curve"]) for r in rows("solver/newmath/reversal.csv") if r["kind"] in ("polar", "rt") and r["curve"]}
pct = lambda v, D: f"${v:.{2 if abs(v) >= 1 else (3 if abs(v) >= 0.1 else 4) if D == 4 else 2 if abs(v) >= 0.07 else 3}f}$"; mil = lambda v: f"{1000 * v:.{0 if v >= 0.0095 else 1}f}"
AREAS = [" & ".join([f"{D:g}"] + [pct(100 * (AR[k, float(D)] / exact(D) - 1), D) if (k, float(D)) in AR else "--" for k in range(1, 7)]) + "\\\\" for D in (4, 4.5, 5, 6, 7)]
WIDE = {k: widest(k) for k in range(1, 7)}; CURVE |= {(k, 4.0): WIDE[k] for k in (5, 6)}; CURVES = [" & ".join([f"{D:g}"] + [mil(CURVE[k, float(D)]) if (k, float(D)) in CURVE else "--" for k in range(1, 7)]) + "\\\\" for D in (4, 5, 6, 7)]
has("the table of the areas and of the largest differences", *AREAS, *CURVES, "in units of $10^{-3}$", "Choptuik's passes through $w$ between $D=6$ and $8$", ok=all(abs(WIDE[k] / CURVE[k, 4.0] - 1) < 0.02 for k in (2, 3, 4)) and AR[1, 6.0] < exact(6) and AR[1, 8.0] > exact(8))
closer = [WIDE[k] / WIDE[k + 1] for k in range(1, 6)]; has("the rate comes closer", "and three to five times closer in the rate", ok=3 <= min(closer) and max(closer) <= 5)
err = lambda D, ks=range(2, 7): [AR[k, D] - exact(D) for k in ks]; pair = [b / a for a, b in zip(err(4.0), err(4.0)[2:])]


def forecast(e):
    """the next error from e, four errors in a row, each the same combination of the two before it"""
    b, a = np.linalg.solve([e[:2], e[1:3]], e[2:4]); return b * e[2] + a * e[3]


def free_limit(e): m_ = np.linalg.solve([[e[i], e[i + 1], 1] for i in range(3)], e[2:5]); return m_[2] / (1 - m_[0] - m_[1])


near45 = sorted((abs(D - 4.5), D) for k, D in AR if k == 2)[:4]; AR[2, 4.5] = exact(4.5) * (1 + sum((AR[2, d] / exact(d) - 1) * math.prod((4.5 - e) / (d - e) for _, e in near45 if e != d) for _, d in near45))      # not in the table: between its neighbors in D
aim = {D: (100 * forecast(err(D)[:4]) / exact(D), 100 * err(D)[4] / exact(D), 100 * free_limit(err(D)) / exact(D)) for D in (4.0, 4.5, 5.0, 6.0, 7.0)}
has("the limit", "the signs come in pairs from solution 2 on, and each error from solution 4 on is $-0.021$ to $-0.026$ times the one two solutions before it", "then forecast $-0.0004\\%$ for solution 6, and $-0.0005\\%$ is computed", "At $D=6$ and $7$ the forecasts are within $2\\%$ of the error of solution 6", "it lies within $0.04\\%$ of $w$ at these three dimensions", "At $D=4.5$ and $5$ this rule does not forecast solution 6, although its error is at most $0.01\\%$", "At $D=6$ each solution from the fourth on halves the error, and at $D=7$ it takes off a third",
    ok=f"{max(pair):.3f} {min(pair):.3f}" == "-0.021 -0.026" and f"{aim[4.0][0]:.4f} {aim[4.0][1]:.4f}" == "-0.0004 -0.0005" and all(abs(aim[D][0] / aim[D][1] - 1) < 0.02 for D in (6.0, 7.0)) and all(abs(aim[D][2]) < 0.04 for D in (4.0, 6.0, 7.0)) and all(abs(aim[D][0] / aim[D][1] - 1) > 0.5 and abs(aim[D][1]) < 0.01 for D in (4.5, 5.0))
    and abs(err(6.0)[4] / err(6.0)[3] - 0.5) < 0.02 and abs(err(7.0)[4] / err(7.0)[3] - 0.667) < 0.002)
fits = [freed(k) * (1.005 if mut == "free" else 1) for k in (3, 4, 5, 6)]; has("the constant left free", "Fitted between $g=-0.9$ and $0.9$", "it comes out as $1.73$ in solutions 3 and 4 and as $1.732$ in solutions 5 and 6, where $\\sqrt3=1.732$", ok=[f"{v:.2f}" for v in fits[:2]] == ["1.73"] * 2 and [f"{v:.3f}" for v in fits[2:]] == ["1.732"] * 2)
low = [abs(AR[k, D] / exact(D) - 1) for k, D in AR if k >= 3 and 3.2 <= D <= 5.4]
has("the area at other dimensions", "From $D=3.2$ to $5.4$ solutions 3 and higher stay within $0.3\\%$", "Below $D=3.2$ we have only solution 3 of these, and toward $D=3$ it misses by up to $1\\%$", ok=max(low) < 0.003 and {k for k, D in AR if k >= 3 and D < 3.2} == {3} and f"{100 * max(abs(AR[3, D] / exact(D) - 1) for k, D in AR if k == 3 and D < 3.2):.0f}" == "1")
sys.path.insert(0, str(NEW)); import flip_shell  # noqa: E402
off_path = defaultdict(list); [off_path[r["solution"]].append(abs(math.log(float(r["X"])) - flip_shell.curve(float(r["clock"]), s=math.sqrt(2 if mut == "path" else 3)))) for r in rows("solver/newmath/flip_shell.csv")]
SS = [r for r in rows("solver/newmath/flow_shell_states.csv") if r["rays"] != "0"]; most = lambda lo, hi: max(float(r["max"]) for r in SS if lo <= float(r["D"]) <= hi and r["solution"] in "456")
has("the path inward", "the rate vanishes $0.47$ later", "in solutions 3 to 6 within $2\\%$ in radius, from the light cone to $1.5$ times the radius of the core", "Solution 2 misses the path by up to $3.5\\%$", "from $D=4.5$ to $6$ as well. At $D=3.5$ and $3.7$ solutions 4 and 5 miss it near the core, by about $11\\%$ and $5\\%$", "Shallow minima, above $0.3$, are left out", "The dots end at $1.5$ times the radius of the core",
    ok=max(max(off_path[k]) for k in "3456") < 0.02 and f"{100 * max(off_path['2']):.1f}" == "3.5" and most(4.5, 6) < 0.02 and "Least values above 0.3 are" in flip_shell.__doc__ and f"{most(3.5, 3.5):.2f}" == "0.11" and f"{most(3.7, 3.7):.2f}" == "0.05")


def scales(f, log=False):
    """value of a pixel along and across, from the tick labels of a drawn figure"""
    T = [(float(x), float(y), at_, float(s.replace("−", "-"))) for x, y, at_, s in re.findall(r'<text x="([\d.]+)" y="([\d.]+)" font-size="11.5" fill="[^"]*" text-anchor="(middle|end)">([−\d.]+)</text>', (HERE / f).read_text(encoding="utf-8"))]
    X_, Y_ = sorted((x, v) for x, _, a, v in T if a == "middle"), sorted((y - 4, math.log(v) if log else v) for _, y, a, v in T if a == "end"); go = lambda p: lambda q: p[0][1] + (q - p[0][0]) * (p[-1][1] - p[0][1]) / (p[-1][0] - p[0][0]); return go(X_), go(Y_)


spec = importlib.util.spec_from_file_location("figures", HERE / "plot_figures.py"); FIG = importlib.util.module_from_spec(spec); spec.loader.exec_module(FIG); WHO = {v: k for k, v in FIG.P.COL.items()}
circles = lambda f: [(float(x), float(y), float(r), WHO[c]) for x, y, r, c in re.findall(r'<circle cx="([\d.]+)" cy="([\d.]+)" r="([\d.]+)" fill="(#\w+)"', (HERE / f).read_text(encoding="utf-8")) if c in WHO]
go, up = scales("path.svg"); lg = lambda p: (lambda a, b: lambda x: a + (b - a) * (x - p[0]) / (p[1] - p[0]))(math.log(go(p[0])), math.log(go(p[1]))); ticks4 = sorted(float(x) for x in re.findall(r'<text x="([\d.]+)" y="[\d.]+" font-size="11.5" fill="[^"]*" text-anchor="middle">', (HERE / "path.svg").read_text(encoding="utf-8"))); go4 = lg((ticks4[0], ticks4[-1])); drawn_ = [(up(y), go4(x), r, k) for x, y, r, k in circles("path.svg")]; way = [(up(y), go4(x)) for x, y in max(shape("path.svg", "polyline"), key=len)]; formula = lambda v: flip_shell.curve(v, s=math.sqrt(2 if mut == "path" else 3)); SHELL = defaultdict(list); [SHELL[int(r["solution"])].append((float(r["clock"]), math.log(float(r["X"])))) for r in rows("solver/newmath/flip_shell.csv")]
say(len(drawn_) > 15 and {k for *_, k in drawn_} == {3, 4, 5, 6} and all(min(math.hypot(a - u, b - v) for u, v in SHELL[k]) < 0.02 for a, b, _, k in drawn_) and all(abs(formula(a) - b) < 0.03 for a, b in way if a > 0) and sorted(k for *_, r, k in drawn_ if r > 4) == [3, 4, 5, 6] and all(abs(b - min(v for _, v in SHELL[k])) < 0.02 for _, b, r, k in drawn_ if r > 4), f"path.svg: {len(drawn_)} dots from the file, the large ones farthest in, and the line of the exact path")
look = FIG.P.pixels(FIG.P.PICTURE.findall((HERE / "plane.svg").read_text(encoding="utf-8"))[0]).astype(int).sum(2); half_ = look.shape[0] // 2; low = [np.argwhere(q == q.min()).mean(0) for q in (look[:half_], look[half_:])]; apart = (low[1][0] + half_ - low[0][0]) * 1.2 / look.shape[1] / 2; dist_ = next(float(r["delta"]) for r in rows("solver/newmath/center_pole.csv") if r["solution"] == "4" and float(r["D"]) == 4) * (1.1 if mut == "spots" else 1)
say(abs(apart - dist_) < 0.004 and abs(low[0][1] - low[1][1]) < 2, f"plane.svg: the two darkest places lie {apart:.3f} from real time, one above the other")
line5 = shape("plane.svg", "polyline")[0]; line5 = [(-x if mut == "mirror" else x, y) for x, y in line5]; go, up = scales("plane.svg"); zero5 = float(re.search(r'<circle cx="([\d.]+)"', (HERE / "plane.svg").read_text(encoding="utf-8"))[1]) * (-1 if mut == "mirror" else 1); tall5 = [float(v) for v in re.findall(r'<text x="[\d.]+" y="([\d.]+)" font-size="11.5" fill="[^"]*" text-anchor="end">(?:−?4|0)<', (HERE / "plane.svg").read_text(encoding="utf-8"))][:3]; unit5 = (max(tall5) - min(tall5)) / 8; mid5 = sorted(tall5)[1] - 4
side = lambda s: max(abs(y - mid5) for x, y in line5 if (x - zero5) * s > 0) / unit5; r4 = next(r for r in rows("solver/newmath/center_pole.csv") if r["solution"] == "4" and float(r["D"]) == 4)
say(abs(side(1) - float(r4["rate_after"])) < 0.05 and abs(side(-1) - float(r4["rate_before"])) < 0.05, f"plane.svg: time runs to the right, the largest rates are {side(-1):.2f} before and {side(1):.2f} after the reversal")
pic2 = (HERE / "periods.svg").read_text(encoding="utf-8"); go, up = scales("periods.svg"); unit2 = 1 / abs(up(1) - up(0)); hoop = [(float(r) / unit2, c_) for r, c_ in re.findall(r'<circle cx="[\d.]+" cy="[\d.]+" r="([\d.]+)" fill="none" stroke="(#\w+)"', pic2)]; ends = {k: [up(y) for x, y, r, c_ in circles("periods.svg") if r == 3.2 and c_ == k] for k in range(1, 7)}; arcs2 = defaultdict(list)
for x1, y1, r, x2, y2, c_ in re.findall(r'<path d="M([\d.]+) ([\d.]+)A([\d.]+) [\d.]+ 0 0 1 ([\d.]+) ([\d.]+)" fill="none" stroke="(#\w+)"', pic2): arcs2[WHO[c_]].append((float(r) / unit2, 2 * math.asin(math.dist((float(x1), float(y1)), (float(x2), float(y2))) / 2 / float(r))))
say([c_ for _, c_ in hoop] == [FIG.P.COL[1]] + [FIG.SHADE] * 5 and all(abs(v - per[k] * (1.01 if mut == "rings" and k == 5 else 1)) < 0.04 and abs(ends[k][0] - per[k]) < 0.04 for k, (v, _) in enumerate(hoop, 1)) and all(len(arcs2[k]) == 2 and abs(sum(a for _, a in arcs2[k]) / 2 / math.pi * per[k] - (1 - SH[k]) * per[k]) < 0.03 and all(abs(r - per[k]) < 0.04 for r, _ in arcs2[k]) for k in range(2, 7)), "periods.svg: each ring as large as its period and as its dot on the curve, the colored arcs as long as the time with |g| < 0.9")
at4 = [go(x) for x, y, r, c_ in circles("periods.svg") if r == 3.2]; say(len(at4) == 6 and all(abs(v - 4) < 0.05 for v in at4) and (go(1) - go(0)) * (-1 if mut == "axis" else 1) > 0, "periods.svg: D runs to the right, and its six dots stand at D = 4")
say(not any("<style" in (HERE / f"{f}.svg").read_text(encoding="utf-8") + ("<style" if mut == "dark" else "") for f in ("periods", "rest", "same", "path", "plane", "residue", "growth")), "no figure has colors of its own for a dark browser")
go, up = scales("same.svg"); gap2 = [(float(x), float(w)) for x, w in re.findall(r'<rect x="([\d.]+)" y="[\d.]+" width="([\d.]+)"[^>]*fill="#ece8dd"', (HERE / "same.svg").read_text(encoding="utf-8"))]; law2 = lambda lim, N=20000: sum(1 / ((1 - g * g) * (math.sqrt(3) + g)) for g in (lim * (2 * (i + 0.5) / N - 1) for i in range(N))) * 2 * lim / N; between = go(gap2[1][0]) - go(gap2[0][0] + gap2[0][1])
tips = defaultdict(list); [tips[k].append(go(x)) for x, y, r, k in circles("same.svg")]; say(all(len(tips[k]) == 2 and abs(max(tips[k]) - per[k] / 4) < 0.004 and abs(min(tips[k]) + per[k] / 4) < 0.004 for k in range(1, 7)), "same.svg: each curve covers half a period, a quarter on each side of the reversal")
has("same.svg: the gap between the rests", "Shaded: rests, $|g|>0.9$. Between them the exact curve needs the time $1.97$", ok=len(gap2) == 2 and abs(between - law2(top)) < 0.01 and f"{law2(top):.2f}" == "1.97" and ">1.97<" in (HERE / "same.svg").read_text(encoding="utf-8") and all(abs((1 - SH[k]) * per[k] / 2 - law2(0.9)) < 0.03 for k in range(2, 7)))
edge = lambda f: [(float(y), float(y) + float(h_)) for y, h_ in re.findall(r'<rect x="[\d.]+" y="([\d.]+)" width="[\d.]+" height="([\d.]+)" fill="#ece8dd"', (HERE / f).read_text(encoding="utf-8"))]; bands = edge("same.svg"); inner = [b for a, b in bands if up(a) > 1][0], [a for a, b in bands if up(b) < -1][0]; tops = {k: [y for x, y, r, k_ in circles("same.svg") if k_ == k] for k in range(1, 7)}
say(abs(up(inner[0]) - top) < 0.01 and abs(up(inner[1]) + top) < 0.01 and [all(y < inner[0] or y > inner[1] for y in tops[k]) for k in range(1, 7)] == [False] + [True] * 5, "same.svg: the shade begins at |g| = 0.9, and only the curve of solution 1 ends outside it")
go, up = scales("growth.svg"); begin = {k: FIG.growing(k) for k in range(2, 7)}; fast = 2 * (math.sqrt(2 if mut == "growth" else 3) - 1); front = 1e-9 * math.exp(fast * FIG.ahead(1e-9)); dots7 = {k: y for x, y, r, k in circles("growth.svg") if r > 4}; order7 = [dots7[k] for k in range(2, 7)]
tens = [(float(y) - 4, v) for y, v in re.findall(r'y="([\d.]+)" font-size="11.5" fill="[^"]*" text-anchor="end">(1|10⁻⁶)<', (HERE / "growth.svg").read_text(encoding="utf-8"))]; tens = {v: y for y, v in tens}; say(abs((edge("growth.svg")[0][0] - tens["1"]) / (tens["10⁻⁶"] - tens["1"]) * 6 + math.log10(1 - top)) < 0.01, "growth.svg: the shade begins at 1 - |g| = 0.1")
say(all(abs(begin[k] / (front * math.exp(-fast * per[k] / 2)) - 1) < 0.03 for k in begin) and all(13 < begin[k] / begin[k + 1] < 15.5 for k in range(2, 6)) and max(abs((order7[i + 1] - order7[i]) / (order7[4] - order7[0]) * math.log(begin[2] / begin[6]) - math.log(begin[i + 2] / begin[i + 3])) for i in range(4)) < 0.02, "the growing part within a rest: sizes read from the solved rate agree with the half periods, 13 to 15.5 times smaller from one solution to the next, and the dots show them")
go, up = scales("residue.svg"); seen = [(go(x), up(y), k) for x, y, _, k in circles("residue.svg") if y > 50 or x < 150]; say(len(seen) > 20 and {k for *_, k in seen} == set(range(1, 7)) and all(abs(b * math.sqrt(a - (2 if mut == "residue" else 1)) - 1) < 0.035 for a, b, _ in seen), "residue.svg: every dot within 3.5 % of 1/sqrt(D - 1), all six solutions")
P = [r for r in rows("solver/newmath/center_pole.csv")]; clean = [r for r in P if float(r["reach"]) >= 14 and float(r["strength_error"]) < 0.01]; to = lambda r: math.sqrt((float(r["D"]) - 1) / (float(r["D"]) - 2)) if mut == "residue" else 1; off = sorted(abs(float(r["strength"]) * to(r) - 1) for r in clean); med = off[len(off) // 2]
has("the residue", "The fit begins at $K\\delta=4$ and ends at the noise, which begins at $K\\delta=14$ or later", "in $250$ of $296$ computed cases, from $D=3.000006$ to $11$", "The median difference from Eq.~\\eqref{eq:residue} is $0.005\\%$ and the largest $3\\%$", "The other $46$ cases", "It agrees within $1.3\\%$", ok=len(clean) == 250 and len(P) == 296 and f"{100 * med:.3f}" == "0.005" and f"{100 * off[-1]:.0f}" == "3" and f"{100 * max(abs(float(r['strength_fraction']) - 1) for r in clean):.1f}" == "1.3" and min(float(r["D"]) for r in clean) < 3.0000065 and max(float(r["D"]) for r in clean) == 11)
best = {}
for r in SIX:
    if r["solution"] == "6": best[r["D"]] = float(r["strength"])
has("solution 6's residue", "Solution 6 agrees within $0.13\\%$ at five dimensions from $4$ to $7$", ok=len(best) == 5 and max(abs(v - 1) for v in best.values()) < 0.00135)
D4 = {r["solution"]: float(r["delta"]) for r in P + SIX if float(r["D"]) == 4}
if mut == "delta": D4["6"] *= 1.01
falls = [D4[a] - D4[b] for a, b in zip("12345", "23456")]; has("the distance in four dimensions", "falls from $0.218$ in Choptuik's solution to $0.163$ in solution 6, by less from each solution to the next", ok=falls == sorted(falls, reverse=True) and f"{D4['1']:.3f}" == "0.218" and f"{D4['6']:.3f}" == "0.163" and all(D4[a] > D4[b] for a, b in zip("12345", "23456")))
both = defaultdict(lambda: ([], [])); [both[r["solution"], round(float(r["D"]), 4)][i].append(float(r["delta"]) * (1.0001 if mut == "program" and i else 1)) for i, q in enumerate((P, SIX)) for r in q]; miss = {k: max(abs(a / b - 1) for a in v[0] for b in v[1]) for k, v in both.items() if v[0] and v[1]}
has("two programs", "The distance $\\delta$ agrees between the two programs within $2.2\\times10^{-5}$ in four cases, and within $7\\times10^{-4}$ in a fifth, on a coarse grid", ok=len(miss) == 5 and max(v for k, v in miss.items() if k != ("5", 6.0)) < 2.25e-5 and f"{miss['5', 6.0]:.0e}" == "7e-04")
has("grids and a third program", "within $1.4\\times10^{-6}$ of each other", "$\\delta=0.2177424$ to $10^{-7}$", ok="within 1.4×10⁻⁶ of each other" in note("notes/REVERSAL_FORMULA.md") and "gives the same δ = 0.2177424 to 10⁻⁷" in note("notes/CENTER_POLE.md") and f"{D4['1']:.7f}"[:8] == "0.217742")
run = subprocess.run([sys.executable, "-B", str(NEW / "center_pole.py"), "planted"], capture_output=True, text=True); raw = [float(v) for v in re.findall(r"no cut in the fit ([\d.]+)\)", run.stdout)]
has("the cut left out", "by up to $1.4\\%$ on functions with a known residue", ok=run.returncode == 0 and len(raw) == 12 and min(raw) > 1 and f"{100 * (max(raw) - 1):.1f}" == "1.4")
FLIP = rows("solver/newmath/center_flip.csv"); push_ = [(float(r["at"]), abs(float(r["value"])) if mut == "phase" else float(r["value"])) for r in FLIP if r["table"] == "sharp"]; sharp = [abs(v) for _, v in push_]; sharp[0] *= 0.5 if mut == "push" else 1; fall = [math.log(a / b) / math.log(float(q["at"]) / float(p_["at"])) for a, b, p_, q in zip(sharp, sharp[1:], *(lambda v: (v, v[1:]))([r for r in FLIP if r["table"] == "sharp"]))]
PW = {k: per[k] / 2 / AR[k, 4.0] * (1.01 if mut == "power" else 1) for k in range(1, 7)}; order_ = {int(r["solution"]): float(r["value"]) for r in FLIP if (r["table"], r["name"], r["D"]) == ("cone", "order", "4.0")}; sep = [(float(r["value"]), float(next(q["value"] for q in FLIP if (q["table"], q["name"], q["D"], q["solution"]) == ("cone", "w", r["D"], r["solution"])))) for r in FLIP if (r["table"], r["name"]) == ("cone", "separation")]
SECOND = defaultdict(float)
for r in rows("solver/newmath/family_referee_solve.csv"):      # its solves on the finer grid from a start with the period moved, for solution 5 by way of the coarser grid
    if r["status"] in ("converged", "settled", "floor") and r["control"] == "" and r["shared_factors"] == "0" * (r["solution"] == "5") + r["shared_factors"] * (r["solution"] != "5") and (float(r["h_moved"]) != 0 or r["from_move"]) and (r["N"], r["Nc"]) == ("36", "40") and r["run"].split("_")[-1] in ("b0", "from32c32m-0.001", "from32c32m0.001"): SECOND[int(r["solution"])] = max(SECOND[int(r["solution"])], abs(float(r["miss"])) + (1e-9 if mut == "second" and r["solution"] == "5" else 0))
has("the second solver", "On its finer grid it returns to the periods of solutions 1 to 5 within $2\\times10^{-10}$, to that of solution 5 by way of the coarser grid", ok=sorted(SECOND) == [1, 2, 3, 4, 5] and max(SECOND.values()) < 2e-10)
SLICES = {int(r["solution"]) for r in rows("solver/newmath/polar_period/polar_period.csv") if abs(float(r["period"]) / per[int(r["solution"])] - 1) < 1e-10}      # the program in polar slices
PROG = {k: len({r["method"] for r in S if r["D"] == "4" and int(r["solution"]) == k and not (mut == "count" and k == 2 and r["method"] == "flow")}) + (k in SECOND) + (k in SLICES) for k in range(1, 7)}; MODES = " ".join(" ".join(r["finding"].split()) for r in rows("findings.csv") if r["id"] in ("F1408", "F1331"))
has("the six solutions", *(f"{k} & {per[k]:.9f} & {2 * k - 1} & {PROG[k]}\\\\" for k in PROG), "$p$ & " + " & ".join(f"{PW[k]:.2f}" for k in PROG) + "\\\\", "so the real part of $p$ grows in proportion to the period, to $8.50$ in solution 6", "in four dimensions from $1.6$ in Choptuik's solution to $8.5$ in the sixth",
    ok=f"{PW[1]:.2f} {PW[6]:.2f}" == "1.63 8.50" and all(abs(order_[k] - PW[k]) < 2e-3 for k in order_) and len(sep) == 11 and all(abs(a - b) < 2e-5 for a, b in sep) and "solutions 2 to 5 have 3, 5, 7 and 9 growing modes at D 4" in MODES)
PER = defaultdict(list); [PER[int(r["solution"]), float(r["D"])].append(float(r["Delta"])) for r in S if r["method"] in ("RT", "flow") and r["D"] != "inf"]; PAST = {(3, float(r["D"])): (float(r["Delta"]), float(r["tail_ratio"]), math.sqrt(float(r["uend"])), None) for r in rows("hp/data/points_log_s3.csv")}
PAST |= {(int(r["solution"]), float(r["D"])): (float(r["period"]), float(r["cone_ratio"]) * (10 if mut == "ratio" and r["solution"] == "6" else 1), float(r["edge"]), float(r["other_period"]) if r["other_period"] else None) for r in rows("paper/reversal/past_cone.csv")}
BOTH = {q: min(abs(v[0] - o) for o in PER[q] + [v[3]] * (v[3] is not None)) for q, v in PAST.items() if (PER[q] or v[3]) and v[1] < 1}      # only solves whose test at the cone passes
FEW, LOTS = ({int(r["solution"]): float(r["period"]) for r in rows("solver/newmath/flow_period_solves.csv") if r["D"] == "4" and r["k"] == k_ and "_" + r["start"].split("_")[-1] not in ("_hdn", "_hup", "_cfl25")} for k_ in ("50", "60"))
FEW[6] = next(float(r["period"]) for r in rows("solver/newmath/flow_period_walk6.csv") if r["D"] == "4" and r["grid"] == "20/24/18") - (1e-8 if mut == "powers" else 0)
has("more powers at the cone", "With $60$ powers instead of $50$, on a finer grid, the periods of all six solutions change by at most $2.2\\times10^{-8}$", ok=sorted(FEW) == sorted(LOTS) == [1, 2, 3, 4, 5, 6] and f"{max(abs(FEW[k] - LOTS[k]) for k in FEW):.1e}" == "2.2e-08")
has("a grid past the cone", "reaches $10$ to $14\\%$ past the cone", "within $10^{-11}$ for solution 3 at $D=4.7$, $5$ and $5.2$ and for solution 6 at $D=8$, and within $3\\times10^{-8}$ for solution 4 at $D=6.6$, $7$, $7.5$ and $8$ and for solution 5 at $D=7$ and $7.5$", ok=sorted(BOTH) == [(3, 4.7), (3, 5.0), (3, 5.2), (4, 6.6), (4, 7.0), (4, 7.5), (4, 8.0), (5, 7.0), (5, 7.5), (6, 8.0)] and max(v for (k, _), v in BOTH.items() if k in (3, 6)) < 1e-11 and max(v for (k, _), v in BOTH.items() if k in (4, 5)) < 3e-8 and {f"{100 * (PAST[q][2] - 1):.0f}" for q in BOTH} == {"10", "14"})
SER = [r for r in rows("solver/newmath/flow_period_solves.csv") if r["D"] == "4" and r["solution"] in "3456"]; long_ = {float(r["x1"]) * (2 if mut == "series" else 1) for r in SER}; deep = 1 - math.exp(-max(long_)); away = [(abs(float(r["start_period"]) / per[int(r["solution"])] - 1), abs(float(r["period"]) - per[int(r["solution"])]), r["solution"]) for r in SER if "_h" in r["start"]]; rest_ = [float(r["residual"]) for r in rows("solver/newmath/flow_period.csv") if r["D"] == "4" and r["solution"] in "3456"]
has("the series at the cone", "the series covers the last $d=0.18$ of the cone's radius in four dimensions. There $d^p$ falls from $6\\times10^{-4}$ in solution 3 to $5\\times10^{-7}$ in solution 6, and the pieces into which the half period is divided join within $4\\times10^{-14}$", "starts whose period is $0.05$ to $0.1\\%$ off return to the same one, within $10^{-9}$", ok=len(long_) == 1 and f"{deep:.2f} {deep ** PW[3]:.0e} {deep ** PW[6]:.0e}" == "0.18 6e-04 5e-07" and len(rest_) == 4 and f"{max(rest_):.0e}" == "4e-14" and [sum(a[2] == k for a in away) for k in "3456"] == [2] * 4 and 0.0005 < min(a[0] for a in away) and max(a[0] for a in away) < 0.00105 and max(a[1] for a in away) < 1e-9)
MORE = {(int(r["solution"]), float(r["D"])): (float(r["period"]) + (1e-8 if mut == "further" and r["solution"] == "1" else 0), float(r["area_off_percent"]) + (0.02 if mut == "wide" and r["D"] == "6" else 0)) for r in rows("paper/reversal/further_program.csv")}
OFF = {(r["solution"], r["run"]): {c: float(r[c] or "nan") * (0.01 if mut == "joint" and r["solution"] == "4" and r["run"] == "c+" else 1) for c in ("mu", "residual_largest", "shift", "converged")} for r in rows("solver/newmath/held.csv") if r["grid"] == "G1" and not r["variant"]}
has("our program with the period held", "With the period held $0.1\\%$ too long, the pieces of solutions 1 to 4 join more than $10^9$ times worse than with it free. For solutions 5 and 6 such solves did not converge",
    ok=all(OFF[k, "c+"][c] / OFF[k, "a"][c] > 1e9 for k in "1234" for c in ("mu", "residual_largest")) and all(abs(OFF[k, "a"]["shift"]) == 0 and OFF[k, "a"]["converged"] == 1 for k in "1234") and not [r for r in rows("solver/newmath/held.csv") if r["solution"] in "56" and abs(float(r["shift"])) > 1e-8] and "Solutions 5 and 6 are too stiff for the shifts above" in note("solver/newmath/held.py"))
HELD = defaultdict(list); [HELD[int(r["solution"]), r["off_percent"] == "free"].append((r["off_percent"], float(r["residual"]) * (10 if mut == "held" and r["solution"] == "3" and r["off_percent"] != "free" else 1))) for r in rows("paper/reversal/held_period.csv") if r["program"] == "further"]
has("the period held off", "With the period held $0.1\\%$ off, the residual of solution 2 becomes several hundred times larger. That of solution 3 stays the same", ok=all({o for o, _ in HELD[k, False]} <= {"+0.10", "-0.10"} and HELD[k, True] for k in (2, 3)) and 200 < min(v for _, v in HELD[2, False]) / HELD[2, True][0][1] < 1000 and len(HELD[3, False]) == 2 and all(0.7 < v / HELD[3, True][0][1] < 1.1 for _, v in HELD[3, False]))
has("a further program", "On grids that reach $10$ to $15\\%$ past the cone", "with our periods, within $5\\times10^{-9}$ and $10^{-5}$, and for solution 2 the areas of Table~\\ref{tab:area} at $D=4$, $5$, $6$ and $7$", ok=abs(MORE[1, 4.0][0] - per[1]) < 5e-9 and abs(MORE[2, 4.0][0] - per[2]) < 1e-5 and all(abs(MORE[q][1] - 100 * (AR[q] / exact(q[1]) - 1)) < 0.002 for q in MORE) and len(MORE) == 6 and sorted(r["grid_edge"] for r in rows("paper/reversal/further_program.csv") if r["grid_edge"]) == ["1.100", "1.150"])
has("the light cone", "longer by $0.02$ than that of solution 3", "like the power $p-1=3.3$ of its width. In two steps, each narrower by the factor $e^W$, we find $3.7$ and $3.4$. The change alternates in sign", ok=[v > 0 for _, v in push_] == [True, False, True] and all(abs(math.log(b[0] / a[0]) - AR[3, 4.0]) < 2e-4 for a, b in zip(push_, push_[1:])) and [f"{v:.1f}" for v in fall] == ["3.7", "3.4"] and f"{PW[3] - 1:.1f}" == "3.3" and "half period 0.02 above solution 3's a field repeats" in note("notes/CENTER_FLIP.md"))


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
has("the two parts within a rest", "In four dimensions they are $5.46$ and $1.46$ for very small differences. Where we can read them, between $0.003$ and $0.05$, solutions 5 and 6 agree with the exact reversal, and solutions 3 and 4 come within $7\\%$", "Where both parts are smallest, a small wave is seen besides them", ok=f"{2 * (root + 1):.2f} {2 * (root - 1):.2f}" == "5.46 1.46" and [f"{v:.2f}" for v in alone_] == ["5.39", "1.48"] and all(f"{two[i][0]:.2f} {two[i][1]:.2f}" == "5.39 1.48" for i in (2, 3)) and all(abs(two[i][j] / alone_[j] - 1) < 0.07 for i in (0, 1) for j in (0, 1)) and all(abs(q[0] - 1) > 0.2 and max(abs(v - 1) for v in q[1:]) < 0.08 for _, _, q in two[1:]))


def grown(k):
    """the growing part of a rest in solution k at D = 4, carried back to the last reversal along Eq. (5): read where 1 - |g| is between 0.05 and 0.3 in the second half of the rest"""
    Q = sorted((float(r["s"]), math.sqrt(2) * float(r["rate"]), float(r["half_period"])) for r in rows("solver/newmath/cone_waves.csv") if r["D"] == "4" and r["solution"] == str(k)); h = Q[0][2]; full = sorted({round(a + h * i, 7): b * (-1) ** i for i in range(-3, 4) for a, b, _ in Q}.items())
    z0 = min((a - b * (c - a) / (d - b) for (a, b), (c, d) in zip(full, full[1:]) if b < 0 <= d), key=abs); G_ = 2 * (root - 1); front = math.exp(G_ * (math.log(2) / 2 / (root + 1) + math.log(1 - 1 / root) / (root ** 2 - 1)))
    return sorted(front * math.exp(G_ * (lasts(-b, root) - (a - z0))) for a, b in full if h / 2 < a - z0 < h and 0.05 < 1 - b < 0.3)[::-1]


over_one = max(math.sqrt(2) * abs(float(r["rate"])) for r in rows("solver/newmath/cone_waves.csv") if r["D"] == "4" and r["solution"] == "6") - 1
part = [v[len(v) // 2] for v in (grown(k) for k in range(2, 7))]
back = math.log(15) / (2 * (root - 1)) / (1.1 if mut == "onefact" else 1); has("one fact in three numbers", "A part that is 15 times smaller needs the time $1.85$ more to grow back", "the steps of about $3.7$ in the period and of about $1.4$ in $p$, and the factor of about 15 in the growing part, are one and the same fact", "each solution adds nearly the same $3.7$ to the period", ok=f"{back:.2f}" == "1.85" and all(abs(g_ / 2 - back) < 0.04 and f"{g_:.1f}" in ("3.6", "3.7") for g_ in gap) and all(abs(PW[k + 1] - PW[k] - 1.4) < 0.055 for k in range(2, 6)))
late = [math.log(1 / (v[len(v) // 2] * (1.1 if mut == "wait" and k == 4 else 1))) / (2 * (math.sqrt(3) - 1)) - (OUT[k][0] - OUT[k][1]) / 2 for k, v in ((k, grown(k)) for k in range(2, 7))]
has("the law of the waiting time", "waits in the same way. Started almost exactly between its two levels", ok=max(late) - min(late) < 0.01)
has("the size of the growing part", "There it is about $2\\times10^{-3}$ in solution 2, and about 15 times smaller in each further solution, down to $5\\times10^{-8}$ in solution 6", "in solution 6 $|g|$ exceeds $1$ there, by $1.4\\times10^{-6}$",
    ok=f"{part[0]:.1e} {part[-1]:.0e}" == "2.2e-03 5e-08" and {round(a / b) for a, b in zip(part, part[1:])} == {14, 15} and f"{over_one:.1e}" == "1.4e-06")


def kol(d, c, th):
    """Eq. (3) over Kol's Eq. (3.10) at one point, t = chi and rho = exp(theta/s): the ratios of the parts of the metric, and the difference of the fields"""
    n, s = d - 2, math.sqrt(d - 1); k = math.sqrt(d - 2) if mut == "kol" else s; rho, r2 = math.exp(th / k), (math.cosh(c) * math.exp(s * th)) ** (2 / n); f = (rho ** 2 * math.cosh(c) ** 2 / (d - 1)) ** (1 / n)
    return f * (rho / k) ** 2 * (n - 1) / r2, f * rho ** 2 / (d - 1) * (n - 1) / r2, f * rho ** 2 / (d - 1) * (d - 3) / r2, math.sqrt(2 * (d - 1) / n) * (math.log(rho * math.cosh(c)) - 0.5 * math.log(d - 1)) - math.sqrt(2) * (th + s * math.log(math.cosh(c))) / math.sqrt(n)


same = [[kol(d, c, th) for c, th in ((-1.3, 0.4), (0.2, -0.9), (1.7, 1.1))] for d in (4, 5, 7)]
has("Kol's solution", "compared with Eq.~(3.10) of Ref.~\\cite{Kol2006} at $D=4$, $5$ and $7$: up to a constant factor they are the same", ok=all(max(max(q[:3]) for q in v) / min(min(q[:3]) for q in v) - 1 < 1e-12 and max(q[3] for q in v) - min(q[3] for q in v) < 1e-12 for v in same))


def arrival(k):
    """solution k at D = 4: the time in tau, read where the light ray from there crosses the cone, from the radius of the core on the exact path to the reversal at the center"""
    H_ = defaultdict(list); [H_[r["function"]].append((int(r["n"]), float(r["cos_part"]), float(r["sin_part"]))) for r in rows("solver/newmath/solution_harmonics.csv") if r["solution"] == str(k)]; om = 2 * math.pi / per[k]
    f = lambda name, s, d=0: sum((a * math.cos(n * om * s) + b * math.sin(n * om * s)) if d == 0 else n * om * (b * math.cos(n * om * s) - a * math.sin(n * om * s)) for n, a, b in H_[name]); tau = lambda s: s - math.log(f("radius", s))
    def turns(name, lo, hi, m=3000):
        x = [lo + (hi - lo) * i / m for i in range(m + 1)]; y = [f(name, v, 1) for v in x]; return [a - u * (b - a) / (v - u) for a, b, u, v in zip(x, x[1:], y, y[1:]) if u * v < 0]
    s = turns("center", 0, per[k])[0]; z = max(v for v in turns("cone", -per[k], per[k]) if v < s and (f("cone", v) > 0) == (f("center", s) > 0)); core = math.log([float(r["radius_over_cone"]) for r in rows("solver/newmath/largest_gravity.csv") if r["solution"] == str(k) and r["D"] == "4"][-1]); lo, hi = 0.0, 40.0
    for _ in range(60): lo, hi = ((lo + hi) / 2, hi) if flip_shell.curve((lo + hi) / 2) > core else (lo, (lo + hi) / 2)
    return tau(s) - tau(z) + gap47 - lo + (1 if mut == "arrive" and k == 4 else 0)


gap47 = (lambda s, N=20000: sum(1 / ((1 - g * g) * (s + g)) for g in (-(i + 0.5) / N / s for i in range(N))) / N / s)(math.sqrt(3)); way_ = [arrival(k) for k in range(2, 7)]
has("the reversal reaches the center", "solutions 3 to 6 take the same time for the way from the core, and solution 2 nearly so", ok=f"{gap47:.2f}" == "0.47" and max(way_[1:]) - min(way_[1:]) < 0.011 and abs(way_[0] / (sum(way_[1:]) / 4) - 1) < 0.03)
left = re.sub(r"\\(cite|ref|eqref|label|file|includegraphics|begin|end|input)(\[[^]]*\])?\{[^}]*\}", " ", left); num = [x for x in re.findall(r"(?<![A-Za-z_\\{])\d[\d.,]*\d|\d\.\d+", left)]; say(not num, f"every number of two digits or more is covered {num or ''}")
cites = {k.strip() for c in re.findall(r"\\cite\{([^}]*)\}", body) for k in c.split(",")}; items = re.findall(r"\\bibitem\{([^}]*)\}", bib) + (["Unused2026"] if mut == "cite" else []); say(cites == set(items) and len(items) == len(set(items)), f"every reference is cited and defined {sorted(cites ^ set(items)) or ''}")
print("PASS" if not bad else f"FAIL: {bad}"); sys.exit(bool(bad))
