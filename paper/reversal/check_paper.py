#!/usr/bin/env python3
"""check_paper.py [--mutate=NAME]: the numbers printed in main.tex against the files of the repository, exit 1 on a miss.
Every decimal number, and every whole one of two or more digits, must be covered by a check here.  What it does not see: words.
Mutations, each must fail: digit, extra, cite, period (solution 6), rest (the bound of a rest, 0.8 for 0.9), area (the exact area with D in place of D - 1), miss (solution 6's area), residue (1/sqrt(D - 2)), delta (solution 6's distance), peaks (the spread),
limit (the elliptic value), program (the two programs' distances), plane (the continuation to complex time), sign (the field of Fig. 1 upside down), length (the extra direction of Fig. 3 half as curved)"""
import csv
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
wide = [tuple(map(float, q)) for q in re.findall(r'<rect x="([\d.]+)" y="18" width="([\d.]+)"[^>]*fill="#ece8dd"', (HERE / "rest.svg").read_text(encoding="utf-8"))]; say(len(wide) == 4 and abs((wide[1][1] + wide[2][1]) / (wide[3][0] - wide[1][0]) - 0.74) < 0.006 and "solution 4 for $74\\%$" in tex, "Fig. 1: the shaded part of a period is the share of rest in the text")
glass = shape("exact.svg", "polygon")[1]; turn = next(p for p in shape("exact.svg", "polyline") if 360 < p[0][0] < 440 and len(p) > 50); right = glass[:len(glass) // 2]; mid = (max(x for x, _ in glass) + min(x for x, _ in glass)) / 2
length = [(x - mid) ** (0.5 if mut == "length" else 1) for x, _ in right]; drawn = [at(sorted((b, a) for a, b in turn), y) for _, y in right[1:-1]]; top, px = max(a for a, _ in turn), 64 / 2.4      # field sqrt 2 phi = -(s/n) ln(length), zero at the shortest
say(max(abs((top - a) / px - math.sqrt(3) / 2 * math.log(v / min(length))) for a, v in zip(drawn, length[1:-1])) < 0.03, "Fig. 3: the field is minus the logarithm of the extra direction's length, times sqrt(D - 1)/(D - 2)")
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
has("the rests", "We say that they rest while $|g|>0.9$", "(shaded: $|g|>0.9$)", "Solution 2 rests for $49\\%$ of the time, solution 4 for $74\\%$ and solution 6 for $82\\%$", "from $D=3.0017$, the lowest dimension in which we computed it, to $D=7$",
    ok=SH[1] == 0 and [f"{100 * SH[k]:.0f}" for k in (2, 4, 6)] == ["49", "74", "82"] and f"{three[0][0]:.4f}" == "3.0017" and min(v for D, v in three if D <= 7) > 0.5 and max(v for D, v in three if D > 7.5) < 0.5)
exact = lambda D: 2 * math.atanh(1 / math.sqrt(D - (0 if mut == "area" else 1))); AR = {}
for r in rows("solver/newmath/reversal.csv"):
    if r["kind"] == "rt" and r["w"] and r["solution"] != "1": AR[int(r["solution"]), round(float(r["D"]), 4)] = float(r["w"])
SIX = rows("solver/newmath/center_pole_sixth.csv"); AR |= {(int(r["solution"]), round(float(r["D"]), 4)): float(r["area"]) * (1.0001 if mut == "miss" and r["solution"] == "6" else 1) for r in SIX}
m = [abs(AR[k, 4.0] - exact(4)) for k in range(2, 7)]; ratio = [a / b for a, b in zip(m, m[1:])]
has("the area in four dimensions", "Here $w=1.31696$", "misses it by $1.2\\times10^{-2}$, solution 3 by $1.5\\times10^{-3}$", "to $7\\times10^{-6}$ for solution 6", "the second solution misses it by about $1\\%$, the sixth by less than a thousandth of a percent", "five to nine times closer",
    ok=f"{exact(4):.5f}" == "1.31696" and [f"{v:.1e}" for v in (m[0], m[1])] == ["1.2e-02", "1.5e-03"] and f"{m[4]:.0e}" == "7e-06" and 5 <= min(ratio) + 0.05 and max(ratio) < 9 and round(100 * m[0] / exact(4)) == 1 and m[4] / exact(4) < 1e-5)
band = lambda k, a, b: max(abs(v - exact(D)) for (q, D), v in AR.items() if q == k and a <= D <= b)
has("the area at other dimensions", "within $2.6\\times10^{-3}$ from $D=3.2$ to $5.4$", "within $1.5\\times10^{-3}$ from $3.35$ to $5.5$", "misses it by $9\\times10^{-3}$", ok=band(3, 3.2, 5.4) < 2.65e-3 and band(4, 3.35, 5.5) < 1.55e-3 and f"{abs(AR[6, 7.0] - exact(7)):.0e}" == "9e-03")
P = [r for r in rows("solver/newmath/center_pole.csv")]; clean = [r for r in P if float(r["reach"]) >= 14 and float(r["strength_error"]) < 0.01]; to = lambda r: math.sqrt((float(r["D"]) - 1) / (float(r["D"]) - 2)) if mut == "residue" else 1; off = sorted(abs(float(r["strength"]) * to(r) - 1) for r in clean); med = off[len(off) // 2]
has("the residue", "at 250 states of solutions 1 to 5 between $D=3.000006$ and $11$", "the median difference from Eq.~\\eqref{eq:residue} is $5\\times10^{-5}$", "agrees within $1.3\\%$", ok=len(clean) == 250 and 4.5e-5 < med < 5.5e-5 and f"{100 * max(abs(float(r['strength_fraction']) - 1) for r in clean):.1f}" == "1.3" and min(float(r["D"]) for r in clean) < 3.0000065 and max(float(r["D"]) for r in clean) == 11)
best = {}
for r in SIX:
    if r["solution"] == "6": best[r["D"]] = float(r["strength"])
has("solution 6's residue", "within $0.13\\%$ at five dimensions from $4$ to $7$ on its finest grid", ok=len(best) == 5 and max(abs(v - 1) for v in best.values()) < 0.00135)
D4 = {r["solution"]: float(r["delta"]) for r in P + SIX if float(r["D"]) == 4}
if mut == "delta": D4["6"] *= 1.01
has("the distance in four dimensions", "$0.218$ in Choptuik's solution and falls to $0.163$ in solution 6", ok=f"{D4['1']:.3f}" == "0.218" and f"{D4['6']:.3f}" == "0.163" and all(D4[a] > D4[b] for a, b in zip("12345", "23456")))
K = defaultdict(dict); [K[round(float(r["D"]), 3)].update({r["solution"]: float(r["K_s"])}) for r in P + SIX if r["solution"] != "1" and float(r["delta_error"]) < 1e-4]; spread = max(max(v.values()) / min(v.values()) - 1 for v in K.values()) * (2 if mut == "peaks" else 1)
has("the two largest rates", "Solutions 2 to 6 lie within $0.7\\%$ of each other", ok=spread < 0.007 and all(float(r["rate_after"]) > float(r["rate_before"]) for r in P + SIX) and "differs by +0.11 to +0.61 %" in note("notes/CENTER_POLE.md"))


def ellipK(k):
    a, b = 1.0, math.sqrt(1 - k * k)
    for _ in range(40): a, b = (a + b) / 2, math.sqrt(a * b)
    return math.pi / 2 / a


lim = 0.972852 * ellipK(math.sqrt(1 - 0.972852 ** 2)) * (1.001 if mut == "limit" else 1); I = {r["solution"]: float(r["K_s"]) for r in rows("solver/newmath/center_pole_infinity.csv")}
has("the limit of high solutions", "a formal argument gives $1.5493$", "$a\\,\\mathbf K(\\sqrt{1-a^2})=1.5493$", "the modulus $a=0.97285$", "from $1.363$ for Choptuik's to $1.537$ for solution 125", ok=f"{lim:.4f}" == "1.5493" and f"{I['1']:.3f}" == "1.363" and f"{I['125']:.3f}" == "1.537" and "a = 0.972852" in note("notes/CENTER_POLE.md"))
both = defaultdict(lambda: ([], [])); [both[r["solution"], round(float(r["D"]), 4)][i].append(float(r["delta"]) * (1.0001 if mut == "program" and i else 1)) for i, q in enumerate((P, SIX)) for r in q]; miss = {k: max(abs(a / b - 1) for a in v[0] for b in v[1]) for k, v in both.items() if v[0] and v[1]}
has("two programs", "At four states that both programs have, the distance $\\delta$ agrees within $2.2\\times10^{-5}$ of its value", "solution 5 at $D=6$, the first program has only a coarse grid, and they differ by $7\\times10^{-4}$", ok=len(miss) == 5 and max(v for k, v in miss.items() if k != ("5", 6.0)) < 2.25e-5 and f"{miss['5', 6.0]:.0e}" == "7e-04")
has("grids and a third program", "within $1.4\\times10^{-6}$ of each other", "$\\delta=0.2177424$ to $10^{-7}$", ok="within 1.4×10⁻⁶ of each other" in note("notes/REVERSAL_FORMULA.md") and "gives the same δ = 0.2177424 to 10⁻⁷" in note("notes/CENTER_POLE.md") and f"{D4['1']:.7f}"[:8] == "0.217742")
has("the cut left out", "up to $2\\%$ too large", ok="up to 2 % too high" in note("notes/CENTER_POLE.md"))
left = re.sub(r"\\(cite|ref|eqref|label|file|includegraphics|begin|end|input)(\[[^]]*\])?\{[^}]*\}", " ", left); num = [x for x in re.findall(r"(?<![A-Za-z_\\{])\d[\d.,]*\d|\d\.\d+", left)]; say(not num, f"every number of two digits or more is covered {num or ''}")
cites = {k.strip() for c in re.findall(r"\\cite\{([^}]*)\}", body) for k in c.split(",")}; items = re.findall(r"\\bibitem\{([^}]*)\}", bib) + (["Unused2026"] if mut == "cite" else []); say(cites == set(items) and len(items) == len(set(items)), f"every reference is cited and defined {sorted(cites ^ set(items)) or ''}")
print("PASS" if not bad else f"FAIL: {bad}"); sys.exit(bool(bad))
