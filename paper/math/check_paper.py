#!/usr/bin/env python3
"""check_paper.py [--mutate=NAME]: the numbers printed in main.tex against the files of the repository. Every number of three or more digits must be covered by a check or stand in FREE with its reason.
Exit 1 on a miss. Mutations, each must fail: box, slope (the lower bound of a_1), limit, single, modes, second, trunc, odd, boxes, cone, fifth (the last range ends elsewhere), reach (the light cone's bound stops at D = 200), lines (one column of a line), pieces (a line one piece short), nine (one count of the reviews missing), rate, stored, join, smooth (Theorem E from a higher D), energy (a larger slope of c), range (a second place that says 2002), sbox (the second solution's range ends elsewhere), scone (its light cone), digit (a digit of the text), extra (an uncovered number in the text).
Not checked here: the certificates themselves (Table IV names their programs) and the bibliography."""
import csv
import json
import re
import sys
from decimal import Decimal, getcontext
from fractions import Fraction as Fr
from pathlib import Path

getcontext().prec = 40
HERE = Path(__file__).resolve().parent; ROOT = HERE.parents[1]; DATA = ROOT / "solver/inner_conv/data"
sys.path.insert(0, str(ROOT / "hp"))
from dd_parts import D_exact
mut = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), "")
src = (HERE / "main.tex").read_text(encoding="utf-8"); src = src.replace("\\Dlow", re.search(r"\\newcommand\{\\Dlow\}\{(\d+)\}", src)[1]); src = src.replace("\\Dsec", re.search(r"\\newcommand\{\\Dsec\}\{(\d+)\}", src)[1])
tex = " ".join(src.split("\\begin{document}")[1].split("\\begin{thebibliography}")[0].split())
if mut == "digit": tex = tex.replace("0.9589", "0.9598")
if mut == "extra": tex += " and $0.12345$"
if mut == "range": tex = tex.replace("$D\\ge772$", "$D\\ge2002$", 1)
left, bad = tex, 0
note = lambda f: (ROOT / "proof" / f).read_text(encoding="utf-8"); rows = lambda f: list(csv.DictReader(open(f, newline="")))


def say(ok, text):
    global bad
    bad += not ok; print(("ok    " if ok else "FAIL  ") + text)


def sci(x, k, up=True):
    """x as k significant digits times a power of ten in TeX, rounded up"""
    x = Decimal(str(x)); p = x.adjusted(); q = (x.scaleb(-p)).quantize(Decimal(1).scaleb(1 - k), rounding="ROUND_CEILING" if up else "ROUND_HALF_EVEN"); return f"{q}\\times10^" + (str(p) if 0 <= p < 10 else f"{{{p}}}")


def has(label, *texts, ok=True):
    """every text stands in the paper; it is then covered"""
    global left
    miss = [t for t in texts if t not in tex]; say(ok and not miss, label + (f"  not in the text: {miss}" if miss else ""))
    for t in texts: left = left.replace(t, " @ ")


say(tex.count("D\\ge2002") == 1, "D >= 2002 is the range of the rate alone: the mode count holds from 772 up")
pi2 = Decimal("6.283185307179586476925286766559005768"); D8 = Decimal("1.643893745125357514")
# Table I and the constants C
box = [json.load(open(DATA / f"nk_box{i}.json")) for i in (1, 2, 3, 4, 5)]
if mut == "box": box[2]["Z"] = "0.8825"
if mut == "fifth": box[4]["box"][1] = "1/174"
lab = ["$2002$ to $\\infty$", "$771.2$ to $2002$", "$299.6$ to $771.2$", "$200$ to $299.6$", "$175$ to $200$"]; low = ["2002", "10026/13", "6292/21", "200", "175"]
say([float(f"{float(Fr(v)):.1f}") for v in low] == [2002, 771.2, 299.6, 200, 175], "lower ends of the ranges")
for b, l, d in zip(box, lab, low):
    v, r = min((x["Delta"][d].split(" +/- ") for x in box if d in x["Delta"]), key=lambda t: float(t[1])); w = v.rstrip("0"); one = Decimal(1).scaleb(Decimal(w).as_tuple().exponent)
    has(f"range {l}: closes, kappa {b['Z']}, radius {b['radius']}, Delta {w} +- {r}", f"{l} & ${b['Z']}$ & ${sci(b['radius'], 3)}$ & ${w}(1)$", ok=b["closes"] and Decimal(r) <= one)
has("the constants C", *(f"${sci(b['C'], 3)}$" for b in box)); has("nodes 25 to 61", "at 25 to 61 values of $e$", ok=min(b["nodes"] for b in box) == 25 and max(b["nodes"] for b in box) == 61)
has("norm radius rho", "\\tfrac{41}{1024}", ok=all(b["rho"] == "41/1024" for b in box)); has("rho in decimals", "0.04003\\ldots", ok=str(Decimal(41) / 1024).startswith("0.04003"))
ends = [Fr(v) for b in box for v in b["box"]]; has("ends of e", "\\Bigl[0,\\tfrac1{2000}\\Bigr],\\ \\Bigl[\\tfrac1{2000},\\tfrac{13}{10000}\\Bigr],\\ \\Bigl[\\tfrac{13}{10000},\\tfrac{21}{6250}\\Bigr],\\\\ \\Bigl[\\tfrac{21}{6250},\\tfrac1{198}\\Bigr],\\ \\Bigl[\\tfrac1{198},\\tfrac1{173}\\Bigr]",
                                                     ok=ends == [0, Fr(1, 2000), Fr(1, 2000), Fr(13, 10000), Fr(13, 10000), Fr(21, 6250), Fr(21, 6250), Fr(1, 198), Fr(1, 198), Fr(1, 173)])
wide = max(float(b["radius"]) * 2 * 3.1415927 / 3.7 ** 2 for b in box); has(f"figure caption: Delta to at most {wide:.1e}", "at most $5\\times10^{-11}$", ok=wide < 5e-11)
j = [float(r["center_distance"]) for r in rows(DATA / "nk_box_joins.csv")]; has(f"joins {j}", "$6.3\\times10^{-19}$, $1.4\\times10^{-17}$, $1.5\\times10^{-17}$ and $4.2\\times10^{-25}$ apart", ok=len(j) == 4 and all(x <= y for x, y in zip(j, (6.3e-19, 1.4e-17, 1.5e-17, 4.2e-25))))
# the limit
c = next(r for r in rows(DATA / "nk_certificates.csv") if r["D"] == "inf" and r["r"] == "1.37e-18"); c["Delta"] = c["Delta"].replace("514", "515") if mut == "limit" else c["Delta"]
has(f"limit {c['Delta']} +- {c['half_width']}", f"{c['Delta']}\\pm{sci(c['half_width'], 2)}", f"$\\infty$ & ${c['Delta']}$ & ${sci(c['half_width'], 2)}$", "\\delta=1.4\\times10^{-18}", "$1.4\\times10^{-18}$", f"\\kappa={c['Z']}$ and")
a = note("A_all.md"); row = "| 41/1024 | 60, 31 | 170, 85 | 3.29×10⁻¹⁹ | 0.5185 | 1.86×10⁷ | 1.4×10⁻¹⁸ |"
has("limit run (A_all.md 5)", "powers to $170$ and harmonics to $85$", "R=3.29\\times10^{-19}", "C=1.86\\times10^7", ok=row in a)
jn = {r["quantity"]: float(r["value"]) for r in rows(HERE / "limit_join.csv")}; cone = rows(DATA / "cone_range.csv")
J = rows(ROOT / "solver/newmath/paper_review_math_joins.csv"); J[-2]["distance"] = "1.1e-15" if mut == "join" else J[-2]["distance"]; e0 = next(r for r in J if (r["where"], r["a"], r["b"]) == ("e = 0", "1", "inf"))
has("limit join: " + str(e0), "is $1.05\\times10^{-15}$ from", "radius $6.14\\times10^{-13}$", ok=float(e0["distance"]) <= 1.05e-15 and float(e0["radius_a"]) == 6.14e-13 and float(e0["radius_b"]) == 1.4e-18)
lt = [r for r in J if r["where"].endswith("for every e")]; far = max(float(r["distance"]) for r in lt)
has(f"later runs: radii {[r['radius_b'] for r in lt]}, centers within {far}", "$8.35\\times10^{-15}$, $1.33\\times10^{-14}$ and $2.74\\times10^{-13}$", "at most $7.0\\times10^{-17}$", ok=len(lt) == 3 and all(float(r["radius_b"]) <= b for r, b in zip(lt, (8.35e-15, 1.33e-14, 2.74e-13))) and far <= 7e-17 and all(r["one_solution"] == "1" for r in J))
has("first coefficient of the third mode", "modulus $38.2$", ok=abs(jn["mode2_first_coefficient"] - 38.2) < 0.05)
# Table II
pt = {r["D"]: r for r in rows(DATA / "nk_box_second_point.csv")}
for D, t, h in (("300", "300", "1.9\\times10^{-13}"), ("1000", "1000", "5.1\\times10^{-14}"), ("10000", "10^4", "3.9\\times10^{-14}"), ("100000", "10^5", "3.8\\times10^{-14}")):
    r = pt[D]; v = Decimal(r["Delta"]) + (Decimal("1e-13") if mut == "single" else 0); s = str(v.quantize(Decimal("1e-16"))); err = Decimal(r["Delta_rad"]) + abs(Decimal(s) - v)
    has(f"D = {D}: {s}, true radius with rounding {err:.2e}", f"${t}$ & ${s}$ & ${h}$", ok=err <= Decimal(h.replace("\\times10^{", "e").rstrip("}")) and r["Delta_balls_overlap"] == "yes")
far = max(abs(Decimal(r["stored_minus_Delta"])) for r in pt.values()); has(f"direct solves within {far:.2e}", "$1.3\\times10^{-22}$", ok=far <= Decimal("1.3e-22"))
st = [r for r in rows(ROOT / "hp/data/delta_all.csv") if 175 <= D_exact(r) <= Fr(6292, 21)]; st = st[1:] if mut == "stored" else st
st, fit = [r for r in st if r["kind"] == "direct"], [r for r in st if r["kind"] == "ladder_fit"]
has(f"{len(st)} stored solutions of the separate solver, {len(fit)} values of its fit", f"{len(st)} stored solutions for $175\\le D\\le267$", f"{len(fit)} values of a fit up to $D=290$", ok=max(map(D_exact, st)) == 267 and max(map(D_exact, fit)) == 290)
# the rate, from the polynomial of the first range: Delta' = -2 pi w'/w^2 at e = 0 .. 1/2000
w = [Decimal(v) for v in box[0]["w"]]; T = [[Decimal(1)], [Decimal(0), Decimal(1)]]
while len(T) < len(w): T.append([(2 * (T[-1][i - 1] if 0 < i <= len(T[-1]) else 0)) - (T[-2][i] if i < len(T[-2]) else 0) for i in range(len(T[-1]) + 1)])
pw = [sum((w[k] * T[k][i] for k in range(len(w)) if i < len(T[k])), Decimal(0)) for i in range(len(w))]; val = lambda q, s: sum((x * s ** i if i else x for i, x in enumerate(q)), Decimal(0)); dq = [i * x for i, x in enumerate(pw)][1:]
sl = max(abs(-pi2 * val(dq, s) * 4000 / val(pw, s) ** 2) for s in (Decimal(i) / 50 - 1 for i in range(101))); sl += Decimal("0.01") if mut == "rate" else 0
om = [val(pw, Decimal(v)) for v in (-1, 1)]; rad = Decimal(box[0]["radius"]); fl = sum(pi2 * rad / (o * (o - rad)) for o in om); has(f"rate: slope {sl:.5f}, sum of the two errors {fl:.4e}", "\\frac{10.3753}{D-2}+5.32\\times10^{-13}", "is at most $10.3753$", ok=sl <= Decimal("10.3753") and sl > Decimal("10.374") and Decimal("5.2e-13") < fl <= Decimal("5.32e-13"))
# the second solution
has("abstract: the limit, rounded, and its 18 decimals", "$\\Delta=1.64389$, which we enclose to 18 decimals", ok=f"{D8:.5f}" == "1.64389" and -D8.as_tuple().exponent == 18 and "8.7\\times10^{-19}" in tex)
s2 = note("A_all_second.md"); has("second solution (A_all_second.md 12)", "1.496022781007737\\pm5.3\\times10^{-16}", "R=3.58\\times10^{-17}", "\\kappa=0.6519", "C=1.20\\times10^{13}", "\\delta=2.06\\times10^{-16}",
    ok=all(t in s2 for t in ("[1.496022781007737 ± 5.22×10⁻¹⁶]", "| 3.58×10⁻¹⁷ |", "| 1.20×10¹³ |", "| 2.06×10⁻¹⁶ |", "0.6519", "| 1/36, 90, 41, 161 |")))
tb = json.load(open(DATA / "nk_box_solution2.json")); sb = " ".join(note("A_all_second_box.md").split()); tb["D"][0] = "2002" if mut == "sbox" else tb["D"][0]
has("second solution on [0, 1/10000] (nk_box_solution2.json, A_all_second_box.md 5)", "$D\\ge10002$, and for $D=\\infty$", "exists in every dimension $D\\ge10002$", "for every real $D\\ge10002$. Its", "In every dimension $D\\ge10002$ there are", "real $D\\ge10002$ &", "For $D\\ge10002$ it is",
    "$3.3\\times10^{-15}$", "\\Delta(10002)&=1.49771214554642\\pm6.0\\times10^{-15}", "R=1.46\\times10^{-16}", "\\kappa=0.9093", "C=1.41\\times10^{13}", "\\delta=3.23\\times10^{-15}", "$27$ nodes and $N_0=300$", "$1.7\\times10^{-25}$",
    ok=tb["closes"] and tb["D"] == ["10002", "infinity"] and (tb["R"], tb["Z"], tb["radius"], tb["nodes"], tb["freeze"], tb["rho"]) == ("1.46e-16", "0.9093", "3.23e-15", 27, 300, "1/36") and tb["Delta"]["10002"] == "1.49771214554642 +/- 5.96e-15"
    and "| C | 2.10e12 | 1.41e13 |" in sb and "1.7e-25 from the center of the certificate" in sb)
c2 = rows(DATA / "cone_range_solution2.csv"); d2 = rows(DATA / "review_cone_range_solution2.csv"); m2 = max(float(r[k]) for v, k in ((c2, "m_upper"), (d2, "m")) for r in v) + (mut == "scone")
em2 = max(float(r[k]) for v, k in ((c2, "e_m2_upper"), (d2, "e_m2")) for r in v); y2 = min(float(r["Y01_lower"]) for r in c2 + d2)
has(f"second solution's cone: c <= {m2}, e c^2 <= {em2}, |Y01| >= {y2}", "1\\le x_h\\le1.7022", "|Y_{0,1}|\\ge3.668$. \\end", "m\\le1.7022", "em^2\\le2.9\\times10^{-4}", "|Y_{0,1}|\\ge3.668$. This", "in 8 intervals that cover all $e$", "between $1.496$ and $1.498$",
    ok=m2 <= 1.7022 and em2 <= 2.9e-4 and y2 >= 3.668 and [int(r["intervals"]) for r in c2 if r["end"] == "all"] == [8] and max(Fr(r["e_hi"]) for r in c2) == Fr(1, 10000) and min(Fr(r["e_lo"]) for r in c2) == 0 and all(r["ok"] == "1" for r in c2 + d2) and [r["i"] for r in d2] == list("01234567") and {r["sub"] for r in d2} == {"8"})
dw = pi2 / Decimal("1.496022781007737") - pi2 / D8; has("periods of the corollary", "near $1.644$", ok=f"{D8:.3f}" == "1.644"); has(f"distance in omega {dw:.4f}", "$0.378$", ok=0 <= dw - Decimal("0.3775") < Decimal("0.001"))
g2 = {(round(float(r["re_lambda"]), 3), round(abs(float(r["im_lambda"])), 3)) for r in rows(DATA / "ball_final_review.csv")}; cn = " ".join(note("A_all_modes_cut.md").split()); cn = cn.replace("three growing modes", "four growing modes") if mut == "second" else cn
has("growing modes of the second solution (A_all_modes_cut.md, ball_final_review.csv)", "exactly three growing modes", "$\\lambda=2.207\\pm1.187\\,\\mathrm i$", ok=(2.207, 1.187) in g2 and "Both counts are certified, and three growing modes follow" in cn)
al = rows(ROOT / "hp/data/solutions_all_D.csv"); fig = [r for r in al if r["best"] == "1" and r["D"] != "inf" and float(r["D"]) >= 22]; n = [sum(r["solution"] == k for r in fig) for k in "12"]
q = [sum(r["solution"] == k and r["method"] == "fit" for r in fig) for k in "12"]; has(f"figure: {n} points, of them {q} from a fit", f"{n[0] - q[0]} computed solutions and {q[0]} values interpolated between them for the first, and {n[1]} computed solutions for the second", ok=q[1] == 0); m = max((r for r in al if r["solution"] == "2" and r["D"] != "inf"), key=lambda r: float(r["D"]))["D"]; has(f"second solution to D {m}", "$D=8000$", ok=m == "8000")
f4 = [float(r["Delta"]) for r in al if r["solution"] == "1" and r["best"] == "1" and float(r["D"]) == 4]; has(f"D = 4: {f4}", "\\Delta\\approx3.445$", ok=abs(f4[0] - 3.445) < 6e-4)
# the light cone
m, em, y = max(float(r["m_upper"]) for r in cone), max(float(r["e_m2_upper"]) for r in cone), min(float(r["Y01_lower"]) for r in cone); m += 1 if mut == "cone" else 0
if mut == "reach": cone = [r for r in cone if r["box"] != "5"]
has(f"cone: c <= {m}, e c^2 <= {em}, |Y01| >= {y}", "x_h\\le1.5376", "m\\le1.5376", "em^2\\le0.01328", "|Y_{0,1}|\\ge2.719", "in 160 intervals that cover all $e$", ok=m <= 1.5376 and em <= 0.01328 and y >= 2.719 and sum(int(r["intervals"]) for r in cone if r["end"] == "all") == 160 and max(Fr(r["e_hi"]) for r in cone) == Fr(1, 173) and all(r["ok"] == "1" for r in cone))
# the modes
mc = [r for r in rows(DATA / "mode_cert.csv") if re.fullmatch(r"right|top\d|left\d", r["contour"])]; big = lambda v: max(float(r[k]) for r in v for k in ("near", "high", "wide"))
ph = sum(float(r["phase_over_pi"]) for r in mc); er = sum(float(r["error_over_pi"]) for r in mc); er += 1 if mut == "modes" else 0
has(f"count at infinity: {len(mc)} pieces, {big(mc)}, winding {ph:.6f} +- {er:.1e}", "42 pieces", "norm is $0.8615$", "$3.000000$ with an error bound of $2.3\\times10^{-3}$", ok=len(mc) == 42 and big(mc) <= 0.8615 and abs(ph - 3) < 5e-7 and er <= 2.35e-3)
lines = {s: [rows(DATA / f"mode_box{b}_{s}.csv") for b in ("", "2", "3", "4")] for s in ("left", "right")}; bx = " ".join(note("A_all_modes_box.md").split())
if mut == "lines": lines["right"][2][0]["wide"] = "0.9701"
if mut == "pieces": lines["left"][3].pop()
size = {s: [len(v) for v in b] for s, b in lines.items()}; worst = {s: max(map(big, b)) for s, b in lines.items()}
has(f"lines: {size} pieces, {worst}", "continuous in $e$ on $[0,13/10^4]$", "on four ranges of $e$ that meet at $5/10^4$, $9/10^4$ and $11/10^4$", "covered by 43, 53, 57 and 61 pieces", "at most $0.9668$", "17, 17, 18 and 19 pieces", "at most $0.9680$", ok=size == {"left": [43, 53, 57, 61], "right": [17, 17, 18, 19]} and worst["left"] <= 0.9668 and worst["right"] <= 0.9680
    and len({b[0]["fields"] for s in lines.values() for b in s}) == 4 and all(a[0]["fields"] == b[0]["fields"] for a, b in zip(*lines.values())) and "on the two boxes [9/10000, 11/10000] and [11/10000, 13/10000]" in bx and 2 + Fr(10000, 13) < 772)
en = " ".join(note("A_all_modes_energy.md").split()); en = en.replace("every real D ≥ 10026/13 and every integer k", "every real D ≥ 2002 and every integer k") if mut == "smooth" else en
er = rows(DATA / "mode_energy.csv"); one = min(float(r["one_minus_mx_low"]) for r in er) - (0.01 if mut == "energy" else 0)
has(f"smooth modes from D 772 (A_all_modes_energy.md, Theorem E), 1 - max|c_x| >= {one:.6f}", "exactly one growing spherical mode that is smooth across the past light cone", "For $D\\ge772$ smoothness is enough", "$C^\\infty$ in $(u,\\theta)$ for $0\\le r\\le1.6\\,|t|$", "\\ge0.8353$",
    "For $D\\ge772$ it covers every spherical mode that is smooth across the past light cone, and at $D=\\infty$ every one that is analytic at the center", ok="For every real D ≥ 10026/13 and every integer k ≥ k1(D), M_F is bounded" in en and "So (HF) holds for C^∞ modes" in en and "Not covered: D = ∞" in en
    and "X = 1.6," in en and m < 1.6 and one >= 0.8353 and min(Fr(r["D"]) for r in er) < 772 and Fr(10026, 13) < 772)
r1, r2, r3 = (" ".join(note(f"A_all_modes_{f}_review.md").split()) for f in ("box", "box2", "box3")); at = {Fr(0): "| 0 | 3 | 1 |" in r1, Fr(1, 4000): "| 1/4000 | 3 | 1 |" in r1, Fr(1, 2000): "| 1/2000 | 3 | 1 |" in r1}
at |= dict.fromkeys((Fr(1, 2000), Fr(1, 1500), Fr(9, 10000)), "**3 at a = −0.1 and 1 at a = 1.5** at e = 1/2000, 1/1500 and 9/10000" in r2) | dict.fromkeys((Fr(k, 10000) for k in range(9, 14)), "e = 9, 10, 11 (b1), 11, 12, 13 (b2) ×10⁻⁴ | 0 ×12 | 3.000000 and 1.000000" in r3)
if mut == "nine": at[Fr(1, 1500)] = False
has(f"the count in double precision at {len(at)} values of e to {max(at)}", "finds the same numbers at nine values of $e$ from $0$ to $13/10^4$", ok=len(at) == 9 and all(at.values()) and (min(at), max(at)) == (0, Fr(13, 10000)))
# the harmonics
cut = {int(r["M"]): r for r in rows(DATA / "trunc_cut.csv") if r["closes"] == "True"}; sec = {int(r["M"]): r for r in rows(DATA / "nk_cut_second.csv")}
for M in range(1, 16, 2):
    v = Decimal(cut[M]["Delta"]) + (Decimal("1e-14") if mut == "trunc" else 0); s = v.quantize(Decimal("1e-15")); g = v - D8; q = sci(abs(g), 2, False); t = f"${M}$ & ${s}$ & ${'-' if g < 0 else chr(92) + 'phantom{-}'}{q}$"
    has(f"M = {M}: {s}", t, ok=abs(s - v) + Decimal(cut[M]["Delta_err"]) < Decimal("1e-15") and abs(Decimal(sec[M]["Delta"]) - v) <= Decimal(sec[M]["Delta_radius"]) + Decimal(cut[M]["Delta_err"]))
own = {M for M in cut if M <= 181} - ({77} if mut == "odd" else set()); zz = max(float(r["Z"]) for r in cut.values())
has(f"every odd M: {len(own)} runs to 181, largest Z {zz}", "Each odd $M$ up to $181$ has a computation of its own", "covers all $M\\ge135$", "For $M<135$", "odd $M\\le181$ &", "$27\\le M\\le133$", "\\file{nk_cut_second.py}, $M\\le25$", "For each odd $M\\le181$", "at most $0.78$", ok=own == set(range(1, 182, 2)) and zz <= 0.78 and set(sec) == set(range(1, 26, 2)))
hw = {1: ("A_certify.md", "(2.5421480475, 0.7769940136) ± 10⁻⁹"), 3: ("A_M.md", "p̂ + T·([−10⁻¹⁰, 10⁻¹⁰]²"), 5: ("A_lemmas_M.md", "X = [−9×10⁻¹⁹, 9×10⁻¹⁹]²"), 7: ("A_lemmas_M.md", "X = [−10⁻¹⁵, 10⁻¹⁵]²")}
if mut == "boxes": hw[5] = ("A_lemmas_M.md", "X = [−9×10⁻¹⁸, 9×10⁻¹⁸]²")
has("one simple zero in a box, M = 1, 3, 5, 7: half-widths from the notes", "$M=1$, $3$, $5$, $7$ a separate proof", "is $10^{-9}$, $10^{-10}$, $9\\times10^{-19}$ and $10^{-15}$", ok=all(t in " ".join(note(f).split()) for f, t in hw.values()))
t2 = " ".join(note("A_all_truncation2.md").split()); has("Theorem on every odd M >= 135 (A_all_truncation2.md 6)", "$M\\ge135$", "$M=135$", "M\\ge137$", "$1.08\\times10^{-14}$", "$6\\times10^{-15}$", "\\sigma=0.425", "$0.3841$", "$0.5204$", "$0.7433$", "0.9045$", "\\delta=1.08\\times10^{-14}",
    "e^{-\\sigma(M-101)}", "$|\\mu|\\le101$", "$|\\mu|>101$", ok=all(v in t2 for v in ("Let M ≥ M₀′ = 135 be odd", "r₁₃₅ = 1.078×10⁻¹⁴", "≤ 1.30×10⁻¹⁴ at M = 135", "0.5204 + 0.3841", "0.7433", "Z_M = 0.9045", "(0.425, 1, 101, 0.425, 35)")) and 0.4301 * 1.30e-14 < 6e-15)
has("second programs", "\\pm8.93\\times10^{-15}", "\\pm4.7\\times10^{-20}", ok="8.93×10⁻¹⁵" in s2 and "4.7e-20" in (ROOT / "findings.csv").read_text())
b2 = rows(DATA / "nk_box_second.csv"); b3 = rows(DATA / "nk_box_second_wide.csv"); has("second program to D 200", "\\file{nk_box.py} & \\file{nk_box_second.py}, $D\\ge200$ &", ok=max(Fr(r["e_hi"]) for r in b2) == min(Fr(r["e_lo"]) for r in b3) and max(Fr(r["e_hi"]) for r in b3) == Fr(1, 198))
has("single certificate below 175", "one program, at $D=150$", ok="| 150 | 84, 31" in a)
has("single certificate at 100", "in a weighted mean-square norm, at $D=100$", ok="| D = 100 alone, in a weighted mean-square norm" in a)
has("Ecker et al.: the fit, D up to 200 (notes/REF_CHECK.md)", "$\\Delta\\approx1.6439+10.37/D$", ok="Δ ≈ 1.6439 + 10.37/D − O(1/D²)" in (ROOT / "notes/REF_CHECK.md").read_text(encoding="utf-8"))
slope = re.search(r"a₁ ∈ \[([\d.]+), ([\d.]+)\] for solution 1 \(\*certified\*", note("FRONT_SLOPE.md")); fnd = (ROOT / "FINDINGS.md").read_text(encoding="utf-8"); low, high = slope[1], slope[2]
if mut == "slope": low = "2.5433"
say(f"with $" + low + "\\le a_1\\le" + high + "$" in tex and "known numerically as $3.0324521676$" in tex and "a₁ = 3.0324521676" in (ROOT / "notes/FIRST_ORDER.md").read_text(encoding="utf-8") + (ROOT / "relations.csv").read_text(encoding="utf-8") and float(low) < 3.0324521676 < float(high), "the slope of the rate at infinite dimension")
flat = " ".join(note("A_all_modes_tensor.md").split()); say("$\\operatorname{Re}\\lambda\\le-\\ell$, and $\\lambda=-\\ell$ occurs" in tex and "the pair depends on λ and l only through λ + l" in flat and "in particular λ = −l is an exact eigenvalue" in flat, "the tensor modes at infinite dimension")
shift = " ".join(note("A_all_modes_shift.md").split()); review = " ".join(note("A_all_modes_vector_review.md").split()); bound = "2-\\ell" if mut == "vector" else "1-\\ell"
say("$\\operatorname{Re}\\lambda\\le" + bound + "$, and $\\lambda=" + bound + "$ occurs" in tex and "has Re λ ≤ 1 − l, and 1 − l occurs" in review, "the vector modes at infinite dimension")
say("the modes of rate $\\lambda-2$ of a test field" in tex and "a one-to-one map of the test field's modes of rate λ − 2 onto the spherical modes of rate λ" in shift, "the rates of a test field, 2 below")
import math
say("enlarged by $e^\\Delta=5.18$" in tex and f"{math.exp(1.643893745125357514):.2f}" == "5.18", "the scale of the curve")
for t in ("2.5432", "3.5217", "3.0324521676", "5.18"): left = left.replace(t, " @ ")
FREE = {"175": "the range of the theorem", "200": "the range of the second program and of the Lean proof", "173": "1/173 = 1/(175 - 2)", "772": "the range of the mode count, 2 + 10000/13 = 771.2 rounded up", "2000": "1/2000 = 1/(2002 - 2)", "198": "1/198 = 1/(200 - 2)"}
rest = [x for x in re.findall(r"(?<![\w.{])\d[\d.]*\d|\d", re.sub(r"\\(label|ref|eqref|cite|file)(\[[^]]*\])?\{[^}]*\}", " ", left)) if len(x.replace(".", "").lstrip("0")) >= 3 and x not in FREE]
say(not rest, f"numbers of three or more digits without a check: {rest}")
print("PASS" if not bad else "FAIL"); sys.exit(bad > 0)
