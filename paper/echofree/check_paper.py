#!/usr/bin/env python3
"""check_paper.py [--mutate=table|modes|bound|quote|real|lean|poly|accuracy|degree]: the numbers printed in main.tex against the files of solver/newmath. Exit 1 on a miss; each mutation must fail.
Not checked here: the balls themselves (no_echo_whole_D.py, no_echo_tip.py, no_echo_large_D.py) and the bibliography."""
import csv
import math
import re
import sys
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent; T = HERE.parents[1] / "solver/newmath"; sys.path.insert(0, str(T)); mut = dict((a[2:].split("=", 1) + ["1"])[:2] for a in sys.argv[1:] if a.startswith("--")).get("mutate"); sys.argv = sys.argv[:1]
tex = " ".join((HERE / "main.tex").read_text(encoding="utf-8").split()); read = lambda f: list(csv.DictReader(open(T / f, newline=""))); bad = 0


def say(ok, text):
    global bad
    bad += not ok; print(("ok    " if ok else "FAIL  ") + text)


def R(n, l):
    """R_l at N = l, exactly"""
    N = Fraction(l); ka = 2 * N / n - 1; a = [Fraction(0), N / (N - 1)]; t = [Fraction(0), 1 + a[1]]; t2 = [Fraction(0), Fraction(0), t[1] ** 2]
    for j in range(2, l + 1):
        r = (j - 1 - 2 * N) * a[j - 1] + ka * sum(t2[i] * (j - i + 1) * a[j - i + 1] for i in range(2, j + 1))
        if j == l: return r
        a.append(r / (2 * (N - j))); t.append(a[j]); t2.append(sum(t[i] * t[j + 1 - i] for i in range(1, j + 1)))


plane = {}
for v in read("no_echo_plane.csv"): plane.setdefault(float(v["D"]), []).append(float(v["N"]))
for D in plane: plane[D] = sorted({round(N, 9) for N in plane[D]} | {(D - 1) / 2})
for j in range(6):
    for pair in ((4, 7), (12, 22)):
        row = f"{j} & " + " & ".join(f"{plane[D][j] + (1e-6 if mut == 'table' and D == 12 else 0):.6f} & {1 - (D - 2) / (2 * plane[D][j]):.6f}" for D in pair); say(row in tex, f"table of members, row {j}, D = {pair[0]} and {pair[1]}")
F_ = [R(2, l) for l in range(2, 6)]; F_[0] += mut == "table"; say("$, $".join(str(f) if f.denominator == 1 else f"\\frac{{{f.numerator}}}{f.denominator if f.denominator < 10 else '{%d}' % f.denominator}" for f in F_[:3]) + "$ and $" in tex and f"\\frac{{{F_[3].numerator}}}{{{F_[3].denominator}}}$ for $\\ell=2$ to 5" in tex, f"example D = 4: R = {[str(f) for f in F_]}")
rev = [(int(m[1]), int(m[2]), float(v["value"])) for v in read("no_echo_large_D_review.csv") if v["quantity"] == "N" and (m := re.fullmatch(r"D=(\d+) j=(\d+)", v["case"]))]
d = [abs(plane[D][j] - N) for D, j, N in rev if D in (4, 7, 12)]; say(len(d) == 15 and max(d) <= 5.01e-10, f"second method at D 4, 7, 12: {len(d)} members, largest difference {max(d):.1e}")
cases = {}
for v in read("no_echo_modes.csv"): cases[v["D"], int(v["j"])] = [float(x) for x in v["real_rates"].split() if float(x) > 1e-3 and abs(float(x) - 1) > 1e-4]
col = {}
for v in read("no_echo_colloc.csv"): col.setdefault((v["D"], int(v["j"])), []).append((float(v["re"]), float(v["im"])))
for k, v in col.items(): cases.setdefault(k, [x for x, _ in v if x > 1e-3 and abs(x - 1) > 1e-4])
if mut == "modes": cases.pop(("12", 3))
say(len(cases) == 27 and "in the 27 cases" in tex and all(len(v) == k[1] for k, v in cases.items()), f"{len(cases)} cases, row j has j growing modes in each (the rates 0 and 1 are gauge)")
W = [v for v in read("no_echo_whole_D.csv") if int(v["n"]) >= 5]; x, y = (max(float(v[c]) for v in W) for c in ("bound_J_2J", "bound_2J_up")); x += 1 if mut == "bound" else 0
say(sorted(int(v["n"]) for v in W) == list(range(5, 1001)) and all(v["certified"] == "yes" and v["sign"] == ("+" if int(v["n"]) % 4 in (0, 3) else "-") for v in W), "no_echo_whole_D.csv: every n from 5 to 1000, signs + + - - by n mod 4")
x, y = x + 1e-3, y + 1e-3; say(x < 3 and f"at most ${x:.3f}$ in the first case and ${y:.3f}$" in tex, f"bounds {x:.3f} and {y:.3f}, one unit above the file's rounded values")
b = max(float(v["theta_bound"]) for v in read("no_echo_tip.csv")) + 1e-5; out = 24.58 * (1 / 84.5 + 2 / (math.pi * 996))
say(b <= 0.2685 and out <= 0.3067 and "0.2685+0.3067=0.5752" in tex and 0.5752 < math.pi / 4, f"phase: ray {b:.5f}, outer path {out:.5f}")
say(abs(-math.pi / 2 * 0.9103 / math.sqrt(1000) + 0.0452) < 5e-5, "-(pi/2) b/sqrt(1000) = -0.0452")
V = read("no_echo_every_real_D.csv"); gap = min(float(v["gap"]) for v in V) - (1e-3 if mut == "real" else 0); m = [(float(v["m_lo"]), float(v["m_hi"])) for v in V]; U = read("no_echo_every_real_D_review.csv")
say(len(V) == len(U) == 64 and all(v["ok"] == "True" for v in V) and gap >= 0.508 and min(float(u["gap"]) for u in U) > 0.508 and m[0][0] == 0 and m[-1][1] == 0.5 and all(p[1] == q[0] for p, q in zip(m, m[1:])) and "at least $0.508$" in tex, f"every real n >= 4: {len(V)} joined pieces of m, gap at least {gap:.4f}")
say(0.9 / 20 == 0.045 and 0.12 * (0.774 - 0.351) - 0.045 > 0 and (1 - 2 * 0.12 ** 2) / 1.12 ** 2 > 0.774 and 2 * 0.045 + 1 / (4 * 0.98 ** 2) < 0.351, "the barrier at 0.12")
q = ["expect to find analytic solutions for isolated values", "do not have an analytic understanding of this spacing"]; q = [q[0] + "x", q[1]] if mut == "quote" else q; say(all(v in tex for v in q), "the two quotations are as recorded")
L = [tuple(v.replace("\\_", "_") for v in g) for g in re.findall(r"\\repo\{([\w\\]+)\} in \\repo\{(lean/DSS/\w+\.lean)\}", tex)]; L = [(v + "x", f) for v, f in L] if mut == "lean" else L
say(len(L) == 1 and all(re.search(rf"^theorem {v}\b", (HERE.parents[1] / f).read_text(encoding="utf-8"), re.M) for v, f in L), f"the Lean theorems named are in their files: {L}")
# the rule to every order (Theorem expansion): the polynomials, the held-out values, the errors by a second code (plot_formula.py)
import plot_formula as pf
g = {i: [float(v["coefficient"]) for v in read("no_echo_gamma_poly.csv") if int(v["order"]) == i] for i in (1, 3, 5, 7)}
if mut == "poly": g[3][1] += 2e-6; g[7][3] += 2e-6
row = "g_3&=" + f"{g[3][0]:.6f}" + "".join(f"{c:+.6f}\\,q" + (f"^{i}" if i > 1 else "") for i, c in enumerate(g[3]) if i)
say(f"g_1&={g[1][0]:.6f}\\,(1+q)" in tex and abs(g[1][1] - g[1][0]) < 1e-12 and row in tex and sum(map(len, g.values())) == 20 and "same 20 numbers" in tex, f"g_1 and g_3: {row}")
rows3 = [" & ".join(f"{i} & " + (f"${g[5][i]:.6f}$" if i < 6 else "") + f" & ${g[7][i]:.6f}$" for i in (a, a + 4)) + "\\\\" for a in range(4)]; say(all(" ".join(v.split()) in tex for v in rows3), "table of the coefficients of g_5 and g_7")
Q = sorted((Fraction(v["q"]), [Fraction(v[f"g{i}"]) for i in (1, 3, 5, 7)]) for v in read("no_echo_gamma.csv")); miss = []


def lagrange(P, x): return sum(y * math.prod(((x - b) / (a - b) for b, _ in P if b != a), start=Fraction(1)) for a, y in P)


for c, i in enumerate((1, 3, 5, 7)):
    for n in (i + 1 - (mut == "degree"), i):
        use = [Q[round(j * 15 / max(n - 1, 1))] for j in range(n)]; miss.append(float(max(abs(lagrange([(a, y[c]) for a, y in use], x) - w[c]) for x, w in Q)))
say(len(Q) == 16 and "16 values of $q$" in tex and max(miss[::2]) < 1e-17 and min(miss[1::2]) > 1e-6, f"degree i through i + 1 of {len(Q)} values of q misses the others by at most {max(miss[::2]):.0e}, degree i - 1 by at least {min(miss[1::2]):.0e}")
src = (T / "no_echo_phase_D.py").read_text(encoding="utf-8"); say('kw.get("points", 24)' in src and "R = [100 + 36 * i" in src and 'max(size[0], size[2], size[4], size[6]) < mpf("1e-30")' in src and "From 24 values of $r$, from 100 up" in tex and "$10^{-30}$ at $r=100$" in tex, "the fit: 24 values of r from 100 up, even powers below 1e-30 at r = 100 (the limit in no_echo_phase_D.py)")
err = {(float(v["D"]), int(v["number"]) - 2): v for v in read("no_echo_formula_D.csv")}; by = {(n + 2, m): r for n, m, r in pf.pts}; Ds = (4, 7, 12, 22, 102, 502); sci = lambda x: "$%s\\times10^{%d}$" % ((lambda a: (a[0], int(a[1])))(f"{x:.0e}".split("e")))
key = "error_to_g5" if mut == "accuracy" else "error_to_g7"; own = {(D, m): abs(pf.rate(D - 2, m) / by[min(by, key=lambda p: abs(p[0] - D) + 9 * abs(p[1] - m))] - 1) for D in Ds for m in (1, 2, 3, 4, 6)}
say(all(f"{m} & " + " & ".join(sci(float(err[D, m][key])) for D in Ds) + "\\\\" in tex for m in (1, 2, 3, 4, 6)) and all(abs(v / float(err[k]["error_to_g7"]) - 1) < 0.06 for k, v in own.items()), "table of errors with the terms to g_7, and the same by plot_formula.py")
one = [(float(v["error_to_g5"]), float(v["error_to_g7"])) for (D, m), v in err.items() if m == 1 and D >= 4]; zero = [v["error_to_g7"] for (D, m), v in err.items() if m == 0]
say(all(a < b for a, b in one) and min(float(v) for v in zero if v) > 0.04 and "" in zero, f"m = 1, D >= 4: worse with g_7 at all {len(one)} D; m = 0: off by {min(float(v) for v in zero if v)} or more, no root at {zero.count('')} D")
say(min(D for D, _ in by) == 3.1 and max(D for D, _ in by) == 502 and "from $3.1$ to $502$" in tex, "the figure's dimensions")
say("3×10⁻¹⁶ (r = 16)" in " ".join((HERE.parents[1] / "notes/NO_ECHO_FORMULA_review.md").read_text(encoding="utf-8").split()) and "$3\\times10^{-16}$ at $r=16$" in tex, "the reviewer's angle at r = 16")
for L in (0.5, 3.0, 40.0): s = (math.sqrt(2 * L + 8) - math.sqrt(2 * L)) / 2; say(abs((3 * L + math.sqrt(L * L + 4 * L)) / 2 + 1.5 - (4 / s ** 2 + s ** 2 / 2 - 1.5)) < 1e-12 * L + 1e-12, f"the left side is that of notes/NO_ECHO_FORMULA.md at L = {L}")
print("PASS" if not bad else "FAIL"); sys.exit(bad > 0)
