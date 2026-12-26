#!/usr/bin/env python3
"""check_paper.py [--mutate=table|modes|bound|quote|real|lean]: the numbers printed in main.tex against the files of solver/newmath. Exit 1 on a miss; each mutation must fail.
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
for l in range(2, 6): N = plane[4][l - 1]; say(f"{l} & ${R(2, l)}$ & {N:.6f} & {1 - 1 / N:.6f}" in tex, f"example D = 4, l = {l}: R = {R(2, l)}")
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
L = [tuple(v.replace("\\_", "_") for v in g) for g in re.findall(r"\\texttt\{([\w\\]+)\} in \\texttt\{(lean/DSS/\w+\.lean)\}", tex)]; L = [(v + "x", f) for v, f in L] if mut == "lean" else L
say(len(L) == 1 and all(re.search(rf"^theorem {v}\b", (HERE.parents[1] / f).read_text(encoding="utf-8"), re.M) for v, f in L), f"the Lean theorems named are in their files: {L}")
print("PASS" if not bad else "FAIL"); sys.exit(bad > 0)
