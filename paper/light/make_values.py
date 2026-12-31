#!/usr/bin/env python3
"""values.tex: every number and table of main.tex that comes from a file of the repository.

    python3 make_values.py [--check [-]]     write values.tex, or exit 1 when it (or the text on standard input, with -) is not what the files give"""
import csv
import math
import re
import sys
from pathlib import Path

import ends

HERE = Path(__file__).resolve().parent; ROOT = HERE.parents[1]; NEW = "solver/newmath/"
rows = lambda f: list(csv.DictReader(x for x in open(ROOT / f, newline="", encoding="utf-8") if x[0] != "#"))
out = ["% written by make_values.py; do not edit"]; mac = lambda n, v: out.append(f"\\newcommand{{\\{n}}}{{{v}}}")
WORD = {1: "One", 2: "Two", 3: "Three", 4: "Four", 6: "Six", 8: "Eight", 16: "Sixteen", 128: "Most"}

# where each kind starts to grow
S, V, T = ends.round_type(), ends.rotation(), ends.test_field()
assert sorted(S) == [2, 3, 4, 5, 6, 8, 10], S

mac("RoundTwo", f"{S[2]:.3f}")
cell = lambda t, l: f"${t[l]:.3f}$" if l in t else "--"
mac("tabends", "%\n" + "\n".join(f"{l} & {cell(S, l)} & {cell(V, l)} & {cell(T, l)} \\\\" for l in sorted({*S, *V, *T})))
mac("TestTwo", f"{T[2]:.3f}"); mac("TestMost", f"{T[128]:.3f}"); mac("VectorLow", f"{min(V.values()):.3f}"); mac("VectorHigh", f"{max(V.values()):.3f}")

# the two-lobed rate
R = {}
for r in rows(NEW + "scalar_waves_rates.csv"):
    if r["physical"] == "1" or r["physical"] == "True":
        k = int(r["l"]), float(r["D"]); q = float(r["re"]), float(r["im_folded"])
        if k not in R or q[0] > R[k][0]: R[k] = q
a, b = R[2, 4.0]; mac("RateFour", f"{a:.4f}\\pm{b:.4f}\\,i"); mac("RateHalf", f"{R[2, 3.5][0]:.2f}")
far = [d for l, d in R if l == 2 and d < 4]; mac("LowRound", f"{min(far):g}")

# rings
M = rows(NEW + "ring_map_merger.csv"); end = {(r["solution"], r["pair"]): r for r in M}; NAME = {"last": "highest", "second": "second", "third": "third"}
mac("RingEnd", f"{float(end['1', 'last']['D_meet']):.4f}"); mac("RingEndTurns", f"{float(end['1', 'last']['turns']):.2f}")
mac("tabrings", "%\n" + "\n".join(f"{r['solution']} & {NAME[r['pair']]} & ${float(r['D_meet']):.{4 if r['solution'] == '1' else 2}f}$ & ${float(r['turns']):.2f}$ \\\\" for r in M))
two = next(r for r in rows(NEW + "ring_resonance_low_ends.csv") if r["solution"] == "1"); mac("SecondEnd", f"{float(two['D_end']):.4f}")
net = {float(r["D"]) for r in rows(NEW + "ring_resonance_low_search.csv") if r["solution"] == "1" and r["kind"] == "unstable" and 0.12 < float(r["x"]) < 0.131}; mac("SecondLow", f"{min(net):.5f}")
P = rows(NEW + "ring_map_branches.csv"); one = sorted((float(r["D"]), r["ray"], float(r["turns"]), float(r["trace"])) for r in P if r["solution"] == "1"); mac("RingLow", f"{one[0][0]:.2f}")

# rates at 64 lobes on the ring, against D/2 - 1
W = {}
for r in rows(NEW + "ring_waves_rates.csv"):
    if r["l"] == "64" and r["converged"] in ("1", "True") and not r["mutate"]: d = float(r["D"]); W[d] = max(W.get(d, -9), float(r["re"]))
on = {d: v for d, v in W.items() if d <= 3.4}; assert len(on) == 3, on
mac("ShortMiss", f"{max(abs(v - (d / 2 - 1)) for d, v in on.items()):.3f}")
G = {int(r["l"]): float(r["ring_minus_solved"]) for r in rows(NEW + "ring_map_growth.csv") if r["ring_minus_solved"]}
mac("ComplexTwo", f"{G[2]:.3f}"); mac("ComplexEight", f"{G[8]:.4f}"); mac("ComplexMost", f"{G[128]:.5f}")

# light near the threshold of a black hole
A = {k: [(int(r["k"]), float(r["max_angle_over_pi"])) for r in rows(NEW + f"ring_threshold_angles_{f}.csv")] for k, f in (("low", "gauss_1.4"), ("coarse", "gauss_1.4_N160"), ("four", "gauss_2"), ("shell", "shell_2"), ("five", "gauss_3"))}
for n, k in (("Four", "four"), ("Shell", "shell"), ("Five", "five")): mac("Turns" + n, f"{A[k][-1][1] / 2:.2f}")
low = dict(A["low"]); co = dict(A["coarse"]); assert all(abs(low[k] / co[k] - 1) < 2e-3 for k in range(1, 6)); st = [low[k + 1] - low[k] for k in range(1, 5)]
mac("TurnStepLow", f"{min(st) / 2:.2f}"); mac("TurnStepHigh", f"{max(st) / 2:.2f}"); mac("TurnsLast", f"{low[5] / 2:.1f}")
Q = {(r["family"], r["n"]): r for r in rows(NEW + "ring_threshold_pstar.csv")} if "family" in rows(NEW + "ring_threshold_pstar.csv")[0] else {}
e = ends.ring_end(); mac("MostAbove", f"{T[128] - e:.3f}"); a, b, c = T[32], T[64], T[128]; mac("LimitThree", f"{(a * c - b * b) / (a + c - 2 * b):.3f}")  # the limit of a geometric approach through the last three
drop = [G[a] / G[2 * a] for a in (2, 4, 8, 16, 32, 64)]; mac("DropLow", f"{min(drop):.1f}"); mac("DropHigh", f"{max(drop):.1f}")
half = float(next(r["Delta"] for r in rows("hp/data/solutions_all_D.csv") if r["solution"] == "1" and float(r["D"]) == 3.4 and r["best"] == "1")) / 2; gam = next(float(r["gamma"]) for r in rows("hp/data/gamma_all.csv") if float(r["D"]) == 3.4); turn = next(t for d, ray, t, _ in one if d == 3.4 and ray == "fewer turns")
mac("TurnStepRing", f"{gam * math.log(10) * turn / half:.2f}")
H = {(float(r["D"]), r["s"]): float(r["share_open"]) for r in rows(NEW + "ring_threshold_held.csv")}; mac("HeldFour", f"{100 * H[4.0, '0']:.0f}")
C = {float(r["D"]): r["after_60"] for r in rows(NEW + "light_rays_caught.csv") if r["state"] != "flat"}; mac("CaughtLow", C[3.4]); mac("CaughtMid", C[3.3]); mac("CaughtHigh", C[3.2]); assert C[3.5] == "0"
L = max(float(r["re"]) for r in rows(NEW + "vector_waves_l64.csv") if r["D"] in ("3.4", "3.400000") and r["rank"] == "1"); mac("RotationShort", f"{abs(L - 0.7):.3f}")
main = (HERE / "main.tex").read_text(encoding="utf-8"); out = [o for o in out if not (g := re.match(r"\\newcommand\{(\\\w+)\}", o)) or re.search(re.escape(g[1]) + r"(?![A-Za-z])", main)]  # only what the text uses
text = "\n".join(out) + "\n"; f = HERE / "values.tex"
if "--check" in sys.argv: sys.exit(print("values.tex is current") if (sys.stdin.read() if "-" in sys.argv else f.read_text(encoding="utf-8")) == text else "values.tex is not what the files give")
f.write_text(text, encoding="utf-8"); print(text)
