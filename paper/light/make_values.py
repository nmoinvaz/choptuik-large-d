#!/usr/bin/env python3
"""values.tex: every number and table of main.tex that comes from a file of the repository.

    python3 make_values.py [--check [-]]     write values.tex, or exit 1 when it (or the text on standard input, with -) is not what the files give"""
import csv
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent; ROOT = HERE.parents[1]; NEW = "solver/newmath/"
rows = lambda f: list(csv.DictReader(x for x in open(ROOT / f, newline="", encoding="utf-8") if x[0] != "#"))
out = ["% written by make_values.py; do not edit"]; mac = lambda n, v: out.append(f"\\newcommand{{\\{n}}}{{{v}}}")
WORD = {1: "One", 2: "Two", 3: "Three", 4: "Four", 6: "Six", 8: "Eight", 16: "Sixteen", 128: "Most"}

# where the scalar type starts to grow: the interpolation of the highest degree stored
S = {}
for r in rows(NEW + "scalar_waves_cross.csv"):
    z = r["D_zero_cubic"] or r["D_zero_quadratic"] or r["D_zero_linear"]
    if r["grid"] == "base" and r["set"] == "m1" and z: S[int(r["l"])] = float(z)
V = {int(r["l"]): float(r["D_end_linear"]) for r in rows(NEW + "vector_waves_ends.csv") if r["type"] == "vector"}
T = {int(r["l"]): float(r["D_end_linear"]) for r in rows(NEW + "vector_waves_ends.csv") if r["type"] == "test"}
T.update({int(r["l"]): float(r["D_end_solved"]) for r in rows(NEW + "ring_map_growth.csv") if r["D_end_solved"]})
assert sorted(S) == [2, 3, 4, 6, 8], S
for l, d in S.items(): mac("Round" + WORD[l], f"{d:.3f}")
cell = lambda t, l: f"${t[l]:.3f}$" if l in t else "--"
mac("tabends", "%\n" + "\n".join(f"{l} & {cell(S, l)} & {cell(V, l)} & {cell(T, l)} \\\\" for l in (2, 3, 4, 6, 8, 16, 32, 64, 128)))
mac("TestTwo", f"{T[2]:.3f}"); mac("TestMost", f"{T[128]:.3f}"); mac("VectorLow", f"{min(v for l, v in V.items() if l <= 16):.3f}"); mac("VectorHigh", f"{max(V.values()):.3f}")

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
mac("tabrings", "%\n" + "\n".join(f"{r['solution']} & {NAME[r['pair']]} & ${float(r['D_meet']):.4f}$ & ${float(r['turns']):.2f}$ \\\\" for r in M))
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
text = "\n".join(out) + "\n"; f = HERE / "values.tex"
if "--check" in sys.argv: sys.exit(print("values.tex is current") if (sys.stdin.read() if "-" in sys.argv else f.read_text(encoding="utf-8")) == text else "values.tex is not what the files give")
f.write_text(text, encoding="utf-8"); print(text)
